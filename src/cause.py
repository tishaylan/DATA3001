"""The cause of an extreme (file 03): split the rise of a drifter's temperature anomaly
into three pieces -- movement, heat flux and a residual -- and give it a label.

    total rise   dA = A(now) - A(start)                    A = temperature - normal
    movement     M  = -sum_k [ N(x_k+1, t_k+1) - N(x_k, t_k+1) ]
    heat flux    F  =  sum_k Q'_k * dt / (rho * cp * h_k)
    residual     R  = dA - M - F

Time is "days since 1970-01-01" (float), as in src/extremes.py. Every lookup below takes
n query points and returns exactly n values. Longitudes may be stored as -180..180 or
0..360, and a grid may cross the dateline: every lookup first moves the query longitude
onto the grid's own numbering with wrap_lon().
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import extremes as ex

RHO = 1025.0              # sea water density, kg/m^3
CP = 3990.0               # heat capacity of sea water, J/kg/K
SECONDS_PER_DAY = 86400.0
KM_PER_DEG = 111.195      # length of one degree of latitude, km

PIECES = ["movement", "flux", "residual"]

# one fixed, colourblind-safe colour per cause, used in every figure (Okabe-Ito palette)
COLOURS = {"movement": "#0072B2", "flux": "#D55E00", "residual": "#009E73", "unclear": "#999999",
           "unclear (small rise)": "#CCCCCC", "unclear (gaps)": "#E8E8E8"}


# ---------------------------------------------------------------------------
# Small date and longitude helpers
# ---------------------------------------------------------------------------

def _dates(t_days):
    return pd.DatetimeIndex(ex.EPOCH + np.round(np.asarray(t_days, dtype=float)).astype("timedelta64[D]"))


def year_of(t_days):
    return _dates(np.ravel(t_days)).year.values.reshape(np.shape(t_days))


def month_of(t_days):
    return _dates(np.ravel(t_days)).month.values.reshape(np.shape(t_days))


def doy_of(t_days):
    return _dates(np.ravel(t_days)).dayofyear.values.reshape(np.shape(t_days))


def wrap_lon(lon, lon0):
    """Move longitudes into the 360-degree range that starts at lon0: [lon0, lon0 + 360).
    With lon0 = a grid's first (western) longitude, a query written as -170 or as 190 lands
    on the same grid position, whatever numbering the grid itself uses."""
    return lon0 + np.mod(np.asarray(lon, dtype=float) - lon0, 360.0)


def _same_length(*arrays):
    """Turn the inputs into 1-D arrays and insist they all have the same length n."""
    out = [np.atleast_1d(np.asarray(a, dtype=float)) for a in arrays]
    n = len(out[0])
    assert all(a.ndim == 1 and len(a) == n for a in out), f"lookup inputs must be 1-D and the same length, got {[a.shape for a in out]}"
    return out


class _LonLatGrid:
    """A regular grid whose longitudes run west to east (they may wrap once past 180 or 360)."""

    def __init__(self, lat, lon):
        lat = np.asarray(lat, dtype=float)
        lon = np.asarray(lon, dtype=float)
        self.lat_order = np.argsort(lat)
        self.lat = lat[self.lat_order]
        self.lon = wrap_lon(lon, lon[0])      # increasing, starting at the first longitude
        assert np.all(np.diff(self.lon) > 0), "grid longitudes must run west to east"

    def sort_lat(self, field):
        """Reorder a (..., nlat, nlon) field so latitude is ascending."""
        return field[..., self.lat_order, :]

    def corners(self, lat, lon):
        """For n points: the 4 surrounding grid cells and the bilinear weights.
        Points outside the grid take the value at the nearest edge."""
        lon = wrap_lon(lon, self.lon[0])
        i0, i1, wy = ex._edge_weights(self.lat, lat)
        j0, j1, wx = ex._edge_weights(self.lon, lon)
        return i0, i1, wy, j0, j1, wx

    def nearest(self, lat, lon):
        """For n points: the index of the nearest grid cell."""
        i0, i1, wy, j0, j1, wx = self.corners(lat, lon)
        return np.where(wy > 0.5, i1, i0), np.where(wx > 0.5, j1, j0)


# ---------------------------------------------------------------------------
# Lookups: each takes n points and returns n values
# ---------------------------------------------------------------------------

class YearlyNormal:
    """The normal N(lat, lon, day). Each study year has its own fit (file 02 refits every
    year on the years before it); a day is looked up in the fit of its own calendar year.
    A day in a year with no fit gives NaN."""

    def __init__(self, years, lat, lon, coef_by_year, n_harm, trend, t_ref):
        """coef_by_year: array (n_years, n_coef, nlat, nlon), one fit per entry of `years`."""
        self.years = [int(y) for y in years]
        self.lon0 = float(np.asarray(lon)[0])
        self.fits = {y: ex.GriddedNormal(lat, lon, coef_by_year[n], n_harm, trend, t_ref) for n, y in enumerate(self.years)}

    def __call__(self, lat, lon, t_days):
        lat, lon, t_days = _same_length(lat, lon, t_days)
        lon = wrap_lon(lon, self.lon0)
        out = np.full(len(lat), np.nan)
        year = year_of(t_days)
        for y in np.unique(year):
            if int(y) in self.fits:
                m = year == y
                out[m] = self.fits[int(y)](lat[m], lon[m], t_days[m])
        return out


class DailyField:
    """A daily gridded field (time, nlat, nlon), e.g. the NCEP heat flux: bilinear in space,
    the exact calendar day in time (a day that is not in the file gives NaN)."""

    def __init__(self, t_days_axis, lat, lon, cube):
        self.lon0 = float(np.asarray(lon)[0])
        self.lookup = ex.GriddedDaily(t_days_axis, lat, lon, cube)

    def __call__(self, lat, lon, t_days):
        lat, lon, t_days = _same_length(lat, lon, t_days)
        return self.lookup(lat, wrap_lon(lon, self.lon0), t_days)


class YearDoyField:
    """A day-of-year climatology that is different for each year (year, 366, nlat, nlon),
    e.g. the flux climatology built only from the years before each year. Bilinear in space;
    the day's own calendar year and day of year pick the slice. Unknown year -> NaN."""

    def __init__(self, years, lat, lon, cube):
        assert cube.shape[:2] == (len(years), 366), f"expected (n_years, 366, nlat, nlon), got {cube.shape}"
        self.years = np.asarray(years, dtype=int)
        self.grid = _LonLatGrid(lat, lon)
        self.cube = self.grid.sort_lat(cube)

    def __call__(self, lat, lon, t_days):
        lat, lon, t_days = _same_length(lat, lon, t_days)
        year, d = year_of(t_days), doy_of(t_days) - 1
        y = np.clip(np.searchsorted(self.years, year), 0, len(self.years) - 1)
        known = self.years[y] == year
        i0, i1, wy, j0, j1, wx = self.grid.corners(lat, lon)
        # index year, day, lat and lon together, point by point (n values, never n x n)
        value = ((1 - wy) * (1 - wx) * self.cube[y, d, i0, j0] + (1 - wy) * wx * self.cube[y, d, i0, j1] +
                 wy * (1 - wx) * self.cube[y, d, i1, j0] + wy * wx * self.cube[y, d, i1, j1])
        return np.where(known, value, np.nan)


class MixedLayerDepth:
    """Monthly mixed-layer depth climatology: the 5th, 50th and 95th percentile depth (m) of
    the nearest grid cell for the given calendar month (1..12)."""

    def __init__(self, lat, lon, depth_5, depth_50, depth_95):
        """Each depth array is (12, nlat, nlon), month 1 (January) first."""
        self.grid = _LonLatGrid(lat, lon)
        self.cubes = [self.grid.sort_lat(np.asarray(d, dtype=float)) for d in (depth_5, depth_50, depth_95)]
        assert all(c.shape[0] == 12 for c in self.cubes), "depth arrays must have 12 months first"

    def __call__(self, lat, lon, month):
        lat, lon, month = _same_length(lat, lon, month)
        i, j = self.grid.nearest(lat, lon)
        m = month.astype(int) - 1
        return tuple(c[m, i, j] for c in self.cubes)


class ConstantDepth:
    """The same depth range everywhere and in every month (used for the fixed-range
    sensitivity run and for the planted-data test)."""

    def __init__(self, depth_5, depth_50, depth_95):
        self.values = (float(depth_5), float(depth_50), float(depth_95))

    def __call__(self, lat, lon, month):
        lat, lon, month = _same_length(lat, lon, month)
        return tuple(np.full(len(lat), v) for v in self.values)


def fill_small_holes(field, passes):
    """Fill empty (NaN) cells of a (..., nlat, nlon) field with the mean of the filled cells
    among their 8 neighbours, `passes` times. Returns (filled field, number of cells filled)."""
    field = np.array(field, dtype=float)
    n_filled = 0
    for _ in range(passes):
        padded = np.pad(field, [(0, 0)] * (field.ndim - 2) + [(1, 1), (1, 1)], constant_values=np.nan)
        nlat, nlon = field.shape[-2:]
        neighbours = np.stack([padded[..., 1 + di:1 + di + nlat, 1 + dj:1 + dj + nlon]
                               for di in (-1, 0, 1) for dj in (-1, 0, 1) if (di, dj) != (0, 0)])
        count = np.isfinite(neighbours).sum(axis=0)
        mean = np.nansum(neighbours, axis=0) / np.maximum(count, 1)
        fill = np.isnan(field) & (count > 0)
        field[fill] = mean[fill]
        n_filled += int(fill.sum())
    return field, n_filled


def depth_from_z(depth_5, depth_50, depth_95, z):
    """A depth for a standard-normal draw z, so that z = 0 gives the median, z = -1.645 the
    5th percentile and z = +1.645 the 95th. The two halves are stretched separately (on a log
    scale), because mixed-layer depths have a long deep tail."""
    below = np.log(depth_50) - np.log(depth_5)
    above = np.log(depth_95) - np.log(depth_50)
    return np.exp(np.log(depth_50) + z * np.where(z < 0, below, above) / 1.645)


# ---------------------------------------------------------------------------
# Day-of-year climatology from the years before each year (causal)
# ---------------------------------------------------------------------------

def _circular_window_sum(cube, half_window):
    """Sum along axis 1 (day of year, circular) over each day's +/- half_window neighbours."""
    return sum(np.roll(cube, shift, axis=1) for shift in range(-half_window, half_window + 1))


def expanding_doy_climatology(values, dates, first_year, target_years, half_window, smooth):
    """Day-of-year mean of a daily field, separately for each target year Y, using only the
    years first_year .. Y-1.

    values: (time, nlat, nlon); dates: the day of each row. For each day of year the mean is
    over that day and its +/- half_window neighbours (all years pooled), then the 366-day
    curve is smoothed with a circular moving average of `smooth` days.
    Returns (len(target_years), 366, nlat, nlon); a target year with no earlier year is NaN.
    """
    dates = pd.DatetimeIndex(dates)
    years, doy = dates.year.values, dates.dayofyear.values
    all_years = np.arange(first_year, max(target_years))
    shape = (len(all_years), 366) + values.shape[1:]
    sums, counts = np.zeros(shape), np.zeros(shape)
    ok = np.isfinite(values)
    for n, y in enumerate(all_years):
        rows = np.where(years == y)[0]
        sums[n, doy[rows] - 1] = np.where(ok[rows], values[rows], 0.0)
        counts[n, doy[rows] - 1] = ok[rows]
    # running totals over the years: entry n holds the years first_year .. all_years[n]
    sums, counts = np.cumsum(sums, axis=0), np.cumsum(counts, axis=0)

    out = np.full((len(target_years), 366) + values.shape[1:], np.nan)
    for n, Y in enumerate(target_years):
        last = Y - 1 - first_year           # position of year Y-1 in all_years
        if last < 0:
            continue
        s, c = _circular_window_sum(sums[last][None], half_window)[0], _circular_window_sum(counts[last][None], half_window)[0]
        mean = np.where(c > 0, s / np.maximum(c, 1), np.nan)
        out[n] = _circular_window_sum(mean[None], smooth // 2)[0] / (2 * (smooth // 2) + 1)
    return out


# ---------------------------------------------------------------------------
# The window: from the start of the build-up to "now"
# ---------------------------------------------------------------------------

def usable_days(observed, max_gap):
    """A day is usable if it has a reading, or sits in a gap of at most max_gap days with a
    reading on both sides (such a gap is filled by linear interpolation)."""
    observed = np.asarray(observed, dtype=bool)
    usable = observed.copy()
    idx = np.where(observed)[0]
    for a, b in zip(idx[:-1], idx[1:]):
        if 1 < b - a <= max_gap + 1:
            usable[a + 1:b] = True
    return usable


def find_window_start(anom_toward, observed, onset_i, now_i, max_lookback_days, max_gap_days, max_missing_share):
    """Pick the start day of the build-up for one alarm of one drifter.

    anom_toward: the anomaly counted in the direction of the extreme (anomaly for warm,
    minus anomaly for cold), one value per calendar day, NaN where there is no reading.
    observed: True where the day has a reading. onset_i / now_i: row numbers of the run's
    first day and of "now". Only rows up to now_i are ever looked at.

    The start is the day with the lowest anom_toward among the days with a reading in the
    max_lookback_days before the onset, inside the unbroken stretch of data that reaches
    "now" (gaps of at most max_gap_days are allowed and filled later).
    Returns (start_i, None), or (None, reason) when the window cannot be used.
    """
    anom_toward = np.asarray(anom_toward, dtype=float)[:now_i + 1]
    observed = np.asarray(observed, dtype=bool)[:now_i + 1]
    if now_i < 0 or now_i >= len(observed) or not observed[now_i]:
        return None, "no reading on the 'now' day"
    usable = usable_days(observed, max_gap_days)
    not_usable = np.where(~usable)[0]
    stretch_start = not_usable[-1] + 1 if len(not_usable) else 0     # first day of the unbroken stretch ending at now
    first = max(stretch_start, onset_i - max_lookback_days)
    candidates = [i for i in range(first, onset_i) if observed[i] and np.isfinite(anom_toward[i])]
    if onset_i < stretch_start or not candidates:
        return None, "a gap longer than allowed between the build-up and 'now'" if onset_i <= stretch_start else "no reading before the onset"
    start_i = min(candidates, key=lambda i: anom_toward[i])
    missing_share = 1.0 - observed[start_i:now_i + 1].mean()
    if missing_share > max_missing_share:
        return None, f"{missing_share:.0%} of the window's days have no reading"
    return start_i, None


def fill_window(day_index, observed, lat, lon, temp):
    """Linear interpolation over the days without a reading inside one window (the window
    starts and ends on days with a reading). Longitude is unwrapped first so a track that
    crosses the dateline is interpolated the short way round."""
    observed = np.asarray(observed, dtype=bool)
    x, xo = np.asarray(day_index, dtype=float), np.asarray(day_index, dtype=float)[observed]
    lon_o = np.degrees(np.unwrap(np.radians(np.asarray(lon, dtype=float)[observed])))
    return (np.interp(x, xo, np.asarray(lat, dtype=float)[observed]), np.interp(x, xo, lon_o),
            np.interp(x, xo, np.asarray(temp, dtype=float)[observed]))


# ---------------------------------------------------------------------------
# The three pieces
# ---------------------------------------------------------------------------

def movement_steps(normal_fn, lat, lon, t_days):
    """The movement piece for each day-to-day step of one track (n days -> n-1 values):
    minus the change of the normal between yesterday's and today's position, both taken on
    today's date. Moving to a place with a cooler normal gives a positive value."""
    lat, lon, t_days = _same_length(lat, lon, t_days)
    return -(normal_fn(lat[1:], lon[1:], t_days[1:]) - normal_fn(lat[:-1], lon[:-1], t_days[1:]))


def flux_steps(flux_anomaly, depth_m):
    """Temperature change (deg C) of a mixed layer of depth_m metres from one day of a heat
    flux anomaly (W/m^2, positive into the ocean). A positive flux anomaly warms."""
    return np.asarray(flux_anomaly, dtype=float) * SECONDS_PER_DAY / (RHO * CP * np.asarray(depth_m, dtype=float))


def daily_pieces(lat, lon, t_days, temp, normal_fn, flux_anomaly_fn, depth_fn):
    """The budget for each day-to-day step of one track (n days -> n-1 rows), best guess only.
    Step k goes from day k to day k+1 and uses the flux and depth of day k."""
    lat, lon, t_days, temp = _same_length(lat, lon, t_days, temp)
    anomaly = temp - normal_fn(lat, lon, t_days)
    move = movement_steps(normal_fn, lat, lon, t_days)
    q = flux_anomaly_fn(lat[:-1], lon[:-1], t_days[:-1])
    depth_50 = depth_fn(lat[:-1], lon[:-1], month_of(t_days[:-1]))[1]
    flux = flux_steps(q, depth_50)
    rise = np.diff(anomaly)
    return pd.DataFrame({"rise": rise, "movement": move, "flux": flux, "residual": rise - move - flux,
                         "flux_anomaly": q, "depth_m": depth_50})


def daily_steps_table(daily, normal_fn, flux_anomaly_fn, depth_fn):
    """The best-guess budget for every day-to-day step in a daily drifter table: one row for
    each pair of consecutive calendar days on which the same drifter has a reading.
    The row is dated by the first of the two days. Used for the quiet-day check and for the
    daily movement piece in the before-event comparison."""
    d = daily.sort_values(["id", "day"]).reset_index(drop=True)
    nxt = d.groupby("id")[["day", "lat", "lon", "sst1_corrected"]].shift(-1)
    ok = (d["sst1_corrected"].notna() & nxt["sst1_corrected"].notna() & ((nxt["day"] - d["day"]).dt.days == 1)).values
    lat0, lon0, temp0 = (d.loc[ok, c].values for c in ["lat", "lon", "sst1_corrected"])
    lat1, lon1, temp1 = (nxt.loc[ok, c].values for c in ["lat", "lon", "sst1_corrected"])
    t0, t1 = ex.to_days(d.loc[ok, "day"].values), ex.to_days(nxt.loc[ok, "day"].values)
    normal_start, normal_end = normal_fn(lat0, lon0, t0), normal_fn(lat1, lon1, t1)
    rise = (temp1 - normal_end) - (temp0 - normal_start)
    move = -(normal_end - normal_fn(lat0, lon0, t1))
    q = flux_anomaly_fn(lat0, lon0, t0)
    flux = flux_steps(q, depth_fn(lat0, lon0, month_of(t0))[1])
    out = d.loc[ok, ["id", "day", "lat", "lon"]].reset_index(drop=True)
    out["km_moved"] = ex.haversine_km(lat0, lon0, lat1, lon1)
    out["rise"], out["movement"], out["flux"], out["residual"], out["flux_anomaly"] = rise, move, flux, rise - move - flux, q
    assert len(out) == int(ok.sum())
    return out


def budget_window(lat, lon, t_days, temp, normal_fn, flux_anomaly_fn, depth_fn, n_mc, rng,
                  flux_rel_sigma, sst_sigma_c, position_sigma_km):
    """The budget for one window (the days start .. now, one row per day, no missing values).

    Returns a dict with the best-guess pieces and, under "mc", an (n_mc, 4) array with one
    row per Monte Carlo run: rise, movement, flux, residual. Each run draws
      - one mixed-layer depth (the same percentile on every day of the window),
      - one factor on the flux (relative standard deviation flux_rel_sigma),
      - an error on the two end temperatures (sst_sigma_c) and
      - an error on every daily position (position_sigma_km).
    """
    lat, lon, t_days, temp = _same_length(lat, lon, t_days, temp)
    n_days = len(lat)
    steps = daily_pieces(lat, lon, t_days, temp, normal_fn, flux_anomaly_fn, depth_fn)
    # added up WITHOUT skipping missing values: one step with no value (e.g. a normal on land) makes
    # the whole piece NaN, so the window is labelled "unclear (gaps)" instead of using part of it
    best = {name: float(steps[name].sum(skipna=False)) for name in ["rise"] + PIECES}
    best["depth_m"] = float(steps["depth_m"].mean())

    # --- Monte Carlo ---
    # depth: one standard-normal draw per run, turned into a depth on each day of the window
    d5, d50, d95 = depth_fn(lat[:-1], lon[:-1], month_of(t_days[:-1]))
    z = rng.standard_normal(n_mc)[:, None]
    depth = depth_from_z(d5[None, :], d50[None, :], d95[None, :], z)                    # (n_mc, n_days - 1)
    factor = np.clip(1.0 + flux_rel_sigma * rng.standard_normal(n_mc), 0.0, None)        # never flips the sign
    flux_mc = factor * flux_steps(steps["flux_anomaly"].values[None, :], depth).sum(axis=1)

    # positions: shift every daily position by a random error, then redo the normal lookups.
    # (The flux and depth grids are 1 to 2 degrees wide, so a 1 km shift does not change them.)
    lat_mc = lat[None, :] + rng.standard_normal((n_mc, n_days)) * position_sigma_km / KM_PER_DEG
    lon_mc = lon[None, :] + rng.standard_normal((n_mc, n_days)) * position_sigma_km / (KM_PER_DEG * np.cos(np.radians(lat))[None, :])
    t_mc = np.broadcast_to(t_days[None, :], (n_mc, n_days))
    normal_here = normal_fn(lat_mc.ravel(), lon_mc.ravel(), t_mc.ravel()).reshape(n_mc, n_days)
    normal_from_before = normal_fn(lat_mc[:, :-1].ravel(), lon_mc[:, :-1].ravel(), t_mc[:, 1:].ravel()).reshape(n_mc, n_days - 1)
    move_mc = -(normal_here[:, 1:] - normal_from_before).sum(axis=1)

    # end temperatures: an independent error on the start and on the "now" reading
    temp_start = temp[0] + sst_sigma_c * rng.standard_normal(n_mc)
    temp_now = temp[-1] + sst_sigma_c * rng.standard_normal(n_mc)
    rise_mc = (temp_now - normal_here[:, -1]) - (temp_start - normal_here[:, 0])

    best["mc"] = np.column_stack([rise_mc, move_mc, flux_mc, rise_mc - move_mc - flux_mc])
    best["steps"] = steps
    return best


# ---------------------------------------------------------------------------
# The label
# ---------------------------------------------------------------------------

def choose_label(rise, pieces, mc_pieces, direction, margin_frac, stability_min, min_rise_c):
    """Label one window.

    rise: the best-guess total rise dA. pieces: best-guess (movement, flux, residual).
    mc_pieces: (n_mc, 3), the same three pieces in every Monte Carlo run.
    direction: +1 for a warm extreme, -1 for a cold one (everything is mirrored).

    The winner is the piece with the largest contribution in the direction of the extreme.
    It is named only if it leads the second piece by at least margin_frac of |dA| AND it is
    also the winner in at least stability_min of the Monte Carlo runs.
    Returns a dict: winner, margin, win_share, label.
    """
    toward = direction * np.asarray(pieces, dtype=float)
    order = np.argsort(toward)[::-1]
    winner_i = int(order[0])
    margin = float((toward[order[0]] - toward[order[1]]) / abs(rise)) if rise != 0 else np.nan
    mc_winner = np.argmax(direction * np.asarray(mc_pieces, dtype=float), axis=1)
    win_share = float(np.mean(mc_winner == winner_i))
    if not np.isfinite(rise) or not np.all(np.isfinite(toward)):
        label = "unclear (gaps)"
    elif direction * rise < min_rise_c:
        label = "unclear (small rise)"
    elif margin >= margin_frac and win_share >= stability_min:
        label = PIECES[winner_i]
    else:
        label = "unclear"
    return {"winner": PIECES[winner_i], "margin": margin, "win_share": win_share, "label": label}


def relabel(table, margin_frac, stability_min, min_rise_c):
    """Apply the label rule again with other thresholds, from the columns already saved
    (direction-aware rise, margin, win_share, winner). Used for the sensitivity grid only."""
    label = np.where((table["margin"] >= margin_frac) & (table["win_share"] >= stability_min), table["winner"], "unclear")
    label = np.where(table["rise_toward"] < min_rise_c, "unclear (small rise)", label)
    return pd.Series(np.where(table["label"] == "unclear (gaps)", "unclear (gaps)", label), index=table.index)


# ---------------------------------------------------------------------------
# All alarms of a daily table
# ---------------------------------------------------------------------------

def run_budget(daily, alarms, normal_fn, flux_anomaly_fn, depth_fn, settings, seed=0):
    """The budget and label for every alarm and every "now" offset.

    daily: one row per drifter and calendar day (missing days present as NaN rows), with
    columns id, day, lat, lon, sst1_corrected, anomaly, drogue.
    alarms: columns id, kind ("warm"/"cold"), onset_day, flag_day (+ any others, kept).
    settings: dict with max_lookback_days, now_offsets_days, max_gap_days, max_missing_share,
    n_mc, flux_rel_sigma, sst_sigma_c, position_sigma_km, margin_frac, stability_min, min_rise_c.
    Nothing after each "now" day is read: every series is cut at "now" before it is used.
    """
    s = settings
    rng = np.random.default_rng(seed)
    by_drifter = {did: g.sort_values("day").reset_index(drop=True) for did, g in daily.groupby("id")}
    rows = []
    for alarm in alarms.itertuples(index=False):
        g = by_drifter.get(alarm.id)
        direction = 1.0 if alarm.kind == "warm" else -1.0
        for offset in s["now_offsets_days"]:
            row = {**alarm._asdict(), "now_offset_days": offset, "now_day": alarm.flag_day + pd.Timedelta(days=offset)}
            if g is None:
                rows.append({**row, "label": "unclear (gaps)", "reason": "drifter not in the daily table"})
                continue
            first_day = g["day"].iloc[0]
            onset_i, now_i = (alarm.onset_day - first_day).days, (row["now_day"] - first_day).days
            # cut at "now": nothing later than this day is available to anything below
            past = g.iloc[:now_i + 1] if 0 <= now_i < len(g) else g.iloc[:0]
            observed = past["sst1_corrected"].notna().values & past["anomaly"].notna().values
            start_i, reason = find_window_start(direction * past["anomaly"].values, observed, onset_i, now_i,
                                                s["max_lookback_days"], s["max_gap_days"], s["max_missing_share"])
            if start_i is None:
                rows.append({**row, "label": "unclear (gaps)", "reason": reason})
                continue
            w = past.iloc[start_i:]
            obs_w = observed[start_i:]
            lat, lon, temp = fill_window(np.arange(len(w)), obs_w, w["lat"].values, w["lon"].values, w["sst1_corrected"].values)
            t_days = ex.to_days(w["day"].values)
            b = budget_window(lat, lon, t_days, temp, normal_fn, flux_anomaly_fn, depth_fn, s["n_mc"], rng,
                              s["flux_rel_sigma"], s["sst_sigma_c"], s["position_sigma_km"])
            mc = b["mc"]
            row.update({"window_start": w["day"].iloc[0], "window_days": len(w) - 1,
                        "missing_share": float(1 - obs_w.mean()), "drogued_share": float(w["drogue"].astype(float)[obs_w].mean()),
                        "lat_now": float(lat[-1]), "lon_now": float(lon[-1]), "depth_m": b["depth_m"],
                        "rise": b["rise"], "rise_toward": direction * b["rise"]})
            for n, name in enumerate(["rise"] + PIECES):
                if name != "rise":
                    row[name] = b[name]
                row[name + "_p05"], row[name + "_p95"] = (np.nanpercentile(mc[:, n], [5, 95]) if np.isfinite(mc[:, n]).any()
                                                          else (np.nan, np.nan))
            row.update(choose_label(b["rise"], [b[p] for p in PIECES], mc[:, 1:], direction,
                                    s["margin_frac"], s["stability_min"], s["min_rise_c"]))
            row["reason"] = "a lookup returned no value (land or outside the data)" if row["label"] == "unclear (gaps)" else ""
            rows.append(row)
    return pd.DataFrame(rows)


def label_shares(labels):
    """Share of each label, in a fixed order (labels that do not occur are 0)."""
    order = PIECES + ["unclear", "unclear (small rise)", "unclear (gaps)"]
    counts = pd.Series(labels).value_counts()
    return (counts.reindex(order).fillna(0) / max(len(labels), 1)).rename("share")
