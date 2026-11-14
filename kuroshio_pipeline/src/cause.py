"""The cause of an extreme (file 03): split the rise of a drifter's temperature anomaly
into three pieces (movement, heat flux and a residual) and give it a label.

    total rise   dA = A(now) - A(start)                    A = temperature - normal
    movement     M  = -sum_k [ N(x_k+1, t_k+1) - N(x_k, t_k+1) ]
    heat flux    F  =  sum_k Q'_k * dt / (rho * cp * h_k)
    residual     R  = dA - M - F

Time is "days since 1970-01-01" (float), as in src/extremes.py. Every lookup below takes
n query points and returns exactly n values. Longitudes may be stored as -180..180 or
0..360, and a grid may cross the dateline: every lookup first moves the query longitude
onto the grid's own numbering with wrap_lon().
"""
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


def stop(message):
    """Stop with a clear message when a check fails."""
    raise RuntimeError(message)


# ---------------------------------------------------------------------------
# Small date and longitude helpers
# ---------------------------------------------------------------------------

def dates_of(t_days):
    """Days since 1970-01-01 as calendar dates (rounded to whole days)."""
    whole_days = np.round(np.asarray(t_days, dtype=float)).astype("timedelta64[D]")
    return pd.DatetimeIndex(ex.EPOCH + whole_days)


def year_of(t_days):
    """The calendar year of each day, in the same shape as t_days."""
    dates = dates_of(np.ravel(t_days))
    return dates.year.values.reshape(np.shape(t_days))


def month_of(t_days):
    """The calendar month (1 to 12) of each day, in the same shape as t_days."""
    dates = dates_of(np.ravel(t_days))
    return dates.month.values.reshape(np.shape(t_days))


def doy_of(t_days):
    """The day of the year (1 to 366) of each day, in the same shape as t_days."""
    dates = dates_of(np.ravel(t_days))
    return dates.dayofyear.values.reshape(np.shape(t_days))


def wrap_lon(lon, lon0):
    """Move longitudes into the 360-degree range that starts at lon0: [lon0, lon0 + 360).

    With lon0 = a grid's first (western) longitude, a query written as -170 or as 190 lands
    on the same grid position, whatever numbering the grid itself uses."""
    return lon0 + np.mod(np.asarray(lon, dtype=float) - lon0, 360.0)


def same_length(*arrays):
    """The inputs as 1-D arrays of floats; stops if they do not all have the same length n."""
    out = []
    for array in arrays:
        out.append(np.atleast_1d(np.asarray(array, dtype=float)))
    n = len(out[0])
    for array in out:
        if array.ndim != 1 or len(array) != n:
            shapes = []
            for other in out:
                shapes.append(other.shape)
            stop(f"lookup inputs must be 1-D and the same length, got {shapes}")
    return out


class LonLatGrid:
    """A regular grid whose longitudes run west to east (they may wrap once past 180 or 360)."""

    def __init__(self, lat, lon):
        lat = np.asarray(lat, dtype=float)
        lon = np.asarray(lon, dtype=float)
        self.lat_order = np.argsort(lat)
        self.lat = lat[self.lat_order]
        # longitudes increasing, starting at the first one
        self.lon = wrap_lon(lon, lon[0])
        if not np.all(np.diff(self.lon) > 0):
            stop("grid longitudes must run west to east")

    def sort_lat(self, field):
        """Reorder a (..., nlat, nlon) field so latitude is ascending."""
        return field[..., self.lat_order, :]

    def corners(self, lat, lon):
        """For n points: the 4 surrounding grid cells and the bilinear weights.

        Points outside the grid take the value at the nearest edge."""
        lon = wrap_lon(lon, self.lon[0])
        lower_row, upper_row, lat_weight = ex._edge_weights(self.lat, lat)
        left_column, right_column, lon_weight = ex._edge_weights(self.lon, lon)
        return lower_row, upper_row, lat_weight, left_column, right_column, lon_weight

    def nearest(self, lat, lon):
        """For n points: the row and column of the nearest grid cell."""
        lower_row, upper_row, lat_weight, left_column, right_column, lon_weight = self.corners(lat, lon)
        rows = np.where(lat_weight > 0.5, upper_row, lower_row)
        columns = np.where(lon_weight > 0.5, right_column, left_column)
        return rows, columns


# ---------------------------------------------------------------------------
# Lookups: each takes n points and returns n values
# ---------------------------------------------------------------------------

class YearlyNormal:
    """The normal N(lat, lon, day), looked up in the fit of the day's own calendar year.

    File 02 refits the normal every study year on the years before it. A day in a year with
    no fit gives NaN."""

    def __init__(self, years, lat, lon, coef_by_year, n_harm, trend, t_ref):
        """coef_by_year: array (n_years, n_coef, nlat, nlon), one fit per entry of `years`."""
        self.lon0 = float(np.asarray(lon)[0])
        self.fits = {}
        for n, year in enumerate(years):
            self.fits[int(year)] = ex.GriddedNormal(lat, lon, coef_by_year[n], n_harm, trend, t_ref)

    def __call__(self, lat, lon, t_days):
        lat, lon, t_days = same_length(lat, lon, t_days)
        lon = wrap_lon(lon, self.lon0)
        out = np.full(len(lat), np.nan)
        year = year_of(t_days)
        # each year's points are looked up in that year's fit
        for y in np.unique(year):
            if int(y) in self.fits:
                in_year = year == y
                out[in_year] = self.fits[int(y)](lat[in_year], lon[in_year], t_days[in_year])
        return out


class DailyField:
    """A daily gridded field (time, nlat, nlon), e.g. the NCEP heat flux.

    Bilinear in space, the exact calendar day in time (a day that is not in the file gives NaN)."""

    def __init__(self, t_days_axis, lat, lon, cube):
        self.lon0 = float(np.asarray(lon)[0])
        self.lookup = ex.GriddedDaily(t_days_axis, lat, lon, cube)

    def __call__(self, lat, lon, t_days):
        lat, lon, t_days = same_length(lat, lon, t_days)
        return self.lookup(lat, wrap_lon(lon, self.lon0), t_days)


class YearDoyField:
    """A day-of-year climatology that is different for each year (year, 366, nlat, nlon).

    E.g. the flux climatology built only from the years before each year. Bilinear in space;
    the day's own calendar year and day of year pick the slice. An unknown year gives NaN."""

    def __init__(self, years, lat, lon, cube):
        if cube.shape[:2] != (len(years), 366):
            stop(f"expected a (n_years, 366, nlat, nlon) cube, got {cube.shape}")
        self.years = np.asarray(years, dtype=int)
        self.grid = LonLatGrid(lat, lon)
        self.cube = self.grid.sort_lat(cube)

    def __call__(self, lat, lon, t_days):
        lat, lon, t_days = same_length(lat, lon, t_days)
        year = year_of(t_days)
        day = doy_of(t_days) - 1
        # the position of each day's year in the cube (a year that is not there is marked unknown)
        y = np.clip(np.searchsorted(self.years, year), 0, len(self.years) - 1)
        known = self.years[y] == year
        i0, i1, wy, j0, j1, wx = self.grid.corners(lat, lon)
        # index year, day, lat and lon together, point by point (n values, never n x n)
        value = ((1 - wy) * (1 - wx) * self.cube[y, day, i0, j0] + (1 - wy) * wx * self.cube[y, day, i0, j1] +
                 wy * (1 - wx) * self.cube[y, day, i1, j0] + wy * wx * self.cube[y, day, i1, j1])
        return np.where(known, value, np.nan)


class MixedLayerDepth:
    """Monthly mixed-layer depth climatology: the 5th, 50th and 95th percentile depth (m) of
    the nearest grid cell for the given calendar month (1..12)."""

    def __init__(self, lat, lon, depth_5, depth_50, depth_95):
        """Each depth array is (12, nlat, nlon), month 1 (January) first."""
        self.grid = LonLatGrid(lat, lon)
        self.cubes = []
        for depth in (depth_5, depth_50, depth_95):
            cube = self.grid.sort_lat(np.asarray(depth, dtype=float))
            if cube.shape[0] != 12:
                stop("the depth arrays must have the 12 months first")
            self.cubes.append(cube)

    def __call__(self, lat, lon, month):
        lat, lon, month = same_length(lat, lon, month)
        rows, columns = self.grid.nearest(lat, lon)
        month_index = month.astype(int) - 1
        depth_5 = self.cubes[0][month_index, rows, columns]
        depth_50 = self.cubes[1][month_index, rows, columns]
        depth_95 = self.cubes[2][month_index, rows, columns]
        return depth_5, depth_50, depth_95


class ConstantDepth:
    """The same depth range everywhere and in every month (the fixed-range sensitivity run and
    the planted-data test)."""

    def __init__(self, depth_5, depth_50, depth_95):
        self.depth_5 = float(depth_5)
        self.depth_50 = float(depth_50)
        self.depth_95 = float(depth_95)

    def __call__(self, lat, lon, month):
        lat, lon, month = same_length(lat, lon, month)
        n = len(lat)
        return np.full(n, self.depth_5), np.full(n, self.depth_50), np.full(n, self.depth_95)


def fill_small_holes(field, passes):
    """Fill empty (NaN) cells of a (..., nlat, nlon) field with the mean of the filled cells
    among their 8 neighbours, `passes` times. Returns (filled field, number of cells filled)."""
    field = np.array(field, dtype=float)
    nlat, nlon = field.shape[-2:]
    n_filled = 0
    for _ in range(passes):
        # pad the two grid axes with one row/column of NaN, so every cell has 8 neighbours
        padding = [(0, 0)] * (field.ndim - 2) + [(1, 1), (1, 1)]
        padded = np.pad(field, padding, constant_values=np.nan)
        neighbour_list = []
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                if (di, dj) != (0, 0):
                    neighbour_list.append(padded[..., 1 + di:1 + di + nlat, 1 + dj:1 + dj + nlon])
        neighbours = np.stack(neighbour_list)
        # the mean of the neighbours that have a value
        count = np.isfinite(neighbours).sum(axis=0)
        mean = np.nansum(neighbours, axis=0) / np.maximum(count, 1)
        fill = np.isnan(field) & (count > 0)
        field[fill] = mean[fill]
        n_filled += int(fill.sum())
    return field, n_filled


def depth_from_z(depth_5, depth_50, depth_95, z):
    """A depth for a standard-normal draw z: z = 0 gives the median, z = -1.645 the 5th
    percentile and z = +1.645 the 95th.

    The two halves are stretched separately (on a log scale), because mixed-layer depths have a
    long deep tail."""
    below = np.log(depth_50) - np.log(depth_5)
    above = np.log(depth_95) - np.log(depth_50)
    # below the median, stretch by the 5th-to-median distance; above it, by the median-to-95th one
    stretch = np.where(z < 0, below, above)
    return np.exp(np.log(depth_50) + z * stretch / 1.645)


# ---------------------------------------------------------------------------
# Day-of-year climatology from the years before each year (causal)
# ---------------------------------------------------------------------------

def circular_window_sum(cube, half_window):
    """Sum along axis 1 (day of year, circular) over each day's +/- half_window neighbours."""
    total = 0
    for shift in range(-half_window, half_window + 1):
        total = total + np.roll(cube, shift, axis=1)
    return total


def expanding_doy_climatology(values, dates, first_year, target_years, half_window, smooth):
    """Day-of-year mean of a daily field, separately for each target year Y, using only the
    years first_year .. Y-1.

    values: (time, nlat, nlon); dates: the day of each row. For each day of year the mean is
    over that day and its +/- half_window neighbours (all years pooled), then the 366-day
    curve is smoothed with a circular moving average of `smooth` days.
    Returns (len(target_years), 366, nlat, nlon); a target year with no earlier year is NaN.
    """
    dates = pd.DatetimeIndex(dates)
    years = dates.year.values
    doy = dates.dayofyear.values
    all_years = np.arange(first_year, max(target_years))
    shape = (len(all_years), 366) + values.shape[1:]
    sums = np.zeros(shape)
    counts = np.zeros(shape)
    has_value = np.isfinite(values)
    # the sum and the number of values of each year and day of year
    for n, year in enumerate(all_years):
        rows = np.where(years == year)[0]
        sums[n, doy[rows] - 1] = np.where(has_value[rows], values[rows], 0.0)
        counts[n, doy[rows] - 1] = has_value[rows]
    # running totals over the years: entry n holds the years first_year .. all_years[n]
    sums = np.cumsum(sums, axis=0)
    counts = np.cumsum(counts, axis=0)

    out = np.full((len(target_years), 366) + values.shape[1:], np.nan)
    for n, target_year in enumerate(target_years):
        last = target_year - 1 - first_year           # position of year Y-1 in all_years
        if last < 0:
            continue
        window_sum = circular_window_sum(sums[last][None], half_window)[0]
        window_count = circular_window_sum(counts[last][None], half_window)[0]
        mean = np.where(window_count > 0, window_sum / np.maximum(window_count, 1), np.nan)
        # circular moving average of `smooth` days
        out[n] = circular_window_sum(mean[None], smooth // 2)[0] / (2 * (smooth // 2) + 1)
    return out


# ---------------------------------------------------------------------------
# The window: from the start of the build-up to "now"
# ---------------------------------------------------------------------------

def usable_days(observed, max_gap):
    """A day is usable if it has a reading, or sits in a gap of at most max_gap days with a
    reading on both sides (such a gap is filled by linear interpolation)."""
    observed = np.asarray(observed, dtype=bool)
    usable = observed.copy()
    reading_days = np.where(observed)[0]
    for before, after in zip(reading_days[:-1], reading_days[1:]):
        if 1 < after - before <= max_gap + 1:
            usable[before + 1:after] = True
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
    # nothing after "now" is kept
    anom_toward = np.asarray(anom_toward, dtype=float)[:now_i + 1]
    observed = np.asarray(observed, dtype=bool)[:now_i + 1]
    if now_i < 0 or now_i >= len(observed) or not observed[now_i]:
        return None, "no reading on the 'now' day"

    # the first day of the unbroken stretch of usable days that ends at "now"
    not_usable = np.where(~usable_days(observed, max_gap_days))[0]
    if len(not_usable) > 0:
        stretch_start = not_usable[-1] + 1
    else:
        stretch_start = 0

    # the days with a reading that may start the window
    first = max(stretch_start, onset_i - max_lookback_days)
    candidates = []
    for i in range(first, onset_i):
        if observed[i] and np.isfinite(anom_toward[i]):
            candidates.append(i)
    if onset_i < stretch_start or len(candidates) == 0:
        if onset_i <= stretch_start:
            return None, "a gap longer than allowed between the build-up and 'now'"
        return None, "no reading before the onset"

    # the candidate with the lowest anomaly (the earliest one if several tie)
    start_i = candidates[0]
    for i in candidates:
        if anom_toward[i] < anom_toward[start_i]:
            start_i = i

    missing_share = 1.0 - observed[start_i:now_i + 1].mean()
    if missing_share > max_missing_share:
        return None, f"{missing_share:.0%} of the window's days have no reading"
    return start_i, None


def fill_window(day_index, observed, lat, lon, temp):
    """Linear interpolation over the days without a reading inside one window.

    The window starts and ends on days with a reading. Longitude is unwrapped first so a track
    that crosses the dateline is interpolated the short way round."""
    observed = np.asarray(observed, dtype=bool)
    every_day = np.asarray(day_index, dtype=float)
    reading_days = every_day[observed]
    lon_unwrapped = np.degrees(np.unwrap(np.radians(np.asarray(lon, dtype=float)[observed])))
    lat_filled = np.interp(every_day, reading_days, np.asarray(lat, dtype=float)[observed])
    lon_filled = np.interp(every_day, reading_days, lon_unwrapped)
    temp_filled = np.interp(every_day, reading_days, np.asarray(temp, dtype=float)[observed])
    return lat_filled, lon_filled, temp_filled


# ---------------------------------------------------------------------------
# The three pieces
# ---------------------------------------------------------------------------

def movement_steps(normal_fn, lat, lon, t_days):
    """The movement piece for each day-to-day step of one track (n days -> n-1 values).

    Minus the change of the normal between yesterday's and today's position, both taken on
    today's date. Moving to a place with a cooler normal gives a positive value."""
    lat, lon, t_days = same_length(lat, lon, t_days)
    normal_today_here = normal_fn(lat[1:], lon[1:], t_days[1:])
    normal_today_at_yesterdays_place = normal_fn(lat[:-1], lon[:-1], t_days[1:])
    return -(normal_today_here - normal_today_at_yesterdays_place)


def flux_steps(flux_anomaly, depth_m):
    """Temperature change (deg C) of a mixed layer of depth_m metres from one day of a heat
    flux anomaly (W/m^2, positive into the ocean). A positive flux anomaly warms."""
    return np.asarray(flux_anomaly, dtype=float) * SECONDS_PER_DAY / (RHO * CP * np.asarray(depth_m, dtype=float))


def daily_pieces(lat, lon, t_days, temp, normal_fn, flux_anomaly_fn, depth_fn):
    """The budget for each day-to-day step of one track (n days -> n-1 rows), best guess only.

    Step k goes from day k to day k+1 and uses the flux and depth of day k."""
    lat, lon, t_days, temp = same_length(lat, lon, t_days, temp)
    anomaly = temp - normal_fn(lat, lon, t_days)
    move = movement_steps(normal_fn, lat, lon, t_days)
    flux_anomaly = flux_anomaly_fn(lat[:-1], lon[:-1], t_days[:-1])
    depth_50 = depth_fn(lat[:-1], lon[:-1], month_of(t_days[:-1]))[1]
    flux = flux_steps(flux_anomaly, depth_50)
    rise = np.diff(anomaly)
    return pd.DataFrame({"rise": rise, "movement": move, "flux": flux, "residual": rise - move - flux,
                         "flux_anomaly": flux_anomaly, "depth_m": depth_50})


def daily_steps_table(daily, normal_fn, flux_anomaly_fn, depth_fn):
    """The best-guess budget for every day-to-day step in a daily drifter table.

    One row for each pair of consecutive calendar days on which the same drifter has a reading,
    dated by the first of the two days. Used for the quiet-day check and for the daily movement
    piece in the before-event comparison."""
    table = daily.sort_values(["id", "day"]).reset_index(drop=True)
    next_day = table.groupby("id")[["day", "lat", "lon", "sst1_corrected"]].shift(-1)
    # a step needs a reading today and tomorrow, one calendar day apart
    has_today = table["sst1_corrected"].notna()
    has_tomorrow = next_day["sst1_corrected"].notna()
    one_day_apart = (next_day["day"] - table["day"]).dt.days == 1
    ok = (has_today & has_tomorrow & one_day_apart).values

    lat0 = table.loc[ok, "lat"].values
    lon0 = table.loc[ok, "lon"].values
    temp0 = table.loc[ok, "sst1_corrected"].values
    lat1 = next_day.loc[ok, "lat"].values
    lon1 = next_day.loc[ok, "lon"].values
    temp1 = next_day.loc[ok, "sst1_corrected"].values
    t0 = ex.to_days(table.loc[ok, "day"].values)
    t1 = ex.to_days(next_day.loc[ok, "day"].values)

    normal_start = normal_fn(lat0, lon0, t0)
    normal_end = normal_fn(lat1, lon1, t1)
    rise = (temp1 - normal_end) - (temp0 - normal_start)
    move = -(normal_end - normal_fn(lat0, lon0, t1))
    flux_anomaly = flux_anomaly_fn(lat0, lon0, t0)
    flux = flux_steps(flux_anomaly, depth_fn(lat0, lon0, month_of(t0))[1])

    out = table.loc[ok, ["id", "day", "lat", "lon"]].reset_index(drop=True)
    out["km_moved"] = ex.haversine_km(lat0, lon0, lat1, lon1)
    out["rise"] = rise
    out["movement"] = move
    out["flux"] = flux
    out["residual"] = rise - move - flux
    out["flux_anomaly"] = flux_anomaly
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
    lat, lon, t_days, temp = same_length(lat, lon, t_days, temp)
    n_days = len(lat)
    steps = daily_pieces(lat, lon, t_days, temp, normal_fn, flux_anomaly_fn, depth_fn)
    # added up WITHOUT skipping missing values: one step with no value (e.g. a normal on land) makes
    # the whole piece NaN, so the window is labelled "unclear (gaps)" instead of using part of it
    best = {}
    for name in ["rise"] + PIECES:
        best[name] = float(steps[name].sum(skipna=False))
    best["depth_m"] = float(steps["depth_m"].mean())

    # The Monte Carlo runs are worked out for all runs at once (arrays with one row per run),
    # because a loop over 300 runs per window would be far too slow.

    # depth: one standard-normal draw per run, turned into a depth on each day of the window
    depth_5, depth_50, depth_95 = depth_fn(lat[:-1], lon[:-1], month_of(t_days[:-1]))
    z = rng.standard_normal(n_mc)[:, None]
    depth = depth_from_z(depth_5[None, :], depth_50[None, :], depth_95[None, :], z)       # (n_mc, n_days - 1)
    # a factor on the flux, never below 0 so it never flips the sign
    factor = np.clip(1.0 + flux_rel_sigma * rng.standard_normal(n_mc), 0.0, None)
    flux_mc = factor * flux_steps(steps["flux_anomaly"].values[None, :], depth).sum(axis=1)

    # positions: shift every daily position by a random error, then redo the normal lookups.
    # (The flux and depth grids are 1 to 2 degrees wide, so a 1 km shift does not change them.)
    km_per_deg_lon = KM_PER_DEG * np.cos(np.radians(lat))[None, :]
    lat_mc = lat[None, :] + rng.standard_normal((n_mc, n_days)) * position_sigma_km / KM_PER_DEG
    lon_mc = lon[None, :] + rng.standard_normal((n_mc, n_days)) * position_sigma_km / km_per_deg_lon
    t_mc = np.broadcast_to(t_days[None, :], (n_mc, n_days))
    normal_here = normal_fn(lat_mc.ravel(), lon_mc.ravel(), t_mc.ravel()).reshape(n_mc, n_days)
    normal_from_before = normal_fn(lat_mc[:, :-1].ravel(), lon_mc[:, :-1].ravel(), t_mc[:, 1:].ravel()).reshape(n_mc, n_days - 1)
    move_mc = -(normal_here[:, 1:] - normal_from_before).sum(axis=1)

    # end temperatures: an independent error on the start and on the "now" reading
    temp_start = temp[0] + sst_sigma_c * rng.standard_normal(n_mc)
    temp_now = temp[-1] + sst_sigma_c * rng.standard_normal(n_mc)
    rise_mc = (temp_now - normal_here[:, -1]) - (temp_start - normal_here[:, 0])

    best["mc"] = np.column_stack([rise_mc, move_mc, flux_mc, rise_mc - move_mc - flux_mc])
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
    if rise != 0:
        margin = float((toward[order[0]] - toward[order[1]]) / abs(rise))
    else:
        margin = np.nan
    # the share of the Monte Carlo runs in which the same piece wins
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
    named = (table["margin"] >= margin_frac) & (table["win_share"] >= stability_min)
    label = np.where(named, table["winner"], "unclear")
    label = np.where(table["rise_toward"] < min_rise_c, "unclear (small rise)", label)
    label = np.where(table["label"] == "unclear (gaps)", "unclear (gaps)", label)
    return pd.Series(label, index=table.index)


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
    days_of_drifter = {}
    for drifter_id, drifter_days in daily.groupby("id"):
        days_of_drifter[drifter_id] = drifter_days.sort_values("day").reset_index(drop=True)

    rows = []
    for alarm in alarms.itertuples(index=False):
        drifter_days = days_of_drifter.get(alarm.id)
        if alarm.kind == "warm":
            direction = 1.0
        else:
            direction = -1.0
        for offset in s["now_offsets_days"]:
            row = alarm._asdict()
            row["now_offset_days"] = offset
            row["now_day"] = alarm.flag_day + pd.Timedelta(days=offset)
            if drifter_days is None:
                row["label"] = "unclear (gaps)"
                row["reason"] = "drifter not in the daily table"
                rows.append(row)
                continue

            first_day = drifter_days["day"].iloc[0]
            onset_i = (alarm.onset_day - first_day).days
            now_i = (row["now_day"] - first_day).days
            # cut at "now": nothing later than this day is available to anything below
            if 0 <= now_i < len(drifter_days):
                past = drifter_days.iloc[:now_i + 1]
            else:
                past = drifter_days.iloc[:0]
            observed = past["sst1_corrected"].notna().values & past["anomaly"].notna().values
            start_i, reason = find_window_start(direction * past["anomaly"].values, observed, onset_i, now_i,
                                                s["max_lookback_days"], s["max_gap_days"], s["max_missing_share"])
            if start_i is None:
                row["label"] = "unclear (gaps)"
                row["reason"] = reason
                rows.append(row)
                continue

            window = past.iloc[start_i:]
            observed_in_window = observed[start_i:]
            lat, lon, temp = fill_window(np.arange(len(window)), observed_in_window, window["lat"].values,
                                         window["lon"].values, window["sst1_corrected"].values)
            t_days = ex.to_days(window["day"].values)
            budget = budget_window(lat, lon, t_days, temp, normal_fn, flux_anomaly_fn, depth_fn, s["n_mc"], rng,
                                   s["flux_rel_sigma"], s["sst_sigma_c"], s["position_sigma_km"])
            mc = budget["mc"]
            row["window_start"] = window["day"].iloc[0]
            row["window_days"] = len(window) - 1
            row["missing_share"] = float(1 - observed_in_window.mean())
            row["drogued_share"] = float(window["drogue"].astype(float)[observed_in_window].mean())
            row["lat_now"] = float(lat[-1])
            row["lon_now"] = float(lon[-1])
            row["depth_m"] = budget["depth_m"]
            row["rise"] = budget["rise"]
            row["rise_toward"] = direction * budget["rise"]
            # each piece's best guess and the 5th-95th range of the Monte Carlo runs
            for n, name in enumerate(["rise"] + PIECES):
                if name != "rise":
                    row[name] = budget[name]
                if np.isfinite(mc[:, n]).any():
                    row[name + "_p05"], row[name + "_p95"] = np.nanpercentile(mc[:, n], [5, 95])
                else:
                    row[name + "_p05"], row[name + "_p95"] = np.nan, np.nan

            best_pieces = []
            for name in PIECES:
                best_pieces.append(budget[name])
            row.update(choose_label(budget["rise"], best_pieces, mc[:, 1:], direction,
                                    s["margin_frac"], s["stability_min"], s["min_rise_c"]))
            if row["label"] == "unclear (gaps)":
                row["reason"] = "a lookup returned no value (land or outside the data)"
            else:
                row["reason"] = ""
            rows.append(row)
    return pd.DataFrame(rows)


def label_shares(labels):
    """Share of each label, in a fixed order (labels that do not occur are 0)."""
    order = PIECES + ["unclear", "unclear (small rise)", "unclear (gaps)"]
    counts = pd.Series(labels).value_counts()
    return (counts.reindex(order).fillna(0) / max(len(labels), 1)).rename("share")


# ---------------------------------------------------------------------------
# A field read along a drifter's own track (the before-event comparison)
# ---------------------------------------------------------------------------

def positions_on_days(reading_days, lat, lon, wanted_days, max_gap_days):
    """The drifter's position on each wanted day: its reading on that day, or a straight line between the
    readings on both sides of a gap of at most max_gap_days. NaN on a day in a longer gap or outside the record.

    reading_days, lat, lon: the days with a reading (days since 1970-01-01). Longitude is unwrapped first, so a
    track that crosses the dateline is interpolated the short way round."""
    reading_days = np.asarray(reading_days, dtype=float)
    order = np.argsort(reading_days)
    reading_days = reading_days[order]
    reading_lat = np.asarray(lat, dtype=float)[order]
    reading_lon = np.degrees(np.unwrap(np.radians(np.asarray(lon, dtype=float)[order])))
    wanted_days = np.asarray(wanted_days, dtype=float)
    out_lat = np.full(len(wanted_days), np.nan)
    out_lon = np.full(len(wanted_days), np.nan)
    n_readings = len(reading_days)
    if n_readings == 0:
        return out_lat, out_lon

    # the first reading on or after each wanted day
    after = np.searchsorted(reading_days, wanted_days, "left")
    for k, day in enumerate(wanted_days):
        i = after[k]
        if i < n_readings and reading_days[i] == day:
            out_lat[k] = reading_lat[i]
            out_lon[k] = reading_lon[i]
        elif 0 < i < n_readings and reading_days[i] - reading_days[i - 1] <= max_gap_days + 1:
            # a short gap: the share of the way from the reading before to the reading after
            share = (day - reading_days[i - 1]) / (reading_days[i] - reading_days[i - 1])
            out_lat[k] = reading_lat[i - 1] + share * (reading_lat[i] - reading_lat[i - 1])
            out_lon[k] = reading_lon[i - 1] + share * (reading_lon[i] - reading_lon[i - 1])
    return out_lat, out_lon


def values_along_track(field_fn, lat, lon, t_days):
    """A lookup (such as the flux anomaly) at each position and day; NaN where the position is missing."""
    lat, lon, t_days = same_length(lat, lon, t_days)
    values = np.full(len(lat), np.nan)
    has_position = np.isfinite(lat) & np.isfinite(lon)
    if has_position.any():
        values[has_position] = field_fn(lat[has_position], lon[has_position], t_days[has_position])
    return values


# ---------------------------------------------------------------------------
# Matched or false alarm, and intervals on the label shares
# ---------------------------------------------------------------------------

def matched_events(alarms, events, positions, match_km, year_groups):
    """True for each alarm that has a satellite event of the same kind within match_km (file 02's rule for a
    false alarm, ex.false_alarms, turned round), False for a false alarm.

    As in file 02, each year group is worked out with the alarms, events and drifter positions of its own years
    only. alarms: id, kind, flag_day. events: kind, start, end, lat, lon. positions: id, day, lat, lon.
    year_groups: a list of (first_year, last_year). An alarm in none of the year groups gets False."""
    matched = np.zeros(len(alarms), dtype=bool)
    alarm_year = alarms["flag_day"].dt.year.values
    event_year = events["start"].dt.year.values
    position_year = positions["day"].dt.year.values
    for first_year, last_year in year_groups:
        in_group = (alarm_year >= first_year) & (alarm_year <= last_year)
        if not in_group.any():
            continue
        group_events = events[(event_year >= first_year) & (event_year <= last_year)]
        group_positions = positions[(position_year >= first_year) & (position_year <= last_year)]
        marked = ex.false_alarms(alarms[in_group], group_events, group_positions, match_km)
        matched[in_group] = ~marked["false_alarm"].values.astype(bool)
    return matched


class LabelShare:
    """The share of one label in a table with one row per drifter: the label's count over all rows (column n).

    Used as the statistic of ex.bootstrap_by_drifter, which resamples whole drifters."""

    def __init__(self, label):
        self.label = label

    def __call__(self, per_drifter):
        return per_drifter[self.label].sum() / per_drifter["n"].sum()


def label_share_intervals(table, labels, n_boot, seed):
    """For each label: the 95% interval of its share in the table (one row per alarm, with id and label), from
    n_boot resamples of whole drifters. Returns a dict with <label>_lo and <label>_hi."""
    counts = pd.crosstab(table["id"], table["label"]).reindex(columns=labels, fill_value=0)
    counts["n"] = counts[labels].sum(axis=1)
    intervals = {}
    for label in labels:
        point, low, high = ex.bootstrap_by_drifter(counts, LabelShare(label), n_boot=n_boot, seed=seed)
        intervals[label + "_lo"] = low
        intervals[label + "_hi"] = high
    return intervals


# ---------------------------------------------------------------------------
# Quiet-day test: the mean day-to-day pieces by season
# ---------------------------------------------------------------------------

SEASON_NAMES = ["DJF", "MAM", "JJA", "SON"]


def quiet_day_table(steps, tolerance):
    """The mean movement, flux and residual of the day-to-day steps for each season (DJF, MAM, JJA, SON).

    steps: a table like daily_steps_table's (day, movement, flux, residual), already cut to the quiet days.
    Columns: season, quiet_days, movement, flux, residual, largest_abs (the largest of the three means in size)
    and within_tolerance (largest_abs at most tolerance). A season with no steps has missing means."""
    season_of_step = []
    for month in steps["day"].dt.month:
        season_of_step.append(SEASON_NAMES[month % 12 // 3])
    with_season = steps[PIECES].copy()
    with_season["season"] = season_of_step
    means = with_season.groupby("season")[PIECES].mean().reindex(SEASON_NAMES)
    counts = with_season.groupby("season").size().reindex(SEASON_NAMES, fill_value=0)
    rows = []
    for season in SEASON_NAMES:
        row = {"season": season, "quiet_days": int(counts[season])}
        for piece in PIECES:
            row[piece] = means.loc[season, piece]
        row["largest_abs"] = max(abs(row["movement"]), abs(row["flux"]), abs(row["residual"]))
        row["within_tolerance"] = bool(row["largest_abs"] <= tolerance)
        rows.append(row)
    return pd.DataFrame(rows)
