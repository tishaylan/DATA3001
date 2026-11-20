"""A small made-up ocean where the cause of every temperature change is known.

Used ONLY to check the cause method (tests/ and notebooks/03b_validate_cause.ipynb). It is
never used in the real analysis.

The ocean has
  - an analytic normal N(lat, lon, day): cooler to the north, a sharp front along a wavy
    line, and a seasonal cycle;
  - a daily heat flux on a coarse grid: a seasonal cycle plus anomalies that last a few days;
  - drifters carried by a jet along the front plus random eddy motion.
Each drifter's temperature anomaly A changes from one day to the next by three planted
pieces, which are saved:
    movement  = -[N(new place, new day) - N(old place, new day)]   (the water keeps its temperature)
    flux      = flux anomaly * one day / (rho * cp * true depth)
    mixing    = a pull back toward zero + random noise + occasional several-day bursts
so A(k+1) = A(k) + movement + flux + mixing, and "mixing" is the true residual.
"""
from dataclasses import dataclass

import numpy as np
import pandas as pd

from . import cause as ca
from . import extremes as ex

DEFAULTS = dict(
    box=dict(lat_min=28.0, lat_max=40.0, lon_min=130.0, lon_max=150.0),
    first_year=2001, last_year=2012,          # the flux exists for all these years
    first_drifter_year=2007,                  # drifters only in the later years, so a climatology can be built first
    n_drifters=150, max_track_days=200,
    # the normal
    mean_temp_c=20.0, north_cooling_c_per_deg=0.5, front_jump_c=1.5, front_width_deg=0.7,
    front_lat=35.0, front_wave_deg=0.8, front_wave_length_deg=10.0, season_amp_c=4.0, season_peak_doy=235,
    # the flux
    flux_grid_deg=2.0, flux_season_mean_wm2=-60.0, flux_season_amp_wm2=180.0, flux_season_peak_doy=172,
    flux_anom_std_wm2=100.0, flux_anom_memory=0.9,
    # the currents (degrees per day)
    jet_speed_deg_day=0.45, jet_width_deg=0.8, eddy_speed_deg_day=0.12, eddy_memory=0.7,
    # the mixing term
    relax_days=12.0, mix_noise_c=0.06, burst_chance_per_day=0.01, burst_size_c_per_day=0.15, burst_days=(4, 9),
    # the measurements
    sst_noise_c=0.05, missing_day_share=0.03,
    # the detector
    warm_percentile=90, cold_percentile=10, run_length=2, dip_days=2,
)

PLANTED = ["true_movement", "true_flux", "true_mixing"]


@dataclass
class SyntheticOcean:
    settings: dict
    true_depth_m: float
    daily: pd.DataFrame          # id, day, lat, lon, sst1_corrected, drogue, true_anomaly (missing days are NaN rows)
    steps: pd.DataFrame          # id, day (first day of the step), true_movement, true_flux, true_mixing
    flux_dates: pd.DatetimeIndex
    flux_lat: np.ndarray
    flux_lon: np.ndarray
    flux_cube: np.ndarray        # (time, nlat, nlon) total flux, W/m^2, positive into the ocean
    flux_anom_cube: np.ndarray   # the true anomaly part of it

    def normal(self, lat, lon, t_days):
        return analytic_normal(lat, lon, t_days, self.settings)


def front_lat(lon, s):
    """The latitude of the wavy front at each longitude."""
    return s["front_lat"] + s["front_wave_deg"] * np.sin(2 * np.pi * (lon - s["box"]["lon_min"]) / s["front_wave_length_deg"])


def analytic_normal(lat, lon, t_days, s):
    """The made-up normal: n points in, n values out."""
    lat = np.asarray(lat, dtype=float)
    lon = np.asarray(lon, dtype=float)
    t_days = np.asarray(t_days, dtype=float)
    front = front_lat(lon, s)
    season = np.cos(2 * np.pi * (t_days - s["season_peak_doy"]) / ex.YEAR_DAYS)
    return (s["mean_temp_c"] - s["north_cooling_c_per_deg"] * (lat - s["front_lat"])
            - s["front_jump_c"] * np.tanh((lat - front) / s["front_width_deg"]) + s["season_amp_c"] * season)


def smooth_noise(rng, shape):
    """Random noise on the flux grid, smoothed over each cell's 3 x 3 neighbourhood (standard deviation about 1)."""
    white = rng.standard_normal(shape)
    padded = np.pad(white, 1, mode="edge")
    total = 0
    for di in (-1, 0, 1):
        for dj in (-1, 0, 1):
            total = total + padded[1 + di:1 + di + shape[0], 1 + dj:1 + dj + shape[1]]
    # nine neighbours summed and divided by 3
    return total / 3.0


def make_ocean(seed=0, true_depth_m=30.0, **overrides):
    """Build the ocean. The same seed gives the same tracks and the same flux for any true
    depth, so scenarios with different depths are directly comparable."""
    s = dict(DEFAULTS)
    s.update(overrides)
    box = s["box"]
    rng_flux = np.random.default_rng([seed, 0])
    rng_track = np.random.default_rng([seed, 1])
    rng_temp = np.random.default_rng([seed, 2])

    # ---- the flux: seasonal cycle + anomalies with a few days of memory, smooth in space ----
    dates = pd.date_range(f"{s['first_year']}-01-01", f"{s['last_year']}-12-31", freq="D")
    flux_lat = np.arange(box["lat_min"] - 2, box["lat_max"] + 2.01, s["flux_grid_deg"])
    flux_lon = np.arange(box["lon_min"] - 2, box["lon_max"] + 2.01, s["flux_grid_deg"])
    shape = (len(flux_lat), len(flux_lon))
    memory = s["flux_anom_memory"]
    anom = np.zeros((len(dates),) + shape)
    anom[0] = smooth_noise(rng_flux, shape)
    for k in range(1, len(dates)):
        anom[k] = memory * anom[k - 1] + np.sqrt(1 - memory ** 2) * smooth_noise(rng_flux, shape)
    anom *= s["flux_anom_std_wm2"]
    seasonal = s["flux_season_mean_wm2"] + s["flux_season_amp_wm2"] * np.cos(2 * np.pi * (dates.dayofyear.values - s["flux_season_peak_doy"]) / 365.25)
    flux_cube = seasonal[:, None, None] + anom
    t_axis = ex.to_days(dates.values)
    true_flux_anom = ca.DailyField(t_axis, flux_lat, flux_lon, anom)

    # ---- the drifters ----
    start_lo = ex.to_days(np.array([f"{s['first_drifter_year']}-01-01"], dtype="datetime64[D]"))[0]
    start_hi = t_axis[-1] - s["max_track_days"]
    daily_parts = []
    step_parts = []
    for drifter_id in range(1, s["n_drifters"] + 1):
        n = s["max_track_days"]
        t = rng_track.integers(start_lo, start_hi) + np.arange(n, dtype=float)
        lat = np.empty(n)
        lon = np.empty(n)
        lat[0] = rng_track.uniform(box["lat_min"] + 1, box["lat_max"] - 1)
        lon[0] = rng_track.uniform(box["lon_min"] + 1, box["lon_max"] - 6)
        eddy = rng_track.standard_normal(2) * s["eddy_speed_deg_day"]
        for k in range(1, n):
            # a jet flowing east along the wavy front, plus eddy motion with some memory
            jet = s["jet_speed_deg_day"] / np.cosh((lat[k - 1] - front_lat(lon[k - 1], s)) / s["jet_width_deg"]) ** 2
            slope = (front_lat(lon[k - 1] + 0.01, s) - front_lat(lon[k - 1], s)) / 0.01
            eddy = s["eddy_memory"] * eddy + np.sqrt(1 - s["eddy_memory"] ** 2) * rng_track.standard_normal(2) * s["eddy_speed_deg_day"]
            lon[k] = lon[k - 1] + jet + eddy[0]
            lat[k] = lat[k - 1] + jet * slope + eddy[1]
        # the track ends when the drifter leaves the box
        inside = (lat >= box["lat_min"]) & (lat <= box["lat_max"]) & (lon >= box["lon_min"]) & (lon <= box["lon_max"])
        if not inside.all():
            n = int(np.argmin(inside))
        if n < 20:
            continue
        lat = lat[:n]
        lon = lon[:n]
        t = t[:n]

        # ---- the temperature: three planted pieces every day ----
        move = -(analytic_normal(lat[1:], lon[1:], t[1:], s) - analytic_normal(lat[:-1], lon[:-1], t[1:], s))
        flux = ca.flux_steps(true_flux_anom(lat[:-1], lon[:-1], t[:-1]), true_depth_m)
        # bursts: on a few random days, a push up or down that lasts several days
        burst = np.zeros(n - 1)
        for k in np.where(rng_temp.random(n - 1) < s["burst_chance_per_day"])[0]:
            burst_length = rng_temp.integers(*s["burst_days"])
            burst_sign = rng_temp.choice([-1.0, 1.0])
            burst[k:k + burst_length] += burst_sign * s["burst_size_c_per_day"]
        noise = rng_temp.standard_normal(n - 1) * s["mix_noise_c"]
        anomaly = np.empty(n)
        mix = np.empty(n - 1)
        anomaly[0] = rng_temp.normal(0, 0.4)
        for k in range(n - 1):
            mix[k] = -anomaly[k] / s["relax_days"] + noise[k] + burst[k]
            anomaly[k + 1] = anomaly[k] + move[k] + flux[k] + mix[k]

        day = pd.DatetimeIndex(ex.EPOCH + t.astype("timedelta64[D]"))
        temp = analytic_normal(lat, lon, t, s) + anomaly + rng_temp.standard_normal(n) * s["sst_noise_c"]
        table = pd.DataFrame({"id": drifter_id, "day": day, "lat": lat, "lon": lon, "sst1_corrected": temp, "drogue": 1.0,
                              "true_anomaly": anomaly})
        # a few days without a reading (never the first or the last day)
        missing = rng_temp.random(n) < s["missing_day_share"]
        missing[[0, -1]] = False
        table.loc[missing, ["lat", "lon", "sst1_corrected"]] = np.nan
        daily_parts.append(table)
        step_parts.append(pd.DataFrame({"id": drifter_id, "day": day[:-1], "true_movement": move, "true_flux": flux,
                                        "true_mixing": mix}))

    return SyntheticOcean(s, float(true_depth_m), pd.concat(daily_parts, ignore_index=True), pd.concat(step_parts, ignore_index=True),
                          dates, flux_lat, flux_lon, flux_cube, anom)


class ShiftedNormal:
    """The ocean's normal as the method sees it: shift_days late (0 = the true normal)."""

    def __init__(self, ocean, shift_days):
        self.ocean = ocean
        self.shift_days = shift_days

    def __call__(self, lat, lon, t_days):
        return self.ocean.normal(lat, lon, np.asarray(t_days, dtype=float) - self.shift_days)


class FluxAnomaly:
    """The flux product minus its climatology, as the method sees it."""

    def __init__(self, flux_field, climatology_field):
        self.flux_field = flux_field
        self.climatology_field = climatology_field

    def __call__(self, lat, lon, t_days):
        return self.flux_field(lat, lon, t_days) - self.climatology_field(lat, lon, t_days)


def method_inputs(ocean, flux_scale=1.0, flux_noise_wm2=0.0, normal_shift_days=0.0, depth_range_m=(10.0, 30.0, 60.0), seed=0):
    """What the cause method is given: the daily table with ITS OWN anomaly, the alarms found
    from that anomaly, and the three lookups. The method never sees the planted pieces.

    flux_scale: the flux product is this many times the true flux (0.5 = 50% too weak).
    flux_noise_wm2: extra day-to-day random error added to the flux product.
    normal_shift_days: the method's normal is this many days late.
    depth_range_m: the 5th / 50th / 95th percentile mixed-layer depth the method assumes.
    """
    s = ocean.settings
    rng = np.random.default_rng([seed, 99])
    normal_fn = ShiftedNormal(ocean, normal_shift_days)

    # the flux product, and its climatology from the earlier years only (same code as on real data)
    product = flux_scale * ocean.flux_cube + flux_noise_wm2 * rng.standard_normal(ocean.flux_cube.shape)
    years = list(range(s["first_drifter_year"], s["last_year"] + 1))
    climatology = ca.expanding_doy_climatology(product, ocean.flux_dates, s["first_year"], years, 5, 31)
    t_axis = ex.to_days(ocean.flux_dates.values)
    flux_field = ca.DailyField(t_axis, ocean.flux_lat, ocean.flux_lon, product)
    climatology_field = ca.YearDoyField(years, ocean.flux_lat, ocean.flux_lon, climatology)
    flux_anomaly_fn = FluxAnomaly(flux_field, climatology_field)
    depth_fn = ca.ConstantDepth(*depth_range_m)

    # the method's own anomaly, on the days with a reading
    daily = ocean.daily.copy()
    has = daily["sst1_corrected"].notna().values
    daily["anomaly"] = np.nan
    daily.loc[has, "anomaly"] = daily.loc[has, "sst1_corrected"].values - normal_fn(
        daily.loc[has, "lat"].values, daily.loc[has, "lon"].values, ex.to_days(daily.loc[has, "day"].values))

    # alarms: a fixed threshold at the chosen percentiles of the anomaly, then file 02's live detector
    warm_line = np.nanpercentile(daily["anomaly"], s["warm_percentile"])
    cold_line = np.nanpercentile(daily["anomaly"], s["cold_percentile"])
    k = s["run_length"]
    sides = [("warm", daily["anomaly"] > warm_line, daily["anomaly"]),
             ("cold", daily["anomaly"] < cold_line, -daily["anomaly"])]
    alarm_parts = []
    active_parts = []
    for kind, above, magnitude in sides:
        table = pd.DataFrame({"id": daily["id"], "day": daily["day"], "above": np.where(daily["anomaly"].notna(), above, np.nan),
                              "anomaly": magnitude, "severity": np.nan})
        result = table[["id", "day"]].merge(ex.live_detect(table, [k], max_dip_days=s["dip_days"]), on=["id", "day"])
        rang = result[result[f"flag_{k}"]]
        alarm_parts.append(pd.DataFrame({"id": rang["id"].values, "kind": kind, "flag_day": rang["day"].values,
                                         "onset_day": rang["day"].values - pd.Timedelta(days=k - 1)}))
        on_days = result.loc[result[f"active_{k}"], ["id", "day"]].copy()
        on_days["kind"] = kind
        active_parts.append(on_days)
    daily["quiet"] = daily["anomaly"].between(cold_line, warm_line)
    return dict(daily=daily, alarms=pd.concat(alarm_parts, ignore_index=True), active_days=pd.concat(active_parts, ignore_index=True),
                normal_fn=normal_fn, flux_anomaly_fn=flux_anomaly_fn, depth_fn=depth_fn)


def add_planted_pieces(ocean, budget):
    """Add the planted (true) pieces of each window to a budget table: the sums of the true
    daily movement, flux and mixing from the window's start day to the day before "now"."""
    steps = ocean.steps.sort_values(["id", "day"])
    # each drifter's running totals, dated the day after the step: the total up to (not including) that day
    cumulative = steps.copy()
    for name in PLANTED:
        cumulative[name] = steps.groupby("id")[name].cumsum()
    cumulative["day"] = cumulative["day"] + pd.Timedelta(days=1)

    out = budget.copy()
    for name in PLANTED:
        lookup = cumulative.set_index(["id", "day"])[name]
        at_now = pd.MultiIndex.from_arrays([out["id"], out["now_day"]]).map(lookup.get)
        at_start = pd.MultiIndex.from_arrays([out["id"], out["window_start"]]).map(lookup.get)
        # a window starting on the drifter's first day has no running total yet: that is 0
        out[name] = np.asarray(at_now, dtype=float) - np.nan_to_num(np.asarray(at_start, dtype=float), nan=0.0)
        out.loc[out["window_start"].isna(), name] = np.nan

    # the planted biggest piece in the direction of the extreme
    direction = np.where(out["kind"] == "warm", 1.0, -1.0)
    truth = direction[:, None] * out[PLANTED].values
    winner = np.array(ca.PIECES)[np.argmax(np.nan_to_num(truth, nan=-np.inf), axis=1)]
    out["true_winner"] = np.where(np.isfinite(truth).all(axis=1), winner, None)
    return out


def score_budget(budget):
    """The numbers that say whether the method worked, for a budget table that has the
    planted pieces (see add_planted_pieces)."""
    used = budget[budget["rise"].notna() & budget["true_winner"].notna()]
    named = used[used["label"].isin(ca.PIECES)]
    out = {"windows": len(used)}
    if len(named) > 0:
        out["named_wrong"] = float((named["label"] != named["true_winner"]).mean())
        out["named_right"] = float((named["label"] == named["true_winner"]).mean())
    else:
        out["named_wrong"] = np.nan
        out["named_right"] = np.nan
    out["share_named"] = len(named) / max(len(used), 1)
    if len(used) > 0:
        out["share_unclear"] = float(used["label"].str.startswith("unclear").mean())
    else:
        out["share_unclear"] = np.nan

    # each recovered piece against its planted piece: correlation and how often the 5th-95th range covers it
    for piece, truth in [("movement", "true_movement"), ("flux", "true_flux"), ("residual", "true_mixing")]:
        if len(used) > 2:
            out[f"corr_{piece}"] = float(np.corrcoef(used[piece], used[truth])[0, 1])
        else:
            out[f"corr_{piece}"] = np.nan
        if len(used) > 0:
            inside = (used[piece + "_p05"] <= used[truth]) & (used[truth] <= used[piece + "_p95"])
            out[f"cover_{piece}"] = float(inside.mean())
        else:
            out[f"cover_{piece}"] = np.nan
    return out
