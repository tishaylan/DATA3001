"""Seasonal normal, thresholds, and extreme-event detection for sea surface temperature.

Time is "days since 1970-01-01" (a float) everywhere, so the seasonal cycle runs on smoothly
across the new year. Longitudes may cross the dateline (see shift_lon_above).
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd

EPOCH = np.datetime64("1970-01-01", "D")
YEAR_DAYS = 365.2425
EARTH_RADIUS_KM = 6371.0


def to_days(times) -> np.ndarray:
    """Dates as days since 1970-01-01 (float)."""
    dates = np.asarray(times, dtype="datetime64[D]")
    return (dates - EPOCH).astype(float)


def shift_lon_above(lon, lon_min):
    """Add 360 to every longitude below lon_min, so a range that crosses the dateline
    becomes an ordinary increasing range (for example 170, 175, -175 -> 170, 175, 185)."""
    lon = np.asarray(lon, dtype=float)
    return np.where(lon < lon_min, lon + 360, lon)


# ---------------------------------------------------------------------------
# Harmonic normal
# ---------------------------------------------------------------------------

def harmonic_design(t_days, n_harm: int, trend: bool, t_ref: float = 0.0) -> np.ndarray:
    """The columns of the fit: a constant, an optional linear trend, and n_harm yearly cosine/sine pairs."""
    t = np.asarray(t_days, dtype=float)
    angle = 2 * np.pi * t / YEAR_DAYS
    columns = [np.ones_like(t)]
    if trend:
        columns.append((t - t_ref) / YEAR_DAYS)
    for k in range(1, n_harm + 1):
        columns.append(np.cos(k * angle))
        columns.append(np.sin(k * angle))
    return np.column_stack(columns)


def fit_harmonic_grid(sst: np.ndarray, t_days, n_harm: int, trend: bool, t_ref: float = 0.0) -> np.ndarray:
    """Least-squares harmonic fit for every grid cell of sst (time, lat, lon); returns (coefficients, lat, lon).

    NaN is allowed (land, missing days). A cell with fewer than 3 points per coefficient stays NaN."""
    design = harmonic_design(t_days, n_harm, trend, t_ref)
    n_coefficients = design.shape[1]
    n_times, n_lat, n_lon = sst.shape
    values = sst.reshape(n_times, -1)       # one column per grid cell
    coefficients = np.full((n_coefficients, values.shape[1]), np.nan)

    # cells with no missing values: all fitted in one call (fast)
    complete = np.isfinite(values).all(axis=0)
    if complete.any():
        coefficients[:, complete] = np.linalg.lstsq(design, values[:, complete], rcond=None)[0]

    # cells with some missing values: one fit each, on their own valid days
    for cell in np.where(~complete)[0]:
        valid = np.isfinite(values[:, cell])
        if valid.sum() >= 3 * n_coefficients:
            coefficients[:, cell] = np.linalg.lstsq(design[valid], values[valid, cell], rcond=None)[0]
    return coefficients.reshape(n_coefficients, n_lat, n_lon)


def eval_harmonic_grid(coef: np.ndarray, t_days, n_harm: int, trend: bool, t_ref: float = 0.0) -> np.ndarray:
    """The fitted normal on the grid: coef (coefficients, lat, lon) -> (time, lat, lon)."""
    design = harmonic_design(t_days, n_harm, trend, t_ref)
    # for every time and cell: the sum of design value x coefficient
    return np.tensordot(design, coef, axes=(1, 0))


# ---------------------------------------------------------------------------
# Bilinear interpolation on a regular grid (works across the dateline)
# ---------------------------------------------------------------------------

def _edge_weights(axis: np.ndarray, v: np.ndarray):
    """For each value v: the two neighbouring positions on the sorted axis, and how far v is towards the upper one (0 to 1).

    Values outside the axis are moved to its nearest end."""
    v = np.clip(v, axis[0], axis[-1])
    upper = np.searchsorted(axis, v, side="right")
    upper = np.clip(upper, 1, len(axis) - 1)
    lower = upper - 1
    spacing = axis[upper] - axis[lower]
    spacing = np.where(spacing == 0, 1, spacing)
    weight = (v - axis[lower]) / spacing
    return lower, upper, weight


def _blend(f00, f01, f10, f11, wy, wx):
    """Bilinear mix of the four corner values (rows = latitude, columns = longitude)."""
    return (1 - wy) * (1 - wx) * f00 + (1 - wy) * wx * f01 + wy * (1 - wx) * f10 + wy * wx * f11


def _blend_on_day(cube, day_index, lower_row, upper_row, left_column, right_column, lat_weight, lon_weight):
    """Bilinear value for each point on its own day of a (days, lat, lon) cube: n points give n values."""
    return _blend(cube[day_index, lower_row, left_column], cube[day_index, lower_row, right_column],
                  cube[day_index, upper_row, left_column], cube[day_index, upper_row, right_column],
                  lat_weight, lon_weight)


class Grid:
    """A regular lat/lon grid that interpolates a (..., lat, lon) array to any points."""

    def __init__(self, lat, lon):
        lat = np.asarray(lat, dtype=float)
        lon = np.asarray(lon, dtype=float)
        self._lat_order = np.argsort(lat)
        self.lat = lat[self._lat_order]
        # longitudes come west to east and may wrap past 180 (e.g. 170, 175, -175):
        # shift them into one increasing range before sorting
        lon_shifted = shift_lon_above(lon, lon[0])
        self._lon_order = np.argsort(lon_shifted)
        self.lon = lon_shifted[self._lon_order]

    def reorder(self, field: np.ndarray) -> np.ndarray:
        """Sort a (..., lat, lon) field the same way as the grid."""
        field = field[..., self._lat_order, :]
        field = field[..., :, self._lon_order]
        return field

    def bilinear(self, field: np.ndarray, lat, lon) -> np.ndarray:
        """Interpolate a sorted field (..., lat, lon) to n points (1-D lat, lon); returns (..., n)."""
        lat = np.asarray(lat, dtype=float)
        lon = shift_lon_above(np.asarray(lon, dtype=float), self.lon[0])
        lower_row, upper_row, lat_weight = _edge_weights(self.lat, lat)
        left_column, right_column, lon_weight = _edge_weights(self.lon, lon)
        return _blend(field[..., lower_row, left_column], field[..., lower_row, right_column],
                      field[..., upper_row, left_column], field[..., upper_row, right_column], lat_weight, lon_weight)


class GriddedNormal:
    """The seasonal normal at any place and time: normal(lat, lon, t_days).

    The harmonic coefficients are interpolated in space, then evaluated at the time."""

    def __init__(self, lat, lon, coef: np.ndarray, n_harm: int, trend: bool, t_ref: float = 0.0):
        self.grid = Grid(lat, lon)
        self.coef = self.grid.reorder(coef)
        self.n_harm = n_harm
        self.trend = trend
        self.t_ref = t_ref

    def __call__(self, lat, lon, t_days):
        # lat, lon and t_days may be arrays or single numbers: give them all the same shape
        lat, lon, t_days = np.broadcast_arrays(np.asarray(lat, float), np.asarray(lon, float), np.asarray(t_days, float))
        shape = lat.shape
        coef_at_points = self.grid.bilinear(self.coef, lat.ravel(), lon.ravel())        # (coefficients, n)
        design = harmonic_design(t_days.ravel(), self.n_harm, self.trend, self.t_ref)    # (n, coefficients)
        # one dot product per point: row n of the design with column n of coef_at_points
        values = np.einsum("nc,cn->n", design, coef_at_points)
        return values.reshape(shape)


class GriddedThreshold:
    """A threshold cube by day of year (366, lat, lon): interpolated in space and between
    the two neighbouring days of year. threshold(lat, lon, doy) gives one value per point."""

    def __init__(self, lat, lon, cube: np.ndarray):
        self.grid = Grid(lat, lon)
        self.cube = self.grid.reorder(cube)

    def __call__(self, lat, lon, doy):
        lat = np.asarray(lat, dtype=float)
        lon = shift_lon_above(np.asarray(lon, dtype=float), self.grid.lon[0])
        doy = np.asarray(doy, dtype=float)

        # the two days of year around each doy (366 is followed by day 1), and how far between them it is
        whole_day = np.floor(doy).astype(int)
        fraction = doy - whole_day
        day_before = (whole_day - 1) % 366
        day_after = (day_before + 1) % 366

        lower_row, upper_row, lat_weight = _edge_weights(self.grid.lat, lat)
        left_column, right_column, lon_weight = _edge_weights(self.grid.lon, lon)
        value_before = _blend_on_day(self.cube, day_before, lower_row, upper_row, left_column, right_column, lat_weight, lon_weight)
        value_after = _blend_on_day(self.cube, day_after, lower_row, upper_row, left_column, right_column, lat_weight, lon_weight)
        return value_before * (1 - fraction) + value_after * fraction


class GriddedDaily:
    """A daily field (time, lat, lon), e.g. the satellite SST: interpolated in space, on the exact day.

    field(lat, lon, t_days) gives NaN for a day that is not in the file."""

    def __init__(self, t_days_axis, lat, lon, cube: np.ndarray):
        self.t_days = np.round(np.asarray(t_days_axis, dtype=float))
        if not np.all(np.diff(self.t_days) > 0):
            raise ValueError("the time axis must be sorted, with one row per day and no repeats")
        self.grid = Grid(lat, lon)
        self.cube = self.grid.reorder(cube)

    def __call__(self, lat, lon, t_days):
        lat = np.asarray(lat, dtype=float)
        lon = shift_lon_above(np.asarray(lon, dtype=float), self.grid.lon[0])

        # look each day up by its date: the file can miss days, so a row number is not safe
        wanted_day = np.round(np.asarray(t_days, dtype=float))
        row = np.searchsorted(self.t_days, wanted_day)
        row = np.clip(row, 0, len(self.t_days) - 1)
        day_found = self.t_days[row] == wanted_day

        lower_row, upper_row, lat_weight = _edge_weights(self.grid.lat, lat)
        left_column, right_column, lon_weight = _edge_weights(self.grid.lon, lon)
        value = _blend_on_day(self.cube, row, lower_row, upper_row, left_column, right_column, lat_weight, lon_weight)
        return np.where(day_found, value, np.nan)


def cell_index(lon, lat, lon_min, lat_min, lon_max, lat_max):
    """The 1-degree grid cell (ci, cj) of each point, in a box that may cross the dateline (same as notebook 01)."""
    lon_width = round(shift_lon_above(lon_max, lon_min) - lon_min)
    if lon_width == 0:
        lon_width = 360
    lat_width = round(lat_max - lat_min)
    lon_shifted = shift_lon_above(lon, lon_min)
    ci = np.floor(lon_shifted - lon_min).clip(0, lon_width - 1).astype(int)
    cj = np.floor(np.asarray(lat, dtype=float) - lat_min).clip(0, lat_width - 1).astype(int)
    return ci, cj


def haversine_km(lat1, lon1, lat2, lon2):
    """Great-circle distance in km between points."""
    lat1 = np.radians(np.asarray(lat1, dtype=float))
    lon1 = np.radians(np.asarray(lon1, dtype=float))
    lat2 = np.radians(np.asarray(lat2, dtype=float))
    lon2 = np.radians(np.asarray(lon2, dtype=float))
    half_chord = np.sin((lat2 - lat1) / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2) ** 2
    return 2 * EARTH_RADIUS_KM * np.arcsin(np.clip(np.sqrt(half_chord), 0, 1))


def doy_percentile(anom: np.ndarray, doy, q, half_window: int, smooth: int) -> np.ndarray:
    """Percentile q of the anomalies for each day of year, smoothed.

    anom: (time, lat, lon). For each day of year 1..366, the anomalies within +/- half_window
    days (all years together) give percentile q; the 366 values are then smoothed with a circular
    moving average of `smooth` days. q can be one number -> (366, lat, lon), or a list ->
    (len(q), 366, lat, lon); a list is much faster than one call per percentile."""
    doy = np.asarray(doy, dtype=int)
    percentiles = np.atleast_1d(np.asarray(q, dtype=float))
    n_times = anom.shape[0]
    values = anom.reshape(n_times, -1)          # one column per grid cell
    # skip land cells (never any data): they stay NaN, and skipping them is most of the speed
    sea = np.isfinite(values).any(axis=0)
    sea_values = values[:, sea]
    result = np.full((len(percentiles), 366, values.shape[1]), np.nan)

    for day in range(1, 367):
        # the days of year within the window around this day, counted round the year end
        distance = np.abs(((doy - day + 183) % 366) - 183)
        in_window = distance <= half_window
        if in_window.sum() < 5:
            continue
        sample = sea_values[in_window]
        # np.percentile is much faster than np.nanpercentile, so use it for the cells with no gaps
        no_gaps = np.isfinite(sample).all(axis=0)
        day_result = np.full((len(percentiles), sample.shape[1]), np.nan)
        if no_gaps.any():
            day_result[:, no_gaps] = np.percentile(sample[:, no_gaps], percentiles, axis=0)
        if (~no_gaps).any():
            day_result[:, ~no_gaps] = np.nanpercentile(sample[:, ~no_gaps], percentiles, axis=0)
        result[:, day - 1, sea] = day_result
    result = result.reshape((len(percentiles), 366) + anom.shape[1:])

    if smooth > 1:
        # circular moving average, one percentile at a time on the (366, lat, lon) grid
        # (another array shape would add in another order and change the last digit)
        half = smooth // 2
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)   # land cells: mean of all-NaN
            for p in range(len(percentiles)):
                # add the last days of the year before day 1, and the first days after day 366
                padded = np.concatenate([result[p, -half:], result[p], result[p, :half]], axis=0)
                smoothed_days = []
                for day_index in range(366):
                    smoothed_days.append(np.nanmean(padded[day_index:day_index + smooth], axis=0))
                result[p] = np.stack(smoothed_days)

    if np.ndim(q) == 0:
        return result[0]
    return result


# ---------------------------------------------------------------------------
# Reference events (the satellite "answer key": may look ahead)
# ---------------------------------------------------------------------------

def detect_runs_1d(above: np.ndarray, min_days: int, max_gap: int) -> list[tuple[int, int]]:
    """Runs of True in `above`, joined across gaps of up to max_gap days, kept if at least min_days long.

    Returns (start_index, end_index) pairs, both inclusive."""
    above = np.asarray(above, dtype=bool)

    # 1. the plain runs of consecutive True
    runs = []
    i = 0
    n = len(above)
    while i < n:
        if above[i]:
            j = i
            while j + 1 < n and above[j + 1]:
                j += 1
            runs.append([i, j])
            i = j + 1
        else:
            i += 1

    # 2. join runs separated by a short gap
    merged = []
    for start, end in runs:
        if merged and start - merged[-1][1] - 1 <= max_gap:
            merged[-1][1] = end
        else:
            merged.append([start, end])

    # 3. keep the long ones
    long_runs = []
    for start, end in merged:
        if end - start + 1 >= min_days:
            long_runs.append((start, end))
    return long_runs


# ---------------------------------------------------------------------------
# Severity
# ---------------------------------------------------------------------------

def severity_category(anomaly: np.ndarray, threshold_gap: np.ndarray) -> np.ndarray:
    """How many multiples of the threshold gap (normal to threshold, positive) the anomaly reaches.

    1 (1-2x), 2 (2-3x), 3 (3-4x), 4 (4x or more); NaN below 1x or where the gap is not positive."""
    gap = np.where(threshold_gap > 0, threshold_gap, np.nan)
    ratio = np.abs(anomaly) / gap
    category = np.full(np.shape(ratio), np.nan)
    category[ratio >= 1] = 1
    category[ratio >= 2] = 2
    category[ratio >= 3] = 3
    category[ratio >= 4] = 4
    return category


# ---------------------------------------------------------------------------
# Live detection on drifters (uses only past days)
# ---------------------------------------------------------------------------

def live_detect_one(above: np.ndarray, anomaly: np.ndarray, severity: np.ndarray, run_lengths,
                    max_dip_days: int = 2, max_missing_days: int = 2):
    """Track one drifter's runs day by day, using only past days.

    For each run length k:
      - before the alarm rings, a day below the line breaks the run;
      - up to max_missing_days days in a row with no data neither count nor break the run;
      - once the alarm has rung, it stays on through up to `max_dip_days` days in a row that are
        not past the line (below it, or no data), without ringing again. A longer dip ends it.
        This is the same joining rule as the satellite answer key (detect_runs_1d).

    Inputs, one value per calendar day (a day with no data has above=NaN):
      above: True/False/NaN; anomaly, severity: values on days with data.
    Returns a DataFrame, one row per day: run_length, peak_so_far, severity_so_far, and per k
      flag_k (True on the day the alarm rings) and active_k (True on every day it is on).
    """
    n = len(above)
    run_length = np.zeros(n, dtype=int)
    peak_so_far = np.full(n, np.nan)
    severity_so_far = np.full(n, np.nan)
    flags = {}
    active = {}
    alarm_on = {}
    for k in run_lengths:
        flags[k] = np.zeros(n, dtype=bool)
        active[k] = np.zeros(n, dtype=bool)
        alarm_on[k] = False

    run = 0                 # days past the line in the current run
    missing_in_a_row = 0    # days in a row with no data
    peak = np.nan
    highest_severity = np.nan
    not_past_line = 0       # days in a row not past the line (below it, or no data)

    for i in range(n):
        day_is_past_line = (not pd.isna(above[i])) and above[i]
        if day_is_past_line:
            not_past_line = 0
        else:
            not_past_line += 1

        # a dip that is too long ends every alarm that is on
        if not_past_line > max_dip_days:
            for k in run_lengths:
                alarm_on[k] = False

        if pd.isna(above[i]):
            # no data: a short gap keeps the run, a longer one ends it
            missing_in_a_row += 1
            if missing_in_a_row > max_missing_days:
                run = 0
                peak = np.nan
                highest_severity = np.nan
        elif above[i]:
            # past the line: the run grows
            missing_in_a_row = 0
            run += 1
            if np.isnan(peak):
                peak = anomaly[i]
            else:
                peak = max(peak, anomaly[i])
            if np.isnan(highest_severity):
                highest_severity = severity[i]
            else:
                highest_severity = max(highest_severity, severity[i])
        else:
            # below the line: the run ends
            run = 0
            missing_in_a_row = 0
            peak = np.nan
            highest_severity = np.nan

        run_length[i] = run
        peak_so_far[i] = peak
        severity_so_far[i] = highest_severity
        for k in run_lengths:
            # the alarm rings on the day the run reaches k, unless it is already on
            if run == k and not alarm_on[k]:
                flags[k][i] = True
                alarm_on[k] = True
            active[k][i] = alarm_on[k]

    out = pd.DataFrame({"run_length": run_length, "peak_so_far": peak_so_far, "severity_so_far": severity_so_far})
    for k in run_lengths:
        out[f"flag_{k}"] = flags[k]
        out[f"active_{k}"] = active[k]
    return out


def live_detect(daily: pd.DataFrame, run_lengths, max_dip_days: int = 2) -> pd.DataFrame:
    """live_detect_one for every drifter.

    `daily` needs columns id, day, above, anomaly, severity, with one row per calendar day
    (a day with no data is a row with above=NaN, not a missing row)."""
    parts = []
    for drifter_id, drifter_days in daily.groupby("id", sort=False):
        drifter_days = drifter_days.sort_values("day").reset_index(drop=True)
        result = live_detect_one(drifter_days["above"].values, drifter_days["anomaly"].values,
                                 drifter_days["severity"].values, run_lengths, max_dip_days)
        result.insert(0, "id", drifter_id)
        result["day"] = drifter_days["day"].values
        parts.append(result)
    if not parts:
        return pd.DataFrame()
    return pd.concat(parts, ignore_index=True)


# ---------------------------------------------------------------------------
# Scoring the drifter alarms against the satellite events
# ---------------------------------------------------------------------------

def _add_positions(table, day_column, positions):
    """Add each row's drifter position (lat, lon) on its day, sorted by that day (NaN if no position that day)."""
    one_per_day = positions.drop_duplicates(["id", "day"])[["id", "day", "lat", "lon"]]
    with_positions = table.merge(one_per_day, left_on=["id", day_column], right_on=["id", "day"], how="left")
    return with_positions.sort_values(day_column)


def _first_day_after(days, start):
    """Whole days from start to the earliest of days."""
    return float(np.floor((days.min() - start) / np.timedelta64(1, "D")))


def match_events_to_flags(satellite_events: pd.DataFrame, flags: pd.DataFrame, positions: pd.DataFrame,
                          match_km: float, active_days: pd.DataFrame | None = None) -> pd.DataFrame:
    """For each satellite event: was a drifter near it, and did a drifter alarm catch it?

    Adds these columns:
      covered         a drifter was within match_km of the event's cell on some day of the event
      detected        strict rule (lower bound): an alarm of the same kind rang on a day of the
                      event while that drifter was within match_km (its position on that day)
      delay_days      first such ring day minus the event start, in days (NaN if not detected)
      detected_loose  looser rule, for comparison: a drifter that was near at some point rang on
                      any day of the event, wherever it was by then
    If active_days is given (id, kind, flag_day: one row per drifter-day an alarm is on), also
    the headline rule:
      detected_active    an alarm of the same kind was on, on a day of the event, while that
                         drifter was within match_km
      delay_days_active  first such day minus the event start (0 if already on; NaN if not detected)

    satellite_events: start, end, kind, lat, lon (the event's cell centre)
    flags: id, kind, onset_day, flag_day
    positions: id, day, lat, lon (one row per drifter-day)
    """
    # Everything is sorted by day once, so each event can jump straight to the rows of its own
    # days (np.searchsorted) instead of looking through every row: this is what keeps it fast.
    sorted_positions = positions.sort_values("day")
    position_day = sorted_positions["day"].values
    position_id = sorted_positions["id"].values
    position_lat = sorted_positions["lat"].values
    position_lon = sorted_positions["lon"].values

    rung = _add_positions(flags, "flag_day", positions)
    rung_day = rung["flag_day"].values
    rung_id = rung["id"].values
    rung_kind = rung["kind"].values
    rung_lat = rung["lat"].values.astype(float)
    rung_lon = rung["lon"].values.astype(float)

    if active_days is not None:
        on = _add_positions(active_days, "flag_day", positions)
        on_day = on["flag_day"].values
        on_kind = on["kind"].values
        on_lat = on["lat"].values.astype(float)
        on_lon = on["lon"].values.astype(float)

    covered = []
    detected = []
    delay = []
    detected_loose = []
    detected_active = []
    delay_active = []
    for event in satellite_events.itertuples():
        start = np.datetime64(event.start)
        end = np.datetime64(event.end)

        # drifters near the event on a day of the event
        first, last = np.searchsorted(position_day, start, "left"), np.searchsorted(position_day, end, "right")
        distance = haversine_km(position_lat[first:last], position_lon[first:last], event.lat, event.lon)
        nearby_ids = position_id[first:last][distance <= match_km]
        covered.append(len(nearby_ids) > 0)

        # alarms of the same kind that rang on a day of the event
        first, last = np.searchsorted(rung_day, start, "left"), np.searchsorted(rung_day, end, "right")
        same_kind = rung_kind[first:last] == event.kind
        from_nearby_drifter = np.isin(rung_id[first:last], nearby_ids)
        detected_loose.append(bool((same_kind & from_nearby_drifter).any()))
        # ... and rang while their drifter was near (a missing position counts as not near)
        with np.errstate(invalid="ignore"):
            near_when_rung = haversine_km(rung_lat[first:last], rung_lon[first:last], event.lat, event.lon) <= match_km
        caught = same_kind & near_when_rung
        detected.append(bool(caught.any()))
        if caught.any():
            delay.append(_first_day_after(rung_day[first:last][caught], start))
        else:
            delay.append(np.nan)

        # alarms of the same kind that were on, on a day of the event, while their drifter was near
        if active_days is not None:
            first, last = np.searchsorted(on_day, start, "left"), np.searchsorted(on_day, end, "right")
            with np.errstate(invalid="ignore"):
                near_when_on = haversine_km(on_lat[first:last], on_lon[first:last], event.lat, event.lon) <= match_km
            caught_on = (on_kind[first:last] == event.kind) & near_when_on
            detected_active.append(bool(caught_on.any()))
            if caught_on.any():
                delay_active.append(_first_day_after(on_day[first:last][caught_on], start))
            else:
                delay_active.append(np.nan)

    out = satellite_events.copy()
    out["covered"] = covered
    out["detected"] = detected
    out["delay_days"] = delay
    out["detected_loose"] = detected_loose
    if active_days is not None:
        out["detected_active"] = detected_active
        out["delay_days_active"] = delay_active
    return out


def event_drifter_severity(satellite_events: pd.DataFrame, alarm_days: pd.DataFrame, match_km: float) -> np.ndarray:
    """For each satellite event, the drifter's severity: the highest `severity` on the days of the event
    when an alarm of the same kind was on within match_km of the event's cell (NaN if none).

    satellite_events: start, end, kind, lat, lon
    alarm_days: one row per drifter-day an alarm is on: day, kind, lat, lon, severity
    Returns one value per event, in the same order."""
    # sorted by day, so each event jumps straight to its own days (fast)
    sorted_days = alarm_days.sort_values("day")
    alarm_day = sorted_days["day"].values
    alarm_kind = sorted_days["kind"].values
    alarm_lat = sorted_days["lat"].values.astype(float)
    alarm_lon = sorted_days["lon"].values.astype(float)
    alarm_severity = sorted_days["severity"].values.astype(float)

    out = np.full(len(satellite_events), np.nan)
    for n, event in enumerate(satellite_events.itertuples()):
        first = np.searchsorted(alarm_day, np.datetime64(event.start), "left")
        last = np.searchsorted(alarm_day, np.datetime64(event.end), "right")
        with np.errstate(invalid="ignore"):
            near = haversine_km(alarm_lat[first:last], alarm_lon[first:last], event.lat, event.lon) <= match_km
        on_this_event = (alarm_kind[first:last] == event.kind) & near
        severities = alarm_severity[first:last][on_this_event]
        if np.isfinite(severities).any():
            out[n] = np.nanmax(severities)
    return out


def alarm_event_links(flags: pd.DataFrame, satellite_events: pd.DataFrame, positions: pd.DataFrame,
                      match_km: float, window_days: int = 3) -> pd.DataFrame:
    """Link each alarm to the satellite events it belongs to: events of the same kind that are on
    (within +/- window_days of the alarm day) at a cell within match_km of the drifter's position
    on the alarm day.

    Returns one row per (alarm, event) pair: alarm_row and event_row are row numbers (0, 1, 2, ...)
    in flags and in satellite_events as they were given. An alarm with no event, or with no drifter
    position on its day, has no row."""
    # each alarm's drifter position on its day (NaN if none), keeping the alarms' own order
    one_per_day = positions.drop_duplicates(["id", "day"])[["id", "day", "lat", "lon"]]
    alarm_positions = flags[["id", "flag_day", "kind"]].merge(one_per_day, left_on=["id", "flag_day"],
                                                              right_on=["id", "day"], how="left")

    # Events sorted by start: an event that is on between lo and hi starts between
    # (lo - the longest event) and hi, so each alarm only looks at that slice (fast).
    event_row_numbers = np.arange(len(satellite_events))
    order = np.argsort(satellite_events["start"].values, kind="stable")
    event_row_numbers = event_row_numbers[order]
    event_start = satellite_events["start"].values[order]
    event_end = satellite_events["end"].values[order]
    event_kind = satellite_events["kind"].values[order]
    event_lat = satellite_events["lat"].values[order]
    event_lon = satellite_events["lon"].values[order]
    if len(satellite_events) > 0:
        longest = (event_end - event_start).max()
    else:
        longest = np.timedelta64(0, "D")
    window = np.timedelta64(window_days, "D")

    alarm_rows = []
    event_rows = []
    for alarm_row, alarm in enumerate(alarm_positions.itertuples()):
        if np.isnan(alarm.lat):
            continue
        alarm_day = np.datetime64(alarm.flag_day)
        lo = alarm_day - window
        hi = alarm_day + window
        first = np.searchsorted(event_start, lo - longest, "left")
        last = np.searchsorted(event_start, hi, "right")
        candidate = (event_kind[first:last] == alarm.kind) & (event_end[first:last] >= lo)
        distance = haversine_km(alarm.lat, alarm.lon, event_lat[first:last][candidate], event_lon[first:last][candidate])
        linked = event_row_numbers[first:last][candidate][distance <= match_km]
        alarm_rows.extend([alarm_row] * len(linked))
        event_rows.extend(linked.tolist())
    return pd.DataFrame({"alarm_row": np.array(alarm_rows, dtype=int), "event_row": np.array(event_rows, dtype=int)})


def false_alarms(flags: pd.DataFrame, satellite_events: pd.DataFrame, positions: pd.DataFrame,
                 match_km: float, window_days: int = 3) -> pd.DataFrame:
    """Mark each alarm as false if no satellite event of the same kind is on (within +/- window_days)
    at a cell within match_km of the drifter's position on the alarm day.

    An alarm with no drifter position on its day counts as false."""
    links = alarm_event_links(flags, satellite_events, positions, match_km, window_days)
    has_event = np.zeros(len(flags), dtype=bool)
    has_event[links["alarm_row"].values] = True
    out = flags.copy()
    out["false_alarm"] = (~has_event).tolist()
    return out


def bootstrap_by_drifter(per_drifter, stat_fn, n_boot: int = 2000, seed: int = 0):
    """Estimate and 95% interval of stat_fn, resampling drifters (not days), since readings of one
    drifter are not independent.

    per_drifter: one row per drifter; stat_fn gets the (resampled) table. The estimate is
    stat_fn on the real table, so it is the same statistic the interval is for."""
    random = np.random.default_rng(seed)
    n = len(per_drifter)
    point = float(stat_fn(per_drifter))
    resampled_values = np.empty(n_boot)
    for b in range(n_boot):
        # n drifters drawn at random, with replacement
        drawn_rows = random.integers(0, n, n)
        resampled_values[b] = stat_fn(per_drifter.iloc[drawn_rows])
    lo, hi = np.nanpercentile(resampled_values, [2.5, 97.5])
    return point, float(lo), float(hi)


# ---------------------------------------------------------------------------
# Severity of the covered satellite events and of the drifters that saw them (figures 10 and 10b)
# ---------------------------------------------------------------------------

def _rows_in_years(table, date_column, first_year, last_year):
    """The rows of a table whose date falls in first_year..last_year."""
    year = table[date_column].dt.year
    keep = (year >= first_year) & (year <= last_year)
    return table[keep]


def satellite_severity(events, gap_cubes, first_year):
    """Severity category of each satellite event: its peak anomaly against the threshold gap at its
    cell, on its start day, from its own year's threshold fit.

    events: kind, start, i_lat, j_lon, peak_anomaly
    gap_cubes: {"warm": array, "cold": array}, each (years, 366, lat, lon), year 0 = first_year
    Returns one value per event (same order)."""
    categories = np.full(len(events), np.nan)
    for kind in ("warm", "cold"):
        is_kind = (events["kind"] == kind).values
        if not is_kind.any():
            continue
        kind_events = events[is_kind]
        n_years = gap_cubes[kind].shape[0]
        year_position = kind_events["start"].dt.year.values - first_year
        if year_position.min() < 0 or year_position.max() >= n_years:
            raise ValueError("an event starts in a year that has no threshold")
        day_position = kind_events["start"].dt.dayofyear.values - 1
        gaps = gap_cubes[kind][year_position, day_position, kind_events["i_lat"].values, kind_events["j_lon"].values]
        categories[is_kind] = severity_category(kind_events["peak_anomaly"].abs().values, gaps)
    return categories


def alarm_days_with_severity(daily_df, result_df, kind, k, positions):
    """One row per drifter-day the alarm for run length k is on: id, day, kind, lat, lon, severity.

    daily_df: id, day (the table given to live_detect); result_df: what live_detect returned.
    One alarm = one unbroken stretch of alarm-on days of a drifter. On a tolerated dip day the run's
    own severity is blank, so the alarm's highest severity so far is carried (past days only)."""
    merged = daily_df[["id", "day"]].merge(result_df, on=["id", "day"])
    on_days = merged.loc[merged[f"active_{k}"], ["id", "day", "severity_so_far"]]
    on_days = on_days.rename(columns={"severity_so_far": "severity"})
    on_days = on_days.sort_values(["id", "day"]).reset_index(drop=True)

    # number the alarms: a new alarm starts at a new drifter, or after a day that is not on
    new_drifter = on_days["id"] != on_days["id"].shift()
    not_next_day = on_days["day"] - on_days["day"].shift() != pd.Timedelta(days=1)
    alarm_number = (new_drifter | not_next_day).cumsum()

    # within each alarm: the highest severity so far, carried over the blank dip days
    highest_so_far = on_days.groupby(alarm_number)["severity"].cummax()
    on_days["severity"] = highest_so_far.groupby(alarm_number).ffill()

    on_days = on_days.merge(positions.drop_duplicates(["id", "day"]), on=["id", "day"], how="left")
    on_days["kind"] = kind
    return on_days


def covered_events_with_severity(events, flags_k, active_k, sev_alarm_days, positions, match_km, periods):
    """The covered satellite events (warm and cold) of each period, with the headline detection
    (`detected_active`), the satellite `severity` (must already be a column of events) and the
    drifter's severity (`drifter_severity`, NaN if not detected).

    periods: {"tune": (first_year, last_year), "test": (first_year, last_year)}"""
    parts = []
    for period, years in periods.items():
        period_events = _rows_in_years(events, "start", *years)
        period_flags = _rows_in_years(flags_k, "flag_day", *years)
        period_positions = _rows_in_years(positions, "day", *years)
        period_active = _rows_in_years(active_k, "flag_day", *years)
        matched = match_events_to_flags(period_events, period_flags, period_positions, match_km, active_days=period_active)
        covered = matched[matched["covered"]].copy()
        covered["years"] = period

        # the drifter's severity, only for the events it detected
        drifter_severity = event_drifter_severity(covered, _rows_in_years(sev_alarm_days, "day", *years), match_km)
        drifter_severity[~covered["detected_active"].values] = np.nan
        covered["drifter_severity"] = drifter_severity
        parts.append(covered)
    out = pd.concat(parts, ignore_index=True)

    if not out["severity"].between(1, 4).all():
        raise ValueError("a covered satellite event has no severity category from 1 to 4")
    no_severity = out["detected_active"] & out["drifter_severity"].isna()
    if no_severity.any():
        print(f"WARNING: {no_severity.sum()} detected events have no drifter severity; left out of figure 10b")
    return out
