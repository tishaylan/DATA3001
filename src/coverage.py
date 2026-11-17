"""How many extremes do drifters see? (RQ4). The calculations for notebooks/05_coverage.ipynb.

An event (one grid cell's satellite reference event) is "covered at distance D" if a drifter
with a usable daily reading was within D km of the event's cell centre on at least one day of
the event: the rule file 02 uses at its matching distance (src/extremes.match_events_to_flags).
Here it is worked out for several distances at once with a day-by-cell table of the cells the
drifters reached.
"""
import numpy as np
import pandas as pd

from . import extremes as ex

KM_PER_DEG = 111.195      # length of one degree of latitude, km (Earth radius 6371 km)


def stop(message):
    """Stop with a clear message when a check fails."""
    raise RuntimeError(message)


# ---------------------------------------------------------------------------
# Which grid cells are near a point
# ---------------------------------------------------------------------------

def cells_and_distances(lat, lon, grid_lat, grid_lon, distance_km):
    """The grid cells whose centre is within distance_km of one point: (rows, columns, distances in km).

    Only a small window of cells around the point is measured; the window is wider than the
    distance on purpose, so no cell within the distance is ever missed."""
    lat_reach = distance_km / KM_PER_DEG
    # one degree of longitude is shorter further from the equator: use the most poleward latitude
    # of the window, and a factor of 1.5 to be safe
    poleward_lat = min(85.0, abs(lat) + lat_reach)
    lon_reach = 1.5 * lat_reach / np.cos(np.radians(poleward_lat))
    lon = float(ex.shift_lon_above(lon, grid_lon[0]))
    rows = np.where(np.abs(grid_lat - lat) <= lat_reach)[0]
    columns = np.where(np.abs(grid_lon - lon) <= lon_reach)[0]
    if len(rows) == 0 or len(columns) == 0:
        return np.array([], dtype=int), np.array([], dtype=int), np.array([], dtype=float)
    # the exact distance to every cell of the window
    distance = ex.haversine_km(lat, lon, grid_lat[rows][:, None], grid_lon[columns][None, :])
    within_row, within_column = np.where(distance <= distance_km)
    return rows[within_row], columns[within_column], distance[within_row, within_column]


def cells_reached(lat, lon, grid_lat, grid_lon, distance_km):
    """The grid cells whose centre is within distance_km of one point: (rows, columns)."""
    rows, columns, distances = cells_and_distances(lat, lon, grid_lat, grid_lon, distance_km)
    return rows, columns


def shifted_grid_lon(grid_lon):
    """The grid longitudes as an increasing range starting at the first one (they may pass 180)."""
    grid_lon = np.asarray(grid_lon, dtype=float)
    return ex.shift_lon_above(grid_lon, float(grid_lon[0]))


# ---------------------------------------------------------------------------
# Coverage
# ---------------------------------------------------------------------------

def reached_table(day_index, lat, lon, grid_lat, grid_lon, n_days, distance_km):
    """A (n_days, nlat, nlon) table of True and False: was a drifter within distance_km of the
    cell on that day?

    day_index, lat, lon: one value per drifter-day with a usable reading (day_index counts from
    the first day of the study). grid_lon must run west to east (it may pass 180)."""
    grid_lat = np.asarray(grid_lat, dtype=float)
    grid_lon = shifted_grid_lon(grid_lon)
    reached = np.zeros((n_days, len(grid_lat), len(grid_lon)), dtype=bool)
    for day, point_lat, point_lon in zip(day_index, lat, lon):
        rows, columns = cells_reached(point_lat, point_lon, grid_lat, grid_lon, distance_km)
        reached[day, rows, columns] = True
    return reached


def covered_days(events, reached, window_first_day, window_last_day):
    """For each event: on how many of its days a drifter was within reach of its cell, counting
    only the days from window_first_day to window_last_day (day numbers from the study start).

    events: i_lat, j_lon, first_day, last_day. File 02 scores each year group with the drifter
    positions of that group's years only; the window does the same here."""
    # running count of reached days per cell: count[d] = number of reached days before day d
    count = np.zeros((reached.shape[0] + 1,) + reached.shape[1:], dtype=np.int32)
    np.cumsum(reached, axis=0, out=count[1:])
    first = np.maximum(events["first_day"].values, window_first_day)
    last = np.minimum(events["last_day"].values, window_last_day)
    rows = events["i_lat"].values
    columns = events["j_lon"].values
    days = count[last + 1, rows, columns] - count[first, rows, columns]
    # an event entirely outside the window has no days in it
    days = np.where(last >= first, days, 0)
    return days


def event_days(events, window_first_day, window_last_day):
    """The number of days of each event inside the window."""
    first = np.maximum(events["first_day"].values, window_first_day)
    last = np.minimum(events["last_day"].values, window_last_day)
    return np.maximum(last - first + 1, 0)


def share_table(table, group_columns, covered_column, days_column, covered_days_column):
    """For each group: the number of events, how many are covered, the share covered, and the
    share of event-days covered."""
    rows = []
    for group_values, group in table.groupby(group_columns):
        if not isinstance(group_values, tuple):
            group_values = (group_values,)
        row = {}
        for name, value in zip(group_columns, group_values):
            row[name] = value
        row["events"] = len(group)
        row["covered"] = int(group[covered_column].sum())
        row["share_covered"] = float(group[covered_column].mean())
        total_days = group[days_column].sum()
        if total_days > 0:
            row["share_event_days_covered"] = float(group[covered_days_column].sum() / total_days)
        else:
            row["share_event_days_covered"] = np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def share_table_both(events, group_columns, distance_km):
    """The coverage table at one distance in both versions: all events (as file 02), and the
    events in cells inside the drifter box only (columns ending in _inside_box).

    events: the group columns, inside_box, event_days, covered_<D>km and covered_days_<D>km."""
    covered_column = f"covered_{distance_km}km"
    covered_days_column = f"covered_days_{distance_km}km"
    all_events = share_table(events, group_columns, covered_column, "event_days", covered_days_column)
    inside = share_table(events[events["inside_box"]], group_columns, covered_column, "event_days", covered_days_column)
    inside = inside.rename(columns={"events": "events_inside_box", "covered": "covered_inside_box",
                                    "share_covered": "share_covered_inside_box",
                                    "share_event_days_covered": "share_event_days_covered_inside_box"})
    return all_events.merge(inside, on=group_columns, how="left")


def season_of(month):
    """DJF, MAM, JJA or SON for a calendar month (1 to 12)."""
    return ["DJF", "MAM", "JJA", "SON"][month % 12 // 3]


def block_of(values, block_deg):
    """The lower edge of the block of block_deg degrees that each value falls in (e.g. 32.6 -> 32 for 2-degree blocks)."""
    return np.floor(np.asarray(values, dtype=float) / block_deg) * block_deg


def drifter_days_per_cell(lat, lon, grid_lat, grid_lon, distance_km):
    """For each grid cell: the number of drifter-days with a drifter within distance_km of its centre.

    lat, lon: one value per drifter-day with a usable reading. Returns an (nlat, nlon) array of counts."""
    grid_lat = np.asarray(grid_lat, dtype=float)
    grid_lon = shifted_grid_lon(grid_lon)
    counts = np.zeros((len(grid_lat), len(grid_lon)), dtype=int)
    for point_lat, point_lon in zip(lat, lon):
        rows, columns = cells_reached(point_lat, point_lon, grid_lat, grid_lon, distance_km)
        counts[rows, columns] += 1
    return counts


# ---------------------------------------------------------------------------
# Section 3: which drifters cover which events (for the subsampling)
# ---------------------------------------------------------------------------

def event_drifter_pairs(events, day_index, drifter_ids, lat, lon, grid_lat, grid_lon, distance_km, n_days):
    """Every (event, drifter) pair where that drifter was within distance_km of the event's cell on
    a day of the event (inside the event's own window).

    events: i_lat, j_lon, first_in_window, last_in_window (day numbers; last < first = no days).
    Returns a table with event_row (row number in events, 0, 1, 2, ...) and id, each pair once."""
    grid_lat = np.asarray(grid_lat, dtype=float)
    grid_lon = shifted_grid_lon(grid_lon)
    n_columns = len(grid_lon)

    # one record for every (drifter-day, cell within reach): a key that says which cell and day, and the drifter
    key_parts = []
    id_parts = []
    for day, drifter_id, point_lat, point_lon in zip(day_index, drifter_ids, lat, lon):
        rows, columns = cells_reached(point_lat, point_lon, grid_lat, grid_lon, distance_km)
        key_parts.append((rows * n_columns + columns) * n_days + day)
        id_parts.append(np.full(len(rows), drifter_id))
    if len(key_parts) == 0:
        return pd.DataFrame({"event_row": np.array([], dtype=int), "id": np.array([], dtype=int)})
    keys = np.concatenate(key_parts)
    ids = np.concatenate(id_parts)
    order = np.argsort(keys, kind="stable")
    keys = keys[order]
    ids = ids[order]

    # the records of one cell are next to each other and sorted by day, so each event finds its
    # own days with two look-ups
    cell = events["i_lat"].values * n_columns + events["j_lon"].values
    first_key = cell * n_days + events["first_in_window"].values
    last_key = cell * n_days + events["last_in_window"].values
    starts = np.searchsorted(keys, first_key, "left")
    ends = np.searchsorted(keys, last_key, "right")
    event_rows = []
    pair_ids = []
    for event_row in np.where(ends > starts)[0]:
        drifters_here = np.unique(ids[starts[event_row]:ends[event_row]])
        event_rows.append(np.full(len(drifters_here), event_row))
        pair_ids.append(drifters_here)
    if len(event_rows) == 0:
        return pd.DataFrame({"event_row": np.array([], dtype=int), "id": np.array([], dtype=int)})
    return pd.DataFrame({"event_row": np.concatenate(event_rows), "id": np.concatenate(pair_ids)})


def covered_by_drifters(pairs, kept_ids, n_events):
    """True for each event that at least one of the kept drifters covers."""
    covered = np.zeros(n_events, dtype=bool)
    from_kept_drifter = np.isin(pairs["id"].values, kept_ids)
    covered[pairs["event_row"].values[from_kept_drifter]] = True
    return covered


# ---------------------------------------------------------------------------
# Section 4: agreement of the drifter and the satellite against distance
# ---------------------------------------------------------------------------

SUM_NAMES = ["pairs", "sum_drifter", "sum_satellite", "sum_drifter_squared", "sum_satellite_squared", "sum_product",
             "sum_squared_difference", "warm_both", "warm_either", "cold_both", "cold_either"]


def pair_sums(drifter_index, n_drifters, drifter_anomaly, satellite_anomaly, drifter_warm, satellite_warm,
              drifter_cold, satellite_cold):
    """The sums the agreement scores are made of, per drifter: an (n_drifters, 11) array (columns: SUM_NAMES).

    One value per (drifter-day, satellite cell) pair in each input. Keeping the sums per drifter
    lets the bootstrap resample whole drifters without going through the pairs again."""
    drifter_anomaly = np.asarray(drifter_anomaly, dtype=float)
    satellite_anomaly = np.asarray(satellite_anomaly, dtype=float)
    columns = [np.ones(len(drifter_anomaly)), drifter_anomaly, satellite_anomaly, drifter_anomaly ** 2, satellite_anomaly ** 2,
               drifter_anomaly * satellite_anomaly, (drifter_anomaly - satellite_anomaly) ** 2,
               (drifter_warm & satellite_warm).astype(float), (drifter_warm | satellite_warm).astype(float),
               (drifter_cold & satellite_cold).astype(float), (drifter_cold | satellite_cold).astype(float)]
    sums = np.zeros((n_drifters, len(SUM_NAMES)))
    for n, values in enumerate(columns):
        sums[:, n] = np.bincount(drifter_index, weights=values, minlength=n_drifters)
    return sums


def agreement_scores(total):
    """The agreement scores from the 11 sums over a set of pairs (see SUM_NAMES).

    correlation: of the drifter and satellite anomalies. rmsd: their root-mean-square difference.
    status_agreement_warm / _cold: the share of pairs where both are past the threshold, among the
    pairs where either is. NaN where a score cannot be worked out."""
    n = total[0]
    scores = {"correlation": np.nan, "rmsd": np.nan, "status_agreement_warm": np.nan, "status_agreement_cold": np.nan}
    if n < 2:
        return scores
    variance_drifter = total[3] / n - (total[1] / n) ** 2
    variance_satellite = total[4] / n - (total[2] / n) ** 2
    covariance = total[5] / n - (total[1] / n) * (total[2] / n)
    if variance_drifter > 0 and variance_satellite > 0:
        scores["correlation"] = float(covariance / np.sqrt(variance_drifter * variance_satellite))
    scores["rmsd"] = float(np.sqrt(total[6] / n))
    if total[8] > 0:
        scores["status_agreement_warm"] = float(total[7] / total[8])
    if total[10] > 0:
        scores["status_agreement_cold"] = float(total[9] / total[10])
    return scores


def agreement_with_intervals(sums, n_bootstrap, seed):
    """The agreement scores of one group of pairs with 95% intervals that resample whole DRIFTERS.

    sums: (n_drifters, 11), each drifter's sums over its pairs in the group (see pair_sums).
    A resample draws drifters with replacement; a drifter drawn twice counts twice."""
    has_pairs = sums[:, 0] > 0
    sums = sums[has_pairs]
    n_drifters = len(sums)
    row = {"pairs": int(sums[:, 0].sum()), "drifters": n_drifters}
    scores = agreement_scores(sums.sum(axis=0))
    names = list(scores.keys())
    resampled = {}
    for name in names:
        resampled[name] = np.full(n_bootstrap, np.nan)
    if n_drifters > 0:
        random = np.random.default_rng(seed)
        for b in range(n_bootstrap):
            drawn = random.integers(0, n_drifters, n_drifters)
            times_drawn = np.bincount(drawn, minlength=n_drifters)
            scores_b = agreement_scores(times_drawn @ sums)
            for name in names:
                resampled[name][b] = scores_b[name]
    for name in names:
        row[name] = scores[name]
        if np.isfinite(resampled[name]).any():
            row[name + "_lo"] = float(np.nanpercentile(resampled[name], 2.5))
            row[name + "_hi"] = float(np.nanpercentile(resampled[name], 97.5))
        else:
            row[name + "_lo"] = np.nan
            row[name + "_hi"] = np.nan
    return row


def best_distance(bin_table, distances_km, agreement_fraction):
    """The best matching distance: the largest of distances_km for which every distance bin up to
    that distance has a correlation of at least agreement_fraction times the correlation of the
    first (nearest) bin.

    bin_table: bin_lo_km, bin_hi_km, correlation, one row per distance bin. Returns None if no
    distance passes (for example when the first bin has no correlation)."""
    bins = bin_table.sort_values("bin_lo_km")
    nearest = bins["correlation"].iloc[0]
    if not np.isfinite(nearest) or nearest <= 0:
        return None
    best = None
    for distance in sorted(distances_km):
        up_to_distance = bins[bins["bin_hi_km"] <= distance]
        if len(up_to_distance) == 0:
            continue
        if (up_to_distance["correlation"] >= agreement_fraction * nearest).all():
            best = distance
    return best


# ---------------------------------------------------------------------------
# Section 5: the detector's scores at another matching distance
# ---------------------------------------------------------------------------

def rows_in_years(table, date_column, first_year, last_year):
    """The rows whose date is in the years first_year to last_year."""
    year = table[date_column].dt.year
    return table[(year >= first_year) & (year <= last_year)]


def score_at_distance(flags, active_days, events, positions, distance_km, first_year, last_year):
    """Detection rates, delays and false alarms of the alarms over the years, with the matching
    distance set to distance_km.

    The matching and the false-alarm count are file 02's own functions (src/extremes); this puts
    them together the way notebook 02's section 8 does. flags: id, kind, onset_day, flag_day.
    active_days: id, kind, flag_day (one row per drifter-day an alarm is on). events: one kind only.
    Returns the scores (a dict) and the events with their covered and detected columns."""
    year_flags = rows_in_years(flags, "flag_day", first_year, last_year)
    year_events = rows_in_years(events, "start", first_year, last_year)
    year_positions = rows_in_years(positions, "day", first_year, last_year)
    year_active = rows_in_years(active_days, "flag_day", first_year, last_year)
    matched = ex.match_events_to_flags(year_events, year_flags, year_positions, distance_km, active_days=year_active)

    # false alarms per drifter-year: all false alarms divided by all the years the drifters were tracked
    marked = ex.false_alarms(year_flags, year_events, year_positions, distance_km)
    first_day = year_positions.groupby("id")["day"].min()
    last_day = year_positions.groupby("id")["day"].max()
    total_years = float(((last_day - first_day).dt.days / 365.25).sum())
    if total_years > 0:
        false_alarms_per_drifter_year = float(marked["false_alarm"].sum() / total_years)
    else:
        false_alarms_per_drifter_year = np.nan

    scores = {"events": len(matched), "covered": int(matched["covered"].sum()),
              "detected": int(matched["detected_active"].sum()), "detected_strict": int(matched["detected"].sum()),
              "alarms": len(year_flags), "false_alarms_per_drifter_year": false_alarms_per_drifter_year,
              "delay_median": np.nan, "delay_median_strict": np.nan}
    if matched["detected_active"].any():
        scores["delay_median"] = float(matched.loc[matched["detected_active"], "delay_days_active"].median())
    if matched["detected"].any():
        scores["delay_median_strict"] = float(matched.loc[matched["detected"], "delay_days"].median())
    return scores, matched


def rates_of(matched):
    """Coverage, the two detection rates among the covered events, and the share of all events
    flagged, for a table of matched events (covered, detected_active, detected)."""
    rates = {"events": len(matched), "covered": int(matched["covered"].sum()), "share_covered": np.nan,
             "detection_rate": np.nan, "detection_rate_strict": np.nan, "share_of_all_events_flagged": np.nan}
    if len(matched) > 0:
        rates["share_covered"] = float(matched["covered"].mean())
        rates["share_of_all_events_flagged"] = float(matched["detected_active"].mean())
    covered = matched[matched["covered"]]
    if len(covered) > 0:
        rates["detection_rate"] = float(covered["detected_active"].mean())
        rates["detection_rate_strict"] = float(covered["detected"].mean())
    return rates
