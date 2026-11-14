"""Checks on the RQ1 detection rate (notebook 02b): a chance baseline, cell events grouped into heatwaves,
and intervals that resample whole heatwaves.

The matching rules are those of src/extremes.match_events_to_flags. Headline: an alarm of the same kind is on,
on a day of the event, while its drifter is within match_km of the event's cell. Strict: the alarm rings on such
a day. A day with no drifter position counts as not near.
"""
import numpy as np
import pandas as pd

from . import extremes as ex

KM_PER_DEG = 111.195       # length of one degree of latitude, km (Earth radius 6371 km)
DAYS_PER_KEY = 100_000     # day numbers (days since 1970) stay below this until the year 2243


def stop(message):
    """Stop with a plain message."""
    raise RuntimeError(message)


def day_numbers(days):
    """Whole days since 1970-01-01, as integers."""
    dates = np.asarray(days, dtype="datetime64[D]")
    return ex.to_days(dates).astype(np.int64)


# ---------------------------------------------------------------------------
# One number for each drifter and day
# ---------------------------------------------------------------------------

def drifter_numbers(drifter_ids):
    """A small number (0, 1, 2, ...) for each drifter id, as a dict.

    Drifter ids have up to 15 digits, too many to combine with a day number in one integer."""
    numbers = {}
    n = 0
    for drifter_id in np.unique(np.asarray(drifter_ids)):
        numbers[drifter_id] = n
        n += 1
    return numbers


def drifter_day_keys(drifter_ids, days, numbers):
    """One integer per (drifter, day) pair: drifter number x DAYS_PER_KEY + day number."""
    drifter_ids = np.asarray(drifter_ids)
    drifter_number = np.empty(len(drifter_ids), dtype=np.int64)
    for n in range(len(drifter_ids)):
        drifter_number[n] = numbers[drifter_ids[n]]
    return drifter_number * DAYS_PER_KEY + day_numbers(days)


# ---------------------------------------------------------------------------
# Which drifter-days were near which events
# ---------------------------------------------------------------------------

def near_pairs(events, positions, match_km, numbers):
    """Every (event, drifter-day) pair where the drifter was within match_km of the event's cell on a day of the event.

    events: start, end, lat, lon. positions: id, day, lat, lon. Returns event_row and key (drifter_day_keys)."""
    one_per_day = positions.drop_duplicates(["id", "day"])
    one_per_day = one_per_day.dropna(subset=["lat", "lon"])
    one_per_day = one_per_day.sort_values("day")
    position_day = one_per_day["day"].values
    position_id = one_per_day["id"].values
    position_lat = one_per_day["lat"].values
    position_lon = one_per_day["lon"].values

    event_row_parts = []
    key_parts = []
    event_row = 0
    for event in events.itertuples():
        # the positions are sorted by day, so the event's days are one slice of them
        first = np.searchsorted(position_day, np.datetime64(event.start), "left")
        last = np.searchsorted(position_day, np.datetime64(event.end), "right")
        distance = ex.haversine_km(position_lat[first:last], position_lon[first:last], event.lat, event.lon)
        near = distance <= match_km
        if near.any():
            near_ids = position_id[first:last][near]
            near_days = position_day[first:last][near]
            key_parts.append(drifter_day_keys(near_ids, near_days, numbers))
            event_row_parts.append(np.full(int(near.sum()), event_row))
        event_row += 1

    if len(key_parts) == 0:
        return pd.DataFrame({"event_row": np.array([], dtype=int), "key": np.array([], dtype=np.int64)})
    return pd.DataFrame({"event_row": np.concatenate(event_row_parts), "key": np.concatenate(key_parts)})


def caught_events(pairs, alarm_keys, n_events):
    """True for each event with at least one near drifter-day among alarm_keys."""
    caught = np.zeros(n_events, dtype=bool)
    is_alarm_day = np.isin(pairs["key"].values, alarm_keys)
    caught[pairs["event_row"].values[is_alarm_day]] = True
    return caught


# ---------------------------------------------------------------------------
# The alarms, as blocks of "on" days
# ---------------------------------------------------------------------------

def alarm_blocks(flags, active_days):
    """One row per alarm: id, kind, ring_day and duration (its number of "on" days).

    Each "on" day belongs to the latest alarm of the same drifter and kind that rang on or before it."""
    blocks = flags[["id", "kind", "flag_day"]].rename(columns={"flag_day": "ring_day"})
    blocks = blocks.sort_values(["id", "kind", "ring_day"]).reset_index(drop=True)
    blocks["duration"] = 0
    for (drifter_id, kind), drifter_blocks in blocks.groupby(["id", "kind"]):
        same_drifter = active_days["id"] == drifter_id
        same_kind = active_days["kind"] == kind
        on_days = active_days[same_drifter & same_kind]["day"].values
        ring_days = drifter_blocks["ring_day"].values
        # the alarm each "on" day belongs to: the last ring day on or before it
        owner = np.searchsorted(ring_days, on_days, "right") - 1
        if (owner < 0).any():
            stop(f"drifter {drifter_id}, {kind}: an alarm day comes before its first ring day")
        blocks.loc[drifter_blocks.index, "duration"] = np.bincount(owner, minlength=len(ring_days))
    if (blocks["duration"] < 1).any():
        stop("an alarm has no 'on' day (not even its ring day)")
    return blocks


def drifter_records(positions):
    """For each drifter: the first and the last day it has a position (its record)."""
    return positions.groupby("id")["day"].agg(first_day="min", last_day="max")


def record_calendars(records):
    """For each drifter: the first day number of its record, the number of days, and the day of year of every day."""
    calendars = {}
    for drifter_id, record in records.iterrows():
        record_length = (record["last_day"] - record["first_day"]).days + 1
        record_days = record["first_day"] + pd.to_timedelta(np.arange(record_length), unit="D")
        first_number = int(day_numbers([record["first_day"]])[0])
        calendars[drifter_id] = {"first": first_number, "length": record_length, "doy": record_days.dayofyear.values}
    return calendars


# ---------------------------------------------------------------------------
# The chance baseline: each alarm moved to a random start day in its own drifter's record
# ---------------------------------------------------------------------------

def shifted_alarm_days(blocks, calendars, numbers, random, variant, season_window_days, min_shift_days):
    """Each alarm moved to a new start day inside its own drifter's record, keeping its kind and duration.

    "anywhere": any day of the record. "season kept": a day of year within season_window_days of the ring day's
    (counted round the year end), at least min_shift_days from the original date. An alarm that runs past the end
    of the record wraps round to its start. Returns the ring keys, the "on" keys, and the number of alarms left out
    (no allowed start day)."""
    ring_numbers = day_numbers(blocks["ring_day"].values)
    ring_doys = blocks["ring_day"].dt.dayofyear.values
    ring_keys = []
    on_keys = []
    n_left_out = 0
    n = 0
    for block in blocks.itertuples():
        calendar = calendars[block.id]
        record_length = calendar["length"]
        if variant == "anywhere":
            allowed = np.ones(record_length, dtype=bool)
        elif variant == "season kept":
            doy_gap = np.abs(calendar["doy"] - ring_doys[n])
            doy_gap = np.minimum(doy_gap, 365 - doy_gap)
            record_numbers = calendar["first"] + np.arange(record_length)
            days_from_original = np.abs(record_numbers - ring_numbers[n])
            near_in_season = doy_gap <= season_window_days
            far_enough = days_from_original >= min_shift_days
            allowed = near_in_season & far_enough
        else:
            stop(f"unknown variant {variant!r}")
        n += 1
        if not allowed.any():
            n_left_out += 1
            continue
        start = int(random.choice(np.where(allowed)[0]))
        n_on = min(block.duration, record_length)
        # the "on" days, wrapping round to the start of the record
        on_positions = (start + np.arange(n_on)) % record_length
        first_key = numbers[block.id] * DAYS_PER_KEY + calendar["first"]
        ring_keys.append(np.array([first_key + start], dtype=np.int64))
        on_keys.append((first_key + on_positions).astype(np.int64))
    if len(ring_keys) == 0:
        return np.array([], dtype=np.int64), np.array([], dtype=np.int64), n_left_out
    return np.concatenate(ring_keys), np.concatenate(on_keys), n_left_out


# ---------------------------------------------------------------------------
# Events counted once: cell events grouped into heatwaves
# ---------------------------------------------------------------------------

def find_root(parent, i):
    """The root of i in the parent table (each step also points i at its grandparent, to keep chains short)."""
    while parent[i] != i:
        parent[i] = parent[parent[i]]
        i = parent[i]
    return i


def grid_step(values):
    """The spacing of a grid, from the cell centres (1 if there is only one centre)."""
    centres = np.unique(np.round(values, 6))
    if len(centres) < 2:
        return 1.0
    return float(np.median(np.diff(centres)))


def heatwave_groups(events, link_km):
    """A heatwave number (0, 1, 2, ...) for each event of one kind.

    Two events are linked when they share at least one day and their cells are within link_km; each group of
    linked events is one heatwave. events: i_lat, j_lon, lat, lon, start, end."""
    n = len(events)
    parent = np.arange(n)
    if n == 0:
        return parent
    starts = day_numbers(events["start"].values)
    ends = day_numbers(events["end"].values)
    lat = events["lat"].values.astype(float)
    lon = events["lon"].values.astype(float)

    # the events of each cell, sorted by start (the events of one cell never overlap each other)
    rows_of_cell = {}
    cell_groups = events.reset_index(drop=True).groupby(["i_lat", "j_lon"]).groups
    for (i, j), cell_rows in cell_groups.items():
        cell_rows = np.asarray(cell_rows)
        rows_of_cell[(int(i), int(j))] = cell_rows[np.argsort(starts[cell_rows])]

    lat_step = grid_step(lat)
    lon_step = grid_step(lon)
    lat_reach = int(np.ceil(link_km / (KM_PER_DEG * lat_step)))

    # only cells a few rows and columns away can be within link_km, so only those are compared
    for (i, j), cell_rows in rows_of_cell.items():
        cell_lat = lat[cell_rows[0]]
        cell_lon = lon[cell_rows[0]]
        # a degree of longitude is shortest at the most poleward latitude in reach
        poleward_cos = max(np.cos(np.radians(abs(cell_lat) + lat_reach * lat_step)), 0.05)
        lon_reach = int(np.ceil(link_km / (KM_PER_DEG * lon_step * poleward_cos)))
        for di in range(-lat_reach, lat_reach + 1):
            for dj in range(-lon_reach, lon_reach + 1):
                other = (i + di, j + dj)
                if other not in rows_of_cell:
                    continue
                # each pair of cells once (from the one that sorts first), and never a cell with itself
                if other <= (i, j):
                    continue
                other_rows = rows_of_cell[other]
                distance = ex.haversine_km(cell_lat, cell_lon, lat[other_rows[0]], lon[other_rows[0]])
                if distance > link_km:
                    continue
                # for each event of this cell, the events of the other cell that share at least one day
                first = np.searchsorted(ends[other_rows], starts[cell_rows], "left")
                last = np.searchsorted(starts[other_rows], ends[cell_rows], "right")
                for k in range(len(cell_rows)):
                    for m in range(first[k], last[k]):
                        root_a = find_root(parent, cell_rows[k])
                        root_b = find_root(parent, other_rows[m])
                        if root_a != root_b:
                            parent[root_b] = root_a

    # number the groups 0, 1, 2, ...
    roots = np.empty(n, dtype=int)
    for k in range(n):
        roots[k] = find_root(parent, k)
    unique_roots, numbers = np.unique(roots, return_inverse=True)
    return numbers


# ---------------------------------------------------------------------------
# Rates and intervals
# ---------------------------------------------------------------------------

def heatwave_counts(heatwave, covered, caught_headline, caught_strict):
    """One row per heatwave with a covered event: its covered and caught events, and 0/1 for caught under each rule."""
    table = pd.DataFrame({"heatwave": heatwave})
    table["covered"] = covered.astype(int)
    table["headline"] = (caught_headline & covered).astype(int)
    table["strict"] = (caught_strict & covered).astype(int)
    counts = table.groupby("heatwave")[["covered", "headline", "strict"]].sum()
    counts = counts[counts["covered"] > 0].copy()
    counts["caught_headline"] = (counts["headline"] > 0).astype(int)
    counts["caught_strict"] = (counts["strict"] > 0).astype(int)
    return counts


def rates_with_intervals(counts, n_draws, seed):
    """The detection rate per cell event and per heatwave, with 95% intervals from n_draws resamples of whole heatwaves."""
    random = np.random.default_rng(seed)
    n = len(counts)
    # row b: how many times each heatwave was drawn in resample b; one matrix product then gives every resample's sums
    weights = np.zeros((n_draws, n))
    for b in range(n_draws):
        weights[b] = np.bincount(random.integers(0, n, n), minlength=n)

    rows = []
    for rule in ["headline", "strict"]:
        # per cell event: caught cell events over covered cell events
        covered_cells = counts["covered"].values
        caught_cells = counts[rule].values
        cell_rate = caught_cells.sum() / covered_cells.sum()
        cell_draws = (weights @ caught_cells) / (weights @ covered_cells)
        rows.append({"unit": "cell event", "rule": rule, "covered": int(covered_cells.sum()), "caught": int(caught_cells.sum()),
                     "rate": float(cell_rate), "rate_lo": float(np.percentile(cell_draws, 2.5)),
                     "rate_hi": float(np.percentile(cell_draws, 97.5))})

        # per heatwave: caught heatwaves over covered heatwaves
        caught_heatwaves = counts["caught_" + rule].values
        heatwave_draws = (weights @ caught_heatwaves) / n
        rows.append({"unit": "heatwave", "rule": rule, "covered": n, "caught": int(caught_heatwaves.sum()),
                     "rate": float(caught_heatwaves.mean()), "rate_lo": float(np.percentile(heatwave_draws, 2.5)),
                     "rate_hi": float(np.percentile(heatwave_draws, 97.5))})
    return pd.DataFrame(rows)
