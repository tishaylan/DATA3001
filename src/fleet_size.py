"""Coverage with a larger drifter fleet (RQ4): the calculations for notebook 05b.

A fleet m times the real one keeps each scored year's real drifter tracks and adds (m - 1) copies. Each copy
is the whole set of real tracks of another study year, placed in the scored year on the same day of year.
Positions are not moved in space. An event is covered at distance D if a drifter of the fleet was within D km
of its cell on at least one of its days (the rule of notebook 05).
"""
import numpy as np
import pandas as pd

from . import coverage as cv
from . import extremes as ex


def stop(message):
    """Stop with a plain message."""
    raise RuntimeError(message)


# ---------------------------------------------------------------------------
# Moving whole tracks to another year
# ---------------------------------------------------------------------------

def days_in_year(years):
    """365 or 366 for each year."""
    years = np.asarray(years)
    divisible_by_4 = years % 4 == 0
    divisible_by_100 = years % 100 == 0
    divisible_by_400 = years % 400 == 0
    leap = (divisible_by_4 & ~divisible_by_100) | divisible_by_400
    return np.where(leap, 366, 365)


def shift_to_year(days, year_shift):
    """The dates moved by year_shift years, keeping the day of year: (new dates, kept).

    Day 366 has no place in a year that is not a leap year: it is not kept (its new date is NaT)."""
    days = pd.DatetimeIndex(days)
    new_year = days.year.values + year_shift
    day_of_year = days.dayofyear.values
    kept = day_of_year <= days_in_year(new_year)
    first_of_year = pd.to_datetime(pd.DataFrame({"year": new_year, "month": 1, "day": 1}))
    new_days = first_of_year + pd.to_timedelta(day_of_year - 1, unit="D")
    new_days = pd.DatetimeIndex(new_days).where(kept)
    return new_days, kept


def explicit_fleet(positions, sources_by_year):
    """The drifter-days of one larger fleet, written out row by row (copy 0 is the real tracks).

    sources_by_year: {scored year: list of source years, the scored year first}."""
    year_of_day = positions["day"].dt.year
    pieces = []
    for year in sources_by_year:
        sources = sources_by_year[year]
        for copy_number in range(len(sources)):
            source = sources[copy_number]
            tracks = positions[year_of_day == source]
            new_days, kept = shift_to_year(tracks["day"], year - source)
            piece = tracks[kept].copy()
            piece["day"] = new_days[kept]
            piece["source_year"] = source
            piece["copy"] = copy_number
            pieces.append(piece)
    if len(pieces) == 0:
        return pd.DataFrame(columns=["id", "day", "lat", "lon", "source_year", "copy"])
    return pd.concat(pieces, ignore_index=True)


def draw_sources(years, multiplier, random):
    """For each year: {year: [the year, then (multiplier - 1) other years drawn at random without repeats]}."""
    years = list(years)
    if multiplier - 1 > len(years) - 1:
        stop(f"multiplier {multiplier} needs {multiplier - 1} other years but there are only {len(years) - 1}")
    sources_by_year = {}
    for year in years:
        others = []
        for other in years:
            if other != year:
                others.append(other)
        drawn = random.choice(others, size=multiplier - 1, replace=False)
        sources = [year]
        for source in drawn:
            sources.append(int(source))
        sources_by_year[year] = sources
    return sources_by_year


# ---------------------------------------------------------------------------
# Which cells each year's real tracks reach, by day of year
#
# The fleets are not written out row by row (that is slow for 600 fleets). Instead, each study year's real
# tracks are turned once into a day-of-year table of the cells they reach; a fleet is then just a choice of
# source years, and an event is covered if one of its source years reached its cell on one of its days of year.
# ---------------------------------------------------------------------------

def reached_by_day_of_year(positions, grid_lat, grid_lon, distance_km):
    """A (366, lat, lon) table: was one of these drifter-days within distance_km of the cell on that day of year?"""
    day_index = positions["day"].dt.dayofyear.values - 1
    return cv.reached_table(day_index, positions["lat"].values, positions["lon"].values, grid_lat, grid_lon, 366, distance_km)


def running_counts(reached):
    """count[k] = the number of reached days with day of year at most k (count[0] = 0)."""
    n_days, n_lat, n_lon = reached.shape
    count = np.zeros((n_days + 1, n_lat, n_lon), dtype=np.int16)
    np.cumsum(reached, axis=0, out=count[1:])
    return count


def event_segments(events, window_first_day, window_last_day, study_start, years):
    """The days of each event inside its window, cut into one piece per calendar year.

    Columns: event_row, year, doy_first, doy_last. The window is given per event (day numbers from study_start)."""
    first = np.maximum(events["first_day"].values, window_first_day)
    last = np.minimum(events["last_day"].values, window_last_day)
    pieces = []
    for year in years:
        year_first = (pd.Timestamp(year=year, month=1, day=1) - study_start).days
        year_last = year_first + int(days_in_year(year)) - 1
        piece_first = np.maximum(first, year_first)
        piece_last = np.minimum(last, year_last)
        rows = np.where(piece_last >= piece_first)[0]
        piece = pd.DataFrame({"event_row": rows, "year": year})
        piece["doy_first"] = piece_first[rows] - year_first + 1
        piece["doy_last"] = piece_last[rows] - year_first + 1
        pieces.append(piece)
    return pd.concat(pieces, ignore_index=True)


def segment_hits(segments, events, counts_by_year, years):
    """A (segments, years) table: did source year k's real tracks reach the event's cell on one of the segment's days of year?"""
    event_row = segments["event_row"].values
    rows = events["i_lat"].values[event_row]
    columns = events["j_lon"].values[event_row]
    doy_first = segments["doy_first"].values
    doy_last = segments["doy_last"].values
    hits = np.zeros((len(segments), len(years)), dtype=bool)
    for k in range(len(years)):
        count = counts_by_year[years[k]]
        # reached days from doy_first to doy_last = running count at doy_last minus running count before doy_first
        days_reached = count[doy_last, rows, columns] - count[doy_first - 1, rows, columns]
        hits[:, k] = days_reached > 0
    return hits


def rows_by_year(segments, years):
    """{year: the segment rows in that calendar year}."""
    result = {}
    segment_year = segments["year"].values
    for year in years:
        result[year] = np.where(segment_year == year)[0]
    return result


def covered_for_draw(hits, segment_year_rows, segment_event, n_events, sources_by_year, years):
    """For one fleet: True for each event covered on at least one of its days.

    A segment in calendar year y is seen by the fleet of year y (its sources in sources_by_year)."""
    column_of_year = {}
    for k in range(len(years)):
        column_of_year[years[k]] = k
    covered = np.zeros(n_events, dtype=bool)
    for year in segment_year_rows:
        rows = segment_year_rows[year]
        if len(rows) == 0:
            continue
        columns = []
        for source in sources_by_year[year]:
            columns.append(column_of_year[source])
        hits_this_year = hits[rows]
        hits_of_sources = hits_this_year[:, columns]
        hit = hits_of_sources.any(axis=1)
        covered_rows = rows[hit]
        covered[segment_event[covered_rows]] = True
    return covered


# ---------------------------------------------------------------------------
# Days with a drifter in each 1-degree cell of the box
# ---------------------------------------------------------------------------

def inside_box(lat, lon, box):
    """True for each point inside the box (the box may pass 180)."""
    lat = np.asarray(lat, dtype=float)
    inside_lat = (lat >= box["lat_min"]) & (lat <= box["lat_max"])
    shifted_lon = ex.shift_lon_above(np.asarray(lon, dtype=float), box["lon_min"])
    inside_lon = shifted_lon <= ex.shift_lon_above(box["lon_max"], box["lon_min"])
    return inside_lat & inside_lon


def box_cell_counts(box):
    """The number of 1-degree rows (latitude) and columns (longitude) in the box."""
    n_rows = int(np.ceil(box["lat_max"] - box["lat_min"]))
    width = ex.shift_lon_above(box["lon_max"], box["lon_min"]) - box["lon_min"]
    n_columns = int(np.ceil(width))
    return n_rows, n_columns


def box_cell_of(lat, lon, box):
    """The 1-degree cell of the box each point is in (row x columns + column), or -1 outside the box.

    A point on the northern or eastern edge of the box goes in the last row or column."""
    n_rows, n_columns = box_cell_counts(box)
    lat = np.asarray(lat, dtype=float)
    shifted_lon = ex.shift_lon_above(np.asarray(lon, dtype=float), box["lon_min"])
    rows = np.floor(lat - box["lat_min"]).astype(int)
    columns = np.floor(shifted_lon - box["lon_min"]).astype(int)
    rows = np.minimum(rows, n_rows - 1)
    columns = np.minimum(columns, n_columns - 1)
    cells = rows * n_columns + columns
    outside = ~inside_box(lat, lon, box)
    cells[outside] = -1
    return cells


def ocean_box_cells(grid_lat, grid_lon, land, box):
    """True for each 1-degree cell of the box that holds at least one grid cell that is not land."""
    n_rows, n_columns = box_cell_counts(box)
    lat_of_cell, lon_of_cell = np.meshgrid(np.asarray(grid_lat, dtype=float), np.asarray(grid_lon, dtype=float), indexing="ij")
    box_cells = box_cell_of(lat_of_cell.ravel(), lon_of_cell.ravel(), box)
    is_ocean = ~np.asarray(land).ravel()
    in_box = box_cells >= 0
    ocean = np.zeros(n_rows * n_columns, dtype=bool)
    ocean[box_cells[in_box & is_ocean]] = True
    return ocean


def cell_day_table(positions, box, years):
    """A (years, 366, cells) table: was at least one of the drifter-days in the 1-degree cell on that day of year?"""
    n_rows, n_columns = box_cell_counts(box)
    table = np.zeros((len(years), 366, n_rows * n_columns), dtype=bool)
    cells = box_cell_of(positions["lat"].values, positions["lon"].values, box)
    year_of_day = positions["day"].dt.year.values
    day_of_year = positions["day"].dt.dayofyear.values
    for k in range(len(years)):
        in_year = year_of_day == years[k]
        in_box = cells >= 0
        keep = in_year & in_box
        table[k, day_of_year[keep] - 1, cells[keep]] = True
    return table


def cell_day_shares(table, sources_by_year, years, scored_years):
    """For each 1-degree cell: the share of the days of scored_years with a drifter of the fleet in the cell."""
    row_of_year = {}
    for k in range(len(years)):
        row_of_year[years[k]] = k
    days_with = np.zeros(table.shape[2])
    days_total = 0
    for year in scored_years:
        n_days = int(days_in_year(year))
        rows = []
        for source in sources_by_year[year]:
            rows.append(row_of_year[source])
        source_tables = table[rows]
        days_of_year = source_tables[:, :n_days, :]
        any_drifter = days_of_year.any(axis=0)
        days_with = days_with + any_drifter.sum(axis=0)
        days_total += n_days
    return days_with / days_total


# ---------------------------------------------------------------------------
# Summaries over the draws
# ---------------------------------------------------------------------------

def share_of(covered, keep):
    """The share of the kept events that are covered (NaN if none are kept)."""
    if keep.sum() == 0:
        return np.nan
    return float(covered[keep].mean())


def summary_over_draws(draws, group_columns, value_column):
    """For each group: the number of draws, and the mean and the 2.5th and 97.5th percentiles of value_column."""
    rows = []
    for group_values, group in draws.groupby(group_columns, sort=False):
        row = {}
        for n in range(len(group_columns)):
            row[group_columns[n]] = group_values[n]
        values = group[value_column].values
        row["draws"] = len(values)
        row[value_column + "_mean"] = float(np.mean(values))
        row[value_column + "_p2_5"] = float(np.percentile(values, 2.5))
        row[value_column + "_p97_5"] = float(np.percentile(values, 97.5))
        rows.append(row)
    return pd.DataFrame(rows)
