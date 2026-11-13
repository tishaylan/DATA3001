"""Will the extreme last? (RQ3). The calculations for notebooks/04_persistence.ipynb.

The label ("did the satellite event this alarm belongs to go on for at least persist_days
after 'now'?") uses hindsight and is only for grading. Everything used to predict it must come
from days up to and including "now".
"""
import numpy as np
import pandas as pd

from . import extremes as ex

KEPT = "kept"
DROPPED_NO_EVENT = "dropped: no satellite event (false alarm)"
DROPPED_NO_POSITION = "dropped: no drifter reading on the 'now' day"
DROPPED_ENDED = "dropped: the event had ended before 'now'"


def stop(message):
    """Stop with a clear message when a check fails."""
    raise RuntimeError(message)


def year_group_of(days, tune_years, test_years):
    """ "tune" or "test" for each day, by its calendar year ("other" if it is in neither)."""
    years = pd.DatetimeIndex(days).year
    group = np.full(len(years), "other", dtype=object)
    group[(years >= tune_years[0]) & (years <= tune_years[1])] = "tune"
    group[(years >= test_years[0]) & (years <= test_years[1])] = "test"
    return group


def label_alarms(alarms, satellite_events, positions, match_km, now_offsets_days, persist_days):
    """One row per alarm and "now" offset, with the satellite event the alarm belongs to and the label.

    alarms: id, kind, onset_day, flag_day (one row per alarm).
    satellite_events: start, end, kind, lat, lon (one row per event; lat/lon is the cell centre).
    positions: id, day, lat, lon (one row per drifter-day with a reading).

    The alarm is linked to events exactly as file 02 decides whether it is a false alarm
    (ex.alarm_event_links: same kind, the event on within 3 days of the alarm day, its cell within
    match_km of the drifter on the alarm day). Among those events, the one whose cell is nearest
    to the drifter on the "now" day is the alarm's event for that "now".

    Columns added: now_offset_days, now_day, status (kept, or why the row is dropped), n_linked_events,
    event_start, event_end, event_lat, event_lon, event_km (distance on the "now" day),
    days_left (event end minus "now") and persists (1 if days_left >= persist_days, else 0).
    """
    alarms = alarms.reset_index(drop=True)
    links = ex.alarm_event_links(alarms, satellite_events, positions, match_km)
    event_rows_of_alarm = {}
    for alarm_row, alarm_links in links.groupby("alarm_row"):
        event_rows_of_alarm[alarm_row] = alarm_links["event_row"].values

    event_start = satellite_events["start"].values
    event_end = satellite_events["end"].values
    event_lat = satellite_events["lat"].values
    event_lon = satellite_events["lon"].values

    # the drifter's position on any day: (id, day) -> (lat, lon)
    position_of = {}
    for row in positions.itertuples():
        position_of[(row.id, row.day)] = (row.lat, row.lon)

    rows = []
    for alarm_row, alarm in enumerate(alarms.itertuples(index=False)):
        linked = event_rows_of_alarm.get(alarm_row)
        for offset in now_offsets_days:
            now_day = alarm.flag_day + pd.Timedelta(days=offset)
            row = alarm._asdict()
            row.update({"now_offset_days": offset, "now_day": now_day, "status": KEPT, "n_linked_events": 0,
                        "event_start": pd.NaT, "event_end": pd.NaT, "event_lat": np.nan, "event_lon": np.nan,
                        "event_km": np.nan, "days_left": np.nan, "persists": np.nan})
            if linked is None:
                row["status"] = DROPPED_NO_EVENT
                rows.append(row)
                continue
            row["n_linked_events"] = len(linked)
            position = position_of.get((alarm.id, now_day))
            if position is None or np.isnan(position[0]):
                row["status"] = DROPPED_NO_POSITION
                rows.append(row)
                continue

            # the linked event whose cell is nearest to the drifter on the "now" day
            distance = ex.haversine_km(position[0], position[1], event_lat[linked], event_lon[linked])
            nearest = linked[int(np.argmin(distance))]
            days_left = int((event_end[nearest] - np.datetime64(now_day)) / np.timedelta64(1, "D"))
            row.update({"event_start": pd.Timestamp(event_start[nearest]), "event_end": pd.Timestamp(event_end[nearest]),
                        "event_lat": float(event_lat[nearest]), "event_lon": float(event_lon[nearest]),
                        "event_km": float(distance.min()), "days_left": days_left})
            if days_left < 0:
                row["status"] = DROPPED_ENDED
            else:
                row["persists"] = int(days_left >= persist_days)
            rows.append(row)
    return pd.DataFrame(rows)


def dropped_counts(labelled):
    """How many rows are kept and how many are dropped for each reason, by year group and now-offset."""
    counts = labelled.groupby(["year_group", "now_offset_days", "status"]).size().unstack("status", fill_value=0)
    for status in [KEPT, DROPPED_NO_EVENT, DROPPED_NO_POSITION, DROPPED_ENDED]:
        if status not in counts.columns:
            counts[status] = 0
    counts = counts[[KEPT, DROPPED_NO_EVENT, DROPPED_NO_POSITION, DROPPED_ENDED]]
    counts.columns.name = None
    return counts.reset_index()


def label_table(kept):
    """Rows and share labelled 1 (the event persists), by year group, kind and now-offset."""
    rows = []
    for (year_group, kind, offset), group in kept.groupby(["year_group", "kind", "now_offset_days"]):
        rows.append({"year_group": year_group, "kind": kind, "now_offset_days": offset, "rows": len(group),
                     "drifters": group["id"].nunique(), "persists": int(group["persists"].sum()),
                     "share_persists": float(group["persists"].mean()),
                     "median_days_left": float(group["days_left"].median())})
    return pd.DataFrame(rows)
