"""Cause labels by season: the calculations for notebook 03c.

The labels are notebook 03's, read from its saved budget table; no alarm is labelled again here.
"""
import numpy as np
import pandas as pd

from . import cause as ca
from . import extremes as ex

SEASONS = ["DJF", "MAM", "JJA", "SON"]
NAMED_LABELS = ["movement", "flux", "residual"]
ALL_LABELS = NAMED_LABELS + ["unclear", "unclear (small rise)", "unclear (gaps)"]


def stop(message):
    """Stop with a plain message."""
    raise RuntimeError(message)


def share_table(table, labels, kinds, n_boot, seed):
    """For each kind and season: the alarms, the count and share of each label, and the 95% interval of each share.

    Only the rows whose label is in labels are counted, so the shares are out of those rows. The intervals
    come from ca.label_share_intervals (whole drifters resampled). The kind "all" is warm and cold together."""
    kept = table[table["label"].isin(labels)]
    rows = []
    for kind in kinds:
        if kind == "all":
            of_kind = kept
        else:
            of_kind = kept[kept["kind"] == kind]
        for season in SEASONS:
            group = of_kind[of_kind["season"] == season]
            row = {"kind": kind, "season": season, "n": len(group)}
            for label in labels:
                count = int((group["label"] == label).sum())
                row[label + "_count"] = count
                if len(group) > 0:
                    row[label] = count / len(group)
                else:
                    row[label] = np.nan
            if len(group) > 0:
                intervals = ca.label_share_intervals(group, labels, n_boot, seed)
                for name in intervals:
                    row[name] = intervals[name]
            else:
                for label in labels:
                    row[label + "_lo"] = np.nan
                    row[label + "_hi"] = np.nan
            rows.append(row)
    return pd.DataFrame(rows)


def season_counts_per_drifter(table, label, season_a, season_b):
    """One row per drifter: its alarms (n_a, n_b) and its alarms with the label (label_a, label_b) in the two seasons."""
    drifter_ids = pd.Index(table["id"].unique(), name="id")
    counts = pd.DataFrame(index=drifter_ids)
    for season, name in [(season_a, "a"), (season_b, "b")]:
        in_season = table[table["season"] == season]
        with_label = in_season[in_season["label"] == label]
        counts["n_" + name] = in_season.groupby("id").size().reindex(drifter_ids, fill_value=0)
        counts["label_" + name] = with_label.groupby("id").size().reindex(drifter_ids, fill_value=0)
    return counts


def season_difference_of(per_drifter):
    """The label's share in season a minus its share in season b (NaN if a season has no alarms)."""
    n_a = per_drifter["n_a"].sum()
    n_b = per_drifter["n_b"].sum()
    if n_a == 0 or n_b == 0:
        return np.nan
    share_a = per_drifter["label_a"].sum() / n_a
    share_b = per_drifter["label_b"].sum() / n_b
    return share_a - share_b


def season_difference(table, label, season_a, season_b, n_boot, seed):
    """The label's share in season_a minus its share in season_b, with a 95% interval from resampling whole drifters.

    Returns (difference, low, high, alarms in season_a, alarms in season_b)."""
    counts = season_counts_per_drifter(table, label, season_a, season_b)
    difference, low, high = ex.bootstrap_by_drifter(counts, season_difference_of, n_boot=n_boot, seed=seed)
    return difference, low, high, int(counts["n_a"].sum()), int(counts["n_b"].sum())
