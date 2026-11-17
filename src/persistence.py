"""Will the extreme last? (RQ3). The calculations for notebooks/04_persistence.ipynb.

The label ("did the satellite event this alarm belongs to go on for at least persist_days
after 'now'?") uses hindsight and is only for grading. Everything used to predict it must come
from days up to and including "now".
"""
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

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


def label_alarms(alarms, satellite_events, positions, match_km, now_offsets_days, persist_days, only_events_still_on=False):
    """One row per alarm and "now" offset, with the satellite event the alarm belongs to and the label.

    alarms: id, kind, onset_day, flag_day (one row per alarm).
    satellite_events: start, end, kind, lat, lon (one row per event; lat/lon is the cell centre).
    positions: id, day, lat, lon (one row per drifter-day with a reading).

    The alarm is linked to events exactly as file 02 decides whether it is a false alarm
    (ex.alarm_event_links: same kind, the event on within 3 days of the alarm day, its cell within
    match_km of the drifter on the alarm day). Among those events, the one whose cell is nearest
    to the drifter on the "now" day is the alarm's event for that "now".

    only_events_still_on=False is the rule the results use. True is for a sensitivity run only: the
    nearest linked event among those that have not ended before "now" (a row is then dropped for an
    ended event only if every linked event has ended).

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
            choices = linked
            if only_events_still_on:
                still_on = event_end[linked] >= np.datetime64(now_day)
                if still_on.any():
                    choices = linked[still_on]
            distance = ex.haversine_km(position[0], position[1], event_lat[choices], event_lon[choices])
            nearest = choices[int(np.argmin(distance))]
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


# ---------------------------------------------------------------------------
# Features: only what is known on the "now" day
# ---------------------------------------------------------------------------

DAYS_PER_YEAR = 365.25
CAUSES = ["movement", "flux", "residual"]
FEATURES = ["days_since_onset", "anomaly_now", "peak_so_far", "slope_3d", "slope_missing", "severity_now",
            "share_movement", "share_flux", "share_residual", "cause_movement", "cause_flux", "cause_residual", "cause_missing",
            "doy_sin", "doy_cos", "drogued_share", "is_warm"]
CAUSE_FEATURES = ["share_movement", "share_flux", "share_residual", "cause_movement", "cause_flux", "cause_residual", "cause_missing"]


def features_for_row(drifter_days, kind, onset_day, now_day, slope_days):
    """The drifter features of one alarm at one "now", from that drifter's rows of the daily table.

    drifter_days: day, sst1_corrected, anomaly, severity_warm, severity_cold, drogue (one row per day).
    The first step throws away every day after "now", so nothing later can be used.
    Anomalies are counted toward the extreme: as they are for a warm alarm, with the sign turned
    round for a cold one, so "bigger" always means "more extreme".
    """
    past = drifter_days[drifter_days["day"] <= now_day].sort_values("day")
    if kind == "warm":
        direction = 1.0
    else:
        direction = -1.0
    toward = direction * past["anomaly"].values
    day_number = (past["day"].values - np.datetime64(now_day)) / np.timedelta64(1, "D")   # 0 on "now", negative before

    features = {"days_since_onset": float((now_day - onset_day).days)}

    # the anomaly on the "now" day
    on_now_day = day_number == 0
    if on_now_day.any():
        features["anomaly_now"] = float(toward[on_now_day][0])
        severity_today = past["severity_" + kind].values[on_now_day][0]
    else:
        features["anomaly_now"] = np.nan
        severity_today = np.nan
    # the severity category on the "now" day (0 if the day is not past the threshold)
    if np.isnan(severity_today):
        features["severity_now"] = 0.0
    else:
        features["severity_now"] = float(severity_today)

    # the highest anomaly from the onset to "now", and the drogued share of those days
    since_onset = (past["day"].values >= np.datetime64(onset_day)) & np.isfinite(toward)
    if since_onset.any():
        features["peak_so_far"] = float(toward[since_onset].max())
    else:
        features["peak_so_far"] = np.nan
    has_reading = (past["day"].values >= np.datetime64(onset_day)) & past["sst1_corrected"].notna().values
    if has_reading.any():
        features["drogued_share"] = float(past["drogue"].values[has_reading].astype(float).mean())
    else:
        features["drogued_share"] = np.nan

    # the slope of the anomaly over the last slope_days days (deg C per day): a straight line through
    # the readings of those days; positive = still rising, negative = fading
    recent = (day_number >= -slope_days) & np.isfinite(toward)
    if recent.sum() >= 2:
        features["slope_3d"] = float(np.polyfit(day_number[recent], toward[recent], 1)[0])
        features["slope_missing"] = 0.0
    else:
        features["slope_3d"] = np.nan
        features["slope_missing"] = 1.0

    # the time of year as a point on a circle, so 31 December sits next to 1 January
    angle = 2 * np.pi * now_day.dayofyear / DAYS_PER_YEAR
    features["doy_sin"] = float(np.sin(angle))
    features["doy_cos"] = float(np.cos(angle))
    if kind == "warm":
        features["is_warm"] = 1.0
    else:
        features["is_warm"] = 0.0
    return features


def add_drifter_features(rows, daily, slope_days):
    """Add the drifter features to a table of alarm rows (id, kind, onset_day, now_day)."""
    days_of_drifter = {}
    for drifter_id, drifter_days in daily.groupby("id"):
        days_of_drifter[drifter_id] = drifter_days
    feature_rows = []
    for row in rows.itertuples():
        feature_rows.append(features_for_row(days_of_drifter[row.id], row.kind, row.onset_day, row.now_day, slope_days))
    feature_table = pd.DataFrame(feature_rows, index=rows.index)
    return pd.concat([rows, feature_table], axis=1)


def add_cause_features(rows, budget, share_clip):
    """Add file 03's pieces as a share of the rise, and its label, to a table of alarm rows.

    File 03 worked each row out from days up to "now" only. A row for which it had no usable window
    keeps missing shares and gets cause_missing = 1; it is not dropped. A share is cut off at
    +/- share_clip, because a share of a very small rise can be huge.
    """
    budget_columns = budget[["id", "kind", "flag_day", "now_offset_days", "rise", "label"] + CAUSES]
    budget_columns = budget_columns.rename(columns={"label": "cause_label"})
    out = rows.merge(budget_columns, on=["id", "kind", "flag_day", "now_offset_days"], how="left")
    if len(out) != len(rows):
        stop("file 03 has more than one row for an alarm and now-offset")

    usable = out["rise"].notna() & (out["rise"] != 0) & (out["cause_label"] != "unclear (gaps)")
    out["cause_missing"] = (~usable).astype(float)
    for cause in CAUSES:
        share = out[cause] / out["rise"]
        share = share.clip(-share_clip, share_clip)
        out["share_" + cause] = share.where(usable)
        out["cause_" + cause] = (out["cause_label"] == cause).astype(float)
    return out.drop(columns=["rise"] + CAUSES)


# ---------------------------------------------------------------------------
# Scores
# ---------------------------------------------------------------------------

def auc_score(labels, scores):
    """Area under the ROC curve: the chance that a row labelled 1 gets a higher score than a row
    labelled 0 (a tie counts as half). NaN if all labels are the same."""
    labels = np.asarray(labels)
    n_ones = int((labels == 1).sum())
    n_zeros = int((labels == 0).sum())
    if n_ones == 0 or n_zeros == 0:
        return np.nan
    ranks = pd.Series(np.asarray(scores, dtype=float)).rank().values     # tied scores share their average rank
    return float((ranks[labels == 1].sum() - n_ones * (n_ones + 1) / 2) / (n_ones * n_zeros))


def brier_score(labels, probabilities):
    """Mean squared difference between the predicted probability and what happened (0 is perfect)."""
    labels = np.asarray(labels, dtype=float)
    probabilities = np.asarray(probabilities, dtype=float)
    if len(labels) == 0:
        return np.nan
    return float(np.mean((probabilities - labels) ** 2))


def accuracy_score(labels, probabilities, cut_off=0.5):
    """Share of rows predicted right when a probability of at least cut_off counts as "persists"."""
    labels = np.asarray(labels)
    if len(labels) == 0:
        return np.nan
    predicted = (np.asarray(probabilities, dtype=float) >= cut_off).astype(int)
    return float(np.mean(predicted == labels))


# the names of the methods, as they appear in the tables
CLIMATOLOGY = "baseline A: climatology"
LASTED_LONG = "baseline B: lasted long"
MODEL = "logistic regression"
MODEL_NO_KIND_SEASON = "logistic regression without kind and season (sensitivity, not used to choose)"
KIND_AND_SEASON = ["is_warm", "doy_sin", "doy_cos"]
METRIC_NAMES = ["auc", "brier", "accuracy"]


def metric_value(metric_name, labels, values):
    """One score ("auc", "brier" or "accuracy") of a column of predictions."""
    if metric_name == "auc":
        return auc_score(labels, values)
    if metric_name == "brier":
        return brier_score(labels, values)
    return accuracy_score(labels, values)


def methods_table(with_model, with_variant):
    """Which prediction column each method uses for each score, one row per method.

    Baseline B uses days_since_onset itself as its score for the AUC, a one-feature logistic
    regression on it for the Brier score, and the cut-off (0 or 1) for the accuracy."""
    rows = [{"method": CLIMATOLOGY, "auc_column": "p_climatology", "brier_column": "p_climatology",
             "accuracy_column": "p_climatology"},
            {"method": LASTED_LONG, "auc_column": "days_since_onset", "brier_column": "p_lasted_long_logistic",
             "accuracy_column": "p_lasted_long"}]
    if with_model:
        rows.append({"method": MODEL, "auc_column": "p_model", "brier_column": "p_model", "accuracy_column": "p_model"})
    if with_variant:
        rows.append({"method": MODEL_NO_KIND_SEASON, "auc_column": "p_model_no_kind_season",
                     "brier_column": "p_model_no_kind_season", "accuracy_column": "p_model_no_kind_season"})
    return pd.DataFrame(rows)


def drifter_resamples(drifter_ids, n_bootstrap, seed):
    """n_bootstrap lists of row numbers, each made by drawing whole DRIFTERS with replacement and
    taking all rows of each drawn drifter (rows of one drifter are not independent)."""
    drifter_ids = np.asarray(drifter_ids)
    rows_of_drifter = []
    for drifter_id in np.unique(drifter_ids):
        rows_of_drifter.append(np.where(drifter_ids == drifter_id)[0])
    n_drifters = len(rows_of_drifter)
    random = np.random.default_rng(seed)
    resamples = []
    for b in range(n_bootstrap):
        drawn = random.integers(0, n_drifters, n_drifters)
        drawn_rows = []
        for d in drawn:
            drawn_rows.append(rows_of_drifter[d])
        resamples.append(np.concatenate(drawn_rows))
    return resamples


def bootstrap_intervals(table, methods, n_bootstrap, seed):
    """The three scores of each method with a 95% interval that resamples whole drifters.

    table: id, persists and the prediction columns named in `methods` (see methods_table).
    The same resamples are used for every method, so they can be compared. One row per method."""
    labels = table["persists"].values
    resamples = drifter_resamples(table["id"].values, n_bootstrap, seed)
    out = []
    for method in methods.itertuples(index=False):
        row = {"method": method.method, "rows": len(table), "drifters": int(table["id"].nunique())}
        for metric_name in METRIC_NAMES:
            values = table[getattr(method, metric_name + "_column")].values
            row[metric_name] = metric_value(metric_name, labels, values)
            resampled = np.full(n_bootstrap, np.nan)
            for b in range(n_bootstrap):
                resampled[b] = metric_value(metric_name, labels[resamples[b]], values[resamples[b]])
            if np.isfinite(resampled).any():
                row[metric_name + "_lo"] = float(np.nanpercentile(resampled, 2.5))
                row[metric_name + "_hi"] = float(np.nanpercentile(resampled, 97.5))
            else:
                row[metric_name + "_lo"] = np.nan
                row[metric_name + "_hi"] = np.nan
        out.append(row)
    return pd.DataFrame(out)


# ---------------------------------------------------------------------------
# The two baselines and the logistic regression (everything is fitted on the tune years only)
# ---------------------------------------------------------------------------

def choose_cutoff(days_since_onset, labels):
    """Baseline B's cut-off: predict "persists" when days_since_onset >= cut-off.

    The cut-off with the most rows right is chosen (the smallest one if several tie). One more
    than the largest value means "never predict persists"."""
    days_since_onset = np.asarray(days_since_onset, dtype=float)
    labels = np.asarray(labels)
    candidates = sorted(set(days_since_onset.tolist()))
    candidates.append(candidates[-1] + 1)
    best_cutoff = candidates[0]
    best_accuracy = -1.0
    for cutoff in candidates:
        accuracy = float(np.mean((days_since_onset >= cutoff).astype(int) == labels))
        if accuracy > best_accuracy:
            best_accuracy = accuracy
            best_cutoff = cutoff
    return best_cutoff


def scaled_inputs(table, feature_names, medians, means, spreads):
    """The model's inputs: missing values filled with the tune-year median, then each feature
    shifted and scaled with the tune-year mean and spread."""
    values = table[feature_names].astype(float).copy()
    for name in feature_names:
        values[name] = values[name].fillna(medians[name])
        values[name] = (values[name] - means[name]) / spreads[name]
    return values.values


def fit_logistic(tune, feature_names, min_rows_for_model):
    """A logistic regression on the tune-year rows, with the medians, means and spreads used to prepare its inputs.

    Returns a dict; its "model" is None (and "why_no_model" says why) if the tune years have
    fewer than min_rows_for_model rows or only one label."""
    fitted = {"feature_names": list(feature_names), "model": None, "why_no_model": ""}
    # the tune-year median (to fill gaps), mean and spread (to scale) of every feature
    medians = {}
    means = {}
    spreads = {}
    for name in feature_names:
        column = tune[name].astype(float)
        if column.notna().any():
            medians[name] = float(column.median())
        else:
            medians[name] = 0.0
        filled = column.fillna(medians[name])
        means[name] = float(filled.mean())
        spread = float(filled.std())
        if not spread > 0:
            spread = 1.0          # a feature that never changes in the tune years is left as it is
        spreads[name] = spread
    fitted["medians"] = medians
    fitted["means"] = means
    fitted["spreads"] = spreads

    if len(tune) < min_rows_for_model:
        fitted["why_no_model"] = f"only {len(tune)} tune-year rows (fewer than {min_rows_for_model})"
        return fitted
    if tune["persists"].nunique() < 2:
        fitted["why_no_model"] = "every tune-year row has the same label"
        return fitted
    model = LogisticRegression(max_iter=1000)
    model.fit(scaled_inputs(tune, feature_names, medians, means, spreads), tune["persists"].values)
    fitted["model"] = model
    return fitted


def logistic_probability(table, fitted):
    """The probability of persisting from a fit made by fit_logistic (NaN for every row if there is no model)."""
    if fitted["model"] is None:
        return np.full(len(table), np.nan)
    inputs = scaled_inputs(table, fitted["feature_names"], fitted["medians"], fitted["means"], fitted["spreads"])
    return fitted["model"].predict_proba(inputs)[:, 1]


def fit_on_tune_years(table, feature_names, min_rows_for_model):
    """Fit the two baselines and the logistic regression on the rows of the tune years ONLY.

    table: year_group, persists, days_since_onset and the feature columns. Returns a dict:
    climatology_share and cutoff_days (baselines A and B), days_model (baseline B's one-feature
    logistic regression on days_since_onset, None if the tune years have only one label) and the
    main logistic regression (see fit_logistic)."""
    tune = table[table["year_group"] == "tune"]
    if len(tune) == 0:
        stop("there are no tune-year rows to fit on")
    fitted = fit_logistic(tune, feature_names, min_rows_for_model)
    fitted["n_tune_rows"] = len(tune)
    fitted["climatology_share"] = float(tune["persists"].mean())
    fitted["cutoff_days"] = choose_cutoff(tune["days_since_onset"].values, tune["persists"].values)

    # baseline B's probability: a logistic regression on days_since_onset alone (2 numbers to fit,
    # so it is fitted whenever the tune years have both labels)
    fitted["days_model"] = None
    if tune["persists"].nunique() == 2:
        days_model = LogisticRegression(max_iter=1000)
        days_model.fit(tune[["days_since_onset"]].values.astype(float), tune["persists"].values)
        fitted["days_model"] = days_model
    return fitted


def add_predictions(table, fitted):
    """Add each method's predictions: p_climatology (baseline A), p_lasted_long (baseline B's cut-off,
    0 or 1), p_lasted_long_logistic (baseline B's probability) and p_model (the logistic regression)."""
    out = table.copy()
    out["p_climatology"] = fitted["climatology_share"]
    out["p_lasted_long"] = (out["days_since_onset"] >= fitted["cutoff_days"]).astype(float)
    if fitted["days_model"] is None:
        out["p_lasted_long_logistic"] = np.nan
    else:
        days = out[["days_since_onset"]].values.astype(float)
        out["p_lasted_long_logistic"] = fitted["days_model"].predict_proba(days)[:, 1]
    out["p_model"] = logistic_probability(out, fitted)
    return out


def coefficient_table(fitted):
    """The logistic regression's coefficients, largest effect first.

    Each feature was scaled, so a coefficient says how much one tune-year spread of that feature
    moves the log-odds of persisting."""
    model = fitted["model"]
    rows = []
    for name, coefficient in zip(fitted["feature_names"], model.coef_[0]):
        rows.append({"feature": name, "coefficient": float(coefficient), "size": abs(float(coefficient)),
                     "tune_mean": fitted["means"][name], "tune_spread": fitted["spreads"][name]})
    table = pd.DataFrame(rows).sort_values("size", ascending=False).drop(columns=["size"])
    intercept = pd.DataFrame([{"feature": "(intercept)", "coefficient": float(model.intercept_[0]),
                               "tune_mean": np.nan, "tune_spread": np.nan}])
    return pd.concat([table, intercept], ignore_index=True)


def score_all(predictions, methods, n_bootstrap, seed, split_by_kind):
    """Scores with drifter-bootstrap intervals for every method: tune and test years, each now-offset
    and all offsets together, and (if split_by_kind) warm and cold alarms separately as well as together."""
    kind_groups = ["all"]
    if split_by_kind:
        kind_groups = ["all", "warm", "cold"]
    parts = []
    for year_group in ["tune", "test"]:
        for kind_group in kind_groups:
            in_group = predictions[predictions["year_group"] == year_group]
            if kind_group != "all":
                in_group = in_group[in_group["kind"] == kind_group]
            subsets = []
            for offset in sorted(in_group["now_offset_days"].unique().tolist()):
                subsets.append((str(offset), in_group[in_group["now_offset_days"] == offset]))
            subsets.append(("all", in_group))
            for offset_name, subset in subsets:
                if len(subset) == 0:
                    continue
                part = bootstrap_intervals(subset, methods, n_bootstrap, seed)
                part.insert(0, "now_offset_days", offset_name)
                part.insert(0, "kind", kind_group)
                part.insert(0, "year_group", year_group)
                parts.append(part)
    return pd.concat(parts, ignore_index=True)


# ---------------------------------------------------------------------------
# Calibration, the ROC curve and the sensitivity runs
# ---------------------------------------------------------------------------

def calibration_table(labels, probabilities, bin_width):
    """Rows grouped by predicted probability (bins of bin_width): how many, the mean prediction,
    and the share that really persisted (NaN for an empty bin)."""
    labels = np.asarray(labels, dtype=float)
    probabilities = np.asarray(probabilities, dtype=float)
    n_bins = int(round(1 / bin_width))
    edges = np.round(np.linspace(0, 1, n_bins + 1), 10)
    # the bin of each row: bin i holds edges[i] <= p < edges[i + 1] (a probability of exactly 1 goes in the last bin)
    bins = np.digitize(probabilities, edges[1:-1])
    rows = []
    for i in range(n_bins):
        in_bin = bins == i
        row = {"bin_lo": edges[i], "bin_hi": edges[i + 1], "rows": int(in_bin.sum()),
               "mean_predicted": np.nan, "share_persisted": np.nan}
        if in_bin.any():
            row["mean_predicted"] = float(probabilities[in_bin].mean())
            row["share_persisted"] = float(labels[in_bin].mean())
        rows.append(row)
    return pd.DataFrame(rows)


def roc_points(labels, scores):
    """The ROC curve: for every score used as a cut-off (highest first), the share of rows labelled 0
    at or above it (false positive rate) and the share of rows labelled 1 (true positive rate)."""
    labels = np.asarray(labels)
    scores = np.asarray(scores, dtype=float)
    n_ones = (labels == 1).sum()
    n_zeros = (labels == 0).sum()
    false_positive_rate = [0.0]
    true_positive_rate = [0.0]
    for cutoff in np.unique(scores)[::-1]:
        above = scores >= cutoff
        false_positive_rate.append(float((above & (labels == 0)).sum() / n_zeros))
        true_positive_rate.append(float((above & (labels == 1)).sum() / n_ones))
    return pd.DataFrame({"false_positive_rate": false_positive_rate, "true_positive_rate": true_positive_rate})


def score_variant(table, feature_names, min_rows_for_model, n_bootstrap, seed):
    """Fit the climatology and the logistic regression on the tune years of one sensitivity table and
    score both (tune and test years, each now-offset and all together, warm and cold together).

    Returns the scores and, if no model could be fitted, the reason (else an empty text)."""
    tune = table[table["year_group"] == "tune"]
    fitted = fit_logistic(tune, feature_names, min_rows_for_model)
    predictions = table.copy()
    predictions["p_climatology"] = float(tune["persists"].mean())
    predictions["p_model"] = logistic_probability(predictions, fitted)
    methods = pd.DataFrame([{"method": CLIMATOLOGY, "auc_column": "p_climatology", "brier_column": "p_climatology",
                             "accuracy_column": "p_climatology"},
                            {"method": MODEL, "auc_column": "p_model", "brier_column": "p_model", "accuracy_column": "p_model"}])
    scores = score_all(predictions, methods, n_bootstrap, seed, split_by_kind=False)
    return scores, fitted["why_no_model"]
