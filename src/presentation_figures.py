"""Slide-sized figures (notebook 06), drawn from tables the notebook builds out of the saved results.

Every plotting function takes its table(s), a settings dict and the file to save to, and returns the figure.
The colours are the ones of src/coverage_figures.py.
"""
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch, Rectangle
from matplotlib.ticker import PercentFormatter

from . import extremes as ex
from .coverage_figures import BOX_COLOUR, KIND_COLOURS, LAND_GREY, MEASURE_COLOURS, REFERENCE_GREY

SLIDE_SIZE = (13.33, 7.5)
SLIDE_DPI = 300                                # high resolution, so the figures stay sharp on a projector
ACCENT = MEASURE_COLOURS["detection_rate"]     # the one accent colour, for a single series that matters
MIDDLE_GREY = "#999999"
AFTER_ALPHA = 0.35                             # figure B: alarms that rang after the event ended are drawn this light
GRID_GREY = "#DDDDDD"


def stop(message):
    """Stop with a plain message."""
    raise RuntimeError(message)


# ---------------------------------------------------------------------------
# Slide style
# ---------------------------------------------------------------------------

def slide_style():
    """Large text, thin lines, a light grid and no top or right spines, for every figure drawn after this."""
    plt.rcParams["figure.facecolor"] = "white"
    plt.rcParams["savefig.facecolor"] = "white"
    plt.rcParams["font.size"] = 14
    plt.rcParams["axes.titlesize"] = 16
    plt.rcParams["axes.labelsize"] = 16
    plt.rcParams["xtick.labelsize"] = 13
    plt.rcParams["ytick.labelsize"] = 13
    plt.rcParams["legend.fontsize"] = 13
    plt.rcParams["figure.titlesize"] = 18
    plt.rcParams["lines.linewidth"] = 1.5
    plt.rcParams["axes.linewidth"] = 0.8
    plt.rcParams["axes.grid"] = True
    plt.rcParams["grid.color"] = GRID_GREY
    plt.rcParams["grid.linewidth"] = 0.6
    plt.rcParams["axes.axisbelow"] = True
    plt.rcParams["axes.spines.top"] = False
    plt.rcParams["axes.spines.right"] = False


def save(fig, path, tight=False):
    """Save a slide figure at SLIDE_DPI dots per inch; tight=True crops the empty margins (with a small pad)."""
    if tight:
        fig.savefig(path, dpi=SLIDE_DPI, bbox_inches="tight", pad_inches=0.15)
    else:
        fig.savefig(path, dpi=SLIDE_DPI)


def show_percent(ax):
    """Write the y axis as percentages."""
    ax.yaxis.set_major_formatter(PercentFormatter(1.0))


def whole_percent_ticks(ax, top, max_ticks):
    """Ticks from 0 to top in the smallest of these steps that gives at most max_ticks ticks, written as whole percents."""
    step = None
    for candidate in [0.05, 0.1, 0.2, 0.25, 0.5]:
        n_ticks = int(round(top / candidate)) + 1
        if n_ticks <= max_ticks:
            step = candidate
            break
    if step is None:
        stop(f"no tick step gives at most {max_ticks} ticks up to {top}")
    ax.set_yticks(np.arange(0, top + step / 2, step))
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))


def need_columns(table, columns, file_name):
    """Stop with the file and column names if a column is missing."""
    for column in columns:
        if column not in table.columns:
            stop(f"{file_name} has no column {column!r}")


# ---------------------------------------------------------------------------
# Figure B: picking the two cases and building their daily series
# ---------------------------------------------------------------------------

def order_candidates(table, closeness_column):
    """Candidates sorted by closeness (smallest first), then the longest event, then the earliest start, then the cell."""
    ordered = table.copy()
    ordered["minus_duration"] = -ordered["duration_days"]
    ordered = ordered.sort_values([closeness_column, "minus_duration", "start", "i_lat", "j_lon"])
    return ordered.drop(columns="minus_duration")


def near_drifter_days(event, positions, match_km):
    """The drifter-days within match_km of the event's cell on a day of the event (id, day, distance_km)."""
    in_event = (positions["day"] >= event["start"]) & (positions["day"] <= event["end"])
    days = positions[in_event].copy()
    days["distance_km"] = ex.haversine_km(days["lat"].values, days["lon"].values, event["lat"], event["lon"])
    near = days[days["distance_km"] <= match_km]
    return near[["id", "day", "distance_km"]]


def ringing_drifter(event, flags, positions, match_km):
    """The drifter whose alarm of the event's kind rang on the event's first strict-hit day while within match_km."""
    ring_day = event["start"] + pd.Timedelta(days=int(event["delay_days"]))
    same_kind = flags["kind"] == event["kind"]
    on_ring_day = flags["flag_day"] == ring_day
    rung = flags[same_kind & on_ring_day]
    near = near_drifter_days(event, positions, match_km)
    near_that_day = near[near["day"] == ring_day]
    ids = sorted(set(rung["id"]) & set(near_that_day["id"]))
    if len(ids) == 0:
        stop(f"no alarm rang near the event in cell ({event['i_lat']}, {event['j_lon']}) on {ring_day.date()}")
    return ids[0]


def covering_drifter(event, positions, match_km):
    """The drifter with the most days within match_km of the event's cell during the event (ties: the lowest id)."""
    near = near_drifter_days(event, positions, match_km)
    if len(near) == 0:
        stop(f"no drifter was near the event in cell ({event['i_lat']}, {event['j_lon']})")
    days_per_drifter = near.groupby("id").size()
    most_days = days_per_drifter.max()
    ids = sorted(days_per_drifter[days_per_drifter == most_days].index)
    return ids[0]


def has_alarm_during(event, near_ids, active_days):
    """True if any of the drifters near the event had an alarm of the event's kind on during the event."""
    same_kind = active_days["kind"] == event["kind"]
    near_drifter = active_days["id"].isin(near_ids)
    in_event = (active_days["day"] >= event["start"]) & (active_days["day"] <= event["end"])
    return bool((same_kind & near_drifter & in_event).any())


def alarm_rang_after(days, ring_days, event_end):
    """For each day: True if the latest ring day on or before it comes after event_end (False if there is none)."""
    rings = np.sort(pd.DatetimeIndex(ring_days).values)
    day_values = pd.DatetimeIndex(days).values
    owner = np.searchsorted(rings, day_values, "right") - 1
    rang_after = np.zeros(len(day_values), dtype=bool)
    for n in range(len(day_values)):
        if owner[n] >= 0:
            rang_after[n] = rings[owner[n]] > np.datetime64(event_end)
    return rang_after


def series_window(event, days_before, days_after_start, days_after_end):
    """The first and last day of the plotted window around an event."""
    first = event["start"] - pd.Timedelta(days=days_before)
    last = max(event["start"] + pd.Timedelta(days=days_after_start), event["end"] + pd.Timedelta(days=days_after_end))
    return first, last


def cell_anomaly_series(sst_days, sst_values, coefficients, coefficient_years, gap_by_year, gap_years, settings_normal):
    """The satellite anomaly of one cell (OISST minus the saved normal of each day's year) and its warm line.

    coefficients: (years, coefficients) of the cell; gap_by_year: (years, 366) warm gaps of the cell."""
    days = pd.DatetimeIndex(sst_days)
    anomaly = np.full(len(days), np.nan)
    warm_line = np.full(len(days), np.nan)
    t_days = ex.to_days(days.values)
    for n in range(len(days)):
        year = days[n].year
        if year not in coefficient_years or year not in gap_years:
            continue
        design = ex.harmonic_design(np.array([t_days[n]]), settings_normal["n_harm"], settings_normal["trend"],
                                    settings_normal["t_ref_days"])
        normal = float((design @ coefficients[coefficient_years.index(year)]).item())
        anomaly[n] = sst_values[n] - normal
        warm_line[n] = gap_by_year[gap_years.index(year), days[n].dayofyear - 1]
    return anomaly, warm_line


# ---------------------------------------------------------------------------
# The figures
# ---------------------------------------------------------------------------

def draw_land(ax, settings):
    """Grey land, as in the grid-cell map of src/coverage_figures.py."""
    land_layer = np.where(settings["land"], 1.0, np.nan)
    ax.pcolormesh(settings["map_lon"], settings["map_lat"], land_layer, cmap=ListedColormap([LAND_GREY]), shading="nearest")


def study_area_map(positions, settings, path):
    """Figure A: the drifter box, its border, land and the drifter positions of the test years."""
    box = settings["box"]
    border = settings["border_deg"]
    fig, ax = plt.subplots(figsize=SLIDE_SIZE)
    draw_land(ax, settings)
    ax.scatter(positions["lon"], positions["lat"], s=2, color=REFERENCE_GREY, alpha=0.25, linewidths=0)
    ax.add_patch(Rectangle((box["lon_min"], box["lat_min"]), box["lon_max"] - box["lon_min"], box["lat_max"] - box["lat_min"],
                           fill=False, edgecolor=BOX_COLOUR, linewidth=2.0))
    ax.add_patch(Rectangle((box["lon_min"] - border, box["lat_min"] - border), box["lon_max"] - box["lon_min"] + 2 * border,
                           box["lat_max"] - box["lat_min"] + 2 * border, fill=False, edgecolor=REFERENCE_GREY,
                           linewidth=1.0, linestyle="--"))
    ax.set_xlim(box["lon_min"] - border - 0.5, box["lon_max"] + border + 0.5)
    ax.set_ylim(box["lat_min"] - border - 0.5, box["lat_max"] + border + 0.5)
    ax.set_aspect("equal")
    ax.set_xlabel("longitude (deg E)")
    ax.set_ylabel("latitude (deg N)")
    map_years = settings["map_years"]
    legend_handles = [Line2D([], [], color=BOX_COLOUR, linewidth=2.0, label="drifter box"),
                      Line2D([], [], color=REFERENCE_GREY, linewidth=1.0, linestyle="--", label=f"{border}-degree border"),
                      Line2D([], [], color=REFERENCE_GREY, marker="o", linestyle="none", markersize=4, alpha=0.5,
                             label=f"drifter daily positions {map_years[0]}-{map_years[1]}"),
                      Patch(facecolor=LAND_GREY, label="land")]
    fig.legend(handles=legend_handles, loc="lower center", ncol=4, frameon=False)
    ax.set_title(f"Study area: drifter box {box['lon_min']}-{box['lon_max']} E, {box['lat_min']}-{box['lat_max']} N, "
                 f"drifter positions {map_years[0]}-{map_years[1]}")
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    save(fig, path, tight=True)
    return fig


def worked_example_panel(ax, alarm_ax, case_series, case, settings):
    """One case: satellite anomaly, warm line, event period, drifter anomaly, and the alarm bar underneath."""
    warm = KIND_COLOURS["warm"]
    days = case_series["day"]
    ax.axvspan(case["start"], case["end"] + pd.Timedelta(days=1), color=warm, alpha=0.12, linewidth=0)
    ax.plot(days, case_series["satellite_anomaly"], color=REFERENCE_GREY, linewidth=1.5)
    ax.plot(days, case_series["warm_line"], color=warm, linewidth=1.2, linestyle="--")
    near = case_series["drifter_near"].values.astype(bool)
    ax.scatter(days[near], case_series["drifter_anomaly"][near], s=30, color=warm, zorder=3)
    ax.scatter(days[~near], case_series["drifter_anomaly"][~near], s=30, facecolors="white", edgecolors=warm, zorder=3)
    ax.axhline(0, color=MIDDLE_GREY, linewidth=0.8)
    ax.set_ylabel("anomaly (deg C)")
    ax.set_title(f"{case['case']}: cell {case['lat']:.3f} N, {case['lon']:.3f} E, drifter {case['drifter_id']}", fontsize=14)

    # the alarm bar: one block per "on" day, a mark on each ring day; alarms that rang after the event ended are lighter
    is_on = case_series["alarm_on"].astype(bool)
    is_after = case_series["alarm_after_event"].astype(bool)
    on_days = case_series[is_on & ~is_after]["day"]
    on_days_after = case_series[is_on & is_after]["day"]
    if len(on_days) > 0:
        alarm_ax.bar(on_days, 0.5, width=1.0, bottom=0.25, align="edge", color=warm, linewidth=0)
    if len(on_days_after) > 0:
        alarm_ax.bar(on_days_after, 0.5, width=1.0, bottom=0.25, align="edge", color=warm, alpha=AFTER_ALPHA, linewidth=0)
    is_ring = case_series["ring_day"].astype(bool)
    for day in case_series[is_ring & ~is_after]["day"]:
        alarm_ax.plot([day, day], [0.05, 0.95], color="black", linewidth=2.0)
    for day in case_series[is_ring & is_after]["day"]:
        alarm_ax.plot([day, day], [0.05, 0.95], color="black", alpha=AFTER_ALPHA, linewidth=2.0)
    alarm_ax.set_ylim(0, 1)
    alarm_ax.set_yticks([])
    alarm_ax.grid(False)
    alarm_ax.set_ylabel("alarm", rotation=0, ha="right", va="center")
    alarm_ax.set_xlim(days.min(), days.max() + pd.Timedelta(days=1))
    ax.set_xlim(days.min(), days.max() + pd.Timedelta(days=1))
    alarm_ax.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=3, maxticks=6))
    alarm_ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%Y"))


def worked_example(series, cases, settings, path):
    """Figure B: a detected and a missed warm case, each as a daily series with its alarm bar."""
    fig, axes = plt.subplots(2, 2, figsize=SLIDE_SIZE, gridspec_kw={"height_ratios": [5, 1]}, sharex="col")
    for column in range(len(cases)):
        case = cases.iloc[column]
        case_series = series[series["case"] == case["case"]].sort_values("day")
        worked_example_panel(axes[0, column], axes[1, column], case_series, case, settings)
    warm = KIND_COLOURS["warm"]
    legend_handles = [Line2D([], [], color=REFERENCE_GREY, linewidth=1.5, label="satellite anomaly of the cell"),
                      Line2D([], [], color=warm, linewidth=1.2, linestyle="--", label="warm line (90th percentile)"),
                      Patch(facecolor=warm, alpha=0.12, label="satellite event"),
                      Line2D([], [], color=warm, marker="o", linestyle="none", label=f"drifter anomaly, within {settings['match_km']} km"),
                      Line2D([], [], color=warm, marker="o", markerfacecolor="white", linestyle="none",
                             label=f"drifter anomaly, farther than {settings['match_km']} km"),
                      Patch(facecolor=warm, label="alarm on"),
                      Line2D([], [], color="black", linewidth=2.0, label="alarm rings"),
                      Patch(facecolor=warm, alpha=AFTER_ALPHA, label="alarm after the event ended")]
    fig.legend(handles=legend_handles, loc="lower center", ncol=4, frameon=False, fontsize=12)
    test_years = settings["test_years"]
    fig.suptitle(f"Two warm events, test years {test_years[0]}-{test_years[1]}: daily anomalies (deg C) of the satellite cell "
                 "and of the drifter")
    fig.tight_layout(rect=(0, 0.12, 1, 1))
    save(fig, path)
    return fig


def pipeline_diagram(labels, path):
    """Figure C: the method as boxes from left to right. labels: list of (title, detail)."""
    # a shorter canvas and a y range that just holds the boxes and the title, so there is little empty space
    fig, ax = plt.subplots(figsize=(SLIDE_SIZE[0], 5.0))
    ax.set_xlim(0, 1)
    ax.set_ylim(0.22, 0.84)
    ax.axis("off")
    n_boxes = len(labels)
    gap = 0.035
    width = (1 - gap * (n_boxes + 1)) / n_boxes
    height = 0.44
    bottom = 0.28
    title_top = bottom + height - 0.03
    body_top = bottom + height - 0.16       # the same start for the body text in every box, under a two-line title
    for n in range(n_boxes):
        left = gap + n * (width + gap)
        ax.add_patch(FancyBboxPatch((left, bottom), width, height, boxstyle="round,pad=0.005,rounding_size=0.015",
                                    facecolor="white", edgecolor=REFERENCE_GREY, linewidth=1.2))
        title, detail = labels[n]
        ax.text(left + width / 2, title_top, title, ha="center", va="top", fontsize=15, fontweight="bold")
        ax.text(left + width / 2, body_top, detail, ha="center", va="top", fontsize=13, color=REFERENCE_GREY)
        if n < n_boxes - 1:
            arrow = FancyArrowPatch((left + width + 0.004, bottom + height / 2), (left + width + gap - 0.004, bottom + height / 2),
                                    arrowstyle="-|>", mutation_scale=18, color=REFERENCE_GREY, linewidth=1.2)
            ax.add_patch(arrow)
    ax.text(0.5, bottom + height + 0.05, "Method: from the satellite normal to the scores", ha="center", va="bottom", fontsize=18)
    save(fig, path, tight=True)
    return fig


def persistence_auc(table, settings, path):
    """Figure D: AUC with 95% intervals for the model and baseline B, with a line at 0.5."""
    fig, ax = plt.subplots(figsize=SLIDE_SIZE)
    positions = np.arange(len(table))
    for n in range(len(table)):
        if table["is_model"].iloc[n]:
            colour = ACCENT
        else:
            colour = MIDDLE_GREY
        auc = table["auc"].iloc[n]
        low = table["auc_lo"].iloc[n]
        high = table["auc_hi"].iloc[n]
        ax.plot([positions[n], positions[n]], [low, high], color=colour, linewidth=2.0)
        ax.plot(positions[n], auc, marker="o", markersize=12, color=colour, linestyle="none")
        # the value is written to the right of the dot, clear of the interval line
        ax.text(positions[n] + 0.06, auc, f"{auc:.3f}", ha="left", va="center", fontsize=14)
    ax.axhline(0.5, color=REFERENCE_GREY, linestyle="--", linewidth=1.2, label="AUC 0.5")
    ax.set_xticks(positions)
    ax.set_xticklabels(table["method_label"])
    ax.set_xlim(-0.6, len(table) - 0.4)
    ax.set_ylim(0.4, 0.7)
    ax.set_ylabel("AUC (dot) and 95% interval (line)")
    ax.legend(loc="upper right", frameon=False)
    test_years = settings["test_years"]
    ax.set_title(f"AUC of the persistence predictions, test years {test_years[0]}-{test_years[1]}")
    fig.tight_layout()
    save(fig, path)
    return fig


def planted_depth(table, settings, path):
    """Figure E: share of named labels that were wrong and share of all windows left unclear, one group of bars per scenario.

    table: scenario_label, measure, share (the scenarios in the order they are drawn)."""
    measure_colours = {"share of named labels that were wrong": ACCENT, "share of all windows left unclear": LAND_GREY}
    scenario_labels = list(table["scenario_label"].drop_duplicates())
    fig, ax = plt.subplots(figsize=SLIDE_SIZE)
    group_positions = np.arange(len(scenario_labels))
    width = 0.35
    for n, measure in enumerate(measure_colours):
        rows = table[table["measure"] == measure].set_index("scenario_label").reindex(scenario_labels)
        bar_positions = group_positions + (n - 0.5) * width
        ax.bar(bar_positions, rows["share"], width, color=measure_colours[measure], label=measure)
        for k in range(len(scenario_labels)):
            value = rows["share"].iloc[k]
            ax.text(bar_positions[k], value + 0.01, f"{value:.0%}", ha="center", va="bottom", fontsize=14)
    ax.set_xticks(group_positions)
    ax.set_xticklabels(scenario_labels)
    # ticks (and gridlines) stop at 100%; the band above it holds the legend
    ax.set_ylim(0, 1.25)
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    show_percent(ax)
    ax.set_ylabel("share (percent)")
    ax.legend(loc="upper left", ncol=2, frameon=False)
    ax.set_title("Planted-data test: wrong named labels and unclear windows, by planted true mixed-layer depth")
    fig.tight_layout()
    save(fig, path)
    return fig


def detection_vs_chance(table, settings, path):
    """Figure F1: per-heatwave detection rate and the two chance baselines, headline and strict, warm and cold."""
    series_colours = {"detector": ACCENT, "chance, anywhere": LAND_GREY, "chance, season kept": MIDDLE_GREY}
    groups = []
    for kind in ["warm", "cold"]:
        for rule in ["headline", "strict"]:
            groups.append((kind, rule))
    fig, ax = plt.subplots(figsize=SLIDE_SIZE)
    group_positions = np.arange(len(groups))
    width = 0.26
    for n, series_name in enumerate(series_colours):
        values = []
        lower = []
        upper = []
        for kind, rule in groups:
            same_kind = table["kind"] == kind
            same_rule = table["rule"] == rule
            same_series = table["series"] == series_name
            row = table[same_kind & same_rule & same_series].iloc[0]
            values.append(row["value"])
            lower.append(row["value"] - row["lo"])
            upper.append(row["hi"] - row["value"])
        ax.bar(group_positions + (n - 1) * width, values, width, yerr=[lower, upper], capsize=5, color=series_colours[series_name],
               label=series_name, error_kw={"linewidth": 1.0})
    group_labels = []
    for kind, rule in groups:
        group_labels.append(f"{kind}\n{rule} rule")
    ax.set_xticks(group_positions)
    ax.set_xticklabels(group_labels)
    for tick_label, (kind, rule) in zip(ax.get_xticklabels(), groups):
        tick_label.set_color(KIND_COLOURS[kind])
    show_percent(ax)
    ax.set_ylabel("share of covered heatwaves caught")
    ax.legend(loc="upper right", frameon=False)
    test_years = settings["test_years"]
    ax.set_title(f"Detection rate per heatwave and the chance baselines, test years {test_years[0]}-{test_years[1]} "
                 "(95% intervals)")
    fig.tight_layout()
    save(fig, path)
    return fig


def cause_by_season(table, settings, path):
    """Figure F2: share of movement, flux and residual among the named labels by season, with 95% intervals."""
    label_colours = {"movement": ACCENT, "flux": LAND_GREY, "residual": MIDDLE_GREY}
    seasons = ["DJF", "MAM", "JJA", "SON"]
    fig, ax = plt.subplots(figsize=SLIDE_SIZE)
    season_positions = np.arange(len(seasons))
    width = 0.26
    for n, label in enumerate(label_colours):
        rows = table[table["label"] == label].set_index("season").reindex(seasons)
        lower = rows["share"] - rows["lo"]
        upper = rows["hi"] - rows["share"]
        ax.bar(season_positions + (n - 1) * width, rows["share"], width, yerr=[lower, upper], capsize=5,
               color=label_colours[label], label=label, error_kw={"linewidth": 1.0})
    tick_labels = []
    counts = table.drop_duplicates("season").set_index("season").reindex(seasons)
    for season in seasons:
        tick_labels.append(f"{season}\nn={int(counts.loc[season, 'n'])}")
    ax.set_xticks(season_positions)
    ax.set_xticklabels(tick_labels)
    show_percent(ax)
    ax.set_ylabel("share of alarms with a named cause")
    ax.legend(loc="upper left", frameon=False)
    ax.set_title("Cause of each alarm by season, alarms with a named cause, warm and cold together (95% intervals)")
    fig.tight_layout()
    save(fig, path)
    return fig


def fleet_size(table, kind, settings, path):
    """Figure F3: share of events covered against fleet size for one kind, one line per distance, a dashed line at the target."""
    colour = KIND_COLOURS[kind]
    distance_alpha = {0: 0.4, 1: 0.7, 2: 1.0}
    distances = sorted(table["distance_km"].unique().tolist())
    fig, ax = plt.subplots(figsize=SLIDE_SIZE)
    markers = ["o", "s", "^"]
    for n in range(len(distances)):
        line = table[table["distance_km"] == distances[n]].sort_values("multiplier")
        alpha = distance_alpha.get(n, 1.0)
        ax.fill_between(line["multiplier"], line["p2_5"], line["p97_5"], color=colour, alpha=0.12, linewidth=0)
        ax.plot(line["multiplier"], line["mean"], color=colour, alpha=alpha, marker=markers[n % len(markers)],
                label=f"{distances[n]} km")
    ax.axhline(settings["coverage_line"], color=REFERENCE_GREY, linestyle="--", linewidth=1.2,
               label=f"{settings['coverage_line']:.0%}")
    ax.set_xticks(sorted(table["multiplier"].unique().tolist()))
    ax.set_ylim(0, 1.0)
    show_percent(ax)
    ax.set_xlabel("fleet size (multiple of the real fleet)")
    ax.set_ylabel("share of events covered")
    ax.legend(loc="lower right", frameon=False, title="matching distance")
    test_years = settings["test_years"]
    ax.set_title(f"Share of {kind} events inside the box covered against fleet size, test years {test_years[0]}-{test_years[1]}\n"
                 "(mean and 2.5-97.5% of the draws)")
    fig.tight_layout()
    save(fig, path)
    return fig


def distance_scores(table, settings, path):
    """Figure F4: share covered, headline and strict detection rate at each distance, warm and cold, one small panel each."""
    measures = ["share covered", "headline detection rate", "strict detection rate"]
    axis_labels = {"share covered": "share of events covered", "headline detection rate": "share of covered events caught",
                   "strict detection rate": "share of covered events caught"}
    distances = sorted(table["distance_km"].unique().tolist())
    fig, axes = plt.subplots(1, len(measures), figsize=SLIDE_SIZE)
    positions = np.arange(len(distances))
    width = 0.38
    for column in range(len(measures)):
        ax = axes[column]
        for n, kind in enumerate(["warm", "cold"]):
            same_kind = table["kind"] == kind
            same_measure = table["measure"] == measures[column]
            rows = table[same_kind & same_measure].set_index("distance_km").reindex(distances)
            ax.bar(positions + (n - 0.5) * width, rows["value"], width, color=KIND_COLOURS[kind], label=kind)
        distance_labels = []
        for distance in distances:
            distance_labels.append(f"{distance} km")
        ax.set_xticks(positions)
        ax.set_xticklabels(distance_labels)
        y_top = settings["distance_y_top"][measures[column]]
        ax.set_ylim(0, y_top)
        whole_percent_ticks(ax, y_top, 7)
        ax.set_title(measures[column])
        ax.set_ylabel(axis_labels[measures[column]])
    axes[0].legend(loc="upper left", frameon=False)
    test_years = settings["test_years"]
    fig.suptitle(f"Coverage and detection rates at each matching distance, all events, "
                 f"test years {test_years[0]}-{test_years[1]}")
    fig.tight_layout()
    save(fig, path)
    return fig
