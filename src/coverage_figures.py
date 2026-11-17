"""The figures of notebooks/05_coverage.ipynb, drawn only from the tables the notebook saved.

Every function takes the table(s) it draws, a `settings` dict and the file to save to, and returns the figure.
settings holds: tune_years, test_years (each (first, last)), match_km, best_km, box (lat_min, lat_max, lon_min,
lon_max), and for the maps map_lat, map_lon, land (True on land cells) and min_events_on_map.
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import PercentFormatter

# colours (colour-blind safe): one per kind of event; tune years drawn lighter than test years
KIND_COLOURS = {"warm": "#CC3311", "cold": "#0077BB"}
YEAR_ALPHA = {"tune": 0.45, "test": 1.0}
YEAR_LINES = {"tune": "--", "test": "-"}
DAY_COLOURS = {"all days": "#555555", "satellite cell past the line": "#AA3377"}
MEASURE_COLOURS = {"share_covered": "#555555", "detection_rate": "#AA3377", "detection_rate_strict": "#CCBB44"}
MEASURE_NAMES = {"share_covered": "share covered", "detection_rate": "headline detection rate",
                 "detection_rate_strict": "strict detection rate"}
REFERENCE_GREY = "#555555"
BOX_COLOUR = "#FF3366"
FEW_EVENTS_GREY = "#E8E8E8"
LAND_GREY = "#BBBBBB"
SEASON_NAMES = ["DJF", "MAM", "JJA", "SON"]


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def year_name(settings, year_group):
    """ "tune years 2003-2014" or "test years 2015-2022"."""
    years = settings[year_group + "_years"]
    return f"{year_group} years {years[0]}-{years[1]}"


def show_percent(ax):
    """Write the y axis as percentages."""
    ax.yaxis.set_major_formatter(PercentFormatter(1.0))


def draw_best_distance(ax, settings):
    """A dashed vertical line at the best distance."""
    ax.axvline(settings["best_km"], color=REFERENCE_GREY, linestyle="--", linewidth=1.2,
               label=f"best distance ({settings['best_km']} km)")


def best_distance_handle(settings):
    """The legend entry of the best-distance line."""
    return Line2D([], [], color=REFERENCE_GREY, linestyle="--", linewidth=1.2, label=f"best distance ({settings['best_km']} km)")


def kind_and_year_handles(settings):
    """Legend entries: the two kinds (colours) and the two year groups (light and full)."""
    return [Patch(color=KIND_COLOURS["warm"], label="warm events"), Patch(color=KIND_COLOURS["cold"], label="cold events"),
            Patch(color="#666666", alpha=YEAR_ALPHA["tune"], label=year_name(settings, "tune")),
            Patch(color="#666666", alpha=YEAR_ALPHA["test"], label=year_name(settings, "test"))]


def save(fig, path):
    """Save a figure at 200 dpi."""
    fig.savefig(path, dpi=200, bbox_inches="tight")


def draw_box_and_land(ax, settings):
    """Grey land, the outline of the drifter box, and the map axes."""
    land_layer = np.where(settings["land"], 1.0, np.nan)
    ax.pcolormesh(settings["map_lon"], settings["map_lat"], land_layer, cmap=ListedColormap([LAND_GREY]), shading="nearest")
    box = settings["box"]
    ax.add_patch(Rectangle((box["lon_min"], box["lat_min"]), box["lon_max"] - box["lon_min"], box["lat_max"] - box["lat_min"],
                           fill=False, edgecolor=BOX_COLOUR, linewidth=2.0))
    ax.set_xlabel("longitude (deg E)")
    ax.set_aspect("equal")


def bars_by_distance(ax, table, column):
    """Bars of one share at each distance: warm tune, warm test, cold tune, cold test."""
    distances = sorted(table["distance_km"].unique().tolist())
    positions = np.arange(len(distances))
    width = 0.2
    n = 0
    for kind in ["warm", "cold"]:
        for year_group in ["tune", "test"]:
            rows = table[(table["kind"] == kind) & (table["year_group"] == year_group)].set_index("distance_km").reindex(distances)
            ax.bar(positions + (n - 1.5) * width, rows[column], width, color=KIND_COLOURS[kind], alpha=YEAR_ALPHA[year_group],
                   edgecolor=KIND_COLOURS[kind])
            n += 1
    distance_labels = []
    for distance in distances:
        distance_labels.append(f"{distance} km")
    ax.set_xticks(positions)
    ax.set_xticklabels(distance_labels)
    ax.set_xlabel("matching distance")
    show_percent(ax)


def longitude_for_label(value, box):
    """A longitude block edge as it should be written: notebook 05 adds 360 to longitudes west of the box's
    western edge (so a box across the dateline stays in order); for a box that does not cross it, that is
    taken off again here."""
    if box["lon_min"] <= box["lon_max"] and value >= 360:
        return value - 360
    return value


def season_of(month):
    """DJF, MAM, JJA or SON for a calendar month (1 to 12)."""
    return SEASON_NAMES[month % 12 // 3]


# ---------------------------------------------------------------------------
# The ten figures
# ---------------------------------------------------------------------------

def coverage_by_distance(coverage, settings, path):
    """Figure 1: share of events covered at each matching distance; events inside the box and all events."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
    for ax, column, title in [(axes[0], "share_covered_inside_box", "events inside the box"),
                              (axes[1], "share_covered", "all events (as file 02)")]:
        bars_by_distance(ax, coverage, column)
        ax.set_title(title, fontsize=10)
    axes[0].set_ylabel("share of events covered")
    fig.legend(handles=kind_and_year_handles(settings), loc="lower center", ncol=4, fontsize=8, frameon=False)
    fig.suptitle("Share of satellite events with a drifter within each matching distance", fontsize=10)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    save(fig, path)
    return fig


def coverage_by_year(by_year, settings, path):
    """Figure 2: share of events covered at file 02's distance by year, and the drifters per year underneath."""
    at_distance = by_year[by_year["distance_km"] == settings["match_km"]]
    fig, axes = plt.subplots(2, 1, figsize=(11, 6.5), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    top = axes[0]
    bottom = axes[1]
    for kind in ["warm", "cold"]:
        rows = at_distance[at_distance["kind"] == kind].sort_values("year")
        top.plot(rows["year"], rows["share_covered_inside_box"], color=KIND_COLOURS[kind], marker="o", label=f"{kind}, inside the box")
        top.plot(rows["year"], rows["share_covered"], color=KIND_COLOURS[kind], linestyle=":", linewidth=1.2, label=f"{kind}, all events")

    # the drifters in the box each year (the same for both kinds)
    drifters = at_distance[at_distance["kind"] == at_distance["kind"].iloc[0]].sort_values("year")
    bottom.bar(drifters["year"], drifters["drifters"], color="#666666")

    # the test years shaded in both panels
    test_years = settings["test_years"]
    for ax in axes:
        ax.axvspan(test_years[0] - 0.5, test_years[1] + 0.5, color="#E6E6E6", zorder=0)
    top.text(settings["tune_years"][0] - 0.3, 0.97, year_name(settings, "tune"), transform=top.get_xaxis_transform(),
             fontsize=8, va="top")
    top.text(test_years[0] - 0.3, 0.97, year_name(settings, "test") + " (shaded)", transform=top.get_xaxis_transform(),
             fontsize=8, va="top")
    top.set_ylabel(f"share of events covered at {settings['match_km']} km")
    show_percent(top)
    bottom.set_ylabel("drifters in the box")
    bottom.set_xlabel("year (start of the event)")
    # one tick for every second year, written as whole years
    all_years = sorted(at_distance["year"].unique().tolist())
    tick_years = all_years[::2]
    tick_labels = []
    for year in tick_years:
        tick_labels.append(str(year))
    bottom.set_xticks(tick_years)
    bottom.set_xticklabels(tick_labels)
    handles, labels = top.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, fontsize=8, frameon=False)
    fig.suptitle(f"Share of satellite events covered at {settings['match_km']} km by year, and the drifters in the box per year",
                 fontsize=10)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    save(fig, path)
    return fig


def coverage_map(cell_events, settings, path):
    """Figure 3: map of the share of events covered at file 02's distance per grid cell, warm and cold.

    cell_events: one row per event with kind, i_lat, j_lon and covered_<match_km>km."""
    covered_column = f"covered_{settings['match_km']}km"
    per_cell = cell_events.groupby(["kind", "i_lat", "j_lon"]).agg(events=(covered_column, "size"),
                                                                   covered=(covered_column, "sum")).reset_index()
    per_cell["share_covered"] = per_cell["covered"] / per_cell["events"]
    enough_all = per_cell["events"] >= settings["min_events_on_map"]
    largest_share = 1.0
    if enough_all.any():
        largest_share = max(float(per_cell.loc[enough_all, "share_covered"].max()), 0.01)

    land = np.asarray(settings["land"])
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.6), sharey=True, layout="constrained")
    image = None
    for ax, kind in zip(axes, ["warm", "cold"]):
        kind_cells = per_cell[per_cell["kind"] == kind]
        enough = (kind_cells["events"] >= settings["min_events_on_map"]).values
        share_grid = np.full(land.shape, np.nan)
        few_grid = np.full(land.shape, np.nan)
        share_grid[kind_cells["i_lat"].values[enough], kind_cells["j_lon"].values[enough]] = kind_cells["share_covered"].values[enough]
        few_grid[kind_cells["i_lat"].values[~enough], kind_cells["j_lon"].values[~enough]] = 1.0
        image = ax.pcolormesh(settings["map_lon"], settings["map_lat"], share_grid, cmap="viridis", vmin=0, vmax=largest_share,
                              shading="nearest")
        ax.pcolormesh(settings["map_lon"], settings["map_lat"], few_grid, cmap=ListedColormap([FEW_EVENTS_GREY]), shading="nearest")
        draw_box_and_land(ax, settings)
        ax.set_title(f"{kind} events", fontsize=10)
    axes[0].set_ylabel("latitude (deg N)")
    colour_bar = fig.colorbar(image, ax=axes, shrink=0.85, label=f"share of events covered at {settings['match_km']} km")
    colour_bar.ax.yaxis.set_major_formatter(PercentFormatter(1.0))
    legend_handles = [Patch(facecolor=FEW_EVENTS_GREY, edgecolor="#999999",
                            label=f"cell with fewer than {settings['min_events_on_map']} events of the kind (share not shown)"),
                      Patch(facecolor=LAND_GREY, edgecolor="#999999", label="land"),
                      Line2D([], [], color=BOX_COLOUR, linewidth=2.0, label="drifter box")]
    fig.legend(handles=legend_handles, loc="outside lower center", ncol=3, fontsize=8, frameon=False)
    fig.suptitle(f"Share of satellite events covered at {settings['match_km']} km per grid cell", fontsize=10)
    save(fig, path)
    return fig


def coverage_season_region(by_season, by_region, settings, path):
    """Figure 4: share of events covered at file 02's distance by season, by latitude block and by longitude block."""
    match_km = settings["match_km"]
    box = settings["box"]
    season_table = by_season[by_season["distance_km"] == match_km]
    latitude_table = by_region[(by_region["distance_km"] == match_km) & (by_region["block_of"] == "latitude")]
    longitude_table = by_region[(by_region["distance_km"] == match_km) & (by_region["block_of"] == "longitude")]

    # the order and the label of the groups in each panel
    panels = [("season", season_table, "season", SEASON_NAMES, SEASON_NAMES)]
    latitude_order = sorted(latitude_table["block_from_deg"].unique().tolist())
    latitude_labels = []
    for value in latitude_order:
        to_value = latitude_table[latitude_table["block_from_deg"] == value]["block_to_deg"].iloc[0]
        latitude_labels.append(f"{value:.0f}-{to_value:.0f}")
    panels.append(("latitude block (deg N)", latitude_table, "block_from_deg", latitude_order, latitude_labels))
    # longitude blocks: written (and ordered) as real longitudes, not with the 360 notebook 05 added west of the box
    longitude_values = sorted(longitude_table["block_from_deg"].unique().tolist())
    shown_values = []
    for value in longitude_values:
        shown_values.append(longitude_for_label(value, box))
    longitude_order = []
    longitude_labels = []
    for position in np.argsort(shown_values, kind="stable"):
        value = longitude_values[position]
        to_value = longitude_table[longitude_table["block_from_deg"] == value]["block_to_deg"].iloc[0]
        longitude_order.append(value)
        longitude_labels.append(f"{longitude_for_label(value, box):.0f}-{longitude_for_label(to_value, box):.0f}")
    panels.append(("longitude block (deg E)", longitude_table, "block_from_deg", longitude_order, longitude_labels))

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8), sharey=True)
    for ax, (x_name, table, group_column, order, labels) in zip(axes, panels):
        positions = np.arange(len(order))
        for n, kind in enumerate(["warm", "cold"]):
            rows = table[table["kind"] == kind].set_index(group_column).reindex(order)
            offset = (n - 0.5) * 0.38
            ax.bar(positions + offset, rows["share_covered_inside_box"], 0.38, color=KIND_COLOURS[kind])
            ax.plot(positions + offset, rows["share_covered"], linestyle="none", marker="_", markersize=14, markeredgewidth=2,
                    color="black")
        ax.set_xticks(positions)
        ax.set_xticklabels(labels, fontsize=8, rotation=45)
        ax.set_xlabel(x_name)
        show_percent(ax)
    axes[0].set_ylabel(f"share of events covered at {match_km} km")
    legend_handles = [Patch(color=KIND_COLOURS["warm"], label="warm, inside the box"),
                      Patch(color=KIND_COLOURS["cold"], label="cold, inside the box"),
                      Line2D([], [], color="black", marker="_", markersize=14, markeredgewidth=2, linestyle="none",
                             label="all events, including the border (notebook 02)")]
    fig.legend(handles=legend_handles, loc="lower center", ncol=3, fontsize=8, frameon=False)
    fig.suptitle(f"Share of satellite events covered at {match_km} km by season, by latitude block and by longitude block "
                 "(tune and test years together)", fontsize=10)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    save(fig, path)
    return fig


def subsample_curve(subsample, settings, path):
    """Figure 5: share of events covered against the share of drifters kept, with the 5th-95th percentile band."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
    versions = [("all events (as file 02)", "-", 0.25), ("events inside the box", ":", 0.12)]
    for ax, year_group in zip(axes, ["tune", "test"]):
        for kind in ["warm", "cold"]:
            for events_counted, line_style, band_alpha in versions:
                rows = subsample[(subsample["year_group"] == year_group) & (subsample["kind"] == kind) &
                                 (subsample["events_counted"] == events_counted)].sort_values("share_of_drifters")
                ax.plot(rows["share_of_drifters"], rows["share_covered_mean"], color=KIND_COLOURS[kind], linestyle=line_style,
                        marker="o", markersize=4)
                ax.fill_between(rows["share_of_drifters"], rows["share_covered_p05"], rows["share_covered_p95"],
                                color=KIND_COLOURS[kind], alpha=band_alpha, linewidth=0)
        ax.set_title(year_name(settings, year_group), fontsize=10)
        ax.set_xlabel("share of the drifters kept")
        ax.xaxis.set_major_formatter(PercentFormatter(1.0))
        show_percent(ax)
    axes[0].set_ylabel(f"share of events covered at {settings['match_km']} km")
    legend_handles = [Patch(color=KIND_COLOURS["warm"], label="warm"), Patch(color=KIND_COLOURS["cold"], label="cold"),
                      Line2D([], [], color="#333333", linestyle="-", label="all events (as file 02)"),
                      Line2D([], [], color="#333333", linestyle=":", label="events inside the box"),
                      Patch(color="#999999", alpha=0.3, label="5th-95th percentile of the repeats")]
    fig.legend(handles=legend_handles, loc="lower center", ncol=5, fontsize=8, frameon=False)
    fig.suptitle(f"Share of satellite events covered at {settings['match_km']} km with a random share of the drifters kept",
                 fontsize=10)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    save(fig, path)
    return fig


def agreement_by_distance(agreement, settings, path):
    """Figure 6: correlation of the drifter and satellite anomalies by distance bin, all days and satellite-extreme days."""
    table = agreement.copy()
    table["bin_middle_km"] = (table["bin_lo_km"] + table["bin_hi_km"]) / 2
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
    for ax, year_group in zip(axes, ["tune", "test"]):
        for days_name in ["all days", "satellite cell past the line"]:
            rows = table[(table["year_group"] == year_group) & (table["days"] == days_name)].sort_values("bin_middle_km")
            errors = [rows["correlation"] - rows["correlation_lo"], rows["correlation_hi"] - rows["correlation"]]
            ax.errorbar(rows["bin_middle_km"], rows["correlation"], yerr=errors, color=DAY_COLOURS[days_name], marker="o", capsize=4,
                        label=days_name)
        draw_best_distance(ax, settings)
        ax.set_title(year_name(settings, year_group), fontsize=10)
        ax.set_xlabel("distance between the drifter and the satellite cell (km, middle of the bin)")
        ax.legend(fontsize=8)
    axes[0].set_ylabel("correlation of the two anomalies")
    fig.suptitle("Correlation of the drifter and satellite anomalies by distance bin (95% intervals, drifters resampled)", fontsize=10)
    fig.tight_layout()
    save(fig, path)
    return fig


def detection_by_distance(detector, settings, path):
    """Figure 7: share covered, headline and strict detection rate at each distance, one row of panels each;
    warm and cold, events inside the box; test years in full colour, tune years lighter."""
    distances = sorted(detector["distance_km"].unique().tolist())
    axis_labels = {"share_covered": "share of events covered (%)",
                   "detection_rate": "headline detection rate\n(% of covered events)",
                   "detection_rate_strict": "strict detection rate\n(% of covered events)"}
    measures = list(MEASURE_COLOURS.keys())
    kinds = ["warm", "cold"]
    fig, axes = plt.subplots(len(measures), 2, figsize=(12, 3.2 * len(measures)), sharex=True, squeeze=False)
    for row in range(len(measures)):
        measure = measures[row]
        for column in range(2):
            ax = axes[row, column]
            kind = kinds[column]
            for year_group in ["tune", "test"]:
                rows = detector[(detector["kind"] == kind) & (detector["year_group"] == year_group)].sort_values("distance_km")
                ax.plot(rows["distance_km"], rows[measure + "_inside_box"], color=MEASURE_COLOURS[measure],
                        alpha=YEAR_ALPHA[year_group], linestyle=YEAR_LINES[year_group], marker="o")
            draw_best_distance(ax, settings)
            ax.set_xticks(distances)
            show_percent(ax)
            if row == 0:
                ax.set_title(f"{kind} events, inside the box", fontsize=10)
            if row == len(measures) - 1:
                ax.set_xlabel("matching distance (km)")
            if column == 0:
                ax.set_ylabel(axis_labels[measure])
    legend_handles = [Line2D([], [], color="#333333", alpha=YEAR_ALPHA["tune"], linestyle="--", label=year_name(settings, "tune")),
                      Line2D([], [], color="#333333", linestyle="-", label=year_name(settings, "test")),
                      best_distance_handle(settings)]
    fig.legend(handles=legend_handles, loc="lower center", ncol=3, fontsize=8, frameon=False)
    fig.suptitle("Share covered, headline and strict detection rate at each matching distance, events inside the box", fontsize=10)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    save(fig, path)
    return fig


def status_agreement(agreement, settings, path):
    """Figure 8: status agreement (both past the line among pairs where either is) by distance bin, both day sets."""
    table = agreement.copy()
    table["bin_middle_km"] = (table["bin_lo_km"] + table["bin_hi_km"]) / 2
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
    for ax, days_name in zip(axes, ["all days", "satellite cell past the line"]):
        for kind in ["warm", "cold"]:
            measure = "status_agreement_" + kind
            for year_group in ["tune", "test"]:
                rows = table[(table["days"] == days_name) & (table["year_group"] == year_group)].sort_values("bin_middle_km")
                errors = [rows[measure] - rows[measure + "_lo"], rows[measure + "_hi"] - rows[measure]]
                ax.errorbar(rows["bin_middle_km"], rows[measure], yerr=errors, color=KIND_COLOURS[kind], alpha=YEAR_ALPHA[year_group],
                            linestyle=YEAR_LINES[year_group], marker="o", capsize=3)
        draw_best_distance(ax, settings)
        ax.set_title(days_name, fontsize=10)
        ax.set_xlabel("distance between the drifter and the satellite cell (km, middle of the bin)")
        show_percent(ax)
    axes[0].set_ylabel("status agreement (%):\npairs with both past the line / pairs with either past the line", fontsize=8)
    legend_handles = [Line2D([], [], color=KIND_COLOURS["warm"], marker="o", label="warm line"),
                      Line2D([], [], color=KIND_COLOURS["cold"], marker="o", label="cold line"),
                      Line2D([], [], color="#333333", alpha=YEAR_ALPHA["tune"], linestyle="--", label=year_name(settings, "tune")),
                      Line2D([], [], color="#333333", linestyle="-", label=year_name(settings, "test")),
                      best_distance_handle(settings)]
    fig.legend(handles=legend_handles, loc="lower center", ncol=5, fontsize=8, frameon=False)
    fig.suptitle("Status agreement of the drifter and the satellite by distance bin (95% intervals, drifters resampled)", fontsize=10)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    save(fig, path)
    return fig


def share_of_events_flagged(detector, settings, path):
    """Figure 9: share of all events flagged (covered and detected, headline rule) at each matching distance."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
    for ax, column, title in [(axes[0], "share_of_all_events_flagged_inside_box", "events inside the box"),
                              (axes[1], "share_of_all_events_flagged", "all events (as file 02)")]:
        bars_by_distance(ax, detector, column)
        ax.set_title(title, fontsize=10)
    axes[0].set_ylabel("share of all events flagged")
    fig.legend(handles=kind_and_year_handles(settings), loc="lower center", ncol=4, fontsize=8, frameon=False)
    fig.suptitle("Share of all satellite events with an alarm on while a drifter was within the matching distance", fontsize=10)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    save(fig, path)
    return fig


def year_season_heatmap(events, settings, path):
    """Figure 10: share of events covered at file 02's distance by year (rows) and season (columns), warm and cold,
    events inside the box.

    events: one row per event with kind, start, inside_box and covered_<match_km>km."""
    covered_column = f"covered_{settings['match_km']}km"
    inside = events[events["inside_box"]].copy()
    inside["year"] = inside["start"].dt.year
    seasons = []
    for month in inside["start"].dt.month:
        seasons.append(season_of(month))
    inside["season"] = seasons
    years = sorted(inside["year"].unique().tolist())

    # the share covered and the number of events in each year and season, for each kind
    tables = {}
    counts = {}
    min_events = settings["min_events_on_map"]
    for kind in ["warm", "cold"]:
        kind_events = inside[inside["kind"] == kind]
        table = kind_events.groupby(["year", "season"])[covered_column].mean().unstack("season")
        tables[kind] = table.reindex(index=years, columns=SEASON_NAMES).astype(float)
        count_table = kind_events.groupby(["year", "season"]).size().unstack("season")
        counts[kind] = count_table.reindex(index=years, columns=SEASON_NAMES).fillna(0).astype(int)
    largest_share = 0.01
    for kind in ["warm", "cold"]:
        if np.isfinite(tables[kind].values).any():
            largest_share = max(largest_share, float(np.nanmax(tables[kind].values)))

    test_years = settings["test_years"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 8.5), layout="constrained")
    image = None
    for ax, kind in zip(axes, ["warm", "cold"]):
        values = tables[kind].values
        event_counts = counts[kind].values
        image = ax.imshow(values, cmap="viridis", vmin=0, vmax=largest_share, aspect="auto")
        # the share and the number of events in each square; squares with few events are hatched instead
        for i in range(values.shape[0]):
            for j in range(values.shape[1]):
                if event_counts[i, j] < min_events:
                    ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor="white", edgecolor="#999999", hatch="///"))
                    ax.text(j, i, f"n={event_counts[i, j]}", ha="center", va="center", fontsize=6, color="black")
                    continue
                if values[i, j] > 0.5 * largest_share:
                    text_colour = "black"
                else:
                    text_colour = "white"
                ax.text(j, i, f"{values[i, j]:.0%}\nn={event_counts[i, j]}", ha="center", va="center", fontsize=6,
                        color=text_colour)
        # a line between the tune and the test years
        if test_years[0] in years and years.index(test_years[0]) > 0:
            ax.axhline(years.index(test_years[0]) - 0.5, color="white", linewidth=2)
        year_labels = []
        for year in years:
            if test_years[0] <= year <= test_years[1]:
                year_labels.append(f"{year} (test)")
            else:
                year_labels.append(f"{year} (tune)")
        ax.set_xticks(range(len(SEASON_NAMES)))
        ax.set_xticklabels(SEASON_NAMES)
        ax.set_yticks(range(len(years)))
        ax.set_yticklabels(year_labels, fontsize=8)
        ax.set_xlabel("season (start of the event)")
        ax.set_title(f"{kind} events, inside the box", fontsize=10)
    colour_bar = fig.colorbar(image, ax=axes, shrink=0.6, label=f"share of events covered at {settings['match_km']} km")
    colour_bar.ax.yaxis.set_major_formatter(PercentFormatter(1.0))
    few_handle = Patch(facecolor="white", edgecolor="#999999", hatch="///",
                       label=f"fewer than {min_events} events (share not shown); n = number of events in the square")
    fig.legend(handles=[few_handle], loc="outside lower center", fontsize=8, frameon=False)
    fig.suptitle(f"Share of satellite events covered at {settings['match_km']} km by year and season "
                 "(white line: start of the test years)", fontsize=10)
    save(fig, path)
    return fig
