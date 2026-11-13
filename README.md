# Project Proposal: Explaining Marine Temperature Extremes in the Kuroshio 

**Group:** Group 9

**Members:** Kexi Zhang, Lefika Kauta, Xinke Li, Mohammed Rashed Ali Alshabbani Alketbi, Tishaylan Gungudoo

## 1. Project Overview

Marine temperature alerts usually tell us that a place is unusually warm, but not why. In the Kuroshio region, warm water can appear because the current carries it in from elsewhere, because the sea surface heats locally through the air above it, or through a mix of both. The cause matters because warm water carried in by a current may persist longer than locally generated warming, affecting how fisheries, aquaculture operators and coastal communities interpret and respond to these events.

We propose a monitoring tool that follows drifting ocean buoys from the Global Drifter Program through the Kuroshio region. For each new hourly reading, it will:

1. compare the buoy's temperature with what is normal for that place and time of year,
2. flag the reading if it is unusually warm, and
3. estimate how much of the warming was carried in as the buoy moved into warmer water, and how much formed along the buoy's path.

The tool is a transparent monitoring aid, not a black-box forecast. It will also report how many drifters are nearby to indicate how well each alert is supported by available observations.

**Scope.** We use near-surface temperature and velocity data from the drifters, and we test the tool by replaying past data as if it were arriving live. We do not claim to predict ocean currents, estimate economic losses, or provide an operational warning service.

## 2. Research Questions and Objectives

### Research Questions

* **RQ1 – Detection:** Using only historical data, can an anomaly-based detector identify temperature extremes more effectively than a simple raw-temperature threshold?
* **RQ2 – Explanation:** When temperature rises above normal, can drifter data distinguish whether the observed warming was carried into the region by ocean currents or formed along the drifter's path, and is the latter consistent with ERA5 weather data?
* **RQ3 – Persistence:** Is the dominant cause identified when an alarm is triggered associated with the subsequent duration of the warm event?
* **RQ4 – Coverage:** Where, and how often, is drifter coverage sufficient to support reliable temperature-extreme detection?

### Objectives

* Develop and evaluate an anomaly-based detector for identifying unusually warm sea surface temperatures from hourly GDP drifter data.
* Distinguish whether detected warming is more consistent with heat carried in by ocean currents or warming formed along the drifter's path, and assess whether the identified cause is associated with event persistence.
* Assess the spatial and temporal coverage of GDP drifters to determine where and when the proposed detection approach can be reliably applied.

## 3. Background and Significance

### Background and Previous Research

The Kuroshio carries warm water northeastward along southern Japan, and changes in its path can affect coastal sea surface temperatures. The Japan Meteorological Agency (2025) reported that the latest Kuroshio Large Meander lasted from August 2017 to April 2025, making it the longest recorded event since 1965. During this period, summer temperatures off Tokai-Kanto were around 3°C above the historical average and sometimes reached anomalies of 5°C (Sugimoto, 2025). These unusually warm conditions may result from current-driven heat transport, local air-sea heating, or a combination of both. Previous research further suggests that transport-driven marine heatwaves can persist longer and extend deeper than those driven primarily by air-sea heat exchange (Zhao et al., 2026).

Existing marine heatwave monitoring tools, such as the Marine Heatwave Tracker and NOAA Coral Reef Watch's Marine Heatwave Watch, use gridded sea surface temperature data to identify unusually warm conditions (Schlegel, n.d.; NOAA Coral Reef Watch, n.d.). While these tools are useful for showing where warming occurs, they do not directly explain whether the heat was transported into a region by ocean currents or formed locally. GDP drifters provide a different perspective because they record position, velocity and near-surface temperature while moving with the water (Elipot et al., 2016; Elipot et al., 2022a).

Our project uses the non-diurnal temperature variable sst1. Each reading is compared with a seasonal normal for the same 1° grid cell, calculated from 2003–2014 data. ERA5 weather and heat-flux data are used to check whether the formed-in-place component is consistent with local atmospheric heating (Copernicus Climate Change Service, 2018). Our dataset contains around 1.70 million hourly readings from 831 drifters. This provides sufficient data to test the detector, although coverage varies between years and locations.

### Why This Matters

Current-driven warming can behave differently from warming associated with local atmospheric conditions, particularly in its persistence and depth. Distinguishing between these mechanisms can therefore provide more informative context for interpreting a temperature alert than simply identifying that unusually warm conditions are present.

This distinction is particularly relevant to marine-dependent industries. Changes in ocean temperature and currents can affect fishing grounds, operating conditions and aquaculture activities. The Fisheries Agency of Japan (2025) reports that changes in the marine environment are already affecting fisheries, aquaculture and coastal businesses.

Kushimoto, within our study region, provides a relevant case study. The town produces around 1,085 tonnes of farmed Pacific bluefin tuna and 1,131 tonnes of red sea bream, with reported production values of approximately ¥4.101 billion and ¥867 million, respectively (Wakayama Prefecture, 2022). These figures do not establish a causal relationship between temperature extremes and economic losses. Instead, they illustrate the scale of marine industries potentially exposed to changing ocean conditions and the value of providing clearer information about the mechanisms behind temperature extremes.

## 4. Data and Study Region

- **Region:** Kuroshio and its Extension, 130–150°E and 28–40°N
- **Time period:** 2003–2022, with 2003–2014 used as the historical baseline and 2015–2022 used for testing
- **Variables:** Longitude, latitude, velocity, fitted non-diurnal sea surface temperature (`sst1`) and associated quality/uncertainty variables
- **Observations:** 1,701,931 hourly readings from 831 drifters before cleaning
- **Selection:** Drifter observations within the study region are filtered using temperature quality, uncertainty and plausibility criteria

Our group has chosen the Kuroshio and its Extension, 130–150°E and 28–40°N, and selected the drifter data by longitude and latitude. The region contains 1,701,931 hourly readings from 831 drifters. The archive runs from March 1990 to October 2022, but only 1.25% of readings are from before 2003, so we use 2003–2022 (2022 ends on 31 October). Our analysis uses the fitted non-diurnal sea surface temperature (`sst1`), which removes the daily day–night cycle so that it reflects changes over several days. We use it to build a normal temperature for each 1° square and time of year from 2003–2014, and compare later readings with that normal.

<p align="center">
  <img src="figures/flag_counts.png" width="500">
  <br>
  <em>Figure 1: Quality of SST estimatess using flags</em>
</p>

We cleaned the data with three filters. First, we kept only readings with quality flag 5, meaning both the temperature estimate and its uncertainty are within the expected range, which keeps 95.1% of readings. Second, we kept only readings whose standard uncertainty (`err_sst1`) is at most 0.3 K, which removes a further 0.20% where the fit was unreliable, including a short episode in one drifter in March 2011 where the fitted temperature was physically impossible. Third, we kept only `sst1` between 2 and 32 °C, limits we chose for plausibility, which removes 510 readings (about 0.03%) from three drifters, such as readings of 43.7 °C. After cleaning, 1,613,946 readings (94.8%) from 798 drifters remain.

## 5. Initial Analysis

The first step of our analysis was to investigate the availability of sufficient data to test our solution. We plotted the number of hourly observations obtained each year. This revealed an average number of observations ranging from approximately 40,000 - 10,000 observations per year; the highest number of observations coming from 2009 and 2011 (approx. > 140,000 observations).
<p align="center">
  <img src="figures/coverage_by_year.png" width="500">
  <br>
  <em>Figure 2: Observations by year</em>
</p>


These findings were found to positively correlate with the number of drifters in the region, as obtained from an accompanying graph showing the number of drifters each year. The shape of these graphs allowed us to select a split for our data; pre-2014 (for our baseline and historical data, as this contains the majority of our observations) and post-2014 (for our testing). As mentioned in the section above, this data was concluded to be reliable as per observation of the corresponding sst flags (the vast majority of which, rated a 5 for best quality).

The next step would be to determine whether we had enough coverage of our selected region. A data density map of the region showed us a relatively high coverage all around the landmass of Japan within the region.
<p align="center">
   <img src="figures/data_density.png" width="45%">
   <img src="figures/turbo_heatmap.png" width="45%">
<br>
   <em>Figure 3: Data Density Map (Left) and SST Heat Map (Right)</em>
</p>
This accompanied by a heatmap of SST confirmed our ability to investigate entirety of our box with very few sections missing data. The heatmap also helped us visualize the relatively high temperature of the current along the Eastern coast of Japan. This finding would help us infer a method of investigating the warming and movement of the current (to be developed under Proposed Method). 

The final step was to look at the SST and anomaly readings themselves. By extracting drifter data and grouping observations by year, we were able to analyze the seasonal changes in temperature; with all data depicting lower average SST from January to May, and significant rises between June and October (August-September being the warmest period). 
<p align="center">
  <img src="figures/sst1_years/sst1_2010.png" width="500"><br>
  <img src="figures/avg_sst1_years/sst1_2010.png" width="500"><br>
  <em>Figure 4: Recorded drifter SST [2010] (above), Average SST [2010] (bottom)</em>
</p>

This data poses useful as we can infer an expected rise/drop in SST given a particular time of year and can help detect anomalous readings. Average annual anomaly data suggests lower but more fluctuating anomaly pre-2014 and larger but more consistent anomaly post-2014. This may be relevant for future quality control measures when testing our solution, e.g, accounting for high variance or bias.

![Figure 5: Average annual SST by year](figures/sst_smooth_years/avg_sst_per_year.png)
*Figure 5: Average annual SST by year*

## 6. Proposed Method

1. **Data preparation:** We will use hourly GDP drifter observations within the Kuroshio study region and apply quality-control filters to temperature and velocity data. A seasonal normal will be estimated for each 1° grid cell and time of year using the 2003–2014 baseline period. Temperature anomalies will then be calculated as the difference between each observation and its corresponding seasonal normal.

2. **Analysis/model:** We will first detect unusually warm conditions using the temperature anomaly. For detected events, changes in temperature along each drifter's path will be separated into two components: warming associated with movement into warmer water ("carried in") and warming that occurs along the drifter's path ("formed along the path"). We will also examine whether the dominant component at the time of detection is associated with the subsequent duration of the warm event.

3. **Baseline/comparison:** The anomaly-based detector will be compared with a simple raw-temperature threshold to determine whether accounting for location and season improves detection. The main historical baseline will use 2003–2014 data, with 2015–2022 reserved for testing.

4. **Evaluation:** We will evaluate detection performance on the held-out test period and examine whether formed-along-path warming is consistent with ERA5 atmospheric heat-flux data. Independent satellite SST data from Himawari-8 may also be used to check detected events. Drifter coverage will be assessed to identify where and when the detector has sufficient observational support.

5. **Final product:** The final product will be a transparent monitoring tool that reports the temperature anomaly, the likely dominant warming mechanism, event persistence and available drifter coverage. It is intended as a monitoring and interpretation aid rather than an operational forecasting system.
   
## 7. Expected Outcomes

- A tested anomaly-based method for detecting unusually warm sea surface temperatures relative to the normal conditions for each location and time of year.
- A transparent explanation of whether detected warming is more consistent with heat carried in by ocean currents or warming formed along the drifter's path, together with an assessment of how the dominant mechanism relates to event persistence.
- A spatial and temporal coverage assessment showing where GDP drifter observations are sufficient to support reliable detection, allowing users to interpret alerts in the context of the available data.

## 8. Scope and Limitations

Briefly define what your group can realistically accomplish.

Majority of the data we'll be using comes from the Global Drifters Program Dataset which contributes several caveats to consider. Firstly, even after filtering for drifters specific to our region, the GDP dataset still yields over 1 million observations. This makes certain computation very time-consuming and demanding on our local memory. To mitigate this, we have thought to save data locally but even still, some files are too large to be pushed into the repository and require other means of sharing/tracking. 

Within the GDP dataset, we must also acknowledge that the SST data we have are not live readings and rather fitted models; therefore, they may also carry some bias of their own and must not be treated as raw readings. Furthermore, determining the cause of the unusual SST detections may require consideration of factors such as cloud cover, rainfall, winds, etc. We have decided that we will make use of the ERA5 Reanalysis Datasets, which give us access to more external features and data that may be useful to our research. For the sake of this problem, we will not look into finding all the factors that may play a role in unusual readings (as that would be too complex due to time constraints and limited experience with geography and meteorology) and rather focus on the variables is provided by GDP and ERA5. Note that the usage of an external dataset may also add more difficulty as we are not explicitly provided with documentation and functions similar to that of GDP datasets.

The satellite reference (NOAA OISST, as served by CoastWatch ERDDAP) is missing 1,180 days, almost all in 1992–1998. We have not filled this gap; the seasonal normal and thresholds are fitted on the days that exist (see section 10 for details and for the check of how much this matters).

From our proposed method, we may face a challenge when it comes to determining whether we can trust our method of determining whether the current has shifted paths or been heated locally, as there may be several instances whereby it is a mix of both. This would require that we research the key features of localized heating and path shifting and then attribute some sort of metric score to the level of contribution either factor had to play in the anomalous reading.

## 9. Timeline and Group Plan

| Week | Milestone | Main work | Responsibility |
| ----- | --------- | --------- | -------------- |
| 1–2 | Project selection | Select the project problem and Kuroshio study region; conduct initial data exploration and background research | Group |
| 3–4 | Proposal / README | Complete data preprocessing and initial analysis; finalise background research and develop the proposed method | Group |
| 5 | Poster session | Prepare the project poster using proposal and initial-analysis results; collect feedback from teaching staff and peers | Group |
| 6–7 | Method development and testing | Implement and test the anomaly detector and carried-in vs formed-along-path analysis; continue research and interpretation | Lefika Kauta, Mohammed Rashed Ali Alshabbani Alketbi, Tishaylan Gungudoo (analysis); Kexi Zhang, Xinke Li (research and interpretation) |
| 8 | Evaluation | Evaluate detection performance, event persistence, ERA5/Himawari checks and drifter coverage | Lefika Kauta, Mohammed Rashed Ali Alshabbani Alketbi, Tishaylan Gungudoo |
| 9 | Results and report drafting | Produce final results and figures; interpret findings and draft written content | Group |
| 10 | Presentation | Finalise and deliver the group presentation | Group |
| Exam period | Final report | Complete the final report and project documentation | Group |

## 10. Running the Pipeline

**`notebooks/01_load_and_subset.ipynb`** has exactly four jobs: load the drifters, subset them
to the box and study years, fetch OISST (and NCEP2, if `INCLUDE_FLUX = True`), and write the
cleaned data plus `data_cache/manifest.json` (gitignored; nothing is committed). It needs no
credentials and runs from a fresh clone. Settings live in one cell at the top (box, buffer, the
drifter-count qualification rule, `INCLUDE_FLUX`) — nothing else in the notebook is specific to
the Kuroshio box. Only the columns later steps actually need are loaded/cached: `id`, `time`,
`lat`, `lon`, `sst1`, `flg_sst1`, `err_sst1`, `ve`, `vn`, `drogue_status`, `gap` (plus NCEP2's
flux/wind variables) — `sst1` additionally has to be a plausible sea temperature (-2 to 35°C;
outside that is a sensor fault, not real data; a check cell confirms this actually held in the
cleaned table, not just that the filter claims to have dropped the right rows).

Study years are chosen automatically from data availability: a year qualifies if its distinct
drifter count in the box is at least `MIN_DRIFTER_FRACTION` (default 0.25) of the median
yearly count, and at least 3 drifters either way. The study period starts at the first year of
the *final unbroken run* of qualifying years (so an isolated early year followed by a gap
doesn't win) and ends at the last year with any data. The baseline is every OISST/NCEP2 year
available before the study starts; a warning prints if that comes out under 15 years. Re-runs
reuse a cached file instead of re-downloading if it already covers the newly requested years
(tracked in `data_cache/manifest.json`) — including the cleaned drifter data itself
(`cleaned_gdp.parquet`, the only drifter cache kept; an earlier netCDF copy was dropped since
nothing downstream read it), not just OISST and NCEP2.

Typical run time is dominated by the NCEP2 fetch (one request per variable per year against
NOAA's THREDDS server; a year that gets rate-limited falls back to a slower month-by-month
download) — tens of minutes for a ~20-year range on a cold cache, seconds on a warm one.

**`notebooks/00_explore.ipynb`** (optional) is every descriptive/exploratory graph that isn't
needed to produce the cached files -- coverage by year, the study-region density map, SST/speed
distributions, drogued vs undrogued, the seasonal SST and heat-flux cycles -- moved out of
File 01 so that notebook stays to its four jobs. Reads only the already-cached files; doesn't
write anything to `data_cache/`.

**`notebooks/02_normal_and_extremes.ipynb`** fits the seasonal SST normal and percentile
thresholds, detects extreme events (satellite reference list and causal live detection on
drifters), and scores the detector. The normal/thresholds are refit every study year on an
expanding window of OISST (the harmonic/trend variant is chosen once, on the baseline; each
year's fit then uses every OISST day up to 31 December of the *previous* year, never its own
or a later year's) — the aim is to approximate how a real-time detector would have been
updated each year, not a single fit extrapolated forward for the whole 20-year study period.
It needs notebook 01 to have run, reads only the cached files, and takes about 70 minutes.

What it does, in order:

1. **Normal and thresholds** (sections 2–3). Thresholds are stored as positive gaps from the
   normal: a day is warm-extreme when its anomaly is above the warm gap, cold-extreme when it
   is below minus the cold gap.
2. **Satellite reference events** (section 4): the answer key. At least 5 days past the
   threshold, gaps of up to 2 days merged, on a complete daily calendar. The notebook prints
   events per cell per year, the longest events, and a per-year table
   (`results/02_reference_events_by_year.csv`).
3. **Drifter offset** (section 5): drifter minus OISST on the same day at the same position,
   per 1-degree square and season, **fitted on the tune years only** and applied to all years.
   A time-shift check asserts that the two agree best with no shift.
4. **Live detection** (sections 6–7): causal run counting on the drifters, with severity. An
   alarm rings the day a run first reaches k days past the line, and then **stays on through a
   dip of up to 2 days** (below the line, or no data) without ringing a second time; a longer
   dip switches it off. This is the same merge rule as the satellite answer key.
5. **Scoring** (section 8), for our detector, a raw-temperature threshold and the old
   drifter-only z-score detector, each at the setting picked on the tune years
   (`results/02_detector_comparison.csv`, figure 8). The detection rate (RQ1) is taken over the
   satellite events that had a drifter within `match_km` at some point (the "covered" events),
   with two rules for what counts as detected, both reported for all three detectors:
   - **headline**: an alarm of the same kind was **on, on a day of the event, while a drifter
     was within `match_km` of the event's cell**;
   - **strict lower bound**: the alarm **rang** on a day of the event while the drifter was within
     `match_km` (an alarm rings on one day only, so this misses alarms that rang earlier or
     while the drifter was still far away).
   The share of *all* events with an alarm on while in range mixes in drifter coverage (RQ4), so
   it is shown separately (figure 8b).
   The false-alarm rate is all false alarms / all drifter-years, with a bootstrap interval
   over drifters for that same number.
6. **Baseline robustness** (section 9): the normal/thresholds are refit with different
   baselines (no trend, gap years left out, a fixed baseline ending 2002 or 1996) and each
   event list is compared with the main one (`results/02_baseline_robustness.csv`, figure 11).
7. **Findings** (section 10): `results/02_summary.md`, and a `02_normal_and_extremes` entry
   in `data_cache/manifest.json` recording the settings, years and headline results of the run.

Settings worth knowing (all in the one settings cell):

- `quick_test = True` runs everything on one study year and a small sub-box in about half a
  minute, to check that the code runs after a change. Its numbers mean nothing, and its
  outputs go to `figures/quick_test/` and `results/quick_test/`.
- `refit_every_years` (default 1): refit the normal/thresholds only every N years. Still
  causal, faster, but the thresholds and therefore the results change slightly.
- `drifter_normal_min_readings` / `_months` / `_years` (200 / 10 / 3): a 1-degree square gets a
  drifter-only normal only if the tune-year drifters cover it that well. The notebook asserts
  every such normal is between -5 and 40°C.
- `run_baseline_robustness` (default True): set to False to skip step 6.

**Known limitation: missing OISST days.** The OISST copy the pipeline downloads (CoastWatch
ERDDAP, `ncdcOisst21Agg_LonPM180`) is missing 1,180 days between 1981 and 2022, 1,177 of them
in 1992–1998 (1993–1997 have fewer than half their days) and 3 in 2021–2022. The gap has
**not** been filled. The normal and thresholds are fitted on the days that exist, every lookup
goes by the actual date (never by row number), and the robustness section reports how much
the event list changes when 1992–1998 are left out entirely. The counts per year are stored
under `oisst_region.nc` → `missing_days_by_year` in the manifest.

`tests/test_extremes.py` (run with `python -m pytest tests`) covers the pieces in
`src/extremes.py` that the notebook relies on, including the cases that were once wrong: the
same-day lookup when days are missing, the bootstrap estimate lying inside its own interval,
and the difference between an event being covered and being detected.

**Tables saved for the later files (notebook 02, section 9b).** The daily drifter table, the
alarms and the days each alarm is on, the normal's coefficients and the primary thresholds for
every study year, the satellite events and the drifter offsets are written to `data_cache/`
(`02_*.parquet`, `02_*.nc`), with `02_outputs.json` listing them and the settings they were
made with (primary percentile pair, primary run length, years). `results/02_detector_sweeps.csv`
holds the curves behind figure 8, so that figure can be redrawn without a rerun.

**Mixed-layer depth (notebook 01).** With `INCLUDE_FLUX = True`, notebook 01 also fetches the
GOSML monthly mixed-layer-depth climatology (Johnson and Lyman 2022, NOAA PMEL,
https://www.pmel.noaa.gov/gosml/; mean, 5th, 50th and 95th percentile depth on a 1-degree
grid) into `data_cache/gosml_raw/` (about 100 MB, a few minutes the first time) and saves the
box plus buffer as `data_cache/gosml_mld.nc`. That cell only needs the imports, settings,
helper and cache-check cells above it, so it can be run without rerunning the rest of
notebook 01. For the Kuroshio box the box-mean median depth runs from 16 m (July) to 93 m
(January).

**`notebooks/03_cause.ipynb`** (RQ2) works out the cause of each extreme that a drifter alarm
flags: how much of the anomaly's rise, from the start of its build-up to "now", came from
**movement** (the drifter moved to where the normal is different), from **heat flux** (the
NCEP flux anomaly warming a mixed layer of GOSML depth) and from the **residual** (the rest).
The three pieces add up to the rise exactly. Each alarm is run 300 times with other depths,
flux factors and measurement errors; the biggest piece is named only if it leads by 15% of
the rise and wins 60% of the runs, otherwise the label is "unclear". These thresholds were
fixed in advance and are not tuned on any years. Only data up to "now" is used.

- Needs: notebooks 01 (with `INCLUDE_FLUX = True`) and 02 to have run. Downloads nothing.
- Outputs: `data_cache/03_cause_budget.parquet` and `results/03_cause_budget.csv` (one row per
  alarm and "now" offset); `results/03_label_shares.csv` (labels by kind, drogue, season, shallow
  water, now-offset, fronts and the large-meander box); `results/03_unclear_gaps_by_offset.csv`; `results/03_shallow_water_by_season.csv`
  (the shallow-water share next to the GOSML median depth);
  `results/03_sensitivity.csv` (depth fixed at the GOSML 5th, 50th and 95th percentile, the older
  fixed range, and the margin and stability grid: shown, never used to choose);
  `results/03_before_event.csv` and `results/03_wind_residual.csv` (what comes before an
  extreme, against ordinary times at the same place and time of year); `results/03_summary.md`;
  figures `03_fig1` to `03_fig5` and `03_fig8` to `03_fig10`.
- Run time: about 6 minutes for the Kuroshio box (the budget takes about 1 minute, the four
  depth sensitivity runs about 4).
- Settings: all in the one settings cell; `quick_test = True` runs one year and a small
  sub-box in a few seconds; `drogued_only = True` restricts the headline tables to drogued alarms.
- The calculation is in `src/cause.py`; `tests/test_cause.py` covers it (the pieces add up,
  no movement when the drifter stays put, the flux piece against a hand calculation, every
  lookup returning n values for n points, causality, the label rule, cold mirroring warm, and
  lookups across the dateline and for 0–360 longitudes).

**`notebooks/03b_validate_cause.ipynb`** checks the method on a made-up ocean where the cause
of every temperature change is known (`src/synthetic_ocean.py`). It uses no real data, needs
no other notebook and takes about a minute. It writes `results/03b_summary.md`,
`results/03b_planted_scenarios.csv`, `results/03b_null_test.csv` and figures
`03_fig6_planted_data.png` and `03_fig7_null_test.png`. The made-up data is never used in the
real analysis.

**Fix at the next full rerun**

- Figure 8 of notebook 02 (`02_fig8_detection_vs_false_alarms.png`): the legend covers part of
  the z-score line in the saved picture. The cell is already fixed (legend below the panels,
  the two rules as plain-text notes); the saved picture changes at the next run of notebook 02.
  It could not be redrawn from saved files, because the curves were not saved before section 9b
  existed.
- Figure 10 of notebook 02 (`02_fig10_severity.png`): the saved picture still shows counts over
  all satellite events and all drifter flags. The cell is already changed. It now uses only
  covered events (a drifter within `match_km` on some day of the event), shows shares (each
  colour sums to 100% in its panel) for categories 1-4, has warm and cold, and puts tune and
  test years in separate panels. The drifter side shows the covered events it detected (headline
  rule, chosen k). The picture changes at the next run of notebook 02.
- New figure 10b (`02_fig10b_severity_agreement.png`) and table `results/02_severity_agreement.csv`
  (made at the next run of notebook 02). For each covered event that was detected, the satellite
  severity (x) is plotted against the drifter's (y) as a count table. The drifter's category is
  the highest one shown on the days its alarm was on within range of the event; on tolerated dip
  days the alarm's highest category so far is carried. The figure gives the share where the two
  agree exactly and the share within one category. Satellite events are counted per grid cell,
  so one drifter alarm can match many neighbouring event cells. A few drifters can therefore
  carry a lot of weight in these shares.

## References

Copernicus Climate Change Service. (2018). *ERA5 hourly data on single levels*. Climate Data Store. doi:10.24381/cds.adbb2d47.

Elipot, S., Lumpkin, R., Perez, R. C., Lilly, J. M., Early, J. J. & Sykulski, A. M. (2016). A global surface drifter data set at hourly resolution. *Journal of Geophysical Research: Oceans* **121**, 2937-2966. doi:10.1002/2016JC011716.

Elipot, S., Sykulski, A., Lumpkin, R., Centurioni, L. & Pazos, M. (2022a). A dataset of hourly sea surface temperature from drifting buoys. *Scientific Data* **9**, 567. doi:10.1038/s41597-022-01670-2.

Elipot, S., Sykulski, A., Lumpkin, R., Centurioni, L. & Pazos, M. (2022b). *Hourly location, current velocity, and temperature collected from Global Drifter Program drifters world-wide*. NOAA National Centers for Environmental Information. Dataset version 2.01.1. doi:10.25921/x46c-3620. Accessed 5 October 2026.

Fisheries Agency of Japan. (2025). *Impacts of marine environmental change on fisheries and aquaculture*. Ministry of Agriculture, Forestry and Fisheries, Japan. Accessed 7 October 2026.

Japan Meteorological Agency. (2025). *Kuroshio Large Meander portal: August 2017 to April 2025*. Japan Meteorological Agency. Accessed 7 October 2026.

NOAA Coral Reef Watch. (n.d.). *Daily Global 5-km Satellite Marine Heatwave Watch*. NOAA Coral Reef Watch. Accessed 7 October 2026.

Schlegel, R. W. (n.d.). *Marine Heatwave Tracker*. Accessed 7 October 2026.

Sugimoto, S. (2025). Marine heatwave off Tokai, Japan, attributed to the Kuroshio Large Meander Path, and an associated increase in summer rainfall over Japan. *Journal of Oceanography* **81**, 63-79. doi:10.1007/s10872-024-00741-9.

Wakayama Prefecture. (2022). *Kushimoto Regional Comprehensive Fisheries Infrastructure Development Plan*. Wakayama Prefecture. Accessed 7 October 2026.

Zhao, Z., Holbrook, N. J., Capotondi, A., et al. (2026). Toward a mechanistic characterisation of marine heatwaves. *Scientific Reports* **16**, 11092. doi:10.1038/s41598-026-40354-4.
