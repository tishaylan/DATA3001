# DATA3001 Project (Group 9): Detecting Sea Surface Temperature Extremes in the Kuroshio with Drifting Buoys
 
**UNSW Sydney · DATA3001 · Final Group Report**
 
**Group 9**
 
Kexi Zhang · Lefika Kauta · Xinke Li · Mohammed Rashed Ali Alshabbani Alketbi · Tishaylan Gungudoo
 
Client: Shane Elipot, NOAA Global Drifter Program · Region: Kuroshio and its Extension (130–150°E, 28–40°N)
 
23 November 2026
 
---
 
## Table of Contents
 
1. [Abstract](#1-abstract)
2. [Introduction](#2-introduction)
3. [Literature Review](#3-literature-review)
4. [Data](#4-data)
5. [Methodology](#5-methodology)
6. [Results](#6-results)
7. [Discussion and Limitations](#7-discussion-and-limitations)
8. [Conclusion and Future Work](#8-conclusion-and-future-work)
9. [Installation](#9-installation)
10. [Reproducing the Results](#10-reproducing-the-results)
11. [Reflection on AI Use](#11-reflection-on-ai-use)
12. [Acknowledgements](#12-acknowledgements)
13. [References](#13-references)
 
---
 
## 1. Abstract
 
Marine temperature extremes affect ecosystems and ocean-dependent activities, but interpreting moving-buoy observations requires a reference that accounts for location and season. We evaluate Global Drifter Program observations in the Kuroshio and its Extension (130–150°E, 28–40°N), linking detection, severity and diagnostic mechanisms, ten-day persistence, and observational coverage. Quality-filtered daily temperatures are assessed against local normals and percentile thresholds derived from preceding NOAA OISST observations. Settings are selected on 2003–2014 and evaluated on 2015–2022. At 50 km, active alarms overlap 73.3% of covered warm and 71.1% of covered cold reference cell events. However, only 8.6% and 7.1% of all corresponding events in the buffered reference domain have a usable drifter nearby; inside the study box, coverage is 13.5% and 10.9%. These cell-event statistics use different denominators from geographically grouped heatwave detection. Severity agrees within one category for 97.6% of detected warm and 92.7% of detected cold events, although this tolerance does not establish unbiased classification. Pooled persistence discrimination is weak (test AUC 0.540; 95% drifter-bootstrap interval 0.496–0.584), with uncertainty spanning chance. Mechanism labels remain diagnostic because substantial temperature changes are unresolved. The integrated evaluation identifies where drifters provide observational support and where sparse coverage, uncertain attribution and partial dependence of OISST on buoy observations constrain monitoring.
 
---
 
## 2. Introduction
 
### 2.1 Problem and motivation
 
Marine temperature extremes can disrupt ecosystems and the fisheries and aquaculture activities that depend on them. Marine heatwaves have been associated with shifts in species distributions and impacts on seafood industries (Hobday et al. 2016). For ocean monitoring, identifying an unusual temperature is therefore only part of the task: assessments also need to describe its intensity, likely duration and observational support. This project examines those information needs for both warm and cold sea surface temperature (SST) extremes, with particular attention to what moving drifters can establish.
 
The Kuroshio transports warm water along southern Japan into the western North Pacific, creating strong spatial temperature contrasts. Changes in its path affect coastal conditions and the water sampled by a moving buoy. Sugimoto (2025) links warming off Tokai-Kanto to the Kuroshio Large Meander, illustrating why circulation matters when interpreting regional anomalies. The Kuroshio and its Extension consequently provide a demanding setting for distinguishing locally unusual temperatures from changes associated with movement through existing gradients. A simplified temperature budget can identify mechanisms consistent with an event, while leaving their relative contributions uncertain.
 
A rise in drifter temperature does not necessarily indicate an extreme: a buoy may enter warmer water while remaining close to the normal temperature at each location. Conversely, a modest temperature can be unusual for its place and season. Global Drifter Program (GDP) hourly position and velocity records and fitted non-diurnal SST estimates provide observations along these changing trajectories (Elipot et al. 2016; Elipot et al. 2022a). NOAA Optimum Interpolation Sea Surface Temperature (OISST) provides the spatially continuous reference for local seasonal normals and cell-level extreme events (Huang et al. 2021). Because OISST blends satellite and in-situ observations, including buoys, the comparison is only partly independent. We evaluate detection, interpretation and persistence together with the fraction of reference events that the available drifters can actually sample. This separates performance where observations exist from the network’s ability to support monitoring across the region.
 
### 2.2 Research questions
 
| # | Research question |
|---|---|
| RQ1 | Can drifters detect temperature extremes while they are happening? |
| RQ2 | Can we assess the severity of an extreme and its likely cause? |
| RQ3 | Can we predict whether an extreme will persist for 10 more days? |
| RQ4 | How well do drifters cover these extremes at 25, 50 and 100 km? |
 
Four research questions guide the analysis: (1) Can a drifter flag a warm or cold extreme while it is happening? (2) How severe is a detected extreme, and which mechanisms are consistent with its development? (3) Can information available at an assessment time distinguish events that continue for at least ten more days? (4) How often is a usable drifter within 25, 50 or 100 km of a reference event? These questions connect detection and interpretation with the spatial and temporal availability of observations.
 
### 2.3 Scope
 
The study covers 130–150°E and 28–40°N, using settings selected on 2003–2014 and evaluated on 2015–2022. GDP observations are drawn from the hourly archive described by Elipot et al. (2022b). Local seasonal references are refitted using preceding observations only. The contribution is an integrated retrospective evaluation that makes observational availability explicit alongside conditional detection, severity assessment, diagnostic anomaly budgets and persistence discrimination. It supports interpretation of observed extremes while identifying the limits of the available network. The following literature review and methodology establish the context and implementation of this evaluation.
 
---
 
## 3. Literature Review
 
Marine heatwaves are usually defined from sea surface temperature. Hobday et al. (2016) define one as a period of at least five days with temperature above the seasonal 90th percentile, and Hobday et al. (2018) rank events into four categories by how many times the anomaly exceeds the distance between the normal and the threshold. Existing monitoring tools, such as the Marine Heatwave Tracker (Schlegel, n.d.) and NOAA Coral Reef Watch's Marine Heatwave Watch (NOAA Coral Reef Watch, n.d.), use gridded sea surface temperature data to identify unusually warm conditions, such as the OISST product (Huang et al. 2021). While these tools are useful for showing where warming occurs, they do not directly explain whether the heat was transported into a region by ocean currents or formed locally.
 
The Kuroshio carries warm water northeastward along southern Japan, and changes in its path can affect coastal sea surface temperatures. The Japan Meteorological Agency (2025) reported that the latest Kuroshio Large Meander lasted from August 2017 to April 2025, making it the longest recorded event since 1965. During this period, summer temperatures off Tokai-Kanto were around 3 °C above the historical average and sometimes reached anomalies of 5 °C (Sugimoto, 2025). These unusually warm conditions may result from current-driven heat transport, local air-sea heating, or a combination of both. Previous research further suggests that transport-driven marine heatwaves can persist longer and extend deeper than those driven primarily by air-sea heat exchange (Zhao et al. 2026). Drifters provide a different perspective because they record position, velocity and near-surface temperature while moving with the water (Elipot et al. 2016; Elipot et al. 2022a). It is not yet clear how well this data can detect extremes while they are happening, how severe those events are, and what may be driving them. This project addresses that gap in the Kuroshio region.
 
---
 
## 4. Data
 
### 4.1 Sources
 
| Dataset | Used for | Resolution and period | Access |
|---|---|---|---|
| NOAA Global Drifter Program, hourly product v2.01.1 (Elipot et al. 2016, 2022a, 2022b) | The detector: drifter position and sea surface temperature (`sst1`, the fitted non-diurnal SST) | Hourly, 2003 to 31 October 2022 | Loaded in `01_load_and_subset.ipynb` with the `clouddrift` package (`datasets.gdp1h()`) |
| NOAA OISST v2.1 | The reference: defines the normal and the satellite events | Daily, 0.25° grid | Downloaded in `01_load_and_subset.ipynb` from the NOAA CoastWatch ERDDAP server (`ncdcOisst21Agg_LonPM180`) |
| NCEP/NCAR Reanalysis 1 (Kalnay et al. 1996) | Net surface heat flux and 10 m wind, for the cause analysis | Daily, T62 Gaussian grid (about 1.9°) | Downloaded in `01_load_and_subset.ipynb` from the NOAA PSL THREDDS server (`psl.noaa.gov/thredds`, `surface_gauss` files); saved as `data_cache/ncep2_flux_wind.nc` |
| NOAA PMEL GOSML mixed-layer depth | Mixed-layer depth, for the cause analysis | Monthly climatology, 1° grid | Downloaded in `01_load_and_subset.ipynb` from `pmel.noaa.gov/gosml` |
 
### 4.2 Cleaning and quality control
 
Three filters are applied to the drifter data in `01_load_and_subset.ipynb`, in this order:
 
1. Keep only readings with quality flag 5 (`flg_sst1 == 5`).
2. Keep only readings with standard uncertainty `err_sst1` between 0 and 0.3 K.
3. Keep only `sst1` between −2 and 35 °C (physically plausible sea surface temperatures).
Table 4.2.1 shows how many readings carry each quality flag, and Table 4.2.2 shows how many readings each filter removes, counted in the order the filters are applied. Of the 1,680,960 hourly readings in the study box over 2003–2022, 86,640 (5.2%) were removed, and almost all of them failed the quality flag filter.
 
| Quality flag | Readings | Share of all readings |
|---|---|---|
| 0 | 82,783 | 4.9% |
| 1 | 5 | <0.01% |
| 2 | 941 | 0.06% |
| 3 | 5 | <0.01% |
| 4 | 75 | <0.01% |
| 5 (valid, kept by filter 1) | 1,597,151 | 95.0% |
 
*Table 4.2.1: Hourly drifter readings in each quality flag of the non-diurnal SST (`flg_sst1`) before filtering (0 = no estimate, 5 = valid). Source: Group 9 analysis, `01_load_and_subset.ipynb`.*
 
| Step | Filter | Readings removed | Share of all readings | Readings left |
|---|---|---|---|---|
| 0 | All readings in the study box, 2003–2022 | | | 1,680,960 |
| 1 | Quality flag 5 only | 83,809 | 5.0% | 1,597,151 |
| 2 | Uncertainty between 0 and 0.3 K | 2,818 | 0.2% | 1,594,333 |
| 3 | SST between −2 and 35 °C | 13 | <0.01% | 1,594,320 |
 
*Table 4.2.2: Hourly drifter readings removed by each quality filter, counted in order (a reading is counted under the first filter it fails). Source: Group 9 analysis, output of `01_load_and_subset.ipynb` ("quality filter dropped").*
 
After cleaning, 1,594,320 hourly readings from 783 drifters remain (1 January 2003 to 31 October 2022). A daily mean needs at least 12 hourly readings. The readings are also corrected for a small offset against OISST before they are used (section 5.4).
 
 
### 4.3 Data splits
 
| Years | Role |
|---|---|
| 1981–2002 | First fit of the normal |
| 2003–2014 | Tuning years: choose settings |
| 2015–2022 | Test years: used once |
 
### 4.4 Data summary
 
The table below counts what the analysis uses. Drifter-days are days with a usable daily position inside the study box. Drifter-years count each drifter once for every year in which it appears. Events are satellite reference cell events in the full reference domain (the study box plus a 2° buffer).
 
| | 2003–2014 (tuning) | 2015–2022 (test) |
|---|---|---|
| Hourly readings after cleaning (2003–2022) | 1,594,320 from 783 drifters | |
| Drifter-days with a usable position in the study box | 43,726 | 22,770 |
| Drifter-years | 701 | 360 |
| Warm reference cell events | 104,413 | 140,765 |
| Cold reference cell events | 269,786 | 91,917 |
| Drifter alarms, warm / cold | 517 / 893 | 515 / 290 |
| Heatwaves with a drifter within 50 km, warm / cold | not scored | 136 / 154 |
 
*Table 4.4.1: Data used in the analysis. Source: Group 9 analysis, `results/05_coverage_by_year.csv`, `results/05_distance_detector.csv` and `results/02b_detection_rates.csv`.*
 
### 4.5 Where the data is stored
 
- Downloaded and intermediate files are written to `data_cache/` when the notebooks run. Its `.nc`, `.parquet` and `.csv` files are excluded from the repository by `.gitignore` (about 860 MB after a full run).
- Large files are not committed to the repository. Running `01_load_and_subset.ipynb` downloads them again (section 10).
 
---
 
## 5. Methodology
 
### 5.1 The normal
 
- Implemented in: `src/extremes.py`, run from `02_normal_and_extremes.ipynb`.
- Output: `data_cache/02_normal_coefs.nc` (one fit per study year).
The normal is the usual temperature for a 0.25° square on a given day of the year. OISST satellite data is used as the reference for both the normal and the events, because it gives a value for every square on every day. For each square, a linear regression combines a base level, a long-term trend and a seasonal wave, and it is fitted separately for every square. The normal keeps changing as the ocean warms and the seasons repeat, so the model includes both, as shown in Figure 5.1.1. This reduces the effect of climate change on the analysis.
 
![Figure 5.1.1](figures/02_fig1_normal_example.png)
 
*Figure 5.1.1: The OISST normal at one example square, fitted with and without the trend, over the daily temperatures.*
 
To choose the model, several versions were fitted on 1981–1999 and tested on the held-out years 2000–2002. The model with a trend had a lower error (1.092 °C) than the model without one (1.221 °C), so the trend was kept (Figure 5.1.2).
 
![Figure 5.1.2](figures/02_fig2_fit_error.png)
 
*Figure 5.1.2: Error of the normal on the held-out years 2000–2002, for each model version and grid cell.*
 
The first fit uses 1981 to 2002. After that, the normal is refitted every year using only the earlier years, so it follows the warming trend and never uses information from the future. The anomaly is the measured temperature minus the normal, so a positive anomaly means warmer than usual.
 
### 5.2 Thresholds
 
- Implemented in: `src/extremes.py`, run from `02_normal_and_extremes.ipynb`.
- Output: `data_cache/02_thresholds_primary.nc`.
The threshold is how much above the normal the drifter temperature needs to be to count as an extreme (or how much below it, for a cold extreme). Each square has its own thresholds. First, the difference between the satellite data and the normal is found, then the differences for the 5 days either side of each day, from all the earlier years, are collected. These differences are pooled, and the 90th and 10th percentiles are taken as the warm and cold thresholds of that square. The results are then smoothed with a 31-day circular moving average.
 
![Figure 5.2.1](figures/02_fig4_threshold_lines.png)
 
*Figure 5.2.1: Warm (red) and cold (blue) threshold lines through the year at the example square (29.5°N, 135.5°E), for the first refit (2003, solid) and the last refit (2022, dashed).*
 
Figure 5.2.1 shows the thresholds through the year for one square (29.5°N, 135.5°E). The red lines are the warm threshold and the blue lines are the cold threshold. The solid lines are the first refit (2003) and the dashed lines are the final refit (2022). The thresholds change through the year, and they shift slightly between refits because each refit uses more years of data.
 
### 5.3 Satellite reference events
 
- Implemented in: `src/extremes.py`, run from `02_normal_and_extremes.ipynb`.
- Output: `data_cache/02_reference_events.parquet`.
Satellite data are used as the reference key. After the normal and thresholds are defined for each square, the events are found for each of them. The main purpose of the event reference list is to check whether the drifters can detect an event. The satellite data are compared with the normal for a square, and the difference is then checked against the square's thresholds to find whether there is an event. For an event to be marked, the satellite data must stay past the threshold (above it for a warm event, below it for a cold one) for at least five days (Hobday et al. 2016). A dip of one or two days is still counted as part of the same event, but a longer dip ends it. Each event is saved with its start, end, square, type and peak anomaly.
 
![Figure 5.3.1](figures/02_fig6_reference_events.png)
 
*Figure 5.3.1: Satellite reference events per year, their duration, and their number per cell.*
 
### 5.4 Drifter alarms and matching
 
- Implemented in: `src/extremes.py`, run from `02_normal_and_extremes.ipynb`.
- Output: `data_cache/02_alarms.parquet`, `data_cache/02_alarm_active_days.parquet`.
The drifter anomaly. Given how small the thresholds are, a correction offset is needed so that instrument differences do not affect the results. The offset is the drifter temperature minus the OISST temperature on the same day and place, averaged for each square and season over the tuning years, and it is subtracted from the hourly drifter readings. The corrected readings are then averaged into a daily mean for each drifter, and days with fewer than 12 readings are dropped. The difference between this daily mean and the normal at the drifter's average position gives the drifter's anomaly, which is compared with the threshold at the same position. An anomaly past the warm threshold counts as warm, and one past the cold threshold counts as cold. An alarm rings when the anomaly stays past the threshold for 2 days in a row, and it stays on through dips of up to 2 days. An alarm is matched to a satellite event when both are of the same type, the drifter is within 50 km, and the dates overlap.
 
![Figure 5.4.1](figures/06_slide_worked_example.png)
 
*Figure 5.4.1: Two warm events from the test years. The dark line is the satellite anomaly, the dashed red line is the warm threshold and the pink block is the event. Circles are the drifter anomaly, filled when the drifter is within 50 km, and the strip below shows the alarm. In the left panel the event is detected. In the right panel it is missed.*
 
Figure 5.4.1 shows two warm events from the test years. The dark line is the satellite anomaly, the dashed red line is the warm threshold, and the pink block is the event. The circles are the drifter anomaly, filled when the drifter is within 50 km. The strip underneath shows the alarm. In the left panel the alarm rings during the event, so it is detected. In the right panel the drifter drifts out of range early and the alarm only rings after the event has ended, so it is missed.
 
### 5.5 Checking the detection against chance
 
- Implemented in: `src/detection_check.py`, run from `02b_detection_check.ipynb`.
- Output: `results/02b_*.csv`.
Two rules decide if an event is detected, and only events with a drifter within 50 km are scored. Under the headline rule, the alarm must be on during the event. Under the strict rule, the alarm must first ring during the event. Detection is reported per cell event and per heatwave, where a heatwave is a group of cell events of the same type that are within 50 km of each other and share a day. The 95% interval of the real detection rate comes from 2000 resamples of whole heatwaves.
 
Extremes are common in the region, so some alarms will fall inside an event by luck. To check how much of the detection rate is due to chance, each test-year alarm is moved to a random start day within its own drifter's record, keeping its length and type. Alarms that rang before the test years are not moved. The drifter's positions stay the same, so the moved alarm is matched against the events with the same two rules. Two versions are used. In one the alarm can move to any day. In the other, the new start day must be within 45 days of the original day of the year and at least 10 days away from the original date. This is repeated 200 times, and the average of the runs is the chance detection rate, with the 2.5th and 97.5th percentiles as its 95% range. The real detection rate is then compared with this range.
 
### 5.6 Severity and cause (RQ2)
 
- Implemented in: `src/cause.py`, run from `03_cause.ipynb`.
- Planted-data test of the method: `src/synthetic_ocean.py` (made-up ocean data), run from `03b_validate_cause.ipynb`.
- Split by season: `src/season_split.py`, run from `03c_season_split.ipynb`.
- Output: `data_cache/03_cause_budget.parquet`, `results/03_*.csv`, `results/03b_*.csv`, `results/03c_*.csv`.
This section covers the second research question, which is how severe the detected events are and what drives them. Detecting an event is not enough on its own. Estimating its severity is also important, as it gives an indication of the impact the event may be having. Severity is measured by how many times bigger the anomaly is than the threshold gap, and events are placed in categories from 1 to 4. Category 1 is 1–2 times the gap, category 2 is 2–3 times, category 3 is 3–4 times and category 4 is 4 or more.
 
Severity shows how large the event is, but not why it happened. To estimate the cause, the change in temperature leading up to the alarm is split into three parts.
 
- **Movement:** The drifter drifted into a different patch of water where the water is either cooler or warmer.
- **Heat flux:** The atmosphere heated or cooled the ocean. Different factors can impact the heat flux depending on the day, for example weak winds, no clouds and strong sun. It is turned into a temperature change using the depth of the mixed layer, and 10, 30 and 60 m are used as the low, middle and high cases.
- **Residual:** This is the leftover, which is the total change minus the movement and the heat flux. It stands for what was not measured, such as currents carrying warm water, mixing from below, and measurement errors.
 
The change is measured from the lowest-anomaly day in the 15 days before the alarm rang up to the alarm day. It is also measured 5 and 10 days after the alarm day, since the persistence model uses these later days. The calculation is repeated 300 times with small random errors in the heat flux, the temperatures and the drifter positions. A cause is named only if it leads the second-largest part by at least 15% of the total change and wins in at least 60% of the runs. Otherwise the label is unclear. The label is also unclear if the rise is smaller than 0.3 °C, or if more than 20% of the days in the window are missing.
 
![Figure 5.6.1](figures/03_fig6_planted_data.png)
 
*Figure 5.6.1: Planted-data test. Top: recovered against planted movement, flux and residual pieces per window in the first scenario. Bottom: the labels given in every scenario (named and correct, named but wrong, unclear).*
 
Figure 5.6.1 shows a test on planted data, where the true pieces are known. In most scenarios, 3 to 16% of the named causes were wrong. The error was higher when the true mixed layer was shallow, at 38% for 10 m and 89% for 5 m, which is shallower than the assumed range.
 
### 5.7 Persistence (RQ3)
 
- Implemented in: `src/persistence.py`, run from `04_persistence.ipynb`.
- Output: `data_cache/04_*.parquet`, `results/04_*.csv`.
This section covers the third research question, which asks whether an extreme event that has already been detected is likely to continue. A persistence model is built to estimate the probability that an ongoing warm or cold event will remain active some number of days into the future.
 
Each drifter alarm is matched to a satellite reference event and three forecast dates are considered: the alarm day and 5 and 10 days after it. For each forecast date, the remaining lifetime of the event is examined and classified as persistent if the event is still active at least 10 days after the forecast date, and non-persistent otherwise. Alarms with no matching event, no drifter reading on the forecast date, or an event that had already ended are dropped.
 
The prediction uses only information that would have been available on the forecast date, preventing future information from influencing the result. Features, all taken from the drifter, include alarm age, current anomaly, peak anomaly, recent trends (the slope over the last 3 days), seasonality, event type, and information from the severity and attribution analyses.
 
Three prediction methods are compared: a climatology baseline based on historical persistence rates, a duration-based model using alarm age alone, and a logistic regression model combining all available features. All three are fitted on the tune years only and scored on the test years. Performance is evaluated using accuracy, AUC and Brier score, with 95% intervals from 1000 resamples of whole drifters, to determine whether information about event intensity, evolution and physical drivers improves forecasts of future persistence. Within one forecast date every alarm has the same age, so the duration-based model has an AUC of 0.5 by design.
 
### 5.8 Coverage (RQ4)
 
- Implemented in: `src/coverage.py` and `src/coverage_figures.py`, run from `05_coverage.ipynb`.
- Fleet-size experiment: `src/fleet_size.py`, run from `05b_fleet_size.ipynb`.
- Output: `data_cache/05_event_coverage.parquet`, `results/05_*.csv`, `results/05b_*.csv`.
This section examines how effectively the drifter network samples satellite-observed extreme events. Coverage is defined using a matching distance between drifters and satellite grid cells, and distances of 25, 50 and 100 km are tested. For each drifter with a usable daily reading, all nearby satellite cells within the chosen distance are identified, creating a record of the region observable by the network each day.
 
Satellite reference events are then compared against this record. An event is considered covered if at least one drifter comes within the matching distance while the event is active. In addition to event coverage, the proportion of event-days observed by drifters is calculated to measure how well events are monitored throughout their lifetime. To see how coverage depends on the size of the fleet, it is also recalculated with a random share of the drifters (25% to 100%, 20 repeats) and with a larger fleet of up to 12 times the real one, made by adding the real drifter tracks of other years on the same days of the year.
 
Coverage statistics are produced for different event groups and matching distances, including by year, season and region. The relationship between drifter and satellite observations is also examined using correlation, RMSD, and status agreement (both past the threshold, among pairs where either is), in distance bins up to 200 km. The best distance is the largest of the three whose bins all keep at least 90% of the nearest bin's correlation, chosen on the tune years. Finally, detection performance is re-evaluated across several matching distances to determine how spatial coverage influences detection rates, false alarms and detection delays. The matching distance also decides what counts as a false alarm, so false alarm rates change with distance. Together, these analyses quantify how coverage affects the ability of the drifter network to detect marine temperature extremes.
 
---
 
## 6. Results
 
All results in this section use the test years 2015–2022, which were not used when tuning the settings.
 
### 6.1 RQ1: Detection
 
- To reproduce: run `02_normal_and_extremes.ipynb`, then `02b_detection_check.ipynb`.
- Tables: `results/02_*.csv`, `results/02b_*.csv`
Extremes were detected to a limited extent. As shown in Figure 6.1.1, under the strict rule the alarms caught 44% of 136 warm heatwaves (95% interval 35–52%) and 46% of 154 cold heatwaves (38–55%), about twice the rate expected by chance when the alarms are moved to any day (21% and 22%). Under the headline rule, which is more relaxed, 60% of warm (51– 68%) and 53% of cold (45–62%) heatwaves were caught, against 36% and 34% by chance. Moreover, the detector is above chance in every panel, and the intervals do not overlap. The chance rates are lower still when the moved alarm has to stay within 45 days of its original day of the year (19% for the strict rule and 30–33% for the headline rule), so the result does not depend on the version used. However, the strict rule gives a lower rate than the headline rule in all cases, as it needs the alarm to ring during the event. These rates only include events where a drifter was within 50 km, so events with no drifter nearby are not counted. The result does not depend on the largest heatwave, since leaving it out changes the strict rates by less than 1 percentage point.
 
![Figure 6.1.1](figures/02b_fig1_detection_vs_chance.png)
 
*Figure 6.1.1: Detection rate of the drifter alarms (blue) and the chance baselines (grey), test years 2015–2022, for warm and cold events, per cell event (top) and per heatwave (bottom), under the headline and strict rules. Error bars on the detector are 95% intervals from resampling whole heatwaves. Error bars on the chance bars are the 2.5th to 97.5th percentile of 200 repeats.*
 
Detection came with false alarms and a delay. On the test years there were 0.92 false alarms per drifter-year for warm alarms and 0.43 for cold alarms, and the median delay was 5 days for both.
 
### 6.2 RQ2: Severity and cause
 
- To reproduce: run `03_cause.ipynb`, then `03c_season_split.ipynb`.
- Tables: `results/03_*.csv`, `results/03c_*.csv`
The severity analysis examined how closely drifter-based severity classifications matched those derived from satellite observations for detected events. Severity was categorised using the standard four-category framework, where higher categories indicate increasingly extreme anomalies. Comparison was performed on 8,849 detected warm events and 4,641 detected cold events from the 2015–2022 test period.
 
![Figure 6.2.1](figures/02_fig10b_severity_agreement.png)
 
*Figure 6.2.1: Satellite severity category against drifter severity category for the detected events, tuning years (2003–2014, top) and test years (2015–2022, bottom), for warm (left) and cold (right) events. Cell values are event counts and the diagonal marks exact agreement.*
 
The results showed strong agreement between the two data sources. For warm events, the drifter and satellite classifications matched exactly for 64% of events, and 98% were within one severity category of each other. For cold events, exact agreement was 58%, while 93% were within one category.
 
Most detected events were classified as Category 1 by both datasets, indicating that relatively mild extremes were much more common than severe events. The high "within one category" agreement suggests that drifters provide a reliable estimate of event severity, even when exact category agreement is not achieved. However, the dominance of Category 1 events likely contributes to the high agreement rates and should be considered when interpreting the results.
 
![Figure 6.2.2](figures/03_fig2_label_shares.png)
 
*Figure 6.2.2: Share of each cause label (movement, flux, residual, unclear, unclear because of a small rise, unclear because of gaps) on the alarm day, for all alarms, warm and cold alarms, drogued and undrogued alarms, and matched alarms only.*
 
Across 2,215 alarm days, the most common cause label was residual, accounting for 42.0% of all alarms. Movement accounted for 21.6%, while flux contributed only 3.2%. The remaining alarms were classified as unclear due either to a lack of a dominant process (14.4%) or missing data (18.8%).
 
Residual processes were particularly important for cold events, where they accounted for 46.2% of alarm days, compared with 37.1% for warm events. Movement contributed 27.2% of warm-event alarm days but only 16.7% of cold-event alarm days. Surface heat flux remained a minor contributor in both cases, accounting for just 2.4% of warm and 3.9% of cold alarm days.
 
![Figure 6.2.3](figures/03c_fig2_named_shares_by_season.png)
 
*Figure 6.2.3: Share of movement, flux and residual among the alarm days with a named cause, by season.*
 
Seasonal differences were also observed. Among alarm days with a named cause, movement explained 44.8% of winter events but only 23.5% of summer events. In contrast, residual processes dominated during summer, accounting for 72.5% of named causes. Flux remained small throughout the year, never exceeding 8.9% in any season.
 
These findings suggest that drifters can provide a useful estimate of extreme-event severity, but identifying the physical cause is more difficult. While horizontal movement explains a substantial fraction of events, especially during winter, the dominance of the residual category indicates that much of the observed variability cannot be explained by movement and surface heat flux alone. Additional processes such as mixing, eddies, subsurface influences, and methodological uncertainty appear to play a major role in generating temperature extremes in the Kuroshio region.
 
 
 
### 6.3 RQ3: Persistence
 
- To reproduce: run `04_persistence.ipynb`.
- Tables: `results/04_*.csv`
The persistence analysis assessed whether an ongoing reference event would continue for at least ten more days, using information available at each assessment time. The test set contained 625 eligible assessments on the alarm day, 373 five days later and 187 ten days later, giving 1,185 assessments from 202 drifters. These assessments are not independent events, because the same alarm can contribute observations at several assessment times. Later assessments also exclude cases with no drifter reading or whose matched reference event had already ended, so the three groups represent different eligible samples.
 
On the alarm day, 45.3% of warm assessments and 40.9% of cold assessments were associated with reference events that continued for at least ten more days. The median remaining duration was eight days for both groups, showing that detection alone did not establish whether an event would meet the ten-day persistence target. Across all assessment times, the logistic regression achieved a test AUC of 0.540, with a 95% drifter-bootstrap interval of 0.496–0.584 (Figure 6.3.1). Its discrimination was therefore weak, and the interval included chance-level performance; the duration-only baseline had an AUC of 0.511, compared with 0.500 for the climatology baseline.
 
Probability accuracy also showed limited benefit from the additional features. The logistic regression had a test Brier score of 0.267, compared with 0.250 for both baselines after rounding; because lower values indicate better probability predictions, the model did not improve this measure.
 
![Figure 6.3.1](figures/04_fig4_scores.png)
 
*Figure 6.3.1: AUC and Brier score for the persistence models in the tuning period (2003–2014) and test period (2015–2022), pooling warm and cold assessments across all three assessment times. Points show estimates and horizontal bars show 95% intervals obtained by resampling whole drifters; higher AUC and lower Brier scores indicate better performance. Source: Group 9 analysis, 04_persistence.ipynb and results/04_persistence_scores.csv.*
 
Performance varied across assessment times (Figure 6.3.2). The test AUC was 0.505 on the alarm day, 0.574 five days later and 0.561 ten days later, with respective 95% intervals of 0.460–0.557, 0.510–0.640 and 0.475–0.644. The five-day assessment showed modest discrimination above chance, whereas the alarm-day and ten-day intervals included 0.5. However, these differences do not demonstrate that waiting improves prediction for the same events, because eligibility and sample size changed between assessments.
 
![Figure 6.3.2](figures/04_fig3_roc.png)
 
*Figure 6.3.2: Test-period ROC curves for predicting at least ten further days of persistence, assessed on the alarm day and five and ten days later. Within each assessment offset, the duration-only baseline assigns the same score to every case and therefore has an AUC of 0.5 by construction. Source: Group 9 analysis, 04_persistence.ipynb and results/04_persistence_scores.csv.*
 
Sensitivity checks showed that the persistence horizon affected performance. A five-day target produced a test AUC of 0.577 (95% interval 0.543–0.615), while a twenty-day target gave 0.540 (0.485–0.596); removing the diagnostic mechanism features left the ten-day AUC almost unchanged at 0.539.
 
These sensitivity runs were not used to select the main model and do not replace the ten-day result. Overall, the current features provided limited evidence for predicting ten-day persistence in the test period, particularly when the first alarm was issued.
 
 
 
### 6.4 RQ4: Coverage
 
- To reproduce: run `05_coverage.ipynb`, then `05b_fleet_size.ipynb`.
- Tables: `results/05_*.csv`, `results/05b_*.csv`
Observational coverage was limited in the test years 2015–2022. At 50 km, a usable drifter was present during 12,076 of 140,765 warm reference cell events (8.6%) and 6,524 of 91,917 cold events (7.1%) in the full buffered OISST domain. Within the study box, the corresponding proportions were 13.5% (11,470/84,836) and 10.9% (6,201/56,936). Table 6.4.1 reports all three radii. The higher inside-box proportions reflect a different reference-event population for the same observation network. Coverage requires proximity during an event, without requiring an alarm; these cell-event denominators differ from the geographically grouped heatwaves evaluated in RQ1.
 
*Table 6.4.1: Reference cell-event coverage in 2015–2022. An event is covered when a usable daily drifter position is within the stated radius of its cell centre on at least one event day. The full domain includes the 2° OISST buffer around the study box; no alarm is required. Source: Group 9 analysis, results/05_coverage.csv.*
 
| Type | Radius (km) | Full domain covered / total (%) | Study box covered / total (%) |
|---|---|---|---|
| Warm | 25 | 5,132 / 140,765 (3.6) | 5,047 / 84,836 (5.9) |
| Warm | 50 | 12,076 / 140,765 (8.6) | 11,470 / 84,836 (13.5) |
| Warm | 100 | 25,243 / 140,765 (17.9) | 22,371 / 84,836 (26.4) |
| Cold | 25 | 2,949 / 91,917 (3.2) | 2,896 / 56,936 (5.1) |
| Cold | 50 | 6,524 / 91,917 (7.1) | 6,201 / 56,936 (10.9) |
| Cold | 100 | 14,413 / 91,917 (15.7) | 12,885 / 56,936 (22.6) |
 
At-least-once event coverage provided limited information about monitoring throughout an event’s lifetime. Inside the study box at 50 km, only 2.65% of warm and 2.60% of cold cell-event days had a usable drifter nearby. Annual warm event coverage ranged from 21.1% in 2015 to 5.7% in 2022; cold coverage ranged from 6.3% in 2018 to 14.6% in 2021. These descriptive differences reflect the overlap of trajectories with event locations and dates. They do not isolate a deployment effect, and the 2022 comparison also depends on observational availability near the archive endpoint.
 
Increasing the radius enlarged the covered population but changed conditional detection performance (Figure 6.4.1). From 50 to 100 km, inside-box warm coverage increased from 13.5% to 26.4%, while headline detection among covered events decreased from 74.2% to 70.2%. For cold events, coverage increased from 10.9% to 22.6% and headline detection decreased from 72.1% to 63.1%. Strict conditional detection instead increased, from 22.4% to 31.9% for warm events and from 25.7% to 32.4% for cold events. The wider radius therefore changed both spatial correspondence and the events eligible for evaluation; it did not uniformly improve or weaken all detection measures.
 
![Figure 6.4.1](figures/05_fig7_detection_by_distance.png)
 
*Figure 6.4.1: Coverage and conditional detection of reference cell events inside the study box at matching radii of 25, 50 and 100 km. Warm events are on the left and cold events on the right. Coverage in the top row uses all reference cell events; headline and strict detection in the lower rows use covered events. Solid lines show 2015–2022 and lighter dashed lines 2003–2014. The vertical line marks 50 km, selected on tuning data. Source: Group 9 analysis, results/05_distance_detector.csv; original figure: figures/05_fig7_detection_by_distance.png.*
 
The anomaly-agreement analysis supported a restricted matching distance. Across all test-period days, drifter-OISST anomaly correlation decreased from 0.904 for pairs within 25 km to 0.840 at 25–50 km and 0.658 at 50–100 km. These pairwise correlations describe spatial agreement, rather than event detection probability. The prespecified rule retaining at least 90% of nearest-bin correlation selected 50 km on tuning data. Raising the retention requirement to 95% selected 25 km, showing sensitivity to the agreement criterion rather than establishing a uniquely optimal radius.
 
Historical-track expansion increased scenario coverage substantially (Figure 6.4.2). At 50 km inside the study box, nominal 2× and 5× fleets produced mean warm coverage of 24.4% and 47.8%. At 12×, means reached 73.7% for warm and 72.1% for cold events; the respective 2.5th–97.5th percentile ranges across 100 draws were 72.2–75.2% and 70.5–73.9%. At 100 km, the 12× means were 93.0% and 92.5%, although greater proximity coverage does not establish equivalent temperature agreement. Each draw retained the scored year’s observed tracks and added other years’ complete track sets at their historical positions and day of year. The multipliers therefore describe nominal track-set expansion, with different numbers of drifters in different years. Temperatures were not simulated and detector performance was not rescored.
 
![Figure 6.4.2](figures/05b_fig1_coverage_by_fleet_size.png)
 
*Figure 6.4.2: Share of reference cell events covered against fleet size (multiple of the real fleet), with one line per matching distance (25, 50 and 100 km). Warm events are in the top row and cold events in the bottom row. The left two columns show the test years 2015–2022 (all events, then events inside the study box) and the right two columns show all years. Curves show means and shading gives the 2.5th–97.5th percentiles across 100 draws. Multipliers add complete historical track sets rather than an exact multiple of the drifter count. Temperatures and detector performance are not simulated. Source: Group 9 analysis, results/05b_coverage_summary.csv and results/05b_coverage_draws.csv; original figure: figures/05b_fig1_coverage_by_fleet_size.png.*
 
Coverage constrains the events for which detection, severity assessment and persistence modelling can receive drifter-based observational support. The observed proportions are descriptive and do not establish continuous monitoring. The fleet ranges describe variation among combinations from a finite historical trajectory pool, rather than confidence in future deployment outcomes. Together with declining spatial agreement and the partly dependent OISST reference, these results show why conditional performance must be reported alongside observational coverage.
 
 
 
---
 
## 7. Discussion and Limitations
 
### 7.1 Interpreting the results
 
Put simply, a drifter is useful when it is in the right place, and it rarely is. Under the strict rule, alarms caught 44% of warm and 46% of cold events, roughly double what randomly shifted alarms achieved (21% and 22%), and the two sets of intervals never overlapped. For about three in five detected events the drifter also gave the same severity category as OISST. Things get harder once we ask why an event happened or how long it will last. The cause labels shift a lot depending on the mixed-layer depth we assume, and the persistence model’s test AUC of 0.540 (95% interval 0.496–0.584) cannot be told apart from guessing.
 
All of this depends on a drifter being close by, which is where RQ4 comes in. Inside the study box at 50 km, a usable drifter passed near only about one warm cell event in seven, and on any given event day the chance of one being there was 2.65%. We can’t multiply the detection and coverage figures together, because they are counted over different sets of events. Still, the gap between them is large enough that sampling clearly matters more than how good the detector is. Even the most generous fleet scenario, twelve times the historical track set, only lifted warm coverage to about 74% at 50 km, and that assumes the extra drifters travel the same routes as past ones.
 
There is little point competing with gridded services on detection, since the Marine Heatwave Tracker (Schlegel, n.d.) and NOAA Coral Reef Watch (n.d.) already check every cell daily. Where drifters do offer something new is an hourly in-situ record that moves with the water. Knowing where a drifter is and how fast it is going lets us follow a temperature budget along its path. Zhao et al. (2026) separated heatwave drivers with model heat budgets; we tried something similar using observations alone. Mechanically it worked, but movement explained only about a fifth of alarm days, heat flux hardly any (3.2%), and 42% fell into the residual. Summer stands out. The residual made up 72.5% of named causes in summer, when mixed layers are at their shallowest, and the planted-data test showed that a real layer shallower than the assumed one lets part of the heat-flux signal leak into the residual. Some of what we called residual in summer could simply be surface heating that the budget failed to credit. Whichever way that turns out, we doubt drifters can attribute causes reliably without some information from below the surface.
 
This has a knock-on effect for persistence. Zhao et al. (2026) report that heatwaves driven by heat transport usually last longer and reach deeper than those driven by air-sea exchange, so we expected the cause labels to help the model. They didn’t: taking them out changed the test AUC from 0.540 to 0.539. Perhaps the labels are too noisy to carry any signal about duration, which is what the planted-data test and the large residual would lead you to expect. It is also possible that how long an event lasts depends mostly on its overall size, which a single drifter has no way of seeing. The data we have can’t separate the two.
 
### 7.2 Recommendation
 
Our recommendation to the Global Drifter Program, and to agencies that already rely on gridded heatwave alerts, is to use drifters to check those alerts locally rather than to run them as a separate alarm. If a gridded product flags an event and a usable drifter is within 50 km, the drifter’s alarm and severity category act as partly independent confirmation. Given the agreement rates, though, the category should be quoted as plus or minus one level. Detection rates for drifters also need to sit next to coverage figures. On its own, a detection rate gives a misleading impression of how much the network actually sees.
 
We would keep the cause labels diagnostic, “unclear” category included, until mixed-layer depth can be estimated independently at each alarm; nearby Argo profiles would be one option. We also advise against persistence forecasts built only on drifter data. On the alarm day, roughly 45% of warm and 41% of cold events went on for at least ten more days. Our model could not beat those base rates, so they are the fairer numbers to pass on. As for coverage, releasing more drifters along the usual paths would mostly resample the same water. Moorings and Argo floats are a more promising way to fill the gaps.
 
### 7.3 Limitations
 
The biggest caveat is that our reference is not independent of the drifters. OISST assimilates in-situ observations, GDP drifters among them (Huang et al. 2021), which probably inflates the agreement we report for both detection and severity. We have no way of knowing by how much. Repeating the comparison against a satellite-only product, or against an OISST run with drifter data withheld, would settle it.
 
Drifter behaviour also decides which events we could score at all. Because drifters follow the current and collect at surface convergence zones (D’Asaro et al. 2018), most scored events lie along the Kuroshio path. We can’t assume the results carry over to the slower coastal water off Kushimoto and Omaezaki, which is where fisheries are most exposed. Each comparison also sets a drifter’s daily mean at one point against a daily value for an entire 0.25° cell. Agreement drops off with distance: anomaly correlation was 0.904 within 25 km but only 0.658 at 50–100 km. The 50 km radius itself is partly a product of the 90% retention rule, since at 95% the rule would have chosen 25 km. The offset correction adds one more assumption, namely that the drifter-OISST difference in each square and season stayed as it was in the tuning years.
 
Some of our intervals are probably too narrow. Hourly values are interpolated, one event can be sampled by more than one drifter, and the same alarm can appear in several persistence assessments. Bootstrapping by drifter deals with dependence inside each drifter’s record, but not with drifters that share an event.
 
For the cause analysis, the planted-data test makes clear which assumptions matter most. Mixed layers here are shallow in summer, yet in winter they can reach below 100 m in the Kuroshio Extension (de Boyer Montégut et al. 2004). Holding depth fixed would understate the heat-flux piece in summer and overstate it in winter, so labels could be pushed in opposite directions by season. That may account for some of the summer residual. The flux data are coarse as well: the NCEP/NCAR reanalysis (Kalnay et al. 1996) has a grid of roughly 1.9°, against 0.25° for the normal. Because the normal is smooth, fronts and eddies near the jet are blurred, and some of the movement signal there has likely landed in the residual. Whatever ends up in the residual, whether mixing, entrainment, drifter slip or instrument error, cannot be pulled apart with these data. We also could not label 18.8% of alarm days because budget inputs were missing. If those days are unusual in where or when they occur, the label shares will be biased in ways we cannot correct.
 
The baseline raises one more issue. The normal and thresholds are refitted each year from earlier data, so every refit from 2018 on includes some years of the 2017–2025 Large Meander (Japan Meteorological Agency, 2025). The baseline therefore leans toward meander conditions, which may hide some warm anomalies near Tokai in the later test years. The GDP archive stops in October 2022, so that final year is incomplete. Finally, all event and alarm definitions were fixed on the tuning data, and we only tested sensitivity to the matching radius and the persistence horizon. Everything here also comes from a single region.
 
---
 
## 8. Conclusion and Future Work
 
### 8.1 Conclusion
 
This study shows that GDP drifters can provide useful evidence for detecting and describing temperature extremes in the Kuroshio and its Extension. By combining drifter observations with a local OISST temperature reference, we assessed whether events could be detected while they were still happening and how well their severity could be described. We also examined possible causes, remaining duration and observational coverage. Together, these analyses show where drifter-based monitoring works and where its current limits lie.
 
The clearest finding is that detection performance exceeded the randomised baseline in the test period. Among geographically grouped events with a usable drifter within 50 km, strict detection rates reached 44% for warm events and 46% for cold events, compared with baseline rates of 21% and 22%. Drifter observations also provided useful severity information. Exact agreement with the OISST severity category was 64.3% for detected warm events and 58.4% for detected cold events. Agreement increased to 97.6% and 92.7% when a difference of one category was allowed. These results support using drifters to identify ongoing extremes and describe their approximate severity where observations are available.
 
The mechanism analysis added a way to interpret the observed temperature changes. Diagnostic temperature budgets compared changes associated with movement through background temperature gradients and surface heat exchange, while retaining an unresolved component. This allowed us to assess possible explanations without assuming that every extreme had a single identifiable cause. The labels describe consistency with particular processes rather than prove causation; in particular, the residual cannot be assigned directly to mixing.
 
For persistence, the study established an important distinction between detecting an event and predicting how long it will continue. The logistic regression model did not show a reliable advantage for predicting at least ten further days of an event. Its pooled test AUC was 0.540, with a 95% drifter-bootstrap interval of 0.496–0.584. Its Brier score was also higher than those of the simple baselines: 0.267 compared with approximately 0.250. The current model therefore provides limited support for ten-day persistence prediction, even though the detection analysis shows value in identifying ongoing events.
 
Coverage analysis explains why these local detection results cannot be extended to the whole region. Within the study box, usable drifters covered 13.5% of warm and 10.9% of cold reference cell events under the 50 km rule. Coverage was lower across the full buffered domain, at 8.6% and 7.1%. These figures measure whether an event had a nearby observation on at least one day, not whether it was monitored continuously. The study therefore identifies sparse sampling as a major constraint on regional use.
 
Overall, the main contribution is a tested workflow that links event detection and severity assessment with diagnostic interpretation and an explicit measure of coverage. The results support GDP drifters as a local complement to gridded SST monitoring, rather than a stand-alone regional system. Their strongest demonstrated value is in detecting and describing sampled extremes; reliable persistence prediction and stronger physical attribution remain areas for further work. Comparisons with OISST should also be understood as agreement with a reference product, not fully independent validation, because OISST incorporates in-situ observations.
 
### 8.2 Future work
 
Future work should first address the gaps in drifter coverage. Moorings could provide continuous records at fixed locations, while Argo profiles could help describe conditions below the surface. These observations could support the analysis where drifter records are limited, although differences in measurement depth and timing would need to be considered.
 
The detector also needs further testing against observations that are independent of OISST. A documented warming event off Tokai during the Kuroshio Large Meander could provide a useful case study. This would allow us to examine when alarms appeared and which events were missed, provided suitable independent observations are available.
 
For persistence, the next step should be to test whether information about the wider event improves predictions beyond the local drifter record. Potential inputs include the event’s spatial extent and recent changes in the surrounding SST field. Any such information must be available at the assessment time to avoid using future observations. New models should continue to be compared with the simple baselines on separate test periods, with attention to both discrimination and the accuracy of predicted probabilities. Evaluating the same eligible events at successive assessment times would also help distinguish genuine improvements from changes in the sample.
 
Finally, mechanism analysis could use mixed-layer depth estimates closer to the time and location of each alarm. This would help assess how much the surface heat-flux estimate depends on the assumed depth. Where these observations are unavailable, testing a range of depths would show whether the labels remain stable. Cases without enough evidence should continue to be labelled “unclear”.
 
---
 
## 9. Installation
 
### 9.1 Requirements
 
- Python 3.12 (the version the notebooks were run with), and Jupyter (to open and run the notebooks)
- An internet connection for the first run of `01_load_and_subset.ipynb`. Nothing has to be downloaded by hand: the notebook downloads the drifter data (through `clouddrift`), OISST (NOAA CoastWatch ERDDAP), NCEP/NCAR Reanalysis 1 (NOAA PSL THREDDS) and GOSML (NOAA PMEL), cuts them to the study box and saves them in `data_cache/`. The NOAA servers can answer "too many requests"; the NCEP download waits and retries.
- About 1 GB of free disk space for `data_cache/` (it was about 860 MB after a full run)
- Run the notebooks from the repository's top folder (where they are saved), because they find `src/`, `data_cache/`, `figures/` and `results/` from there
### 9.2 Set up the environment
 
Clone the repository:
 
```bash
git clone https://github.com/tishaylan/DATA3001.git
cd DATA3001
```
 
Create and activate a virtual environment:
 
```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
```
 
Install the dependencies:
 
```bash
pip install -r requirements.txt
```
 
Alternatively, with Anaconda:
 
```bash
conda create -n kuroshio-sst python=3.12
conda activate kuroshio-sst
pip install -r requirements.txt
```
 
Start Jupyter from the repository folder and open the notebooks there:
 
```bash
jupyter lab
```
 
### 9.3 Dependencies
 
The code uses the packages below. `requirements.txt` pins the versions the notebooks were last run with.
 
```
numpy
pandas
xarray
netCDF4
pyarrow
scikit-learn
matplotlib
clouddrift
ipykernel
jupyterlab
```
 
 
---
 
## 10. Reproducing the Results
 
To reproduce every result and figure in this report, set up the environment (section 9), then run the notebooks **in order**, because each notebook reads files written by the one before. Open each notebook in Jupyter and choose **Run All**, or run from the command line in the repository's top folder (the notebooks find `src/`, `data_cache/`, `figures/` and `results/` from there). To run all nine notebooks in order from the command line (on Windows, use Git Bash):
 
```bash
for nb in 01_load_and_subset 02_normal_and_extremes 02b_detection_check \
          03_cause 03b_validate_cause 03c_season_split \
          04_persistence 05_coverage 05b_fleet_size; do
    jupyter nbconvert --to notebook --execute --inplace $nb.ipynb
done
```
 
### To reproduce one result
 
Each result needs the notebooks it reads from, run in this order.
 
| Result | Run these notebooks, in order |
|---|---|
| Detection rates and false alarms (6.1) | `01_load_and_subset`, `02_normal_and_extremes`, `02b_detection_check` |
| Severity and cause shares (6.2) | `01_load_and_subset`, `02_normal_and_extremes`, `03_cause` (and `03b_validate_cause` for the planted-data test) |
| Cause by season (6.2) | `01_load_and_subset`, `02_normal_and_extremes`, `03_cause`, `03c_season_split` |
| Persistence scores (6.3) | `01_load_and_subset`, `02_normal_and_extremes`, `03_cause`, `04_persistence` |
| Coverage (6.4) | `01_load_and_subset`, `02_normal_and_extremes`, `05_coverage` |
| Fleet size (6.4) | `01_load_and_subset`, `02_normal_and_extremes`, `05_coverage`, `05b_fleet_size` |
 
### Notes
 
- If a file in `data_cache/` already exists, `01_load_and_subset.ipynb` reuses it. Delete the file to download it again.
- Downloaded datasets can change slightly when they are downloaded again. `data_cache/manifest.json` records the settings each file was made with.
- Figures are saved to `figures/` and tables to `results/`.
- `06_presentation_figures.ipynb` redraws the figures used in the presentation and the worked-example figure in section 5.4 (`figures/06_slide_worked_example.png`). Run it last if you need those figures. It does not change any result.
- A fresh clone has no `data_cache/` files, so `01_load_and_subset.ipynb` downloads everything on its first run, and notebook 02 must then be run in full before the later notebooks.
 
---
 
## 11. Reflection on AI Use
 
The AI tools we used were Claude (Anthropic 2026) and ChatGPT (OpenAI 2026). Throughout the project, artificial intelligence (AI) played a substantial role in speeding up routine work and handling tedious, less logic-heavy tasks. A key use was helping to create and design the graphs used in the analysis. We wanted the graphs to be easy to read and visually clear, and AI saved a lot of time on plotting code and formatting. We still checked each graph against our results to make sure it showed what we intended. AI was also used for occasional error handling and debugging.
 
During research, AI helped us find relevant papers and resources much faster by providing links and short overviews. This let us filter for the information we needed without spending time on studies that were not relevant. Overall, AI was a useful way to fill gaps in our knowledge, and we read the sources ourselves before using them.
 
In contrast, AI tools can be proactive. They assume what we want and what the code results mean, and this can lead them to change key values and sections without permission. When we asked a question because we wanted to understand something about the project, the AI sometimes skipped the explanation and started writing code or a full Word document that we had not asked for. When we asked it to explain the ROC curve for the persistence model, it said the logistic regression curve was clearly above the baselines. At alarm day + 0, however, the test AUC was only 0.505, almost the same as chance. We found this by reading the figure legend and our results ourselves. Another time, while we were learning to read the severity agreement figure, it quoted the 69% exact agreement as if it applied to both warm and cold events. That figure was the warm tuning-year value, and the cold value was 52%. We caught it by checking the panel titles, and from then on we asked it to say which panel each number came from. In each case the AI decided what we wanted without checking, and we had to stop it and ask again.
 
---
 
## 12. Acknowledgements
 
We thank our client, Shane Elipot, for providing the project and the drifter dataset it is built on, and for the insight he shared when we met with him. We thank our tutors, Toan Nguyen and Wilson Wongso, who guided and helped us through the term, and our supervisors, Flora Salim and Lachlan Astfalck, for their support and feedback.
 
---
 
## 13. References
 
Anthropic. 2026, *Claude* [Large language model], Retrieved November 23, 2026, from https://claude.ai
 
D'Asaro, EA, Shcherbina, AY, Klymak, JM, Molemaker, J, Novelli, G, Guigand, CM, Haza, AC, Haus, BK, Ryan, EH, Jacobs, GA, Huntley, HS, Laxague, NJM, Chen, S, Judt, F, McWilliams, JC, Barkan, R, Kirwan, AD, Poje, AC & Özgökmen, TM 2018, 'Ocean convergence and the dispersion of flotsam', *Proceedings of the National Academy of Sciences*, vol. 115, no. 6, pp. 1162–1167. https://doi.org/10.1073/pnas.1718453115
 
de Boyer Montégut, C, Madec, G, Fischer, AS, Lazar, A & Iudicone, D 2004, 'Mixed layer depth over the global ocean: an examination of profile data and a profile-based climatology', *Journal of Geophysical Research: Oceans*, vol. 109, C12003. https://doi.org/10.1029/2004JC002378
 
Elipot, S, Lumpkin, R, Perez, RC, Lilly, JM, Early, JJ & Sykulski, AM 2016, 'A global surface drifter data set at hourly resolution', *Journal of Geophysical Research: Oceans*, vol. 121, pp. 2937–2966. https://doi.org/10.1002/2016JC011716
 
Elipot, S, Sykulski, A, Lumpkin, R, Centurioni, L & Pazos, M 2022a, 'A dataset of hourly sea surface temperature from drifting buoys', *Scientific Data*, vol. 9, article 567. https://doi.org/10.1038/s41597-022-01670-2
 
Elipot, S, Sykulski, A, Lumpkin, R, Centurioni, L & Pazos, M 2022b, *Hourly location, current velocity, and temperature collected from Global Drifter Program drifters world-wide*, dataset, NOAA National Centers for Environmental Information, subset used: 130–150°E, 28–40°N, 2003–2022, accessed 23 November 2026. https://doi.org/10.25921/x46c-3620
 
Hobday, AJ, Alexander, LV, Perkins, SE, Smale, DA, Straub, SC, Oliver, ECJ, Benthuysen, JA, Burrows, MT, Donat, MG, Feng, M, Holbrook, NJ, Moore, PJ, Scannell, HA, Sen Gupta, A & Wernberg, T 2016, 'A hierarchical approach to defining marine heatwaves', *Progress in Oceanography*, vol. 141, pp. 227–238. https://doi.org/10.1016/j.pocean.2015.12.014
 
Hobday, AJ, Oliver, ECJ, Sen Gupta, A, Benthuysen, JA, Burrows, MT, Donat, MG, Holbrook, NJ, Moore, PJ, Thomsen, MS, Wernberg, T & Smale, DA 2018, 'Categorizing and naming marine heatwaves', *Oceanography*, vol. 31, no. 2, pp. 162–173. https://doi.org/10.5670/oceanog.2018.205
 
Huang, B, Liu, C, Banzon, V, Freeman, E, Graham, G, Hankins, B, Smith, T & Zhang, H-M 2021, 'Improvements of the Daily Optimum Interpolation Sea Surface Temperature (DOISST) version 2.1', *Journal of Climate*, vol. 34, no. 8, pp. 2923–2939. https://doi.org/10.1175/JCLI-D-20-0166.1
 
Japan Meteorological Agency 2025, *Kuroshio dai-dakō no shūsoku ni tsuite [End of the Kuroshio Large Meander]*, press release, 29 August, jointly issued with the Japan Coast Guard, accessed 23 November 2026. https://www.data.jma.go.jp/kaiyou/data/db/kaikyo/etc/20250829_end_of_kuroshioLM.pdf
 
Kalnay, E, Kanamitsu, M, Kistler, R, Collins, W, Deaven, D, Gandin, L, Iredell, M, Saha, S, White, G, Woollen, J, Zhu, Y, Chelliah, M, Ebisuzaki, W, Higgins, W, Janowiak, J, Mo, KC, Ropelewski, C, Wang, J, Leetmaa, A, Reynolds, R, Jenne, R & Joseph, D 1996, 'The NCEP/NCAR 40-year reanalysis project', *Bulletin of the American Meteorological Society*, vol. 77, no. 3, pp. 437–471. https://doi.org/10.1175/1520-0477(1996)077<0437:TNYRP>2.0.CO;2
 
NOAA Coral Reef Watch n.d., *Daily Global 5km Satellite Marine Heatwave Watch*, version 1.0.1, released 21 September 2021, National Oceanic and Atmospheric Administration, accessed 23 November 2026. https://coralreefwatch.noaa.gov/product/marine_heatwave/
 
OpenAI. 2026, *ChatGPT* [Large language model], Retrieved November 23, 2026, from https://chatgpt.com
 
Schlegel, RW n.d., *Marine Heatwave Tracker*, Marine Heatwaves, accessed 23 November 2026. https://www.marineheatwaves.org/tracker.html
 
Sugimoto, S 2025, 'Marine heatwave off Tokai, Japan, attributed to the Kuroshio Large Meander Path, and an associated increase in summer rainfall over Japan', *Journal of Oceanography*, vol. 81, pp. 63–79. https://doi.org/10.1007/s10872-024-00741-9
 
Zhao, Z, Holbrook, NJ, Capotondi, A, Cravatte, S, Kajtar, JB, Sen Gupta, A, Behrens, E, Doblin, MA, Feng, M, Kiss, AE & Spillman, CM 2026, 'Toward a mechanistic characterisation of marine heatwaves', *Scientific Reports*, vol. 16, article 11092. https://doi.org/10.1038/s41598-026-40354-4
 
