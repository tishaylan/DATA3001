# DATA3001 Project (Group 9): Detecting Sea Surface Temperature Extremes in the Kuroshio with Drifting Buoys
 
Client: Shane Elipot, NOAA Global Drifter Program · Course: DATA3001, UNSW · Region: Kuroshio and its Extension (130–150°E, 28–40°N)
 
---
 
## Table of Contents
 
1. [Abstract](#1-abstract)
2. [Introduction](#2-introduction)
3. [Literature Review](#3-literature-review)
4. [Data](#4-data)
5. [Changes Since the Proposal](#5-changes-since-the-proposal)
6. [Methodology](#6-methodology)
7. [Results](#7-results)
8. [Discussion and Limitations](#8-discussion-and-limitations)
9. [Conclusion and Future Work](#9-conclusion-and-future-work)
10. [Repository Structure](#10-repository-structure)
11. [Installation](#11-installation)
12. [Reproducing the Results](#12-reproducing-the-results)
13. [Project Status](#13-project-status)
14. [Support Information](#14-support-information)
15. [Contributors](#15-contributors)
16. [Acknowledgements](#16-acknowledgements)
17. [References](#17-references)
---
 
## 1. Abstract
 
> [TODO: 150–250 words. State the problem, the data, the method, the main result for each research question, and the main limitation. Write this last.]
 
---
 
## 2. Introduction
 
### 2.1 Problem and motivation
 
> [TODO: Why do sea surface temperature extremes matter? Why are drifters a candidate for detecting them? You can build on sections 1 and 3 of the proposal.]
 
### 2.2 Research questions
 
| # | Research question |
|---|---|
| RQ1 | Can drifters detect temperature extremes while they are happening? |
| RQ2 | Can we assess the severity of an extreme and its likely cause? |
| RQ3 | Can we predict whether an extreme will persist for 10 more days? |
| RQ4 | How well do drifters cover these extremes at 25, 50 and 100 km? |
 
### 2.3 Scope
 
> [TODO: One paragraph on the study region, the study years and what is outside the scope.]
 
---
 
## 3. Literature Review
 
> [TODO: Summarise the sources below in your own words and state the gap this project addresses.]
 
| Source | What it establishes | What it leaves open |
|---|---|---|
| Hobday et al. (2016) | [TODO] | [TODO] |
| Sugimoto (2025) | [TODO] | [TODO] |
| Zhao et al. (2026) | [TODO] | [TODO] |
| Elipot et al. (2016, 2022a) | [TODO] | [TODO] |
| [TODO: further sources] | [TODO] | [TODO] |
 
---
 
## 4. Data
 
### 4.1 Sources
 
| Dataset | Used for | Resolution and period | Access |
|---|---|---|---|
| NOAA Global Drifter Program, hourly product v2.01.1 (Elipot et al., 2016, 2022a, 2022b) | The detector: drifter position and sea surface temperature (`sst1`, the fitted non-diurnal SST) | Hourly, 2003 to 31 October 2022 | Loaded in `01_load_and_subset.ipynb` with the `clouddrift` package (`datasets.gdp1h()`) |
| NOAA OISST v2.1 | The reference: defines the normal and the satellite events | Daily, 0.25° grid | Downloaded in `01_load_and_subset.ipynb` from the NOAA CoastWatch ERDDAP server (`ncdcOisst21Agg_LonPM180`) |
| [TODO: confirm: NCEP/NCAR Reanalysis 1 or ERA5] | Net surface heat flux and wind, for the cause analysis | [TODO] | Downloaded in `01_load_and_subset.ipynb` [TODO: add the source address] |
| NOAA PMEL GOSML mixed-layer depth | Mixed-layer depth, for the cause analysis | Monthly climatology, 1° grid | Downloaded in `01_load_and_subset.ipynb` from `pmel.noaa.gov/gosml` |
 
### 4.2 Cleaning and quality control
 
Three filters are applied to the drifter data. [TODO: confirm the numbers still match the final version of `01_load_and_subset.ipynb`.]
 
1. Keep only readings with quality flag 5 (`flg_sst1 == 5`), which keeps 95.1% of readings.
2. Keep only readings with standard uncertainty `err_sst1` of at most 0.3 K, which removes a further 0.20%.
3. Keep only `sst1` between 2 and 32 °C, which removes 510 readings (about 0.03%) from three drifters.
After cleaning, 1,613,946 readings (94.8%) from 798 drifters remain. A daily mean needs at least 12 hourly readings. [TODO: add any further steps, such as sensor faults and drogue status.]
 
<p align="center">
  <img src="figures/flag_counts.png" width="500">
  <br>
  <em>Figure 1: Quality of SST estimates using flags</em>
</p>
[TODO: confirm `figures/flag_counts.png` is still in the repository, or change the path.]
 
### 4.3 Data splits
 
| Years | Role |
|---|---|
| 1981–2002 | First fit of the normal |
| 2003–2014 | Tuning years: choose settings |
| 2015–2022 | Test years: used once |
 
### 4.4 Data summary
 
> [TODO: Number of drifters, drifter-days and events used in the analysis. Add a table or figure from the results.]
 
### 4.5 Where the data is stored
 
- Downloaded and intermediate files are written to `data_cache/` when the notebooks run. [TODO: confirm the folder name and that it is excluded from the repository.]
- Large files are not committed to the repository. [TODO: add the shared drive link if the marker needs the cached files.]
---
 
## 5. Changes Since the Proposal
 
> [TODO: The final report extends the proposal, so say what changed and why. Edit the rows below.]
 
| Item | In the proposal | In the final analysis | Why |
|---|---|---|---|
| Research questions | [TODO] | RQ1–RQ4 as in section 2.2 | [TODO] |
| Reference for the normal | A seasonal normal for each 1° grid cell from 2003–2014 drifter data | OISST, 0.25° grid, refitted every year using only earlier years | [TODO] |
| Heat-flux data | ERA5 | [TODO: confirm the dataset used] | [TODO] |
| Baseline comparison | Raw-temperature threshold | [TODO] | [TODO] |
| [TODO] | [TODO] | [TODO] | [TODO] |
 
---
 
## 6. Methodology
 
> [TODO: Each subsection below has the code location and available figures filled in. Write the explanation under each heading.]
 
### 6.1 The normal
 
- Implemented in: `src/extremes.py`, run from `02_normal_and_extremes.ipynb`.
- Output: `data_cache/02_normal_coefs.nc` (one fit per study year).
- Figures: `02_fig1_normal_example.png`, `02_fig2_fit_error.png`, `02_fig3_oisst_vs_drifter_normal.png`.
> [TODO: Explain the model: a linear regression per grid square with seasonal terms and a trend, refitted each year using earlier years only. State how the form of the model (number of harmonics, trend) was chosen.]
 
![TODO: caption](figures/02_fig1_normal_example.png)
 
### 6.2 Thresholds
 
- Implemented in: `src/extremes.py`, run from `02_normal_and_extremes.ipynb`.
- Output: `data_cache/02_thresholds_primary.nc`.
- Figures: `02_fig4_threshold_lines.png`, `02_fig5_threshold_gap_maps.png`.
> [TODO: 90th and 10th percentile of past anomalies for each square and day of year. State how many years and which days are pooled.]
 
![TODO: caption](figures/02_fig4_threshold_lines.png)
 
### 6.3 Satellite reference events
 
- Implemented in: `src/extremes.py`, run from `02_normal_and_extremes.ipynb`.
- Output: `data_cache/02_reference_events.parquet`.
- Figure: `02_fig6_reference_events.png`.
> [TODO: A cell beyond its threshold for at least 5 days, gaps of up to 2 days joined.]
 
![TODO: caption](figures/02_fig6_reference_events.png)
 
### 6.4 Drifter alarms and matching
 
- Implemented in: `src/extremes.py`, run from `02_normal_and_extremes.ipynb`.
- Output: `data_cache/02_alarms.parquet`, `data_cache/02_alarm_active_days.parquet`.
- Figures: `02_fig7a_offset_by_season.png`, `02_fig7b_offset_effect.png`, `02_fig7c_offset_time_shift.png` (the offset between drifter and satellite).
> [TODO: Alarm rule (2 days in a row), how long it stays on, matching to events (same type, within 50 km), headline versus strict.]
 
### 6.5 Checking the detection against chance
 
- Implemented in: `src/detection_check.py`, run from `02b_detection_check.ipynb`. [TODO: confirm]
- Output: `results/02b_*.csv`.
> [TODO: How the chance baselines were built.]
 
### 6.6 Severity and cause (RQ2)
 
- Implemented in: `src/cause.py`, run from `03_cause.ipynb`.
- Planted-data test of the method: `src/synthetic_ocean.py` (made-up ocean data [TODO: confirm]), run from `03b_validate_cause.ipynb`.
- Split by season: `src/season_split.py`, run from `03c_season_split.ipynb`. [TODO: confirm]
- Output: `data_cache/03_cause_budget.parquet`, `results/03_*.csv`, `results/03b_*.csv`, `results/03c_*.csv`.
- Figures: `03_fig6_planted_data.png`, `03_fig7_null_test.png` (tests of the method), `03_fig10_sensitivity.png`, `03_fig11_quiet_day_test.png`.
> [TODO: Severity categories, the movement / flux / residual split, mixed-layer depth, Monte Carlo uncertainty, the labelling rule.]
 
![TODO: caption](figures/03_fig6_planted_data.png)
 
### 6.7 Persistence (RQ3)
 
- Implemented in: `src/persistence.py`, run from `04_persistence.ipynb`.
- Output: `data_cache/04_*.parquet`, `results/04_*.csv`.
> [TODO: Inputs, the two baselines, logistic regression, the scores used (AUC, Brier), tune versus test years.]
 
### 6.8 Coverage (RQ4)
 
- Implemented in: `src/coverage.py` and `src/coverage_figures.py`, run from `05_coverage.ipynb`.
- Fleet-size experiment: `src/fleet_size.py`, run from `05b_fleet_size.ipynb`. [TODO: confirm]
- Output: `data_cache/05_event_coverage.parquet`, `results/05_*.csv`, `results/05b_*.csv`.
> [TODO: Distances of 25, 50 and 100 km, the fleet-size experiment.]
 
---
 
## 7. Results
 
> [TODO: For each research question, state the result in one or two sentences, then show the figure or table. The figures listed are all in `figures/`. The one shown under each heading is a suggestion.]
 
### 7.1 RQ1: Detection
 
- To reproduce: run `02_normal_and_extremes.ipynb`, then `02b_detection_check.ipynb`.
- Tables: `results/02_*.csv`, `results/02b_*.csv`
- Figures available:
  - `02_fig8_detection_vs_false_alarms.png`, `02_fig8c_detection_vs_false_alarms_cold.png`
  - `02_fig8b_coverage_vs_detection.png`
  - `02_fig9_delay.png`
  - `02_fig11_baseline_robustness.png`
  - `02b_fig1_detection_vs_chance.png`, `02b_fig2_heatwave_sizes.png`
> [TODO: Headline and strict detection rates, comparison with chance, false alarms per drifter-year.]
 
![TODO: caption](figures/02b_fig1_detection_vs_chance.png)
 
### 7.2 RQ2: Severity and cause
 
- To reproduce: run `03_cause.ipynb`, then `03c_season_split.ipynb`.
- Tables: `results/03_*.csv`, `results/03c_*.csv`
- Figures available:
  - Severity: `02_fig10_severity.png`, `02_fig10b_severity_agreement.png`
  - Cause: `03_fig1_example_events.png`, `03_fig2_label_shares.png`, `03_fig3_labels_by_season.png`, `03_fig4_labels_by_now_offset.png`, `03_fig5_label_map.png`
  - Before the event: `03_fig8_before_event_composites.png`, `03_fig9_before_event_effects.png`
  - By season: `03c_fig1_label_shares_by_season.png`, `03c_fig2_named_shares_by_season.png`, `03c_fig3_summer_minus_winter.png`
> [TODO: Severity agreement, cause shares, depth sensitivity, cause by season.]
 
![TODO: caption](figures/03_fig2_label_shares.png)
 
### 7.3 RQ3: Persistence
 
- To reproduce: run `04_persistence.ipynb`.
- Tables: `results/04_*.csv`
- Figures available: `04_fig1_persist_share.png`, `04_fig2_days_left.png`, `04_fig3_roc.png`, `04_fig4_scores.png`, `04_fig5_calibration.png`, `04_fig6_coefficients.png`, `04_fig7_sensitivity.png`
> [TODO: AUC and Brier score against the baselines on the test years.]
 
![TODO: caption](figures/04_fig4_scores.png)
 
### 7.4 RQ4: Coverage
 
- To reproduce: run `05_coverage.ipynb`, then `05b_fleet_size.ipynb`.
- Tables: `results/05_*.csv`, `results/05b_*.csv`
- Figures available:
  - `05_fig1_coverage_by_distance.png`, `05_fig2_coverage_by_year.png`, `05_fig3_coverage_map.png`, `05_fig4_coverage_season_region.png`, `05_fig10_year_season_heatmap.png`
  - `05_fig5_subsample_curve.png`
  - `05_fig6_agreement_by_distance.png`, `05_fig7_detection_by_distance.png`, `05_fig8_status_agreement.png`, `05_fig9_share_of_events_flagged.png`
  - Maps: `05_map_cells_reached.png`, `05_map_drifter_days.png`
  - Fleet size: `05b_fig1_coverage_by_fleet_size.png`, `05b_fig2_cell_days_by_fleet_size.png`
> [TODO: Share of events covered at 25, 50 and 100 km, and the fleet-size results.]
 
![TODO: caption](figures/05_fig1_coverage_by_distance.png)
 
![TODO: caption](figures/05b_fig1_coverage_by_fleet_size.png)
 
---
 
## 8. Discussion and Limitations
 
> [TODO: Interpret the results against the research questions and the literature.]
 
| Limitation | Effect on the results | Possible improvement |
|---|---|---|
| [TODO] | [TODO] | [TODO] |
| [TODO] | [TODO] | [TODO] |
| [TODO] | [TODO] | [TODO] |
 
---
 
## 9. Conclusion and Future Work
 
> [TODO: Answer each research question in one sentence. List next steps.]
 
---
 
## 10. Repository Structure
 
```
.
├── README.md
├── 01_load_and_subset.ipynb      Downloads and cleans the data, cuts it to the study box
├── 02_normal_and_extremes.ipynb  The normal, thresholds, satellite events, drifter alarms and scoring (RQ1)
├── 02b_detection_check.ipynb     Checks the detection against chance
├── 03_cause.ipynb                Severity and cause of each alarm (RQ2)
├── 03b_validate_cause.ipynb      Planted-data test of the cause method
├── 03c_season_split.ipynb        Cause results split by season
├── 04_persistence.ipynb          Will the extreme last? (RQ3)
├── 05_coverage.ipynb             How many extremes do drifters see? (RQ4)
├── 05b_fleet_size.ipynb          Coverage if the fleet were larger
├── src/
│   ├── 00_explore.ipynb          Looks at the data first [TODO: confirm]
│   ├── extremes.py               Normal, thresholds, events, alarms and matching (shared by all notebooks)
│   ├── detection_check.py        Calculations for 02b_detection_check.ipynb [TODO: confirm]
│   ├── cause.py                  Movement, flux and residual split; labelling rule
│   ├── synthetic_ocean.py        Made-up ocean data for the planted-data test [TODO: confirm]
│   ├── season_split.py           Calculations for 03c_season_split.ipynb [TODO: confirm]
│   ├── persistence.py            Persistence features, baselines and logistic regression
│   ├── coverage.py               Coverage calculations
│   ├── coverage_figures.py       Coverage figures [TODO: confirm]
│   └── fleet_size.py             Calculations for 05b_fleet_size.ipynb [TODO: confirm]
├── figures/                      Output figures (PNG)
├── results/                      Output tables (CSV) [TODO: confirm folder name]
└── data_cache/                   Downloaded and intermediate files (not committed) [TODO: confirm folder name]
```
 
### What each file does
 
| File | What it does | Reads | Writes |
|---|---|---|---|
| `01_load_and_subset.ipynb` | Loads the drifter data, keeps the study region, applies the quality filter, downloads OISST, heat flux and mixed-layer depth | Internet downloads | `data_cache/cleaned_gdp.parquet`, `oisst_region.nc`, the heat-flux file, `gosml_mld.nc`, `manifest.json` |
| `02_normal_and_extremes.ipynb` | Fits the normal, builds thresholds and satellite events, raises drifter alarms, scores detection | `cleaned_gdp.parquet`, `oisst_region.nc`, `manifest.json` | `data_cache/02_*`, `results/02_*.csv`, `figures/02_*.png` |
| `02b_detection_check.ipynb` | Compares detection with chance and by heatwave size | `data_cache/02_*` | `results/02b_*.csv`, `figures/02b_*.png` |
| `03_cause.ipynb` | Splits each alarm's rise into movement, flux and residual and labels the cause | `data_cache/02_*`, the heat-flux file, `gosml_mld.nc` | `data_cache/03_cause_budget.parquet`, `results/03_*.csv`, `figures/03_*.png` |
| `03b_validate_cause.ipynb` | Tests the cause method on made-up data | Nothing from `data_cache/` | `results/03b_*.csv` |
| `03c_season_split.ipynb` | Splits the cause labels by season | `data_cache/03_cause_budget.parquet` | `results/03c_*.csv`, `figures/03c_*.png` |
| `04_persistence.ipynb` | Predicts whether an extreme lasts 10 more days | `data_cache/02_*`, `03_cause_budget.parquet` | `data_cache/04_*.parquet`, `results/04_*.csv`, `figures/04_*.png` |
| `05_coverage.ipynb` | Measures how many events have a drifter nearby | `data_cache/02_*`, `oisst_region.nc` | `data_cache/05_event_coverage.parquet`, `results/05_*.csv`, `figures/05_*.png` |
| `05b_fleet_size.ipynb` | Repeats the coverage calculation with a larger fleet | `data_cache/05_*` | `results/05b_*.csv`, `figures/05b_*.png` |
| `src/*.py` | Functions used by the notebooks above | n/a | n/a |
 
[TODO: Check each "Reads" and "Writes" entry against the notebooks. Find which notebook writes `results/06_*.csv`, which is not in the repository list.]
 
---
 
## 11. Installation
 
### 11.1 Requirements
 
- Python [TODO: version, for example 3.11]
- About [TODO] GB of free disk space for `data_cache/`
- An internet connection for the first run of `01_load_and_subset.ipynb` (the data is downloaded)
### 11.2 Set up the environment
 
Clone the repository:
 
```bash
git clone [TODO: repository URL]
cd [TODO: repository folder]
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
 
If you use conda instead:
 
```bash
conda create -n kuroshio python=[TODO: version]
conda activate kuroshio
pip install -r requirements.txt
```
 
### 11.3 Dependencies
 
The code uses the packages below. [TODO: add a `requirements.txt` to the repository, pinned with `pip freeze`.]
 
```
numpy
pandas
xarray
netCDF4
pyarrow
scipy
scikit-learn
matplotlib
clouddrift
jupyter
```
 
| Package | Used for |
|---|---|
| `numpy`, `pandas` | Arrays and tables |
| `xarray`, `netCDF4` | Reading and writing the gridded satellite, flux and depth files |
| `pyarrow` | Reading and writing the `.parquet` files in `data_cache/` |
| `scikit-learn` | Logistic regression for the persistence analysis (`src/persistence.py`) |
| `matplotlib` | Figures |
| `clouddrift` | Loading and subsetting the Global Drifter Program hourly dataset |
| `jupyter` | Running the notebooks |
 
---
 
## 12. Reproducing the Results
 
Run the notebooks **in order**, because each notebook reads files written by the one before. Open each notebook in Jupyter and choose **Run All**, or run from the command line in the repository folder:
 
```bash
jupyter nbconvert --to notebook --execute --inplace 01_load_and_subset.ipynb
```
 
| Step | Notebook | Produces | Approximate run time |
|---|---|---|---|
| 1 | `01_load_and_subset.ipynb` | Cleaned drifter data and the cached satellite, flux and depth files | [TODO] |
| 2 | `02_normal_and_extremes.ipynb` | Normal, thresholds, events, alarms and RQ1 tables | [TODO] |
| 3 | `02b_detection_check.ipynb` | Detection compared with chance | [TODO] |
| 4 | `03_cause.ipynb` | RQ2 tables and figures | About 2–3 minutes |
| 5 | `03b_validate_cause.ipynb` | Planted-data test of the cause method | [TODO] |
| 6 | `03c_season_split.ipynb` | Cause results by season | [TODO] |
| 7 | `04_persistence.ipynb` | RQ3 tables and figures | [TODO] |
| 8 | `05_coverage.ipynb` | RQ4 tables and maps | [TODO] |
| 9 | `05b_fleet_size.ipynb` | Fleet-size results | [TODO] |
 
### To reproduce one result
 
| Result | Run |
|---|---|
| Detection rates and false alarms | Steps 1, 2 and 3 |
| Cause shares and depth sensitivity | Steps 1, 2 and 4 |
| Cause by season | Steps 1, 2, 4 and 6 |
| Persistence scores | Steps 1, 2, 4 and 7 |
| Coverage | Steps 1, 2 and 8 |
| Fleet size | Steps 1, 2, 8 and 9 |
 
### Notes
 
- If a file in `data_cache/` already exists, `01_load_and_subset.ipynb` reuses it. Delete the file to download it again.
- Downloaded datasets can change slightly when they are downloaded again. `data_cache/manifest.json` records the settings each file was made with.
- Figures are saved to `figures/` and tables to `results/`.
- [TODO: Run the notebooks from a fresh clone to confirm that the file paths inside them work from the repository folder.]
---
 
## 13. Project Status
 
| Part | Status |
|---|---|
| Data loading and cleaning | [TODO: Complete / In progress] |
| RQ1: Detection | [TODO] |
| RQ2: Severity and cause | [TODO] |
| RQ3: Persistence | [TODO] |
| RQ4: Coverage | [TODO] |
| Final report | [TODO] |
 
Known issues: [TODO]
 
---
 
## 14. Support Information
 
For questions about the code or the results, contact the group members listed below. For questions about the data, see the dataset documentation linked in the [References](#17-references).
 
---
 
## 15. Contributors
 
| Name | zID | Contribution |
|---|---|---|
| Kexi Zhang | [TODO] | [TODO] |
| Lefika Kauta | [TODO] | [TODO] |
| Xinke Li | [TODO] | [TODO] |
| Mohammed Rashed Ali Alshabbani Alketbi | [TODO] | [TODO] |
| Tishaylan Gungudoo | [TODO] | [TODO] |
 
---
 
## 16. Acknowledgements
 
We thank our client, Shane Elipot, and the DATA3001 teaching team at UNSW for their guidance. [TODO: add anyone else.]
 
---
 
## 17. References
 
> [TODO: Keep only the sources you cite. Add any new ones, for example the OISST and heat-flux dataset papers.]
 
Copernicus Climate Change Service. (2018). *ERA5 hourly data on single levels*. Climate Data Store. doi:10.24381/cds.adbb2d47.
 
Elipot, S., Lumpkin, R., Perez, R. C., Lilly, J. M., Early, J. J. & Sykulski, A. M. (2016). A global surface drifter data set at hourly resolution. *Journal of Geophysical Research: Oceans* **121**, 2937-2966. doi:10.1002/2016JC011716.
 
Elipot, S., Sykulski, A., Lumpkin, R., Centurioni, L. & Pazos, M. (2022a). A dataset of hourly sea surface temperature from drifting buoys. *Scientific Data* **9**, 567. doi:10.1038/s41597-022-01670-2.
 
Elipot, S., Sykulski, A., Lumpkin, R., Centurioni, L. & Pazos, M. (2022b). *Hourly location, current velocity, and temperature collected from Global Drifter Program drifters world-wide*. NOAA National Centers for Environmental Information. Dataset version 2.01.1. doi:10.25921/x46c-3620.
 
Fisheries Agency of Japan. (2025). *Impacts of marine environmental change on fisheries and aquaculture*. Ministry of Agriculture, Forestry and Fisheries, Japan.
 
Hobday, A. J. et al. (2016). A hierarchical approach to defining marine heatwaves. *Progress in Oceanography* **141**, 227-238.
 
Huang, B. et al. (2021). Improvements of the Daily Optimum Interpolation SST (DOISST) Version 2.1. *Journal of Climate* **34**, 2923-2939.
 
Japan Meteorological Agency. (2025). *Kuroshio Large Meander portal: August 2017 to April 2025*. Japan Meteorological Agency.
 
Kalnay, E. et al. (1996). The NCEP/NCAR 40-year reanalysis project. *Bulletin of the American Meteorological Society* **77**, 437-471.
 
NOAA Coral Reef Watch. (n.d.). *Daily Global 5-km Satellite Marine Heatwave Watch*. NOAA Coral Reef Watch.
 
Schlegel, R. W. (n.d.). *Marine Heatwave Tracker*.
 
Sugimoto, S. (2025). Marine heatwave off Tokai, Japan, attributed to the Kuroshio Large Meander Path, and an associated increase in summer rainfall over Japan. *Journal of Oceanography* **81**, 63-79. doi:10.1007/s10872-024-00741-9.
 
Wakayama Prefecture. (2022). *Kushimoto Regional Comprehensive Fisheries Infrastructure Development Plan*. Wakayama Prefecture.
 
Zhao, Z., Holbrook, N. J., Capotondi, A., et al. (2026). Toward a mechanistic characterisation of marine heatwaves. *Scientific Reports* **16**, 11092. doi:10.1038/s41598-026-40354-4.
 
