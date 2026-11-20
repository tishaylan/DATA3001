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
13. [Contributors](#13-contributors)
14. [Acknowledgements](#14-acknowledgements)
15. [References](#15-references)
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
| NCEP/NCAR Reanalysis 1 (Kalnay et al., 1996) | Net surface heat flux and 10 m wind, for the cause analysis | Daily, T62 Gaussian grid (about 1.9°) | Downloaded in `01_load_and_subset.ipynb` from the NOAA PSL THREDDS server (`psl.noaa.gov/thredds`, `surface_gauss` files); saved as `data_cache/ncep2_flux_wind.nc` |
| NOAA PMEL GOSML mixed-layer depth | Mixed-layer depth, for the cause analysis | Monthly climatology, 1° grid | Downloaded in `01_load_and_subset.ipynb` from `pmel.noaa.gov/gosml` |
 
### 4.2 Cleaning and quality control
 
Three filters are applied to the drifter data in `01_load_and_subset.ipynb`, in this order:
 
1. Keep only readings with quality flag 5 (`flg_sst1 == 5`).
2. Keep only readings with standard uncertainty `err_sst1` between 0 and 0.3 K.
3. Keep only `sst1` between −2 and 35 °C (physically plausible sea surface temperatures).

[TODO: add the share each filter removes. The notebook prints these counts ("quality filter dropped: ...") only when it rebuilds `data_cache/cleaned_gdp.parquet`; the proposal's 95.1% / 0.20% / 510 readings were for the whole 1990–2022 archive and the old 2–32 °C range, so they no longer apply.]

After cleaning, 1,594,320 hourly readings from 783 drifters remain (1 January 2003 to 31 October 2022). A daily mean needs at least 12 hourly readings. [TODO: add any further steps, such as sensor faults and drogue status.]
 
![Figure 1: Quality of SST estimates using flags](figures/flag_counts.png)
 
*Figure 1: Quality of SST estimates using flags.*
 
### 4.3 Data splits
 
| Years | Role |
|---|---|
| 1981–2002 | First fit of the normal |
| 2003–2014 | Tuning years: choose settings |
| 2015–2022 | Test years: used once |
 
### 4.4 Data summary
 
> [TODO: Number of drifters, drifter-days and events used in the analysis. Add a table or figure from the results.]
 
### 4.5 Where the data is stored
 
- Downloaded and intermediate files are written to `data_cache/` when the notebooks run. Its `.nc`, `.parquet` and `.csv` files are excluded from the repository by `.gitignore` (about 860 MB after a full run).
- Large files are not committed to the repository. [TODO: add the shared drive link if the marker needs the cached files.]
---
 
## 5. Changes Since the Proposal
 
> [TODO: The final report extends the proposal, so say what changed and why. Edit the rows below.]
 
| Item | In the proposal | In the final analysis | Why |
|---|---|---|---|
| Research questions | [TODO] | RQ1–RQ4 as in section 2.2 | [TODO] |
| Reference for the normal | A seasonal normal for each 1° grid cell from 2003–2014 drifter data | OISST, 0.25° grid, refitted every year using only earlier years | [TODO] |
| Heat-flux data | ERA5 | NCEP/NCAR Reanalysis 1 | [TODO] |
| Baseline comparison | Raw-temperature threshold | [TODO] | [TODO] |
| [TODO] | [TODO] | [TODO] | [TODO] |
 
---
 
## 6. Methodology
 
> [TODO: Each subsection below has the code location filled in. Write the explanation under each heading.]
 
### 6.1 The normal
 
- Implemented in: `src/extremes.py`, run from `02_normal_and_extremes.ipynb`.
- Output: `data_cache/02_normal_coefs.nc` (one fit per study year).
> [TODO: Explain the model: a linear regression per grid square with seasonal terms and a trend, refitted each year using earlier years only. State how the form of the model (number of harmonics, trend) was chosen.]
 
![TODO: caption](figures/02_fig1_normal_example.png)
 
### 6.2 Thresholds
 
- Implemented in: `src/extremes.py`, run from `02_normal_and_extremes.ipynb`.
- Output: `data_cache/02_thresholds_primary.nc`.
> [TODO: 90th and 10th percentile of past anomalies for each square and day of year. State how many years and which days are pooled.]
 
![TODO: caption](figures/02_fig4_threshold_lines.png)
 
### 6.3 Satellite reference events
 
- Implemented in: `src/extremes.py`, run from `02_normal_and_extremes.ipynb`.
- Output: `data_cache/02_reference_events.parquet`.
> [TODO: A cell beyond its threshold for at least 5 days, gaps of up to 2 days joined.]
 
![TODO: caption](figures/02_fig6_reference_events.png)
 
### 6.4 Drifter alarms and matching
 
- Implemented in: `src/extremes.py`, run from `02_normal_and_extremes.ipynb`.
- Output: `data_cache/02_alarms.parquet`, `data_cache/02_alarm_active_days.parquet`.
> [TODO: Alarm rule (2 days in a row), how long it stays on, matching to events (same type, within 50 km), headline versus strict.]
 
### 6.5 Checking the detection against chance
 
- Implemented in: `src/detection_check.py`, run from `02b_detection_check.ipynb`.
- Output: `results/02b_*.csv`.
> [TODO: How the chance baselines were built.]
 
### 6.6 Severity and cause (RQ2)
 
- Implemented in: `src/cause.py`, run from `03_cause.ipynb`.
- Planted-data test of the method: `src/synthetic_ocean.py` (made-up ocean data), run from `03b_validate_cause.ipynb`.
- Split by season: `src/season_split.py`, run from `03c_season_split.ipynb`.
- Output: `data_cache/03_cause_budget.parquet`, `results/03_*.csv`, `results/03b_*.csv`, `results/03c_*.csv`.
> [TODO: Severity categories, the movement / flux / residual split, mixed-layer depth, Monte Carlo uncertainty, the labelling rule.]
 
![TODO: caption](figures/03_fig6_planted_data.png)
 
### 6.7 Persistence (RQ3)
 
- Implemented in: `src/persistence.py`, run from `04_persistence.ipynb`.
- Output: `data_cache/04_*.parquet`, `results/04_*.csv`.
> [TODO: Inputs, the two baselines, logistic regression, the scores used (AUC, Brier), tune versus test years.]
 
### 6.8 Coverage (RQ4)
 
- Implemented in: `src/coverage.py` and `src/coverage_figures.py`, run from `05_coverage.ipynb`.
- Fleet-size experiment: `src/fleet_size.py`, run from `05b_fleet_size.ipynb`.
- Output: `data_cache/05_event_coverage.parquet`, `results/05_*.csv`, `results/05b_*.csv`.
> [TODO: Distances of 25, 50 and 100 km, the fleet-size experiment.]
 
---
 
## 7. Results
 
> [TODO: For each research question, state the result in one or two sentences, then show the figure or table. The figure under each heading is a suggestion; every figure is in `figures/`.]
 
### 7.1 RQ1: Detection
 
- To reproduce: run `02_normal_and_extremes.ipynb`, then `02b_detection_check.ipynb`.
- Tables: `results/02_*.csv`, `results/02b_*.csv`
> [TODO: Headline and strict detection rates, comparison with chance, false alarms per drifter-year.]
 
![TODO: caption](figures/02b_fig1_detection_vs_chance.png)
 
### 7.2 RQ2: Severity and cause
 
- To reproduce: run `03_cause.ipynb`, then `03c_season_split.ipynb`.
- Tables: `results/03_*.csv`, `results/03c_*.csv`
> [TODO: Severity agreement, cause shares, depth sensitivity, cause by season.]
 
![TODO: caption](figures/03_fig2_label_shares.png)
 
### 7.3 RQ3: Persistence
 
- To reproduce: run `04_persistence.ipynb`.
- Tables: `results/04_*.csv`
> [TODO: AUC and Brier score against the baselines on the test years.]
 
![TODO: caption](figures/04_fig4_scores.png)
 
### 7.4 RQ4: Coverage
 
- To reproduce: run `05_coverage.ipynb`, then `05b_fleet_size.ipynb`.
- Tables: `results/05_*.csv`, `results/05b_*.csv`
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
├── README.md                     The project proposal
├── README_template.md            This report
├── requirements.txt              Python packages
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
│   ├── 00_explore.ipynb          First look at the data (not needed to reproduce the results)
│   ├── extremes.py               Normal, thresholds, events, alarms and matching (shared by all notebooks)
│   ├── detection_check.py        Calculations for 02b_detection_check.ipynb
│   ├── cause.py                  Movement, flux and residual split; labelling rule
│   ├── synthetic_ocean.py        Made-up ocean data for the planted-data test
│   ├── season_split.py           Calculations for 03c_season_split.ipynb
│   ├── persistence.py            Persistence features, baselines and logistic regression
│   ├── coverage.py               Coverage calculations
│   ├── coverage_figures.py       Coverage figures
│   └── fleet_size.py             Calculations for 05b_fleet_size.ipynb
├── figures/                      Output figures (PNG)
├── results/                      Output tables (CSV)
└── data_cache/                   Downloaded and intermediate files (not committed)
```

The notebooks are in the repository's top folder and find `src/`, `data_cache/`, `figures/` and `results/` from there (`ROOT = Path(".")`), so open and run them from that folder.
 
 
---
 
## 11. Installation
 
### 11.1 Requirements
 
- Python 3.12 (the version the notebooks were run with), and Jupyter (to open and run the notebooks)
- An internet connection for the first run of `01_load_and_subset.ipynb`. Nothing has to be downloaded by hand: the notebook downloads the drifter data (through `clouddrift`), OISST (NOAA CoastWatch ERDDAP), NCEP/NCAR Reanalysis 1 (NOAA PSL THREDDS) and GOSML (NOAA PMEL), cuts them to the study box and saves them in `data_cache/`. The NOAA servers can answer "too many requests"; the NCEP download waits and retries.
- About 1 GB of free disk space for `data_cache/` (it was about 860 MB after a full run)
- Run the notebooks from the repository's top folder (where they are saved), because they find `src/`, `data_cache/`, `figures/` and `results/` from there

### 11.2 Set up the environment
 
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
 
### 11.3 Dependencies
 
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
 
## 12. Reproducing the Results
 
Run the notebooks **in order**, because each notebook reads files written by the one before. Open each notebook in Jupyter and choose **Run All**, or run from the command line in the repository's top folder (the notebooks find `src/`, `data_cache/`, `figures/` and `results/` from there):
 
```bash
jupyter nbconvert --to notebook --execute --inplace 01_load_and_subset.ipynb
```
 
| Step | Notebook | What it does | Main outputs |
|---|---|---|---|
| 1 | `01_load_and_subset.ipynb` | Downloads the drifter, OISST, NCEP and GOSML data, applies the drifter quality filters and cuts everything to the study box | `data_cache/cleaned_gdp.parquet`, `oisst_region.nc`, `ncep2_flux_wind.nc`, `gosml_mld.nc`, `manifest.json`; `figures/flag_counts.png` |
| 2 | `02_normal_and_extremes.ipynb` | Fits the normal and thresholds, finds the satellite events, runs the drifter alarms and scores them (RQ1) | `data_cache/02_normal_coefs.nc`, `02_thresholds_primary.nc`, `02_reference_events.parquet`, `02_alarms.parquet`, `02_alarm_active_days.parquet`, `02_outputs.json`; `results/02_*.csv`; `figures/02_fig*.png` |
| 3 | `02b_detection_check.ipynb` | Compares the detection with chance baselines and groups events into heatwaves | `results/02b_chance_summary.csv`, `02b_detection_rates.csv`, `02b_heatwave_groups.csv` and others; `figures/02b_fig*.png` |
| 4 | `03_cause.ipynb` | Severity and the movement / flux / residual split for each alarm, with Monte Carlo uncertainty and labels (RQ2) | `data_cache/03_cause_budget.parquet`; `results/03_label_shares.csv`, `03_sensitivity.csv`, `03_cause_budget.csv` and others; `figures/03_fig*.png` (except figures 6 and 7) |
| 5 | `03b_validate_cause.ipynb` | Tests the cause method on planted (made-up) data | `results/03b_planted_scenarios.csv`, `03b_null_test.csv`; `figures/03_fig6_planted_data.png`, `03_fig7_null_test.png` |
| 6 | `03c_season_split.ipynb` | Cause results split by season | `results/03c_label_shares_by_season.csv`, `03c_named_shares_by_season.csv`, `03c_summer_minus_winter.csv`; `figures/03c_fig*.png` |
| 7 | `04_persistence.ipynb` | Builds the features and labels, fits the logistic regression and the two baselines (RQ3) | `data_cache/04_features.parquet`, `04_labels.parquet`, `04_predictions.parquet`; `results/04_persistence_scores.csv`, `04_calibration.csv`, `04_coefficients.csv` and others; `figures/04_fig*.png` |
| 8 | `05_coverage.ipynb` | How many extremes had a drifter within 25, 50 and 100 km (RQ4) | `data_cache/05_event_coverage.parquet`; `results/05_coverage.csv`, `05_best_distance.csv`, `05_agreement.csv` and others; `figures/05_fig*.png` |
| 9 | `05b_fleet_size.ipynb` | Coverage if the drifter fleet were larger | `results/05b_coverage_summary.csv`, `05b_cell_days_summary.csv` and others; `figures/05b_fig*.png` |
 
To check that the code runs before a full run, notebooks 02 to 05b have a `quick_test = True` switch near the top. It runs one year (or a small sub-box) with few resamples, and its numbers are not results. Its outputs go to `results/quick_test/`, `figures/quick_test/` and `data_cache/quick_test/` (not committed), so a quick test never overwrites the real results. Set it back to `False` for the real run.
 
### Notes
 
- If a file in `data_cache/` already exists, `01_load_and_subset.ipynb` reuses it. Delete the file to download it again.
- Downloaded datasets can change slightly when they are downloaded again. `data_cache/manifest.json` records the settings each file was made with.
- Figures are saved to `figures/` and tables to `results/`.
- A fresh clone has no `data_cache/` files, so `01_load_and_subset.ipynb` downloads everything on its first run, and notebook 02 must then be run in full before the later notebooks.

---
 
## 13. Contributors
 
| Name | zID | Contribution |
|---|---|---|
| Kexi Zhang | [TODO] | [TODO] |
| Lefika Kauta | [TODO] | [TODO] |
| Xinke Li | [TODO] | [TODO] |
| Mohammed Rashed Ali Alshabbani Alketbi | [TODO] | [TODO] |
| Tishaylan Gungudoo | [TODO] | [TODO] |
 
---
 
## 14. Acknowledgements
 
We thank our client, Shane Elipot, and the DATA3001 teaching team at UNSW for their guidance. [TODO: add anyone else.]
 
---
 
## 15. References
 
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
 
