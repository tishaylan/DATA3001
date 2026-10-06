# Project Proposal: [Project Title]

**Group:** [Group name / group number]
**Members:** Mohammed Alketbi, [Name 2], [Name 3], [Name 4]

## 1. Project Overview

## 1. Project Overview

Marine temperature alerts usually tell us that a place is unusually warm, but not why. In the Kuroshio region, warm water can appear because the current carries it in from elsewhere, because the sea surface heats locally through the air above it, or through a mix of both. The cause matters, because warm water carried in by a current may last longer than local heating, which changes what fisheries, aquaculture operators and coastal communities should expect.

We propose a monitoring tool that follows drifting ocean buoys from the Global Drifter Program through the Kuroshio region. For each new hourly reading, it will:

1. compare the buoy's temperature with what is normal for that place and time of year,
2. flag the reading if it is unusually warm, and
3. estimate how much of the warming came from the buoy moving into warmer water, and how much from the water itself changing along the buoy's path.

The tool is a transparent monitoring aid, not a black-box forecast. It will also report how many drifters are nearby, so users know how much to trust each alert.

**Scope.** We use near-surface temperature and velocity data from the drifters, and we test the tool by replaying past data as if it were arriving live. We do not claim to predict ocean currents, estimate economic losses, or provide an operational warning service.

## 2. Research Questions and Objectives

### Research Questions

* **RQ1:** Using only past data, can an anomaly detector flag temperature extremes better than a simple raw-temperature threshold?
* **RQ2:** When the temperature rises above normal, can we tell from drifter data whether the drifter moved into warmer water or the water itself got warmer, and is this consistent with ERA5 weather data?
* **RQ3:** At the moment an alarm goes off, is the dominant cause (carried in or water got warmer) associated with how long the warm event lasts?
* **RQ4:** Where, and how often, are there enough drifters to support detection?

### Objectives

* [Objective 1]
* [Objective 2]
* [Objective 3]

## 3. Background and Significance

Explain:

* What is the problem?
* Why is it important?
* Who or what is affected?
* What existing studies or solutions address this problem?
* What gap or opportunity does your project address?

[Background, motivation, and relevant existing work.]

## 4. Data and Study Region

All groups will use the **Global Drifter Program (GDP)** dataset. Describe how your group will use it.

* **Region:** [Define your selected geographic region]
* **Time period:** [Start year/date – end year/date]
* **Variables:** [Relevant variables, e.g. location, velocity, SST]
* **Observations:** [Number of observations/drifters, if known]
* **Selection:** [Explain any filtering or selection criteria]

Our group has chosen the Kuroshio and its Extension, 130–150°E and 28–40°N, and selected the drifter data by longitude and latitude. The region contains 1,701,931 hourly readings from 831 drifters. The archive runs from March 1990 to October 2022, but only 1.25% of readings are from before 2003, so we use 2003–2022 (2022 ends on 31 October). Our analysis uses the fitted non-diurnal sea surface temperature (`sst1`), which removes the daily day–night cycle so that it reflects changes over several days. We use it to build a normal temperature for each 1° square and time of year from 2003–2014, and compare later readings with that normal.

We cleaned the data with three filters. First, we kept only readings with quality flag 5, meaning both the temperature estimate and its uncertainty are within the expected range, which keeps 95.1% of readings. Second, we kept only readings whose standard uncertainty (`err_sst1`) is at most 0.3 K, which removes a further 0.20% where the fit was unreliable, including a short episode in one drifter in March 2011 where the fitted temperature was physically impossible. Third, we kept only `sst1` between 2 and 32 °C, limits we chose for plausibility, which removes 510 readings (about 0.03%) from three drifters, such as readings of 43.7 °C. After cleaning, 1,613,946 readings (94.8%) from 798 drifters remain.

## 5. Initial Analysis

Show that you have explored the data and that your proposed project is feasible.

[Include relevant figures, tables, maps, or visualisations.]

**Figure 1.** [Brief description.]

[Briefly describe the key findings from your initial analysis and how they motivate the project.]

## 6. Proposed Method

Describe what your group plans to do with the data.

1. **Data preparation:** [What will you clean/filter/transform?]
2. **Analysis/model:** [What methods will you use?]
3. **Baseline/comparison:** [What will you compare against, if applicable?]
4. **Evaluation:** [How will you determine whether your approach works?]
5. **Final product:** [What will the user see, learn, or be able to do?]

## 7. Expected Outcomes

* [Expected finding/output 1]
* [Expected finding/output 2]
* [Expected finding/output 3]

## 8. Scope and Limitations

Briefly define what your group can realistically accomplish.

* [What is included?]
* [What is outside the scope?]
* [Important assumptions or limitations]
* [Potential data/technical challenges]

## 9. Timeline and Group Plan

| Week  | Phase          | Output         | Responsibility |
| ----- | -------------- | -------------- | -------------- |
| 1–2   | [Phase]        | [Output]       | [Member(s)]    |
| 3–4   | [Phase]        | [Output]       | [Member(s)]    |
| 5–6   | [Phase]        | [Output]       | [Member(s)]    |
| 7–8   | [Phase]        | [Output]       | [Member(s)]    |
| 9–10  | [Phase]        | [Output]       | [Member(s)]    |
| 11–12 | [Finalisation] | [Final output] | [Group]        |

## References

[Add references to relevant studies, methods, and the Global Drifter Program dataset.]
