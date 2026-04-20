# Comparing Time-to-Event and Binary Outcome Methods in Clinical Trials

This repository contains code, selected outputs, and poster-ready figures for an MSc Biostatistics practicum project comparing time-to-event methods with fixed-time binary outcome methods in clinical trials.

## Why this project matters

Clinical trial outcomes such as death or disease progression occur over time, but they are often simplified into binary outcomes measured at a fixed follow-up time. That simplification can ignore timing information and can be distorted by incomplete follow-up (censoring). This project uses simulation to evaluate how much information is lost and how statistical performance changes when time-to-event outcomes are reduced to binary outcomes.

## Study aim

The project compares time-to-event methods with binary outcome methods and evaluates how simplifying outcomes affects:

- bias
- coverage
- power
- Type I error

## Methods compared

### Time-to-event methods
- Cox proportional hazards regression
- Log-rank test
- Exponential models
- Restricted mean survival time (RMST)

### Binary outcome methods
- Logistic regression
- Risk difference
- Risk ratio
- Kaplan–Meier-based estimators that account for censoring

## Main simulation settings

The simulations varied:

- sample size: 50 to 1000
- baseline cumulative incidence at `t = 1`
- hazard ratio: 1.0 to 2.0
- censoring: 0% to 40%
- hazard structure: proportional and non-proportional hazards

## Key findings

- Time-to-event methods generally had higher power and more stable estimation.
- Under moderate to high censoring, naive binary methods showed reduced power and increased bias.
- Kaplan–Meier-based binary estimators improved performance and often approached time-to-event methods.
- RMST performed well under non-proportional hazards.
- Simplifying time-to-event outcomes into binary outcomes can lead to information loss, especially when censoring is present.

## Repository structure

```text
practicum-github-repo-excellent/
├── README.md
├── .gitignore
├── CITATION.cff
├── R/
│   └── simulation_study_main.R
├── data/
│   └── derived/
│       └── simulation_summary_gradlevel.rds
├── outputs/
│   ├── figures/
│   │   ├── main/
│   │   └── supplementary/
│   └── tables/
│       ├── main/
│       └── supplementary/
└── docs/
    ├── repo_checklist.md
    └── poster_assets_guide.md
```

## Main script

The main analysis script is:

- `R/simulation_study_main.R`

This script:

1. defines the simulation truth and data-generating mechanisms
2. generates trial data under multiple scenarios
3. fits time-to-event and binary outcome methods
4. summarizes performance across simulation replicates
5. produces tables and poster-ready figures

## Recommended files for a poster or QR code

The best files to highlight on GitHub or link through a poster QR code are in:

- `outputs/figures/main/`
- `outputs/tables/main/`

These include the strongest poster-ready figures and the main summary tables.

## How to run

Open R or RStudio in the repository root and run:

```r
source("R/simulation_study_main.R")
```

### Main packages used

- `data.table`
- `survival`
- `future`
- `future.apply`
- `sandwich`
- `lmtest`
- `ggplot2`
- `survRM2`
- optional: `logistf`

## Data note

The repository includes a derived summary `.rds` file for reproducibility. For easy viewing without R, summary tables are also provided in CSV format under `outputs/tables/`.

## Suggested citation

Boahemaah, S. Comparing time-to-event and binary outcome methods in clinical trials: a simulation study. MSc Biostatistics Practicum Project, University of Toronto.
