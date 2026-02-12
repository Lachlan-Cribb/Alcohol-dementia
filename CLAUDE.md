# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Causal inference analysis of alcohol consumption effects on cognitive decline/dementia using ASPREE trial data. Implements four estimators (NICE, IPW, ICE, SDR) validated on simulated data then applied to real data.

## Development Environment

```bash
nix develop          # Enter shell with R + all packages
```

R code is formatted with `air format` (config in `air.toml`: 100 char width, 2 spaces).

## Pipeline Commands

```r
targets::tar_make()                                    # Run pipeline (parallel via crew)
targets::tar_visnetwork()                              # Visualize DAG
targets::tar_load(target_name)                         # Load a computed target
targets::tar_meta(fields = error, complete_only = TRUE) # Find failures
```

Check `logs/` for crew worker output on failures.

## Architecture

### Pipeline Flow (_targets.R)

**Simulated data path:**
`sim_data()` → wide data.table → each estimator (nice, ipw, smoothed_ice, sdr) applied via `tar_rep` batching (100 × 1000 samples). Ground truth computed from 1M-sample always-treat run.

**Real data path:**
11 ASPREE CSVs → `make_dataset()` → event indicators → alcohol exposure → eligibility filter (≥21 drinks/week) → drop AV2 → MICE imputation (intermittent-only for cognitive vars) → outcomes → remove prevalent cases → `prepare_for_est()` rename to standard names → estimators

### Data Format Convention

Wide format with underscore-separated time indices: `L1_1`, `A_3`, `Y_8`. Columns: `id`, `W1`-`W3` (baseline), `L1`-`L5` (time-varying), `A` (treatment), `C` (censoring), `D` (competing/death), `Y` (outcome). Downstream estimators call `wide_to_long()` which melts to person-period rows and shifts Y/C/D forward one period (event indicates occurrence during *next* interval).

### Estimator Interface

All estimators take wide data + covariate lists and return `data.table(time, A/risk_0/risk_1, risk)`. Key differences:
- **nice.R**: wraps `gfoRmula::gformula()`
- **ipw.R**: stabilized weights with truncation at `sqrt(n)*log(n/5)`
- **time_smoothed_ice.R**: backward-iterating pseudo-outcomes, handles competing risk
- **sdr.R**: wraps `lmtp::lmtp_survival()` with SuperLearner ensemble

### Simulation (R/simulate_data.R)

`dependencies` defines parent variables using `{t}` / `{t-1}` template notation. `coefs` gives coefficient vectors (intercept first). `select_history()` builds design matrices by resolving templates to column names. Binary variables (L3, L4, C, D, Y) use logistic link; continuous (L1, L2, L5) use identity + noise. C/D/Y are absorbing (once 1, all subsequent values NA).

### Vendored lmtp Package

`lmtp/` contains a full local copy of the lmtp package used by the SDR estimator.

## Key Conventions

- **data.table everywhere** — `:=` for reference modification, `copy()` inside functions
- Packages loaded via `tar_option_set(packages=...)` in `_targets.R`, not `library()` in functions
- Competing risk (death) handled explicitly in all estimators; censoring zeroed under intervention
- Markov restrictions applied to some variables via `markov_vars` parameter in estimators
