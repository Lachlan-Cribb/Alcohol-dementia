# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

This is a causal inference research project analyzing the effects of alcohol consumption on cognitive health using longitudinal data from the ASPREE study. The analysis implements custom time-smoothed estimators (TMLE and ICE g-formula) to handle time-varying confounding in target trial emulation frameworks.

## Environment Setup

```bash
# Enter development environment (Nix required)
nix develop
```

Environment variables are configured in `.env`:
- `DATA_DIR`: Path to ASPREE data CSV files
- `CACHE_DIR`: Target cache directory (`_targets`)
- `NCPUS`: Number of parallel workers

## Running the Analysis

The project uses the `targets` package for pipeline management with parallel execution via `crew`.

```r
# Run entire pipeline
targets::tar_make()

# Visualize pipeline structure
targets::tar_visnetwork()

# Load and inspect specific targets
targets::tar_load(target_name)

# Run specific targets
targets::tar_make(target_name)

# Check pipeline status
targets::tar_outdated()
```

## Code Architecture

### Pipeline Structure

The main pipeline (`_targets.R`) sources three modular target files:

1. **`simulation_targets.R`** - Validates estimation methods against synthetic data with known ground truth. Runs 300 simulation batches comparing NICE, IPW, TMLE, and time-smoothed estimators.

2. **`ice_targets.R`** - Real data analysis using Time-Smoothed ICE g-formula with 250 bootstrap samples. Handles multiple imputation via mice.

3. **`tmle_targets.R`** - Real data analysis using Time-Smoothed TMLE with SuperLearner ensemble estimation.

### R Function Organization

Functions are organized as one function per file in `R/`:

- **Estimation methods**: `time_smoothed_tmle.r`, `time_smoothed_ice.R`, `tmle.R`, `nice.R`, `ipw.R`
- **Data processing**: `make_dataset.R`, `prepare_outcomes.R`, `missing_data.R`
- **Utilities**: `utils.R`, `model_formulas.R`, `learners.R`, `fit_ensemble.R`
- **Parameters**: `constants.R` - defines all variable names and simulation parameters

### Key Methodological Details

- **Time-smoothed estimators**: Pool data across time points to estimate iterated conditional expectations, following Sussman et al. for TMLE
- **SuperLearner library**: GLM, bayesglm, earth (MARS), mgcv (GAM) with optional correlation screening
- **Weight truncation**: Propensity scores truncated at 0.05 threshold
- **Missing data**: Multiple imputation using CART method via mice package
- **Inference**: Influence function-based confidence intervals for TMLE; bootstrap intervals for ICE

### Data Structure

- **Baseline covariates**: 18 variables including demographics, health status, cognitive scores
- **Time-varying covariates**: 14 variables tracked across annual visits
- **Outcomes**: Cognitive impairment (CIND), dementia, cardiovascular disease
- **Exposure**: Binary indicators for alcohol reduction (Alc_21, Alc_14)
- **Eligibility**: Baseline alcohol >= 21 drinks/week, age <= 80

## Code Conventions

- **Data manipulation**: Use `data.table` syntax (not dplyr)
- **Line width**: 100 characters (enforced by air-formatter)
- **Serialization**: Targets stored in qs format for efficiency
- **Threading**: Single-threaded data.table operations (set in `_targets.R`)
