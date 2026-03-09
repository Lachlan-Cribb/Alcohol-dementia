# Repository Guidelines

## Project Structure & Module Organization

- `R/` holds analysis functions, generally one function per file (e.g., `R/time_smoothed_tmle.r`).
- `_targets.R` defines the main pipeline and sources modular target files:
  - `simulation_targets.R` (simulation validation)
  - `ice_targets.R` (time-smoothed ICE analysis)
  - `tmle_targets.R` (time-smoothed TMLE analysis)
- `latex/` contains figure TeX sources.
- `slides/`, `meta/`, `workspaces/`, `logs/`, `_targets/` store outputs, metadata, and pipeline caches.
- Documentation lives in `simulation_dgp.md` and related notes.

## Build, Test, and Development Commands

```bash
# Enter the Nix dev environment
nix develop
```

```r
# Run the full targets pipeline
targets::tar_make()

# Visualize the pipeline graph
targets::tar_visnetwork()

# Check what is outdated
targets::tar_outdated()
```

Use `targets::tar_make(target_name)` to run a single target.

## Coding Style & Naming Conventions

- R style favors `data.table` (not dplyr) and line width of 100.
- Formatting uses the `air` formatter (`air.toml` sets line width).
- File naming uses lowercase with underscores (match existing `R/*.R` and `R/*.r`).
- Keep constants centralized in `R/constants.R`.

## Testing Guidelines

- No dedicated unit test suite is present; validation is primarily through the
  simulation pipeline in `simulation_targets.R`.
- For changes to estimation methods, run the relevant targets and confirm
  outputs remain stable or improve in expected directions.

## Commit & Pull Request Guidelines

- Commit style is not documented here, and I did not inspect git history
  (per repo instructions). Please align with existing `git log` conventions
  if available.
- PRs should include:
  - A brief summary of analytical changes and affected targets.
  - Notes on any data dependencies or environment changes (`.env`, Nix).
  - Output artifacts only when explicitly requested.

## Security & Configuration Tips

- Data paths are configured via `.env` (`DATA_DIR`, `CACHE_DIR`, `NCPUS`).
- Avoid committing any raw data or derived sensitive outputs.
