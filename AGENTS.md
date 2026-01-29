# Agent Instructions for Alcohol Target Trial Analysis

This repository contains the analysis code for the Alcohol Target Trial project. It is an R-based project managed with Nix and the `targets` package.

## Development Environment

- **Nix**: This project uses Nix for reproducible dependency management.
  - Run `nix develop` to enter the development shell with R and all required packages.
  - `flake.nix` defines the environment.
  - `flake.lock` pins the versions.

## Build and Execution

The analysis pipeline is managed by the `targets` package.

- **Run Analysis**:
  ```r
  targets::tar_make()
  ```
  This command builds the pipeline. It skips targets that are already up to date.
  The project uses `crew` for parallel execution (configured in `_targets.R`).

- **Visualize Pipeline**:
  ```r
  targets::tar_visnetwork()
  ```

- **Load Target**:
  To inspect a specific target (e.g., for debugging):
  ```r
  targets::tar_load(target_name)
  print(target_name)
  ```
  Note: Data is stored in `qs` format.

- **Clean/Reset**:
  To destroy the data store and start fresh (use with caution):
  ```r
  targets::tar_destroy()
  ```

## Testing

There is currently no separate `tests/` directory. The primary way to test changes is by running the pipeline and verifying the output.

- **Single Function Testing**:
  When modifying a function in `R/`, create a temporary script (e.g., `scratch.R`) to source the function and run it with sample data.
  
- **Pipeline Integrity**:
  Ensure `tar_make()` completes without errors after changes.

## Code Style and Conventions

### R Style
- **Formatter**: Code is formatted using `air-formatter` (configuration in `air.toml`).
  - Line width: 100 characters.
  - Indentation: 2 spaces.
- **Naming**: Use `snake_case` for variable and function names (e.g., `sim_data`, `calculate_risk`).
- **Data Manipulation**:
  - **`data.table`** is preferred over `dplyr` for performance and syntax consistency.
  - Use `:=` for modification by reference.
  - Use `.SD` for subsetting data.
  - Use `copy()` when you need to modify a data.table without affecting the original object (important inside functions to avoid side effects on inputs).
  - Use `setorder`, `rbindlist`, and `melt` from `data.table`.
- **Documentation**:
  - While strict Roxygen2 is not enforced everywhere, significant functions should have comments explaining parameters and return values.
- **Imports**:
  - Dependencies are managed in `_targets.R` via `tar_option_set(packages = c(...))`.
  - Do not use `library()` calls inside functions. Use `package::function()` if a package is not globally loaded, or ensure it's in `_targets.R`.

### File Structure
- `R/`: Contains R scripts with function definitions. One function per file or grouped by functionality is common.
- `_targets.R`: Defines the pipeline workflow.
- `data/`: (If present) raw data (usually ignored by git).
- `logs/`: Output logs from `crew` workers.
- `scratch.R`: Temporary scratchpad (ignored by git).

## Common Patterns

### Data Table Usage
```r
# Modification by reference
dt[, new_col := col_a + col_b]

# Subsetting with .SD
dt[, lapply(.SD, mean), .SDcols = c("col1", "col2"), by = group_id]

# Shift/Lag
dt[, lag_val := shift(val, type = "lag"), by = id]
```

### Targets Usage
```r
# Defining a target in _targets.R
tar_target(
  name = processed_data,
  command = process_function(raw_data),
  pattern = map(raw_data) # for dynamic branching
)
```

## Git Workflow
- Commit messages should be clear and concise.
- Small, atomic commits are preferred.

## Troubleshooting
- **Pipeline Failures**: 
  - Check `logs/` for worker logs.
  - Use `tar_meta(fields = error, complete_only = TRUE)` to identify the failure.
- **Data Table Errors**:
  - If you see "Object locked" or weird reference behavior, ensure you are using `copy()` if you intend to modify a passed data.table inside a function.
- **Performance**: 
  - Be mindful of large datasets. Avoid making full copies of large tables if possible.
  - `data.table` modifies in place, which is memory efficient but requires care.

## Agent Guidelines
- **Modifying Pipeline**: If adding a new step, define a new `tar_target()` in `_targets.R` and ensure the function is defined in `R/`.
- **Debugging**: If a target fails, check `logs/` or use `tar_meta(fields = error, complete_only = TRUE)` to identify the failure.
- **Context**: Always check `_targets.R` to understand the data flow and dependencies.
