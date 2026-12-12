# code_github

Analysis code for *Community Severance and Green Space Accessibility in Los Angeles and New York City* (2019, census tracts).

Run all scripts from the repository root. `init_directory_structure.R` sets the folder paths (`code_github/`, `data/`, `output/`).

## Structure

- `functions/`, `packages/`: shared functions and package loading.
- `01_*.R` to `08l_*.R`: original analysis pipeline (data preparation, models, figures, tables).
- `revision1/`: first-revision analysis.
  - `R1_rerun_*`: pipeline steps rerun on the full observed CSI range; write to `data/generated/revision1/` and `output/revision1/`.
  - `R1_29a`–`R1_29e`: construction of the primary neighboring-home visits dataset (2010 block-group geography, destination block group excluded from origins).
  - `R1_01`–`R1_34`: sensitivity and diagnostic analyses (spline diagnostics, continuous ICE interaction, influence, zero distances, spatial dependence, land-use entropy, green-space presence and coverage, sample selection).
  - `R1_00_helpers.R`, `R1_29_nh_helpers.R`: shared helpers.
  - `run_all.sh`: runs the revision scripts in order (`sh code_github/revision1/run_all.sh`).

## Notes

- Data are not included. Advan Neighborhood Patterns Plus data are subject to data use restrictions and cannot be shared; PAD-US, ACS, NDVI and Smart Location Database inputs are publicly available. Input locations and environment variables are listed at the top of `run_all.sh` and of each script.
- `R1_27a`, `R1_28a` and `R1_29b` ran on a computing cluster against the raw Advan files; `<user>` in their paths stands for the cluster account.
- `R1_14` and `R1_15` compare against tables of the originally submitted manuscript in `manuscript/tables/`.
