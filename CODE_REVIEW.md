# Code Review and Reproduction Guide  
# Community Severance & Green Space Accessibility

**Project:** `green_spaces_community_severance`  
Maps every manuscript figure, table, and in-text number to the script that produces it.

---

## Raw data sources

Every input under `data/raw/` falls into one of four categories:

**Self-generated — copied into `data/raw/` in this package**

| File | Description | Provenance |
|---|---|---|
| `data/raw/csi/csi_scores_la.rds` | LA CBG-level CSI factor scores | `community_severance_us` PCP + factor-analysis pipeline (§2.3). See `data/raw/csi/PROVENANCE.md`. |
| `data/raw/csi/csi_scores_nyc.rds` | NYC CBG-level CSI factor scores | `community_severance_nyc` PCP + factor-analysis pipeline (§2.3). See `data/raw/csi/PROVENANCE.md`. |
| `data/raw/acs/acs_dt.rds` | Pre-processed ACS estimates table (used by `03_prep_greenspace.R` for NYC water-body processing) | `community_severance_nys_climate_change_mh` pipeline. See `data/raw/acs/PROVENANCE.md`. |

**Publicly available — not copied (download from source if reproducing Steps 1–5 from raw data)**

| File | Description | Source |
|---|---|---|
| `data/raw/demography/500Cities_City_11082016/CityBoundaries.shp` | City boundary polygons (§2.1) | [CDC 500 Cities: City Boundaries](https://data.cdc.gov/500-Cities-Places/500-Cities-City-Boundaries/n44h-hy2j/about_data) |
| `data/raw/demography/SmartLocationDatabaseV3/SmartLocationDatabase.gdb` | EPA Smart Location Database (built-environment covariates) | [EPA Smart Location Mapping](https://www.epa.gov/smartgrowth/smart-location-mapping#SLD) |
| `data/raw/land_use/SCAG_ALU_2019/` | SCAG 2019 Annual Land Use (ALU v2019.1) parcels for the LA study area, REST download (`PROVENANCE.md`; 2019 land-use entropy, R1_10) | [SCAG Regional Data Platform](https://rdp.scag.ca.gov/mapping/rest/services/Housing/2019_Annual_Land_Use/MapServer/0) |
| `data/raw/land_use/NYC_PLUTO_19v2/` | NYC DCP PLUTO 19v2 tax lots (`PROVENANCE.md`; 2019 land-use entropy, R1_10) | [NYC DCP BYTES of the BIG APPLE archive](https://www.nyc.gov/site/planning/data-maps/open-data/bytes-archive.page) |
| `data/raw/geometry/FAF5Network.gdb` | Freight Analysis Framework road network (CSI input) | [ORNL Freight Analysis Framework (FAF5)](https://faf.ornl.gov/faf5/) |
| `data/raw/demography/Community_Plan_Areas_la/Community_Plan_Areas.shp` | LA Community Plan Area boundaries (neighborhood random-effect unit, §2.4) | [LA GeoHub: Community Plan Areas](https://geohub.lacity.org/datasets/85f6c625014a40ad9dfcfdaf9f751aae_0/explore) |
| `data/raw/demography/uhf42_dohmh_2009/UHF_42_DOHMH_2009.shp` | NYC UHF42 neighborhood boundaries (neighborhood random-effect unit, §2.4) | [NYC DOHMH: Maps and GIS Data Files for Download](https://www1.nyc.gov/site/doh/data/data-sets/maps-gis-data-files-for-download.page) |
| `data/raw/geometry/NYC_Planimetrics_2022.gdb` (layer `Hydrography`) | NYC water body geometry | [NYC Open Data: NYC Planimetric Database — Open Space (Parks)](https://data.cityofnewyork.us/City-Government/NYC-Planimetric-Database-Open-Space-Parks-/y6ja-fw4f/about_data) |
| `data/raw/geometry/buildings/{NewYork,California}_sum.tif` | Building footprint density rasters (§2.4) | Direct outputs of \citet{Heris2020ARasterized}, [Nature Sci Data paper](https://www.nature.com/articles/s41597-020-0542-3) — download the New York and California state rasters from the dataset linked in that paper |
| `data/raw/demography/us/census_tracts/CenPop2020_Mean_TR06.txt`, `CenPop2020_Mean_TR36.txt` | 2020 Census population-weighted tract mean centers (CA, NY) — used for Euclidean distance to green space (§2.2) | [Census Bureau: 2020 Population Centers, tract level](https://www2.census.gov/geo/docs/reference/cenpop2020/tract/) |

**Third-party research data — access via original publication, no direct file download link**

| File | Description | Notes |
|---|---|---|
| `data/raw/green_infrastructure/padus_ar.shp` | PAD-US AR (accessible/recreational green space polygons, §2.2) | Curated by \citet{Browning2022ThePAD}, [Nature Sci Data paper](https://www.nature.com/articles/s41597-022-01857-7); the AR-curated version has no separate direct-download link distinct from the paper's own data-availability statement — obtained directly from the original authors. Contact the corresponding author for access if reproducing Steps 3/6 from raw data. |
| `data/raw/green_infrastructure/NDVI_US_MajorCities_Tracts_2000_2010_2019.csv` | Pre-computed tract-level NDVI, 2000/2010/2019 | From \citet{Brochu2022Benefits}, [Frontiers in Public Health paper](https://www.frontiersin.org/journals/public-health/articles/10.3389/fpubh.2022.841936/full); no separate direct-download link for the tract-level file — obtained directly from the original authors. |

**Restricted / licensed — cannot be redistributed**

| File | Description | Notes |
|---|---|---|
| `data/raw/neigh_home/2019_full_year_neighbor_home_nyc_la_cbg_combined.csv` (and its two source CBG-level CSVs) | Advan Research neighboring-home visit counts (§2.2) | Accessed via the Dewey Data platform; data use restrictions prohibit public redistribution. See "Data: the Advan Research input files" below. |

---

## What this study does

**Three outcomes**, green space accessibility:

| Outcome | What it measures | Source |
|---------|-----------------|--------|
| Neighboring-home visits count | Device visits from nearby home CBGs to a destination tract (restricted to green-space CBGs intersecting PAD-US AR) — behavioral, realized access | Advan Research / Dewey Data (mobile location data) |
| NDVI | Normalized Difference Vegetation Index — vegetation present in a tract | Landsat satellite imagery |
| Distance to nearest green space | Euclidean distance, tract population-weighted centroid to nearest public green space edge (PAD-US AR) | PAD-US AR shapefile |

**Models:** GAMs with a flexible spline on CSI, fit separately per city. Main analysis: fully adjusted, all three outcomes. Plus two sensitivity analyses and one secondary analysis, all three outcomes:

| Analysis | Description | Figures |
|----------|-------------|---------|
| **Main** (adjusted, outlier-excluded) | Full covariate adjustment; tracts with \|z_CSI\| > 2 (city-specific) excluded | Figs 2, 3 |
| **Sensitivity 1** (crude) | Only population density + neighborhood RE; same outlier exclusion | Figs S3a, S3b |
| **Sensitivity 2** (full sample) | Adjusted; all tracts including extreme-CSI | Figs S4a, S4b |
| **Secondary** (ICE stratification) | Outlier-excluded within each stratum; separate models for ICE Q1 and Q5 | Fig 4 |

---

## Manuscript section → code

Jump from a manuscript paragraph to the script(s) that produced it. Section, figure, and table numbers here and in Steps 1-8 refer to the submitted manuscript; the revised manuscript's figures and tables are mapped under "Revised manuscript figures and tables" in First revision code.

| Manuscript section | What it covers | Script(s) |
|---|---|---|
| §2.1 Study area | City boundaries, census tracts as unit of analysis | `01_prep_ses.R` (Step 1), `07d_generate_figure1_maps.R` (Step 7d, city boundary clipping) |
| §2.2 Green spaces and accessibility metrics | NH visits definition; NDVI; distance to nearest green space | `03_prep_greenspace.R` (Step 3, NDVI + distance); `05b_prep_cbg_nh_combined.R` (Step 5b) + `06_prep_neighbor_visits_annual_average.R` (Step 6, NH metric) |
| §2.3 Community Severance Index | CSI aggregation to tract | `02_prep_csi.R` (Step 2) |
| §2.4 Covariates | %Black, %Hispanic, %poverty, pop. density, building density, ICE, neighborhood random-effect units | `01_prep_ses.R` (Step 1, ACS covariates + ICE); `04_prep_building_density.R` (Step 4); `05_models_linear.R` (Step 5, neighborhood spatial join) |
| §2.5 Statistical analysis | GAMM specifications, offset, outlier exclusion, quartile-segment contrasts | `05_models_linear.R` (Step 5, NDVI/proximity); `07_models_neighbor_visits_annual_average.R` (Step 7, NH); `07c_generate_linear_ice_outl_figures.R` (Step 7c, outlier-excluded primary models); `08c_extract_numeric_results.R` (Step 8c, quartile contrasts); `08d_extract_outlier_exclusion_counts.R` (Step 8d, exclusion counts cited in-text) |
| §2.6 Sensitivity analyses | Crude (reduced-covariate) models; full-sample (outlier-included) models | `05_models_linear.R` / `07_models_neighbor_visits_annual_average.R` (crude and full-sample fits); `07e_regenerate_manuscript_figures.R` (Step 7e, Figs S3/S4) |
| §2.7 Secondary analyses (ICE stratification) | Q1/Q5 economic-polarization stratified models and contrasts | `07b_generate_nh_ice_q1_q5_figure.R` (Step 7b, NH); `07c_generate_linear_ice_outl_figures.R` (Step 7c, NDVI/proximity); `08h_extract_ice_nh_quartile_contrasts.R`, `08h_extract_ice_ndvi_quartile_contrasts.R`, `08h_extract_ice_distance_quartile_contrasts.R`, `08j_extract_ice_effect_modification_difference_contrasts.R` (see ICE-stratified sections below) |
| §3.1 Descriptive statistics | Table 1; Figure 1 maps; missingness counts | `08a_table1_outcome_descriptives_neighbor_visits.R` (Step 8a); `07d_generate_figure1_maps.R` (Step 7d, Figs 1 and S1); `08k_extract_manuscript_misc_counts.R` (missingness/sample-size counts) |
| §3.2 Main analysis (neighboring-home visits) | Fig 2; primary NH quartile contrasts and exclusion counts | `07c_generate_linear_ice_outl_figures.R` (Step 7c, Fig 2); `08c_extract_numeric_results.R` (Step 8c); `08d_extract_outlier_exclusion_counts.R` (Step 8d) |
| §3.3 Complementary analyses (NDVI and proximity) | Fig 3; NDVI/proximity quartile contrasts | `07c_generate_linear_ice_outl_figures.R` (Step 7c, Fig 3); `08c_extract_numeric_results.R` (Step 8c) |
| §3.4 Sensitivity analyses | Figs S3, S4; outlier-tract geography table | `07e_regenerate_manuscript_figures.R` (Step 7e); `08f_generate_supp_table_outlier_geography.R` (Step 8f) |
| §3.5 Secondary analysis | Fig 4; ICE Q1/Q5 within-stratum and Q5-vs-Q1 contrasts | `07e_regenerate_manuscript_figures.R` (Step 7e, Fig 4); ICE-stratified extraction scripts (see "ICE-stratified" sections below) |

---

## Prerequisites

### Software

- **R** (≥ 4.2 recommended) with the packages listed in §7 below.

### Data: raw-input dependencies

Some scripts need raw inputs (see "Raw data sources" above); others only need files already in `data/generated/`. Steps 6 onward can run from `data/generated/` alone.

| Needs raw inputs | Scripts |
|-----------|---------|
| ✅ Yes | `01_prep_ses.R`, `02_prep_csi.R`, `03_prep_greenspace.R`, `04_prep_building_density.R`, `05_models_linear.R`, `06_prep_neighbor_visits_annual_average.R` (PAD-US AR shapefile) |
| ❌ No | `05b_prep_cbg_nh_combined.R`, `07_models_neighbor_visits_annual_average.R`, `07b_generate_nh_ice_q1_q5_figure.R`, `07c_generate_linear_ice_outl_figures.R`, `07e_regenerate_manuscript_figures.R`, `07d_generate_figure1_maps.R`, `08g_generate_nh_distribution_figure.R`, `08a_table1_outcome_descriptives_neighbor_visits.R`, `08b2_generate_supp_table_nh_missingness.R`, `08c_extract_numeric_results.R`, `08l_inspect_table2_missingness.R` |
| ✅ Yes | `08b1_diagnose_nh_exclusion_reason.R` (PAD-US AR shapefile) — output feeds Step 8b2 (Table S1), part of the manuscript pipeline |

> `07c_generate_linear_ice_outl_figures.R` reads `data_models.rds` (produced by `05_models_linear.R`). Already exists in `data/generated/` — no raw inputs needed to run this script itself.

> `02_prep_csi.R` and `03_prep_greenspace.R` still read city boundaries, the Smart Location Database, the FAF5 network, NYC water body geometry, and PAD-US AR from raw data — see "Raw data sources" above. Their CSI-factor-score and ACS-table inputs are self-generated files already bundled in `data/raw/csi/` and `data/raw/acs/`.

### Data: the Advan Research input files

Two archival CBG-level files. Step 5b merges them into one canonical file:

```
data/raw/neigh_home/2019_full_year_neighbor_home_nyc_la_cbg_combined.csv
```

One row per CBG (primary + supplementary sources, all 12-month complete CBGs). Input to Step 6. Restricted — cannot be publicly shared; must be present locally to run Steps 5b–7.

Or use the pre-processed modeling dataset, already at:
```
data/generated/data_models_neighbor_visits_annual_average_2019_full_year.rds
```
If it exists, skip directly to Step 7.

---

## How the code is organized

```
code_github/
  01_prep_ses.R                                      # Step 1 — SES & ICE indices
  02_prep_csi.R                                      # Step 2 — CSI aggregated to tract
  03_prep_greenspace.R                               # Step 3 — NDVI and proximity
  04_prep_building_density.R                         # Step 4 — building density
  05_models_linear.R                                 # Step 5 — NDVI and proximity GAMs
  05b_prep_cbg_nh_combined.R                          # Step 5b — merge primary + supplementary CBG NH files
  06_prep_neighbor_visits_annual_average.R           # Step 6 — NH metric preparation (reads Step 5b output)
  06_07_run_neighbor_visits_workflow.R                  # Step 6 (orchestrator)
  07_models_neighbor_visits_annual_average.R         # Step 7 — NH GAMs
  07b_generate_nh_ice_q1_q5_figure.R                 # Step 7b — NH ICE Q1/Q5 model fitting (saves .rds for Fig 4)
  07c_generate_linear_ice_outl_figures.R              # Step 7c — primary figures (Figs 2, 3) and NDVI/proximity ICE .rds (used in Fig 4)
  07e_regenerate_manuscript_figures.R                 # Step 7e — quick regeneration of all 9 smooth figures from saved .rds; no model re-fitting
  07d_generate_figure1_maps.R                         # Step 7d — Figure 1 (2-row × 4-col: LA/NYC rows, NH/NDVI/proximity/CSI columns) and supplementary maps (Fig S1)
  08a_table1_outcome_descriptives_neighbor_visits.R   # Step 8a — Table 1 (outcomes, exposure & covariates)
  08b2_generate_supp_table_nh_missingness.R             # Step 8b2 — Supplementary Table S1 (missing vs. analytic sample)
  08c_extract_numeric_results.R                       # Step 8c — writes numeric_results_quartile_contrasts.csv, the source of Table S2 and Results-text numbers
  08c2_generate_supp_table_s2_per_iqr.R                 # Step 8c2 — Supplementary Table S2, generated from numeric_results_quartile_contrasts.csv
  08g_generate_nh_distribution_figure.R               # Step 8g — NH visits distribution figure (Fig S2a)
  08b1_diagnose_nh_exclusion_reason.R                   # Step 8b1 — classifies each excluded tract's reason (structural: no green-space CBG; data gap: incomplete months; no CBG data at all); output feeds Step 8b2
  08l_inspect_table2_missingness.R                     # Step 8l — reproduces the Table 2 missingness footnote check; output is checked by Step 9's audit
  functions/functions.R                           # Shared GAM helper functions

data/
  raw/neigh_home/          # Advan Research input files (restricted)
  generated/               # All intermediate .rds files (already computed)

output/                    # Figures (.png) and tables (.tex, .csv)

manuscript/
  sn-article.tex           # Main manuscript
  sn-bibliography.bib      # Reference list
  sn-jnl.cls               # Springer Nature LaTeX class (already here)
```

---

## Step-by-step reproduction

### Before you start: verify generated files exist

To reproduce Steps 6–9 only (no raw inputs needed), first confirm these files are present:

```bash
ls data/generated/data_models.rds
ls data/generated/data_models_neighbor_visits_annual_average_2019_full_year.rds
ls data/generated/ndvi_model_objects_city_adjusted_linear.rds
ls data/generated/ndvi_model_objects_city_crude_linear.rds
ls data/generated/greenspace_model_objects_city_adjusted_linear.rds
ls data/generated/greenspace_model_objects_city_crude_linear.rds
ls data/generated/neighbor_visit_primary_fit_city_la_2019_full_year.rds
ls data/generated/neighbor_visit_primary_fit_city_nyc_2019_full_year.rds
ls data/generated/city_boundary_nyc.rds
ls data/generated/city_boundary_la.rds
```

All should exist. If so, go directly to Step 8c to regenerate the numeric results, or Step 7 to re-fit the NH models.

> `city_boundary_nyc.rds` and `city_boundary_la.rds`: extracted once from the 500 Cities shapefile, saved to `data/generated/`. Used by Step 7d to clip tract geometries to city land area. If missing, run the extraction block in `01_prep_ses.R` (lines 38–46), or adapt `07d_generate_figure1_maps.R` to skip clipping.

---

### Step 1 — Prepare SES and ICE indices

**Script:** `code_github/01_prep_ses.R`  
**Requires:** Census API key set via `tidycensus::census_api_key()`.  
**What it does:** Downloads 2015–2019 ACS 5-year estimates, tract level, NYC and LA. Computes ICE (income), % Black, % Hispanic, % poverty, population density per tract.

**Outputs written to `data/generated/`:**
- `ses_ice_nyc.rds`, `ses_ice_la.rds` — SES variables with sf geometry
- `krieger_ice_nyc.rds`, `krieger_ice_la.rds` — ICE indices
- `acs_ses.rds` — ACS summary object

**Run:**
```r
source("code_github/01_prep_ses.R")
```

---

### Step 2 — Aggregate CSI to census tract

**Script:** `code_github/02_prep_csi.R`  
**Requires:** 500 Cities city boundaries, Smart Location Database, FAF5 network; `krieger_ice_nyc.rds` and `krieger_ice_la.rds` from Step 1; pre-computed CBG-level CSI scores (`data/raw/csi/csi_scores_nyc.rds`, `data/raw/csi/csi_scores_la.rds` — PCP + factor-analysis pipeline; see `data/raw/csi/PROVENANCE.md`).  
**What it does:** Aggregates CBG-level CSI factor scores to census tracts via population-weighted spatial interpolation (`tidycensus::interpolate_pw()`). CSI measures how much road infrastructure and traffic sever local community connectivity.

**Key note:** Outlier z-scores here are **city-specific** (separate mean/SD for NYC and LA). Step 5 (`05_models_linear.R`) uses the same convention.

**Outputs written to `data/generated/`:**
- `community_severance_nyc_census_tract.rds`
- `community_severance_la_census_tract.rds`

**Run:**
```r
source("code_github/02_prep_csi.R")
```

---

### Step 3 — Prepare green space measures

**Script:** `code_github/03_prep_greenspace.R`  
**Requires:** NDVI CSV (`NDVI_US_MajorCities_Tracts_2000_2010_2019.csv`); PAD-US AR shapefile; population-weighted centroid text files (Census Bureau).  
**What it does:** Joins tract-level NDVI (Landsat 2019) to tract geometries; computes Euclidean distance from each tract's population-weighted centroid to the nearest PAD-US AR green space edge (≥ 400 m², 10 km buffer).

**Outputs written to `data/generated/`:**
- `ndvi_nyc_census_tract.rds`, `ndvi_la_census_tract.rds`
- `cs_access_euclidean_nyc.rds`, `cs_access_euclidean_la.rds`

**Run:**
```r
source("code_github/03_prep_greenspace.R")
```

---

### Step 4 — Prepare building density

**Script:** `code_github/04_prep_building_density.R`  
**Requires:** Building footprint data.  
**What it does:** Computes building footprint area per census tract. Covariate in adjusted models.

**Outputs written to `data/generated/`:**
- `building_dens_nyc.rds`, `building_dens_la.rds`

**Run:**
```r
source("code_github/04_prep_building_density.R")
```

---

### Step 5 — Fit NDVI and proximity GAMs

**Script:** `code_github/05_models_linear.R`  
**Requires:** Neighborhood boundary shapefiles; outputs from Steps 1–4.  
**What it does:** Joins tracts to neighborhood boundaries, flags outlier tracts (`|z_CSI| > 2`, city-specific), saves `data_models.rds`, fits NDVI (Gaussian) and proximity (Gamma) GAMs across crude/adjusted/outlier-excluded/ICE-stratified specifications.

**Model specifications:**

| Model | Family | Link | Covariates | Purpose |
|-------|--------|------|-----------|---------|
| Adjusted, outlier-excluded | Gaussian or Gamma | identity or log | `s(CSI)` + `pop_density` + `s(nbhd, bs='re')` + `%Black` + `%Hispanic` + `%poverty` + `building_density`; excludes \|z_CSI\| > 2 | **Main result** (Fig 3 combined: top NDVI, bottom proximity) |
| Crude, outlier-excluded | Gaussian or Gamma | identity or log | `s(CSI)` + `pop_density` + `s(nbhd, bs='re')`; same outlier exclusion | **Sensitivity 1** (Fig S3b combined: top NDVI, bottom proximity) |
| Adjusted, full sample | Gaussian or Gamma | same | Same as adjusted; includes all tracts | **Sensitivity 2** (Fig S4b combined: top NDVI, bottom proximity) |
| ICE Q1/Q5, outlier-excluded | Adjusted | same | Same as adjusted; outlier exclusion applied within each stratum; run separately on Q1 and Q5 | **Secondary** (Fig 4, middle and bottom rows) |

**Outputs written to `data/generated/`:**
- `data_models.rds` — base modeling dataset (N=3,295 tracts; NYC=2,163, LA=1,132; `output/revision1/R1_01_dataset_sizes.csv`)
- `ndvi_model_objects_city_adjusted_linear.rds` — list of city-specific adjusted NDVI GAMs
- `ndvi_model_objects_city_crude_linear.rds` — list of city-specific crude NDVI GAMs
- `greenspace_model_objects_city_adjusted_linear.rds` — list of city-specific adjusted proximity GAMs
- `greenspace_model_objects_city_crude_linear.rds` — list of city-specific crude proximity GAMs

**Figures written to `output/` (via `07e_regenerate_manuscript_figures.R`):**

| File | Manuscript reference |
|------|---------------------|
| `models_result_ndvi_proximity_full_sample.png` | Fig S4b (combined: top NDVI, bottom proximity) |
| `models_result_ndvi_proximity_crude.png` | Fig S3b (combined: top NDVI, bottom proximity) |

> **Note:** Model objects from this step are loaded by `07e_regenerate_manuscript_figures.R` (Step 7e) to regenerate manuscript figures with correct styling. Primary outlier-excluded figure (Fig 3) comes from `07c_generate_linear_ice_outl_figures.R` (Step 7c); its NDVI and proximity ICE Q1/Q5 .rds files are also used by Step 7e to compose Fig 4.

**Run:**
```r
source("code_github/05_models_linear.R")
```

---

### Step 5b — Merge primary and supplementary CBG NH files

**Script:** `code_github/05b_prep_cbg_nh_combined.R`  
**Requires:** Two archival CBG-level CSV files from the `dewey_dta_walking` project, copied into `data/raw/neigh_home/` (see PROVENANCE.md there).  
**What it does:** Merges the primary and supplementary Advan CBG-level NH files (zero CBG overlap) into one canonical file, `data/raw/neigh_home/2019_full_year_neighbor_home_nyc_la_cbg_combined.csv`, which Step 6 always reads from.

**Run:**
```r
source("code_github/05b_prep_cbg_nh_combined.R")
```

---

### Step 6 — Prepare the neighboring-home visits metric

**Script:** `code_github/06_prep_neighbor_visits_annual_average.R`  
**Requires:** `data/raw/neigh_home/2019_full_year_neighbor_home_nyc_la_cbg_combined.csv` from Step 5b; `data_models.rds` from Step 5; PAD-US AR shapefile; `krieger_ice_{nyc,la}.rds` (already in `data/generated/`).  
**What it does:** Aggregates device visits from homes within 0.5 miles to tract level, restricted to CBGs with full-year coverage that intersect any PAD-US AR polygon (no minimum polygon size).

**Outputs written to `data/generated/`:**
- `data_models_neighbor_visits_annual_average_2019_full_year.rds` — full modeling dataset joined with NH metrics and `has_greenspace_tract` flag
- `neighbor_visit_annual_average_2019_full_year_tract.rds` / `.csv` — tract-level NH metrics (green-space CBGs only)

**Run:**
```r
source("code_github/06_prep_neighbor_visits_annual_average.R")
```

---

### Step 7 — Fit the neighboring-home GAMs

**Script:** `code_github/07_models_neighbor_visits_annual_average.R`  
**Requires:** `data_models_neighbor_visits_annual_average_2019_full_year.rds` from Step 6.  
**What it does:** Fits negative binomial GAMs for the NH outcome by city, across primary/crude/fallback-offset/ICE-stratified variants.

| Model | Outcome | Family | Offset | Purpose |
|-------|---------|--------|--------|---------|
| Primary adjusted | `neighbor_visit_count_annual_avg` | Negative Binomial | `log(home_device_counts_total_parsed_annual_avg)` | **Main result** (Figs 2) |
| Primary crude | same | Negative Binomial | same | **Sensitivity 1** (crude; Fig S3a) |
| Outlier-excluded | same | Negative Binomial | same | **Main result** (Fig 2) — **fit in Step 7c**, not here |
| Fallback | same | Negative Binomial | `log(device_counts_row_total_annual_avg)` | Alternative offset robustness check |
| Share | `neighbor_visit_share_annual_avg` | Beta regression | — | Additional robustness check — not in manuscript (`other_analysis/`) |
| ICE Q1 by city | `neighbor_visit_count_annual_avg` | Negative Binomial | same as primary | **Secondary** — most disadvantaged tracts (Fig 4, top row) |
| ICE Q5 by city | same | same | same | **Secondary** — most advantaged tracts (Fig 4, top row) |

Offset `log(home_device_counts_total_parsed_annual_avg)` = log of mean monthly total parsed home-origin device count. Model then estimates the rate of neighboring-home visits relative to total nearby device activity.

ICE Q1/Q5 models can't use `fit_by()` (doesn't forward `offset_var`). Fit via `split(data, city)` + `lapply` instead, running city-specific models per income stratum.

**Outputs written to `output/` (via `07e_regenerate_manuscript_figures.R`):**

| File | Manuscript reference |
|------|---------------------|
| `models_result_neighbor_visit_annual_avg_primary_crude_2019_full_year.png` | Fig S3a (crude sensitivity) |
| `models_result_neighbor_visit_annual_avg_primary_adjusted_2019_full_year.png` | Fig S4a (full-sample sensitivity) |
| `models_result_neighbor_visit_annual_avg_share_adjusted_2019_full_year.png` | Not in manuscript |

> **Note:** PRIMARY NH figure (Fig 2) uses the **outlier-excluded** model from Step 7c, not the full-sample model here. Fig S4a = full-sample (Sensitivity 2) NH figure; Fig S3a = crude (Sensitivity 1) NH figure.
>
> **GAM spline edf:** Primary outlier-excluded models (Fig 2): edf ≈ 1.0 (LA: 1.024; NYC: 1.016) — effectively linear CSI–NH after adjustment. Crude outlier-excluded (Fig S3a): higher edf (LA: 1.23; NYC: 1.26). Full-sample adjusted (Fig S4a): elevated edf (LA: 2.40; NYC: 3.70), consistent with influential high-leverage tracts pulling the spline.

**Outputs written to `data/generated/`:**
- `neighbor_visit_annual_average_model_objects_2019_full_year.rds` — all model objects
- `neighbor_visit_primary_fit_city_nyc_2019_full_year.rds` — adjusted NYC model
- `neighbor_visit_primary_fit_city_la_2019_full_year.rds` — adjusted LA model
- `neighbor_visit_primary_crude_fit_city_nyc_2019_full_year.rds` — crude NYC model
- `neighbor_visit_primary_crude_fit_city_la_2019_full_year.rds` — crude LA model
- `neighbor_visit_ice_q1_q5_fit_2019_full_year.rds` — ICE Q1/Q5 model objects

**Run:**
```r
source("code_github/07_models_neighbor_visits_annual_average.R")
```

---

### Step 7b — Generate NH ICE Q1/Q5 figure

**Script:** `code_github/07b_generate_nh_ice_q1_q5_figure.R`  
**Requires:** `data_models_neighbor_visits_annual_average_2019_full_year.rds` from Step 6.  
**What it does:** Fits city-specific negative binomial GAMs for the NH outcome, ICE Q1 vs. Q5, and generates the combined figure.

**Outputs:**
- `data/generated/neighbor_visit_ice_q1_q5_fit_2019_full_year.rds` — model objects
- `output/models_result_neighbor_visit_q1_q5_ICE_inc_2019_full_year.png` — NH ICE model object source (combined into Fig 4 by Step 7e)

**Run:**
```r
source("code_github/07b_generate_nh_ice_q1_q5_figure.R")
```

---

### Step 7c — Generate primary figures and ICE Q1/Q5 (outlier-excluded)

**Script:** `code_github/07c_generate_linear_ice_outl_figures.R`  
**Requires:** `data_models.rds` from Step 5.  
**What it does:** Re-fits NDVI, proximity, and NH models with city-specific outlier exclusion (`|z_CSI| > 2`), overall and by ICE Q1/Q5, producing the model objects behind Figs 2–4.

**Outputs:**
- `data/generated/ndvi_ice_q1_q5_fit.rds`, `data/generated/greenspace_ice_q1_q5_fit.rds`
- `data/generated/ndvi_outl_city_adjusted_linear.rds`, `data/generated/greenspace_outl_city_adjusted_linear.rds`
- `data/generated/neighbor_visit_outl_city_adjusted_2019_full_year.rds`
- `data/generated/ndvi_ice_q1_q5_fit.rds`, `data/generated/greenspace_ice_q1_q5_fit.rds` — ICE Q1/Q5 model objects (used by Step 7e for Fig 4)
- `output/models_result_ndvi_proximity_primary.png` — **Fig 3** (primary, combined: top NDVI, bottom proximity; generated by Step 7e from these .rds files)
- `output/models_result_neighbor_visit_annual_avg_no_outliers_2019_full_year.png` — **Fig 2** (primary)

> **Filename note:** `models_result_q1_q5_ICE_inc_green_dist_linear.png` has `_linear` in its name from development history; the proximity model uses Gamma regression (log link).

---

### Step 7e — Regenerate all manuscript smooth figures (quick, no model re-fitting)

**Script:** `code_github/07e_regenerate_manuscript_figures.R`  
**Requires:** All `data/generated/*.rds` model objects from Steps 5, 7, 7c.  
**What it does:** Loads saved model objects and regenerates all manuscript smooth figures (Figs 2–4, S4, S5) without re-fitting; copies output to `manuscript/figs/`.

**Figures regenerated:**

| Figure | File | Rows | Plotting function |
|--------|------|------|-------------------|
| Fig 2 — NH primary (outlier-excl) | `models_result_neighbor_visit_annual_avg_no_outliers_2019_full_year.png` | 1 (log) | `plot_city_comparison` |
| Fig 3 — NDVI + proximity primary (outlier-excl) | `models_result_ndvi_proximity_primary.png` | 2 (linear / log) | `plot_city_comparison` |
| Fig 4 — ICE Q1/Q5 all outcomes | `models_result_ice_q1_q5_combined.png` | 3 (log / linear / log) | `plot_ice_overlay` (centered scale, same as Figs 2/3) |
| Fig S3a — NH crude | `models_result_neighbor_visit_annual_avg_primary_crude_2019_full_year.png` | 1 (log) | `plot_city_comparison` |
| Fig S3b — NDVI + proximity crude | `models_result_ndvi_proximity_crude.png` | 2 (linear / log) | `plot_city_comparison` |
| Fig S4a — NH full sample | `models_result_neighbor_visit_annual_avg_primary_adjusted_2019_full_year.png` | 1 (log) | `plot_city_comparison` |
| Fig S4b — NDVI + proximity full sample | `models_result_ndvi_proximity_full_sample.png` | 2 (linear / log) | `plot_city_comparison` |

**Run:**
```r
source("code_github/07e_regenerate_manuscript_figures.R")
```

---

### Step 7d — Generate Figure 1 and supplementary descriptive maps

**Script:** `code_github/07d_generate_figure1_maps.R`  
**Requires:** `krieger_ice_nyc.rds`, `krieger_ice_la.rds`, `city_boundary_nyc.rds`, `city_boundary_la.rds`, `community_severance_nyc/la_census_tract.rds`, `data_models_neighbor_visits_annual_average_2019_full_year.rds`, `data_models.rds` (all already in `data/generated/`). City boundary files saved from the 500 Cities shapefile on first run; regenerate only if study area changes.  
**What it does:** Clips tract geometry to city boundaries and produces Figure 1 (NH, NDVI, distance, CSI decile maps by city) and Supplementary Fig S1 (ICE continuous + Q1/Q5 maps).

**GEOID notes:**
- `krieger_ice_la$GEOID`: 11-digit (leading `0` present, e.g., `"06037199800"`)
- `community_severance_la_census_tract.rds` GEOID: 11-digit — joins directly to krieger geometry
- `data_models.rds` LA GEOID: 10-digit (leading `0` stripped) — padded in script via `ifelse(nchar(GEOID)==10, paste0("0", GEOID), GEOID)` before join
- `data_models_neighbor_visits_annual_average_2019_full_year.rds` GEOID: 11-digit for both cities — joins directly

**Outputs written to `output/` and copied to `manuscript/figs/`:**
- `figure1_nh_csi_maps.png` — **Fig 1**
- `supp_map_ice_inc.png` — **Fig S1, panel (a)** (continuous ICE)
- `supp_map_ice_q1_q5.png` — **Fig S1, panel (b)** (ICE Q1/Q5 categorical)

`supp_map_ndvi.png` and `supp_map_proximity.png` are not generated (redundant with Figure 1; see above).

**Run:**
```r
source("code_github/07d_generate_figure1_maps.R")
```

---

### Step 8a — Generate descriptive table (Table 1)

**Script:** `code_github/08a_table1_outcome_descriptives_neighbor_visits.R`  
**Requires:** `data_models_neighbor_visits_annual_average_2019_full_year.rds`  
**What it does:** Generates Table 1 — descriptive statistics (median [P25, P75]) by city for outcomes, CSI, and covariates.

**Outputs written to `output/`:**
- `table1_descriptives_2019_full_year.tex`

**Run:**
```r
source("code_github/08a_table1_outcome_descriptives_neighbor_visits.R")
```

---

### Step 8b2 — Generate Supplementary Table S1 (missing vs. analytic sample)

**Script:** `code_github/08b2_generate_supp_table_nh_missingness.R`  
**Requires:** `data_models_neighbor_visits_annual_average_2019_full_year.rds`  
**What it does:** Generates Supplementary Table S1 — comparison of tracts excluded from the NH analytic sample vs. tracts retained.

**Outputs written to `output/` and `manuscript/tables/`:**
- `supp_table_nh_missingness.tex`

**Run:**
```r
source("code_github/08b2_generate_supp_table_nh_missingness.R")
```

---

### Step 8c — Extract effect estimates (Q25-to-Q75 quartile contrasts are the numbers in the manuscript)

**Script:** `code_github/08c_extract_numeric_results.R`  
**Requires:** Model objects from Steps 5 and 7; `data_models.rds`.  
**What it does:** Computes the Q25-to-Q75 quartile contrast — the effect estimate cited throughout the manuscript.

**Output: `output/numeric_results_quartile_contrasts.csv`** — also the source of Table S2, generated from this CSV by `code_github/08c2_generate_supp_table_s2_per_iqr.R`.

**Run:**
```r
source("code_github/08c_extract_numeric_results.R")
```

---

### Step 8d — Extract outlier exclusion counts (the "excluded tracts" numbers in the manuscript)

**Script:** `code_github/08d_extract_outlier_exclusion_counts.R`  
**Requires:** `data_models.rds`; `data_models_neighbor_visits_annual_average_2019_full_year.rds`.  
**What it does:** Counts tracts excluded per city and outcome by the `|z_CSI| > 2` outlier rule used in the primary analytic samples.

**Output: `output/numeric_results_outlier_exclusion_counts.csv`**

| Outcome | LA excluded | NYC excluded |
|---|---|---|
| Neighboring-home visits | 33 | 84 |
| NDVI | 62 | 87 |
| Distance to green space | 62 | 98 |

(Consistency check: for neighboring-home visits, `Outlier + Within + NA` reproduces the primary NH analytic sample sizes already in the manuscript (line 154) — LA 33 + 514 + 17 = 564; NYC 84 + 1,339 + 31 = 1,454 — confirms this script's counts come from the same sample the manuscript describes.)

**Run:**
```r
source("code_github/08d_extract_outlier_exclusion_counts.R")
```

---

### Step 8e — Extract tract area by city (context for the LA-vs-NYC distance comparison)

**Script:** `code_github/08e_extract_tract_area_by_city.R`  
**Requires:** `data/generated/krieger_ice_la.rds`; `data/generated/krieger_ice_nyc.rds`.  
**What it does:** Computes median (IQR) census tract land area by city.

**Output: `output/numeric_results_tract_area_by_city.csv`**

| City | n tracts | Median area (km²) | IQR |
|---|---|---|---|
| LA | 1,148 | 0.80 | 0.48–1.34 |
| NYC | 2,164 | 0.19 | 0.16–0.33 |

(n tracts: all tracts in `krieger_ice_{la,nyc}.rds`.)

**Run:**
```r
source("code_github/08e_extract_tract_area_by_city.R")
```

---

### Step 8f — Generate Supplementary Table (outlier-tract geography and built environment)

**Script:** `code_github/08f_generate_supp_table_outlier_geography.R`  
**Requires:** `data/generated/data_models.rds`; `data/generated/krieger_ice_la.rds`; `data/generated/krieger_ice_nyc.rds`.  
**What it does:** Compares tract area, density, and CSI between outlier-excluded (`|z_CSI| > 2`) and retained tracts, by city.

**Output: `output/supp_table_outlier_geography.tex`** (copied to `manuscript/tables/supp_table_outlier_geography.tex`)

| City | Group | n | Tract area (km²) | Pop. density (k/km²) | Building density | CSI |
|---|---|---|---|---|---|---|
| LA | Outlier (\|z\|>2) | 62 | 0.72 [0.49, 1.07] | 4.77 [3.13, 6.70] | 0.21 [0.17, 0.25] | 2.24 [1.98, 2.76] |
| LA | Within ±2 SD | 1,046 | 0.79 [0.47, 1.33] | 5.10 [3.03, 8.44] | 0.24 [0.18, 0.29] | -0.30 [-0.47, 0.05] |
| NYC | High-CSI outlier (z>2) | 57 | 0.25 [0.18, 0.65] | 11.85 [4.68, 24.49] | 0.15 [0.06, 0.29] | 2.08 [1.95, 2.35] |
| NYC | Low-CSI outlier (z<-2) | 41 | 0.69 [0.22, 1.09] | 5.65 [3.44, 9.70] | 0.16 [0.10, 0.23] | -2.18 [-2.47, -2.07] |
| NYC | Within ±2 SD | 2,025 | 0.18 [0.16, 0.29] | 16.69 [9.99, 25.98] | 0.31 [0.22, 0.38] | -0.11 [-0.72, 0.50] |

(Consistency check: outlier + within counts reproduce the same per-city totals as Step 8d/8e — LA 62 + 1,046 = 1,108 outlier-flagged tracts with non-missing CSI; NYC 57 + 41 + 2,025 = 2,123.)

**Run:**
```r
source("code_github/08f_generate_supp_table_outlier_geography.R")
```

---

## What you should have after running all steps

### Generated data files (all in `data/generated/`)

| File | Created by |
|------|-----------|
| `data_models.rds` | Step 5 |
| `data_models_neighbor_visits_annual_average_2019_full_year.rds` | Step 6 |
| `ndvi_model_objects_city_adjusted_linear.rds` | Step 5 |
| `ndvi_model_objects_city_crude_linear.rds` | Step 5 |
| `greenspace_model_objects_city_adjusted_linear.rds` | Step 5 |
| `greenspace_model_objects_city_crude_linear.rds` | Step 5 |
| `neighbor_visit_primary_fit_city_nyc_2019_full_year.rds` | Step 7 |
| `neighbor_visit_primary_fit_city_la_2019_full_year.rds` | Step 7 |
| `neighbor_visit_primary_crude_fit_city_nyc_2019_full_year.rds` | Step 7 |
| `neighbor_visit_primary_crude_fit_city_la_2019_full_year.rds` | Step 7 |
| `neighbor_visit_ice_q1_q5_fit_2019_full_year.rds` | Step 7 |
| `neighbor_visit_outl_city_adjusted_2019_full_year.rds` | Step 7c |
| `city_boundary_nyc.rds` | Extracted from 500 Cities shapefile; saved once |
| `city_boundary_la.rds` | Extracted from 500 Cities shapefile; saved once |

### Output files (all in `output/`)

| File | Submitted manuscript reference | Created by |
|------|---------------------|-----------|
| `table1_descriptives_2019_full_year.tex` | Table 1 | Step 8a |
| `supp_table_nh_missingness.tex` | Supplementary Table S1 | Step 8b2 |
| `numeric_results_quartile_contrasts.csv` | In-text estimates, Table S2 | Step 8c |
| `figure1_nh_csi_maps.png` | Fig 1 | Step 7d |
| `models_result_neighbor_visit_annual_avg_no_outliers_2019_full_year.png` | Fig 2 (primary, outlier-excluded) | Step 7c / Step 7e |
| `models_result_ndvi_proximity_primary.png` | Fig 3 (primary, combined: top NDVI, bottom proximity) | Step 7e |
| `supp_map_ice_inc.png` | Fig S1, panel (a) (continuous ICE) | Step 7d |
| `supp_map_ice_q1_q5.png` | Fig S1, panel (b) (ICE Q1/Q5 categorical) | Step 7d |
| `nh_visits_distribution.png` | Fig S2a | Step 8d |
| `green_space_ndvi_distribution.png` | Fig S2b | existing |
| `green_space_distance_distribution.png` | Fig S2c | existing |
| `models_result_neighbor_visit_annual_avg_primary_crude_2019_full_year.png` | Fig S3a (crude, Sensitivity 1) | Step 7 / Step 7e |
| `models_result_ndvi_proximity_crude.png` | Fig S3b (crude, combined: top NDVI, bottom proximity) | Step 7e |
| `models_result_neighbor_visit_annual_avg_primary_adjusted_2019_full_year.png` | Fig S4a (full-sample, Sensitivity 2) | Step 7 / Step 7e |
| `models_result_ndvi_proximity_full_sample.png` | Fig S4b (full-sample, combined: top NDVI, bottom proximity) | Step 7e |
| `models_result_ice_q1_q5_combined.png` | Fig 4 (combined: top NH, middle NDVI, bottom proximity) | Step 7e |
| `models_result_neighbor_visit_annual_avg_share_adjusted_2019_full_year.png` | Not in manuscript — in `other_analysis/` | Step 7 |

> All figures copied to `manuscript/figs/` for self-contained Overleaf compilation. Tables (incl. Table S1) in `manuscript/tables/`. Manuscript uses relative paths `figs/` and `tables/` (not `../output/`) — compile from within `manuscript/`.

---

## Table 2 covariate missingness

`code_github/08l_inspect_table2_missingness.R` (Step 8l) reproduces the Table 2 missingness footnote check. Output: `output/table2_missingness_diagnosis.csv`, `output/table2_missingness_maps.png`.

---

## ICE-stratified (Q1/Q5) extraction scripts

Quantify CSI slope/contrast within each ICE stratum (Q1 most disadvantaged, Q5 most advantaged), per city, feeding the manuscript's Secondary analysis paragraph and Fig 4.

| Script | Outcome | Output |
|---|---|---|
| `code_github/08h_extract_ice_nh_quartile_contrasts.R` | Neighboring-home visits | `output/numeric_results_ice_nh_quartile_contrasts.csv` |
| `code_github/08h_extract_ice_ndvi_quartile_contrasts.R` | NDVI | `output/numeric_results_ice_ndvi_quartile_contrasts.csv` |
| `code_github/08h_extract_ice_distance_quartile_contrasts.R` | Distance to green space | `output/numeric_results_ice_distance_quartile_contrasts.csv` |
| `code_github/08j_extract_ice_effect_modification_difference_contrasts.R` | Explicit Q5-vs-Q1 contrast-of-contrasts, all three outcomes | `output/numeric_results_ice_effect_modification_difference_contrasts.csv` |

`code_github/08i_extract_ice_effect_modification_contrasts.R` is a standalone diagnostic (Q1-vs-Q5 baseline gap, not part of the study design) — not cited by any manuscript number, doesn't feed a figure.

Figure 4 (`plot_ice_overlay()`, `code_github/functions/functions.R`) overlays each stratum's centered CSI smooth, same scale/axis convention as Figs 2/3, via `07e_regenerate_manuscript_figures.R`'s `make_ice_row()`.

---

## Population totals cited in the Discussion

`code_github/08k_extract_manuscript_misc_counts.R` computes the population totals cited in the Discussion "Strengths" paragraph, from the `population` column of `data_models_neighbor_visits_annual_average_2019_full_year.rds` (not `TotPop`, a separate derived variable used only for `pop_dens`).

---

## First revision code

Code, tables, and figures added or changed in response to the first-round reviewer comments. The baseline is the git tag `submission-v1` (the code as first submitted); everything not listed in the manifest is unchanged from it. The reviewer comments, the point-by-point response, and the revised manuscript are in `manuscript/submission/discover_cities_revision/rev1/`.

**Manifest:** `code_github/revision1_manifest.csv` lists every new or updated item, one row each.

| Column | Content |
|---|---|
| `item` | Script, table, figure, or data file name |
| `path` | Repo-relative path |
| `status` | `new` or `updated` |
| `reviewer_comment` | Comment ID(s) it answers (e.g., R1.3) |
| `manuscript_location` | Section, table, or figure it feeds |
| `description` | One line on what it does or what changed |

**Where files go**

| Kind | `new` | `updated` |
|---|---|---|
| Script | `code_github/revision1/R1_NN[letter]_name.R` | Edited in place, same name |
| Generated data | `data/generated/revision1/` | Overwritten in place |
| Tables and figures | `output/revision1/` | Overwritten in place, same name |

**Rules**
- A reviewer can list all changes with `git diff submission-v1 --stat`, and read the reason for each in the manifest.
- Steps 1-9 above describe the current code; an updated script's step block is edited in place, never duplicated.
- A new script reads from `data/generated/` and writes only to the `revision1/` folders; it never overwrites a baseline file.
- Each new script has a step block below, in the same format as Steps 1-8.
- `output/revision1/` holds every current table, figure, and CSV as regular files written by the revision scripts; it contains no symlinks to `output/`.

### New scripts

Shared helpers: `code_github/revision1/R1_00_helpers.R` (wraps `model_gam_mixed_*`, the saved models, and `compute_quartile_contrasts` from `code_github/functions/functions.R`). All scripts: `sh code_github/revision1/run_all.sh`. Outputs go to `output/revision1/`.

**Primary NH model:** Step R1_29e (acs2019 numerator in 2010 CBG geography, offset without the destination CBG's own devices). All revision models use the full CSI range; the ±2 SD exclusion appears only in comparisons with the original submission. The population offset (R1_29g) and the log-device covariate (R1_29h) are exploratory and not reported in the response letter or manuscript. Every revision step reads the primary NH dataset saved by R1_29e (`data/generated/revision1/data_models_neighbor_visits_annual_average_2019_full_year.rds`) and the NH models refitted on it (R1_rerun_07, R1_rerun_07c).

### Step R1_01 — Sample-flow audit

**Script:** `code_github/revision1/R1_01_sample_flow_audit.R`  
**Requires:** `data_models.rds`; NH modeling dataset; saved models.  
**What it does:** Counts tracts at each exclusion stage by outcome and city and checks the final N against the saved models, and compares the tract sets of the two modeling datasets (zero-padded GEOID).

**Output:** `R1_01_sample_flow_by_outcome_city.csv`, `R1_01_missing_by_variable.csv`, `R1_01_dataset_sizes.csv`, `R1_01_outlier_flag_counts_data_models.csv`

**Run:**
```r
source("code_github/revision1/R1_01_sample_flow_audit.R")
```

### Step R1_02 — Primary models and influence

**Script:** `code_github/revision1/R1_02_full_range_influence.R`  
**Requires:** `R1_00_helpers.R`; saved primary models (R1_rerun_05, R1_rerun_07); `numeric_results_quartile_contrasts.csv` (08c).  
**What it does:** Reports CSI Q75-vs-Q25 contrasts and curves of the saved primary models, reconciled with Table S2, and their leverage and Cook's distance; no model is fitted.

**Output:** `R1_02_primary_contrasts.csv`, `R1_02_influence_summary.csv`, `R1_02_top10_cooks_by_model.csv`, `R1_02_primary_curves.csv`, `R1_02_check_saved_model_rows.csv`, `R1_02_check_vs_table_s2.csv`

**Run:**
```r
source("code_github/revision1/R1_02_full_range_influence.R")
```

### Step R1_03 — Smooth statistics and linearity

**Script:** `code_github/revision1/R1_03_smooth_stats_linearity.R`  
**Requires:** `R1_00_helpers.R`; saved models from Steps 5, 7 and 7c.  
**What it does:** Reports edf and p-values of every CSI smooth, compares a linear CSI term with the smooth (ML fits on identical tracts) and writes Supplementary Table S4.

**Output:** `R1_03_smooth_stats.csv`, `R1_03_linear_vs_smooth.csv`, `supp_table_spline.tex`

**Run:**
```r
source("code_github/revision1/R1_03_smooth_stats_linearity.R")
```

### Step R1_05 — CSI × ICE interaction

**Script:** `code_github/revision1/R1_05_ice_interaction.R`  
**Requires:** `R1_00_helpers.R`; the saved full-range primary models; `numeric_results_quartile_contrasts.csv` (08c).  
**What it does:** Refits primary `s(CSI)` (M0), M0 + `s(ICE)` (M1) and M1 + `ti(CSI, ICE)` (M2) on the same ICE-complete tracts, compares them by ML AIC (saved primary models unchanged) and estimates CSI Q75-vs-Q25 contrasts across ICE P10–P90 and P90 vs P10 from the REML M2 against the REML M1 contrast on the same tracts, full CSI range.

**Output:** `R1_05_ice_interaction_tests.csv`, `R1_05_csi_contrast_by_ice.csv`, `R1_05_contrast_of_contrasts.csv`, `R1_05_csi_support_by_ice_quintile.csv`, `R1_05_csi_contrast_by_ice_deciles.csv`, `R1_05_csi_contrast_by_ice_{outcome}_{city}.png`, `R1_05_csi_contrast_by_ice_panel.png` (Supplementary Figure S6)

**Run:**
```r
source("code_github/revision1/R1_05_ice_interaction.R")
```

### Step R1_06 — Distance zero-replacement sensitivity

**Script:** `code_github/revision1/R1_06_distance_zero_sensitivity.R`  
**Requires:** `R1_00_helpers.R`.  
**What it does:** Compares the saved distance model (zeros set to 1 m) with refits at 0.1 and 10 m and with zeros excluded, full CSI range.

**Output:** `R1_06_zero_distance_counts.csv`, `R1_06_zero_sensitivity_contrasts.csv`, `R1_06_zero_sensitivity_curves.csv`, `R1_06_zero_sensitivity_curves.png`

**Run:**
```r
source("code_github/revision1/R1_06_distance_zero_sensitivity.R")
```

### Step R1_07 — Neighboring-home zero check

**Script:** `code_github/revision1/R1_07_nh_zero_check.R`  
**Requires:** `R1_00_helpers.R`.  
**What it does:** Compares observed zero counts with zeros expected under the saved negative binomial models.

**Output:** `R1_07_nh_zero_observed_vs_expected.csv`, `R1_07_nh_zero_by_csi_quartile.csv`

**Run:**
```r
source("code_github/revision1/R1_07_nh_zero_check.R")
```

### Step R1_08 — Park-share diagnostic

**Script:** `code_github/revision1/R1_08_park_share_diagnostic.R`  
**Requires:** `R1_00_helpers.R`; `krieger_ice_{la,nyc}.rds`; NH dataset (R1_29e) and PAD-US AR polygons >400 m² (R1_rerun_06).  
**What it does:** Computes tract park share from the PAD-US AR polygons >400 m² saved by R1_rerun_06 and models park share and park presence on CSI per city with the primary-model structure, keeping zero-share tracts.

**Output:** `R1_08_park_share_descriptives.csv`, `R1_08_park_vs_csi_models.csv`, `R1_08_park_presence_vs_nh_eligibility.csv`, `data/generated/revision1/R1_08_tract_park_share.rds`

**Run:**
```r
source("code_github/revision1/R1_08_park_share_diagnostic.R")
```

### Step R1_09 — CSI indicators and loadings

**Script:** `code_github/revision1/R1_09_csi_loadings.R`  
**Requires:** `R1_00_helpers.R`; `data/raw/csi/csi_scores_{la,nyc}.rds`; packages `pcpr`, `psych`.  
**What it does:** Recomputes the varimax loadings of the 19 CSI indicators per city (rank-2 RRMC, then factor analysis) and checks that the recomputed scores equal the stored MR1/MR2; the figure shows Factor 1 (the CSI) only.

**Output:** `R1_09_csi_loadings.csv`, `R1_09_csi_loadings_check.csv`, `R1_09_csi_loadings.png`
**Used in:** response-letter Figure R1 (`R1_09_csi_loadings.png`: Factor 1 lollipop plot, NYC (a) above LA (b)) and Supplementary Figure S1 (R1.1; R3.2; R4.7).

**Run:**
```r
source("code_github/revision1/R1_09_csi_loadings.R")
```

### Step R1_10 — DAG and adjustment sets

**Script:** `code_github/revision1/R1_10_dag_adjustment_sets.R`  
**Requires:** `R1_00_helpers.R`; packages `dagitty`, `ggdag`; SCAG 2019 Annual Land Use pages (`data/raw/land_use/SCAG_ALU_2019/`) and NYC PLUTO 19v2 (`data/raw/land_use/NYC_PLUTO_19v2/`); `data_models.rds` (revision 1); `krieger_ice_{la,nyc}.rds` (Step 2); the saved primary models; `numeric_results_quartile_contrasts.csv` (08c).  
**What it does:** Defines the hypothesized DAG with `dagify()`, writes its DAGitty code, checks the backdoor criterion and draws the DAG figure; builds 2019 parcel functional land-use entropy (SCAG ALU for LA, PLUTO for NYC) and compares contrasts with and without it, writing Supplementary Table S9.

**Output:** `R1_10_dag_adjustment_sets.csv`, `R1_10_dag_edges.csv`, `R1_10_dag.dagitty`, `R1_10_dag.pdf` and `R1_10_dag.png` (figure; the PNG is Supplementary Figure S2 and Figure R2 in the response letter); `R1_10_parcel_lu2019_{crosswalk,tract,summary,correlations,contrasts,table,model_diagnostics,qa}.csv`, `R1_10_parcel_lu2019_map.{pdf,png}` (sensitivity); `supp_table_landuse.tex` (Supplementary Table S9); `data/generated/revision1/R1_10_parcel_lu2019_tract.rds`

**Run:**
```r
source("code_github/revision1/R1_10_dag_adjustment_sets.R")
```

### Step R1_11 — Building-density zero diagnostic

**Script:** `code_github/revision1/R1_11_building_density_zero_diagnostic.R`  
**Requires:** `R1_00_helpers.R`; Heris et al. building rasters (or `R1_BUILDINGS_DIR`); `CityBoundaries.shp` (or `R1_CITY_BOUNDARIES`); `ses_ice_{la,nyc}.rds`, `building_dens_{la,nyc}.rds` (Step 4); `data_models.rds` (Step 5); the saved primary models (full CSI range).  
**What it does:** Reproduces the Step 4 building density and classifies zero-density tracts by reason (buildings outside the city boundary mask vs none in the raster).

**Output:** `R1_11_building_density_reproduction.csv`, `R1_11_building_density_zero_tracts.csv`, `R1_11_building_density_zero_summary.csv`, `R1_11_building_density_zero_in_models.csv`

**Run:**
```r
source("code_github/revision1/R1_11_building_density_zero_diagnostic.R")
```

---

### Step R1_12 — Neighboring-home sample reconciliation (original vs revision 1)

**Script:** `code_github/revision1/R1_12_r314_sample_reconciliation.R`  
**Requires:** `R1_00_helpers.R`; original 08b1, 08c, 08d, 08h, 08k CSVs in `output/` and NH models in `data/generated/`; revision 1 08b1, 08c, 08h, 08k, `R1_01` and `R1_02` CSVs in `output/revision1/` and NH models in `data/generated/revision1/`.  
**What it does:** Reads saved NH tract counts, model N and Q75 vs Q25 estimates for both versions and checks them against each other, with no refitting or recomputation.

**Output:** `R1_12_nh_tract_counts.csv`, `R1_12_nh_1880_vs_1846.csv`, `R1_12_nh_estimates.csv`, `R1_12_nh_percentages.csv`

**Run:**
```r
source("code_github/revision1/R1_12_r314_sample_reconciliation.R")
```

---

### Step R1_13 — Neighboring-home tract provenance (original vs revision 1)

**Script:** `code_github/revision1/R1_13_r314_tract_provenance.R`  
**Requires:** `R1_00_helpers.R`; `krieger_ice_{la,nyc}.rds`, `ndvi_{la,nyc}_census_tract.rds`, `data_models.rds` and the original NH dataset in `data/generated/`; the revision 1 NH dataset; `nh_exclusion_reason_diagnosis.csv` in `output/`; the 05 neighbourhood shapefiles (or `R1_NEIGH_LA`, `R1_NEIGH_NYC`).  
**What it does:** Compares the tract sets of the original NH dataset and `data_models.rds`, reruns only the 05 neighbourhood assignment to identify the dropped tracts, and tests the stored z-score and ICE quintile definitions; no model is fitted.

**Output:** `R1_13_tract_sets.csv`, `R1_13_neighbourhood_step_check.csv`, `R1_13_zero_area_boundary_tracts.csv`, `R1_13_original_only_tracts.csv`, `R1_13_original_full_range_incomplete.csv`, `R1_13_original_nh_dataset_definitions.csv`, `R1_13_ice_quintile_pooled_vs_per_city.csv`

**Run:**
```r
source("code_github/revision1/R1_13_r314_tract_provenance.R")
```

---

### Step R1_14 — CSI exclusion counts and submitted Table S3 totals (original vs revision 1)

**Script:** `code_github/revision1/R1_14_r410_outlier_counts.R`  
**Requires:** `R1_00_helpers.R`; the original and revision 1 saved models, `data_models.rds`, the original NH dataset; original 08d and 08k CSVs (`output/`); `R1_01_sample_flow_by_outcome_city.csv`, `R1_12_*`, `R1_13_original_only_tracts.csv`; original Table 1 and Table S3 `.tex` (`manuscript/tables/`) and revision 1 Table 1 `.tex` (`output/revision1/`).  
**What it does:** Reconciles the CSI ±2 SD exclusion counts and submitted Table S3/Table 1 totals with the saved models and datasets; no model is fitted.

**Output:** `R1_14_nh_117_vs_138.csv`, `R1_14_outlier_counts_vs_saved_models.csv`, `R1_14_table_s3_vs_table1_totals.csv`, `R1_14_table_s3_vs_saved_models.csv`

**Run:**
```r
source("code_github/revision1/R1_14_r410_outlier_counts.R")
```

---

### Step R1_15 — NH eligibility by ICE quintile (original vs revision 1)

**Script:** `code_github/revision1/R1_15_r13_nh_eligibility_ice.R`  
**Requires:** `R1_00_helpers.R`; the original and revision 1 NH datasets, saved ICE Q1/Q5 NH models and saved primary NH models; `numeric_results_misc_counts.csv` in `output/`; `R1_13_original_only_tracts.csv`; Table S1 `.tex` in `manuscript/tables/` and `output/revision1/`.  
**What it does:** Tabulates NH eligibility by city and ICE quintile in both versions against Table S1, the saved ICE models and the primary NH models; no model is fitted.

**Output:** `R1_15_nh_exclusion_by_ice_quintile.csv`, `R1_15_nh_eligibility_change_common_tracts.csv`, `R1_15_nh_eligibility_change_summary.csv`, `R1_15_nh_eligible_both_input_check.csv`, `R1_15_original_only_tracts_by_eligibility.csv`, `R1_15_table_s1_characteristics.csv`, `R1_15_ice_q1_q5_flow.csv`, `R1_15_eligible_to_primary_nh_by_ice.csv`

**Run:**
```r
source("code_github/revision1/R1_15_r13_nh_eligibility_ice.R")
```

---

### Step R1_16 — CSI vs park share and park presence (R1_08 audit)

**Script:** `code_github/revision1/R1_16_r35_park_presence.R`  
**Requires:** `R1_00_helpers.R`; the R1_08 outputs and their inputs; the saved revision 1 distance models; the revision 1 NH dataset; `R1_12_nh_tract_counts.csv`.  
**What it does:** Checks the R1_08 park-share and park-presence results against their inputs, the saved distance-model N and NH eligibility, and writes Supplementary Table S5; no model is fitted.

**Output:** `R1_16_r1_08_freshness.csv`, `R1_16_park_model_n_check.csv`, `R1_16_park_vs_csi_contrasts.csv`, `R1_16_park_presence_vs_nh_eligibility.csv`, `R1_16_nh_excluded_tracts.csv`, `supp_table_presence_coverage.tex`

**Run:**
```r
source("code_github/revision1/R1_16_r35_park_presence.R")
```

---

### Step R1_17 — NH exposure assignment (destination tract CSI)

**Script:** `code_github/revision1/R1_17_r42_exposure_assignment.R`  
**Requires:** `R1_00_helpers.R`, `R1_29_nh_helpers.R`; the original and revision 1 NH datasets; revision 1 `data_models.rds`, `nh_cbg_has_greenspace_2019.rds` and saved NH models; R1_27a and R1_29c outputs.  
**What it does:** Checks that each NH tract carries its own CSI and the summed NH count and offset of its own green-space destination CBGs; no model is fitted.

**Output:** `R1_17_nh_csi_equals_data_models.csv`, `R1_17_nh_csi_original_vs_revision1.csv`, `R1_17_nh_outcome_own_destination_cbgs.csv`, `R1_17_nh_primary_fit_terms.csv`, `R1_17_nh_counts.csv`

**Run:**
```r
source("code_github/revision1/R1_17_r42_exposure_assignment.R")
```

---

### Step R1_18 — Original vs revision 1 contrasts and influence (R1_02 audit)

**Script:** `code_github/revision1/R1_18_r39_influence.R`  
**Requires:** `R1_00_helpers.R`; the R1_02 outputs; `R1_14_outlier_counts_vs_saved_models.csv`; original and revision 1 `numeric_results_quartile_contrasts.csv`; the original submitted (±2 SD) and revision 1 primary saved models.  
**What it does:** Compares original submitted (±2 SD) with revision 1 primary (full CSI range) contrasts and reports influence counts and curve end points, and writes Supplementary Table S6; no model is fitted.

**Output:** `R1_18_r1_02_freshness.csv`, `R1_18_n_and_table_s2_check.csv`, `R1_18_original_vs_revision1_contrasts.csv`, `R1_18_influence_summary.csv`, `R1_18_curve_endpoints.csv`, `R1_18_model_variables_original_vs_revision1.csv`, `supp_table_influence.tex`

**Run:**
```r
source("code_github/revision1/R1_18_r39_influence.R")
```

---

### Step R1_20 — CSI smooth diagnostics (edf, p-values, linear vs smooth)

**Script:** `code_github/revision1/R1_20_r37_spline_diagnostics.R`  
**Requires:** `R1_00_helpers.R`; the saved original and revision 1 models; `R1_03_smooth_stats.csv`, `R1_03_linear_vs_smooth.csv`, `R1_02_primary_curves.csv`, `R1_18_influence_summary.csv`.  
**What it does:** Reports the CSI smooth statistics of every saved revision 1 model (full CSI range) and original model, the linear-vs-smooth comparison and each curve's departure from a straight line; no model is fitted.

**Output:** `R1_20_r1_03_freshness.csv`, `R1_20_smooth_stats_all_models.csv`, `R1_20_smooth_stats_original_vs_revision1.csv`, `R1_20_linear_vs_smooth_assessment.csv`, `R1_20_curve_departure_from_linear.csv`

**Run:**
```r
source("code_github/revision1/R1_20_r37_spline_diagnostics.R")
```

---

### Step R1_21 — ICE effect modification (Q1/Q5 strata and CSI x ICE interaction)

**Script:** `code_github/revision1/R1_21_ice_effect_modification.R`  
**Requires:** `R1_00_helpers.R`; the saved original and revision 1 ICE Q1/Q5 models; the 08h, 08c and 08j outputs of both versions; `R1_05_ice_interaction_tests.csv`, `R1_05_contrast_of_contrasts.csv`, `R1_15_ice_q1_q5_flow.csv`, `R1_18_influence_summary.csv`.  
**What it does:** Reports ICE Q1/Q5 sample sizes, quintile definitions, within-stratum CSI contrasts and Q5-vs-Q1 contrasts with p-values for both versions, and the R1_05 interaction results (full CSI range); no model is fitted.

**Output:** `R1_21_freshness.csv`, `R1_21_ice_quintile_definition.csv`, `R1_21_ice_stratum_sample_sizes.csv`, `R1_21_original_08h_n_mismatch.csv`, `R1_21_within_stratum_contrasts.csv`, `R1_21_q5_vs_q1_contrasts.csv`, `R1_21_within_stratum_original_vs_revision1.csv`, `R1_21_continuous_interaction.csv`

**Run:**
```r
source("code_github/revision1/R1_21_ice_effect_modification.R")
```

---

### Step R1_22 — Zero-distance tracts and the zero-distance sensitivity

**Script:** `code_github/revision1/R1_22_distance_zero_audit.R`  
**Requires:** `R1_00_helpers.R`; `cs_access_euclidean_la.rds`, `cs_access_euclidean_nyc.rds`; the original and revision 1 `data_models.rds`; the saved revision 1 distance models; the 08c and 08k outputs of both versions; `R1_06_zero_distance_counts.csv`, `R1_06_zero_sensitivity_contrasts.csv`.  
**What it does:** Reports zero-distance tracts by stage (full CSI range) and centroid type, tracts by centroid type and points per tract, and the R1_06 zero-distance contrasts with their quartile basis, and writes Supplementary Table S7; no model is fitted.

**Output:** `R1_22_freshness.csv`, `R1_22_zero_counts_by_stage.csv`, `R1_22_zero_distance_tracts.csv`, `R1_22_zero_distance_attrition.csv`, `R1_22_centroid_type_by_sample.csv`, `R1_22_quartile_basis.csv`, `R1_22_zero_sensitivity_summary.csv`, `R1_22_submitted_vs_revision1_primary.csv`, `supp_table_zero_distance.tex`

**Run:**
```r
source("code_github/revision1/R1_22_distance_zero_audit.R")
```

---

### Step R1_24 — CSI quartile consistency

**Script:** `code_github/revision1/R1_24_csi_quartile_consistency.R`  
**Requires:** `R1_00_helpers.R`; the saved revision 1 primary models; the 08c and 08j outputs; `R1_30_spatial_basis_models.csv`; `data/raw/csi/csi_scores_{la,nyc}.rds`.  
**What it does:** Reports the CSI quartiles of every saved primary model (full CSI range) and re-evaluates the six primary contrasts at a common within-city CSI interval from the saved fits; no model is fitted.

**Output:** `R1_24_csi_quartiles_by_model.csv`, `R1_24_quartile_spread_within_city.csv`, `R1_24_iqr_city_ratio.csv`, `R1_24_csi_scale_by_city.csv`, `R1_24_common_interval.csv`, `R1_24_common_interval_contrasts.csv`, `R1_24_ice_08j_quartile_check.csv`

**Run:**
```r
source("code_github/revision1/R1_24_csi_quartile_consistency.R")
```

---

### Step R1_25 — Neighboring-home visits distribution diagnostics

**Script:** `code_github/revision1/R1_25_nh_distribution_diagnostics.R`  
**Requires:** `R1_00_helpers.R`; the saved submitted (±2 SD and full range) and revision 1 primary NH models; `R1_07_nh_zero_observed_vs_expected.csv`.  
**What it does:** Reports zero counts, theta, dispersion, expected zeros, mean-variance by fitted decile and residual diagnostics of the saved NH models; no model is fitted.

**Output:** `R1_25_nh_zero_and_dispersion.csv`, `R1_25_nh_mean_variance_by_decile.csv`, `R1_25_nh_residual_diagnostics.csv`

**Run:**
```r
source("code_github/revision1/R1_25_nh_distribution_diagnostics.R")
```

---

### Step R1_27a — Destination self-origin extract (ACES)

**Script:** `code_github/revision1/R1_27a_nh_self_origin_aces.R`  
**Requires:** raw 2019 Advan Neighborhood Patterns Plus parquet files on ACES (`dewey_dta_walking/data/raw/`).  
**What it does:** Extracts, per NYC and LA County destination CBG-month, the destination's own entry in `DEVICE_HOME_AREAS` and the parsed home-origin total.

**Output:** `data/generated/revision1/R1_27_nh_self_origin_cbg_month.csv`

**Run:**
```bash
ssh aces 'srun -p cpu -N 1 -n 1 -t 02:00:00 -c 1 --mem=32G /scratch/user/<user>/.conda/envs/BNER_env/bin/Rscript -' \
  < code_github/revision1/R1_27a_nh_self_origin_aces.R > data/generated/revision1/R1_27_nh_self_origin_cbg_month.csv
```

---

### Step R1_27 — Destination self-origin share of the NH offset

**Script:** `code_github/revision1/R1_27_nh_self_origin_check.R`  
**Requires:** `R1_00_helpers.R`, `R1_29_nh_helpers.R`; R1_27a output; R1_29c, R1_29d and R1_29e outputs; `nh_cbg_has_greenspace_2019.rds`.  
**What it does:** Reports how often the destination CBG is its own home origin and its share of the NH offset, by city and sample; no model is fitted.

**Output:** `R1_27_nh_self_origin_summary.csv`, `R1_27_nh_self_origin_validation.csv`, `R1_27_nh_self_origin_results.txt`

**Run:**
```r
source("code_github/revision1/R1_27_nh_self_origin_check.R")
```

---

### Step R1_28a — Neighbor sets and rebuilt NH numerator (ACES)

**Script:** `code_github/revision1/R1_28a_nh_neighbor_sets_aces.R`  
**Requires:** raw 2019 Advan Neighborhood Patterns Plus parquet files and the primary and supplementary CBG reference files on ACES (`dewey_dta_walking/data/`).  
**What it does:** Rebuilds the 0.5-mile neighbor set of every NYC and LA County destination CBG with the upstream rule, recomputes the monthly NH numerator from raw `DEVICE_HOME_AREAS`, and lists the distinct home-origin GEOIDs.  
**Status:** Exploratory (population offset); its primary-reference pairs also serve as the R1_29a control.

**Output:** `data/generated/revision1/R1_28_nh_neighbor_pairs.csv`, `data/generated/revision1/R1_28_nh_numerator_rebuilt_cbg_month.csv`, `data/generated/revision1/R1_28_nh_origin_keys.csv`

**Run:**
```bash
ssh aces 'srun -p cpu -N 1 -n 1 -t 02:00:00 -c 1 --mem=32G /scratch/user/<user>/.conda/envs/BNER_env/bin/Rscript - pairs' \
  < code_github/revision1/R1_28a_nh_neighbor_sets_aces.R > data/generated/revision1/R1_28_nh_neighbor_pairs.csv
ssh aces 'srun -p cpu -N 1 -n 1 -t 02:00:00 -c 1 --mem=32G /scratch/user/<user>/.conda/envs/BNER_env/bin/Rscript - numerators' \
  < code_github/revision1/R1_28a_nh_neighbor_sets_aces.R > data/generated/revision1/R1_28_nh_numerator_rebuilt_cbg_month.csv
ssh aces 'srun -p cpu -N 1 -n 1 -t 02:00:00 -c 1 --mem=32G /scratch/user/<user>/.conda/envs/BNER_env/bin/Rscript - origin_keys' \
  < code_github/revision1/R1_28a_nh_neighbor_sets_aces.R > data/generated/revision1/R1_28_nh_origin_keys.csv
```

---

### Step R1_28b — Origin CBG population

**Script:** `code_github/revision1/R1_28b_nh_origin_cbg_population.R`  
**Requires:** `R1_00_helpers.R`; R1_28a pairs; `CENSUS_API_KEY`.  
**What it does:** Downloads ACS 2015-2019 block-group population (2010 block groups, as the Advan GEOIDs) for every county containing an origin CBG of the neighbor sets.  
**Status:** Exploratory; not reported in the response letter or manuscript.

**Output:** `data/generated/revision1/R1_28_nh_origin_cbg_population_acs2019.rds`, `data/generated/revision1/R1_28_nh_origin_cbg_population_acs2020.rds` (vintage list)

**Run:**
```r
source("code_github/revision1/R1_28b_nh_origin_cbg_population.R")
```

---

### Step R1_29a — 2010-geography CBG reference and neighbor sets

**Script:** `code_github/revision1/R1_29a_nh_reference_bg2010.R`  
**Requires:** `R1_00_helpers.R`; `CENSUS_API_KEY`; `barrier_factor_us_cities/data/generated/cbg_sf.rds` and `tl_2019_us_cbsa.shp`; `dewey_barrier_geoid_reference.rds`; R1_28a outputs; `nh_cbg_has_greenspace_2019.rds`.  
**What it does:** Builds the CBG reference with the upstream geometry chain for ACS 2023 (control, must reproduce upstream polygons and neighbor sets) and ACS 2019 (2010 geography), and the 0.5-mile neighbor sets of every study-county CBG.

**Output:** `data/generated/revision1/R1_29_nh_reference_acs.rds`, `data/generated/revision1/R1_29_nh_neighbor_pairs_acs.csv`, `data/generated/revision1/R1_29_nh_destinations_acs.csv`, `R1_29_nh_reference_checks.csv`

**Run:**
```r
source("code_github/revision1/R1_29a_nh_reference_bg2010.R")
```

---

### Step R1_29b — NH numerator with 2010-geography neighbor sets (ACES)

**Script:** `code_github/revision1/R1_29b_nh_numerator_bg2010_aces.R`  
**Requires:** raw 2019 Advan Neighborhood Patterns Plus parquet files on ACES; R1_29a pairs copied to ACES scratch.  
**What it does:** Recomputes the monthly NH numerator of every study-county destination CBG from raw `DEVICE_HOME_AREAS` with the R1_29a neighbor sets.

**Output:** `data/generated/revision1/R1_29_nh_numerator_acs_cbg_month.csv`

**Run:**
```bash
ssh aces 'mkdir -p /scratch/user/<user>/r1_29_transfer'
scp data/generated/revision1/R1_29_nh_neighbor_pairs_acs.csv aces:/scratch/user/<user>/r1_29_transfer/
ssh aces 'srun -p cpu -N 1 -n 1 -t 04:00:00 -c 1 --mem=32G /scratch/user/<user>/.conda/envs/BNER_env/bin/Rscript -' \
  < code_github/revision1/R1_29b_nh_numerator_bg2010_aces.R > data/generated/revision1/R1_29_nh_numerator_acs_cbg_month.csv
```

---

### Step R1_29c — 2010-geography NH CBG files and leak size

**Script:** `code_github/revision1/R1_29c_nh_cbg_bg2010_build.R`  
**Requires:** `R1_00_helpers.R`; R1_28a, R1_28b, R1_29a and R1_29b outputs; the combined CBG NH file; `nh_cbg_has_greenspace_2019.rds`; `data_models.rds`; Census 2020-2010 block-group relationship file (download).  
**What it does:** Builds annual CBG NH files from the R1_29b numerators and compares neighbor sets, destination universe and CBG and study-tract numerators with the combined CBG NH file.

**Output:** `data/generated/revision1/R1_29_nh_cbg_combined_acs2023.csv`, `data/generated/revision1/R1_29_nh_cbg_combined_acs2019.csv`, `R1_29_nh_leak_validation.csv`, `R1_29_nh_leak_pairs.csv`, `R1_29_nh_leak_numerator.csv`, `R1_29_nh_leak_destination_universe.csv`, `R1_29_nh_leak_results.txt`

**Run:**
```r
source("code_github/revision1/R1_29c_nh_cbg_bg2010_build.R")
```

---

### Step R1_29d — Primary NH model on the 2010-geography numerator

**Script:** `code_github/revision1/R1_29d_nh_models_bg2010.R`  
**Requires:** `R1_00_helpers.R`, `R1_29_nh_helpers.R`; R1_29a and R1_29c outputs; `nh_cbg_has_greenspace_2019.rds`; `data_models.rds`.  
**What it does:** Rebuilds the tract NH dataset from the acs2019 CBG file within the destination universe and fits the primary NH model with the offset as is.

**Output:** `data/generated/revision1/R1_29_data_models_neighbor_visits_acs2019.rds`, `data/generated/revision1/R1_29_nh_models_acs2019.rds`, `R1_29_nh_models_contrasts.csv`, `R1_29_nh_models_validation.csv`, `R1_29_nh_models_results.txt`

**Run:**
```r
source("code_github/revision1/R1_29d_nh_models_bg2010.R")
```

---

### Step R1_29e — Primary NH model with the destination CBG removed from the offset

**Script:** `code_github/revision1/R1_29e_nh_offset_noself.R`  
**Requires:** `R1_00_helpers.R`, `R1_29_nh_helpers.R`; R1_27a, R1_29b, R1_29c and R1_29d outputs.  
**What it does:** Removes the destination CBG's own devices from the offset, saves the primary NH dataset and fits the primary NH model, compared with the offset as is.  
**Status:** Primary NH model (acs2019 numerator, offset without self), full CSI range.

**Output:** `data/generated/revision1/data_models_neighbor_visits_annual_average_2019_full_year.rds`, `data/generated/revision1/R1_29_nh_offset_noself_models.rds`, `R1_29_nh_offset_noself_contrasts.csv`, `R1_29_nh_offset_noself_tracts.csv`, `R1_29_nh_offset_noself_validation.csv`, `R1_29_nh_offset_noself_results.txt`

**Run:**
```r
source("code_github/revision1/R1_29e_nh_offset_noself.R")
```

---

### Step R1_29g — Population-offset NH model on the updated primary NH model

**Script:** `code_github/revision1/R1_29g_nh_population_offset_bg2010.R`  
**Requires:** `R1_00_helpers.R`, `R1_29_nh_helpers.R`; R1_27a, R1_28b, R1_29a, R1_29c and R1_29e outputs.  
**What it does:** Refits the updated primary NH model with the offset replaced by the ACS 2015–2019 population of the 2010-geography neighbor sets, compared with R1_29e.  
**Status:** Exploratory; not reported in the response letter or manuscript.

**Output:** `data/generated/revision1/R1_29_nh_population_offset_models.rds`, `R1_29_nh_population_offset_contrasts.csv`, `R1_29_nh_population_offset_origins.csv`, `R1_29_nh_population_offset_validation.csv`, `R1_29_nh_population_offset_results.txt`

**Run:**
```r
source("code_github/revision1/R1_29g_nh_population_offset_bg2010.R")
```

---

### Step R1_29h — Device-total covariate instead of the device offset

**Script:** `code_github/revision1/R1_29h_nh_origin_decomposition.R`  
**Requires:** `R1_00_helpers.R`, `R1_29_nh_helpers.R`; R1_27a, R1_29c and R1_29e outputs.  
**What it does:** Refits the updated primary NH model, and the model of other home-origin devices, with log home-origin devices as a covariate instead of the offset.  
**Status:** Exploratory; not reported in the response letter or manuscript.

**Output:** `data/generated/revision1/R1_29_nh_origin_decomposition_models.rds`, `R1_29_nh_origin_decomposition_contrasts.csv`, `R1_29_nh_origin_decomposition_validation.csv`, `R1_29_nh_origin_decomposition_results.txt`

**Run:**
```r
source("code_github/revision1/R1_29h_nh_origin_decomposition.R")
```

---

### Step R1_29f — Audit of the R1_29 chain

**Script:** `code_github/revision1/R1_29f_nh_audit.R`  
**Requires:** `R1_00_helpers.R`, `R1_29_nh_helpers.R`; R1_27a, R1_28a, R1_28b and R1_29a–e, g, h outputs; the saved NH models (R1_rerun_07, R1_rerun_07c); the combined CBG NH file; `data_models.rds`.  
**What it does:** Checks provenance, data invariants and model fits of the R1_29 chain and refits the primary NH model without the undetermined destinations.

**Output:** `R1_29_nh_audit_checks.csv`, `R1_29_nh_audit_fits.csv`, `R1_29_nh_audit_sensitivity.csv`, `R1_29_nh_audit_results.txt`

**Run:**
```r
source("code_github/revision1/R1_29f_nh_audit.R")
```

---

### Step R1_30 — Spatial sensitivity on the current primary models

**Script:** `code_github/revision1/R1_30_spatial_basis_check.R`  
**Requires:** `R1_00_helpers.R`; tract geometries (`krieger_ice_*.rds`); the saved primary models; the primary NH dataset and contrasts (R1_29e); `numeric_results_quartile_contrasts.csv` (08c).  
**What it does:** Fits each outcome as the primary model and with `te(x_km, y_km)` at k = 16 and k = 20 on the same rows (full CSI range; NH: R1_29e dataset), reporting CSI contrasts, AIC, residual Moran's I, te edf and `mgcv::k.check`, compares k = 16 with k = 20, and writes Supplementary Table S8.  
**Status:** Authoritative spatial analysis of the revision.

**Output:** `R1_30_spatial_basis_models.csv`, `R1_30_spatial_basis_kcheck.csv`, `R1_30_spatial_basis_k16_vs_k20.csv`, `R1_30_spatial_basis_table.csv`, `R1_30_spatial_basis_validation.csv`, `R1_30_spatial_basis_results.txt`, `supp_table_spatial.tex`

**Run:**
```r
source("code_github/revision1/R1_30_spatial_basis_check.R")
```

---

### Step R1_34 — Table R6 sample selection

**Script:** `code_github/revision1/R1_34_table_r6_sample_selection.R`  
**Requires:** `R1_00_helpers.R`; `R1_29_nh_helpers.R`; `data_models.rds` and the primary NH dataset (R1_29e); the acs2019 CBG NH file (R1_29c); `krieger_ice_*.rds`, `ndvi_*_census_tract.rds`, `community_severance_*_census_tract.rds`, `ses_ice_*.rds`; the raw NDVI file `NDVI_US_MajorCities_Tracts_2000_2010_2019.csv` (`data/raw/green_infrastructure/` or `R1_NDVI_RAW`); the saved primary models; `R1_13_original_only_tracts.csv`; `R1_01_sample_flow_by_outcome_city.csv`.  
**What it does:** Verifies the sample selection of the six primary models tract by tract, matches each saved model frame to its complete-case GEOIDs and writes Supplementary Table S3.  

**Output:** `R1_34_initial_population.csv`, `R1_34_ndvi_missing_raw_source.csv`, `R1_34_dropped_step5_tracts.csv`, `R1_34_nh_construction_stages.csv`, `R1_34_nh_outcome_offset_validity.csv`, `R1_34_tract_flags.csv`, `R1_34_model_reconciliation.csv`, `R1_34_sample_selection_table.csv`, `R1_34_covariate_missing_geoids.csv`, `R1_34_missing_by_variable_stage.csv`, `R1_34_csi_missing_geoids.csv`, `R1_34_missingness_crosstab.csv`, `R1_34_eligibility_overlap.csv`, `supp_table_sample_selection.tex`

**Run:**
```r
source("code_github/revision1/R1_34_table_r6_sample_selection.R")
```

---

### Step R1_31 — Freshness audit

**Script:** `code_github/revision1/R1_31_freshness_audit.R`  
**Requires:** `R1_RUN_START` (exported by `run_all.sh`); `run_all.sh`; `code_github/revision1_manifest.csv`; all files in `output/revision1/` and `data/generated/revision1/`.  
**What it does:** Checks that every revision 1 file was written in this run by a registered script from current inputs, and that run_all, manifest and code agree.

**Output:** `R1_31_freshness_audit_files.csv`, `R1_31_freshness_audit_inputs.csv`, `R1_31_freshness_audit_registry.csv`, `R1_31_freshness_audit_original_reads.csv`, `R1_31_freshness_audit_trim_refs.csv`

### Step R1_32 — Output inventory

**Script:** `code_github/revision1/R1_32_output_inventory.R`  
**Requires:** `R1_31_freshness_audit_files.csv`; `manuscript/submission/submission_rev01/`.  
**What it does:** Classifies every revision 1 output and maps each submitted figure and table to its current equivalent.

**Output:** `R1_32_output_inventory.csv`, `R1_32_submitted_reference_inventory.csv`

### Step R1_33 — Evidence package

**Script:** `code_github/revision1/R1_33_evidence_package.R`  
**Requires:** R1_31 and R1_32 outputs; the revision 1 CSVs it summarizes; `manuscript/submission/submission_rev01/`; `pdflatex`.  
**What it does:** Builds the cleanup, figure/table, results and evidence summary from saved outputs with stopifnot checks and a test compile of the submitted .tex.

**Output:** `R1_33_evidence_package.md`, `R1_33_figure_table_package.csv`

### Step R1_26 — Letter audit check

**Script:** `code_github/revision1/R1_26_letter_audit_check.R`  
**Requires:** `R1_00_helpers.R`; the response letter `reviewer_responses_references_formatted.docx`; outputs of R1_02, R1_03, R1_05, R1_08, R1_09, R1_10, R1_12, R1_15, R1_21, R1_22, R1_25, R1_30, R1_34 and 08e.  
**What it does:** Checks every number in the response letter, in letter order, against the saved revision 1 outputs rounded to the letter's printed precision; no model is fitted.

**Output:** `R1_26_letter_audit_check.csv`

**Run:**
```r
source("code_github/revision1/R1_26_letter_audit_check.R")
```

---

### Step R1_rerun_03 — Green-space distribution figures (Figures S4b, S4c)

**Script:** `code_github/revision1/R1_rerun_03_green_space_distributions.R`  
**Requires:** `ndvi_{la,nyc}_census_tract.rds`, `cs_access_euclidean_{la,nyc}.rds` (Step 3).  
**What it does:** Plots the tract NDVI and distance distributions with the Step 3 figure code.

**Output:** `green_space_ndvi_distribution.png`, `green_space_distance_distribution.png`

**Run:**
```r
source("code_github/revision1/R1_rerun_03_green_space_distributions.R")
```

---

### Step R1_rerun_04 — Building density over the whole tract

**Script:** `code_github/revision1/R1_rerun_04_prep_building_density.R`  
**Requires:** Heris et al. building rasters (or `R1_BUILDINGS_DIR`); `ses_ice_{la,nyc}.rds` (Step 1).  
**What it does:** Step 4 without the city boundary mask: building footprint area within the whole tract / tract area.

**Output:** `data/generated/revision1/building_dens_{la,nyc}.rds`

**Run:**
```r
source("code_github/revision1/R1_rerun_04_prep_building_density.R")
```

---

### Step R1_rerun_05 — Modeling dataset and NDVI and proximity models

**Script:** `code_github/revision1/R1_rerun_05_models_linear.R`  
**Requires:** `data_models.rds` (Step 5); R1_rerun_04 outputs.  
**What it does:** Step 5 with the R1_rerun_04 building density (all other columns unchanged, `outlier_flag` kept but unused; stops if the ICE quintiles are not per-city quintiles of all tracts); crude models fitted on the tracts of the adjusted models.

**Output:** `data/generated/revision1/data_models.rds`, `data/generated/revision1/{ndvi,greenspace}_model_objects_city_{adjusted,crude}_linear.rds`

**Run:**
```r
source("code_github/revision1/R1_rerun_05_models_linear.R")
```

---

### Step R1_rerun_06 — Green-space CBG flags with the 400 m² polygon filter

**Script:** `code_github/revision1/R1_rerun_06_prep_neighbor_visits_annual_average.R`  
**Requires:** `padus_ar.shp` (or `R1_PADUS_AR`); TIGER 2019 block groups; `krieger_ice_{la,nyc}.rds`.  
**What it does:** Step 6 green-space CBG flags from PAD-US AR polygons >400 m²; the NH dataset is built from them by R1_29e.

**Output:** `data/generated/revision1/nh_cbg_has_greenspace_2019.rds`, `data/generated/revision1/padus_ar_min400m2_study_area.rds`

**Run:**
```r
source("code_github/revision1/R1_rerun_06_prep_neighbor_visits_annual_average.R")
```

---

### Steps R1_rerun_07 to R1_rerun_08l — Steps 7-8 on the revision 1 neighboring-home dataset

**Requires:** Step 1-5 files (`data/generated/`); R1_rerun_05 and R1_rerun_06 outputs and the primary NH dataset (R1_29e) in `data/generated/revision1/`.  
**What it does:** Each script is its Step 7-8 original reading and writing the `revision1/` folders; changes beyond the folder header are listed below.

| Script | Original step | Change |
|---|---|---|
| `R1_rerun_07_models_neighbor_visits_annual_average.R` | 7 | Full CSI range; no share plots |
| `R1_rerun_07b_generate_nh_ice_q1_q5_figure.R` | 7b | Plots the saved NH ICE Q1/Q5 models (R1_rerun_07) for Fig 4; no refit |
| `R1_rerun_07c_generate_linear_ice_outl_figures.R` | 7c | Full CSI range |
| `R1_rerun_07d_generate_figure1_maps.R` | 7d | Neighboring-home panel labelled "Neighboring-home visits" (the mapped variable is the count); maps only the `data_models.rds` study tracts; ICE map shows within-city decile ranks (D1–D10) with one shared legend |
| `R1_rerun_07e_regenerate_manuscript_figures.R` | 7e | No share plot |
| `R1_rerun_08a_table1_outcome_descriptives_neighbor_visits.R` | 8a | — |
| `R1_rerun_08b1_diagnose_nh_exclusion_reason.R` | 8b1 | Reads the CBG green-space flags saved by R1_rerun_06 and the acs2019 CBG file (R1_29c) |
| `R1_rerun_08b2_generate_supp_table_nh_missingness.R` | 8b2 | Columns labeled ineligible and eligible tracts; missing-ICE footnote counts from the data; stops if exclusion reasons do not sum to the ineligible N or final n differs from the saved NH model; population density labelled per km² |
| `R1_rerun_08c_extract_numeric_results.R` | 8c | CSI quartiles and covariate means from the saved full-range primary models' own rows; crude-model contrasts at the same quartiles (`numeric_results_quartile_contrasts_crude.csv`) |
| `R1_rerun_08c2_generate_supp_table_s2_per_iqr.R` | 8c2 | Label `tab:supp_contrasts`; caption states city- and outcome-specific CSI quartiles |
| `R1_rerun_08e_extract_tract_area_by_city.R` | 8e | Tracts restricted to the 3,295 study tracts in `data/generated/revision1/data_models.rds` |
| `R1_rerun_08g_generate_nh_distribution_figure.R` | 8g | — |
| `R1_rerun_08h_extract_ice_{ndvi,distance,nh}_quartile_contrasts.R` | 8h | N, quartiles and covariate means from the saved ICE Q1/Q5 models' own rows; NH contrast column `rr` |
| `R1_rerun_08i_extract_ice_effect_modification_contrasts.R` | 8i | CSI quartiles read from the 8c output (Table S2) |
| `R1_rerun_08j_extract_ice_effect_modification_difference_contrasts.R` | 8j | Q5-vs-Q1 contrast from the saved ICE Q1/Q5 models with both strata at the city primary-model CSI Q25/Q75 (8c output); adds p-value; writes `supp_table_ice_q1_q5.tex` |
| `R1_rerun_08k_extract_manuscript_misc_counts.R` | 8k | Retained counts are `nobs()` of the saved full-range primary models; denominators from the data; population totals from ACS tract `popn` (`acs_ses.rds`) |
| `R1_rerun_08l_inspect_table2_missingness.R` | 8l | — |

**Output:** the original file names, in `data/generated/revision1/` and `output/revision1/`.

**Run:** raw inputs outside `data/raw/` are passed as environment variables: `R1_BUILDINGS_DIR` (R1_rerun_04, R1_11), `R1_CITY_BOUNDARIES` (R1_11), `R1_PADUS_AR` (R1_rerun_06), `R1_NEIGH_LA` and `R1_NEIGH_NYC` (R1_13).
```sh
sh code_github/revision1/run_all.sh
```


### Revised manuscript figures and tables

Each file is copied unchanged from `output/revision1/` to `rev1/figs/` or `rev1/tables/`.

| Revised manuscript | File (`output/revision1/`) | Script |
|---|---|---|
| Figure 1 | `figure1_nh_csi_maps.png` | `R1_rerun_07d_generate_figure1_maps.R` |
| Figure 2 | `models_result_neighbor_visit_annual_avg_primary_adjusted_2019_full_year.png` | `R1_rerun_07e_regenerate_manuscript_figures.R` |
| Figure 3 | `models_result_ndvi_proximity_primary.png` | `R1_rerun_07e_regenerate_manuscript_figures.R` |
| Figure 4 | `models_result_ice_q1_q5_combined.png` | `R1_rerun_07e_regenerate_manuscript_figures.R` |
| Table 1 | `table1_descriptives_2019_full_year.tex` | `R1_rerun_08a_table1_outcome_descriptives_neighbor_visits.R` |
| Supplementary Table S1 | `supp_table_nh_missingness.tex` | `R1_rerun_08b2_generate_supp_table_nh_missingness.R` |
| Supplementary Table S2 | `supp_table_s2_per_iqr.tex` | `R1_rerun_08c2_generate_supp_table_s2_per_iqr.R` |
| Supplementary Table S3 | `supp_table_sample_selection.tex` | `R1_34_table_r6_sample_selection.R` |
| Supplementary Table S4 | `supp_table_spline.tex` | `R1_03_smooth_stats_linearity.R` |
| Supplementary Table S5 | `supp_table_presence_coverage.tex` | `R1_16_r35_park_presence.R` |
| Supplementary Table S6 | `supp_table_influence.tex` | `R1_18_r39_influence.R` |
| Supplementary Table S7 | `supp_table_zero_distance.tex` | `R1_22_distance_zero_audit.R` |
| Supplementary Table S8 | `supp_table_spatial.tex` | `R1_30_spatial_basis_check.R` |
| Supplementary Table S9 | `supp_table_landuse.tex` | `R1_10_dag_adjustment_sets.R` |
| Supplementary Table S10 | `supp_table_ice_q1_q5.tex` | `R1_rerun_08j_extract_ice_effect_modification_difference_contrasts.R` |
| Supplementary Figure S1 | `R1_09_csi_loadings.png` | `R1_09_csi_loadings.R` |
| Supplementary Figure S2 | `R1_10_dag.png` | `R1_10_dag_adjustment_sets.R` |
| Supplementary Figure S3 | `supp_map_ice_inc.png`, `supp_map_ice_q1_q5.png` | `R1_rerun_07d_generate_figure1_maps.R` |
| Supplementary Figure S4 | `nh_visits_distribution.png`, `green_space_ndvi_distribution.png`, `green_space_distance_distribution.png` | `R1_rerun_08g_generate_nh_distribution_figure.R` (a); `R1_rerun_03_green_space_distributions.R` (b, c) |
| Supplementary Figure S5 | `models_result_neighbor_visit_annual_avg_primary_crude_2019_full_year.png`, `models_result_ndvi_proximity_crude.png` | `R1_rerun_07e_regenerate_manuscript_figures.R` |
| Supplementary Figure S6 | `R1_05_csi_contrast_by_ice_panel.png` | `R1_05_ice_interaction.R` |

---

## R packages required

```r
# Core analysis
install.packages(c(
  "mgcv",        # GAMs — all model fitting
  "gratia",      # smooth extraction, model diagnostics
  "patchwork",   # composite multi-panel figures
  "tidycensus",  # ACS data download
  "ndi",         # krieger() ICE index computation
  "sf",          # spatial operations
  "tigris"       # TIGER CBG geometries (06_prep_neighbor_visits_annual_average.R)
))

# Data wrangling
install.packages(c("dplyr", "tidyr", "readr", "stringr", "data.table"))

# Visualization
install.packages(c("ggplot2", "GGally", "tmap", "mapview"))

# First revision (code_github/revision1/)
install.packages(c("dagitty", "ggdag", "ggraph", "pcpr", "psych", "spdep", "terra",
                   "cowplot", "RColorBrewer", "tibble", "here"))
```
