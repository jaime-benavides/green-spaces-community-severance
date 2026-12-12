#!/bin/sh
# Runs the first revision in order. Run from the repository root.
# Reads the Step 1-5 files in data/generated/; writes to data/generated/revision1/
# and output/revision1/.
# R1_rerun_04 and R1_11 need the building rasters in data/raw/geometry/buildings/
# or R1_BUILDINGS_DIR set; R1_11 also needs CityBoundaries.shp in
# data/raw/demography/500Cities_City_11082016/ or R1_CITY_BOUNDARIES set.
# R1_29c-e build the primary NH dataset (read by R1_rerun_07 onward) after R1_rerun_06.
# R1_rerun_06 needs padus_ar.shp in data/raw/green_infrastructure/ or R1_PADUS_AR set.
# R1_34 needs NDVI_US_MajorCities_Tracts_2000_2010_2019.csv in data/raw/green_infrastructure/ or R1_NDVI_RAW set.
# R1_13 needs the 05 neighbourhood shapefiles in data/raw/demography/ or R1_NEIGH_LA and R1_NEIGH_NYC set.
set -e
# R1_31 (freshness audit) checks files against the start time of this run.
export R1_RUN_START="${R1_RUN_START:-$(date '+%Y-%m-%d %H:%M:%S')}"
for s in R1_rerun_03_green_space_distributions \
         R1_rerun_04_prep_building_density \
         R1_rerun_05_models_linear \
         R1_rerun_06_prep_neighbor_visits_annual_average \
         R1_29c_nh_cbg_bg2010_build R1_29d_nh_models_bg2010 R1_29e_nh_offset_noself \
         R1_27_nh_self_origin_check \
         R1_rerun_07_models_neighbor_visits_annual_average \
         R1_rerun_07b_generate_nh_ice_q1_q5_figure \
         R1_rerun_07c_generate_linear_ice_outl_figures \
         R1_rerun_07d_generate_figure1_maps \
         R1_rerun_07e_regenerate_manuscript_figures \
         R1_rerun_08a_table1_outcome_descriptives_neighbor_visits \
         R1_rerun_08b1_diagnose_nh_exclusion_reason \
         R1_rerun_08b2_generate_supp_table_nh_missingness \
         R1_rerun_08c_extract_numeric_results \
         R1_rerun_08c2_generate_supp_table_s2_per_iqr \
         R1_rerun_08e_extract_tract_area_by_city \
         R1_rerun_08g_generate_nh_distribution_figure \
         R1_rerun_08h_extract_ice_ndvi_quartile_contrasts \
         R1_rerun_08h_extract_ice_distance_quartile_contrasts \
         R1_rerun_08h_extract_ice_nh_quartile_contrasts \
         R1_rerun_08i_extract_ice_effect_modification_contrasts \
         R1_rerun_08j_extract_ice_effect_modification_difference_contrasts \
         R1_rerun_08k_extract_manuscript_misc_counts \
         R1_rerun_08l_inspect_table2_missingness \
         R1_01_sample_flow_audit R1_03_smooth_stats_linearity \
         R1_05_ice_interaction R1_06_distance_zero_sensitivity \
         R1_07_nh_zero_check R1_08_park_share_diagnostic R1_09_csi_loadings R1_10_dag_adjustment_sets \
         R1_11_building_density_zero_diagnostic R1_22_distance_zero_audit R1_25_nh_distribution_diagnostics R1_02_full_range_influence R1_12_r314_sample_reconciliation R1_13_r314_tract_provenance R1_14_r410_outlier_counts R1_15_r13_nh_eligibility_ice R1_16_r35_park_presence R1_17_r42_exposure_assignment R1_18_r39_influence R1_20_r37_spline_diagnostics R1_21_ice_effect_modification R1_29g_nh_population_offset_bg2010 R1_29h_nh_origin_decomposition R1_29f_nh_audit R1_30_spatial_basis_check R1_24_csi_quartile_consistency R1_34_table_r6_sample_selection R1_31_freshness_audit R1_32_output_inventory R1_33_evidence_package R1_26_letter_audit_check; do
  # Local audit scripts (not included in the public repository) are skipped when absent.
  case $s in R1_26_*|R1_29f_*|R1_31_*|R1_32_*|R1_33_*) [ -f code_github/revision1/$s.R ] || continue ;; esac
  echo "==== $s"
  Rscript code_github/revision1/$s.R || { echo "FAILED: $s"; exit 1; }
done
