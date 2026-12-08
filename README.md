# Blood count-based inflammatory burden beyond C-reactive protein in NHANES

Analysis code and manuscript for:

**Diet, cardiometabolic risk, and blood count-based inflammatory burden beyond C-reactive protein in US adults: a survey-weighted analysis of NHANES 2015-2023**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24980507.svg)](https://doi.org/10.5281/zenodo.24980507)

The `v1.0.0` release is archived on Zenodo at the DOI above; cite that version for reproducibility.

This repository is referenced in the manuscript's Data Availability statement. It contains the R analysis pipeline and the figures and supplementary tables cited in the text. It does not contain any NHANES data; all data are downloaded on demand from public sources by the scripts themselves.

## Data source

All data are public and produced by the Centers for Disease Control and Prevention (CDC), National Center for Health Statistics (NCHS), National Health and Nutrition Examination Survey (NHANES). These are US government works in the public domain, available directly at https://wwwn.cdc.gov/nchs/nhanes/.

The scripts in this repository read NHANES Parquet files from a public mirror (`jamesjiadazhan/NHANES` on Hugging Face) of those same CDC files, for computational convenience. Dietary indices (DII, HEI-2020, AHEI) were computed with the `dietaryindex` R package (Zhan et al., 2024, MIT license). The Food Patterns Equivalents Database (FPED) underlying those indices is produced by the USDA Agricultural Research Service, Food Surveys Research Group, and is also in the public domain.

No raw or processed data files are included in this repository. Running `R/01_data_extraction.R` downloads the required files to a local `data_raw/` folder (not tracked here).

## Reproducing the analysis

Scripts are numbered in the order they were originally written, and the pipeline was extended twice during methods development, so **the scripts used for the final manuscript are not simply 00 through 26 in order**. The table below lists the final pipeline.

### Final pipeline (produces the manuscript's reported results)

| Script | Purpose |
|---|---|
| `00_config.R` | Cycle definitions, file paths, hsCRP bridging equations (sourced by every other script) |
| `01_data_extraction.R` | Downloads raw NHANES Parquet files for the 2015-2016, 2017-March 2020, and 2021-2023 cycles |
| `02_data_harmonization.R` | Builds the pooled analytic sample: DII filtering, hsCRP bridging, BP/PA harmonization across cycle protocol changes, survey weight construction |
| `03_quality_control.R` | Sample-size funnel and missingness checks |
| `06_survey_models.R` | Aim 1: survey-weighted DII/HEI-2020/AHEI models vs. log(hsCRP) (Table 3) |
| `10_nonlinear_interaction.R` | Nonlinearity (spline) and effect-modification tests (Table 4) |
| `25_revision_pca_no_wbc.R` | Weighted PCA on hsCRP + the 4 absolute CBC differential counts (neutrophils, lymphocytes, monocytes, platelets), excluding total white blood cell count because it is itself approximately the sum of those counts; sign-oriented so higher PC1 = higher burden; Gaussian mixture clustering robustness check; head-to-head incremental-value comparison of PC1 vs. NLR, SII, and total white blood cell count (Table 6) |
| `26_revision_final_pc1_models.R` | Final PC1 outcome models, with and without BMI adjustment (Table 5, S3 Table), descriptive breakdown of the exploratory 2-group split (S2 Table), and a k-means vs. Gaussian-mixture stability check |
| `22_revision_cycle_effects.R` | Cycle as covariate, DII-by-cycle interaction, per-cycle estimates, unbridged-hsCRP sensitivity |
| `23_revision_small_fixes.R` | Sample-flow table; sex-specific DII effect with percent-change framing |
| `24_revision_medication_disease.R` | Diagnosed-disease and medication-use sensitivity analysis (includes the self-reported diabetes/CVD/cancer and antidiabetic/cholesterol-medication flags used for all 3 cycles, and the precise statin/corticosteroid flags available for 2015-2016 and 2017-March 2020 only) |
| `11_robustness.R` | hsCRP>10 mg/L exclusion, two-day DII recall, multiple imputation sensitivity analyses (S1 Table) |
| `12_theme_publication.R` | Shared ggplot2 theme, palette, and figure export helper (sourced by every figure script) |
| `13_figure_correlation_heatmap.R` | Fig 2 |
| `14_figure_dose_response.R` | Fig 1 |
| `15_figure_phenotype_pca.R` | S1 Fig |
| `16_figure_aim3_forest.R` | Fig 3 |

### Superseded scripts (kept for provenance, not used in the final manuscript)

The phenotyping and incremental-value analysis went through two rounds of methods development. The original approach used four CBC-derived ratio indices (NLR, PLR, MLR, SII) as principal component inputs; these share components with each other by construction, which produced an apparent two-axis structure that was partly a mathematical artifact rather than independent biology. A first pass moved to the raw CBC counts, including total white blood cell count, and still found this coupling problem one level removed, since total white blood cell count is itself approximately the sum of the differential counts. `25_revision_pca_no_wbc.R` and `26_revision_final_pc1_models.R` use hsCRP and the four differential counts only, which is the version reported in the manuscript. The scripts below reflect earlier, superseded approaches:

- `07_biomarker_phenotyping.R`, `08_phenotype_clustering.R`, `09_outcome_models.R` (ratio-index PCA; superseded by `25_revision_pca_no_wbc.R` and `26_revision_final_pc1_models.R`)
- `19_revision_pca_raw.R`, `19b_export_phenotype_scores.R`, `20_revision_incremental_value.R` (raw-CBC PCA including total white blood cell count; superseded by `25_revision_pca_no_wbc.R` and `26_revision_final_pc1_models.R`)
- `17_additional_robustness.R` (day-1 vs. two-day recall and FDR-family logic folded into the final write-up)
- `18_manuscript_tables.R` (generated early CSV/Word table drafts under a superseded phenotyping approach; not reflective of the final manuscript, which embeds the current tables directly)

## Reporting

The manuscript applies the Benjamini-Hochberg false discovery rate procedure within separate pre-specified test families (see Methods): the Aim 1 primary exposure tests, the Aim 1 nonlinearity/effect-modification tests, the Table 5 PC1-outcome tests, and the head-to-head comparison (Table 6), corrected separately per marker. The exploratory 2-group inflammatory split (S1 Fig, S2 Table) is reported descriptively only; no outcome models or confirmatory tests were fit to it, since it agreed poorly with k-means clustering on the same scores (adjusted Rand index 0). A completed STROBE checklist for this cross-sectional study accompanies the manuscript submission (not included in this repository). All survey-weighted analyses use the `survey` R package with primary sampling units and strata nested within NHANES cycle.

## Software

R 4.6.0. Packages: arrow, duckdb, dplyr, tidyr, survey, splines, mclust, psych, mice, ggplot2, patchwork, ggrepel, broom, flextable, officer.

## License

Code in this repository is released under the MIT license (see LICENSE). NHANES data are US government public domain works and are not redistributed here.
