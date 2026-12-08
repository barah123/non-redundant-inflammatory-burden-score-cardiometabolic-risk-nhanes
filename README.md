# Corrected inflammatory burden score and cardiometabolic risk in NHANES

Analysis code and manuscript for:

**Dietary inflammatory potential and a corrected systemic inflammatory burden score in relation to cardiometabolic risk in US adults: a survey-weighted analysis of NHANES 2015-2023**

This repository is referenced in the manuscript's Data Availability statement. It contains the R analysis pipeline, the final manuscript, and the figures and supplementary tables cited in the text. It does not contain any NHANES data; all data are downloaded on demand from public sources by the scripts themselves.

## Data source

All data are public and produced by the Centers for Disease Control and Prevention (CDC), National Center for Health Statistics (NCHS), National Health and Nutrition Examination Survey (NHANES). These are US government works in the public domain.

The scripts in this repository read NHANES Parquet files from a public mirror (`jamesjiadazhan/NHANES` on Hugging Face), itself derived from the original CDC XPT files at https://wwwn.cdc.gov/nchs/nhanes/. Dietary indices (DII, HEI-2020, AHEI) were computed with the `dietaryindex` R package (Zhan et al., 2024, MIT license). The Food Patterns Equivalents Database (FPED) underlying those indices is produced by the USDA Agricultural Research Service, Food Surveys Research Group, and is also in the public domain.

No raw or processed data files are included in this repository. Running `R/01_data_extraction.R` downloads the required files to a local `data_raw/` folder (not tracked here).

## Reproducing the analysis

Scripts are numbered in the order they were originally written. The analysis went through a revision cycle after an external review identified a methodological problem (see below), so **the scripts actually used for the final manuscript are not simply 00 through 24 in order**. The table below lists the final pipeline.

### Final pipeline (produces the manuscript's reported results)

| Script | Purpose |
|---|---|
| `00_config.R` | Cycle definitions, file paths, hsCRP bridging equations (sourced by every other script) |
| `01_data_extraction.R` | Downloads raw NHANES Parquet files for the 2015-2016, 2017-March 2020, and 2021-2023 cycles |
| `02_data_harmonization.R` | Builds the pooled analytic sample: DII filtering, hsCRP bridging, BP/PA harmonization across cycle protocol changes, survey weight construction |
| `03_quality_control.R` | Sample-size funnel and missingness checks |
| `06_survey_models.R` | Aim 1: survey-weighted DII/HEI-2020/AHEI models vs. log(hsCRP) (Table 3) |
| `10_nonlinear_interaction.R` | Nonlinearity (spline) and effect-modification tests (Table 4) |
| `19_revision_pca_raw.R` | **Corrected** weighted PCA on raw CBC counts + hsCRP (not the ratio indices), plus clustering robustness checks (BIC, k-means, spherical-covariance, bootstrap adjusted Rand index) |
| `19b_export_phenotype_scores.R` | Fast re-export of the corrected PC scores and 2-group exploratory phenotype for downstream scripts |
| `20_revision_incremental_value.R` | Tests whether PC1 (and the exploratory group) add information beyond hsCRP alone, for all 8 outcomes, with and without BMI adjustment (Table 5) |
| `22_revision_cycle_effects.R` | Cycle as covariate, DII-by-cycle interaction, per-cycle estimates, unbridged-hsCRP sensitivity |
| `23_revision_small_fixes.R` | Sample-flow table; sex-specific DII effect with percent-change framing |
| `24_revision_medication_disease.R` | Diagnosed-disease and medication-use sensitivity analysis (includes the self-reported diabetes/CVD/cancer and antidiabetic/cholesterol-medication flags used for all 3 cycles, and the precise statin/corticosteroid flags available for 2015-2016 and 2017-March 2020 only) |
| `11_robustness.R` | hsCRP>10 mg/L exclusion, two-day DII recall, multiple imputation sensitivity analyses (Table S1) |
| `12_theme_publication.R` | Shared ggplot2 theme, palette, and figure export helper (sourced by every figure script) |
| `13_figure_correlation_heatmap.R` | Fig 2 |
| `14_figure_dose_response.R` | Fig 1 |
| `15_figure_phenotype_pca.R` | Fig 3 |
| `16_figure_aim3_forest.R` | Fig 4 |

### Superseded scripts (kept for provenance, not used in the final manuscript)

An external methodological review identified that the original phenotyping approach used four CBC-derived ratio indices (NLR, PLR, MLR, SII) as principal component inputs. These ratios share components with each other by construction (they are all built from the same neutrophil, lymphocyte, monocyte, and platelet counts), which produced an apparent two-axis structure that was partly a mathematical artifact rather than independent biology. `19_revision_pca_raw.R` redoes the analysis on the raw CBC counts instead, and finds a single dominant axis. The scripts below reflect the original, superseded approach:

- `07_biomarker_phenotyping.R` (superseded by `19_revision_pca_raw.R`)
- `08_phenotype_clustering.R` (superseded by `19_revision_pca_raw.R` / `19b_export_phenotype_scores.R`)
- `09_outcome_models.R` (superseded by `20_revision_incremental_value.R`)
- `17_additional_robustness.R` (day-1 vs. two-day recall and FDR-family logic folded into the final write-up; superseded in part by `20`/`22`/`24`)
- `18_manuscript_tables.R` (generated the original Table 1-5/S1 CSVs and a standalone Word table document under the superseded 4-phenotype analysis; not reflective of the final manuscript, which embeds the current tables directly)

## Reporting

The manuscript applies the Benjamini-Hochberg false discovery rate procedure within four pre-specified test families (see Methods). All survey-weighted analyses use the `survey` R package with primary sampling units and strata nested within NHANES cycle.

## Software

R 4.6.0. Packages: arrow, duckdb, dplyr, tidyr, survey, splines, mclust, psych, mice, ggplot2, patchwork, ggrepel, broom, flextable, officer.

## License

Code in this repository is released under the MIT license (see LICENSE). NHANES data are US government public domain works and are not redistributed here.
