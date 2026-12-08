Dietary inflammatory potential and a non-redundant systemic inflammatory burden score in relation to cardiometabolic risk in US adults: a survey-weighted analysis of NHANES 2015-2023

Short title: Dietary inflammation and inflammatory burden in NHANES

[Author Name]^1^

^1^ [Department], George Washington University, Washington, DC, USA

\* Corresponding author

Email: p.appiah@gwmail.gwu.edu

# Abstract

C-reactive protein is the most common marker used to study diet and systemic inflammation, but a single marker may miss other dimensions of the inflammatory response. The complete blood count can capture some of these dimensions, though the ratio indices commonly used for this purpose, such as the neutrophil-to-lymphocyte ratio, share common components with each other and can create structure that is partly mathematical rather than biological. We examined the association between dietary inflammatory potential and systemic inflammation, derived a non-redundant measure of inflammatory burden from high-sensitivity C-reactive protein (hsCRP) and the raw complete blood count, and tested whether this measure adds information beyond hsCRP alone for cardiometabolic outcomes. We pooled three National Health and Nutrition Examination Survey (NHANES) cycles with hsCRP data, covering 2015-2016, 2017-March 2020, and 2021-2023 (n = 16,319 adults). hsCRP was bridged across three assay changes using published Centers for Disease Control and Prevention equations. In fully adjusted, survey-weighted models, a one standard deviation increase in the Dietary Inflammatory Index (DII) was associated with 9.9% higher hsCRP (95% confidence interval [CI] 7.1% to 12.8%, p less than 0.001), with a stronger association in men (14.0%, 95% CI 10.1% to 18.0%) than in women (3.3%, 95% CI -0.6% to 7.4%). This association was linear and was robust to survey cycle, assay bridging, dietary recall method, and the exclusion of participants with diagnosed diabetes, cardiovascular disease, or cancer, or taking antidiabetic or cholesterol-lowering medication. A weighted principal component analysis of hsCRP and the raw complete blood count, rather than the ratio indices, identified a single dominant component that explained 49.5% of variance, consistent with one general inflammatory-burden axis rather than two independent dimensions. This component added statistically significant information beyond hsCRP alone for all eight cardiometabolic outcomes tested, spanning glycemic, lipid, blood pressure, and anthropometric measures, with every q value below 0.05 after false discovery rate correction. An exploratory two-group split on this component also differed across most outcomes and was reasonably stable under bootstrap resampling, though it agreed poorly with alternative clustering algorithms applied to the same scores, and it was only partly explained by diagnosed disease and medication use. These results support using a non-redundant inflammatory burden score, rather than hsCRP alone or ratio-based composite indices, when studying diet and systemic inflammation in population data.

Keywords: Dietary Inflammatory Index, C-reactive protein, inflammatory burden, NHANES, cardiometabolic risk, complete blood count, principal component analysis

# Introduction

Chronic low-grade inflammation contributes to the development of type 2 diabetes, dyslipidemia, hypertension, and cardiovascular disease [1], and diet is one of the main modifiable drivers of this inflammatory state. The Dietary Inflammatory Index (DII) scores a person's diet on its potential to raise or lower circulating inflammatory markers, based on a structured review of the nutrition literature [2]. Diet quality indices such as the Healthy Eating Index-2020 (HEI-2020) and the Alternate Healthy Eating Index (AHEI) were built for a different purpose, to capture adherence to dietary guidelines or to patterns associated with chronic disease prevention, yet they also correlate with inflammatory markers because many of the same foods appear in both frameworks [3,4].

Most studies linking diet to inflammation rely on a single biomarker, C-reactive protein (CRP) or its high-sensitivity assay (hsCRP). A recent meta-analysis of 13 cross-sectional studies found that the most pro-inflammatory DII category had 25% higher odds of elevated CRP than the most anti-inflammatory category [5]. CRP is a useful marker, but it reflects only the hepatic acute-phase response, while the complete blood count (CBC) provides additional information about the immune and hematologic system more broadly. Ratio indices derived from the CBC are increasingly studied alongside hsCRP in general population research, including the neutrophil-to-lymphocyte ratio (NLR), the platelet-to-lymphocyte ratio (PLR), the monocyte-to-lymphocyte ratio (MLR), and the systemic immune-inflammation index (SII, platelets multiplied by neutrophils and divided by lymphocytes), all of which were developed mainly in oncology [6]. These ratios share components with each other by construction, since NLR, PLR, and MLR all have lymphocytes in the denominator, and SII is built from the same neutrophil, platelet, and lymphocyte counts used in NLR and PLR. Any correlation structure built from these ratios will partly reflect this shared construction rather than shared biology alone.

A single inflammatory biomarker, or a set of biomarkers with built-in mathematical coupling, risks describing the wrong number of dimensions of risk in a population. The underlying structure of CBC-based inflammation needs to be separated from this kind of coupling before two further questions can be answered with confidence: does a non-redundant summary of that structure add information beyond hsCRP, and do a small number of data-driven groups built on that summary relate meaningfully to cardiometabolic health? These two questions, taken together, motivate the design and the central aims of the present study.

We analyzed the 2015-2023 cycles of the National Health and Nutrition Examination Survey (NHANES), a nationally representative survey of the United States civilian population, restricting the primary analysis to cycles with hsCRP measurement. A lower-sensitivity CRP assay was used before 2015, and CRP was not measured at all from 2011 through 2014, which made this restriction necessary for a coherent biomarker panel, and the study was organized around three specific aims. First, we tested whether dietary inflammatory potential, measured by DII, HEI-2020, and AHEI, was associated with hsCRP, and whether this association was linear and consistent across demographic and lifestyle subgroups. Second, we derived a non-redundant measure of inflammatory burden from hsCRP and the raw CBC, and tested whether it added information beyond hsCRP alone for cardiometabolic outcomes, while also testing, as a secondary and more exploratory step, whether a small number of data-driven groups built on this measure differed in cardiometabolic health. Third, we tested the robustness of these findings to survey cycle, dietary recall method, diagnosed disease, and medication use. We expected a more pro-inflammatory diet to be associated with higher hsCRP, we expected the non-redundant inflammatory-burden measure to carry information beyond hsCRP for cardiometabolic outcomes, and we expected any data-driven subgroups built on this measure to be less stable than the continuous measure itself, since inflammatory biomarkers tend to vary continuously in a population rather than falling into sharply separated groups.

# Materials and methods

## Data source and study population

We used the 2015-2016, 2017-March 2020, and 2021-2023 cycles of NHANES, accessed through a Parquet-format mirror of the public CDC data files (jamesjiadazhan/NHANES, Hugging Face). NHANES uses a complex, multistage probability sample of the US civilian noninstitutionalized population [7]. We restricted the study to these three cycles for two reasons: high-sensitivity CRP was not measured before 2015, and it was also not measured at all in 2011-2012 or 2013-2014. The 2017-March 2020 release is a separate, specially weighted pre-pandemic sample that does not represent the same population as the 2017-2018 release, so we did not combine the two.

Dietary indices, including DII, HEI-2020, and AHEI, were calculated from NHANES 24-hour dietary recall data using the dietaryindex R package [8]. We used the day-1 recall value as the primary exposure for each index, consistent with standard NHANES dietary analysis, and used the two-day average as a sensitivity analysis. Of the 45 food and nutrient parameters in the original DII algorithm, 28 have a corresponding intake variable in the NHANES Food Patterns Equivalents Database and were available for this calculation. The 17 parameters without a matching NHANES variable are mostly individual spices, herbs, and flavonoid subclasses, such as garlic, ginger, turmeric, saffron, and several flavonoid categories, along with trans fat; this limitation of DII calculation from NHANES data has been noted elsewhere for this specific software implementation [9].

Eligible participants were adults aged 20 years or older with a completed day-1 dietary recall and a non-missing DII score, a measured hsCRP value, and complete data on the five CBC components described below. After applying these criteria, the analytic sample included 4,732 participants from 2015-2016, 7,151 from 2017-March 2020, and 4,436 from 2021-2023, for a total analytic sample of 16,319 participants.

## Inflammatory biomarkers

hsCRP (mg/L) and five CBC components, namely white blood cell count, absolute neutrophil count, absolute lymphocyte count, absolute monocyte count, and platelet count, were obtained from the NHANES Laboratory files. We calculated four derived ratios from these components for descriptive purposes, NLR, PLR, MLR, and SII [6], but did not use them as inputs to the dimensionality reduction described below, because they share components with each other and would introduce coupling that is not present in the raw counts (see Statistical analysis).

The hsCRP assay changed instruments twice across the study period: the 2015-2016 cycle used a Beckman Coulter DxC 660i analyzer, the 2017-March 2020 cycle used a Roche Cobas 6000 analyzer, and the 2021-2023 cycle used a Roche Cobas 8000 analyzer. The CDC conducted paired bridging studies for both transitions and published Deming regression equations to place values on a common scale [10,11]. We bridged all hsCRP values onto the Cobas 6000 scale, the instrument used in the largest of the three cycles. For 2015-2016 (DxC 660i), values at or below 23 mg/L were bridged using the published forward equation; the CDC bridging study did not have enough high-range samples to support an adjustment above this value, so values above 23 mg/L were left unadjusted and flagged, affecting 117 of 4,732 participants in that cycle. For 2021-2023 (Cobas 8000), all values were bridged using the published backward equation, which carried no stated range restriction. hsCRP was log-transformed for all regression models, and we repeated the primary model using the unbridged hsCRP values as a sensitivity analysis.

## Cardiometabolic outcomes

Outcomes were glycated hemoglobin (HbA1c), fasting glucose, HDL cholesterol, triglycerides, body mass index (BMI), waist circumference, and systolic and diastolic blood pressure. Fasting glucose and triglycerides were available only in the fasting morning examination subsample and were analyzed using the corresponding fasting examination weight. Blood pressure was measured by different protocols across cycles: the 2015-2016 cycle used an auscultatory device with up to four readings, while the 2017-2020 and 2021-2023 cycles used an oscillometric device with up to three readings. For each participant, we averaged all available non-missing readings into a single systolic and diastolic value, regardless of protocol.

## Covariates

Covariates were age, sex, race and ethnicity, family income-to-poverty ratio, smoking history, physical activity, survey cycle, and BMI. Smoking history was defined as having smoked at least 100 cigarettes in one's lifetime. Physical activity data came from the NHANES Physical Activity Questionnaire, which changed format in 2021-2023 from a four-domain screener covering work, transport, and recreation, to a leisure-time-only instrument with flexible reporting periods. To keep physical activity comparable across all three cycles, we used only the leisure-time, moderate- and vigorous-intensity items, since these were the only items present in every cycle, and calculated weekly metabolic equivalent (MET) minutes using standard MET weights, with moderate activity weighted at 4 METs and vigorous activity at 8 METs. Participants were classified as meeting the World Health Organization guideline if weekly MET-minutes were 600 or higher.

To assess whether diagnosed chronic disease or relevant medication use could explain the study findings, we extracted several additional flags from the NHANES questionnaire files: diagnosed diabetes (self-report), diagnosed cardiovascular disease (self-reported congestive heart failure, coronary heart disease, angina, heart attack, or stroke), diagnosed cancer, antidiabetic medication use, and cholesterol-lowering medication use as a proxy for statin use, since more than 90% of cholesterol-lowering prescriptions in the US adult population are statins. We also extracted a precise statin and systemic corticosteroid flag from the prescription medication file and its linked drug-class lookup table, which could be constructed for 2015-2016 and 2017-March 2020 only. NCHS changed the prescription medication questionnaire for 2021-2023 to a simplified instrument that records only whether any prescription medication was used, along with a banded count of how many, and drug name, and therefore drug class, was not collected in that cycle; this is a documented change in the NCHS data release, not an artifact of our processing.

## Statistical analysis

All analyses accounted for the NHANES complex survey design using the R survey package, with primary sampling units and strata made unique across cycles and nested within cycle. Because the analytic sample combined a day-1 dietary measure with a blood-based measure, we did not use a single default weight for every cycle: we used the day-1 dietary examination weight for 2015-2016 and 2017-March 2020, and the dedicated phlebotomy weight for 2021-2023, the cycle in which blood collection moved to a separate subsample with its own weight. Cycle-specific weights were scaled by the proportion of total surveyed time that each cycle represented before pooling, which was 2 of 7.2 years for 2015-2016, 3.2 of 7.2 years for 2017-March 2020 (a release spanning August 2017 through March 2020), and 2 of 7.2 years for 2021-2023 (August 2021 through August 2023).

For Aim 1, we fit a sequence of four survey-weighted linear regression models for each of the three exposures (DII, HEI-2020, AHEI) against log hsCRP: model 1 adjusted for age and sex, model 2 added race and ethnicity and income-to-poverty ratio, model 3 added smoking history, and model 4 added physical activity and BMI. As an additional check on model 4, we refit it with survey cycle added as a covariate, fit a model with a DII-by-cycle interaction term to test whether the association differed across the three cycles and their assay changes, and estimated the model separately within each cycle. We tested nonlinearity by comparing a four-degree-of-freedom restricted cubic spline model for DII against the linear model, using a design-based likelihood ratio test appropriate for survey data, and we tested effect modification by sex, age group, BMI category, and physical activity using interaction terms and design-based Wald tests.

For Aim 2, we standardized hsCRP and the five raw CBC measures, namely white blood cell count and the four absolute differential counts, using the survey-weighted mean and standard deviation after log-transformation. We did not include NLR, PLR, MLR, or SII as inputs, since these ratios are constructed from the same underlying counts and would produce correlation structure driven partly by shared components rather than independent biological variation alone. We computed the survey-weighted correlation matrix of the six raw measures and its eigen-decomposition, retaining components using both the Kaiser criterion (eigenvalue above 1) and parallel analysis, and report both. As a robustness check, we repeated this procedure on a reduced, non-overlapping ratio set, namely hsCRP, NLR, PLR, and MLR, dropping SII and white blood cell count, to confirm that the dimensionality finding held regardless of which raw-versus-ratio inputs were chosen.

We tested whether the retained principal component score added information beyond hsCRP alone for each cardiometabolic outcome, using nested survey-weighted regression models that included hsCRP alone, hsCRP plus the component, and hsCRP plus an exploratory group variable described below, with design-based Wald tests for the added terms. We report the weighted pseudo-R-squared for each nested model, calculated as one minus the ratio of weighted residual to weighted total sum of squares. This full set of eight outcomes, each tested for the component and for the exploratory group variable, was treated as a single pre-specified family of 16 tests for false discovery rate correction.

As a secondary, exploratory step, we fit a Gaussian mixture model to the retained principal component scores, selecting the number of components by Bayesian Information Criterion (BIC) across two to six components. Twelve participants with a white blood cell count above 20 x 10^3 cells/uL, a level of marked leukocytosis well outside the range expected from diet-related inflammation, were excluded from this clustering step only; inspection showed internally consistent differential counts in these cases, consistent with a hematologic condition rather than a data error. We assessed the stability of this group solution in three ways: by comparing the Bayesian-Information-Criterion-preferred solution against a spherical-covariance-only model and against k-means clustering, by computing the adjusted Rand index [12] between these methods, and by computing the adjusted Rand index between the original solution and 50 bootstrap resamples at each candidate number of groups.

For Aim 3, we fit survey-weighted regression models for each cardiometabolic outcome against both the continuous principal component score and, separately, the exploratory group variable from the Gaussian mixture model, using the larger, lower-burden group as the reference. Models adjusted for age, sex, race and ethnicity, income-to-poverty ratio, smoking history, physical activity, and survey cycle, and we report these models with and without additional adjustment for BMI, since BMI may act as a mediator rather than only a confounder of the association between inflammatory burden and several of these outcomes; BMI was not included as a covariate when BMI or waist circumference was itself the outcome.

We applied the Benjamini-Hochberg false discovery rate procedure [13] separately within four pre-specified families of tests: the three Aim 1 primary exposure tests, the five Aim 1 nonlinearity and effect-modification tests, the 16 incremental-value tests described above, and the 24 Aim 3 phenotype-by-outcome tests for the exploratory group variable. We did not pool these into one correction, because they differ in analytic purpose and are not a single family of comparable hypotheses, and combining a small, pre-specified primary comparison with a larger descriptive or secondary screen in one correction would misstate the evidence for both.

We conducted five additional sensitivity analyses for the primary DII-hsCRP association. The first excluded participants with hsCRP above 10 mg/L, to assess whether acute infection or injury drove the association. The second repeated the model with the two-day-average DII score in place of the day-1 score. The third repeated the model after multiple imputation of missing covariates, using 5 imputations with predictive mean matching for continuous variables and logistic regression for binary variables, compared against the complete-case result. The fourth repeated the model using the unbridged hsCRP values. The fifth repeated the model after excluding participants with diagnosed diabetes, cardiovascular disease, or cancer, or taking antidiabetic or cholesterol-lowering medication, with a further, more restrictive version adding the precise statin and corticosteroid flags in the two cycles where that was possible.

All analyses were conducted in R version 4.6.0, using the arrow, duckdb, dplyr, survey, splines, mclust, psych, and mice packages.

# Results

## Study population

The pooled analytic sample included 16,319 adults, of whom 4,732 were from the 2015-2016 cycle, 7,151 were from the 2017-March 2020 cycle, and 4,436 were from the 2021-2023 cycle. Table 1 shows survey-weighted characteristics for the full sample and for the two groups of the exploratory inflammatory profile described in Aim 2. Mean age was 48.4 years (standard error [SE] 0.4), 51.8% of participants were female, and mean BMI was 29.6 kg/m^2 (SE 0.1). Fasting glucose and triglycerides, available only in the fasting subsample, were present for about half of the analytic sample.

**Table 1. Participant characteristics, overall and by exploratory inflammatory group.**

| Characteristic | Overall | Group 1 (6.3%, higher burden) | Group 2 (93.7%, lower burden) |
|---|---|---|---|
| N (unweighted) | 16,307 | 1,111 | 15,196 |
| Age, years | 48.4 (0.4) | 58.4 (0.9) | 47.8 (0.4) |
| BMI, kg/m^2 | 29.6 (0.1) | 30.7 (0.4) | 29.6 (0.1) |
| Waist circumference, cm | 100.8 (0.3) | 106.9 (0.9) | 100.4 (0.3) |
| Income-to-poverty ratio | 3.1 (0.0) | 3.0 (0.1) | 3.1 (0.0) |
| Female, % | 51.8 (0.6) | 38.2 (1.7) | 52.7 (0.6) |
| Ever smoker (100+ cigarettes lifetime), % | 41.8 (0.7) | 53.4 (2.6) | 41.1 (0.8) |
| Meets physical activity guideline, % | 44.0 (1.0) | 33.5 (2.1) | 44.7 (1.0) |
| hsCRP, mg/L, median (IQR) | 1.90 (0.87, 4.20) | 4.64 (2.22, 9.79) | 1.79 (0.82, 3.95) |
| WBC, 1000 cells/uL, median (IQR) | 7.0 (5.8, 8.4) | 7.0 (5.6, 9.7) | 7.0 (5.8, 8.4) |
| NLR, median (IQR) | 1.96 (1.50, 2.60) | 3.61 (2.73, 4.82) | 1.91 (1.47, 2.50) |
| Diagnosed diabetes, % | 11.5 | 23.0 | 10.7 |
| Diagnosed cardiovascular disease, % | 9.7 | 23.9 | 8.8 |
| Diagnosed cancer, % | 11.5 | 23.8 | 10.6 |
| Antidiabetic medication, % | 10.5 | 20.3 | 9.9 |
| Cholesterol-lowering medication, % | 20.3 | 31.2 | 19.6 |

Values are survey-weighted mean (standard error), percentage, or median (interquartile range). The Overall column (n = 16,307) excludes the 12 participants with white blood cell count above 20 x 10^3 cells/uL who were not assigned a group (see Methods), which is why it differs slightly from the full analytic sample (n = 16,319) reported elsewhere. Group percentages are weighted population shares.

Table 2 reports survey-weighted dietary index and biomarker distributions for the full sample. The median hsCRP was 1.90 mg/L (interquartile range [IQR] 0.87 to 4.20).

**Table 2. Dietary indices and inflammatory biomarkers.**

| Variable | Summary | Statistic |
|---|---|---|
| Dietary Inflammatory Index (DII) | 1.08 (0.04) | Weighted mean (SE) |
| Healthy Eating Index-2020 | 50.66 (0.31) | Weighted mean (SE) |
| Alternate Healthy Eating Index | 40.05 (0.34) | Weighted mean (SE) |
| hsCRP, mg/L | 1.90 (0.87, 4.20) | Weighted median (IQR) |
| White blood cell count, 1000 cells/uL | 7.00 (5.80, 8.40) | Weighted median (IQR) |
| Neutrophil-to-lymphocyte ratio | 1.96 (1.50, 2.60) | Weighted median (IQR) |
| Platelet-to-lymphocyte ratio | 117.50 (93.33, 147.50) | Weighted median (IQR) |
| Monocyte-to-lymphocyte ratio | 0.27 (0.21, 0.33) | Weighted median (IQR) |
| Systemic immune-inflammation index | 471.55 (339.24, 655.20) | Weighted median (IQR) |

## Dietary inflammatory potential and hsCRP

In the fully adjusted model (model 4), a one standard deviation increase in DII was associated with a 0.079 unit increase in log hsCRP (95% CI 0.051 to 0.107, p < 0.001, n = 14,298), corresponding to 9.9% higher hsCRP (Table 3). HEI-2020 and AHEI showed associations of similar magnitude and opposite direction, consistent with higher diet quality relating to lower hsCRP. All three associations attenuated somewhat after adjustment for smoking, physical activity, and BMI, but remained statistically significant at every adjustment step (Table 3, Fig 1).

**Table 3. Survey-weighted association of dietary indices with log hsCRP.**

| Exposure | Model | N | Beta (log scale) | 95% CI | P |
|---|---|---|---|---|---|
| DII | Model 1 | 16,319 | 0.150 | 0.121, 0.179 | <0.001 |
| DII | Model 2 | 14,492 | 0.135 | 0.105, 0.165 | <0.001 |
| DII | Model 3 | 14,478 | 0.131 | 0.101, 0.162 | <0.001 |
| DII | Model 4 | 14,298 | 0.079 | 0.051, 0.107 | <0.001 |
| HEI-2020 | Model 1 | 16,319 | -0.157 | -0.184, -0.130 | <0.001 |
| HEI-2020 | Model 2 | 14,492 | -0.139 | -0.167, -0.112 | <0.001 |
| HEI-2020 | Model 3 | 14,478 | -0.134 | -0.161, -0.107 | <0.001 |
| HEI-2020 | Model 4 | 14,298 | -0.059 | -0.083, -0.036 | <0.001 |
| AHEI | Model 1 | 16,319 | -0.180 | -0.208, -0.152 | <0.001 |
| AHEI | Model 2 | 14,492 | -0.161 | -0.192, -0.130 | <0.001 |
| AHEI | Model 3 | 14,478 | -0.155 | -0.186, -0.124 | <0.001 |
| AHEI | Model 4 | 14,298 | -0.081 | -0.109, -0.053 | <0.001 |

Beta is the coefficient per standard deviation of the exposure on log hsCRP (mg/L). Model 1: age, sex. Model 2: + race and ethnicity, income-to-poverty ratio. Model 3: + smoking history. Model 4: + physical activity, BMI.

**Fig 1. Adjusted dose-response curve for DII and predicted log hsCRP, with the raw DII distribution.**

Adding survey cycle to model 4 did not materially change the DII estimate, and there was no evidence that the DII-hsCRP association differed across cycles (DII-by-cycle interaction, F = 2.08, p = 0.138). The association was directionally consistent and nominally significant within each cycle individually, with estimates of beta 0.076 (95% CI 0.008 to 0.145) for 2015-2016, beta 0.095 (95% CI 0.042 to 0.149) for 2017-March 2020, and beta 0.045 (95% CI 0.008 to 0.082) for 2021-2023. The estimate using unbridged hsCRP values (beta 0.087, 95% CI 0.057 to 0.117) was close to the primary bridged estimate of 0.079, indicating that the cross-instrument bridging procedure did not materially alter the association.

## Nonlinearity and effect modification

A design-based comparison of a four-degree-of-freedom spline model against the linear model showed no evidence of nonlinearity (p = 0.947) (Table 4, Fig 1). Of the four prespecified effect-modification tests, only sex showed a statistically significant interaction with DII (p < 0.001; Benjamini-Hochberg q = 0.001). The DII-hsCRP association corresponded to 14.0% higher hsCRP per SD DII in men (95% CI 10.1% to 18.0%, p < 0.001) and 3.3% higher in women (95% CI -0.6% to 7.4%, p = 0.096); the wide interval in women includes values compatible with a smaller but real association, so this is better read as an imprecise estimate than as evidence of no association in women. Age group, BMI category, and physical activity did not significantly modify the association (Table 4).

**Table 4. Nonlinearity and effect-modification tests for DII and log hsCRP.**

| Test | F statistic | Degrees of freedom | P |
|---|---|---|---|
| Nonlinearity (4-df spline vs. linear) | - | - | 0.947 |
| DII x Sex | 16.26 | 1, 42 | <0.001 |
| DII x Age group | 0.54 | 2, 40 | 0.586 |
| DII x BMI category | 1.99 | 3, 38 | 0.132 |
| DII x Physical activity | 1.06 | 1, 42 | 0.308 |

## Inflammatory biomarker structure

A weighted principal component analysis of log hsCRP and the five raw CBC measures identified a single component with an eigenvalue above 1 (2.97, explaining 49.5% of total variance), and parallel analysis agreed that one component should be retained. All six measures loaded in the same direction on this component, with loadings ranging from -0.26 to -0.56, consistent with a single, general inflammatory-burden axis rather than two independent dimensions. All six measures were also positively correlated with each other (Fig 2), with no evidence of the two separate clusters that the ratio-based markers would suggest. A reduced, non-overlapping ratio set, namely hsCRP, NLR, PLR, and MLR with SII and white blood cell count dropped, also identified a single dominant component (eigenvalue 2.13, 53.3% of variance), showing that the single-component structure held regardless of the specific raw-versus-ratio inputs chosen.

**Fig 2. Survey-weighted correlation matrix of hsCRP and the five raw complete blood count measures used in the principal component analysis.**

## Incremental value of the inflammatory burden component beyond hsCRP

The inflammatory burden component, referred to here as PC1, added statistically significant information beyond hsCRP alone for all eight cardiometabolic outcomes tested in fully adjusted models, with every q value below 0.005 after false discovery rate correction within this 16-test family (Table 5). The increase in weighted pseudo-R-squared from adding PC1 to a model that already contained hsCRP ranged from 0.001 for systolic blood pressure to 0.015 for HDL cholesterol. PC1 was associated with lower HbA1c, lower fasting glucose, higher HDL cholesterol, lower triglycerides, lower blood pressure, lower BMI, and lower waist circumference (Table 5); because higher PC1 values correspond to lower levels of all six input measures, a positive PC1 value indicates lower inflammatory burden overall. For example, each one-unit increase in PC1 was associated with 1.24 kg/m^2 lower BMI (95% CI 1.15 to 1.34 lower, q < 0.001) and 1.56 mg/dL higher HDL cholesterol (95% CI 1.31 to 1.81, q < 0.001).

**Table 5. Continuous inflammatory burden component (PC1) and cardiometabolic outcomes, BMI-adjusted.**

| Outcome | Beta | 95% CI | P | Q (BH) |
|---|---|---|---|---|
| HbA1c, % | -0.064 | -0.078, -0.050 | <0.001 | <0.001 |
| Fasting glucose, mg/dL | -1.69 | -2.28, -1.10 | <0.001 | <0.001 |
| HDL, mg/dL | 1.56 | 1.31, 1.81 | <0.001 | <0.001 |
| Triglycerides, mg/dL | -7.35 | -9.32, -5.39 | <0.001 | <0.001 |
| Systolic BP, mmHg | -0.45 | -0.73, -0.16 | 0.003 | 0.003 |
| Diastolic BP, mmHg | -0.39 | -0.58, -0.20 | <0.001 | <0.001 |
| BMI, kg/m^2 | -1.24 | -1.34, -1.15 | <0.001 | <0.001 |
| Waist, cm | -3.05 | -3.31, -2.79 | <0.001 | <0.001 |

Beta is the coefficient per 1-unit increase in PC1 (higher PC1 = lower inflammatory burden). All models adjusted for age, sex, race and ethnicity, income-to-poverty ratio, smoking history, physical activity, cycle, and BMI (BMI omitted as a covariate for the BMI and waist outcomes).

The pattern was similar without BMI adjustment, and incremental-value results for the exploratory group variable described below followed the same direction as PC1 for every outcome, though they were generally weaker and less consistently significant (full results in Table S2).

## Exploratory inflammatory profile

As a secondary, more exploratory step, we fit a Gaussian mixture model to PC1 together with a second, much weaker component retained only to allow a two-dimensional fit, which is discussed further below. The Bayesian-Information-Criterion-preferred solution had two groups, exceeding a three-group solution by 37.5 BIC units and a four-group solution by a wider margin still, a gap conventionally interpreted as strong evidence for the two-group solution over either alternative. The two-group solution was also more stable under bootstrap resampling, with a mean adjusted Rand index of 0.79, than three-group (0.21) or four-group (0.33) solutions fit to the same data. The two-group solution agreed only weakly, however, with k-means clustering on the same scores (adjusted Rand index 0.02) and with a spherical-covariance-only mixture model, which itself preferred six groups (adjusted Rand index 0.05 versus the Bayesian-Information-Criterion-preferred solution). A two-group summary was therefore the most internally consistent choice among those tested, but the exact group boundaries remained sensitive to modeling choices, consistent with a continuously varying inflammatory burden rather than sharply separated subtypes.

The two groups separated almost entirely along the second, weaker component rather than along PC1 (Fig 3). The mean difference between groups was 2.16 units on PC2, more than two standard deviations of that component, compared with a difference of only 0.10 units on PC1, about one-twentieth of a standard deviation. PC2 contrasts hsCRP and neutrophils in one direction against lymphocytes and platelets in the other, so the smaller group's profile reflects high hsCRP and high neutrophils together with comparatively low lymphocytes and low platelets. This pattern is consistent with a more acute or severe inflammatory state, rather than a uniform elevation of every marker on the dominant PC1 axis, and gives further reason to treat the two-group split as a distinct, secondary description of the data rather than a discretized version of the main PC1 finding.

**Fig 3. The two exploratory inflammatory groups in the plane of the two retained principal components.** Points are individual participants; large circles are group centroids. The groups separate along the vertical axis (PC2), not the horizontal axis (PC1).

The smaller group (Group 1, 6.3% of the weighted population) had higher hsCRP, white blood cell count, and NLR than the larger group (Group 2, 93.7%) (Table 1). Group 1 was also older, with a mean age of 58.4 compared with 47.8 years, and had higher BMI, at 30.7 compared with 29.6 kg/m^2, along with roughly double to triple the prevalence of diagnosed diabetes, cardiovascular disease, cancer, and antidiabetic or cholesterol-lowering medication use, relative to Group 2 (Table 1).

## Inflammatory profile, PC1, and cardiometabolic outcomes

Both PC1 and the exploratory group variable were associated with cardiometabolic outcomes in fully adjusted models, with and without BMI adjustment (Table 5, Fig 4; group-based results in Table S2). Because PC1 showed a more consistent and larger incremental association across outcomes than the exploratory group variable, we treat PC1 as the primary summary of inflammatory burden for this aim, and the group variable as a secondary, hypothesis-generating description of it.

**Fig 4. The inflammatory burden component (PC1) and cardiometabolic outcomes, with 95% confidence intervals, BMI-adjusted.** Higher PC1 indicates lower inflammatory burden; see Table 5 for exact values.

## Robustness to diagnosed disease and medication use

Excluding participants with diagnosed diabetes, cardiovascular disease, or cancer, or taking antidiabetic or cholesterol-lowering medication, affected 39.1% of the sample (n = 6,380) and left the DII-hsCRP association essentially unchanged (beta 0.078, 95% CI 0.042 to 0.113, p < 0.001, n = 8,729, compared with 0.079 in the full sample) (Table S1). PC1's incremental value beyond hsCRP also persisted in this restricted sample (p < 0.001). A further restriction in the two cycles with a precise statin and corticosteroid flag, namely 2015-2016 and 2017-March 2020, adding these two flags to the exclusion criteria, gave a similar estimate (beta 0.073, 95% CI 0.029 to 0.117, p = 0.002, n = 6,468). The weighted prevalence of the smaller, higher-burden exploratory group fell from 6.3% to 4.1% of the population after excluding participants with diagnosed disease or relevant medication use, indicating that these factors explain part, though not all, of this group's distinctiveness.

## Other sensitivity and robustness analyses

The DII-hsCRP association was not explained by acute-phase outliers, since excluding the 1,322 participants with hsCRP above 10 mg/L attenuated the estimate only modestly, from 0.079 in the full sample to 0.067 (p < 0.001) (Table S1). The association was similar when the two-day-average DII score was used in place of the day-1 score (beta 0.088, p < 0.001, n = 12,444). Multiple imputation of missing covariates gave a result close to the complete-case estimate (beta 0.078, p < 0.001).

**Table S1. Robustness and sensitivity analyses for the DII-hsCRP association.**

| Analysis | N | Beta | P |
|---|---|---|---|
| Primary (complete case) | 14,298 | 0.0793 | <0.001 |
| Exclude hsCRP > 10 mg/L | 13,159 | 0.0667 | <0.001 |
| Multiple imputation (m = 5) | 16,307 | 0.0776 | <0.001 |
| Two-day-average DII recall | 12,444 | 0.0875 | <0.001 |
| Unbridged hsCRP | 14,298 | 0.0869 | <0.001 |
| Exclude diagnosed disease/medication | 8,729 | 0.0778 | <0.001 |
| Exclude disease/medication + precise statin/steroid (2 cycles) | 6,468 | 0.0727 | 0.002 |

# Discussion

In this nationally representative sample of US adults, a more pro-inflammatory diet, measured by DII, was associated with higher hsCRP, corresponding to 9.9% higher hsCRP per standard deviation of DII, while higher diet quality, measured by HEI-2020 and AHEI, was associated with lower hsCRP. These associations were linear, were present mainly in men, and were robust to survey cycle, assay bridging, dietary recall method, and the exclusion of participants with diagnosed chronic disease or relevant medication use. A non-redundant measure of inflammatory burden, built from hsCRP and the raw complete blood count rather than from ratio indices, identified a single dominant dimension of systemic inflammation that carried information beyond hsCRP alone for every cardiometabolic outcome we tested.

The magnitude and direction of the DII-hsCRP association agree with prior work: a meta-analysis of 13 cross-sectional studies found 25% higher odds of elevated CRP in the most pro-inflammatory DII category compared with the least [5]. Our survey-weighted estimate is drawn from three recent NHANES cycles with a harmonized high-sensitivity assay, and it adds a nationally representative estimate on a percentage scale that is robust to cycle and to a substantial medication and disease exclusion, making it unlikely to reflect the kind of reverse confounding that would arise if diagnosed illness or its treatment were driving both diet and inflammation.

The sex-specific pattern is a notable finding, since the point estimate was more than four times larger in men than in women, and only the estimate in men excluded the null. The confidence interval in women remains wide, so this is better described as an imprecise association rather than firm evidence that diet does not relate to inflammation in women. We cannot determine the mechanism from these data, though possible explanations include sex differences in body composition, in hormonal regulation of inflammatory pathways, or in unmeasured confounding that differs by sex. Future studies with larger female subsamples, or studies that directly model menopausal status and hormone use, should test this association more directly.

A central methodological point in this study concerns the ratio indices commonly used to summarize CBC-based inflammation, namely NLR, PLR, MLR, and SII, which are not well suited to identifying independent dimensions of inflammation because they share components by construction. A principal component derived from hsCRP and the raw CBC measures instead revealed a single dominant axis, not two independent ones, which does not mean that hsCRP and the CBC carry identical information. It means that the non-redundant, shared information in this set of measures is well summarized by one continuous score, rather than by a small number of qualitatively distinct biological axes. The practical implication matches the original motivation for this study: hsCRP alone did not capture all of the cardiometabolic risk information present in this biomarker panel, and a properly specified score, rather than a loosely justified combination of ratios built from overlapping components, is what carries that additional information.

The incremental-value results support this interpretation directly, since PC1 added statistically significant information beyond hsCRP for every outcome tested, with the largest gains for HDL cholesterol, triglycerides, BMI, and waist circumference, and smaller but still significant gains for glycemic measures and blood pressure. This is, to our knowledge, a more direct test of whether CBC-based inflammation adds anything to hsCRP than is typical in this literature, where studies often present CBC ratio indices and hsCRP as separate, parallel associations with an outcome without testing whether one is redundant with the other.

The exploratory group analysis is best read as hypothesis-generating rather than confirmatory. A two-group solution was the most internally stable choice among those we tested, but it agreed poorly with k-means clustering and with a spherical-covariance mixture model fit to the same scores, and a three- or four-group solution was distinctly less stable under bootstrap resampling than the two-group solution. This pattern, in which a single continuous axis of variation does not cleanly separate into multiple stable discrete groups, is common for physiological measures and should not be over-interpreted as evidence for distinct inflammatory subtypes. The two groups also separated almost entirely along PC2 rather than PC1, even though PC1 is the axis that carries the incremental information beyond hsCRP described above, so the exploratory grouping should be read as a different, secondary cut through the data rather than a simple high-versus-low split of the main PC1 finding. The smaller, higher-burden group was older and had two to three times the prevalence of diagnosed diabetes, cardiovascular disease, and cancer, and of related medication use, than the larger group, and excluding participants with these diagnoses or medications reduced this group's weighted population share from 6.3% to 4.1%, meaning that diagnosed illness and its treatment explain a meaningful part, though not all, of this group's distinctiveness. We present this group analysis as a secondary, exploratory complement to the primary, continuous PC1 finding, rather than as evidence for a specific number of biologically discrete inflammatory phenotypes.

This study has several limitations worth noting carefully, one at a time. The design is cross-sectional, so we cannot establish temporal order between diet, inflammation, and cardiometabolic measures, and reverse causation remains possible, since existing chronic disease can change dietary behavior independent of any causal effect of diet on inflammation; our medication- and disease-exclusion sensitivity analysis addresses confounding by existing diagnosed illness, but it cannot rule out reverse causation from undiagnosed or subclinical disease. The hsCRP assay changed instruments twice during the study period, and although we used the CDC's own bridging equations and the association was similar with and without this bridging, values above 23 mg/L in the 2015-2016 cycle could not be adjusted and were analyzed on their original scale. Fasting glucose and triglycerides were available only in the fasting subsample, which reduced the sample size and statistical power for those two outcomes specifically. The precise statin and corticosteroid medication flags could be constructed for only two of the three cycles, because NCHS discontinued collection of detailed drug-level data in the prescription medication questionnaire for 2021-2023, so our primary medication and disease exclusion instead used self-reported diagnoses and condition-specific medication questions that remained consistent across all three cycles, albeit a coarser classification than a drug-class lookup. The physical activity measure was restricted to the leisure-time domain, to keep it comparable across the 2021-2023 questionnaire redesign, and so does not capture occupational or transportation activity that was captured in the earlier cycles. Finally, BMI may act as a mediator between diet, inflammatory burden, and several outcomes, rather than only as a confounder, and while we present models with and without BMI adjustment, the main pattern of incremental value for PC1 was similar in both.

# Conclusion

Dietary inflammatory potential was associated with hsCRP in a linear, largely male-specific pattern in this nationally representative sample of US adults, and this association was robust to survey cycle, assay bridging, dietary recall method, and the exclusion of participants with diagnosed disease or relevant medication use. A non-redundant measure of inflammatory burden, derived from hsCRP and the raw complete blood count rather than from commonly used ratio indices, identified a single dominant dimension of systemic inflammation that added information beyond hsCRP for every cardiometabolic outcome tested. A secondary, exploratory grouping built on this measure also related to cardiometabolic outcomes, though it was less stable than the continuous score and was only partly explained by diagnosed disease and medication use. These results support using a non-redundant inflammatory burden score, rather than hsCRP alone or ratio indices built from overlapping components, in future dietary and cardiometabolic research, while treating any discrete grouping of that score as a hypothesis-generating description rather than a confirmed set of biological phenotypes.

# Acknowledgments

This study used data generated by the National Health and Nutrition Examination Survey (NHANES), which is conducted by the National Center for Health Statistics, Centers for Disease Control and Prevention. This study also used the dietaryindex R package and the Food Patterns Equivalents Database.

# Data availability

The NHANES data analyzed in this study are public and were accessed as Parquet files through the jamesjiadazhan/NHANES repository on Hugging Face (https://huggingface.co/datasets/jamesjiadazhan/NHANES), itself derived from public CDC NHANES data files (https://wwwn.cdc.gov/nchs/nhanes/). The hsCRP bridging equations used are published in the CDC NHANES HSCRP_L and HSCRP_J data documentation [10,11]. Analysis code is available at https://github.com/barah123/corrected-inflammatory-burden-score-cardiometabolic-risk-nhanes.

NHANES and linked mortality data are produced by the Centers for Disease Control and Prevention (CDC) and the National Center for Health Statistics (NCHS), and these are works of the US government in the public domain. Suggested citation: Centers for Disease Control and Prevention (CDC), National Center for Health Statistics (NCHS). National Health and Nutrition Examination Survey Data. Hyattsville, MD: US Department of Health and Human Services, CDC.

The dietary indices used in this study draw on the Food Patterns Equivalents Database (FPED) and its predecessor, the MyPyramid Equivalents Database (MPED), both produced by the US Department of Agriculture, Agricultural Research Service, Food Surveys Research Group, and in the public domain.

Dietary indices were calculated with the dietaryindex R package, which is released under the MIT license [8].

# References

1. Hotamisligil GS. Inflammation and metabolic disorders. Nature. 2006;444(7121):860-867. doi:10.1038/nature05485

2. Shivappa N, Steck SE, Hurley TG, Hussey JR, Hebert JR. Designing and developing a literature-derived, population-based dietary inflammatory index. Public Health Nutr. 2014;17(8):1689-1696. doi:10.1017/S1368980013002115

3. Chiuve SE, Fung TT, Rimm EB, Hu FB, McCullough ML, Wang M, et al. Alternative dietary indices both strongly predict risk of chronic disease. J Nutr. 2012;142(6):1009-1018. doi:10.3945/jn.111.157222

4. Shams-White MM, Pannucci TE, Lerman JL, Herrick KA, Zimmer M, Mathieu KM, et al. Healthy Eating Index-2020: review and update process to reflect the Dietary Guidelines for Americans, 2020-2025. J Acad Nutr Diet. 2023;123(9):1280-1288. doi:10.1016/j.jand.2023.05.015

5. Hua R, Liang G, Yang F. Meta-analysis of the association between dietary inflammation index and C-reactive protein level. Medicine (Baltimore). 2024;103(19):e38196. doi:10.1097/MD.0000000000038196

6. Hu B, Yang XR, Xu Y, Sun YF, Sun C, Guo W, et al. Systemic immune-inflammation index predicts prognosis of patients after curative resection for hepatocellular carcinoma. Clin Cancer Res. 2014;20(23):6212-6222. doi:10.1158/1078-0432.CCR-14-0442

7. National Center for Health Statistics. National Health and Nutrition Examination Survey, 2015-2018: sample design and estimation procedures. Vital Health Stat 2. 2020;(184):1-35.

8. Zhan JJ, Hodge RA, Dunlop AL, Lee MM, Bui L, Liang D, et al. Dietaryindex: a user-friendly and versatile R package for standardizing dietary pattern analysis in epidemiological and clinical studies. Am J Clin Nutr. 2024;120(5):1165-1174. doi:10.1016/j.ajcnut.2024.08.021

9. Xu Z. Improving the dietaryindex R package: a proposal to include additional components for more accurate DII computation in NHANES. Am J Clin Nutr. 2024.

10. Centers for Disease Control and Prevention (US), National Center for Health Statistics. National Health and Nutrition Examination Survey: high-sensitivity C-reactive protein (HSCRP_L) data documentation, codebook, and frequencies [Internet]. Hyattsville (MD): NCHS; 2024 Sep [cited 2026 Dec 7]. Available from: https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/HSCRP_L.htm

11. Centers for Disease Control and Prevention (US), National Center for Health Statistics. National Health and Nutrition Examination Survey: high-sensitivity C-reactive protein (HSCRP_J) data documentation, codebook, and frequencies [Internet]. Hyattsville (MD): NCHS [cited 2026 Dec 7]. Available from: https://wwwn.cdc.gov/nchs/data/nhanes/public/2017/datafiles/HSCRP_J.htm

12. Hubert L, Arabie P. Comparing partitions. J Classif. 1985;2(1):193-218. doi:10.1007/BF01908075

13. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Methodol. 1995;57(1):289-300. doi:10.1111/j.2517-6161.1995.tb02031.x

# Supporting information

**S1 Table.** Robustness and sensitivity analyses for the DII-hsCRP association (reproduced in main text as Table S1).

**S2 Table.** Incremental-value and outcome models for the exploratory group variable, with and without BMI adjustment, paralleling Table 5.
