Dietary inflammatory potential and a non-redundant systemic inflammatory burden score in relation to cardiometabolic risk in US adults: a survey-weighted analysis of NHANES 2015-2023

Short title: Dietary inflammation and inflammatory burden in NHANES

P. Appiah^1^

^1^ [Department], George Washington University, Washington, DC, USA

\* Corresponding author

Email: p.appiah@gwmail.gwu.edu

# Abstract

C-reactive protein, usually measured with a high-sensitivity assay (hsCRP), is the marker commonly used to study diet and systemic inflammation, but a single marker may miss other dimensions of the inflammatory response. The complete blood count can capture additional dimensions, but its commonly used ratio indices share components with each other, creating correlation structure that is partly mathematical rather than biological. We examined dietary inflammatory potential and systemic inflammation together, derived a non-redundant inflammatory burden score from hsCRP and four absolute leukocyte differential counts, and tested whether this score added cardiometabolic information beyond hsCRP alone. We pooled three National Health and Nutrition Examination Survey cycles with hsCRP data, spanning 2015-2016 through 2021-2023 (n = 16,319 adults), and bridged hsCRP across two assay changes using published CDC equations. In fully adjusted, survey-weighted models, a one standard deviation increase in the Dietary Inflammatory Index was associated with 9.9% higher hsCRP (95% CI 7.1% to 12.8%, p < 0.001), more strongly in men (14.0%) than in women (3.3%, an imprecise estimate); this linear association was robust in sensitivity analyses. A weighted principal component analysis of hsCRP, neutrophils, lymphocytes, monocytes, and platelets identified one dominant component, explaining 41.9% of variance and oriented so higher values indicate greater burden. This component added significant cardiometabolic information beyond hsCRP alone for all eight outcomes tested, with every q value below 0.01. A head-to-head comparison showed that total white blood cell count alone performed comparably to this component for several outcomes, while the neutrophil-to-lymphocyte ratio and systemic immune-inflammation index added little beyond hsCRP. These findings support deriving inflammatory burden directly from hsCRP and the complete blood count, rather than from ratio indices, in population research on diet and inflammation.

Keywords: Dietary Inflammatory Index, C-reactive protein, inflammatory burden, NHANES, cardiometabolic risk, complete blood count, principal component analysis

# Introduction

Chronic low-grade inflammation contributes to the development of type 2 diabetes, dyslipidemia, hypertension, and cardiovascular disease [1], and diet is one of the main modifiable drivers of this inflammatory state. The Dietary Inflammatory Index (DII) scores a person's diet on its potential to raise or lower circulating inflammatory markers, based on a structured review of the nutrition literature [2]. Diet quality indices such as the Healthy Eating Index-2020 (HEI-2020) and the Alternate Healthy Eating Index (AHEI) were built for a different purpose, to capture adherence to dietary guidelines or to patterns associated with chronic disease prevention, yet they also correlate with inflammatory markers because many of the same foods appear in both frameworks [3,4].

Most studies linking diet to inflammation rely on a single biomarker, C-reactive protein (CRP) or its high-sensitivity assay (hsCRP). A recent meta-analysis of 13 cross-sectional studies found that the most pro-inflammatory DII category had 25% higher odds of elevated CRP than the most anti-inflammatory category [5]. CRP is a useful marker, but it reflects only the hepatic acute-phase response, while the complete blood count (CBC) provides additional information about the immune and hematologic system more broadly. Ratio indices derived from the CBC are increasingly studied alongside hsCRP in general population research, including the neutrophil-to-lymphocyte ratio (NLR) [6], the platelet-to-lymphocyte ratio (PLR) [7], the monocyte-to-lymphocyte ratio (MLR) [8], and the systemic immune-inflammation index (SII, platelets multiplied by neutrophils and divided by lymphocytes) [9]; all four were developed mainly in oncology before this broader population-level application. These ratios share components with each other by construction, since NLR, PLR, and MLR all have lymphocytes in the denominator, and SII is built from the same neutrophil, platelet, and lymphocyte counts used in NLR and PLR. Any correlation structure built from these ratios will partly reflect this shared construction rather than shared biology alone.

A single inflammatory biomarker, or a set of biomarkers with built-in mathematical coupling, risks describing the wrong number of dimensions of risk in a population. The underlying structure of CBC-based inflammation needs to be separated from this kind of coupling before a further question can be answered with confidence: does a non-redundant summary of that structure add cardiometabolic information beyond hsCRP? This question motivates the design and the central aims of the present study.

We analyzed the 2015-2023 cycles of the National Health and Nutrition Examination Survey (NHANES), a nationally representative survey of the United States civilian population, restricting the primary analysis to cycles with hsCRP measurement. A lower-sensitivity CRP assay was used before 2015, and CRP was not measured at all from 2011 through 2014, which made this restriction necessary for a coherent biomarker panel, and the study was organized around three specific aims. First, we tested whether dietary inflammatory potential, measured by DII, HEI-2020, and AHEI, was associated with hsCRP, and whether this association was linear and consistent across demographic and lifestyle subgroups. Second, we derived a non-redundant measure of inflammatory burden from hsCRP and the four absolute CBC differential counts, benchmarked it against simpler, single-marker alternatives already used in this literature, namely total white blood cell count, NLR, and SII, and tested whether it added information beyond hsCRP alone for cardiometabolic outcomes. Third, we tested the robustness of these findings to survey cycle, dietary recall method, diagnosed disease, and medication use. We expected a more pro-inflammatory diet to be associated with higher hsCRP, and we expected the non-redundant inflammatory-burden measure to carry more consistent information across cardiometabolic outcomes than single CBC-derived markers already used in this literature.

# Materials and methods

## Data source and study population

We used the 2015-2016, 2017-March 2020, and 2021-2023 cycles of NHANES, a program of the Centers for Disease Control and Prevention and the National Center for Health Statistics that uses a complex, multistage probability sample of the US civilian noninstitutionalized population [10]. The underlying public data files originate from the CDC NHANES data release (https://wwwn.cdc.gov/nchs/nhanes/) and were accessed through a Parquet-format mirror of those files (jamesjiadazhan/NHANES, Hugging Face) for computational convenience. We restricted the study to these three cycles for two reasons: high-sensitivity CRP was not measured before 2015, and it was also not measured at all in 2011-2012 or 2013-2014. The 2017-March 2020 release is a separate, specially weighted pre-pandemic sample that does not represent the same population as the 2017-2018 release, so we did not combine the two.

Dietary indices, including DII, HEI-2020, and AHEI, were calculated from NHANES 24-hour dietary recall data using the dietaryindex R package [11]. We used the day-1 recall value as the primary exposure for each index, consistent with standard NHANES dietary analysis, and used the two-day average as a sensitivity analysis. Of the 45 food and nutrient parameters in the original DII algorithm, 28 have a corresponding intake variable in the NHANES Food Patterns Equivalents Database and were available for this calculation. The 17 parameters without a matching NHANES variable are mostly individual spices, herbs, and flavonoid subclasses, such as garlic, ginger, turmeric, saffron, and several flavonoid categories, along with trans fat; this limitation of DII calculation from NHANES data has been noted elsewhere for this specific software implementation [12].

Eligible participants were adults aged 20 years or older with a completed day-1 dietary recall and a non-missing DII score, a measured hsCRP value, and complete data on the five CBC components described below. After applying these criteria, the analytic sample included 4,732 participants from 2015-2016, 7,151 from 2017-March 2020, and 4,436 from 2021-2023, for a total analytic sample of 16,319 participants.

## Inflammatory biomarkers

hsCRP (mg/L) and five CBC components, namely white blood cell count, absolute neutrophil count, absolute lymphocyte count, absolute monocyte count, and platelet count, were obtained from the NHANES Laboratory files. We calculated four derived ratios from these components for descriptive purposes, NLR, PLR, MLR, and SII [6-9], but did not use them as inputs to the dimensionality reduction described below, because they share components with each other and would introduce coupling that is not present in the raw counts. Total white blood cell count is itself approximately the arithmetic sum of the neutrophil, lymphocyte, monocyte, basophil, and eosinophil counts, so including it alongside the four differential counts in the same dimensionality reduction would reintroduce a similar kind of coupling one level removed from the ratio indices; we therefore also excluded total white blood cell count from that step, retaining it only as a simple, single-marker comparator (see Statistical analysis).

The hsCRP assay changed instruments twice across the study period: the 2015-2016 cycle used a Beckman Coulter DxC 660i analyzer, the 2017-March 2020 cycle used a Roche Cobas 6000 analyzer, and the 2021-2023 cycle used a Roche Cobas 8000 analyzer. The CDC conducted paired bridging studies for both transitions and published Deming regression equations to place values on a common scale [13,14]. We bridged all hsCRP values onto the Cobas 6000 scale, the instrument used in the largest of the three cycles. For 2015-2016 (DxC 660i), values at or below 23 mg/L were bridged using the published forward equation; the CDC bridging study did not have enough high-range samples to support an adjustment above this value, so values above 23 mg/L were left unadjusted and flagged, affecting 117 of 4,732 participants in that cycle. For 2021-2023 (Cobas 8000), all values were bridged using the published backward equation, which carried no stated range restriction. hsCRP was log-transformed for all regression models, and we repeated the primary model using the unbridged hsCRP values as a sensitivity analysis.

## Cardiometabolic outcomes

Outcomes were glycated hemoglobin (HbA1c), fasting glucose, HDL cholesterol, triglycerides, body mass index (BMI), waist circumference, and systolic and diastolic blood pressure. Fasting glucose and triglycerides were available only in the fasting morning examination subsample and were analyzed using the corresponding fasting examination weight. Blood pressure was measured by different protocols across cycles: the 2015-2016 cycle used an auscultatory device with up to four readings, while the 2017-2020 and 2021-2023 cycles used an oscillometric device with up to three readings. For each participant, we averaged all available non-missing readings into a single systolic and diastolic value, regardless of protocol.

## Covariates

Covariates were age, sex, race and ethnicity, family income-to-poverty ratio, smoking history, physical activity, survey cycle, and BMI. Smoking history was defined as having smoked at least 100 cigarettes in one's lifetime. Physical activity data came from the NHANES Physical Activity Questionnaire, which changed format in 2021-2023 from a four-domain screener covering work, transport, and recreation, to a leisure-time-only instrument with flexible reporting periods. To keep physical activity comparable across all three cycles, we used only the leisure-time, moderate- and vigorous-intensity items, since these were the only items present in every cycle, and calculated weekly metabolic equivalent (MET) minutes using standard MET weights, with moderate activity weighted at 4 METs and vigorous activity at 8 METs. Participants were classified as meeting the World Health Organization guideline if weekly MET-minutes were 600 or higher.

To assess whether diagnosed chronic disease or relevant medication use could explain the study findings, we extracted several additional flags from the NHANES questionnaire files: diagnosed diabetes (self-report), diagnosed cardiovascular disease (self-reported congestive heart failure, coronary heart disease, angina, heart attack, or stroke), diagnosed cancer, antidiabetic medication use, and cholesterol-lowering medication use as a proxy for statin use, since more than 90% of cholesterol-lowering prescriptions in the US adult population are statins. We also extracted a precise statin and systemic corticosteroid flag from the prescription medication file and its linked drug-class lookup table, which could be constructed for 2015-2016 and 2017-March 2020 only. NCHS changed the prescription medication questionnaire for 2021-2023 to a simplified instrument that records only whether any prescription medication was used, along with a banded count of how many, and drug name, and therefore drug class, was not collected in that cycle; this is a documented change in the NCHS data release, not an artifact of our processing.

## Statistical analysis

All analyses accounted for the NHANES complex survey design using the R survey package, with primary sampling units and strata made unique across cycles and nested within cycle. Because the analytic sample combined a day-1 dietary measure with a blood-based measure, we did not use a single default weight for every cycle: we used the day-1 dietary examination weight for 2015-2016 and 2017-March 2020, and the dedicated phlebotomy weight for 2021-2023, the cycle in which blood collection moved to a separate subsample with its own weight. Cycle-specific weights were scaled by the proportion of total surveyed time that each cycle represented before pooling, which was 2 of 7.2 years for 2015-2016, 3.2 of 7.2 years for 2017-March 2020 (a release spanning August 2017 through March 2020), and 2 of 7.2 years for 2021-2023 (August 2021 through August 2023).

For Aim 1, we fit a sequence of four survey-weighted linear regression models for each of the three exposures (DII, HEI-2020, AHEI) against log hsCRP: model 1 adjusted for age and sex, model 2 added race and ethnicity and income-to-poverty ratio, model 3 added smoking history, and model 4 added physical activity and BMI. As an additional check on model 4, we refit it with survey cycle added as a covariate, fit a model with a DII-by-cycle interaction term to test whether the association differed across the three cycles and their assay changes, and estimated the model separately within each cycle. We tested nonlinearity by comparing a four-degree-of-freedom restricted cubic spline model for DII against the linear model, using a design-based likelihood ratio test appropriate for survey data, and we tested effect modification by sex, age group, BMI category, and physical activity using interaction terms and design-based Wald tests.

For Aim 2, we standardized hsCRP and the four absolute CBC differential counts, namely neutrophils, lymphocytes, monocytes, and platelets, using the survey-weighted mean and standard deviation after log-transformation. We excluded total white blood cell count from this step in addition to NLR, PLR, MLR, and SII, since white blood cell count is itself approximately the sum of the differential counts and would reintroduce the same kind of shared-component coupling one level removed from the ratio indices; we retained it instead as an independent, single-marker comparator in the head-to-head analysis described below. We computed the survey-weighted correlation matrix of the five retained measures and its eigen-decomposition, retained components using both the Kaiser criterion (eigenvalue above 1) and parallel analysis, and oriented the sign of the first component so that higher values correspond to higher levels of all five inputs and, by construction, greater inflammatory burden. As a robustness check, we repeated this procedure after adding total white blood cell count back into the input set, to confirm that the single-component finding did not depend on this exclusion.

We tested the direct association between this component, referred to as PC1, and each cardiometabolic outcome in a fully adjusted survey-weighted regression model, with a design-based Wald test and 95% confidence interval for the PC1 term; this set of eight outcome models is reported in full in Table 5 and treated as its own pre-specified family of eight tests for false discovery rate correction. Separately, to test directly whether PC1 added information beyond hsCRP, and to compare it against the simpler, single-marker alternatives already used in this literature, we fit a head-to-head series of nested survey-weighted models for each outcome: a baseline model containing hsCRP alone, and four further models each adding one of NLR, SII, total white blood cell count, or PC1 to that baseline. We report the weighted pseudo-R-squared for each nested model, calculated as one minus the ratio of weighted residual to weighted total sum of squares, and a design-based Wald test for the added term. Because this comparison evaluates four markers in parallel against the same baseline rather than pooling them into one hypothesis set, we applied false discovery rate correction separately within each marker's own set of eight outcome tests.

As a secondary, more exploratory step, we fit a Gaussian mixture model to the two retained components (PC1 and a second, much weaker component included only to allow a two-dimensional fit), selecting the number of groups by Bayesian Information Criterion (BIC) across two to six groups. Twelve participants with a white blood cell count above 20 x 10^3 cells/uL, a level of marked leukocytosis well outside the range expected from diet-related inflammation, were excluded from this step only. We assessed the stability of the resulting group solution by computing the adjusted Rand index [15] between the BIC-preferred solution and k-means clustering fit to the same scores. Because this step was substantially less stable than the continuous PC1 score (Results), we report it only descriptively, in the supplement, and do not treat it as a validated phenotype or carry it into the confirmatory false discovery rate framework used for Aims 1 and 2.

Continuing Aim 2, these eight PC1-outcome models adjusted for age, sex, race and ethnicity, income-to-poverty ratio, smoking history, physical activity, and survey cycle, and we report them with and without additional adjustment for BMI, since BMI may act as a mediator rather than only a confounder of the association between inflammatory burden and several of these outcomes; BMI was not included as a covariate when BMI or waist circumference was itself the outcome. These are the same eight models reported in Table 5.

We applied the Benjamini-Hochberg false discovery rate procedure [16] separately within four pre-specified families of tests: the three Aim 1 primary exposure tests, the five Aim 1 nonlinearity and effect-modification tests, the eight Aim 2 PC1-outcome tests reported in Table 5, and the head-to-head comparison, itself split into four eight-test families, one per marker. We did not pool these into one correction, because they differ in analytic purpose and are not a single family of comparable hypotheses, and combining a small, pre-specified primary comparison with a larger descriptive or comparative screen in one correction would misstate the evidence for both.

For Aim 3, we conducted six additional sensitivity analyses for the primary DII-hsCRP association, alongside the cycle-specific estimates already described under Aim 1. The first excluded participants with hsCRP above 10 mg/L, to assess whether acute infection or injury drove the association. The second repeated the model with the two-day-average DII score in place of the day-1 score. The third repeated the model after multiple imputation of missing covariates, using 5 imputations with predictive mean matching for continuous variables and logistic regression for binary variables, compared against the complete-case result. The fourth repeated the model using the unbridged hsCRP values. The fifth repeated the model after excluding participants with diagnosed diabetes, cardiovascular disease, or cancer, or taking antidiabetic or cholesterol-lowering medication, with a further, more restrictive version adding the precise statin and corticosteroid flags in the two cycles where that was possible. The sixth repeated the model using the Mobile Examination Center weight in place of the day-1 dietary and phlebotomy weights, duration-scaled the same way, to test sensitivity to the primary weight choice; this weight is collected identically across all three cycles, unlike the dietary and phlebotomy weights, which differ in source by cycle. We repeated this same alternative-weight check for two representative PC1-outcome models (BMI and HDL cholesterol), and separately repeated the multiple-imputation check for these same two models, extending the imputed covariate set to include PC1 and the outcome; PC1 itself had no missing values in the analytic sample, since complete CBC data were an eligibility criterion.

All analyses were conducted in R version 4.6.0, using the arrow, duckdb, dplyr, survey, splines, mclust, psych, and mice packages. This study is reported in accordance with the STROBE guideline for cross-sectional studies (S1 Checklist).

# Results

## Study population

The pooled analytic sample included 16,319 adults, of whom 4,732 were from the 2015-2016 cycle, 7,151 were from the 2017-March 2020 cycle, and 4,436 were from the 2021-2023 cycle. Table 1 shows survey-weighted characteristics for the full sample. Mean age was 48.4 years (standard error [SE] 0.4), 51.8% of participants were female, and mean BMI was 29.6 kg/m^2 (SE 0.1). Fasting glucose and triglycerides, available only in the fasting subsample, were present for about half of the analytic sample. A descriptive breakdown by the secondary, exploratory inflammatory grouping introduced in Aim 2 is reported separately in S2 Table, since that grouping is not a primary result of this study (see Exploratory inflammatory profile, below).

**Table 1. Participant characteristics, overall.**

| Characteristic | Overall |
|---|---|
| N (unweighted) | 16,319 |
| Age, years | 48.4 (0.4) |
| BMI, kg/m^2 | 29.6 (0.1) |
| Waist circumference, cm | 100.8 (0.3) |
| Income-to-poverty ratio | 3.1 (0.0) |
| Female, % | 51.8 (0.6) |
| Ever smoker (100+ cigarettes lifetime), % | 41.8 (0.7) |
| Meets physical activity guideline, % | 44.0 (1.0) |
| hsCRP, mg/L, median (IQR) | 1.90 (0.87, 4.20) |
| WBC, 1000 cells/uL, median (IQR) | 7.0 (5.8, 8.4) |
| NLR, median (IQR) | 1.96 (1.50, 2.60) |
| Diagnosed diabetes, % | 11.5 |
| Diagnosed cardiovascular disease, % | 9.7 |
| Diagnosed cancer, % | 11.5 |
| Antidiabetic medication, % | 10.5 |
| Cholesterol-lowering medication, % | 20.3 |

Values are survey-weighted mean (standard error), percentage, or median (interquartile range).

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

We designate model 4, which adjusts for age, sex, race and ethnicity, income-to-poverty ratio, smoking history, physical activity, and BMI, as the primary model, because physical activity and BMI are established correlates of both diet and systemic inflammation and are appropriate to hold constant in the main analysis. In this model, a one standard deviation increase in DII was associated with a 0.079 unit increase in log hsCRP (95% CI 0.051 to 0.107, p < 0.001, n = 14,298), corresponding to 9.9% higher hsCRP (Table 3). The estimate before this last adjustment step, model 3, which adjusts for the same covariates except physical activity and BMI, was close to twice as large (beta 0.131, 95% CI 0.101 to 0.162, p < 0.001, n = 14,478). We report both estimates side by side in Table 3 because BMI in particular may lie on the causal pathway between diet and inflammation rather than acting only as a confounder, so the attenuation from model 3 to model 4 is consistent with partial mediation through BMI, partial confounding, or both, and the true unconfounded, unmediated effect likely falls between these two estimates. HEI-2020 and AHEI showed associations of similar magnitude and opposite direction in both models, consistent with higher diet quality relating to lower hsCRP. All three associations attenuated somewhat from model 3 to model 4, but remained statistically significant at every adjustment step (Table 3, Fig 1).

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

A weighted principal component analysis of log hsCRP and the four absolute CBC differential counts, excluding total white blood cell count for the reasons given in Methods, identified a single component with an eigenvalue above 1 (2.10, explaining 41.9% of total variance), and parallel analysis agreed that one component should be retained. All five measures loaded in the same direction on this component, with loadings ranging from 0.360 to 0.536 once oriented so that higher values indicate higher burden, consistent with a single, general inflammatory-burden axis rather than two independent dimensions. All five measures were also positively correlated with each other (Fig 2), with no evidence of the two separate clusters that the ratio-based markers would suggest. As a robustness check, adding total white blood cell count back into the input set still identified a single dominant component (eigenvalue 2.97, 49.5% of variance), showing that the single-component structure did not depend on this specific exclusion, even though white blood cell count itself is excluded from our primary score for the shared-component reasons given in Methods.

**Fig 2. Survey-weighted correlation matrix of hsCRP and the four absolute complete blood count differential measures used in the principal component analysis.**

## Incremental value of the inflammatory burden component beyond hsCRP

In fully adjusted models, the inflammatory burden component, referred to here as PC1, was associated with higher HbA1c, higher fasting glucose, lower HDL cholesterol, higher triglycerides, higher blood pressure, higher BMI, and higher waist circumference (Table 5); because the component is oriented so that higher values correspond to higher levels of all five input measures, a positive PC1 value indicates greater inflammatory burden overall. Every association was statistically significant after false discovery rate correction within this eight-test family, with q values ranging from 4.12 x 10^-3 for systolic blood pressure down to 7.90 x 10^-26 for waist circumference. For example, each one-unit increase in PC1 was associated with 1.61 kg/m^2 higher BMI (95% CI 1.49 to 1.73, q < 0.001) and 1.86 mg/dL lower HDL cholesterol (95% CI 1.57 to 2.15 lower, q < 0.001).

**Table 5. Continuous inflammatory burden component (PC1) and cardiometabolic outcomes, BMI-adjusted.**

| Outcome | Beta | 95% CI | P | Q (BH) |
|---|---|---|---|---|
| HbA1c, % | 0.078 | 0.060, 0.096 | <0.001 | <0.001 |
| Fasting glucose, mg/dL | 1.65 | 1.02, 2.29 | <0.001 | <0.001 |
| HDL, mg/dL | -1.86 | -2.15, -1.57 | <0.001 | <0.001 |
| Triglycerides, mg/dL | 8.60 | 6.33, 10.9 | <0.001 | <0.001 |
| Systolic BP, mmHg | 0.52 | 0.18, 0.87 | 0.004 | 0.004 |
| Diastolic BP, mmHg | 0.51 | 0.27, 0.74 | <0.001 | <0.001 |
| BMI, kg/m^2 | 1.61 | 1.49, 1.73 | <0.001 | <0.001 |
| Waist, cm | 3.89 | 3.57, 4.21 | <0.001 | <0.001 |

Beta is the coefficient per 1-unit increase in PC1 (higher PC1 = higher inflammatory burden). All models adjusted for age, sex, race and ethnicity, income-to-poverty ratio, smoking history, physical activity, cycle, and BMI (BMI omitted as a covariate for the BMI and waist outcomes). The pattern was similar in direction and significance without BMI adjustment, though the magnitude of each association was larger, consistent with BMI partly mediating the relationship between inflammatory burden and these outcomes (full results in S3 Table).

**Fig 3. The inflammatory burden component (PC1) and cardiometabolic outcomes, with 95% confidence intervals, BMI-adjusted.** Higher PC1 indicates higher inflammatory burden; see Table 5 for exact values.

## Head-to-head comparison against simpler CBC-derived markers

Because PC1 is a composite score, we tested directly whether it carried information beyond hsCRP alone, and compared it against three simpler, single-marker alternatives already used in this literature: NLR, SII, and total white blood cell count. For each outcome, we compared a baseline model containing hsCRP alone against four models that each added one of these four markers (Table 6). NLR added statistically significant information beyond hsCRP for three of eight outcomes (HbA1c, HDL, triglycerides), and SII added significant information for none of the eight, so neither ratio index performed consistently as an independent predictor once hsCRP was already in the model. Total white blood cell count, by contrast, added significant information for all eight outcomes, with an increase in weighted pseudo-R-squared that was comparable to, and for HbA1c, fasting glucose, triglycerides, and waist circumference slightly larger than, the increase from adding PC1. PC1 added significant information for all eight outcomes as well, with a larger increase than white blood cell count for HDL, systolic blood pressure, diastolic blood pressure, and BMI. Taken together, these results show that the ratio indices commonly used to summarize CBC-based inflammation are not reliable independent predictors beyond hsCRP in this population, while both PC1 and a simple total white blood cell count are. We therefore present PC1 as a composite summary of inflammatory burden that performs comparably to, rather than uniquely superior to, the single most informative CBC measure available, with the practical advantage of combining information from hsCRP and four differential counts into one interpretable score rather than requiring a choice among several candidate markers.

**Table 6. Head-to-head incremental value beyond hsCRP alone: NLR, SII, white blood cell count, and PC1, BMI-adjusted.**

| Outcome | deltaR2, NLR | Q, NLR | deltaR2, SII | Q, SII | deltaR2, WBC | Q, WBC | deltaR2, PC1 | Q, PC1 |
|---|---|---|---|---|---|---|---|---|
| HbA1c | 0.0010 | 0.003 | 0.0002 | 0.270 | 0.0058 | <0.001 | 0.0048 | <0.001 |
| Fasting glucose | 0.0006 | 0.070 | <0.0001 | 0.693 | 0.0062 | <0.001 | 0.0015 | 0.002 |
| HDL | 0.0021 | 0.003 | 0.0007 | 0.177 | 0.0120 | <0.001 | 0.0133 | <0.001 |
| Triglycerides | 0.0019 | 0.036 | 0.0006 | 0.270 | 0.0091 | <0.001 | 0.0073 | <0.001 |
| Systolic BP | <0.0001 | 0.738 | <0.0001 | 0.647 | 0.0008 | 0.030 | 0.0013 | 0.007 |
| Diastolic BP | 0.0005 | 0.070 | 0.0002 | 0.270 | 0.0011 | 0.018 | 0.0025 | <0.001 |
| BMI | 0.0001 | 0.239 | 0.0001 | 0.647 | 0.0086 | <0.001 | 0.0090 | <0.001 |
| Waist | <0.0001 | 0.801 | 0.0003 | 0.270 | 0.0130 | <0.001 | 0.0119 | <0.001 |

DeltaR2 is the increase in weighted pseudo-R-squared from adding the named marker to a model already containing hsCRP and the full covariate set. Q values are Benjamini-Hochberg corrected separately within each marker's own set of eight outcome tests, since the four markers are four parallel comparisons against the same baseline rather than one pooled hypothesis set.

The comparable magnitudes of PC1 and total white blood cell count in Table 6 raise a direct question: do the two markers carry distinguishable information, or are they simply redundant restatements of the same signal? We tested this directly by fitting both markers together in the same model, alongside hsCRP and the full covariate set, and testing each term while adjusting for the other (Table 7). Total white blood cell count remained a statistically significant predictor after adjusting for PC1 for HbA1c and waist circumference, while PC1 remained significant after adjusting for total white blood cell count for HDL cholesterol, diastolic blood pressure, and BMI; both markers remained significant for fasting glucose, and neither survived mutual adjustment for triglycerides or systolic blood pressure. This outcome-specific pattern indicates that PC1 and total white blood cell count are not interchangeable restatements of a single signal: each carries independent cardiometabolic information for some outcomes, with neither marker dominating uniformly across all eight.

**Table 7. Mutual adjustment of PC1 and total white blood cell count, BMI-adjusted.** Each model includes hsCRP, total white blood cell count, and PC1 together with the full covariate set; the Wald test for each marker is computed adjusting for the other.

| Outcome | P, WBC (adj. PC1) | Q, WBC | P, PC1 (adj. WBC) | Q, PC1 |
|---|---|---|---|---|
| HbA1c | 0.001 | 0.004 | 0.509 | 0.581 |
| Fasting glucose | <0.001 | <0.001 | <0.001 | 0.003 |
| HDL | 0.079 | 0.105 | <0.001 | <0.001 |
| Triglycerides | 0.032 | 0.054 | 0.726 | 0.726 |
| Systolic BP | 0.685 | 0.685 | 0.074 | 0.099 |
| Diastolic BP | 0.147 | 0.168 | 0.003 | 0.006 |
| BMI | 0.034 | 0.054 | 0.001 | 0.004 |
| Waist | <0.001 | 0.001 | 0.035 | 0.057 |

Q values are Benjamini-Hochberg corrected within each marker's own set of eight tests. Total white blood cell count remains an independent predictor (q < 0.05) for HbA1c and waist circumference; PC1 remains an independent predictor for HDL, diastolic blood pressure, and BMI; both remain significant for fasting glucose; neither does for triglycerides or systolic blood pressure.

## Exploratory inflammatory profile

As a secondary, more exploratory step, we fit a Gaussian mixture model to PC1 together with a second, much weaker component retained only to allow a two-dimensional fit. The Bayesian-Information-Criterion-preferred solution had two groups, a smaller group comprising 7.8% of the weighted population and a larger group comprising the remaining 92.2% (S2 Table). This two-group solution agreed poorly with k-means clustering fit to the same two scores, with an adjusted Rand index of 0, indicating essentially no agreement beyond what chance would produce. The two groups also separated almost entirely along the second, weaker component rather than along PC1 (S1 Fig): the mean difference between groups was about 2.0 units on PC2, roughly two standard deviations of that component, compared with a difference of about 0.001 units on PC1, a negligible fraction of its standard deviation. Because the grouping is unstable across clustering methods and is driven by the weak secondary axis rather than by the dominant PC1 axis that carries the incremental cardiometabolic information described above, we do not treat it as a validated inflammatory phenotype, we do not model its association with cardiometabolic outcomes, and we do not carry it into the confirmatory false discovery rate framework used elsewhere in this study. We report its descriptive characteristics in S2 Table for completeness: the smaller group was older, had higher hsCRP, BMI, and NLR, and had two to three times the prevalence of diagnosed diabetes, cardiovascular disease, and cancer, relative to the larger group, a pattern consistent with this split partly tracking existing illness rather than identifying a distinct biological subtype.

## Robustness to diagnosed disease and medication use

Excluding participants with diagnosed diabetes, cardiovascular disease, or cancer, or taking antidiabetic or cholesterol-lowering medication, affected 39.1% of the sample (n = 6,380) and left the DII-hsCRP association essentially unchanged (beta 0.078, 95% CI 0.042 to 0.113, p < 0.001, n = 8,729, compared with 0.079 in the full sample) (S1 Table). In this same restricted sample, PC1 continued to add statistically significant information beyond hsCRP for representative outcomes from each domain, including HDL cholesterol (p < 0.001, n = 8,689) and BMI (p < 0.001, n = 8,727). A further restriction in the two cycles with a precise statin and corticosteroid flag, namely 2015-2016 and 2017-March 2020, adding these two flags to the exclusion criteria, gave a similar DII-hsCRP estimate (beta 0.073, 95% CI 0.029 to 0.117, p = 0.002, n = 6,468).

## Other sensitivity and robustness analyses

The DII-hsCRP association was not explained by acute-phase outliers, since excluding the 1,322 participants with hsCRP above 10 mg/L attenuated the estimate only modestly, from 0.079 in the full sample to 0.067 (p < 0.001) (S1 Table). The association was similar when the two-day-average DII score was used in place of the day-1 score (beta 0.088, p < 0.001, n = 12,444). Multiple imputation of missing covariates gave a result close to the complete-case estimate (beta 0.078, p < 0.001). The estimate was also similar when the Mobile Examination Center weight was used in place of the day-1 dietary and phlebotomy weights (beta 0.086, p < 0.001, n = 14,298), indicating that the primary weight choice did not drive the result. The two representative PC1-outcome models showed the same pattern: under the Mobile Examination Center weight, PC1 remained associated with BMI (beta 1.65, p < 0.001) and HDL cholesterol (beta -1.86, p < 0.001), both close to the primary estimates in Table 5; multiple imputation extended to these two models, with PC1 and the outcome added to the imputed set, gave essentially unchanged estimates (BMI beta 1.61, HDL beta -1.81, both p < 0.001). Covariate missingness in the pooled sample was concentrated in income-to-poverty ratio (1,826 of 16,307 participants, 11.2%), with less than 1% missing for smoking history or physical activity; PC1 itself had no missing values, so this covariate-missingness pattern is the only source of missing data relevant to the PC1-outcome models, aside from the planned fasting subsample restriction for fasting glucose and triglycerides. Full results for all six sensitivity analyses are in S1 Table.

# Discussion

In this nationally representative sample of US adults, a more pro-inflammatory diet, measured by DII, was associated with higher hsCRP, corresponding to 9.9% higher hsCRP per standard deviation of DII, while higher diet quality, measured by HEI-2020 and AHEI, was associated with lower hsCRP. These associations were linear, were stronger in men and more imprecise in women, and were robust to survey cycle, assay bridging, dietary recall method, and the exclusion of participants with diagnosed chronic disease or relevant medication use. A non-redundant measure of inflammatory burden, derived from hsCRP and the four absolute CBC differential counts rather than from ratio indices, identified a single dominant dimension of systemic inflammation that carried information beyond hsCRP alone for every cardiometabolic outcome we tested, performing comparably to the single most informative alternative CBC marker available.

The magnitude and direction of the DII-hsCRP association agree with prior work: a meta-analysis of 13 cross-sectional studies found 25% higher odds of elevated CRP in the most pro-inflammatory DII category compared with the least [5]. Our survey-weighted estimate is drawn from three recent NHANES cycles with a harmonized high-sensitivity assay, and it adds a nationally representative estimate on a percentage scale that is robust to cycle and to a substantial medication and disease exclusion, making it unlikely to reflect the kind of reverse confounding that would arise if diagnosed illness or its treatment were driving both diet and inflammation.

The sex-specific pattern is a notable finding, since the point estimate was more than four times larger in men than in women, and only the estimate in men excluded the null. The confidence interval in women remains wide, so this is better described as an imprecise association rather than firm evidence that diet does not relate to inflammation in women. We cannot determine the mechanism from these data, though possible explanations include sex differences in body composition, in hormonal regulation of inflammatory pathways, or in unmeasured confounding that differs by sex. Future studies with larger female subsamples, or studies that directly model menopausal status and hormone use, should test this association more directly.

A central methodological point in this study concerns the measures commonly used to summarize CBC-based inflammation beyond simple white blood cell count, namely NLR, PLR, MLR, and SII, which are not well suited to identifying independent dimensions of inflammation because they share components by construction. A principal component derived from hsCRP and the four absolute differential counts, with total white blood cell count also excluded because it is itself approximately the sum of those same counts, revealed a single dominant axis, not two independent ones, and this single-axis structure held whether or not white blood cell count was added back into the analysis. This does not mean that hsCRP and the CBC carry identical information. It means that the non-redundant, shared information in this set of measures is well summarized by one continuous score, rather than by a small number of qualitatively distinct biological axes.

The head-to-head comparison against simpler alternatives refines this picture further. PC1 added statistically significant cardiometabolic information beyond hsCRP for every outcome tested, with the largest gains for HDL cholesterol, triglycerides, BMI, and waist circumference. A simple total white blood cell count, however, performed comparably, and for several outcomes somewhat better, than PC1, while NLR added significant information for only three of eight outcomes and SII added none. This is an important qualification of the original motivation for this study: the problem with the common CBC-derived inflammation measures is not that raw blood counts in general fail to add value beyond hsCRP, but that the specific ratio indices built from overlapping components are weak and unreliable predictors once hsCRP is already known, whereas either a simple total count or a properly specified composite score is not. We present PC1 as a practical, interpretable way to combine hsCRP and the full differential into one score, rather than as a uniquely superior measure to every alternative use of the same blood count.

The exploratory group analysis is best read as hypothesis-generating and is reported only in the supplement. A two-group Gaussian mixture solution on the retained components agreed poorly with k-means clustering fit to the same scores, with an adjusted Rand index of 0, indicating essentially no cross-method agreement. The two groups also separated almost entirely along the weak secondary component rather than along PC1, the axis that carries the incremental cardiometabolic information described above, so this grouping should be read as a distinct, unstable cut through the data rather than a discretized version of the main PC1 finding. The smaller group was older and had two to three times the prevalence of diagnosed diabetes, cardiovascular disease, and cancer than the larger group (S2 Table), consistent with this split partly tracking existing illness. Given its instability across clustering methods and its dependence on the weak rather than the dominant axis, we do not model its association with cardiometabolic outcomes and do not present it as a confirmed inflammatory phenotype.

This study has several limitations worth noting carefully, one at a time. The design is cross-sectional, so we cannot establish temporal order between diet, inflammation, and cardiometabolic measures, and reverse causation remains possible, since existing chronic disease can change dietary behavior independent of any causal effect of diet on inflammation; our medication- and disease-exclusion sensitivity analysis addresses confounding by existing diagnosed illness, but it cannot rule out reverse causation from undiagnosed or subclinical disease. The hsCRP assay changed instruments twice during the study period, and although we used the CDC's own bridging equations and the association was similar with and without this bridging, values above 23 mg/L in the 2015-2016 cycle could not be adjusted and were analyzed on their original scale. Fasting glucose and triglycerides were available only in the fasting subsample, which reduced the sample size and statistical power for those two outcomes specifically. The precise statin and corticosteroid medication flags could be constructed for only two of the three cycles, because NCHS discontinued collection of detailed drug-level data in the prescription medication questionnaire for 2021-2023, so our primary medication and disease exclusion instead used self-reported diagnoses and condition-specific medication questions that remained consistent across all three cycles, albeit a coarser classification than a drug-class lookup. The physical activity measure was restricted to the leisure-time domain, to keep it comparable across the 2021-2023 questionnaire redesign, and so does not capture occupational or transportation activity that was captured in the earlier cycles. We used the day-1 dietary examination weight for the two earlier cycles and the dedicated phlebotomy weight for 2021-2023, matching the most restrictive component in each cycle's analytic sample; a sensitivity check using the Mobile Examination Center weight uniformly across all three cycles gave similar estimates for both the primary DII-hsCRP association and representative PC1-outcome models, so this choice does not appear to drive the main results. Residual confounding remains possible beyond what we could measure and adjust for: smoking was captured only as a lifetime binary history rather than current status, dose, or cotinine-confirmed exposure, and we did not have alcohol intake, nonsteroidal anti-inflammatory drug use, or corticosteroid dose as continuous covariates in the primary models. The DII itself carries measurement error from reliance on a single day-1 recall for the primary analysis and from incomplete coverage of the original 45-parameter algorithm, since only 28 parameters had a matching NHANES variable; if these two sources of measurement error are non-differential, meaning unrelated to inflammatory burden itself, both would be expected to attenuate, rather than inflate, the observed associations; we cannot fully rule out differential error, which could bias the estimates in either direction. The incremental gains in weighted pseudo-R-squared from PC1 and from total white blood cell count, while statistically significant for every outcome given our large sample size, were modest in absolute terms, generally under 0.015, so these measures should be understood as adding a real but small increment of population-level information rather than as clinically decisive individual-level predictors. Finally, BMI may act as a mediator between diet, inflammatory burden, and several outcomes, rather than only as a confounder, and while we present models with and without BMI adjustment, the main pattern of incremental value for PC1 was similar in both.

# Conclusion

Dietary inflammatory potential was associated with hsCRP in a linear pattern that was stronger in men and more imprecise in women, in this nationally representative sample of US adults, and this association was robust to survey cycle, assay bridging, dietary recall method, and the exclusion of participants with diagnosed disease or relevant medication use. A non-redundant measure of inflammatory burden, derived from hsCRP and the four absolute complete blood count differential counts rather than from commonly used ratio indices, identified a single dominant dimension of systemic inflammation that added information beyond hsCRP for every cardiometabolic outcome tested, performing comparably to the single most informative alternative CBC marker, total white blood cell count, and considerably better than NLR or SII. A secondary, exploratory grouping built on this measure was unstable across clustering methods and is reported only descriptively, not as a confirmed set of biological phenotypes. These results support deriving inflammatory burden directly from hsCRP and the full differential count, rather than relying on hsCRP alone or on ratio indices built from overlapping components, in future dietary and cardiometabolic research.

# Acknowledgments

This study used data generated by the National Health and Nutrition Examination Survey (NHANES), which is conducted by the National Center for Health Statistics, Centers for Disease Control and Prevention. This study also used the dietaryindex R package and the Food Patterns Equivalents Database.

# Ethics statement

This study is a secondary analysis of publicly available, de-identified NHANES data. NHANES protocols are approved by the NCHS Research Ethics Review Board, and all participants provide written informed consent at the time of data collection. Because the data analyzed here are fully de-identified and in the public domain, this secondary analysis did not require separate institutional review board approval.

# Funding statement

[To be confirmed by author] The author received no specific funding for this work.

# Competing interests

The author has declared that no competing interests exist.

# Author contributions

P. Appiah conceived the study, conducted the data curation, formal analysis, and software implementation, and wrote the original draft and all subsequent revisions.

# Data availability

The NHANES data analyzed in this study are public data files produced by the Centers for Disease Control and Prevention (CDC) and the National Center for Health Statistics (NCHS), available directly from the CDC NHANES data release (https://wwwn.cdc.gov/nchs/nhanes/). For computational convenience, we accessed these files as Parquet-format copies through the jamesjiadazhan/NHANES repository on Hugging Face (https://huggingface.co/datasets/jamesjiadazhan/NHANES, accessed December 2026), a third-party mirror of the same public CDC files. The hsCRP bridging equations used are published in the CDC NHANES HSCRP_L and HSCRP_J data documentation [13,14]. Analysis code is available at https://github.com/barah123/non-redundant-inflammatory-burden-score-cardiometabolic-risk-nhanes.

NHANES data are works of the US government in the public domain. Suggested citation: Centers for Disease Control and Prevention (CDC), National Center for Health Statistics (NCHS). National Health and Nutrition Examination Survey Data. Hyattsville, MD: US Department of Health and Human Services, CDC.

The dietary indices used in this study draw on the Food Patterns Equivalents Database (FPED) and its predecessor, the MyPyramid Equivalents Database (MPED), both produced by the US Department of Agriculture, Agricultural Research Service, Food Surveys Research Group, and in the public domain.

Dietary indices were calculated with the dietaryindex R package, which is released under the MIT license [11].

# References

1. Hotamisligil GS. Inflammation and metabolic disorders. Nature. 2006;444(7121):860-867. doi:10.1038/nature05485

2. Shivappa N, Steck SE, Hurley TG, Hussey JR, Hebert JR. Designing and developing a literature-derived, population-based dietary inflammatory index. Public Health Nutr. 2014;17(8):1689-1696. doi:10.1017/S1368980013002115

3. Chiuve SE, Fung TT, Rimm EB, Hu FB, McCullough ML, Wang M, et al. Alternative dietary indices both strongly predict risk of chronic disease. J Nutr. 2012;142(6):1009-1018. doi:10.3945/jn.111.157222

4. Shams-White MM, Pannucci TE, Lerman JL, Herrick KA, Zimmer M, Mathieu KM, et al. Healthy Eating Index-2020: review and update process to reflect the Dietary Guidelines for Americans, 2020-2025. J Acad Nutr Diet. 2023;123(9):1280-1288. doi:10.1016/j.jand.2023.05.015

5. Hua R, Liang G, Yang F. Meta-analysis of the association between dietary inflammation index and C-reactive protein level. Medicine (Baltimore). 2024;103(19):e38196. doi:10.1097/MD.0000000000038196

6. Song M, Graubard BI, Rabkin CS, Engels EA. Neutrophil-to-lymphocyte ratio and mortality in the United States general population. Sci Rep. 2021;11:464. doi:10.1038/s41598-020-79431-7

7. Mathur K, Kurbanova N, Qayyum R. Platelet-lymphocyte ratio (PLR) and all-cause mortality in general population: insights from National Health and Nutrition Examination Survey. Platelets. 2019;30(8):1036-1041. doi:10.1080/09537104.2019.1571188

8. Hua Y, Sun JY, Lou YX, Sun W, Kong XQ. Monocyte-to-lymphocyte ratio predicts mortality and cardiovascular mortality in the general population. Int J Cardiol. 2023;379:118-126. doi:10.1016/j.ijcard.2023.03.016

9. Hu B, Yang XR, Xu Y, Sun YF, Sun C, Guo W, et al. Systemic immune-inflammation index predicts prognosis of patients after curative resection for hepatocellular carcinoma. Clin Cancer Res. 2014;20(23):6212-6222. doi:10.1158/1078-0432.CCR-14-0442

10. National Center for Health Statistics. National Health and Nutrition Examination Survey, 2015-2018: sample design and estimation procedures. Vital Health Stat 2. 2020;(184):1-35.

11. Zhan JJ, Hodge RA, Dunlop AL, Lee MM, Bui L, Liang D, et al. Dietaryindex: a user-friendly and versatile R package for standardizing dietary pattern analysis in epidemiological and clinical studies. Am J Clin Nutr. 2024;120(5):1165-1174. doi:10.1016/j.ajcnut.2024.08.021

12. Xu Z. Improving the dietaryindex R package: a proposal to include additional components for more accurate DII computation in NHANES. Am J Clin Nutr. 2025;121(1):174-175. doi:10.1016/j.ajcnut.2024.10.023

13. Centers for Disease Control and Prevention (US), National Center for Health Statistics. National Health and Nutrition Examination Survey: high-sensitivity C-reactive protein (HSCRP_L) data documentation, codebook, and frequencies [Internet]. Hyattsville (MD): NCHS; 2024 Sep [cited 2026 Dec 7]. Available from: https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/HSCRP_L.htm

14. Centers for Disease Control and Prevention (US), National Center for Health Statistics. National Health and Nutrition Examination Survey: high-sensitivity C-reactive protein (HSCRP_J) data documentation, codebook, and frequencies [Internet]. Hyattsville (MD): NCHS [cited 2026 Dec 7]. Available from: https://wwwn.cdc.gov/nchs/data/nhanes/public/2017/datafiles/HSCRP_J.htm

15. Hubert L, Arabie P. Comparing partitions. J Classif. 1985;2(1):193-218. doi:10.1007/BF01908075

16. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Methodol. 1995;57(1):289-300. doi:10.1111/j.2517-6161.1995.tb02031.x

# Supporting information

**S1 Table. Robustness and sensitivity analyses for the DII-hsCRP association.** Cited in the main text under Other sensitivity and robustness analyses.

| Analysis | N | Beta | P |
|---|---|---|---|
| Primary (complete case) | 14,298 | 0.0793 | <0.001 |
| Exclude hsCRP > 10 mg/L | 13,159 | 0.0667 | <0.001 |
| Multiple imputation (m = 5) | 16,307 | 0.0776 | <0.001 |
| Two-day-average DII recall | 12,444 | 0.0875 | <0.001 |
| Unbridged hsCRP | 14,298 | 0.0869 | <0.001 |
| Exclude diagnosed disease/medication | 8,729 | 0.0778 | <0.001 |
| Exclude disease/medication + precise statin/steroid (2 cycles) | 6,468 | 0.0727 | 0.002 |
| Mobile Examination Center weight (in place of dietary/phlebotomy weight) | 14,298 | 0.0858 | <0.001 |

**S2 Table. Descriptive characteristics of the exploratory two-group inflammatory split, and the Gaussian-mixture clustering procedure.** The two-group split is a secondary, descriptive analysis only (see Exploratory inflammatory profile); no cardiometabolic outcome models were fit to it.

| Characteristic | Overall | Group 1 (7.8%, higher burden) | Group 2 (92.2%, lower burden) |
|---|---|---|---|
| N (unweighted) | 16,307 | 1,397 | 14,910 |
| Age, years | 48.5 (0.4) | 57.5 (0.8) | 47.8 (0.4) |
| BMI, kg/m^2 | 29.6 (0.1) | 31.2 (0.4) | 29.5 (0.1) |
| Waist circumference, cm | 100.7 (0.3) | 107.3 (0.8) | 100.1 (0.3) |
| Income-to-poverty ratio | 3.1 (0.1) | 3.0 (0.1) | 3.1 (0.1) |
| Female, % | 51.8 (0.6) | 42.1 (1.8) | 52.6 (0.6) |
| Ever smoker, % | 41.8 (0.7) | 50.8 (2.2) | 41.1 (0.8) |
| Meets physical activity guideline, % | 44.0 (1.0) | 34.0 | 44.8 |
| hsCRP, mg/L, median (IQR) | 1.90 (0.87, 4.20) | 5.86 (2.76, 12.31) | 1.74 (0.82, 3.77) |
| WBC, 1000 cells/uL, median (IQR) | 7.0 (5.8, 8.4) | 7.1 (5.7, 9.8) | 6.9 (5.8, 8.4) |
| NLR, median (IQR) | 1.96 (1.50, 2.60) | 3.43 (2.58, 4.53) | 1.90 (1.46, 2.46) |
| Diagnosed diabetes, % | 11.5 | 23.0 | 10.5 |
| Diagnosed cardiovascular disease, % | 9.7 | 22.9 | 8.6 |
| Diagnosed cancer, % | 11.5 | 22.1 | 10.6 |
| Antidiabetic medication, % | 10.5 | 20.3 | 9.7 |
| Cholesterol-lowering medication, % | 20.3 | 30.4 | 19.5 |

Values are survey-weighted mean (standard error), percentage, or median (interquartile range). The Overall column (n = 16,307) excludes the 12 participants with white blood cell count above 20 x 10^3 cells/uL who were not assigned a group (see Methods). Group percentages are weighted population shares. The group split was fit with a Gaussian mixture model (BIC-selected, two groups) on PC1 and a second, much weaker component (PC2) included only to allow a two-dimensional fit; it agreed poorly with k-means clustering on the same scores (adjusted Rand index 0) and separated almost entirely along PC2 rather than PC1.

**S3 Table. Continuous inflammatory burden component (PC1) and cardiometabolic outcomes, without BMI adjustment.** Parallels Table 5; models adjust for age, sex, race and ethnicity, income-to-poverty ratio, smoking history, physical activity, and cycle, but not BMI.

| Outcome | Beta | 95% CI | Q (BH) |
|---|---|---|---|
| HbA1c, % | 0.111 | 0.094, 0.127 | <0.001 |
| Fasting glucose, mg/dL | 3.01 | 2.43, 3.60 | <0.001 |
| HDL, mg/dL | -2.77 | -3.06, -2.47 | <0.001 |
| Triglycerides, mg/dL | 11.6 | 9.47, 13.8 | <0.001 |
| Systolic BP, mmHg | 0.74 | 0.40, 1.07 | <0.001 |
| Diastolic BP, mmHg | 0.93 | 0.71, 1.14 | <0.001 |
| BMI, kg/m^2 | 1.61 | 1.49, 1.73 | <0.001 |
| Waist, cm | 3.89 | 3.57, 4.21 | <0.001 |

**S1 Fig. The exploratory two-group inflammatory split in the plane of PC1 and PC2.** Points are individual participants; large circles are group centroids. The groups separate along the vertical axis (PC2), not the horizontal axis (PC1), which is the basis for treating this split as secondary and descriptive rather than as a validated phenotype built on the primary PC1 finding.

**S1 Checklist. STROBE statement for cross-sectional studies, completed for this manuscript.**
