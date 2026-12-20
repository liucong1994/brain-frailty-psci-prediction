# MRI Brain Frailty Score and Early Prediction of Post-Stroke Cognitive Impairment (PSCI)

Analysis code for the manuscript:

**"MRI Brain Frailty and Early Prediction of Post-Stroke Cognitive Impairment: A Four-Centre Cohort Study With External, Temporal, and Domain-Specific Validation"**
(submitted to *Journal of Clinical Medicine*)

## Overview

Retrospective four-centre cohort of 995 adults with acute ischaemic stroke (development centres A–C, n=785; external validation centre D, n=210). A composite MRI brain frailty score (0–10) was evaluated as a prespecified predictor of 3-month PSCI (education-adjusted MoCA <26) on top of eight clinical, inflammatory, and nutritional predictors. The model was developed with multiple imputation (mice, m=20) and 500-bootstrap optimism correction, locked, and evaluated externally, temporally (2020–2023 vs 2024–2025), and by leave-one-centre-out validation. Secondary analyses covered incremental value (ΔAUC/IDI/NRI), component-wise contributions, four cognitive domain outcomes, a two-week landmark update, decision curve analysis, and 14 sensitivity analyses.

## Repository contents (`R/`)

| Script | Content |
|---|---|
| `01_data_neat.R` | Data cleaning, derived variables, eligibility flags |
| `02_model_primary.R` | Multiple imputation and primary model (Model A) fitting in the development cohort |
| `03_internal_validation.R` | 500-bootstrap internal validation, optimism correction, uniform shrinkage, model locking |
| `04_validation.R` | External validation in centre D (locked model; blinded imputation; complete case; recalibration) |
| `05_bfs_components.R` | Incremental value and head-to-head comparison of brain frailty components |
| `06_domains.R` | Cognitive domain outcomes and interaction testing |
| `07_landmark.R` | Two-week landmark analysis (Model A-L vs Model B) |
| `08_sensitivity.R` | 14 prespecified sensitivity analyses |
| `09_descriptive.R` | Descriptive statistics (Table 1, cohort comparisons) |
| `10_fig_flow.R` – `16_fig_supp.R` | Figures 1–6 and Supplementary Figures S1–S2 |
| `17_tables.R` | All main and supplementary tables |
| `18_export_figure_data.R` | Export of figure source data |
| `utils_model.R`, `utils_fig.R` | Shared modelling and plotting utilities |

## Environment

- R 4.6.1; key packages: `tidyverse`, `mice`, `pROC`, `rms`-style modelling via base `glm`, bootstrap and cross-validation implemented in the scripts above.

## Data availability

The de-identified dataset is available to qualified researchers on reasonable request to the corresponding author, subject to a data-use agreement and approval from the participating centres (see the manuscript's Data Availability Statement).

## Funding

New Round of Xuzhou "Pengcheng Talent Program" — High-level Healthcare Talent Recruitment and Development Project (No. 2025TD14).

## Correspondence

Wensu Yu, Department of Neurology, Xuzhou Xinjiankang Geriatric Hospital, Xuzhou, China. 1640356261@qq.com
