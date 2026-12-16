# Predicting CD34⁺ cell yield during peripheral blood stem cell apheresis

Analysis code and research calculator accompanying the manuscript by Gisterå and Lindahl (under revision). This repository provides methodological transparency and a portable implementation of the fitted prediction models.

**[Open the CD34⁺ yield calculator — Version 1.0](https://hanneslindahl.github.io/cd34-pred/)** · English / Svenska

## Data availability

The individual-level clinical registry data are not included in this repository and cannot be publicly shared because of confidentiality and data protection requirements. The confidential record-level data correction instructions are also not distributed. The complete statistical analyses therefore cannot be independently reproduced from this repository alone.

The analysis code documents the methods actually used in the revised study, including data preparation, cohort selection, model development, internal validation, sensitivity analyses, interim measurements, prediction intervals, and calculation of results for manuscript tables and figures. The fitted model specification, prediction functions, calculator and synthetic verification cases can be inspected and evaluated without access to the registry dataset.

## Analysis code

- `CD34_pred_full.R`: definitive revised analysis. Replaces the original submitted-manuscript analysis script.
- `cd34_revision_exploration_public.R`: historical, exploratory model comparisons that informed the revision, including comparisons of eligibility restrictions, model forms and candidate predictors. These analyses used the original pre-manual-curation registry snapshot and are not the definitive validation. Provisional interim models and record-level diagnostic printouts are omitted; final interim analyses are in `CD34_pred_full.R`.

Analyses were performed in R 4.5.0. Required packages for the definitive script are `dplyr`, `ggplot2`, `lme4`, `slider` and `tidyr`; the exploration script also uses base R's `splines` package.

The definitive analysis retains the data-curation algorithm, but reads confidential exclusion and correction instructions separately rather than embedding them in the code. Three procedures with confirmed irrecoverable errors were excluded, and four values in four other procedures were corrected before analytical cohort selection. No restriction on observed CE2 was imposed in the primary analysis. The clinical PB CD34⁺ modeling range was 2–200 cells/µL (equivalently ×10⁶/L). Sensitivity analyses examined the effect of restricting CE2 to 0.1–1.1. The final model cohort comprises 1,629 procedures from 924 individuals; 319 procedures from 306 individuals had usable interim measurements.

The definitive script expects the original private RDS and a private RDS list containing the correction instructions. Authorized analysts can specify the locations using `CD34_PRIVATE_DATA` and `CD34_PRIVATE_CORRECTIONS`. The default locations are `data/data_clean_final.rds` and `data/manual_corrections_private.rds`, respectively. The correction list contains `exclusions` and `corrections` data frames; the required columns are documented in the script. `CD34_PRIVATE_OUTPUT` specifies the local output directory (default `revision_final`). Run the script from the repository root with the authorized inputs; keep data, corrections, generated analysis outputs and audit records outside the public repository. Historical exploration has a separate `CD34_EXPLORATION_OUTPUT` setting. No private inputs should be committed to GitHub.

### Analysis outputs and manuscript mapping

The output filenames below are stems of locally generated files, not additional files distributed in this repository. Results were formatted into publication tables separately.

| Manuscript item | Analysis output(s) |
| --- | --- |
| Figure 1 | `Figure1_publication_flow_counts`, `Figure1_publication_exclusion_counts`, `Figure1_flow` |
| Table 1 | `Table1_baseline_long`, `Table1_baseline_wide` |
| Table 2 | `Table2_CE2_coefficients`, `Table2_model_summary` |
| Table 3 | `Table3_primary_prediction`, `Table3_incremental_value` |
| Table 4 | `Table4_remaining_yield`, `Table4_final_yield` |
| Table S1 | `TableS_missing_and_excluded`, exclusion and missingness audits |
| Table S2 | `TableS_univariable_CE2` |
| Table S3 | `TableS_mixed_CE2`, `TableS_mixed_summary` |
| Table S4 | `TableS_CE2_sensitivity`, `audit_restricted_training_same_test` |
| Table S5 | `TableS_age_*` |
| Table S6 | `TableS_interval_coverage` |
| Table S7 | `TableS_interim_characteristics`, `audit_interim_by_group` |
| Table S8 | `Interim_PI_extended_*` |
| Figures 2–3, S1–S3 | `publication_figures/` |

The manuscript flow starts before confidential manual curation, whereas the detailed analytical exclusion summaries start after it. The published flow counts include the three irrecoverable errors in the first exclusion step. CE2 coefficients are calculated on the fractional scale; conversion to percentage points and scaling of predictor increments are presentation steps. The calibration-decile output is retained as supporting material for Figure S2, not a separately numbered supplementary table.

## CD34⁺ yield calculator — Version 1.0

The self-contained application is available through GitHub Pages or by opening `docs/index.html` locally. No installation, registry data or R environment is required. All entered values are processed locally in the browser; the calculator does not transmit or store entered clinical values. Do not enter patient identifiers.

The English and Swedish interface supports pre-apheresis yield prediction and updating after an interim collection sample. Both decimal separators are accepted; changing the language preserves entered values. Swedish B-CD34⁺ units are ×10⁶/L, numerically equivalent to cells/µL.

### Model specification

The model expresses CE2 as a fraction. Absolute yield in millions of cells is predicted from pre-apheresis PB CD34⁺ concentration (cells/µL), processed blood volume (L, excluding anticoagulant) and individualized predicted CE2. The CE2 regression uses disease/donor category, hemoglobin and white blood cell count. Normalization by body weight converts absolute yield to millions of cells/kg.

The interim update adds the measured interim dose to the predicted additional dose. Recalibrated remaining CE2 is calculated as:

```
remaining_CE2 = max(0, -0.0688881711012488 + 0.965142544369082 * baseline_predicted_CE2)
```

Measured interim CE2 is not a predictor in this model. The selected interim interval scales empirical residual quantiles with predicted remaining yield. For transparency, the constant CE2 comparator and target-volume function remain in the underlying source, but are not exposed in the user interface. The full model specification also retains the combined interim model and constant-width interim interval comparator.

The files in `model/` contain the final fitted specification (`model_spec.rds`, `model_spec.txt`, `model_spec.json`) and the portable R numerical reference (`predict_cd34.R`). The published calculator Version 1.0 uses the statistical specification originally exported as `model_spec_v2.rds`; the internal specification version is not the application release version. The definitive analysis generates a fresh `model_spec_v2.rds` and text export in its private output directory and compares them with the deployed RDS when available.

### Validation and limitations

The model was developed and internally validated in a retrospective single-center cohort. It has not been externally or prospectively validated. This is a research tool, not a recommendation for safe processed volumes, a stopping rule or a substitute for clinical judgment. Applicable institutional and regulatory requirements must be considered before clinical deployment.

The pre-apheresis interval achieved 95.1% overall internal coverage in the main cohort. In the interim subset, the selected scaled interval achieved 94.4% overall coverage and a 50.9% median paired reduction in interval width relative to the pre-apheresis interval; coverage in the latest sampling tertile was 89.6%. Interval development and selection were exploratory. These are aggregate internal-validation results, not guaranteed individual probabilities.

Final product CD34⁺ enumeration excludes nonviable cells, whereas interim enumeration does not. Final measured viable yield can consequently be below measured interim yield; the interim interval permits this. Actual sampling volume is entered in the application, whereas the retrospective development analysis estimated sampling volume from elapsed collection time and total volume. The models were developed conditional on observed processed volume, not prospectively validated as stopping rules. The graph shows separate final-yield projections rather than a simultaneous confidence band or a validated intraprocedural trajectory.

Recipient-weight dose conversion is arithmetic. Prediction intervals were developed on the collection-individual weight scale; when both weights are known, the intervals can be rescaled to recipient weight but have not been separately validated on that scale. For allogeneic pre-apheresis point predictions, recipient weight alone is sufficient. Donor weight is required for prediction intervals, and recipient weight is required to interpret allogeneic interim dose input.

Displayed numerical intervals are suppressed outside the observed predicted-yield and total-volume calibration ranges and, for interim predictions, outside the observed sampling-fraction range. These ranges are not clinical safety limits. The interface also warns about extrapolation in other baseline variables. The portable R reference evaluates the mathematical formulas; interface-specific range suppression is implemented separately.

### Numerical verification

- `node tests/verify.js`: verifies JavaScript prediction formulas and original interval examples.
- `source('tests/verify_R.R')`: run in R from the repository root to verify the portable numerical implementation against the supplied binary model specification and synthetic reference cases. No clinical registry data are required.

Independent R verification was completed successfully: `PASS: 180 synthetic point and interval scenarios.` Browser smoke tests exercised both calculation modes, language switching, decimal comma inputs, missing donor weight and out-of-range sampling. These software tests verify numerical implementation, not clinical validity or the reproducibility of the full registry-based analysis.

### Deployment

`docs/index.html` is self-contained and is served through GitHub Pages. After an intentional source change, rebuild with `node build.js` from the repository root. Do not replace the published model specification with a preliminary analysis export. Keep the approved model files and verification cases with each calculator release. Cite the accompanying manuscript once publication details are available.
