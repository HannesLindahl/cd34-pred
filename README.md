# Predicting CD34⁺ cell yield during stem cell leukapheresis

This repository contains the R code used for the analyses presented in the manuscript:

> **Predicting CD34⁺ cell yield during stem cell leukapheresis: determinants, uncertainty, and the value of interim collection measurements.**

The purpose of this repository is to provide transparent reporting of the statistical analyses performed for the study and to facilitate reproducibility of the reported tables and figures.

## Data availability

**The dataset used in this study is not included in this repository.**

The study data are derived from a clinical registry containing patient and donor information and cannot be publicly shared. The repository therefore contains the analysis code but not the underlying study dataset.

The script `CD34_pred_full.R` documents the data preparation, statistical analyses, model development, validation, and generation of the tables and figures reported in the manuscript.

## Software

The analyses were performed using **R version 4.5.0**.

# CD34+ yield calculator — version 1.0
Open `docs/index.html` in a browser. All calculations are local; no network or patient identifiers. Not externally or prospectively validated; no safe-volume or stopping-rule recommendation.

## Model and limitations
Uses the supplied v2 model specification, individualized CE2, recalibrated baseline remaining CE2 and scaled interim-specific residual interval. The interim interval had 94.4% overall internal coverage, 89.6% in the latest sampling tertile. Final yield excludes nonviable cells; interim dose does not. Actual sampling volume is an implementation difference from the retrospective study. Recipient-weight dose conversion is arithmetic; donor weight is needed to rescale intervals. No donor weight means point estimates only. Intervals are suppressed outside observed predicted yield, total volume and (for interim) sampling fraction ranges. These are not safety limits. The user interface provides only pre-apheresis yield and interim update modes. The constant CE2 and target-volume functions remain in the underlying source for reproducibility but are not exposed in the interface. English and Swedish are available; both decimal separators are accepted and language changes preserve input values.

## Verification
`node tests/verify.js` checks numerical formulas, including the original interval examples. `source('tests/verify_R.R')` in RStudio from this directory checks 180 synthetic cases against the supplied binary RDS. R runtime verification remains pending; the JavaScript model was built from the text export checked against the prior JSON and new coefficients. The R reference function is updated to version 2.0. No registry data required. Browser smoke tests exercised both modes, language switching, decimal comma inputs, missing donor weight and out-of-range sampling.

## Deployment
`docs/index.html` is self-contained and deployable. Rebuild with `node build.js` after modifying template, engine or JSON. Publish docs/ using GitHub Pages or host the standalone HTML. Do not upload private registry scripts or audit logs. Complete R verification, interface review, institutional/regulatory review and add publication citation before public release.

### Version 1.0 release notes
Swedish clinical terminology and units updated; 1 cell/µL equals 10⁶ cells/L, so input values are unchanged. Custom numeric arrows support both decimal separators and keyboard up/down. The model and tests are unchanged. The simplified interface omits detailed validation statistics; important limitations remain documented here: scaled interim intervals had 94.4% overall internal coverage, 89.6% in the latest sampling tertile. Final viable yield can be below the interim dose (interim enumeration does not exclude nonviable cells). Actual sampling volume is entered in the interface; development used estimated sampling volume. Neither model is externally or prospectively validated. Recipient-normalized intervals are rescaled from the collection-weight scale and were not separately validated. Recalibrated remaining CE2 = max(0, −0.0688881711012488 + 0.965142544369082 × baseline predicted CE2), using fractions; measured interim CE2 is not a predictor in this model.
