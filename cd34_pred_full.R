############################################################
## 01. DATA IMPORT AND INITIAL COHORT DEFINITION
##
## Purpose:
##   - Import the registry dataset
##   - Apply predefined data-quality and modelling-range
##     exclusions
##   - Generate cohort counts for Figure 1
##   - Generate Supplementary Figure S1
##
## Note:
##   The original patient-level dataset is not included in
##   the public repository. The path below should therefore
##   be adapted to the local data location.
############################################################


## Packages ------------------------------------------------

library(readr)
library(dplyr)
library(ggplot2)


## Data import ------------------------------------------------

data_path <- "data/data_clean_final.rds"

if (!file.exists(data_path)) {
  stop(
    "The analysis dataset was not found. ",
    "Because the patient-level dataset is not distributed with ",
    "the repository, please specify the local path to the dataset."
  )
}

data_raw <- readRDS(data_path)

## Initial cohort ---------------------------------------------

n_start <- nrow(data_raw)


############################################################
## Apply predefined exclusions sequentially
############################################################

## 1. Missing collection efficiency

data_analysis <- data_raw %>%
  filter(!is.na(ce))

n_ce <- nrow(data_analysis)


## 2. ## Prespecified CE2 range: >0.1 and <1.1

ce_lower <- 0.1
ce_upper <- 1.1

data_analysis <- data_analysis %>%
  filter(
    ce >= ce_lower,
    ce <= ce_upper
  )

n_ce_valid <- nrow(data_analysis)


## 3. Prespecified modelling range for pre-apheresis
##    peripheral blood CD34+ concentration

cd34_lower <- 2
cd34_upper <- 200

data_analysis <- data_analysis %>%
  filter(
    mon_cd34 >= cd34_lower,
    mon_cd34 <= cd34_upper
  )

n_cd34_range <- nrow(data_analysis)


############################################################
## Cohort flow
############################################################

cohort_flow <- tibble(
  stage = c(
    "Initial registry cohort",
    "Collection efficiency available",
    "Collection efficiency within predefined range",
    "Pre-apheresis CD34+ within predefined modelling range"
  ),
  n = c(
    n_start,
    n_ce,
    n_ce_valid,
    n_cd34_range
  )
)

cohort_flow

############################################################
## Exclusion audit
############################################################

exclusion_audit <- data_raw %>%
  mutate(
    exclusion = case_when(
      is.na(ce) ~ "Missing collection efficiency",
      
      !is.na(ce) &
        (ce <= ce_lower | ce >= ce_upper) ~
        "Collection efficiency outside predefined range",
      
      !is.na(ce) &
        ce > ce_lower &
        ce < ce_upper &
        (mon_cd34 < cd34_lower | mon_cd34 > cd34_upper) ~
        "Pre-apheresis CD34+ outside predefined modelling range",
      
      TRUE ~ "Included"
    )
  ) %>%
  count(exclusion)

exclusion_audit

############################################################
## Supplementary Figure S1
## Distribution of collection efficiency
############################################################

figure_S1 <- ggplot(
  data_analysis,
  aes(x = ce)
) +
  geom_histogram(
    bins = 40,
    boundary = 0,
    fill = "steelblue",
    alpha = 0.25
  ) +
  labs(
    x = expression("Collection efficiency (CE2)"),
    y = "Number of procedures"
  ) +
  theme_classic(base_size = 12)

figure_S1

############################################################
## SUPPLEMENTARY TABLE S1
## Univariable associations with collection efficiency
##
## Purpose:
##   Examine univariable associations between collection
##   efficiency (CE2) and clinical, treatment-related,
##   demographic, and laboratory variables.
##
## Notes:
##   - Analyses are descriptive/univariable and are not used
##     as an automatic variable-selection procedure.
##   - Continuous predictors are scaled to clinically
##     interpretable units before regression.
##   - Processed blood volume and collected CD34+ yield are
##     not included because they are mathematically embedded
##     in the definition of collection efficiency.
############################################################


############################################################
## 1. Construct analysis dataset
############################################################

data_s1 <- data_analysis %>%
  
  mutate(
    
    ## Healthy donor indicator
    is_donor = if_else(
      typ_individ == "Donator",
      1,
      0,
      missing = NA_real_
    )
    
  ) %>%
  
  select(
    ce,
    mon_cd34,
    weight_kg,
    age,
    sex,
    is_donor,
    group,
    first_harvest_day,
    collection_after_chemo,
    plerixafor_used,
    day_after_chemo,
    gcsf_days,
    gcsf_total_me_kg,
    mon_hct,
    mon_hb,
    mon_platelets,
    LPK_new,
    mon_mnc,
    gran_pct_calc
  )


############################################################
## 2. Variable labels
############################################################

labels <- c(
  
  age                    = "Age (years)",
  sex                    = "Sex",
  is_donor               = "Healthy donor",
  group                  = "Disease category",
  weight_kg              = "Body weight (kg)",
  
  first_harvest_day      = "First collection day",
  collection_after_chemo = "Collection after chemotherapy",
  plerixafor_used        = "Plerixafor mobilization",
  day_after_chemo        = "Days after chemotherapy",
  
  gcsf_days              = "Duration of G-CSF mobilization (days)",
  gcsf_total_me_kg       = "Cumulative G-CSF dose (MU/kg)",
  mon_cd34               = "Peripheral blood CD34+ concentration (per 10 cells/µL)",
  LPK_new                = "White blood cell count (per 10 ×10⁹/L)",
  mon_mnc                = "Mononuclear cells (per 10%)",
  gran_pct_calc          = "Granulocytes (per 10%)",
  mon_hb                 = "Hemoglobin (per 10 g/L)",
  mon_hct                = "Hematocrit (%)",
  mon_platelets           = "Platelet count (per 100 ×10⁹/L)"
  
)


############################################################
## 3. Define variable types
############################################################

continuous_vars <- c(
  
  "age",
  "weight_kg",
  "mon_cd34",
  "mon_hb",
  "mon_hct",
  "mon_platelets",
  "LPK_new",
  "mon_mnc",
  "gran_pct_calc",
  "gcsf_days",
  "gcsf_total_me_kg",
  "day_after_chemo"
  
)

categorical_vars <- c(
  
  "sex",
  "is_donor",
  "group",
  "first_harvest_day",
  "collection_after_chemo",
  "plerixafor_used"
  
)


############################################################
## 4. Scaling factors for continuous predictors
############################################################
##
## Regression coefficients are therefore expressed per:
##   - 10 years of age
##   - 10 kg body weight
##   - 10 cells/µL peripheral blood CD34+
##   - 10 g/L hemoglobin
##   - 100 ×10^9/L platelets
##   - 10 ×10^9/L white blood cells
##   - 10% mononuclear cells
##   - 10% granulocytes
##   - original units for remaining continuous variables
############################################################

scale_factor <- c(
  
  age              = 10,
  weight_kg        = 10,
  mon_cd34         = 10,
  mon_hb           = 10,
  mon_platelets    = 100,
  LPK_new          = 10,
  mon_mnc          = 10,
  gran_pct_calc    = 10,
  mon_hct          = 1,
  gcsf_days        = 1,
  gcsf_total_me_kg = 1,
  day_after_chemo  = 1
  
)


############################################################
## 5. Univariable regression function
############################################################

uni_ce <- function(var) {
  
  ## Complete cases for the current predictor
  dat <- data_s1 %>%
    select(ce, all_of(var)) %>%
    filter(complete.cases(.))
  
  
  ## Missingness
  n_complete <- nrow(dat)
  n_missing  <- nrow(data_s1) - n_complete
  pct_missing <- 100 * n_missing / nrow(data_s1)
  
  
  ##########################################################
  ## Continuous predictor
  ##########################################################
  
  if (var %in% continuous_vars) {
    
    ## Scale to clinically interpretable units
    dat$x <- dat[[var]] / scale_factor[[var]]
    
    ## Univariable linear regression
    fit <- lm(
      ce ~ x,
      data = dat
    )
    
    coef_table <- summary(fit)$coefficients
    
    tibble(
      
      Variable = labels[[var]],
      
      Estimate = coef_table["x", "Estimate"],
      
      CI_low = confint(fit)["x", 1],
      
      CI_high = confint(fit)["x", 2],
      
      R2 = summary(fit)$r.squared,
      
      P = coef_table["x", "Pr(>|t|)"],
      
      `Complete cases` = n_complete,
      
      `Missing (%)` = pct_missing
      
    )
    
    
    ##########################################################
    ## Categorical predictor
    ##########################################################
    
  } else {
    
    dat$x <- factor(dat[[var]])
    
    ## Univariable linear regression
    fit <- lm(
      ce ~ x,
      data = dat
    )
    
    tibble(
      
      Variable = labels[[var]],
      
      ## No single regression coefficient is reported for
      ## multi-level categorical predictors.
      Estimate = NA_real_,
      
      CI_low = NA_real_,
      
      CI_high = NA_real_,
      
      ## Overall model R2
      R2 = summary(fit)$r.squared,
      
      ## Omnibus P value
      P = anova(fit)$`Pr(>F)`[1],
      
      `Complete cases` = n_complete,
      
      `Missing (%)` = pct_missing
      
    )
  }
}


############################################################
## 6. Run all univariable analyses
############################################################

S1 <- bind_rows(
  lapply(names(labels), uni_ce)
)


############################################################
## 7. Format supplementary table
############################################################

S1 <- S1 %>%
  
  mutate(
    
    Estimate = round(
      Estimate,
      3
    ),
    
    CI = if_else(
      is.na(CI_low),
      "",
      sprintf(
        "%.3f to %.3f",
        CI_low,
        CI_high
      )
    ),
    
    R2 = round(
      R2,
      3
    ),
    
    P = format.pval(
      P,
      digits = 3,
      eps = 0.001
    ),
    
    `Missing (%)` = sprintf(
      "%.1f",
      `Missing (%)`
    )
    
  ) %>%
  
  select(
    Variable,
    Estimate,
    CI,
    R2,
    P,
    `Complete cases`,
    `Missing (%)`
  )


############################################################
## 8. Export supplementary table
############################################################

# write.csv2(
#   S1,
#   "results/table_S1_univariable_CE.csv",
#   row.names = FALSE
# )


############################################################
## SUPPLEMENTARY FIGURE S2
## Univariable associations between categorical variables
## and collection efficiency
##
## Purpose:
##   Visualize the direction and distribution of collection
##   efficiency across categorical variables showing
##   significant univariable associations in Table S1.
##
## Note:
##   P values are from the corresponding univariable
##   linear regression models reported in Table S1.
############################################################


############################################################
## 1. Variables to display
############################################################

cat_vars <- c(
  "sex",
  "is_donor",
  "group",
  "first_harvest_day",
  "collection_after_chemo",
  "plerixafor_used"
)


############################################################
## 2. Display labels
############################################################

titles <- c(
  sex                    = "Sex",
  is_donor               = "Healthy donor",
  group                  = "Disease category",
  first_harvest_day      = "First collection day",
  collection_after_chemo = "Collection after chemotherapy",
  plerixafor_used        = "Plerixafor mobilization"
)


############################################################
## 3. Function to generate individual panels
############################################################

make_boxplot <- function(var) {
  
  
  ##########################################################
  ## Analysis dataset
  ##########################################################
  
  dat <- data_s1 %>%
    select(
      ce,
      all_of(var)
    ) %>%
    tidyr::drop_na()
  
  
  ##########################################################
  ## Define factor levels and labels
  ##########################################################
  
  if (var == "group") {
    
    dat$group <- factor(
      dat$group,
      levels = c(
        "Donator",
        "myelom",
        "lymfom",
        "solida",
        "neuro"
      ),
      labels = c(
        "Healthy donor",
        "Myeloma",
        "Lymphoma",
        "Solid tumor",
        "Neurological"
      )
    )
    
  }
  
  
  if (var == "is_donor") {
    
    dat$is_donor <- factor(
      dat$is_donor,
      levels = c(0, 1),
      labels = c(
        "Patient",
        "Donor"
      )
    )
    
  }
  
  
  if (var == "collection_after_chemo") {
    
    dat$collection_after_chemo <- factor(
      dat$collection_after_chemo,
      levels = c(FALSE, TRUE),
      labels = c(
        "No",
        "Yes"
      )
    )
    
  }
  
  
  if (var == "plerixafor_used") {
    
    dat$plerixafor_used <- factor(
      dat$plerixafor_used,
      levels = c(FALSE, TRUE),
      labels = c(
        "No",
        "Yes"
      )
    )
    
  }
  
  
  if (var == "first_harvest_day") {
    
    dat$first_harvest_day <- factor(
      dat$first_harvest_day,
      levels = c(TRUE, FALSE),
      labels = c(
        "Yes",
        "No"
      )
    )
    
  }
  
  
  ## Sex
  if (var == "sex") {
    dat$sex <- factor(
      dat$sex,
      levels = c("Kvinna", "Man"),
      labels = c("Female", "Male")
    )
  }
  
  
  ##########################################################
  ## Univariable model
  ##########################################################
  
  fit <- lm(
    reformulate(
      termlabels = var,
      response = "ce"
    ),
    data = dat
  )
  
  pvalue <- anova(fit)$`Pr(>F)`[1]
  
  
  ##########################################################
  ## Plot
  ##########################################################
  
  ggplot(
    dat,
    aes(
      x = .data[[var]],
      y = ce
    )
  ) +
    
    geom_boxplot(
      fill = "#4682B440",
      outliers = FALSE
    ) +
    
    geom_jitter(
      width = 0.20,
      alpha = 0.10,
      size = 0.8
    ) +
    
    labs(
      title = titles[[var]],
      subtitle = paste0(
        "Univariable P = ",
        format.pval(
          pvalue,
          digits = 2,
          eps = 0.001
        )
      ),
      x = NULL,
      y = "Collection efficiency (CE2)"
    ) +
    
    theme_classic(
      base_size = 10
    ) +
    
    theme(
      plot.title = element_text(
        face = "bold"
      ),
      plot.subtitle = element_text(
        size = 7
      ),
      axis.text.x = element_text(
        angle = 0,
        hjust = 0.5
      )
    )
}


############################################################
## 4. Generate panels
############################################################

plots <- lapply(
  cat_vars,
  make_boxplot
)


############################################################
## 5. Combine panels
############################################################

figure_S2 <- patchwork::wrap_plots(
  plots,
  ncol = 2
)


figure_S2


############################################################
## Supplementary Figure S3
## Univariable associations between continuous variables
## and collection efficiency (CE2)
############################################################

library(dplyr)
library(ggplot2)
library(patchwork)

############################################################
## Variables included
############################################################

continuous_vars <- c(
  "age",
  "weight_kg",
  "mon_cd34",
  "mon_hb",
  "mon_hct",
  "mon_platelets",
  "LPK_new",
  "mon_mnc",
  "gran_pct_calc",
  "gcsf_days",
  "gcsf_total_me_kg",
  "day_after_chemo"
)


############################################################
## Display labels
############################################################

titles <- c(
  age = "Age",
  weight_kg = "Body weight",
  mon_cd34 = "Peripheral blood CD34+",
  mon_hb = "Hemoglobin",
  mon_hct = "Hematocrit",
  mon_platelets = "Platelet count",
  LPK_new = "White blood cell count",
  mon_mnc = "Mononuclear cells",
  gran_pct_calc = "Granulocytes",
  gcsf_days = "Duration of G-CSF mobilization",
  gcsf_total_me_kg = "Cumulative G-CSF dose",
  day_after_chemo = "Days after chemotherapy"
)


############################################################
## Axis labels
############################################################

x_labels <- c(
  age = "Age (years)",
  weight_kg = "Body weight (kg)",
  mon_cd34 = "Peripheral blood CD34+ cells (×10 cells/µL)",
  mon_hb = "Hemoglobin (g/L)",
  mon_hct = "Hematocrit (%)",
  mon_platelets = "Platelet count (×10⁹/L)",
  LPK_new = "White blood cell count (×10⁹/L)",
  mon_mnc = "Mononuclear cells (%)",
  gran_pct_calc = "Granulocytes (%)",
  gcsf_days = "G-CSF duration (days)",
  gcsf_total_me_kg = "Cumulative G-CSF dose (MU/kg)",
  day_after_chemo = "Days after chemotherapy"
)


############################################################
## Function to create one panel
############################################################

make_scatterplot <- function(var) {
  
  dat <- data_s1 %>%
    select(ce, all_of(var)) %>%
    tidyr::drop_na()
  
  names(dat)[2] <- "x"
  
  fit <- lm(ce ~ x, data = dat)
  
  pvalue <- coef(summary(fit))[2, 4]
  
  p_label <- ifelse(
    pvalue < 0.001,
    "P < 0.001",
    paste0("P = ", signif(pvalue, 3))
  )
  
  ggplot(
    dat,
    aes(x = x, y = ce)
  ) +
    
    geom_point(
      alpha = 0.15,
      size = 0.8
    ) +
    
    geom_smooth(
      method = "lm",
      se = TRUE,
      linewidth = 0.7
    ) +
    
    labs(
      title = titles[var],
      subtitle = p_label,
      x = x_labels[var],
      y = "CE2"
    ) +
    
    theme_classic(
      base_size = 10
    ) +
    
    theme(
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(size = 7),
      axis.title = element_text(size = 8)
    )
}


############################################################
## Generate panels
############################################################

plots <- lapply(
  continuous_vars,
  make_scatterplot
)


############################################################
## Assemble figure
############################################################

figure_S3 <- wrap_plots(
  plots,
  ncol = 3
)

figure_S3


############################################################
## 03. COLLECTION EFFICIENCY (CE2) MODEL
##
## Purpose:
##   Develop a parsimonious multivariable model of collection
##   efficiency (CE2).
##
## Model development:
##   Candidate predictors were identified from the variables
##   evaluated in Supplementary Table S1. Several clinically
##   plausible multivariable models were considered
##   iteratively.
##
##   Model development prioritized:
##     - strength and consistency of associations
##     - completeness of candidate predictors
##     - biological plausibility
##     - parsimony
##     - avoidance of redundant information from closely
##       related variables
##
##   Model fit and the contribution of individual predictors
##   were assessed using R-squared, regression coefficients,
##   and P-values. No automated stepwise selection procedure
##   was used.
##
##   The final model was selected as a parsimonious model
##   retaining variables considered to provide meaningful
##   independent information on collection efficiency.
############################################################


## Packages -------------------------------------------------

library(lme4)
library(performance)


############################################################
## 1. Analysis dataset
############################################################

ce_model_data <- data_analysis %>%
  select(
    registry_id,
    ce,
    group,
    weight_kg,
    mon_hb,
    LPK_new
  ) %>%
  filter(
    complete.cases(.)
  )


cat(
  "CE2 model dataset:",
  nrow(ce_model_data),
  "procedures\n"
)


############################################################
## 2. Final multivariable CE2 model
############################################################

final_linear_ce_model <- lm(
  ce ~
    group +
    weight_kg +
    mon_hb +
    LPK_new,
  data = ce_model_data
)


############################################################
## 3. Model results
############################################################

summary(final_linear_ce_model)

confint(final_linear_ce_model)


############################################################
## 4. Model diagnostics
############################################################

par(mfrow = c(2, 2))

plot(final_linear_ce_model)

par(mfrow = c(1, 1))


############################################################
## 5. Collinearity assessment
############################################################

## Collinearity was considered during model development by
## examining relationships between biologically related
## candidate variables and the stability of coefficients as
## variables were added or removed.

check_collinearity(final_linear_ce_model)


############################################################
## 6. Sensitivity analysis for repeated procedures
############################################################

## Some individuals contributed more than one leukapheresis
## procedure. The final model was therefore repeated using
## a random intercept for registry_id.

final_mixed_ce_model <- lmer(
  ce ~
    group +
    weight_kg +
    mon_hb +
    LPK_new +
    (1 | registry_id),
  data = ce_model_data,
  REML = TRUE
)


############################################################
## 7. Mixed-effects model results
############################################################

summary(final_mixed_ce_model)

confint(
  final_mixed_ce_model,
  method = "Wald"
)


############################################################
## 8. Mixed-model explained variance
############################################################

r2(final_mixed_ce_model)


############################################################
## 9. Intraclass correlation coefficient
############################################################

icc(final_mixed_ce_model)


############################################################
## 04. YIELD PREDICTION MODEL
##
## Purpose:
##   - Fit the prespecified final model
##   - Compare linear- and log-scale outcome models
##   - Estimate the Duan smearing factor for
##     back-transformation to the original yield scale
##
## Outcome:
##   CD34+ yield (yield_self; ×10^6 cells/kg)
##
## Predictors:
##   - peripheral blood CD34+ concentration
##     (natural cubic spline, 4 degrees of freedom)
##   - processed blood volume
##   - disease category
##   - body weight
##   - hemoglobin
##   - white blood cell count
############################################################


library(dplyr)
library(splines)


############################################################
## 1. Analysis dataset
############################################################

yield_model_vars <- c(
  "registry_id",
  "yield_self",
  "mon_cd34",
  "processed_liters",
  "group",
  "weight_kg",
  "mon_hb",
  "LPK_new"
)


yield_model_data <- data_analysis %>%
  select(all_of(yield_model_vars)) %>%
  filter(complete.cases(.))


cat(
  "Procedures included in yield-model analysis:",
  nrow(yield_model_data),
  "\n"
)


############################################################
## 2. Model specification
############################################################

## Final model:
## Peripheral blood CD34+ concentration is modeled using
## a natural cubic spline with four degrees of freedom.

yield_formula_log <-
  log(yield_self) ~
  ns(mon_cd34, df = 4) +
  processed_liters +
  group +
  weight_kg +
  mon_hb +
  LPK_new


## Corresponding model on the original yield scale.
## Used to assess the effect of outcome transformation.

yield_formula_linear <-
  yield_self ~
  ns(mon_cd34, df = 4) +
  processed_liters +
  group +
  weight_kg +
  mon_hb +
  LPK_new


############################################################
## 3. Fit models
############################################################

## Final model: logarithmic outcome scale

model_final <- lm(
  yield_formula_log,
  data = yield_model_data
)


## Comparison model: original outcome scale

model_final_linear <- lm(
  yield_formula_linear,
  data = yield_model_data
)


############################################################
## 4. Model summaries
############################################################

summary(model_final)

summary(model_final_linear)


############################################################
## 5. Duan smearing estimator
##
## Used to back-transform predictions from the logarithmic
## scale to the original yield scale.
############################################################

smear_final <- mean(
  exp(residuals(model_final))
)


smear_final


############################################################
## 6. Compare outcome scales
##
## Predictions from both models are evaluated on the original
## CD34+ yield scale.
############################################################

yield_model_data <- yield_model_data %>%
  mutate(
    
    predicted_linear =
      predict(model_final_linear),
    
    predicted_log =
      exp(
        predict(model_final)
      ) * smear_final
    
  )


performance <- function(observed, predicted) {
  
  residual <- observed - predicted
  
  tibble(
    R2 =
      1 -
      sum(residual^2) /
      sum((observed - mean(observed))^2),
    
    MAE =
      mean(abs(residual)),
    
    RMSE =
      sqrt(mean(residual^2))
  )
}


yield_model_comparison <- bind_rows(
  
  performance(
    yield_model_data$yield_self,
    yield_model_data$predicted_linear
  ) %>%
    mutate(Model = "Linear outcome scale"),
  
  performance(
    yield_model_data$yield_self,
    yield_model_data$predicted_log
  ) %>%
    mutate(Model = "Log outcome scale")
  
) %>%
  select(
    Model,
    R2,
    MAE,
    RMSE
  )


yield_model_comparison


############################################################
## 03. YIELD MODEL: MODEL DIAGNOSTICS AND INTERNAL VALIDATION
##
## Purpose:
##   - Assess model calibration and residual behaviour
##   - Examine the contribution of the nonlinear CD34+ term
##   - Perform patient-level 10-fold cross-validation
##   - Quantify out-of-fold predictive performance
##
## Important:
##   Cross-validation is performed at the patient level to avoid
##   observations from the same patient occurring in both the
##   training and validation sets.
############################################################


############################################################
## 3.1 In-sample predictions on the original scale
############################################################

## Duan smearing estimator for retransformation from the
## log scale to the original yield scale.

smear_final <- mean(
  exp(residuals(model_final))
)

## Fitted values on the original scale

yield_diagnostics <- broom::augment(
  model_final,
  data = yield_model_data
) %>%
  mutate(
    observed = yield_self,
    predicted = exp(.fitted) * smear_final,
    residual_original = observed - predicted
  )


############################################################
## 3.2 Observed versus predicted yield
############################################################

figure_2 <- ggplot(
  yield_diagnostics,
  aes(
    x = predicted,
    y = observed
  )
) +
  
  geom_point(
    alpha = 0.30
  ) +
  
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = 2,
    color = "darkred"
  ) +
  
  geom_smooth(
    method = "lm",
    se = FALSE,
    linewidth = 1,
    color = "steelblue"
  ) +
  
  coord_equal(
    xlim = c(0, NA),
    ylim = c(0, NA)
  ) +
  
  labs(
    x = expression(
      "Predicted yield (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    ),
    y = expression(
      "Observed yield (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    )
  ) +
  
  theme_classic(
    base_size = 13
  )

figure_2


############################################################
## 3.3 Assess the nonlinear CD34+ term
############################################################

model_final_no_splines <- lm(
  log(yield_self) ~
    mon_cd34 +
    processed_liters +
    group +
    weight_kg +
    mon_hb +
    LPK_new,
  data = yield_model_data
)

model_final <- lm(
  log(yield_self) ~
    ns(mon_cd34,4) +
    processed_liters +
    group +
    weight_kg +
    mon_hb +
    LPK_new,
  data = yield_model_data
)

summary(model_final)

## Smearing factor
smear_no_splines <- mean(exp(residuals(model_final_no_splines)))

diag_no_splines <- broom::augment(model_final_no_splines,
                                  data = yield_model_data)

diag_no_splines$pred <-
  exp(diag_no_splines$.fitted) * smear_no_splines

diag_no_splines$resid <-
  yield_model_data$yield_self - diag_no_splines$pred

p1 <- 
  ggplot(diag_no_splines,
         aes(mon_cd34, .resid)) +
  geom_point(alpha = 0.3) +
  geom_hline(yintercept = 0,
             linetype = 2) +
  geom_smooth(method = "loess", color = "steelblue") +
  coord_cartesian(ylim = c(-3, 3)) +
  ggtitle("Linear") +
  labs(x = "Peripheral blood CD34+ cells", y = "Residuals") +
  theme_classic(
    base_size = 10)

smear <- mean(exp(residuals(model_final)))

diag <- broom::augment(model_final,
                       data = yield_model_data)

diag$pred <-
  exp(diag$.fitted) * smear

diag$resid <-
  yield_model_data$yield_self - diag$pred

p2 <- 
  ggplot(diag,
         aes(mon_cd34, .resid)) +
  geom_point(alpha = 0.3) +
  geom_hline(yintercept = 0,
             linetype = 2) +
  geom_smooth(method = "loess", color = "steelblue") +
  coord_cartesian(ylim = c(-3, 3)) +
  ggtitle("Natural cubic spline") +
  labs(x = "Peripheral blood CD34+ cells", y = "Residuals") +
  theme_classic(
    base_size = 10)

library(patchwork)

p1 + p2



############################################################
## 3.5 Patient-level 10-fold cross-validation
############################################################

## Variables required for model fitting and validation

cv_variables <- c(
  "registry_id",
  "yield_self",
  "mon_cd34",
  "processed_liters",
  "group",
  "weight_kg",
  "mon_hb",
  "LPK_new"
)


cvdata <- yield_model_data %>%
  select(all_of(cv_variables)) %>%
  filter(
    complete.cases(.)
  )


## Assign each patient to one of 10 folds

set.seed(123)

patients <- unique(cvdata$registry_id)

patient_folds <- tibble(
  registry_id = patients,
  fold = sample(
    rep(1:10, length.out = length(patients))
  )
)


## Add fold assignment to observations

cvdata <- cvdata %>%
  left_join(
    patient_folds,
    by = "registry_id"
  )


## Verify number of patients and observations per fold

fold_summary <- cvdata %>%
  group_by(fold) %>%
  summarise(
    n_observations = n(),
    n_patients = n_distinct(registry_id),
    .groups = "drop"
  )

fold_summary


############################################################
## 3.6 Generate out-of-fold predictions
############################################################

pred <- rep(
  NA_real_,
  nrow(cvdata)
)


for(i in 1:10){
  
  train <- cvdata %>%
    filter(fold != i)
  
  test <- cvdata %>%
    filter(fold == i)
  
  
  ## Fit the model using the training data only
  
  fit <- lm(
    yield_formula_log,
    data = train
  )
  
  
  ## Estimate the smearing factor from the training data only
  
  smear <- mean(
    exp(residuals(fit))
  )
  
  
  ## Predict the held-out observations
  
  pred[cvdata$fold == i] <-
    exp(
      predict(
        fit,
        newdata = test
      )
    ) * smear
}


cvdata$predicted <- pred


############################################################
## 3.7 Cross-validated predictive performance
############################################################

cvdata <- cvdata %>%
  mutate(
    residual = yield_self - predicted
  )


cv_RMSE <- sqrt(
  mean(cvdata$residual^2)
)


cv_MAE <- mean(
  abs(cvdata$residual)
)


cv_R2 <-
  1 -
  sum(cvdata$residual^2) /
  sum(
    (cvdata$yield_self -
       mean(cvdata$yield_self))^2
  )


cv_performance <- tibble(
  Metric = c(
    "R2",
    "MAE",
    "RMSE"
  ),
  Value = c(
    cv_R2,
    cv_MAE,
    cv_RMSE
  )
)

cv_performance


############################################################
## 3.8 Figure S4: Cross-validated observed versus predicted
############################################################

figure_S4 <- ggplot(
  cvdata,
  aes(
    x = predicted,
    y = yield_self
  )
) +
  
  geom_point(
    alpha = 0.35,
    size = 1
  ) +
  
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = 2
  ) +
  
  coord_equal() +
  
  labs(
    x = expression(
      "Cross-validated predicted yield (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    ),
    y = expression(
      "Observed yield (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    )
  ) +
  
  theme_classic(
    base_size = 12
  )

figure_S4


############################################################
## 03. YIELD MODEL: MODEL DIAGNOSTICS AND PERFORMANCE
##
## Purpose:
##   - Generate back-transformed predictions from the final
##     log-linear yield model
##   - Assess agreement between observed and predicted yield
##   - Assess calibration across the prediction range
##   - Examine the functional form of the CD34+ effect
##
## Note:
##   Predictions are back-transformed using Duan's smearing
##   estimator to account for retransformation bias.
############################################################


library(broom)
library(dplyr)
library(ggplot2)
library(patchwork)


############################################################
## 1. Back-transformed fitted predictions
############################################################

## Duan smearing estimator
smear_final <- mean(
  exp(residuals(model_final))
)

## Model diagnostics
yield_diag <- broom::augment(
  model_final,
  data = yield_model_data
)

## Back-transform fitted values to the original yield scale
yield_diag <- yield_diag %>%
  mutate(
    predicted_yield =
      exp(.fitted) * smear_final,
    
    residual_original =
      yield_self - predicted_yield
  )


############################################################
## 2. Calibration across the prediction range
############################################################

## Divide observations into ten approximately equally sized
## groups according to predicted yield.

calibration <- yield_diag %>%
  mutate(
    prediction_decile = ntile(
      predicted_yield,
      10
    )
  ) %>%
  group_by(prediction_decile) %>%
  summarise(
    mean_predicted = mean(
      predicted_yield
    ),
    
    mean_observed = mean(
      yield_self
    ),
    
    sd_observed = sd(
      yield_self
    ),
    
    n = n(),
    
    se = sd_observed / sqrt(n),
    
    .groups = "drop"
  ) %>%
  mutate(
    lower = mean_observed - 1.96 * se,
    upper = mean_observed + 1.96 * se
  )


############################################################
## Supplementary Figure S5: calibration plot
############################################################

figure_S5 <- ggplot(
  calibration,
  aes(
    x = mean_predicted,
    y = mean_observed
  )
) +
  
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = 2
  ) +
  
  geom_errorbar(
    aes(
      ymin = lower,
      ymax = upper
    ),
    width = 0.1
  ) +
  
  geom_point(
    size = 3
  ) +
  
  geom_line(
    linewidth = 0.8
  ) +
  
  coord_equal(
    xlim = c(0, NA),
    ylim = c(0, NA)
  ) +
  
  labs(
    x = expression(
      "Mean predicted yield (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    ),
    y = expression(
      "Mean observed yield (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    )
  ) +
  
  theme_classic(
    base_size = 13
  )

figure_S5




############################################################
## FIGURE 4: EMPIRICAL RESIDUAL INTERVAL
##
## Purpose:
##   - Examine the distribution of prediction errors across
##     the range of predicted yield
##   - Assess whether residual variability changes with
##     predicted yield
##
## Method:
##   - Predictions are back-transformed to the original
##     yield scale using Duan's smearing estimator
##   - Residuals are calculated on the original yield scale
##   - Rolling 2.5th, 50th, and 97.5th percentiles of the
##     residuals are calculated across predicted yield
##   - The resulting curves are smoothed using LOESS
##
## Note:
##   The shaded region is an empirical residual envelope and
##   should not be interpreted as a formal model-based
##   prediction interval.
############################################################


library(dplyr)
library(broom)
library(slider)
library(ggplot2)


############################################################
## 1. Obtain original-scale predictions and residuals
############################################################

## Duan smearing estimator

smear_final <- mean(
  exp(residuals(model_final))
)


## Model diagnostics

yield_diagnostics <- augment(
  model_final,
  data = yield_model_data
) %>%
  mutate(
    
    ## Back-transform fitted values to the original
    ## CD34+ yield scale
    
    predicted =
      exp(.fitted) * smear_final,
    
    ## Residual on the original yield scale
    
    residual =
      yield_self - predicted
  )


############################################################
## 2. Calculate rolling empirical residual quantiles
############################################################

## Number of observations on either side of each point.
##
## This corresponds to a maximum rolling window of
## 301 observations (150 before + focal observation
## + 150 after).

rolling_window <- 150


residual_envelope <-
  yield_diagnostics %>%
  arrange(predicted) %>%
  mutate(
    
    q025 =
      slide_dbl(
        residual,
        ~ quantile(.x, 0.025),
        .before = rolling_window,
        .after = rolling_window
      ),
    
    median =
      slide_dbl(
        residual,
        median,
        .before = rolling_window,
        .after = rolling_window
      ),
    
    q975 =
      slide_dbl(
        residual,
        ~ quantile(.x, 0.975),
        .before = rolling_window,
        .after = rolling_window
      )
  )


############################################################
## 3. Smooth the empirical quantile curves
############################################################

lower_fit <- loess(
  q025 ~ predicted,
  data = residual_envelope,
  span = 0.25
)


median_fit <- loess(
  median ~ predicted,
  data = residual_envelope,
  span = 0.25
)


upper_fit <- loess(
  q975 ~ predicted,
  data = residual_envelope,
  span = 0.25
)


############################################################
## 4. Generate a regular prediction grid
############################################################

prediction_grid <- tibble(
  
  predicted =
    seq(
      min(residual_envelope$predicted),
      max(residual_envelope$predicted),
      length.out = 300
    )
)


prediction_grid <- prediction_grid %>%
  mutate(
    
    q025 =
      predict(
        lower_fit,
        newdata = prediction_grid
      ),
    
    median =
      predict(
        median_fit,
        newdata = prediction_grid
      ),
    
    q975 =
      predict(
        upper_fit,
        newdata = prediction_grid
      )
  )


############################################################
## 5. Figure 4
############################################################

figure_4 <-
  ggplot(
    prediction_grid,
    aes(x = predicted)
  ) +
  
  geom_ribbon(
    aes(
      ymin = q025,
      ymax = q975
    ),
    fill = "steelblue",
    alpha = 0.25
  ) +
  
  geom_line(
    aes(y = median),
    linewidth = 1
  ) +
  
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  
  coord_cartesian(
    xlim = c(0, 15),
    ylim = c(-5, 5)
  ) +
  
  labs(
    x = expression(
      "Predicted yield (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    ),
    
    y = expression(
      "Residual (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    )
  ) +
  
  theme_classic(
    base_size = 13
  )


figure_4


############################################################
## SUPPLEMENTARY FIGURE S3
##
## Absolute prediction error for linear- and
## log-transformed yield models
##
## Purpose:
##   - Compare prediction error across the range of predicted
##     yield for models fitted on the original and logarithmic
##     outcome scales
##   - Illustrate the heteroscedasticity of prediction error
##     on the original yield scale
##
## The blue curve represents a LOESS-smoothed mean absolute
## prediction error.
##
## The red curve represents the rolling 95th percentile of
## absolute prediction error.
############################################################


library(dplyr)
library(ggplot2)
library(slider)
library(patchwork)


############################################################
## 1. Predictions from the linear outcome-scale model
############################################################

diagnostics_linear <- broom::augment(
  model_final_linear,
  data = yield_model_data
) %>%
  mutate(
    
    ## Predictions are already on the original yield scale
    
    predicted = .fitted,
    
    residual =
      yield_self - predicted,
    
    absolute_error =
      abs(residual)
  )


############################################################
## 2. Predictions from the log-transformed outcome model
############################################################

## Duan smearing estimator

smear_final <- mean(
  exp(residuals(model_final))
)


diagnostics_log <- broom::augment(
  model_final,
  data = yield_model_data
) %>%
  mutate(
    
    ## Back-transform predictions to the original yield scale
    
    predicted =
      exp(.fitted) * smear_final,
    
    residual =
      yield_self - predicted,
    
    absolute_error =
      abs(residual)
  )


############################################################
## 3. Rolling 95th percentile of absolute prediction error
############################################################

## The rolling window contains up to 301 observations:
## 150 observations before and 150 after each observation.

rolling_window <- 150


diagnostics_linear <- diagnostics_linear %>%
  arrange(predicted) %>%
  mutate(
    
    q95 =
      slide_dbl(
        absolute_error,
        ~ quantile(
          .x,
          0.95,
          na.rm = TRUE
        ),
        .before = rolling_window,
        .after = rolling_window
      )
  )


diagnostics_log <- diagnostics_log %>%
  arrange(predicted) %>%
  mutate(
    
    q95 =
      slide_dbl(
        absolute_error,
        ~ quantile(
          .x,
          0.95,
          na.rm = TRUE
        ),
        .before = rolling_window,
        .after = rolling_window
      )
  )

#######################################################
## Linear model
#######################################################

p1 <-
  ggplot(
    diagnostics_linear,
    aes(
      x = predicted,
      y = absolute_error
    )
  ) +
  
  geom_point(
    alpha = 0.30,
    size = 1
  ) +
  
  geom_smooth(
    method = "loess",
    span = 0.30,
    se = FALSE,
    colour = "steelblue",
    linewidth = 1
  ) +
  
  geom_smooth(
    aes(y = q95),
    method = "loess",
    span = 0.25,
    se = FALSE,
    colour = "red",
    linewidth = 1
  ) +
  
  coord_cartesian(
    xlim = c(0, NA),
    ylim = c(0, 5)
  ) +
  
  labs(
    title = "Linear model",
    x = expression(
      "Predicted yield (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    ),
    y = expression(
      "Prediction error (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    )
  ) +
  
  theme_classic()


#######################################################
## Log-transformed model
#######################################################

p2 <-
  ggplot(
    diagnostics_log,
    aes(
      x = predicted,
      y = absolute_error
    )
  ) +
  
  geom_point(
    alpha = 0.30,
    size = 1
  ) +
  
  geom_smooth(
    method = "loess",
    span = 0.30,
    se = FALSE,
    colour = "steelblue",
    linewidth = 1
  ) +
  
  geom_smooth(
    aes(y = q95),
    method = "loess",
    span = 0.25,
    se = FALSE,
    colour = "red",
    linewidth = 1
  ) +
  
  coord_cartesian(
    xlim = c(0, NA),
    ylim = c(0, 5)
  ) +
  
  labs(
    title = "Log-transformed model",
    x = expression(
      "Predicted yield (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    ),
    y = expression(
      "Prediction error (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    )
  ) +
  
  theme_classic()


#######################################################
## Supplementary Figure S3
#######################################################

(p1 | p2) +
  plot_annotation(tag_levels = "A")


############################################################
## Table 2. Incremental predictive value of baseline
## determinants of CD34+ yield
##
## Core model:
##   Peripheral blood CD34+ concentration
##   (natural cubic spline, 4 df)
##   + processed blood volume
##
## Final model:
##   Core model +
##   disease category +
##   body weight +
##   hemoglobin +
##   white blood cell count
##
## Performance is evaluated using grouped 10-fold
## cross-validation at the patient/donor level.
##
## Predictions are back-transformed to the original
## yield scale using Duan's smearing estimator.
############################################################


############################################################
## 1. Define model formulas
############################################################

core_yield_formula <-
  log(yield_self) ~
  ns(mon_cd34, df = 4) +
  processed_liters


final_yield_formula <-
  log(yield_self) ~
  ns(mon_cd34, df = 4) +
  processed_liters +
  group +
  weight_kg +
  mon_hb +
  LPK_new


############################################################
## 2. Prepare cross-validation dataset
##
## Use the same complete-case cohort for both models so that
## their predictive performance is directly comparable.
############################################################

table2_vars <- c(
  "registry_id",
  "yield_self",
  "mon_cd34",
  "processed_liters",
  "group",
  "weight_kg",
  "mon_hb",
  "LPK_new"
)


table2_data <- yield_model_data %>%
  select(all_of(table2_vars)) %>%
  filter(complete.cases(.))


cat(
  "Observations included in Table 2:",
  nrow(table2_data),
  "\n"
)


############################################################
## 3. Assign patients/donors to 10 cross-validation folds
############################################################

set.seed(123)

patients <- unique(table2_data$registry_id)

fold_assignment <- sample(
  rep(1:10, length.out = length(patients))
)


patient_fold <- data.frame(
  registry_id = patients,
  fold = fold_assignment
)


table2_data <- table2_data %>%
  left_join(
    patient_fold,
    by = "registry_id"
  )


## Check fold sizes

table(table2_data$fold)


############################################################
## 4. Function for grouped cross-validation
############################################################

run_grouped_cv <- function(formula, data) {
  
  predictions <- rep(
    NA_real_,
    nrow(data)
  )
  
  for(i in 1:10) {
    
    train <- data %>%
      filter(fold != i)
    
    test <- data %>%
      filter(fold == i)
    
    
    ## Fit model on training data
    
    fit <- lm(
      formula,
      data = train
    )
    
    
    ## Duan smearing estimator calculated
    ## using the training data only
    
    smear <- mean(
      exp(residuals(fit))
    )
    
    
    ## Predict on the held-out fold
    
    predictions[data$fold == i] <-
      exp(
        predict(
          fit,
          newdata = test
        )
      ) * smear
    
  }
  
  
  ## Calculate performance on all
  ## out-of-fold predictions
  
  residual <- data$yield_self - predictions
  
  
  tibble(
    
    Cross_validated_R2 =
      1 -
      sum(residual^2) /
      sum(
        (data$yield_self -
           mean(data$yield_self))^2
      ),
    
    MAE =
      mean(
        abs(residual)
      ),
    
    RMSE =
      sqrt(
        mean(residual^2)
      )
    
  )
}


############################################################
## 5. Cross-validated performance of the core model
############################################################

core_cv <- run_grouped_cv(
  core_yield_formula,
  table2_data
)


core_cv


############################################################
## 6. Cross-validated performance of the final model
############################################################

final_cv <- run_grouped_cv(
  final_yield_formula,
  table2_data
)


final_cv


############################################################
## 7. Construct Table 2
############################################################

table_2 <- bind_rows(
  
  tibble(
    Model = "Core model",
    
    `Variables included` =
      paste(
        "Peripheral blood CD34+ concentration",
        "(natural cubic spline) +",
        "processed blood volume"
      ),
    
    `Cross-validated R2` =
      core_cv$Cross_validated_R2,
    
    `MAE (×10^6 CD34+ cells/kg)` =
      core_cv$MAE,
    
    `RMSE (×10^6 CD34+ cells/kg)` =
      core_cv$RMSE
  ),
  
  
  tibble(
    Model = "Final model",
    
    `Variables included` =
      paste(
        "Core model + disease category,",
        "body weight, hemoglobin concentration,",
        "and white blood cell count"
      ),
    
    `Cross-validated R2` =
      final_cv$Cross_validated_R2,
    
    `MAE (×10^6 CD34+ cells/kg)` =
      final_cv$MAE,
    
    `RMSE (×10^6 CD34+ cells/kg)` =
      final_cv$RMSE
  )
)


############################################################
## 8. Round values for presentation
############################################################

table_2_display <- table_2 %>%
  mutate(
    
    `Cross-validated R2` =
      round(
        `Cross-validated R2`,
        2
      ),
    
    `MAE (×10^6 CD34+ cells/kg)` =
      round(
        `MAE (×10^6 CD34+ cells/kg)`,
        2
      ),
    
    `RMSE (×10^6 CD34+ cells/kg)` =
      round(
        `RMSE (×10^6 CD34+ cells/kg)`,
        2
      )
  )


table_2_display


############################################################
## 05. EXTERNAL VALIDATION USING INTERIM BAG SAMPLES
##
## Purpose:
##   - Validate the final yield prediction model using
##     interim collection bag samples
##   - Estimate predicted final yield from information
##     available at time of interim bag sample result
##   - Assess coverage of the empirical prediction interval
##     derived from the development cohort
##
## The final prediction model was fitted in the development
## cohort (see previous section). The same model coefficients
## and Duan smearing factor are used here without refitting.
############################################################


############################################################
## 5.1 Prepare interim-bag validation dataset
############################################################

bag_validation_vars <- c(
  "registry_id",
  "yield_self",
  "mon_cd34",
  "processed_liters",
  "group",
  "weight_kg",
  "mon_hb",
  "LPK_new",
  "bag_sample_result",
  "bag_sample_time",
  "collection_time_total",
  "weight_for_yield"
)


bag <- data_analysis %>%
  select(all_of(bag_validation_vars))


############################################################
## 5.2 Estimate yield from the interim bag sample
############################################################

## Convert the interim bag CD34+ concentration to an
## estimated yield on the same scale as yield_self.

bag <- bag %>%
  mutate(
    
    bag_yield_self =
      (bag_sample_result * weight_for_yield) /
      weight_kg,
    
    ## Estimate the processed blood volume at the time of
    ## the interim sample, assuming processed volume is
    ## proportional to collection time.
    
    bag_processed_liters =
      (bag_sample_time / collection_time_total) *
      processed_liters
  )


############################################################
## 5.3 Exclude invalid interim-bag observations
############################################################

bag <- bag %>%
  filter(
    !is.na(bag_sample_result),
    !is.na(bag_sample_time),
    !is.na(collection_time_total),
    
    bag_sample_result > 0,
    bag_sample_time > 0,
    collection_time_total > 0,
    
    ## The interim estimate should be lower than the
    ## final observed yield.
    
    bag_yield_self < yield_self,
    
    ## The interim sample must have been obtained before
    ## completion of collection.
    
    bag_sample_time < collection_time_total
  )


cat(
  "Interim-bag observations included:",
  nrow(bag),
  "\n"
)


############################################################
## 5.4 Prepare variables for prediction
############################################################

## Rename interim-bag variables so that they correspond to
## the variables expected by the final prediction model.

bag <- bag %>%
  transmute(
    registry_id,
    yield_self = bag_yield_self,
    mon_cd34,
    processed_liters = bag_processed_liters,
    group,
    weight_kg,
    mon_hb,
    LPK_new
  )


############################################################
## 5.5 Predict bag yield using the final yield model
############################################################

## The model is not refitted in the validation cohort.
## Predictions use the coefficients estimated in the
## development cohort.

smear_final <- mean(
  exp(residuals(model_final))
)


bag <- bag %>%
  mutate(
    
    ## Prediction on the logarithmic scale
    pred_log =
      predict(
        model_final,
        newdata = .
      ),
    
    ## Back-transform to the original yield scale
    pred =
      exp(pred_log) * smear_final,
    
    ## Prediction error on the original scale
    resid =
      yield_self - pred
  )


############################################################
## 5.6 Predictive performance
############################################################

bag_performance <- bag %>%
  summarise(
    
    MAE =
      mean(abs(resid)),
    
    RMSE =
      sqrt(mean(resid^2)),
    
    R2 =
      1 -
      sum(resid^2) /
      sum(
        (yield_self - mean(yield_self))^2
      )
  )


bag_performance


############################################################
## 5.7 Supplementary Figure S6
##
## Residuals versus predicted yield
############################################################

figure_S6 <-
  ggplot(
    bag,
    aes(
      x = pred,
      y = resid
    )
  ) +
  
  geom_point(
    alpha = 0.40
  ) +
  
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  
  geom_smooth(
    method = "loess",
    colour = "black",
    se = FALSE,
    linewidth = 1
  ) +
  
  labs(
    x = expression(
      "Predicted yield (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    ),
    
    y = expression(
      "Residual (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    )
  ) +
  
  theme_classic()


figure_S6


############################################################
## 5.8 Apply empirical prediction interval from
##     the development cohort
############################################################

## The empirical residual prediction limits were estimated
## from the development cohort in Figure 4.
##
## 'prediction_grid' contains the smoothed lower, median and upper
## residual limits as a function of predicted yield.


## Ensure that the development-cohort lookup table is ordered
## by predicted yield.

grid_lookup <- prediction_grid %>%
  arrange(predicted)


## Interpolate the empirical residual limits to the predicted
## yields in the interim-bag validation cohort.

bag <- bag %>%
  mutate(
    
    q025 =
      approx(
        x = grid_lookup$predicted,
        y = grid_lookup$q025,
        xout = pred,
        rule = 2
      )$y,
    
    q975 =
      approx(
        x = grid_lookup$predicted,
        y = grid_lookup$q975,
        xout = pred,
        rule = 2
      )$y
  )


## Convert residual limits into prediction limits.
##
## Residual = Observed - Predicted

bag <- bag %>%
  mutate(
    
    lower =
      pred + q025,
    
    upper =
      pred + q975
  )


############################################################
## 5.9 Prediction interval coverage
############################################################

bag <- bag %>%
  mutate(
    
    inside_interval =
      yield_self >= lower &
      yield_self <= upper
  )


coverage <-
  mean(bag$inside_interval)


cat(
  "Empirical prediction interval coverage:",
  round(coverage, 3),
  "\n"
)


## Exact binomial confidence interval for the observed
## coverage proportion.

coverage_test <- binom.test(
  sum(bag$inside_interval),
  length(bag$inside_interval),
  p = 0.95
)


coverage_test


############################################################
## 5.10 Figure 5
##
## Validation using interim collection bag samples
############################################################

axis_max <- 18


############################################################
## Panel A: observed versus predicted yield
############################################################

figure_5_A <-
  ggplot(
    bag,
    aes(
      x = pred,
      y = yield_self
    )
  ) +
  
  geom_point(
    alpha = 0.60,
    size = 2
  ) +
  
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = 2,
    colour = "darkred",
    linewidth = 0.6
  ) +
  geom_smooth(
    method = "lm",
    se = FALSE,
    linewidth = 1,
    color = "steelblue"
  ) +
  
  coord_equal(
    xlim = c(0, axis_max),
    ylim = c(0, axis_max)
  ) +
  
  labs(
    x = expression(
      "Predicted yield (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    ),
    
    y = expression(
      "Observed yield (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    )
  ) +
  
  theme_classic(
    base_size = 13
  )



############################################################
## Panel B: residuals with empirical prediction interval
############################################################

figure_5_B <-
  ggplot() +
  
  ## Empirical 95% prediction interval derived from
  ## the development cohort.
  
  geom_ribbon(
    data = grid_lookup,
    aes(
      x = predicted,
      ymin = q025,
      ymax = q975
    ),
    fill = "steelblue",
    alpha = 0.25
  ) +
  
  ## Median residual from the development cohort.
  
  geom_line(
    data = grid_lookup,
    aes(
      x = predicted,
      y = median
    ),
    linewidth = 1
  ) +
  
  ## Residuals from the interim-bag validation cohort.
  
  geom_point(
    data = bag,
    aes(
      x = pred,
      y = resid
    ),
    alpha = 0.35,
    size = 1.8
  ) +
  
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  
  coord_cartesian(
    xlim = c(0, axis_max),
    ylim = c(-5, 5)
  ) +
  
  labs(
    x = expression(
      "Predicted yield (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    ),
    
    y = expression(
      "Residual (" *
        10^6 *
        " CD34"^"+" *
        " cells/kg)"
    )
  ) +
  
  theme_classic(
    base_size = 13
  )


############################################################
## 5.11 Combine Figure 5
############################################################

figure_5 <-
  (figure_5_A | figure_5_B) +
  patchwork::plot_annotation(
    tag_levels = "A"
  )


figure_5


## 5.1 Prepare interim-bag validation dataset
############################################################

bag_validation_vars <- c(
  "registry_id",
  "yield_self",
  "mon_cd34",
  "processed_liters",
  "group",
  "weight_kg",
  "mon_hb",
  "LPK_new",
  "bag_sample_result",
  "bag_sample_time",
  "collection_time_total",
  "weight_for_yield"
)


bag <- data_analysis %>%
  select(all_of(bag_validation_vars))


############################################################
## 5.2 Estimate yield from the interim bag sample
############################################################

## Convert the interim bag CD34+ concentration to an
## estimated yield on the same scale as yield_self.

bag <- bag %>%
  mutate(
    
    bag_yield_self =
      (bag_sample_result * weight_for_yield) /
      weight_kg,
    
    ## Estimate the processed blood volume at the time of
    ## the interim sample, assuming processed volume is
    ## proportional to collection time.
    
    bag_processed_liters =
      (bag_sample_time / collection_time_total) *
      processed_liters
  )


############################################################
## 5.3 Exclude invalid interim-bag observations
############################################################

bag <- bag %>%
  filter(
    !is.na(bag_sample_result),
    !is.na(bag_sample_time),
    !is.na(collection_time_total),
    
    bag_sample_result > 0,
    bag_sample_time > 0,
    collection_time_total > 0,
    
    ## The interim estimate should be lower than the
    ## final observed yield.
    
    bag_yield_self < yield_self,
    
    ## The interim sample must have been obtained before
    ## completion of collection.
    
    bag_sample_time < collection_time_total
  )


cat(
  "Interim-bag observations included:",
  nrow(bag),
  "\n"
)

str(bag)


############################################################
## FIGURE 6
## Interim versus final collection efficiency (CE2)
##
## Purpose:
##   Assess the relationship between CE2 estimated from the
##   interim collection bag sample and CE2 calculated from
##   the complete collection.
############################################################


############################################################
## 1. Calculate interim and final CE2
############################################################

bag_ce2 <- bag %>%
  mutate(
    
    ## Interim CE2
    ##
    ## Cells collected in interim bag:
    ## bag_yield_self × recipient/donor weight
    ##
    ## Cells presented to machine:
    ## morning peripheral blood CD34+ concentration ×
    ## blood volume processed up to interim sample
    
    interim_CE2 =
      100 *
      (bag_yield_self * weight_kg) /
      (mon_cd34 * bag_processed_liters),
    
    
    ## Final CE2
    ##
    ## Total cells collected:
    ## final yield × recipient/donor weight
    ##
    ## Total cells presented:
    ## morning CD34+ concentration × total processed volume
    
    final_CE2 =
      100 *
      (yield_self * weight_kg) /
      (mon_cd34 * processed_liters)
    
  ) %>%
  filter(
    is.finite(interim_CE2),
    is.finite(final_CE2)
  )


############################################################
## 2. Correlation
############################################################

ce2_correlation <-
  cor.test(
    bag_ce2$interim_CE2,
    bag_ce2$final_CE2,
    method = "pearson"
  )

ce2_correlation


############################################################
## 3. Linear regression
############################################################

ce2_lm <-
  lm(
    final_CE2 ~ interim_CE2,
    data = bag_ce2
  )

summary(ce2_lm)


############################################################
## Extract regression statistics
############################################################

ce2_regression_results <-
  broom::tidy(
    ce2_lm,
    conf.int = TRUE
  ) %>%
  select(
    term,
    estimate,
    conf.low,
    conf.high,
    p.value
  )

ce2_regression_results


############################################################
## 4. Paired difference
############################################################

ce2_difference <-
  bag_ce2 %>%
  mutate(
    difference = final_CE2 - interim_CE2
  )

ce2_difference %>%
  summarise(
    n = n(),
    mean_difference = mean(difference),
    sd_difference = sd(difference),
    median_difference = median(difference),
    IQR_difference = IQR(difference),
    mean_interim = mean(interim_CE2),
    mean_final = mean(final_CE2)
  )


############################################################
## Paired test
############################################################

ce2_paired_test <-
  t.test(
    bag_ce2$final_CE2,
    bag_ce2$interim_CE2,
    paired = TRUE
  )

ce2_paired_test


############################################################
## 5. Figure 6
############################################################

## Calculate annotation values

r_value <-
  unname(ce2_correlation$estimate)

p_value <-
  ce2_correlation$p.value

p_label <-
  ifelse(
    p_value < 0.001,
    "P < 0.001",
    paste0(
      "P = ",
      format.pval(p_value, digits = 2)
    )
  )


figure_6 <-
  ggplot(
    bag_ce2,
    aes(
      x = interim_CE2,
      y = final_CE2
    )
  ) +
  
  geom_point(
    alpha = 0.50,
    size = 2
  ) +
  
  ## Line of identity
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = 2
  ) +
  
  ## Regression line
  geom_smooth(
    method = "lm",
    se = TRUE,
    colour = "steelblue",
    linewidth = 1
  ) +
  
  annotate(
    "text",
    x = Inf,
    y = -Inf,
    hjust = 1.05,
    vjust = -0.8,
    label = paste0(
      "Pearson r = ",
      sprintf("%.2f", r_value),
      "\n",
      p_label
    ),
    size = 4
  ) +
  
  labs(
    x = "Interim CE2",
    y = "Final CE2"
  ) +
  
  theme_classic(
    base_size = 13
  )


figure_6

############################################################
## Correlation between interim and final CE2
############################################################

ce2_correlation <-
  cor.test(
    bag_ce2$interim_CE2,
    bag_ce2$final_CE2,
    method = "pearson"
  )

ce2_correlation

############################################################
## Linear regression: final CE2 predicted by interim CE2
############################################################

ce2_lm <-
  lm(
    final_CE2 ~ interim_CE2,
    data = bag_ce2
  )

ce2_regression_results <-
  broom::tidy(
    ce2_lm,
    conf.int = TRUE
  ) %>%
  select(
    term,
    estimate,
    conf.low,
    conf.high,
    p.value
  )

ce2_regression_results


############################################################
## UPDATED YIELD PREDICTION USING INTERIM BAG SAMPLES
##
## Purpose:
##   Evaluate whether information obtained from an interim
##   collection bag sample improves prediction of final
##   CD34+ cell yield.
##
## The updated model is formulated as:
##
##   Final yield =
##     observed interim yield +
##     predicted additional yield
##
## Additional yield is modeled as a function of:
##   - interim CE2
##   - remaining processed blood volume
##   - morning peripheral blood CD34+ concentration
##
## In this retrospective validation, actual remaining
## processed volume is used. In prospective clinical use,
## this would be replaced by the planned additional volume.
############################################################


############################################################
## 1. Prepare validation dataset
############################################################

bag_prediction <- bag_ce2 %>%
  mutate(
    
    ## Yield still collected after the interim sample
    additional_yield =
      yield_self - bag_yield_self,
    
    ## Blood volume processed after the interim sample
    remaining_liters =
      processed_liters - bag_processed_liters
    
  ) %>%
  filter(
    complete.cases(
      yield_self,
      bag_yield_self,
      interim_CE2,
      remaining_liters,
      mon_cd34
    )
  )


############################################################
## 2. Original baseline model
############################################################

## Apply the original development model to the
## interim-sample validation cohort.

smear_final <-
  mean(exp(residuals(model_final)))

bag_prediction <- bag_prediction %>%
  mutate(
    
    predicted_original =
      exp(
        predict(
          model_final,
          newdata = .
        )
      ) * smear_final
    
  )


############################################################
## 3. Updated model
############################################################

## Model the yield that remains to be collected after
## the interim sample.

model_updated <- lm(
  
  additional_yield ~
    interim_CE2 +
    remaining_liters +
    mon_cd34,
  
  data = bag_prediction
  
)


summary(model_updated)


############################################################
## 4. Predictions from updated model
############################################################

bag_prediction <- bag_prediction %>%
  mutate(
    
    predicted_additional =
      predict(
        model_updated,
        newdata = .
      ),
    
    predicted_updated =
      bag_yield_self +
      predicted_additional
    
  )


############################################################
## 5. Compare predictive performance
############################################################

prediction_performance <- function(
    observed,
    predicted
) {
  
  residual <-
    observed - predicted
  
  tibble(
    
    R2 =
      1 -
      sum(residual^2) /
      sum(
        (observed - mean(observed))^2
      ),
    
    MAE =
      mean(abs(residual)),
    
    RMSE =
      sqrt(mean(residual^2))
    
  )
}


updated_model_performance <-
  bind_rows(
    
    prediction_performance(
      bag_prediction$yield_self,
      bag_prediction$predicted_original
    ) %>%
      mutate(
        Model = "Original baseline model"
      ),
    
    prediction_performance(
      bag_prediction$yield_self,
      bag_prediction$predicted_updated
    ) %>%
      mutate(
        Model = "Updated model with interim bag sample"
      )
    
  ) %>%
  select(
    Model,
    R2,
    MAE,
    RMSE
  )


updated_model_performance

summary(model_updated)

############################################################
## Table X
## Predictive performance of the original and updated models
############################################################

table_updated_model <-
  updated_model_performance %>%
  mutate(
    
    R2 =
      round(R2, 2),
    
    MAE =
      round(MAE, 2),
    
    RMSE =
      round(RMSE, 2)
    
  )

table_updated_model

############################################################
## Incremental improvement
############################################################

original_performance <-
  updated_model_performance %>%
  filter(
    Model == "Original baseline model"
  )

updated_performance <-
  updated_model_performance %>%
  filter(
    Model == "Updated model with interim bag sample"
  )


table_updated_model <-
  tibble(
    
    Model = c(
      "Original baseline model",
      "Updated model with interim bag sample"
    ),
    
    `R²` = c(
      original_performance$R2,
      updated_performance$R2
    ),
    
    `MAE (×10⁶ CD34+ cells/kg)` = c(
      original_performance$MAE,
      updated_performance$MAE
    ),
    
    `RMSE (×10⁶ CD34+ cells/kg)` = c(
      original_performance$RMSE,
      updated_performance$RMSE
    )
    
  ) %>%
  mutate(
    `R²` =
      round(`R²`, 2),
    `MAE (×10⁶ CD34+ cells/kg)` =
      round(`MAE (×10⁶ CD34+ cells/kg)`, 2),
    `RMSE (×10⁶ CD34+ cells/kg)` =
      round(`RMSE (×10⁶ CD34+ cells/kg)`, 2)
  )


table_updated_model


############################################################
## Updated yield model using interim bag sample
##
## The updated model predicts the additional yield obtained
## after the interim bag sample:
##
##   additional yield ~ interim CE2 +
##                      remaining processed blood volume +
##                      morning peripheral blood CD34+
##
## The predicted additional yield is then added to the
## observed interim yield to obtain the predicted final yield.
##
## Cross-validation is performed at the patient/donor level.
############################################################


############################################################
## 1. Prepare cross-validation dataset
############################################################

cv_bag_variables <- c(
  "registry_id",
  "yield_self",
  "bag_yield_self",
  "interim_CE2",
  "processed_liters",
  "bag_processed_liters",
  "mon_cd34",
  "additional_yield",
  "remaining_liters",
  "group",
  "weight_kg",
  "mon_hb",
  "LPK_new"
)


cv_bag <- bag_ce2 %>%
  mutate(
    
    ## Yield obtained after the interim sample
    additional_yield =
      yield_self - bag_yield_self,
    
    ## remaining blood volume that is processed
    remaining_liters =
      processed_liters - bag_processed_liters,
    
  ) %>%
  select(
    all_of(cv_bag_variables)
  ) %>%
  filter(
    complete.cases(.)
  )


cat(
  "Number of observations:",
  nrow(cv_bag),
  "\n"
)

cat(
  "Number of patients/donors:",
  n_distinct(cv_bag$registry_id),
  "\n"
)


############################################################
## 2. Assign each patient/donor to one of 10 folds
############################################################

set.seed(123)

patients <- unique(
  cv_bag$registry_id
)


patient_folds <- tibble(
  
  registry_id = patients,
  
  fold = sample(
    rep(
      1:10,
      length.out = length(patients)
    )
  )
)


## Add fold assignment to observations

cv_bag <- cv_bag %>%
  left_join(
    patient_folds,
    by = "registry_id"
  )


############################################################
## 3. Verify fold sizes
############################################################

fold_summary <- cv_bag %>%
  group_by(fold) %>%
  summarise(
    
    n_observations = n(),
    
    n_patients =
      n_distinct(registry_id),
    
    .groups = "drop"
    
  )


fold_summary


############################################################
## 4. Generate out-of-fold predictions
############################################################

pred_updated <- rep(
  NA_real_,
  nrow(cv_bag)
)


for(i in 1:10){
  
  train <- cv_bag %>%
    filter(
      fold != i
    )
  
  test <- cv_bag %>%
    filter(
      fold == i
    )
  
  
  ## Fit updated model using training data only
  
  fit_updated <- lm(
    
    additional_yield ~
      interim_CE2 +
      remaining_liters +
      mon_cd34,
    
    data = train
    
  )
  
  
  ## Predict additional yield in held-out data
  
  predicted_additional <-
    predict(
      fit_updated,
      newdata = test
    )
  
  
  ## Add observed interim yield to obtain
  ## predicted final yield
  
  pred_updated[
    cv_bag$fold == i
  ] <-
    test$bag_yield_self +
    predicted_additional
  
}


cv_bag$predicted_updated <-
  pred_updated


############################################################
## 5. Predictions from the original development model
############################################################

## The original model is not refitted in these folds.
## It was developed independently and is therefore applied
## unchanged to the interim-sample validation cohort.

smear_final <- mean(
  exp(
    residuals(model_final)
  )
)


cv_bag$predicted_original <-
  exp(
    predict(
      model_final,
      newdata = cv_bag
    )
  ) * smear_final


############################################################
## 6. Calculate prediction errors
############################################################

cv_bag <- cv_bag %>%
  mutate(
    
    residual_original =
      yield_self -
      predicted_original,
    
    residual_updated =
      yield_self -
      predicted_updated
    
  )


############################################################
## 7. Cross-validated predictive performance
############################################################

performance <- function(
    observed,
    predicted
) {
  
  residual <-
    observed - predicted
  
  tibble(
    
    R2 =
      1 -
      sum(residual^2) /
      sum(
        (observed - mean(observed))^2
      ),
    
    MAE =
      mean(
        abs(residual)
      ),
    
    RMSE =
      sqrt(
        mean(
          residual^2
        )
      )
    
  )
}


original_performance <-
  performance(
    cv_bag$yield_self,
    cv_bag$predicted_original
  ) %>%
  mutate(
    Model = "Original model"
  )


updated_performance <-
  performance(
    cv_bag$yield_self,
    cv_bag$predicted_updated
  ) %>%
  mutate(
    Model =
      "Updated model + interim bag sample"
  )


updated_model_cv_performance <-
  bind_rows(
    original_performance,
    updated_performance
  ) %>%
  select(
    Model,
    R2,
    MAE,
    RMSE
  )


updated_model_cv_performance

############################################################
## Out-of-fold predictions for original and updated models
############################################################

pred_original <- rep(
  NA_real_,
  nrow(cv_bag)
)

pred_updated <- rep(
  NA_real_,
  nrow(cv_bag)
)


for(i in 1:10){
  
  train <- cv_bag %>%
    filter(fold != i)
  
  test <- cv_bag %>%
    filter(fold == i)
  
  
  ##########################################################
  ## Original model
  ##########################################################
  
  fit_original <- lm(
    log(yield_self) ~
      ns(mon_cd34, 4) +
      processed_liters +
      group +
      weight_kg +
      mon_hb +
      LPK_new,
    data = train
  )
  
  
  smear_original <- mean(
    exp(residuals(fit_original))
  )
  
  
  pred_original[
    cv_bag$fold == i
  ] <-
    exp(
      predict(
        fit_original,
        newdata = test
      )
    ) * smear_original
  
  
  ##########################################################
  ## Updated interim model
  ##########################################################
  
  fit_updated <- lm(
    additional_yield ~
      interim_CE2 +
      remaining_liters +
      mon_cd34,
    data = train
  )
  
  
  predicted_additional <-
    predict(
      fit_updated,
      newdata = test
    )
  
  
  pred_updated[
    cv_bag$fold == i
  ] <-
    test$bag_yield_self +
    predicted_additional
  
}


cv_bag <- cv_bag %>%
  mutate(
    
    predicted_original =
      pred_original,
    
    predicted_updated =
      pred_updated
    
  )

############################################################
## Paired prediction errors
############################################################

cv_bag <- cv_bag %>%
  mutate(
    
    error_original =
      yield_self - predicted_original,
    
    error_updated =
      yield_self - predicted_updated,
    
    abs_error_original =
      abs(error_original),
    
    abs_error_updated =
      abs(error_updated),
    
    improvement_absolute_error =
      abs_error_original -
      abs_error_updated
    
  )

############################################################
## Proportion of procedures with improved prediction
############################################################

proportion_improved <-
  mean(
    cv_bag$abs_error_updated <
      cv_bag$abs_error_original
  )

proportion_improved

n_improved <-
  sum(
    cv_bag$abs_error_updated <
      cv_bag$abs_error_original
  )

n_worse <-
  sum(
    cv_bag$abs_error_updated >
      cv_bag$abs_error_original
  )

n_equal <-
  sum(
    cv_bag$abs_error_updated ==
      cv_bag$abs_error_original
  )


tibble(
  n_improved = n_improved,
  n_worse = n_worse,
  n_equal = n_equal,
  proportion_improved = proportion_improved
)

############################################################
## Paired comparison of absolute prediction errors
############################################################

wilcox_test <-
  wilcox.test(
    cv_bag$abs_error_original,
    cv_bag$abs_error_updated,
    paired = TRUE,
    exact = FALSE
  )

wilcox_test

############################################################
## Relative improvement in prediction error
############################################################

performance_original <-
  performance(
    cv_bag$yield_self,
    cv_bag$predicted_original
  )

performance_updated <-
  performance(
    cv_bag$yield_self,
    cv_bag$predicted_updated
  )


relative_improvement <- tibble(
  
  Metric = c(
    "R2",
    "MAE",
    "RMSE"
  ),
  
  Original =
    c(
      performance_original$R2,
      performance_original$MAE,
      performance_original$RMSE
    ),
  
  Updated =
    c(
      performance_updated$R2,
      performance_updated$MAE,
      performance_updated$RMSE
    )
  
) %>%
  mutate(
    
    Change =
      Updated - Original,
    
    Relative_change_percent =
      100 *
      (Updated - Original) /
      Original
    
  )

relative_improvement

############################################################
## Calibration / prediction bias
############################################################

prediction_bias <- tibble(
  
  Model = c(
    "Original model",
    "Updated model"
  ),
  
  Mean_error = c(
    mean(cv_bag$error_original),
    mean(cv_bag$error_updated)
  ),
  
  Median_error = c(
    median(cv_bag$error_original),
    median(cv_bag$error_updated)
  ),
  
  SD_error = c(
    sd(cv_bag$error_original),
    sd(cv_bag$error_updated)
  ),
  
  Mean_absolute_error = c(
    mean(cv_bag$abs_error_original),
    mean(cv_bag$abs_error_updated)
  )
  
)

prediction_bias

############################################################
## Upper tail of prediction error
############################################################

error_distribution <- tibble(
  
  Model = c(
    "Original model",
    "Updated model"
  ),
  
  Median_absolute_error = c(
    median(cv_bag$abs_error_original),
    median(cv_bag$abs_error_updated)
  ),
  
  P90_absolute_error = c(
    quantile(
      cv_bag$abs_error_original,
      0.90
    ),
    quantile(
      cv_bag$abs_error_updated,
      0.90
    )
  ),
  
  P95_absolute_error = c(
    quantile(
      cv_bag$abs_error_original,
      0.95
    ),
    quantile(
      cv_bag$abs_error_updated,
      0.95
    )
  )
  
)

error_distribution

# end
