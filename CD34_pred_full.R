############################################################
# CD34+ PBSC apheresis | revised manuscript analysis
# Gisterå and Lindahl | public transparency version
# R 4.5.0; packages: dplyr, ggplot2, lme4, slider, tidyr.
# install.packages(c('dplyr','ggplot2','lme4','slider','tidyr'))
# The clinical registry and confidential correction instructions
# are NOT distributed. This script documents the actual analyses;
# it is not independently runnable with the public repository alone.
# Run locally from the repository root with authorized private inputs.
# The original RDS is read only. Keep ALL analysis outputs private
# unless reviewed and approved for release; plots contain procedure data.
# The separately supplied model/ and tests/ files work without registry data.
############################################################
library(dplyr)
library(ggplot2)
library(lme4)
library(slider)

rds_path <- Sys.getenv('CD34_PRIVATE_DATA', unset='data/data_clean_final.rds')
correction_path <- Sys.getenv('CD34_PRIVATE_CORRECTIONS', unset='data/manual_corrections_private.rds')
if (!file.exists(rds_path) || !file.exists(correction_path)) {
  stop('Authorized registry data and confidential correction instructions are required; neither is included in this repository.')
}
output_dir <- Sys.getenv('CD34_PRIVATE_OUTPUT', unset='revision_final')
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
seed <- 123L
options(contrasts=c("contr.treatment","contr.poly"))
verified_error_rows <- integer(0) # Only independently documented errors, never CE2 alone.
raw <- readRDS(rds_path)



############################################################
## 00. MANUAL DATA CORRECTIONS
############################################################
##
## Confirmed data-entry errors identified during manual
## inspection of procedures with extreme CE2 values.
##
## Corrections are applied before cohort selection and
## calculation of derived variables.
##
## The original RDS file is not modified.
############################################################


############################################################
## 1. Procedures to exclude
##
## Confirmed errors without recoverable correct values.
############################################################

# Private RDS is a list of two data frames: exclusions and corrections.
# Exclusions: registry_id, harvest_series, harvest_day.
# Corrections: same key plus variable (character), value (numeric).
# The study used three exclusions and four corrected values in four procedures.
private_instructions <- readRDS(correction_path)
manual_exclusions <- private_instructions$exclusions
stopifnot(is.data.frame(manual_exclusions), nrow(manual_exclusions) == 3L)


############################################################
## 2. Procedures to correct
##
## Enter one row for each variable requiring correction.
##
## Permitted variables:
##   mon_cd34         = cells/µL
##   yield_self       = million CD34+ cells/kg
##   processed_liters = liters
##
## Enter the CORRECT value, not the difference between
## the incorrect and correct values.
############################################################

manual_corrections <- private_instructions$corrections
stopifnot(is.data.frame(manual_corrections), nrow(manual_corrections) == 4L)


############################################################
## 3. Verify identifiers and correction instructions
############################################################

# Accommodate a possible spelling difference in the
# registry's harvest series variable.

series_col <- if ("harvest_series" %in% names(raw)) {
  "harvest_series"
} else if ("harvets_series" %in% names(raw)) {
  "harvets_series"
} else {
  stop("Harvest series variable not found.")
}

key_cols <- c(
  "registry_id",
  "harvest_series",
  "harvest_day"
)

allowed_variables <- c(
  "mon_cd34",
  "yield_self",
  "processed_liters"
)

stopifnot(
  all(
    c(
      "registry_id",
      series_col,
      "harvest_day",
      "weight_kg",
      "ce",
      allowed_variables
    ) %in% names(raw)
  )
)

# Identify a procedure using all three identifiers.
# Stop if there is not exactly one matching procedure.

find_procedure <- function(entry) {
  
  ix <- which(
    as.character(raw$registry_id) ==
      as.character(entry$registry_id) &
      
      as.character(raw[[series_col]]) ==
      as.character(entry$harvest_series) &
      
      as.character(raw$harvest_day) ==
      as.character(entry$harvest_day)
  )
  
  if (length(ix) != 1L) {
    
    stop(
      paste0(
        "Expected exactly one matching procedure; found ", length(ix)
      )
    )
  }
  
  ix
}


# Validate the instruction tables.

stopifnot(
  !anyNA(manual_exclusions),
  !anyNA(manual_corrections),
  
  all(
    manual_corrections$variable %in%
      allowed_variables
  ),
  
  !anyDuplicated(
    manual_exclusions[key_cols]
  ),
  
  !anyDuplicated(
    manual_corrections[c(key_cols, "variable")]
  )
)

if (nrow(manual_corrections) > 0) {
  
  stopifnot(
    is.numeric(manual_corrections$value),
    
    all(is.finite(manual_corrections$value)),
    
    all(
      manual_corrections$value[
        manual_corrections$variable == "yield_self"
      ] >= 0
    ),
    
    all(
      manual_corrections$value[
        manual_corrections$variable != "yield_self"
      ] > 0
    )
  )
}


# Identify all rows before making any changes.

exclusion_rows <- vapply(
  seq_len(nrow(manual_exclusions)),
  function(i) {
    find_procedure(manual_exclusions[i, ])
  },
  integer(1)
)

correction_rows <- vapply(
  seq_len(nrow(manual_corrections)),
  function(i) {
    find_procedure(manual_corrections[i, ])
  },
  integer(1)
)


# Ensure that no procedure is both corrected and excluded.

if (any(correction_rows %in% exclusion_rows)) {
  stop("A procedure is listed for both correction and exclusion.")
}


############################################################
## 4. Apply manual corrections
############################################################

# Keep an untouched copy in memory.

raw_original <- raw

# Apply the confidential correction instructions without printing values.
for (i in seq_len(nrow(manual_corrections))) {
  ix <- correction_rows[i]
  variable <- manual_corrections$variable[i]
  raw[[variable]][ix] <- manual_corrections$value[i]
}

############################################################
## 5. Recalculate derived variables for corrected procedures
############################################################

# A procedure may have more than one corrected variable.

corrected_rows <- unique(correction_rows)

if (length(corrected_rows) > 0) {
  
  ix <- corrected_rows
  
  # Verify that CE2 can be recalculated.
  
  stopifnot(
    all(is.finite(raw$weight_kg[ix])),
    all(raw$weight_kg[ix] > 0),
    
    all(is.finite(raw$yield_self[ix])),
    all(raw$yield_self[ix] >= 0),
    
    all(is.finite(raw$mon_cd34[ix])),
    all(raw$mon_cd34[ix] > 0),
    
    all(is.finite(raw$processed_liters[ix])),
    all(raw$processed_liters[ix] > 0)
  )
  
  # Recalculate absolute yield in millions of CD34+ cells.
  
  absolute_yield <-
    raw$yield_self[ix] * raw$weight_kg[ix]
  
  # Update stored absolute yield, if present.
  
  if ("yield_total" %in% names(raw)) {
    
    raw$yield_total[ix] <- absolute_yield
  }
  
  # Update stored CE2.
  
  raw$ce[ix] <-
    absolute_yield /
    (
      raw$mon_cd34[ix] *
        raw$processed_liters[ix]
    )
}


############################################################
## 6. Remove confirmed erroneous procedures
############################################################
if (length(exclusion_rows) > 0) {
  raw <- raw[-exclusion_rows, ]
}

############################################################
## 8. Summary of data cleaning
############################################################

cat("\nManual data cleaning completed.\n")

cat(
  "Original registry procedures:",
  nrow(raw_original), "\n"
)

cat(
  "Procedures corrected:",
  length(corrected_rows), "\n"
)

cat(
  "Individual values corrected:",
  nrow(manual_corrections), "\n"
)

cat(
  "Procedures excluded:",
  length(exclusion_rows), "\n"
)

cat(
  "Procedures after manual data cleaning:",
  nrow(raw), "\n"
)


############################################################
## END OF MANUAL DATA CORRECTION MODULE
############################################################



required <- c('registry_id','ce','yield_self','weight_kg','mon_cd34','processed_liters',
              'group','mon_hb','LPK_new','bag_sample_result','bag_sample_time',
              'collection_time_total','weight_for_yield')
stopifnot(all(required %in% names(raw)))
valid <- is.finite
report <- function(x, name) {
  cat('\n--- ',name,' ---\n',sep=''); print(as.data.frame(x),row.names=FALSE)
  write.csv2(x,file.path(output_dir,paste0(name,'.csv')),row.names=FALSE,na='')
  invisible(x)
}
plot_save <- function(p,name,w=6,h=4.5) {
  print(p); ggsave(file.path(output_dir,paste0(name,'.pdf')),p,width=w,height=h)
  ggsave(file.path(output_dir,paste0(name,'.png')),p,width=w,height=h,dpi=300)
  invisible(p)
}
q <- function(x,p) if(any(is.finite(x))) unname(quantile(x[is.finite(x)],p)) else NA_real_
fmt <- function(x) sprintf('%.2f',x)
ids_n <- function(x) n_distinct(x$registry_id,na.rm=TRUE)


# 1. Cohort. CE2 fraction = absolute millions / (cells/uL * L).
group_levels <- c('Donator','lymfom','myelom','neuro','solida')
stopifnot(all(na.omit(as.character(raw$group)) %in% group_levels))
d <- raw %>% mutate(row_id=row_number(), group=factor(group,levels=group_levels),
  yield_total=yield_self*weight_kg, exposure=mon_cd34*processed_liters,
  ce_calc=yield_total/exposure,
  core_valid=!is.na(registry_id)&valid(yield_self)&yield_self>=0&valid(weight_kg)&weight_kg>0&
    valid(mon_cd34)&mon_cd34>0&valid(processed_liters)&processed_liters>0&
    valid(yield_total)&valid(exposure)&valid(ce_calc)&!row_id %in% verified_error_rows,
  clinical_range=valid(mon_cd34)&mon_cd34>=2&mon_cd34<=200,
  extra_valid=!is.na(group)&valid(mon_hb)&valid(LPK_new),
  original_ce = valid(ce_calc) &
    ce_calc >= .1 &
    ce_calc <= 1.1,
  eligibility=case_when(row_id %in% verified_error_rows ~ 'Verified error',
    !core_valid ~ 'Missing or invalid core data', !clinical_range ~ 'Outside CD34 range',
    !extra_valid ~ 'Missing baseline predictor', TRUE ~ 'Primary cohort'))
check <- filter(d,core_valid,valid(ce))
report(tibble(n=nrow(check),max_abs_difference=max(abs(check$ce_calc-check$ce)),
  n_difference_gt_0.01=sum(abs(check$ce_calc-check$ce)>.01)), 'audit_CE2_definition')
stopifnot(all(abs(check$ce_calc-check$ce)<=.01))
ce_data <- filter(d,core_valid,clinical_range)
a <- filter(d,eligibility=='Primary cohort')
restricted <- filter(a,original_ce)
flow <- report(bind_rows(lapply(list(Registry=d, `Valid core data`=filter(d,core_valid),
  `Clinical CD34 range`=ce_data, `Primary model`=a),function(z) tibble(n=nrow(z),individuals=ids_n(z))),.id='stage'),'Figure1_flow_counts')
report(d %>% group_by(eligibility) %>% summarise(n=n(),individuals=n_distinct(registry_id,na.rm=TRUE),.groups='drop'), 'audit_exclusion_reasons')
report(tibble(n_primary=nrow(a),n_original=nrow(restricted),n_restored=nrow(a)-nrow(restricted),
  CE2_below_0.1=sum(a$ce_calc<.1),CE2_above_1.1=sum(a$ce_calc>1.1),
  reconstructed_missing_CE2=sum(is.na(a$ce)),zero_yield=sum(a$yield_self==0)), 'audit_primary')
# The original analysis output above starts AFTER manual curation (2,022).
# The manuscript flow begins before curation (2,025); the three manually
# excluded procedures are included in the first exclusion count (337).
# This changes only the flow diagram bookkeeping, not the analytical cohort.
publication_flow <- flow
publication_flow$n[1] <- nrow(raw_original)
publication_flow$individuals[1] <- ids_n(raw_original)
publication_flow$stage[1] <- 'Initial registry cohort'
report(publication_flow, 'Figure1_publication_flow_counts')
report(tibble(stage=publication_flow$stage[-1],
  excluded_procedures=-diff(publication_flow$n)), 'Figure1_publication_exclusion_counts')
f <- publication_flow %>% mutate(y=rev(seq_len(n())), label=paste0(stage,'\n',n,' procedures; ',individuals,' individuals'))
plot_save(ggplot(f,aes(1,y))+geom_segment(data=head(f,-1),aes(x=1,xend=1,y=y-.2,yend=y-.8),
  arrow=grid::arrow(length=grid::unit(2,'mm')))+geom_label(aes(label=label),size=3.6)+
  scale_y_continuous(limits=c(.6,4.4))+xlim(.3,1.7)+theme_void(),'Figure1_flow',5,5)

# 2. Descriptive tables (Table 1 and Table S1). Procedure-weighted summaries; missingness explicit.
continuous <- c(age='Age (years)',weight_kg='Weight (kg)',mon_cd34='PB CD34 (cells/uL)',
  LPK_new='WBC (10^9/L)',mon_hb='Hemoglobin (g/L)',mon_platelets='Platelets (10^9/L)',
  mon_hct = 'Hematocrit (%)',processed_liters='Processed blood (L)',
  collection_time_total = 'Collection duration (min)',yield_total='Absolute yield (million)',
  yield_self='Yield (million/kg)',ce_percent='CE2 (%)',gcsf_days='G-CSF duration (days)',
  gcsf_total_me_kg='Cumulative G-CSF (MU/kg)')
categorical <- c(sex='Sex',group='Disease/donor category',first_harvest_day='First collection day',
  collection_after_chemo='Collection after chemotherapy',plerixafor_used='Plerixafor use')
# True/False mobilization indicators are not assumed mutually exclusive.
desc <- function(z) {
  z$ce_percent <- ifelse(z$core_valid,100*z$ce_calc,NA_real_)
  out <- tibble(variable=c('Procedures','Individuals'),level='',value=as.character(c(nrow(z),ids_n(z))),missing=NA_integer_)
  for(v in intersect(names(continuous),names(z))) {
    x <- z[[v]]; x <- x[is.finite(x)]
    s <- if(length(x)) paste0(fmt(median(x)),' (',fmt(q(x,.25)),'–',fmt(q(x,.75)),')') else 'NA'
    out <- bind_rows(out,tibble(variable=continuous[[v]],level='',value=s,missing=nrow(z)-length(x)))
  }
  for(v in intersect(names(categorical),names(z))) {
    x <- as.character(z[[v]]); levels_all <- sort(unique(na.omit(as.character(d[[v]]))))
    for(l in levels_all) {
      n <- sum(x==l,na.rm=TRUE); den <- sum(!is.na(x))
      out <- bind_rows(out,tibble(variable=categorical[[v]],level=l,
        value=if(den) sprintf('%d (%.1f%%)',n,100*n/den) else 'NA',missing=sum(is.na(x))))
    }
  }; out
}
by_group <- c(list(Overall=a),split(a,a$group,drop=TRUE))
baseline_long <- report(bind_rows(lapply(by_group,desc),.id='population'),'Table1_baseline_long')
# Wide, manuscript-friendly table; long version retains separate missing counts.
baseline_wide <- baseline_long %>% mutate(value=ifelse(is.na(missing)|missing==0,value,paste0(value,' [missing: ',missing,']'))) %>%
  select(population,variable,level,value) %>% tidyr::pivot_wider(names_from=population,values_from=value)
report(baseline_wide,'Table1_baseline_wide')
report(bind_rows(lapply(list(Included=a,Excluded_core=filter(d,!core_valid),
  Outside_CD34=filter(d,core_valid,!clinical_range),Missing_predictor=filter(d,core_valid,clinical_range,!extra_valid)),desc),.id='population'),'TableS_missing_and_excluded')
report(bind_rows(lapply(list(Stored_CE_available=filter(d,!is.na(ce)),Stored_CE_missing=filter(d,is.na(ce))),desc),.id='population'),'TableS_original_missing_CE')
report(tibble(variable=required,missing=sapply(required,function(v) sum(is.na(d[[v]])))), 'audit_missing_variables')
report(tibble(reason=c('Missing ID','Invalid/missing yield','Invalid/missing weight','Invalid/missing PB CD34','Invalid/missing processed volume'),
  n=c(sum(is.na(d$registry_id)),sum(!valid(d$yield_self)|d$yield_self<0,na.rm=TRUE),
  sum(!valid(d$weight_kg)|d$weight_kg<=0,na.rm=TRUE),sum(!valid(d$mon_cd34)|d$mon_cd34<=0,na.rm=TRUE),
  sum(!valid(d$processed_liters)|d$processed_liters<=0,na.rm=TRUE))), 'audit_core_missing_reasons_overlapping')

# 3. Association model and complete model specification. Weight is not fitted.
ce_formula <- ce_calc ~ group + mon_hb + LPK_new
fit_ce <- function(z) {
  m <- lm(ce_formula,data=z,na.action=na.fail)
  if(anyNA(coef(m))) stop('Rank-deficient CE2 model; inspect fold or group counts.')
  m
}
coef_table <- function(m) {
  s <- coef(summary(m)); ci <- confint(m)
  tibble(term=rownames(s),estimate=s[,1],lower=ci[,1],upper=ci[,2],p=s[,4])
}
final_ce <- fit_ce(a)
report(coef_table(final_ce),'Table2_CE2_coefficients')
report(tibble(n=nobs(final_ce),adjusted_R2=summary(final_ce)$adj.r.squared,
  residual_SD=sigma(final_ce),mean_CE2=mean(a$ce_calc)), 'Table2_model_summary')
mixed <- lmer(ce_calc ~ group+mon_hb+LPK_new+(1|registry_id),data=a,REML=TRUE)
mc <- fixef(mixed); mci <- confint(mixed,parm='beta_',method='Wald')
report(tibble(term=names(mc),estimate=unname(mc),lower=mci[,1],upper=mci[,2]),'TableS_mixed_CE2')
vc <- as.data.frame(VarCorr(mixed)); report(tibble(random_intercept_variance=vc$vcov[1],
  residual_variance=sigma(mixed)^2,ICC=vc$vcov[1]/(vc$vcov[1]+sigma(mixed)^2),singular=isSingular(mixed)), 'TableS_mixed_summary')
# Reviewer 1: explanatory association, not additional predictor selection.
report(bind_rows(lapply(list(baseline=ce_formula,plus_CD34=update(ce_formula,.~.+log(mon_cd34)),
  plus_CD34_volume=update(ce_formula,.~.+log(mon_cd34)+log(processed_liters))),function(f) {
    m<-lm(f,data=a); tibble(n=nobs(m),adjusted_R2=summary(m)$adj.r.squared)
  }),.id='model'),'audit_CE2_CD34_volume')
# Table S2: univariable associations, descriptive; no automatic variable selection.
scales <- c(age=10,weight_kg=10,mon_cd34=10,LPK_new=10,mon_mnc=10,gran_pct_calc=10,
  mon_hb=10,mon_hct=1,mon_platelets=100,gcsf_days=1,gcsf_total_me_kg=1,day_after_chemo=1)
catvars <- c('sex','group','typ_individ','first_harvest_day','collection_after_chemo','plerixafor_used')
uni <- function(v) {
  x <- ce_data[[v]]; ok <- if(v %in% names(scales)) valid(x) else !is.na(x)
  z <- data.frame(y=ce_data$ce_calc[ok],x=x[ok]); n <- nrow(z)
  if(n<3||length(unique(z$x))<2) return(NULL)
  continuous_var <- v %in% names(scales)
  z$x <- if(continuous_var) z$x/scales[[v]] else factor(z$x)
  m <- lm(y~x,data=z); s<-summary(m)
  tibble(variable=v,increment=if(continuous_var) scales[[v]] else NA_real_,
    estimate=if(continuous_var) coef(m)[2] else NA_real_,
    lower=if(continuous_var) confint(m)[2,1] else NA_real_,upper=if(continuous_var) confint(m)[2,2] else NA_real_,
    R2=s$r.squared,p=anova(m)$`Pr(>F)`[1],n=n,missing_pct=100*(nrow(ce_data)-n)/nrow(ce_data))
}
report(bind_rows(lapply(intersect(c(names(scales),catvars),names(ce_data)),uni)),'TableS_univariable_CE2')
plot_save(ggplot(ce_data,aes(100*ce_calc))+geom_histogram(bins=45,fill='steelblue',colour='white')+
  labs(x='Collection efficiency 2 (%)',y='Procedures')+theme_classic(),'FigureS_CE2_distribution')

# 4. Individual-grouped cross-validation (Table 3, Table S4), shared folds including sensitivity cohorts.
make_folds <- function(z,k=10L,seed=123L) {
  ids <- unique(z$registry_id); stopifnot(length(ids)>=k)
  set.seed(seed); tibble(registry_id=ids,fold=sample(rep(seq_len(k),length.out=length(ids))))
}
master <- make_folds(filter(d,core_valid),10L,seed)
a <- left_join(a,master,by='registry_id'); restricted <- filter(a,original_ce)
ce_to_yield <- function(ce,z,volume=z$processed_liters) pmax(0,ce)*z$mon_cd34*volume/z$weight_kg
cv_ce <- function(test,train=test,constant=FALSE) {
  p <- rep(NA_real_,nrow(test))
  for(k in sort(unique(test$fold))) {
    tr <- filter(train,fold!=k); idx <- which(test$fold==k)
    p[idx] <- if(constant) mean(tr$ce_calc) else predict(fit_ce(tr),newdata=test[idx,])
  }; stopifnot(all(is.finite(p))); p
}
metrics <- function(y,p) {
  stopifnot(length(y)==length(p),all(is.finite(y)),all(is.finite(p)))
  tibble(n=length(y),R2=1-sum((y-p)^2)/sum((y-mean(y))^2),MAE=mean(abs(y-p)),
    RMSE=sqrt(mean((y-p)^2)),bias=mean(p-y),abs_error_p95=q(abs(y-p),.95))
}
performance <- function(z,train=z) bind_rows(lapply(c('Constant CE2','Individualized CE2'),function(m) {
  p <- cv_ce(z,train,constant=m=='Constant CE2'); bind_cols(tibble(model=m,negative_CE2=sum(p<0)),metrics(z$yield_self,ce_to_yield(p,z)))
}))
perf <- report(performance(a),'Table3_primary_prediction')
report(tibble(MAE_reduction_pct=100*(1-perf$MAE[2]/perf$MAE[1]),RMSE_reduction_pct=100*(1-perf$RMSE[2]/perf$RMSE[1])), 'Table3_incremental_value')
report(bind_rows(primary=perf,original_restriction=performance(restricted),.id='cohort'),'TableS_CE2_sensitivity')
report(performance(a,restricted),'audit_restricted_training_same_test')
# Explicit out-of-scope check for reviewer: not part of model selection or primary claims.
outside <- filter(d,core_valid,extra_valid,!clinical_range) %>% left_join(master,by='registry_id')
if(nrow(outside)>0) report(bind_rows(lapply(list(Below_2=filter(outside,mon_cd34<2),Above_200=filter(outside,mon_cd34>200)),function(z) {
  if(!nrow(z)) return(NULL); performance(z,a)
}),.id='CD34_range'),'audit_outside_intended_range')
a$pred_ce <- cv_ce(a); a$pred_yield <- ce_to_yield(a$pred_ce,a)
plot_save(ggplot(a,aes(pred_yield,yield_self))+geom_point(alpha=.3)+geom_abline(linetype=2,colour='darkred')+
  coord_equal()+labs(x='Cross-validated predicted yield (million/kg)',y='Observed yield (million/kg)')+theme_classic(),'Figure2_prediction')
cal <- a %>% mutate(decile=ntile(pred_yield,10)) %>% group_by(decile) %>% summarise(n=n(),predicted=mean(pred_yield),observed=mean(yield_self),.groups='drop')
report(cal,'TableS_calibration')
plot_save(ggplot(cal,aes(predicted,observed))+geom_abline(linetype=2)+geom_point(size=2)+geom_line()+coord_equal()+
  labs(x='Mean predicted yield (million/kg)',y='Mean observed yield (million/kg)')+theme_classic(),'FigureS_calibration')

# 5. Empirical prediction intervals (Table S6). Inner OOF residuals, outer held-out coverage.
# Rolling quantiles (up to 301), LOESS span .25; boundary clamping, nonnegative limits.
fit_limits <- function(p,y) {
  z <- tibble(p=p,e=y-p) %>% arrange(p)
  z$lo <- slide_dbl(z$e,~q(.x,.025),.before=150,.after=150)
  z$mid <- slide_dbl(z$e,median,.before=150,.after=150)
  z$hi <- slide_dbl(z$e,~q(.x,.975),.before=150,.after=150)
  grid <- data.frame(p=seq(min(z$p),max(z$p),length.out=300))
  for(v in c('lo','mid','hi')) {
    m <- loess(reformulate('p',v),data=z,span=.25)
    grid[[v]] <- predict(m,newdata=grid)
    if(any(!is.finite(grid[[v]]))) stop('Nonfinite interval curve; inspect LOESS.')
  }
  lower <- pmin(grid$lo,grid$hi); upper <- pmax(grid$lo,grid$hi)
  grid$lo <- lower; grid$hi <- upper; grid$mid <- pmax(lower,pmin(upper,grid$mid)); grid
}
apply_limits <- function(grid,p) {
  lo <- approx(grid$p,grid$lo,xout=p,rule=2)$y
  hi <- approx(grid$p,grid$hi,xout=p,rule=2)$y
  tibble(lower=pmax(0,p+lo),upper=pmax(0,p+hi))
}
inner_oof <- function(z,k=5L,seed=123L) {
  z <- select(z,-any_of('fold')); z <- left_join(z,make_folds(z,k,seed),by='registry_id')
  cv_ce(z)
}
pi_cv <- bind_rows(lapply(sort(unique(a$fold)),function(k) {
  tr<-filter(a,fold!=k); te<-filter(a,fold==k)
  p_inner<-ce_to_yield(inner_oof(tr,5L,seed+k),tr)
  grid<-fit_limits(p_inner,tr$yield_self)
  p<-ce_to_yield(predict(fit_ce(tr),newdata=te),te)
  bind_cols(tibble(row_id=te$row_id,predicted=p,observed=te$yield_self),apply_limits(grid,p))
})) %>% mutate(covered=observed>=lower&observed<=upper,width=upper-lower)
pi_summary <- function(z) tibble(n=nrow(z),covered=sum(z$covered),coverage_pct=100*mean(z$covered),
  median_width=median(z$width),mean_width=mean(z$width))
report(bind_rows(mutate(pi_summary(pi_cv),quintile='Overall',.before=1),
  bind_rows(lapply(split(pi_cv,ntile(pi_cv$predicted,5)),pi_summary),.id='quintile') %>% mutate(quintile=paste('Quintile',quintile))), 'TableS_interval_coverage')
# Deployment curve calibrated from full-cohort out-of-fold predictions.
interval_grid <- fit_limits(a$pred_yield,a$yield_self)
write.csv(interval_grid,file.path(output_dir,'model_interval_grid.csv'),row.names=FALSE)
pg <- bind_cols(tibble(predicted=interval_grid$p),apply_limits(interval_grid,interval_grid$p))
plot_save(ggplot(pg,aes(predicted))+geom_ribbon(aes(ymin=lower,ymax=upper),fill='steelblue',alpha=.25)+
  geom_line(aes(y=predicted))+geom_point(data=pi_cv,aes(y=observed),alpha=.12,size=.7)+
  labs(x='Predicted yield (million/kg)',y='Observed yield / empirical 95% limits (million/kg)')+theme_classic(),'Figure3_prediction_intervals')
report(bind_cols(tibble(predicted=c(1,2,4,6,8)),apply_limits(interval_grid,c(1,2,4,6,8))), 'interval_examples')

# 6. Interim analysis (Table 4, Table S7). Sampling routine for healthy donors; selective for autologous
# collections when it informs management (early stopping or planning another day).
# Actual interim volume unavailable: retrospective approximation uses final time/volume.
# Remaining volume is observed, potentially affected by the interim result; not a
# prospective stopping-rule validation. Negative measured additional yield retained.
a <- a %>% mutate(sample_recorded=!is.na(bag_sample_result),
  interim_valid=valid(bag_sample_result)&bag_sample_result>=0&valid(weight_for_yield)&weight_for_yield>0&
    valid(bag_sample_time)&bag_sample_time>0&valid(collection_time_total)&collection_time_total>bag_sample_time)
b <- a %>% filter(interim_valid) %>% mutate(
  bag_yield_self=bag_sample_result*weight_for_yield/weight_kg,
  fraction=bag_sample_time/collection_time_total,
  bag_processed_liters=processed_liters*fraction,
  remaining_liters=processed_liters-bag_processed_liters,
  additional_yield=yield_self-bag_yield_self,
  interim_CE2=bag_yield_self*weight_kg/(mon_cd34*bag_processed_liters),
  remaining_CE2=additional_yield*weight_kg/(mon_cd34*remaining_liters)) %>%
  filter(valid(interim_CE2),valid(remaining_CE2),remaining_liters>0)
stopifnot(nrow(b)>0)
report(bind_rows(lapply(list(Usable_interim=b,No_usable_interim=filter(a,!row_id %in% b$row_id)),desc),.id='population'),'TableS_interim_characteristics')
report(a %>% group_by(group) %>% summarise(n=n(),recorded=sum(sample_recorded),usable=sum(row_id %in% b$row_id),.groups='drop'), 'audit_interim_by_group')
report(tibble(n=nrow(b),individuals=ids_n(b),recorded=sum(a$sample_recorded),
  recorded_but_unusable=sum(a$sample_recorded)-nrow(b),negative_additional=sum(b$additional_yield<0),
  min_additional=min(b$additional_yield),fraction_median=median(b$fraction),fraction_q1=q(b$fraction,.25),
  fraction_q3=q(b$fraction,.75),remaining_volume_median=median(b$remaining_liters),
  correlation=cor(b$interim_CE2,b$remaining_CE2)), 'audit_interim')
# Cluster bootstrap for Pearson r, resampling individuals rather than procedures.
set.seed(seed); clusters <- split(seq_len(nrow(b)),b$registry_id,drop=TRUE)
boot_r <- replicate(1000,{ix<-unlist(sample(clusters,length(clusters),replace=TRUE),use.names=FALSE); cor(b$interim_CE2[ix],b$remaining_CE2[ix])})
report(tibble(r=cor(b$interim_CE2,b$remaining_CE2),lower=q(boot_r,.025),upper=q(boot_r,.975)), 'interim_correlation')
plot_save(ggplot(b,aes(100*interim_CE2,100*remaining_CE2))+geom_point(alpha=.35)+geom_abline(linetype=2)+
  geom_smooth(method='lm',se=FALSE,colour='steelblue')+labs(x='Interim CE2 (%)',y='Remaining-period CE2 (%)')+theme_classic(),'Figure4_interim_remaining_CE2')

# Outer validation: all procedures of held-out individuals excluded from both stages.
# Inner OOF baseline CE2 used for training the matched recalibration models.
# Two fitted segment models differ ONLY by observed interim CE2.
segment_formula <- remaining_CE2 ~ baseline_CE2
updated_formula <- remaining_CE2 ~ baseline_CE2 + interim_CE2
interim_cv <- bind_rows(lapply(sort(unique(b$fold)),function(k) {
  tr <- filter(a,fold!=k); te <- filter(b,fold==k); bt <- filter(b,fold!=k)
  tr$baseline_CE2 <- pmax(0,inner_oof(tr,5L,seed+100L+k))
  bt$baseline_CE2 <- tr$baseline_CE2[match(bt$row_id,tr$row_id)]
  te$baseline_CE2 <- pmax(0,predict(fit_ce(tr),newdata=te))
  stopifnot(all(is.finite(bt$baseline_CE2)),all(is.finite(te$baseline_CE2)))
  m0 <- lm(segment_formula,data=bt,na.action=na.fail)
  m1 <- lm(updated_formula,data=bt,na.action=na.fail)
  te$pre_apheresis <- ce_to_yield(te$baseline_CE2,te)
  te$baseline_remaining <- ce_to_yield(te$baseline_CE2,te,te$remaining_liters)
  te$interim_extrapolation <- ce_to_yield(te$interim_CE2,te,te$remaining_liters)
  p0 <- predict(m0,newdata=te); p1 <- predict(m1,newdata=te)
  te$negative_segment <- p0<0; te$negative_updated <- p1<0
  te$segment_baseline <- ce_to_yield(p0,te,te$remaining_liters)
  te$segment_updated <- ce_to_yield(p1,te,te$remaining_liters)
  te
}))
strategies <- c('baseline_remaining','interim_extrapolation','segment_baseline','segment_updated')
remaining_perf <- report(bind_rows(lapply(strategies,function(v) bind_cols(tibble(model=v),
  metrics(interim_cv$additional_yield,interim_cv[[v]])))), 'Table4_remaining_yield')
report(bind_rows(bind_cols(tibble(model='pre_apheresis'),metrics(interim_cv$yield_self,interim_cv$pre_apheresis)),
  bind_rows(lapply(strategies,function(v) bind_cols(tibble(model=v),metrics(interim_cv$yield_self,interim_cv$bag_yield_self+interim_cv[[v]]))))), 'Table4_final_yield')
report(tibble(MAE_reduction_pct=100*(1-remaining_perf$MAE[4]/remaining_perf$MAE[3]),
  RMSE_reduction_pct=100*(1-remaining_perf$RMSE[4]/remaining_perf$RMSE[3]),
  improved_pct=100*mean(abs(interim_cv$additional_yield-interim_cv$segment_updated)<abs(interim_cv$additional_yield-interim_cv$segment_baseline)),
  negative_recalibrated=sum(interim_cv$negative_segment),negative_updated=sum(interim_cv$negative_updated)), 'interim_incremental_value')
# Fit deployment updating models using cross-fitted baseline CE2 from full cohort.
b$baseline_CE2 <- pmax(0,a$pred_ce[match(b$row_id,a$row_id)])
final_segment <- lm(segment_formula,data=b); final_updated <- lm(updated_formula,data=b)
report(coef_table(final_segment),'model_segment_baseline_coefficients')
report(coef_table(final_updated),'model_segment_updated_coefficients')

# 7. Model specification: preliminary pre-apheresis and interim point parameters.
# Coefficients and aggregate grid only; no fitted model object or registry records.
# The final model_spec_v2 export at the end adds interim-specific intervals.
# The published Version 1.0 calculator uses the separately maintained
# model/predict_cd34.R reference and docs/calculator.js, not the superseded
# combined interim-CE2 calculator function in the development script.
model_spec <- list(ce=coef(final_ce),constant=mean(a$ce_calc),segment=coef(final_segment),
  updated=coef(final_updated),groups=group_levels,interval_grid=interval_grid,
  ranges=list(cd34=c(2,200),hb=range(a$mon_hb),wbc=range(a$LPK_new),volume=range(a$processed_liters),weight=range(a$weight_kg)))
saveRDS(model_spec,file.path(output_dir,'model_spec.rds'))
writeLines(capture.output(dput(model_spec)),file.path(output_dir,'model_spec.txt'))

############################################################
# PUBLICATION FIGURES
############################################################

blue       <- "#447EA5"
light_blue <- "#D5E4EE"
graphite   <- "#444444"
ref_gray   <- "#888888"

theme_publication <- function(base_size = 11) {
  
  theme_classic(
    base_size = base_size,
    base_family = "sans"
  ) +
    
    theme(
      text = element_text(colour = graphite),
      
      axis.title = element_text(
        size = base_size,
        colour = graphite
      ),
      
      axis.title.x = element_text(
        margin = margin(t = 9)
      ),
      
      axis.title.y = element_text(
        margin = margin(r = 9)
      ),
      
      axis.text = element_text(
        size = base_size - 1,
        colour = graphite
      ),
      
      axis.line = element_line(
        linewidth = 0.4,
        colour = graphite
      ),
      
      axis.ticks = element_line(
        linewidth = 0.35,
        colour = graphite
      ),
      
      axis.ticks.length = grid::unit(2, "mm"),
      
      panel.background = element_rect(
        fill = "white",
        colour = NA
      ),
      
      plot.background = element_rect(
        fill = "white",
        colour = NA
      ),
      
      plot.margin = margin(8, 10, 8, 8)
    )
}

yield_unit <- expression(
  paste("CD34"^"+", " cells (", times, 10^6, "/kg)")
)

# dedicated export function

figure_dir <- file.path(
  output_dir,
  "publication_figures"
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

save_publication <- function(
    p, name, width = 5, height = 4.5
) {
  
  print(p)
  
  ggsave(
    filename = file.path(
      figure_dir, paste0(name, ".pdf")
    ),
    plot = p,
    width = width,
    height = height,
    units = "in",
    bg = "white"
  )
  
  ggsave(
    filename = file.path(
      figure_dir, paste0(name, ".tiff")
    ),
    plot = p,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )
  
  invisible(p)
}

#############################################################
# FIGURE 2
# Observed versus predicted CD34+ cell yield
############################################################

yield_max <- ceiling(
  max(
    c(a$pred_yield, a$yield_self),
    na.rm = TRUE
  ) / 5
) * 5

p2 <- ggplot(
  a,
  aes(x = pred_yield, y = yield_self)
) +
  
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    colour = ref_gray,
    linewidth = 0.45
  ) +
  
  geom_point(
    colour = blue,
    alpha = 0.32,
    size = 1.1,
    shape = 16
  ) +
  
  scale_x_continuous(
    breaks = seq(0, yield_max, 5)
  ) +
  
  scale_y_continuous(
    breaks = seq(0, yield_max, 5)
  ) +
  
  coord_equal(
    xlim = c(0, yield_max),
    ylim = c(0, yield_max),
    expand = FALSE
  ) +
  
  labs(
    x = expression(
      paste("Predicted CD34"^"+",
            " yield (", "\u00D7", 10^6, " cells/kg)")
    ),
    y = expression(
      paste("Observed CD34"^"+",
            " yield (", "\u00D7", 10^6, " cells/kg)")
    )
  ) +
  
  theme_publication()

save_publication(
  p2,
  "Figure2_prediction",
  width = 5,
  height = 5
)

############################################################
# FIGURE 3
# Empirical prediction intervals
############################################################

p3 <- ggplot() +
  
  geom_ribbon(
    data = pg,
    aes(
      x = predicted,
      ymin = lower,
      ymax = upper
    ),
    fill = light_blue
  ) +
  
  geom_line(
    data = pg,
    aes(x = predicted, y = lower),
    colour = blue,
    linewidth = 0.35,
    alpha = 0.65
  ) +
  
  geom_line(
    data = pg,
    aes(x = predicted, y = upper),
    colour = blue,
    linewidth = 0.35,
    alpha = 0.65
  ) +
  
  geom_point(
    data = pi_cv,
    aes(x = predicted, y = observed),
    colour = graphite,
    alpha = 0.22,
    size = 0.85,
    shape = 16
  ) +
  
  geom_abline(
    intercept = 0,
    slope = 1,
    colour = graphite,
    linewidth = 0.45,
    linetype = "dashed"
  ) +
  
  scale_x_continuous(
    breaks = seq(0, 25, 5),
    expand = expansion(mult = c(0, 0.03))
  ) +
  
  scale_y_continuous(
    breaks = seq(0, 30, 5),
    expand = expansion(mult = c(0, 0.03))
  ) +
  
  labs(
    x = expression(
      paste("Predicted CD34"^"+",
            " yield (", "\u00D7", 10^6, " cells/kg)")
    ),
    y = expression(
      paste("Observed CD34"^"+",
            " yield (", "\u00D7", 10^6, " cells/kg)")
    )
  )+
  
  theme_publication()

save_publication(
  p3,
  "Figure3_prediction_intervals",
  width = 6.5,
  height = 4.5
)


############################################################
# FIGURE S1
# Distribution of collection efficiency
############################################################

pS1 <- ggplot(
  ce_data,
  aes(x = 100 * ce_calc)
) +
  
  geom_histogram(
    binwidth = 2.5,
    boundary = 0,
    fill = blue,
    colour = "white",
    linewidth = 0.2
  ) +
  
  geom_vline(
    xintercept = 100 * median(ce_data$ce_calc),
    colour = graphite,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  
  scale_x_continuous(
    breaks = seq(0, 200, 25)
  ) +
  
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.05))
  ) +
  
  labs(
    x = "Collection efficiency (CE2, %)",
    y = "Number of procedures"
  ) +
  
  theme_publication()

save_publication(
  pS1,
  "FigureS1_CE2_distribution",
  width = 6,
  height = 4
)

############################################################
# FIGURE S2
# Cross-validated calibration
############################################################

cal_max <- ceiling(
  max(c(cal$predicted, cal$observed)) / 3
) * 3

pS2 <- ggplot(
  cal,
  aes(x = predicted, y = observed)
) +
  
  geom_abline(
    intercept = 0,
    slope = 1,
    colour = ref_gray,
    linetype = "dashed",
    linewidth = 0.45
  ) +
  
  geom_line(
    colour = blue,
    linewidth = 0.65
  ) +
  
  geom_point(
    colour = blue,
    size = 2.3
  ) +
  
  scale_x_continuous(
    breaks = seq(0, cal_max, 3)
  ) +
  
  scale_y_continuous(
    breaks = seq(0, cal_max, 3)
  ) +
  
  coord_equal(
    xlim = c(0, cal_max),
    ylim = c(0, cal_max),
    expand = FALSE
  ) +
  
  labs(
    x = expression(
      paste("Mean predicted yield (",
            "\u00D7", 10^6, " cells/kg)")
    ),
    y = expression(
      paste("Mean observed yield (",
            "\u00D7", 10^6, " cells/kg)")
    )
  ) +
  
  theme_publication()

save_publication(
  pS2,
  "FigureS2_calibration",
  width = 5,
  height = 5
)


############################################################
# FIGURE S3
# Interim versus remaining-period CE2
############################################################

ce_range <- range(
  c(
    100 * b$interim_CE2,
    100 * b$remaining_CE2
  ),
  na.rm = TRUE
)

ce_limits <- c(
  floor(ce_range[1] / 25) * 25,
  ceiling(ce_range[2] / 25) * 25
)

ce_breaks <- seq(
  ce_limits[1],
  ce_limits[2],
  25
)

pS3 <- ggplot(
  b,
  aes(
    x = 100 * interim_CE2,
    y = 100 * remaining_CE2
  )
) +
  
  geom_hline(
    yintercept = 0,
    colour = "#CCCCCC",
    linewidth = 0.3
  ) +
  
  geom_abline(
    intercept = 0,
    slope = 1,
    colour = ref_gray,
    linetype = "dashed",
    linewidth = 0.45
  ) +
  
  geom_point(
    colour = graphite,
    alpha = 0.40,
    size = 1.5,
    shape = 16
  ) +
  
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    colour = blue,
    linewidth = 0.85
  ) +
  
  scale_x_continuous(
    breaks = ce_breaks
  ) +
  
  scale_y_continuous(
    breaks = ce_breaks
  ) +
  
  coord_equal(
    xlim = c(
      0,
      ceiling(max(100 * b$interim_CE2) / 25) * 25
    ),
    ylim = ce_limits,
    expand = FALSE
  ) +
  
  labs(
    x = "Interim CE2 (%)",
    y = "Remaining-period CE2 (%)"
  ) +
  
  theme_publication()

save_publication(
  pS3,
  "FigureS3_interim_remaining_CE2",
  width = 5,
  height = 6
)



############################################################
############################################################
# EXPLORATORY PEDIATRIC VS ADULT ANALYSIS (TABLE S5)
############################################################

age_data <- a %>%
  filter(
    group != "Donator",
    !is.na(age),
    is.finite(age)
  ) %>%
  mutate(
    age_group = factor(
      if_else(age < 18, "Pediatric", "Adult"),
      levels = c("Adult", "Pediatric")
    )
  )

# Apply the existing constant CE2 model
# without changing the original training population

constant_ce <- cv_ce(a, constant = TRUE)

age_data$pred_constant <- ce_to_yield(
  constant_ce[match(age_data$row_id, a$row_id)],
  age_data
)

# Add existing nested-CV prediction intervals

age_data <- age_data %>%
  left_join(
    pi_cv %>%
      select(row_id, lower, upper, covered, width),
    by = "row_id"
  )

stopifnot(
  !anyDuplicated(age_data$row_id),
  !anyNA(age_data$covered)
)

# Describe the population

median_iqr <- function(x, digits = 1) {
  x <- x[is.finite(x)]
  
  if (!length(x)) return(NA_character_)
  
  sprintf(
    paste0("%.", digits, "f (%.", digits,
           "f–%.", digits, "f)"),
    median(x),
    quantile(x, 0.25),
    quantile(x, 0.75)
  )
}

age_characteristics <- age_data %>%
  group_by(age_group) %>%
  summarise(
    Procedures = n(),
    Individuals = n_distinct(registry_id),
    Age = median_iqr(age),
    Weight = median_iqr(weight_kg),
    PB_CD34 = median_iqr(mon_cd34),
    WBC = median_iqr(LPK_new),
    Hemoglobin = median_iqr(mon_hb),
    Processed_volume = median_iqr(processed_liters),
    Observed_yield = median_iqr(yield_self, 2),
    Observed_CE2 = median_iqr(100 * ce_calc),
    Mean_observed_CE2 = mean(100 * ce_calc),
    Mean_predicted_CE2 = mean(100 * pred_ce),
    CE2_bias = mean(100 * (pred_ce - ce_calc)),
    .groups = "drop"
  )

print(age_characteristics, width = Inf)

age_diagnoses <- age_data %>%
  count(age_group, group) %>%
  group_by(age_group) %>%
  mutate(percentage = 100 * n / sum(n)) %>%
  ungroup()

print(age_diagnoses, n = Inf)

# Compare cross-validated predictive performance

age_performance <- bind_rows(
  age_data %>%
    mutate(
      model = "Constant CE2",
      prediction = pred_constant
    ),
  age_data %>%
    mutate(
      model = "Individualized CE2",
      prediction = pred_yield
    )
) %>%
  group_by(age_group, model) %>%
  summarise(
    n = n(),
    Individuals = n_distinct(registry_id),
    R2 = 1 - sum((yield_self - prediction)^2) /
      sum((yield_self - mean(yield_self))^2),
    MAE = mean(abs(prediction - yield_self)),
    RMSE = sqrt(mean((prediction - yield_self)^2)),
    Bias = mean(prediction - yield_self),
    Relative_MAE_pct = 100 *
      mean(abs(prediction - yield_self)) /
      mean(yield_self),
    Absolute_error_p95 = unname(
      quantile(abs(prediction - yield_self), 0.95)
    ),
    .groups = "drop"
  )

print(age_performance, width = Inf)

# Compare prediction interval coverage

age_interval_coverage <- age_data %>%
  group_by(age_group) %>%
  summarise(
    n = n(),
    Covered = sum(covered),
    Coverage_pct = 100 * mean(covered),
    Median_width = median(width),
    Mean_width = mean(width),
    .groups = "drop"
  )

print(age_interval_coverage, width = Inf)

# Explore whether pediatric status is independently associated with CE2

age_ce_model <- lme4::lmer(
  ce_calc ~ age_group + group + mon_hb + LPK_new +
    (1 | registry_id),
  data = droplevels(age_data),
  REML = TRUE
)

age_coef <- lme4::fixef(age_ce_model)
age_ci <- confint(
  age_ce_model,
  parm = "age_groupPediatric",
  method = "Wald"
)

age_effect <- data.frame(
  Predictor = "Pediatric vs adult",
  Estimate_pp = 100 * unname(
    age_coef["age_groupPediatric"]
  ),
  Lower_95 = 100 * age_ci[1, 1],
  Upper_95 = 100 * age_ci[1, 2],
  Singular = lme4::isSingular(age_ce_model)
)

print(age_effect)

# Export the supplementary results

report(
  age_characteristics,
  "TableS_age_characteristics"
)

report(
  age_diagnoses,
  "TableS_age_diagnoses"
)

report(
  age_performance,
  "TableS_age_prediction_performance"
)

report(
  age_interval_coverage,
  "TableS_age_interval_coverage"
)

report(
  age_effect,
  "TableS_age_adjusted_CE2"
)


###############

############################################################
# INTERIM PREDICTION UNCERTAINTY (TABLE S8)
# Evaluation of transferred pre-apheresis prediction intervals
############################################################

interim_pi <- bind_rows(
  lapply(sort(unique(interim_cv$fold)), function(k) {
    
    # Same training data and interval calibration procedure
    # as in the original nested prediction interval analysis
    
    tr <- a %>%
      filter(fold != k)
    
    te <- interim_cv %>%
      filter(fold == k)
    
    # Estimate residual quantile curves exclusively
    # from the outer training population
    
    p_inner <- ce_to_yield(
      inner_oof(tr, 5L, seed + k),
      tr
    )
    
    grid_k <- fit_limits(
      p_inner,
      tr$yield_self
    )
    
    ########################################################
    # A. Original pre-apheresis prediction
    ########################################################
    
    pre_limits <- apply_limits(
      grid_k,
      te$pre_apheresis
    )
    
    pre <- te %>%
      transmute(
        row_id,
        registry_id,
        fold,
        group,
        fraction,
        observed = yield_self,
        interim_yield = bag_yield_self,
        predicted_remaining = baseline_remaining,
        method = "A. Pre-apheresis",
        predicted = pre_apheresis,
        lower = pre_limits$lower,
        upper = pre_limits$upper
      )
    
    ########################################################
    # B. Observed interim yield + baseline remaining yield
    ########################################################
    
    baseline_limits <- apply_limits(
      grid_k,
      te$baseline_remaining
    )
    
    baseline <- te %>%
      transmute(
        row_id,
        registry_id,
        fold,
        group,
        fraction,
        observed = yield_self,
        interim_yield = bag_yield_self,
        predicted_remaining = baseline_remaining,
        method = "B. Interim + baseline CE2",
        predicted = bag_yield_self + baseline_remaining,
        lower = bag_yield_self + baseline_limits$lower,
        upper = bag_yield_self + baseline_limits$upper
      )
    
    ########################################################
    # C. Observed interim yield + recalibrated remaining yield
    ########################################################
    
    segment_limits <- apply_limits(
      grid_k,
      te$segment_baseline
    )
    
    segment <- te %>%
      transmute(
        row_id,
        registry_id,
        fold,
        group,
        fraction,
        observed = yield_self,
        interim_yield = bag_yield_self,
        predicted_remaining = segment_baseline,
        method = "C. Interim + recalibrated CE2",
        predicted = bag_yield_self + segment_baseline,
        lower = bag_yield_self + segment_limits$lower,
        upper = bag_yield_self + segment_limits$upper
      )
    
    bind_rows(pre, baseline, segment)
  })
) %>%
  mutate(
    covered = observed >= lower & observed <= upper,
    below = observed < lower,
    above = observed > upper,
    width = upper - lower,
    error = predicted - observed
  )

stopifnot(
  nrow(interim_pi) == 3 * nrow(interim_cv),
  all(is.finite(interim_pi$lower)),
  all(is.finite(interim_pi$upper)),
  all(interim_pi$upper >= interim_pi$lower)
)

############################################################
# OVERALL INTERVAL PERFORMANCE
############################################################

summarise_interim_pi <- function(z) {
  
  z %>%
    summarise(
      Procedures = n(),
      Individuals = n_distinct(registry_id),
      Covered = sum(covered),
      Coverage_pct = 100 * mean(covered),
      Below_n = sum(below),
      Below_pct = 100 * mean(below),
      Above_n = sum(above),
      Above_pct = 100 * mean(above),
      Median_width = median(width),
      Mean_width = mean(width),
      MAE = mean(abs(error)),
      RMSE = sqrt(mean(error^2)),
      Bias = mean(error),
      .groups = "drop"
    )
}

interim_pi_overall <- interim_pi %>%
  group_by(method) %>%
  summarise_interim_pi()

report(
  interim_pi_overall,
  "Interim_PI_overall"
)

############################################################
# PAIRED REDUCTION IN INTERVAL WIDTH
############################################################

interim_pi_width <- interim_pi %>%
  select(row_id, method, width) %>%
  tidyr::pivot_wider(
    names_from = method,
    values_from = width
  ) %>%
  rename(
    pre = `A. Pre-apheresis`,
    baseline = `B. Interim + baseline CE2`,
    recalibrated = `C. Interim + recalibrated CE2`
  ) %>%
  filter(pre > 0)

interim_pi_reduction <- tibble(
  Method = c(
    "B. Interim + baseline CE2",
    "C. Interim + recalibrated CE2"
  ),
  
  Median_width_reduction_pct = c(
    median(
      100 * (1 - interim_pi_width$baseline /
               interim_pi_width$pre)
    ),
    median(
      100 * (1 - interim_pi_width$recalibrated /
               interim_pi_width$pre)
    )
  ),
  
  Narrower_interval_pct = c(
    100 * mean(
      interim_pi_width$baseline < interim_pi_width$pre
    ),
    100 * mean(
      interim_pi_width$recalibrated < interim_pi_width$pre
    )
  )
)

report(
  interim_pi_reduction,
  "Interim_PI_width_reduction"
)

############################################################
# COVERAGE BY SAMPLING FRACTION
############################################################

sampling_groups <- interim_cv %>%
  transmute(
    row_id,
    sampling_group = ntile(fraction, 3)
  )

interim_pi_timing <- interim_pi %>%
  left_join(sampling_groups, by = "row_id") %>%
  group_by(method, sampling_group) %>%
  summarise(
    Procedures = n(),
    Individuals = n_distinct(registry_id),
    Fraction_min_pct = 100 * min(fraction),
    Fraction_median_pct = 100 * median(fraction),
    Fraction_max_pct = 100 * max(fraction),
    Coverage_pct = 100 * mean(covered),
    Below_pct = 100 * mean(below),
    Above_pct = 100 * mean(above),
    Median_width = median(width),
    MAE = mean(abs(error)),
    .groups = "drop"
  )

report(
  interim_pi_timing,
  "Interim_PI_by_sampling_fraction"
)

############################################################
# COVERAGE BY PREDICTED REMAINING YIELD
############################################################

remaining_groups <- interim_cv %>%
  transmute(
    row_id,
    remaining_group = ntile(segment_baseline, 3)
  )

interim_pi_remaining <- interim_pi %>%
  left_join(remaining_groups, by = "row_id") %>%
  filter(method != "A. Pre-apheresis") %>%
  group_by(method, remaining_group) %>%
  summarise(
    Procedures = n(),
    Individuals = n_distinct(registry_id),
    Remaining_min = min(predicted_remaining),
    Remaining_median = median(predicted_remaining),
    Remaining_max = max(predicted_remaining),
    Coverage_pct = 100 * mean(covered),
    Below_pct = 100 * mean(below),
    Above_pct = 100 * mean(above),
    Median_width = median(width),
    MAE = mean(abs(error)),
    .groups = "drop"
  )

report(
  interim_pi_remaining,
  "Interim_PI_by_remaining_yield"
)

############################################################
# DIAGNOSTIC: FINAL YIELD BELOW INTERIM YIELD
############################################################

interim_pi_negative <- interim_pi %>%
  group_by(method) %>%
  summarise(
    Procedures = n(),
    Final_below_interim = sum(
      observed < interim_yield
    ),
    Missed_negative_remaining = sum(
      observed < interim_yield & !covered
    ),
    Missed_nonnegative_remaining = sum(
      observed >= interim_yield & !covered
    ),
    Lower_equals_interim = sum(
      abs(lower - interim_yield) < 1e-10
    ),
    .groups = "drop"
  )

report(
  interim_pi_negative,
  "Interim_PI_negative_remaining_diagnostic"
)

# Interim-specific intervals: nested validation of the constant and scaled methods.
# No changes to the primary models or existing predictions.
stopifnot(exists('interim_pi'), exists('interim_cv'), exists('a'), exists('b'),
          !anyDuplicated(interim_cv$row_id))

# Fit the two-stage point model without using any test individual's data.
segment_predict <- function(train, train_b, test_b, s) {
  train_ce <- pmax(0, inner_oof(train, 5L, s))
  train_b$baseline_CE2 <- train_ce[match(train_b$row_id, train$row_id)]
  test_b$baseline_CE2 <- pmax(0, predict(fit_ce(train), newdata=test_b))
  stopifnot(all(is.finite(train_b$baseline_CE2)), all(is.finite(test_b$baseline_CE2)),
            !any(test_b$registry_id %in% train$registry_id))
  m <- lm(remaining_CE2 ~ baseline_CE2, data=train_b, na.action=na.fail)
  ce_to_yield(predict(m, newdata=test_b), test_b, test_b$remaining_liters)
}

# Cross-fit the entire two-stage point model inside outer training data.
segment_inner <- function(train, train_b, s) {
  f <- make_folds(train, 5L, s)
  train <- left_join(select(train, -any_of('fold')), f, by='registry_id')
  train_b <- left_join(select(train_b, -any_of('fold')), f, by='registry_id')
  bind_rows(lapply(sort(unique(train_b$fold)), function(j) {
    tr <- filter(train, fold != j)
    bt <- filter(train_b, fold != j)
    te <- filter(train_b, fold == j)
    p <- segment_predict(tr, bt, te, s + 100L + j)
    tibble(row_id=te$row_id, remaining=p,
           residual=te$yield_self - te$bag_yield_self - p)
  }))
}

# Fit empirical residual quantiles; scale model is deliberately simple.
# Nonnegative intercept/slope; small fixed floor avoids division by zero.
fit_interim_limits <- function(z) {
  x <- z$remaining; e <- z$residual
  stopifnot(all(is.finite(x)), all(is.finite(e)), all(x>=0))
  # Rescale x for numerical optimization, then return original-scale slope.
  xs <- max(mean(x), 0.01)
  opt <- optim(c(max(mean(abs(e)), 0.05), 0), function(v) {
    mean((abs(e) - (v[1] + v[2]*x/xs))^2)
  }, method='L-BFGS-B', lower=c(0.05,0))
  stopifnot(opt$convergence==0)
  intercept <- opt$par[1]; slope <- opt$par[2]/xs
  scale <- intercept + slope*x
  list(constant=unname(quantile(e,c(.025,.975))),
       intercept=intercept, slope=slope,
       standardized=unname(quantile(e/scale,c(.025,.975))),
       range=range(x))
}

apply_interim_limits <- function(spec, p, measured, method) {
  center <- measured+p
  if(method=='constant') {
    lo <- spec$constant[1]; hi <- spec$constant[2]
  } else {
    scale <- spec$intercept + spec$slope*p
    lo <- scale*spec$standardized[1]; hi <- scale*spec$standardized[2]
  }
  # Only final viable yield is constrained to be nonnegative.
  tibble(lower=pmax(0, center+lo), upper=pmax(0, center+hi))
}

interim_pi_new <- bind_rows(lapply(sort(unique(interim_cv$fold)), function(k) {
  tr <- filter(a, fold!=k); bt <- filter(b, fold!=k)
  te <- filter(interim_cv, fold==k)
  z <- segment_inner(tr, bt, seed+1000L+10L*k)
  stopifnot(nrow(z)==nrow(bt), !anyDuplicated(z$row_id), setequal(z$row_id,bt$row_id))
  spec_k <- fit_interim_limits(z)
  bind_rows(lapply(c('constant','scaled'), function(m) {
    lim <- apply_interim_limits(spec_k, te$segment_baseline, te$bag_yield_self,m)
    bind_cols(te %>% transmute(row_id,registry_id,fold,group,fraction,
                               observed=yield_self, interim_yield=bag_yield_self,
                               predicted_remaining=segment_baseline,
                               method=if(m=='constant') 'D. Interim-specific constant' else 'E. Interim-specific scaled',
                               predicted=bag_yield_self+segment_baseline),lim)
  }))
})) %>% mutate(covered=observed>=lower & observed<=upper,
               below=observed<lower,above=observed>upper,width=upper-lower,error=predicted-observed)
stopifnot(nrow(interim_pi_new)==2*nrow(interim_cv),
          all(is.finite(interim_pi_new$width)), all(interim_pi_new$width>=0))

interim_pi_all <- bind_rows(interim_pi, interim_pi_new) %>%
  mutate(interval_score=width + 40*pmax(0,lower-observed) + 40*pmax(0,observed-upper))

summarise_pi_extended <- function(z) z %>% summarise(
  Procedures=n(), Individuals=n_distinct(registry_id), Covered=sum(covered),
  Coverage_pct=100*mean(covered), Below_pct=100*mean(below), Above_pct=100*mean(above),
  Median_width=median(width), Mean_width=mean(width), Mean_interval_score=mean(interval_score),
  MAE=mean(abs(error)), RMSE=sqrt(mean(error^2)), Bias=mean(error), .groups='drop')
report(interim_pi_all %>% group_by(method) %>% summarise_pi_extended(), 'Interim_PI_extended_overall')

# Compare widths procedure by procedure with original pre-apheresis intervals.
pre_width <- interim_pi_all %>% filter(method=='A. Pre-apheresis') %>% select(row_id,pre_width=width)
report(interim_pi_all %>% filter(method!='A. Pre-apheresis') %>%
         left_join(pre_width,by='row_id') %>% filter(pre_width>0) %>% group_by(method) %>% summarise(
           Median_paired_reduction_pct=median(100*(1-width/pre_width)),
           Narrower_pct=100*mean(width<pre_width), .groups='drop'), 'Interim_PI_extended_width')

strata <- interim_cv %>% transmute(row_id, timing=ntile(fraction,3), remaining=ntile(segment_baseline,3))
for(v in c('timing','remaining')) {
  report(interim_pi_all %>% left_join(strata,by='row_id') %>%
           group_by(method,.data[[v]]) %>% summarise_pi_extended(), paste0('Interim_PI_extended_',v))
}
report(interim_pi_all %>% group_by(method) %>% summarise(
  Final_below_interim=sum(observed<interim_yield),
  Covered_negative_remaining=sum(observed<interim_yield & covered),
  Lower_below_interim=sum(lower<interim_yield),.groups='drop'), 'Interim_PI_extended_negative')

# Candidate deployment parameters: based on existing full-cohort cross-fitted
# two-stage point predictions. Do NOT report coverage using these same residuals.
interim_interval_candidates <- fit_interim_limits(interim_cv %>% transmute(
  remaining=segment_baseline,residual=yield_self-bag_yield_self-segment_baseline))
print(interim_interval_candidates)
# The scaled interval was selected for the published calculator; the constant interval remains a comparator.


# Final deployment specification. The version 1.0 application uses this v2 model specification.
model_spec_v2 <- model_spec

model_spec_v2$interim_intervals <-
  interim_interval_candidates

model_spec_v2$interim_sampling_fraction_range <-
  range(interim_cv$fraction)

saveRDS(
  model_spec_v2,
  file.path(output_dir, "model_spec_v2.rds")
)

dput(
  model_spec_v2,
  file = file.path(output_dir, "model_spec_v2.txt")
)

############################################################
# Final checks and comparison with published model specification
############################################################
# These checks document the expected study population; not eligibility criteria.
stopifnot(nrow(raw_original)==2025L, nrow(raw)==2022L,
          nrow(ce_data)==1636L, nrow(a)==1629L, ids_n(a)==924L,
          nrow(b)==319L, ids_n(b)==306L, nrow(restricted)==1623L)
# Compare only aggregate model parameters, never patient-level predictions.
# The repository's model/model_spec.rds is the final v2 numerical specification
# used by the Version 1.0 calculator. Do not overwrite it with an earlier export.
published_path <- 'model/model_spec.rds'
if (file.exists(published_path)) {
  comparison <- all.equal(readRDS(published_path), model_spec_v2, tolerance=1e-8)
  print(comparison)
  if (!isTRUE(comparison)) warning('Re-estimated specification differs from published model; review input data, R environment and numerical differences before release.')
}
writeLines(capture.output(sessionInfo()),file.path(output_dir,'session_info.txt'))
cat('\nCompleted revised analyses. Local outputs: ',normalizePath(output_dir),'\n',sep='')
cat('Exploratory choices were informed by revision-stage analyses; internal validation is not external validation.\n')
