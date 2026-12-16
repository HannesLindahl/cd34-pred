# CD34+ manuscript revision: historical exploratory model comparisons
# Public transparency appendix; NOT the definitive analysis or final validation.
# Uses the original pre-manual-curation registry snapshot, as in the actual
# exploratory stage. Original stored-CE restrictions and provisional cohort
# definitions below are historical, not the final eligibility rules.
# The provisional interim models and row-level diagnostic printouts are omitted;
# the definitive interim analysis is in CD34_pred_full.R.
# Run with source('cd34_revision_exploration.R') in R / RStudio.
# Only dplyr and base R (including splines) are required.
# No patient-level data are written. Original RDS is never modified.
library(dplyr)
library(splines)

rds_path <- Sys.getenv('CD34_PRIVATE_DATA', unset='data/data_clean_final.rds')
if (!file.exists(rds_path)) stop('Private pre-curation registry snapshot required; not distributed.')
output_dir <- Sys.getenv('CD34_EXPLORATION_OUTPUT', unset='revision_exploration')
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
raw <- readRDS(rds_path)
required <- c('registry_id','ce','yield_self','weight_kg','mon_cd34',
              'processed_liters','group','mon_hb','LPK_new',
              'first_harvest_day','mon_mnc','plerixafor_used')
stopifnot(all(required %in% names(raw)))
report <- function(x, name) {
  cat('\n--- ', name, ' ---\n', sep=''); print(as.data.frame(x), row.names=FALSE)
  write.csv(x, file.path(output_dir, paste0(name,'.csv')), row.names=FALSE)
  invisible(x)
}
valid <- function(x) is.finite(x)
# Add independently verified erroneous row indices here, NOT merely extreme CE2.
verified_error_rows <- integer(0)
d <- raw %>% mutate(row_id = row_number(),
  yield_total = yield_self * weight_kg,
  exposure = mon_cd34 * processed_liters,
  ce_calc = yield_total / exposure,
  core_valid = !is.na(registry_id) & valid(yield_self) & yield_self >= 0 &
    valid(weight_kg) & weight_kg > 0 & valid(mon_cd34) & mon_cd34 > 0 &
    valid(processed_liters) & processed_liters > 0 & valid(yield_total) &
    valid(exposure) & valid(ce_calc) & !row_id %in% verified_error_rows,
  original_ce = valid(ce) & ce >= 0.1 & ce <= 1.1,
  original_cd = valid(mon_cd34) & mon_cd34 >= 2 & mon_cd34 <= 200,
  original_range = original_ce & original_cd,
  extra_valid = !is.na(group) & valid(mon_hb) & valid(LPK_new))
report(tibble(item=c('Registry procedures','Stored CE missing','Core valid','Core valid with stored CE missing',
  'Core valid zero yield','Core valid CE2 below 0.1','Core valid CE2 above 1.1',
  'Core valid CD34 below 2','Core valid CD34 above 200','Unrestricted common model cohort','Restricted common model cohort'),
  n=c(nrow(d),sum(is.na(d$ce)),sum(d$core_valid),sum(d$core_valid & is.na(d$ce)),
  sum(d$core_valid & d$yield_self==0),sum(d$core_valid & d$ce_calc<.1,na.rm=TRUE),
  sum(d$core_valid & d$ce_calc>1.1,na.rm=TRUE),sum(d$core_valid & d$mon_cd34<2,na.rm=TRUE),
  sum(d$core_valid & d$mon_cd34>200,na.rm=TRUE),sum(d$core_valid & d$extra_valid),
  sum(d$core_valid & d$extra_valid & d$original_range))), '01_cohort_audit')
# Confirm units / normalization against the stored CE2 before interpreting models.
check <- d %>% filter(core_valid, valid(ce)) %>% mutate(delta=ce_calc-ce)
report(tibble(n=nrow(check), median_stored=median(check$ce), median_recalculated=median(check$ce_calc),
  median_abs_difference=median(abs(check$delta)), max_abs_difference=max(abs(check$delta)),
  n_difference_gt_0.01=sum(abs(check$delta)>.01)), '02_ce_definition_check')
if(any(abs(check$delta)>.01)) warning('Stored CE and reconstructed CE differ: investigate units / rounding before using results.')
# Descriptive distributions, overlapping extremes allowed.
q <- function(x,p) if(any(is.finite(x))) unname(quantile(x[is.finite(x)],p)) else NA_real_
describe <- function(x) tibble(n=nrow(x), individuals=n_distinct(x$registry_id,na.rm=TRUE),
  cd34_median=q(x$mon_cd34,.5), cd34_min=q(x$mon_cd34,0), cd34_max=q(x$mon_cd34,1),
  ce_median=q(x$ce_calc,.5), ce_min=q(x$ce_calc,0), ce_max=q(x$ce_calc,1),
  yield_median=q(x$yield_self,.5), volume_median=q(x$processed_liters,.5),
  hb_median=q(x$mon_hb,.5), wbc_median=q(x$LPK_new,.5))
report(bind_rows(lapply(list(all_valid=filter(d,core_valid), original_range=filter(d,core_valid,original_range),
  outside_range=filter(d,core_valid,!original_range),missing_stored_ce=filter(d,is.na(ce))),describe),.id='population'), '03_cohort_description')
report(d %>% mutate(missing_stored_ce=is.na(ce)) %>% group_by(missing_stored_ce,group) %>% summarise(n=n(),.groups='drop'), '04_missing_ce_by_group')

# One master fold assignment, reused for all model/eligibility comparisons.
set.seed(123)
ids <- unique(d$registry_id[d$core_valid]); K <- min(10L,length(ids)); stopifnot(K>=2)
folds <- tibble(registry_id=ids, fold=sample(rep(seq_len(K),length.out=length(ids))))
a <- d %>% filter(core_valid,extra_valid) %>% left_join(folds,by='registry_id') %>%
  mutate(group=factor(group), first_harvest_day=factor(first_harvest_day), plerixafor_used=factor(plerixafor_used))
restricted <- filter(a,original_range)
metrics <- function(y,p) {
  if(length(y)==0 || any(!is.finite(p))) return(tibble(R2=NA_real_,MAE=NA_real_,RMSE=NA_real_,bias=NA_real_))
  sst <- sum((y-mean(y))^2)
  tibble(R2=if(sst>0) 1-sum((y-p)^2)/sst else NA_real_, MAE=mean(abs(y-p)),
    RMSE=sqrt(mean((y-p)^2)),bias=mean(p-y))
}
base_terms <- c('group','mon_hb','LPK_new')
form <- function(response,terms) reformulate(if(length(terms)) terms else '1',response=response)
# All predictions returned in millions of cells/kg. CE2 models use a fraction.
# Log models are deliberately not silently fitted after excluding zero outcomes.
fit_predict <- function(train,test,kind,extra=character()) {
  if(kind=='constant_CE') return(mean(train$ce_calc)*test$exposure/test$weight_kg)
  if(kind=='linear_CE') {
    fit <- lm(form('ce_calc',extra),data=train)
    return(as.numeric(predict(fit,newdata=test))*test$exposure/test$weight_kg)
  }
  if(any(train$yield_total<=0)) stop('Zero yield in training: log model not evaluated; consider a zero-compatible model.')
  terms <- switch(kind, log_CE=c('offset(log(exposure))'),
    log_log=c('log(mon_cd34)','log(processed_liters)'),
    spline=c('ns(mon_cd34, df=4)','processed_liters'),stop('Unknown model'))
  fit <- lm(form('log(yield_total)',c(terms,extra)),data=train)
  smear <- mean(exp(residuals(fit)))
  exp(as.numeric(predict(fit,newdata=test)))*smear/test$weight_kg
}
cv_predict <- function(dat,kind,extra=character(), training=dat) {
  p <- rep(NA_real_,nrow(dat))
  for(k in sort(unique(dat$fold))) {
    tr <- filter(training,fold!=k); te <- filter(dat,fold==k)
    p[dat$fold==k] <- fit_predict(tr,te,kind,extra)
  }
  p
}
safe_cv <- function(dat,kind,extra=character(),training=dat) {
  tryCatch(cv_predict(dat,kind,extra,training),error=function(e) {
    message(kind,': ',conditionMessage(e)); rep(NA_real_,nrow(dat))
  })
}
# Raw negative predictions are counted, then constrained to zero for clinical scoring.
score <- function(dat,p) bind_cols(tibble(n=nrow(dat), individuals=n_distinct(dat$registry_id),
  negative_predictions=sum(p<0,na.rm=TRUE), failed_predictions=sum(!is.finite(p))),metrics(dat$yield_self,pmax(0,p)))
compare <- function(dat) {
  specs <- expand.grid(kind=c('constant_CE','linear_CE','log_CE','log_log','spline'),
                       extended=c(FALSE,TRUE),stringsAsFactors=FALSE) %>%
    filter(!(kind=='constant_CE' & extended),!(kind=='linear_CE' & !extended))
  bind_rows(lapply(seq_len(nrow(specs)),function(i) {
    s <- specs[i,]; p <- safe_cv(dat,s$kind,if(s$extended) base_terms else character())
    bind_cols(as_tibble(s),score(dat,p))
  }))
}
report(bind_rows(unrestricted=compare(a),restricted=compare(restricted),.id='cohort'), '05_model_comparison')
# Same evaluation patients, but different training eligibility: does restriction matter?
report(bind_rows(lapply(c('constant_CE','linear_CE','log_CE','log_log','spline'),function(kind) {
  ext <- if(kind=='constant_CE') character() else base_terms
  bind_rows(lapply(list(unrestricted=a,restricted=restricted),function(tr) {
    score(a,safe_cv(a,kind,ext,tr))
  }),.id='training_cohort') %>% mutate(model=kind,.before=1)
})), '06_same_test_population')

# Candidate selection: compare on one common complete-case population.
candidates <- c('first_harvest_day','mon_mnc','plerixafor_used')
cand <- a %>% filter(!is.na(first_harvest_day),valid(mon_mnc),!is.na(plerixafor_used))
report(bind_rows(lapply(c('none',candidates),function(v) {
  ext <- c(base_terms,if(v!='none') v)
  fit <- lm(form('ce_calc',ext),data=cand)
  bind_rows(lapply(c('linear_CE','log_CE','log_log','spline'),function(kind) {
    bind_cols(tibble(candidate=v,model=kind,CE_adjusted_R2=summary(fit)$adj.r.squared),score(cand,safe_cv(cand,kind,ext)))
  }))
})), '07_candidate_predictors')
# Associations including CD34 and volume, with weight deliberately omitted.
# Volume is exploratory: actual volume is potentially influenced by decisions during collection.
report(bind_rows(lapply(list(baseline=base_terms,plus_CD34=c(base_terms,'log(mon_cd34)'),
  plus_CD34_volume=c(base_terms,'log(mon_cd34)','log(processed_liters)')),function(ext) {
  f <- lm(form('ce_calc',ext),data=a)
  tibble(n=nobs(f),adjusted_R2=summary(f)$adj.r.squared)
}),.id='CE_model'), '08_ce_association')


############################################################
# Follow-up exploration:
# Isolate the effect of the CE2 exclusion criterion
############################################################

# Retain the clinically intended PB CD34+ range,
# but do not restrict CE2.

clinical_cohort <- a %>%
  filter(original_cd)

original_cohort <- a %>%
  filter(original_range)

# Cohort sizes and CE2 distributions

bind_rows(
  original = describe(original_cohort),
  clinical = describe(clinical_cohort),
  .id = "cohort"
)

# Performance of the conventional and individualized
# CE2-based prediction models

compare_ce_models <- function(dat) {
  
  bind_rows(
    
    constant_CE = score(
      dat,
      safe_cv(dat, "constant_CE")
    ),
    
    individualized_CE = score(
      dat,
      safe_cv(dat, "linear_CE", base_terms)
    ),
    
    .id = "model"
  )
}

cohort_comparison <- bind_rows(
  
  original = compare_ce_models(original_cohort),
  
  clinical = compare_ce_models(clinical_cohort),
  
  .id = "cohort"
)

print(as.data.frame(cohort_comparison))


same_population_comparison <- bind_rows(
  
  trained_without_CE_restriction = score(
    clinical_cohort,
    safe_cv(
      clinical_cohort,
      "linear_CE",
      base_terms,
      training = clinical_cohort
    )
  ),
  
  trained_with_CE_restriction = score(
    clinical_cohort,
    safe_cv(
      clinical_cohort,
      "linear_CE",
      base_terms,
      training = original_cohort
    )
  ),
  
  .id = "training_cohort"
)

print(as.data.frame(same_population_comparison))

bind_rows(
  
  lapply(
    
    list(
      baseline = base_terms,
      
      plus_CD34 = c(
        base_terms,
        "log(mon_cd34)"
      ),
      
      plus_CD34_volume = c(
        base_terms,
        "log(mon_cd34)",
        "log(processed_liters)"
      )
    ),
    
    function(ext) {
      
      fit <- lm(
        reformulate(ext, response = "ce_calc"),
        data = clinical_cohort
      )
      
      tibble(
        n = nobs(fit),
        adjusted_R2 = summary(fit)$adj.r.squared
      )
    }
    
  ),
  
  .id = "model"
)

# End of retained historical model-selection comparisons.
