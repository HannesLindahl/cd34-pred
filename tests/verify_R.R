source('model/predict_cd34.R')
spec <- readRDS('model/model_spec.rds')
cases <- read.csv('tests/validation_cases.csv',stringsAsFactors=FALSE)
for(i in seq_len(nrow(cases))) {
 z <- cases[i,]; p <- predict_cd34(z$cd34,z$volume,z$weight,z$group,z$hb,z$wbc,z$doseWeight,z$interimDose,z$interimVolume,spec)
 actual <- unlist(c(p[c('predicted_CE2','dose_million_per_kg','lower95','upper95','absolute_yield_million')],p$interim[c('final_dose_million_per_kg','lower95','upper95')]),use.names=FALSE)
 expected <- as.numeric(unlist(z[c('ce','dose','lo','hi','absolute','updated','updatedLo','updatedHi')]))
 stopifnot(isTRUE(all.equal(actual,expected,tolerance=1e-10)))
}
cat('PASS:',nrow(cases),'synthetic point and interval scenarios.\n')
