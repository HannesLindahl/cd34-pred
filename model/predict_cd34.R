# Portable version 2.0 numerical reference. UI range suppression is separate.
predict_cd34 <- function(cd34,volume,weight=NA_real_,group,hb,wbc,recipient_weight=weight,interim_dose=NULL,interim_volume=NULL,spec) {
  stopifnot(group %in% spec$groups, all(is.finite(c(cd34,volume,hb,wbc,recipient_weight))),cd34>=2,cd34<=200,volume>0,recipient_weight>0)
  has <- is.finite(weight) && weight>0
  g <- if(group==spec$groups[1]) 0 else unname(spec$ce[paste0('group',group)])
  ce <- max(0,unname(spec$ce['(Intercept)']+g+spec$ce['mon_hb']*hb+spec$ce['LPK_new']*wbc))
  absolute <- cd34*volume*ce
  out <- list(predicted_CE2=ce,absolute_yield_million=absolute,dose_million_per_kg=absolute/recipient_weight,lower95=NA_real_,upper95=NA_real_)
  if(has) { y <- absolute/weight; grid <- spec$interval_grid
    out$lower95 <- max(0,y+approx(grid$p,grid$lo,xout=y,rule=2)$y)*weight/recipient_weight
    out$upper95 <- max(0,y+approx(grid$p,grid$hi,xout=y,rule=2)$y)*weight/recipient_weight }
  if(!is.null(interim_dose)) {stopifnot(is.finite(interim_dose),interim_dose>=0,is.finite(interim_volume),interim_volume>0,interim_volume<volume)
    r <- max(0,unname(spec$segment['(Intercept)']+spec$segment['baseline_CE2']*ce)); add <- r*cd34*(volume-interim_volume); total <- interim_dose*recipient_weight+add
    out$interim <- list(additional_million=add,final_dose_million_per_kg=total/recipient_weight,lower95=NA_real_,upper95=NA_real_)
    if(has) {m <- spec$interim_intervals; sc <- m$intercept+m$slope*add/weight; lim <- pmax(0,total/weight+sc*m$standardized)*weight/recipient_weight; out$interim$lower95 <- lim[1]; out$interim$upper95 <- lim[2]}
  };out
}
