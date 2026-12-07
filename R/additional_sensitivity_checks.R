mask <- read.csv(inputs[["us_mask"]])
iy <- n$age < 20
z <- match(n$SEQN,mask$SEQN)
stopifnot(!anyNA(z[!iy]))
if (any(iy)) stopifnot(all(is.na(mask$CVD[z[iy]])),all(n$CVD[iy]==0))
f <- list()
for (j in 1:3) {
  n$q <- make_quartile(n[[c("CHG","CHG_BMI","CHG_WC")[j]]])
  full <- NHANES_MODELS[[3]]
  for(label in c("All adults, current model","All adults, excluding CVD","Age 20+, current model")){
    d <- if(label=="Age 20+, current model") n[!iy,] else n
    vars <- if(label=="All adults, excluding CVD") setdiff(full,"CVD") else full
    fit <- svyglm(reformulate(c("q",vars),"depression"),design=usdes(d), family=quasibinomial())
    b <- coef(fit)["qQ4"]; u <- sqrt(vcov(fit)["qQ4","qQ4"]); delta <- qt(.975,df.residual(fit))*u
    f[[length(f)+1]] <- data.frame(index=j,analysis=label,n=nrow(d),events=sum(d$depression==1),
                                  estimate=exp(b),lower=exp(b-delta),upper=exp(b+delta))
  }
}
write.csv(do.call(rbind,f),file.path(out,"NHANES_CVD_age_audit.csv"),row.names=FALSE)

a <- list()
b <- list()
e$age_band <- cut(e$age_years,c(-Inf,60,65,70,Inf),right=FALSE)
e$sbp_band <- cut(e$systolic_bp_mmhg,c(-Inf,120,140,Inf),right=FALSE)
for (x in c("chg_q","chg_bmi_q","chg_wc_q")) {
  fit <- coxph(reformulate(c(x,ELSA_MODELS[[3]]),"Surv(followup_time_years,incident_depression)"),data=e,ties="efron")
  ph <- cox.zph(fit)$table
  a[[length(a)+1]] <- data.frame(index=x,term=rownames(ph),ph)
  alt <- coxph(reformulate(c(x,ELSA_MODELS[[3]],"strata(age_band,sbp_band)"),"Surv(followup_time_years,incident_depression)"),data=e,ties="efron")
  tt <- function(v,t,...) (v-mean(v))*log1p(t)
  td <- coxph(reformulate(c(x,ELSA_MODELS[[3]],"tt(age_years)","tt(systolic_bp_mmhg)"),"Surv(followup_time_years,incident_depression)"),data=e,ties="efron",tt=tt)
  for (m in list(fit,alt,td)){
    cf <- coef(m)[paste0(x,"Q4")]
    se <- sqrt(vcov(m)[paste0(x,"Q4"),paste0(x,"Q4")])
    b[[length(b)+1]] <- data.frame(index=x,analysis=if(identical(m,fit)) "original" else if(identical(m,alt)) "age and SBP strata" else "time-varying age and SBP coefficients",
                                   n=m$n,events=m$nevent,estimate=exp(cf),lower=exp(cf-1.96*se),upper=exp(cf+1.96*se))
  }
}
write.csv(do.call(rbind,a),file.path(out,"ELSA_PH_audit.csv"),row.names=FALSE)
write.csv(do.call(rbind,b),file.path(out,"ELSA_PH_robustness.csv"),row.names=FALSE)
