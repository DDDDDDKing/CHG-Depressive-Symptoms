library(rpart);set.seed(2114+match(cc,c("US","KR","EL")))
d=switch(cc,US=n,KR=k,EL=e);vv=switch(cc,US=NHANES_MODELS,KR=KNHANES_MODELS,EL=ELSA_MODELS)[[3]]
all_d=d
# Restrict the NHANES imputation sensitivity analysis to the CVD item domain.
# This restriction is not used for the primary analysis or for PHQ-9 validity.
if(cc=="US")d=d[d$age>=20,]
if(cc=="KR")d=d[d$age>=19,]
dat=d[vv]; names0=names(dat)
if(cc=="US"){
 u=read.csv(inputs[["us_mask"]]);stopifnot(!anyNA(u$SEQN),!anyDuplicated(u$SEQN))
 u=u[match(d$SEQN,u$SEQN),];stopifnot(!anyNA(u$SEQN))
 for(v in c("avg_systolic","avg_diastolic","PIR","smoke","CVD")) dat[[v]][is.na(u[[v]])]=NA
 dat$edu_group[as.logical(u$edu_missing)]=NA
 dat$energy[is.na(u$energy1)]=NA;dat$alcohol_g[is.na(u$alcohol1)]=NA
 aux=data.frame(y=d$depression,score=d$PHQ9_TOTAL,cycle=u$year,str=d$sdmvstra,psu=d$sdmvpsu,logweight=log(d$WTSAF_7cycle))
}
if(cc=="KR"){
 u=read.csv(inputs[["kr_mask"]]);stopifnot(!anyNA(u$id),!anyDuplicated(u$id))
 u=u[match(d$id,u$id),];stopifnot(!anyNA(u$id))
 ok=list(income_f=u$ho_incm %in% 1:4,education_f=u$edu %in% 1:4,smoking_f=u$bs3_1 %in% c(1,2,3,8),alcohol_f=u$dr_month %in% 0:1,activity_f=u$pa_aerobic %in% 0:1,log_energy=is.finite(u$n_en)&u$n_en>0&u$n_en<10000,sbp=is.finite(u$he_sbp)&u$he_sbp>=70&u$he_sbp<=250,dbp=is.finite(u$he_dbp)&u$he_dbp>=30&u$he_dbp<=150)
 for(v in names(ok))dat[[v]][!ok[[v]]]=NA
 aux=data.frame(y=d$depression,score=d$mh_PHQ_S,cycle=d$year,str=as.integer(factor(d$strata_unique)),psu=as.integer(factor(d$psu_unique)),logweight=log(d$weight6))
}
if(cc=="EL"){
 for(v in setdiff(vv,"wealth_q")){flag=paste0(v,"_rf_imputed");stopifnot(flag %in% names(d));dat[[v]][d[[flag]]==1]=NA}
 dat$wealth_q=NULL;dat$wealth=d$household_wealth_gbp;dat$wealth[d$household_wealth_gbp_rf_imputed==1]=NA
 h=basehaz(coxph(Surv(followup_time_years,incident_depression)~1,data=d),centered=FALSE)
 aux=data.frame(y=d$incident_depression,hazard=h$hazard[match(d$followup_time_years,h$time)],time=d$followup_time_years)
}
expo=if(cc=="US")c("CHG","CHG_BMI","CHG_WC") else c("chg","chg_bmi","chg_wc")
for(j in 1:3){aux[[paste0("x",j)]]=d[[expo[j]]];d[[paste0("q",j)]]=if(cc=="EL") d[[paste0(expo[j],"_q")]] else if(cc=="KR")d[[paste0(expo[j],"_q6")]] else make_quartile(all_d[[expo[j]]])[match(d$SEQN,all_d$SEQN)]}
stopifnot(all(complete.cases(aux)))
jj=names(dat)[colSums(is.na(dat))>0]
rows=list()
for(rep in 1:20){
 z=cbind(dat,aux)
 for(v in jj){ix=is.na(dat[[v]]);z[[v]][ix]=sample(dat[[v]][!ix],sum(ix),replace=TRUE)}
 for(iter in 1:4)for(v in jj){
 ix=is.na(dat[[v]]);known=which(!ix);boot=sample(known,length(known),replace=TRUE)
 ff=reformulate(setdiff(names(z),v),v)
 tree=rpart(ff,data=z[boot,],method=if(is.factor(z[[v]]))"class" else "anova",
 control=rpart.control(xval=0,cp=.001,minbucket=12,maxdepth=8))
 frame=model.frame(delete.response(terms(tree)),z,na.action=na.pass,xlev=attr(tree,"xlevels"))
 leaf=rpart:::pred.rpart(tree,rpart:::rpart.matrix(frame))
 for(l in unique(leaf[ix])){id=which(ix&leaf==l);pool=boot[leaf[boot]==l];z[[v]][id]=z[[v]][pool[sample.int(length(pool),length(id),replace=TRUE)]]}
 }
 z0=d
 for(v in intersect(names(dat),vv))z0[[v]]=z[[v]]
 if(cc=="EL")z0$wealth_q=make_rank_quartile(z$wealth)
 for(j in 1:3){
 qn=paste0("q",j);response=if(cc=="EL")"Surv(followup_time_years,incident_depression)" else "depression"
 form=reformulate(c(qn,vv),response)
 fit=if(cc=="EL")coxph(form,data=z0,ties="efron") else svyglm(form,design=if(cc=="US")usdes(z0) else krdes(z0),family=quasibinomial())
 term=paste0(qn,"Q4");rows[[length(rows)+1]]=data.frame(rep,j,b=coef(fit)[term],u=vcov(fit)[term,term],df=if(cc=="EL")sum(d$incident_depression)-length(coef(fit)) else df.residual(fit))
 }
}
rr=do.call(rbind,rows);pp=lapply(split(rr,rr$j),function(t){b=mean(t$b);U=mean(t$u);B=var(t$b);T=U+1.05*B;lambda=1.05*B/T;vold=19/pmax(lambda,1e-10)^2;vcom=min(t$df);vobs=(vcom+1)/(vcom+3)*vcom*(1-lambda);crit=qt(.975,1/(1/vold+1/vobs));data.frame(cc,j=t$j[1],n=nrow(d),m=20,est=exp(b),lo=exp(b-crit*sqrt(T)),hi=exp(b+crit*sqrt(T)),between=B,within=U)})
pout=do.call(rbind,pp)
for(j in 1:3){qd=paste0("q",j);resp=if(cc=="EL")"Surv(followup_time_years,incident_depression)" else "depression";form=reformulate(c(qd,vv),resp);fit=if(cc=="EL")coxph(form,data=d,ties="efron") else svyglm(form,design=if(cc=="US")usdes(d) else krdes(d),family=quasibinomial());pout$base[j]=exp(coef(fit)[paste0(qd,"Q4")])}
write_csv(pout,paste0("MI_eligible_",cc,".csv"))
