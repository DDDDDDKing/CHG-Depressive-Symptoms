trends=list();medication=list();primary=list(); curves=list(); tests=list(); subgroup=list(); cont=list(); bw=list()
for(cc in c("US","KR","EL")){
 d=switch(cc,US=n,KR=k,EL=e)
 vars=switch(cc,US=NHANES_MODELS,KR=KNHANES_MODELS,EL=ELSA_MODELS)
 expv=if(cc=="US")c("CHG","CHG_BMI","CHG_WC") else c("chg","chg_bmi","chg_wc")
 resp=if(cc=="EL") "Surv(followup_time_years,incident_depression)" else "depression"
 for(j in 1:3){
 x=d[[expv[j]]];d$q=if(cc=="US")make_quartile(x) else d[[paste0(expv[j],if(cc=="KR")"_q6" else "_q")]]
 d$z=as.numeric(scale(x))
 ds=if(cc=="US")usdes(d) else if(cc=="KR")krdes(d) else NULL
 fit1=function(form){if(cc=="EL") coxph(form,data=d,ties="efron") else svyglm(form,design=ds,family=quasibinomial())}
 for(m in 1:3){
 trendfit=fit1(reformulate(c("as.numeric(q)",vars[[m]]),resp))
 ct=coef(summary(trendfit));trends[[length(trends)+1]]=data.frame(cc,j,m,p=unname(ct["as.numeric(q)",ncol(ct)]))
 fit=fit1(reformulate(c("q",vars[[m]]),resp));fz=fit1(reformulate(c("z",vars[[m]]),resp))
 for(t in c("qQ2","qQ3","qQ4","z")){
  obj=if(t=="z")fz else fit;b=unname(coef(obj)[t]);se=sqrt(vcov(obj)[t,t]);crit=if(cc=="EL")qnorm(.975) else qt(.975,df.residual(obj))
  primary[[length(primary)+1]]=data.frame(cc,j,m,t,b,se,est=exp(b),lo=exp(b-crit*se),hi=exp(b+crit*se))
 }
 if(cc!="EL"){
 f0=svyglm(reformulate(c("q",vars[[m]]),if(cc=="US")"PHQ9_TOTAL" else "mh_PHQ_S"),design=ds)
 for(t in c("qQ2","qQ3","qQ4")){b=coef(f0)[t];se=sqrt(vcov(f0)[t,t]);ct=qt(.975,df.residual(f0));cont[[length(cont)+1]]=data.frame(cc,j,m,t,b,lo=b-ct*se,hi=b+ct*se)}
 }
 }
 if(cc=="US" && file.exists(inputs[["us_med"]])){
 rx=read.csv(inputs[["us_med"]])
 stopifnot(!anyNA(rx$SEQN),!anyDuplicated(rx$SEQN))
 ds$variables$ad=rx$antidep[match(ds$variables$SEQN,rx$SEQN)]
 dd=ds[!is.na(ds$variables$ad),]
 for(stage in c("base","antidep")){
 ff=svyglm(reformulate(c("q",vars[[3]],if(stage=="antidep")"ad"),resp),design=dd,family=quasibinomial())
 b=coef(ff)["qQ4"];se=sqrt(vcov(ff)["qQ4","qQ4"]);ct=qt(.975,df.residual(ff))
 medication[[length(medication)+1]]=data.frame(j,stage,n=nobs(ff),events=sum(dd$variables$depression),est=exp(b),lo=exp(b-ct*se),hi=exp(b+ct*se))
 }}
 # Four-knot restricted cubic spline. Basis two and three are nonlinear.
 knots=as.numeric(quantile(x,c(.05,.35,.65,.95)));basis=function(x){
 plus=function(a)pmax(a,0)^3
 H=function(t)(plus(x-t)-plus(x-knots[3])*(knots[4]-t)/(knots[4]-knots[3])+plus(x-knots[4])*(knots[3]-t)/(knots[4]-knots[3]))/(knots[4]-knots[1])^2
 cbind(x,H(knots[1]),H(knots[2]))}
 bs=basis(x);d$s1=bs[,1];d$s2=bs[,2];d$s3=bs[,3];ss=c("s1","s2","s3")
 ds=if(cc=="US")usdes(d) else if(cc=="KR")krdes(d) else NULL
 fi=fit1(reformulate(c(ss,vars[[3]]),resp))
 pv=function(tt){if(cc!="EL")return(unname(regTermTest(fi,reformulate(tt))$p))
 b=coef(fi)[tt];pchisq(drop(t(b)%*%solve(vcov(fi)[tt,tt],b)),length(tt),lower.tail=FALSE)}
 tests[[length(tests)+1]]=data.frame(cc,j,overall=pv(ss),nonlinear=pv(ss[-1]))
 gx=seq(quantile(x,.025),quantile(x,.975),length.out=100);B=sweep(basis(gx),2,basis(median(x))[1,]);eta=drop(B%*%coef(fi)[ss]);se=sqrt(pmax(0,rowSums((B%*%vcov(fi)[ss,ss])*B)));ct=if(cc=="EL")1.96 else qt(.975,df.residual(fi))
 curves[[length(curves)+1]]=data.frame(cc,j,x=gx,est=exp(eta),lo=exp(eta-ct*se),hi=exp(eta+ct*se))
 if(cc=="EL"){bdata=d[is.finite(d$blood_weight)&d$blood_weight>0,];ff=coxph(reformulate(c("q",vars[[3]]),resp),data=bdata,weights=blood_weight,robust=TRUE);b=coef(ff)["qQ4"];se=sqrt(vcov(ff)["qQ4","qQ4"]);bw[[j]]=data.frame(j,n=nrow(bdata),events=sum(bdata$incident_depression),est=exp(b),lo=exp(b-1.96*se),hi=exp(b+1.96*se));next}
 for(sg in c("Sex","Age","Glucose","BMI")){
  ag=if(cc=="US") d$age else d$age
  d$sg=switch(sg,Sex=if(cc=="US") factor(ifelse(d$sex=="1","Male","Female")) else d$sex_f,Age=cut(ag,c(-Inf,40,60,Inf),right=FALSE,labels=c("18-39","40-59","60+")),Glucose=factor(ifelse((if(cc=="US")d$LBXGLU_original else d$HE_glu)<100,"<100","100+")),BMI=cut(if(cc=="US")d$BMI_original else d$HE_BMI,c(-Inf,25,30,Inf),right=FALSE,labels=c("<25","25-<30","30+")))
  ds=if(cc=="US")usdes(d) else krdes(d);v=setdiff(vars[[3]],switch(sg,Sex=if(cc=="US")"sex" else "sex_f",Age="age",character()))
  f=svyglm(reformulate(c("q*sg",v),"depression"),design=ds,family=quasibinomial())
  pint=regTermTest(f,~q:sg)$p
  for(l in levels(d$sg)){dd=ds[ds$variables$sg==l,];f=svyglm(reformulate(c("q",v),"depression"),design=dd,family=quasibinomial())
  t="qQ4";b=unname(coef(f)[t]);se=if(t %in% rownames(vcov(f))) sqrt(vcov(f)[t,t]) else NA_real_;if(!("Q1" %in% as.character(dd$variables$q))) {b=NA_real_;se=NA_real_};ct=qt(.975,df.residual(f));subgroup[[length(subgroup)+1]]=data.frame(cc,j,sg,level=l,n=nrow(dd$variables),events=sum(dd$variables$depression),est=exp(b),lo=exp(b-ct*se),hi=exp(b+ct*se),interaction=as.numeric(pint))}
 }
 }
}
for(nm in c("trends","medication","primary","curves","tests","subgroup","cont","bw"))
 if(length(get(nm))) write_csv(do.call(rbind,get(nm)),paste0(nm,".csv"))
