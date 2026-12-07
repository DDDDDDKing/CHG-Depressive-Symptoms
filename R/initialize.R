library(survey)
library(survival)
options(survey.lonely.psu="adjust")
source(file.path(code,"inputs_and_models.R"),local=TRUE,encoding="UTF-8")
NHANES_FILE=inputs[["us"]]
KNHANES_FILE=inputs[["kr"]]
ELSA_FILE=inputs[["el"]]
n=read_nhanes(); k=read_knhanes(); e=read_elsa()
des=read.csv(inputs[["us_design"]])
des$w=des$WTSAF2YR/7
ix=match(n$SEQN,des$SEQN)
stopifnot(!anyDuplicated(n$SEQN),!anyDuplicated(na.omit(des$SEQN)),!anyNA(n$SEQN),
          !anyNA(ix),all(is.finite(des$w)&des$w>0),
          isTRUE(all.equal(n$WTSAF_7cycle,des$w[ix],tolerance=1e-10)))
parent=svydesign(id=~SDMVPSU,strata=~SDMVSTRA,weights=~w,data=des,nest=TRUE)
usdes=function(x){ j=match(parent$variables$SEQN,x$SEQN);res=parent[!is.na(j),];res$variables=x[j[!is.na(j)],,drop=FALSE];res }
krdes=function(x) svydesign(id=~psu_unique,strata=~strata_unique,weights=~weight6,data=x,nest=TRUE)
make_quartile=function(x){sz=rep(length(x)%/%4,4);i=seq_len(length(x)%%4);sz[i]=sz[i]+1; q=integer(length(x));q[order(x,seq_along(x))]=rep(1:4,sz);factor(q,1:4,paste0("Q",1:4))}
write_csv=function(x,filename) write.csv(x,file.path(out,filename),row.names=FALSE,na="")
