# Pool only Model 3 Q4 versus Q1 log-odds ratios from the two surveys.
p <- subset(read.csv(file.path(out,"primary.csv")),m==3 & t=="qQ4" & cc %in% c("US","KR"))
m <- do.call(rbind,lapply(1:3,function(j){
  z <- p[p$j==j,]
  stopifnot(nrow(z)==2L,setequal(z$cc,c("US","KR")),all(is.finite(z$b)),all(is.finite(z$se)&z$se>0))
  w <- 1/z$se^2
  b <- weighted.mean(z$b,w)
  se <- 1/sqrt(sum(w))
  Q <- sum(w*(z$b-b)^2)
  data.frame(j,est=exp(b),lo=exp(b-1.96*se),hi=exp(b+1.96*se),
             I2=if(Q>0) max(0,(Q-1)/Q)*100 else 0)
}))
write_csv(m,"meta.csv")
