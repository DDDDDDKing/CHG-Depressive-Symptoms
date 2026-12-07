# Run from the repository root: Rscript R/run_analysis.R
root <- normalizePath(".")
code <- file.path(root,"R")
dat <- normalizePath(Sys.getenv("CHG_DATA_DIR",file.path(root,"data")),mustWork=FALSE)
aux <- normalizePath(Sys.getenv("CHG_AUX_DIR",file.path(dat,"design_and_masks")),mustWork=FALSE)
out <- normalizePath(Sys.getenv("CHG_OUTPUT_DIR",file.path(root,"results")),mustWork=FALSE)
input <- function(key,folder,filename) Sys.getenv(key,file.path(folder,filename))
inputs <- c(
  us=input("CHG_NHANES_FILE",dat,"nhanes.csv"),
  kr=input("CHG_KNHANES_FILE",dat,"knhanes.csv"),
  el=input("CHG_ELSA_FILE",dat,"elsa.csv"),
  us_design=input("CHG_NHANES_DESIGN",aux,"nhanes_design.csv"),
  us_mask=input("CHG_NHANES_MI_MASK",aux,"nhanes_covariate_mask.csv"),
  kr_mask=input("CHG_KNHANES_MI_MASK",aux,"knhanes_covariate_mask.csv"),
  us_med=input("CHG_NHANES_MEDICATION",aux,"nhanes_antidepressants.csv")
)
required <- setdiff(names(inputs),"us_med")
missing <- !file.exists(inputs[required])
if(any(missing)) stop("Provide the required prepared inputs: ",paste(required[missing],collapse=", "))
packages <- c("survey","survival","rpart")
missing <- !vapply(packages,requireNamespace,logical(1),quietly=TRUE)
if(any(missing)) stop("Install the required R packages: ",paste(packages[missing],collapse=", "))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
run=function(name)source(file.path(code,name),local=.GlobalEnv,encoding="UTF-8")
run("initialize.R")
run("models_and_splines.R")
run("fixed_effect_meta.R")
run("additional_sensitivity_checks.R")
for(cohort in c("US","KR","EL")){
  mi_env <- new.env(parent = .GlobalEnv)
  mi_env$cc <- cohort
  source(file.path(code,"multiple_imputation.R"),local=mi_env,encoding="UTF-8")
}
