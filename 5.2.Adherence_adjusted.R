 ##############################################################################
#     Conduct analyses for GENR3 and GENR4 separately and meta-analyse       #
##############################################################################
# Set up
#.libPaths()

# Load packages
library(mice)
library(dplyr)
library(tidyr)
library(future)
library(future.apply)
library(tibble)

# data directory
dat_dir <- normalizePath(r"(O:\medewerkers\227021 Enthoven, C.A\Postdoc\Papers\TTE_HC_mentalhealth)", winslash = "/")
out_dir <- normalizePath(r"(O:\medewerkers\227021 Enthoven, C.A\Postdoc\Papers\TTE_HC_mentalhealth\Results)", winslash = "/")

# load functions
source(file.path(dat_dir, "Scripts/functions_adj.R"))

# Set variables
id_var <- "IDC"
# outcomes
outcome <- c("int18z", "depression18z", "int18cbclz")
# exposures
treatment <- c("OC_ini")
# covariates
baseline <- c(int18z = "int14z", depression18z = "depression14z", int18cbclz = "int14cbclz")
covariates <- c("age", "adhd14cbclz", "educm", "C1" , "C2" , "C3" , "C4" , "C5" , "C6" , "C7" , "C8" , "C9" , "C10", "religion", "bmi", "sexdebut", "menarche", "acne", "age18")

##############################################################################
#                                  GENR3                                     #
##############################################################################

# load imputed datasets as list
# There are 30 imputed datasets in list 
df_imputed3 <- readRDS(file.path(dat_dir, "df_imputed3_genr3.rds"))
data_imp <- complete(df_imputed3, action = "all")
data_imp <- lapply(data_imp, function(d) d[which(d$incl == 1), ])

############################################################
#         Interaction effects - PGS MDD                    #
############################################################

# effect_modifier is optional for running the analysis
effect_modifier <- "pgs_mdd"

# build models
model_grid <- expand.grid(
  outcome   = outcome,
  treatment = treatment,
  stringsAsFactors = FALSE
)

model_grid$formula <- lapply(
  seq_len(nrow(model_grid)),
  function(i) {
    current_outcome <- model_grid$outcome[i]
    baseline_var <- baseline[current_outcome]
    reformulate(
      termlabels = c(model_grid$treatment[i],
                     baseline_var,
                     effect_modifier,
                     covariates
                     ,paste0(treatment, ":", effect_modifier)
      ),
      response   = model_grid$outcome[i]
    )
  }
)

# Check models
model_grid$formula

# Parallel bootstrap analysis --------------------------------------------

# set the number of CPU to use
n_workers <- parallel::detectCores() - 1 # check number of cores minus 1

message("Number of parallel workers: ", n_workers)

future::plan(future::multisession, workers = n_workers)

# run linear regression in imputed datasets and bootstrap samples of imputed datasets
est <- parallel_lm_boot(
  data_imp = data_imp,
  model_grid = model_grid,
  exposure = treatment,
  modifier = effect_modifier, # optional. default is NULL
  id = id_var,
  weight_var = "weights", # optional. default is NULL
  B = 1000, # by default, it is set to 1000
  seed = 2026
)

# Save results --------------------------------------------
saveRDS(est, file = file.path(out_dir, "AA_pgs_mdd_genr3.rds"))

############################################################
#         Interaction effects - PGS ANX                    #
############################################################

# effect_modifier is optional for running the analysis
effect_modifier <- "pgs_anx"

# build models
model_grid <- expand.grid(
  outcome   = outcome,
  treatment = treatment,
  stringsAsFactors = FALSE
)

model_grid$formula <- lapply(
  seq_len(nrow(model_grid)),
  function(i) {
    current_outcome <- model_grid$outcome[i]
    baseline_var <- baseline[current_outcome]
    reformulate(
      termlabels = c(model_grid$treatment[i],
                     baseline_var,
                     effect_modifier,
                     covariates
                     ,paste0(treatment, ":", effect_modifier)
      ),
      response   = model_grid$outcome[i]
    )
  }
)

# Check models
model_grid$formula

# Parallel bootstrap analysis --------------------------------------------

# set the number of CPU to use
n_workers <- parallel::detectCores() - 1 # check number of cores minus 1

message("Number of parallel workers: ", n_workers)

future::plan(future::multisession, workers = n_workers)

# run linear regression in imputed datasets and bootstrap samples of imputed datasets
est <- parallel_lm_boot(
  data_imp = data_imp,
  model_grid = model_grid,
  exposure = treatment,
  modifier = effect_modifier, # optional. default is NULL
  id = id_var,
  weight_var = "weights", # optional. default is NULL
  B = 1000, # by default, it is set to 1000
  seed = 2026
)

# Save results --------------------------------------------
saveRDS(est, file = file.path(out_dir, "AA_pgs_anx_genr3.rds"))

############################################################
#         Interaction effects - PGS BD                     #
############################################################

# effect_modifier is optional for running the analysis
effect_modifier <- "pgs_bd"

# build models
model_grid <- expand.grid(
  outcome   = outcome,
  treatment = treatment,
  stringsAsFactors = FALSE
)

model_grid$formula <- lapply(
  seq_len(nrow(model_grid)),
  function(i) {
    current_outcome <- model_grid$outcome[i]
    baseline_var <- baseline[current_outcome]
    reformulate(
      termlabels = c(model_grid$treatment[i],
                     baseline_var,
                     effect_modifier,
                     covariates
                     ,paste0(treatment, ":", effect_modifier)
      ),
      response   = model_grid$outcome[i]
    )
  }
)

# Check models
model_grid$formula

# Parallel bootstrap analysis --------------------------------------------

# set the number of CPU to use
n_workers <- parallel::detectCores() - 1 # check number of cores minus 1

message("Number of parallel workers: ", n_workers)

future::plan(future::multisession, workers = n_workers)

# run linear regression in imputed datasets and bootstrap samples of imputed datasets
est <- parallel_lm_boot(
  data_imp = data_imp,
  model_grid = model_grid,
  exposure = treatment,
  modifier = effect_modifier, # optional. default is NULL
  id = id_var,
  weight_var = "weights", # optional. default is NULL
  B = 1000, # by default, it is set to 1000
  seed = 2026
)

# Save results --------------------------------------------
saveRDS(est, file = file.path(out_dir, "AA_pgs_bd_genr3.rds"))

##############################################################################
#                                  GENR4                                     #
##############################################################################

# load imputed datasets as list
# There are 30 imputed datasets in list 
df_imputed3 <- readRDS(file.path(dat_dir, "df_imputed3_genr4.rds"))
data_imp <- complete(df_imputed3, action = "all")
data_imp <- lapply(data_imp, function(d) d[which(d$incl == 1), ])

############################################################
#         Interaction effects - PGS MDD                    #
############################################################

# effect_modifier is optional for running the analysis
effect_modifier <- "pgs_mdd"

# build models
model_grid <- expand.grid(
  outcome   = outcome,
  treatment = treatment,
  stringsAsFactors = FALSE
)

model_grid$formula <- lapply(
  seq_len(nrow(model_grid)),
  function(i) {
    current_outcome <- model_grid$outcome[i]
    baseline_var <- baseline[current_outcome]
    reformulate(
      termlabels = c(model_grid$treatment[i],
                     baseline_var,
                     effect_modifier,
                     covariates
                     ,paste0(treatment, ":", effect_modifier)
      ),
      response   = model_grid$outcome[i]
    )
  }
)

# Check models
model_grid$formula

# Parallel bootstrap analysis --------------------------------------------

# set the number of CPU to use
n_workers <- parallel::detectCores() - 1 # check number of cores minus 1

message("Number of parallel workers: ", n_workers)

future::plan(future::multisession, workers = n_workers)

# run linear regression in imputed datasets and bootstrap samples of imputed datasets
est <- parallel_lm_boot(
  data_imp = data_imp,
  model_grid = model_grid,
  exposure = treatment,
  modifier = effect_modifier, # optional. default is NULL
  id = id_var,
  weight_var = "weights", # optional. default is NULL
  B = 1000, # by default, it is set to 1000
  seed = 2026
)

# Save results --------------------------------------------
saveRDS(est, file = file.path(out_dir, "AA_pgs_mdd_genr4.rds"))

############################################################
#         Interaction effects - PGS ANX                    #
############################################################

# effect_modifier is optional for running the analysis
effect_modifier <- "pgs_anx"

# build models
model_grid <- expand.grid(
  outcome   = outcome,
  treatment = treatment,
  stringsAsFactors = FALSE
)

model_grid$formula <- lapply(
  seq_len(nrow(model_grid)),
  function(i) {
    current_outcome <- model_grid$outcome[i]
    baseline_var <- baseline[current_outcome]
    reformulate(
      termlabels = c(model_grid$treatment[i],
                     baseline_var,
                     effect_modifier,
                     covariates
                     ,paste0(treatment, ":", effect_modifier)
      ),
      response   = model_grid$outcome[i]
    )
  }
)

# Check models
model_grid$formula

# Parallel bootstrap analysis --------------------------------------------

# set the number of CPU to use
n_workers <- parallel::detectCores() - 1 # check number of cores minus 1

message("Number of parallel workers: ", n_workers)

future::plan(future::multisession, workers = n_workers)

# run linear regression in imputed datasets and bootstrap samples of imputed datasets
est <- parallel_lm_boot(
  data_imp = data_imp,
  model_grid = model_grid,
  exposure = treatment,
  modifier = effect_modifier, # optional. default is NULL
  id = id_var,
  weight_var = "weights", # optional. default is NULL
  B = 1000, # by default, it is set to 1000
  seed = 2026
)

# Save results --------------------------------------------
saveRDS(est, file = file.path(out_dir, "AA_pgs_anx_genr4.rds"))

############################################################
#         Interaction effects - PGS BD                     #
############################################################

# effect_modifier is optional for running the analysis
effect_modifier <- "pgs_bd"

# build models
model_grid <- expand.grid(
  outcome   = outcome,
  treatment = treatment,
  stringsAsFactors = FALSE
)

model_grid$formula <- lapply(
  seq_len(nrow(model_grid)),
  function(i) {
    current_outcome <- model_grid$outcome[i]
    baseline_var <- baseline[current_outcome]
    reformulate(
      termlabels = c(model_grid$treatment[i],
                     baseline_var,
                     effect_modifier,
                     covariates
                     ,paste0(treatment, ":", effect_modifier)
      ),
      response   = model_grid$outcome[i]
    )
  }
)

# Check models
model_grid$formula

# Parallel bootstrap analysis --------------------------------------------

# set the number of CPU to use
n_workers <- parallel::detectCores() - 1 # check number of cores minus 1

message("Number of parallel workers: ", n_workers)

future::plan(future::multisession, workers = n_workers)

# run linear regression in imputed datasets and bootstrap samples of imputed datasets
est <- parallel_lm_boot(
  data_imp = data_imp,
  model_grid = model_grid,
  exposure = treatment,
  modifier = effect_modifier, # optional. default is NULL
  id = id_var,
  weight_var = "weights", # optional. default is NULL
  B = 1000, # by default, it is set to 1000
  seed = 2026
)

# Save results --------------------------------------------
saveRDS(est, file = file.path(out_dir, "AA_pgs_bd_genr4.rds"))


##############################################################################
#                       Meta-analyse all PGS                                 #
##############################################################################
library(dplyr)
library(metafor)

meta_pgs <- function(pgs) {
  files <- file.path(out_dir, paste0("AA_pgs_", pgs, "_genr", 3:4, ".rds"))
  
  lapply(files, \(f) readRDS(f)$est_summary) %>%
    bind_rows(.id = "cohort") %>%
    group_by(across(any_of(c("outcome", "x", "em", "coefficient")))) %>%
    group_modify(~ {
      fit <- rma(yi = estimate, sei = std.error, data = .x, method = "FE")
      tibble(k = fit$k, estimate = fit$beta[1], ci.lb = fit$ci.lb,
             ci.ub = fit$ci.ub, pval = fit$pval,
             tau2 = fit$tau2, I2 = fit$I2, Q_p = fit$QEp)
    }) %>%
    ungroup() %>%
    mutate(pgs  = pgs,
           term = recode(coefficient,
                         estimate_x  = "Main effect",
                         estimate_em = "Interaction effect"))
}

# run for all PGS and combine into one table
results_all <- lapply(c("mdd", "anx", "bd"), meta_pgs) %>%
  bind_rows()

# save
saveRDS(results_all, file.path(out_dir, "AA_pgs_all.rds"))

# # Check files
# AA_pgs_anx_genr3 <- readRDS(file.path(out_dir, "AA_pgs_anx_genr3.rds"))
# AA_pgs_anx_genr3$est_summary
# 
# AA_pgs_anx_genr4 <- readRDS(file.path(out_dir, "AA_pgs_anx_genr4.rds"))
# AA_pgs_anx_genr4$est_summary
# 
# AA_pgs_bd_genr3 <- readRDS(file.path(out_dir, "AA_pgs_bd_genr3.rds"))
# AA_pgs_bd_genr3$est_summary
# 
# AA_pgs_bd_genr4 <- readRDS(file.path(out_dir, "AA_pgs_bd_genr4.rds"))
# AA_pgs_bd_genr4$est_summary
