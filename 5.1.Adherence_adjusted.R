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

# load imputed datasets as list
# There are 30 imputed datasets in list 
df_imputed3 <- readRDS(file.path(dat_dir, "df_imputed3.rds"))
data_imp <- complete(df_imputed3, action = "all")
data_imp <- lapply(data_imp, function(d) d[which(d$incl == 1), ])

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
covariates <- c("age", "adhd14cbclz", "educm", "ethni", "religion", "bmi", "sexdebut", "menarche", "acne", "age18")


############################################################
#                       Main effects                       #
############################################################

# build models
# model_grid <- expand.grid(
#   outcome   = outcome,
#   treatment = treatment,
#   stringsAsFactors = FALSE
# )
# 
# model_grid$formula <- lapply(
#   seq_len(nrow(model_grid)),
#   function(i) {
#     current_outcome <- model_grid$outcome[i]
#     baseline_var <- baseline[current_outcome]
#     reformulate(
#       termlabels = c(model_grid$treatment[i],
#                      baseline_var,
#                      covariates
#                      #,paste0(treatment, ":", effect_modifier)
#       ),
#       response   = model_grid$outcome[i]
#     )
#   }
# )
# 
# # Check models
# model_grid$formula
# 
# # Parallel bootstrap analysis --------------------------------------------
# 
# # set the number of CPU to use
# n_workers <- parallel::detectCores() - 1 # check number of cores minus 1
# 
# message("Number of parallel workers: ", n_workers)
# 
# future::plan(future::multisession, workers = n_workers)
# 
# # run linear regression in imputed datasets and bootstrap samples of imputed datasets
# est <- parallel_lm_boot(
#   data_imp = data_imp,
#   model_grid = model_grid,
#   exposure = treatment,
#   #modifier = effect_modifier, # optional. default is NULL
#   id = id_var,
#   weight_var = "weights", # optional. default is NULL
#   B = 1000, # by default, it is set to 1000
#   seed = 2026
# )
# 
# # Save results --------------------------------------------
# saveRDS(est, file = file.path(out_dir, "AA_main.rds"))


############################################################
#         Interaction effects - Age                        #
############################################################

# effect_modifier is optional for running the analysis
effect_modifier <- "age"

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
saveRDS(est, file = file.path(out_dir, "AA_age.rds"))


############################################################
#         Interaction effects - Acne                       #
############################################################

# effect_modifier is optional for running the analysis
effect_modifier <- "acne"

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
saveRDS(est, file = file.path(out_dir, "AA_acne.rds"))

############################################################
#         Interaction effects - ADHD                       #
############################################################

# effect_modifier is optional for running the analysis
effect_modifier <- "adhd14cbclz"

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
saveRDS(est, file = file.path(out_dir, "AA_adhd.rds"))

############################################################
#         Interaction effects - Internalizing symptoms     #
############################################################

# outcomes
outcome <- "int18z"
# exposures
treatment <- c("OC_ini")
# covariates
covariates <- c("int14z","age", "adhd14cbclz", "educm", "ethni", "religion", "bmi", "sexdebut", "menarche", "acne", "age18")
# effect_modifier is optional for running the analysis
effect_modifier <- "int14z"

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
    #baseline_var <- baseline[current_outcome]
    reformulate(
      termlabels = c(model_grid$treatment[i],
                     #baseline_var,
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
saveRDS(est, file = file.path(out_dir, "AA_int.rds"))

############################################################
#         Interaction effects - Depressive symptoms        #
############################################################

# outcomes
outcome <- "depression18z"
# exposures
treatment <- c("OC_ini")
# covariates
covariates <- c("depression14z","age", "adhd14cbclz", "educm", "ethni", "religion", "bmi", "sexdebut", "menarche", "acne", "age18")
# effect_modifier is optional for running the analysis
effect_modifier <- "depression14z"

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
    #baseline_var <- baseline[current_outcome]
    reformulate(
      termlabels = c(model_grid$treatment[i],
                     #baseline_var,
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
saveRDS(est, file = file.path(out_dir, "AA_dep.rds"))

############################################################
#     Interaction effects - Int symptoms parent reported   #
############################################################

# outcomes
outcome <- "int18cbclz"
# exposures
treatment <- c("OC_ini")
# covariates
covariates <- c("int14cbclz","age", "adhd14cbclz", "educm", "ethni", "religion", "bmi", "sexdebut", "menarche", "acne", "age18")
# effect_modifier is optional for running the analysis
effect_modifier <- "int14cbclz"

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
    #baseline_var <- baseline[current_outcome]
    reformulate(
      termlabels = c(model_grid$treatment[i],
                     #baseline_var,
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
saveRDS(est, file = file.path(out_dir, "AA_int_cbcl.rds"))

