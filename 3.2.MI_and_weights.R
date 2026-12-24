##############################################################################
#     Conduct MI and create weights for GENR3 and GENR4 separately           #
##############################################################################

path<- "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Data"
setwd("O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth") 

##############################################################################
#                                  GENR3                                     #
##############################################################################

df_analysis<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_analysis_genr3.rds")

###############################################################################
###############    Characteristics of analytical sample      ##################
###############################################################################

library(psych)
# Add time from start trial to outcome
df_analysis$fu <- df_analysis$age18 - df_analysis$age_trial/12
describe(df_analysis$fu)

# Add age for descriptives
df_analysis$age <- df_analysis$age_trial/12
describe(df_analysis$age)

# Convert selected variables to factor
factor_vars <- c("OC_ini", "educm", "ethni", "religion", "acne", "censor")
df_analysis[factor_vars] <- lapply(df_analysis[factor_vars], as.factor)

# Convert selected variables to numeric
integer_vars <- c("IDC", "fu", "age_trial", "sexualdebut")
df_analysis[integer_vars] <- lapply(df_analysis[integer_vars], as.numeric)

library(arsenal)
my_controls <- tableby.control(test=T, total=T, ordered.stats= c("Nmiss", "countpct"), cat.stats = c("Nmiss", "countpct"), digits = 2, digits.p=2)
table_one <- tableby(OC_ini ~ age + fu + educm + ethni + religion + menarche + hadsex + sexualdebut +  acne + bmi +
                        int14 + depression14 + adhd14cbcl + int14cbcl + age18 + int18 + depression18 + int18cbcl, 
                     data= df_analysis, control = my_controls)
summary(table_one)

write2word(table_one, "characteristics_analytical_sample_genr3.docx")


###############################################################################
#########                 Multiple Imputation with MICE                ######## 
###############################################################################

# replace NA for age 25 if participants reported they did not have a sexual debut at measurement, because this variable is technically not missing for them
df_analysis$sexualdebut <- ifelse(is.na(df_analysis$sexualdebut) & df_analysis$hadsex == 2, 25, df_analysis$sexualdebut) 
describe(df_analysis$sexualdebut) # n=658 with valid measurement

# Remove 'age_N0med_q' and 'hadsex' from df_analysis before imputation
df_analysis$age_N0med_q <- NULL
df_analysis$hadsex <- NULL

# Impute cov and outcomes only for the set with unique individuals
df_person <- df_analysis %>%
  distinct(IDC, .keep_all = TRUE) %>%
  dplyr::select(-OC_ini, -age_trial, -ID, -censor, -fu, -age) # remove all variables that differ per trial within one unique individual

# Check data
str(df_person)

## Explore missingness pattern
library(mice)
md.pattern(df_person)

### IMPUTATION set methods
ini <- mice(df_person, maxit = 0)
meth <- ini$meth 
meth

### IMPUTATION
imp_person <- mice(df_person, m=30, maxit=50, meth=meth, seed=2025)
imp_person
plot(imp_person)

# Save file
# saveRDS(imp_person, file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\imp_person_genr3.rds")
# imp_person<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\imp_person_genr3.rds")

# Combine imputed data of unique individuals with df_analysis
imputed_list <- complete(imp_person, action = "all")

df_imputed_list <- lapply(imputed_list, function(dat){ 
    df_analysis %>%
    dplyr::select(IDC, age_trial, OC_ini, age, ID, censor, fu) %>%
    left_join(dat, by = "IDC")
})

library(miceadds)
df_imputed <- datlist2mids(df_imputed_list) # back to mids object

# check
df_imputed$m # 30
dim(df_imputed[[1]]) # n=1656 with 36 variables just as df_analysis

# Check characteristics of imputed df
imp1 <- complete(df_imputed)
library(arsenal)
my_controls <- tableby.control(test=T, total=T, ordered.stats= c("Nmiss", "countpct"), cat.stats = c("Nmiss", "countpct"), digits = 2, digits.p=2)
table_one <- tableby(OC_ini ~ age + fu + educm + ethni + religion + menarche + sexualdebut +  acne + bmi +
                       int14 + depression14 + adhd14cbcl + int14cbcl + age18 + int18 + depression18 + int18cbcl, 
                     data= imp1, control = my_controls)
summary(table_one)


###############################################################################
#########                Add variables to imputed df                   ########
###############################################################################

# Get the long-format imputed dataset and change sexual debut to y/n variable
long <- complete(df_imputed, action = "long", include = TRUE) %>%
  mutate(
    int18z = as.numeric(scale(int18)),
    depression18z = as.numeric(scale(depression18)),
    int18cbclz = as.numeric(scale(int18cbcl)),
    int14z = as.numeric(scale(int14)),
    depression14z = as.numeric(scale(depression14)),
    int14cbclz = as.numeric(scale(int14cbcl)),
    adhd14cbclz = as.numeric(scale(adhd14cbcl)),
    sexdebut = as.factor(ifelse(age >= sexualdebut, 1, 0)),
    incl = ifelse(censor == 0, 1, 0), # 1 is adherer
    OC_ini_censor = as.factor(case_when(
      OC_ini == 0 & censor == 0 ~ 0,   # non‑initiator who remained non‑initiator
      OC_ini == 1 & censor == 0 ~ 1,   # initiator who remained initiator
      censor == 1 ~ 2,                 # initiator who switched
      censor == 2 ~ 3,                 # initiator who discontinued
      censor == 3 ~ 4,                 # non‑initiator who initiated
      TRUE ~ NA_real_)))

# Back to mids object
df_imputed2 <- as.mids(long) 

# Save file
# saveRDS(df_imputed2, file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_imputed2_genr3.rds")
# df_imputed2<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_imputed2_genr3.rds")

###############################################################################
#########               Calculate censoring weights                    ########
###############################################################################

library(CBPS) 
# Define the formula for the CBPS model
fit_eq <- as.formula("incl ~ OC_ini + age + int14 + depression14 + int14cbcl + adhd14cbcl + educm + ethni + religion + bmi + sexdebut + menarche + acne + age18")

# Create empty list for storing propensity scores after running model on each imputed set
ps <- list()

# Loop to run CBPS model over each imputed set and get propensity scores
for (imp in 1:df_imputed2$m){
  df_imputed2.imp <- complete(df_imputed2, imp)
  fit.imp <-  CBPS((fit_eq), data=df_imputed2.imp) # Compute propensity scores with CBPS function
  ps[[imp]] <- fit.imp$fitted.values # Save propensity scores for each imputation
}

# Combine propensity scores with imputed data
long <- complete(df_imputed2, action = "long", include = TRUE)
len <- lengths(ps)
df_ps <- data.frame(.imp = rep(seq_along(len), len), .id=sequence(len), ps=unlist(ps))
merge <- merge(long, df_ps, by=c(".imp", ".id"), all.x=TRUE)

# Check weights
summary(merge$ps)
hist(merge$ps)

# Calculate weights
merge$weights <- ifelse(merge$incl == 1, (1 / merge$ps), NA)
summary(merge$weights)
hist(merge$weights)
df_imputed3 <- as.mids(merge) 

# Save file
# saveRDS(df_imputed3, file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_imputed3_genr3.rds")
# df_imputed3<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_imputed3_genr3.rds")


##############################################################################
#                                  GENR4                                     #
##############################################################################

path<- "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Data"
setwd("O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth") 

df_analysis<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_analysis_genr4.rds")

###############################################################################
###############    Characteristics of analytical sample      ##################
###############################################################################

library(psych)
# Add time from start trial to outcome
df_analysis$fu <- df_analysis$age18 - df_analysis$age_trial/12
describe(df_analysis$fu)

# Add age for descriptives
df_analysis$age <- df_analysis$age_trial/12
describe(df_analysis$age)

# Convert selected variables to factor
factor_vars <- c("OC_ini", "educm", "ethni", "religion", "acne", "censor")
df_analysis[factor_vars] <- lapply(df_analysis[factor_vars], as.factor)

# Convert selected variables to numeric
integer_vars <- c("IDC", "fu", "age_trial", "sexualdebut")
df_analysis[integer_vars] <- lapply(df_analysis[integer_vars], as.numeric)

library(arsenal)
my_controls <- tableby.control(test=T, total=T, ordered.stats= c("Nmiss", "countpct"), cat.stats = c("Nmiss", "countpct"), digits = 2, digits.p=2)
table_one <- tableby(OC_ini ~ age + fu + educm + ethni + religion + menarche + hadsex + sexualdebut +  acne + bmi +
                       int14 + depression14 + adhd14cbcl + int14cbcl + age18 + int18 + depression18 + int18cbcl, 
                     data= df_analysis, control = my_controls)
summary(table_one)

write2word(table_one, "characteristics_analytical_sample_genr4.docx")


###############################################################################
#########                 Multiple Imputation with MICE                ######## 
###############################################################################

# replace NA for age 25 if participants reported they did not have a sexual debut at measurement, because this variable is technically not missing for them
df_analysis$sexualdebut <- ifelse(is.na(df_analysis$sexualdebut) & df_analysis$hadsex == 2, 25, df_analysis$sexualdebut) 
describe(df_analysis$sexualdebut) # n=658 with valid measurement

# Remove 'age_N0med_q' and 'hadsex' from df_analysis before imputation
df_analysis$age_N0med_q <- NULL
df_analysis$hadsex <- NULL

# Impute cov and outcomes only for the set with unique individuals
df_person <- df_analysis %>%
  distinct(IDC, .keep_all = TRUE) %>%
  dplyr::select(-OC_ini, -age_trial, -ID, -censor, -fu, -age) # remove all variables that differ per trial within one unique individual

# Check data
str(df_person)

## Explore missingness pattern
library(mice)
md.pattern(df_person)

### IMPUTATION set methods
ini <- mice(df_person, maxit = 0)
meth <- ini$meth 
meth

### IMPUTATION
imp_person <- mice(df_person, m=30, maxit=50, meth=meth, seed=2025)
imp_person
plot(imp_person)

# Save file
# saveRDS(imp_person, file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\imp_person_genr4.rds")
# imp_person<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\imp_person_genr4.rds")

# Combine imputed data of unique individuals with df_analysis
imputed_list <- complete(imp_person, action = "all")

df_imputed_list <- lapply(imputed_list, function(dat){ 
  df_analysis %>%
    dplyr::select(IDC, age_trial, OC_ini, age, ID, censor, fu) %>%
    left_join(dat, by = "IDC")
})

library(miceadds)
df_imputed <- datlist2mids(df_imputed_list) # back to mids object

# check
df_imputed$m # 30
dim(df_imputed[[1]]) # n=1656 with 36 variables just as df_analysis

# Check characteristics of imputed df
imp1 <- complete(df_imputed)
library(arsenal)
my_controls <- tableby.control(test=T, total=T, ordered.stats= c("Nmiss", "countpct"), cat.stats = c("Nmiss", "countpct"), digits = 2, digits.p=2)
table_one <- tableby(OC_ini ~ age + fu + educm + ethni + religion + menarche + sexualdebut +  acne + bmi +
                       int14 + depression14 + adhd14cbcl + int14cbcl + age18 + int18 + depression18 + int18cbcl, 
                     data= imp1, control = my_controls)
summary(table_one)


###############################################################################
#########                Add variables to imputed df                   ########
###############################################################################

# Get the long-format imputed dataset and change sexual debut to y/n variable
long <- complete(df_imputed, action = "long", include = TRUE) %>%
  mutate(
    int18z = as.numeric(scale(int18)),
    depression18z = as.numeric(scale(depression18)),
    int18cbclz = as.numeric(scale(int18cbcl)),
    int14z = as.numeric(scale(int14)),
    depression14z = as.numeric(scale(depression14)),
    int14cbclz = as.numeric(scale(int14cbcl)),
    adhd14cbclz = as.numeric(scale(adhd14cbcl)),
    sexdebut = as.factor(ifelse(age >= sexualdebut, 1, 0)),
    incl = ifelse(censor == 0, 1, 0), # 1 is adherer
    OC_ini_censor = as.factor(case_when(
      OC_ini == 0 & censor == 0 ~ 0,   # non‑initiator who remained non‑initiator
      OC_ini == 1 & censor == 0 ~ 1,   # initiator who remained initiator
      censor == 1 ~ 2,                 # initiator who switched
      censor == 2 ~ 3,                 # initiator who discontinued
      censor == 3 ~ 4,                 # non‑initiator who initiated
      TRUE ~ NA_real_)))

# Back to mids object
df_imputed2 <- as.mids(long) 

# Save file
# saveRDS(df_imputed2, file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_imputed2_genr4.rds")
# df_imputed2<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_imputed2_genr4.rds")

###############################################################################
#########               Calculate censoring weights                    ########
###############################################################################

library(CBPS) 
# Define the formula for the CBPS model
fit_eq <- as.formula("incl ~ OC_ini + age + int14 + depression14 + int14cbcl + adhd14cbcl + educm + ethni + religion + bmi + sexdebut + menarche + acne + age18")

# Create empty list for storing propensity scores after running model on each imputed set
ps <- list()

# Loop to run CBPS model over each imputed set and get propensity scores
for (imp in 1:df_imputed2$m){
  df_imputed2.imp <- complete(df_imputed2, imp)
  fit.imp <-  CBPS((fit_eq), data=df_imputed2.imp) # Compute propensity scores with CBPS function
  ps[[imp]] <- fit.imp$fitted.values # Save propensity scores for each imputation
}

# Combine propensity scores with imputed data
long <- complete(df_imputed2, action = "long", include = TRUE)
len <- lengths(ps)
df_ps <- data.frame(.imp = rep(seq_along(len), len), .id=sequence(len), ps=unlist(ps))
merge <- merge(long, df_ps, by=c(".imp", ".id"), all.x=TRUE)

# Check weights
summary(merge$ps)
hist(merge$ps)

# Calculate weights
merge$weights <- ifelse(merge$incl == 1, (1 / merge$ps), NA)
summary(merge$weights)
hist(merge$weights)
df_imputed3 <- as.mids(merge) 

# Save file
# saveRDS(df_imputed3, file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_imputed3_genr4.rds")
# df_imputed3<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_imputed3_genr4.rds")
