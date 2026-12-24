##############################################################################
#          Create filtered cohort for GENR3 and GENR4 separately             #
##############################################################################

path<- "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Data"
setwd("O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth") 

################################################################
#   First run script 1.1.Create_filtered_cohort.R until 'df'   # 
################################################################

df<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df.rds")

###############################################################################
#########        Get Principal Components and Polygenic Scores         ########
###############################################################################
library(labelled)
library(data.table)
library(dplyr)

##########
# GENR 3 #

# Principal Components GENR3
PC_allv3<-remove_var_label(zap_labels(read_spss(file.path(path, "Child_PCASelection_GWAv3_20260126.sav"))))
table(PC_allv3$GenRv3all) # all passed QC
PC_allv3$GENR <- 3
PC_allv3$European <- PC_allv3$GWAv3European
PC_allv3$GenRv3all <- NULL
PC_allv3$GWAv3European <- NULL
PC_allv3$GWAv3Caucasian <- NULL
PC_allv3$FID <- NULL
str(PC_allv3)

# PGS Anxiety GENR3
PGS_ANX_GENR3 <- fread(file.path(path, "PGS", "PRS_ANX_adjusted_weights_QC_genr3.profile"), header = TRUE,sep = " ") 
str(PGS_ANX_GENR3)
PGS_ANX_GENR3$pgs_anx <- as.numeric(scale(PGS_ANX_GENR3$SCORESUM))

# PGS Bipolar Disorder GENR3
PGS_BD_GENR3 <- read.table(file.path(path, "PGS", "PRS_BD_adjusted_weights_QC_GENR3.txt"), header = TRUE,sep = "")
str(PGS_BD_GENR3)
PGS_BD_GENR3$pgs_bd <- as.numeric(scale(PGS_BD_GENR3$SCORESUM))

# PGS Major Depressive Disorder GENR3
PGS_MDD_GENR3 <- read.table(file.path(path, "PGS", "PRS_MDD_adjusted_weights_QC_GENR3.txt"), header = TRUE,sep = "")
str(PGS_MDD_GENR3)
PGS_MDD_GENR3$pgs_mdd <- as.numeric(scale(PGS_MDD_GENR3$SCORESUM))

# Merge files GENR3
PC_PGS_GENR3 <- PC_allv3 %>%
  left_join(
    PGS_ANX_GENR3 %>% dplyr::select(IID, pgs_anx), # PGS for anxiety
    by = c("IDC" = "IID")
  ) %>%
  left_join(
    PGS_BD_GENR3 %>% dplyr::select(IID, pgs_bd), # PGS for bipolar disorder
    by = c("IDC" = "IID")
  ) %>%
  left_join(
    PGS_MDD_GENR3 %>% dplyr::select(IID, pgs_mdd), # PGS for major depressive disorder
    by = c("IDC" = "IID")
  )
summary(PC_PGS_GENR3)

##########
# GENR 4 #
##########

# Principal Components GENR4
PC_allv4<-remove_var_label(zap_labels(read_spss(file.path(path, "Child_PCASelection_GWAv4_20251014.sav"))))
table(PC_allv4$GENR4) # all passed QC
PC_allv4$GENR <- 4
PC_allv4$European <- PC_allv4$GWAv4European
PC_allv4$GENR4 <- NULL
PC_allv4$GWAv4European <- NULL
str(PC_allv4)

# PGS Anxiety GENR4
PGS_ANX_GENR4 <- fread(file.path(path, "PGS", "PRS_ANX_adjusted_weights_QC_genr4.profile"), header = TRUE,sep = " ")
str(PGS_ANX_GENR4)
PGS_ANX_GENR4$pgs_anx <- as.numeric(scale(PGS_ANX_GENR4$SCORESUM))

# PGS Bipolar Disorder GENR4
PGS_BD_GENR4 <- read.table(file.path(path, "PGS", "PRS_BD_adjusted_weights_QC_GENR4.txt"), header = TRUE,sep = "")
str(PGS_BD_GENR4)
PGS_BD_GENR4$pgs_bd <- as.numeric(scale(PGS_BD_GENR4$SCORESUM))

# PGS Major Depressive Disorder GENR4
PGS_MDD_GENR4 <- read.table(file.path(path, "PGS", "PRS_MDD_adjusted_weights_QC_GENR4.txt"), header = TRUE,sep = "")
str(PGS_MDD_GENR4)
PGS_MDD_GENR4$pgs_mdd <- as.numeric(scale(PGS_MDD_GENR4$SCORESUM))

# Merge files GENR4
PC_PGS_GENR4 <- PC_allv4 %>%
  left_join(
    PGS_ANX_GENR4 %>% dplyr::select(IID, pgs_anx), # PGS for anxiety
    by = c("IDC" = "IID")
  ) %>%
  left_join(
    PGS_BD_GENR4 %>% dplyr::select(IID, pgs_bd), # PGS for bipolar disorder
    by = c("IDC" = "IID")
  ) %>%
  left_join(
    PGS_MDD_GENR4 %>% dplyr::select(IID, pgs_mdd), # PGS for major depressive disorder
    by = c("IDC" = "IID")
  )
summary(PC_PGS_GENR4)

# Combine GENR3 and GENR4
str(PC_PGS_GENR3)
str(PC_PGS_GENR4)
PC_PGS <- merge(PC_PGS_GENR3, PC_PGS_GENR4, by = "IDC") # to check: 0 overlap
PC_PGS <- rbind(PC_PGS_GENR3, PC_PGS_GENR4)
table(PC_PGS$GENR) # n=5696 GENR3; n=1802 GENR4

# Save file
#saveRDS(PC_PGS, file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\PC_PGS.rds")
#PC_PGS<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\PC_PGS.rds")

# Merge PGS with imputed data
df <- df %>%
  left_join(
    PC_PGS, # Principal Components and PGS
    by = "IDC")

###############################################################################
###############          Make nested trials GENR3            ##################
###############################################################################
library(tidyr)

df_genr3 <- df %>%
  filter(GENR==3) # n=1104

# Calculate monthly variables
df_genr3 <- df_genr3 %>%
  mutate(
    age_18_q          = as.integer(age18 * 12),
    age_OC_q          = as.integer(age_OC * 12),
    age_eligible_q    = as.integer(age_eligible * 12),
    age_G0med_q       = as.integer(age_G0 * 12),
    age_N0med_q       = as.integer(age_N0 * 12),
    age_N03med_q      = as.integer(age_N03 * 12))

# Create nested trials using expand_grid
age_trials <- 156:203  # age 13 to 16.9 
df_nested <- df_genr3 %>%
  crossing(age_trial = age_trials) %>%  # create one row per participant per trial age
  filter(
    age_eligible_q <= age_trial, # only include eligible participants based on age at menarche (n=11 excluded)
    (is.na(age_OC_q) | age_OC_q >= age_trial) & (is.na(age_G0med_q) | age_G0med_q >= age_trial), # only include participants who didn't use any hormonal method prior to the trial (n=103 excluded)
    is.na(age_N03med_q) | age_N03med_q >= age_trial, # only include participants who did not use anti-epileptics prior to the trial (n=7 excluded)
    age_trial < (age_18_q - 6) # only include participants if they have their outcome measure > 6 months ahead (n=1 exluded)
  ) %>%
  mutate(
    OC_ini = case_when(
      age_trial == age_OC_q & age_trial == age_G0med_q ~ 3,  # initiated OC and another HC in the same month
      age_trial == age_OC_q                            ~ 1,  # initiated OC
      age_trial == age_G0med_q                         ~ 2,  # initiated other hormones
      TRUE                                             ~ 0)) # initiated nothing (controls)

dim(df_nested) # 30463 eligible participants in all trials
n_distinct(df_nested$IDC) # n=1029 individual participants

# Summarise per age_trial
OC_summary <- df_nested %>%
  group_by(age_trial) %>%
  summarise(
    n_initiating_OC     = sum(OC_ini == 1, na.rm = TRUE), 
    n_initiating_HC     = sum(OC_ini == 2, na.rm = TRUE), 
    n_initiating_both   = sum(OC_ini == 3, na.rm = TRUE), 
    n_not_initiating    = sum(OC_ini == 0, na.rm = TRUE), 
    total               = n()
  ) %>%
  arrange(age_trial)

sum(OC_summary$n_initiating_OC) # n=332 initiate OC
check <- df_nested[df_nested$OC_ini==3,] # n=1 initiated COCP and another HC at the same age which is unlikely, so good to ignore this participant

write.csv(OC_summary, "OC_summary_genr3.csv") 

###############################################################################
###############    Match OC initiator with max 4 controls    ##################
###############################################################################

# Select only participants who initiated COCP (OC_ini==1) or controls (OC_ini==0)
df_nested2 <- df_nested %>%
  filter(OC_ini==0 | OC_ini==1)

dim(df_nested2) # 30344 eligible participants in all trials
n_distinct(df_nested2$IDC) # n=1026 individual participants

set.seed(2026)  # ensures reproducibility
df_filtered <- df_nested2 %>%
  group_by(age_trial) %>% # match within the same age_trial
  group_modify(~ { # run within each group
    initiating_1 <- .x %>% filter(OC_ini == 1) # COCP initiation
    initiating_0 <- .x %>% filter(OC_ini == 0) # No COCP initiation, other participants are ignored
    
    matched_controls <- tibble()
    matched_treated <- tibble()  # Store only matched initiating == 1
    
    if (nrow(initiating_1) > 0) { # only do matching if there are participants who initiated OC
      for (i in seq_len(nrow(initiating_1))) { # loop over every participant who initiated OC
        age_menarche <- initiating_1$menarche[i] 
        # Find potential matches
        potential_matches <- initiating_0 %>%
          filter(abs(menarche - age_menarche) <= 0.5) # look for control participants whose age at menarche differs max 0.5 year
        # Keep initiating == 1 only if matches are found
        if (nrow(potential_matches) > 0) {
          sampled <- potential_matches %>%
            sample_n(size = min(nrow(potential_matches), 4), replace = F)  # Do not allow duplicates in control participants
          matched_controls <- bind_rows(matched_controls, sampled)
          matched_treated <- bind_rows(matched_treated, initiating_1[i, ])  # Keep only matched treated
        }
      }
    }
    # Return only matched treated and their controls
    bind_rows(matched_treated, matched_controls)
  }) %>%
  ungroup()

# Check number of participants
dim(df_filtered) # n=1656 participants
n_distinct(df_filtered$IDC) # n=849 individual participants 

# Check number of participants for initiators and non-initiators
initiators <- df_filtered[df_filtered$OC_ini==1,]
dim(initiators) # n=332 participants 
n_distinct(initiators$IDC) # n=332 individual participants 

non_initiators <- df_filtered[df_filtered$OC_ini==0,]
dim(non_initiators) # 2019 participants
n_distinct(non_initiators$IDC) # n=1324 individual participants

# Summarize amount of participants per age_trial
summary <- df_filtered %>%
  group_by(age_trial) %>%
  summarise(
    n_initiating     = sum(OC_ini == 1, na.rm = TRUE),
    n_not_initiating = sum(OC_ini == 0, na.rm = TRUE),
    total            = n()
  ) %>%
  arrange(age_trial)

write.csv(summary, "OC_summary_matched_genr3.csv") 

# Add trial ID
df_filtered$ID <- 1:1656

# Get only variables that are needed for analyses
df_filtered <-df_filtered[,c("ID", "IDC", "age_trial", "OC_ini", "age_eligible", "educm", "ethni", "religion", "hadsex", "sexualdebut", "menarche", "acne", "bmi", 
                             "int14", "depression14", "age18", "int18", "depression18", "int14cbcl", "int18cbcl", "adhd14cbcl",
                             "C1" , "C2" , "C3" , "C4" , "C5" , "C6" , "C7" , "C8" , "C9" , "C10", "pgs_mdd", "pgs_anx", "pgs_bd")]
str(df_filtered)
df_filtered %>%
  count(IDC) %>%      # count rows per participant
  count(n)            # count how many participants have each n
# 1: n=385; 2: n=248; 3: n=129; 4: n=60; 5: n=20; 6: n=1; 7: n=6

# Save file
saveRDS(df_filtered, file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_filtered_genr3.rds")
# df_filtered<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_filtered_genr3.rds")

###############################################################################
###############          Make nested trials GENR4            ##################
###############################################################################
library(tidyr)

df_genr4 <- df %>%
  filter(GENR==4) # n=399

# Calculate monthly variables
df_genr4 <- df_genr4 %>%
  mutate(
    age_18_q          = as.integer(age18 * 12),
    age_OC_q          = as.integer(age_OC * 12),
    age_eligible_q    = as.integer(age_eligible * 12),
    age_G0med_q       = as.integer(age_G0 * 12),
    age_N0med_q       = as.integer(age_N0 * 12),
    age_N03med_q      = as.integer(age_N03 * 12))

# Create nested trials using expand_grid
age_trials <- 156:203  # age 13 to 16.9 
df_nested <- df_genr4 %>%
  crossing(age_trial = age_trials) %>%  # create one row per participant per trial age
  filter(
    age_eligible_q <= age_trial, # only include eligible participants based on age at menarche (n=11 excluded)
    (is.na(age_OC_q) | age_OC_q >= age_trial) & (is.na(age_G0med_q) | age_G0med_q >= age_trial), # only include participants who didn't use any hormonal method prior to the trial (n=103 excluded)
    is.na(age_N03med_q) | age_N03med_q >= age_trial, # only include participants who did not use anti-epileptics prior to the trial (n=7 excluded)
    age_trial < (age_18_q - 6) # only include participants if they have their outcome measure > 6 months ahead (n=1 exluded)
  ) %>%
  mutate(
    OC_ini = case_when(
      age_trial == age_OC_q & age_trial == age_G0med_q ~ 3,  # initiated OC and another HC in the same month
      age_trial == age_OC_q                            ~ 1,  # initiated OC
      age_trial == age_G0med_q                         ~ 2,  # initiated other hormones
      TRUE                                             ~ 0)) # initiated nothing (controls)

dim(df_nested) # 11353 eligible participants in all trials
n_distinct(df_nested$IDC) # n=367 individual participants

# Summarise per age_trial
OC_summary <- df_nested %>%
  group_by(age_trial) %>%
  summarise(
    n_initiating_OC     = sum(OC_ini == 1, na.rm = TRUE), 
    n_initiating_HC     = sum(OC_ini == 2, na.rm = TRUE), 
    n_initiating_both   = sum(OC_ini == 3, na.rm = TRUE), 
    n_not_initiating    = sum(OC_ini == 0, na.rm = TRUE), 
    total               = n()
  ) %>%
  arrange(age_trial)

sum(OC_summary$n_initiating_OC) # n=115 initiate OC
check <- df_nested[df_nested$OC_ini==3,] # n=0 initiated COCP and another HC at the same age

write.csv(OC_summary, "OC_summary_genr4.csv") 

###############################################################################
###############    Match OC initiator with max 4 controls    ##################
###############################################################################

# Select only participants who initiated COCP (OC_ini==1) or controls (OC_ini==0)
df_nested2 <- df_nested %>%
  filter(OC_ini==0 | OC_ini==1)

dim(df_nested2) # 11315 eligible participants in all trials
n_distinct(df_nested2$IDC) # n=367 individual participants

set.seed(2026)  # ensures reproducibility
df_filtered <- df_nested2 %>%
  group_by(age_trial) %>% # match within the same age_trial
  group_modify(~ { # run within each group
    initiating_1 <- .x %>% filter(OC_ini == 1) # COCP initiation
    initiating_0 <- .x %>% filter(OC_ini == 0) # No COCP initiation, other participants are ignored
    
    matched_controls <- tibble()
    matched_treated <- tibble()  # Store only matched initiating == 1
    
    if (nrow(initiating_1) > 0) { # only do matching if there are participants who initiated OC
      for (i in seq_len(nrow(initiating_1))) { # loop over every participant who initiated OC
        age_menarche <- initiating_1$menarche[i] 
        # Find potential matches
        potential_matches <- initiating_0 %>%
          filter(abs(menarche - age_menarche) <= 0.5) # look for control participants whose age at menarche differs max 0.5 year
        # Keep initiating == 1 only if matches are found
        if (nrow(potential_matches) > 0) {
          sampled <- potential_matches %>%
            sample_n(size = min(nrow(potential_matches), 4), replace = F)  # Do not allow duplicates in control participants
          matched_controls <- bind_rows(matched_controls, sampled)
          matched_treated <- bind_rows(matched_treated, initiating_1[i, ])  # Keep only matched treated
        }
      }
    }
    # Return only matched treated and their controls
    bind_rows(matched_treated, matched_controls)
  }) %>%
  ungroup()

# Check number of participants
dim(df_filtered) # n=572 participants
n_distinct(df_filtered$IDC) # n=307 individual participants 

# Check number of participants for initiators and non-initiators
initiators <- df_filtered[df_filtered$OC_ini==1,]
dim(initiators) # n=115 participants 
n_distinct(initiators$IDC) # n=115 individual participants 

non_initiators <- df_filtered[df_filtered$OC_ini==0,]
dim(non_initiators) # 457 participants
n_distinct(non_initiators$IDC) # n=242 individual participants

# Summarize amount of participants per age_trial
summary <- df_filtered %>%
  group_by(age_trial) %>%
  summarise(
    n_initiating     = sum(OC_ini == 1, na.rm = TRUE),
    n_not_initiating = sum(OC_ini == 0, na.rm = TRUE),
    total            = n()
  ) %>%
  arrange(age_trial)

write.csv(summary, "OC_summary_matched_genr4.csv") 

# Add trial ID
df_filtered$ID <- 1:572

# Get only variables that are needed for analyses
df_filtered <-df_filtered[,c("ID", "IDC", "age_trial", "OC_ini", "age_eligible", "educm", "ethni", "religion", "hadsex", "sexualdebut", "menarche", "acne", "bmi", 
                             "int14", "depression14", "age18", "int18", "depression18", "int14cbcl", "int18cbcl", "adhd14cbcl",
                             "C1" , "C2" , "C3" , "C4" , "C5" , "C6" , "C7" , "C8" , "C9" , "C10", "pgs_mdd", "pgs_anx", "pgs_bd")]
str(df_filtered)
df_filtered %>%
  count(IDC) %>%      # count rows per participant
  count(n)            # count how many participants have each n
# 1: n=148; 2: n=87; 3: n=46; 4: n=18; 5: n=8

# Save file
saveRDS(df_filtered, file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_filtered_genr4.rds")
# df_filtered<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_filtered_genr4.rds")

###############################################################################
###############   See next script: 2.2Adherence_calculation.R   ###############
###############################################################################


