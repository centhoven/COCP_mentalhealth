library(haven)
library(psych)
library(dplyr)
library(tidyr)
library(ltm)
library(labelled)

path<- "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Data"
setwd("O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth") 

################################################################
#   First run script 1.1.Create_filtered_cohort.R until 'df'   # 
################################################################

# df<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df.rds")

###############################################################################
#    Make nested trials excl participants who used psychotropic medication    #
###############################################################################
# Calculate monthly variables
df <- df %>%
  mutate(
    age_18_q          = as.integer(age18 * 12),
    age_OC_q          = as.integer(age_OC * 12),
    age_eligible_q    = as.integer(age_eligible * 12),
    age_G0med_q       = as.integer(age_G0 * 12),
    age_N0med_q       = as.integer(age_N0 * 12),
    age_N03med_q      = as.integer(age_N03 * 12))

# Create nested trials using expand_grid
age_trials <- 156:203  # age 13 to 16.9 
df_nested <- df %>%
  crossing(age_trial = age_trials) %>%  # create one row per participant per trial age
  filter(
    age_eligible_q <= age_trial, # only include eligible participants based on age at menarche
    (is.na(age_OC_q) | age_OC_q >= age_trial) & (is.na(age_G0med_q) | age_G0med_q >= age_trial), # only include participants who didn't use any hormonal method prior to the trial
    is.na(age_N0med_q) | age_N0med_q >= age_trial, # only include participants who did not use any psychotropic medication prior to the trial 
    age_trial < (age_18_q - 6) # only include participants if they have their outcome measure > 6 months ahead 
  ) %>%
  mutate(
    OC_ini = case_when(
      age_trial == age_OC_q & age_trial == age_G0med_q ~ 3,  # initiated OC and another HC in the same month
      age_trial == age_OC_q                            ~ 1,  # initiated OC
      age_trial == age_G0med_q                         ~ 2,  # initiated other hormones
      TRUE                                             ~ 0)) # initiated nothing (controls)

dim(df_nested) # 44793 eligible participants in all trials
n_distinct(df_nested$IDC) # n=1512 individual participants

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

sum(OC_summary$n_initiating_OC) # n=451 initiate OC
check <- df_nested[df_nested$OC_ini==3,] # n=1 initiated COCP and another HC at the same age which is unlikely, so good to ignore this participant

write.csv(OC_summary, "OC_summary_sens.csv") 

###############################################################################
###############    Match OC initiator with max 4 controls    ##################
###############################################################################

# Select only participants who initiated COCP (OC_ini==1) or controls (OC_ini==0)
df_nested2 <- df_nested %>%
  filter(OC_ini==0 | OC_ini==1)

dim(df_nested2) # 44624 eligible participants in all trials
n_distinct(df_nested2$IDC) # n=1510 individual participants

set.seed(2025)  # ensures reproducibility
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
dim(df_filtered) # n=2254 participants
n_distinct(df_filtered$IDC) # n=1208 individual participants 

# Check number of participants for initiators and non-initiators
initiators <- df_filtered[df_filtered$OC_ini==1,]
dim(initiators) # n=451 participants 
n_distinct(initiators$IDC) # n=451 individual participants 

non_initiators <- df_filtered[df_filtered$OC_ini==0,]
dim(non_initiators) # 1803 participants
n_distinct(non_initiators$IDC) # n=962 individual participants

# Summarize amount of participants per age_trial
summary <- df_filtered %>%
  group_by(age_trial) %>%
  summarise(
    n_initiating     = sum(OC_ini == 1, na.rm = TRUE),
    n_not_initiating = sum(OC_ini == 0, na.rm = TRUE),
    total            = n()
  ) %>%
  arrange(age_trial)

write.csv(summary, "OC_summary_matched_sens.csv") 

# Add trial ID
df_filtered$ID <- 1:2254

# Get only variables that are needed for analyses
df_filtered <-df_filtered[,c("ID", "IDC", "age_trial", "OC_ini", "age_eligible", "educm", "ethni", "religion", "hadsex", "sexualdebut", "menarche", "acne", "bmi", 
                             "int14", "depression14", "age18", "int18", "depression18", "int14cbcl", "int18cbcl", "adhd14cbcl")]
str(df_filtered)
df_filtered %>%
  count(IDC) %>%      # count rows per participant
  count(n)            # count how many participants have each n
# 1: n=576; 2: n=360; 3: n=172; 4: n=67; 5: n=25; 6: n=7; 7: n=1

# Save file
# saveRDS(df_filtered, file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_filtered_sens.rds")
# df_filtered<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_filtered.rds")

###############################################################################
###############   See next script: 2.3.Adherence_calculation.R   ##############
###############################################################################


