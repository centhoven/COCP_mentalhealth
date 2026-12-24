library(haven)
library(psych)
library(dplyr)
library(tidyr)
library(AdhereR)

path<- "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Data"
setwd("O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth") 

# Open SFK data
sfk_data<-read_sav(paste(path, "SFK/Child_Contraceptives_SFK_20251016.sav",sep="/")) # SFK data

# Open filtered_df with participants who participate in the trials
df_filtered<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_filtered_sens.rds")
n_distinct(df_filtered$IDC) # n=1208

# Filter only participants who are in the trials and exclude rows with medication data dispensed after the outcome measurement
sfk_data_filtered <- sfk_data %>% 
  semi_join(df_filtered, by = "IDC") %>% # Keep only participants who are participating in the trials (i.e. IDC are in df_filtered)
  
  # add age at outcome measurement and OC_ini to sfk_data
  inner_join(df_filtered %>% dplyr::select(IDC, age_trial, age18, OC_ini), by = "IDC", relationship = "many-to-many") %>% 
  
  # keep only rows with medication data dispensed (aflever_leeftijd) before the outcome measurement (age18)
  filter(aflever_leeftijd < age18) %>%
  
  # keep only rows with OC_ini==1 (participants who initiated COCP) 
  filter(OC_ini == 1) %>%

  # keep only rows if ATC starts with G0 (hormonal medication), and remove rows with psychotropic medication
  filter(startsWith(atc_5, "G0"))

n_distinct(sfk_data_filtered$IDC) # n=451 participants who initiated COCP


#########################################################################################################
#   Extract participants who switched to another hormonal contraceptive or used hormonal medication     #
#########################################################################################################
# Get IDCs of participants who switched
ids_switch <- sfk_data_filtered %>%
  group_by(IDC) %>%
  # only include participants if they were prescribed a medication (gpk) that is not 127280 (COCP we're studying)
  filter(any(gpk != 127280)) %>% 
  distinct(IDC) # n=126 OC initiators switched


#########################################################################################################
#           Calculate Medication Possesion Ratio (MPR) for participants who did not switch              #
#########################################################################################################
# Create new dataset with participants who initiated the COCP we're studying and did NOT switch to another hormonal method
adherence_data <- sfk_data_filtered %>%
  filter(!IDC %in% ids_switch$IDC) %>% # only participants who's ID is not in ids_switched
  mutate(
    date_event = as.Date("2000-01-01") + aflever_leeftijd * 365.25, # hypothetical dispense date
    date_outcome = as.Date("2000-01-01") + age18 * 365.25, # hypothetical dispense date
    duration = hoeveelheid / gem_dagdosering_update, # number of days for which the prescription is intended
    dose = as.numeric(gem_dagdosering_update)) %>%
  dplyr::select(IDC, age_trial, date_event, duration, date_outcome, dose, hoeveelheid, aflever_leeftijd, age18, gpk, atc_5)

n_distinct(adherence_data$IDC) # n=325 participants did not switch before initiation and outcome assessment

# Calculate follow-up window and observation window for each participant 
# FUW = the total period for which relevant medication events are recorded for included participants
# OW = the period within the FUW for which adherence is computed
# In our case FUW == OW because medication events that occur after the outcome assessment were already removed
ow.fu <- adherence_data %>%
  group_by(IDC) %>%
  summarise(
    first_event = min(date_event), # date first dispense
    last_event  = max(date_event), # date last dispense
    last_duration = last(duration), # duration last dispense
    stop_oc = last_event + last_duration, # theoretical end date of COCP use
    total_duration = as.numeric(stop_oc - first_event), # time in days between first event and last event date plus duration of last event date (=theoretical end date of oc use)
    date_outcome = min(date_outcome), # date outcome
    fu_duration = as.numeric(date_outcome - first_event), # time in days between first dispense date and date of outcome assessment
    ow_duration = as.numeric(date_outcome - first_event) # time in days between first dispense date and date of outcome assessment
  )

# Merge duration back into adherence_data
adherence_data <- adherence_data %>%
  left_join(ow.fu %>% dplyr::select(IDC, first_event, stop_oc, ow_duration, fu_duration, total_duration), by = "IDC")

# CMA6: The ratio of days with medication available from the first event to the end of the observation window; 
# total number of gap days extracted from this time interval, then divided by the time interval, accounting for carry-over within observation window and excluding remaining supply
cma <- CMA6(data=adherence_data, 
            ID.colname="IDC",
            event.date.colname="date_event",
            event.duration.colname="duration",
            observation.window.duration = "ow_duration",
            followup.window.duration = "fu_duration",
            date.format = "%Y-%m-%d") 

# Create a dataframe with columns IDC and CMA
adherence_cma <- getCMA(cma)  

# Check cma by eyeballing
adherence_df <- merge(adherence_data, adherence_cma, by = "IDC")

# Filter participants with MPR <0.8
non_adherers <- adherence_df %>% filter(CMA < 0.8)
n_distinct(non_adherers$IDC) # CMA6: 92 participants

#####################################################
## Obtain adherence of non-initiators at baseline  ##
#####################################################

# Filter only participants who are in the trials and exclude rows with medication data dispensed after the outcome measurement
nonadherent_controls <- sfk_data %>% 
  semi_join(df_filtered, by = "IDC") %>% # Keep only participants who are participating in the trials (i.e. IDC are in df_filtered)
  # add ID, age at outcome measurement and OC_ini to sfk_data
  inner_join(df_filtered %>% dplyr::select(IDC, ID, age_trial, age18, OC_ini), by = "IDC", relationship = "many-to-many") %>% 
  # keep only rows with medication data dispensed (aflever_leeftijd) before the outcome measurement (age18)
  filter(aflever_leeftijd < age18) %>%
  # # keep only rows with OC_ini==0 (participants who were non-initiators)
  filter(OC_ini == 0) %>%
  # keep only rows if ATC starts with G0 (hormonal medication), and remove rows with psychotropic medication
  filter(startsWith(atc_5, "G0")) %>%
  # keep only first dispense of any HC for each trial ID
  group_by(ID) %>%
  slice_min(aflever_leeftijd, n = 1, with_ties = FALSE) %>% # keep only the row with dispense provided at the youngest age
  # calculate difference between age_trial of non-initiator and initiation of any hormonal method in years
  mutate(FU = aflever_leeftijd - age_trial / 12 ) %>%   # calculate difference between age_trial of non-initiator and later initiation in years
  # select variables
  dplyr::select(ID, IDC, atc_5, age_trial, OC_ini, aflever_leeftijd, FU, age18)       

describe(nonadherent_controls$FU) # N=800; mean time 1.45; median 1.25; sd 1.05

# Get IDs of nonadherent_controls
ids_nonadherent_controls <- nonadherent_controls %>%
  pull(ID)

########################################
#          Combine in dataset          #
########################################

# Create new dataset with censor variable
df_analysis <- df_filtered %>%
  mutate(censor = case_when(
    OC_ini == 1 & IDC %in% ids_switch$IDC ~ 1, # N=126 initiators who switched to another method or used hormonal medication
    OC_ini == 1 & IDC %in% non_adherers$IDC ~ 2, # N=92 initiators who did not adhere (MPR < 0.8)
ID %in% ids_nonadherent_controls ~ 3, # N=800 non-initiators who initiate OC after baseline
    TRUE ~ 0 # Participants who should not be censored
  ))

table(df_analysis$censor) # N=1236 not censored, and N=1018 should be censored
str(df_analysis)

# Save file
# saveRDS(df_analysis, file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_analysis_sens.rds")
# df_analysis<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_analysis_sens.rds")



###############################################################################
###############    See next script: 3.3.MI_and_weights.R    ##################
###############################################################################

