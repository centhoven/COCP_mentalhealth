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
df_filtered<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_filtered.rds")
n_distinct(df_filtered$IDC) # n=1308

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

n_distinct(sfk_data_filtered$IDC) # n=505 participants who initiated COCP


######################################################
## Check SSRI use after baseline and before outcome ##
#####################################################

SSRI_data <- sfk_data %>%
  semi_join(df_filtered, by = "IDC") %>%
  inner_join(df_filtered %>% 
               dplyr::select(IDC, age_trial, age18, OC_ini, age_N0med_q),
             by = "IDC", relationship = "many-to-many") %>%
  filter(aflever_leeftijd < age18,       # keep only rows with medication data dispensed (aflever_leeftijd) before the outcome measurement (age18)
         startsWith(atc_5, "N06AB"),     # keep only rows if ATC starts with N06AB (SSRI)
         age_N0med_q >= age_trial) %>%   # exclude participants who initiated any psychotropic medication prior to baseline
  group_by(IDC, age_trial) %>%           # group by IDC and age_trial because some participants appear in multiple age_trials
  slice(1) %>%                           # keep the 1st row per participant, so the first SSRI they used
  ungroup() %>%
  dplyr::select(IDC, atc_5, age_trial, OC_ini, aflever_leeftijd, age18)

table(SSRI_data$OC_ini)
# n=40 participants initiated SSRIs of whom 16 were COCP users, since this number is small, we did not study this as additional outcome

#########################################################################################################
#   Extract participants who switched to another hormonal contraceptive or used hormonal medication     #
#########################################################################################################
# Get IDCs of participants who switched
ids_switch <- sfk_data_filtered %>%
  group_by(IDC) %>%
  # only include participants if they were prescribed a medication (gpk) that is not 127280 (COCP we're studying)
  filter(any(gpk != 127280)) %>% 
  distinct(IDC) # n=141 OC initiators switched

# Manually check some
id <- sfk_data_filtered %>% filter(sfk_data_filtered$IDC == "8188")

# Get the first gpk != 127280 prescription per participant
second_HC <- sfk_data_filtered %>%
  semi_join(ids_switch, by = "IDC") %>%
  arrange(IDC, aflever_leeftijd) %>%
  filter(gpk != 127280) %>%       # filter only rows with gpk different from 127280 (COCP we're studying)
  group_by(IDC) %>%
  filter(row_number() == 1) %>%   # keep the 1st row per participant, so the first different HC they've used
  ungroup() %>%
  dplyr::select(IDC, gpk, atc_5, aflever_leeftijd)

# Get the last COCP prescription PRIOR to the second HC prescription
last_cocp <- sfk_data_filtered %>%
  semi_join(ids_switch, by = "IDC") %>%
  filter(gpk == 127280) %>%
  left_join(dplyr::select(second_HC, IDC, aflever_leeftijd_second_HC = aflever_leeftijd), by = "IDC") %>%
  filter(aflever_leeftijd < aflever_leeftijd_second_HC) %>%   # select only COCP prescriptions BEFORE the switch
  group_by(IDC) %>%
  slice_max(aflever_leeftijd, n = 1) %>%                      # take the most recent one before the switch
  ungroup() %>%
  dplyr::select(IDC, aflever_leeftijd_last_cocp = aflever_leeftijd, hoeveelheid, gem_dagdosering_update, age_trial, age18)

# Join back onto second_HC
second_HC <- second_HC %>%
  left_join(last_cocp, by = "IDC")

# Show which method they switched to
switch_atc <- table(second_HC$atc_5)
write.csv(switch_atc, "switch_to_atc.csv")

# Check potential time gap during the switch
second_HC$time_diff <- (second_HC$aflever_leeftijd_last_cocp + second_HC$hoeveelheid / second_HC$gem_dagdosering_update/365.25) - second_HC$aflever_leeftijd
describe(second_HC$time_diff) # some are negative, so they ended their COCP use prior to starting a new method
second_HC$time_diff_cat <- ifelse(second_HC$time_diff<0, 1, 0)
table(second_HC$time_diff_cat) # N=56 participants had a time gap between two methods, while N=85 did not have this

# Calculate time from start trial to switch
second_HC$fu_switchers <- second_HC$aflever_leeftijd - second_HC$age_trial/12
describe(second_HC$fu_switchers) # mean 1.43, sd 1.06, median 1.19
hist(second_HC$fu_switchers)

# Calculate time from start trial to end of COCP use (assuming they used all pills)
second_HC$fu_switchers2 <- (second_HC$aflever_leeftijd_last_cocp + second_HC$hoeveelheid / second_HC$gem_dagdosering_update/365.25) - second_HC$age_trial/12
describe(second_HC$fu_switchers2) # mean 1.27, sd 1.02, median 0.96
hist(second_HC$fu_switchers2)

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

n_distinct(adherence_data$IDC) # n=364 participants did not switch before initiation and outcome assessment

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
n_distinct(non_adherers$IDC) # CMA6: 98 participants

# Calculate time to discontinue COCP for non-adherers
# select one row per participant
duration_df <- non_adherers %>%
  filter(IDC %in% non_adherers$IDC) %>%
  group_by(IDC) %>%
  slice_max(date_event, n = 1) %>%   # take the row with last event date
  ungroup() # n=98 participants

# Total duration for non-adherers in years
duration_df$total_duration_y <- duration_df$total_duration/ 365.25
describe(duration_df$total_duration_y) # how long did they use COCP after the trial started
#  n mean   sd median trimmed  mad  min  max range skew kurtosis   se
# 98 1.84 1.22   1.68    1.73 1.19 0.23 5.21  4.98 0.66    -0.18 0.12

# Time gap between end oc and outcome in years
duration_df$time_diff <- as.numeric((duration_df$date_outcome - duration_df$stop_oc) / 365.25) # time between stop oc use and outcome in years
describe(duration_df$time_diff) # how many years before outcome assessment did they stop using COCP
# n  mean   sd median trimmed  mad   min  max range skew kurtosis   se
# 98 0.86 1.23    0.5     0.7 1.05 -0.81 4.57  5.39    1     0.16 0.12

# How many participants stopped >6 month prior to outcome?
duration_df$stop <- ifelse(duration_df$time_diff > 0.5, 1, 0) # 1 = if participants stopped more than 6 months prior to outcome
table(duration_df$stop) # n=49 stopped

# How many participants stopped >1 year prior to outcome?
duration_df$stop <- ifelse(duration_df$time_diff > 1, 1, 0) # 1 = if participants stopped more than 6 months prior to outcome
table(duration_df$stop) # n=37 stopped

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

describe(nonadherent_controls$FU) # N=892; mean time 1.42; median 1.25; sd 1.00

# Get IDs of nonadherent_controls
ids_nonadherent_controls <- nonadherent_controls %>%
  pull(ID)

########################################
#          Combine in dataset          #
########################################

# Create new dataset with censor variable
df_analysis <- df_filtered %>%
  mutate(censor = case_when(
    OC_ini == 1 & IDC %in% ids_switch$IDC ~ 1, # N=141 initiators who switched to another method or used hormonal medication
    OC_ini == 1 & IDC %in% non_adherers$IDC ~ 2, # N=98 initiators who did not adhere (MPR < 0.8)
ID %in% ids_nonadherent_controls ~ 3, # N=892 non-initiators who initiate OC after baseline
    TRUE ~ 0 # Participants who should not be censored
  ))

table(df_analysis$censor) # N=1393 not censored, and N=1131 should be censored
str(df_analysis)

# Save file
# saveRDS(df_analysis, file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_analysis.rds")
# df_analysis<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_analysis.rds")



###############################################################################
###############     See next script: 3.1.MI_and_weights.R    ##################
###############################################################################

