library(haven)
library(psych)
library(dplyr)
library(tidyr)
library(ltm)
library(labelled)

path<- "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Data"
setwd("O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth") 

# write.csv(installed.packages()[, c("Package", "Version")], "package_versions.csv", row.names = FALSE)

######################################################
#########   Create dataset with GenR data    #########
######################################################

d1<-read_spss(paste(path,"Family_GeneralData_0-17Years_20251001.sav",sep="/"))
d1 <- d1 %>%
  mutate(
    ethni = case_when(  # 0 no migration background (Dutch), 1 migration background
      ETHNINFv2 == 1 ~ 0,
      ETHNINFv2 %in% c(2, 3, 4, 5, 6, 7, 200, 300, 400, 500, 600, 700, 800) ~ 1,
      TRUE ~ NA_real_),
    educm = case_when( # maternal education 1 low, 2, med-low, 3 med-high, 4 high
      EDUCM %in% c(0, 1, 2) ~ 1,
      EDUCM == 3 ~ 2,
      EDUCM == 4 ~ 3,
      EDUCM == 5 ~ 4,
      TRUE ~ NA_real_))

d2<-read_spss(paste(path,"Mother_F_GR1005_20250919.sav",sep="/")) # religion
d2$religion <- as.factor(d2$f0020010001_mother_q05.preg) #0=no, 1=yes
data<-merge(d1, d2, by = "IDM", all.x = T)

d3<-read_spss(paste(path,"Child_Growth_Visit13Y_20250910.sav",sep="/"))
d3$bmi<-d3$bmi_child_v13y
d3$age14focus <- d3$agey_child_v13y
data<-merge(data, d3, by = "IDC", all.x = T)

d4<-read_spss(paste(path,"Child_BloodPressure_Visit13Y_20250806.sav",sep="/"))
d4$mean_sbp <- rowMeans(d4[, c("SBP_F13_2_cleaned", "SBP_F13_3_cleaned", "SBP_F13_4_cleaned")], na.rm = TRUE) # take average of last 3 measurements
d4$high_sbp <- ifelse(d4$mean_sbp > 140, 1, # high sbp is defined as >140
                      ifelse(is.na(d4$mean_sbp), NA, 0))
d4$mean_dbp <- rowMeans(d4[, c("DBP_F13_2_cleaned", "DBP_F13_3_cleaned", "DBP_F13_4_cleaned")], na.rm = TRUE) # take average of last 3 measurements
d4$high_dbp <- ifelse(d4$mean_dbp > 90, 1, # high sbp is defined as >90
                      ifelse(is.na(d4$mean_dbp), NA, 0))
d4$hypertension<-ifelse(d4$high_dbp==1 | d4$high_sbp==1, 1, 
                        ifelse(d4$high_dbp==0 & d4$high_sbp==0, 0, NA)) # hypertension is either high sbp or dbp 1=yes (n=15), 0=no
data<-merge(data, d4, by = "IDC", all.x = T)

d5<-read_spss(paste(path,"Child_Diabetes_Visit09Y_20250717.sav",sep="/"))
d5$diabetes9<-d5$CHILDDIABETES9_YESNO #1=yes (n=5), 0=no
data<-merge(data, d5, by = "IDC", all.x = T)

d6<-read_spss(paste(path,"Child_Diabetes_Visit13Y_20251027.sav",sep="/"))
data<-merge(data, d6, by = "IDC", all.x = T)
data$diabetes<- ifelse(data$diabetes9==1 | data$Diabetes13==1, 1, NA) #1=yes (n=10)

d7<-read_spss(paste(path,"Child_Sexuality_GR1222_20250708.sav",sep="/"))
d7$hadsex<-as.factor(d7$sex_F17C) #1=yes, 2=no
d7$sexualdebut<-d7$sex_age_F17C
data<-merge(data, d7, by = "IDC", all.x = T)

d8<-read_spss(paste(path,"GR1095_F-Child-YSR_18062020.sav",sep="/")) 
d8$int14<- d8$sum_internalizing_13s
d8$age14ysr<- d8$AGECHILD_GR1095
ysr_items <- c(
  "YSR_5", "YSR_14", "YSR_18", "YSR_24", "YSR_35",
  "YSR_52", "YSR_54", "YSR_76", "YSR_77", "YSR_91",
  "YSR_100", "YSR_102", "YSR_103")
d8 <- d8 %>%
  mutate(
    NmisDep_14s = rowSums(is.na(across(all_of(ysr_items)))),
    depression14 = ifelse(NmisDep_14s <= 3,
                          rowSums(across(all_of(ysr_items)), na.rm = TRUE) * 13 / (13 - NmisDep_14s),
                          NA_real_))
data<-merge(data, d8, by = "IDC", all.x = T)

d9<-read_spss(paste(path,"Child_H01_GR1203_20251020.sav",sep="/")) #YSR age 18
d9$age18ysr<-d9$AgeChild_GR1203
d9$int18<-d9$sum_internalizing_17s
d9$depression18<-d9$sumD_dep_17s
data<-merge(data, d9, by = "IDC", all.x = T)

d10<-read_spss(paste(path,"Child_D13-16_GR1093_20251020.sav",sep="/")) #acne in the past year
d10$acne<-ifelse(d10$EVER_ACNE_N_Y_CLEAN==1 | d10$ACNE_PAST_12_MONTHS_CLEAN==1, 0,
                 ifelse(d10$ACNE_PAST_12_MONTHS_CLEAN==2 | d10$ACNE_PAST_12_MONTHS_CLEAN==3, 1, NA)) #1=yes, 0=no
data<-merge(data, d10, by = "IDC", all.x = T)

d11<-read_spss(paste(path,"Child_CBCL_GR1093_20251020.sav",sep="/")) #cbcl age 14
d11$int14cbcl<-d11$sum_int_14
d11$adhd14cbcl<-d11$sumD_adh_14 
d11$age14cbcl<- d11$AGECHILD_GR1093
data<-merge(data, d11, by = "IDC", all.x = T)

d12<-read_spss(paste(path,"Child_CBCL_GR1201_20251016.sav",sep="/")) #cbcl age 18
d12$int18cbcl<- d12$sum_int_17y
d12$age18cbcl<- d12$agechild_GR1201
data<-merge(data, d12, by = "IDC", all.x = T)

d13<-read_spss(paste(path,"Child_AgeOfMenarche_13-17Y_20251009.sav",sep="/")) #menarche
d13$menarche<-d13$AgeOfMenarche_Combined
data<-merge(data, d13, by = "IDC", all.x = T)

######################################################
#########   Open and clean SFK data          #########
######################################################
# open SFK data
sfk_data<-read_spss(paste(path, "SFK/Child_Contraceptives_SFK_20251016.sav",sep="/")) # SFK data

# Create dataset with unique IDC with SFK link
sfk_IDC <- sfk_data %>%
  distinct(IDC) %>%
  mutate(sfk_link = 1)

# Create variable indicating age at any hormonal therapy except gpk 127280 (COCP we're studying)
sfk_G0 <- sfk_data %>%
  filter(startsWith(atc_5, "G"), gpk != 127280) %>%
  group_by(IDC) %>%
  arrange(aflever_leeftijd) %>%
  slice(1) %>%
  transmute(IDC, age_G0 = aflever_leeftijd)

# Create variable indicating age at OC (gpk 127280)
sfk_OC <- sfk_data %>%
  filter(gpk == 127280) %>%
  group_by(IDC) %>%
  arrange(aflever_leeftijd) %>%
  slice(1) %>%
  transmute(IDC, age_OC = aflever_leeftijd)

# Create variable indicating age at psychotropic drug initiation
sfk_N0 <- sfk_data %>%
  filter(startsWith(atc_5, "N")) %>% 
  group_by(IDC) %>%
  arrange(aflever_leeftijd) %>%
  slice(1) %>%
  transmute(IDC, age_N0 = aflever_leeftijd)

# Create variable indicating age at anti epileptics initiation
sfk_N03 <- sfk_data %>%
  filter(startsWith(atc_5, "N03")) %>% 
  group_by(IDC) %>%
  arrange(aflever_leeftijd) %>%
  slice(1) %>%
  transmute(IDC, age_N03 = aflever_leeftijd)

# Merge all into main dataset
data <- data %>%
  left_join(sfk_IDC, by = "IDC") %>%
  left_join(sfk_G0, by = "IDC") %>%
  left_join(sfk_OC, by = "IDC") %>%
  left_join(sfk_N0, by = "IDC") %>%
  left_join(sfk_N03, by = "IDC")

# Save file
# saveRDS(data, file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\data.rds")
# data<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\data.rds")

####################################
#########   Filter data    #########
####################################
# Keep girls only
data1<-subset(data, GENDER==2) # n=4807

# n=1946 provided consent for linkage with SFK data (info from data management)

# Remove participants without SFK link
data2<-subset(data1, sfk_link==1) # n=1840 --> n=106 no or bad quality linkage

# Remove those without information on age at menarche
data3<-subset(data2, !is.na(menarche)) # n=1719

# Remove participants without consent [not needed, were already removed!]
# data4<-data3[is.na(data3$RemoveData),]  
# Remove participants with both diabetes and hypertension [not needed, were already removed!]
# data5<-data4[data4$hypertension==0 | is.na(data4$diabetes),]

# Calculate ages
data3 <- data3 %>% 
           # participant is eligible if they have had their menarche, is at least 13 years, or older if their baseline measures were taken at an older age
  mutate(age_eligible = pmax(age14ysr, age14cbcl, age14focus, menarche, 13, na.rm =T),
           # age at ysr, if missing age at cbcl or if both missing age 18
         age18 = coalesce(age18ysr, age18cbcl, 18)) 

# Check age of research wave at baseline for inclusion
hist(data3$age14ysr) 
describe(data3$age14ysr)

df<-data3[,c("IDC", "educm", "ethni", "religion", "bmi", "hadsex", "sexualdebut", "menarche", "acne", "int14", "depression14", "int18", "depression18", "int14cbcl", "int18cbcl", "adhd14cbcl",
             "age_eligible", "age18", "age_G0", "age_OC", "age_N0", "age_N03")]

df <- remove_var_label(df)
str(df)

# Save file
# saveRDS(df, file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df.rds")
# df<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df.rds")

###############################################################################
###############               Make nested trials             ##################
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

dim(df_nested) # 47844 eligible participants in all trials
n_distinct(df_nested$IDC) # n=1597 individual participants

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

sum(OC_summary$n_initiating_OC) # n=505 initiate OC
check <- df_nested[df_nested$OC_ini==3,] # n=1 initiated COCP and another HC at the same age which is unlikely, so good to ignore this participant

write.csv(OC_summary, "OC_summary.csv") 

###############################################################################
###############    Match OC initiator with max 4 controls    ##################
###############################################################################

# Select only participants who initiated COCP (OC_ini==1) or controls (OC_ini==0)
df_nested2 <- df_nested %>%
  filter(OC_ini==0 | OC_ini==1)

dim(df_nested2) # 47658 eligible participants in all trials
n_distinct(df_nested2$IDC) # n=1594 individual participants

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
dim(df_filtered) # n=2524 participants
n_distinct(df_filtered$IDC) # n=1308 individual participants 

# Check number of participants for initiators and non-initiators
initiators <- df_filtered[df_filtered$OC_ini==1,]
dim(initiators) # n=505 participants 
n_distinct(initiators$IDC) # n=505 individual participants 

non_initiators <- df_filtered[df_filtered$OC_ini==0,]
dim(non_initiators) # 2019 participants
n_distinct(non_initiators$IDC) # n=1044 individual participants

# Summarize amount of participants per age_trial
summary <- df_filtered %>%
  group_by(age_trial) %>%
  summarise(
    n_initiating     = sum(OC_ini == 1, na.rm = TRUE),
    n_not_initiating = sum(OC_ini == 0, na.rm = TRUE),
    total            = n()
  ) %>%
  arrange(age_trial)

write.csv(summary, "OC_summary_matched.csv") 

# Add trial ID
df_filtered$ID <- 1:2524

# Get only variables that are needed for analyses
df_filtered <-df_filtered[,c("ID", "IDC", "age_trial", "OC_ini", "age_eligible", "educm", "ethni", "religion", "hadsex", "sexualdebut", "menarche", "acne", "bmi", 
                             "int14", "depression14", "age18", "int18", "depression18", "int14cbcl", "int18cbcl", "adhd14cbcl",
                             "age_N0med_q")]
str(df_filtered)
df_filtered %>%
  count(IDC) %>%      # count rows per participant
  count(n)            # count how many participants have each n
# 1: n=587; 2: n=400; 3: n=201; 4: n=82; 5: n=25; 6: n=10; 7: n=3

# Save file
# saveRDS(df_filtered, file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_filtered.rds")
# df_filtered<-readRDS(file = "O:\\medewerkers\\227021 Enthoven, C.A\\Postdoc\\Papers\\TTE_HC_mentalhealth\\df_filtered.rds")

# Reliability of outcomes
ysr<-merge(df_filtered, d8, by = "IDC", all.x = T)

int_items <- ysr[c("YSR_14", "YSR_29", "YSR_30", "YSR_31", "YSR_32", "YSR_33", 
                 "YSR_35", "YSR_45", "YSR_50", "YSR_52", "YSR_71", "YSR_91", "YSR_112",
                 "YSR_5", "YSR_42", "YSR_65", "YSR_69", "YSR_75", "YSR_102", "YSR_103", 
                 "YSR_111", "YSR_47", "YSR_51", "YSR_54", "YSR_56_a", "YSR_56_b", "YSR_56_c",
                 "YSR_56_d", "YSR_56_e", "YSR_56_f", "YSR_56_g")]
cronbach.alpha(int_items, standardized = F, CI = F, na.rm = T) # 0.886

dep_items <- ysr[c(
  "YSR_5", "YSR_14", "YSR_18", "YSR_24", "YSR_35",
  "YSR_52", "YSR_54", "YSR_76", "YSR_77", "YSR_91",
  "YSR_100", "YSR_102", "YSR_103")]
cronbach.alpha(dep_items, standardized = F, CI = F, na.rm = T) # 0.75

cbcl<-merge(df_filtered, d12, by = "IDC", all.x = T)
int_items <- cbcl[c("cbcl14_17y", "cbcl29_17y", "cbcl30_17y", "cbcl31_17y", "cbcl32_17y", "cbcl33_17y", "cbcl35_17y", 
                 "cbcl45_17y", "cbcl50_17y", "cbcl52_17y", "cbcl71_17y", "cbcl91_17y", "cbcl112_17y",
                 "cbcl5_17y", "cbcl42_17y", "cbcl65_17y", "cbcl69_17y", "cbcl75_17y", "cbcl102_17y", "cbcl103_17y",
                 "cbcl111_17y", "cbcl47_17y", "cbcl49_17y", "cbcl51_17y", "cbcl54_17y", "cbcl56a_17y", "cbcl56b_17y", 
                 "cbcl56c_17y", "cbcl56d_17y", "cbcl56e_17y", "cbcl56f_17y", "cbcl56g_17y")]
cronbach.alpha(int_items, standardized = F, CI = F, na.rm = T) # 0.912

###############################################################################
###############   See next script: 2.1.Adherence_calculation.R   ##############
###############################################################################


