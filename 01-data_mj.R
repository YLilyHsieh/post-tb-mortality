source("00-libraries.R")
source("00-helper.R")

VARS_ALL = colnames(MJ) 
VARS_MAIN0 = c("ID", "uniqueID", "ID_ROC", "birthyr", "yr", "id_S", "gender", "age",
               "education", 
               "smokeornot_96", "smokeornot_97", "smokeornot_98", "smokeornot_03", 
               "smokeyear_96", "smokeyear_09", "nsmokeyear_96", "nsmokeyear_09", 
               "smokeamoun_96", "smokeamoun_97", "smokeamoun_03", 
               "drinkornot_96", "drinkornot_97", "drinkornot_98", "drinkornot_17", 
               "g_hei", "g_wei", "error") # "county", "district")

# subset data  
dat0 = MJ %>% dplyr::select(all_of(VARS_MAIN0)) 


# ==============================================================================
# Create, recode, clean, and check variables
# ==============================================================================

# n and nn ---------------------------------------------------------------------
# these were variables in the MJ dataset but not imported to the data center
# n, visit number
# nn, total visits a patient has

dat = dat0 %>% group_by(uniqueID) %>% arrange(yr) %>% 
  mutate(n = seq(1, length(uniqueID), 1), nn = length(uniqueID)) %>% relocate(c(n, nn), .after = uniqueID)
rm(dat0)


# age --------------------------------------------------------------------------

nrow(dat %>% dplyr::select(ID, uniqueID, birthyr) %>% group_by(uniqueID) %>% 
       summarise(nbirthyr = length(unique(birthyr))) %>% filter(nbirthyr >= 2))  

sum(is.na(dat$birthyr))

# gender -----------------------------------------------------------------------

nrow(dat %>% filter(id_S != gender))

dat = dat %>% rename(., sex = gender) %>% 
      mutate(sex = case_when(sex == 1 ~ 1,
                             sex == 2 ~ 0,
                             TRUE ~ NA))  


# bmi, obesity, underweight ----------------------------------------------------
dat = dat %>% mutate(bmi = g_wei/(g_hei/100)^2)  

dat %>% group_by(uniqueID) %>% filter(sum(is.na(bmi)) > 0) %>% pull(uniqueID) %>% unique() %>% length()  
 
dat = dat %>% mutate(bmi_cat = case_when(bmi < 18.5 ~ "underwght",
                                         bmi >= 18.5 & bmi < 27 ~ "normal",
                                         bmi >= 27 ~ "obesity",
                                         TRUE ~ NA))     
summary(dat$bmi)
table(dat$bmi_cat); print(paste0("missing:", sum(is.na(dat$bmi_cat))))


# smoking status ---------------------------------------------------------------

# --- recode smokeornot (smoking status)
dat = dat %>% mutate(smokeornot_rc = case_when(
  smokeornot_96 %in% c(1)   | smokeornot_97 %in% c(1)   | smokeornot_98 %in% c(1)   | smokeornot_03 %in% c(1)   ~ 1, # never
  smokeornot_96 %in% c(2)   | smokeornot_97 %in% c(2)   | smokeornot_98 %in% c(2)   | smokeornot_03 %in% c(3)   ~ 2, # former   
  smokeornot_96 %in% c(3:5) | smokeornot_97 %in% c(3:5) | smokeornot_98 %in% c(4:6) | smokeornot_03 %in% c(4,5) ~ 3, # current
  smokeornot_98 %in% c(3)   | smokeornot_03 %in% c(2)  ~ 4)) # second-hand     

dat %>% group_by(uniqueID) %>%                                            
  summarise(smkornot_temp = sum(is.na(smokeornot_rc))) %>% 
  filter(smkornot_temp >= 1) %>% pull(uniqueID) %>% unique() %>% length()             

# --- recode smokeyear (smoking duration among current smokers)
dat = dat %>% mutate(smokeyear_rc = case_when(
  smokeyear_96 %in% c(1)    | smokeyear_09 %in% c(1)   ~ 1,  # < 1yr
  smokeyear_96 %in% c(2)    | smokeyear_09 %in% c(2)   ~ 2,  # 1-3yr  
  smokeyear_96 %in% c(3, 4) | smokeyear_09 %in% c(3,4) ~ 3,  # 3-10yr
  smokeyear_96 %in% c(5)    | smokeyear_09 %in% c(5,6) ~ 4)) # > 10yr          

dat %>% filter(smokeornot_rc == 3) %>% group_by(uniqueID) %>%                                           
  summarise(smokeyear_temp = sum(is.na(smokeyear_rc))) %>% 
  filter(smokeyear_temp >= 1) %>% pull(uniqueID) %>% length()                           

# --- recode nsmokeyear (years since quitting among former smokers)
dat = dat %>% mutate(nsmokeyear_rc = case_when(
  nsmokeyear_96 %in% c(1)    | nsmokeyear_09 %in% c(1)   ~ 1,  # < 1yr
  nsmokeyear_96 %in% c(2)    | nsmokeyear_09 %in% c(2)   ~ 2,  # 1-3yr  
  nsmokeyear_96 %in% c(3, 4) | nsmokeyear_09 %in% c(3) ~ 3,  # 3-10yr
  nsmokeyear_96 %in% c(5)    | nsmokeyear_09 %in% c(4,5) ~ 4)) # > 10yr            

dat %>% filter(smokeornot_rc == 2) %>% group_by(uniqueID) %>%                                           
  summarise(nsmokeyear_temp = sum(is.na(nsmokeyear_rc))) %>% 
  filter(nsmokeyear_temp >= 1) %>% pull(uniqueID) %>% length()                           


# --- recode smokeamoun (smoking intensity among current and former smokers)
dat = dat %>% mutate(smokeamoun_rc = case_when(
  smokeamoun_96 %in% c(1,2) | smokeamoun_97 %in% c(1,2) | smokeamoun_03 %in% c(1) ~ 1,  # < 0.5 pkg/day
  smokeamoun_96 %in% c(3)   | smokeamoun_97 %in% c(3)   | smokeamoun_03 %in% c(2) ~ 2,  # 0.5-1 pkg/day 
  smokeamoun_96 %in% c(4)   | smokeamoun_97 %in% c(4)   | smokeamoun_03 %in% c(3) ~ 3)) # > 1 pkg/day    

dat %>% filter(smokeornot_rc == 3) %>% pull(uniqueID) %>% unique() %>% length()

dat %>% filter(smokeornot_rc == 3) %>% group_by(uniqueID) %>%                                           
  summarise(smkamoun_temp = sum(is.na(smokeamoun_rc))) %>% 
  filter(smkamoun_temp >= 1) %>% pull(uniqueID) %>% length()                           

dat %>% filter(smokeornot_rc == 2) %>% pull(uniqueID) %>% unique() %>% length()


dat %>% filter(smokeornot_rc == 2) %>% group_by(uniqueID) %>%                                           
  summarise(smkamoun_temp = sum(is.na(smokeamoun_rc))) %>% 
  filter(smkamoun_temp >= 1) %>% pull(uniqueID) %>% length()                           


# >>> create a new variable that encompasses status, duration, intensity, and time since quitting 
    # smoke_cat:

    # 1 - never
    # 2 - former & quit < 1yr
    # 3 - former & quit 1-3 yr
    # 4 - former & quit 3-10 yr
    # 5 - former & quit > 10 yr

    # 6 - current & duration < 1yr & < 0.5 pkg/day
    # 7 - current & duration < 1yr & 0.5-1 pkg/day
    # 8 - current & duration < 1yr & > 1.0 pkg/day

    # 9 - current & duration 1-3 yr & < 0.5 pkg/day
    # 10 - current & duration 1-3 yr & 0.5-1 pkg/day    
    # 11 - current & duration 1-3 yr & > 1.0 pkg/day
 
    # 12 - current & duration 3-10 yr & < 0.5 pkg/day
    # 13 - current & duration 3-10 yr & 0.5-1 pkg/day
    # 14 - current & duration 3-10 yr & > 1.0 pkg/day

    # 15 - current & duration > 10 yr & < 0.5 pkg/day
    # 16 - current & duration > 10 yr & 0.5-1 pkg/day    
    # 17 - current & duration > 10 yr & > 1.0 pkg/day

    # 18 - second-hand

dat = dat %>% mutate(smoke_cat = case_when(
   smokeornot_rc == 1 ~ 1,
   smokeornot_rc == 2 & nsmokeyear_rc == 1 ~ 2,
   smokeornot_rc == 2 & nsmokeyear_rc == 2 ~ 3,
   smokeornot_rc == 2 & nsmokeyear_rc == 3 ~ 4,
   smokeornot_rc == 2 & nsmokeyear_rc == 4 ~ 5,
   smokeornot_rc == 3 & smokeyear_rc == 1 & smokeamoun_rc == 1 ~ 6,
   smokeornot_rc == 3 & smokeyear_rc == 1 & smokeamoun_rc == 2 ~ 7,
   smokeornot_rc == 3 & smokeyear_rc == 1 & smokeamoun_rc == 3 ~ 8,
   smokeornot_rc == 3 & smokeyear_rc == 2 & smokeamoun_rc == 1 ~ 9,
   smokeornot_rc == 3 & smokeyear_rc == 2 & smokeamoun_rc == 2 ~ 10,
   smokeornot_rc == 3 & smokeyear_rc == 2 & smokeamoun_rc == 3 ~ 11,
   smokeornot_rc == 3 & smokeyear_rc == 3 & smokeamoun_rc == 1 ~ 12,
   smokeornot_rc == 3 & smokeyear_rc == 3 & smokeamoun_rc == 2 ~ 13,
   smokeornot_rc == 3 & smokeyear_rc == 3 & smokeamoun_rc == 3 ~ 14,
   smokeornot_rc == 3 & smokeyear_rc == 4 & smokeamoun_rc == 1 ~ 15,
   smokeornot_rc == 3 & smokeyear_rc == 4 & smokeamoun_rc == 2 ~ 16,
   smokeornot_rc == 3 & smokeyear_rc == 4 & smokeamoun_rc == 3 ~ 17,
   smokeornot_rc == 4 ~ 18,
   TRUE ~ NA))   
 
table(dat$smoke_cat)


# alcohol use ------------------------------------------------------------------

dat = dat %>% mutate(drinkornot_rc = case_when(
  drinkornot_96 %in% c(1,2) | drinkornot_97 %in% c(1,2) | drinkornot_98 %in% c(1,2) | drinkornot_17 %in% c(1,2) ~ 1,
  drinkornot_96 %in% c(3)   | drinkornot_97 %in% c(3)   | drinkornot_98 %in% c(3)   | drinkornot_17 %in% c(3)   ~ 2,
  drinkornot_96 %in% c(4,5) | drinkornot_97 %in% c(4,5) | drinkornot_98 %in% c(4,5) | drinkornot_17 %in% c(4:6) ~ 3,
  TRUE ~ NA)) 

# education --------------------------------------------------------------------

dat = dat %>% mutate(education_rc = case_when(education %in% c(1) ~ 1,
                                              education %in% c(2) ~ 2,
                                              education %in% c(3) ~ 3,
                                              education %in% c(4,5) ~ 4,
                                              education %in% c(6) ~ 5,
                                              education %in% c(7) ~ 6,
                                              TRUE ~ NA))


# ==============================================================================
# Counting Process Form
# ==============================================================================

# create tstart and tstop ------------------------------------------------------
dat2 = dat %>% dplyr::select(ID, uniqueID, yr, birthyr, sex, age, bmi, bmi_cat, smoke_cat, drinkornot_rc, education_rc) %>%
  group_by(uniqueID) %>%
  mutate(tstart = min(yr), tstop = 2018)

mort = read.csv(file.path(dir_data,"mortality.csv")) %>% 
  mutate(deathdate = as.Date(date, format = "%Y-%m-%d"),
         deathyr = as.numeric(format(deathdate, "%Y"))) 

dat3 = left_join(dat2, mort[, c('uniqueID', "deathyr", "deathdate")], by = c("uniqueID")) %>% group_by(uniqueID) %>%
  mutate(tstop = min(tstop, deathyr, na.rm = T))

# There are 91 observations with a death date prior to the earliest MJ observation. We will drop these. 
dat4 = dat3 %>% filter((tstart < tstop)) 

# get time fixed variables -----------------------------------------------------
cpf.tFixedVars = dat4 %>% dplyr::select(uniqueID, ID, birthyr, deathyr, deathdate, sex, tstart, tstop) %>% unique() 

# initial call to get tstart and tstop in tmerge -------------------------------
init = tmerge(cpf.tFixedVars[,c("uniqueID", "ID", "birthyr", "sex", "deathdate")], cpf.tFixedVars, id = uniqueID, tstart = tstart, tstop = tstop)

# create counting process data -------------------------------------------------
cpf = tmerge(init, dat4, id = uniqueID, bmi = tdc(yr, bmi), 
                                  bmi_cat = tdc(yr, bmi_cat),
                                  smoking = tdc(yr, smoke_cat),
                                  drinking = tdc(yr, drinkornot_rc),
                                  education = tdc(yr, education_rc)) 

write.csv(cpf, file.path(dir_data, "mjCPF_clean_v2.csv"), row.names = F)


# ==============================================================================
# Time between TB diagnosis and MJ observation
# ==============================================================================
tb = read.csv(file.path(dir_data, "H_CDC_TB_2006_2019_mj_clean.csv")) %>% dplyr::select(uniqueID, diag_date, diag_yr)
tb_mj0 = MJ %>% dplyr::select(uniqueID, yr)
tb_mj = left_join(tb_mj0, tb) %>% filter(!is.na(diag_date))  
tb_mj_bl = tb_mj %>% filter(yr < diag_yr)  
tb_mj_bl2 = tb_mj_bl %>% group_by(uniqueID) %>% mutate(keep = case_when(yr == max(yr) ~ 1,
                                                                        TRUE ~ 0)) %>% ungroup() %>% filter(keep == 1) %>% mutate(diff = diag_yr - yr)

mean(tb_mj_bl2$diff)
summary(tb_mj_bl2$diff)
