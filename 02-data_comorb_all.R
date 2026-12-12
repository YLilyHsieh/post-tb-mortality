
# ==============================================================================
# This script reads in files with the first diagnoses of each condition,
# output basic summary statistics, 

# Key steps:
# (1) read in MJ_DxDate_(condition).csv files 
# (2) data cleansing
# (3) create a data frame with ID diagnosis date
# (4) combine information on comorbidities, TB registry, and mortality into one file
# ==============================================================================

source("00-libraries.R")
source("00-helper.R")

dir_record1st = file.path(dir_data, "01-Health/Record_first/")
dir_incident = file.path(dir_data, "01-Health/Incident/")

# ==============================================================================
# Useful functions 
# ==============================================================================

get_firstdx = function(condition){
  if (class(condition) != "character") stop ("Incorrect argument input class.")
  
  dat = read_csv(paste0(dir_record1st, "mj_dxdate_",condition,".csv"))
  
  dat2 = dat %>% 
    mutate(uniqueID = paste0(ID, bthy)) %>% 
    dplyr::select(uniqueID, ID, ID_S, diagDate, diag_yr, diag_mth) %>%
    mutate(diag_date = as.Date(as.character(diagDate), format = "%Y%m%d"),
           diag_yr   = format(diag_date, "%Y"),
           diag_mth  = format(diag_date, "%m")) %>% 
    group_by(uniqueID) %>% filter(diag_date == min(diag_date)) %>% unique()
  
  if (length(unique(dat2$uniqueID)) != nrow(dat2)) stop ("Some patients have more than one first dx date.")
  
  write.csv(dat2, paste0(dir_incident, "firstDx_",condition,".csv"), row.names = F)
  print(paste0("firstDx_",condition,".csv output complete."))
  
  return(dat2)
}

# ==============================================================================
# Lung impairments
# ==============================================================================

get_firstdx("COPD")
get_firstdx("BRONC")
get_firstdx("FIBRO")
get_firstdx("NMI")
get_firstdx("ASPRG")
get_firstdx("PHTN")
get_firstdx("LUNGC")

# copd -------------------------------------------------------------------------
copd = read.csv(paste0(dir_incident, "firstDx_COPD.csv"))

count_copd = copd %>% 
  mutate(sex = case_when(ID_S == 1 ~ "Male",
                          ID_S == 2 ~ "Female",
                          ID_S == 9 ~ "Unknown",
                          TRUE ~ NA)) %>% 
  group_by(diag_yr, sex) %>% summarise(n = n())%>% 
  filter(diag_yr >=2005) %>%
  tidyr::pivot_wider(names_from = c(sex), values_from = n) 

count_copd$Unknown[count_copd$Unknown <= 5]  = "SC"

write.csv(count_copd, file.path(dir_out, "count_copd.csv"))


# bronc ------------------------------------------------------------------------
bronc = read.csv(paste0(dir_incident, "firstDx_BRONC.csv"))

count_bronc = bronc %>% 
  mutate(sex = case_when(ID_S == 1 ~ "Male",
                         ID_S == 2 ~ "Female",
                         ID_S == 9 ~ "Unknown",
                         TRUE ~ NA)) %>% 
  group_by(diag_yr, sex) %>% summarise(n = n()) %>% 
  filter(diag_yr >=2005) %>%
  tidyr::pivot_wider(names_from = c(sex), values_from = n) 

count_bronc$Unknown[count_bronc$Unknown <= 5]  = "SC"
count_bronc$Unknown[is.na(count_bronc$Unknown)]  = 0

write.csv(count_bronc, file.path(dir_out, "count_bronc.csv"))


# fibro ------------------------------------------------------------------------
fibro =  read.csv(paste0(dir_incident, "firstDx_FIBRO.csv"))

count_fibro = fibro %>% 
  mutate(sex = case_when(ID_S == 1 ~ "Male",
                         ID_S == 2 ~ "Female",
                         ID_S == 9 ~ "Unknown",
                         TRUE ~ NA)) %>% 
  group_by(diag_yr, sex) %>% summarise(n = n()) %>% 
  filter(diag_yr >=2005) %>%
  tidyr::pivot_wider(names_from = c(sex), values_from = n) 

count_fibro$Unknown[count_fibro$Unknown <= 5]  = "SC"
count_fibro$Unknown[is.na(count_fibro$Unknown)]  = 0

write.csv(count_fibro, file.path(dir_out, "count_fibro.csv"))


# phtn -------------------------------------------------------------------------
phtn =  read.csv(paste0(dir_incident, "firstDx_PHTN.csv"))

count_phtn = phtn %>% 
  mutate(sex = case_when(ID_S == 1 ~ "Male",
                         ID_S == 2 ~ "Female",
                         ID_S == 9 ~ "Unknown",
                         TRUE ~ NA)) %>% 
  group_by(diag_yr, sex) %>% summarise(n = n()) %>% 
  filter(diag_yr >=2005) %>%
  tidyr::pivot_wider(names_from = c(sex), values_from = n) 

write.csv(count_phtn, file.path(dir_out, "count_phtn.csv"))


# asprg ------------------------------------------------------------------------
asprg =  read.csv(paste0(dir_incident, "firstDx_ASPRG.csv"))

count_asprg = asprg %>% 
  mutate(sex = case_when(ID_S == 1 ~ "Male",
                         ID_S == 2 ~ "Female",
                         ID_S == 9 ~ "Unknown",
                         TRUE ~ NA)) %>% 
  group_by(diag_yr) %>% summarise(n = n()) %>% 
  filter(diag_yr >= 2005) 

count_asprg2 = asprg %>% 
  mutate(sex = case_when(ID_S == 1 ~ "Male",
                         ID_S == 2 ~ "Female",
                         ID_S == 9 ~ "Unknown",
                         TRUE ~ NA)) %>% 
  group_by(diag_yr, sex) %>% summarise(n = n()) %>% 
  filter(diag_yr >= 2014) %>%
  tidyr::pivot_wider(names_from = c(sex), values_from = n) 

write.csv(count_asprg, file.path(dir_out, "count_asprg.csv"))
write.csv(count_asprg2, file.path(dir_out, "count_asprg2.csv"))


# nmi --------------------------------------------------------------------------
nmi =  read.csv(paste0(dir_incident, "firstDx_NMI.csv"))

count_nmi = nmi %>% 
  mutate(sex = case_when(ID_S == 1 ~ "Male",
                         ID_S == 2 ~ "Female",
                         ID_S == 9 ~ "Unknown",
                         TRUE ~ NA)) %>% 
  group_by(diag_yr, sex) %>% summarise(n = n()) %>% 
  filter(diag_yr >=2005) %>%
  tidyr::pivot_wider(names_from = c(sex), values_from = n) 

count_nmi$Male[count_nmi$Male <= 5]  = "SC"
count_nmi$Female[count_nmi$Female <= 5]  = "SC"

write.csv(count_nmi, file.path(dir_out, "count_nmi.csv"))


# lung cancer ------------------------------------------------------------------
lungc =  read.csv(paste0(dir_incident, "firstDx_LUNGC.csv"))

count_lungc = lungc %>% 
  mutate(sex = case_when(ID_S == 1 ~ "Male",
                         ID_S == 2 ~ "Female",
                         ID_S == 9 ~ "Unknown",
                         TRUE ~ NA)) %>% 
  group_by(diag_yr, sex) %>% summarise(n = n()) %>% 
  filter(diag_yr >=2005) %>%
  tidyr::pivot_wider(names_from = c(sex), values_from = n) 

count_lungc$Unknown[count_lungc$Unknown <= 5]  = "SC"
count_lungc$Unknown[is.na(count_lungc$Unknown)]  = 0

write.csv(count_lungc, file.path(dir_out, "count_lungc.csv"))


# merge all for clearance ------------------------------------------------------
count_ld = cbind(count_copd, count_bronc[,-1], count_fibro[,-1], count_phtn[,-1],
                 count_asprg[,-1], count_nmi[,-1], count_lungc[,-1])

write.csv(count_ld, file.path(dir_out, "count_lungdiseases.csv"), row.names = F)


# ==============================================================================
# COMORBIDITIES
# ==============================================================================

get_firstdx("CVD")
get_firstdx("HTN")
get_firstdx("DM")
get_firstdx("CKD")
get_firstdx("LIVER")
get_firstdx("CANCER")
get_firstdx("HIV")
get_firstdx("IMMUNO")

# cvd --------------------------------------------------------------------------
cvd = read.csv(paste0(dir_incident, "firstDx_CVD.csv"))

count_cvd = cvd %>% 
  mutate(sex = case_when(ID_S == 1 ~ "Male",
                         ID_S == 2 ~ "Female",
                         ID_S == 9 ~ "Unknown",
                         TRUE ~ NA)) %>% 
  group_by(diag_yr, sex) %>% summarise(n = n()) %>% 
  filter(diag_yr >=2005) %>%
  tidyr::pivot_wider(names_from = c(sex), values_from = n) 

count_cvd$Unknown[count_cvd$Unknown <= 5]  = "SC"
count_cvd$Unknown[is.na(count_cvd$Unknown)]  = 0

write.csv(count_cvd, file.path(dir_out, "count_cvd.csv"))


# htn --------------------------------------------------------------------------
htn = read.csv(paste0(dir_incident, "firstDx_HTN.csv"))

count_htn = htn %>% 
  mutate(sex = case_when(ID_S == 1 ~ "Male",
                         ID_S == 2 ~ "Female",
                         ID_S == 9 ~ "Unknown",
                         TRUE ~ NA)) %>% 
  group_by(diag_yr, sex) %>% summarise(n = n()) %>% 
  filter(diag_yr >=2005) %>%
  tidyr::pivot_wider(names_from = c(sex), values_from = n) 

count_htn$Unknown[count_htn$Unknown <= 5]  = "SC"
count_htn$Unknown[is.na(count_htn$Unknown)]  = 0

write.csv(count_htn, file.path(dir_out, "count_htn.csv"))

# dm ---------------------------------------------------------------------------
dm = read.csv(paste0(dir_incident, "firstDx_DM.csv"))

count_dm = dm %>% 
  mutate(sex = case_when(ID_S == 1 ~ "Male",
                         ID_S == 2 ~ "Female",
                         ID_S == 9 ~ "Unknown",
                         TRUE ~ NA)) %>% 
  group_by(diag_yr, sex) %>% summarise(n = n()) %>% 
  filter(diag_yr >=2005) %>%
  tidyr::pivot_wider(names_from = c(sex), values_from = n) 

count_dm$Unknown[count_dm$Unknown <= 5]  = "SC"
count_dm$Unknown[is.na(count_dm$Unknown)]  = 0

write.csv(count_dm, file.path(dir_out, "count_dm.csv"))


# ckd --------------------------------------------------------------------------
ckd = read.csv(paste0(dir_incident, "firstDx_CKD.csv"))

count_ckd = ckd %>% 
  mutate(sex = case_when(ID_S == 1 ~ "Male",
                         ID_S == 2 ~ "Female",
                         ID_S == 9 ~ "Unknown",
                         TRUE ~ NA)) %>% 
  group_by(diag_yr, sex) %>% summarise(n = n()) %>% 
  filter(diag_yr >=2005) %>%
  tidyr::pivot_wider(names_from = c(sex), values_from = n) 

count_ckd$Unknown[count_ckd$Unknown <= 5]  = "SC"
count_ckd$Unknown[is.na(count_ckd$Unknown)]  = 0

write.csv(count_ckd, file.path(dir_out, "count_ckd.csv"))

# liver ------------------------------------------------------------------------
liver = read.csv(paste0(dir_incident, "firstDx_LIVER.csv"))

count_liver = liver %>% 
  mutate(sex = case_when(ID_S == 1 ~ "Male",
                         ID_S == 2 ~ "Female",
                         ID_S == 9 ~ "Unknown",
                         TRUE ~ NA)) %>% 
  group_by(diag_yr, sex) %>% summarise(n = n()) %>% 
  filter(diag_yr >=2005) %>%
  tidyr::pivot_wider(names_from = c(sex), values_from = n) 

count_liver$Unknown[count_liver$Unknown <= 5]  = "SC"
count_liver$Unknown[is.na(count_liver$Unknown)]  = 0

write.csv(count_liver, file.path(dir_out, "count_liver.csv"))


# cancer -----------------------------------------------------------------------
cancer = read.csv(paste0(dir_incident, "firstDx_CANCER.csv"))

count_cancer = cancer %>% 
  mutate(sex = case_when(ID_S == 1 ~ "Male",
                         ID_S == 2 ~ "Female",
                         ID_S == 9 ~ "Unknown",
                         TRUE ~ NA)) %>% 
  group_by(diag_yr, sex) %>% summarise(n = n()) %>% 
  filter(diag_yr >=2005) %>%
  tidyr::pivot_wider(names_from = c(sex), values_from = n) 

count_cancer$Unknown[count_cancer$Unknown <= 5]  = "SC"
count_cancer$Unknown[is.na(count_cancer$Unknown)]  = 0

write.csv(count_cancer, file.path(dir_out, "count_cancer.csv"))


# hiv --------------------------------------------------------------------------
hiv = read.csv(paste0(dir_incident, "firstDx_HIV.csv"))

count_hiv = hiv %>% 
  mutate(sex = case_when(ID_S == 1 ~ "Male",
                         ID_S == 2 ~ "Female",
                         ID_S == 9 ~ "Unknown",
                         TRUE ~ NA)) %>% 
  group_by(diag_yr, sex) %>% summarise(n = n()) %>% 
  filter(diag_yr >=2005) %>%
  tidyr::pivot_wider(names_from = c(sex), values_from = n) 

count_hiv$Male[count_hiv$Male <= 5]  = "SC"
count_hiv$Female[count_hiv$Female <= 5]  = "SC"
count_hiv$Unknown[count_hiv$Unknown <= 5]  = "SC"

count_hiv$Male[is.na(count_hiv$Male)]  = 0
count_hiv$Female[is.na(count_hiv$Female)]  = 0
count_hiv$Unknown[is.na(count_hiv$Unknown)]  = 0

count_hiv = count_hiv[order(count_hiv$diag_yr),]

write.csv(count_hiv, file.path(dir_out, "count_hiv.csv"))

# immuno -----------------------------------------------------------------------
immuno = read.csv(paste0(dir_incident, "firstDx_IMMUNO.csv"))

count_immuno = immuno %>% 
  mutate(sex = case_when(ID_S == 1 ~ "Male",
                         ID_S == 2 ~ "Female",
                         ID_S == 9 ~ "Unknown",
                         TRUE ~ NA)) %>% 
  group_by(diag_yr, sex) %>% summarise(n = n()) %>% 
  filter(diag_yr >=2005) %>%
  tidyr::pivot_wider(names_from = c(sex), values_from = n) 

write.csv(count_immuno, file.path(dir_out, "count_immuno.csv"))


# merge all for clearance ------------------------------------------------------
count_comorb = cbind(count_cvd, count_htn[,-1], count_dm[,-1], count_ckd[,-1],count_liver[,-1], count_cancer[,-1], count_hiv[,-1], count_immuno[,-1])

write.csv(count_comorb, file.path(dir_out, "count_comorbidities.csv"), row.names = F)


# ==============================================================================
# The rest of the script combine first Dx, TB registry, mortality

# Key steps:
# (1) read in the firstDx_(condition).csv files to get the first diagnoses
# (2) read in the mortality.csv file to get the death data 
# (3) read in the TB registry data 
# (4) data formatting
# ==============================================================================

# import cleaned data
dat_mort = read.csv(file.path(dir_data, "mortality.csv"))
dat_mj   = read.csv(file.path(dir_data, "a23c_id_to_mohw_20240124ss_clean_v1.csv")) # MJ data
dat_tb   = read.csv(file.path(dir_data, "H_CDC_TB_2006_2019_mj_clean.csv"))

# initialize the master dataframe
# The master data frame will store all the event dates
master = data.frame(uniqueID   = unique(dat_mj$uniqueID),
                    start_date = as.Date("2005-01-01", format = "%Y-%m-%d"),
                    end_date   = as.Date("2020-12-31", format = "%Y-%m-%d"))

# incorporate mortality information
master = master %>% 
  left_join(x = master, y = dat_mort[,c("uniqueID", "date")], by = "uniqueID") %>%
  mutate(date = as.Date(date, format = "%Y-%m-%d"),
         end_date = case_when(is.na(date) ~ end_date,
                              !is.na(date) ~ date)) %>%
  rename(., death.date = date)   %>% 
  mutate(death = case_when(!is.na(death.date) ~ 1,
                           TRUE ~ 0)) %>%
  relocate(death.date, .after = death)

# incorporate TB information
master = left_join(master, dat_tb[, c("uniqueID", "diag_date")], by = "uniqueID") %>%
  mutate(diag_date = as.Date(diag_date, format = "%Y-%m-%d")) %>% 
  mutate(TBever = case_when(!is.na(diag_date) ~ 1,
                        TRUE ~ 0)) %>%
  rename(., TBever.date = diag_date) %>%
  relocate(TBever.date, .after = TBever)

# a function to do the same thing for all other disease conditions 
merge_firstdx = function(master, condition){
  
  # import data
  dat = read.csv(paste0(dir_incident,"firstDx_",condition,".csv"))
  dat = dat %>% dplyr::select(uniqueID, diag_date) %>%
    mutate(diag_date_new = as.Date(diag_date, format = "%Y-%m-%d")) %>% 
    dplyr::select(-diag_date)
  
  master = left_join(master, dat, by = "uniqueID") %>% 
    mutate(condition = case_when(!is.na(diag_date_new) ~ 1,
                                 TRUE ~0)) %>%
    rename_with(., ~paste0(condition,".date"), diag_date_new) %>%
    rename_with(., ~paste0(condition), condition) %>%
    relocate(paste0(condition,".date"), .after = paste0(condition))
  
  return(master)
  
}


conditions = c("COPD", "BRONC", "FIBRO", "ASPRG", "NMI","PHTN", "LUNGC", 
             "CVD", "HTN", "DM", "CKD", "LIVER", "CANCER", "HIV", "IMMUNO")

for (i in 1:length(conditions)){
  master= merge_firstdx(master, conditions[i])
  if (i == length(conditions)) print("Done.")
}

dxdate_master = master

# save as csv file 
write.csv(dxdate_master, paste0(dir_incident, "firstDx_master.csv"), row.names = F)



# ==============================================================================
# Immuno Rx data
# ==============================================================================

# One data frame per match year, covering the match year and the preceding year

dir_immunoRx = dir_record1st

# function to get the year, so that we can retrieve the right csv files
getlags = function(matchYr, num_yrs){
  
  lags = matchYr - seq(0,num_yrs,1)
  out = lags[which(lags >= 2005)]
  
  return(out)
}


getImmunoRxFile = function(year){

  print(paste0("Reading in: ", year))
  out = read_csv(paste0(dir_immunoRx,"mj_", year, "_immuno_rx.csv"))  
  out = out %>% dplyr::select(c(FEE_YM, APPL_TYPE, APPL_DATE, CASE_TYPE, SEQ_NO, HOSP_ID, ID, ID_S, diagDate, FUNC_TYPE, HOS, 
                         agp, bthy, DRUG_NO, OpdRx, IpdRx, diag_date, diag_yr, diag_mth))
  return(out)
} 


getImmunoRxDF = function(matchYr, num_yrs){
  
  lag = paste0(str_pad(num_yrs, 2, pad = "0"), "y")
  Yr = getlags(matchYr, num_yrs)

  files = lapply(Yr, function(x) getImmunoRxFile(x))
  df = as.data.frame(do.call("rbind", files))
  df$uniqueID = paste0(df$ID, df$bthy)
  
  write.csv(df, file.path(dir_data, "02-Baseline/BaselineImmunoRx", paste0("BLimmunoRx_",lag,"_",matchYr,".csv")), row.names = F)
  
  return(df)
  
}

# ==============================================================================
# PY at risk 
# ==============================================================================

dat =  read.csv(paste0(dir_incident, "firstDx_master.csv"))
dat = dat %>% dplyr::select(start_date, end_date) %>% 
  mutate(start_date = as.Date(start_date, "%Y-%m-%d"),
         end_date = as.Date(end_date, "%Y-%m-%d")) %>% 
  mutate(2005 = case_when(start_date <= as.Date("2005-12-31", "%Y-%m-%d"))~ 1)

dat$start_yr = substr(dat$start_date, 1, 4)
dat$end_yr = substr(dat$end_date, 1, 4)

table(dat$start_yr)