
# ==============================================================================
# This file defines the matching look-up lists and matching specifications.
# ==============================================================================
source("00-libraries.R")

tb = read_csv(file.path(dir_data, "H_CDC_TB_2006_2019_mj_clean.csv"))

# Match date = one year before TB diagnosis
tb$matchDate = tb$diag_date - 365.25
tb$matchMonth = format(tb$matchDate, "%Y%m")
tb$matchYr = as.numeric(tb$diag_yr) - 1

tbDates = unique(tb$diag_date)
tbYrs = as.numeric(unique(tb$diag_yr))

matchDates = sort(tbDates - 365.25, decreasing = F)
matchYrs = sort(tbYrs - 1, decreasing = F)
matchMths = as.character(unique(format(matchDates, "%Y%m")))

pt_list.date = list()
for(i in 1:length(matchDates)){
  pt_list.date[[i]] = tb[tb$matchDate == matchDates[i],]$uniqueID
}
names(pt_list.date) = matchDates 

pt_list.mth = list()
for(i in 1:length(matchMths)){
  pt_list.mth[[i]] = tb[tb$matchMonth == matchMths[i],]$uniqueID
}
names(pt_list.mth) = matchMths

pt_list.yr = list()
for(i in 1:length(matchYrs)){
  pt_list.yr[[i]] = tb[tb$matchYr == matchYrs[i],]$uniqueID
}
names(pt_list.yr) = matchYrs

# ==============================================================================
# Matching specification
# ==============================================================================

spec01 =  c("age_cat", "sex", "bmi_cat2", "smoke_cat3", "drinking", "education", "income_cat" ,
            "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status",
            "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",
            "CANCER.status", "IMMUNO.status", "immunoRx")

spec02 =  c("age_cat", "sex", "bmi_cat2", "smoke_cat3",  "education", "income_cat" ,
            "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status",
            "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",
            "CANCER.status", "IMMUNO.status", "immunoRx")

spec03 =   c("age_cat", "sex", "bmi_cat2", "smoke_cat3",  "education", 
             "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")

spec04 =   c("age_cat", "sex", "bmi_cat2",  
             "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")

spec05 =   c("age_cat", "sex", "bmi_cat2", "smoke_cat4",  "education", 
             "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")

spec06 =   c("age_cat", "sex", "bmi_cat2", "smoke_cat4",  "educ_cat2", 
             "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")

spec07 =   c("age_cat", "sex", "bmi_cat", "smoke_cat4",  "educ_cat2", 
             "COPD.status","BRONC.status",  "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")

spec08 =   c("age_cat", "sex", "bmi_cat",   
             "COPD.status","BRONC.status",  "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")

spec09 =   c("age_cat", "sex", "bmi_cat2",   
             "COPD.status","BRONC.status",  "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", 
             "CANCER.status", "IMMUNO.status", "immunoRx")

spec10 =   c("age_cat", "sex", "bmi_cat2", "smoke_cat4",  "educ_cat2", 
             "COPD.status","BRONC.status",  "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status",   
             "CANCER.status", "IMMUNO.status", "immunoRx")

spec11 =   c("age_cat", "sex", "bmi_cat2", "smoke_cat4",  "educ_cat2", "income_cat", "drinking",
             "COPD.status","BRONC.status",  "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status",   
             "CANCER.status", "IMMUNO.status", "immunoRx")

spec12 =   c("age_cat", "sex", "bmi_cat3",   
             "COPD.status","BRONC.status",  "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", 
             "CANCER.status", "IMMUNO.status", "immunoRx")

spec13 =   c("age_cat", "sex", "bmi_cat3", "smoke_cat4",  "educ_cat2", 
             "COPD.status","BRONC.status",  "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status",   
             "CANCER.status", "IMMUNO.status", "immunoRx")

spec14 =   c("age_cat", "sex", "bmi_cat3", "smoke_cat4",  "educ_cat2", "income_cat", "drinking",
             "COPD.status","BRONC.status",  "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status",   
             "CANCER.status", "IMMUNO.status", "immunoRx")

spec15 =  c("age_cat", "sex", "bmi_cat3", "smoke_cat4",  "educ_cat2")

 
spec00 =  c("age_cat", "sex")

# ==============================================================================
# TableOne 
# ==============================================================================

addTableOneVar = c("age", "sex", "bmi", "smoking",  "drinking", "education", "income_cat2" ,
                   "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status",
                   "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",
                   "CANCER.status", "IMMUNO.status", "immunoRx")
addTableOneVarCat = c("smoking",  "drinking", "education", "income_cat2",  "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status",
                      "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",
                      "CANCER.status", "IMMUNO.status", "immunoRx")
