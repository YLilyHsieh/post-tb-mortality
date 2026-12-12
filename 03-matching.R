source("02-match_helper.R")

dir_BLdata     = file.path(dir_data, "02-Baseline/BL4matching/")
dir_BLdata_mth = file.path(dir_data, "02-Baseline/BL4matching_mth/")

dat_tb = read_csv(file.path(dir_data, "H_CDC_TB_2006_2019_mj_clean.csv"))
dat_tb2 = dat_tb %>% mutate(diag_ym = paste0(diag_yr, diag_mth))

# ==============================================================================
# Useful functions
# ==============================================================================

# set up matching data ---------------------------------------------------------
getRiskSetDF_month = function(matchMth, incomeLag){
  
  
  lag = str_pad(incomeLag, 3, pad = "0")
  matchMth = as.numeric(matchMth)
  matchYr  = as.numeric(substr(matchMth, 1, 4))
  t_0.mth = matchMth + 100 # time zero: one year after the match month

  # cohort at matchMonth
  RS = read.csv(paste0(dir_BLdata_mth, "BLmj_enrol",lag,"m_DxRx_",matchMth,".csv")) %>% dplyr::select(-c(TBever, TBever.date))
  
  # correct TB info
  RS = left_join(RS, dat_tb2[, c("uniqueID", "diag_ym", "diag_date")], by = "uniqueID") %>%
    mutate(diag_ym = as.numeric(diag_ym)) %>% 
    mutate(death.date = as.Date(deathdate, format = c("%Y-%m-%d"))) %>% dplyr::select(-deathdate) %>%
    rename(., TBever.date = diag_date) %>%
    rename(., TBever.mth = diag_ym) %>%
    mutate(TBever = case_when(!is.na(TBever.mth) ~ 1,
                              TRUE ~ 0)) %>%
    relocate(TBever, .after = income) %>%
    relocate(TBever.date, .after = TBever) %>%
    relocate(TBever.mth, .after = TBever.date) %>%
    mutate(match.mth = format(TBever.date - 365.25, "%Y%m"),
           match.mth = as.numeric(as.character(match.mth)))
  
  # drop TB cases that were dead before diagnosis
  RS = RS[(which(RS$TBever.date < RS$death.date | is.na(RS$TBever.date < RS$death.date))),]
  
  # for those who did not have TB/ did not die prior to the end of fu, 
  #     set TB dx date to some date that is arbitrarily far out into the future 
  RS = RS %>% mutate(TBever.mth = case_when(is.na(TBever.mth) ~ 222212,
                                             TRUE ~ TBever.mth),
                     death.date = case_when(is.na(death.date) ~ as.Date("2222-12-31", format = c("%Y-%m-%d")),
                                            TRUE ~ death.date)) 

  # apply eligibility criteria
  RS = RS[RS$TBever.mth >= t_0.mth,] # exclude those with TB prior to time zero (exclusion criteria)
   
  # assign exposure indicator
  RS = RS %>% mutate(t_ind = case_when(match.mth == matchMth ~ 1, TRUE ~ 0)) 
  # if sum(RS$t_ind) < 1, all TB cases for this match month have match_yr before their first MJ visit
  
  # exclude potential controls who died before any of the possible diag_date 
  #    these should all be controls because those who died on or before t_ind 
  # extract unique diag_dates
  diagdates = RS %>% filter(t_ind == 1) %>% pull(unique(TBever.date))
  
  RS$excl = lapply(1:nrow(RS), function(x) ifelse( sum(diagdates >= RS$death.date[x]) > 0, 1, 0)) %>% unlist()
  # exclude any potential controls who died before any of the possible diag_date
  RS = RS %>% filter(! (t_ind == 0 & excl == 1 ))

  # recode variables for matching
  RS = RS %>% mutate(age = matchYr - birthyr,
                      matchWave = matchMth,
                      bmi_cat2 = case_when(bmi <= 18.5 ~ "underwght",
                                           bmi > 18.5 & bmi <= 24 ~ "normal",
                                           bmi > 24   & bmi <= 27 ~ "overweight",
                                           bmi > 27 ~ "obesity",
                                           TRUE ~ NA),
                      bmi_cat3 = case_when(bmi <= 18.5 ~ "underwght",
                                          bmi > 18.5 & bmi <= 24 ~ "normal",
                                          bmi > 24 ~ "overwghtobes",
                                          TRUE ~ NA),
                      income_cat = case_when(income <= 21000 ~ 1,
                                             income > 21000 & income <= 33300 ~ 2,
                                             income > 33300 & income <= 53000 ~ 3,
                                             income > 53000 ~ 4, 
                                             TRUE ~ NA),
                      income_cat2 = case_when(income <= 16500 ~ 1,
                                            income > 16500 & income <= 21000 ~ 2,
                                            income > 21000 & income <= 26400 ~ 3,
                                            income > 26400 & income <= 33300 ~ 4,
                                            income > 33300 & income <= 42000 ~ 5,
                                            income > 42000 & income <= 53000 ~ 6,
                                            income > 53000 ~ 7, 
                                            TRUE ~ NA),
                      educ_cat2 = case_when(education %in% c(1:2) ~ 1,
                                            education %in% c(3:4) ~ 3,
                                            education %in% c(5:6) ~ 5,
                                            TRUE ~ NA),
                      age_cat = case_when(age <= 15 ~ 1,
                                          age > 15 & age <= 25 ~ 2,
                                          age > 25 & age <= 35 ~ 3,
                                          age > 35 & age <= 45 ~ 4,
                                          age > 45 & age <= 55 ~ 5,
                                          age > 55 & age <= 65 ~ 6,
                                          age > 65 & age <= 75 ~ 7,
                                          age > 75 ~ 8,
                                          TRUE ~ NA),
                      smoke_cat2 = case_when(smoking %in% c(2:5) ~ 2,
                                             TRUE ~ smoking),
                      smoke_cat3 = case_when(smoking %in% c(2:5) ~ 2,
                                             smoking %in% c(6:8) ~ 6,
                                             smoking %in% c(9:11) ~ 9,
                                             TRUE ~ smoking),
                      smoke_cat4 = case_when(smoking %in% c(2:5) ~ 2,
                                             smoking %in% c(6:8) ~ 6,
                                             smoking %in% c(9:11) ~ 9,
                                             smoking %in% c(12:14) ~ 12,
                                             smoking %in% c(15:17) ~ 15,
                                             TRUE ~ smoking),
                      smoking    = as.factor(smoking),
                      drinking   = as.factor(drinking),
                      education  = as.factor(education),
                      bmi_cat    = as.factor(bmi_cat),
                      bmi_cat2   = as.factor(bmi_cat2),
                      bmi_cat3   = as.factor(bmi_cat3),
                      income_cat = as.factor(income_cat),
                      income_cat2 = as.factor(income_cat2),
                      educ_cat2  = as.factor(educ_cat2),
                      age_cat    = as.factor(age_cat),
                      smoke_cat2 = as.factor(smoke_cat2),
                      smoke_cat3 = as.factor(smoke_cat3),
                      smoke_cat4 = as.factor(smoke_cat4)
  ) %>% arrange(desc(t_ind))
  
  return(RS)
  
}


# ==============================================================================
# Matching - byMonth
# ==============================================================================

runmatch_exact_month = function(exact_spec, matchMth, incomeLag, dirName){

  print(paste0("Matching starts: ", matchMth))

  dat = getRiskSetDF_month(matchMth, incomeLag)
  # subset to complete cases
  dat = dat %>% filter_at(.vars = exact_spec, all_vars(complete.cases(.)))

  e = errorCondition("No exact matches were found")

  if(sum(dat$t_ind) == 0) {

    m.out = paste0("No analyzable exposed cases in this matchWave.")

  } else {

    possibleError = tryCatch(
      matchit(as.formula(paste("t_ind ~", paste(exact_spec, collapse = "+" ))),
              data = dat, method = "exact", time = time),
      error = function(e) e
    )


    if (length(class(possibleError)) == 1){
      if(class(possibleError) == 'matchit'){
        m.out = matchit(as.formula(paste("t_ind ~", paste(exact_spec, collapse = "+" ))),
                        data = dat, method = "exact", time = time)
      }
    } else {
      if (possibleError$message == "No exact matches were found."){
        m.out = paste0("No exact matches were found.")
      } else {
        m.out = paste0("Some other errors.")
      }
    }
  }

  saveRDS(m.out, paste0(dir_matched,"byMonth/",dirName,"/out_",matchMth,".RDS"))

  return(m.out)
}

runmatch_exact_month_t2c = function(exact_spec, matchMth, incomeLag, dirName, ratio){
  
  print(paste0("Matching starts: ", matchMth))
  
  dat = getRiskSetDF_month(matchMth, incomeLag)
  # subset to complete cases
  dat = dat %>% filter_at(.vars = exact_spec, all_vars(complete.cases(.)))
  
  e = errorCondition("No exact matches were found")
  
  if(sum(dat$t_ind) == 0) {
    
    m.out = paste0("No analyzable exposed cases in this matchWave.")
    
  } else {
    
    possibleError = tryCatch(
      matchit(as.formula(paste("t_ind ~", paste(exact_spec, collapse = "+" ))),
              data = dat, method = "nearest", distance = "mahalanobis", exact = exact_spec, time = time,
              ratio = ratio ),
      error = function(e) e
    )
    
    
    if (length(class(possibleError)) == 1){
      if(class(possibleError) == 'matchit'){
        m.out = matchit(as.formula(paste("t_ind ~", paste(exact_spec, collapse = "+" ))),
                        data = dat, method = "nearest", distance = "mahalanobis", exact = exact_spec, time = time,
                        ratio = ratio )
      }
    } else {
      if (possibleError$message == "No exact matches were found."){
        m.out = paste0("No exact matches were found.")
      } else {
        m.out = paste0("Some other errors.")
      }
    }
  }
  
  saveRDS(m.out, paste0(dir_matched,"byMonth/",dirName,"/out_",matchMth,"_1to", ratio,".RDS"))
  
  return(m.out)
}

runmatch_mahal_month_t2c = function(exact_spec, matchMth, incomeLag, dirName, ratio){
  
  print(paste0("Matching starts: ", matchMth))
  
  dat = getRiskSetDF_month(matchMth, incomeLag)
  # subset to complete cases
  dat = dat %>% filter_at(.vars = exact_spec, all_vars(complete.cases(.)))
  
  e = errorCondition("No exact matches were found")
  
  if(sum(dat$t_ind) == 0) {
    
    m.out = paste0("No analyzable exposed cases in this matchWave.")
    
  } else {
    
    possibleError = tryCatch(
      matchit(as.formula(paste("t_ind ~", paste(exact_spec, collapse = "+" ))),
              data = dat, method = "nearest", distance = "mahalanobis", time = time,
              ratio = ratio ),
      error = function(e) e
    )
    
    
    if (length(class(possibleError)) == 1){
      if(class(possibleError) == 'matchit'){
        m.out = matchit(as.formula(paste("t_ind ~", paste(exact_spec, collapse = "+" ))),
                        data = dat, method = "nearest", distance = "mahalanobis", time = time,
                        ratio = ratio )
      }
    } else {
      if (possibleError$message == "No exact matches were found."){
        m.out = paste0("No exact matches were found.")
      } else {
        m.out = paste0("Some other errors.")
      }
    }
  }
  
  saveRDS(m.out, paste0(dir_matched,"byMonth/",dirName,"/out_",matchMth,"_1to", ratio,".RDS"))
  
  return(m.out)
}

# check files ------------------------------------------------------------------
matchedfiles = list.files(paste0(dir_matched,"/byMonth/exact13"))
matcheddates = as.character(sapply(matchedfiles, function(x) substr(x, 5, 10)))
no_output = matchMths[!(matchMths %in% matcheddates)]
length(no_output)


# match01 ----------------------------------------------------------------------
# coarsen smoking
library(future.apply)
plan(multisession(workers = 11))

spec01 =  c("age_cat", "sex", "bmi_cat2", "smoke_cat3", "drinking", "education", "income_cat" ,
            "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status",
            "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",
            "CANCER.status", "IMMUNO.status", "immunoRx")

t0_full = Sys.time()
full.out = future_lapply(matchMths, function(x) runmatch_exact_month(exact_spec = spec01, matchMth = x, incomeLag = 12, dirName = "exact01"), future.seed = NULL)
t_full = Sys.time() - t0_full ; print(t_full)

rm(full.out)

# match02 ----------------------------------------------------------------------
# leave out drinking
library(future.apply)
plan(multisession(workers = 11))

spec02 =  c("age_cat", "sex", "bmi_cat2", "smoke_cat3",  "education", "income_cat" ,
            "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status",
            "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",
            "CANCER.status", "IMMUNO.status", "immunoRx")
full.out = future_lapply(matchMths[1:2], function(x) runmatch_exact_month(exact_spec = spec02, matchMth = x, incomeLag = 12, dirName = "exact02"), future.seed = NULL)

rm(full.out)

# match03 ----------------------------------------------------------------------
# leave out drinking and income
library(future.apply)
plan(multisession(workers = 11))

spec03 =   c("age_cat", "sex", "bmi_cat2", "smoke_cat3",  "education", 
             "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")
full.out = future_lapply(matchMths, function(x) runmatch_exact_month(exact_spec = spec03, matchMth = x, incomeLag = 12, dirName = "exact03"), future.seed = NULL)
rm(full.out)

# match04 ----------------------------------------------------------------------
# leave out all sociobehavioral factors
library(future.apply)
plan(multisession(workers = 11))

spec04 =   c("age_cat", "sex", "bmi_cat2",  
             "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")
full.out = future_lapply(matchMths, function(x) runmatch_exact_month(exact_spec = spec04, matchMth = x, incomeLag = 12, dirName = "exact04"), future.seed = NULL)
rm(full.out)




# ==============================================================================
# limit the number of controls
# ==============================================================================

# match02 ----------------------------------------------------------------------
# leave out drinking
library(future.apply)
plan(multisession(workers = 11))

spec02 =  c("age_cat", "sex", "bmi_cat2", "smoke_cat3",  "education", "income_cat" ,
            "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status",
            "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",
            "CANCER.status", "IMMUNO.status", "immunoRx")
full.out = future_lapply(matchMths, function(x) runmatch_exact_month_t2c(exact_spec = spec02, matchMth = x, incomeLag = 12, dirName = "exact02", ratio = 5), future.seed = NULL)

rm(full.out)

# match03 ----------------------------------------------------------------------
# leave out drinking and income
library(future.apply)
plan(multisession(workers = 11))

spec03 =   c("age_cat", "sex", "bmi_cat2", "smoke_cat3",  "education", 
             "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")
full.out = future_lapply(matchMths, function(x) runmatch_exact_month_t2c(exact_spec = spec03, matchMth = x, incomeLag = 12, dirName = "exact03", ratio = 5), future.seed = NULL)
rm(full.out)

# match04 ----------------------------------------------------------------------
# leave out all sociobehavioral factors
library(future.apply)
plan(multisession(workers = 11))

spec04 =   c("age_cat", "sex", "bmi_cat2",  
             "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")
full.out = future_lapply(matchMths, function(x) runmatch_exact_month_t2c(exact_spec = spec04, matchMth = x, incomeLag = 12, dirName = "exact04", ratio = 5), future.seed = NULL)
rm(full.out)


# match05 1:5 ------------------------------------------------------------------
# leave out drinking and income and further coarsen smoking (match03 but coarsened smoking)
library(future.apply)
plan(multisession(workers = 11))

spec05 =   c("age_cat", "sex", "bmi_cat2", "smoke_cat4",  "education", 
             "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")
full.out = future_lapply(matchMths, function(x) runmatch_exact_month_t2c(exact_spec = spec05, matchMth = x, incomeLag = 12, dirName = "exact05", ratio = 5), future.seed = NULL)
rm(full.out)

# match05 1:3 ------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 10))

spec05 =   c("age_cat", "sex", "bmi_cat2", "smoke_cat4",  "education", 
             "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")
full.out = future_lapply(matchMths, function(x) runmatch_exact_month_t2c(exact_spec = spec05, matchMth = x, incomeLag = 12, dirName = "exact05", ratio = 3), future.seed = NULL)
rm(full.out)

# match06 1:3 ------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 11))

spec06 =   c("age_cat", "sex", "bmi_cat2", "smoke_cat4",  "educ_cat2", 
             "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")
full.out = future_lapply(matchMths, function(x) runmatch_exact_month_t2c(exact_spec = spec06, matchMth = x, incomeLag = 12, dirName = "exact06", ratio = 3), future.seed = NULL)
rm(full.out)

# match06 1:5 ------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 11))

spec06 =   c("age_cat", "sex", "bmi_cat2", "smoke_cat4",  "educ_cat2", 
             "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")
full.out = future_lapply(matchMths, function(x) runmatch_exact_month_t2c(exact_spec = spec06, matchMth = x, incomeLag = 12, dirName = "exact06", ratio = 5), future.seed = NULL)
rm(full.out)

# match07 1:3 ------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 11))

spec07 =   c("age_cat", "sex", "bmi_cat", "smoke_cat4",  "educ_cat2", 
             "COPD.status","BRONC.status",  "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")
full.out = future_lapply(matchMths, function(x) runmatch_exact_month_t2c(exact_spec = spec07, matchMth = x, incomeLag = 12, dirName = "exact07", ratio = 3), future.seed = NULL)
 

# match08 1:3 ------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 10))

spec08 =   c("age_cat", "sex", "bmi_cat",   
             "COPD.status","BRONC.status",  "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")
full.out = future_lapply(matchMths, function(x) runmatch_exact_month_t2c(exact_spec = spec08, matchMth = x, incomeLag = 12, dirName = "exact08", ratio = 3), future.seed = NULL)

# match09 1:3  -----------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 10))

spec09 =   c("age_cat", "sex", "bmi_cat2",   
             "COPD.status","BRONC.status",  "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", 
             "CANCER.status", "IMMUNO.status", "immunoRx")
full.out = future_lapply(no_output, function(x) runmatch_exact_month_t2c(exact_spec = spec09, matchMth = x, incomeLag = 12, dirName = "exact09", ratio = 3), future.seed = NULL)


# match10 1:3 ------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 10))

spec10 =   c("age_cat", "sex", "bmi_cat2", "smoke_cat4",  "educ_cat2", 
             "COPD.status","BRONC.status",  "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status",   
             "CANCER.status", "IMMUNO.status", "immunoRx")
full.out = future_lapply(no_output, function(x) runmatch_exact_month_t2c(exact_spec = spec10, matchMth = x, incomeLag = 12, dirName = "exact10", ratio = 3), future.seed = NULL)


# match11 1:3 ------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 10))

spec11 =   c("age_cat", "sex", "bmi_cat2", "smoke_cat4",  "educ_cat2", "income_cat", "drinking",
             "COPD.status","BRONC.status",  "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status",   
             "CANCER.status", "IMMUNO.status", "immunoRx")
rerunstart = Sys.time()
full.out = future_lapply(matchMths, function(x) runmatch_exact_month_t2c(exact_spec = spec11, matchMth = x, incomeLag = 12, dirName = "exact11", ratio = 3), future.seed = NULL)
rerunend = Sys.time()
rerunend - rerunstart



# match13 1:3 ------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 10))

spec13 =   c("age_cat", "sex", "bmi_cat3", "smoke_cat4",  "educ_cat2", 
             "COPD.status","BRONC.status",  "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status",   
             "CANCER.status", "IMMUNO.status", "immunoRx")
full.out = future_lapply(matchMths, function(x) runmatch_exact_month_t2c(exact_spec = spec13, matchMth = x, incomeLag = 12, dirName = "exact13", ratio = 3), future.seed = NULL)
 
rm(full.out)

m.dat13_full = mergeMatchedData_mth("exact13", matchMths, drop.unmatched = F, nearest = T, ratio = 3, fullmatch = F)
tract_timestart = Sys.time()
baltab = bal.tab(as.formula(paste("t_ind ~", paste(spec13, collapse = "+" ))), 
                 data = m.dat13_full, un = T, s.d.denom = "treated",
                 stats = c("m", "v", "ks"), weights = m.dat13_full$weights) 
tract_timeend = Sys.time()
saveRDS(baltab, paste0(dir_matched,"/byMonth/mth_exact13_1to3_baltab.RDS"))

rm(m.dat13_full)

m.dat13_matched = mergeMatchedData_mth("exact13", matchMths, drop.unmatched = T, nearest = T, ratio = 3, fullmatch = T)

gc()

# match12 1:3  -----------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 10))

spec12 =   c("age_cat", "sex", "bmi_cat3",   
             "COPD.status","BRONC.status",  "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", 
             "CANCER.status", "IMMUNO.status", "immunoRx")
full.out = future_lapply(matchMths, function(x) runmatch_exact_month_t2c(exact_spec = spec12, matchMth = x, incomeLag = 12, dirName = "exact12", ratio = 3), future.seed = NULL)

rm(full.out)

m.dat12_full = mergeMatchedData_mth("exact12", matchMths, drop.unmatched = F, nearest = T, ratio = 3, fullmatch = F)
baltab = bal.tab(as.formula(paste("t_ind ~", paste(spec12, collapse = "+" ))), 
                 data = m.dat12_full, un = T, s.d.denom = "treated",
                 stats = c("m", "v", "ks"), weights = m.dat12_full$weights) 
saveRDS(baltab, paste0(dir_matched,"/byMonth/mth_exact12_1to3_baltab.RDS"))

rm(m.dat12_full)

m.dat12_matched = mergeMatchedData_mth("exact12", matchMths, drop.unmatched = T, nearest = T, ratio = 3, fullmatch = T)

gc()

# match14 1:3 ------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 10))

spec14 =   c("age_cat", "sex", "bmi_cat3", "smoke_cat4",  "educ_cat2", "income_cat", "drinking",
             "COPD.status","BRONC.status",  "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status",   
             "CANCER.status", "IMMUNO.status", "immunoRx")
rerunstart = Sys.time()
full.out = future_lapply(matchMths, function(x) runmatch_exact_month_t2c(exact_spec = spec14, matchMth = x, incomeLag = 12, dirName = "exact14", ratio = 3), future.seed = NULL)
rerunend = Sys.time()
rerunend - rerunstart

rm(full.out)

m.dat14_full = mergeMatchedData_mth("exact14", matchMths, drop.unmatched = F, nearest = T, ratio = 3, fullmatch = F)
baltab = bal.tab(as.formula(paste("t_ind ~", paste(spec14, collapse = "+" ))), 
                 data = m.dat14_full, un = T, s.d.denom = "treated",
                 stats = c("m", "v", "ks"), weights = m.dat14_full$weights) 
saveRDS(baltab, paste0(dir_matched,"/byMonth/mth_exact14_1to3_baltab.RDS"))

rm(m.dat14_full)

m.dat14_matched = mergeMatchedData_mth("exact14", matchMths, drop.unmatched = T, nearest = T, ratio = 3, fullmatch = T)

gc()

# match15 1:3 ------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 10))

spec15 =  c("age_cat", "sex", "bmi_cat3", "smoke_cat4",  "educ_cat2")
rerunstart = Sys.time()
full.out = future_lapply(matchMths, function(x) runmatch_exact_month_t2c(exact_spec = spec15, matchMth = x, incomeLag = 12, dirName = "exact15", ratio = 3), future.seed = NULL)
rerunend = Sys.time()
rerunend - rerunstart

m.dat15_full = mergeMatchedData_mth("exact15", matchMths, drop.unmatched = F, nearest = T, ratio = 3, fullmatch = F)
baltab = bal.tab(as.formula(paste("t_ind ~", paste(spec15, collapse = "+" ))), 
                 data = m.dat15_full, un = T, s.d.denom = "treated",
                 stats = c("m", "v", "ks"), weights = m.dat15_full$weights) 
saveRDS(baltab, paste0(dir_matched,"/byMonth/mth_exact15_1to3_baltab.RDS"))

rm(m.dat15_full)

m.dat15_matched = mergeMatchedData_mth("exact15", matchMths, drop.unmatched = T, nearest = T, ratio = 3, fullmatch = T)

# match00 1:3 ------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 10))

spec00 =   c("age_cat", "sex")
rerunstart = Sys.time()
full.out = future_lapply(matchMths, function(x) runmatch_exact_month_t2c(exact_spec = spec00, matchMth = x, incomeLag = 12, dirName = "exact00", ratio = 3), future.seed = NULL)
rerunend = Sys.time()
rerunend - rerunstart

m.dat00_full = mergeMatchedData_mth("exact00", matchMths, drop.unmatched = F, nearest = T, ratio = 3, fullmatch = F)
baltab = bal.tab(as.formula(paste("t_ind ~", paste(spec00, collapse = "+" ))), 
                 data = m.dat00_full, un = T, s.d.denom = "treated",
                 stats = c("m", "v", "ks"), weights = m.dat00_full$weights) 
saveRDS(baltab, paste0(dir_matched,"/byMonth/mth_exact00_1to3_baltab.RDS"))

rm(m.dat00_full)

m.dat00_matched = mergeMatchedData_mth("exact00", matchMths, drop.unmatched = T, nearest = T, ratio = 3, fullmatch = T)

# ==============================================================================
# Match By Date
# ==============================================================================
getRiskSetDF = function(matchDate, incomeLag){
  
  lag = str_pad(incomeLag, 3, pad = "0")
  date = format(matchDate, format = "%Y%m%d")
  matchYr = as.numeric(format(matchDate, "%Y"))
  t_0 = matchDate + 365.25
  
  # cohort at matchDate
  RS = read.csv(paste0(dir_BLdata, "BLmj_enrol",lag,"m_DxRx_",date,".csv")) %>% dplyr::select(-c(TBever, TBever.date))
  
  # correct TB info
  RS = left_join(RS, dat_tb[, c("uniqueID", "diag_date")], by = "uniqueID") %>%
    mutate(diag_date = as.Date(diag_date, format = "%Y-%m-%d")) %>% 
    mutate(TBever = case_when(!is.na(diag_date) ~ 1,
                              TRUE ~ 0)) %>%
    rename(., TBever.date = diag_date) %>%
    relocate(TBever, .after = income) %>%
    relocate(TBever.date, .after = TBever)
  
  RS = RS %>% mutate(TBever.date = case_when(is.na(TBever.date) ~ as.Date("2222-12-31", format = c("%Y-%m-%d")),
                                             TRUE ~ as.Date(TBever.date, format = c("%Y-%m-%d"))),
                     death.date = case_when(is.na(deathdate) ~ as.Date("2222-12-31", format = c("%Y-%m-%d")),
                                            TRUE ~ as.Date(deathdate, format = c("%Y-%m-%d")))) %>% dplyr::select(-c(deathdate))
  # for those who did not have TB/ did not die prior to the end of fu, 
  #     set TB dx date to some date that is arbitrarily far out into the future 
  
  # apply eligibility criteria
  RS = RS[RS$tstop >= matchYr,] # those who died prior to matchDate aren't at risk
  RS = RS[RS$TBever.date >= t_0,] # exclude those with TB prior to time zero (exclusion criteria)
  # for comorbid, we will also exclude those who had the outcome prior to time zero
  
  
  
  # assign exposure indicator
  RS = RS %>% mutate(t_ind = case_when(TBever.date == t_0 ~ 1, TRUE ~ 0)) 
  # this should yield the same result as case_when(ID %in% pseudo_pt_list.date[[as.character(matchDate)]] ~ 1, TRUE ~ 0)
  # if sum(RS$t_ind) < 1 then for all the TB cases with that matchDate, match_yr < their first visit at MJ.
  
  # recode variables for matching
  RS2 = RS %>% mutate(age = matchYr - birthyr,
                      matchWave = matchDate,
                      income_cat = case_when(income <= 16500 ~ 1,
                                             income > 16500 & income <= 21000 ~ 2,
                                             income > 21000 & income <= 26400 ~ 3,
                                             income > 26400 & income <= 33300 ~ 4,
                                             income > 33300 & income <= 42000 ~ 5,
                                             income > 42000 & income <= 53000 ~ 6,
                                             income > 53000 ~ 7, 
                                             TRUE ~ NA),
                      educ_cat2 = case_when(education %in% c(1:2) ~ 1,
                                            education %in% c(3:4) ~ 3,
                                            education %in% c(5:6) ~ 5,
                                            TRUE ~ NA),
                      age_cat = case_when(age <= 15 ~ 1,
                                          age > 15 & age <= 25 ~ 2,
                                          age > 25 & age <= 35 ~ 3,
                                          age > 35 & age <= 45 ~ 4,
                                          age > 45 & age <= 55 ~ 5,
                                          age > 55 & age <= 65 ~ 6,
                                          age > 65 & age <= 75 ~ 7,
                                          age > 75 ~ 8,
                                          TRUE ~ NA),
                      age_cat2 = case_when(age <= 15 ~ 1,
                                           age > 15 & age <= 20 ~ 2,
                                           age > 20 & age <= 25 ~ 3,
                                           age > 25 & age <= 30 ~ 4,
                                           age > 30 & age <= 35 ~ 5,
                                           age > 35 & age <= 40 ~ 6,
                                           age > 40 & age <= 45 ~ 7,
                                           age > 45 & age <= 50 ~ 8,
                                           age > 50 & age <= 55 ~ 9,
                                           age > 55 & age <= 60 ~ 10,
                                           age > 60 & age <= 65 ~ 11,
                                           age > 65 & age <= 70 ~ 12,
                                           age > 70 & age <= 75 ~ 13,
                                           age > 75 ~ 14,
                                           TRUE ~ NA),
                      smoke_cat2 = case_when(smoking %in% c(2:5) ~ 2,
                                             TRUE ~ smoking),
                      smoke_cat3 = case_when(smoking %in% c(2:5) ~ 2,
                                             smoking %in% c(6:8) ~ 6,
                                             smoking %in% c(9:11) ~ 9,
                                             TRUE ~ smoking),
                      smoke_cat4 = case_when(smoking %in% c(2:5) ~ 1,
                                             smoking %in% c(6:8) ~ 6,
                                             smoking %in% c(9:11) ~ 9,
                                             smoking %in% c(12:14) ~ 12,
                                             smoking %in% c(15:17) ~ 15,
                                             TRUE ~ smoking),
                      smoking    = as.factor(smoking),
                      drinking   = as.factor(drinking),
                      education  = as.factor(education),
                      educ_cat2  = as.factor(educ_cat2),
                      bmi_cat   = as.factor(bmi_cat),
                      income_cat = as.factor(income_cat),
                      age_cat    = as.factor(age_cat),
                      age_cat2   = as.factor(age_cat2),
                      smoke_cat2 = as.factor(smoke_cat2),
                      smoke_cat3 = as.factor(smoke_cat3),
                      smoke_cat4 = as.factor(smoke_cat4)
  ) %>% arrange(desc(t_ind))
  
  return(RS2)
} 
 

runmatch_exact = function(exact_spec, matchDate, incomeLag, dirName){
  
  print(paste0("Matching starts: ", matchDate))
  
  date = format(matchDate, format = "%Y%m%d")
  
  dat = getRiskSetDF(matchDate, incomeLag)
  
  # subset to complete cases
  dat = dat %>% filter_at(.vars = exact_spec, all_vars(complete.cases(.)))
  
  e = errorCondition("No exact matches were found")
  
  if(sum(dat$t_ind) == 0) {
    
    m.out = paste0("No analyzable exposed cases in this matchWave.")
    
  } else {
    
    possibleError = tryCatch(
      matchit(as.formula(paste("t_ind ~", paste(exact_spec, collapse = "+" ))), 
              data = dat, method = "exact", time = time),
      error = function(e) e
    )
    
    
    if (length(class(possibleError)) == 1){
      if(class(possibleError) == 'matchit'){
        m.out = matchit(as.formula(paste("t_ind ~", paste(exact_spec, collapse = "+" ))), 
                        data = dat, method = "exact", time = time)
      }
    } else {
      if (possibleError$message == "No exact matches were found."){
        m.out = paste0("No exact matches were found.")
      } else {
        m.out = paste0("Some other errors.")
      }
    }
  }
  
  
  saveRDS(m.out, paste0(dir_matched,"byDate/", dirName,"/out_",date,".RDS"))
  
  return(m.out)
}



# check files ------------------------------------------------------------------
matchedfiles = list.files(paste0(dir_matched,"/byDate/exact10"))
matcheddates = as.character(sapply(matchedfiles, function(x) substr(x, 5, 12)))
alldates = as.character(format(matchDates, "%Y%m%d"))
no_output = matchDates[!(alldates %in% matcheddates)]
length(no_output)


# match02 ----------------------------------------------------------------------
# leave out drinking
library(future.apply)
plan(multisession(workers = 11))

spec02 =  c("age_cat", "sex", "bmi_cat2", "smoke_cat3",  "education", "income_cat" ,
            "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status", 
            "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
            "CANCER.status", "IMMUNO.status", "immunoRx")
full.out = future_lapply(matchDates, function(x) runmatch_exact(exact_spec = spec02, matchDate  = x, incomeLag = 12, dirName = "exact02"), future.seed = NULL)

rm(full.out)

# match03 ----------------------------------------------------------------------
# leave out drinking and income
library(future.apply)
plan(multisession(workers = 11))

spec03 =   c("age_cat", "sex", "bmi_cat2", "smoke_cat3",  "education", 
             "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")

full.out = future_lapply(matchDates, function(x) runmatch_exact(exact_spec = spec03, matchDate  = x, incomeLag = 12, dirName = "exact03"), future.seed = NULL)

rm(full.out)

# match04 ----------------------------------------------------------------------
# leave out all sociobehavioral factors
library(future.apply)
plan(multisession(workers = 11))

spec04 =   c("age_cat", "sex", "bmi_cat2",  
             "COPD.status","BRONC.status", "FIBRO.status", "LUNGC.status", 
             "CVD.status","HTN.status", "DM.status","CKD.status", "LIVER.status",  
             "CANCER.status", "IMMUNO.status", "immunoRx")

full.out = future_lapply(matchDates, function(x) runmatch_exact(exact_spec = spec04, matchDate  = x, incomeLag = 12, dirName = "exact04"), future.seed = NULL)

rm(full.out)