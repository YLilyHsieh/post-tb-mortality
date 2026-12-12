# ==============================================================================
# This files contains helper functions that run the matching algorithm.

# Key components:
# (1) a function to extract info from the counting process data on MJ covariates
# (2) a function to extract info from the NHI enrollment files 
# (3) a function to extract info from the first diagnoses data
# (4) a function to combine all the info for each risk set
# ==============================================================================

source("00-libraries.R")
source("00-helper.R")
source("02-match_helper.R")

# ==============================================================================
# MJ covariates
# ==============================================================================

mjCPF = read.csv(file.path(dir_data, "mjCPF_clean_v2.csv"))

#  extract info from the counting process data on MJ covariates for each match
getBLcovariates = function(CPFdata, match_yr, tol = NULL){
  # tol = tolerance. How far back of information do we want to allow carrying forward to be the baseline value. 
  # if is.null(tol), we are essentially using the most recent data to be the baseline value, regardless how much the lag time is.
  # essentially, the most forgiving case
  
  print(paste0("Currently processing Match Year.", match_yr, "."))
  
  cpf_riskset = CPFdata %>% group_by(uniqueID) %>% 
    filter(match_yr >= min(tstart)) %>% 
    filter(tstart == max(tstart[which(tstart <= match_yr)])) 
  
  
  if (is.null(tol)){
    
    write.csv(cpf_riskset, file.path(dir_data, paste0("02-Baseline/BaselineMJ/BLmj_",match_yr,".csv")), row.names = F)
    
  } else if (match_yr - min(cpf_riskset$tstart) <= tol) {
    
    write.csv(cpf_riskset, file.path(dir_data, paste0("02-Baseline/BaselineMJ_tol",tol,"/BLmj_tol",tol,"_",match_yr,".csv")), row.names = F)
    
  } else {  # set observations to NA if too obsolete 
    
    flag0 = cpf_riskset %>% filter((match_yr - tstart) <= tol)
    flag1 = cpf_riskset %>% filter((match_yr - tstart) >  tol) %>% mutate(bmi = NA, bmi_cat = NA, smoking = NA)
    cpf_riskset = rbind(flag0, flag1)
    
    write.csv(cpf_riskset, file.path(dir_data, paste0("02-Baseline/BaselineMJ_tol",tol,"/BLmj_tol",tol,"_",match_yr,".csv")), row.names = F)
  }
  
  print(paste0("Match Year", match_yr, " Done!"))
  return(cpf_riskset)
}


# ==============================================================================
# NHI income level
# ==============================================================================

# use this function to append income level to MJbaseline
get_income = function(id, enrolDF, matchMth_num){
  
  print(paste0("Processing ",matchMth_num,":  ", id))
  
  enrolDF2 = enrolDF[enrolDF$uniqueID == id,] %>% filter(yearmth <= matchMth)
  income = enrolDF2 %>% filter(yearmth == max(yearmth)) %>% pull(ID1_AMT) %>% unique()
  
  return(income)
}


append_income = function(matchMth, incomeLag){
  
  print(paste0("Start: ", matchMth))
  t0 = Sys.time()
  
  lag = str_pad(incomeLag, 3, pad = "0")
  yr = substr(matchMth, 1, 4)
  
  
  enrolDF = read.csv(file.path(dir_data, paste0("02-Baseline/BaselineEnrol/BLincome_",lag,"_",matchMth,".csv")))
  enrolDF$ID = substr(enrolDF$uniqueID, 1, (nchar(enrolDF$uniqueID)-4))
  enrolDF$yearmth = as.numeric(substr(enrolDF$yearmth, 1, 6)) # only the ordering of yearmth matters
  matchMth_num = as.numeric(matchMth)
  enrolDF$matchMth = matchMth_num
  
  
  dat_BLmj = read.csv(file.path(dir_data, paste0("02-Baseline/BaselineMJ/BLmj_",yr,".csv")))
  dat_BLmj0 = dat_BLmj %>% filter(!uniqueID %in% unique(enrolDF$uniqueID)) %>% mutate(ID1_AMT = NA)
  dat_BLmj1 = dat_BLmj %>% filter(uniqueID %in% unique(enrolDF$uniqueID))
  
  id.yesData = dat_BLmj %>% filter(uniqueID %in% unique(enrolDF$uniqueID)) %>% pull(unique(uniqueID))
  income = enrolDF %>% filter(uniqueID %in% id.yesData) %>% group_by(uniqueID) %>% filter(yearmth <= matchMth) %>% 
    filter(yearmth == max(yearmth)) %>% dplyr::select(uniqueID, ID1_AMT) %>% unique() 
  dat_BLmj1 = left_join(dat_BLmj1, income, by = "uniqueID")
  
  out = rbind(dat_BLmj1, dat_BLmj0)
  out = rename(out, income = ID1_AMT)
  
  
  write.csv(out, file.path(dir_data, paste0("02-Baseline/BaselineMJ/BLmj_enrol",lag,"_",matchMth,".csv")), row.names = F)
  
  print(Sys.time() - t0)
  return(out)
  
}

path = file.path(dir_data, "02-Baseline/BaselineMJ")
filenames = list.files(path)
processed = as.numeric(substr(filenames, 15,20))
unprocessed = matchMths[which(!matchMths %in% processed)]

t_start_income = Sys.time()
full = future_lapply(unprocessed[c(1:length(unprocessed))], function(x) append_income(matchMth = x, incomeLag = 12))
t_get_income = Sys.time() - t_start_income


# ==============================================================================
# Disease Diagnoses
# ==============================================================================

masterDx = read.csv(file.path(dir_data, "01-Health/Incident/firstDx_master.csv"))  

append_dx = function(matchDate, masterDx, BLframe_mths){
  
  t0 = Sys.time()
  print(paste0("Processing: ", matchDate))
  
  # append disease Dx status 
  masterDx2 = masterDx %>% mutate(across(ends_with(".date"), function(x) as.Date(x, "%Y-%m-%d")),
                                  matchDate = matchDate) %>%
    mutate(COPD.status   = case_when(COPD.date   < matchDate ~ 1, TRUE ~ 0),
           BRONC.status  = case_when(BRONC.date  < matchDate ~ 1, TRUE ~ 0),
           FIBRO.status  = case_when(FIBRO.date  < matchDate ~ 1, TRUE ~ 0),
           ASPRG.status  = case_when(ASPRG.date  < matchDate ~ 1, TRUE ~ 0),
           NMI.status    = case_when(NMI.date    < matchDate ~ 1, TRUE ~ 0),
           PHTN.status   = case_when(PHTN.date   < matchDate ~ 1, TRUE ~ 0),
           LUNGC.status  = case_when(LUNGC.date  < matchDate ~ 1, TRUE ~ 0),
           CVD.status    = case_when(CVD.date    < matchDate ~ 1, TRUE ~ 0),
           HTN.status    = case_when(HTN.date    < matchDate ~ 1, TRUE ~ 0),
           DM.status     = case_when(DM.date     < matchDate ~ 1, TRUE ~ 0),
           CKD.status    = case_when(CKD.date    < matchDate ~ 1, TRUE ~ 0),
           LIVER.status  = case_when(LIVER.date  < matchDate ~ 1, TRUE ~ 0),
           CANCER.status = case_when(CANCER.date < matchDate ~ 1, TRUE ~ 0),
           HIV.status    = case_when(HIV.date    < matchDate ~ 1, TRUE ~ 0),
           IMMUNO.status = case_when(IMMUNO.date < matchDate ~ 1, TRUE ~ 0))  %>% 
    dplyr::select(uniqueID, TBever, TBever.date, ends_with(".status"))
  
  matchMth = format(matchDate, format = "%Y%m")
  matchYr = format(matchDate, "%Y")
  lag_mths = str_pad(BLframe_mths, 3, pad = "0")
  lag_yrs = paste0(str_pad(ceiling(BLframe_mths/12), 2, pad = "0"), "y")
  
  
  dat_BLmj = read.csv(file.path(dir_data, paste0("02-Baseline/BaselineMJ/BLmj_enrol",lag_mths,"_",matchMth,".csv")))
  dat_BL = left_join(dat_BLmj, masterDx2, by = "uniqueID") 
  
  
  # append immuno Rx status 
  BLframe = c(matchDate - 365.25, matchDate)
  
  immunoRxDF = read.csv(file.path(dir_data, paste0("02-Baseline/BaselineImmunoRx/BLimmunoRx_",lag_yrs,"_",matchYr,".csv")))
  immunoRxDF = immunoRxDF %>% mutate(diagDate = as.Date(as.character(immunoRxDF$diagDate), format = "%Y%m%d")) %>% 
    filter(diagDate >= BLframe[1] & diagDate <= BLframe[2])
  
  dat_BL0 = dat_BL %>% filter(!uniqueID %in% unique(immunoRxDF$uniqueID)) %>% mutate(immunoRx = 0)
  dat_BL1 = dat_BL %>% filter(uniqueID %in% unique(immunoRxDF$uniqueID))
  
  
  id.yesData = dat_BL %>% filter(uniqueID %in% unique(immunoRxDF$uniqueID)) %>% pull(unique(uniqueID))
  immuno = immunoRxDF %>% filter(uniqueID %in% id.yesData) %>% group_by(uniqueID) %>% summarise(immunoRx = case_when(length(DRUG_NO) > 1 ~ 1,
                                                                                                         TRUE ~ 0))
  dat_BL1 = left_join(dat_BL1, immuno, by = "uniqueID")
  out = rbind(dat_BL0, dat_BL1)
  
  
  date = format(matchDate, format = "%Y%m%d")
  write.csv(out, file.path(dir_data, paste0("02-Baseline/BL4matching/BLmj_enrol",lag_mths,"m_DxRx_",date,".csv")), row.names = F)
  
  t1 = Sys.time() - t0
  print(paste0("Done: ", matchDate, ". Processing time: " , t1))
  
  return(out)
  
  gc()
  
}

path = file.path(dir_data, "02-Baseline/BL4matching")
filenames = list.files(path)
processed = as.numeric(substr(filenames, 21, 28))
matchDates_temp = paste0(str_sub(matchDates, 1, 4), str_sub(matchDates, 6,7), str_sub(matchDates, 9,10))
unprocessed = matchDates_temp[which(!matchDates_temp %in% processed)]
unprocessed2 = as.Date(unprocessed, format = "%Y%m%d")

full = future_lapply(unprocessed2, function(x) append_dx(x, masterDx, 12))
 
# monthly version of append_dx
append_dx_byMonth = function(matchMth, masterDx, BLframe_mths){
  
  t0 = Sys.time()
  print(paste0("Processing: ", matchMth))
  matchMth = as.numeric(matchMth)
  
  masterDx2 = masterDx %>% mutate(across(ends_with(".date"), function(x) as.Date(x, "%Y-%m-%d")),
                                  across(ends_with(".date"), function(x) as.numeric(format(x, "%Y%m"))),
                                  matchMth = matchMth) %>%
    mutate(COPD.status   = case_when(COPD.date   < matchMth ~ 1, TRUE ~ 0),
           BRONC.status  = case_when(BRONC.date  < matchMth ~ 1, TRUE ~ 0),
           FIBRO.status  = case_when(FIBRO.date  < matchMth ~ 1, TRUE ~ 0),
           ASPRG.status  = case_when(ASPRG.date  < matchMth ~ 1, TRUE ~ 0),
           NMI.status    = case_when(NMI.date    < matchMth ~ 1, TRUE ~ 0),
           PHTN.status   = case_when(PHTN.date   < matchMth ~ 1, TRUE ~ 0),
           LUNGC.status  = case_when(LUNGC.date  < matchMth ~ 1, TRUE ~ 0),
           CVD.status    = case_when(CVD.date    < matchMth ~ 1, TRUE ~ 0),
           HTN.status    = case_when(HTN.date    < matchMth ~ 1, TRUE ~ 0),
           DM.status     = case_when(DM.date     < matchMth ~ 1, TRUE ~ 0),
           CKD.status    = case_when(CKD.date    < matchMth ~ 1, TRUE ~ 0),
           LIVER.status  = case_when(LIVER.date  < matchMth ~ 1, TRUE ~ 0),
           CANCER.status = case_when(CANCER.date < matchMth ~ 1, TRUE ~ 0),
           HIV.status    = case_when(HIV.date    < matchMth ~ 1, TRUE ~ 0),
           IMMUNO.status = case_when(IMMUNO.date < matchMth ~ 1, TRUE ~ 0))  %>% 
    dplyr::select(uniqueID, TBever, TBever.date, ends_with(".status"))
  
   
  matchYr = substr(matchMth, 1, 4)
  lag_mths = str_pad(BLframe_mths, 3, pad = "0")
  lag_yrs = paste0(str_pad(ceiling(BLframe_mths/12), 2, pad = "0"), "y")
  
  
  dat_BLmj = read.csv(file.path(dir_data, paste0("02-Baseline/BaselineMJ/BLmj_enrol",lag_mths,"_",matchMth,".csv")))
  dat_BL = left_join(dat_BLmj, masterDx2, by = "uniqueID") 
  
  
  BLframe = substr(c(matchMth - 12, matchMth), 1, 4)
  
  immunoRxDF = read.csv(file.path(dir_data, paste0("02-Baseline/BaselineImmunoRx/BLimmunoRx_",lag_yrs,"_",matchYr,".csv")))
  immunoRxDF = immunoRxDF %>% 
    filter(diag_yr >= BLframe[1] & diag_yr <= BLframe[2])
  
  dat_BL0 = dat_BL %>% filter(!uniqueID %in% unique(immunoRxDF$uniqueID)) %>% mutate(immunoRx = 0)
  dat_BL1 = dat_BL %>% filter(uniqueID %in% unique(immunoRxDF$uniqueID))
  
  
  id.yesData = dat_BL %>% filter(uniqueID %in% unique(immunoRxDF$uniqueID)) %>% pull(unique(uniqueID))
  immuno = immunoRxDF %>% filter(uniqueID %in% id.yesData) %>% group_by(uniqueID) %>% summarise(immunoRx = case_when(length(DRUG_NO) > 1 ~ 1,
                                                                                                                     TRUE ~ 0))
  dat_BL1 = left_join(dat_BL1, immuno, by = "uniqueID")
  out = rbind(dat_BL0, dat_BL1)
  
  
  write.csv(out, file.path(dir_data, paste0("02-Baseline/BL4matching_mth/BLmj_enrol",lag_mths,"m_DxRx_",matchMth,".csv")), row.names = F)
  
  t1 = Sys.time() - t0
  print(paste0("Done: ", matchMth, ". Processing time: " , t1))
  
  return(out)
  
  gc()
  
}


path = file.path(dir_data, "02-Baseline/BL4matching_mth")
filenames = list.files(path)
processed = as.numeric(substr(filenames, 21, 26))
unprocessed = matchMths[which(!matchMths %in% processed)]

full = future_lapply(unprocessed, function(x) append_dx_byMonth(x, masterDx, 12))
