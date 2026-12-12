
# ==============================================================================
# This script tidies up the enrollment files for the MJ population.
# Enrollment records are subset by month to limit memory use; for each TB
# diagnosis, the match month and preceding months are read to extract the most
# recent ID1_AMT, ID1_UNIT, ID1_TYPE, and HOME_CITY.
# ==============================================================================

source("00-libraries.R")
source("00-helper.R")
source("02-match_helper.R")


getlagMths = function(matchMth, num_mths){
  
  holder= as.Date(paste0(matchMth, "15"), format = "%Y%m%d")
  
  lags = holder - seq(0,num_mths*30,30)
  lags = lags[which(lags >= "2005-01-01")]
  out = sapply(lags, function(x) as.character(format(as.Date(x), "%Y%m")))
  
  return(out)
}


getEnrolFile = function(yearmth){
  
  out = read_csv(file.path(dir_raw, paste0("H_NHI_ENROL", yearmth, "_mj.csv")))
  print(paste0("Reading in: ", yearmth))
  
  out$month = str_pad(out$month, 2, pad = "0")
  out$yearmth = paste0(out$year, out$month,"01")
  
  return(out)
} 


getEnrolDF = function(matchMth, num_mths){
  
  lag = str_pad(num_mths, 3, pad = "0")
  YrMth = getlagMths(matchMth, num_mths)
  
  files = lapply(YrMth, function(x) getEnrolFile(x))
  df = as.data.frame(do.call("rbind", files))
  df$birthyr = as.numeric(substr(df$ID_BIRTHYM, 1, 4))
  df$uniqueID = paste0(df$ID, df$birthyr)
  
  df = df %>% dplyr::select(uniqueID, ID1_UNIT, ID1_TYPE, ID1_AMT, HOME_CITY, yearmth)
  
  write.csv(df, file.path(dir_data, "02-Baseline/BaselineEnrol", paste0("BLincome_",lag,"_",matchMth,".csv")))
  
  return(df)
  
}


getEnrolDF2021 = function(matchMth, num_mths){
  
  lag = str_pad(num_mths, 3, pad = "0")
  YrMth = getlagMths(matchMth, num_mths)
  
  YrMth = YrMth[which(as.numeric(str_sub(YrMth, 1, 4)) < 2021)]
  
  files = lapply(YrMth, function(x) getEnrolFile(x))
  df = as.data.frame(do.call("rbind", files))
  df$birthyr = as.numeric(substr(df$ID_BIRTHYM, 1, 4))
  df$uniqueID = paste0(df$ID, df$birthyr)
  
  df = df %>% dplyr::select(uniqueID, ID1_UNIT, ID1_TYPE, ID1_AMT, HOME_CITY, yearmth)
  
  write.csv(df, file.path(dir_data, "02-Baseline/BaselineEnrol", paste0("BLincome_",lag,"_",matchMth,".csv")))
  
  return(df)
  
}

# get the match_no's that are not processed yet
path = file.path(dir_data, "02-Baseline/BaselineEnrol")
filenames = list.files(path)
processed = as.numeric(substr(filenames, 14,19))
unprocessed = matchMths[which(!matchMths %in% processed)]
 
full = future_lapply(1:length(unprocessed), function(x) getEnrolDF(unprocessed[x], num_mths = 12))

# matchMths in 2021 (TB cases in 2022): no enrollment data exist for 2021 onwards, so look back 24 months instead of 12
future_lapply(1:length(matchMths2021), function(x) getEnrolDF2021(matchMths2021[x], num_mths = 24))