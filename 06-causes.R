# Cause of death 

# This script  retrieves datasets used in the survival analysis. 
# The goal here is to attach information on the cause of death from mortality 
#  registry to this matched datasets.
# We will do this for the main analysis (entire study cohort), and for the 
#  subgroup analyses.

# ==============================================================================
# Step 0. Data preparation  
# ==============================================================================

dirName = "exact13"
matchedratio = 3
source("04-survival_helper_supp.R")
source("00-helper.R")


# create a folder to store the results (dir_out is the spec-specific folder set by the helper)
dir.create(file.path(paste0(dir_out,"/cause-of-death/")), showWarnings = FALSE)

dir_out_cod = paste0(dir_out,"/cause-of-death/")

# ==============================================================================
# Step 1. Retrieve cause of death from mortality registries
# ==============================================================================

# read in all death files
death = read_csv(file.path(dir_raw, "H_OST_DEATH_mj.csv"))
dealg = read_csv(file.path(dir_raw, "H_OST_DEALG_mj.csv"))

# combine all death files and extract death date
death2 = death %>% dplyr::select(ID, AGE, SEX, BIRTH_YM, D_DATE, D_CODE, ICD10)
dealg2 = dealg %>% dplyr::select(ID, AGE, SEX, BIRTH_YM, D_DATE, D_CODE, ICD10)

mort = rbind(death2, dealg2)

# check data quality
# check there is no duplicates within each death files
if (any(length(unique(death2$ID)) != length(death2$ID), 
        length(unique(dealg2$ID)) != length(dealg2$ID)))
  stop("some files have duplicate records.")

# each patient should only have one death date and death place
check = mort %>% group_by(ID) %>% summarise(ndate = length(unique(D_DATE))) 
if (any(check$ndate > 1)) stop("at least one person has multiple death dates.")

# Run the following code if there is no error message

# create uniqueID
mort$birthyr = as.numeric(substr(mort$BIRTH_YM, 1, 4))
mort$uniqueID = paste0(mort$ID, mort$birthyr)

# check ID
idunique_mort = unique(mort$uniqueID)
idunique_mj = unique(MJ$uniqueID)

sum(!(idunique_mort %in% idunique_mj)) 
sum(idunique_mort %in% idunique_mj)   

mort = mort %>% filter(uniqueID %in% idunique_mj) 

# de-duplicate
mort = mort %>% unique() 

# convert d_date to a date variable
class(mort$D_DATE)
mort$date = as.Date(as.character(mort$D_DATE), format = c("%Y%m%d"))
mort$d_year = format(mort$date, "%Y") 
mort$d_year # check if the format function does what it is supposed to do

# convert AGE to numeric
mort$age = as.numeric(mort$AGE)

write.csv(mort, file.path(dir_data, "mortality_causes.csv"), row.names = F)


# ==============================================================================
# Step 2. Attach cause of death to matched data 
# ==============================================================================

mort_trim = mort %>% select(uniqueID, D_CODE, ICD10)
matched_cod = left_join(matched, mort_trim, by = "uniqueID")  

# split data into years 94-96 and years 97+
matched_cod_94 = matched_cod %>% filter(death == 1 & d_year < 97) %>% mutate(D_CODE = ifelse(is.na(D_CODE), "ZZZ", D_CODE))
matched_cod_97 = matched_cod %>% filter(death == 1 & d_year >= 97) %>% mutate(ICD10 = ifelse(is.na(ICD10), "ZZZ", ICD10))

# ==============================================================================
# Step 3. Construct cause of death frequency table 
# ==============================================================================

# Create useful functions -------------------------------------------------------

get_cod_freq94 = function(df) {
  
  out = df %>% 
    mutate(time_yr = floor(time / 365.25)) %>%  # time = event time (time since TB diagnosis) in the survival analysis 
    group_by(time_yr, D_CODE) %>% 
    summarize(frequency = n(), .groups = "drop") %>% 
    pivot_wider(names_from = time_yr, values_from = frequency, values_fill = 0)
  
  return(out)
}

get_cod_freq97 = function(df) {
  
  out = df %>% 
    mutate(time_yr = floor(time / 365.25)) %>%  # time = event time (time since TB diagnosis) in the survival analysis 
    group_by(time_yr, ICD10) %>% 
    summarize(frequency = n(), .groups = "drop") %>% 
    pivot_wider(names_from = time_yr, values_from = frequency, values_fill = 0)
  
  return(out)
}


get_cod_subgroup94 = function(df94,subgroup){
  
  df94 %>% filter(t_ind == 1) %>% get_cod_freq94() %>% write.csv(paste0(dir_out_cod, subgroup,"_freq_cod_94_cases.csv"), row.names = F)
  df94 %>% filter(t_ind == 0) %>% get_cod_freq94() %>% write.csv(paste0(dir_out_cod, subgroup,"_freq_cod_94_cntls.csv"), row.names = F)
  
  print(paste0("Done writing csv files for 94-96: ", subgroup))
}


get_cod_subgroup97 = function(df97, subgroup){
  
  df97 %>% filter(t_ind == 1) %>% get_cod_freq97() %>% write.csv(paste0(dir_out_cod, subgroup,"_freq_cod_97_cases.csv"), row.names = F)
  df97 %>% filter(t_ind == 0) %>% get_cod_freq97() %>% write.csv(paste0(dir_out_cod, subgroup,"_freq_cod_97_cntls.csv"), row.names = F)
  
  print(paste0("Done writing csv files for 97+: ", subgroup))
}

get_cod_subgroup_all = function(matched_cod_tbinfo_df, ICD9){
  
  matched_tbinfo = matched_cod_tbinfo_df
  
  # By sex  
  index1 = index0 = NULL
  index1 = matched_tbinfo %>% filter(t_ind == 1 & sex == 1) %>% pull(subclass)
  index0 = matched_tbinfo %>% filter(t_ind == 1 & sex != 1) %>% pull(subclass)
  
  matched_sex1 = matched_tbinfo %>% filter(subclass %in% index1) 
  matched_sex0 = matched_tbinfo %>% filter(subclass %in% index0) 
  
  if (ICD9 == TRUE){
    get_cod_subgroup94(matched_sex1, "sex1")
    get_cod_subgroup94(matched_sex0, "sex0")
  } else {
    get_cod_subgroup97(matched_sex1, "sex1")
    get_cod_subgroup97(matched_sex0, "sex0")
  }

  
  # By age group 
  index_two_1 = matched_tbinfo %>% filter(t_ind == 1 & age > 70) %>% pull(subclass)
  index_two_2 = matched_tbinfo %>% filter(t_ind == 1 & age <= 70) %>% pull(subclass)
  
  matched_agetwogrps1 = matched_tbinfo %>% filter(subclass %in% index_two_1) 
  matched_agetwogrps0 = matched_tbinfo %>% filter(subclass %in% index_two_2)  
  
  if (ICD9 == TRUE){
    get_cod_subgroup94(matched_agetwogrps1, "agetwogrps1")
    get_cod_subgroup94(matched_agetwogrps0, "agetwogrps0")
  } else {
    get_cod_subgroup97(matched_agetwogrps1, "agetwogrps1")
    get_cod_subgroup97(matched_agetwogrps0, "agetwogrps0")
  }

  
  # By treatment outcome  
  index1 = index0 = NULL
  index1 = matched_tbinfo %>% filter(t_ind == 1 & why_miss %in% c("1", "O")) %>% pull(subclass)
  index0 = matched_tbinfo %>% filter(t_ind == 1 & why_miss != 1) %>% pull(subclass)
  
  matched_txcomp1 = matched_tbinfo %>% filter(subclass %in% index1)  
  matched_txcomp0 = matched_tbinfo %>% filter(subclass %in% index0) 
  
  if (ICD9 == TRUE){
    get_cod_subgroup94(matched_txcomp1, "txcomp1")
    get_cod_subgroup94(matched_txcomp0, "txcomp0")
  } else {
    get_cod_subgroup97(matched_txcomp1, "txcomp1")
    get_cod_subgroup97(matched_txcomp0, "txcomp0")
  }
  
  # By cavity  
  index1 = index0 = NULL
  index1 = matched_tbinfo %>% filter(t_ind == 1 & xres1 == "C") %>% pull(subclass)
  index0 = matched_tbinfo %>% filter(t_ind == 1 & xres1 != "C") %>% pull(subclass)
  
  matched_cavity1 = matched_tbinfo %>% filter(subclass %in% index1)  
  matched_cavity0 = matched_tbinfo %>% filter(subclass %in% index0)  
  
  if (ICD9 == TRUE){
    get_cod_subgroup94(matched_cavity1, "cavity1")
    get_cod_subgroup94(matched_cavity0, "cavity0")
  } else {
    get_cod_subgroup97(matched_cavity1, "cavity1")
    get_cod_subgroup97(matched_cavity0, "cavity0")
  }

  
  # By culture  
  index1 = index0 = NULL
  index1 = matched_tbinfo %>% filter(t_ind == 1 & clcode_final == 1) %>% pull(subclass)
  index0 = matched_tbinfo %>% filter(t_ind == 1 & clcode_final != 1) %>% pull(subclass)
  
  matched_culture1 = matched_tbinfo %>% filter(subclass %in% index1)  
  matched_culture0 = matched_tbinfo %>% filter(subclass %in% index0) 
  
  if (ICD9 == TRUE){
    get_cod_subgroup94(matched_culture1, "culture1")
    get_cod_subgroup94(matched_culture0, "culture0")
  } else {
    get_cod_subgroup97(matched_culture1, "culture1")
    get_cod_subgroup97(matched_culture0, "culture0")
  }

  
  # By smear ---------------------------------------------------------------------
  index1 = index0 = NULL
  index1 = matched_tbinfo %>% filter(t_ind == 1 & mcode_final == 1) %>% pull(subclass)
  index0 = matched_tbinfo %>% filter(t_ind == 1 & mcode_final != 1) %>% pull(subclass)
  
  matched_smear1 = matched_tbinfo %>% filter(subclass %in% index1)  
  matched_smear0 = matched_tbinfo %>% filter(subclass %in% index0) 
  
  if (ICD9 == TRUE){
    get_cod_subgroup94(matched_smear1, "smear1")
    get_cod_subgroup94(matched_smear0, "smear0")
  } else {
    get_cod_subgroup97(matched_smear1, "smear1")
    get_cod_subgroup97(matched_smear0, "smear0")
  }

}


## (A) tabulate cause-of-death for the main analysis ---------------------------

freq_cod_94_cases = matched_cod_94 %>% filter(t_ind == 1) %>% get_cod_freq94() %>% write.csv(paste0(dir_out_cod,"freq_cod_94_cases.csv"), row.names = F)
freq_cod_94_cntls = matched_cod_94 %>% filter(t_ind == 0) %>% get_cod_freq94() %>% write.csv(paste0(dir_out_cod,"freq_cod_94_cntls.csv"), row.names = F)
  
freq_cod_97_cases = matched_cod_97 %>% filter(t_ind == 1) %>% get_cod_freq97() %>% write.csv(paste0(dir_out_cod,"freq_cod_97_cases.csv"), row.names = F)
freq_cod_97_cntls = matched_cod_97 %>% filter(t_ind == 0) %>% get_cod_freq97() %>% write.csv(paste0(dir_out_cod,"freq_cod_97_cntls.csv"), row.names = F)
 

## (B) tabulate cause-of-death for the subgroup analyses -----------------------

# import TB data 
dat_tb = read_csv(file.path(dir_data, "H_CDC_TB_2006_2019_mj_clean.csv"))
dat_tb_relevant = dat_tb %>% select(uniqueID, why_miss, xres1, clcode_final, mcode_final, age_group2)

# incorporate TB info to matched data
matched_cod_tbinfo_94 = left_join(matched_cod_94, dat_tb_relevant, by = "uniqueID")
matched_cod_tbinfo_97 = left_join(matched_cod_97, dat_tb_relevant, by = "uniqueID")

# tabulate the frequencies for each subgroup and save as csv files
get_cod_subgroup_all(matched_cod_tbinfo_94, ICD9 = TRUE) # ROC years 94-96
get_cod_subgroup_all(matched_cod_tbinfo_97, ICD9 = FALSE) # ROC years 97+




