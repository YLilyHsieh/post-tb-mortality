
# ==============================================================================
# This script tidies up the mortality files for the MJ population that passed.
# ==============================================================================

source("00-libraries.R")
source("00-helper.R")

death = read_csv(file.path(dir_raw, "H_OST_DEATH_mj.csv"))
dealg = read_csv(file.path(dir_raw, "H_OST_DEALG_mj.csv"))
multi = read_csv(file.path(dir_raw, "H_OST_MULTI_mj.csv"))
mullg = read_csv(file.path(dir_raw, "H_OST_MULLG_mj.csv"))

death2 = death %>% dplyr::select(ID, AGE, SEX, BIRTH_YM, D_DATE)
dealg2 = dealg %>% dplyr::select(ID, AGE, SEX, BIRTH_YM, D_DATE)
multi2 = multi %>% dplyr::select(ID, AGE, SEX, BIRTH_YM, D_DATE) 
mullg2 = mullg %>% dplyr::select(ID, AGE, SEX, BIRTH_YM, D_DATE) 
  
# there are 31 records in mullg2 with unknown ID; drop them
mullg2 = mullg2 %>% filter(!is.na(ID))

mort = rbind(death2, dealg2, multi2, mullg2)

# check data quality
  # check there is no duplicates within each death files
if (any(length(unique(death2$ID)) != length(death2$ID), 
        length(unique(dealg2$ID)) != length(dealg2$ID), 
        length(unique(multi2$ID)) != length(multi2$ID), 
        length(unique(mullg2$ID)) != length(mullg2$ID))) 
  stop("some files have duplicate records.")
  
  # each patient should only have one death date and death place
check = mort %>% group_by(ID) %>% summarise(ndate = length(unique(D_DATE))) 
if (any(check$ndate > 1)) stop("at least one person has multiple death dates.")
  
# create uniqueID
mort$birthyr = as.numeric(substr(mort$BIRTH_YM, 1, 4))
mort$uniqueID = paste0(mort$ID, mort$birthyr)
  
idunique_mort = unique(mort$uniqueID)
idunique_mj = unique(MJ$uniqueID)

sum(!(idunique_mort %in% idunique_mj)) 
sum(idunique_mort %in% idunique_mj)    
 
mort = mort %>% filter(uniqueID %in% idunique_mj) 

mort = mort %>% unique()  

class(mort$D_DATE)
mort$date = as.Date(as.character(mort$D_DATE), format = c("%Y%m%d"))

mort$age = as.numeric(mort$AGE)

write.csv(mort, file.path(dir_data, "mortality.csv"), row.names = F)

# ==============================================================================
# summary statistics
mort = read.csv(file.path(dir_data, "mortality.csv"))
mort = mort %>% mutate(date = as.Date(as.character(date), format = c("%Y-%m-%d")),
                       year = format(date, "%Y"),
                       age_group = case_when(age <= 20 ~ " 0-20",
                                             20 < age & age <= 30 ~ "21-30",
                                             30 < age & age <= 40 ~ "31-40",
                                             40 < age & age <= 50 ~ "41-50",
                                             50 < age & age <= 60 ~ "51-60",
                                             60 < age & age <= 70 ~ "61-70",
                                             70 < age & age <= 80 ~ "71-80",
                                             80 < age & age <= 90 ~ "81-90",
                                             TRUE ~ "90+"))

# there are two records with death date before 2005. We will drop them 
mortByYr = mort %>% filter(year >= 2005) %>% group_by(year) %>% summarise(n=n())
mortByAge = mort %>% filter(year >= 2005) %>% group_by(year, age) %>% summarise(n=n())
out = mort %>% filter(year >= 2005) %>% group_by(year, age_group, SEX) %>% summarise(n=n())

out_wide = out %>% tidyr::pivot_wider(names_from = c(year, SEX), values_from = n) 

write.csv(out_wide, file.path(dir_out, "mort_count_2005-2020.csv"), row.names = F)
