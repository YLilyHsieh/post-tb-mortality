
# ==============================================================================
# This script tidies up the TB registry data for the MJ population.
# ==============================================================================

source("00-libraries.R")
source("00-helper.R")

tb2002_2014 = read_csv(file.path(dir_raw, "H_CDC_TB91_103_mj.csv"))
tb2015_2022 = read_csv(file.path(dir_raw, "H_CDC_TB104_111_mj.csv"))

tb2006_2014 = tb2002_2014 %>% filter(hdiag_date >= as.Date("2006-01-01"))

setdiff(colnames(tb2006_2014), colnames(tb2015_2022))

tb2006_2014.b = tb2006_2014 %>% 
  dplyr::select(uniqueID, ID, S, 
                mdate, mdate2, mdate3, cldate, cldate2, cldate3,
                xdate, xres1, xres3, 
                rdate, trmt_date, trmt_way, qdate, idate, why_miss, odate, why_open,
                ddate, why_died, 
                hdiag_date, hrept_date, rate_date, ph_date,
                dots, pre_date, pre_num, birth_yr, sex,
                busins_no, marriage_no, 
                mcode1, mcode2, mcode3,clcode1, clcode2, clcode3,
                pathology, P_Date,
                clcodekind1, clcodekind2, clcodekind3, jobkind)

tb2015_2022.b = tb2015_2022 %>% 
  dplyr::select(uniqueID, ID, S, 
                mdate, mdate2, mdate3, cldate, cldate2, cldate3,
                xdate, xres1, xres3, 
                rdate, trmt_date, trmt_way, qdate, idate, why_miss, odate, why_open,
                ddate, why_died, 
                hdiag_date, hrept_date, rate_date, ph_date,
                dots, pre_date, pre_num, birth_yr, sex,
                busins_no, marriage_no, 
                mcode1, mcode2, mcode3,clcode1, clcode2, clcode3,
                pathology, P_Date,
                clcodekind1, clcodekind2, clcodekind3, jobkind)

tb = rbind(tb2006_2014.b, tb2015_2022.b)

# hdiag_date -------------------------------------------------------------------

sum(is.na(tb$hdiag_date))

# use trmt_date as the diagnosis date when hdiag_date is missing
# records still missing a date (death at diagnosis) are excluded
tb2 = tb %>% mutate(diag_date = case_when(!is.na(hdiag_date) ~ hdiag_date,
                                          is.na(hdiag_date) ~ trmt_date)) %>%
  filter(!is.na(diag_date)) %>% 
  mutate(diag_date = as.Date(diag_date, format = "%Y/%m/%d"),
                     diag_yr   = format(diag_date, "%Y"),
                     diag_mth  = format(diag_date, "%m"))
table(tb2$diag_yr)

tbdate = unique(tb$hdiag_date)
matchDate = as.Date(tbdate, format = "%Y/%m/%d") - 365.25
matchMonth = format(matchDate, "%Y%m")

# age --------------------------------------------------------------------------
# we can approximate age from birth_yr and hdiag_date

tb2 = tb2 %>% mutate(age = as.numeric(diag_yr) - birth_yr)

summary(tb2$age)

tb2 = tb2 %>% mutate(age_group = case_when(age <= 20 ~ " 0-20",
                                           20 < age & age <= 30 ~ "21-30",
                                           30 < age & age <= 40 ~ "31-40",
                                           40 < age & age <= 50 ~ "41-50",
                                           50 < age & age <= 60 ~ "51-60",
                                           60 < age & age <= 70 ~ "61-70",
                                           70 < age & age <= 80 ~ "71-80",
                                           80 < age & age <= 90 ~ "80-90",
                                           TRUE ~ "90+"),
                     age_group2 = case_when(age <= 30 ~ " 0-30",
                                            30 < age & age <= 40 ~ "31-40",
                                            40 < age & age <= 50 ~ "41-50",
                                            50 < age & age <= 60 ~ "51-60",
                                            60 < age & age <= 70 ~ "61-70",
                                            70 < age & age <= 80 ~ "71-80",
                                            TRUE ~ "80+"))

# sex --------------------------------------------------------------------------
# there are two sex variables, S and sex
  # check if they are consistent

tb2 = tb2 %>% mutate(S_rcd = case_when(S == 1 ~ 1,
                                       S == 2 ~ 0,
                                       TRUE ~ NA),
                     sex_rcd = case_when(sex == "M" | sex == 1 ~ 1,
                                         sex == "F" | sex == 2 ~ 0,
                                         TRUE ~ NA))
sum(is.na(tb2$S_rcd))
sum(is.na(tb2$sex_rcd))

table(tb2$sex_rcd)

# cavity -----------------------------------------------------------------------
table(tb2$xres1)

# smear ------------------------------------------------------------------------

sum(is.na(tb2$mcode1))  
sum(is.na(tb2$mcode2)) 
sum(is.na(tb2$mcode3))  

table((tb2$mcode1))
table((tb2$mcode2))
table((tb2$mcode3))

tb2 %>% group_by(ID) %>% mutate(nmcode = length(unique(na.omit(c(mcode1, mcode2, mcode3))))) %>% pull(nmcode)

tb2 = tb2 %>% mutate(mcode1_rcd = case_when(mcode1 == "S" ~ 0.5,
                                            mcode1 == "-" ~ 0,
                                            mcode1 == "+" ~ 1,
                                            TRUE ~ NA),
                     mcode2_rcd = case_when(mcode2 == "S" ~ 0.5,
                                            mcode2 == "-" ~ 0,
                                            mcode2 == "+" ~ 1,
                                            TRUE ~ NA),
                     mcode3_rcd = case_when(mcode3 == "S" ~ 0.5,
                                            mcode3 == "-" ~ 0,
                                            mcode3 == "+" ~ 1,
                                            TRUE ~ NA)) %>% 
              group_by(ID) %>% mutate(mcode_final = max(c(mcode1_rcd, mcode2_rcd, mcode3_rcd)))
                     
table(tb2$mcode_final)
sum(is.na(tb2$mcode_final))

# culture ------------------------------------------------------------------------

sum(is.na(tb2$clcode1))  
sum(is.na(tb2$clcode2))  
sum(is.na(tb2$clcode3))

table((tb2$clcode1))
table((tb2$clcode2))
table((tb2$clcode3))


tb2 %>% group_by(ID) %>% mutate(nmcode = length(unique(na.omit(c(clcode1, clcode2, clcode3))))) %>% pull(nmcode)

tb2 = tb2 %>% mutate(clcode1_rcd = case_when(clcode1 == "-" ~ 0,
                                            clcode1 == "+" ~ 1,
                                            TRUE ~ NA),
                     clcode2_rcd = case_when(clcode2 == "-" ~ 0,
                                            clcode2 == "+" ~ 1,
                                            TRUE ~ NA),
                     clcode3_rcd = case_when(clcode3 == "-" ~ 0,
                                            clcode3 == "+" ~ 1,
                                            TRUE ~ NA)) %>% 
  group_by(ID) %>% mutate(clcode_final = max(c(clcode1_rcd, clcode2_rcd, clcode3_rcd)))

table(tb2$clcode_final)
sum(is.na(tb2$clcode_final))

# jobkind ----------------------------------------------------------------------
table(tb2$jobkind)
sum(is.na(tb2$jobkind))

# dots -------------------------------------------------------------------------

table(tb2$dots)
sum(is.na(tb2$dots))

# pre_num ----------------------------------------------------------------------

table(tb2$pre_num)
sum(is.na(tb2$pre_num))

# pre_date ---------------------------------------------------------------------

sum(is.na(tb2$pre_date))

# whymiss ----------------------------------------------------------------------

table(tb2$why_miss)
sum(is.na(tb2$why_miss))

# ==============================================================================
write.csv(tb2, file.path(dir_data, "H_CDC_TB_2006_2022_mj_clean.csv"), row.names = F)

# restrict the data to those with data for baseline covariates in NHI
tb3 = tb2 %>% filter(diag_date < "2022-01-01") 
write.csv(tb3, file.path(dir_data, "H_CDC_TB_2006_2021_mj_clean.csv"), row.names = F)

# restrict the data to those with data for baseline covariates and at least 1 year follow-up period in NHI
# Outpatient cases need >= 2 visits in a year, so allow 1 year after diagnosis for comorbidity ascertainment.
tb4 = tb2 %>% filter(diag_date <= "2019-12-31") 
write.csv(tb4, file.path(dir_data, "H_CDC_TB_2006_2019_mj_clean.csv"), row.names = F)


# ==============================================================================

# TB by sex, age, year

out = tb2 %>% filter(diag_yr >= 2005) %>% group_by(diag_yr, age_group2, sex_rcd) %>% summarise(n=n())

out_wide = out %>% tidyr::pivot_wider(names_from = c(diag_yr, sex_rcd), values_from = n) 

write.csv(out_wide, file.path(dir_out, "tb_count_2006-2022.csv"), row.names = F)

# ==============================================================================

# examine post-mortal diagnosis 
dat_tb = read_csv(file.path(dir_data, "H_CDC_TB_2006_2019_mj_clean.csv"))
dat_mort = read.csv(file.path(dir_data, "mortality.csv")) %>% 
  mutate(deathdate = as.Date(date, format = "%Y-%m-%d"),
         deathyr = as.numeric(format(deathdate, "%Y"))) %>% 
  dplyr::select(c(uniqueID, deathdate, deathyr))


tb_mj = left_join(MJ, dat_mort, by = c("uniqueID"))
tb_mj2 = left_join(tb_mj, dat_tb, by = c("uniqueID"))

tb_mj3 = tb_mj2[(which(tb_mj2$diag_date < tb_mj2$deathdate | is.na(tb_mj2$diag_date < tb_mj2$deathdate))),]

postm  = tb_mj2[which(tb_mj2$diag_date >= tb_mj2$deathdate),]
nrow(postm); length(unique(postm$uniqueID))
nrow(tb_mj2[which(tb_mj2$diag_date >= tb_mj2$deathdate),] )
# 72 out of 2962 TB cases were diagnosed after death


postm = left_join(dat_tb, tb_mj, by = c("uniqueID"))
nrow(postm[which(postm$diag_date >= postm$deathdate),]) #148
length(unique(postm[which(postm$diag_date >= postm$deathdate),]$uniqueID)) # 72

tb_mj3$bmi = tb_mj3$g_wei/(tb_mj3$g_hei/100)^2
tb_mj4 = tb_mj3 %>% filter(!is.na(tb_mj3$diag_date) & is.na(bmi)) %>% pull(uniqueID) %>% unique()
# 6 doesn't have BMI info 

tb_mj3 %>% filter(!is.na(tb_mj3$diag_date) & is.na(education)) %>% pull(uniqueID) %>% unique() %>% length() # 257


sum(is.na(tb_mj3[!is.na(tb_mj3$diag_date),]$bmi)) 

MJ_earliest = MJ %>% group_by(uniqueID) %>% filter(yr == min(yr))
tb_mj_earliest = left_join(MJ_earliest, dat_mort, by = c("uniqueID"))
tb_mj_earliest2 = left_join(tb_mj_earliest, dat_tb, by = c("uniqueID"))   

deathATdx  = tb_mj_earliest2[which(tb_mj_earliest2$diag_date >= tb_mj_earliest2$deathdate),]
deathATdx2 = deathATdx %>% filter(!is.na(diag_date)) #72

tb_mj_earliest3 = tb_mj_earliest2[(which(tb_mj_earliest2$diag_date < tb_mj_earliest2$deathdate | is.na(tb_mj_earliest2$diag_date < tb_mj_earliest2$deathdate))),] # 1436427
tb_mj_earliest3$matchyr = tb_mj_earliest3$diag_yr - 1
noBLMJvisit = tb_mj_earliest3[which(tb_mj_earliest3$matchyr < tb_mj_earliest3$yr),]
length(unique(noBLMJvisit$uniqueID))
nrow(noBLMJvisit) # 233

tb_mj_earliest3_tb = tb_mj_earliest3[which((tb_mj_earliest3$diag_yr - 1) >= tb_mj_earliest3$yr),]

deathATfirstvisit_tb = tb_mj_earliest3_tb[which(tb_mj_earliest3_tb$diag_yr > tb_mj_earliest3_tb$deathyr),]