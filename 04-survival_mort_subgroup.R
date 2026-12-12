dirName = "exact14"
matchedratio = 3
source("04-survival_helper.R")

sink(file = file.path(dir_out, "subgroup/spec14_subgroup.txt"))
tic = Sys.time()

# ==============================================================================
# Step 1. Define subgroups 
# ==============================================================================

# import TB data 
dat_tb = read_csv(file.path(dir_data, "H_CDC_TB_2006_2019_mj_clean.csv"))
dat_tb_relevant = dat_tb %>% select(uniqueID, why_miss, xres1, clcode_final, mcode_final, age_group2)

# incorporate TB info to matched data
matched_tbinfo = left_join(matched, dat_tb_relevant, by = "uniqueID")

source("04-survival_subgroup_helper.R") # must call matched_tbinfo before sourcing survival_subgroup_helper.R

# ==============================================================================
# Step 2. Run subgroup analyses 
# ==============================================================================

# By treatment outcome ---------------------------------------------------------
times = c(1:14)*365.25

print("Running txcomp - model with interaction")
out.txcomp_1   = surv_effmod_output1(matched_txcomp, times = times, type = "both", filename = paste0(dir_out, "subgroup/interaction/txcomp_model1"))
out.txcomp_3_1 = surv_effmod_output3(matched_txcomp, times = times, timecut = c(1)*365.25, type = "both", filename = paste0(dir_out, "subgroup/interaction/txcomp_model3_1"))
out.txcomp_3_2 = surv_effmod_output3(matched_txcomp, times = times, timecut = c(2)*365.25, type = "both", filename = paste0(dir_out, "subgroup/interaction/txcomp_model3_2"))

print("Running txcomp1")
out.txcomp1_1   = surv_output1(matched_txcomp1, times= times, type = "both", filename = paste0(dir_out, "subgroup/stratification/txcomp1_model1"))
out.txcomp1_3_1 = surv_output3(matched_txcomp1, times= times, timecut = c(1)*365.25,                   type = "both", filename = paste0(dir_out, "subgroup/stratification/txcomp1_model3_1"))
out.txcomp1_3_2 = surv_output3(matched_txcomp1, times= times, timecut = c(2)*365.25,                   type = "both", filename = paste0(dir_out, "subgroup/stratification/txcomp1_model3_2"))
out.txcomp1_3_3 = surv_output3(matched_txcomp1, times= times, timecut = c(1, 2, 5)*365.25,             type = "both", filename = paste0(dir_out, "subgroup/stratification/txcomp1_model3_3"))
out.txcomp1_3_4 = surv_output3(matched_txcomp1, times= times, timecut = c(1, 2, 5, 10)*365.25,         type = "both", filename = paste0(dir_out, "subgroup/stratification/txcomp1_model3_4"))
out.txcomp1_3_5 = surv_output3(matched_txcomp1, times= times, timecut = seq(1, 14, by = 1)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/txcomp1_model3_5"))
out.txcomp1_3_6 = surv_output3(matched_txcomp1, times= times, timecut = seq(0.5, 14, by = 0.5)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/txcomp1_model3_6"))


print("Running txcomp0")
out.txcomp0_1   = surv_output1(matched_txcomp0, times= times, type = "both", filename = paste0(dir_out, "subgroup/stratification/txcomp0_model1"))
out.txcomp0_3_1 = surv_output3(matched_txcomp0, times= times, timecut = c(1)*365.25,                   type = "both", filename = paste0(dir_out, "subgroup/stratification/txcomp0_model3_1"))
out.txcomp0_3_2 = surv_output3(matched_txcomp0, times= times, timecut = c(2)*365.25,                   type = "both", filename = paste0(dir_out, "subgroup/stratification/txcomp0_model3_2"))
# out.txcomp0_3_3 = surv_output3(matched_txcomp0, times= times, timecut = c(1, 2, 5)*365.25,             type = "both", filename = paste0(dir_out, "subgroup/stratification/txcomp0_model3_3"))
# out.txcomp0_3_4 = surv_output3(matched_txcomp0, times= times, timecut = c(1, 2, 5, 10)*365.25,         type = "both", filename = paste0(dir_out, "subgroup/stratification/txcomp0_model3_4"))
# out.txcomp0_3_5 = surv_output3(matched_txcomp0, times= times, timecut = seq(1, 14, by = 1)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/txcomp0_model3_5"))
# out.txcomp0_3_6 = surv_output3(matched_txcomp0, times= times, timecut = seq(0.5, 14, by = 0.5)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/txcomp0_model3_6"))

# By cavity --------------------------------------------------------------------
print("Running cavity - model with interaction")
out.cavity_1   = surv_effmod_output1(matched_cavity, times = times, type = "both", filename = paste0(dir_out, "subgroup/interaction/cavity_model1"))
out.cavity_3_1 = surv_effmod_output3(matched_cavity, times = times, timecut = c(1)*365.25,                   type = "both", filename = paste0(dir_out, "subgroup/interaction/cavity_model3_1"))
out.cavity_3_2 = surv_effmod_output3(matched_cavity, times = times, timecut = c(2)*365.25,                   type = "both", filename = paste0(dir_out, "subgroup/interaction/cavity_model3_2"))
out.cavity_3_3 = surv_effmod_output3(matched_cavity, times = times, timecut = c(1, 2, 5)*365.25,             type = "both", filename = paste0(dir_out, "subgroup/interaction/cavity_model3_3"))
out.cavity_3_4 = surv_effmod_output3(matched_cavity, times = times, timecut = c(1, 2, 5, 10)*365.25,         type = "both", filename = paste0(dir_out, "subgroup/interaction/cavity_model3_4"))
# out.cavity_3_5 = surv_effmod_output3(matched_cavity, times = times, timecut = seq(1, 14, by = 1)*365.25,     type = "fit", filename = paste0(dir_out, "subgroup/interaction/cavity_model3_5"))
# out.cavity_3_6 = surv_effmod_output3(matched_cavity, times = times, timecut = seq(0.5, 14, by = 0.5)*365.25, type = "fit", filename = paste0(dir_out, "subgroup/interaction/cavity_model3_6"))

 
print("Running cavity1")
out.cavity1_1 = surv_output1(matched_cavity1, times= times, type = "both", filename = paste0(dir_out, "subgroup/stratification/cavity1_model1"))
out.cavity1_3_1 = surv_output3(matched_cavity1, times= times, timecut = c(1)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/cavity1_model3_1"))
out.cavity1_3_2 = surv_output3(matched_cavity1, times= times, timecut = c(2)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/cavity1_model3_2"))
out.cavity1_3_3 = surv_output3(matched_cavity1, times= times, timecut = c(1, 2, 5)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/cavity1_model3_3"))
out.cavity1_3_4 = surv_output3(matched_cavity1, times= times, timecut = c(1, 2, 5, 10)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/cavity1_model3_4"))
# out.cavity1_3_5 = surv_output3(matched_cavity1, times= times, timecut = seq(1, 14, by = 1)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/cavity1_model3_5"))
# out.cavity1_3_6 = surv_output3(matched_cavity1, times= times, timecut = seq(0.5, 14, by = 0.5)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/cavity1_model3_6"))

print("Running cavity0")
out.cavity0_1 = surv_output1(matched_cavity0, times= times, type = "both", filename = paste0(dir_out, "subgroup/stratification/cavity0_model1"))
out.cavity0_3_1 = surv_output3(matched_cavity0, times= times, timecut = c(1)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/cavity0_model3_1"))
out.cavity0_3_2 = surv_output3(matched_cavity0, times= times, timecut = c(2)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/cavity0_model3_2"))
out.cavity0_3_3 = surv_output3(matched_cavity0, times= times, timecut = c(1, 2, 5)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/cavity0_model3_3"))
out.cavity0_3_4 = surv_output3(matched_cavity0, times= times, timecut = c(1, 2, 5, 10)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/cavity0_model3_4"))
# out.cavity0_3_5 = surv_output3(matched_cavity0, times= times, timecut = seq(1, 14, by = 1)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/cavity0_model3_5"))
# out.cavity0_3_6 = surv_output3(matched_cavity0, times= times, timecut = seq(0.5, 14, by = 0.5)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/cavity0_model3_6"))

# By culture -------------------------------------------------------------------
out.culture_1   = surv_effmod_output1(matched_culture, times = times, type = "both", filename = paste0(dir_out, "subgroup/interaction/culture_model1"))
out.culture_3_1 = surv_effmod_output3(matched_culture, times = times, timecut = c(1)*365.25,                   type = "both", filename = paste0(dir_out, "subgroup/interaction/culture_model3_1"))
out.culture_3_2 = surv_effmod_output3(matched_culture, times = times, timecut = c(2)*365.25,                   type = "both", filename = paste0(dir_out, "subgroup/interaction/culture_model3_2"))
out.culture_3_3 = surv_effmod_output3(matched_culture, times = times, timecut = c(1, 2, 5)*365.25,             type = "both", filename = paste0(dir_out, "subgroup/interaction/culture_model3_3"))
out.culture_3_4 = surv_effmod_output3(matched_culture, times = times, timecut = c(1, 2, 5, 10)*365.25,         type = "both", filename = paste0(dir_out, "subgroup/interaction/culture_model3_4"))

print("Running culture1")
out.culture1_1 = surv_output1(matched_culture1, times= times, type = "both", filename = paste0(dir_out, "subgroup/stratification/culture1_model1"))
out.culture1_3_1 = surv_output3(matched_culture1, times= times, timecut = c(1)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/culture1_model3_1"))
out.culture1_3_2 = surv_output3(matched_culture1, times= times, timecut = c(2)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/culture1_model3_2"))
out.culture1_3_3 = surv_output3(matched_culture1, times= times, timecut = c(1, 2, 5)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/culture1_model3_3"))
out.culture1_3_4 = surv_output3(matched_culture1, times= times, timecut = c(1, 2, 5, 10)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/culture1_model3_4"))
# out.culture1_3_5 = surv_output3(matched_culture1, times= times, timecut = seq(1, 14, by = 1)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/culture1_model3_5"))
# out.culture1_3_6 = surv_output3(matched_culture1, times= times, timecut = seq(0.5, 14, by = 0.5)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/culture1_model3_6"))

print("Running culture0")
out.culture0_1 = surv_output1(matched_culture0, times= times, type = "both", filename = paste0(dir_out, "subgroup/stratification/culture0_model1"))
out.culture0_3_1 = surv_output3(matched_culture0, times= times, timecut = c(1)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/culture0_model3_1"))
out.culture0_3_2 = surv_output3(matched_culture0, times= times, timecut = c(2)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/culture0_model3_2"))
out.culture0_3_3 = surv_output3(matched_culture0, times= times, timecut = c(1, 2, 5)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/culture0_model3_3"))
out.culture0_3_4 = surv_output3(matched_culture0, times= times, timecut = c(1, 2, 5, 10)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/culture0_model3_4"))
# out.culture0_3_5 = surv_output3(matched_culture0, times= times, timecut = seq(1, 14, by = 1)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/culture0_model3_5"))
# out.culture0_3_6 = surv_output3(matched_culture0, times= times, timecut = seq(0.5, 14, by = 0.5)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/culture0_model3_6"))

# By smear ---------------------------------------------------------------------
out.smear_1   = surv_effmod_output1(matched_smear, times = times, type = "both", filename = paste0(dir_out, "subgroup/interaction/smear_model1"))
out.smear_3_1 = surv_effmod_output3(matched_smear, times = times, timecut = c(1)*365.25,                   type = "both", filename = paste0(dir_out, "subgroup/interaction/smear_model3_1"))
out.smear_3_2 = surv_effmod_output3(matched_smear, times = times, timecut = c(2)*365.25,                   type = "both", filename = paste0(dir_out, "subgroup/interaction/smear_model3_2"))
out.smear_3_3 = surv_effmod_output3(matched_smear, times = times, timecut = c(1, 2, 5)*365.25,             type = "both", filename = paste0(dir_out, "subgroup/interaction/smear_model3_3"))
out.smear_3_4 = surv_effmod_output3(matched_smear, times = times, timecut = c(1, 2, 5, 10)*365.25,         type = "both", filename = paste0(dir_out, "subgroup/interaction/smear_model3_4"))

print("Running smear1")
out.smear1_1 = surv_output1(matched_smear1, times= times, type = "both", filename = paste0(dir_out, "subgroup/stratification/smear1_model1"))
out.smear1_3_1 = surv_output3(matched_smear1, times= times, timecut = c(1)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/smear1_model3_1"))
out.smear1_3_2 = surv_output3(matched_smear1, times= times, timecut = c(2)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/smear1_model3_2"))
out.smear1_3_3 = surv_output3(matched_smear1, times= times, timecut = c(1, 2, 5)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/smear1_model3_3"))
out.smear1_3_4 = surv_output3(matched_smear1, times= times, timecut = c(1, 2, 5, 10)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/smear1_model3_4"))


print("Running smear0")
out.smear0_1 = surv_output1(matched_smear0, times= times, type = "both", filename = paste0(dir_out, "subgroup/stratification/smear0_model1"))
out.smear0_3_1 = surv_output3(matched_smear0, times= times, timecut = c(1)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/smear0_model3_1"))
out.smear0_3_2 = surv_output3(matched_smear0, times= times, timecut = c(2)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/smear0_model3_2"))
out.smear0_3_3 = surv_output3(matched_smear0, times= times, timecut = c(1, 2, 5)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/smear0_model3_3"))
out.smear0_3_4 = surv_output3(matched_smear0, times= times, timecut = c(1, 2, 5, 10)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/smear0_model3_4"))

# By sex ---------------------------------------------------------------------
out.sex_1   = surv_effmod_output1(matched_sex, times = times, type = "both", filename = paste0(dir_out, "subgroup/interaction/sex_model1"))
out.sex_3_1 = surv_effmod_output3(matched_sex, times = times, timecut = c(1)*365.25,                   type = "both", filename = paste0(dir_out, "subgroup/interaction/sex_model3_1"))
out.sex_3_2 = surv_effmod_output3(matched_sex, times = times, timecut = c(2)*365.25,                   type = "both", filename = paste0(dir_out, "subgroup/interaction/sex_model3_2"))
out.sex_3_3 = surv_effmod_output3(matched_sex, times = times, timecut = c(1, 2, 5)*365.25,             type = "both", filename = paste0(dir_out, "subgroup/interaction/sex_model3_3"))
out.sex_3_4 = surv_effmod_output3(matched_sex, times = times, timecut = c(1, 2, 5, 10)*365.25,         type = "both", filename = paste0(dir_out, "subgroup/interaction/sex_model3_4"))

print("Running sex1")
out.sex1_1 = surv_output1(matched_sex1, times= times, type = "both", filename = paste0(dir_out, "subgroup/stratification/sex1_model1"))
out.sex1_3_1 = surv_output3(matched_sex1, times= times, timecut = c(1)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/sex1_model3_1"))
out.sex1_3_2 = surv_output3(matched_sex1, times= times, timecut = c(2)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/sex1_model3_2"))
out.sex1_3_3 = surv_output3(matched_sex1, times= times, timecut = c(1, 2, 5)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/sex1_model3_3"))
out.sex1_3_4 = surv_output3(matched_sex1, times= times, timecut = c(1, 2, 5, 10)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/sex1_model3_4"))


print("Running sex0")
out.sex0_1 = surv_output1(matched_sex0, times= times, type = "both", filename = paste0(dir_out, "subgroup/stratification/sex0_model1"))
out.sex0_3_1 = surv_output3(matched_sex0, times= times, timecut = c(1)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/sex0_model3_1"))
out.sex0_3_2 = surv_output3(matched_sex0, times= times, timecut = c(2)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/sex0_model3_2"))
out.sex0_3_3 = surv_output3(matched_sex0, times= times, timecut = c(1, 2, 5)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/sex0_model3_3"))
out.sex0_3_4 = surv_output3(matched_sex0, times= times, timecut = c(1, 2, 5, 10)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/sex0_model3_4"))


# By age (continuous) ----------------------------------------------------------
fit = coxph(Surv(time, death) ~ t_ind*age, data = matched, cluster = subclass, robust = TRUE) 
saveRDS(fit, file = paste0(dir_out,"subgroup/interaction/age_model1.RDS"))


timecut   = c(1)*365.25
dat       = matched %>% dplyr::select(-c(tstart, tstop, tstart.date, tend.date, death.Date, TBever.date))
dat_split = survSplit(Surv(time, death) ~ ., data = dat, cut = timecut, episode = "tgroup", id = "id")
fit       = coxph(Surv(tstart, time, death) ~ (t_ind*age):strata(tgroup), weights = weights, cluster = subclass, data = dat_split)
saveRDS(fit, file  = paste0(dir_out, "subgroup/interaction/age_model3_1.RDS"))

timecut   = c(2)*365.25
dat       = matched %>% dplyr::select(-c(tstart, tstop, tstart.date, tend.date, death.Date, TBever.date))
dat_split = survSplit(Surv(time, death) ~ ., data = dat, cut = timecut, episode = "tgroup", id = "id")
fit       = coxph(Surv(tstart, time, death) ~ (t_ind*age):strata(tgroup), weights = weights, cluster = subclass, data = dat_split)
saveRDS(fit, file  = paste0(dir_out, "subgroup/interaction/age_model3_2.RDS"))

timecut   = c(1, 2, 5)*365.25
dat       = matched %>% dplyr::select(-c(tstart, tstop, tstart.date, tend.date, death.Date, TBever.date))
dat_split = survSplit(Surv(time, death) ~ ., data = dat, cut = timecut, episode = "tgroup", id = "id")
fit       = coxph(Surv(tstart, time, death) ~ (t_ind*age):strata(tgroup), weights = weights, cluster = subclass, data = dat_split)
saveRDS(fit, file  = paste0(dir_out, "subgroup/interaction/age_model3_3.RDS"))

timecut   = c(1, 2, 5, 10)*365.25
dat       = matched %>% dplyr::select(-c(tstart, tstop, tstart.date, tend.date, death.Date, TBever.date))
dat_split = survSplit(Surv(time, death) ~ ., data = dat, cut = timecut, episode = "tgroup", id = "id")
fit       = coxph(Surv(tstart, time, death) ~ (t_ind*age):strata(tgroup), weights = weights, cluster = subclass, data = dat_split)
saveRDS(fit, file  = paste0(dir_out, "subgroup/interaction/age_model3_4.RDS"))

 
# By age (categorical) ---------------------------------------------------------
out.agegrp_1   = surv_effmod_output1_age(matched_agegrp, times = times, type = "both", filename = paste0(dir_out, "subgroup/interaction/agegrp_model1"))
out.agegrp_3_1 = surv_effmod_output3_age(matched_agegrp, times = times, timecut = c(1)*365.25,                   type = "both", filename = paste0(dir_out, "subgroup/interaction/agegrp_model3_1"))
out.agegrp_3_2 = surv_effmod_output3_age(matched_agegrp, times = times, timecut = c(2)*365.25,                   type = "both", filename = paste0(dir_out, "subgroup/interaction/agegrp_model3_2"))
out.agegrp_3_3 = surv_effmod_output3_age(matched_agegrp, times = times, timecut = c(1, 2, 5)*365.25,             type = "both", filename = paste0(dir_out, "subgroup/interaction/agegrp_model3_3"))
out.agegrp_3_4 = surv_effmod_output3_age(matched_agegrp, times = times, timecut = c(1, 2, 5, 10)*365.25,         type = "both", filename = paste0(dir_out, "subgroup/interaction/agegrp_model3_4"))

print("Running agegrp1")
out.agegrp1_1   = surv_output1(matched_agegrp1, times = times, type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp1_model1"))
out.agegrp1_3_1 = surv_output3(matched_agegrp1, times = times, timecut = c(1)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp1_model3_1"))
out.agegrp1_3_2 = surv_output3(matched_agegrp1, times = times, timecut = c(2)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp1_model3_2"))
out.agegrp1_3_3 = surv_output3(matched_agegrp1, times = times, timecut = c(1, 2, 5)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp1_model3_3"))
out.agegrp1_3_4 = surv_output3(matched_agegrp1, times = times, timecut = c(1, 2, 5, 10)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp1_model3_4"))

print("Running agegrp2")
out.agegrp2_1   = surv_output1(matched_agegrp2, times = times, type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp2_model1"))
out.agegrp2_3_1 = surv_output3(matched_agegrp2, times = times, timecut = c(1)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp2_model3_1"))
out.agegrp2_3_2 = surv_output3(matched_agegrp2, times = times, timecut = c(2)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp2_model3_2"))
out.agegrp2_3_3 = surv_output3(matched_agegrp2, times = times, timecut = c(1, 2, 5)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp2_model3_3"))
out.agegrp2_3_4 = surv_output3(matched_agegrp2, times = times, timecut = c(1, 2, 5, 10)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp2_model3_4"))

print("Running agegrp3")
out.agegrp3_1   = surv_output1(matched_agegrp3, times = times, type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp3_model1"))
out.agegrp3_3_1 = surv_output3(matched_agegrp3, times = times, timecut = c(1)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp3_model3_1"))
out.agegrp3_3_2 = surv_output3(matched_agegrp3, times = times, timecut = c(2)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp3_model3_2"))
out.agegrp3_3_3 = surv_output3(matched_agegrp3, times = times, timecut = c(1, 2, 5)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp3_model3_3"))
out.agegrp3_3_4 = surv_output3(matched_agegrp3, times = times, timecut = c(1, 2, 5, 10)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp3_model3_4"))

print("Running agegrp4")
out.agegrp4_1   = surv_output1(matched_agegrp4, times = times, type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp4_model1"))
out.agegrp4_3_1 = surv_output3(matched_agegrp4, times = times, timecut = c(1)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp4_model3_1"))
out.agegrp4_3_2 = surv_output3(matched_agegrp4, times = times, timecut = c(2)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp4_model3_2"))
out.agegrp4_3_3 = surv_output3(matched_agegrp4, times = times, timecut = c(1, 2, 5)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp4_model3_3"))
out.agegrp4_3_4 = surv_output3(matched_agegrp4, times = times, timecut = c(1, 2, 5, 10)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/agegrp4_model3_4"))

# By age (binary) ---------------------------------------------------------
out.agetwogrps_1   = surv_effmod_output1(matched_agetwogrps, times = times, type = "both", filename = paste0(dir_out, "subgroup/interaction/agetwogrps_model1"))
out.agetwogrps_3_1 = surv_effmod_output3(matched_agetwogrps, times = times, timecut = c(1)*365.25,                   type = "both", filename = paste0(dir_out, "subgroup/interaction/agetwogrps_model3_1"))
out.agetwogrps_3_2 = surv_effmod_output3(matched_agetwogrps, times = times, timecut = c(2)*365.25,                   type = "both", filename = paste0(dir_out, "subgroup/interaction/agetwogrps_model3_2"))
out.agetwogrps_3_3 = surv_effmod_output3(matched_agetwogrps, times = times, timecut = c(1, 2, 5)*365.25,             type = "both", filename = paste0(dir_out, "subgroup/interaction/agetwogrps_model3_3"))
out.agetwogrps_3_4 = surv_effmod_output3(matched_agetwogrps, times = times, timecut = c(1, 2, 5, 10)*365.25,         type = "both", filename = paste0(dir_out, "subgroup/interaction/agetwogrps_model3_4"))

print("Running agetwogrps1")
out.agetwogrps1_1   = surv_output1(matched_agetwogrps1, times = times, type = "both", filename = paste0(dir_out, "subgroup/stratification/agetwogrps1_model1"))
out.agetwogrps1_3_1 = surv_output3(matched_agetwogrps1, times = times, timecut = c(1)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/agetwogrps1_model3_1"))
out.agetwogrps1_3_2 = surv_output3(matched_agetwogrps1, times = times, timecut = c(2)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/agetwogrps1_model3_2"))
out.agetwogrps1_3_3 = surv_output3(matched_agetwogrps1, times = times, timecut = c(1, 2, 5)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/agetwogrps1_model3_3"))
out.agetwogrps1_3_4 = surv_output3(matched_agetwogrps1, times = times, timecut = c(1, 2, 5, 10)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/agetwogrps1_model3_4"))

print("Running agetwogrps0")
out.agetwogrps0_1   = surv_output1(matched_agetwogrps0, times = times, type = "both", filename = paste0(dir_out, "subgroup/stratification/agetwogrps0_model1"))
out.agetwogrps0_3_1 = surv_output3(matched_agetwogrps0, times = times, timecut = c(1)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/agetwogrps0_model3_1"))
out.agetwogrps0_3_2 = surv_output3(matched_agetwogrps0, times = times, timecut = c(2)*365.25,           type = "both", filename = paste0(dir_out, "subgroup/stratification/agetwogrps0_model3_2"))
out.agetwogrps0_3_3 = surv_output3(matched_agetwogrps0, times = times, timecut = c(1, 2, 5)*365.25,     type = "both", filename = paste0(dir_out, "subgroup/stratification/agetwogrps0_model3_3"))
out.agetwogrps0_3_4 = surv_output3(matched_agetwogrps0, times = times, timecut = c(1, 2, 5, 10)*365.25, type = "both", filename = paste0(dir_out, "subgroup/stratification/agetwogrps0_model3_4"))

toc = Sys.time()
toc - tic
sink()

# ==============================================================================
# Step 3. Bootstrapping for variance estimation
# ==============================================================================

# see 05-subgroup_boot_spec13.R; 05-subgroup_boot_spec12.R; 05-subgroup_boot_spec14.R