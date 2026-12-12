
source("00-libraries.R")
source("02-match_helper.R")

dir_out_coxph    = file.path(dir_out, "survival_mort/coxph/")
dir_out_timedep  = file.path(dir_out, "survival_mort/timedep/")

# ==============================================================================
# Step 0. Data preparation  
# ==============================================================================

if (dirName == "exact00") {
  matchSpec = spec00
} else if (dirName == "exact01") {
  matchSpec = spec01
} else if (dirName == "exact02") {
  matchSpec = spec02
} else if (dirName == "exact03"){
  matchSpec = spec03
} else if (dirName == "exact04"){
  matchSpec = spec04
} else if (dirName == "exact05"){
  matchSpec = spec05
} else if (dirName == "exact06") {
  matchSpec = spec06
} else if (dirName == "exact07"){
  matchSpec = spec07
} else if (dirName == "exact08"){
  matchSpec = spec08
} else if (dirName == "exact09"){
  matchSpec = spec09
} else if (dirName == "exact10"){
  matchSpec = spec10
} else if (dirName == "exact11"){
  matchSpec = spec11
} else if (dirName == "exact12"){
  matchSpec = spec12
} else if (dirName == "exact13"){
  matchSpec = spec13
} else if (dirName == "exact14"){
  matchSpec = spec14
}  else if (dirName == "exact15"){
  matchSpec = spec15
} 

# Output directory for this specification (e.g. exact13 -> .../survival_mort/spec13/); overrides the root dir_out
dir_out = file.path(dir_out, "survival_mort", sub("exact", "spec", dirName), "")

matched = readRDS(paste0(dir_matched,"byMonth/mth_", dirName, "_1to",matchedratio,"_matched.RDS")) # fast



# tidy up the data
matched = matched %>%  mutate(sex = as.factor(sex),
                              bmi = as.numeric(bmi),
                              bmi_cat  = as.factor(bmi_cat),
                              # bmi_cat2 = as.factor(bmi_cat2),
                              smoking  = as.factor(smoking),
                              smoke_cat2 = as.factor(smoke_cat2),
                              smoke_cat3 = as.factor(smoke_cat3),
                              smoke_cat4 = as.factor(smoke_cat4),
                              drinking  = as.factor(drinking),
                              education = as.factor(education),
                              educ_cat2 = as.factor(educ_cat2),
                              income     = as.numeric(income),
                              income_cat = as.factor(income_cat),
                              # income_cat2 = as.factor(income_cat2),
                              age = as.numeric(age),
                              age_cat = as.factor(age_cat)) %>%
  rename_with(., ~ tolower(gsub("\\..*", "", .x)), ends_with(".status")) %>%
  mutate(tend.date   = as.Date("2020-12-31", format = "%Y-%m-%d"),
         tstart.date = as.Date(TBever.date, format = "%Y-%m-%d"),
         death.Date  = as.Date(death.date, format = "%Y-%m-%d"))

# insert start date for matched controls 
matched = matched %>% group_by(matchMth_ind, subclass) %>% mutate(tstart.date = min(TBever.date[!is.na(TBever.date)]))

# code survival analysis variables
matched = matched %>% mutate(death = case_when(death.Date <= tend.date ~ 1,
                                               TRUE ~ 0),
                             tend.date = case_when(death == 1 ~ death.Date,
                                                   death == 0 ~ tend.date),
                             time = as.numeric(tend.date - tstart.date))


# combine some smoking levels 
levels(matched$smoke_cat4) = c("1" , "2",  "6", "6", "6" ,"12" ,"18")

# code survival analysis variables # only comment this when using older (before spec07) matched data for code testing 
# matched4 = matched %>% mutate(death = case_when(death.Date <= tend.date & death.Date > tstart.date ~ 1,
#                                                  TRUE ~ 0),
#                                tend.date = case_when(death == 1 ~ death.Date,
#                                                 death == 0 & death.Date< tstart.date ~ tstart.date,
#                                                 TRUE ~ tend.date),
#                                time = as.numeric(tend.date - tstart.date)) 


# re-calculate weights because we only attained matches that have a full 1:3 match
matched$weights = 1

# specify variables for covariate adjustment
covars_set1 = c("age", "sex", "bmi_cat3", "smoke_cat4", "educ_cat2",  
               "copd", "bronc", "lungc", "cvd", "htn", "dm", "ckd",  "cancer", "immuno", "immunoRx")

covars_set2 = c("age", "sex", "bmi_cat3", 
                "copd", "bronc", "lungc", "cvd", "htn", "dm", "ckd",  "cancer", "immuno", "immunoRx")

covars_set3 = c("age", "sex", "bmi_cat3", "smoke_cat4", "educ_cat2",  "drinking", "income_cat",
                "copd", "bronc", "cvd", "htn", "dm", "ckd",  "cancer", "immuno", "immunoRx")

covars_set0 = c("age", 'sex')

covars_set15 = c("age", "sex", "bmi_cat3", "smoke_cat4", "educ_cat2")

if (dirName == "exact12"){
  covars_set = covars_set2
 } else if (dirName == "exact13"){
   covars_set = covars_set1
 } else if (dirName == "exact14"){
   covars_set = covars_set3
 }  

# ==============================================================================
# Step 1. Run Hazards Model and Calculate Survival Difference
# ==============================================================================

# # Useful functions for survival analyses ---------------------------------------
# 
# # unadjusted
# get_coxph_output0 = function(matched_dat){
#   
#   out = coxph(Surv(time, death) ~  t_ind, data = matched_dat, weights = weights, cluster = subclass, robust = TRUE)
#   return(out)
# }
# 
# # adjusted
# get_coxph_output1 = function(matched_dat, covariates_set){
#   
#   out = coxph( as.formula(paste("Surv(time, death) ~", paste(c("t_ind", covariates_set), collapse = "+" ))), 
#                data = matched_dat, weights = weights, cluster = subclass, robust = TRUE)
#   return(out)
# }
# 
# 
# get_timedep.strat_output0 = function(matched_dat, timecut){
#   
#   dat = matched_dat %>% filter(! time == 0) %>% select(-c(tstart, tstop, tstart.date, tend.date, death.Date, TBever.date))
#   dat2 = survSplit(Surv(time, death) ~ ., data = dat, cut = timecut, episode = "tgroup", id = "id")
#   out = coxph(Surv(tstart, time, death) ~ t_ind:strata(tgroup), weights = weights, cluster = subclass, data = dat2)
#   return(out)
# }
# 
# get_timedep.strat_output1 = function(matched_dat, covariates_set, timecut){
#   
#   dat = matched_dat %>% filter(! time == 0) %>% select(-c(tstart, tstop, tstart.date, tend.date, death.Date, TBever.date))
#   dat2 = survSplit(Surv(time, death) ~ ., data = dat, cut = timecut, episode = "tgroup", id = "id")
#   out = coxph(as.formula(paste("Surv(tstart, time, death) ~ ", paste(c("t_ind:strata(tgroup)", covariates_set), collapse = "+"))),
#               data = dat2, weights = weights, cluster = subclass, robust = TRUE)
#   return(out)
# }

surv_output1 = function(data, times, type, filename, boot = FALSE){
  
  if(boot){type = "both"}
  
  d = data
  
  # fit of hazards model 
  fit = coxph(Surv(time, death) ~  t_ind, data = d, cluster = subclass, robust = TRUE)
  HR = exp(fit$coefficients["t_ind"]); names(HR) = NULL
  
  if(!boot){saveRDS(fit, paste0(filename,"_fit.RDS"))}
  
  if (type == "both"){
    # G-computation # 
    # subset to treated units for ATT
    d1 = subset(d, t_ind == 1)
    
    # data to estimate potential outcomes
    d0 = transform(d1, t_ind = 0)
    
    # estimate potential outcomes
    p0 = survfit(fit, newdata = d0[1,])
    p1 = survfit(fit, newdata = d1[1,])
    
    p0_surv = summary(p0, times = times)
    p1_surv = summary(p1, times = times)
  }
 
  if(!boot){
    out = data.frame(times = times, 
                     p0_surv = p0_surv$surv,
                     p1_surv = p1_surv$surv,
                     survdiff = p0_surv$surv - p1_surv$surv,
                     survratio = p1_surv$surv / p0_surv$surv)
    
    p0_surv["newdata"] = p0_surv["call"] = p0_surv[["table"]] = NULL
    p1_surv["newdata"] = p1_surv["call"] = p1_surv[["table"]] = NULL
    
    saveRDS(p0_surv, paste0(filename, "_p0surv.RDS"))
    saveRDS(p1_surv, paste0(filename, "_p1surv.RDS"))
    saveRDS(out, paste0(filename, "_margeff.RDS"))
    
    if(type == "fit"){
      return(fit = fit)
    } else if (type == "marginal") {
      return(out = out)
    } else if (type == "both") {
      return(list(fit = fit, marginal = out))
    }
  } else {
    out = data.frame(HR = HR,
                     times = times,
                     p0_surv = p0_surv$surv,
                     p1_surv = p1_surv$surv,
                     survdiff = p0_surv$surv - p1_surv$surv,
                     survratio = p1_surv$surv / p0_surv$surv)
    
    return(out)
  }
  
}

surv_output2 = function(data, covars_set, times, type, filename, boot = FALSE){
  
  if(boot){type = "both"}
  # extract units corresponding to selected pairs
  d = data
  
  # fit of hazards model 
  fit =  coxph( as.formula(paste("Surv(time, death) ~", paste(c("t_ind", covars_set), collapse = "+" ))), 
                data = d, weights = weights, cluster = subclass, robust = TRUE)
  aHR = exp(fit$coefficients["t_ind"]); names(aHR) = NULL
  
  if(!boot){saveRDS(fit, paste0(filename,"_fit.RDS"))}
  
  if(type == "both"){
    # G-computation # 
    # subset to treated units for ATT
    d1 = subset(d, t_ind == 1)
    
    # data to estimate potential outcomes
    d0 = transform(d1, t_ind = 0)
    
    # estimate potential outcomes
    p0 = survfit(fit, newdata = d0)
    p1 = survfit(fit, newdata = d1)
    
    p0_surv = summary(p0, times = times)
    p1_surv = summary(p1, times = times)
  }
  
  if(!boot){
    out = data.frame(times = times, 
                     p0_surv = rowMeans(p0_surv$surv),
                     p1_surv = rowMeans(p1_surv$surv),
                     survdiff = rowMeans(p0_surv$surv - p1_surv$surv),
                     survratio = rowMeans(p1_surv$surv / p0_surv$surv))
    
    p0_surv["newdata"] = p0_surv["call"] = p0_surv[["table"]] = NULL
    p1_surv["newdata"] = p1_surv["call"] = p1_surv[["table"]] = NULL
    
    saveRDS(p0_surv, paste0(filename, "_p0surv.RDS"))
    saveRDS(p1_surv, paste0(filename, "_p1surv.RDS"))
    saveRDS(out, paste0(filename, "_margeff.RDS"))
    
    if(type == "fit"){
      return(fit = fit)
    } else if (type == "marginal") {
      return(out = out)
    } else if (type == "both") {
      return(list(fit = fit, marginal = out))
    }
  } else {
    out = data.frame(times = times, 
                     aHR = aHR,
                     p0_surv = rowMeans(p0_surv$surv),
                     p1_surv = rowMeans(p1_surv$surv),
                     survdiff = rowMeans(p0_surv$surv - p1_surv$surv),
                     survratio = rowMeans(p1_surv$surv / p0_surv$surv))
    return(out)
  }
  
} 

# Time-varying effect estimate
surv_output3 = function(data, times, timecut, type, filename, boot = FALSE){
  
  if(boot){type = "both"}
  d = data
  
  # fit of hazards model 
  timecut   = timecut
  dat       = d %>% dplyr::select(-c(tstart, tstop, tstart.date, tend.date, death.Date, TBever.date))
  dat_split = survSplit(Surv(time, death) ~ ., data = dat, cut = timecut, episode = "tgroup", id = "id")
  fit       = coxph(Surv(tstart, time, death) ~ t_ind:strata(tgroup), weights = weights, cluster = subclass, data = dat_split)
  
  HR = exp(as.numeric(coef(fit)))   
  
  if(!boot){saveRDS(fit, paste0(filename,"_fit.RDS"))}
  
  if(type %in% c("both", "marginal")){
    # G-computation #
    
    # Modify dataset to calculate marginal survivor functions
    # subset matched data to cases
    dat2  = dat %>% filter(t_ind == 1) %>% mutate(time = 365.25*15, death = 0)
    dat2_split = survSplit(Surv(time, death) ~ ., data = dat2, cut = timecut, episode = "tgroup", id = "id")
    
    # subset to treated units for ATT
    d1 = subset(dat2_split, t_ind == 1) # make the data smaller to save time. Everyone is going to have the same predicted values anyways
    
    # data to estimate potential outcomes
    d0 = transform(d1, t_ind = 0)
    
    # estimate potential outcomes
    p0 = survfit(fit, newdata = d0[d0$id == 1,], id = d0[d0$id == 1,]$id)  
    p1 = survfit(fit, newdata = d1[d1$id == 1,], id = d1[d1$id == 1,]$id) 
    
    p0_surv = summary(p0, times = times)
    p1_surv = summary(p1, times = times)
  }
  
  if(!boot){
    out = data.frame(times = times,
                     p0_surv = p0_surv$surv,
                     p1_surv = p1_surv$surv,
                     survdiff = p0_surv$surv - p1_surv$surv,
                     survratio = p1_surv$surv / p0_surv$surv)
    
    p0_surv["newdata"] = p0_surv["call"] = p0_surv[["table"]] = NULL
    p1_surv["newdata"] = p1_surv["call"] = p1_surv[["table"]] = NULL
    
    saveRDS(p0_surv, paste0(filename, "_p0surv.RDS"))
    saveRDS(p1_surv, paste0(filename, "_p1surv.RDS"))
    saveRDS(out, paste0(filename, "_margeff.RDS"))
    
    if(type == "fit"){
      return(fit = fit)
    } else if (type == "marginal") {
      return(marginal = out)
    } else if (type == "both") {
      return(list(fit = fit, marginal = out))
    }
  } else {
    out = data.frame(timecut = c(0, timecut),
                     HR = HR,
                     times = times,
                     p0_surv = p0_surv$surv,
                     p1_surv = p1_surv$surv,
                     survdiff = p0_surv$surv - p1_surv$surv,
                     survratio = p1_surv$surv / p0_surv$surv)
    return(out)
  }
} 

surv_output4 = function(data, covars_set, times, timecut, type, filename, boot = FALSE){
  
  if(boot){type = "both"}
  
  d = data
  
  # fit of hazards model 
  timecut   = timecut
  dat       = d %>% dplyr::select(-c(tstart, tstop, tstart.date, tend.date, death.Date, TBever.date))
  dat_split = survSplit(Surv(time, death) ~ ., data = dat, cut = timecut, episode = "tgroup", id = "id")
  fit       = coxph(as.formula(paste("Surv(tstart, time, death) ~ ", paste(c("t_ind:strata(tgroup)", covars_set), collapse = "+"))),
                    data = dat_split, weights = weights, cluster = subclass, robust = TRUE)
  
  HR1 = fit$coef %>% t() %>% as.data.frame() %>% rowSums() %>% exp()
  HR0 = fit$coef %>% t() %>% as.data.frame() %>% select(., starts_with("t_ind:strata(tgroup)")) %>% rowSums() %>% exp()
  
  if(!boot){saveRDS(fit, paste0(filename,"_fit.RDS"))}
  
  if (type == "both"){
    # G-computation # 
    
    # Modify dataset to calculate marginal survivor functions
    # subset matched data to cases
    dat2  = dat %>% filter(t_ind == 1) %>% mutate(time = 365.25*15, death = 0)
    dat2_split = survSplit(Surv(time, death) ~ ., data = dat2, cut = timecut, episode = "tgroup", id = "id")
    
    # subset to treated units for ATT
    d1 = subset(dat2_split, t_ind == 1) # make the data smaller to save time. Everyone is going to have the same predicted values anyways
    
    # data to estimate potential outcomes
    d0 = transform(d1, t_ind = 0)
    
    # estimate potential outcomes
    p0 = survfit(fit, newdata = d0, id = d0$id, conf.int = F) 
    p1 = survfit(fit, newdata = d1, id = d1$id, conf.int = F) 
    
    time.start = Sys.time()
    p0_surv = summary(p0, times = times)  # 14.4 mins
    p1_surv = summary(p1, times = times)
    time.end = Sys.time() }
  
  if(!boot) {
    temp = data.frame(time = p0_surv$time, 
                      p0_surv = p0_surv$surv,
                      p1_surv = p1_surv$surv,
                      survdiff = p0_surv$surv - p1_surv$surv,
                      survratio = p1_surv$surv / p0_surv$surv)
    
    out = temp %>% group_by(time) %>% summarise(time = mean(time), 
                                                p0_surv = mean(p0_surv),
                                                p1_surv = mean(p1_surv),
                                                survdiff = mean(survdiff),
                                                survratio = mean(survratio))
    
    p0_surv["newdata"] = p0_surv["call"] = p0_surv[["table"]] = NULL
    p1_surv["newdata"] = p1_surv["call"] = p1_surv[["table"]] = NULL
    
    saveRDS(p0_surv, paste0(filename, "_p0surv.RDS"))
    saveRDS(p1_surv, paste0(filename, "_p1surv.RDS"))
    saveRDS(out, paste0(filename, "_margeff.RDS"))
    
    if(type == "fit"){
      return(fit = fit)
    } else if (type == "marginal") {
      return(out = out)
    } else if (type == "both") {
      return(list(fit = fit, marginal = out))
    } } else {
      temp = data.frame(time = p0_surv$time, 
                        p0_surv = p0_surv$surv,
                        p1_surv = p1_surv$surv,
                        survdiff = p0_surv$surv - p1_surv$surv,
                        survratio = p1_surv$surv / p0_surv$surv)
      
      out = temp %>% group_by(time) %>% summarise(time = mean(time), 
                                                  HR1 = HR1,
                                                  HR0 = HR0,
                                                  p0_surv = mean(p0_surv),
                                                  p1_surv = mean(p1_surv),
                                                  survdiff = mean(survdiff),
                                                  survratio = mean(survratio))
      
      return(out)
  }
} 


surv_effmod_output1 = function(data, times, type,  filename, boot = FALSE){
  
  if(boot){type = "both"}
  
  d = data
  f = as.formula(paste0("Surv(time, death) ~ t_ind*effmodifier"))
  
  # fit of hazards model 
  fit = coxph(f, data = d , cluster = subclass, robust = TRUE)
  
  d_relevel = d
  d_relevel$effmodifier = relevel(d_relevel$effmodifier, ref = "0")
  
  fit_relevel = coxph(f, data = d_relevel, cluster = subclass, robust = TRUE) # for effmodifier originally coded as 1 (level 1, l1)
  
  if(!boot){saveRDS(list(fit_level1 = fit, fit_level0 = fit_relevel), paste0(filename,"_fit.RDS"))}
  
  HR1 = exp(as.numeric(coef(fit)["t_ind"]))
  HR0 = exp(as.numeric(coef(fit_relevel)["t_ind"]))
  
  HR = cbind(HR1 = HR1, HR0 = HR0)
  
  if (boot | type == "both" ){
    # G-computation # 
    # subset to treated units for ATT
    d1_l0 = subset(d, t_ind == 1 & effmodifier == 0)  # subset to those with TB disease, and with negative smear, negative xres1, no cavity, no txcomp, female, etc. 
    d1_l1 = subset(d, t_ind == 1 & effmodifier == 1)  # subset to those with TB disease, and with positive smear, positive xres1, cavity, txcomp, male, etc
    # the same as subset(d, t_ind == 1 & effmoedifier == 1)
    # coding it this way just to keep track which fitted coxph model to use
    # data to estimate potential outcomes
    d0_l1 = transform(d1_l1, t_ind = 0)
    d0_l0 = transform(d1_l0, t_ind = 0)
    
    # estimate potential outcomes
    p1_l0 = survfit(fit_relevel, newdata = d1_l0[1,])
    p0_l0 = survfit(fit_relevel, newdata = d0_l0[1,])
    
    p1_l1 = survfit(fit, newdata = d1_l1[1,])
    p0_l1 = survfit(fit, newdata = d0_l1[1,])
    
    p1_l0_surv = summary(p1_l0, times = times)
    p0_l0_surv = summary(p0_l0, times = times)
    
    p1_l1_surv = summary(p1_l1, times = times)
    p0_l1_surv = summary(p0_l1, times = times)
  }
 
  
  if (!boot){
    out = data.frame(times = times, 
                     p1_l1_surv = p1_l1_surv$surv, # observed
                     p0_l1_surv = p0_l1_surv$surv, # counterfactual
                     p1_l0_surv = p1_l0_surv$surv, # observed
                     p0_l0_surv = p0_l0_surv$surv, # counterfactual
                     survdiff_l1 = p0_l1_surv$surv - p1_l1_surv$surv,
                     survdiff_l0 = p0_l0_surv$surv - p1_l0_surv$surv,
                     survratio_l1 = p1_l1_surv$surv / p0_l1_surv$surv,
                     survratio_l0 = p1_l0_surv$surv / p0_l0_surv$surv)
    
    saveRDS(out, paste0(filename, "_margeff.RDS"))
    
    if(type == "fit"){
      return(list(fit_level1 = fit, fit_level0 = fit_relevel))
    } else if (type == "both") {
      return(list(fit_level1 = fit, fit_level0 = fit_relevel, HR = HR, marginal = out))
    }
    
  } else {
    out = data.frame(times = times, 
                     HR1 = HR1,
                     HR0 = HR0,
                     p1_l1_surv = p1_l1_surv$surv, # observed
                     p0_l1_surv = p0_l1_surv$surv, # counterfactual
                     p1_l0_surv = p1_l0_surv$surv, # observed
                     p0_l0_surv = p0_l0_surv$surv, # counterfactual
                     survdiff_l1 = p0_l1_surv$surv - p1_l1_surv$surv,
                     survdiff_l0 = p0_l0_surv$surv - p1_l0_surv$surv,
                     survratio_l1 = p1_l1_surv$surv / p0_l1_surv$surv,
                     survratio_l0 = p1_l0_surv$surv / p0_l0_surv$surv)
    
    return(out)
  }
}



surv_effmod_output1_age = function(data, times, type,  filename, boot = FALSE){
  
  if(boot){type = "both"}
  
  d = data
  f = as.formula(paste0("Surv(time, death) ~ t_ind*effmodifier"))
  
  # fit of hazards model 
  fit = coxph(f, data = d , cluster = subclass, robust = TRUE)
  
  d_relevel1 = d_relevel2 = d_relevel4 = d
  d_relevel1$effmodifier = relevel(d_relevel1$effmodifier, ref = "1")
  d_relevel2$effmodifier = relevel(d_relevel2$effmodifier, ref = "2")
  d_relevel4$effmodifier = relevel(d_relevel4$effmodifier, ref = "4")
  
  
  fit_relevel1 = coxph(f, data = d_relevel1, cluster = subclass, robust = TRUE) 
  fit_relevel2 = coxph(f, data = d_relevel2, cluster = subclass, robust = TRUE)  
  fit_relevel4 = coxph(f, data = d_relevel4, cluster = subclass, robust = TRUE)  
  
  if(!boot){saveRDS(list(fit_level1 = fit_relevel1, fit_level2 = fit_relevel2, fit_level2 = fit, fit_level4 = fit_relevel4), paste0(filename,"_fit.RDS"))}
  
  HR1 = exp(as.numeric(coef(fit_relevel1)["t_ind"]))
  HR2 = exp(as.numeric(coef(fit_relevel2)["t_ind"]))
  HR3 = exp(as.numeric(coef(fit)["t_ind"]))
  HR4 = exp(as.numeric(coef(fit_relevel4)["t_ind"]))
  
  HR = cbind(HR1 = HR1, HR2 = HR2, HR3 = HR3, HR4 = HR4)
  
  if (type == "both" | boot){
    # G-computation # 
    # subset to treated units for ATT
    d1_l1 = subset(d, t_ind == 1 & effmodifier == 1)   
    d1_l2 = subset(d, t_ind == 1 & effmodifier == 2)   
    d1_l3 = subset(d, t_ind == 1 & effmodifier == 3)   
    d1_l4 = subset(d, t_ind == 1 & effmodifier == 4)   
    
    # the same as subset(d, t_ind == 1 & effmoedifier == 1)
    # coding it this way just to keep track which fitted coxph model to use
    # data to estimate potential outcomes
    d0_l1 = transform(d1_l1, t_ind = 0)
    d0_l2 = transform(d1_l2, t_ind = 0)
    d0_l3 = transform(d1_l3, t_ind = 0)
    d0_l4 = transform(d1_l4, t_ind = 0)
    
    # estimate potential outcomes
    p1_l1 = survfit(fit_relevel1, newdata = d1_l1[1,])
    p0_l1 = survfit(fit_relevel1, newdata = d0_l1[1,])
    
    p1_l2 = survfit(fit_relevel2, newdata = d1_l2[1,])
    p0_l2 = survfit(fit_relevel2, newdata = d0_l2[1,])
    
    p1_l3 = survfit(fit, newdata = d1_l3[1,])
    p0_l3 = survfit(fit, newdata = d0_l3[1,])
    
    p1_l4 = survfit(fit_relevel4, newdata = d1_l4[1,])
    p0_l4 = survfit(fit_relevel4, newdata = d0_l4[1,])
    
    p1_l1_surv = summary(p1_l1, times = times)
    p0_l1_surv = summary(p0_l1, times = times)
    
    p1_l2_surv = summary(p1_l2, times = times)
    p0_l2_surv = summary(p0_l2, times = times)
    
    p1_l3_surv = summary(p1_l3, times = times)
    p0_l3_surv = summary(p0_l3, times = times)
    
    p1_l4_surv = summary(p1_l4, times = times)
    p0_l4_surv = summary(p0_l4, times = times)
  }
  
  
  if (!boot){
    out = data.frame(times = times, 
                     p1_l1_surv = p1_l1_surv$surv, # observed
                     p0_l1_surv = p0_l1_surv$surv, # counterfactual
                     p1_l2_surv = p1_l2_surv$surv, # observed
                     p0_l2_surv = p0_l2_surv$surv, # counterfactual
                     p1_l3_surv = p1_l3_surv$surv, # observed
                     p0_l3_surv = p0_l3_surv$surv, # counterfactual
                     p1_l4_surv = p1_l4_surv$surv, # observed
                     p0_l4_surv = p0_l4_surv$surv, # counterfactual
                     
                     survdiff_l1 = p0_l1_surv$surv - p1_l1_surv$surv,
                     survdiff_l2 = p0_l2_surv$surv - p1_l2_surv$surv,
                     survdiff_l3 = p0_l3_surv$surv - p1_l3_surv$surv,
                     survdiff_l4 = p0_l4_surv$surv - p1_l4_surv$surv,
                     
                     survratio_l1 = p1_l1_surv$surv / p0_l1_surv$surv,
                     survratio_l2 = p1_l2_surv$surv / p0_l2_surv$surv,
                     survratio_l3 = p1_l3_surv$surv / p0_l3_surv$surv,
                     survratio_l4 = p1_l4_surv$surv / p0_l4_surv$surv)
    
    saveRDS(out, paste0(filename, "_margeff.RDS"))
    
    if(type == "fit"){
      return(fit = fit)
    } else if (type == "both") {
      return(list(fit_level1 = fit_relevel1, fit_level2 = fit_relevel2, fit_level3 = fit, fit_level4 = fit_relevel4, HR = HR, marginal = out))
    }
    
  } else {
    out = data.frame(times = times, 
                     HR1 = HR1,
                     HR2 = HR2,
                     HR3 = HR3,
                     HR4 = HR4,
                     
                     p1_l1_surv = p1_l1_surv$surv, # observed
                     p0_l1_surv = p0_l1_surv$surv, # counterfactual
                     p1_l2_surv = p1_l2_surv$surv, # observed
                     p0_l2_surv = p0_l2_surv$surv, # counterfactual
                     p1_l3_surv = p1_l3_surv$surv, # observed
                     p0_l3_surv = p0_l3_surv$surv, # counterfactual
                     p1_l4_surv = p1_l4_surv$surv, # observed
                     p0_l4_surv = p0_l4_surv$surv, # counterfactual
                     
                     survdiff_l1 = p0_l1_surv$surv - p1_l1_surv$surv,
                     survdiff_l2 = p0_l2_surv$surv - p1_l2_surv$surv,
                     survdiff_l3 = p0_l3_surv$surv - p1_l3_surv$surv,
                     survdiff_l4 = p0_l4_surv$surv - p1_l4_surv$surv,
                     
                     survratio_l1 = p1_l1_surv$surv / p0_l1_surv$surv,
                     survratio_l2 = p1_l2_surv$surv / p0_l2_surv$surv,
                     survratio_l3 = p1_l3_surv$surv / p0_l3_surv$surv,
                     survratio_l4 = p1_l4_surv$surv / p0_l4_surv$surv)
    return(out)
  }
}


# Time-varying effect estimatse
surv_effmod_output3 = function(data, times, timecut, type, filename, boot = FALSE){
  
  if(boot){type = "both"}
  
  d = data
  
  # fit of hazards model 
  timecut   = timecut
  dat       = d %>% dplyr::select(-c(tstart, tstop, tstart.date, tend.date, death.Date, TBever.date))
  dat_split = survSplit(Surv(time, death) ~ ., data = dat, cut = timecut, episode = "tgroup", id = "id")
  fit       = coxph(Surv(tstart, time, death) ~ (t_ind*effmodifier):strata(tgroup), weights = weights, cluster = subclass, data = dat_split)
  
  dat_split_relevel = dat_split
  dat_split_relevel$effmodifier = relevel(dat_split_relevel$effmodifier, ref = "0")
  
  fit_relevel = coxph(Surv(tstart, time, death) ~ (t_ind*effmodifier):strata(tgroup), weights = weights, cluster = subclass, data = dat_split_relevel)
  
  if(!boot){saveRDS(list(fit_level1 = fit, fit_level0 = fit_relevel), paste0(filename,"_fit.RDS"))}
  
  HR1 = exp(as.numeric(coef(fit)[1:(length(timecut) + 1)]))
  HR0 = exp(as.numeric(coef(fit_relevel))[1:(length(timecut)+1)])
  
  HR = cbind(timecut = c(0, timecut), HR1 = HR1, HR0 = HR0)
  
  if (type == "both" | boot){
    # G-computation #
    
    # Modify dataset to calculate marginal survivor functions
    # subset matched data to cases
    dat2  = dat %>% filter(t_ind == 1) %>% mutate(time = 365.25*15, death = 0)
    dat2_split = survSplit(Surv(time, death) ~ ., data = dat2, cut = timecut, episode = "tgroup", id = "id")
    
    # subset to treated units for ATT
    d1_l0 = subset(dat2_split, t_ind == 1 & effmodifier == 0) # with TB, with negative smear, cavity, culture, no txcomp, female
    d1_l1 = subset(dat2_split, t_ind == 1 & effmodifier == 1) # with TB, with positive smear, cavity, culture, txcomp, male
    
    # data to estimate potential outcomes
    d0_l0 = transform(d1_l0, t_ind = 0)
    d0_l1 = transform(d1_l1, t_ind = 0)
    
    # estimate potential outcomes
    p0_l0 = survfit(fit_relevel, newdata = d0_l0[d0_l0$id == min(d0_l0$id),], id = d0_l0[d0_l0$id == min(d0_l0$id),]$id)  
    p1_l0 = survfit(fit_relevel, newdata = d1_l0[d1_l0$id == min(d1_l0$id),], id = d1_l0[d1_l0$id == min(d1_l0$id),]$id) 
    
    p0_l1 = survfit(fit_relevel, newdata = d0_l1[d0_l1$id == min(d0_l1$id),], id = d0_l1[d0_l1$id == min(d0_l1$id),]$id)  
    p1_l1 = survfit(fit_relevel, newdata = d1_l1[d1_l1$id == min(d1_l1$id),], id = d1_l1[d1_l1$id == min(d1_l1$id),]$id)  
    
    p0_l0_surv = summary(p0_l0, times = times)
    p1_l0_surv = summary(p1_l0, times = times)
    
    p0_l1_surv = summary(p0_l1, times = times)
    p1_l1_surv = summary(p1_l1, times = times)
  }
  
  if (!boot){
    out = data.frame(times = times,
                     p1_l1_surv = p1_l1_surv$surv, # observed
                     p0_l1_surv = p0_l1_surv$surv, # counterfactual
                     p1_l0_surv = p1_l0_surv$surv, # observed
                     p0_l0_surv = p0_l0_surv$surv, # counterfactual
                     survdiff_l1 = p0_l1_surv$surv - p1_l1_surv$surv,
                     survdiff_l0 = p0_l0_surv$surv - p1_l0_surv$surv,
                     survratio_l1 = p1_l1_surv$surv / p0_l1_surv$surv,
                     survratio_l0 = p1_l0_surv$surv / p0_l0_surv$surv)
    
    
    saveRDS(out, paste0(filename, "_margeff.RDS"))
    
    if(type == "fit"){
      return(fit = fit)
    } else if (type == "both") {
      return(list(fit_level1 = fit, fit_level0 = fit_relevel, HR = HR, marginal = out))
    }
    
  } else {
    
    out = data.frame(times = times,
                     HR1 = HR1,
                     HR0 = HR0,
                     p1_l1_surv = p1_l1_surv$surv, # observed
                     p0_l1_surv = p0_l1_surv$surv, # counterfactual
                     p1_l0_surv = p1_l0_surv$surv, # observed
                     p0_l0_surv = p0_l0_surv$surv, # counterfactual
                     survdiff_l1 = p0_l1_surv$surv - p1_l1_surv$surv,
                     survdiff_l0 = p0_l0_surv$surv - p1_l0_surv$surv,
                     survratio_l1 = p1_l1_surv$surv / p0_l1_surv$surv,
                     survratio_l0 = p1_l0_surv$surv / p0_l0_surv$surv)
    return(out)
  }
} 

# Time-varying effect estimatse
surv_effmod_output3_age = function(data, times, timecut, type, filename, boot = FALSE){
  
  if(boot){type = "both"}
  
  d = data
  
  # fit of hazards model 
  timecut   = timecut
  dat       = d %>% dplyr::select(-c(tstart, tstop, tstart.date, tend.date, death.Date, TBever.date))
  dat_split = survSplit(Surv(time, death) ~ ., data = dat, cut = timecut, episode = "tgroup", id = "id")
  fit       = coxph(Surv(tstart, time, death) ~ (t_ind*effmodifier):strata(tgroup), weights = weights, cluster = subclass, data = dat_split)
  
  dat_split_relevel1 = dat_split_relevel2 = dat_split_relevel4 = dat_split
  dat_split_relevel1$effmodifier = relevel(dat_split_relevel1$effmodifier, ref = "1")
  dat_split_relevel2$effmodifier = relevel(dat_split_relevel2$effmodifier, ref = "2")
  dat_split_relevel4$effmodifier = relevel(dat_split_relevel4$effmodifier, ref = "4")
  
  
  fit_relevel1 = coxph(Surv(tstart, time, death) ~ (t_ind*effmodifier):strata(tgroup), weights = weights, cluster = subclass, data = dat_split_relevel1)
  fit_relevel2 = coxph(Surv(tstart, time, death) ~ (t_ind*effmodifier):strata(tgroup), weights = weights, cluster = subclass, data = dat_split_relevel2)
  fit_relevel4 = coxph(Surv(tstart, time, death) ~ (t_ind*effmodifier):strata(tgroup), weights = weights, cluster = subclass, data = dat_split_relevel4)
  
  if(!boot){saveRDS(list(fit_level1 = fit_relevel1, fit_level2 = fit_relevel2, fit_level3 = fit, fit_level4 = fit_relevel4), paste0(filename,"_fit.RDS"))}
  
  HR1 = exp(as.numeric(coef(fit_relevel1))[1:(length(timecut)+1)])
  HR2 = exp(as.numeric(coef(fit_relevel2))[1:(length(timecut)+1)])
  HR3 = exp(as.numeric(coef(fit))[1:(length(timecut)+1)])
  HR4 = exp(as.numeric(coef(fit_relevel4))[1:(length(timecut)+1)])
  
  HR = cbind(timecut = c(0, timecut), HR1 = HR1, HR2 = HR2, HR3 = HR3, HR4 = HR4)
  
  if (type == "both" | boot){
    # G-computation #
    
    # Modify dataset to calculate marginal survivor functions
    # subset matched data to cases
    dat2  = dat %>% filter(t_ind == 1) %>% mutate(time = 365.25*15, death = 0)
    dat2_split = survSplit(Surv(time, death) ~ ., data = dat2, cut = timecut, episode = "tgroup", id = "id")
    
    # subset to treated units for ATT
    d1_l1 = subset(dat2_split, t_ind == 1 & effmodifier == 1)   
    d1_l2 = subset(dat2_split, t_ind == 1 & effmodifier == 2)   
    d1_l3 = subset(dat2_split, t_ind == 1 & effmodifier == 3)   
    d1_l4 = subset(dat2_split, t_ind == 1 & effmodifier == 4)  
    
    
    # data to estimate potential outcomes
    d0_l1 = transform(d1_l1, t_ind = 0)
    d0_l2 = transform(d1_l2, t_ind = 0)
    d0_l3 = transform(d1_l3, t_ind = 0)
    d0_l4 = transform(d1_l4, t_ind = 0)
    
    # estimate potential outcomes
    p0_l1 = survfit(fit_relevel1, newdata = d0_l1[d0_l1$id == min(d0_l1$id),], id = d0_l1[d0_l1$id == min(d0_l1$id),]$id)  
    p1_l1 = survfit(fit_relevel1, newdata = d1_l1[d1_l1$id == min(d1_l1$id),], id = d1_l1[d1_l1$id == min(d1_l1$id),]$id)  
    
    p0_l2 = survfit(fit_relevel2, newdata = d0_l2[d0_l2$id == min(d0_l2$id),], id = d0_l2[d0_l2$id == min(d0_l2$id),]$id)  
    p1_l2 = survfit(fit_relevel2, newdata = d1_l2[d1_l2$id == min(d1_l2$id),], id = d1_l2[d1_l2$id == min(d1_l2$id),]$id)  
    
    p0_l3 = survfit(fit,          newdata = d0_l3[d0_l3$id == min(d0_l3$id),], id = d0_l3[d0_l3$id == min(d0_l3$id),]$id)  
    p1_l3 = survfit(fit,          newdata = d1_l3[d1_l3$id == min(d1_l3$id),], id = d1_l3[d1_l3$id == min(d1_l3$id),]$id)  
    
    p0_l4 = survfit(fit_relevel4, newdata = d0_l4[d0_l4$id == min(d0_l4$id),], id = d0_l4[d0_l4$id == min(d0_l4$id),]$id)  
    p1_l4 = survfit(fit_relevel4, newdata = d1_l4[d1_l4$id == min(d1_l4$id),], id = d1_l4[d1_l4$id == min(d1_l4$id),]$id) 
    
    p1_l1_surv = summary(p1_l1, times = times)
    p0_l1_surv = summary(p0_l1, times = times)
    
    p1_l2_surv = summary(p1_l2, times = times)
    p0_l2_surv = summary(p0_l2, times = times)
    
    p1_l3_surv = summary(p1_l3, times = times)
    p0_l3_surv = summary(p0_l3, times = times)
    
    p1_l4_surv = summary(p1_l4, times = times)
    p0_l4_surv = summary(p0_l4, times = times)
  }
  
  if (!boot){
    out = data.frame(times = times, 
                     p1_l1_surv = p1_l1_surv$surv, # observed
                     p0_l1_surv = p0_l1_surv$surv, # counterfactual
                     p1_l2_surv = p1_l2_surv$surv, # observed
                     p0_l2_surv = p0_l2_surv$surv, # counterfactual
                     p1_l3_surv = p1_l3_surv$surv, # observed
                     p0_l3_surv = p0_l3_surv$surv, # counterfactual
                     p1_l4_surv = p1_l4_surv$surv, # observed
                     p0_l4_surv = p0_l4_surv$surv, # counterfactual
                     
                     survdiff_l1 = p0_l1_surv$surv - p1_l1_surv$surv,
                     survdiff_l2 = p0_l2_surv$surv - p1_l2_surv$surv,
                     survdiff_l3 = p0_l3_surv$surv - p1_l3_surv$surv,
                     survdiff_l4 = p0_l4_surv$surv - p1_l4_surv$surv,
                     
                     survratio_l1 = p1_l1_surv$surv / p0_l1_surv$surv,
                     survratio_l2 = p1_l2_surv$surv / p0_l2_surv$surv,
                     survratio_l3 = p1_l3_surv$surv / p0_l3_surv$surv,
                     survratio_l4 = p1_l4_surv$surv / p0_l4_surv$surv)
    
    saveRDS(out, paste0(filename, "_margeff.RDS"))
    
    if(type == "fit"){
      return(fit = fit)
    } else if (type == "both") {
      return(list(fit_level1 = fit_relevel1, fit_level2 = fit_relevel2, fit_level3 = fit, fit_level4 = fit_relevel4, HR = HR, marginal = out))
    }
    
  } else {
    out = data.frame(times = times, 
                     HR1 = HR1,
                     HR2 = HR2,
                     HR3 = HR3,
                     HR4 = HR4,
                     p1_l1_surv = p1_l1_surv$surv, # observed
                     p0_l1_surv = p0_l1_surv$surv, # counterfactual
                     p1_l2_surv = p1_l2_surv$surv, # observed
                     p0_l2_surv = p0_l2_surv$surv, # counterfactual
                     p1_l3_surv = p1_l3_surv$surv, # observed
                     p0_l3_surv = p0_l3_surv$surv, # counterfactual
                     p1_l4_surv = p1_l4_surv$surv, # observed
                     p0_l4_surv = p0_l4_surv$surv, # counterfactual
                     
                     survdiff_l1 = p0_l1_surv$surv - p1_l1_surv$surv,
                     survdiff_l2 = p0_l2_surv$surv - p1_l2_surv$surv,
                     survdiff_l3 = p0_l3_surv$surv - p1_l3_surv$surv,
                     survdiff_l4 = p0_l4_surv$surv - p1_l4_surv$surv,
                     
                     survratio_l1 = p1_l1_surv$surv / p0_l1_surv$surv,
                     survratio_l2 = p1_l2_surv$surv / p0_l2_surv$surv,
                     survratio_l3 = p1_l3_surv$surv / p0_l3_surv$surv,
                     survratio_l4 = p1_l4_surv$surv / p0_l4_surv$surv)
    
    return(out)
  }
} 

surv_effmod_output1_age_2 = function(data, times, type,  filename, boot = FALSE){
  
  if(boot){type = "both"}
  
  d = data
  f = as.formula(paste0("Surv(time, death) ~ t_ind*effmodifier"))
  
  # fit of hazards model 
  fit = coxph(f, data = d , cluster = subclass, robust = TRUE)
  
  d_relevel1 = d_relevel2 = d_relevel4 = d
  d_relevel1$effmodifier = relevel(d_relevel1$effmodifier, ref = "1")
  d_relevel2$effmodifier = relevel(d_relevel2$effmodifier, ref = "2")
  d_relevel4$effmodifier = relevel(d_relevel4$effmodifier, ref = "4")


  fit_relevel1 = coxph(f, data = d_relevel1, cluster = subclass, robust = TRUE)
  fit_relevel2 = coxph(f, data = d_relevel2, cluster = subclass, robust = TRUE)
  fit_relevel4 = coxph(f, data = d_relevel4, cluster = subclass, robust = TRUE)

  if(!boot){saveRDS(list(fit_level1 = fit_relevel1, fit_level2 = fit_relevel2, fit_level2 = fit, fit_level4 = fit_relevel4), paste0(filename,"_fit.RDS"))}
  
  # if(!boot){saveRDS(fit, paste0(filename,"_fit.RDS"))}
  
  # HR1 = exp(coef(fit)['t_ind'] + coef(fit)['t_ind:effmodifier1'])
  # HR2 = exp(coef(fit)['t_ind'] + coef(fit)['t_ind:effmodifier2'])
  # HR3 = exp(coef(fit)['t_ind'])
  # HR4 = exp(coef(fit)['t_ind'] + coef(fit)['t_ind:effmodifier4'])
  
  HR1 = exp(as.numeric(coef(fit_relevel1)["t_ind"]))
  HR2 = exp(as.numeric(coef(fit_relevel2)["t_ind"]))
  HR3 = exp(as.numeric(coef(fit)["t_ind"]))
  HR4 = exp(as.numeric(coef(fit_relevel4)["t_ind"]))
  
  HR = cbind(HR1 = HR1, HR2 = HR2, HR3 = HR3, HR4 = HR4)
  
  if (type == "both" | boot){
    # G-computation # 
    # subset to treated units for ATT
    d1_l1 = subset(d, t_ind == 1 & effmodifier == 1)   
    d1_l2 = subset(d, t_ind == 1 & effmodifier == 2)   
    d1_l3 = subset(d, t_ind == 1 & effmodifier == 3)   
    d1_l4 = subset(d, t_ind == 1 & effmodifier == 4)   
    
    # the same as subset(d, t_ind == 1 & effmoedifier == 1)
    # coding it this way just to keep track which fitted coxph model to use
    # data to estimate potential outcomes
    d0_l1 = transform(d1_l1, t_ind = 0)
    d0_l2 = transform(d1_l2, t_ind = 0)
    d0_l3 = transform(d1_l3, t_ind = 0)
    d0_l4 = transform(d1_l4, t_ind = 0)
    
    # estimate potential outcomes
    p1_l1 = survfit(fit_relevel1, newdata = d1_l1[1,])
    p0_l1 = survfit(fit_relevel1, newdata = d0_l1[1,])
    
    p1_l2 = survfit(fit_relevel2, newdata = d1_l2[1,])
    p0_l2 = survfit(fit_relevel2, newdata = d0_l2[1,])
    
    p1_l3 = survfit(fit, newdata = d1_l3[1,])
    p0_l3 = survfit(fit, newdata = d0_l3[1,])
    
    p1_l4 = survfit(fit_relevel4, newdata = d1_l4[1,])
    p0_l4 = survfit(fit_relevel4, newdata = d0_l4[1,])
    
    p1_l1_surv = summary(p1_l1, times = times)
    p0_l1_surv = summary(p0_l1, times = times)
    
    p1_l2_surv = summary(p1_l2, times = times)
    p0_l2_surv = summary(p0_l2, times = times)
    
    p1_l3_surv = summary(p1_l3, times = times)
    p0_l3_surv = summary(p0_l3, times = times)
    
    p1_l4_surv = summary(p1_l4, times = times)
    p0_l4_surv = summary(p0_l4, times = times)
  }
  
  
  if (!boot){
    out = data.frame(times = times, 
                     p1_l1_surv = p1_l1_surv$surv, # observed
                     p0_l1_surv = p0_l1_surv$surv, # counterfactual
                     p1_l2_surv = p1_l2_surv$surv, # observed
                     p0_l2_surv = p0_l2_surv$surv, # counterfactual
                     p1_l3_surv = p1_l3_surv$surv, # observed
                     p0_l3_surv = p0_l3_surv$surv, # counterfactual
                     p1_l4_surv = p1_l4_surv$surv, # observed
                     p0_l4_surv = p0_l4_surv$surv, # counterfactual
                     
                     survdiff_l1 = p0_l1_surv$surv - p1_l1_surv$surv,
                     survdiff_l2 = p0_l2_surv$surv - p1_l2_surv$surv,
                     survdiff_l3 = p0_l3_surv$surv - p1_l3_surv$surv,
                     survdiff_l4 = p0_l4_surv$surv - p1_l4_surv$surv,
                     
                     survratio_l1 = p1_l1_surv$surv / p0_l1_surv$surv,
                     survratio_l2 = p1_l2_surv$surv / p0_l2_surv$surv,
                     survratio_l3 = p1_l3_surv$surv / p0_l3_surv$surv,
                     survratio_l4 = p1_l4_surv$surv / p0_l4_surv$surv)
    
    saveRDS(out, paste0(filename, "_margeff.RDS"))
    
    if(type == "fit"){
      return(fit = fit)
    } else if (type == "both") {
      return(list(fit_level1 = fit_relevel1, fit_level2 = fit_relevel2, fit_level3 = fit, fit_level4 = fit_relevel4, HR = HR, marginal = out))
    }
    
  } else {
    out = data.frame(times = times, 
                     HR1 = HR1,
                     HR2 = HR2,
                     HR3 = HR3,
                     HR4 = HR4,
                     
                     p1_l1_surv = p1_l1_surv$surv, # observed
                     p0_l1_surv = p0_l1_surv$surv, # counterfactual
                     p1_l2_surv = p1_l2_surv$surv, # observed
                     p0_l2_surv = p0_l2_surv$surv, # counterfactual
                     p1_l3_surv = p1_l3_surv$surv, # observed
                     p0_l3_surv = p0_l3_surv$surv, # counterfactual
                     p1_l4_surv = p1_l4_surv$surv, # observed
                     p0_l4_surv = p0_l4_surv$surv, # counterfactual
                     
                     survdiff_l1 = p0_l1_surv$surv - p1_l1_surv$surv,
                     survdiff_l2 = p0_l2_surv$surv - p1_l2_surv$surv,
                     survdiff_l3 = p0_l3_surv$surv - p1_l3_surv$surv,
                     survdiff_l4 = p0_l4_surv$surv - p1_l4_surv$surv,
                     
                     survratio_l1 = p1_l1_surv$surv / p0_l1_surv$surv,
                     survratio_l2 = p1_l2_surv$surv / p0_l2_surv$surv,
                     survratio_l3 = p1_l3_surv$surv / p0_l3_surv$surv,
                     survratio_l4 = p1_l4_surv$surv / p0_l4_surv$surv)
    return(out)
  }
}


# Time-varying effect estimatse
surv_effmod_output3_age = function(data, times, timecut, type, filename, boot = FALSE){
  
  if(boot){type = "both"}
  
  d = data
  
  # fit of hazards model 
  timecut   = timecut
  dat       = d %>% dplyr::select(-c(tstart, tstop, tstart.date, tend.date, death.Date, TBever.date))
  dat_split = survSplit(Surv(time, death) ~ ., data = dat, cut = timecut, episode = "tgroup", id = "id")
  fit       = coxph(Surv(tstart, time, death) ~ (t_ind*effmodifier):strata(tgroup), weights = weights, cluster = subclass, data = dat_split)
  
  dat_split_relevel1 = dat_split_relevel2 = dat_split_relevel4 = dat_split
  dat_split_relevel1$effmodifier = relevel(dat_split_relevel1$effmodifier, ref = "1")
  dat_split_relevel2$effmodifier = relevel(dat_split_relevel2$effmodifier, ref = "2")
  dat_split_relevel4$effmodifier = relevel(dat_split_relevel4$effmodifier, ref = "4")
  
  
  fit_relevel1 = coxph(Surv(tstart, time, death) ~ (t_ind*effmodifier):strata(tgroup), weights = weights, cluster = subclass, data = dat_split_relevel1)
  fit_relevel2 = coxph(Surv(tstart, time, death) ~ (t_ind*effmodifier):strata(tgroup), weights = weights, cluster = subclass, data = dat_split_relevel2)
  fit_relevel4 = coxph(Surv(tstart, time, death) ~ (t_ind*effmodifier):strata(tgroup), weights = weights, cluster = subclass, data = dat_split_relevel4)
  
  if(!boot){saveRDS(list(fit_level1 = fit_relevel1, fit_level2 = fit_relevel2, fit_level3 = fit, fit_level4 = fit_relevel4), paste0(filename,"_fit.RDS"))}
  
  HR1 = exp(as.numeric(coef(fit_relevel1))[1:(length(timecut)+1)])
  HR2 = exp(as.numeric(coef(fit_relevel2))[1:(length(timecut)+1)])
  HR3 = exp(as.numeric(coef(fit))[1:(length(timecut)+1)])
  HR4 = exp(as.numeric(coef(fit_relevel4))[1:(length(timecut)+1)])
  
  HR = cbind(timecut = c(0, timecut), HR1 = HR1, HR2 = HR2, HR3 = HR3, HR4 = HR4)
  
  if (type == "both" | boot){
    # G-computation #
    
    # Modify dataset to calculate marginal survivor functions
    # subset matched data to cases
    dat2  = dat %>% filter(t_ind == 1) %>% mutate(time = 365.25*15, death = 0)
    dat2_split = survSplit(Surv(time, death) ~ ., data = dat2, cut = timecut, episode = "tgroup", id = "id")
    
    # subset to treated units for ATT
    d1_l1 = subset(dat2_split, t_ind == 1 & effmodifier == 1)   
    d1_l2 = subset(dat2_split, t_ind == 1 & effmodifier == 2)   
    d1_l3 = subset(dat2_split, t_ind == 1 & effmodifier == 3)   
    d1_l4 = subset(dat2_split, t_ind == 1 & effmodifier == 4)  
    
    
    # data to estimate potential outcomes
    d0_l1 = transform(d1_l1, t_ind = 0)
    d0_l2 = transform(d1_l2, t_ind = 0)
    d0_l3 = transform(d1_l3, t_ind = 0)
    d0_l4 = transform(d1_l4, t_ind = 0)
    
    # estimate potential outcomes
    p0_l1 = survfit(fit_relevel1, newdata = d0_l1[d0_l1$id == min(d0_l1$id),], id = d0_l1[d0_l1$id == min(d0_l1$id),]$id)  
    p1_l1 = survfit(fit_relevel1, newdata = d1_l1[d1_l1$id == min(d1_l1$id),], id = d1_l1[d1_l1$id == min(d1_l1$id),]$id)  
    
    p0_l2 = survfit(fit_relevel2, newdata = d0_l2[d0_l2$id == min(d0_l2$id),], id = d0_l2[d0_l2$id == min(d0_l2$id),]$id)  
    p1_l2 = survfit(fit_relevel2, newdata = d1_l2[d1_l2$id == min(d1_l2$id),], id = d1_l2[d1_l2$id == min(d1_l2$id),]$id)  
    
    p0_l3 = survfit(fit,          newdata = d0_l3[d0_l3$id == min(d0_l3$id),], id = d0_l3[d0_l3$id == min(d0_l3$id),]$id)  
    p1_l3 = survfit(fit,          newdata = d1_l3[d1_l3$id == min(d1_l3$id),], id = d1_l3[d1_l3$id == min(d1_l3$id),]$id)  
    
    p0_l4 = survfit(fit_relevel4, newdata = d0_l4[d0_l4$id == min(d0_l4$id),], id = d0_l4[d0_l4$id == min(d0_l4$id),]$id)  
    p1_l4 = survfit(fit_relevel4, newdata = d1_l4[d1_l4$id == min(d1_l4$id),], id = d1_l4[d1_l4$id == min(d1_l4$id),]$id) 
    
    p1_l1_surv = summary(p1_l1, times = times)
    p0_l1_surv = summary(p0_l1, times = times)
    
    p1_l2_surv = summary(p1_l2, times = times)
    p0_l2_surv = summary(p0_l2, times = times)
    
    p1_l3_surv = summary(p1_l3, times = times)
    p0_l3_surv = summary(p0_l3, times = times)
    
    p1_l4_surv = summary(p1_l4, times = times)
    p0_l4_surv = summary(p0_l4, times = times)
  }
  
  if (!boot){
    out = data.frame(times = times, 
                     p1_l1_surv = p1_l1_surv$surv, # observed
                     p0_l1_surv = p0_l1_surv$surv, # counterfactual
                     p1_l2_surv = p1_l2_surv$surv, # observed
                     p0_l2_surv = p0_l2_surv$surv, # counterfactual
                     p1_l3_surv = p1_l3_surv$surv, # observed
                     p0_l3_surv = p0_l3_surv$surv, # counterfactual
                     p1_l4_surv = p1_l4_surv$surv, # observed
                     p0_l4_surv = p0_l4_surv$surv, # counterfactual
                     
                     survdiff_l1 = p0_l1_surv$surv - p1_l1_surv$surv,
                     survdiff_l2 = p0_l2_surv$surv - p1_l2_surv$surv,
                     survdiff_l3 = p0_l3_surv$surv - p1_l3_surv$surv,
                     survdiff_l4 = p0_l4_surv$surv - p1_l4_surv$surv,
                     
                     survratio_l1 = p1_l1_surv$surv / p0_l1_surv$surv,
                     survratio_l2 = p1_l2_surv$surv / p0_l2_surv$surv,
                     survratio_l3 = p1_l3_surv$surv / p0_l3_surv$surv,
                     survratio_l4 = p1_l4_surv$surv / p0_l4_surv$surv)
    
    saveRDS(out, paste0(filename, "_margeff.RDS"))
    
    if(type == "fit"){
      return(fit = fit)
    } else if (type == "both") {
      return(list(fit_level1 = fit_relevel1, fit_level2 = fit_relevel2, fit_level3 = fit, fit_level4 = fit_relevel4, HR = HR, marginal = out))
    }
    
  } else {
    out = data.frame(times = times, 
                     HR1 = HR1,
                     HR2 = HR2,
                     HR3 = HR3,
                     HR4 = HR4,
                     p1_l1_surv = p1_l1_surv$surv, # observed
                     p0_l1_surv = p0_l1_surv$surv, # counterfactual
                     p1_l2_surv = p1_l2_surv$surv, # observed
                     p0_l2_surv = p0_l2_surv$surv, # counterfactual
                     p1_l3_surv = p1_l3_surv$surv, # observed
                     p0_l3_surv = p0_l3_surv$surv, # counterfactual
                     p1_l4_surv = p1_l4_surv$surv, # observed
                     p0_l4_surv = p0_l4_surv$surv, # counterfactual
                     
                     survdiff_l1 = p0_l1_surv$surv - p1_l1_surv$surv,
                     survdiff_l2 = p0_l2_surv$surv - p1_l2_surv$surv,
                     survdiff_l3 = p0_l3_surv$surv - p1_l3_surv$surv,
                     survdiff_l4 = p0_l4_surv$surv - p1_l4_surv$surv,
                     
                     survratio_l1 = p1_l1_surv$surv / p0_l1_surv$surv,
                     survratio_l2 = p1_l2_surv$surv / p0_l2_surv$surv,
                     survratio_l3 = p1_l3_surv$surv / p0_l3_surv$surv,
                     survratio_l4 = p1_l4_surv$surv / p0_l4_surv$surv)
    
    return(out)
  }
} 


# ==============================================================================
# Bootstrapping for variance estimation
# ==============================================================================

cluster_boot_fun1 = function(data, split_inds, sampled_pairs, itr_id, times, dir_out_boot){
  
  # extract units corresponding to selected pairs
  ids = unlist(split_inds[unlist(sampled_pairs[itr_id])])
  
  # subset data with block bootstrapped indices 
  d = data[ids, ] 
  
  boot.out = surv_output1(data = d, times = times, boot = T)
  
  pairs_id_chr = str_pad(itr_id, 4, pad = "0")
  
  saveRDS(boot.out, file = paste0(dir_out_boot, "boot1_", pairs_id_chr, ".RDS"))
  
  return(boot.out)
} 

cluster_boot_fun1_effmod = function(data, split_inds, sampled_pairs,  itr_id, times, dir_out_boot){
  
  # extract units corresponding to selected pairs
  ids = unlist(split_inds[unlist(sampled_pairs[itr_id])])
  
  # # extract units corresponding to selected pairs
  # ids = unlist(split_inds[pairs_id])
  
  # subset data with block bootstrapped indices 
  d = data[ids, ] 
  
  boot.out = surv_effmod_output1(data = d, times = times, boot = T)
  
  pairs_id_chr = str_pad(itr_id, 4, pad = "0")
  
  saveRDS(boot.out, file = paste0(dir_out_boot, "boot1_", pairs_id_chr, ".RDS"))
  
  return(boot.out)
}

cluster_boot_fun1_effmod_age = function(data, split_inds, sampled_pairs, itr_id, times, dir_out_boot){
  
  # extract units corresponding to selected pairs
  ids = unlist(split_inds[unlist(sampled_pairs[itr_id])])
  
  # # extract units corresponding to selected pairs
  # ids = unlist(split_inds[pairs_id])
  
  # subset data with block bootstrapped indices 
  d = data[ids, ] 
  
  boot.out = surv_effmod_output1_age(data = d, times = times, boot = T)
  
  pairs_id_chr = str_pad(itr_id, 4, pad = "0")
  
  saveRDS(boot.out, file = paste0(dir_out_boot, "boot1_", pairs_id_chr, ".RDS"))
  
  return(boot.out)
}




# Time-varying effect estimatess
cluster_boot_fun3 = function(data, split_inds, sampled_pairs,  itr_id, times, timecut, dir_out_boot){
  
  # extract units corresponding to selected pairs
  ids = unlist(split_inds[unlist(sampled_pairs[itr_id])])
  
  # # extract units corresponding to selected pairs
  # ids = unlist(split_inds[pairs_id])
  
  # subset data with block bootstrapped indices 
  d = data[ids, ] 
  
  boot.out = surv_output3(data = d, times = times, timecut = timecut, boot = T)
  
  pairs_id_chr = str_pad(itr_id, 4, pad = "0")
  saveRDS(boot.out, file = paste0(dir_out_boot, "boot3_", pairs_id_chr, ".RDS"))
  
  return(boot.out)
} 

cluster_boot_fun3_effmod = function(data, split_inds, sampled_pairs, itr_id, times, timecut, dir_out_boot){
  
  # extract units corresponding to selected pairs
  ids = unlist(split_inds[unlist(sampled_pairs[itr_id])])
  
  # # extract units corresponding to selected pairs
  # ids = unlist(split_inds[pairs_id])
  
  # subset data with block bootstrapped indices 
  d = data[ids, ] 
  
  boot.out = surv_effmod_output3(data = d, times = times, timecut = timecut, boot = T)
  
  pairs_id_chr = str_pad(itr_id, 4, pad = "0")
  saveRDS(boot.out, file = paste0(dir_out_boot, "boot3_", pairs_id_chr, ".RDS"))
  
  return(boot.out)
} 

cluster_boot_fun3_effmod_age = function(data, split_inds, sampled_pairs,  itr_id, times, timecut, dir_out_boot){
  
  # extract units corresponding to selected pairs
  ids = unlist(split_inds[unlist(sampled_pairs[itr_id])])
  
  # # extract units corresponding to selected pairs
  # ids = unlist(split_inds[pairs_id])
  
  # subset data with block bootstrapped indices 
  d = data[ids, ] 
  
  boot.out = surv_effmod_output3_age(data = d, times = times, timecut = timecut, boot = T)
  
  pairs_id_chr = str_pad(itr_id, 4, pad = "0")
  saveRDS(boot.out, file = paste0(dir_out_boot, "boot3_", pairs_id_chr, ".RDS"))
  
  return(boot.out)
} 

