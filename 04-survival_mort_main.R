# This script generates the results for the mortality outcome in the main analysis
# The list of results reported:

# (A) constant proportional hazard model for mortality outcome
# (B) time dependent proportional hazard model for mortality outcome 

# (1) Descriptive
#     (a) the number of cases and the number of controls 
#     (b) The mortality rate (per 1000 PY) among cases and controls during the f/u period
#     (c) follow up time
#     (d)(survplot) of the unmatched and matched samples
# (2) Cox models (to establish association)
#     (a) unadjusted HR - (i) proportional hazard (ii) time-varying coefficient
#     (b) adjusted HR - (i) proportional hazard (ii) time-varying coefficient
# (3) Compute survival curve (with g-computation to establish "causality")  
#     (a) unadjusted HR (for marginal effect)
#     (b) adjusted model for difference in mean survival; diff in survival probability after year seq(1,1,20)

# ==============================================================================
# Step 0. Data preparation  
# ==============================================================================

dirName = "exact15"
matchedratio = 3
source("04-survival_helper.R")

# Descriptive statistics -----------------------------------------------

## Follow-up time
fu = matched %>% ungroup() %>% summarise(mean = mean(time),
                                          median = median(time), 
                                          IQR_lower = quantile(time, p = 0.25),
                                          IQR_upper = quantile(time, p = 0.75), 
                                          max = max(time))
fu/365.25 

## person-time at risk 
pt_atrisk = matched %>% ungroup() %>% group_by(t_ind) %>% summarise(sum = sum(time))

## Number of cases and controls
n.cases    = sum(matched$t_ind == 1); n.cases
n.controls = sum(matched$t_ind == 0); n.controls

## Weighted (turns out to be the same as the unweighted)
n.cases = sum(matched[matched$t_ind == 1,]$weights); n.cases
n.controls = sum(matched[matched$t_ind == 0,]$weights); n.controls

## Number of deaths (events)
sum(matched[matched$t_ind == 1,]$death)
sum(matched[matched$t_ind == 0,]$death)

## Mortality rate - crude
crude.case = sum(matched[matched$t_ind == 1,]$death)/
  sum(matched[matched$t_ind == 1,]$time/365.25) * 1000
crude.control = sum(matched[matched$t_ind == 0,]$death)/sum(matched[matched$t_ind == 0,]$time/365.25) * 1000
crude.case
crude.control

## Mortality rate - weighted
crude.case = sum(matched[matched$t_ind == 1,]$death*matched[matched$t_ind == 1,]$weights)/
  sum(matched[matched$t_ind == 1,]$time/365.25*matched[matched$t_ind == 1,]$weights) * 1000
crude.control = sum(matched[matched$t_ind == 0,]$death*matched[matched$t_ind == 0,]$weights)/
  sum(matched[matched$t_ind == 0,]$time*matched[matched$t_ind == 0,]$weights/365.25) * 1000
crude.case
crude.control
   
## Examine the survival object 
survobj1 = Surv(time = match[match$t_ind == 1,]$time*match[match$t_ind == 1,]$weights,
                event = match[match$t_ind == 1,]$death*match[match$t_ind == 1,]$weights)
survobj0 = Surv(time = match[match$t_ind == 0,]$time*match[match$t_ind == 0,]$weights,
                event = match[match$t_ind == 0,]$death*match[match$t_ind == 0,]$weights)

head(survobj1, 10)
head(survobj0, 10)

## Obtain the 'life table' by creating a survfit object
survfit = survfit(Surv(time = time/365.25, event = death) ~ t_ind, weight= weights, data = matched)
survfit_unweighted = survfit(Surv(time = time/365.25, event = death) ~ t_ind, data = matched)

summary(survfit) 

saveRDS(survfit, paste0(dir_out_coxph, "survfit.RDS"))

## Plot KM curve 
col_ind = c("#4393C3", "#D6604D")

plot(
  survfit,
  col = col_ind,
  xlab = "Years of follow-up",
  ylab = "Survival Probability", conf.int = T)

# add legend
legend(
  "bottomright",
  legend = c("Matched controls","TB Survivors"),
  col = col_ind,
  lty = 1,
  cex = .9,
  bty = "n")


# ==============================================================================
# Step 1. Run Hazards Model
# ==============================================================================


## Main analysis 
tic_0 = Sys.time()
out.main_1   = surv_output1(matched, times = c(1:14)*365.25, type = "both", filename = paste0(dir_out, "main/model1"))

tic_1 = Sys.time()
out.main_2   = surv_output2(matched, times = c(1:14)*365.25, covars_set = covars_set, type = "both", filename = paste0(dir_out, "main/model2"))

tic_2 = Sys.time()
out.main_3_1 = surv_output3(matched, times = c(1:14)*365.25, timecut = seq(0.5, 14, by = 0.5)*365.25, type = "both", filename = paste0(dir_out, "main/model3_1"))
out.main_3_2 = surv_output3(matched, times = c(1:14)*365.25, timecut = seq(1, 14, by = 1)*365.25,     type = "both", filename = paste0(dir_out, "main/model3_2"))
out.main_3_3 = surv_output3(matched, times = c(1:14)*365.25, timecut = c(1, 2, 5, 10)*365.25,         type = "both", filename = paste0(dir_out, "main/model3_3"))
out.main_3_4 = surv_output3(matched, times = c(1:14)*365.25, timecut = c(1, 2, 5)*365.25,             type = "both", filename = paste0(dir_out, "main/model3_4"))
out.main_3_5 = surv_output3(matched, times = c(1:14)*365.25, timecut = c(1)*365.25,                   type = "both", filename = paste0(dir_out, "main/model3_5"))
out.main_3_6 = surv_output3(matched, times = c(1:14)*365.25, timecut = c(2)*365.25,                   type = "both", filename = paste0(dir_out, "main/model3_6"))


tic_3 = Sys.time()
out.main_4_1 = surv_output4(matched, times = c(1:14)*365.25, timecut = seq(0.5, 14, by = 0.5)*365.25, covars_set = covars_set, type = "both", filename = paste0(dir_out, "main/model4_1")) 
out.main_4_2 = surv_output4(matched, times = c(1:14)*365.25, timecut = seq(1, 14, by = 1)*365.25,     covars_set = covars_set, type = "both", filename = paste0(dir_out, "main/model4_2")) 
out.main_4_3 = surv_output4(matched, times = c(1:14)*365.25, timecut = c(1, 2, 5, 10)*365.25,         covars_set = covars_set, type = "both", filename = paste0(dir_out, "main/model4_3"))   
out.main_4_4 = surv_output4(matched, times = c(1:14)*365.25, timecut = c(1, 2, 5)*365.25,             covars_set = covars_set, type = "both", filename = paste0(dir_out, "main/model4_4"))
out.main_4_5 = surv_output4(matched, times = c(1:14)*365.25, timecut = c(1)*365.25,                   covars_set = covars_set, type = "both", filename = paste0(dir_out, "main/model4_5"))
out.main_4_6 = surv_output4(matched, times = c(1:14)*365.25, timecut = c(2)*365.25,                   covars_set = covars_set, type = "both", filename = paste0(dir_out, "main/model4_6"))
tic_4 = Sys.time()

saveRDS(c(tic_0 = tic_0, tic_1 = tic_1, tic_2 = tic_2, tic_3 = tic_3, tic_4 = tic_4), file = paste0(dir_out, "main/surv_output_runtime.RDS"))



if(dirName == "exact00"){
  
  
  tic_1 = Sys.time()
  out.main_2   = surv_output2(matched, times = c(1:14)*365.25, covars_set = covars_set1, type = "both", filename = paste0(dir_out, "main/model2_covars13"))
  
  tic_3 = Sys.time()
  out.main_4_1 = surv_output4(matched, times = c(1:14)*365.25, timecut = seq(0.5, 14, by = 0.5)*365.25, covars_set = covars_set1, type = "both", filename = paste0(dir_out, "main/model4_1_covars13")) 
  out.main_4_2 = surv_output4(matched, times = c(1:14)*365.25, timecut = seq(1, 14, by = 1)*365.25,     covars_set = covars_set1, type = "both", filename = paste0(dir_out, "main/model4_2_covars13")) 
  out.main_4_3 = surv_output4(matched, times = c(1:14)*365.25, timecut = c(1, 2, 5, 10)*365.25,         covars_set = covars_set1, type = "both", filename = paste0(dir_out, "main/model4_3_covars13"))   
  out.main_4_4 = surv_output4(matched, times = c(1:14)*365.25, timecut = c(1, 2, 5)*365.25,             covars_set = covars_set1, type = "both", filename = paste0(dir_out, "main/model4_4_covars13"))
  out.main_4_5 = surv_output4(matched, times = c(1:14)*365.25, timecut = c(1)*365.25,                   covars_set = covars_set1, type = "both", filename = paste0(dir_out, "main/model4_5_covars13"))
  out.main_4_6 = surv_output4(matched, times = c(1:14)*365.25, timecut = c(2)*365.25,                   covars_set = covars_set1, type = "both", filename = paste0(dir_out, "main/model4_6_covars13"))
  tic_4 = Sys.time()
  
}


# ==============================================================================
# Step 2. Construct Survival Curves
# ==============================================================================

# Modify dataset to calculate marginal survivor functions ----------------------
# subset matched data to cases
matched_exposed = matched %>% filter(t_ind == 1)
# duplicate matched2 
matched2 = matched_exposed[rep(1:nrow(matched_exposed), 2),]
# assign 1st replicate dataset to t_ind = 1 and 2nd replicate to t_ind = 0
matched2$t_ind = rep(c(1, 0), rep(nrow(matched_exposed), 2))



# Unadjusted Cox PH model ------------------------------------------------------
fitCox.Un.HR <- exp(fitCox.Un$coefficients["t_ind"])
fitCox.Un.CI <- exp(confint(fitCox.Un)[1,])
paste0("HR: ", round(fitCox.Un.HR,2), " 95% CI: (",round(fitCox.Un.CI[1],2) , ",", round(fitCox.Un.CI[2],2), ")")

# Fit Kaplan Meier

fitKM.Un1 = survexp(~ t_ind, ratetable = fitCox.Un, data = matched2, scale = 365.25)
plot(fitKM.Un1, xlab = "Years of follow-up", ylab= "Survival function, S(t)", col = c("red", "blue"),
     main = "Cox PH model, unadjusted")

fitKM.Un2 = survexp(~ t_ind, ratetable = fitCox.Ad, data = matched2, scale = 365.25)
plot(fitKM.Un2, xlab = "Years of follow-up", ylab= "Survival function, S(t)", col = c("red", "blue"), 
     main = "Cox PH model, adjusted")


# Adjusted, proportional, and marginal survivor curves via g-formula ----------- 

# Fit adjusted Cox PH model

# Adjusted Cox HR + CI
fitCox.Ad.HR <- exp(fitCox.Ad$coefficients["t_ind"])
fitCox.Ad.CI <- exp(confint(fitCox.Ad)[1,])
paste0("HR: ", round(fitCox.Ad.HR,2),
       " 95% CI: (",round(fitCox.Ad.CI[1],2) , ",", round(fitCox.Ad.CI[2],2), ")")


# Calculate the estimated adjusted marginal survivor functions

fitCox.Ad.SurvMarg1 = survexp(~ t_ind, ratetable = fitCox.Ad,
                              data = matched)
plot(fitCox.Ad.SurvMarg1, ylim = c(0, 1.0), xlab = "Time to death, days", ylab = "Survivor function, S(t)",
     col = c("red", "blue"), main = "Adjusted Cox proportional hazard model")

fitCox.Ad.SurvMarg2 = survexp(~ t_ind, ratetable = fitCox.Ad,
                              data = matched2)
plot(fitCox.Ad.SurvMarg2, ylim = c(0, 1.0), xlab = "Time to death, days", ylab = "Survivor function, S(t)",
     col = c("red", "blue"), main = "Adjusted Cox proportional hazard model w/ g-computation")



# Unadjusted, time-varying, marginal survivor curves via g-formula -------------


# Fit unadjusted Cox Time-Varying model

# Unadjusted Cox HR + CI
fitTdCox.Un.HR <- exp(fitTdCox.Un$coefficients)
fitTdCox.Un.CI <- exp(confint(fitTdCox.Un))
paste0(timecut/365.25, "yr: ", round(fitTdCox.Un.HR,2),
       " 95% CI: (",round(fitTdCox.Un.CI[,1],2) , ",", round(fitTdCox.Un.CI[,2],2), ")")


# Modify dataset to calculate marginal survivor functions
# subset matched data to cases
dat2_exposed = dat %>% filter(t_ind == 1) %>% mutate(time = 365.25*15, death = 0)
dat2_exposed2 = survSplit(Surv(time, death) ~ ., data = dat2_exposed, cut = timecut, episode = "tgroup", id = "id")
  
# duplicate dat2_exposed
dat2_2 = dat2_exposed2[rep(1:nrow(dat2_exposed2), 2),]
# assign 1st replicate dataset to t_ind = 1 and 2nd replicate to t_ind = 0
dat2_2$t_ind = rep(c(1, 0), rep(nrow(dat2_exposed2), 2))
 
# Calculate the estimated unadjusted marginal survivor functions



# Calculate marginal survival difference 
t_ind1 = survfit( fitTdCox.Un, newdata = dat2_2[dat2_2$t_ind == 1,], id = dat2_2[dat2_2$t_ind == 1,]$id)
t_ind0 = survfit( fitTdCox.Un, newdata = dat2_2[dat2_2$t_ind == 0,], id = dat2_2[dat2_2$t_ind == 0,]$id)

t_ind1df = tidy(t_ind1) 
t_ind1df.summary = t_ind1df %>% group_by(time) %>% summarise(mean = mean(estimate),
                                          lower = mean(conf.low), 
                                          upper = mean(conf.high))

t_ind0df = tidy(t_ind0) 
t_ind0df.summary = t_ind0df %>% group_by(time) %>% summarise(mean = mean(estimate),
                                                             lower = mean(conf.low), 
                                                             upper = mean(conf.high))
df = left_join(t_ind1df, t_ind0df, by = c("strata", "time"))
df$diff = df$estimate.y - df$estimate.x
diff.summary = df %>% group_by(time) %>% summarise(mean = mean(diff),
                                                   lower = quantile(diff, 0.025), 
                                                   upper = quantile(diff, 0.975))

ggplot() + geom_line(aes(x = time, y = mean),data  = t_ind1df.summary)  + 
  geom_line(aes(x = time, y = mean), data = t_ind0df.summary)


ggplot() + geom_line(aes(x = time, y = mean),data  = diff.summary)  + 
  geom_line(aes(x = time, y = mean), data = diff.summary)


# Adjusted, time-varying, marginal survivor curves via g-formula ---------------

# Fit unadjusted Cox PH model

# Unadjusted Cox HR + CI
fitTdCox.Ad.HR <- exp(fitTdCox.Ad$coefficients)
fitTdCox.Ad.CI <- exp(confint(fitTdCox.Ad))
paste0( names(fitTdCox.Ad.HR),
       "HR: ", round(fitTdCox.Ad.HR,2),
       " 95% CI: (",round(fitTdCox.Ad.CI[,1],2) , ",", round(fitTdCox.Ad.CI[,2],2), ")")


# Modify dataset to calculate marginal survivor functions
# same as above


# Calculate marginal survival difference 
t_ind1.td = survfit( fitTdCox.Ad, newdata = dat2_2[dat2_2$t_ind == 1,], id = dat2_2[dat2_2$t_ind == 1,]$id)
t_ind0.td = survfit( fitTdCox.Ad, newdata = dat2_2[dat2_2$t_ind == 0,], id = dat2_2[dat2_2$t_ind == 0,]$id)

t_ind1df = tidy(t_ind1.td) 
t_ind1df.summary = t_ind1df %>% group_by(time) %>% summarise(mean = mean(estimate),
                                                             lower = mean(conf.low), 
                                                             upper = mean(conf.high))

t_ind0df = tidy(t_ind0.td) 
t_ind0df.summary = t_ind0df %>% group_by(time) %>% summarise(mean = mean(estimate),
                                                             lower = mean(conf.low), 
                                                             upper = mean(conf.high))



df = left_join(t_ind1df, t_ind0df, by = c("strata", "time"))
df$diff = df$estimate.y - df$estimate.x
diff.summary.td = df %>% group_by(time) %>% summarise(mean = mean(diff),
                                                   lower = quantile(diff, 0.025), 
                                                   upper = quantile(diff, 0.975))

# plot(x = t_ind1df.summary$time, y = t_ind1df.summary$mean)
# plot(x = t_ind0df.summary$time, y = t_ind0df.summary$mean)

ggplot() + geom_line(aes(x = time, y = mean),data  = diff.summary.td)  + 
  geom_line(aes(x = time, y = mean), data = diff.summary.td)

diff.summary.td[diff.summary.td$time == c(1, 2, 5, 10, 14)*365.25, ]

# ==============================================================================
# Bootstrapping for variance estimation
# ==============================================================================

R = 1000

# unique pair IDs
pair_ids_all = unique(matched$subclass)

# unit IDs, split by membership
split_inds = split(seq_len(nrow(matched)), matched$subclass)

# sample pair IDs
set.seed(02138)
sampled_pairs = lapply(c(1:R), function(x) sample(pair_ids_all, size = length(unique(pair_ids_all)), replace = T))

# Model 1 ----------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 10))

boot_tstart = Sys.time()
boot.model1.out = future_lapply(1:R, function(x) cluster_boot_fun1(data = matched, split_inds = split_inds, sampled_pairs = sampled_pairs, itr_id = x , times = c(1, 2, 5, 10)*365.25, 
                                                                   dir_out_boot = paste0(dir_out,"main/bootstrap/model1/")), future.seed = FALSE)
boot_tend = Sys.time()
boot_tend - boot_tstart
boot.model1.out2 = do.call("rbind", boot.model1.out)

boot.model1.res = boot.model1.out2 %>% group_by(times) %>% summarise(mean   = across(HR:survratio, mean),
                                                                     median = across(HR:survratio, median),
                                                                     lower  = across(HR:survratio, function(x)quantile(x, 0.025)),
                                                                     upper  = across(HR:survratio, function(x) quantile(x, 0.975)))
saveRDS(boot.model1.res, file = paste0(dir_out,"main/bootstrap/", "boot.model1.res.RDS"))

# Model 3_1 --------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 10))

boot_tstart = Sys.time()
if (dirName %in% c("exact12", "exact13")){
  boot.model3_1.out = future_lapply(1:R, function(x) cluster_boot_fun3(data = matched, split_inds = split_inds, sampled_pairs = sampled_pairs, itr_id = x, timecut = c(seq(0.5, 10, by = 0.5),seq(11, 13, by = 1) )*365.25, times = c(seq(0.5, 10, by = 0.5),seq(11, 14, by = 1) )*365.25,
                                                                       dir_out_boot = paste0(dir_out,"main/bootstrap/model3_1/")), future.seed = FALSE)
} else if (dirName %in% c("exact14")){
  boot.model3_1.out = future_lapply(1:R, function(x) cluster_boot_fun3(data = matched, split_inds = split_inds, sampled_pairs = sampled_pairs, itr_id = x , timecut = c(seq(0.5, 10, by = 0.5) )*365.25, times = c(seq(0.5, 10, by = 0.5), 14 )*365.25,
                                                                       dir_out_boot = paste0(dir_out,"main/bootstrap/model3_1/")), future.seed = FALSE)  
}


boot_tend = Sys.time()
boot_tend - boot_tstart

boot.model3_1.out2 = do.call("rbind", boot.model3_1.out)
boot.model3_1.res = boot.model3_1.out2 %>% group_by(times) %>% summarise(mean   = across(HR:survratio, mean),
                                                                         median = across(HR:survratio, median),
                                                                         lower  = across(HR:survratio, function(x)quantile(x, 0.025)),
                                                                         upper  = across(HR:survratio, function(x) quantile(x, 0.975)))
saveRDS(boot.model3_1.res, file = paste0(dir_out,"main/bootstrap/", "boot.model3_1.res.RDS"))

# Model 3_2 --------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 10))

boot_tstart = Sys.time()
if (dirName %in% c("exact12", "exact13")){
  boot.model3_2.out = future_lapply(1:R, function(x) cluster_boot_fun3(data = matched, split_inds = split_inds, sampled_pairs = sampled_pairs, itr_id = x , timecut = seq(1, 13, by = 1)*365.25, times = c(1:14)*365.25,
                                                                       dir_out_boot = paste0(dir_out,"main/bootstrap/model3_2/")), future.seed = FALSE)
} else if (dirName %in% c("exact14")){
  boot.model3_2.out = future_lapply(1:R, function(x) cluster_boot_fun3(data = matched, split_inds = split_inds, sampled_pairs = sampled_pairs, itr_id = x , timecut = seq(1, 11, by = 1)*365.25, times = c(1:12)*365.25,
                                                                       dir_out_boot = paste0(dir_out,"main/bootstrap/model3_2/")), future.seed = FALSE)
  
}
boot_tend = Sys.time()
boot_tend - boot_tstart

boot.model3_2.out2 = do.call("rbind", boot.model3_2.out)
boot.model3_2.res = boot.model3_2.out2 %>% group_by(times) %>% summarise(mean   = across(HR:survratio, mean),
                                                                         median = across(HR:survratio, median),
                                                                         lower  = across(HR:survratio, function(x) quantile(x, 0.025)),
                                                                         upper  = across(HR:survratio, function(x) quantile(x, 0.975)))
saveRDS(boot.model3_2.res, file = paste0(dir_out,"main/bootstrap/", "boot.model3_2.res.RDS"))

# Model 3_3 --------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 10))

boot_tstart = Sys.time()
boot.model3_3.out = future_lapply(1:R, function(x) cluster_boot_fun3(data = matched, split_inds = split_inds, sampled_pairs = sampled_pairs, itr_id = x , timecut = c(1, 2, 5, 10)*365.25, times = c(1, 2, 5, 10, 14)*365.25, 
                                  dir_out_boot = paste0(dir_out,"main/bootstrap/model3_3/")), future.seed = FALSE)
boot_tend = Sys.time()
boot_tend - boot_tstart

boot.model3_3.out2 = do.call("rbind", boot.model3_3.out)
boot.model3_3.res = boot.model3_3.out2 %>% group_by(times) %>% summarise(mean   = across(HR:survratio, mean),
                                                                         median = across(HR:survratio, median),
                                                                         lower  = across(HR:survratio, function(x)quantile(x, 0.025)),
                                                                         upper  = across(HR:survratio, function(x) quantile(x, 0.975)))
saveRDS(boot.model3_3.res, file = paste0(dir_out,"main/bootstrap/", "boot.model3_3.res.RDS"))


# Model 3_4 --------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 10))

boot_tstart = Sys.time()
boot.model3_4.out = future_lapply(1:R, function(x) cluster_boot_fun3(data = matched, split_inds = split_inds, sampled_pairs = sampled_pairs, itr_id = x, timecut = c(1, 2)*365.25, times = c(1, 2, 14)*365.25,
                                  dir_out_boot = paste0(dir_out,"main/bootstrap/model3_4/")), future.seed = FALSE)
boot_tend = Sys.time()
boot_tend - boot_tstart

boot.model3_4.out2 = do.call("rbind", boot.model3_4.out)
boot.model3_4.res = boot.model3_4.out2 %>% group_by(times) %>% summarise(mean   = across(HR:survratio, mean),
                                                                         median = across(HR:survratio, median),
                                                                         lower  = across(HR:survratio, function(x)quantile(x, 0.025)),
                                                                         upper  = across(HR:survratio, function(x) quantile(x, 0.975)))
saveRDS(boot.model3_4.res, file = paste0(dir_out,"main/bootstrap/", "boot.model3_4.res.RDS"))


# Model 3_5 --------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 10))

boot_tstart = Sys.time()
boot.model3_5.out = future_lapply(1:R, function(x) cluster_boot_fun3(data = matched, split_inds = split_inds, sampled_pairs = sampled_pairs, itr_id = x, timecut = c(1)*365.25, times = c(1, 14)*365.25,
                                                                     dir_out_boot = paste0(dir_out,"main/bootstrap/model3_5/")), future.seed = FALSE)
boot_tend = Sys.time()
boot_tend - boot_tstart

boot.model3_5.out2 = do.call("rbind", boot.model3_5.out)
boot.model3_5.res = boot.model3_5.out2 %>% group_by(times) %>% summarise(mean   = across(HR:survratio, mean),
                                                                         median = across(HR:survratio, median),
                                                                         lower  = across(HR:survratio, function(x)quantile(x, 0.025)),
                                                                         upper  = across(HR:survratio, function(x) quantile(x, 0.975)))
saveRDS(boot.model3_5.res, file = paste0(dir_out,"main/bootstrap/", "boot.model3_5.res.RDS"))

# Model 3_6 --------------------------------------------------------------------
library(future.apply)
plan(multisession(workers = 10))

boot_tstart = Sys.time()
boot.model3_6.out = future_lapply(1:R, function(x) cluster_boot_fun3(data = matched, split_inds = split_inds, sampled_pairs = sampled_pairs, itr_id = x, timecut = c(2)*365.25, times = c(2, 14)*365.25,
                                                                     dir_out_boot = paste0(dir_out,"main/bootstrap/model3_6/")), future.seed = FALSE)
boot_tend = Sys.time()
boot_tend - boot_tstart

boot.model3_6.out2 = do.call("rbind", boot.model3_6.out)
boot.model3_6.res = boot.model3_6.out2 %>% group_by(times) %>% summarise(mean   = across(HR:survratio, mean),
                                                                         median = across(HR:survratio, median),
                                                                         lower  = across(HR:survratio, function(x)quantile(x, 0.025)),
                                                                         upper  = across(HR:survratio, function(x) quantile(x, 0.975)))
saveRDS(boot.model3_6.res, file = paste0(dir_out,"main/bootstrap/", "boot.model3_6.res.RDS"))


# ==============================================================================
# Extra: Unmatched analysis
# ==============================================================================
# load m.dat.full for spec12 in 03-mataching_balance.R
m.dat.full   = readRDS(paste0(dir_matched,"/byMonth/mth_", dirName, "_1to3_notrim.RDS"))
