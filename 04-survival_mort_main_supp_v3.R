
# ==============================================================================
# Step 0. Data preparation  
# ==============================================================================

dirName = "exact13"
matchedratio = 3
source("04-survival_helper_supp.R")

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

## Number of deaths (events)
sum(matched[matched$t_ind == 1,]$death)
sum(matched[matched$t_ind == 0,]$death)

## Mortality rate - crude
crude.case = sum(matched[matched$t_ind == 1,]$death)/
  sum(matched[matched$t_ind == 1,]$time/365.25) * 1000
crude.control = sum(matched[matched$t_ind == 0,]$death)/sum(matched[matched$t_ind == 0,]$time/365.25) * 1000
crude.case
crude.control

# ==============================================================================
# Step 1 Bootstrapping for variance estimation (if interm results are not retrievable)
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
saveRDS(boot.model1.res, file = paste0(dir_out,"main/bootstrap/", "boot.model1.res_supp.RDS"))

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
saveRDS(boot.model3_1.res, file = paste0(dir_out,"main/bootstrap/", "boot.model3_1.res_supp.RDS"))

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
saveRDS(boot.model3_2.res, file = paste0(dir_out,"main/bootstrap/", "boot.model3_2.res_supp.RDS"))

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
saveRDS(boot.model3_3.res, file = paste0(dir_out,"main/bootstrap/", "boot.model3_3.res_supp.RDS"))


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
saveRDS(boot.model3_4.res, file = paste0(dir_out,"main/bootstrap/", "boot.model3_4.res_supp.RDS"))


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
saveRDS(boot.model3_5.res, file = paste0(dir_out,"main/bootstrap/", "boot.model3_5.res_supp.RDS"))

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
saveRDS(boot.model3_6.res, file = paste0(dir_out,"main/bootstrap/", "boot.model3_6.res_supp.RDS"))

