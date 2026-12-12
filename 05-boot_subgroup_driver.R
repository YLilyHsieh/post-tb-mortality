source("00-libraries.R")
dir_out_root = file.path(dir_out, "survival_mort")  # the spec scripts overwrite dir_out with the spec folder
sink(file = file.path(dir_out_root, "boot_stratification_driver.txt"))


R = 1000

tic13 = Sys.time()
source("05-subgroup_boot_spec13.R")
toc13 = Sys.time()
time13 = toc13 - tic13; time13
saveRDS(time13, file = file.path(dir_out_root, "boot_time13_strata.RDS"))
 

tic12 = Sys.time()
source("05-subgroup_boot_spec12.R")
toc12 = Sys.time()
time12 = toc12 - tic12; time12
saveRDS(time12, file = file.path(dir_out_root, "boot_time12_strata.RDS"))
 

tic14 = Sys.time()
source("05-subgroup_boot_spec14.R")
toc14 = Sys.time()
time14 = toc14 - tic14; time14
saveRDS(time14, file = file.path(dir_out_root, "boot_time14_strata.RDS"))

sink()