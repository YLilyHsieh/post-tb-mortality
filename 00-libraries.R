setwd("MY_WORKING_DIRECTORY")

dir_raw  = "RAW_DATA_DIRECTORY"
dir_data = "DATA_DIRECTORY"
dir_out  = "OUTPUT_DIRECTORY"

dir_matched = file.path(dir_data, "03-Matched/")
library(dplyr)
library(readr)
library(stringr)
library(ggplot2)
library(cobalt)

library(MatchIt)

library(survival)
library(marginaleffects)
library(boot)
library(broom)

library(xtable)

# library(future.apply)
# plan(multisession(workers = 11))

