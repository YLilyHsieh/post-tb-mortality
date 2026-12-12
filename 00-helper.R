
# The raw MJ data set
MJ = read_csv(file.path(dir_raw, "<MJ file name>.csv")) # this file is not available to the public

# drop invalid data
MJ = MJ %>% filter(!is.na(ID) & !is.na(yr) & !is.na(age)) %>%
  filter(id_S == gender) 
MJ$birthyr  = MJ$yr  - MJ$age
MJ$uniqueID  = paste0(MJ$ID, MJ$birthyr)