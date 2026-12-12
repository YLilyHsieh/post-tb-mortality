
source("02-match_helper.R")

 
# ==============================================================================
# Combine all risksets to one dataset for each matching specification
# ==============================================================================

# Create useful functions ------------------------------------------------------

## Match by Month  
 
getMatchedData_mth = function(dirName, matchMth, drop.unmatched, nearest = NULL, ratio, fullmatch){
  
  print(paste("Read in", matchMth))
  
  if(nearest){
    m.out = readRDS(paste0(dir_matched,"byMonth/",dirName,"/out_",matchMth,"_1to",ratio,".RDS"))
  } else {
    m.out = readRDS(paste0(dir_matched,"byMonth/",dirName,"/out_",matchMth,".RDS"))
  }
  
 matchMth_ind = str_pad(which(matchMths == matchMth), 3, pad = "0")
  
  if(length(class(m.out)) == 1){
    if(class(m.out) == "matchit"){
      
      m.dat = match.data(m.out, drop.unmatched = drop.unmatched) 
      
      if(fullmatch){
        mm <- na.omit(m.out$match.matrix)
        m.dat <- m.dat[rownames(m.dat) %in% rownames(mm) |
                            rownames(m.dat) %in% mm | is.na(m.dat$subclass),]
      } 
      
      m.dat$matchMth_ind = matchMth_ind
      
      
     } else {m.dat = NULL}
  } else {
    m.dat = NULL
  }
  
  return(m.dat)
}


mergeMatchedData_mth = function(dirName, matchMths, drop.unmatched, nearest, ratio, fullmatch){
  
  full = lapply(matchMths, function(x) getMatchedData_mth(dirName, x, drop.unmatched, nearest = nearest, ratio, fullmatch))
  out  = do.call("rbind", full)
  
  if(nearest){
    if (drop.unmatched & fullmatch){
      saveRDS(out, paste0(dir_matched,"byMonth/mth_", dirName, "_1to",ratio,"_matched.RDS"))
    } else if (drop.unmatched & !fullmatch){
      saveRDS(out, paste0(dir_matched,"byMonth/mth_", dirName, "_1to",ratio,"_matched_notrim.RDS" ))
    } else if (!drop.unmatched & fullmatch){
      saveRDS(out, paste0(dir_matched,"byMonth/mth_", dirName, "_1to",ratio,".RDS" ))
    } else if (!drop.unmatched & !fullmatch){
      saveRDS(out, paste0(dir_matched,"byMonth/mth_", dirName, "_1to",ratio,"_notrim.RDS"))
    }
  } else {
    if (drop.unmatched){
      saveRDS(out, paste0(dir_matched,"byMonth/mth_", dirName, "_matched.RDS"))
    } else {
      saveRDS(out, paste0(dir_matched,"byMonth/mth_", dirName, ".RDS"))
    }
  }

  return(out)
}

matched_dropunmatchF_fullmatchF = mergeMatchedData_mth("exact08", matchMths[1:10], drop.unmatched = F, nearest = T, ratio = 3, fullmatch = F)
sum(matched_dropunmatchF_fullmatchF$t_ind)
sum(matched_dropunmatchF_fullmatchF$t_ind == 1 & is.na(matched_dropunmatchF_fullmatchF$subclass))
sum(matched_dropunmatchF_fullmatchF$t_ind == 1 & !is.na(matched_dropunmatchF_fullmatchF$subclass))
table(matched_dropunmatchF_fullmatchF$subclass)[table(matched_dropunmatchF_fullmatchF$subclass) != 4] 

matched_dropunmatchT_fullmatchT = mergeMatchedData_mth("exact08", matchMths[1:10], drop.unmatched = T, nearest = T, ratio = 3, fullmatch = T)
sum(matched_dropunmatchT_fullmatchT$t_ind)

length(unique(matched_debug[matched_debug$t_ind == 1,]$uniqueID))
length(unlist(pt_list.mth[1:10]))

matched_debug2 = mergeMatchedData_mth("exact08", matchMths[1:10], drop.unmatched = T, nearest = T, ratio = 3, fullmatch = T)
sum(matched_debug2$t_ind)

matched_debug2_recall = readRDS(paste0(dir_matched,"byMonth/mth_", dirName, "_1to3_matched.RDS"))
sum(matched_debug2_recall[matched_debug2_recall$matchMth_ind %in% c("001", "002", "003", "004", "005",
                                                                    "006", "007", "008", "009", "010"),]$t_ind)
out = mergeMatchedData_mth("exact09", matchMths[1:10], drop.unmatched = F, nearest = T, ratio = 3, fullmatch = F)
# Execute rbind ----------------------------------------------------------------

t0 = Sys.time()
mergeMatchedData_mth("exact07", matchMths, drop.unmatched = F, nearest = T, ratio = 3, fullmatch = T)
t1 = Sys.time()
t1 - t0

t0 = Sys.time()
mergeMatchedData_mth("exact08", matchMths, drop.unmatched = F, nearest = T, ratio = 3, fullmatch = T)
t1 = Sys.time()
t1 - t0

t0.2 = Sys.time()
m.dat09_full = mergeMatchedData_mth("exact09", matchMths, drop.unmatched = F, nearest = T, ratio = 3, fullmatch = F)
t1.2 = Sys.time()
t1 - t0

t0 = Sys.time()
m.dat09_matched = mergeMatchedData_mth("exact09", matchMths, drop.unmatched = T, nearest = T, ratio = 3, fullmatch = T)
t1 = Sys.time()
t1 - t0

t0 = Sys.time()
m.dat = mergeMatchedData_mth("exact10", matchMths, drop.unmatched = F, nearest = T, ratio = 3, fullmatch = F)
t1 = Sys.time()
t1 - t0

t0 = Sys.time()
m.dat2 = mergeMatchedData_mth("exact10", matchMths, drop.unmatched = T, nearest = T, ratio = 3, fullmatch = T)
t1 = Sys.time()
t1 - t0

t0 = Sys.time()
m.dat   = readRDS(paste0(dir_matched,"/byMonth/mth_", dirName, "_1to3.RDS"))
t1 = Sys.time()
readt = t1 - t0


m.dat12_full = mergeMatchedData_mth("exact12", matchMths, drop.unmatched = F, nearest = T, ratio = 3, fullmatch = F)
baltab = bal.tab(as.formula(paste("t_ind ~", paste(matchSpec, collapse = "+" ))), 
                 data = m.dat12_full, un = T, s.d.denom = "treated",
                 stats = c("m", "v", "ks"), weights = m.dat12_full$weights) 
saveRDS(baltab, paste0(dir_matched,"/byMonth/mth_exact12_1to3_baltab.RDS"))

m.dat12_full = readRDS(paste0(dir_matched,"/byMonth/mth_exact12_1to3_notrim.RDS"))

rm(m.dat12_full)

m.dat13_full = mergeMatchedData_mth("exact13", matchMths, drop.unmatched = F, nearest = T, ratio = 3, fullmatch = F)
baltab = bal.tab(as.formula(paste("t_ind ~", paste(matchSpec, collapse = "+" ))), 
                 data = m.dat13_full, un = T, s.d.denom = "treated",
                 stats = c("m", "v", "ks"), weights = m.dat13_full$weights) 
saveRDS(baltab, paste0(dir_matched,"/byMonth/mth_exact13_1to3_baltab.RDS"))

rm(m.dat13_full)


m.dat14_full = mergeMatchedData_mth("exact14", matchMths, drop.unmatched = F, nearest = T, ratio = 3, fullmatch = F)
baltab = bal.tab(as.formula(paste("t_ind ~", paste(matchSpec, collapse = "+" ))), 
                 data = m.dat14_full, un = T, s.d.denom = "treated",
                 stats = c("m", "v", "ks"), weights = m.dat14_full$weights) 
saveRDS(baltab, paste0(dir_matched,"/byMonth/mth_exact14_1to3_baltab.RDS"))

rm(m.dat14_full)



m.dat12_matched = mergeMatchedData_mth("exact12", matchMths, drop.unmatched = T, nearest = T, ratio = 3, fullmatch = T)
m.dat13_matched = mergeMatchedData_mth("exact13", matchMths, drop.unmatched = T, nearest = T, ratio = 3, fullmatch = T)
m.dat14_matched = mergeMatchedData_mth("exact14", matchMths, drop.unmatched = T, nearest = T, ratio = 3, fullmatch = T)
m.dat15_matched = mergeMatchedData_mth("exact15", matchMths, drop.unmatched = T, nearest = T, ratio = 3, fullmatch = T)

m.dat10_matched = readRDS(paste0(dir_matched,"byMonth/mth_", "exact10", "_1to",ratio,"_matched.RDS"))
m.dat13_matched = readRDS(paste0(dir_matched,"byMonth/mth_", dirName, "_1to",ratio,"_matched.RDS"))
 



# ==============================================================================
# Check balance
# ==============================================================================

# load rbind dataset for each matching spec

dirName = "exact15"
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

t0 = Sys.time()
m.dat   = readRDS(paste0(dir_matched,"/byMonth/mth_", dirName, "_1to3_matched.RDS"))
m.dat.full   = readRDS(paste0(dir_matched,"/byMonth/mth_", dirName, "_1to3_notrim.RDS"))
t1 = Sys.time()
readt = t1 - t0

# examine which subclass does not have a full 1:k match
matchratio = m.dat %>% group_by(subclass) %>% summarise(n = length(t_ind) - 1); table(matchratio$n)
matchratio2 = matchratio %>% filter(n == 3) %>% pull(subclass) %>% unique()

# sample size with full 1:k match
m.dat_1tok = m.dat %>% filter(subclass %in% matchratio2 | is.na(subclass))
m.dat_1tok$new_weights = 1

TableOne2 = tableone::CreateTableOne(strata = "t_ind", vars = unique(c(matchSpec, addTableOneVar)), 
                                     factorVars = unique(c(matchSpec, addTableOneVarCat)), data = m.dat_1tok)
saveRDS(TableOne2, paste0(dir_matched, paste0("/byMonth/mth_", dirName, "_1to3_tableone.RDS")))
TableOne2 = readRDS(paste0(dir_matched,"/byMonth/mth_exact10_1to3_tableone.RDS"))
 
# summary stat in the whole data (matched and unmatched) -- needed to plot the love plot manually

t0 = Sys.time()
baltab = bal.tab(as.formula(paste("t_ind ~", paste(matchSpec, collapse = "+" ))), 
                 data = m.dat.full, un = T, s.d.denom = "treated",
                 stats = c("m", "v", "ks"), weights = m.dat.full$weights) 
t1 = Sys.time()
baltabt = t1 - t0
saveRDS(baltab, paste0(dir_matched,"/byMonth/mth_exact14_1to3_baltab.RDS"))


baltab09 = readRDS(paste0(dir_matched,"/byMonth/mth_exact09_1to3_baltab.RDS"))


# ==============================================================================
# Unmatched
# ==============================================================================
sum(m.dat.full$t_ind)

unmatched_cases = m.dat.full %>% filter(t_ind == 1 & is.na(subclass))
nrow(unmatched_cases)
TableOne_unmatched = tableone::CreateTableOne( vars = unique(c(matchSpec, addTableOneVar)), 
                                              factorVars = unique(c(matchSpec, addTableOneVarCat)), data = unmatched_cases)


matchratio = m.dat.full %>% group_by(subclass) %>% summarise(n = length(t_ind) - 1); table(matchratio$n)
matchratio2 = matchratio %>% filter(n == 3) %>% pull(subclass) %>% unique()
matchratio3 = matchratio %>% filter(n %in% c(1,2)) %>% pull(subclass) %>% unique()

# partially matched cases (fewer than k controls)
m.dat_1tolessthank = m.dat.full %>% filter(t_ind == 1 & subclass %in% matchratio3)
m.dat_1tolessthank$new_weights = 1
nrow(m.dat_1tolessthank)
TableOne_partialmatched = tableone::CreateTableOne( vars = unique(c(matchSpec, addTableOneVar)), 
                                               factorVars = unique(c(matchSpec, addTableOneVarCat)), data = m.dat_1tolessthank)

matched_cases =  m.dat.full %>% filter(t_ind == 1 & subclass %in% matchratio2)

 

m.dat.cases = m.dat.full %>% filter(t_ind == 1) %>% mutate(matched_stats = case_when(is.na(subclass) ~ "0",
                                                                                     subclass %in% matchratio3 ~ "0.5",
                                                                                     subclass %in% matchratio2 ~ "1"))
TableOne_cases = tableone::CreateTableOne(strata = "matched_stats", vars = unique(c(matchSpec, addTableOneVar)), 
                                                   factorVars = unique(c(matchSpec, addTableOneVarCat)), data = m.dat.cases) 

m.dat.cases15 = m.dat.full %>% filter(t_ind == 1) %>% mutate(matched_stats = case_when(
                                                                                     subclass %in% matchratio3 ~ "0.5",
                                                                                     subclass %in% matchratio2 ~ "1"))
TableOne_cases15 = tableone::CreateTableOne(strata = "matched_stats", vars = unique(c(matchSpec, addTableOneVar)), 
                                          factorVars = unique(c(matchSpec, addTableOneVarCat)), data = m.dat.cases15) 

