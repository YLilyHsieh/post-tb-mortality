
# ==============================================================================
# For Step 1. Define subgroups in 04-survival_mort_subgroup.R
# ==============================================================================

# By sex -----------------------------------------------------------------------
index1 = index0 = NULL
index1 = matched_tbinfo %>% filter(t_ind == 1 & sex == 1) %>% pull(subclass)
index0 = matched_tbinfo %>% filter(t_ind == 1 & sex != 1) %>% pull(subclass)

matched_sex1 = matched_tbinfo %>% filter(subclass %in% index1) %>% mutate(effmodifier = 1)
matched_sex0 = matched_tbinfo %>% filter(subclass %in% index0) %>% mutate(effmodifier = 0)
matched_sex = rbind(matched_sex1, matched_sex0) %>% mutate(effmodifier = as.factor(effmodifier))

# By age group -----------------------------------------------------------------
index1 = matched_tbinfo %>% filter(t_ind == 1 & age <= 50) %>% pull(subclass)
index2 = matched_tbinfo %>% filter(t_ind == 1 & age > 50 & age <= 65) %>% pull(subclass)
index3 = matched_tbinfo %>% filter(t_ind == 1 & age > 65 & age <= 75) %>% pull(subclass)
index4 = matched_tbinfo %>% filter(t_ind == 1 & age > 75 ) %>% pull(subclass)


matched_agegrp1 = matched_tbinfo %>% filter(subclass %in% index1) %>% mutate(effmodifier = 1)
matched_agegrp2 = matched_tbinfo %>% filter(subclass %in% index2) %>% mutate(effmodifier = 2)
matched_agegrp3 = matched_tbinfo %>% filter(subclass %in% index3) %>% mutate(effmodifier = 3)
matched_agegrp4 = matched_tbinfo %>% filter(subclass %in% index4) %>% mutate(effmodifier = 4)

matched_agegrp = rbind(matched_agegrp1, matched_agegrp2, matched_agegrp3, matched_agegrp4)  %>% mutate(effmodifier = as.factor(effmodifier))


matched_age = matched_tbinfo %>% rename(effmodifier = age)

index_two_1 = matched_tbinfo %>% filter(t_ind == 1 & age > 70) %>% pull(subclass)
index_two_2 = matched_tbinfo %>% filter(t_ind == 1 & age <= 70) %>% pull(subclass)

matched_agetwogrps1 = matched_tbinfo %>% filter(subclass %in% index_two_1) %>% mutate(effmodifier = 1)
matched_agetwogrps0 = matched_tbinfo %>% filter(subclass %in% index_two_2) %>% mutate(effmodifier = 0)
matched_agetwogrps = rbind(matched_agetwogrps1, matched_agetwogrps0)  %>% mutate(effmodifier = as.factor(effmodifier))


# By treatment outcome ---------------------------------------------------------
index1 = index0 = NULL
index1 = matched_tbinfo %>% filter(t_ind == 1 & why_miss %in% c("1", "O")) %>% pull(subclass)
index0 = matched_tbinfo %>% filter(t_ind == 1 & why_miss != 1) %>% pull(subclass)

matched_txcomp1 = matched_tbinfo %>% filter(subclass %in% index1) %>% mutate(effmodifier = 1)
matched_txcomp0 = matched_tbinfo %>% filter(subclass %in% index0) %>% mutate(effmodifier = 0)
matched_txcomp = rbind(matched_txcomp1, matched_txcomp0)  %>% mutate(effmodifier = as.factor(effmodifier))

# By cavity --------------------------------------------------------------------
index1 = index0 = NULL
index1 = matched_tbinfo %>% filter(t_ind == 1 & xres1 == "C") %>% pull(subclass)
index0 = matched_tbinfo %>% filter(t_ind == 1 & xres1 != "C") %>% pull(subclass)

matched_cavity1 = matched_tbinfo %>% filter(subclass %in% index1) %>% mutate(effmodifier = 1) 
matched_cavity0 = matched_tbinfo %>% filter(subclass %in% index0) %>% mutate(effmodifier = 0)
matched_cavity = rbind(matched_cavity1, matched_cavity0)  %>% mutate(effmodifier = as.factor(effmodifier))

# By culture -------------------------------------------------------------------
index1 = index0 = NULL
index1 = matched_tbinfo %>% filter(t_ind == 1 & clcode_final == 1) %>% pull(subclass)
index0 = matched_tbinfo %>% filter(t_ind == 1 & clcode_final != 1) %>% pull(subclass)

matched_culture1 = matched_tbinfo %>% filter(subclass %in% index1) %>% mutate(effmodifier = 1)
matched_culture0 = matched_tbinfo %>% filter(subclass %in% index0) %>% mutate(effmodifier = 0)
matched_culture = rbind(matched_culture1, matched_culture0)  %>% mutate(effmodifier = as.factor(effmodifier))

# By smear ---------------------------------------------------------------------
index1 = index0 = NULL
index1 = matched_tbinfo %>% filter(t_ind == 1 & mcode_final == 1) %>% pull(subclass)
index0 = matched_tbinfo %>% filter(t_ind == 1 & mcode_final != 1) %>% pull(subclass)

matched_smear1 = matched_tbinfo %>% filter(subclass %in% index1) %>% mutate(effmodifier = 1) 
matched_smear0 = matched_tbinfo %>% filter(subclass %in% index0) %>% mutate(effmodifier = 0)
matched_smear = rbind(matched_smear1, matched_smear0)  %>% mutate(effmodifier = as.factor(effmodifier))



pairs_ids_subgroup = function( data, subgroup){
  assign(paste0("pairs_ids_", subgroup), unique(data$subclass), envir = .GlobalEnv)
  assign(paste0("split_inds_", subgroup), split(seq_len(nrow(data)), data$subclass), envir = .GlobalEnv)
}

sampled_pairs_subgroup = function(R, subgroup, pairs_ids_subgroup){
  if(subgroup %in% "cavity1"){
    set.seed(02215)
  } else {
    set.seed(02138)
  }
  assign(paste0("sampled_pairs_", subgroup), lapply(c(1:R), function(x) sample(pairs_ids_subgroup, size = length(unique(pairs_ids_subgroup)), replace = T)), envir = .GlobalEnv)
}


# ==============================================================================
# For Step 3. Bootstrapping for variance estimation in 04-survival_mort_subgroup.R
# ==============================================================================

pairs_ids_subgroup(data = matched_txcomp,  subgroup = "txcomp")
pairs_ids_subgroup(data = matched_smear,   subgroup = "smear")
pairs_ids_subgroup(data = matched_cavity,  subgroup = "cavity")
pairs_ids_subgroup(data = matched_culture, subgroup = "culture")
pairs_ids_subgroup(data = matched_sex,     subgroup = "sex")
pairs_ids_subgroup(data = matched_agetwogrps, subgroup = "agetwogrps")

sampled_pairs_subgroup(R = 1000, subgroup = "txcomp",  pairs_ids_subgroup = pairs_ids_txcomp)
sampled_pairs_subgroup(R = 1000, subgroup = "smear",   pairs_ids_subgroup = pairs_ids_smear)
sampled_pairs_subgroup(R = 1000, subgroup = "cavity",  pairs_ids_subgroup = pairs_ids_cavity)
sampled_pairs_subgroup(R = 1000, subgroup = "culture", pairs_ids_subgroup = pairs_ids_culture)
sampled_pairs_subgroup(R = 1000, subgroup = "sex",     pairs_ids_subgroup = pairs_ids_sex)
sampled_pairs_subgroup(R = 1000, subgroup = "agetwogrps",  pairs_ids_subgroup = pairs_ids_agetwogrps)

pairs_ids_subgroup(data = matched_txcomp1,  subgroup = "txcomp1")
pairs_ids_subgroup(data = matched_smear1,   subgroup = "smear1")
pairs_ids_subgroup(data = matched_cavity1,  subgroup = "cavity1")
pairs_ids_subgroup(data = matched_culture1, subgroup = "culture1")
pairs_ids_subgroup(data = matched_sex1,     subgroup = "sex1")
pairs_ids_subgroup(data = matched_agetwogrps1, subgroup = "agetwogrps1")

sampled_pairs_subgroup(R = 1000, subgroup = "txcomp1",  pairs_ids_subgroup = pairs_ids_txcomp1)
sampled_pairs_subgroup(R = 1000, subgroup = "smear1",   pairs_ids_subgroup = pairs_ids_smear1)
sampled_pairs_subgroup(R = 1000, subgroup = "cavity1",  pairs_ids_subgroup = pairs_ids_cavity1)
sampled_pairs_subgroup(R = 1000, subgroup = "culture1", pairs_ids_subgroup = pairs_ids_culture1)
sampled_pairs_subgroup(R = 1000, subgroup = "sex1",     pairs_ids_subgroup = pairs_ids_sex1)
sampled_pairs_subgroup(R = 1000, subgroup = "agetwogrps1",  pairs_ids_subgroup = pairs_ids_agetwogrps1)

pairs_ids_subgroup(data = matched_txcomp0,  subgroup = "txcomp0")
pairs_ids_subgroup(data = matched_smear0,   subgroup = "smear0")
pairs_ids_subgroup(data = matched_cavity0,  subgroup = "cavity0")
pairs_ids_subgroup(data = matched_culture0, subgroup = "culture0")
pairs_ids_subgroup(data = matched_sex0,     subgroup = "sex0")
pairs_ids_subgroup(data = matched_agetwogrps0, subgroup = "agetwogrps0")

sampled_pairs_subgroup(R = 1000, subgroup = "txcomp0",  pairs_ids_subgroup = pairs_ids_txcomp0)
sampled_pairs_subgroup(R = 1000, subgroup = "smear0",   pairs_ids_subgroup = pairs_ids_smear0)
sampled_pairs_subgroup(R = 1000, subgroup = "cavity0",  pairs_ids_subgroup = pairs_ids_cavity0)
sampled_pairs_subgroup(R = 1000, subgroup = "culture0", pairs_ids_subgroup = pairs_ids_culture0)
sampled_pairs_subgroup(R = 1000, subgroup = "sex0",     pairs_ids_subgroup = pairs_ids_sex0)
sampled_pairs_subgroup(R = 1000, subgroup = "agetwogrps0",  pairs_ids_subgroup = pairs_ids_agetwogrps0)

pairs_ids_subgroup(data = matched_agegrp1, subgroup = "agegrp1")
pairs_ids_subgroup(data = matched_agegrp2, subgroup = "agegrp2")
pairs_ids_subgroup(data = matched_agegrp3, subgroup = "agegrp3")
pairs_ids_subgroup(data = matched_agegrp4, subgroup = "agegrp4")

sampled_pairs_subgroup(R = 1000, subgroup = "agegrp1",  pairs_ids_subgroup = pairs_ids_agegrp1)
sampled_pairs_subgroup(R = 1000, subgroup = "agegrp2",  pairs_ids_subgroup = pairs_ids_agegrp2)
sampled_pairs_subgroup(R = 1000, subgroup = "agegrp3",  pairs_ids_subgroup = pairs_ids_agegrp3)
sampled_pairs_subgroup(R = 1000, subgroup = "agegrp4",  pairs_ids_subgroup = pairs_ids_agegrp4)

