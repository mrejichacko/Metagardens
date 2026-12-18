################################################################################
# Urban densification reduces food-web robustness despite partial gains through
# local habitat improvements
#
# Prepare food-web modelling dataset
# Author: Merin Reji Chacko
# Last update: 17.12.2026
################################################################################

rm(list = ls())
gc()

library(data.table)


# ==============================================================================
# 1. LOAD ENVIRONMENTAL PREDICTORS
# ==============================================================================

predictors <- fread("data/pca_environmental_predictors.csv")
environment <- fread("data/environmental_predictors_raw.csv")

# Site 9 was excluded because the management survey was incomplete
environment <- subset(environment, site != 9)

environment$gardentype_allotment <- ifelse(
  environment$gardentype_allotment == 1,
  "allotment",
  "private"
)

environment$garden_type <- as.factor(
  environment$gardentype_allotment
)

env <- environment[, .(site, plant_diversity, garden_area, garden_type)]

df <- merge(predictors, env, by = "site")

rm(environment, env)

# ==============================================================================
# 2. LOAD EMPIRICAL AND NULL-MODEL FOOD-WEB METRICS
# ==============================================================================

web <- fread("data/local_network_metrics.csv")
null <- fread("data/local_network_null_metrics.csv")

# Standardise site-column name from Id 
names(web)[1] <- "site"
names(null)[1] <- "site"

# Remove site 9
web <- subset(web, site != 9)
null <- subset(null, site != 9)

# ==============================================================================
# 3. SUMMARISE NULL MODELS
# ==============================================================================

# Only metrics used as null-standardised z-scores in downstream models
null_summary <- null[
  ,
  .(
    mod_mean = mean(modularity),
    mod_sd = sd(modularity),
    
    nest_mean = mean(nestedness),
    nest_sd = sd(nestedness),
    
    ds_mean = mean(degree_skewness),
    ds_sd = sd(degree_skewness)
  ),
  by = site
]

# ==============================================================================
# 4. CALCULATE NULL-STANDARDISED Z-SCORES
# ==============================================================================

web_z <- merge(web, null_summary, by = "site")

web_z[, `:=`(
  modularity_z = (modularity - mod_mean) / mod_sd,
  nestedness_z = (nestedness - nest_mean) / nest_sd,
  ds_z = (degree_skewness - ds_mean) / ds_sd
)]

z_scores <- web_z[, .(site, modularity_z, nestedness_z, ds_z)]

rm(web_z, null, null_summary)

# ==============================================================================
# 5. MERGE MODELLING DATA
# ==============================================================================

df <- merge(df, web, by = "site")
df <- merge(df, z_scores, by = "site")

# ==============================================================================
# 6. SAVE MODELLING DATASET
# ==============================================================================

saveRDS(df, file = "data/modelling_df.rds") 

# ==============================================================================
# SESSION INFO
# ==============================================================================

sessionInfo()
# R version 4.6.2 (2026-10-29 ucrt)
# Platform: x86_64-w64-mingw32/x64
# Running under: Windows 11 x64 (build 26200)
# 
# Matrix products: default
# LAPACK version 3.12.1
# 
# locale:
#   [1] LC_COLLATE=English_Switzerland.utf8  LC_CTYPE=English_Switzerland.utf8   
# [3] LC_MONETARY=English_Switzerland.utf8 LC_NUMERIC=C                        
# [5] LC_TIME=English_Switzerland.utf8    
# 
# time zone: Europe/Zurich
# tzcode source: internal
# 
# attached base packages:
#   [1] stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
#   [1] data.table_1.18.6.1
# 
# loaded via a namespace (and not attached):
#   [1] compiler_4.6.2    tools_4.6.2       rstudioapi_0.19.0