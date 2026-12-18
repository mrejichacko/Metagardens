################################################################################
# Urban densification reduces food-web robustness despite partial gains through
# local habitat improvements
#
# Estimate genus-level sensitivity to urban density using occupancy models
# Author: Merin Reji Chacko
# Last update: 17.12.2026
################################################################################

rm(list = ls())
gc()

library(data.table)
library(dplyr)
library(tidyr)
library(glmmTMB)
library(DHARMa)
library(stringr)

# ==============================================================================
# 1. LOAD DATA
# ==============================================================================

occurrences <- fread("data/co-occurrence_matrix.csv", header = T)
checklist <- fread("data/checklist_of_species.csv")

pca_predictors <- read.csv("data/pca_environmental_predictors.csv")
environment <- read.csv("data/environmental_predictors_raw.csv")


# ==============================================================================
# 2. PREPARE GENUS-LEVEL OCCURRENCE DATA
# ==============================================================================

# Extract genus names and collapse species-level occurrences to genus-level
occurrences[, Genus := word(Name, 1)]

occurrences <- occurrences[
  ,
  lapply(.SD, function(x) as.integer(any(x == 1))),
  by = Genus,
  .SDcols = -1
]

# Site 9 was excluded from analyses because the management survey was incomplete
occurrences <- occurrences[, -"9"]

# Identify animal genera
animals <- unique(checklist[group != "Plant", Genus])

# Retain animal genera only
occur_animal <- occurrences[Genus %in% animals]

# Convert occurrence matrix to long format
occur_long <- occur_animal %>%
  pivot_longer(
    cols = -Genus,
    names_to = "site",
    values_to = "presence"
  ) %>%
  mutate(site = as.numeric(site))


# ==============================================================================
# 3. PREPARE ENVIRONMENTAL PREDICTORS
# ==============================================================================

# Higher lan_pc1 values indicate greater urban density
environment <- environment %>%
  filter(site != 9) %>%
  select(site, garden_area, gardentype_allotment)

predictors <- merge(
  pca_predictors,environment, by = "site")

data_model <- merge(
  occur_long, predictors, by = "site")

# Categorical garden type
data_model$gardentype_allotment <- factor(
  data_model$gardentype_allotment,
  levels = c(0, 1),
  labels = c("private", "allotment")
)

data_model$Genus <- factor(data_model$Genus)

# ==============================================================================
# 4. FIT OCCUPANCY MODEL
# ==============================================================================

# Genus-specific random intercepts account for differences in baseline occupancy.
# Genus-specific random slopes for urban density allow taxa to differ in their
# sensitivity to densification.

m <- glmmTMB(
  presence ~ lan_pc1 + loc_pc1 + garden_area + gardentype_allotment +
    (1 + lan_pc1 | Genus),
  data = data_model,
  family = binomial()
)

summary(m)

# ==============================================================================
# 5. MODEL DIAGNOSTICS
# ==============================================================================

sim <- simulateResiduals(m)

plot(sim)
# Outliers need checking with bootstrep
testOutliers(sim, type = "bootstrap") # This is absolutely fine
testDispersion(sim)
testZeroInflation(sim)

plotResiduals(sim, data_model$lan_pc1)
plotResiduals(sim, data_model$loc_pc1)
plotResiduals(sim, data_model$garden_area)
plotResiduals(sim, data_model$gardentype_allotment) # this is not a severe issue


# ==============================================================================
# 6. EXTRACT GENUS-LEVEL URBAN SENSITIVITY
# ==============================================================================

random_effects <- ranef(m)$cond$Genus
fixed_effects <- fixef(m)$cond

sensitivity <- data.frame(
  Genus = rownames(random_effects),
  
  # Genus-specific urban-density coefficient:
  # fixed urban-density effect + genus-specific random-slope deviation
  beta_lan = fixed_effects["lan_pc1"] +
    random_effects[, "lan_pc1"],
  
  # Local habitat quality was fitted as a fixed effect only
  beta_loc = fixed_effects["loc_pc1"],
  
  # Genus-specific occupancy intercept
  intercept = fixed_effects["(Intercept)"] +
    random_effects[, "(Intercept)"]
) # the warning is a naming issue, it's fine

# More negative beta_lan values indicate greater sensitivity to urban density
sensitivity <- sensitivity[order(sensitivity$beta_lan), ]


# ==============================================================================
# 7. SAVE RESULTS
# ==============================================================================

fwrite(
  sensitivity,
  "output/results/occupancy_model_sensitivity.csv"
)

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
#   [1] stringr_1.6.0       DHARMa_0.5.1        glmmTMB_1.1.15.2    tidyr_1.3.2        
# [5] dplyr_1.2.1         data.table_1.18.6.1
# 
# loaded via a namespace (and not attached):
#   [1] sandwich_3.1-3      generics_0.1.4      stringi_1.8.9       lattice_0.23-1     
# [5] lme4_2.1-0          magrittr_2.0.5      grid_4.6.2          estimability_2.0.0 
# [9] mvtnorm_1.5-0       Matrix_1.7-6        RTMB_2.0            survival_3.8-12    
# [13] multcomp_1.4-32     mgcv_1.9-4          purrr_1.2.2         TH.data_1.1-5      
# [17] codetools_0.2-20    numDeriv_2016.8-1.1 reformulas_0.4.4    Rdpack_2.6.6       
# [21] cli_3.6.6           rlang_1.3.0         rbibutils_2.4.1     splines_4.6.2      
# [25] tools_4.6.2         nloptr_2.2.1        coda_0.19-4.1       minqa_1.2.8        
# [29] boot_1.3-32         vctrs_0.7.3         R6_2.6.1            zoo_1.9-1          
# [33] lifecycle_1.0.5     emmeans_2.0.5       MASS_7.3-66         pkgconfig_2.0.3    
# [37] pillar_1.11.1       glue_1.8.1          Rcpp_1.1.2          tibble_3.3.1       
# [41] tidyselect_1.2.1    rstudioapi_0.19.0   xtable_1.8-8        nlme_3.1-171       
# [45] TMB_1.9.25          compiler_4.6.2 