################################################################################
# Urban densification reduces food-web robustness despite partial gains through
# local habitat improvements
#
# Sensitivity to network size and connectance
# Author: Merin Reji Chacko
# Last update: 17.12.2026
################################################################################

rm(list = ls())
gc()

library(dplyr)
library(broom)
library(ggplot2)

# ==============================================================================
# 1. LOAD AND PREPARE DATA
# ==============================================================================

df <- readRDS("data/modelling_df.rds")

df <- df %>%
  mutate(
    log_area = scale(log(garden_area))[, 1]
  ) %>%
  filter(
    if_all(
      c(
        nestedness, modularity, degree_skewness,
        richness, connectance,
        loc_pc1, lan_pc1, log_area
      ),
      is.finite
    ),
    !is.na(garden_type)
  ) %>%
  mutate(
    # Standardise empirical response variables
    nest_std = scale(nestedness)[, 1],
    mod_std = scale(modularity)[, 1],
    deg_skew_std = scale(degree_skewness)[, 1],
    
    # Standardise additional covariates
    richness_std = scale(richness)[, 1],
    connectance_std = scale(connectance)[, 1]
  )


# ==============================================================================
# 2. FIT ORIGINAL AND ADJUSTED MODELS
# ==============================================================================

# Degree skewness

m_deg <- lm(
  deg_skew_std ~ loc_pc1 + lan_pc1 + log_area + garden_type,
  data = df
)

m_deg_adj <- update(
  m_deg, . ~ . + richness_std + connectance_std
)

# Nestedness

m_nodf <- lm(
  nest_std ~ loc_pc1 + lan_pc1 + log_area + garden_type,
  data = df
)

m_nodf_adj <- update(
  m_nodf, . ~ . + richness_std + connectance_std
)

# Modularity

m_mod <- lm(
  mod_std ~ loc_pc1 + lan_pc1 + log_area + garden_type,
  data = df
)

m_mod_adj <- update(
  m_mod, . ~ . + richness_std + connectance_std
)


# ==============================================================================
# 3. ORGANISE MODELS
# ==============================================================================

sensitivity_models <- list(
  "Degree skewness" = list(
    "Original" = m_deg,
    "Adjusted" = m_deg_adj
  ),
  "Nestedness" = list(
    "Original" = m_nodf,
    "Adjusted" = m_nodf_adj
  ),
  "Modularity" = list(
    "Original" = m_mod,
    "Adjusted" = m_mod_adj
  )
)


# ==============================================================================
# 4. MODEL DIAGNOSTICS
# ==============================================================================

# Correlations between continuous predictors

df %>%
  select(
    richness_std, connectance_std,
    loc_pc1, lan_pc1, log_area
  ) %>%
  cor(method = "spearman") %>%
  round(2)

# Diagnostics of adjusted models

for (metric in names(sensitivity_models)) {
  
  model <- sensitivity_models[[metric]][["Adjusted"]]
  
  cat("\n", metric, "\n")
  
  print(car::vif(model))
  print(summary(model))
  print(gratia::appraise(model))
}


# ==============================================================================
# 5. EXTRACT MODEL COEFFICIENTS
# ==============================================================================

sensitivity_results <- bind_rows(
  lapply(sensitivity_models, function(models) {
    bind_rows(
      lapply(models, broom::tidy, conf.int = TRUE),
      .id = "formulation"
    )
  }),
  .id = "metric"
) %>%
  filter(term != "(Intercept)") %>%
  mutate(
    formulation = factor(
      formulation,
      levels = c("Original", "Adjusted")
    ),
    metric = factor(
      metric,
      levels = c(
        "Degree skewness",
        "Modularity",
        "Nestedness"
      )
    ),
    term = recode(
      term,
      loc_pc1 = "Local habitat quality",
      lan_pc1 = "Urban density",
      log_area = "Garden area",
      garden_typeprivate = "Garden type",
      richness_std = "Node richness",
      connectance_std = "Connectance"
    )
  )

# Retain environmental coefficients for comparison

environmental_results <- sensitivity_results %>%
  filter(
    term %in% c("Local habitat quality", "Urban density")
  )


# ==============================================================================
# 6. SUPPLEMENTARY FIGURE S5 PLOT ENVIRONMENTAL EFFECTS
# ==============================================================================

p_sensitivity <- environmental_results %>%
  ggplot(
    aes(
      x = estimate,
      y = metric,
      colour = formulation
    )
  ) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    colour = "grey50"
  ) +
  geom_pointrange(
    aes(
      xmin = conf.low,
      xmax = conf.high,
      alpha = p.value < 0.05
    ),
    position = position_dodge(width = 0.5)
  ) +
  facet_wrap(~term, nrow = 2) +
  scale_colour_manual(
    values = c(
      "Original" = "#D97A6C",
      "Adjusted" = "#3A8D8C"
    ),
    labels = c(
      "Original model",
      "Including richness\nand connectance"
    )
  ) +
  scale_alpha_manual(
    values = c("TRUE" = 1, "FALSE" = 0.3),
    guide = "none"
  ) +
  labs(
    x = "Standardised coefficients and 95% CI",
    y = NULL,
    colour = NULL,
    shape = NULL
  ) +
  theme_bw(base_size = 13) +
  theme(
    legend.position = "right"
  )

p_sensitivity

# ==============================================================================
# 7. COMPARE ENVIRONMENTAL COEFFICIENTS
# ==============================================================================

coefficient_comparison <- environmental_results %>%
  group_by(metric, term) %>%
  mutate(
    delta_beta = estimate - estimate[formulation == "Original"],
    
    direction_changed = 
      sign(estimate) != sign(estimate[formulation == "Original"]),
    
    significance_changed = 
      (p.value < 0.05) != 
      (p.value[formulation == "Original"] < 0.05)
  ) %>%
  ungroup() %>%
  select(
    metric,
    term,
    formulation,
    estimate,
    conf.low,
    conf.high,
    p.value,
    delta_beta,
    direction_changed,
    significance_changed
  ) %>%
  arrange(metric, term, formulation)

print(coefficient_comparison, n = Inf, width = Inf)


# ==============================================================================
# 8. COMPARE MODEL FIT
# ==============================================================================

model_fit <- bind_rows(
  lapply(sensitivity_models, function(models) {
    bind_rows(
      lapply(models, broom::glance),
      .id = "formulation"
    )
  }),
  .id = "metric"
) %>%
  select(
    metric,
    formulation,
    nobs,
    r.squared,
    adj.r.squared,
    AIC,
    BIC
  )

print(model_fit, n = Inf)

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
#   [1] ggplot2_4.0.4 broom_1.0.13  dplyr_1.2.1  
# 
# loaded via a namespace (and not attached):
#   [1] mvnfast_0.2.8      Matrix_1.7-6       gtable_0.3.6       gratia_0.12.1     
# [5] compiler_4.6.2     tidyselect_1.2.1   Rcpp_1.1.2         stringr_1.6.0     
# [9] tidyr_1.3.2        splines_4.6.2      scales_1.4.0       lattice_0.23-1    
# [13] R6_2.6.1           labeling_0.4.3     patchwork_1.3.2    generics_0.1.4    
# [17] Formula_1.2-6      backports_1.5.1    tibble_3.3.1       car_3.1-5         
# [21] pillar_1.11.1      RColorBrewer_1.1-3 rlang_1.3.0        utf8_1.2.6        
# [25] stringi_1.8.9      S7_1.0.0           cli_3.6.6          withr_3.0.3       
# [29] magrittr_2.0.5     mgcv_1.9-4         grid_4.6.2         rstudioapi_0.19.0 
# [33] lifecycle_1.0.5    nlme_3.1-171       vctrs_0.7.3        glue_1.8.1        
# [37] farver_2.1.2       stats4_4.6.2       abind_1.4-8        carData_3.0-6     
# [41] purrr_1.2.2        tools_4.6.2        pkgconfig_2.0.3 