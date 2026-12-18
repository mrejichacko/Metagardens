################################################################################
# Urban densification reduces food-web robustness despite partial gains through
# local habitat improvements
#
# Robustness sensitivity analysis across extinction-weighting strengths
# Urban-sensitivity scenarios: k = 7, 15, 22, 28, 93
# Author: Merin Reji Chacko
# Last update: 17.12.2026
################################################################################

rm(list = ls())
gc()

library(data.table)
library(dplyr)
library(glmmTMB)
library(broom.mixed)
library(ggplot2)


# ==============================================================================
# 1. SETTINGS
# ==============================================================================

k_values <- c(7, 15, 22, 28, 93)


# ==============================================================================
# 2. LOAD PREDICTORS
# ==============================================================================

df <- readRDS("data/modelling_df.rds")

df_keep <- df %>%
  select(
    site,
    lan_pc1,
    loc_pc1,
    garden_type,
    garden_area
  ) %>%
  distinct(site, .keep_all = TRUE)


# ==============================================================================
# 3. LOAD AND SUMMARISE ONE k SCENARIO
# ==============================================================================

read_scenario <- function(k) {
  
  file_path <- paste0(
    "output/results/robustness_sens_k",
    k,
    ".csv"
  )
  
  fread(file_path) %>%
    rename(site = garden) %>%
    filter(site != 9) %>%
    group_by(site) %>%
    summarise(
      Rcoef = mean(Rcoef, na.rm = TRUE),
      R50_animals = mean(R50_animals, na.rm = TRUE),
      Rcoef_sd = sd(Rcoef, na.rm = TRUE),
      R50_sd = sd(R50_animals, na.rm = TRUE),
      n_rep = n(),
      .groups = "drop"
    ) %>%
    left_join(df_keep, by = "site") %>%
    mutate(
      scenario = paste0("k=", k)
    )
}


# ==============================================================================
# 4. LOAD ALL k SCENARIOS
# ==============================================================================

rob_all_k <- bind_rows(
  lapply(k_values, read_scenario)
)

rob_all_k$scenario <- factor(
  rob_all_k$scenario,
  levels = paste0("k=", k_values)
)


# ==============================================================================
# 5. STANDARDISE ENVIRONMENTAL PREDICTORS
# ==============================================================================

rob_all_k <- rob_all_k %>%
  mutate(
    lan_pc1 = scale(lan_pc1)[, 1],
    loc_pc1 = scale(loc_pc1)[, 1],
    log_area = scale(log(garden_area))[, 1]
  )


# ==============================================================================
# 6. FIT MODELS FOR ONE k SCENARIO
# ==============================================================================

fit_beta_models <- function(data, scen_label) {
  
  # --------------------------------------------------------------------------
  # Transform R50 for beta regression
  # Transformation is calculated separately within each k scenario
  # --------------------------------------------------------------------------
  
  n <- nrow(data)
  
  data <- data %>%
    mutate(
      R50_scaled = R50_animals / 0.5,
      R50_beta = (R50_scaled * (n - 1) + 0.5) / n
    )
  
  
  # --------------------------------------------------------------------------
  # Robustness coefficient
  # --------------------------------------------------------------------------
  
  m_rcoef <- glmmTMB(
    Rcoef ~ lan_pc1 * loc_pc1 + garden_type + log_area,
    data = data,
    family = beta_family()
  )
  
  
  # --------------------------------------------------------------------------
  # R50
  # --------------------------------------------------------------------------
  
  m_r50 <- glmmTMB(
    R50_beta ~ lan_pc1 * loc_pc1 + garden_type + log_area,
    data = data,
    family = beta_family()
  )
  
  
  # --------------------------------------------------------------------------
  # Extract model coefficients
  # --------------------------------------------------------------------------
  
  bind_rows(
    tidy(m_rcoef, effects = "fixed") %>%
      mutate(model = "Robustness coefficient"),
    
    tidy(m_r50, effects = "fixed") %>%
      mutate(model = "R50 threshold")
  ) %>%
    mutate(
      scenario = scen_label
    )
}


# ==============================================================================
# 7. FIT MODELS ACROSS ALL k VALUES
# ==============================================================================

results_all <- bind_rows(
  lapply(
    k_values,
    function(k) {
      
      dat <- rob_all_k %>%
        filter(scenario == paste0("k=", k))
      
      fit_beta_models(
        dat,
        scen_label = paste0("k=", k)
      )
    }
  )
)


# ==============================================================================
# 8. PREPARE COEFFICIENT DATA
# ==============================================================================

coef_df <- results_all %>%
  filter(term != "(Intercept)") %>%
  mutate(
    lower = estimate - 1.96 * std.error,
    upper = estimate + 1.96 * std.error,
    
    term = case_when(
      term == "lan_pc1" ~ "Urban density",
      term == "loc_pc1" ~ "Local habitat quality",
      term == "garden_typeprivate" ~ "Garden type: private",
      term == "log_area" ~ "Garden area",
      term == "lan_pc1:loc_pc1" ~
        "Urban density:Local habitat quality",
      TRUE ~ term
    ),
    
    sig = case_when(
      p.value < 0.05 ~ "significant",
      p.value < 0.10 ~ "trend",
      TRUE ~ "ns"
    ),
    
    sig_symbol = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01 ~ "**",
      p.value < 0.05 ~ "*",
      p.value < 0.10 ~ ".",
      TRUE ~ ""
    ),
    
    term = factor(
      term,
      levels = rev(c(
        "Urban density",
        "Local habitat quality",
        "Garden type: private",
        "Garden area",
        "Urban density:Local habitat quality"
      ))
    ),
    
    scenario = factor(
      scenario,
      levels = paste0("k=", k_values)
    ),
    
    model = factor(
      model,
      levels = c(
        "Robustness coefficient",
        "R50 threshold"
      )
    )
  )

# ==============================================================================
# 9. SUPPLEMENTARY figure S2 k-SENSITIVITY FIGURE
# ==============================================================================

pos <- position_dodge(width = 0.6)

plot_k_sensitivity <- ggplot(
  coef_df,
  aes(
    x = estimate,
    y = term,
    colour = scenario,
    shape = model,
    alpha = sig
  )
) +
  geom_errorbar(
    aes(
      xmin = lower,
      xmax = upper
    ),
    width = 0,
    position = pos,
    linewidth = 2
  ) +
  geom_point(
    position = pos,
    size = 8
  ) +
  geom_text(
    aes(
      x = upper,
      label = sig_symbol
    ),
    position = pos,
    hjust = -0.4,
    size = 7,
    show.legend = FALSE
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey40"
  ) +
  scale_colour_brewer(
    palette = "Dark2",
    name = "Scenario"
  ) +
  scale_shape_discrete(
    name = "Metric"
  ) +
  scale_alpha_manual(
    values = c(
      "significant" = 1,
      "trend" = 0.65,
      "ns" = 0.25
    ),
    labels = c(
      "significant" = "P < 0.05",
      "trend" = "P < 0.10",
      "ns" = "P ≥ 0.10"
    ),
    name = "Significance"
  ) +
  labs(
    x = "Estimate (±95% CI)",
    y = NULL
  ) +
  theme_bw(base_size = 20) +
  theme(
    panel.grid = element_blank(),
    legend.position = "right",
    axis.text = element_text(colour = "black")
  )

plot_k_sensitivity

ggsave(
  filename = "output/figures/Figure_S2.svg",
  plot = plot_k_sensitivity,
  width = 14,
  height = 16,
  units = "in",
  device = "svg"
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
#   [1] svglite_2.2.2       ggplot2_4.0.4       broom.mixed_0.2.9.7 glmmTMB_1.1.15.2   
# [5] dplyr_1.2.1         data.table_1.18.6.1
# 
# loaded via a namespace (and not attached):
#   [1] gtable_0.3.6        TMB_1.9.25          lattice_0.23-1      numDeriv_2016.8-1.1
# [5] vctrs_0.7.3         tools_4.6.2         Rdpack_2.6.6        generics_0.1.4     
# [9] parallel_4.6.2      sandwich_3.1-3      tibble_3.3.1        pkgconfig_2.0.3    
# [13] Matrix_1.7-6        RColorBrewer_1.1-3  S7_1.0.0            lifecycle_1.0.5    
# [17] compiler_4.6.2      farver_2.1.2        textshaping_1.1.0   codetools_0.2-20   
# [21] pillar_1.11.1       furrr_0.4.0         nloptr_2.2.1        RTMB_2.0           
# [25] tidyr_1.3.2         MASS_7.3-66         reformulas_0.4.4    boot_1.3-32        
# [29] multcomp_1.4-32     nlme_3.1-171        parallelly_1.50.0   tidyselect_1.2.1   
# [33] mvtnorm_1.5-0       future_1.83.0       purrr_1.2.2         listenv_1.1.0      
# [37] forcats_1.0.1       splines_4.6.2       grid_4.6.2          cli_3.6.6          
# [41] magrittr_2.0.5      survival_3.8-12     broom_1.0.13        TH.data_1.1-5      
# [45] withr_3.0.3         scales_1.4.0        backports_1.5.1     estimability_2.0.0 
# [49] emmeans_2.0.5       globals_0.20.0      lme4_2.1-0          zoo_1.9-1          
# [53] coda_0.19-4.1       rbibutils_2.4.1     mgcv_1.9-4          rlang_1.3.0        
# [57] Rcpp_1.1.2          xtable_1.8-8        glue_1.8.1          rstudioapi_0.19.0  
# [61] minqa_1.2.8         R6_2.6.1            systemfonts_1.3.4 