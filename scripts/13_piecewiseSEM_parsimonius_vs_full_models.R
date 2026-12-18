################################################################################
# Urban densification reduces food-web robustness despite partial gains through
# local habitat improvements
#
# Sensitivity of SEMs to garden area and garden type
# Author: Merin Reji Chacko
# Last update: 17.12.2026
################################################################################

rm(list = ls())
gc()

library(dplyr)
library(tidyr)
library(ggplot2)
library(broom)
library(data.table)


# ==============================================================================
# 1. SETTINGS
# ==============================================================================

output_dir <- "output/results/sem_covariate_sensitivity"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ==============================================================================
# 2. LOAD AND PREPARE DATA
# ==============================================================================

df <- readRDS(
  "data/modelling_df.rds"
)

df <- as.data.frame(df)


# Use the same 84 gardens entering the SEM analyses
df <- df %>%
  filter(site != 9) %>%
  mutate(
    log_area = log(garden_area),
    garden_type = factor(garden_type)
  )


# Check sample size and garden-type balance
nrow(df)
table(df$garden_type)


# ==============================================================================
# 3. STEP 1: ASSOCIATIONS BETWEEN COVARIATES AND ENVIRONMENTAL GRADIENTS
# ==============================================================================

# Questions:
#
# 1. Is garden area associated with urban density?
# 2. Is garden area associated with local habitat quality?
# 3. Does urban density differ between garden types?
# 4. Does local habitat quality differ between garden types?


# ------------------------------------------------------------------------------
# 3.1 Garden area vs environmental gradients
# ------------------------------------------------------------------------------

cor_area_urban <- cor.test(
  df$log_area,
  df$lan_pc1,
  method = "pearson"
)

cor_area_local <- cor.test(
  df$log_area,
  df$loc_pc1,
  method = "pearson"
)

cor_area_urban
cor_area_local


# Extract results into a table
area_cor_table <- bind_rows(
  
  broom::tidy(
    cor_area_urban
  ) %>%
    mutate(
      covariate = "Garden area (log)",
      gradient = "Urban density"
    ),
  
  broom::tidy(
    cor_area_local
  ) %>%
    mutate(
      covariate = "Garden area (log)",
      gradient = "Local habitat quality"
    )
  
) %>%
  transmute(
    covariate,
    gradient,
    r = estimate,
    conf.low,
    conf.high,
    p.value
  )

area_cor_table


# ------------------------------------------------------------------------------
# 3.2 Garden type vs environmental gradients
# ------------------------------------------------------------------------------

# Linear models are used here simply to quantify whether the mean value of each
# environmental gradient differs between allotment and private gardens.

m_type_urban <- lm(
  lan_pc1 ~ garden_type,
  data = df
)

m_type_local <- lm(
  loc_pc1 ~ garden_type,
  data = df
)

summary(m_type_urban)
summary(m_type_local)


# Extract garden-type effect and model R2
extract_type_association <- function(model, gradient_name) {
  
  coef_tab <- broom::tidy(
    model,
    conf.int = TRUE
  ) %>%
    filter(
      term != "(Intercept)"
    )
  
  fit_tab <- broom::glance(
    model
  )
  
  coef_tab %>%
    transmute(
      covariate = "Garden type",
      gradient = gradient_name,
      estimate,
      conf.low,
      conf.high,
      p.value,
      r.squared = fit_tab$r.squared
    )
}


type_gradient_table <- bind_rows(
  
  extract_type_association(
    m_type_urban,
    "Urban density"
  ),
  
  extract_type_association(
    m_type_local,
    "Local habitat quality"
  )
  
)

type_gradient_table


# ------------------------------------------------------------------------------
# 3.3 Combined Step-1 summary
# ------------------------------------------------------------------------------

step1_table <- bind_rows(
  
  area_cor_table %>%
    transmute(
      covariate,
      gradient,
      association = r,
      conf.low,
      conf.high,
      p.value,
      variance_explained = r^2
    ),
  
  type_gradient_table %>%
    transmute(
      covariate,
      gradient,
      association = estimate,
      conf.low,
      conf.high,
      p.value,
      variance_explained = r.squared
    )
  
)

step1_table


# # Save results
# fwrite(
#   step1_table,
#   file.path(
#     output_dir,
#     "step1_covariate_gradient_associations.csv"
#   )
# )


# ==============================================================================
# 4. STEP 1 VISUAL CHECKS
# ==============================================================================

# ------------------------------------------------------------------------------
# 4.1 Garden area
# ------------------------------------------------------------------------------

plot_area_gradients <- df %>%
  select(
    log_area,
    lan_pc1,
    loc_pc1
  ) %>%
  pivot_longer(
    cols = c(
      lan_pc1,
      loc_pc1
    ),
    names_to = "gradient",
    values_to = "value"
  ) %>%
  dplyr::mutate(
    gradient = dplyr::recode(
      gradient,
      "lan_pc1" = "Urban density",
      "loc_pc1" = "Local habitat quality"
    )
  ) %>%
  ggplot(
    aes(
      x = log_area,
      y = value
    )
  ) +
  geom_point(
    alpha = 0.6,
    size = 2.5
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    linewidth = 1
  ) +
  facet_wrap(
    ~ gradient,
    scales = "free_y"
  ) +
  labs(
    x = "Log garden area",
    y = NULL
  ) +
  theme_bw(
    base_size = 13
  ) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(
      colour = "black"
    ),
    strip.text = element_text(
      face = "bold"
    )
  )

plot_area_gradients


# ------------------------------------------------------------------------------
# 4.2 Garden type
# ------------------------------------------------------------------------------

plot_type_gradients <- df %>%
  select(
    garden_type,
    lan_pc1,
    loc_pc1
  ) %>%
  pivot_longer(
    cols = c(
      lan_pc1,
      loc_pc1
    ),
    names_to = "gradient",
    values_to = "value"
  ) %>%
  mutate(
    gradient = dplyr::recode(
      gradient,
      "lan_pc1" = "Urban density",
      "loc_pc1" = "Local habitat quality"
    )
  ) %>%
  ggplot(
    aes(
      x = garden_type,
      y = value
    )
  ) +
  geom_boxplot(
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12,
    alpha = 0.5,
    size = 2
  ) +
  facet_wrap(
    ~ gradient,
    scales = "free_y"
  ) +
  labs(
    x = "Garden type",
    y = NULL
  ) +
  theme_bw(
    base_size = 13
  ) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(
      colour = "black"
    ),
    strip.text = element_text(
      face = "bold"
    )
  )

plot_type_gradients

# ==============================================================================
# 5. STEP 2: COMPARE SEMs WITH AND WITHOUT AREA / GARDEN TYPE
# ==============================================================================

library(piecewiseSEM)
library(semEff)
library(purrr)


# ------------------------------------------------------------------------------
# 5.1 Prepare SEM data exactly as in the main SEM analysis
# ------------------------------------------------------------------------------

scale_numeric <- function(x) {
  as.numeric(scale(x))
}


# Richness-corrected generality
df$gen_resid <- resid(
  lm(
    generality ~ log(richness),
    data = df
  )
)


# Add sensitivity-based robustness data
rob <- fread(
  "output/results/robustness_sens_k22.csv"
)

rob <- rob %>%
  rename(
    site = garden
  ) %>%
  filter(
    site != 9
  ) %>%
  group_by(
    site
  ) %>%
  summarise(
    Rcoef = mean(
      Rcoef,
      na.rm = TRUE
    ),
    R50_animals = mean(
      R50_animals,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

df <- left_join(
  df,
  rob,
  by = "site"
)

rm(rob)


# Scale variables exactly as in the main SEM script
sem_data <- df %>%
  mutate(
    lan_pc1 = scale_numeric(lan_pc1),
    loc_pc1 = scale_numeric(loc_pc1),
    log_area = scale_numeric(log_area),
    
    pred_rich = scale_numeric(
      log(pred_rich)
    ),
    
    nestedness_z = scale_numeric(
      nestedness
    ),
    
    modularity_z = scale_numeric(
      modularity
    ),
    
    ds_z = scale_numeric(
      degree_skewness
    ),
    
    mean_trophic_level = scale_numeric(
      mean_trophic_level
    ),
    
    gen_resid = scale_numeric(
      gen_resid
    ),
    
    omnivory = scale_numeric(
      omnivory
    ),
    
    Rcoef_mean = scale_numeric(
      Rcoef
    ),
    
    R50_animals_mean = scale_numeric(
      R50_animals
    )
  )


# Check
nrow(sem_data)
summary(sem_data$Rcoef_mean)
summary(sem_data$R50_animals_mean)


# ==============================================================================
# 6. DEFINE FULL AND PARSIMONIOUS SEM SPECIFICATIONS
# ==============================================================================


# ------------------------------------------------------------------------------
# 6.1 Structural SEM: FULL
# ------------------------------------------------------------------------------

structure_full_spec <- list(
  
  pred_rich = c(
    "loc_pc1",
    "lan_pc1",
    "garden_type",
    "log_area"
  ),
  
  nestedness_z = c(
    "loc_pc1",
    "lan_pc1",
    "pred_rich",
    "garden_type",
    "log_area"
  ),
  
  modularity_z = c(
    "loc_pc1",
    "lan_pc1",
    "pred_rich",
    "garden_type",
    "log_area"
  ),
  
  Rcoef_mean = c(
    "loc_pc1",
    "lan_pc1",
    "pred_rich",
    "nestedness_z",
    "modularity_z",
    "garden_type",
    "log_area"
  )
)


# ------------------------------------------------------------------------------
# 6.2 Structural SEM: PARSIMONIOUS
# ------------------------------------------------------------------------------

structure_simple_spec <- list(
  
  pred_rich = c(
    "loc_pc1",
    "lan_pc1"
  ),
  
  nestedness_z = c(
    "loc_pc1",
    "lan_pc1",
    "pred_rich"
  ),
  
  modularity_z = c(
    "loc_pc1",
    "lan_pc1",
    "pred_rich"
  ),
  
  Rcoef_mean = c(
    "loc_pc1",
    "lan_pc1",
    "pred_rich",
    "nestedness_z",
    "modularity_z"
  )
)


# ------------------------------------------------------------------------------
# 6.3 Compositional SEM: FULL
# ------------------------------------------------------------------------------

composition_full_spec <- composition_r50_spec <- list(
  
  pred_rich = c(
    "loc_pc1",
    "lan_pc1",
    "garden_type",
    "log_area"
  ),
  
  ds_z = c(
    "loc_pc1",
    "lan_pc1",
    "pred_rich",
    "garden_type",
    "log_area"
  ),
  
  mean_trophic_level = c(
    "loc_pc1",
    "lan_pc1",
    "ds_z",
    "pred_rich",
    "garden_type",
    "log_area"
  ),
  
  gen_resid = c(
    "loc_pc1",
    "lan_pc1",
    "ds_z",
    "mean_trophic_level",
    "pred_rich",
    "garden_type",
    "log_area"
  ),
  
  omnivory = c(
    "loc_pc1",
    "lan_pc1",
    "ds_z",
    "mean_trophic_level",
    "pred_rich",
    "garden_type",
    "log_area"
  ),
  
  R50_animals_mean = c(
    "loc_pc1",
    "lan_pc1",
    "ds_z",
    "gen_resid",
    "omnivory",
    "mean_trophic_level",
    "pred_rich",
    "garden_type",
    "log_area"
  )
)
# ------------------------------------------------------------------------------
# 6.4 Compositional SEM: PARSIMONIOUS
# ------------------------------------------------------------------------------

composition_simple_spec <-  list(
  
  pred_rich = c(
    "loc_pc1",
    "lan_pc1"
  ),
  
  ds_z = c(
    "loc_pc1",
    "lan_pc1",
    "pred_rich"
  ),
  
  mean_trophic_level = c(
    "loc_pc1",
    "lan_pc1",
    "ds_z",
    "pred_rich"
  ),
  
  gen_resid = c(
    "loc_pc1",
    "lan_pc1",
    "ds_z",
    "mean_trophic_level",
    "pred_rich"
  ),
  
  omnivory = c(
    "loc_pc1",
    "lan_pc1",
    "ds_z",
    "mean_trophic_level",
    "pred_rich"
  ),
  
  R50_animals_mean = c(
    "loc_pc1",
    "lan_pc1",
    "ds_z",
    "gen_resid",
    "omnivory",
    "mean_trophic_level",
    "pred_rich"
  )
)


# ==============================================================================
# 7. HELPER FUNCTIONS
# ==============================================================================

# ------------------------------------------------------------------------------
# Build lm models from an SEM specification
# ------------------------------------------------------------------------------

build_models <- function(spec, data) {
  
  # semEff needs the data object used in the lm() calls to remain accessible
  assign(
    "sem_data",
    data,
    envir = .GlobalEnv
  )
  
  models <- lapply(
    names(spec),
    function(response) {
      
      predictors <- spec[[response]]
      
      f <- reformulate(
        termlabels = predictors,
        response = response
      )
      
      environment(f) <- .GlobalEnv
      
      lm_call <- bquote(
        lm(
          formula = .(f),
          data = sem_data
        )
      )
      
      eval(
        lm_call,
        envir = .GlobalEnv
      )
    }
  )
  
  names(models) <- names(spec)
  
  models
}


# ------------------------------------------------------------------------------
# Build and run psem
# ------------------------------------------------------------------------------

run_psem <- function(spec, data) {
  
  models <- build_models(
    spec,
    data
  )
  
  sem <- do.call(
    piecewiseSEM::psem,
    models
  )
  
  list(
    models = models,
    sem = sem,
    summary = summary(sem)
  )
}

# ==============================================================================
# 8. FIT FULL AND PARSIMONIOUS SEMs
# ==============================================================================

sem_structure_full <- run_psem(
  structure_full_spec,
  sem_data
)

sem_structure_simple <- run_psem(
  structure_simple_spec,
  sem_data
)


sem_composition_full <- run_psem(
  composition_full_spec,
  sem_data
)

sem_composition_simple <- run_psem(
  composition_simple_spec,
  sem_data
)


# Inspect global model fit
sem_structure_full$summary
sem_structure_simple$summary

sem_composition_full$summary
sem_composition_simple$summary


# ==============================================================================
# 9. COMPARE FOCAL ENVIRONMENTAL PATH COEFFICIENTS
# ==============================================================================

extract_gradient_paths <- function(
    model_list,
    sem_name,
    model_version) {
  
  purrr::imap_dfr(
    model_list,
    function(model, response) {
      
      broom::tidy(
        model,
        conf.int = TRUE
      ) %>%
        filter(
          term %in% c(
            "lan_pc1",
            "loc_pc1"
          )
        ) %>%
        transmute(
          SEM = sem_name,
          Response = response,
          Predictor = dplyr::recode(
            term,
            "lan_pc1" = "Urban density",
            "loc_pc1" = "Local habitat quality"
          ),
          Version = model_version,
          estimate,
          std.error,
          conf.low,
          conf.high,
          p.value
        )
    }
  )
}


gradient_paths <- bind_rows(
  
  extract_gradient_paths(
    sem_structure_full$models,
    "Structure Rcoef",
    "Full"
  ),
  
  extract_gradient_paths(
    sem_structure_simple$models,
    "Structure Rcoef",
    "Parsimonious"
  ),
  
  extract_gradient_paths(
    sem_composition_full$models,
    "Composition R50",
    "Full"
  ),
  
  extract_gradient_paths(
    sem_composition_simple$models,
    "Composition R50",
    "Parsimonious"
  )
)


gradient_paths %>% print(n = Inf)


# ==============================================================================
# 10. PUT FULL AND PARSIMONIOUS EFFECTS SIDE BY SIDE
# ==============================================================================

gradient_comparison <- gradient_paths %>%
  select(
    SEM,
    Response,
    Predictor,
    Version,
    estimate,
    conf.low,
    conf.high,
    p.value
  ) %>%
  pivot_wider(
    names_from = Version,
    values_from = c(
      estimate,
      conf.low,
      conf.high,
      p.value
    )
  ) %>%
  mutate(
    
    # Absolute change in standardised coefficient
    change = estimate_Parsimonious - estimate_Full,
    
    # Change relative to magnitude of original coefficient
    percent_change = ifelse(
      abs(estimate_Full) > 0,
      100 * change / abs(estimate_Full),
      NA_real_
    ),
    
    sign_same = sign(
      estimate_Full
    ) == sign(
      estimate_Parsimonious
    ),
    
    sig_full = p.value_Full < 0.05,
    
    sig_simple = p.value_Parsimonious < 0.05,
    
    significance_same =
      sig_full == sig_simple
  )


gradient_comparison %>% print(n = Inf)

# 
# # Save
# fwrite(
#   gradient_comparison,
#   file.path(
#     output_dir,
#     "step2_gradient_path_comparison.csv"
#   )
# )


# ==============================================================================
# 11. QUICK SUMMARY OF CHANGES
# ==============================================================================

gradient_change_summary <- gradient_comparison %>%
  summarise(
    n_paths = n(),
    
    mean_abs_change = mean(
      abs(change),
      na.rm = TRUE
    ),
    
    max_abs_change = max(
      abs(change),
      na.rm = TRUE
    ),
    
    n_sign_changes = sum(
      !sign_same,
      na.rm = TRUE
    ),
    
    n_significance_changes = sum(
      !significance_same,
      na.rm = TRUE
    )
  )


gradient_change_summary


# Identify any paths whose significance changes
gradient_comparison %>%
  filter(
    !significance_same |
      !sign_same
  )


# ==============================================================================
# 12. VISUAL COMPARISON
# ==============================================================================

plot_gradient_comparison <- gradient_paths %>%
  mutate(
    Version = factor(
      Version,
      levels = c(
        "Full",
        "Parsimonious"
      )
    )
  ) %>%
  ggplot(
    aes(
      x = estimate,
      y = Response,
      colour = Version
    )
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey60"
  ) +
  geom_errorbar(
    aes(
      xmin = conf.low,
      xmax = conf.high
    ),
    width = 0,
    position = position_dodge(
      width = 0.45
    )
  ) +
  geom_point(
    size = 3,
    position = position_dodge(
      width = 0.45
    )
  ) +
  facet_grid(
    SEM ~ Predictor,
    scales = "free_y",
    space = "free_y"
  ) +
  labs(
    x = "Standardised coefficient and 95% CI",
    y = NULL,
    colour = NULL
  ) +
  theme_bw(
    base_size = 13
  ) +
  theme(
    panel.grid = element_blank(),
    legend.position = "bottom",
    axis.text = element_text(
      colour = "black"
    ),
    strip.text = element_text(
      face = "bold"
    )
  )


plot_gradient_comparison

# ==============================================================================
# 13. BOOTSTRAPPED DIRECT, INDIRECT AND TOTAL EFFECTS
#     FULL VS PARSIMONIOUS SEMs
# ==============================================================================

n_boot <- 1000
n_cpus <- 8

drivers_raw <- c(
  "lan_pc1",
  "loc_pc1"
)

set.seed(501)


# ------------------------------------------------------------------------------
# 13.1 Helper: run semEff
# ------------------------------------------------------------------------------

run_semeff_single <- function(
    model_list,
    drivers = c("lan_pc1", "loc_pc1"),
    R = 10000,
    seed = 501,
    ncpus = 8,
    parallel = "snow") {
  
  semEff::semEff(
    model_list,
    predictors = drivers,
    R = R,
    seed = seed,
    ci.conf = 0.95,
    ci.type = "bca",
    unique.eff = FALSE,
    parallel = parallel,
    ncpus = ncpus
  )
}


# ------------------------------------------------------------------------------
# 13.2 Helper: extract semEff results
# ------------------------------------------------------------------------------

extract_semeff_effects <- function(
    eff_object,
    sem_name,
    version) {
  
  eff_tab <- semEff::getEffTable(
    eff_object
  )
  
  eff_tab <- as.data.frame(
    eff_tab
  )
  
  eff_tab %>%
    rename(
      Response = response,
      Predictor = predictor,
      estimate = effect,
      lower = lower_ci,
      upper = upper_ci
    ) %>%
    mutate(
      SEM = sem_name,
      Version = version,
      effect_type = tolower(effect_type),
      
      estimate = as.numeric(
        estimate
      ),
      
      lower = as.numeric(
        lower
      ),
      
      upper = as.numeric(
        upper
      ),
      
      significant =
        lower > 0 |
        upper < 0
    )
}


# ==============================================================================
# 14. RUN semEff FOR ALL FOUR SEMs
# ==============================================================================


# ------------------------------------------------------------------------------
# 14.1 Structural SEM
# ------------------------------------------------------------------------------

message(
  "Running structural FULL SEM..."
)

semeff_structure_full <- run_semeff_single(
  sem_structure_full$models,
  drivers = drivers_raw,
  R = n_boot,
  seed = 501,
  ncpus = n_cpus,
  parallel = "snow"
)


message(
  "Running structural PARSIMONIOUS SEM..."
)

semeff_structure_simple <- run_semeff_single(
  sem_structure_simple$models,
  drivers = drivers_raw,
  R = n_boot,
  seed = 501,
  ncpus = n_cpus,
  parallel = "snow"
)


# ------------------------------------------------------------------------------
# 14.2 Compositional SEM
# ------------------------------------------------------------------------------

message(
  "Running compositional FULL SEM..."
)

semeff_composition_full <- run_semeff_single(
  sem_composition_full$models,
  drivers = drivers_raw,
  R = n_boot,
  seed = 501,
  ncpus = n_cpus,
  parallel = "snow"
)


message(
  "Running compositional PARSIMONIOUS SEM..."
)

semeff_composition_simple <- run_semeff_single(
  sem_composition_simple$models,
  drivers = drivers_raw,
  R = n_boot,
  seed = 501,
  ncpus = n_cpus,
  parallel = "snow"
)



summary(
  semeff_structure_full
)

summary(
  semeff_structure_simple
)

summary(
  semeff_composition_full
)

summary(
  semeff_composition_simple
)


# ==============================================================================
# 15. EXTRACT ALL BOOTSTRAPPED EFFECTS
# ==============================================================================

effects_boot <- bind_rows(
  
  extract_semeff_effects(
    semeff_structure_full,
    "Structure Rcoef",
    "Full"
  ),
  
  extract_semeff_effects(
    semeff_structure_simple,
    "Structure Rcoef",
    "Parsimonious"
  ),
  
  extract_semeff_effects(
    semeff_composition_full,
    "Composition R50",
    "Full"
  ),
  
  extract_semeff_effects(
    semeff_composition_simple,
    "Composition R50",
    "Parsimonious"
  )
)


# Keep focal environmental gradients and effect types
effects_boot_focal <- effects_boot %>%
  filter(
    Predictor %in% c(
      "lan.pc1",
      "loc.pc1"
    ),
    effect_type %in% c(
      "direct",
      "indirect",
      "total"
    )
  ) %>%
  mutate(
    Predictor = dplyr::recode(
      Predictor,
      "lan.pc1" = "Urban density",
      "loc.pc1" = "Local habitat quality"
    )
  )


effects_boot_focal


# Save complete results
# fwrite(
#   effects_boot_focal,
#   file.path(
#     output_dir,
#     "step2_bootstrapped_effects_full_vs_parsimonious.csv"
#   )
# )


# ==============================================================================
# 16. COMPARE BOOTSTRAPPED EFFECTS
# ==============================================================================

effects_boot_comparison <- effects_boot_focal %>%
  select(
    SEM,
    Response,
    Predictor,
    effect_type,
    Version,
    estimate,
    lower,
    upper,
    significant
  ) %>%
  pivot_wider(
    names_from = Version,
    values_from = c(
      estimate,
      lower,
      upper,
      significant
    )
  ) %>%
  mutate(
    
    change =
      estimate_Parsimonious -
      estimate_Full,
    
    abs_change =
      abs(change),
    
    sign_same =
      sign(estimate_Full) ==
      sign(estimate_Parsimonious),
    
    significance_same =
      significant_Full ==
      significant_Parsimonious
  )


effects_boot_comparison


# # Save comparison
# fwrite(
#   effects_boot_comparison,
#   file.path(
#     output_dir,
#     "step2_bootstrapped_effect_comparison.csv"
#   )
# )


# ==============================================================================
# 17. SUMMARY OF BOOTSTRAPPED-EFFECT CHANGES
# ==============================================================================

effects_boot_summary <- effects_boot_comparison %>%
  summarise(
    
    n_effects = n(),
    
    mean_abs_change = mean(
      abs_change,
      na.rm = TRUE
    ),
    
    max_abs_change = max(
      abs_change,
      na.rm = TRUE
    ),
    
    n_sign_changes = sum(
      !sign_same,
      na.rm = TRUE
    ),
    
    n_significance_changes = sum(
      !significance_same,
      na.rm = TRUE
    )
  )


effects_boot_summary

# ==============================================================================
# 17. IDENTIFY EFFECTS WHERE SIGNIFICANCE CHANGED
# ==============================================================================

# Inspect only effects whose significance classification changed
effects_boot_comparison %>%
  filter(
    !significance_same
  ) %>%
  arrange(
    SEM,
    Predictor,
    Response,
    effect_type
  )


# Flag significance changes for plotting
effects_boot_comparison <- effects_boot_comparison %>%
  mutate(
    changed = case_when(
      !significance_same ~ "Changed",
      TRUE ~ "Unchanged"
    )
  )


# ==============================================================================
# 18. VISUAL COMPARISON OF BOOTSTRAPPED EFFECTS
# ==============================================================================

effects_boot_plot <- effects_boot_focal %>%
  left_join(
    effects_boot_comparison %>%
      select(
        SEM,
        Response,
        Predictor,
        effect_type,
        changed
      ),
    by = c(
      "SEM",
      "Response",
      "Predictor",
      "effect_type"
    )
  ) %>%
  mutate(
    Version = factor(
      Version,
      levels = c(
        "Full",
        "Parsimonious"
      )
    ),
    
    effect_type = factor(
      effect_type,
      levels = c(
        "direct",
        "indirect",
        "total"
      ),
      labels = c(
        "Direct",
        "Indirect",
        "Total"
      )
    ),
    
    sig_alpha = ifelse(
      significant,
      1,
      0.3
    )
  )


response_labels <- c(
  "R50.animals.mean" = "R50",
  "Rcoef.mean" = "Rcoef",
  "pred.rich" = "Predator richness",
  "nestedness.z" = "Nestedness",
  "modularity.z" = "Modularity",
  "ds.z" = "Degree skewness",
  "mean.trophic.level" = "Mean trophic level",
  "gen.resid" = "Residual generality",
  "omnivory" = "Omnivory"
)

sem_labels <- c(
  "Composition R50" = "Composition",
  "Structure Rcoef" = "Structure"
)

plot_boot_comparison <- ggplot(
  effects_boot_plot,
  aes(
    x = estimate,
    y = Response,
    colour = Version,
    shape = changed
  )
) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey65",
    linewidth = 0.7
  ) +
  
  geom_errorbar(
    aes(
      xmin = lower,
      xmax = upper,
      alpha = sig_alpha
    ),
    width = 0,
    linewidth = 0.9,
    position = position_dodge(
      width = 0.45
    )
  ) +
  
  geom_point(
    aes(
      alpha = sig_alpha
    ),
    size = 3.6,
    position = position_dodge(
      width = 0.45
    )
  ) +
  
  scale_alpha_identity() +
  
  scale_colour_manual(
    values = c(
      "Full" = "#D97A6C",
      "Parsimonious" = "#3A8D8C"
    )
  ) +
  
  scale_shape_manual(
    values = c(
      "Unchanged" = 16,
      "Changed" = 17
    ),
    labels = c(
      "Unchanged" = "Significance unchanged",
      "Changed" = "Significance changed"
    )
  ) +
  
  scale_y_discrete(
    labels = response_labels
  ) +
  
  facet_grid(
    SEM + effect_type ~ Predictor,
    scales = "free_y",
    space = "free_y",
    labeller = labeller(
      SEM = sem_labels
    )
  ) +
  
  labs(
    x = "Standardised effect and 95% bootstrap CI",
    y = NULL,
    colour = "Model",
    shape = NULL
  ) +
  
  theme_bw(
    base_size = 13
  ) +
  
  theme(
    panel.grid = element_blank(),
    
    panel.border = element_rect(
      colour = "grey40",
      linewidth = 0.6
    ),
    
    strip.background = element_rect(
      fill = "grey94",
      colour = "grey40"
    ),
    
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    
    legend.position = "bottom",
    
    legend.box = "horizontal",
    
    axis.text = element_text(
      colour = "black"
    ),
    
    axis.text.y = element_text(
      size = 11
    ),
    
    axis.title.x = element_text(
      margin = margin(t = 8)
    ),
    
    panel.spacing = unit(
      0.6,
      "lines"
    )
  )

plot_boot_comparison

ggsave(
  filename = "output/figures/Figure_S10.svg",
  plot = plot_boot_comparison,
  width = 7,
  height = 10,
  units = "in",
  device = svglite::svglite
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
