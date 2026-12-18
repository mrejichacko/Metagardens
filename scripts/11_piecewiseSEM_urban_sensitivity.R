################################################################################
# Urban densification reduces food-web robustness despite partial gains through
# local habitat improvements
#
# Piecewise structural equation models (Urban sensitivity)
# Structural SEM for Rcoef and compositional SEM for R50
# Author: Merin Reji Chacko
# Last update: 17.12.2026
################################################################################

rm(list = ls())
gc()

library(data.table)
library(dplyr)
library(purrr)
library(ggplot2)
library(piecewiseSEM)
library(semEff)
library(broom)
library(patchwork)
library(car)
library(gratia)
library(DiagrammeR)
library(DiagrammeRsvg)
library(rsvg)
library(stringr)


# ==============================================================================
# 1. SETTINGS
# ==============================================================================

n_boot <- 10000
n_cpus <- 8 #Reviewers, please adjust according to your device
drivers_raw <- c("lan_pc1", "loc_pc1")

output_dir <- "output/results/sem_urban_sensitivity"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(501)


# ==============================================================================
# 2. HELPER FUNCTIONS
# ==============================================================================

scale_numeric <- function(x) {
  as.numeric(scale(x))
}


# ------------------------------------------------------------------------------
# Inspect lm models
# ------------------------------------------------------------------------------

inspect_lm <- function(model, model_name = deparse(substitute(model))) {
  
  message("\nInspecting model: ", model_name)
  
  vif_vals <- tryCatch(car::vif(model), error = function(e) NA)
  
  if (!all(is.na(vif_vals))) {
    cat("\nVariance Inflation Factors:\n")
    print(vif_vals)
  }
  
  cat("\nModel diagnostic plots:\n")
  diag_plots <- tryCatch(gratia::appraise(model), error = function(e) NULL)
  
  if (!is.null(diag_plots)) print(diag_plots)
  
  cat("\nModel summary:\n")
  sm <- summary(model)
  print(sm)
  
  invisible(list(
    name = model_name,
    vif = vif_vals,
    summary = sm,
    diagnostics = diag_plots
  ))
}


# ------------------------------------------------------------------------------
# Build lm models from an SEM specification
# ------------------------------------------------------------------------------

build_lm_list <- function(spec, data_name = "sem_data") {
  
  if (!exists(data_name, envir = .GlobalEnv)) {
    stop("Object '", data_name, "' does not exist in the global environment.")
  }
  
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
          data = .(as.name(data_name))
        )
      )
      
      eval(lm_call, envir = .GlobalEnv)
    }
  )
  
  names(models) <- names(spec)
  models
}


# ------------------------------------------------------------------------------
# Build psem
# ------------------------------------------------------------------------------

build_psem <- function(model_list) {
  do.call(piecewiseSEM::psem, model_list)
}


# ------------------------------------------------------------------------------
# Clean piecewiseSEM coefficient table
# ------------------------------------------------------------------------------

clean_psem_coefs <- function(coefs_object) {
  
  coef_df <- as.data.frame(coefs_object)
  
  bad_names <- is.na(names(coef_df)) | names(coef_df) == ""
  
  if (any(bad_names)) {
    names(coef_df)[bad_names] <- "sig_code"
  }
  
  coef_df
}


# ------------------------------------------------------------------------------
# Run complete SEM workflow
# ------------------------------------------------------------------------------

run_sem_workflow <- function(spec, data, sem_name, inspect = FALSE) {
  
  message("\n============================================================")
  message("Running SEM: ", sem_name)
  message("============================================================")
  
  assign("sem_data", data, envir = .GlobalEnv)
  
  models <- build_lm_list(spec, data_name = "sem_data")
  
  if (inspect) {
    invisible(
      lapply(
        names(models),
        function(nm) {
          inspect_lm(models[[nm]], nm)
        }
      )
    )
  }
  
  sem <- build_psem(models)
  
  list(
    name = sem_name,
    spec = spec,
    models = models,
    sem = sem,
    summary = summary(sem),
    coefs = clean_psem_coefs(
      coefs(sem, standardize = "scale")
    ),
    fisherC = fisherC(sem),
    basisSet = basisSet(sem)
  )
}


# ------------------------------------------------------------------------------
# Run semEff
# ------------------------------------------------------------------------------

run_semeff <- function(
    sem_results,
    drivers = c("lan_pc1", "loc_pc1"),
    R = 10000,
    seed = 501,
    ncpus = 8,
    parallel = "snow") {
  
  purrr::imap(
    sem_results,
    function(x, nm) {
      
      message("\nRunning semEff for: ", nm)
      
      semEff::semEff(
        x$models,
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
  )
}


# ------------------------------------------------------------------------------
# Extract semEff effects
# ------------------------------------------------------------------------------

extract_semeff_effects <- function(eff_object, model_name) {
  
  eff_tab <- semEff::getEffTable(eff_object)
  eff_tab <- as.data.frame(eff_tab)
  
  eff_tab %>%
    rename(
      Response = response,
      Predictor = predictor,
      estimate = effect,
      lower = lower_ci,
      upper = upper_ci
    ) %>%
    mutate(
      model = model_name,
      effect_type = tolower(effect_type),
      estimate = as.numeric(estimate),
      lower = as.numeric(lower),
      upper = as.numeric(upper),
      sig = lower > 0 | upper < 0
    )
}


# ------------------------------------------------------------------------------
# Summarise SEM fit
# ------------------------------------------------------------------------------

extract_sem_fit <- function(sem_results) {
  
  purrr::imap_dfr(
    sem_results,
    function(x, nm) {
      
      sm <- summary(x$sem)
      
      data.frame(
        model = nm,
        fisher_C = sm$Cstat$Fisher.C,
        fisher_df = sm$Cstat$df,
        fisher_p = sm$Cstat$P.Value,
        AIC = AIC(x$sem)
      )
    }
  )
}


# ==============================================================================
# 3. LOAD MODELLING DATA
# ==============================================================================

df <- readRDS("data/modelling_df.rds")

df <- as.data.frame(df)


# ==============================================================================
# 4. ADD RESIDUAL GENERality
# ==============================================================================

df$gen_resid <- resid(
  lm(
    generality ~ log(richness),
    data = df
  )
)


# ==============================================================================
# 5. ADD SENSITIVITY-BASED ROBUSTNESS DATA
#    k = 22
# ==============================================================================

rob <- fread("output/results/robustness_sens_k22.csv")

rob <- rob %>%
  rename(site = garden) %>%
  filter(site != 9) %>%
  group_by(site) %>%
  summarise(
    Rcoef = mean(Rcoef, na.rm = TRUE),
    R50_animals = mean(R50_animals, na.rm = TRUE),
    .groups = "drop"
  )

df <- left_join(df, rob, by = "site")

rm(rob)


# ==============================================================================
# 6. SCALE SEM VARIABLES
# ==============================================================================

# Environmental predictors
df$lan_pc1 <- scale_numeric(df$lan_pc1)
df$loc_pc1 <- scale_numeric(df$loc_pc1)
df$log_area <- scale_numeric(log(df$garden_area))

# Predator richness
df$pred_rich <- scale_numeric(log(df$pred_rich))

# Structural metrics
df$nestedness_z <- scale_numeric(df$nestedness)
df$modularity_z <- scale_numeric(df$modularity)

# Compositional metrics
df$ds_z <- scale_numeric(df$degree_skewness)
df$mean_trophic_level <- scale_numeric(df$mean_trophic_level)
df$gen_resid <- scale_numeric(df$gen_resid)
df$omnivory <- scale_numeric(df$omnivory)

# Robustness metrics
df$Rcoef_mean <- scale_numeric(df$Rcoef)
df$R50_animals_mean <- scale_numeric(df$R50_animals)

sem_data <- df


# ==============================================================================
# 7. DEFINE SEM SPECIFICATIONS
# ==============================================================================

# ------------------------------------------------------------------------------
# Structural SEM: Rcoef
# ------------------------------------------------------------------------------

structure_rcoef_spec <- list(
  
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
# Compositional SEM: R50
# ------------------------------------------------------------------------------
composition_r50_spec <- list(
  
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
# ------------------------------------------------------------------------------
# Final SEM set
# ------------------------------------------------------------------------------

sem_specs <- list(
  Structure_Rcoef = structure_rcoef_spec,
  Composition_R50 = composition_r50_spec
)


# ==============================================================================
# 8. RUN SEMs
# ==============================================================================

sem_results <- purrr::imap(
  sem_specs,
  ~ run_sem_workflow(
    spec = .x,
    data = sem_data,
    sem_name = .y,
    inspect = FALSE
  )
)

sem_results$Structure_Rcoef$summary
sem_results$Composition_R50$summary


# ==============================================================================
# 9. SEM FIT
# ==============================================================================

sem_fit_table <- extract_sem_fit(sem_results)

sem_fit_table


fwrite(
  sem_fit_table, "output/tables/Table_S6.csv"
)


# ==============================================================================
# 10. SAVE STANDARDISED PATH COEFFICIENTS
# ==============================================================================

sem_coef_table <- purrr::imap_dfr(
  sem_results,
  function(x, nm) {
    x$coefs %>%
      mutate(model = nm)
  }
)

fwrite(
  sem_coef_table,
  file.path(output_dir, "sem_standardised_coefficients.csv")
)


# ==============================================================================
# 11. TEST semEff
# ==============================================================================

semeff_test <- semEff::semEff(
  sem_results$Structure_Rcoef$models,
  predictors = drivers_raw,
  R = 100,
  seed = 501,
  ci.conf = 0.95,
  ci.type = "bca",
  unique.eff = FALSE,
  parallel = "no",
  ncpus = 1
)

summary(semeff_test)


# ==============================================================================
# 12. RUN semEff
# ==============================================================================

semeff_results <- run_semeff(
  sem_results,
  drivers = drivers_raw,
  #R = 500,
  R = n_boot,
  seed = 501,
  ncpus = n_cpus,
  parallel = "snow"
)

summary(semeff_results$Structure_Rcoef)
summary(semeff_results$Composition_R50)


# ==============================================================================
# 13. EXTRACT DIRECT, INDIRECT AND TOTAL EFFECTS
# ==============================================================================

effects_df <- purrr::imap_dfr(
  semeff_results,
  extract_semeff_effects
)

fwrite(
  effects_df,
  file.path(output_dir, "semeff_effects.csv")
)


# ==============================================================================
# 14. FIGURE 4
#     Direct, indirect and total environmental effects
# ==============================================================================

metric_order <- rev(c(
  "pred.rich",
  
  # Structural responses
  "nestedness.z",
  "modularity.z",
  "Rcoef.mean",
  
  # Compositional responses
  "ds.z",
  "mean.trophic.level",
  "gen.resid",
  "omnivory",
  "R50.animals.mean"
))

response_labels <- c(
  "pred.rich" = "Predator richness",
  "nestedness.z" = "Nestedness",
  "modularity.z" = "Modularity",
  "Rcoef.mean" = "Rcoef",
  "ds.z" = "Degree skewness",
  "mean.trophic.level" = "Mean trophic level",
  "gen.resid" = "Residual generality",
  "omnivory" = "Omnivory",
  "R50.animals.mean" = "R50 consumers"
)


# Select which SEM supplies each response
response_model_key <- tibble::tribble(
  ~Response, ~model,
  "pred.rich", "Structure_Rcoef",
  "nestedness.z", "Structure_Rcoef",
  "modularity.z", "Structure_Rcoef",
  "Rcoef.mean", "Structure_Rcoef",
  "ds.z", "Composition_R50",
  "mean.trophic.level", "Composition_R50",
  "gen.resid", "Composition_R50",
  "omnivory", "Composition_R50",
  "R50.animals.mean", "Composition_R50"
)

plot_df <- effects_df %>%
  filter(
    Predictor %in% c("lan.pc1", "loc.pc1"),
    effect_type %in% c("direct", "indirect", "total")
  ) %>%
  inner_join(
    response_model_key,
    by = c("Response", "model")
  ) %>%
  mutate(
    Predictor_clean = factor(
      Predictor,
      levels = c("lan.pc1", "loc.pc1"),
      labels = c(
        "Urban density",
        "Local habitat quality"
      )
    ),
    
    Response_clean = factor(
      Response,
      levels = metric_order
    ),
    
    effect_type = factor(
      effect_type,
      levels = c(
        "indirect",
        "direct",
        "total"
      )
    ),
    
    alpha_val = ifelse(sig, 1, 0.3),
    
    y_pos = as.numeric(Response_clean) + case_when(
      effect_type == "total" ~ 0.18,
      effect_type == "direct" ~ 0,
      effect_type == "indirect" ~ -0.18,
      TRUE ~ 0
    )
  ) %>%
  filter(!is.na(Response_clean))


row_df <- data.frame(
  y = seq_along(metric_order)
) %>%
  mutate(
    shade = y %% 2 == 1
  )


make_effect_plot <- function(dat, plot_title, plot_colour) {
  
  ggplot() +
    
    geom_rect(
      data = subset(row_df, shade),
      aes(
        ymin = y - 0.5,
        ymax = y + 0.5,
        xmin = -Inf,
        xmax = Inf
      ),
      fill = "grey95",
      inherit.aes = FALSE
    ) +
    
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      linewidth = 1,
      colour = "#b56576"
    ) +
    
    geom_errorbarh(
      data = dat,
      aes(
        x = estimate,
        xmin = lower,
        xmax = upper,
        y = y_pos,
        alpha = alpha_val
      ),
      height = 0,
      linewidth = 1,
      colour = plot_colour
    ) +
    
    geom_point(
      data = dat,
      aes(
        x = estimate,
        y = y_pos,
        shape = effect_type,
        alpha = alpha_val
      ),
      size = 4.5,
      stroke = 1.2,
      colour = plot_colour
    ) +
    
    scale_shape_manual(
      breaks = c(
        "direct",
        "indirect",
        "total"
      ),
      values = c(
        direct = 16,
        indirect = 1,
        total = 15
      ),
      labels = c(
        direct = "Direct effect",
        indirect = "Indirect effect",
        total = "Total effect"
      )
    ) +
    
    scale_y_continuous(
      breaks = seq_along(metric_order),
      labels = response_labels[metric_order],
      limits = c(
        0.5,
        length(metric_order) + 0.5
      )
    ) +
    
    scale_alpha_identity() +
    
    labs(
      title = plot_title,
      x = "Standardised effect and 95% bootstrap CI",
      y = NULL,
      shape = NULL
    ) +
    
    theme_bw(base_size = 18) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(
        size = 18,
        face = "bold"
      ),
      axis.text.x = element_text(size = 14),
      axis.text.y = element_text(size = 14),
      axis.text = element_text(colour = "black"),
      legend.position = "bottom",
      plot.margin = margin(5.5, 5.5, 5.5, 5.5)
    )
}


p_urban <- make_effect_plot(
  dat = filter(
    plot_df,
    Predictor_clean == "Urban density"
  ),
  plot_title = "Urban density",
  plot_colour = "#5c4033"
)

p_local <- make_effect_plot(
  dat = filter(
    plot_df,
    Predictor_clean == "Local habitat quality"
  ),
  plot_title = "Local habitat quality",
  plot_colour = "#98c379"
) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )

plot_figure4 <- p_urban + p_local +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "bottom"
  )

plot_figure4

ggsave(
  filename = "output/figures/Figure_4.svg",
  plot = plot_figure4,
  width = 7,
  height = 10,
  units = "in",
  device = svglite::svglite
)

# ==============================================================================
# 15. INDIVIDUAL SEM COMPONENT COEFFICIENTS
# ==============================================================================

coef_order <- rev(c(
  "Urban density",
  "Local habitat quality",
  "Predator richness",
  "Nestedness*",
  "Modularity*",
  "Degree skewness*",
  "Mean trophic level",
  "Omnivory",
  "Residual generality"
  # "Garden type (private)",
  # "Garden area (log)"
))


plot_sem_coefs <- function(model, title = NULL) {
  
  coef_df <- broom::tidy(
    model,
    conf.int = TRUE
  ) %>%
    filter(term != "(Intercept)") %>%
    mutate(
      term = dplyr::recode(
        term,
        "loc_pc1" = "Local habitat quality",
        "lan_pc1" = "Urban density",
        "pred_rich" = "Predator richness",
        "gen_resid" = "Residual generality",
        "nestedness_z" = "Nestedness*",
        "modularity_z" = "Modularity*",
        "garden_typeprivate" = "Garden type (private)",
        "log_area" = "Garden area (log)",
        "ds_z" = "Degree skewness*",
        "mean_trophic_level" = "Mean trophic level",
        "omnivory" = "Omnivory",
        .default = term
      ),
      
      sign = dplyr::case_when(
        p.value < 0.10 & estimate > 0 ~ "Positive",
        p.value < 0.10 & estimate < 0 ~ "Negative",
        TRUE ~ "Neutral"
      ),
      
      stars = case_when(
        p.value < 0.001 ~ "***",
        p.value < 0.01 ~ "**",
        p.value < 0.05 ~ "*",
        p.value < 0.10 ~ ".",
        TRUE ~ ""
      )
    )
  
  coef_df$term <- factor(
    coef_df$term,
    levels = coef_order
  )
  
  ggplot(
    coef_df,
    aes(
      x = estimate,
      y = term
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
        xmax = conf.high,
        colour = sign
      ),
      width = 0.1,
      linewidth = 1
    ) +
    geom_point(
      aes(
        colour = sign,
        fill = sign
      ),
      shape = 21,
      size = 4,
      stroke = 1
    ) +
    geom_text(
      aes(label = stars),
      vjust = -1.2,
      size = 4
    ) +
    scale_colour_manual(
      values = c(
        "Positive" = "steelblue3",
        "Negative" = "firebrick3",
        "Neutral" = "grey60"
      )
    ) +
    scale_fill_manual(
      values = c(
        "Positive" = "steelblue3",
        "Negative" = "firebrick3",
        "Neutral" = "grey60"
      )
    ) +
    labs(
      title = title,
      x = "Coefficient estimate",
      y = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0)
    )
}


selected_models <- c(
  sem_results$Structure_Rcoef$models[c(
    "pred_rich",
    "nestedness_z",
    "modularity_z",
    "Rcoef_mean"
  )],
  
  sem_results$Composition_R50$models[c(
    "ds_z",
    "mean_trophic_level",
    "gen_resid",
    "omnivory",
    "R50_animals_mean"
  )]
)

coef_plots <- purrr::imap(
  selected_models,
  function(model, model_name) {
    
    clean_title <- dplyr::recode(
      model_name,
      "pred_rich" = "Predator richness",
      "nestedness_z" = "Nestedness*",
      "modularity_z" = "Modularity*",
      "Rcoef_mean" = "Rcoef",
      "ds_z" = "Degree skewness*",
      "mean_trophic_level" = "Mean trophic level",
      "gen_resid" = "Residual generality",
      "omnivory" = "Omnivory",
      "R50_animals_mean" = "R50 consumers",
      .default = model_name
    )
    
    plot_sem_coefs(
      model,
      title = clean_title
    )
  }
)

plot_sem_coefficients <- wrap_plots(
  coef_plots,
  ncol = 3
)

plot_sem_coefficients #FIGURE S8

ggsave(
  filename = "output/figures/Figure_S8.svg",
  plot = plot_sem_coefficients,
  width = 12,
  height = 8,
  units = "in",
  device = svglite::svglite
)

# ==============================================================================
# 16. SEM PATH DIAGRAMS
# ==============================================================================

sem_node_labels <- c(
  lan_pc1 = "Urban density",
  loc_pc1 = "Local habitat\nquality",
  pred_rich = "Predator\nrichness",
  nestedness_z = "Nestedness",
  modularity_z = "Modularity",
  ds_z = "Degree\nskewness",
  mean_trophic_level = "Mean trophic\nlevel",
  gen_resid = "Residual\ngenerality",
  ominvory = "Omnivory",
  R50_animals_mean = "R50 consumers",
  Rcoef_mean = "Rcoef"
)


plot_sem_paths <- function(
    sem_obj,
    omit_predictors = NULL, #c("garden_type", "log_area"),
    omit_responses = NULL,
    alpha = 0.05,
    digits = 2,
    use_standardised = FALSE,
    node_labels = NULL,
    title = NULL,
    rankdir = "TB",
    top_order = c("lan_pc1", "loc_pc1"),
    fontname = "Arial",
    show_r2 = TRUE,
    edge_width_range = c(0.8, 4.5),
    node_fontsize = 14,
    r2_fontsize = 10) {
  
  coef_df <- sem_obj$coefs %>%
    as.data.frame()
  
  coef_col <- NULL
  
  if (use_standardised) {
    
    std_candidates <- c(
      "Std.Estimate",
      "Std.Estimate.",
      "Std.Estimate.."
    )
    
    std_candidates <- std_candidates[
      std_candidates %in% names(coef_df)
    ]
    
    if (length(std_candidates) > 0) {
      
      test_vals <- suppressWarnings(
        as.numeric(
          coef_df[[std_candidates[1]]]
        )
      )
      
      if (any(!is.na(test_vals))) {
        coef_col <- std_candidates[1]
      }
    }
  }
  
  if (is.null(coef_col)) {
    
    est_candidates <- c(
      "Estimate",
      "Estimate."
    )
    
    est_candidates <- est_candidates[
      est_candidates %in% names(coef_df)
    ]
    
    if (length(est_candidates) == 0) {
      stop(
        "Could not find a usable estimate column in sem_obj$coefs."
      )
    }
    
    coef_col <- est_candidates[1]
  }
  
  plot_df <- coef_df %>%
    filter(
      !Predictor %in% omit_predictors,
      !Response %in% omit_responses,
      Predictor != "(Intercept)",
      !str_detect(Predictor, "^garden_type"),
      Predictor != "site"
    ) %>%
    mutate(
      estimate_plot = suppressWarnings(
        as.numeric(.data[[coef_col]])
      ),
      p_value = suppressWarnings(
        as.numeric(.data[["P.Value"]])
      ),
      sig = !is.na(p_value) & p_value < alpha
    ) %>%
    filter(!is.na(estimate_plot)) %>%
    mutate(
      edge_colour = case_when(
        sig & estimate_plot > 0 ~ "steelblue3",
        sig & estimate_plot < 0 ~ "firebrick",
        TRUE ~ "grey60"
      ),
      
      edge_label = ifelse(
        sig,
        paste0(
          ifelse(estimate_plot > 0, "+", ""),
          format(
            round(estimate_plot, digits),
            nsmall = digits
          )
        ),
        ""
      )
    )
  
  sig_abs_est <- abs(
    plot_df$estimate_plot[plot_df$sig]
  )
  
  plot_df$edge_width <- edge_width_range[1]
  
  if (length(sig_abs_est) > 0) {
    
    if (length(unique(sig_abs_est)) == 1) {
      
      plot_df$edge_width[plot_df$sig] <-
        mean(edge_width_range)
      
    } else {
      
      plot_df$edge_width[plot_df$sig] <-
        scales::rescale(
          abs(
            plot_df$estimate_plot[plot_df$sig]
          ),
          to = edge_width_range
        )
    }
  }
  
  all_nodes <- unique(
    c(
      plot_df$Predictor,
      plot_df$Response
    )
  )
  
  node_map <- stats::setNames(
    all_nodes,
    all_nodes
  )
  
  if (!is.null(node_labels)) {
    
    common_nodes <- intersect(
      names(node_labels),
      names(node_map)
    )
    
    node_map[common_nodes] <-
      node_labels[common_nodes]
  }
  
  r2_lookup <- NULL
  
  if (show_r2) {
    
    r2_vals <- purrr::map_dbl(
      sem_obj$models,
      ~ summary(.x)$r.squared
    )
    
    r2_lookup <- paste0(
      format(
        round(r2_vals, digits),
        nsmall = digits
      )
    )
    
    names(r2_lookup) <- names(r2_vals)
  }
  
  make_html_node_label <- function(
    raw_node,
    display_label) {
    
    display_label <- gsub(
      "\n",
      "<BR/>",
      display_label,
      fixed = TRUE
    )
    
    display_label <- gsub(
      "R50",
      "R<SUB>50</SUB>",
      display_label,
      fixed = TRUE
    )
    
    display_label <- gsub(
      "Rcoef",
      "R<SUB>coef</SUB>",
      display_label,
      fixed = TRUE
    )
    
    if (
      !is.null(r2_lookup) &&
      raw_node %in% names(r2_lookup)
    ) {
      
      paste0(
        "<",
        display_label,
        "<BR/>",
        '<FONT POINT-SIZE="',
        r2_fontsize,
        '">',
        "R<SUP>2</SUP> = ",
        r2_lookup[[raw_node]],
        "</FONT>",
        ">"
      )
      
    } else {
      
      paste0(
        "<",
        display_label,
        ">"
      )
    }
  }
  
  node_table <- data.frame(
    raw_node = names(node_map),
    display_label = unname(node_map),
    node_id = paste0(
      "n",
      seq_along(node_map)
    ),
    stringsAsFactors = FALSE
  )
  
  node_table$html_label <- mapply(
    make_html_node_label,
    raw_node = node_table$raw_node,
    display_label = node_table$display_label,
    USE.NAMES = FALSE
  )
  
  node_id_lookup <- stats::setNames(
    node_table$node_id,
    node_table$raw_node
  )
  
  plot_df <- plot_df %>%
    mutate(
      from_id = unname(
        node_id_lookup[Predictor]
      ),
      to_id = unname(
        node_id_lookup[Response]
      )
    )
  
  node_lines <- paste0(
    node_table$node_id,
    " [label = ",
    node_table$html_label,
    ', shape = box, style = "rounded,filled", fillcolor = "white", ',
    'fontname = "',
    fontname,
    '", fontsize = ',
    node_fontsize,
    "];",
    collapse = "\n"
  )
  
  order_lines <- ""
  
  if (!is.null(top_order)) {
    
    top_order <- top_order[
      top_order %in% names(node_id_lookup)
    ]
    
    if (length(top_order) >= 2) {
      
      top_ids <- unname(
        node_id_lookup[top_order]
      )
      
      rank_stmt <- paste0(
        "{ rank = same; ",
        paste0(
          top_ids,
          collapse = "; "
        ),
        "; }\n"
      )
      
      invis_edges <- paste0(
        top_ids[-length(top_ids)],
        " -> ",
        top_ids[-1],
        " [style = invis, weight = 100];",
        collapse = "\n"
      )
      
      order_lines <- paste0(
        rank_stmt,
        invis_edges,
        "\n"
      )
    }
  }
  
  edge_lines <- paste0(
    plot_df$from_id,
    " -> ",
    plot_df$to_id,
    ' [label = "',
    plot_df$edge_label,
    '", color = "',
    plot_df$edge_colour,
    '", fontcolor = "',
    plot_df$edge_colour,
    '", style = "solid',
    '", penwidth = ',
    plot_df$edge_width,
    ', fontname = "',
    fontname,
    '"];',
    collapse = "\n"
  )
  
  title_line <- if (!is.null(title)) {
    
    paste0(
      'labelloc = "t"; ',
      'label = "',
      title,
      '"; ',
      'fontsize = 22; ',
      'fontname = "',
      fontname,
      '"; '
    )
    
  } else {
    ""
  }
  
  dot_code <- paste0(
    "digraph sem {\n",
    "graph [layout = dot, rankdir = ",
    rankdir,
    ", overlap = false, splines = true, ",
    'fontname = "',
    fontname,
    '", ',
    title_line,
    "];\n",
    'node [fontsize = ',
    node_fontsize,
    ', fontname = "',
    fontname,
    '"];\n',
    'edge [fontsize = 11, arrowsize = 0.8, fontname = "',
    fontname,
    '"];\n',
    order_lines,
    node_lines,
    "\n",
    edge_lines,
    "\n",
    "}"
  )
  
  DiagrammeR::grViz(dot_code)
}


p_comp_r50 <- plot_sem_paths(
  sem_results$Composition_R50,
  # omit_predictors = c(
  #   "garden_type",
  #   "log_area"
  # ),
  node_labels = sem_node_labels,
  title = "Composition SEM: R50",
  edge_width_range = c(0.6, 5)
)

p_struct_rcoef <- plot_sem_paths(
  sem_results$Structure_Rcoef,
  # omit_predictors = c(
  #   "garden_type",
  #   "log_area"
  # ),
  node_labels = sem_node_labels,
  title = "Structural SEM: Rcoef",
  edge_width_range = c(0.6, 5)
)

p_comp_r50
p_struct_rcoef

#these are not very nice so we remake it in powerpoint manually, but you can see the values here.

svg_comp <- DiagrammeRsvg::export_svg(p_comp_r50)
svg_struct <- DiagrammeRsvg::export_svg(p_struct_rcoef)

writeLines(
  svg_comp,
  "output/figures/Figure4_composition_SEM.svg"
)

writeLines(
  svg_struct,
  "output/figures/Figure4_structure_SEM.svg"
)
# ==============================================================================
# 17. BASIS SETS
# ==============================================================================

basis_sets <- purrr::imap(
  sem_results,
  ~ .x$basisSet
)

basis_sets$Structure_Rcoef
basis_sets$Composition_R50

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