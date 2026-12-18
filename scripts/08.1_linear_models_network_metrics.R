################################################################################
# Urban densification reduces food-web robustness despite partial gains through
# local habitat improvements
#
# Main Figure 2 and supplementary analyses
# Author: Merin Reji Chacko
# Last update: 17.12.2026
################################################################################

rm(list = ls())
gc()

library(dplyr)
library(tidyr)
library(broom)
library(ggplot2)
# library(lme4)
# library(lmerTest)
library(emmeans)
library(ggeffects)
#library(forcats)
library(flextable)
library(nlme)
library(spdep)

# ==============================================================================
# 1. LOAD AND PREPARE DATA
# ==============================================================================

df <- readRDS("data/modelling_df.rds")
# Please keep in mind that we are not allowed to share the direct co-ordinates so we provide the code
# but NOT the co-ordiantes themselves
coord <- read.csv("../BetterGardens/data/Data_from_R_MRC/for_christian/better_gardens_sites.csv")
names(coord)
coord <- coord[,c("site", "X", "Y")]
df <- merge(df, coord, by = "site")
rm(coord)

## For spatial autocorrelation:

coords <- as.matrix(df[, c("X", "Y")])

# Richness-corrected generality <- can't take z-score because it will
# end up always being the same as the empirical since we controlled for richness and links

df$gen_resid <- resid(lm(generality ~ log(richness), data = df))

# Standardise model responses and garden area
df <- df %>%
  mutate(
    cons_std = scale(prim_cons_rich)[, 1],
    pred_std = scale(pred_rich)[, 1],
    deg_skew_std = scale(degree_skewness)[, 1],
    mtl_std = scale(mean_trophic_level)[, 1],
    gen_std = scale(gen_resid)[, 1],
    omn_std = scale(omnivory)[, 1],
    nest_std = scale(nestedness)[, 1],
    mod_std = scale(modularity)[, 1],
    log_area = scale(log(garden_area))[, 1]
  )


# ==============================================================================
# 2. MODEL-DIAGNOSTIC FUNCTION
# ==============================================================================

inspect_lm <- function(model, model_name = deparse(substitute(model))) {
  
  message("\nInspecting model: ", model_name)
  
  # Variance inflation factors
  vif_vals <- tryCatch(car::vif(model), error = function(e) NA)
  
  if (!is.na(vif_vals[1])) {
    cat("\nVariance Inflation Factors:\n")
    print(vif_vals)
  }
  
  # Model diagnostic plots
  cat("\nModel diagnostic plots (gratia::appraise):\n")
  diag_plots <- tryCatch(gratia::appraise(model), error = function(e) NULL)
  
  if (!is.null(diag_plots)) print(diag_plots)
  
  # Model summary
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


# ==============================================================================
# 3. FIT FOOD-WEB MODELS
# ==============================================================================

# Richness
m_cons_std <- lm(
  cons_std ~ loc_pc1 + lan_pc1 + log_area + garden_type,
  data = df
)

m_pred_std <- lm(
  pred_std ~ loc_pc1 + lan_pc1 + log_area + garden_type,
  data = df
)

# Composition
m_deg <- lm(
  deg_skew_std ~ loc_pc1 + lan_pc1 + log_area + garden_type,
  data = df
)

m_mtl <- lm(
  mtl_std ~ loc_pc1 + lan_pc1 + log_area + garden_type,
  data = df
)

m_gen <- lm(
  gen_std ~ loc_pc1 + lan_pc1 + log_area + garden_type,
  data = df
)

m_omn <- lm(
  omn_std ~ loc_pc1 + lan_pc1 + log_area + garden_type,
  data = df
)

# Structure
m_nodf <- lm(
  nest_std ~ loc_pc1 + lan_pc1 + log_area + garden_type,
  data = df
)

m_mod <- lm(
  mod_std ~ loc_pc1 + lan_pc1 + log_area + garden_type,
  data = df
)


# ==============================================================================
# 4. MODEL DIAGNOSTICS
# ==============================================================================

inspect_lm(m_cons_std)
inspect_lm(m_pred_std)
inspect_lm(m_deg)
inspect_lm(m_mtl)
inspect_lm(m_gen)
inspect_lm(m_omn)
inspect_lm(m_nodf)
inspect_lm(m_mod)

# ==============================================================================
# 4.1 SPATIAL SENSITIVITY ANALYSIS
# ==============================================================================

# ------------------------------------------------------------------------------
# 4.1.1 Prepare models and coordinates
# ------------------------------------------------------------------------------

models <- list(
  "Primary consumers" = m_cons_std,
  "Predators" = m_pred_std,
  "Degree skewness" = m_deg,
  "Mean trophic level" = m_mtl,
  "Residual generality" = m_gen,
  "Omnivory" = m_omn,
  "Nestedness" = m_nodf,
  "Modularity" = m_mod
)

coords <- as.matrix(df[, c("X", "Y")])

# Define spatial neighbours
nb <- knn2nb(
  knearneigh(coords, k = 4),
  sym = TRUE
)

# Row-standardised spatial weights
lw <- nb2listw(nb, style = "W")

# ------------------------------------------------------------------------------
# 4.1.2 Fit non-spatial GLS models
# ------------------------------------------------------------------------------

models_gls <- lapply(models, function(m) {
  
  gls(
    formula(m),
    data = df,
    method = "REML"
  )
})


# ------------------------------------------------------------------------------
# 4.1.3 Fit spatial GLS models
# ------------------------------------------------------------------------------

models_spatial <- lapply(models, function(m) {
  
  gls(
    formula(m),
    data = df,
    correlation = corExp(
      form = ~ X + Y,
      nugget = TRUE
    ),
    method = "REML"
  )
})

# ------------------------------------------------------------------------------
# 4.1.4 Compare model fit and spatial autocorrelation
# ------------------------------------------------------------------------------

spatial_comparison <- bind_rows(
  lapply(names(models), function(nm) {
    
    m_original <- models[[nm]]
    m_gls <- models_gls[[nm]]
    m_spatial <- models_spatial[[nm]]
    
    # Moran's I: original linear model
    moran_before <- lm.morantest(
      m_original,
      listw = lw,
      alternative = "two.sided"
    )
    
    # Moran's I: normalised spatial GLS residuals
    moran_after <- moran.test(
      residuals(m_spatial, type = "normalized"),
      listw = lw,
      alternative = "two.sided"
    )
    
    # Spatial correlation parameters
    spatial_pars <- coef(
      m_spatial$modelStruct$corStruct,
      unconstrained = FALSE
    )
    
    data.frame(
      metric = nm,
      
      AIC_nonspatial = AIC(m_gls),
      AIC_spatial = AIC(m_spatial),
      delta_AIC = AIC(m_gls) - AIC(m_spatial),
      
      moran_before = unname(moran_before$estimate[1]),
      p_before = moran_before$p.value,
      
      moran_after = unname(moran_after$estimate[1]),
      p_after = moran_after$p.value,
      
      range = unname(spatial_pars["range"]),
      nugget = unname(spatial_pars["nugget"])
    )
  })
)

spatial_comparison

# ------------------------------------------------------------------------------
# 4.1.5 Extract and compare model coefficients
# ------------------------------------------------------------------------------

extract_gls_coefs <- function(model, metric, model_type) {
  
  tt <- as.data.frame(summary(model)$tTable)
  
  df_resid <- model$dims$N - model$dims$p
  t_crit <- qt(0.975, df = df_resid)
  
  data.frame(
    metric = metric,
    model_type = model_type,
    term = rownames(tt),
    estimate = tt$Value,
    std.error = tt$Std.Error,
    p.value = tt[["p-value"]],
    conf.low = tt$Value - t_crit * tt$Std.Error,
    conf.high = tt$Value + t_crit * tt$Std.Error
  )
}

spatial_coefs <- bind_rows(
  lapply(names(models), function(nm) {
    
    bind_rows(
      extract_gls_coefs(
        models_gls[[nm]],
        nm,
        "Non-spatial"
      ),
      
      extract_gls_coefs(
        models_spatial[[nm]],
        nm,
        "Spatial"
      )
    )
  })
) %>%
  filter(term != "(Intercept)")

spatial_coefs

# ------------------------------------------------------------------------------
# 4.1.6 Identify changes in statistical inference
# ------------------------------------------------------------------------------

spatial_effect_comparison <- spatial_coefs %>%
  select(
    metric,
    term,
    model_type,
    estimate,
    std.error,
    p.value
  ) %>%
  pivot_wider(
    names_from = model_type,
    values_from = c(estimate, std.error, p.value),
    names_sep = "_"
  ) %>%
  mutate(
    direction_changed =
      sign(`estimate_Non-spatial`) != sign(estimate_Spatial),
    
    significance_changed =
      (`p.value_Non-spatial` < 0.05) !=
      (p.value_Spatial < 0.05)
  )

spatial_effect_comparison %>%
  filter(
    term %in% c("loc_pc1", "lan_pc1"),
    direction_changed | significance_changed
  )

# ------------------------------------------------------------------------------
# 4.1.7 FIGURE S13 Plot spatial sensitivity analysis 
# ------------------------------------------------------------------------------

plot_spatial <- spatial_coefs %>%
  filter(term %in% c("loc_pc1", "lan_pc1")) %>%
  mutate(
    predictor = recode(
      term,
      "loc_pc1" = "Local habitat quality",
      "lan_pc1" = "Urban density"
    ),
    
    metric = factor(
      metric,
      levels = rev(names(models))
    ),
    
    model_type = factor(
      model_type,
      levels = c("Non-spatial", "Spatial")
    )
  ) %>%
  ggplot(
    aes(
      x = metric,
      y = estimate,
      colour = model_type
    )
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +
  geom_pointrange(
    aes(
      ymin = conf.low,
      ymax = conf.high
    ),
    position = position_dodge(width = 0.5),
    linewidth = 0.7
  ) +
  coord_flip() +
  facet_wrap(~ predictor, nrow = 1) +
  scale_colour_manual(
    values = c(
      "Non-spatial" = "#14213d",
      "Spatial" = "#fca311"
    )
  ) +
  labs(
    x = NULL,
    y = "Coefficient estimates and 95% CI",
    colour = NULL
  ) +
  theme_bw(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    legend.position = "bottom",
    axis.text = element_text(colour = "black"),
    strip.text = element_text(face = "bold")
  )

plot_spatial

# ==============================================================================
# 5. MAIN FIGURE 2
# ==============================================================================

extract_main <- function(model, metric, group_type) {
  
  tidy(model) %>%
    filter(term %in% c("loc_pc1", "lan_pc1")) %>%
    mutate(
      metric = metric,
      group_type = group_type
    )
}

coef_all <- bind_rows(
  extract_main(m_cons_std, "Primary consumers", "Richness"),
  extract_main(m_pred_std, "Predators", "Richness"),
  extract_main(m_deg, "Degree skewness", "Composition"),
  extract_main(m_mtl, "Mean trophic level", "Composition"),
  extract_main(m_gen, "Residual generality", "Composition"),
  extract_main(m_omn, "Omnivory", "Composition"),
  extract_main(m_nodf, "Nestedness", "Structure"),
  extract_main(m_mod, "Modularity", "Structure")
) %>%
  mutate(
    predictor = recode(
      term,
      "loc_pc1" = "Local habitat quality",
      "lan_pc1" = "Urban density"
    ),
    alpha = ifelse(p.value < 0.05, 1, 0.3),
    group_type = factor(
      group_type,
      levels = c("Richness", "Structure","Composition")
    ),
    metric = factor(
      metric,
      levels = rev(c(
        "Primary consumers",
        "Predators",
        "Degree skewness",
        "Mean trophic level",
        "Residual generality",
        "Omnivory",
        "Nestedness",
        "Modularity"
      ))
    )
  )


plot_all <- ggplot(
  coef_all,
  aes(
    x = metric,
    y = estimate,
    colour = predictor,
    alpha = alpha
  )
) +
  geom_point(
    size = 4,
    position = position_dodge(width = 0.3)
  ) +
  geom_errorbar(
    aes(
      ymin = estimate - 1.96 * std.error,
      ymax = estimate + 1.96 * std.error
    ),
    width = 0,
    linewidth = 1.2,
    position = position_dodge(width = 0.3)
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "#b56576",
    linewidth = 1
  ) +
  coord_flip() +
  facet_grid(
    group_type ~ .,
    scales = "free_y",
    space = "free_y"
  ) +
  scale_alpha_identity() +
  scale_colour_manual(
    values = c(
      "Local habitat quality" = "#98c379",
      "Urban density" = "#5c4033"
    )
  ) +
  labs(
    x = NULL,
    y = "Standardised coefficients and 95% CI",
    colour = NULL
  ) +
  theme_bw(base_size = 15) +
  theme(
    panel.grid = element_blank(),
    legend.position = "bottom",
    strip.text = element_text(size = 14, face = "bold"),
    axis.text = element_text(colour = "black")
  )

plot_all


# ==============================================================================
# 6. SUPPLEMENTARY FULL-MODEL COEFFICIENT DATA
#    Includes local habitat quality, urban density, area and garden type
# ==============================================================================

extract_terms <- c(
  "loc_pc1",
  "lan_pc1",
  "log_area",
  "garden_typeprivate"
)

tidy_extract <- function(model, metric_name) {
  
  tidy(model) %>%
    filter(term %in% extract_terms) %>%
    mutate(metric = metric_name)
}

coef_supp <- bind_rows(
  tidy_extract(m_cons_std, "Primary consumers"),
  tidy_extract(m_pred_std, "Predators"),
  tidy_extract(m_deg, "Degree skewness"),
  tidy_extract(m_mtl, "Mean trophic level"),
  tidy_extract(m_gen, "Residual generality"),
  tidy_extract(m_omn, "Omnivory"),
  tidy_extract(m_nodf, "Nestedness"),
  tidy_extract(m_mod, "Modularity")
)

coef_supp$predictor <- recode(
  coef_supp$term,
  "loc_pc1" = "Local habitat quality",
  "lan_pc1" = "Urban density",
  "log_area" = "Garden area (log)",
  "garden_typeprivate" = "Garden type (private)"
)

coef_supp$group_type <- case_when(
  coef_supp$metric %in% c(
    "Primary consumers",
    "Predators"
  ) ~ "Richness",
  
  coef_supp$metric %in% c(
    "Degree skewness",
    "Mean trophic level",
    "Residual generality",
    "Omnivory"
  ) ~ "Composition",
  
  TRUE ~ "Structure"
)

coef_supp$metric <- factor(
  coef_supp$metric,
  levels = rev(c(
    "Primary consumers",
    "Predators",
    "Degree skewness",
    "Mean trophic level",
    "Residual generality",
    "Omnivory",
    "Nestedness",
    "Modularity"
  ))
)

coef_supp$predictor <- factor(
  coef_supp$predictor,
  levels = rev(c(
    "Local habitat quality",
    "Urban density",
    "Garden area (log)",
    "Garden type (private)"
  ))
)

coef_supp$group_type <- factor(
  coef_supp$group_type,
  levels = c("Richness", "Structure", "Composition")
)

coef_supp$alpha <- ifelse(coef_supp$p.value < 0.05, 1, 0.3)


# ==============================================================================
# 7. SUPPLEMENTARY FIGURE S6
# ==============================================================================

plot_supp <- ggplot(
  coef_supp,
  aes(
    x = metric,
    y = estimate,
    colour = predictor,
    alpha = alpha
  )
) +
  geom_point(
    size = 4,
    position = position_dodge(width = 0.4)
  ) +
  geom_errorbar(
    aes(
      ymin = estimate - 1.96 * std.error,
      ymax = estimate + 1.96 * std.error
    ),
    width = 0,
    linewidth = 1.2,
    position = position_dodge(width = 0.4)
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "#b56576"
  ) +
  coord_flip() +
  facet_grid(
    group_type ~ .,
    scales = "free_y",
    space = "free_y"
  ) +
  scale_alpha_identity() +
  scale_colour_manual(
    values = c(
      "Local habitat quality" = "#98c379",
      "Urban density" = "#5c4033",
      "Garden area (log)" = "#C492B1",
      "Garden type (private)" = "#467599"
    )
  ) +
  labs(
    x = NULL,
    y = "Standardised coefficients and 95% CI",
    colour = "Predictor"
  ) +
  theme_bw(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    legend.position = "right",
    strip.text = element_text(size = 13),
    legend.box = "vertical",
    panel.spacing = unit(1, "lines"),
    axis.text = element_text(colour = "black")
  )

plot_supp


# ==============================================================================
# 8. TROPHIC-GROUP INTERACTION MODEL
#    Supplementary Figure S5
# ==============================================================================

df_rich_long <- df %>%
  mutate(
    loc_pc1_z = scale(loc_pc1)[, 1],
    lan_pc1_z = scale(lan_pc1)[, 1],
    garden_type = factor(garden_type)
  ) %>%
  select(
    site,
    loc_pc1_z,
    lan_pc1_z,
    log_area,
    garden_type,
    prim_cons_rich,
    pred_rich
  ) %>%
  pivot_longer(
    cols = c(
      prim_cons_rich,
      pred_rich
    ),
    names_to = "trophic_group",
    values_to = "richness"
  ) %>%
  mutate(
    trophic_group = recode(
      trophic_group,
      "prim_cons_rich" = "Primary consumers",
      "pred_rich" = "Predators"
    ),
    trophic_group = factor(
      trophic_group,
      levels = c(
        "Primary consumers",
        "Predators"
      )
    )
  )


# Poisson GLMM fitted to raw richness counts, not standardised!!
m_rich_int <- glmmTMB::glmmTMB(
  richness ~ trophic_group * (
    loc_pc1_z +
      lan_pc1_z +
      log_area +
      garden_type
  ) +
    (1 | site),
  family = poisson(link = "log"),
  data = df_rich_long
)

summary(m_rich_int)


# ------------------------------------------------------------------------------
# 8.1 Model diagnostics
# ------------------------------------------------------------------------------

sim_rich_int <- DHARMa::simulateResiduals(
  m_rich_int
)

plot(sim_rich_int)

DHARMa::testDispersion(
  sim_rich_int
)

DHARMa::testZeroInflation(
  sim_rich_int
)


# ------------------------------------------------------------------------------
# 8.2 Test trophic-group interactions
# ------------------------------------------------------------------------------

car::Anova(
  m_rich_int,
  type = 3
)


# ==============================================================================
# 9. EXTRACT TROPHIC-GROUP-SPECIFIC ENVIRONMENTAL TRENDS
# ==============================================================================

extract_trends <- function(model, var, label) {
  
  out <- summary(
    emmeans::emtrends(
      model,
      ~ trophic_group,
      var = var
    ),
    infer = c(TRUE, TRUE)
  ) %>%
    as.data.frame()
  
  trend_col <- paste0(
    var,
    ".trend"
  )
  
  out %>%
    transmute(
      group = trophic_group,
      term = label,
      estimate = .data[[trend_col]],
      std.error = SE,
      conf.low = asymp.LCL,
      conf.high = asymp.UCL,
      p.value = p.value
    )
}


coef_rich_int <- bind_rows(
  
  extract_trends(
    m_rich_int,
    "loc_pc1_z",
    "Local habitat quality"
  ),
  
  extract_trends(
    m_rich_int,
    "lan_pc1_z",
    "Urban density"
  )
)

coef_rich_int


# ------------------------------------------------------------------------------
# 9.1 Direct test of difference in urban-density slopes
# ------------------------------------------------------------------------------

urban_trend_contrast <- emmeans::emtrends(
  m_rich_int,
  pairwise ~ trophic_group,
  var = "lan_pc1_z"
)

urban_trend_contrast

summary(
  urban_trend_contrast$contrasts,
  infer = c(TRUE, TRUE)
)


# ==============================================================================
# 10. PREDICTED URBAN-DENSITY RESPONSES BY TROPHIC GROUP
#     Supplementary Figure S7
# ==============================================================================

pred_urban <- ggeffects::ggpredict(
  m_rich_int,
  terms = c(
    "lan_pc1_z [all]",
    "trophic_group",
    "garden_type"
  ),
  type = "fixed",
  bias_correction = TRUE
) %>%
  as.data.frame() %>%
  rename(
    lan_pc1_z = x,
    richness_pred = predicted,
    trophic_group = group,
    garden_type = facet
  )


# Relabel garden type for plotting
df_rich_long_plot <- df_rich_long %>%
  mutate(
    garden_type = factor(
      garden_type,
      levels = c(
        "allotment",
        "private"
      ),
      labels = c(
        "Allotment",
        "Private"
      )
    )
  )


pred_urban_plot <- pred_urban %>%
  mutate(
    trophic_group = factor(
      trophic_group,
      levels = c(
        "Primary consumers",
        "Predators"
      )
    ),
    garden_type = factor(
      garden_type,
      levels = c(
        "allotment",
        "private"
      ),
      labels = c(
        "Allotment",
        "Private"
      )
    )
  )


plot_pred_urban <- ggplot() +
  
  geom_point(
    data = df_rich_long_plot,
    aes(
      x = lan_pc1_z,
      y = richness,
      colour = trophic_group
    ),
    alpha = 0.45,
    size = 3
  ) +
  
  geom_ribbon(
    data = pred_urban_plot,
    aes(
      x = lan_pc1_z,
      ymin = conf.low,
      ymax = conf.high,
      fill = trophic_group
    ),
    alpha = 0.18,
    colour = NA
  ) +
  
  geom_line(
    data = pred_urban_plot,
    aes(
      x = lan_pc1_z,
      y = richness_pred,
      colour = trophic_group
    ),
    linewidth = 1.3
  ) +
  
  facet_wrap(
    ~ garden_type
  ) +
  
  scale_colour_manual(
    values = c(
      "Primary consumers" = "#6c9a8b",
      "Predators" = "#db2763"
    )
  ) +
  
  scale_fill_manual(
    values = c(
      "Primary consumers" = "#6c9a8b",
      "Predators" = "#db2763"
    )
  ) +
  
  labs(
    x = "Urban density",
    y = "Predicted genus richness",
    colour = NULL,
    fill = NULL
  ) +
  
  theme_bw(
    base_size = 13
  ) +
  
  theme(
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(
      size = 11
    ),
    axis.text = element_text(
      colour = "black"
    ),
    axis.title = element_text(
      colour = "black"
    ),
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    strip.background = element_rect(
      fill = "grey90",
      colour = "black"
    )
  )


plot_pred_urban

ggsave(
  filename = "output/figures/Figure_S5.svg",
  plot = plot_pred_urban,
  width = 8,
  height = 4.5,
  units = "in",
  device = "svg"
)
# ==============================================================================
# 11. SUPPLEMENTARY TABLE S4
# ==============================================================================

model_r2 <- bind_rows(
  glance(m_cons_std) %>% mutate(metric = "Primary consumers"),
  glance(m_pred_std) %>% mutate(metric = "Predators"),
  glance(m_deg) %>% mutate(metric = "Degree skewness"),
  glance(m_mtl) %>% mutate(metric = "Mean trophic level"),
  glance(m_gen) %>% mutate(metric = "Residual generality"),
  glance(m_omn) %>% mutate(metric = "Omnivory"),
  glance(m_nodf) %>% mutate(metric = "Nestedness"),
  glance(m_mod) %>% mutate(metric = "Modularity")
) %>%
  select(metric, r.squared, adj.r.squared)

table_s4 <- coef_supp %>%
  mutate(
    conf.low = estimate - 1.96 * std.error,
    conf.high = estimate + 1.96 * std.error
  ) %>%
  left_join(model_r2, by = "metric")

table_s4_display <- table_s4 %>%
  mutate(
    `Estimate [95% CI]` = sprintf(
      "%.2f [%.2f, %.2f]",
      estimate,
      conf.low,
      conf.high
    ),
    `t` = sprintf("%.2f", statistic),
    `P` = ifelse(
      p.value < 0.001,
      "<0.001",
      sprintf("%.3f", p.value)
    ),
    `Adjusted R²` = sprintf("%.2f", adj.r.squared)
  ) %>%
  select(
    Response = metric,
    Predictor = predictor,
    `Estimate [95% CI]`,
    `t`,
    `P`,
    `Adjusted R²`
  )

table_s4_display

ft <- flextable(table_s4_display) %>%
  autofit()

ft

save_as_docx(
  "Table S4" = ft,
  path = "output/tables/Table_S4.docx"
)


# ==============================================================================
# 12. SENSITIVITY OF RICHNESS MODELS TO ERROR DISTRIBUTION
#     Supplementary Table S7
# ==============================================================================

# Gaussian models are already fitted above:
# m_cons_std
# m_pred_std
#
# These use standardised richness as the response.
# Poisson and negative-binomial models must instead use the raw counts.


# ------------------------------------------------------------------------------
# 12.1 Fit alternative count models
# ------------------------------------------------------------------------------

# Primary consumers
m_cons_pois <- glm(
  prim_cons_rich ~ loc_pc1 + lan_pc1 + log_area + garden_type,
  family = poisson(link = "log"),
  data = df
)

m_cons_nb <- MASS::glm.nb(
  prim_cons_rich ~ loc_pc1 + lan_pc1 + log_area + garden_type,
  data = df
)

# Predators
m_pred_pois <- glm(
  pred_rich ~ loc_pc1 + lan_pc1 + log_area + garden_type,
  family = poisson(link = "log"),
  data = df
)

m_pred_nb <- MASS::glm.nb(
  pred_rich ~ loc_pc1 + lan_pc1 + log_area + garden_type,
  data = df
)


# ------------------------------------------------------------------------------
# 12.2 Dispersion diagnostics
# ------------------------------------------------------------------------------

DHARMa::simulateResiduals(m_cons_pois) |>
  DHARMa::testDispersion()

DHARMa::simulateResiduals(m_cons_nb) |>
  DHARMa::testDispersion()

DHARMa::simulateResiduals(m_pred_pois) |>
  DHARMa::testDispersion()

DHARMa::simulateResiduals(m_pred_nb) |>
  DHARMa::testDispersion()


# ------------------------------------------------------------------------------
# 12.3 Generate predictions
#
# Count-model predictions are converted to the same standardised richness scale
# used by the Gaussian models so that the fitted relationships can be compared.
# ------------------------------------------------------------------------------

make_sensitivity_predictions <- function(
    gauss_model,
    pois_model,
    nb_model,
    response_raw,
    predictor,
    response_name) {
  
  response_mean <- mean(response_raw, na.rm = TRUE)
  response_sd   <- sd(response_raw, na.rm = TRUE)
  
  # Gaussian
  pred_gauss <- ggpredict(
    gauss_model,
    terms = paste0(predictor, " [all]")
  ) %>%
    as.data.frame() %>%
    transmute(
      x = x,
      predicted = predicted,
      conf.low = conf.low,
      conf.high = conf.high,
      distribution = "Gaussian"
    )
  
  # Poisson
  pred_pois <- ggpredict(
    pois_model,
    terms = paste0(predictor, " [all]")
  ) %>%
    as.data.frame() %>%
    transmute(
      x = x,
      predicted = (predicted - response_mean) / response_sd,
      conf.low = (conf.low - response_mean) / response_sd,
      conf.high = (conf.high - response_mean) / response_sd,
      distribution = "Poisson"
    )
  
  # Negative binomial
  pred_nb <- ggpredict(
    nb_model,
    terms = paste0(predictor, " [all]")
  ) %>%
    as.data.frame() %>%
    transmute(
      x = x,
      predicted = (predicted - response_mean) / response_sd,
      conf.low = (conf.low - response_mean) / response_sd,
      conf.high = (conf.high - response_mean) / response_sd,
      distribution = "Negative binomial"
    )
  
  bind_rows(
    pred_gauss,
    pred_pois,
    pred_nb
  ) %>%
    mutate(
      response = response_name,
      predictor = recode(
        predictor,
        "loc_pc1" = "Local habitat quality",
        "lan_pc1" = "Urban density"
      )
    )
}


# ------------------------------------------------------------------------------
# 12.4 Predictions for both richness responses and focal gradients
# ------------------------------------------------------------------------------

sens_pred <- bind_rows(
  
  make_sensitivity_predictions(
    m_cons_std,
    m_cons_pois,
    m_cons_nb,
    df$prim_cons_rich,
    "loc_pc1",
    "Primary consumers"
  ),
  
  make_sensitivity_predictions(
    m_cons_std,
    m_cons_pois,
    m_cons_nb,
    df$prim_cons_rich,
    "lan_pc1",
    "Primary consumers"
  ),
  
  make_sensitivity_predictions(
    m_pred_std,
    m_pred_pois,
    m_pred_nb,
    df$pred_rich,
    "loc_pc1",
    "Predators"
  ),
  
  make_sensitivity_predictions(
    m_pred_std,
    m_pred_pois,
    m_pred_nb,
    df$pred_rich,
    "lan_pc1",
    "Predators"
  )
)

sens_pred$distribution <- factor(
  sens_pred$distribution,
  levels = c(
    "Gaussian",
    "Poisson",
    "Negative binomial"
  )
)


# ------------------------------------------------------------------------------
# 12.5 Supplementary sensitivity figure
# ------------------------------------------------------------------------------

plot_rich_sensitivity <- ggplot(
  sens_pred,
  aes(
    x = x,
    y = predicted,
    colour = distribution,
    fill = distribution
  )
) +
  geom_ribbon(
    aes(
      ymin = conf.low,
      ymax = conf.high
    ),
    alpha = 0.10,
    colour = NA
  ) +
  geom_line(
    linewidth = 1.2
  ) +
  facet_grid(
    response ~ predictor,
    scales = "free_x"
  ) +
  labs(
    x = NULL,
    y = "Predicted standardised richness",
    colour = "Error distribution",
    fill = "Error distribution"
  ) +
  theme_bw(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    legend.position = "bottom",
    axis.text = element_text(colour = "black"),
    strip.text = element_text(face = "bold")
  )

plot_rich_sensitivity # this is super hard to read, we just use table I think

# ==============================================================================
# 13. SUPPLEMENTARY TABLE S7: RICHNESS MODEL SENSITIVITY
# ==============================================================================

extract_sensitivity <- function(model, response_name, distribution_name) {
  
  broom::tidy(model) %>%
    filter(term != "(Intercept)") %>%
    mutate(
      response = response_name,
      distribution = distribution_name,
      conf.low = estimate - 1.96 * std.error,
      conf.high = estimate + 1.96 * std.error
    )
}


sens_table <- bind_rows(
  
  # Primary consumers
  extract_sensitivity(
    m_cons_std,
    "Primary consumers",
    "Gaussian"
  ),
  extract_sensitivity(
    m_cons_pois,
    "Primary consumers",
    "Poisson"
  ),
  extract_sensitivity(
    m_cons_nb,
    "Primary consumers",
    "Negative binomial"
  ),
  
  # Predators
  extract_sensitivity(
    m_pred_std,
    "Predators",
    "Gaussian"
  ),
  extract_sensitivity(
    m_pred_pois,
    "Predators",
    "Poisson"
  ),
  extract_sensitivity(
    m_pred_nb,
    "Predators",
    "Negative binomial"
  )
) %>%
  mutate(
    predictor = recode(
      term,
      "loc_pc1" = "Local habitat quality",
      "lan_pc1" = "Urban density",
      "log_area" = "Garden area",
      "garden_typeprivate" = "Garden type (private)"
    ),
    
    `Estimate [95% CI]` = sprintf(
      "%.3f [%.3f, %.3f]",
      estimate,
      conf.low,
      conf.high
    ),
    
    P = case_when(
      p.value < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", p.value)
    )
  ) %>%
  select(
    Response = response,
    Predictor = predictor,
    Distribution = distribution,
    `Estimate [95% CI]`,
    P
  )

sens_table_long <- sens_table %>%
  mutate(
    Response = factor(
      Response,
      levels = c(
        "Primary consumers",
        "Predators"
      )
    ),
    Predictor = factor(
      Predictor,
      levels = c(
        "Local habitat quality",
        "Urban density",
        "Garden area",
        "Garden type (private)"
      )
    ),
    Distribution = factor(
      Distribution,
      levels = c(
        "Gaussian",
        "Poisson",
        "Negative binomial"
      )
    )
  ) %>%
  arrange(
    Response,
    Predictor,
    Distribution
  )

sens_table_long

table_sens_display <- sens_table_long %>%
  select(
    Response,
    Predictor,
    Distribution,
    `Estimate [95% CI]`,
    P
  )

ft_sens <- flextable(table_sens_display) %>%
  merge_v(j = c("Response", "Predictor")) %>%
  valign(
    j = c("Response", "Predictor"),
    valign = "top"
  ) %>%
  align(
    j = c("Estimate [95% CI]", "P"),
    align = "center"
  ) %>%
  autofit()

ft_sens

save_as_docx(
  "Table S7" = ft_sens,
  path = "output/tables/Table_S7.docx"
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
#   [1] spdep_1.4-3      sf_1.1-3         spData_2.3.5     nlme_3.1-171     flextable_0.10.5
# [6] ggeffects_2.3.2  emmeans_2.0.5    ggplot2_4.0.4    broom_1.0.13     tidyr_1.3.2     
# [11] dplyr_1.2.1     
# 
# loaded via a namespace (and not attached):
#   [1] RColorBrewer_1.1-3      rstudioapi_0.19.0       DHARMa_0.5.1           
# [4] wk_0.9.5                datawizard_1.5.0        magrittr_2.0.5         
# [7] TH.data_1.1-5           estimability_2.0.0      farver_2.1.2           
# [10] nloptr_2.2.1            rmarkdown_2.32          ragg_1.5.2             
# [13] vctrs_0.7.3             minqa_1.2.8             askpass_1.2.1          
# [16] forcats_1.0.1           htmltools_0.5.9         haven_2.5.5            
# [19] s2_1.1.13               Formula_1.2-6           KernSmooth_2.23-27     
# [22] plyr_1.8.9              sandwich_3.1-3          zoo_1.9-1              
# [25] TMB_1.9.25              uuid_1.2-2              igraph_2.3.4           
# [28] mime_0.13               lifecycle_1.0.5         iterators_1.0.14       
# [31] pkgconfig_2.0.3         gap_1.15.3              Matrix_1.7-6           
# [34] R6_2.6.1                fastmap_1.2.0           rbibutils_2.4.1        
# [37] shiny_1.15.0            digest_0.6.39           numDeriv_2016.8-1.1    
# [40] patchwork_1.3.2         textshaping_1.1.0       qgam_2.0.0             
# [43] labeling_0.4.3          abind_1.4-8             mgcv_1.9-4             
# [46] compiler_4.6.2          proxy_0.4-29            fontquiver_0.2.1       
# [49] withr_3.0.3             doParallel_1.0.17       S7_1.0.0               
# [52] backports_1.5.1         carData_3.0-6           DBI_1.4.0              
# [55] performance_0.20.0      MASS_7.3-66             gratia_0.12.1          
# [58] openssl_2.6.0           classInt_0.4-11         tools_4.6.2            
# [61] units_1.0-1             otel_0.3.0              zip_3.0.2              
# [64] httpuv_1.6.17           glue_1.8.1              promises_1.5.0         
# [67] grid_4.6.2              generics_0.1.4          glmmTMB_1.1.15.2       
# [70] gtable_0.3.6            class_7.3-24            hms_1.1.4              
# [73] data.table_1.18.6.1     sp_2.2-4                xml2_1.6.0             
# [76] car_3.1-5               utf8_1.2.6              foreach_1.5.2          
# [79] pillar_1.11.1           stringr_1.6.0           later_1.4.8            
# [82] splines_4.6.2           lattice_0.23-1          survival_3.8-12        
# [85] deldir_2.0-4            tidyselect_1.2.1        fontLiberation_0.1.0   
# [88] knitr_1.52              RTMB_2.0                fontBitstreamVera_0.1.1
# [91] reformulas_0.4.4        stats4_4.6.2            xfun_0.62              
# [94] stringi_1.8.9           boot_1.3-32             evaluate_1.0.5         
# [97] codetools_0.2-20        officer_0.7.9           gdtools_0.6.0          
# [100] tibble_3.3.1            cli_3.6.6               xtable_1.8-8           
# [103] systemfonts_1.3.4       Rdpack_2.6.6            Rcpp_1.1.2             
# [106] coda_0.19-4.1           parallel_4.6.2          mvnfast_0.2.8          
# [109] gap.datasets_0.0.6      lme4_2.1-0              mvtnorm_1.5-0          
# [112] scales_1.4.0            e1071_1.7-17            insight_1.7.0          
# [115] purrr_1.2.2             rlang_1.3.0             multcomp_1.4-32 