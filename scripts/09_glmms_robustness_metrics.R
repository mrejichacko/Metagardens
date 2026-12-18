################################################################################
# Urban densification reduces food-web robustness despite partial gains through
# local habitat improvements
#
# Robustness models
# Random extinction vs urban-sensitivity extinction (k = 22)
# Author: Merin Reji Chacko
# Last update: 17.12.2026
################################################################################

rm(list = ls())
gc()

library(data.table)
library(dplyr)
library(tidyr)
library(glmmTMB)
library(broom.mixed)
library(DHARMa)
library(ggplot2)
library(forcats)
library(stringr)
library(patchwork)
library(flextable)
library(purrr)
library(spdep)

# ==============================================================================
# 1. LOAD DATA
# ==============================================================================

df <- readRDS("data/modelling_df.rds")

df_keep <- df %>%
  select(
    site,
    lan_pc1,
    loc_pc1,
    garden_type,
    garden_area,
    ends_with("_z"),
    starts_with("prop_"),
    ends_with("_rich")
  ) %>%
  distinct(site, .keep_all = TRUE)

rob_rand <- fread("output/results/robustness_random.csv")
rob_sens <- fread("output/results/robustness_sens_k22.csv")


# ==============================================================================
# 2. PREPARE GARDEN-LEVEL ROBUSTNESS DATA
# ==============================================================================

prep_rob <- function(rob_df, scenario_name) {
  
  rob_df %>%
    rename(site = garden) %>%
    mutate(scenario = scenario_name) %>%
    filter(site != 9)
}

rob_all <- bind_rows(
  prep_rob(rob_rand, "random"),
  prep_rob(rob_sens, "sensitivity")
) %>%
  mutate(
    scenario = factor(
      scenario,
      levels = c("random", "sensitivity")
    )
  ) %>%
  group_by(site, scenario) %>%
  summarise(
    Rcoef = mean(Rcoef, na.rm = TRUE),
    R50_animals = mean(R50_animals, na.rm = TRUE),
    Rcoef_sd = sd(Rcoef, na.rm = TRUE),
    R50_sd = sd(R50_animals, na.rm = TRUE),
    n_rep = n(),
    .groups = "drop"
  ) %>%
  left_join(df_keep, by = "site")

rm(rob_rand, rob_sens)
gc()


# ==============================================================================
# 3. CORRELATION BETWEEN Rcoef AND R50
#    Supplementary FIGURE S8
# ==============================================================================

cor_results <- rob_all %>%
  group_by(scenario) %>%
  group_modify(~ {
    
    dat <- drop_na(.x, Rcoef, R50_animals)
    
    test <- cor.test(
      dat$Rcoef,
      dat$R50_animals,
      method = "spearman",
      exact = FALSE
    )
    
    tibble(
      n = nrow(dat),
      rho = unname(test$estimate),
      p = test$p.value
    )
  })

cor_results


# Correlations by garden type
cor_results_garden <- rob_all %>%
  group_by(scenario, garden_type) %>%
  group_modify(~ {
    
    dat <- drop_na(.x, Rcoef, R50_animals)
    
    test <- cor.test(
      dat$Rcoef,
      dat$R50_animals,
      method = "spearman",
      exact = FALSE
    )
    
    tibble(
      n = nrow(dat),
      rho = unname(test$estimate),
      p = test$p.value
    )
  })

cor_results_garden


# Supplementary Figure S6
plot_labels <- cor_results %>%
  ungroup() %>%
  arrange(scenario) %>%
  mutate(
    label = sprintf(
      "\u03c1 = %.2f, p %s",
      rho,
      ifelse(
        p < 0.001,
        "< 0.001",
        paste0("= ", sprintf("%.3f", p))
      )
    ),
    x = min(rob_all$Rcoef, na.rm = TRUE),
    y = c(
      max(rob_all$R50_animals, na.rm = TRUE),
      max(rob_all$R50_animals, na.rm = TRUE) - 0.004
    )
  )

ggplot(
  rob_all,
  aes(
    x = Rcoef,
    y = R50_animals,
    colour = scenario,
    fill = scenario
  )
) +
  geom_point(alpha = 0.65, size = 4) +
  scale_colour_manual(
    values = c(
      random = "#495057",
      sensitivity = "#F2929C"
    ),
    labels = c(
      random = "Random removal",
      sensitivity = "Sensitivity based"
    )
  ) +
  scale_fill_manual(
    values = c(
      random = "#adb5bd",
      sensitivity = "#f8c7cc"
    ),
    labels = c(
      random = "Random removal",
      sensitivity = "Sensitivity based"
    )
  ) +
  geom_text(
    data = plot_labels,
    aes(
      x = x,
      y = y,
      label = label,
      colour = scenario
    ),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1,
    size = 6,
    show.legend = FALSE
  ) +
  labs(
    x = expression(R[coef]),
    y = expression(R[50]~"(animals)"),
    colour = "Scenario",
    fill = "Scenario"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 14, colour = "black")
  )


# ------------------------------------------------------------------------------
# Paired bootstrap comparison of correlations
# ------------------------------------------------------------------------------

set.seed(501)

boot_dat <- rob_all %>%
  select(site, scenario, Rcoef, R50_animals) %>%
  filter(complete.cases(Rcoef, R50_animals)) %>%
  pivot_wider(
    names_from = scenario,
    values_from = c(Rcoef, R50_animals)
  )

n_boot <- 10000

boot_results <- map_dfr(
  seq_len(n_boot),
  function(i) {
    
    sampled <- boot_dat %>%
      slice_sample(n = nrow(boot_dat), replace = TRUE)
    
    rho_random <- cor(
      sampled$Rcoef_random,
      sampled$R50_animals_random,
      method = "spearman",
      use = "complete.obs"
    )
    
    rho_sensitivity <- cor(
      sampled$Rcoef_sensitivity,
      sampled$R50_animals_sensitivity,
      method = "spearman",
      use = "complete.obs"
    )
    
    tibble(
      rho_random = rho_random,
      rho_sensitivity = rho_sensitivity,
      difference = rho_random - rho_sensitivity
    )
  }
)

observed_cor_difference <- boot_dat %>%
  summarise(
    rho_random = cor(
      Rcoef_random,
      R50_animals_random,
      method = "spearman"
    ),
    rho_sensitivity = cor(
      Rcoef_sensitivity,
      R50_animals_sensitivity,
      method = "spearman"
    ),
    difference = rho_random - rho_sensitivity
  )

boot_cor_summary <- boot_results %>%
  summarise(
    boot_mean = mean(difference, na.rm = TRUE),
    conf_low = quantile(difference, 0.025, na.rm = TRUE),
    conf_high = quantile(difference, 0.975, na.rm = TRUE),
    proportion_above_zero = mean(difference > 0, na.rm = TRUE)
  )

observed_cor_difference
boot_cor_summary

# ==============================================================================
# 4. PREPARE VARIABLES FOR BETA MODELS
# ==============================================================================

rob_all <- rob_all %>%
  mutate(
    lan_pc1 = scale(lan_pc1)[, 1],
    loc_pc1 = scale(loc_pc1)[, 1],
    log_area = scale(log(garden_area))[, 1]
  )

# Rescale R50 for beta regression
rob_all$R50_scaled <- rob_all$R50_animals / 0.5

n <- nrow(rob_all)

rob_all$R50_beta <- (
  rob_all$R50_scaled * (n - 1) + 0.5
) / n


# ==============================================================================
# 5. FIT ROBUSTNESS MODELS
# ==============================================================================

# ------------------------------------------------------------------------------
# Rcoef
# ------------------------------------------------------------------------------

m_final_rcoef_random <- glmmTMB(
  Rcoef ~ lan_pc1 * loc_pc1 + garden_type + log_area,
  data = subset(rob_all, scenario == "random"),
  family = beta_family()
)

m_final_rcoef_sensitivity <- glmmTMB(
  Rcoef ~ lan_pc1 * loc_pc1 + garden_type + log_area,
  data = subset(rob_all, scenario == "sensitivity"),
  family = beta_family()
)


# ------------------------------------------------------------------------------
# R50
# ------------------------------------------------------------------------------

m_final_r50_random <- glmmTMB(
  R50_beta ~ lan_pc1 * loc_pc1 + garden_type + log_area,
  data = subset(rob_all, scenario == "random"),
  family = beta_family()
)

m_final_r50_sensitivity <- glmmTMB(
  R50_beta ~ lan_pc1 * loc_pc1 + garden_type + log_area,
  data = subset(rob_all, scenario == "sensitivity"),
  family = beta_family()
)

summary(m_final_rcoef_random)
summary(m_final_rcoef_sensitivity)
summary(m_final_r50_random)
summary(m_final_r50_sensitivity)


# ==============================================================================
# 6. MODEL DIAGNOSTICS
# ==============================================================================

res_rcoef_random <- simulateResiduals(
  m_final_rcoef_random,
  n = 10000
)

plot(res_rcoef_random)
testUniformity(res_rcoef_random)
testDispersion(res_rcoef_random)
testOutliers(res_rcoef_random)


res_rcoef_sensitivity <- simulateResiduals(
  m_final_rcoef_sensitivity,
  n = 10000
)

plot(res_rcoef_sensitivity)
m_final_rcoef_sensitivity$sdr$pdHess
testUniformity(res_rcoef_sensitivity)
testDispersion(res_rcoef_sensitivity)
testOutliers(res_rcoef_sensitivity)

plotResiduals(
  res_rcoef_sensitivity,
  rob_all$lan_pc1[rob_all$scenario == "sensitivity"]
)

plotResiduals(
  res_rcoef_sensitivity,
  rob_all$loc_pc1[rob_all$scenario == "sensitivity"]
)

plotResiduals(
  res_rcoef_sensitivity,
  rob_all$log_area[rob_all$scenario == "sensitivity"]
)

testQuantiles(res_rcoef_sensitivity)


res_r50_random <- simulateResiduals(
  m_final_r50_random,
  n = 10000
)

plot(res_r50_random)
testUniformity(res_r50_random)
testDispersion(res_r50_random)
testOutliers(res_r50_random)


res_r50_sensitivity <- simulateResiduals(
  m_final_r50_sensitivity,
  n = 10000
)

plot(res_r50_sensitivity)
testUniformity(res_r50_sensitivity)
testDispersion(res_r50_sensitivity)
testOutliers(res_r50_sensitivity)


# ==============================================================================
# 7. SUPPLEMENTARY FIGURE S9
#    Full model coefficients
# ==============================================================================

coef_df <- bind_rows(
  tidy(m_final_rcoef_random, effects = "fixed") %>%
    mutate(model = "Rcoef_random"),
  
  tidy(m_final_r50_random, effects = "fixed") %>%
    mutate(model = "R50_random"),
  
  tidy(m_final_rcoef_sensitivity, effects = "fixed") %>%
    mutate(model = "Rcoef_sensitivity"),
  
  tidy(m_final_r50_sensitivity, effects = "fixed") %>%
    mutate(model = "R50_sensitivity")
) %>%
  filter(term != "(Intercept)") %>%
  mutate(
    term = fct_recode(
      term,
      "Urban density" = "lan_pc1",
      "Local habitat quality" = "loc_pc1",
      "Garden type: private" = "garden_typeprivate",
      "Garden area" = "log_area",
      "Urban density:Local habitat quality" = "lan_pc1:loc_pc1"
    ),
    
    sig_category = case_when(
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
    
    metric = case_when(
      str_detect(model, "Rcoef") ~ "Robustness coefficient",
      str_detect(model, "R50") ~ "R50 threshold"
    ),
    
    simulation = case_when(
      str_detect(model, "random") ~ "Random",
      str_detect(model, "sensitivity") ~ "Sensitivity"
    )
  )

coef_df$term <- factor(
  coef_df$term,
  levels = rev(c(
    "Urban density",
    "Local habitat quality",
    "Garden type: private",
    "Garden area",
    "Urban density:Local habitat quality"
  ))
)

coef_df$simulation <- factor(
  coef_df$simulation,
  levels = c("Random", "Sensitivity")
)

coef_df$metric <- factor(
  coef_df$metric,
  levels = c(
    "Robustness coefficient",
    "R50 threshold"
  )
)

pos <- position_dodge(width = 0.6)

make_forest_grouped <- function(df) {
  
  ggplot(
    df,
    aes(
      x = estimate,
      y = term,
      colour = simulation
    )
  ) +
    geom_vline(
      xintercept = 0,
      colour = "#b56576",
      linetype = "dashed",
      linewidth = 1
    ) +
    geom_errorbarh(
      aes(
        xmin = estimate - 1.96 * std.error,
        xmax = estimate + 1.96 * std.error
      ),
      height = 0,
      linewidth = 1,
      position = pos
    ) +
    geom_point(
      aes(
        fill = simulation,
        shape = sig_category
      ),
      size = 3.5,
      stroke = 0.6,
      position = pos
    ) +
    geom_text(
      aes(label = sig_symbol),
      position = pos,
      hjust = -0.2,
      vjust = 0.3,
      size = 4,
      show.legend = FALSE
    ) +
    scale_colour_manual(
      values = c(
        "Random" = "#495057",
        "Sensitivity" = "#F2929C"
      )
    ) +
    scale_fill_manual(
      values = c(
        "Random" = "#495057",
        "Sensitivity" = "#F2929C"
      )
    ) +
    scale_shape_manual(
      values = c(
        "significant" = 21,
        "trend" = 22,
        "ns" = 1
      )
    ) +
    labs(
      x = "Estimate (±95% CI)",
      y = NULL,
      title = unique(df$metric),
      colour = "Simulation",
      fill = "Simulation",
      shape = "Significance"
    ) +
    theme_bw(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      axis.text = element_text(colour = "black"),
      plot.margin = margin(10, 20, 10, 10)
    )
}

p_rcoef <- coef_df %>%
  filter(metric == "Robustness coefficient") %>%
  make_forest_grouped()

p_r50 <- coef_df %>%
  filter(metric == "R50 threshold") %>%
  make_forest_grouped()

plot_s9 <- p_rcoef + p_r50

plot_s9


# ==============================================================================
# 8. FIGURE 3
#    Partial effects of urban density and local habitat quality
# ==============================================================================


# Model list
rob_models <- list(
  Rcoef_random = m_final_rcoef_random,
  Rcoef_sensitivity = m_final_rcoef_sensitivity,
  R50_random = m_final_r50_random,
  R50_sensitivity = m_final_r50_sensitivity
)

# Calculate model-level pseudo-R²
model_fit <- purrr::imap_dfr(
  rob_models,
  function(m, nm) {
    
    y <- model.response(model.frame(m))
    eta <- predict(m, type = "link")
    
    tibble(
      model = nm,
      pseudo_r2 = cor(qlogis(y), eta)^2
    )
  }
)

# Extract and format statistics for Figure 3
figure3_stats <- coef_df %>%
  filter(term %in% c(
    "Urban density",
    "Local habitat quality"
  )) %>%
  left_join(model_fit, by = "model") %>%
  mutate(
    scenario = if_else(
      grepl("sensitivity", model),
      "sensitivity",
      "random"
    ),
    label = paste0(
      "β = ", sprintf("%.2f", estimate),
      ", ",
      if_else(
        p.value < 0.001,
        "p < 0.001",
        paste0("p = ", sprintf("%.3f", p.value))
      ),
      ", R² = ", sprintf("%.2f", pseudo_r2)
    ),
    vjust = if_else(
      scenario == "random", 1.2, 2.6
    )
  )

add_stats <- function(p, metric_name, predictor_name) {
  
  dat <- figure3_stats %>%
    filter(
      metric == metric_name,
      term == predictor_name
    )
  
  p +
    geom_text(
      data = dat,
      aes(
        x = -Inf,
        y = Inf,
        label = label,
        colour = scenario,
        vjust = vjust
      ),
      inherit.aes = FALSE,
      hjust = -0.05,
      size = 4,
      show.legend = FALSE
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0.05, 0.20))
    )
}

# Inverse transformation from beta scale to original R50 scale
inv_r50_transform <- function(x_beta, n) {
  0.5 * ((x_beta * n - 0.5) / (n - 1))
}

n_obs <- nrow(rob_all)


# ------------------------------------------------------------------------------
# Rcoef ~ urban density
# ------------------------------------------------------------------------------

newdat_rcoef_random <- expand.grid(
  lan_pc1 = seq(
    min(rob_all$lan_pc1),
    max(rob_all$lan_pc1),
    length.out = 200
  ),
  scenario = "random",
  loc_pc1 = mean(rob_all$loc_pc1, na.rm = TRUE),
  garden_type = "private",
  log_area = mean(rob_all$log_area, na.rm = TRUE)
)

newdat_rcoef_sensitivity <- expand.grid(
  lan_pc1 = seq(
    min(rob_all$lan_pc1),
    max(rob_all$lan_pc1),
    length.out = 200
  ),
  scenario = "sensitivity",
  loc_pc1 = mean(rob_all$loc_pc1, na.rm = TRUE),
  garden_type = "private",
  log_area = mean(rob_all$log_area, na.rm = TRUE)
)

pred_link_random <- predict(
  m_final_rcoef_random,
  newdata = newdat_rcoef_random,
  se.fit = TRUE
)

pred_link_sensitivity <- predict(
  m_final_rcoef_sensitivity,
  newdata = newdat_rcoef_sensitivity,
  se.fit = TRUE
)

newdat_rcoef_random$fit <- boot::inv.logit(pred_link_random$fit)
newdat_rcoef_random$lwr <- boot::inv.logit(
  pred_link_random$fit - 1.96 * pred_link_random$se.fit
)
newdat_rcoef_random$upr <- boot::inv.logit(
  pred_link_random$fit + 1.96 * pred_link_random$se.fit
)

newdat_rcoef_sensitivity$fit <- boot::inv.logit(pred_link_sensitivity$fit)
newdat_rcoef_sensitivity$lwr <- boot::inv.logit(
  pred_link_sensitivity$fit - 1.96 * pred_link_sensitivity$se.fit
)
newdat_rcoef_sensitivity$upr <- boot::inv.logit(
  pred_link_sensitivity$fit + 1.96 * pred_link_sensitivity$se.fit
)

rcoef_lan <- ggplot() +
  geom_point(
    data = rob_all,
    aes(
      x = lan_pc1,
      y = Rcoef,
      colour = scenario
    ),
    alpha = 0.5,
    size = 4
  ) +
  geom_ribbon(
    data = newdat_rcoef_sensitivity,
    aes(
      x = lan_pc1,
      ymin = lwr,
      ymax = upr,
      fill = scenario
    ),
    alpha = 0.9
  ) +
  geom_line(
    data = newdat_rcoef_sensitivity,
    aes(
      x = lan_pc1,
      y = fit,
      colour = scenario
    ),
    linewidth = 1.4
  ) +
  geom_ribbon(
    data = newdat_rcoef_random,
    aes(
      x = lan_pc1,
      ymin = lwr,
      ymax = upr,
      fill = scenario
    ),
    alpha = 0.9
  ) +
  geom_line(
    data = newdat_rcoef_random,
    aes(
      x = lan_pc1,
      y = fit,
      colour = scenario
    ),
    linewidth = 1.4
  ) +
  scale_colour_manual(
    values = c(
      "random" = "#495057",
      "sensitivity" = "#F2929C"
    )
  ) +
  scale_fill_manual(
    values = c(
      "random" = "#adb5bd",
      "sensitivity" = "#f8c7cc"
    )
  ) +
  labs(
    x = "Urban density",
    y = "Robustness coefficient"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 14, colour = "black")
  )


# ------------------------------------------------------------------------------
# Rcoef ~ local habitat quality
# ------------------------------------------------------------------------------

newdat_rcoef_loc_random <- expand.grid(
  loc_pc1 = seq(
    min(rob_all$loc_pc1),
    max(rob_all$loc_pc1),
    length.out = 200
  ),
  scenario = "random",
  lan_pc1 = mean(rob_all$lan_pc1, na.rm = TRUE),
  garden_type = "private",
  log_area = mean(rob_all$log_area, na.rm = TRUE)
)

newdat_rcoef_loc_sensitivity <- expand.grid(
  loc_pc1 = seq(
    min(rob_all$loc_pc1),
    max(rob_all$loc_pc1),
    length.out = 200
  ),
  scenario = "sensitivity",
  lan_pc1 = mean(rob_all$lan_pc1, na.rm = TRUE),
  garden_type = "private",
  log_area = mean(rob_all$log_area, na.rm = TRUE)
)

pred_link_rcoef_loc_random <- predict(
  m_final_rcoef_random,
  newdata = newdat_rcoef_loc_random,
  se.fit = TRUE
)

pred_link_rcoef_loc_sensitivity <- predict(
  m_final_rcoef_sensitivity,
  newdata = newdat_rcoef_loc_sensitivity,
  se.fit = TRUE
)

newdat_rcoef_loc_random$fit <- boot::inv.logit(pred_link_rcoef_loc_random$fit)
newdat_rcoef_loc_random$lwr <- boot::inv.logit(
  pred_link_rcoef_loc_random$fit - 1.96 * pred_link_rcoef_loc_random$se.fit
)
newdat_rcoef_loc_random$upr <- boot::inv.logit(
  pred_link_rcoef_loc_random$fit + 1.96 * pred_link_rcoef_loc_random$se.fit
)

newdat_rcoef_loc_sensitivity$fit <- boot::inv.logit(
  pred_link_rcoef_loc_sensitivity$fit
)
newdat_rcoef_loc_sensitivity$lwr <- boot::inv.logit(
  pred_link_rcoef_loc_sensitivity$fit -
    1.96 * pred_link_rcoef_loc_sensitivity$se.fit
)
newdat_rcoef_loc_sensitivity$upr <- boot::inv.logit(
  pred_link_rcoef_loc_sensitivity$fit +
    1.96 * pred_link_rcoef_loc_sensitivity$se.fit
)

rcoef_loc <- ggplot() +
  geom_point(
    data = rob_all,
    aes(
      x = loc_pc1,
      y = Rcoef,
      colour = scenario
    ),
    alpha = 0.5,
    size = 4
  ) +
  geom_ribbon(
    data = newdat_rcoef_loc_random,
    aes(
      x = loc_pc1,
      ymin = lwr,
      ymax = upr,
      fill = scenario
    ),
    alpha = 0.9
  ) +
  geom_line(
    data = newdat_rcoef_loc_random,
    aes(
      x = loc_pc1,
      y = fit,
      colour = scenario
    ),
    linewidth = 1.4,
    linetype = "dashed"
  ) +
  geom_ribbon(
    data = newdat_rcoef_loc_sensitivity,
    aes(
      x = loc_pc1,
      ymin = lwr,
      ymax = upr,
      fill = scenario
    ),
    alpha = 0.9
  ) +
  geom_line(
    data = newdat_rcoef_loc_sensitivity,
    aes(
      x = loc_pc1,
      y = fit,
      colour = scenario
    ),
    linewidth = 1.4,
    linetype = "dashed"
  ) +
  scale_colour_manual(
    values = c(
      "random" = "#495057",
      "sensitivity" = "#F2929C"
    )
  ) +
  scale_fill_manual(
    values = c(
      "random" = "#adb5bd",
      "sensitivity" = "#f8c7cc"
    )
  ) +
  labs(
    x = "Local habitat quality",
    y = "Robustness coefficient"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 14, colour = "black")
  )


# ------------------------------------------------------------------------------
# R50 ~ urban density
# ------------------------------------------------------------------------------

newdat_r50_lan_random <- expand.grid(
  lan_pc1 = seq(
    min(rob_all$lan_pc1, na.rm = TRUE),
    max(rob_all$lan_pc1, na.rm = TRUE),
    length.out = 200
  ),
  scenario = "random",
  loc_pc1 = mean(rob_all$loc_pc1, na.rm = TRUE),
  garden_type = "private",
  log_area = mean(rob_all$log_area, na.rm = TRUE)
)

newdat_r50_lan_sensitivity <- expand.grid(
  lan_pc1 = seq(
    min(rob_all$lan_pc1, na.rm = TRUE),
    max(rob_all$lan_pc1, na.rm = TRUE),
    length.out = 200
  ),
  scenario = "sensitivity",
  loc_pc1 = mean(rob_all$loc_pc1, na.rm = TRUE),
  garden_type = "private",
  log_area = mean(rob_all$log_area, na.rm = TRUE)
)

pred_link_r50_random <- predict(
  m_final_r50_random,
  newdata = newdat_r50_lan_random,
  type = "link",
  se.fit = TRUE
)

pred_link_r50_sensitivity <- predict(
  m_final_r50_sensitivity,
  newdata = newdat_r50_lan_sensitivity,
  type = "link",
  se.fit = TRUE
)

newdat_r50_lan_random <- newdat_r50_lan_random %>%
  mutate(
    fit_beta = plogis(pred_link_r50_random$fit),
    lwr_beta = plogis(
      pred_link_r50_random$fit -
        1.96 * pred_link_r50_random$se.fit
    ),
    upr_beta = plogis(
      pred_link_r50_random$fit +
        1.96 * pred_link_r50_random$se.fit
    ),
    fit = inv_r50_transform(fit_beta, n_obs),
    lwr = inv_r50_transform(lwr_beta, n_obs),
    upr = inv_r50_transform(upr_beta, n_obs)
  )

newdat_r50_lan_sensitivity <- newdat_r50_lan_sensitivity %>%
  mutate(
    fit_beta = plogis(pred_link_r50_sensitivity$fit),
    lwr_beta = plogis(
      pred_link_r50_sensitivity$fit -
        1.96 * pred_link_r50_sensitivity$se.fit
    ),
    upr_beta = plogis(
      pred_link_r50_sensitivity$fit +
        1.96 * pred_link_r50_sensitivity$se.fit
    ),
    fit = inv_r50_transform(fit_beta, n_obs),
    lwr = inv_r50_transform(lwr_beta, n_obs),
    upr = inv_r50_transform(upr_beta, n_obs)
  )

r50_lan <- ggplot() +
  geom_point(
    data = rob_all,
    aes(
      x = lan_pc1,
      y = R50_animals,
      colour = scenario
    ),
    alpha = 0.5,
    size = 4
  ) +
  geom_ribbon(
    data = newdat_r50_lan_random,
    aes(
      x = lan_pc1,
      ymin = lwr,
      ymax = upr,
      fill = scenario
    ),
    alpha = 0.7
  ) +
  geom_ribbon(
    data = newdat_r50_lan_sensitivity,
    aes(
      x = lan_pc1,
      ymin = lwr,
      ymax = upr,
      fill = scenario
    ),
    alpha = 0.6
  ) +
  geom_line(
    data = newdat_r50_lan_random,
    aes(
      x = lan_pc1,
      y = fit,
      colour = scenario
    ),
    linewidth = 1.4
  ) +
  geom_line(
    data = newdat_r50_lan_sensitivity,
    aes(
      x = lan_pc1,
      y = fit,
      colour = scenario
    ),
    linetype = "dashed",
    linewidth = 1.4
  ) +
  scale_colour_manual(
    values = c(
      "random" = "#495057",
      "sensitivity" = "#F2929C"
    )
  ) +
  scale_fill_manual(
    values = c(
      "random" = "#adb5bd",
      "sensitivity" = "#f8c7cc"
    )
  ) +
  labs(
    x = "Urban density",
    y = "R50"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 14, colour = "black")
  )


# ------------------------------------------------------------------------------
# R50 ~ local habitat quality
# ------------------------------------------------------------------------------

newdat_r50_loc_random <- expand.grid(
  loc_pc1 = seq(
    min(rob_all$loc_pc1, na.rm = TRUE),
    max(rob_all$loc_pc1, na.rm = TRUE),
    length.out = 200
  ),
  scenario = "random",
  lan_pc1 = mean(rob_all$lan_pc1, na.rm = TRUE),
  garden_type = "private",
  log_area = mean(rob_all$log_area, na.rm = TRUE)
)

newdat_r50_loc_sensitivity <- expand.grid(
  loc_pc1 = seq(
    min(rob_all$loc_pc1, na.rm = TRUE),
    max(rob_all$loc_pc1, na.rm = TRUE),
    length.out = 200
  ),
  scenario = "sensitivity",
  lan_pc1 = mean(rob_all$lan_pc1, na.rm = TRUE),
  garden_type = "private",
  log_area = mean(rob_all$log_area, na.rm = TRUE)
)

pred_link_r50_loc_random <- predict(
  m_final_r50_random,
  newdata = newdat_r50_loc_random,
  type = "link",
  se.fit = TRUE
)

pred_link_r50_loc_sensitivity <- predict(
  m_final_r50_sensitivity,
  newdata = newdat_r50_loc_sensitivity,
  type = "link",
  se.fit = TRUE
)

newdat_r50_loc_random <- newdat_r50_loc_random %>%
  mutate(
    fit_beta = plogis(pred_link_r50_loc_random$fit),
    lwr_beta = plogis(
      pred_link_r50_loc_random$fit -
        1.96 * pred_link_r50_loc_random$se.fit
    ),
    upr_beta = plogis(
      pred_link_r50_loc_random$fit +
        1.96 * pred_link_r50_loc_random$se.fit
    ),
    fit = inv_r50_transform(fit_beta, n_obs),
    lwr = inv_r50_transform(lwr_beta, n_obs),
    upr = inv_r50_transform(upr_beta, n_obs)
  )

newdat_r50_loc_sensitivity <- newdat_r50_loc_sensitivity %>%
  mutate(
    fit_beta = plogis(pred_link_r50_loc_sensitivity$fit),
    lwr_beta = plogis(
      pred_link_r50_loc_sensitivity$fit -
        1.96 * pred_link_r50_loc_sensitivity$se.fit
    ),
    upr_beta = plogis(
      pred_link_r50_loc_sensitivity$fit +
        1.96 * pred_link_r50_loc_sensitivity$se.fit
    ),
    fit = inv_r50_transform(fit_beta, n_obs),
    lwr = inv_r50_transform(lwr_beta, n_obs),
    upr = inv_r50_transform(upr_beta, n_obs)
  )

r50_loc <- ggplot() +
  geom_point(
    data = rob_all,
    aes(
      x = loc_pc1,
      y = R50_animals,
      colour = scenario
    ),
    alpha = 0.5,
    size = 4
  ) +
  geom_ribbon(
    data = newdat_r50_loc_random,
    aes(
      x = loc_pc1,
      ymin = lwr,
      ymax = upr,
      fill = scenario
    ),
    alpha = 0.8
  ) +
  geom_line(
    data = newdat_r50_loc_random,
    aes(
      x = loc_pc1,
      y = fit,
      colour = scenario
    ),
    linewidth = 1.4,
    linetype = "dashed"
  ) +
  geom_ribbon(
    data = newdat_r50_loc_sensitivity,
    aes(
      x = loc_pc1,
      ymin = lwr,
      ymax = upr,
      fill = scenario
    ),
    alpha = 0.7
  ) +
  geom_line(
    data = newdat_r50_loc_sensitivity,
    aes(
      x = loc_pc1,
      y = fit,
      colour = scenario
    ),
    linewidth = 1.4
  ) +
  scale_colour_manual(
    values = c(
      "random" = "#495057",
      "sensitivity" = "#F2929C"
    )
  ) +
  scale_fill_manual(
    values = c(
      "random" = "#adb5bd",
      "sensitivity" = "#f8c7cc"
    )
  ) +
  labs(
    x = "Local habitat quality",
    y = "R50"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 14, colour = "black")
  )


plot_figure3 <- (
  rcoef_lan + rcoef_loc
) / (
  r50_lan + r50_loc
) +
  plot_annotation(tag_levels = "A")

plot_figure3 <- (
  add_stats(
    rcoef_lan, "Robustness coefficient", "Urban density"
  ) +
    add_stats(
      rcoef_loc, "Robustness coefficient", "Local habitat quality"
    )
) / (
  add_stats(
    r50_lan, "R50 threshold", "Urban density"
  ) +
    add_stats(
      r50_loc, "R50 threshold", "Local habitat quality"
    )
) +
  plot_annotation(tag_levels = "A")

#it would look better without all the lines

plot_figure3 <- plot_figure3 &
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

plot_figure3


# ==============================================================================
# 9. SUPPLEMENTARY TABLE S5
# ==============================================================================

table_s5 <- bind_rows(
  tidy(m_final_rcoef_random, effects = "fixed") %>%
    mutate(
      response = "Rcoef",
      scenario = "Random"
    ),
  
  tidy(m_final_rcoef_sensitivity, effects = "fixed") %>%
    mutate(
      response = "Rcoef",
      scenario = "Urban sensitivity"
    ),
  
  tidy(m_final_r50_random, effects = "fixed") %>%
    mutate(
      response = "R50",
      scenario = "Random"
    ),
  
  tidy(m_final_r50_sensitivity, effects = "fixed") %>%
    mutate(
      response = "R50",
      scenario = "Urban sensitivity"
    )
) %>%
  filter(term != "(Intercept)") %>%
  mutate(
    predictor = recode(
      term,
      "lan_pc1" = "Urban density",
      "loc_pc1" = "Local habitat quality",
      "garden_typeprivate" = "Garden type (private)",
      "log_area" = "Garden area (log)",
      "lan_pc1:loc_pc1" = "Urban density × Local habitat quality"
    ),
    
    conf.low = estimate - 1.96 * std.error,
    conf.high = estimate + 1.96 * std.error,
    
    `Estimate [95% CI]` = sprintf(
      "%.2f [%.2f, %.2f]",
      estimate,
      conf.low,
      conf.high
    ),
    
    `z` = sprintf("%.2f", statistic),
    
    `P` = ifelse(
      p.value < 0.001,
      "<0.001",
      sprintf("%.3f", p.value)
    )
  ) %>%
  select(
    Response = response,
    Scenario = scenario,
    Predictor = predictor,
    `Estimate [95% CI]`,
    z,
    P
  )

table_s5 <- table_s5 %>%
  mutate(
    Predictor = factor(
      Predictor,
      levels = c(
        "Urban density",
        "Local habitat quality",
        "Garden type (private)",
        "Garden area (log)",
        "Urban density × Local habitat quality"
      )
    ),
    Response = factor(
      Response,
      levels = c("Rcoef", "R50")
    ),
    Scenario = factor(
      Scenario,
      levels = c("Random", "Urban sensitivity")
    )
  ) %>%
  arrange(
    Response,
    Scenario,
    Predictor
  )

table_s5

ft_s5 <- flextable(table_s5) %>%
  merge_v(j = c("Response", "Scenario")) %>%
  valign(
    j = c("Response", "Scenario"),
    valign = "top"
  ) %>%
  autofit()

ft_s5

save_as_docx(
  "Table S5" = ft_s5,
  path = "output/tables/Table_S5.docx"
)

# ==============================================================================
# 10. SPATIAL SENSITIVITY ANALYSIS
# ==============================================================================

# ------------------------------------------------------------------------------
# 10.1 Load spatial coordinates
# ------------------------------------------------------------------------------

# NOTE!!! THIS WILL NOT WORK! (The actual co-ordinates cannot be shared publicly)
coord <- read.csv("../BetterGardens/data/Data_from_R_MRC/for_christian/better_gardens_sites.csv")

coord <- coord[, c("site", "X", "Y")]

rob_spatial <- rob_all %>%
  left_join(coord, by = "site") %>%
  mutate(
    pos = glmmTMB::numFactor(X, Y),
    spatial_group = factor(1)
  )

rob_spatial_random <- rob_spatial %>%
  filter(scenario == "random")

rob_spatial_sensitivity <- rob_spatial %>%
  filter(scenario == "sensitivity")


# ------------------------------------------------------------------------------
# 10.2 Store original models and residuals
# ------------------------------------------------------------------------------

rob_models <- list(
  Rcoef_random = m_final_rcoef_random,
  Rcoef_sensitivity = m_final_rcoef_sensitivity,
  R50_random = m_final_r50_random,
  R50_sensitivity = m_final_r50_sensitivity
)

rob_residuals <- list(
  Rcoef_random = res_rcoef_random,
  Rcoef_sensitivity = res_rcoef_sensitivity,
  R50_random = res_r50_random,
  R50_sensitivity = res_r50_sensitivity
)

rob_data <- list(
  Rcoef_random = rob_spatial_random,
  Rcoef_sensitivity = rob_spatial_sensitivity,
  R50_random = rob_spatial_random,
  R50_sensitivity = rob_spatial_sensitivity
)

# Confirm that each scenario has one row per garden and matches model data.
for (nm in names(rob_models)) {
  dat <- rob_data[[nm]]
  mf <- model.frame(rob_models[[nm]])
  stopifnot(
    nrow(dat) == nobs(rob_models[[nm]]),
    length(rob_residuals[[nm]]$scaledResiduals) == nrow(dat),
    !anyDuplicated(dat$site),
    !anyDuplicated(dat[, c("X", "Y")])
  )
  for (v in intersect(names(mf), names(dat))) {
    stopifnot(isTRUE(all.equal(mf[[v]], dat[[v]], check.attributes = FALSE)))
  }
}

# ------------------------------------------------------------------------------
# 10.3 Test residual spatial autocorrelation
# ------------------------------------------------------------------------------

rob_moran_sensitivity <- data.frame()

for (nm in names(rob_models)) {
  
  coords <- as.matrix(rob_data[[nm]][, c("X", "Y")])
  res <- rob_residuals[[nm]]$scaledResiduals
  
  for (k in c(4, 6, 8, 10)) {
    
    nb <- knn2nb(
      knearneigh(coords, k = k),
      sym = TRUE
    )
    
    lw <- nb2listw(nb, style = "W")
    
    test <- moran.test(
      res,
      listw = lw,
      alternative = "two.sided"
    )
    
    rob_moran_sensitivity <- bind_rows(
      rob_moran_sensitivity,
      data.frame(
        model = nm,
        k = k,
        moran_I = unname(test$estimate[1]),
        expected_I = unname(test$estimate[2]),
        p_value = test$p.value
      )
    )
  }
}

rob_moran_sensitivity

rob_moran_sensitivity %>%
  select(model, k, p_value) %>%
  pivot_wider(
    names_from = k,
    values_from = p_value,
    names_prefix = "k_"
  )


# ------------------------------------------------------------------------------
# 10.4 Fit spatial beta regression models
# ------------------------------------------------------------------------------

# Rcoef: random extinction (fixed precision; see Section 10.5)
# The unconstrained fit approached negligible conditional beta variance.
# Precision = 1000 is a representative sensitivity value, not an MLE.

m_spatial_rcoef_random <- glmmTMB(
  Rcoef ~ lan_pc1 * loc_pc1 + garden_type + log_area +
    exp(pos + 0 | spatial_group),
  data = rob_spatial_random,
  family = beta_family(link = "logit"),
  start = list(
    betadisp = log(1000),
    theta = c(log(0.1), log(300))
  ),
  map = list(
    betadisp = factor(NA)
  )
)

# Rcoef: sensitivity-based extinction

m_spatial_rcoef_sensitivity <- glmmTMB(
  Rcoef ~ lan_pc1 * loc_pc1 + garden_type + log_area +
    exp(pos + 0 | spatial_group),
  data = rob_spatial_sensitivity,
  family = beta_family(link = "logit"),
  start = list(
    theta = c(log(0.1), log(600))
  )
)


# R50: random extinction

m_spatial_r50_random <- glmmTMB(
  R50_beta ~ lan_pc1 * loc_pc1 + garden_type + log_area +
    exp(pos + 0 | spatial_group),
  data = rob_spatial_random,
  family = beta_family(link = "logit"),
  start = list(
    theta = c(log(0.1), log(600))
  )
)


# R50: sensitivity-based extinction

m_spatial_r50_sensitivity <- glmmTMB(
  R50_beta ~ lan_pc1 * loc_pc1 + garden_type + log_area +
    exp(pos + 0 | spatial_group),
  data = rob_spatial_sensitivity,
  family = beta_family(link = "logit"),
  start = list(
    theta = c(log(0.1), log(600))
  )
)


# ------------------------------------------------------------------------------
# 10.5 Precision sensitivity: random Rcoef
# ------------------------------------------------------------------------------

precision_values <- c(
  100, 200, 318, 500, 1000, 2000,
  5000, 10000, 100000, 1000000
)

precision_models <- list()
precision_comparison <- data.frame()

for (phi in precision_values) {
  
  if (phi == 1000) {
    m <- m_spatial_rcoef_random
  } else {
    m <- glmmTMB(
      Rcoef ~ lan_pc1 * loc_pc1 + garden_type + log_area +
        exp(pos + 0 | spatial_group),
      data = rob_spatial_random,
      family = beta_family(link = "logit"),
      start = list(
        betadisp = log(phi),
        theta = c(log(0.1), log(300))
      ),
      map = list(
        betadisp = factor(NA)
      )
    )
    
  }
  
  precision_models[[as.character(phi)]] <- m
  
  theta <- m$fit$par[names(m$fit$par) == "theta"]
  
  precision_comparison <- bind_rows(
    precision_comparison,
    data.frame(
      precision = phi,
      logLik = as.numeric(logLik(m)),
      convergence = m$fit$convergence,
      pdHess = m$sdr$pdHess,
      spatial_SD = exp(unname(theta[1])),
      range_m = exp(unname(theta[2])),
      urban_density = unname(fixef(m)$cond["lan_pc1"]),
      local_quality = unname(fixef(m)$cond["loc_pc1"]),
      interaction = unname(fixef(m)$cond["lan_pc1:loc_pc1"])
    )
  )
}

precision_comparison

plot_precision_likelihood <- ggplot(
  precision_comparison %>%
    filter(convergence == 0, pdHess),
  aes(x = precision, y = logLik)
) +
  geom_line() +
  geom_point(size = 3) +
  scale_x_log10() +
  labs(
    x = "Fixed beta precision",
    y = "Log-likelihood"
  ) +
  theme_bw()


precision_coefs <- data.frame()

for (nm in names(precision_models)) {
  
  m <- precision_models[[nm]]
  
  if (
    m$fit$convergence == 0 &&
    isTRUE(m$sdr$pdHess)
  ) {
    
    precision_coefs <- bind_rows(
      precision_coefs,
      broom.mixed::tidy(
        m,
        effects = "fixed",
        component = "cond",
        conf.int = TRUE
      ) %>%
        mutate(precision = as.numeric(nm))
    )
  }
}

precision_coefs <- precision_coefs %>%
  filter(term != "(Intercept)")

# Compare P-values across precision values
precision_pvalues <- precision_coefs %>%
  select(precision, term, p.value) %>%
  pivot_wider(
    names_from = term,
    values_from = p.value
  )

# Compare standard errors
precision_se <- precision_coefs %>%
  select(precision, term, std.error) %>%
  pivot_wider(
    names_from = term,
    values_from = std.error
  )

plot_precision_coefs <- ggplot(
  precision_coefs,
  aes(x = precision, y = estimate)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +
  geom_line() +
  geom_pointrange(
    aes(ymin = conf.low, ymax = conf.high)
  ) +
  scale_x_log10() +
  facet_wrap(~ term, scales = "free_y") +
  labs(
    x = "Fixed beta precision",
    y = "Coefficient estimate (95% CI)"
  ) +
  theme_bw()

precision_pvalues
precision_se
plot_precision_likelihood
plot_precision_coefs

# ------------------------------------------------------------------------------
# 10.6 Store spatial models and compare model fit
# ------------------------------------------------------------------------------

rob_models_spatial <- list(
  Rcoef_random = m_spatial_rcoef_random,
  Rcoef_sensitivity = m_spatial_rcoef_sensitivity,
  R50_random = m_spatial_r50_random,
  R50_sensitivity = m_spatial_r50_sensitivity
)

rob_spatial_comparison <- data.frame()

for (nm in names(rob_models)) {
  
  m_original <- rob_models[[nm]]
  m_spatial <- rob_models_spatial[[nm]]
  
  theta <- m_spatial$fit$par[
    names(m_spatial$fit$par) == "theta"
  ]
  
  valid_fit <- (
    m_spatial$fit$convergence == 0 &&
      isTRUE(m_spatial$sdr$pdHess) &&
      is.finite(AIC(m_spatial))
  )
  
  rob_spatial_comparison <- bind_rows(
    rob_spatial_comparison,
    data.frame(
      model = nm,
      
      convergence_original = m_original$fit$convergence,
      convergence_spatial = m_spatial$fit$convergence,
      
      pdHess_original = m_original$sdr$pdHess,
      pdHess_spatial = m_spatial$sdr$pdHess,
      
      valid_fit = valid_fit,
      precision_fixed = nm == "Rcoef_random",
      
      AIC_nonspatial = AIC(m_original),
      AIC_spatial = ifelse(valid_fit, AIC(m_spatial), NA_real_),
      
      # Omit ordinary delta AIC for the data-informed fixed precision fit.
      delta_AIC = ifelse(
        valid_fit && nm != "Rcoef_random",
        AIC(m_original) - AIC(m_spatial),
        NA_real_
      ),
      
      precision_nonspatial = sigma(m_original),
      precision_spatial = sigma(m_spatial),
      
      spatial_SD = exp(unname(theta[1])),
      range_m = exp(unname(theta[2]))
    )
  )
}

rob_spatial_comparison


# ------------------------------------------------------------------------------
# 10.7 DHARMa diagnostics for spatial models
# ------------------------------------------------------------------------------

rob_residuals_spatial <- list()

rob_moran_after <- data.frame(
  model = character(),
  k = integer(),
  moran_I = numeric(),
  p_value = numeric()
)

rob_diagnostics_spatial <- data.frame()

for (nm in names(rob_models_spatial)) {
  
  m <- rob_models_spatial[[nm]]
  
  if (
    m$fit$convergence != 0 ||
    !isTRUE(m$sdr$pdHess) ||
    !is.finite(AIC(m))
  ) {
    
    message("Skipping unsuccessful spatial model: ", nm)
    next
  }
  
  # Account for fitted spatial covariance in DHARMa residuals
  res <- simulateResiduals(
    m,
    n = 10000,
    rotation = "estimated",
    seed = 123
  )
  
  rob_residuals_spatial[[nm]] <- res
  
  message("Diagnostics: ", nm)
  
  plot(res)
  
  rob_diagnostics_spatial <- bind_rows(
    rob_diagnostics_spatial,
    data.frame(
      model = nm,
      p_uniformity = testUniformity(res, plot = FALSE)$p.value,
      p_dispersion = testDispersion(res, plot = FALSE)$p.value,
      p_outliers = testOutliers(res, plot = FALSE)$p.value
    )
  )
  
  coords <- as.matrix(rob_data[[nm]][, c("X", "Y")])
  
  for (k in c(4, 6, 8, 10)) {
    
    nb <- knn2nb(
      knearneigh(coords, k = k),
      sym = TRUE
    )
    
    lw <- nb2listw(nb, style = "W")
    
    test <- moran.test(
      res$scaledResiduals,
      listw = lw,
      alternative = "two.sided"
    )
    
    rob_moran_after <- bind_rows(
      rob_moran_after,
      data.frame(
        model = nm,
        k = k,
        moran_I = unname(test$estimate[1]),
        p_value = test$p.value
      )
    )
  }
}

rob_diagnostics_spatial
rob_moran_after


# Add Moran's I for k = 4 to model comparison table

rob_spatial_comparison <- rob_spatial_comparison %>%
  left_join(
    rob_moran_sensitivity %>%
      filter(k == 4) %>%
      transmute(
        model,
        moran_before = moran_I,
        p_before = p_value
      ),
    by = "model"
  ) %>%
  left_join(
    rob_moran_after %>%
      filter(k == 4) %>%
      transmute(
        model,
        moran_after = moran_I,
        p_after = p_value
      ),
    by = "model"
  )

rob_spatial_comparison


# ------------------------------------------------------------------------------
# 10.8 Compare coefficient estimates
# ------------------------------------------------------------------------------

rob_spatial_coefs <- data.frame()

for (nm in names(rob_models)) {
  
  # Always retain original model coefficients
  rob_spatial_coefs <- bind_rows(
    rob_spatial_coefs,
    broom.mixed::tidy(
      rob_models[[nm]],
      effects = "fixed",
      component = "cond",
      conf.int = TRUE
    ) %>%
      mutate(
        model = nm,
        model_type = "Non-spatial"
      )
  )
  
  # Only extract spatial coefficients from successful fits
  m <- rob_models_spatial[[nm]]
  
  if (
    m$fit$convergence == 0 &&
    isTRUE(m$sdr$pdHess) &&
    is.finite(AIC(m))
  ) {
    
    rob_spatial_coefs <- bind_rows(
      rob_spatial_coefs,
      broom.mixed::tidy(
        m,
        effects = "fixed",
        component = "cond",
        conf.int = TRUE
      ) %>%
        mutate(
          model = nm,
          model_type = "Spatial"
        )
    )
  }
}

rob_spatial_coefs <- rob_spatial_coefs %>%
  filter(term != "(Intercept)") %>%
  mutate(
    model_type = factor(
      model_type,
      levels = c("Non-spatial", "Spatial")
    )
  )

rob_spatial_effect_comparison <- rob_spatial_coefs %>%
  select(
    model,
    term,
    model_type,
    estimate,
    std.error,
    p.value
  ) %>%
  pivot_wider(
    names_from = model_type,
    values_from = c(estimate, std.error, p.value),
    names_sep = "_",
    names_expand = TRUE
  ) %>%
  mutate(
    direction_changed =
      sign(`estimate_Non-spatial`) != sign(estimate_Spatial),
    
    significance_changed =
      (`p.value_Non-spatial` < 0.05) !=
      (p.value_Spatial < 0.05)
  )

rob_spatial_effect_comparison

# Changes in any coefficient
rob_spatial_effect_comparison %>%
  filter(direction_changed | significance_changed)

# ------------------------------------------------------------------------------
# 10.9 FIGURE S14 Spatial sensitivity figure
# ------------------------------------------------------------------------------

plot_rob_spatial <- rob_spatial_coefs %>%
  mutate(
    predictor = recode(
      term,
      "lan_pc1" = "Urban density",
      "loc_pc1" = "Local habitat quality",
      "garden_typeprivate" = "Garden type (private)",
      "log_area" = "Garden area",
      "lan_pc1:loc_pc1" =
        "Urban density × Local habitat quality"
    ),
    
    predictor = factor(
      predictor,
      levels = rev(c(
        "Urban density",
        "Local habitat quality",
        "Urban density × Local habitat quality",
        "Garden area",
        "Garden type (private)"
      ))
    ),
    
    metric = ifelse(
      grepl("Rcoef", model),
      "Robustness coefficient",
      "R50 threshold"
    ),
    
    metric = factor(
      metric,
      levels = c(
        "Robustness coefficient",
        "R50 threshold"
      )
    ),
    
    scenario = ifelse(
      grepl("random", model),
      "Random",
      "Urban sensitivity"
    ),
    
    scenario = factor(
      scenario,
      levels = c("Random", "Urban sensitivity")
    )
  ) %>%
  ggplot(
    aes(
      x = predictor,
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
  facet_grid(metric ~ scenario) +
  scale_colour_manual(
    values = c(
      "Non-spatial" = "#14213d",
      "Spatial" = "#fca311"
    )
  ) +
  labs(
    x = NULL,
    y = "Coefficient estimates and 95% CI (logit scale)",
    colour = NULL,
    caption = "Random Rcoef spatial fit: beta precision fixed at 1,000; intervals conditional on precision."
  ) +
  theme_bw(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    legend.position = "bottom",
    axis.text = element_text(colour = "black"),
    strip.text = element_text(face = "bold")
  )

plot_rob_spatial


# ------------------------------------------------------------------------------
# 10.10 Summary of results
# ------------------------------------------------------------------------------

precision_comparison
precision_pvalues
precision_se

rob_moran_sensitivity
rob_spatial_comparison
rob_diagnostics_spatial

rob_spatial_effect_comparison %>%
  filter(direction_changed | significance_changed)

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
#   [1] spdep_1.4-3         sf_1.1-3            spData_2.3.5        purrr_1.2.2        
# [5] flextable_0.10.5    patchwork_1.3.2     stringr_1.6.0       forcats_1.0.1      
# [9] ggplot2_4.0.4       DHARMa_0.5.1        broom.mixed_0.2.9.7 glmmTMB_1.1.15.2   
# [13] tidyr_1.3.2         dplyr_1.2.1         data.table_1.18.6.1
# 
# loaded via a namespace (and not attached):
#   [1] Rdpack_2.6.6            DBI_1.4.0               deldir_2.0-4           
# [4] s2_1.1.13               sandwich_3.1-3          rlang_1.3.0            
# [7] magrittr_2.0.5          multcomp_1.4-32         furrr_0.4.0            
# [10] otel_0.3.0              e1071_1.7-17            compiler_4.6.2         
# [13] mgcv_1.9-4              systemfonts_1.3.4       vctrs_0.7.3            
# [16] pkgconfig_2.0.3         wk_0.9.5                fastmap_1.2.0          
# [19] gratia_0.12.1           backports_1.5.1         rmarkdown_2.32         
# [22] nloptr_2.2.1            ragg_1.5.2              xfun_0.62              
# [25] uuid_1.2-2              broom_1.0.13            RTMB_2.0               
# [28] parallel_4.6.2          R6_2.6.1                stringi_1.8.9          
# [31] RColorBrewer_1.1-3      parallelly_1.50.0       car_3.1-5              
# [34] boot_1.3-32             numDeriv_2016.8-1.1     estimability_2.0.0     
# [37] Rcpp_1.1.2              knitr_1.52              zoo_1.9-1              
# [40] mvnfast_0.2.8           Matrix_1.7-6            splines_4.6.2          
# [43] tidyselect_1.2.1        rstudioapi_0.19.0       abind_1.4-8            
# [46] TMB_1.9.25              codetools_0.2-20        listenv_1.1.0          
# [49] lattice_0.23-1          tibble_3.3.1            withr_3.0.3            
# [52] S7_1.0.0                askpass_1.2.1           coda_0.19-4.1          
# [55] evaluate_1.0.5          future_1.83.0           survival_3.8-12        
# [58] units_1.0-1             proxy_0.4-29            zip_3.0.2              
# [61] xml2_1.6.0              pillar_1.11.1           carData_3.0-6          
# [64] KernSmooth_2.23-27      reformulas_0.4.4        generics_0.1.4         
# [67] sp_2.2-4                scales_1.4.0            minqa_1.2.8            
# [70] globals_0.20.0          xtable_1.8-8            class_7.3-24           
# [73] glue_1.8.1              gdtools_0.6.0           emmeans_2.0.5          
# [76] tools_4.6.2             lme4_2.1-0              mvtnorm_1.5-0          
# [79] grid_4.6.2              rbibutils_2.4.1         nlme_3.1-171           
# [82] Formula_1.2-6           cli_3.6.6               textshaping_1.1.0      
# [85] officer_0.7.9           fontBitstreamVera_0.1.1 gtable_0.3.6           
# [88] digest_0.6.39           fontquiver_0.2.1        classInt_0.4-11        
# [91] TH.data_1.1-5           farver_2.1.2            htmltools_0.5.9        
# [94] lifecycle_1.0.5         fontLiberation_0.1.0    openssl_2.6.0          
# [97] MASS_7.3-66