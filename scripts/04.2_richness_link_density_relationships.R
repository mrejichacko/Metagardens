################################################################################
# Urban densification reduces food-web robustness despite partial gains through
# local habitat improvements
#
# Supplementary checking of network size dependencies and z-scores (Fig S4)
# Author: Merin Reji Chacko
# Last update: 17.12.2026
################################################################################

rm(list = ls())
gc()

library(ggplot2)
library(dplyr)
library(tidyr)

# ==============================================================================
# 1. LOAD AND PREPARE DATA
# ==============================================================================

df <- readRDS("data/modelling_df.rds")

# Calculate connectance and reshape network metrics
plot_df <- df %>%
  mutate(
    connectance = links / richness^2
  ) %>%
  pivot_longer(
    cols = c(nestedness, modularity, degree_skewness),
    names_to = "metric",
    values_to = "observed"
  ) %>%
  mutate(
    z_score = case_when(
      metric == "nestedness" ~ nestedness_z,
      metric == "modularity" ~ modularity_z,
      metric == "degree_skewness" ~ ds_z
    )
  ) %>%
  filter(
    is.finite(observed),
    is.finite(z_score),
    is.finite(richness),
    richness > 0
  ) %>%
  pivot_longer(
    cols = c(observed, z_score),
    names_to = "response",
    values_to = "value"
  ) %>%
  mutate(
    response = factor(
      response,
      levels = c("observed", "z_score"),
      labels = c("Empirical", "Z-score")
    ),
    metric = factor(
      metric,
      levels = c("nestedness", "modularity", "degree_skewness"),
      labels = c("Nestedness", "Modularity", "Degree skewness")
    )
  )


# ==============================================================================
# 2. SPEARMAN RANK CORRELATIONS
# ==============================================================================

get_stats <- function(data, predictor) {
  
  data %>%
    filter(
      is.finite(.data[[predictor]]),
      .data[[predictor]] > 0,
      is.finite(value)
    ) %>%
    group_by(metric, response) %>%
    group_modify(~ {
      
      test <- cor.test(
        .x[[predictor]],
        .x$value,
        method = "spearman",
        exact = FALSE
      )
      
      tibble(
        n = nrow(.x),
        rho = unname(test$estimate),
        p = test$p.value
      )
    }) %>%
    ungroup() %>%
    mutate(
      predictor = predictor,
      label = paste0(
        "ρ = ", sprintf("%.2f", rho),
        "\n", if_else(
          p < 0.001,
          "p < 0.001",
          paste0("p = ", sprintf("%.3f", p))
        )
      )
    )
}

# Calculate correlations
stats_nodes <- get_stats(plot_df, "richness")
stats_links <- get_stats(plot_df, "links")
stats_connectance <- get_stats(plot_df, "connectance")


# ==============================================================================
# 3. PLOTTING FUNCTION
# ==============================================================================

plot_diagnostics <- function(data, predictor, stats, xlab) {
  
  data %>%
    filter(
      is.finite(.data[[predictor]]),
      .data[[predictor]] > 0,
      is.finite(value)
    ) %>%
    ggplot(aes(x = .data[[predictor]], y = value)) +
    geom_point(
      alpha = 0.6,
      size = 2
    ) +
    geom_smooth(
      method = "loess",
      formula = y ~ x,
      colour = "steelblue",
      se = FALSE
    ) +
    geom_text(
      data = stats,
      aes(x = -Inf, y = Inf, label = label),
      inherit.aes = FALSE,
      hjust = -0.1,
      vjust = 1.2,
      size = 3.5
    ) +
    facet_wrap(
      ~metric + response,
      scales = "free_y",
      ncol = 2
    ) +
    labs(
      x = xlab,
      y = NULL
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0.05, 0.15))
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold")
    )
}


# ==============================================================================
# 4. NODE RICHNESS
# ==============================================================================

p_nodes <- plot_diagnostics(
  plot_df,
  "richness",
  stats_nodes,
  "Node richness"
)

p_nodes


# ==============================================================================
# 5. LINK RICHNESS
# ==============================================================================

p_links <- plot_diagnostics(
  plot_df,
  "links",
  stats_links,
  "Link richness"
)

p_links


# ==============================================================================
# 6. CONNECTANCE
# ==============================================================================

p_connectance <- plot_diagnostics(
  plot_df,
  "connectance",
  stats_connectance,
  "Connectance"
)

p_connectance


# ==============================================================================
# 7. COMPARE EMPIRICAL AND STANDARDISED METRICS
# ==============================================================================

stats_all <- bind_rows(
  stats_nodes,
  stats_links,
  stats_connectance
) %>%
  mutate(
    predictor = factor(
      predictor,
      levels = c("richness", "links", "connectance"),
      labels = c("Node richness", "Link richness", "Connectance")
    )
  )

comparison <- stats_all %>%
  select(metric, predictor, response, rho, p, n) %>%
  pivot_wider(
    names_from = response,
    values_from = c(rho, p, n),
    names_sep = "_"
  ) %>%
  mutate(
    delta_abs_rho = abs(`rho_Z-score`) - abs(rho_Empirical),
    standardisation = case_when(
      delta_abs_rho < 0 ~ "Reduced association",
      delta_abs_rho > 0 ~ "Increased association",
      TRUE ~ "Unchanged"
    )
  ) %>%
  arrange(metric, predictor)

print(comparison, width = Inf)


# ==============================================================================
# 8. SUPPLEMENTARY FIGURE S4 VISUALISE CHANGES IN CORRELATION STRENGTH
# ==============================================================================
p_comparison <- stats_all %>%
  mutate(
    label = paste0(
      sprintf("%.2f", rho),
      "\n",
      if_else(
        p < 0.001,
        "p < 0.001",
        paste0("p = ", sprintf("%.3f", p))
      )
    )
  ) %>%
  ggplot(
    aes(
      x = predictor,
      y = rho,
      fill = response
    )
  ) +
  geom_hline(
    yintercept = 0,
    colour = "grey40",
    linewidth = 0.4
  ) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7,
    colour = "black",
    linewidth = 0.3
  ) +
  geom_text(
    aes(
      label = label,
      vjust = if_else(rho >= 0, -0.3, 1.3)
    ),
    position = position_dodge(width = 0.8),
    size = 3.2,
    lineheight = 0.9
  ) +
  facet_wrap(
    ~metric,
    nrow = 3
  ) +
  scale_fill_manual(
    values = c(
      "Empirical" = "grey65",
      "Z-score" = "steelblue"
    )
  ) +
  scale_y_continuous(
    breaks = seq(-1, 1, 0.5),
    limits = c(-1.25, 1.25),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = NULL,
    y = expression("Spearman rank correlation (" * rho * ")"),
    fill = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.position = "right"
  )

p_comparison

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
#   [1] tidyr_1.3.2   dplyr_1.2.1   ggplot2_4.0.4
# 
# loaded via a namespace (and not attached):
#   [1] RColorBrewer_1.1-3 R6_2.6.1           tidyselect_1.2.1   farver_2.1.2      
# [5] magrittr_2.0.5     gtable_0.3.6       glue_1.8.1         tibble_3.3.1      
# [9] pkgconfig_2.0.3    generics_0.1.4     lifecycle_1.0.5    cli_3.6.6         
# [13] S7_1.0.0           scales_1.4.0       grid_4.6.2         vctrs_0.7.3       
# [17] withr_3.0.3        compiler_4.6.2     purrr_1.2.2        rstudioapi_0.19.0 
# [21] tools_4.6.2        pillar_1.11.1      rlang_1.3.0