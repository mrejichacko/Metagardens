################################################################################
# Urban densification reduces food-web robustness despite partial gains through
# local habitat improvements
#
# Empirical food webs compared with constrained null models
# Supplementary null-model analyses (Figure S3)
# Author: Merin Reji Chacko
# Last update: 17.12.2026
################################################################################

rm(list = ls())
gc()

library(data.table)
#library(dplyr)
library(ggplot2)
library(patchwork)


# ==============================================================================
# 1. LOAD DATA
# ==============================================================================

emp <- fread("data/local_network_metrics.csv")
null <- fread("data/local_network_null_metrics.csv")

names(emp)[1] <- "site"
names(null)[1] <- "site"


# ==============================================================================
# 2. DEFINE METRICS
# ==============================================================================

metrics <- c(
  "nestedness",
  "modularity",
  "degree_skewness",
  "mean_trophic_level",
  "omnivory"
)

nice_names <- c(
  nestedness = "Nestedness (NODF)",
  modularity = "Modularity",
  degree_skewness = "Degree skewness",
  mean_trophic_level = "Mean trophic level",
  omnivory = "Omnivory"
)


# ==============================================================================
# 3. FIGURE S3A: PCA: EMPIRICAL VS GARDEN-SPECIFIC NULL MEANS 
# ==============================================================================

null_mean <- null[
  ,
  lapply(.SD, mean, na.rm = TRUE),
  by = site,
  .SDcols = metrics
]

pca_emp <- emp[, c("site", metrics), with = FALSE]
pca_null <- null_mean[, c("site", metrics), with = FALSE]

pca_emp[, type := "Empirical"]
pca_null[, type := "Randomised"]

pca_data <- rbindlist(
  list(pca_emp, pca_null),
  use.names = TRUE
)

pca_type <- pca_data$type
pca_num <- pca_data[, ..metrics]

pca <- prcomp(
  pca_num,
  center = TRUE,
  scale. = TRUE
)

summary(pca)

scores <- as.data.frame(pca$x)
scores$type <- pca_type

loadings <- as.data.frame(pca$rotation)
loadings$metric <- rownames(loadings)

arrow_mult <- 2

loadings$PC1 <- loadings$PC1 * arrow_mult
loadings$PC2 <- loadings$PC2 * arrow_mult

loadings$label <- c(
  nestedness = "Nestedness",
  modularity = "Modularity",
  degree_skewness = "Degree skewness",
  mean_trophic_level = "Mean trophic level",
  omnivory = "Omnivory"
)[loadings$metric]

plot_pca <- ggplot(
  scores,
  aes(
    x = PC1,
    y = PC2
  )
) +
  stat_ellipse(
    aes(fill = type),
    type = "norm",
    geom = "polygon",
    alpha = 0.15,
    colour = NA
  ) +
  geom_point(
    aes(colour = type),
    shape = 16,
    alpha = 0.7,
    size = 4
  ) +
  geom_segment(
    data = loadings,
    aes(
      x = 0,
      y = 0,
      xend = PC1,
      yend = PC2
    ),
    arrow = arrow(
      length = unit(0.25, "cm"),
      type = "closed"
    ),
    linewidth = 1
  ) +
  geom_text(
    data = loadings,
    aes(
      x = PC1 * 1.1,
      y = PC2 * 1.1,
      label = label
    ),
    size = 4
  ) +
  scale_colour_manual(
    values = c(
      "Empirical" = "#6096ba",
      "Randomised" = "grey"
    ),
    name = "Network type"
  ) +
  scale_fill_manual(
    values = c(
      "Empirical" = "#6096ba",
      "Randomised" = "grey"
    ),
    guide = "none"
  ) +
  labs(
    x = paste0(
      "PC1: ",
      round(summary(pca)$importance[2, 1] * 100, 2),
      "%"
    ),
    y = paste0(
      "PC2: ",
      round(summary(pca)$importance[2, 2] * 100, 2),
      "%"
    )
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    legend.position = c(0.9, 0.9),
    legend.background = element_rect(
      fill = alpha("white", 0),
      colour = NA
    ),
    legend.key = element_blank()
  )

plot_pca

# ==============================================================================
# 4. FIGURE S3B DISTRIBUTION OF EMPIRICAL AND NULL METRICS
# ==============================================================================

long_emp <- melt(
  emp,
  id.vars = "site",
  measure.vars = metrics,
  variable.name = "metric",
  value.name = "value"
)

long_null <- melt(
  null,
  id.vars = "site",
  measure.vars = metrics,
  variable.name = "metric",
  value.name = "value"
)

long_emp[, Model := "Observed"]
long_null[, Model := "Randomised"]

plot_dt <- rbindlist(
  list(long_emp, long_null),
  use.names = TRUE
)

plot_dt[, metric := factor(
  metric,
  levels = names(nice_names),
  labels = nice_names
)]

plot_distribution <- ggplot(
  plot_dt,
  aes(
    x = value,
    fill = Model
  )
) +
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 50,
    alpha = 0.35,
    position = "identity"
  ) +
  geom_density(
    alpha = 0.6,
    adjust = 1
  ) +
  facet_wrap(
    ~ metric,
    scales = "free",
    ncol = 1,
    strip.position = "left"
  ) +
  scale_fill_manual(
    values = c(
      "Observed" = "#6096ba",
      "Randomised" = "#e7ecef"
    )
  ) +
  labs(
    x = NULL,
    y = "Density"
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "bottom",
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.y.left = element_text(angle = -90),
    panel.spacing.y = unit(0.6, "lines")
  )

plot_distribution


# ==============================================================================
# 5. EMPIRICAL MINUS GARDEN-SPECIFIC NULL MEAN
# ==============================================================================

null_mean <- null[
  ,
  lapply(.SD, mean, na.rm = TRUE),
  by = site,
  .SDcols = metrics
]

setnames(
  null_mean,
  metrics,
  paste0(metrics, "_null")
)

dt <- merge(
  emp,
  null_mean,
  by = "site",
  all.x = TRUE
)

for (m in metrics) {
  dt[[paste0(m, "_delta")]] <-
    dt[[m]] - dt[[paste0(m, "_null")]]
}

delta_dt <- melt(
  dt,
  id.vars = "site",
  measure.vars = paste0(metrics, "_delta"),
  variable.name = "metric",
  value.name = "delta"
)

delta_dt[, metric := sub("_delta$", "", metric)]

delta_dt[, metric := factor(
  metric,
  levels = names(nice_names),
  labels = nice_names
)]


plot_delta <- ggplot(
  delta_dt,
  aes(
    x = delta,
    y = 1
  )
) +
  geom_vline(
    xintercept = 0,
    colour = "#f19c79",
    linewidth = 1.2
  ) +
  geom_jitter(
    height = 0.12,
    width = 0,
    alpha = 0.5,
    size = 2,
    shape = 16,
    colour = "grey35"
  ) +
  geom_boxplot(
    width = 0.35,
    fill = "grey90",
    colour = "grey25",
    outlier.shape = NA
  ) +
  facet_wrap(
    ~ metric,
    scales = "free_x",
    ncol = 1
  ) +
  scale_x_continuous(
    trans = scales::pseudo_log_trans()
  ) +
  labs(
    x = "Observed – null mean",
    y = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    strip.text = element_blank(),
    strip.background = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.spacing.y = unit(0.6, "lines"),
    legend.position = "none"
  )

plot_delta


# ==============================================================================
# 6. TEST EMPIRICAL DEVIATION FROM NULL EXPECTATION
# ==============================================================================

null_test_results <- rbindlist(
  lapply(
    metrics,
    function(m) {
      
      delta <- dt[[paste0(m, "_delta")]]
      
      test <- wilcox.test(
        delta,
        mu = 0,
        alternative = "two.sided",
        exact = FALSE
      )
      
      data.table(
        metric = m,
        median_delta = median(delta, na.rm = TRUE),
        p_value = test$p.value
      )
    }
  )
)

null_test_results[, p_adj := p.adjust(
  p_value,
  method = "fdr"
)]

null_test_results


# ==============================================================================
# 7. SUPPLEMENTARY FIGURE S3
# ==============================================================================

null_comparison <- plot_distribution + plot_delta +
  plot_layout(widths = c(1, 1))

combined_plot <- plot_pca / null_comparison +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(
      face = "bold",
      size = 14
    )
  )

combined_plot

ggsave(
  "output/figures/Figure_S3.svg",
  combined_plot,
  device = svglite::svglite,
  width = 6,
  height = 10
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
#   [1] patchwork_1.3.2     ggplot2_4.0.4       future.apply_1.21.0 future_1.83.0      
# [5] stringr_1.6.0       NetIndices_1.4.4.1  MASS_7.3-66         e1071_1.7-17       
# [9] vegan_2.7-8         permute_0.10-1      cheddar_0.1-640     igraph_2.3.4       
# [13] data.table_1.18.6.1
# 
# loaded via a namespace (and not attached):
#   [1] Matrix_1.7-6       gtable_0.3.6       dplyr_1.2.1        compiler_4.6.2    
# [5] tidyselect_1.2.1   parallel_4.6.2     cluster_2.1.8.3    globals_0.20.0    
# [9] splines_4.6.2      scales_1.4.0       lattice_0.23-1     R6_2.6.1          
# [13] labeling_0.4.3     generics_0.1.4     tibble_3.3.1       pillar_1.11.1     
# [17] RColorBrewer_1.1-3 rlang_1.3.0        stringi_1.8.9      S7_1.0.0          
# [21] cli_3.6.6          withr_3.0.3        magrittr_2.0.5     mgcv_1.9-4        
# [25] class_7.3-24       grid_4.6.2         rstudioapi_0.19.0  lifecycle_1.0.5   
# [29] nlme_3.1-171       vctrs_0.7.3        proxy_0.4-29       glue_1.8.1        
# [33] farver_2.1.2       listenv_1.1.0      codetools_0.2-20   parallelly_1.50.0 
# [37] tools_4.6.2        pkgconfig_2.0.3  