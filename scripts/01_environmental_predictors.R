################################################################################
# Urban densification reduces food-web robustness despite partial gains through
# local habitat improvements
#
# Environmental predictors: landscape and local habitat PCA
# Author: Merin Reji Chacko
# Last update: 17.12.2026

################################################################################

rm(list=ls())
gc()

library(data.table)
library(ggplot2)
library(ggrepel)
library(patchwork)

# ==============================================================================
# 1. LOAD DATA
# ==============================================================================

env <- fread("data/environmental_predictors_raw.csv")
env <- subset(env, Management_Intensity_ranged != 9) # management index missing 

# ==============================================================================
# 2. LANDSCAPE-SCALE URBAN DENSITY PCA
# ==============================================================================

landscape_vars <- c(
  "cop_imp_2015_500",
  "cop_imp_change_500",
  "Lidar_500m_Buildings_avg",
  "n_habitats_typ3_500m",
  "prop_high_NDVI",
  "cohesion_green",
  "dist_forest",
  "dist_water",
  "Lidar_500m_Vegetation_std"
)

# Keep site IDs aligned with complete PCA cases
landscape_data <- na.omit(
  env[, c("site", landscape_vars), with = FALSE]
)

landscape_pca <- prcomp(
  landscape_data[, ..landscape_vars],
  scale. = TRUE
)

# Site scores
landscape_scores <- as.data.frame(landscape_pca$x[, 1:2])
landscape_scores$site <- landscape_data$site

landscape_output <- data.table(
  site = landscape_scores$site,
  lan_pc1 = landscape_scores$PC1,
  lan_pc2 = landscape_scores$PC2
)

# Variable labels and conceptual groups
landscape_labels <- c(
  cop_imp_2015_500 = "Impervious cover",
  cop_imp_change_500 = "Impervious change",
  Lidar_500m_Buildings_avg = "Mean building height",
  n_habitats_typ3_500m = "Habitat richness",
  prop_high_NDVI = "High NDVI proportion",
  cohesion_green = "Green cohesion",
  dist_forest = "Distance to forest",
  dist_water = "Distance to water",
  Lidar_500m_Vegetation_std = "Vegetation height SD"
)

landscape_groups <- c(
  cop_imp_2015_500 = "Quantity",
  cop_imp_change_500 = "Quantity",
  Lidar_500m_Buildings_avg = "Quantity",
  n_habitats_typ3_500m = "Quality",
  prop_high_NDVI = "Quality",
  Lidar_500m_Vegetation_std = "Quality",
  cohesion_green = "Connectivity",
  dist_forest = "Connectivity",
  dist_water = "Connectivity"
)

# PCA loadings
landscape_loadings <- as.data.frame(
  landscape_pca$rotation[, 1:2]
)

landscape_loadings$variable <- rownames(landscape_loadings)
landscape_loadings$label <-
  landscape_labels[landscape_loadings$variable]
landscape_loadings$group <-
  landscape_groups[landscape_loadings$variable]

# Scale loading arrows to site-score space
arrow_mult_landscape <- min(
  diff(range(landscape_scores$PC1)) /
    diff(range(landscape_loadings$PC1)),
  diff(range(landscape_scores$PC2)) /
    diff(range(landscape_loadings$PC2))
) * 0.7

landscape_loadings$PC1 <-
  landscape_loadings$PC1 * arrow_mult_landscape

landscape_loadings$PC2 <-
  landscape_loadings$PC2 * arrow_mult_landscape

# Variance explained
landscape_var <-
  summary(landscape_pca)$importance[2, 1:2] * 100

# Plot
lan_plot <- ggplot() +
  geom_hline(
    yintercept = 0,
    linewidth = 0.3,
    colour = "grey70"
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.3,
    colour = "grey70"
  ) +
  geom_point(
    data = landscape_scores,
    aes(PC1, PC2),
    colour = "grey75",
    size = 2.2,
    alpha = 0.7
  ) +
  geom_segment(
    data = landscape_loadings,
    aes(
      x = 0,
      y = 0,
      xend = PC1,
      yend = PC2,
      colour = group
    ),
    arrow = arrow(
      length = grid::unit(0.18, "cm")
    ),
    linewidth = 0.8
  ) +
  geom_label_repel(
    data = landscape_loadings,
    aes(
      PC1,
      PC2,
      label = label,
      colour = group
    ),
    fill = "white",
    label.size = 0.15,
    size = 3.8,
    box.padding = 0.35,
    point.padding = 0.2,
    segment.color = "grey60",
    show.legend = FALSE,
    max.overlaps = Inf
  ) +
  scale_colour_manual(
    values = c(
      Connectivity = "#ff478e",
      Quality = "#47cbff",
      Quantity = "#ffc533"
    )
  ) +
  labs(
    x = sprintf(
      "PC1 (%.1f%%)",
      landscape_var[1]
    ),
    y = sprintf(
      "PC2 (%.1f%%)",
      landscape_var[2]
    ),
    colour = NULL
  ) +
  #coord_equal() +
  theme_bw(base_size = 13) +
  theme(
    legend.position = c(0.88, 0.88),
    legend.background = element_blank(),
    axis.text = element_text(colour = "black"),
    legend.text = element_text(size = 11)
  )


# ==============================================================================
# 3. LOCAL HABITAT QUALITY PCA
# ==============================================================================

local_vars <- c(
  "water",
  "detritus",
  "Management_Intensity_ranged",
  "structural_diversity",
  "plant_diversity"
)

# Keep site IDs aligned with complete PCA cases
local_data <- na.omit(
  env[, c("site", local_vars), with = FALSE]
)

local_pca <- prcomp(
  local_data[, ..local_vars],
  scale. = TRUE
)

# Site scores
local_scores <- as.data.frame(
  local_pca$x[, 1:2]
)

local_scores$site <- local_data$site

local_output <- data.table(
  site = local_scores$site,
  loc_pc1 = local_scores$PC1,
  loc_pc2 = local_scores$PC2
)

# Variable labels
local_labels <- c(
  water = "Water availability",
  detritus = "Detritus",
  Management_Intensity_ranged = "Management intensity",
  structural_diversity = "Structural diversity",
  plant_diversity = "Plant diversity"
)

# PCA loadings
local_loadings <- as.data.frame(
  local_pca$rotation[, 1:2]
)

local_loadings$variable <- rownames(local_loadings)
local_loadings$label <-
  local_labels[local_loadings$variable]

# Scale loading arrows to site-score space
arrow_mult_local <- min(
  diff(range(local_scores$PC1)) /
    diff(range(local_loadings$PC1)),
  diff(range(local_scores$PC2)) /
    diff(range(local_loadings$PC2))
) * 0.7

local_loadings$PC1 <-
  local_loadings$PC1 * arrow_mult_local

local_loadings$PC2 <-
  local_loadings$PC2 * arrow_mult_local

# Variance explained
local_var <-
  summary(local_pca)$importance[2, 1:2] * 100

# Plot
loc_plot <- ggplot() +
  geom_hline(
    yintercept = 0,
    linewidth = 0.3,
    colour = "grey70"
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.3,
    colour = "grey70"
  ) +
  geom_point(
    data = local_scores,
    aes(PC1, PC2),
    colour = "grey75",
    size = 2.2,
    alpha = 0.7
  ) +
  geom_segment(
    data = local_loadings,
    aes(
      x = 0,
      y = 0,
      xend = PC1,
      yend = PC2
    ),
    colour = "#ff7847",
    arrow = arrow(
      length = grid::unit(0.18, "cm")
    ),
    linewidth = 0.8
  ) +
  geom_label_repel(
    data = local_loadings,
    aes(
      PC1,
      PC2,
      label = label
    ),
    colour = "#ff7847",
    fill = "white",
    label.size = 0.15,
    size = 3.8,
    box.padding = 0.35,
    point.padding = 0.2,
    segment.color = "grey60",
    max.overlaps = Inf
  ) +
  labs(
    x = sprintf(
      "PC1 (%.1f%%)",
      local_var[1]
    ),
    y = sprintf(
      "PC2 (%.1f%%)",
      local_var[2]
    )
  ) +
  #coord_equal() +
  theme_bw(base_size = 13) +
  theme(
    axis.text = element_text(colour = "black")
  )


# ==============================================================================
# 4. SAVE PCA SCORES
# ==============================================================================

environmental_predictors <- merge(
  landscape_output,
  local_output,
  by = "site"
)

environmental_predictors <- merge(
  environmental_predictors,
  env[, .(
    site,
    garden_area,
    gardentype_allotment
  )],
  by = "site"
)

fwrite(
  environmental_predictors,
  "data/pca_environmental_predictors.csv"
)


# ==============================================================================
# 5. COMBINE AND SAVE FIGURE S1
# ==============================================================================

pca_plot <- lan_plot + loc_plot +
  plot_layout(widths = c(1, 1)) +
  plot_annotation(tag_levels = "A")

#width = 9.5,
#height = 5.5

# ==============================================================================
# SESSION INFO
# ==============================================================================
sessionInfo()
# 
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
#   [1] patchwork_1.3.2     ggrepel_0.9.8       ggplot2_4.0.4       data.table_1.18.6.1
# 
# loaded via a namespace (and not attached):
#   [1] RColorBrewer_1.1-3 R6_2.6.1           tidyselect_1.2.1   farver_2.1.2      
# [5] magrittr_2.0.5     gtable_0.3.6       glue_1.8.1         tibble_3.3.1      
# [9] pkgconfig_2.0.3    generics_0.1.4     dplyr_1.2.1        lifecycle_1.0.5   
# [13] cli_3.6.6          S7_1.0.0           scales_1.4.0       grid_4.6.2        
# [17] vctrs_0.7.3        withr_3.0.3        compiler_4.6.2     rstudioapi_0.19.0 
# [21] tools_4.6.2        pillar_1.11.1      Rcpp_1.1.2         rlang_1.3.0       
