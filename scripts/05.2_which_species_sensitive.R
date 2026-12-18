################################################################################
# Urban densification reduces food-web robustness despite partial gains through
# local habitat improvements
#
# Which species are more sensitive in occupancy models?
# Author: Merin Reji Chacko
# Last update: 17.12.2026
################################################################################

rm(list = ls())
gc()

library(ggplot2)
library(dplyr)
library(tidyr)
library(data.table)

sensitivity <- fread("output/results/occupancy_model_sensitivity.csv")

checklist <- fread("data/checklist_of_species.csv")
head(checklist)

checklist <- checklist[,c('group',"Order", "Family", "Genus")]
checklist <- unique(subset(checklist, checklist$Genus %in% sensitivity$Genus))

sensitivity <- merge(sensitivity, checklist,by = "Genus")

sensitivity$group <- as.factor(sensitivity$group)
rm(checklist)

head(sensitivity)

# Define the 10% most sensitive genera
threshold <- quantile(sensitivity$beta_lan, 0.10, na.rm = TRUE)

sensitivity[, top10 := beta_lan <= threshold]

group_summary <- sensitivity[, .(
  n_total = .N,
  n_sensitive = sum(top10, na.rm = TRUE)
), by = group]

group_summary[, pct_sensitive :=
                100 * n_sensitive / n_total]

group_summary[order(-pct_sensitive)]

ggplot(
  group_summary[n_total >= 10],
  aes(x = reorder(group, pct_sensitive),
      y = pct_sensitive)
) +
  geom_col(fill = "steelblue", alpha = 0.8) +
  geom_hline(
    yintercept = 100 * mean(sensitivity$top10, na.rm = TRUE),
    linetype = "dashed",
    colour = "red"
  ) +
  geom_text(
    aes(label = paste0(n_sensitive, "/", n_total)),
    hjust = -0.2,
    size = 3
  ) +
  coord_flip(clip = "off") +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.18))
  ) +
  labs(
    x = NULL,
    y = "Highly sensitive genera (%)",
    title = "Taxonomic composition of highly sensitive genera"
  ) +
  theme_classic()

sensitive_genera <- sensitivity[
  top10 == TRUE,
  .(Genus, Family, Order, group, beta_lan)
][order(beta_lan)]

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
#   [1] data.table_1.18.6.1 tidyr_1.3.2         dplyr_1.2.1         ggplot2_4.0.4      
# 
# loaded via a namespace (and not attached):
#   [1] RColorBrewer_1.1-3 R6_2.6.1           tidyselect_1.2.1   farver_2.1.2      
# [5] magrittr_2.0.5     gtable_0.3.6       glue_1.8.1         tibble_3.3.1      
# [9] pkgconfig_2.0.3    generics_0.1.4     lifecycle_1.0.5    cli_3.6.6         
# [13] S7_1.0.0           scales_1.4.0       grid_4.6.2         vctrs_0.7.3       
# [17] withr_3.0.3        compiler_4.6.2     purrr_1.2.2        rstudioapi_0.19.0 
# [21] tools_4.6.2        pillar_1.11.1      rlang_1.3.0       