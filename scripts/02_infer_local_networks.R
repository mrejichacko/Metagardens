################################################################################
# Urban densification reduces food-web robustness despite partial gains through
# local habitat improvements
#
# Build local genus-level food webs
# Author: Merin Reji Chacko
# Last update: 17.12.2026
################################################################################

rm(list = ls())
gc()

library(data.table)
library(stringr)


# ==============================================================================
# 1. LOAD DATA
# ==============================================================================

metaweb <- fread("data/metaweb.csv")
occurrences <- fread("data/co-occurrence_matrix.csv", header = T)


# ==============================================================================
# 2. CONVERT META-WEB TO GENUS LEVEL
# ==============================================================================

# Collapse species-level names to genus
metaweb[, Source_Genus :=
          ifelse(
            Source_Rank == "Species",
            word(Source_Name, 1),
            Source_Name
          )]

metaweb[, Target_Genus :=
          ifelse(
            Target_Rank == "Species",
            word(Target_Name, 1),
            Target_Name
          )]

# Update rank information
metaweb[Source_Rank == "Species", Source_Rank := "Genus"]
metaweb[Target_Rank == "Species", Target_Rank := "Genus"]

# Keep only information required for constructing local networks,
# while retaining the Source_Name / Target_Name convention used downstream
metaweb <- unique(
  metaweb[, .(
    Source_Name = Source_Genus,
    Source_Rank,
    Target_Name = Target_Genus,
    Target_Rank
  )]
)

# Add broad Animalia-Plantae link used in the meta-web
metaweb <- rbind(
  metaweb,
  data.table(
    Source_Name = "Animalia",
    Source_Rank = "Kingdom",
    Target_Name = "Plantae",
    Target_Rank = "Kingdom"
  )
)


# ==============================================================================
# 3. COLLAPSE SITE OCCURRENCES TO GENUS LEVEL
# ==============================================================================

occurrences[, Genus := word(Name, 1)]

site_columns <- setdiff(
  names(occurrences),
  c("Name", "Genus")
)

occurrences_genus <- occurrences[
  ,
  lapply(
    .SD,
    function(x) as.integer(any(x == 1))
  ),
  by = Genus,
  .SDcols = site_columns
]


# ==============================================================================
# 4. BUILD LOCAL NETWORKS
# ==============================================================================

# Higher taxonomic groups in the meta-web are allowed to occur at all sites
metaweb_taxa <- unique(
  c(metaweb$Source_Name, metaweb$Target_Name)
)

extra_taxa <- setdiff(
  metaweb_taxa,
  occurrences_genus$Genus
)

site_ids <- site_columns

local_networks <- setNames(
  vector("list", length(site_ids)),
  paste0("garden_", site_ids)
)

for (i in seq_along(site_ids)) {
  
  site <- site_ids[i]
  
  genera_present <- occurrences_genus[
    get(site) == 1,
    Genus
  ]
  
  community <- unique(
    c(genera_present, extra_taxa)
  )
  
  local_networks[[i]] <- metaweb[
    Source_Name %in% community &
      Target_Name %in% community
  ]
}


# ==============================================================================
# 5. SAVE
# ==============================================================================

saveRDS(
  local_networks,
  "data/local_genus_networks.rds"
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
#   [1] stringr_1.6.0       data.table_1.18.6.1
# 
# loaded via a namespace (and not attached):
#   [1] compiler_4.6.2    magrittr_2.0.5    cli_3.6.6         tools_4.6.2       glue_1.8.1       
# [6] rstudioapi_0.19.0 vctrs_0.7.3       stringi_1.8.9     lifecycle_1.0.5   rlang_1.3.0    