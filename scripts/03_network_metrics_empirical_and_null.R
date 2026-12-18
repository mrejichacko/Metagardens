################################################################################
# Urban densification reduces food-web robustness despite partial gains through
# local habitat improvements
#
# Calculate empirical food-web metrics and null-model expectations
# Author: Merin Reji Chacko
# Last update: 17.12.2026
################################################################################


rm(list = ls())
gc()

library(data.table)
library(igraph)
library(cheddar)
library(vegan)
library(e1071)
library(NetIndices)
library(stringr)
library(future.apply)

# ==============================================================================
# 1. SETTINGS
# ==============================================================================

N_NULL <- 1000
set.seed(42)

# ==============================================================================
# 2. LOAD DATA
# ==============================================================================

foodwebs <- readRDS("data/local_genus_networks.rds")
metaweb <- fread("data/metaweb.csv")

# ==============================================================================
# 3. PREPARE GENUS-LEVEL META-WEB
# ==============================================================================

# Collapse species-level names to genus level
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

metaweb[Source_Rank == "Species", Source_Rank := "Genus"]
metaweb[Target_Rank == "Species", Target_Rank := "Genus"]

# Keep only the columns used downstream
metaweb <- unique(
  metaweb[, .(
    Source_Name = Source_Genus,
    Source_Rank,
    Target_Name = Target_Genus,
    Target_Rank
  )]
)

# Add broad Animalia-Plantae link, as in local network construction
# without this, trophic levels will be incorrectly calculated

metaweb <- rbind(
  metaweb,
  data.table(
    Source_Name = "Animalia",
    Source_Rank = "Kingdom",
    Target_Name = "Plantae",
    Target_Rank = "Kingdom"
  )
)

# Remove self-links (cannibalism)
metaweb <- subset(
  metaweb,
  Source_Name != Target_Name
)

# ==============================================================================
# 4. CLASSIFY TAXA INTO TROPHIC GROUPS
# ==============================================================================

meta_nodes <- data.frame(
  node = unique(
    c(metaweb$Source_Name, metaweb$Target_Name)
  )
)

meta_links <- metaweb[, .(
  consumer = Source_Name,
  resource = Target_Name
)]

# All taxa appearing anywhere in the meta-web
all_taxa <- sort(
  unique(
    c(meta_links$consumer, meta_links$resource)
  )
)

# Resource x consumer matrix
M <- matrix(
  0,
  nrow = length(all_taxa),
  ncol = length(all_taxa),
  dimnames = list(all_taxa, all_taxa)
)

for (i in seq_len(nrow(meta_links))) {
  
  prey <- meta_links$resource[i]
  predator <- meta_links$consumer[i]
  
  M[prey, predator] <- 1
}

# Trophic indices
ti <- NetIndices::TrophInd(M)
ti$Taxa <- rownames(ti)

eps <- 1e-6

meta_basal <- ti$Taxa[
  abs(ti$TL - 1) < eps
]

meta_primary_cons <- ti$Taxa[
  ti$TL > 1 + eps &
    ti$TL <= 2 + eps
]

meta_predators <- ti$Taxa[
  ti$TL > 2 + eps
]

# Check that every taxon is assigned
length(meta_basal) +
  length(meta_primary_cons) +
  length(meta_predators) ==
  nrow(ti)

rm(
  metaweb,
  M,
  eps,
  meta_nodes,
  meta_links,
  predator,
  prey,
  i
)

gc()

# ==============================================================================
# 5. HELPER FUNCTION FOR GENERALITY
# ==============================================================================


Generality <- function(M) {
  
  M <- ifelse(M > 0, 1, 0)
  
  prey_per_consumer <- rowSums(M)
  
  prey_per_consumer <- prey_per_consumer[
    prey_per_consumer > 0
  ]
  
  mean(prey_per_consumer)
}


# ==============================================================================
# 6. EMPIRICAL NETWORK METRICS
# ==============================================================================

calculate_garden_metrics <- function(garden, id) {
  
  garden <- subset(
    garden,
    Source_Name != Target_Name
  )
  
  nodes <- unique(
    c(garden$Source_Name, garden$Target_Name)
  )
  
  richness <- length(nodes)
  links <- nrow(garden)
  connectance <- links / (richness^2)
  
  # --------------------------------------------------------------------------
  # Trophic-group richness
  # --------------------------------------------------------------------------
  
  n_cons <- sum(
    nodes %in% meta_primary_cons
  )
  
  n_pred <- sum(
    nodes %in% meta_predators
  )
  
  n_basal <- sum(
    nodes %in% meta_basal
  )
  
  # --------------------------------------------------------------------------
  # Graph representation
  # --------------------------------------------------------------------------
  
  g <- graph_from_data_frame(
    garden[, .(
      Source_Name,
      Target_Name
    )],
    directed = TRUE
  )
  
  # --------------------------------------------------------------------------
  # Degree skewness
  # --------------------------------------------------------------------------
  
  k_all <- degree(
    g,
    mode = "all"
  )
  
  deg_skewness <- skewness(k_all)
  
  # --------------------------------------------------------------------------
  # Generality
  # --------------------------------------------------------------------------
  
  A <- as.matrix(
    as_adjacency_matrix(
      g,
      sparse = FALSE
    )
  )
  
  A_t <- t(A)
  
  generality <- Generality(A_t)
  
  # --------------------------------------------------------------------------
  # Trophic level
  # --------------------------------------------------------------------------
  
  NodeInfo <- data.frame(
    node = nodes,
    stringsAsFactors = FALSE
  )
  
  TrophicLinks <- garden[, .(
    consumer = Source_Name,
    resource = Target_Name
  )]
  
  # Retained exactly from original analysis
  comm <- Community(
    list(title = paste0("garden_", id)),
    nodes = NodeInfo,
    trophic.links = TrophicLinks
  )
  
  tl_vector <- PreyAveragedTrophicLevel(
    comm,
    include.isolated = FALSE
  )
  
  mean_trophic_level <- mean(
    tl_vector,
    na.rm = TRUE
  )
  
  # --------------------------------------------------------------------------
  # Omnivory
  # --------------------------------------------------------------------------
  
  consumer_list <- unique(
    TrophicLinks$consumer
  )
  
  omnivory_values <- numeric(
    length(consumer_list)
  )
  
  for (k in seq_along(consumer_list)) {
    
    consumer <- consumer_list[k]
    
    prey <- TrophicLinks$resource[
      TrophicLinks$consumer == consumer
    ]
    
    prey_tl <- tl_vector[prey]
    prey_tl <- prey_tl[!is.na(prey_tl)]
    
    if (length(prey_tl) > 1) {
      omnivory_values[k] <- sd(prey_tl)
    } else {
      omnivory_values[k] <- NA
    }
  }
  
  omnivory <- mean(
    omnivory_values,
    na.rm = TRUE
  )
  
  # --------------------------------------------------------------------------
  # Nestedness
  # --------------------------------------------------------------------------
  
  nodf_result <- nestednodf(
    A,
    order = TRUE
  )
  
  nodf <- nodf_result$statistic["NODF"]
  
  # --------------------------------------------------------------------------
  # Modularity
  # --------------------------------------------------------------------------
  
  cl <- cluster_walktrap(g)
  
  mod <- modularity(cl)
  
  # --------------------------------------------------------------------------
  # Return metrics used in manuscript
  # --------------------------------------------------------------------------
  
  data.table(
    Id = id,
    richness = richness,
    links = links,
    connectance = connectance,
    prim_cons_rich = n_cons,
    pred_rich = n_pred,
    plant_rich = n_basal,
    degree_skewness = deg_skewness,
    generality = generality,
    mean_trophic_level = mean_trophic_level,
    omnivory = omnivory,
    nestedness = nodf,
    modularity = mod
  )
}


# Apply to all gardens
all_metrics <- rbindlist(
  lapply(
    seq_along(foodwebs),
    function(i) {
      calculate_garden_metrics(
        foodwebs[[i]],
        id = i
      )
    }
  )
)

fwrite(
  all_metrics,
  "data/local_network_metrics.csv"
)


# ==============================================================================
# 7. NULL-NETWORK METRICS
# ==============================================================================

calculate_null_metrics <- function(garden, id) {
  
  garden <- subset(
    garden,
    Source_Name != Target_Name
  )
  
  nodes <- unique(
    c(garden$Source_Name, garden$Target_Name)
  )
  
  richness <- length(nodes)
  links <- nrow(garden)
  connectance <- links / (richness^2)
  
  # --------------------------------------------------------------------------
  # Graph representation
  # --------------------------------------------------------------------------
  
  g <- graph_from_data_frame(
    garden[, .(
      Source_Name,
      Target_Name
    )],
    directed = TRUE
  )
  
  # --------------------------------------------------------------------------
  # Degree skewness
  # --------------------------------------------------------------------------
  
  k_all <- degree(
    g,
    mode = "all"
  )
  
  deg_skewness <- skewness(k_all)
  
  # --------------------------------------------------------------------------
  # Trophic level
  # --------------------------------------------------------------------------
  
  A <- as.matrix(
    as_adjacency_matrix(
      g,
      sparse = FALSE
    )
  )
  
  NodeInfo <- data.frame(
    node = nodes,
    stringsAsFactors = FALSE
  )
  
  TL <- garden[, .(
    consumer = Source_Name,
    resource = Target_Name
  )]
  
  # Retained exactly from original analysis
  comm <- Community(
    list(title = paste0("null_", id)),
    nodes = NodeInfo,
    trophic.links = TL
  )
  
  tl_vector <- PreyAveragedTrophicLevel(
    comm,
    include.isolated = FALSE
  )
  
  mean_trophic_level <- mean(
    tl_vector,
    na.rm = TRUE
  )
  
  # --------------------------------------------------------------------------
  # Omnivory
  # --------------------------------------------------------------------------
  
  consumer_list <- unique(
    TL$consumer
  )
  
  omnivory_values <- sapply(
    consumer_list,
    function(cons) {
      
      prey <- TL$resource[
        TL$consumer == cons
      ]
      
      prey_tl <- tl_vector[prey]
      prey_tl <- prey_tl[!is.na(prey_tl)]
      
      if (length(prey_tl) > 1) {
        sd(prey_tl)
      } else {
        NA_real_
      }
    }
  )
  
  omnivory <- mean(
    omnivory_values,
    na.rm = TRUE
  )
  
  # --------------------------------------------------------------------------
  # Nestedness
  # --------------------------------------------------------------------------
  
  nodf <- nestednodf(
    A,
    order = TRUE
  )$statistic["NODF"]
  
  # --------------------------------------------------------------------------
  # Modularity
  # --------------------------------------------------------------------------
  
  mod <- modularity(
    cluster_walktrap(g)
  )
  
  # --------------------------------------------------------------------------
  # Return metrics needed for null-model analyses
  # --------------------------------------------------------------------------
  
  data.table(
    Id = id,
    richness = richness,
    links = links,
    connectance = connectance,
    degree_skewness = deg_skewness,
    mean_trophic_level = mean_trophic_level,
    omnivory = omnivory,
    nestedness = nodf,
    modularity = mod
  )
}


# ==============================================================================
# 8. NULL-MODEL RANDOMISATION
# ==============================================================================

run_nulls_for_garden <- function(
    garden,
    id,
    N = 100, # 100 testing but N_NULL better for proper run: 1000 nulls
    seed = NULL) {
  
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  garden <- subset(
    garden,
    Source_Name != Target_Name
  )
  
  nodes <- unique(
    c(garden$Source_Name, garden$Target_Name)
  )
  
  L <- nrow(garden)
  
  basal_garden <- intersect(
    nodes,
    meta_basal
  )
  
  consumers <- setdiff(
    nodes,
    basal_garden
  )
  
  resources <- nodes
  
  allowed <- CJ(
    Source_Name = consumers,
    Target_Name = resources,
    unique = TRUE
  )[
    Source_Name != Target_Name
  ]
  
  if (nrow(allowed) < L) {
    stop(
      "Not enough allowed consumer-resource pairs to sample L links."
    )
  }
  
  rbindlist(
    lapply(
      seq_len(N),
      function(j) {
        
        # Draw random interactions until all original nodes
        # participate in at least one interaction.
        
        max_attempts <- 10000L
        accepted <- FALSE
        
        for (attempt in seq_len(max_attempts)) {
          
          null_edges <- allowed[
            sample.int(nrow(allowed), L, replace = FALSE)
          ]
          
          null_nodes <- unique(c(
            null_edges$Source_Name,
            null_edges$Target_Name
          ))
          
          if (length(null_nodes) == length(nodes)) {
            accepted <- TRUE
            break
          }
        }
        
        if (!accepted) {
          stop(
            "Failed to generate a null network without isolated nodes ",
            "for garden ", id,
            ". Consider an alternative sampling algorithm."
          )
        }
        
        out <- calculate_null_metrics(
          null_edges,
          id
        )
        
        out[, NullIter := j]
        
        out
      }
    )
  )
}




# ==============================================================================
# 9. GENERATE 1,000 NULL NETWORKS PER GARDEN
# ==============================================================================

plan(
  multisession,
  workers = 10 # Reviewers running this should consider their device capacity first, please!
)

batch_size <- 100
n_batches <- N_NULL / batch_size

out_dir <- "data/null_batches/"

dir.create(
  out_dir,
  showWarnings = FALSE
)

future_lapply(
  seq_along(foodwebs),
  function(i) {
    
    garden <- foodwebs[[i]]
    
    for (b in seq_len(n_batches)) {
      
      # Deterministic seed for each garden x batch
      seed <- 42 + i * 1000 + b
      
      nulls <- run_nulls_for_garden(
        garden,
        id = i,
        N = batch_size,
        seed = seed
      )
      
      nulls[
        ,
        NullIter := NullIter +
          (b - 1) * batch_size
      ]
      
      fwrite(
        nulls,
        file = sprintf(
          "%s/null_garden_%03d_batch_%02d.csv",
          out_dir,
          i,
          b
        )
      )
      
      rm(nulls)
      gc()
    }
    
    TRUE
  },
  future.seed = NULL
)

plan(sequential)


# ==============================================================================
# 10. COMBINE NULL-MODEL OUTPUT
# ==============================================================================

files <- list.files(
  out_dir,
  full.names = TRUE
)

nulls_all <- rbindlist(
  lapply(files, fread)
)

fwrite(
  nulls_all,
  "data/local_network_null_metrics.csv"
)

# Remove temporary null-model batch files
unlink(
  out_dir,
  recursive = TRUE
)

# ==============================================================================
# 11. SUMMARISE NULL DISTRIBUTIONS
# ==============================================================================

nulls_summary <- nulls_all[
  ,
  lapply(.SD, mean, na.rm = TRUE),
  by = Id,
  .SDcols = setdiff(
    names(nulls_all),
    c("Id", "NullIter")
  )
]

# fwrite(
#   nulls_summary,
#   "data/local_network_null_summary_new.csv"
# )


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
#   [1] future.apply_1.21.0 future_1.83.0       stringr_1.6.0       NetIndices_1.4.4.1 
# [5] MASS_7.3-66         e1071_1.7-17        vegan_2.7-8         permute_0.10-1     
# [9] cheddar_0.1-640     igraph_2.3.4        data.table_1.18.6.1
# 
# loaded via a namespace (and not attached):
#   [1] nlme_3.1-171      cli_3.6.6         rlang_1.3.0       stringi_1.8.9     glue_1.8.1       
# [6] listenv_1.1.0     grid_4.6.2        lifecycle_1.0.5   cluster_2.1.8.3   compiler_4.6.2   
# [11] codetools_0.2-20  pkgconfig_2.0.3   mgcv_1.9-4        rstudioapi_0.19.0 lattice_0.23-1   
# [16] class_7.3-24      parallelly_1.50.0 parallel_4.6.2    splines_4.6.2     magrittr_2.0.5   
# [21] Matrix_1.7-6      tools_4.6.2       proxy_0.4-29      globals_0.20.0 