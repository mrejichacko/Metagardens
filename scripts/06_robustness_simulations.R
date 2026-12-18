################################################################################
# Urban densification reduces food-web robustness despite partial gains through
# local habitat improvements
#
# Robustness simulations
# Author: Merin Reji Chacko
# Last update: 17.12.2026
################################################################################

rm(list = ls())
gc()

library(data.table)
library(igraph)
library(dplyr)
library(future.apply)


# ==============================================================================
# 1. LOAD DATA
# ==============================================================================

webs <- readRDS("data/local_genus_networks.rds")
checklist <- fread("data/checklist_of_species.csv")

# Genus-level sensitivity to urban density estimated from occupancy models
sens <- fread("output/results/occupancy_model_sensitivity.csv")
head(sens)


# ==============================================================================
# 2. DEFINE SENSITIVITY-WEIGHTING VALUES
# ==============================================================================

# Keep only genus-level urban-density coefficients
sens_vec <- sens$beta_lan
names(sens_vec) <- sens$Genus

# Calculate all unique pairwise absolute differences in sensitivity
deltas <- dist(sens_vec, method = "euclidean") |> as.numeric()
summary(deltas)

# Quantiles of pairwise differences
dq <- quantile(deltas, probs = c(0.10, 0.25, 0.50, 0.75, 0.90))
dq

R_values <- c(2, 5, 10, 20, 100)

k_table <- sapply(R_values, function(R) log(R) / dq)
k_table <- round(k_table, 1)
colnames(k_table) <- paste0("R", R_values)

k_table


# Select k-values spanning weak to near-deterministic sensitivity weighting
pick_sensitivity_k <- function(k_table) {
  k_weak   <- k_table["50%", "R2"]
  k_mod    <- k_table["50%", "R5"]
  k_strong <- k_table["50%", "R10"]
  k_near   <- k_table["75%", "R20"]
  k_det    <- k_table["25%", "R100"]   # deterministic upper bound
  
  sort(unique(round(c(k_weak, k_mod, k_strong, k_near, k_det))))
}

sensitivity_k <- pick_sensitivity_k(k_table)
sensitivity_k

# k values used:
# 7  = weak bias (sensitivity matters, but still stochastic)
# 15 = moderate bias
# 22 = strong bias
# 28 = very strong bias, but not deterministic
# 93 = deterministic ordering by beta_lan


# ==============================================================================
# 3. PREPARE FOOD WEBS
# ==============================================================================

prepare_web <- function(web_df, checklist, sens = NULL) {
  
  g <- graph_from_data_frame(
    data.frame(from = web_df$Target_Name, to = web_df$Source_Name),
    directed = TRUE
  )
  
  checklist <- as.data.table(checklist)
  
  plants  <- unique(subset(checklist, group == "Plant")$Genus)
  animals <- unique(subset(checklist, group != "Plant")$Genus)
  nodes   <- V(g)$name
  
  true_plants  <- intersect(plants, nodes)
  true_animals <- intersect(animals, nodes)
  basal        <- setdiff(nodes, c(plants, animals))
  
  # Optional sensitivity lookup
  if (!is.null(sens)) {
    sens <- as.data.table(sens)
    sens_lookup <- sens[, setNames(beta_lan, Genus)]
  } else {
    sens_lookup <- NULL
  }
  
  list(
    g            = g,
    true_plants  = true_plants,
    true_animals = true_animals,
    basal        = basal,
    sens_lookup  = sens_lookup
  )
}


# ==============================================================================
# 4. EXTINCTION ENGINE
# ==============================================================================

extinction_engine <- function(
    g, true_plants, true_animals, basal,
    choose_next_species, max_steps = 1000
) {
  
  g_temp <- g
  
  # Initial network fragmentation
  comps <- components(as_undirected(g_temp))
  
  out <- data.table(
    step         = 0,
    animals_left = length(intersect(V(g_temp)$name, true_animals)),
    species_left = vcount(g_temp),
    largest_wcc  = max(comps$csize),
    n_wccs       = comps$no
  )
  
  for (s in seq_len(max_steps)) {
    
    remaining_animals <- intersect(V(g_temp)$name, true_animals)
    if (length(remaining_animals) == 0) break
    
    sp_rm <- choose_next_species(g_temp, remaining_animals, s)
    if (!(sp_rm %in% V(g_temp)$name)) next
    
    # Primary extinction
    g_temp <- delete_vertices(g_temp, sp_rm)
    
    # Secondary-extinction cascade
    repeat {
      prey_avail <- degree(g_temp, mode = "in")
      current_animals <- intersect(V(g_temp)$name, true_animals)
      
      secondary <- names(prey_avail)[prey_avail == 0]
      secondary <- intersect(secondary, current_animals)
      secondary <- setdiff(secondary, true_plants)
      secondary <- setdiff(secondary, basal)
      
      if (length(secondary) == 0) break
      g_temp <- delete_vertices(g_temp, secondary)
    }
    
    # Record network state following primary and secondary extinctions
    comps <- components(as_undirected(g_temp))
    
    out <- rbind(
      out,
      data.table(
        step         = s,
        animals_left = length(intersect(V(g_temp)$name, true_animals)),
        species_left = vcount(g_temp),
        largest_wcc  = max(comps$csize),
        n_wccs       = comps$no
      )
    )
  }
  
  out
}


# ==============================================================================
# 5. SIMULATION WRAPPER
# ==============================================================================

simulate_extinctions <- function(
    web_df, checklist, sens = NULL,
    reps = 50,
    choose_fun,
    max_steps = 1000, # unnecessary but just for safety
    k = 5
) {
  
  info <- prepare_web(web_df, checklist, sens)
  
  res_list <- vector("list", reps)
  
  for (r in seq_len(reps)) {
    
    out <- extinction_engine(
      g            = info$g,
      true_plants  = info$true_plants,
      true_animals = info$true_animals,
      basal        = info$basal,
      
      choose_next_species = function(g_temp, remaining_animals, step) {
        
        # If sensitivity is not provided, remove randomly
        if (is.null(info$sens_lookup)) {
          choose_fun(g_temp, remaining_animals, step)
        } else {
          choose_fun(
            g_temp, remaining_animals, step,
            sens_lookup = info$sens_lookup,
            k = k
          )
        }
      },
      
      max_steps = max_steps
    )
    
    out[, replicate := r]
    res_list[[r]] <- out
  }
  
  rbindlist(res_list)
}


# ==============================================================================
# 6. EXTINCTION RULES
# ==============================================================================

# Random extinction: all remaining animals have equal removal probability
choose_random <- function(g_temp, remaining_animals, step, ...) {
  sample(remaining_animals, 1)
}


# Sensitivity-weighted extinction:
# taxa with more negative beta_lan values have higher removal probabilities
choose_by_sensitivity_weighted <- function(
    g_temp, remaining_animals, step, sens_lookup, k = 5) {
  
  # Pull sensitivity values for remaining animals
  betas <- sens_lookup[remaining_animals]
  
  # If any genus is absent from the sensitivity table, fall back to uniform removal
  if (any(is.na(betas))) {
    return(sample(remaining_animals, 1))
  }
  
  # Convert sensitivity coefficients to positive removal weights
  w <- exp(-k * betas)
  w <- w / sum(w)
  
  sample(remaining_animals, 1, prob = w)
}


# ==============================================================================
# 7. CALCULATE ROBUSTNESS METRICS
# ==============================================================================

calc_robustness_animals <- function(res_df) {
  
  res_df %>%
    group_by(replicate) %>%
    arrange(step) %>%
    summarise(
      start_lwcc    = first(largest_wcc),
      start_animals = first(animals_left),   # TRUE total animals
      
      A1 = sum(largest_wcc),
      
      # Ideal = linear decline of the largest WCC across start_animals steps
      A2 = sum(start_lwcc - (0:(start_animals - 1))),
      
      Rcoef = A1 / A2,
      
      R50_animals = {
        x <- animals_left / start_animals
        y <- step / start_animals     # normalise consistently
        
        ord <- order(x, decreasing = TRUE)
        x <- x[ord]
        y <- y[ord]
        
        if (all(x >= 0.5)) 1
        else if (all(x <= 0.5)) 0
        else approxfun(x, y, rule = 2)(0.5)
      },
      
      .groups = "drop"
    )
}


# ==============================================================================
# 8. TEST SIMULATIONS
# ==============================================================================

# Random extinction
res_animals_random <- simulate_extinctions(
  web_df    = webs[[1]],
  checklist = checklist,
  reps      = 10,
  choose_fun = choose_random
)

robustness_df <- calc_robustness_animals(res_animals_random)

head(robustness_df)

# Sensitivity-weighted extinction
res_sensitivity <- simulate_extinctions(
  web_df    = webs[[1]],
  checklist = checklist,
  sens      = sens,
  reps      = 10,
  choose_fun = choose_by_sensitivity_weighted,
  k = sensitivity_k[4] # relatively deterministic but with some variation
)

robustness_sens <- calc_robustness_animals(res_sensitivity)

head(robustness_sens)

# ==============================================================================
# 9. SUMMARISE EXTINCTION CURVES
# ==============================================================================

summarize_extinction_curve <- function(res_df) {
  
  res_df %>%
    group_by(step, garden) %>%
    summarise(
      mean_species   = mean(animals_left, na.rm = TRUE),
      sd_species     = sd(animals_left, na.rm = TRUE),
      
      mean_lwcc      = mean(largest_wcc, na.rm = TRUE),
      sd_lwcc        = sd(largest_wcc, na.rm = TRUE),
      
      mean_nwcc      = mean(n_wccs, na.rm = TRUE),
      sd_nwcc        = sd(n_wccs, na.rm = TRUE),
      
      n = n(),
      .groups = "drop"
    ) %>%
    mutate(
      se_species     = sd_species / sqrt(n),
      lower_species  = mean_species - 1.96 * se_species,
      upper_species  = mean_species + 1.96 * se_species,
      
      se_lwcc        = sd_lwcc / sqrt(n),
      lower_lwcc     = mean_lwcc - 1.96 * se_lwcc,
      upper_lwcc     = mean_lwcc + 1.96 * se_lwcc,
      
      se_nwcc        = sd_nwcc / sqrt(n),
      lower_nwcc     = mean_nwcc - 1.96 * se_nwcc,
      upper_nwcc     = mean_nwcc + 1.96 * se_nwcc
    )
}


# ==============================================================================
# 10. PARALLEL RUNNER
# ==============================================================================

# Runs all gardens for each extinction scenario and writes one set of files
# per scenario rather than separate files for individual gardens.

run_all_scenarios <- function(
    webs,
    checklist,
    sens,
    reps        = 50,
    workers     = 8,
    seed        = 42,
    save_dir    = "output/results",
    overwrite   = FALSE,
    k_values    = c(7, 15, 22, 28, 93)
) {
  
  scenarios <- c("random", paste0("sens_k", k_values))
  
  dir.create(save_dir, showWarnings = FALSE, recursive = TRUE)
  data.table::setDTthreads(1)
  plan(multisession, workers = workers)
  
  
  # --------------------------------------------------------------------------
  # Run one extinction scenario across all gardens
  # --------------------------------------------------------------------------
  
  run_scenario <- function(scenario) {
    
    choose_fun <- if (scenario == "random") choose_random else choose_by_sensitivity_weighted
    sens_in    <- if (scenario == "random") NULL else sens
    k_use      <- if (scenario == "random") NULL else as.numeric(sub("sens_k", "", scenario))
    
    # Run all gardens in parallel
    res_list <- future_lapply(
      seq_along(webs),
      function(i) {
        
        web_df <- webs[[i]]
        
        # Run extinction simulations
        res <- simulate_extinctions(
          web_df    = web_df,
          checklist = checklist,
          sens      = sens_in,
          reps      = reps,
          choose_fun = choose_fun,
          k         = k_use
        )
        res[, garden := i]
        
        # Calculate robustness metrics
        robust <- as.data.table(calc_robustness_animals(res))
        robust[, garden := i]
        
        # Summarise extinction curves
        sum_df <- as.data.table(summarize_extinction_curve(res))
        sum_df[, garden := i]
        
        list(
          res = res,
          robust = robust,
          summary = sum_df
        )
      },
      future.seed = seed
    )
    
    # Combine results across gardens
    res_all    <- rbindlist(lapply(res_list, `[[`, "res"))
    robust_all <- rbindlist(lapply(res_list, `[[`, "robust"))
    sum_all    <- rbindlist(lapply(res_list, `[[`, "summary"))
    
    # Save extinction trajectories, robustness metrics, and curve summaries
    fwrite(
      res_all,
      file.path(save_dir, paste0("extinction_", scenario, ".csv"))
    )
    
    fwrite(
      robust_all,
      file.path(save_dir, paste0("robustness_", scenario, ".csv"))
    )
    
    fwrite(
      sum_all,
      file.path(save_dir, paste0("summary_", scenario, ".csv"))
    )
    
    return(
      list(
        res = res_all,
        robust = robust_all,
        summary = sum_all
      )
    )
  }
  
  
  # --------------------------------------------------------------------------
  # Run all extinction scenarios sequentially
  # --------------------------------------------------------------------------
  
  out <- lapply(scenarios, run_scenario)
  names(out) <- scenarios
  
  return(out)
}


# ==============================================================================
# 11. RUN FULL ROBUSTNESS SIMULATIONS
# ==============================================================================

#NOTE FOR THE REVIEWER: You may need to adjust the number of workers, depending on your device specs

start_time <- Sys.time()

results <- run_all_scenarios(
  webs      = webs,
  checklist = checklist,
  sens      = sens,
  reps      = 1000,
  workers   = 10,
  seed      = 2224,
  save_dir  = "output/results/",
  overwrite = FALSE
)

end_time <- Sys.time()

end_time - start_time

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
#   [1] future.apply_1.21.0 future_1.83.0       dplyr_1.2.1         igraph_2.3.4       
# [5] data.table_1.18.6.1
# 
# loaded via a namespace (and not attached):
#   [1] R6_2.6.1          codetools_0.2-20  tidyselect_1.2.1  magrittr_2.0.5    glue_1.8.1       
# [6] tibble_3.3.1      parallel_4.6.2    pkgconfig_2.0.3   generics_0.1.4    lifecycle_1.0.5  
# [11] cli_3.6.6         parallelly_1.50.0 vctrs_0.7.3       compiler_4.6.2    globals_0.20.0   
# [16] rstudioapi_0.19.0 tools_4.6.2       listenv_1.1.0     pillar_1.11.1     rlang_1.3.0    