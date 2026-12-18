# Urban densification reduces food-web robustness despite partial gains through local habitat improvements

Merin Reji-Chacko[1,2], Joan Casanelles-Abella[1,3], Giulia Casciano[4], Bertrand Fournier[5], David Johannes Frey[1,6], Kilian Perrelet[1] and Marco Moretti[1]

## Affiliations

1. Biodiversity and Conservation Biology, Swiss Federal Research Institute WSL, Zürcherstrasse 111, 8903 Birmensdorf, Switzerland
2. Department of Biology, Technical University Darmstadt, Schnittspahnstrasse 3, 64287 Darmstadt, Germany
3. Urban Productive Ecosystems, Technical University of Munich, Hans-Carl-von-Carlowitz-Platz 2, 85354 Freising, Germany
4. Forest Health and Biotic Interactions, Swiss Federal Research Institute WSL, Zürcherstrasse 111, 8903 Birmensdorf, Switzerland
5. Institute of Environmental Sciences and Geography, University of Potsdam, Karl-Liebknecht-Str. 24–25, 14476 Potsdam, Germany
6. Museo Cantonale di Storia Naturale, Viale Carlo Cattaneo 4, 6900 Lugano, Switzerland

Contact: Merin Reji-Chacko, merin.rejichacko@gmail.com*

**Last updated:** 18 December 2026

**Data and code repository DOI:** https://doi.org/10.16904/envidat.795

**Initial preprint:"" https://doi.org/10.32942/X27M34

**Journal:** Proceedings of the Royal Society B: Biological Sciences.

**Article DOI:** https://doi.org/10.1098/rspb.2026.2450

## Study overview

This repository contains the data, R analysis scripts and outputs associated with the manuscript. The study investigated how landscape-scale urban density and local habitat quality affect the composition, structure and robustness of inferred food webs in urban gardens in Zurich, Switzerland. Local food webs were inferred by combining observed taxon occurrences with documented trophic interactions in a city-level metaweb, predominantly at genus-level resolution. Robustness was assessed through sequential animal taxon removal simulations under random and urban-sensitivity-weighted extinction scenarios.

## IMPORTANT NOTE

This GitHub repository contains the most up-to-date R analysis scripts and accompanying documentation.

The complete data and code archive, including source datasets, intermediate data, numerical results and figures, is available on EnviDat: https://doi.org/10.16904/envidat.795

To reproduce the analyses using this GitHub repository, download the data/ and output/ directories from the EnviDat archive and place them in the project root, preserving the original directory structure.

**The project structure and file descriptions below refer to the complete EnviDat archive.**

## Data dictionary

The accompanying `data_dictionary.csv` file provides column-level documentation of the tabular input data, intermediate datasets and numerical analysis outputs. It also documents structured R objects and formatted supplementary tables at the object or file level, where individual dataset columns are not applicable. Each row describes a variable or non-tabular object. The following fields are included:

| Field               | Description |
|---------------------|-------------|
| `file_location`     | Relative directory path from the project root. |
| `dataset_name`      | File name, with the worksheet name appended after `::` for Excel workbooks where applicable. |
| `dataset_structure` | Structure of the file or R object (e.g. tabular data, list of data frames, or formatted table). |
| `column_name`       | Exact column header in the corresponding dataset; not applicable to non-tabular objects. |
| `data_type`         | Type of values represented by the variable (e.g. character, categorical, binary, integer or numeric), or object class for non-tabular R objects. |
| `description`       | Definition of the variable, including provenance and/or calculation methods where relevant. |

To look up a variable, filter the data dictionary by `file_location` and `dataset_name`, then locate the matching `column_name`. Each file described below is identified by its exact name to facilitate this lookup. Data collection and processing methods are also described in the manuscript and electronic supplementary material (ESM). References to the main original data sources are provided at the end of this README.

## Reproducibility

- Paths in the scripts are relative to the project root. Open `Metagardens.Rproj` in RStudio, or set the working directory to the project root before running the scripts.
- Scripts 01–07:
	- prepare environmental predictors
	- infer local food webs
	- calculate observed and null-model network metrics
	- investigate richness–link density relationships
	- estimate genus-level sensitivity to urban density
	- run and summarise robustness simulations.
- Intermediate datasets and simulation results needed for the subsequent statistical analyses are supplied. 
- The main statistical analyses can therefore be reproduced by starting with script `08.1_linear_models_network_metrics.R` and proceeding in numerical order.
- Garden coordinates are confidential and are not distributed publicly. The code for spatial sensitivity analyses is included, but those specific analyses cannot be reproduced without access to the coordinates. Coordinates may be made available upon reasonable request, subject to applicable confidentiality constraints.

### R packages and versions

The analyses were conducted in R version 4.6.2 (2026-10-29 ucrt), running under Windows 11 x64 (build 26200), with LAPACK version 3.12.1.
The following package versions were recorded across the individual analysis sessions. Script-specific session information is also provided within the respective R scripts.

| Package      | Version  |
|--------------|----------|
| broom        | 1.0.13   |
| broom.mixed  | 0.2.9.7  |
| cheddar      | 0.1-640  |
| data.table   | 1.18.6.1 |
| DHARMa       | 0.5.1    |
| dplyr        | 1.2.1    |
| e1071        | 1.7-17   |
| emmeans      | 2.0.5    |
| flextable    | 0.10.5   |
| forcats      | 1.0.1    |
| future       | 1.83.0   |
| future.apply | 1.21.0   |
| ggeffects    | 2.3.2    |
| ggplot2      | 4.0.4    |
| ggrepel      | 0.9.8    |
| glmmTMB      | 1.1.15.2 |
| igraph       | 2.3.4    |
| MASS         | 7.3-66   |
| NetIndices   | 1.4.4.1  |
| nlme         | 3.1-171  |
| patchwork    | 1.3.2    |
| permute      | 0.10-1   |
| purrr        | 1.2.2    |
| piecewiseSEM | 2.3.1    |
| semEff       | 0.7.2    |
| sf           | 1.1-3    |
| spData       | 2.3.5    |
| spdep        | 1.4-3    |
| stringr      | 1.6.0    |
| svglite      | 2.2.2    |
| tidyr        | 1.3.2    |
| vegan        | 2.7-8    |

### Base R packages

base, datasets, grDevices, graphics, methods, stats and utils.

## Broad project directory structure

```
Metagardens/
├── Metagardens.Rproj
├── README.txt
├── data_dictionary.csv
├── data/
├── scripts/
└── output/
    ├── figures/
    │   └── final_pngs/
    ├── results/
    │   ├── sem_random/
    │   └── sem_urban_sensitivity/
    └── tables/
```

The complete file inventory and file-level descriptions are provided below.

### Project root

| File | Description |
|---|---|
| `Metagardens.Rproj` | RStudio project configuration file used to open the project and run scripts from the project root. |
| `README.txt` | This present file |
| `data_dictionary.csv` | Variable-level data dictionary, including definitions, units and sources or calculation methods. |

### File naming and data conventions

- Script names start with a numerical prefix indicating the intended execution order. Decimal prefixes such as `04.1` and `04.2` distinguish related analysis steps.
- Garden-level identifiers link the environmental, taxon occurrence and network datasets. The named elements `garden_1` to `garden_85` in `local_genus_networks.rds` correspond to garden identifiers, rather than geographical coordinates. Garden 9 was excluded from the final analyses because its management intensity index was missing; the final analyses therefore included 84 gardens.
- The suffix `_random` denotes random primary extinction of animal taxa. The suffix `_sens_k<number>` denotes primary extinctions weighted by genus-specific sensitivity to urban density. The numerical suffix identifies the tested value of the extinction-bias parameter k (7, 15, 22, 28 or 93). Larger k values give a stronger bias towards the removal of sensitive taxa. The focal sensitivity-based scenario uses k = 22. Random removal does not use a sensitivity-bias parameter.
- The prefixes `extinction_`, `robustness_` and `summary_` distinguish stepwise simulation results, replicate-level robustness metrics and stepwise summaries across replicates, respectively.
- `Composition_R50` and `Structure_Rcoef` identify the compositional and structural SEMs and their respective robustness response variables.
- Missing values are encoded as empty cells. Variable definitions, units and other relevant coding conventions are documented in the data dictionary.

## Data (`data/`)

This directory contains primary data that were collected or intermediate data prepared with scripts 01-07.

| File                                | Description |
|-------------------------------------|-------------|
| `checklist_of_species.csv`          | Taxonomic checklist of surveyed organisms, including taxonomic classifications and ecological attributes used to construct the food webs. |
| `co-occurrence_matrix.csv`          | Taxon-by-garden presence–absence matrix compiled from biodiversity surveys, generally at the species level. Used to filter the city-level metaweb to taxa occurring in each garden. |
| `environmental_predictors_raw.csv`  | Original garden-level and landscape-scale environmental predictors used to characterise local habitat quality and urban density, along with garden area and type. Landscape metrics were calculated within a 500-m buffer, except distance-based metrics. |
| `local_genus_networks.rds`          | Named list of 85 data tables containing inferred garden-level food webs as directed edge lists. Each component represents one garden. Each row records a consumer–resource interaction inferred from the metaweb |
| `local_network_metrics.csv`         | Richness, composition and structural metrics calculated from the inferred local food webs |
| `local_network_null_metrics.csv`    | Network metrics calculated for 1,000 constrained null-model networks per garden. Node and link richness were preserved, while consumer–resource pairs were randomised subject to trophic constraints. Each row represents a null-model iteration for a garden. |
| `metaweb.csv`                       | City-level metaweb of potential trophic interactions, derived from the Swiss multi-trophic metaweb and supplemented with literature records. Includes consumer and resource names, taxonomic ranks, life stages, interaction types, inference information and citations. |
| `metaweb_citations.xlsx`            | Workbook containing the references supporting the city-level metaweb. The `citations_metadata` worksheet provides full bibliographic references matched to `metaweb.csv` through the `Citation` field. |
| `modelling_df.rds`                  | Combined garden-level modelling dataset containing environmental principal component scores, garden covariates, taxonomic richness, inferred food-web metrics and null-model-standardised metrics. |
| `pca_environmental_predictors.csv`  | First and second principal component scores for landscape-scale and local environmental predictors. The first axes represent urban density (50.7% of variance explained) and local habitat quality (40.1%), respectively. |

## Analysis scripts (`scripts/`)

| File                                                    | Description |
|---------------------------------------------------------|-------------|
| `01_environmental_predictors.R`                         | Prepares environmental predictor data and derives the urban density and local habitat quality gradients using principal component analyses. |
| `02_infer_local_networks.R`                             | Infers local garden-level food webs by combining the city-level metaweb with garden-level taxon occurrences. |
| `03_network_metrics_empirical_and_null.R`               | Calculates network metrics for inferred local food webs and constrained randomised null-model food webs. |
| `04.1_empirical_null_model_comparison.R`                | Compares inferred local food-web metrics with null-model expectations and assesses null-model standardisation. |
| `04.2_richness_link_density_relationships.R`            | Examines the dependence of food-web structural metrics on node richness, link richness and connectance. |
| `05.1_occupancy_models.R`                               | Fits genus-level binomial mixed-effects occupancy models and estimates sensitivity to urban density for the extinction simulations. |
| `05.2_which_species_sensitive.R`                        | Examines which genera are most sensitive to urban density to inform interpretation of the results. |
| `06_robustness_simulations.R`                           | Runs sequential primary extinction and secondary extinction simulations under random and urban-sensitivity-weighted removal scenarios, and calculates robustness measures. |
| `07_prepare_modelling_dataset.R`                        | Combines environmental predictors, garden characteristics and food-web metrics into the main modelling dataset. |
| `08.1_linear_models_network_metrics.R`                  | Fits linear models relating trophic richness, network composition and network structure to environmental predictors and garden covariates (Figure 2), including spatial sensitivity analyses. |
| `08.2_linear_models_sensitivity_richness_connectance.R` | Assesses the sensitivity of linear model results to additional adjustment for node richness and connectance. |
| `09_glmms_robustness_metrics.R`                         | Fits beta regression models of food-web robustness under random and urban-sensitivity-weighted removals (Figure 3), including spatial sensitivity analyses. |
| `10_robustness_k_sensitivity_testing.R`                 | Assesses the sensitivity of robustness–environment relationships to different values of the extinction-bias parameter k. |
| `11_piecewiseSEM_urban_sensitivity.R`                   | Fits structural and compositional piecewise SEMs for the focal urban-sensitivity-weighted extinction scenario (k = 22), and estimates direct, indirect and total effects. |
| `12_piecewiseSEM_random.R`                              | Fits corresponding structural and compositional piecewise SEMs for the random extinction scenario, and estimates direct, indirect and total effects. |
| `13_piecewiseSEM_parsimonius_vs_full_models.R`          | Compares parsimonious piecewise SEMs with full SEMs that include garden area and garden type as covariates. |

## Numerical results (`output/results/`)

### Occupancy model

| File                              | Description |
|-----------------------------------|-------------|
| `occupancy_model_sensitivity.csv` | Genus-level coefficients extracted from the occupancy models, including sensitivity to urban density, response to local habitat quality and intercepts. Urban density coefficients were used to weight primary extinction probabilities. |

### Extinction simulation and robustness outputs

Each extinction scenario was simulated 1,000 times per garden. At each step, one animal genus was removed, followed by iterative secondary extinctions of consumers that had lost all resources. The following file families contain different levels of aggregation:

- `extinction_*.csv`: stepwise, replicate-level results including remaining animal taxa, remaining network nodes, the size of the largest weakly connected component (LWCC) and the number of weakly connected components (WCCs).
- `robustness_*.csv`: replicate-level robustness measures, including the robustness coefficient (`Rcoef`), the proportion of primary animal removals required before animal richness falls to half its initial value (`R50_animals`), and intermediate quantities used to calculate robustness.
- `summary_*.csv`: garden- and extinction-step-level summaries across simulation replicates, including means, standard deviations, standard errors and interval bounds for remaining nodes, LWCC size and number of WCCs.

The exact files for each scenario are:

| Extinction scenario                        | Stepwise simulation results  | Replicate-level robustness  | Stepwise summaries     |
|--------------------------------------------|------------------------------|-----------------------------|------------------------|
| Random removal                             | `extinction_random.csv`      | `robustness_random.csv`     | `summary_random.csv`   |
| Urban-sensitivity-weighted removal, k = 7  | `extinction_sens_k7.csv`     | `robustness_sens_k7.csv`    | `summary_sens_k7.csv`  |
| Urban-sensitivity-weighted removal, k = 15 | `extinction_sens_k15.csv`    | `robustness_sens_k15.csv`   | `summary_sens_k15.csv` |
| Urban-sensitivity-weighted removal, k = 22 | `extinction_sens_k22.csv`    | `robustness_sens_k22.csv`   | `summary_sens_k22.csv` |
| Urban-sensitivity-weighted removal, k = 28 | `extinction_sens_k28.csv`    | `robustness_sens_k28.csv`   | `summary_sens_k28.csv` |
| Urban-sensitivity-weighted removal, k = 93 | `extinction_sens_k93.csv`    | `robustness_sens_k93.csv`   | `summary_sens_k93.csv` |

### Random-extinction SEMs (`output/results/sem_random/`)

| File                                | Description |
|-------------------------------------|-------------|
| `sem_standardised_coefficients.csv` | Unstandardised and standardised path coefficients, standard errors, test statistics, P-values and significance codes from the structural and compositional SEMs for random extinction. |
| `semeff_effects.csv`                | Direct, indirect and total SEM effect estimates and associated bootstrap uncertainty for random extinction. |

### Urban-sensitivity extinction SEMs (`output/results/sem_urban_sensitivity/`)

| File                                | Description |
|-------------------------------------|-------------|
| `sem_standardised_coefficients.csv` | Unstandardised and standardised path coefficients, standard errors, test statistics, P-values and significance codes from the structural and compositional SEMs for urban-sensitivity-weighted extinction. |
| `semeff_effects.csv`                | Direct, indirect and total SEM effect estimates and associated bootstrap uncertainty for urban-sensitivity-weighted extinction. |

## Figures (`output/figures/`)

SVG files are located in `output/figures/`, and corresponding PNG versions are located in `output/figures/final_pngs/`. The figure numbers correspond to the manuscript and supplementary material.

| SVG file          | PNG file in `final_pngs/` | Description |
|-------------------|---------------------------|-------------|
| `Figure_1.svg`    | `Figure_1.png`            | Study design, environmental gradients, taxonomic richness, city-level metaweb and examples of inferred local food webs. |
| `Figure_2.svg`    | `Figure_2.png`            | Environmental effects on trophic richness, food-web composition and network structure. |
| `Figure_3.svg`    | `Figure_3.png`            | Effects of urban density and local habitat quality on food-web robustness under random and urban-sensitivity-weighted removal. |
| `Figure_4.svg`    | `Figure_4.png`            | Structural and compositional SEMs and environmental effects on robustness under urban-sensitivity-weighted removal. |
| `Figure_S1.svg`   | `Figure_S1.png`           | Principal component analyses defining the urban density and local habitat quality gradients. |
| `Figure_S2.svg`   | `Figure_S2.png`           | Sensitivity of robustness-model estimates to alternative extinction-bias parameter k values. |
| `Figure_S3.svg`   | `Figure_S3.png`           | Comparison of inferred garden food-web properties with constrained null-model expectations. |
| `Figure_S4.svg`   | `Figure_S4.png`           | Relationships between empirical and null-model-standardised network properties and node richness, link richness and connectance. |
| `Figure_S5.svg`   | `Figure_S5.png`           | Sensitivity of food-web responses to adjustment for node richness and connectance. |
| `Figure_S6.svg`   | `Figure_S6.png`           | Full linear model coefficient estimates for food-web metrics, including garden area and garden type. |
| `Figure_S7.svg`   | `Figure_S7.png`           | Joint repeated-measures model relating primary consumer and predator richness to urban density by garden type. |
| `Figure_S8.svg`   | `Figure_S8.png`           | Relationship between Rcoef and R50 under random and urban-sensitivity-weighted extinction. |
| `Figure_S9.svg`   | `Figure_S9.png`           | Full robustness-model coefficient estimates, including garden covariates and the interaction between environmental gradients. |
| `Figure_S10.svg`  | `Figure_S10.png`          | Individual component model coefficient estimates underlying the urban-sensitivity-weighted extinction SEMs. |
| `Figure_S11.svg`  | `Figure_S11.png`          | Structural and compositional SEMs and estimated environmental effects for random extinction. |
| `Figure_S12.svg`  | `Figure_S12.png`          | Sensitivity of SEM effects to inclusion of garden area and garden type as covariates. |
| `Figure_S13.svg`  | `Figure_S13.png`          | Sensitivity of estimated environmental effects on trophic richness, network composition and structure to spatial autocorrelation. |
| `Figure_S14.svg`  | `Figure_S14.png`          | Sensitivity of estimated environmental effects on robustness to spatial autocorrelation. |

## Supplementary tables (`output/tables/`)

| File            | Description |
|-----------------|-------------|
| `Table_S4.docx` | Formatted Supplementary Table S4 containing standardised coefficients from linear models of trophic richness, food-web composition and network structure. |
| `Table_S5.docx` | Formatted Supplementary Table S5 containing fixed-effect estimates from beta regression models of Rcoef and R50 under random and urban-sensitivity-weighted extinction. |
| `Table_S6.csv`  | Numerical results of the overall fit of the structural and compositional piecewise SEMs for the urban-sensitivity-weighted extinction scenario, including Fisher`s C, degrees of freedom, P-values and AIC information. |
| `Table_S7.docx` | Formatted Supplementary Table S7 comparing primary consumer and predator richness models fitted using Gaussian, Poisson and negative binomial error distributions. |

The DOCX files reproduce formatted tables in the ESM; they are not independent raw research datasets! Their variable definitions and statistical context are given in the table captions and analysis scripts. Column-level definitions for Table S6 are included in the data dictionary.

## Original data sources and methodological references

The environmental predictors and biodiversity occurrence data were obtained from the garden surveys and landscape datasets described in the manuscript. The following references provide sources for the main source datasets and relevant calculation approaches; the data dictionary links individual variables to these sources where applicable.

- Frey, D. & Moretti, M. (2019). A comprehensive dataset on cultivated and spontaneously growing vascular plants in urban gardens. *Data in Brief*, 25, 103982. https://doi.org/10.1016/j.dib.2019.103982
- Casanelles-Abella, J. et al. (2026). Gardeners’ Contributions to Urban Biodiversity: A Multi-Taxa Assessment of α- and β-Functional and Taxonomic Diversity in a Densifying City. Research Square. https://doi.org/10.21203/rs.3.rs-9085796/v1
- Reji-Chacko, M. et al. (2025). A species-level multi-trophic metaweb for Switzerland. *Scientific Data*, 12, 1164. https://doi.org/10.1038/s41597-025-05487-7
- Copernicus Land Monitoring Service (2018). Imperviousness Density 2006 (20-m raster). https://doi.org/10.2909/532f0b73-66c3-46f6-b5a5-d1cccd140433
- Copernicus Land Monitoring Service (2018). Imperviousness Density 2015 (20-m raster). https://doi.org/10.2909/8b83d30f-4731-4de3-bead-1c6432d9d30a
- Grün Stadt Zürich (2022). Biotoptypenkartierung 2010 (Habitat Map of Zurich; 1-m resolution used in the analysis). https://data.stadt-zuerich.ch/dataset/geo_biotoptypenkartierung_2010
- Casciano, G., Bolliger, J. & Psomas, A. (2026). More than just green: the role of vegetation heterogeneity for species richness and multidiversity in urban green spaces. *Urban Ecosystems*, 29, 234. https://doi.org/10.1007/s11252-026-02091-4
- Unpublished LiDAR data collected in 2014, provided by Christian Ginzler (Christian.ginzler@wsl.ch). The original LiDAR data are not publicly available; the derived building-height and vegetation-height predictors used in the analyses are provided in `data/environmental_predictors_raw.csv`.
- Goddard, M. A., Dougill, A. J. & Benton, T. G. (2013). Why garden for wildlife? Social and ecological drivers, motivations and barriers for biodiversity management in residential landscapes. *Ecological Economics*, 86, 258–273. https://doi.org/10.1016/j.ecolecon.2012.07.011

