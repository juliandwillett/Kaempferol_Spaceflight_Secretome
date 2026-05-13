##################
# TO DO
##### Make all figures color-blind friendly.
##################

source("Functions_051326.R")
library(tidyverse)
library(readxl)
library(vroom)
library(glue)
library(limma)
library(missMDA)
library(vegan)
library(jsonlite)
library(qvalue)
library(marginaleffects)
library(fgsea)
`%notin%` <- Negate(`%in%`)

##################
# Cell types to analyze: PBMC, CD34, HEP
##################

##################
# Univariate evaluation
##################

##################
##### Organize base data
##################

non_imputed_master_table = make_master_table("non_imputed") # mask data beyond LOD
imputed_master_table = make_master_table("imputed")
comp = c("Ctrl","KMP")
min_defined = 1.0

# Organize PBMC, remove problematic sample, get num analytes retained
pbmc_focus_nonimpute = non_imputed_master_table %>% 
  filter(cell_type=="PBMC", compound %in% comp, Crew_ID != "HR1")
pbmc_focus_impute = imputed_master_table %>% 
  filter(cell_type=="PBMC", compound %in% comp, Crew_ID != "HR1")
# missingness_stats <- plot_missingness_diagnostics(pbmc_focus_nonimpute)
pbmc_exclude = identify_analytes_under_percent_missing(pbmc_focus_nonimpute,
  min_defined,condition="group_wise")
pbmc_focus_impute_long <- make_volcano_data(pbmc_focus_impute,groups = comp, 
  mdl = "multi",var_interest = "compound",exclude = pbmc_exclude, 
  p_target = "none",remove_negative = TRUE)

# Organize CD34, get num analytes retained
cd34_focus_nonimpute = non_imputed_master_table %>% 
  filter(str_detect(cell_type, "CD34"), compound %in% comp)
cd34_focus_impute = imputed_master_table %>% 
  filter(str_detect(cell_type, "CD34"), compound %in% comp)
cd34_exclude = identify_analytes_under_percent_missing(cd34_focus_nonimpute,
  min_defined,condition="group_wise")
cd34_focus_impute_long <- make_volcano_data(cd34_focus_impute,groups = comp, 
  mdl = "multi",var_interest = "compound",exclude = cd34_exclude, 
  p_target = "none",remove_negative = TRUE)

# Organize HEP, get num analytes retained
hep_focus_nonimpute = non_imputed_master_table %>% 
  filter(cell_type == "HEP", compound %in% comp)
hep_focus_impute = imputed_master_table %>% 
  filter(cell_type == "HEP", compound %in% comp)
hep_exclude = identify_analytes_under_percent_missing(hep_focus_nonimpute,
  min_defined,condition="group_wise")
hep_focus_impute_long <- make_volcano_data(hep_focus_impute,groups = comp, 
  mdl = "multi",var_interest = "compound",exclude = hep_exclude, 
  p_target = "none",remove_negative = TRUE)

# Organize K562, get num analytes retained
k562_focus_nonimpute = non_imputed_master_table %>% 
  filter(cell_type == "K562", compound %in% comp)
k562_focus_impute = imputed_master_table %>% 
  filter(cell_type == "K562", compound %in% comp)
k562_exclude = identify_analytes_under_percent_missing(k562_focus_nonimpute,
  min_defined,condition="group_wise")
k562_focus_impute_long <- make_volcano_data(k562_focus_impute,groups = comp, 
  mdl = "multi",var_interest = "compound",exclude = k562_exclude, 
  p_target = "none",remove_negative = TRUE) 

# HEK293, get num analytes retained
hek_focus_nonimpute = non_imputed_master_table %>% 
  filter(cell_type == "HEK293", compound %in% comp)
hek_focus_impute = imputed_master_table %>% 
  filter(cell_type == "HEK293", compound %in% comp)
hek_exclude = identify_analytes_under_percent_missing(hek_focus_nonimpute,
  min_defined,condition="group_wise")
hek_focus_impute_long <- make_volcano_data(hek_focus_impute,groups = comp, 
  mdl = "multi",var_interest = "compound",exclude = hek_exclude, 
  p_target = "none",remove_negative = TRUE)

# All cells, get num analytes retained
all_focus_nonimpute = non_imputed_master_table %>% 
  filter((cell_type=="PBMC" & Crew_ID != "HR1") | str_detect(cell_type, "CD34") | cell_type == "HEP" |
           cell_type == "K562" | cell_type == "HEK293", compound %in% comp)
all_focus_impute = imputed_master_table %>% 
  filter((cell_type=="PBMC" & Crew_ID != "HR1") | str_detect(cell_type, "CD34") | cell_type == "HEP" |
           cell_type == "K562" | cell_type == "HEK293", compound %in% comp)
all_exclude = identify_analytes_under_percent_missing(all_focus_nonimpute,
  min_defined,condition="group_wise")
all_focus_impute_long <- make_volcano_data(all_focus_impute,groups = comp, 
  mdl = "multi",var_interest = "compound",exclude = all_exclude, 
  p_target = "none",remove_negative = TRUE) %>%
  mutate(cell_type = ifelse(str_detect(cell_type,'CD34'),'CD34',cell_type))

##################################################
### Data for the paper
##################################################

# Number of unique aliquots overall
ms_study_samples = non_imputed_master_table %>% 
  filter(cell_type %in% c('PBMC','HEP','HEK293','K562') | str_detect(cell_type,'CD34'),
         compound %in% comp,(cell_type == "PBMC" & Crew_ID != "HR1" & plate_barcode == "Plate 3") |
           cell_type != "PBMC") 
nrow(ms_study_samples)

# Aliquot count by cell type
table(ms_study_samples$cell_type)

# Aliquot by mission. Non Fram2 missions were all PBMCs.
table(ms_study_samples$Mission)

# Cell type by flight by treatment table (ST1)
ms_pbmcs = ms_study_samples %>% filter(cell_type == "PBMC")
table(ms_pbmcs$compound,ms_pbmcs$location)

ms_cd34 = ms_study_samples %>% filter(str_detect(cell_type,'CD34'))
table(ms_cd34$compound,ms_cd34$location)

ms_hep = ms_study_samples %>% filter(cell_type == "HEP")
table(ms_hep$compound,ms_hep$location)

ms_k562 = ms_study_samples %>% filter(cell_type == "K562")
table(ms_k562$compound,ms_k562$location)

ms_hek293 = ms_study_samples %>% filter(cell_type == "HEK293")
table(ms_hek293$compound,ms_hek293$location)

##################
##### Get PC plots for each
##################
pbmc_pc = run_pc_analysis(pbmc_focus_impute_long,pbmc_exclude,min_defined,transpose=FALSE,
                          add_labels = FALSE,file_label="PBMC")
pbmc_pc_no_plate1 = run_pc_analysis(pbmc_focus_impute_long %>% filter(plate_barcode == "Plate 3"),pbmc_exclude,min_defined,transpose=FALSE,
                          add_labels = FALSE,file_label="PBMC")
pbmc_pc_no_dups_plate3 = run_pc_analysis(pbmc_focus_impute_long %>% filter((plate_barcode == "Plate 3" & Mission != "Fram2") | (plate_barcode == "Plate 1" & Mission == "Fram2")),pbmc_exclude,min_defined,transpose=FALSE,
                                    add_labels = FALSE,file_label="PBMC")
cd34_pc = run_pc_analysis(cd34_focus_impute_long,cd34_exclude,min_defined,transpose=FALSE,
                          add_labels = FALSE,file_label = 'CD34')
hep_pc = run_pc_analysis(hep_focus_impute_long,hep_exclude,min_defined,transpose=FALSE,
                         add_labels = FALSE,file_label = 'HEP')
k562_pc = run_pc_analysis(k562_focus_impute_long,k562_exclude,min_defined,transpose=FALSE,
                          add_labels = TRUE,file_label = 'K562')
hek_pc = run_pc_analysis(hek_focus_impute_long,hek_exclude,min_defined,transpose=FALSE,
                         add_labels = FALSE,file_label = 'HEK')
all_pc = run_pc_analysis(all_focus_impute_long,all_exclude,min_defined,transpose=FALSE,
                         add_labels = FALSE,file_label = 'All')

# PBMCs look good
# CD34 should cut CB3 CD34+ maybe, but at least do sensitivity

##################
##### Get global effect
#####   Only PBMC + HEK have a net global effect of spaceflight on secretome.
##################
pbmc_permanova_results <- run_permanova_from_long(pbmc_focus_impute_long)
pbmc_global = run_global_tests_from_df(pbmc_focus_impute_long, comp) #limma

cd34_permanova_results <- run_permanova_from_long(cd34_focus_impute_long)
cd34_global = run_global_tests_from_df(cd34_focus_impute_long, comp) #limma

hep_permanova_results <- run_permanova_from_long(hep_focus_impute_long)
hep_global = run_global_tests_from_df(hep_focus_impute_long, comp) #limma

k562_permanova_results <- run_permanova_from_long(k562_focus_impute_long %>%
  dplyr::filter(!is.na(location)))
k562_global = run_global_tests_from_df(k562_focus_impute_long, comp) #limma

hek_permanova_results <- run_permanova_from_long(hek_focus_impute_long)
hek_global = run_global_tests_from_df(hek_focus_impute_long, comp) #limma

# for "all" global set, need to meta-analyze due to covariates mattering for only some cells
permanova_meta <- meta_analyze_permanova_by_covariate(
  results_list = list(
    PBMC   = pbmc_permanova_results$adonis,
    CD34   = cd34_permanova_results$adonis,
    HEP    = hep_permanova_results$adonis,
    K562   = k562_permanova_results$adonis,
    HEK293 = hek_permanova_results$adonis
  ),
  min_k = 2
)

# Make table and figure
global_table = make_global_table(pbmc_permanova_results,cd34_permanova_results,hep_permanova_results,
                        k562_permanova_results,hek_permanova_results,permanova_meta)
vroom_write(global_table$manuscript_table,"Tables/ST2.tsv")
global_heatmap = make_global_plot(global_table[[1]])

###################
# Univariate study
###################

###################
###### PBMC
###################

pbmc_focus_ctrl_only <- pbmc_focus_impute_long %>% 
  dplyr::filter(compound == "Ctrl")
pbmc_univariate_location_stats <- calculate_volcano_stats_univariate_limma(
  df = pbmc_focus_ctrl_only,
  var_interest = "location",
  baseline_val = "Ground"
)
pbmc_hits_location <- pbmc_univariate_location_stats %>%
  filter(p_adj_bh <= 0.05)
print(glue::glue("Significant main effects for PBMC Location: {nrow(pbmc_hits_location)}"))
pbmc_location_hits = pbmc_hits_location$analyte

# Plot results
plot_volcano(pbmc_univariate_location_stats,b_target="coef",p_target = "p_adj_bh",
             save_suffix = "Figure2A")

# Save table
vroom_write(pbmc_univariate_location_stats,"Tables/ST3.tsv")

###################
###### CD34
###################

cd34_focus_ctrl_only <- cd34_focus_impute_long %>% 
  dplyr::filter(compound == "Ctrl") %>%
  dplyr::select(-dplyr::any_of("Crew_ID"))
cd34_univariate_location_stats <- calculate_volcano_stats_univariate_limma(
  df = cd34_focus_ctrl_only,
  var_interest = "location",
  baseline_val = "Ground"
)
cd34_hits_location <- cd34_univariate_location_stats %>%
  filter(p_adj_bh <= 0.05)
print(glue::glue("Significant main effects for CD34 Location: {nrow(cd34_hits_location)}"))
cd34_location_hits = cd34_hits_location$analyte

# Plot results
plot_volcano(cd34_univariate_location_stats,b_target="coef",p_target = "p_adj_bh",
             save_suffix = "Figure2B")

# Save table
vroom_write(cd34_univariate_location_stats,"Tables/ST4.tsv")

###################
###### HEP
###################

hep_focus_ctrl_only <- hep_focus_impute_long %>% 
  dplyr::filter(compound == "Ctrl") %>%
  dplyr::select(-dplyr::any_of("Crew_ID"))
hep_univariate_location_stats <- calculate_volcano_stats_univariate_limma(
  df = hep_focus_ctrl_only,
  var_interest = "location",
  baseline_val = "Ground"
)
hep_hits_location = hep_univariate_location_stats %>%
  filter(p_adj_bh <= 0.05)
print(glue::glue("Significant main effects for HEP Location: {nrow(hep_hits_location)}"))
hep_location_hits = hep_hits_location$analyte

# Plot results. No hits
plot_volcano(hep_univariate_location_stats,b_target="coef",p_target = "p_adj_bh")

# Save table
vroom_write(hep_univariate_location_stats,"Tables/ST5.tsv")

###################
###### K562
###################

k562_focus_ctrl_only <- k562_focus_impute_long %>% 
  dplyr::filter(compound == "Ctrl") %>%
  dplyr::select(-dplyr::any_of("Crew_ID"))
k562_univariate_location_stats <- calculate_volcano_stats_univariate_limma(
  df = k562_focus_ctrl_only,
  var_interest = "location",
  baseline_val = "Ground"
)
k562_hits_location = k562_univariate_location_stats %>%
  filter(p_adj_bh <= 0.05)
print(glue::glue("Significant main effects for k562 Location: {nrow(k562_hits_location)}"))
k562_location_hits = k562_hits_location$analyte

# Plot results
plot_volcano(k562_univariate_location_stats,b_target="coef",p_target = "p_adj_bh",
             save_suffix = "Figure2C")

# Save table
vroom_write(k562_univariate_location_stats,"Tables/ST6.tsv")

###################
###### HEK
###################

hek_focus_ctrl_only <- hek_focus_impute_long %>% 
  dplyr::filter(compound == "Ctrl") %>%
  dplyr::select(-dplyr::any_of("Crew_ID"))
hek_univariate_location_stats <- calculate_volcano_stats_univariate_limma(
  df = hek_focus_ctrl_only,
  var_interest = "location",
  baseline_val = "Ground"
)
hek_hits_location = hek_univariate_location_stats %>%
  filter(p_adj_bh <= 0.05)
print(glue::glue("Significant main effects for HEK Location: {nrow(hek_hits_location)}"))
hek_location_hits = hek_hits_location$analyte

# Plot results. No significant hits
plot_volcano(hek_univariate_location_stats,b_target="coef",p_target = "p_adj_bh")

# Save table
vroom_write(hek_univariate_location_stats,"Tables/ST7.tsv")

###################
###### Meta analysis of single cell results
###################

# More pure meta-analysis, ensure analyte present in min_presence data.
global_meta_stats <- calculate_global_meta_analysis(
    stats_list = list(PBMC = pbmc_univariate_location_stats,
                      CD34 = cd34_univariate_location_stats,
                      HEP = hep_univariate_location_stats,
                      K562 = k562_univariate_location_stats,
                      HEK = hek_univariate_location_stats),
    min_presence = 3
  )
tags = (global_meta_stats %>% filter(meta_p_adj_bh <= 0.05,I2 < 25))$analyte
plot_volcano(global_meta_stats,tags=tags,b_target="meta_beta",p_target = "meta_p_adj_bh",
             save_suffix = "Figure2D")

# Save table
vroom_write(global_meta_stats,"Tables/ST8.tsv")

###################
###### GSEA
###################
 
# PBMC
pbmc_gsea = check_hits_gsea(pbmc_univariate_location_stats %>% 
                              mutate(score=t_stat),minsize=5)
plot_gsea_dotplot(pbmc_gsea$hallmark, padj_cutoff = 0.25, top_n = 15, plot_title = "PBMC Hallmark GSEA (Location)",
                  save_suffix = "Figure3A1")
plot_gsea_dotplot(pbmc_gsea$canonical, padj_cutoff = 0.25, top_n = 15, plot_title = "PBMC Canonical GSEA (Location)",
                  save_suffix = "Figure3A2")

# CD34
cd34_gsea = check_hits_gsea(cd34_univariate_location_stats %>% 
                              mutate(score=t_stat),minsize=5)
plot_gsea_dotplot(cd34_gsea$hallmark, padj_cutoff = 0.25, top_n = 15, plot_title = "CD34 Hallmark GSEA (Location)",
                  save_suffix = "Figure3B1")
plot_gsea_dotplot(cd34_gsea$canonical, padj_cutoff = 0.25, top_n = 15, plot_title = "CD34 Canonical GSEA (Location)",
                  save_suffix = "Figure3B2")

# K562
k562_gsea = check_hits_gsea(k562_univariate_location_stats %>% 
                              mutate(score=t_stat),minsize=5)
plot_gsea_dotplot(k562_gsea$hallmark, padj_cutoff = 0.25, top_n = 15, plot_title = "K562 Hallmark GSEA (Location)",
                  save_suffix = "Figure3C1")
plot_gsea_dotplot(k562_gsea$canonical, padj_cutoff = 0.25, top_n = 15, plot_title = "K562 Canonical GSEA (Location)",
                  save_suffix = "Figure3C2")

# Meta
gsea_meta_location = check_hits_gsea(global_meta_stats %>% 
                            mutate(score=meta_z),minsize=15)
plot_gsea_dotplot(gsea_meta_location$hallmark, padj_cutoff = 0.25, top_n = 15, plot_title = "Meta Hallmark GSEA (Location)",
                  save_suffix = "Figure3D1")
plot_gsea_dotplot(gsea_meta_location$canonical, padj_cutoff = 0.25, top_n = 15, plot_title = "Meta Canonical GSEA (Location)",
                  save_suffix = "Figure3D2")

###################
###### Forest plots key hits
###################

# Test hits with forest plot
target_prot <- "COLEC11" 
forest_out <- plot_analyte_forest(
  stats_list = list(PBMC = pbmc_univariate_location_stats,
                    CD34 = cd34_univariate_location_stats,
                    HEP = hep_univariate_location_stats,
                    K562 = k562_univariate_location_stats,
                    HEK = hek_univariate_location_stats),
  meta_results = global_meta_stats,
  target_analyte = target_prot
)

#################
# MULTIVARIATE STUDY
#   Focusing on those hits that were diff't expressed in the univariate, ie what
#   would need to be countermeasured. Using BH as focusing the analytes makes the
#   Storey assumption invalid.
#################

###################
###### Per cell analysis
###################

###################
###### PBMC
###################

pbmc_multivariate_tx_limma_without_hits <- calculate_volcano_stats_multivariate2_limma_pureadditive(
  df = pbmc_focus_impute_long,
  strat = "compound",
  strat_vals = comp,
  space_hits = NULL)
pbmc_multivariate_tx_limma_with_hits <- calculate_volcano_stats_multivariate2_limma_pureadditive(
  df = pbmc_focus_impute_long,
  strat = "compound",
  strat_vals = comp,
  space_hits = pbmc_location_hits)

# Plot without hits results
plot_volcano(pbmc_multivariate_tx_limma_without_hits,b_target="beta_Global_KMP_Effect",p_target = "p_adj_bh_Global_KMP_Effect",
             save_suffix = "Figure4A_1")
plot_volcano(pbmc_multivariate_tx_limma_without_hits,b_target="beta_KMP_Countermeasure_Interaction",p_target = "p_adj_bh_KMP_Countermeasure_Interaction",
             save_suffix = "Figure4A_3")

# Plot with hits results
plot_volcano(pbmc_multivariate_tx_limma_with_hits,b_target="beta_Global_KMP_Effect",p_target = "p_adj_bh_Global_KMP_Effect",
             save_suffix = "Figure4A_2")
plot_volcano(pbmc_multivariate_tx_limma_with_hits,b_target="beta_KMP_Countermeasure_Interaction",p_target = "p_adj_bh_KMP_Countermeasure_Interaction",
             save_suffix = "Figure4A_4")

###################
###### CD34
###################

cd34_multivariate_tx_limma_without_hits <- calculate_volcano_stats_multivariate2_limma_pureadditive(
  df = cd34_focus_impute_long,
  strat = "compound",
  strat_vals = comp,
  space_hits = NULL)
cd34_multivariate_tx_limma_with_hits <- calculate_volcano_stats_multivariate2_limma_pureadditive(
  df = cd34_focus_impute_long,
  strat = "compound",
  strat_vals = comp,
  space_hits = cd34_location_hits)

# Plot without hits results
plot_volcano(cd34_multivariate_tx_limma_without_hits,b_target="beta_Global_KMP_Effect",p_target = "p_adj_bh_Global_KMP_Effect",
             save_suffix = "Figure4B_1")
plot_volcano(cd34_multivariate_tx_limma_without_hits,b_target="beta_KMP_Countermeasure_Interaction",p_target = "p_adj_bh_KMP_Countermeasure_Interaction",
             save_suffix = "Figure4B_3")

# Plot with hits results
plot_volcano(cd34_multivariate_tx_limma_with_hits,b_target="beta_Global_KMP_Effect",p_target = "p_adj_bh_Global_KMP_Effect",
             save_suffix = "Figure4B_2")
plot_volcano(cd34_multivariate_tx_limma_with_hits,b_target="beta_KMP_Countermeasure_Interaction",p_target = "p_adj_bh_KMP_Countermeasure_Interaction",
             save_suffix = "Figure4B_4")

###################
###### HEP
###################

hep_multivariate_tx_limma_without_hits <- calculate_volcano_stats_multivariate2_limma_pureadditive(
  df = hep_focus_impute_long,
  strat = "compound",
  strat_vals = comp,
  space_hits = NULL)
hep_multivariate_tx_limma_with_hits <- calculate_volcano_stats_multivariate2_limma_pureadditive(
  df = hep_focus_impute_long,
  strat = "compound",
  strat_vals = comp,
  space_hits = NULL)

# Plot without hits results
plot_volcano(hep_multivariate_tx_limma_without_hits,b_target="beta_Global_KMP_Effect",p_target = "p_adj_bh_Global_KMP_Effect",
             save_suffix = "Figure4C_1")
plot_volcano(hep_multivariate_tx_limma_without_hits,b_target="beta_KMP_Countermeasure_Interaction",p_target = "p_adj_bh_KMP_Countermeasure_Interaction",
             save_suffix = "Figure4C_2")

###################
###### Meta analysis without hits
###################

multivariate_stats_list_without_hits <- list(
  PBMC = pbmc_multivariate_tx_limma_without_hits,
  CD34 = cd34_multivariate_tx_limma_without_hits,
  HEP  = hep_multivariate_tx_limma_without_hits
)
meta_treatment_without_hits <- calculate_multivariate_meta_analysis(
  stats_list = multivariate_stats_list_without_hits,
  target_term = "Global_KMP_Effect",
  min_presence = 3
)
meta_interaction_without_hits <- calculate_multivariate_meta_analysis(
  stats_list = multivariate_stats_list_without_hits,
  target_term = "KMP_Countermeasure_Interaction",
  min_presence = 3
)

plot_volcano(meta_treatment_without_hits,b_target="meta_beta",p_target = "meta_p_adj_bh",
             save_suffix = "Figure4D_1")
plot_volcano(meta_interaction_without_hits,b_target="meta_beta",p_target = "meta_p_adj_bh",
             save_suffix = "Figure4D_3")
forest_out <- plot_analyte_forest(
  stats_list = multivariate_stats_list_without_hits,
  meta_results = meta_treatment_without_hits,
  target_analyte = 'TFRC',
  target_term = "Global_KMP_Effect",
  save_suffix = "Figure5A_1"
)
volc = plot_abs_volcano_hits(pbmc_focus_nonimpute,'TFRC',save_suffix=("Figure5A_2"))
meta_multivar_withouthits_gsea = check_hits_gsea(meta_treatment_without_hits %>% 
                              mutate(score=meta_z),minsize=5)

###################
###### Meta analysis with hits
###################

multivariate_stats_list_with_hits <- list(
  PBMC = pbmc_multivariate_tx_limma_with_hits,
  CD34 = cd34_multivariate_tx_limma_with_hits#,
  #HEP  = hep_multivariate_tx_limma_with_hits # no hits
)
meta_interaction_with_hits <- calculate_multivariate_meta_analysis(
  stats_list = multivariate_stats_list_with_hits,
  target_term = "KMP_Countermeasure_Interaction",
  min_presence = 2
)
plot_volcano(meta_interaction_with_hits,b_target="meta_beta",p_target = "meta_p_adj_bh",
             save_suffix = "Figure4D_4")
forest_out <- plot_analyte_forest(
  stats_list = multivariate_stats_list_with_hits,
  meta_results = meta_interaction_with_hits,
  target_analyte = 'CTSC',
  target_term = "KMP_Countermeasure_Interaction",
  save_suffix = "Figure5B_1"
)
volc = plot_abs_volcano_hits(pbmc_focus_nonimpute,'CTSC',save_suffix = "Figure5B_2")

meta_treatment_with_hits <- calculate_multivariate_meta_analysis(
  stats_list = multivariate_stats_list_with_hits,
  target_term = "Global_KMP_Effect",
  min_presence = 2
)
plot_volcano(meta_treatment_with_hits,b_target="meta_beta",p_target = "meta_p_adj_bh",
             save_suffix = "Figure4D_2")
volc = plot_abs_volcano_hits(pbmc_focus_nonimpute,'CTSC')

