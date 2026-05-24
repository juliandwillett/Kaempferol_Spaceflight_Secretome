##################
# TO DO
##### Make all figures color-blind friendly.
##################

source("Functions_052226.R")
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
pbmc_permanova_results = run_permanova_from_long(pbmc_focus_impute_long)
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

# Make table and figure from PERMANOVA
global_table = make_global_table(pbmc_permanova_results,cd34_permanova_results,hep_permanova_results,
                        k562_permanova_results,hek_permanova_results,permanova_meta)
vroom_write(global_table$manuscript_table,"Tables/ST2.tsv")
global_heatmap = make_global_plot(global_table[[1]])

# Make table from limma fry results
out_df = merge_limma_fry_results(list(pbmc_global,cd34_global,hep_global,k562_global,hek_global))

###################
# Univariate study
###################

###################
###### PBMC
###################

pbmc_focus_ctrl_only <- pbmc_focus_impute_long %>% 
  dplyr::filter(compound == "Ctrl")
uni_pbmc_exclude = identify_analytes_under_percent_missing(pbmc_focus_nonimpute %>% filter(compound == "Ctrl"),
  min_defined,condition="group_wise")
pbmc_univariate_location_stats <- calculate_volcano_stats_univariate_limma(
  df = pbmc_focus_ctrl_only %>% filter(analyte %notin% uni_pbmc_exclude),
  var_interest = "location",
  baseline_val = "Ground"
) # qvalue not appropriate, non-uniform p value distribution
pbmc_hits_location <- pbmc_univariate_location_stats %>%
  filter(p_adj_bh <= 0.05)
print(glue::glue("Significant main effects for PBMC Location: {nrow(pbmc_hits_location)}"))
pbmc_location_hits = pbmc_hits_location$analyte

# Plot/view results
View(plot_volcano(pbmc_univariate_location_stats,b_target="coef",p_target = "p_adj_bh",
             save_suffix = "Figure2A"))
View(pbmc_univariate_location_stats %>% filter(p_adj_bh <= 0.05,coef < 0))

# Save table
vroom_write(pbmc_univariate_location_stats,"Tables/ST3.tsv")

###################
###### CD34
###################

cd34_focus_ctrl_only <- cd34_focus_impute_long %>% 
  dplyr::filter(compound == "Ctrl") %>%
  dplyr::select(-dplyr::any_of("Crew_ID"))
uni_cd34_exclude = identify_analytes_under_percent_missing(cd34_focus_nonimpute %>% filter(compound == "Ctrl"),
                                                           min_defined,condition="group_wise")
cd34_univariate_location_stats <- calculate_volcano_stats_univariate_limma(
  df = cd34_focus_ctrl_only %>% filter(analyte %notin% uni_cd34_exclude),
  var_interest = "location",
  baseline_val = "Ground"
)
cd34_hits_location <- cd34_univariate_location_stats %>%
  filter(p_adj_bh <= 0.05)
print(glue::glue("Significant main effects for CD34 Location: {nrow(cd34_hits_location)}"))
cd34_location_hits = cd34_hits_location$analyte

# Plot results
View(plot_volcano(cd34_univariate_location_stats,b_target="coef",p_target = "p_adj_bh",
             save_suffix = "Figure2B"))

# Save table
vroom_write(cd34_univariate_location_stats,"Tables/ST4.tsv")

###################
###### HEP
###################

hep_focus_ctrl_only <- hep_focus_impute_long %>% 
  dplyr::filter(compound == "Ctrl") %>%
  dplyr::select(-dplyr::any_of("Crew_ID"))
uni_hep_exclude = identify_analytes_under_percent_missing(hep_focus_nonimpute %>% filter(compound == "Ctrl"),
                                                           min_defined,condition="group_wise")
hep_univariate_location_stats <- calculate_volcano_stats_univariate_limma(
  df = hep_focus_ctrl_only %>% filter(analyte %notin% uni_hep_exclude),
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
uni_k562_exclude = identify_analytes_under_percent_missing(k562_focus_nonimpute %>% filter(compound == "Ctrl"),
                                                          min_defined,condition="group_wise")
k562_univariate_location_stats <- calculate_volcano_stats_univariate_limma(
  df = k562_focus_ctrl_only %>% filter(analyte %notin% uni_k562_exclude),
  var_interest = "location",
  baseline_val = "Ground"
)
k562_hits_location = k562_univariate_location_stats %>%
  filter(p_adj_bh <= 0.05)
print(glue::glue("Significant main effects for k562 Location: {nrow(k562_hits_location)}"))
k562_location_hits = k562_hits_location$analyte

# Plot results
View(plot_volcano(k562_univariate_location_stats,b_target="coef",p_target = "p_adj_bh",
             save_suffix = "Figure2C"))

# Save table
vroom_write(k562_univariate_location_stats,"Tables/ST6.tsv")

###################
###### HEK
###################

hek_focus_ctrl_only <- hek_focus_impute_long %>% 
  dplyr::filter(compound == "Ctrl") %>%
  dplyr::select(-dplyr::any_of("Crew_ID"))
uni_hek_exclude = identify_analytes_under_percent_missing(hek_focus_nonimpute %>% filter(compound == "Ctrl"),
                                                           min_defined,condition="group_wise")
hek_univariate_location_stats <- calculate_volcano_stats_univariate_limma(
  df = hek_focus_ctrl_only %>% filter(analyte %notin% uni_hek_exclude),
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
    stats_list = list(PBMC = pbmc_univariate_location_stats %>% filter(analyte %notin% uni_pbmc_exclude),
                      CD34 = cd34_univariate_location_stats %>% filter(analyte %notin% uni_cd34_exclude),
                      HEP = hep_univariate_location_stats %>% filter(analyte %notin% uni_hep_exclude),
                      K562 = k562_univariate_location_stats %>% filter(analyte %notin% uni_k562_exclude),
                      HEK = hek_univariate_location_stats %>% filter(analyte %notin% uni_hek_exclude)),
    min_presence = 3
  ) # non uniform p value distribution, so qvalue not appropriate
tags = (global_meta_stats %>% filter(meta_p_adj_bh <= 0.05,I2 < 25))$analyte
View(plot_volcano(global_meta_stats,tags=tags,b_target="meta_beta",p_target = "meta_p_adj_bh",
             save_suffix = "Figure2D"))
View(global_meta_stats %>% filter(meta_p_adj_bh <= 0.05,I2 < 25))
meta_uni_location_hits = global_meta_stats %>% filter(meta_p_adj_bh <= 0.05,I2 < 25)

# Save table
vroom_write(global_meta_stats,"Tables/ST8.tsv")

###################
###### GSEA
###################
 
# PBMC
pbmc_gsea = check_hits_gsea(pbmc_univariate_location_stats %>% filter(analyte %notin% uni_pbmc_exclude) %>%
                              mutate(score=t_stat),minsize=5)
pbmc_gsea_plt = (plot_gsea_dotplot(pbmc_gsea$hallmark %>% add_row(pbmc_gsea$canonical) %>% add_row(pbmc_gsea$go_bp), 
                  padj_cutoff = 0.25, top_n = 15, plot_title = "PBMC GSEA (Location)",
                  save_suffix = "Figure3A1"))

# CD34
cd34_gsea = check_hits_gsea(cd34_univariate_location_stats %>% filter(analyte %notin% uni_cd34_exclude) %>%
                              mutate(score=t_stat),minsize=5)
cd34_gsea_plt = (plot_gsea_dotplot(cd34_gsea$hallmark %>% add_row(cd34_gsea$canonical) %>% add_row(cd34_gsea$go_bp), 
                       padj_cutoff = 0.25, top_n = 15, plot_title = "CD34 GSEA (Location)",
                  save_suffix = "Figure3B1"))

# Hep
hep_gsea = check_hits_gsea(hep_univariate_location_stats %>% filter(analyte %notin% uni_hep_exclude) %>%
  mutate(score=t_stat),minsize=5)
hep_gsea_plt = (plot_gsea_dotplot(hep_gsea$hallmark %>% add_row(hep_gsea$canonical) %>% add_row(hep_gsea$go_bp), 
  padj_cutoff = 0.25, top_n = 15, plot_title = "HEP GSEA (Location)",
  save_suffix = "Figure3C1"))

# K562
k562_gsea = check_hits_gsea(k562_univariate_location_stats %>% filter(analyte %notin% uni_k562_exclude) %>%
                              mutate(score=t_stat),minsize=5)
k562_gsea_plt = (plot_gsea_dotplot(k562_gsea$hallmark %>% add_row(k562_gsea$canonical) %>% add_row(k562_gsea$go_bp), 
                       padj_cutoff = 0.25, top_n = 15, plot_title = "K562 GSEA (Location)",
                  save_suffix = "Figure3D1"))

# HEK
hek_gsea = check_hits_gsea(hek_univariate_location_stats %>% filter(analyte %notin% uni_hek_exclude) %>%
  mutate(score=t_stat),minsize=5)
hek_gsea_plt = (plot_gsea_dotplot(hek_gsea$hallmark %>% add_row(hek_gsea$canonical) %>% add_row(hek_gsea$go_bp), 
  padj_cutoff = 0.25, top_n = 15, plot_title = "HEK GSEA (Location)",
  save_suffix = "Figure3E1"))

# Meta
gsea_meta_location = check_hits_gsea(global_meta_stats %>% filter(I2 < 25) %>%
                            mutate(score=meta_z),minsize=15)
meta_gsea_plt = (plot_gsea_dotplot(gsea_meta_location$hallmark %>% add_row(gsea_meta_location$canonical) %>% add_row(gsea_meta_location$go_bp), 
                  padj_cutoff = 0.25, top_n = 15, plot_title = "Meta GSEA (Location)",
                  save_suffix = "Figure3F1"))

###################
###### Forest plots key hits
###################

# Test hits with forest plot
# target_prot <- "COLEC11" 
# forest_out <- plot_analyte_forest(
#   stats_list = list(PBMC = pbmc_univariate_location_stats,
#                     CD34 = cd34_univariate_location_stats,
#                     HEP = hep_univariate_location_stats,
#                     K562 = k562_univariate_location_stats,
#                     HEK = hek_univariate_location_stats),
#   meta_results = global_meta_stats,
#   target_analyte = target_prot
# )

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
  space_hits = NULL) # more hits for location than control only study
pbmc_multivariate_tx_limma_with_hits <- calculate_volcano_stats_multivariate2_limma_pureadditive(
  df = pbmc_focus_impute_long,
  strat = "compound",
  strat_vals = comp,
  space_hits = pbmc_location_hits)
pbmc_multi_tx_wo_hits = pbmc_multivariate_tx_limma_without_hits %>% filter(p_adj_bh_Global_KMP_Effect <= 0.05) #1
pbmc_multi_loc_wo_hits = pbmc_multivariate_tx_limma_without_hits %>% filter(p_adj_bh_Location_Effect_AllSamples <= 0.05) #69

# Plot results for tx effect
res <- plot_volcano_multi(
  volcano_list = list(
    "Overall KMP effect" = pbmc_multivariate_tx_limma_without_hits,
    "Spaceflight-focused Changes" = pbmc_multivariate_tx_limma_with_hits
  ),
  b_target = "beta_Global_KMP_Effect",p_target = "p_adj_bh_Global_KMP_Effect",
  tags = NULL,label_n = 15,plot_title = "Compound-associated analyte changes",
  save_suffix = "Figure4A")

# Plot results for interaction effect
res <- plot_volcano_multi(
  volcano_list = list(
    "Overall KMP effect" = pbmc_multivariate_tx_limma_without_hits,
    "Spaceflight-focused Changest" = pbmc_multivariate_tx_limma_with_hits
  ),
  b_target = "beta_KMP_Countermeasure_Interaction",
  p_target = "p_adj_bh_KMP_Countermeasure_Interaction",
  tags = NULL,label_n = 15,plot_title = "Interaction-associated analyte changes",
  save_suffix = "Figure4B")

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

# Plot tx effect
res <- plot_volcano_multi(
  volcano_list = list(
    "Overall KMP effect" = cd34_multivariate_tx_limma_without_hits,
    "Spaceflight-focused Changes" = cd34_multivariate_tx_limma_with_hits
  ),
  b_target = "beta_Global_KMP_Effect",p_target = "p_adj_bh_Global_KMP_Effect",
  tags = NULL,label_n = 15,plot_title = "Compound-associated analyte changes",
  save_suffix = "SF3A")

# Plot interaction effect
res <- plot_volcano_multi(
  volcano_list = list(
    "Overall KMP effect" = cd34_multivariate_tx_limma_without_hits,
    "Spaceflight-focused Changest" = cd34_multivariate_tx_limma_with_hits
  ),
  b_target = "beta_KMP_Countermeasure_Interaction",
  p_target = "p_adj_bh_KMP_Countermeasure_Interaction",
  tags = NULL,label_n = 15,plot_title = "Interaction-associated analyte changes",
  save_suffix = "SF3B")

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

# Plot tx effect
res <- plot_volcano_multi(
  volcano_list = list(
    "Overall KMP effect" = hep_multivariate_tx_limma_without_hits,
    "Spaceflight-focused Changes" = NULL
  ),
  b_target = "beta_Global_KMP_Effect",p_target = "p_adj_bh_Global_KMP_Effect",
  tags = NULL,label_n = 15,plot_title = "Compound-associated analyte changes",
  save_suffix = "SF3C")

# Plot interaction effect
res <- plot_volcano_multi(
  volcano_list = list(
    "Overall KMP effect" = hep_multivariate_tx_limma_without_hits,
    "Spaceflight-focused Changest" = NULL
  ),
  b_target = "beta_KMP_Countermeasure_Interaction",
  p_target = "p_adj_bh_KMP_Countermeasure_Interaction",
  tags = NULL,label_n = 15,plot_title = "Interaction-associated analyte changes",
  save_suffix = "SF3D")

###################
###### Meta analysis without hits
###################

# Organize without hits data
multivariate_stats_list_without_hits <- list(
  PBMC = pbmc_multivariate_tx_limma_without_hits,
  CD34 = cd34_multivariate_tx_limma_without_hits,
  HEP  = hep_multivariate_tx_limma_without_hits
)
meta_location_without_hits <- calculate_multivariate_meta_analysis(
  stats_list = multivariate_stats_list_without_hits,
  target_term = "Location_Effect_AllSamples",
  min_presence = 3,i2_cut=25
) # 22 hits
meta_treatment_without_hits <- calculate_multivariate_meta_analysis(
  stats_list = multivariate_stats_list_without_hits,
  target_term = "Global_KMP_Effect",
  min_presence = 3,i2_cut=25
)
meta_multivar_tx_wohits = meta_treatment_without_hits %>% filter(meta_p_adj_bh <= 0.05)
meta_treatment_with_hits <- calculate_multivariate_meta_analysis(
  stats_list = multivariate_stats_list_with_hits,
  target_term = "Global_KMP_Effect",
  min_presence = 2,i2_cut=25
)
meta_interaction_without_hits <- calculate_multivariate_meta_analysis(
  stats_list = multivariate_stats_list_without_hits,
  target_term = "KMP_Countermeasure_Interaction",
  min_presence = 3,i2_cut=25
)

# Organize with hits data. No hits with HEP. Only CTSC overlaps.
multivariate_stats_list_with_hits <- list(
  PBMC = pbmc_multivariate_tx_limma_with_hits,
  CD34 = cd34_multivariate_tx_limma_with_hits)
meta_interaction_with_hits <- calculate_multivariate_meta_analysis(
  stats_list = multivariate_stats_list_with_hits,
  target_term = "KMP_Countermeasure_Interaction",
  min_presence = 2,i2_cut=25
)
meta_multivar_int_whits = meta_interaction_with_hits %>% filter(meta_p_adj_bh <= 0.05)

# Plot results for tx effect
res <- plot_volcano_multi(
  volcano_list = list(
    "Overall KMP effect" = meta_treatment_without_hits,
    "Spaceflight-focused Changes" = meta_treatment_with_hits
  ),
  b_target = "meta_beta",p_target = "meta_p_adj_bh",
  tags = NULL,label_n = 15,plot_title = "Compound-associated analyte changes",
  save_suffix = "Figure4C")

# Plot results for interaction effect
res <- plot_volcano_multi(
  volcano_list = list(
    "Overall KMP effect" = meta_interaction_without_hits,
    "Spaceflight-focused Changes" = meta_interaction_with_hits
  ),
  b_target = "meta_beta",p_target = "meta_p_adj_bh",
  tags = NULL,label_n = 15,plot_title = "Compound-associated analyte changes",
  save_suffix = "Figure4D")

# Plot results for location effect in multivariate meta analysis
res <- plot_volcano_multi(
  volcano_list = list(
    "Overall Spaceflight effect" = meta_location_without_hits,
    "Spaceflight-focused Changes" = NULL
  ),
  b_target = "meta_beta",p_target = "meta_p_adj_bh",
  tags = NULL,label_n = 15,plot_title = "Spaceflight-associated analyte changes",
  save_suffix = "Supplemental_Figure4")

# Plot the meta-analysis hits for general analysis hit
forest_out <- plot_analyte_forest(
  stats_list = multivariate_stats_list_without_hits,
  meta_results = meta_treatment_without_hits,
  target_analyte = 'TFRC',
  target_term = "Global_KMP_Effect",
  save_suffix = "Figure5A_1"
)
volc = plot_abs_volcano_hits(pbmc_focus_nonimpute,'TFRC',save_suffix=("Figure5A_2"))

# Plot the meta analysis hit for space hit
forest_out <- plot_analyte_forest(
  stats_list = multivariate_stats_list_with_hits,
  meta_results = meta_interaction_with_hits,
  target_analyte = 'CTSC',
  target_term = "KMP_Countermeasure_Interaction",
  save_suffix = "Figure5B_1"
)
volc = plot_abs_volcano_hits(pbmc_focus_nonimpute,'CTSC',save_suffix = "Figure5B_2")

## gsea. Only on general meta, due to few signals left in interaction analysis
# tx effect, GO BP hit for 0.249 so not shown
# meta_multivar_withouthits_gsea = check_hits_gsea(meta_treatment_without_hits %>% 
#   mutate(score=meta_z),minsize=5)
# interaction effect, no hits
# meta_multivar_withouthits_gsea = check_hits_gsea(meta_interaction_without_hits %>%
#   mutate(score=meta_z),minsize=5)

###################
###### Sensitivity testing
###################

# Check for PBMC and meta reproducibility
pbmc_meta_nohits_sens = leave_mission_out_multi(pbmc_focus_impute,pbmc_focus_nonimpute,
  cd34_multivariate_tx_limma_without_hits,hep_multivariate_tx_limma_without_hits,
  min_defined,comp)
meta_hits_sens = 
fst_sig = pbmc_loo[["Fram2"]] %>% filter(p_adj_bh_Global_KMP_Effect <= 0.05)

# do for interaction on space hits
pbmc_meta_hits_sens = leave_mission_out_hits(pbmc_focus_impute,pbmc_focus_nonimpute,
  cd34_multivariate_tx_limma_with_hits)
# non sensitivity test results object: meta_multivar_int_whits

# Values of these analytes by mission are covered in Figure 5A+B)

# Plot of the results of the analyses above
plot_leave_one_mission_out(
  leave_obj = pbmc_meta_nohits_sens,
  target_analyte = "TFRC",
  save_suffix = "Supp_Fig_5A"
)
plot_leave_one_mission_out_hits(
  leave_obj = pbmc_meta_hits_sens,
  target_analyte = "CTSC",
  save_suffix = "Supp_Fig_5B"
)

# save data
writexl::write_xlsx(
  pbmc_meta_nohits_sens,
  path = "Tables/ST9.xlsx"
)
writexl::write_xlsx(
  pbmc_meta_hits_sens,
  path = "Tables/ST10.xlsx"
)

###
# Alter the multivariate model for sensitivity testing
# 
sens_stats_pbmc <- run_limma_sensitivity_models(
  df = pbmc_focus_impute_long,
  strat = "compound",
  strat_vals = comp,
  space_hits = NULL
)
sens_stats_cd34 <- run_limma_sensitivity_models(
  df = cd34_focus_impute_long,
  strat = "compound",
  strat_vals = comp,
  space_hits = NULL
)
sens_stats_hep <- run_limma_sensitivity_models(
  df = hep_focus_impute_long,
  strat = "compound",
  strat_vals = comp,
  space_hits = NULL
)
tfrc_sens = sens_testing_KMP(sens_stats_pbmc,sens_stats_cd34,sens_stats_hep)
# TFRC significant for all models

# for interaction effect
pbmc_sens <- run_limma_sensitivity_models(
  df = pbmc_focus_impute_long,
  strat = "compound",
  strat_vals = comp,
  space_hits = pbmc_location_hits
)
cd34_sens <- run_limma_sensitivity_models(
  df = cd34_focus_impute_long,
  strat = "compound",
  strat_vals = comp,
  space_hits = cd34_location_hits
)
ctsc_sens = sens_testing_int(pbmc_sens,cd34_sens)
# still sig only in primary mission plate and mission only models, but effect size
#.  and direction roughly the same in all models. So including the mission helps
#.  control variance.

###################
###### Organize hits for annotation
###################

####
# Organize hits for co-authors to help annotate
  # Focus on R+1 vs pre to more closely match our design (ground vs postflight)
  # SOMA: https://soma.weill.cornell.edu/apps/SOMA_Browser/
  ### Human Gene Expression - single analyte comparison
  # SOMA: I4 MultiOme RNA R+1 vs all preflight direction + q value for PBMCs
  # SOMA: I4 Spatial Skin Outer epidermis (OE) Post vs Pre direction + Q value
  # SOMA: I4 Cell Free RNA FP1 R+1 vs all preflight direction + Q value
  # SOMA: NASA Twin Study: Post-Flight vs Pre-flight CD4 direction + Q value
  # SOMA: JAXA cell free RNA Pre vs Post direction + Q value
  ### I4 Plasma Proteomics: Immediate Postflight vs Preflight direction + Qvalue
  ### I4 Plasma Exosome: Immediate Postflight vs Preflight direction + Qvalue
  ### Cytokines (if available)

# Literature: protein function in inflammatory/immunology. Known spaceflight assoc

# SOMA: GSEA comparison.
# Pathway Enrichment Comparison
### Top pathways for differential expression. 
# I4_cfRNA dataset, R+1 vs all preflight
# I4_Multiome_RNA, R+1 vs all preflight
# I4_SpatialSkinTranscriptome, All_PostvsPre
# JAXA CFE cfRNA, Pre vs Post
# NASATwins_RNASeq, Post-Flight vs Ground

cols_to_annotate = c("Comments","I4_Multi_RNA_Log2FC", "I4_Multi_RNA_Q","I4_Skin_OE_Log2FC", 
  "I4_Skin_OE_Q","I4_Skin_OEIE_Log2FC", "I4_Skin_OEIE_Q","I4_cfRNA_Log2FC", "I4_cfRNA_Q",
  "Twin_Log2FC", "Twin_Q","JAXA_Log2FC", "JAXA_Q","Proteome_Log2FC", "Proteome_Q",
  "Exosome_Log2FC", "Exosome_Q","Literature")
annotate_analyte_df = data.frame(Analyte = character(),Cell=character(),Log2FC=numeric(),
                         Q=numeric()) %>%
  add_row(Analyte=pbmc_hits_location$analyte,Cell="Univar_PBMC_Loc",Log2FC=pbmc_hits_location$coef,Q=pbmc_hits_location$p_adj_bh) %>%
  add_row(Analyte=cd34_hits_location$analyte,Cell="Univar_CD34_Loc",Log2FC=cd34_hits_location$coef,Q=cd34_hits_location$p_adj_bh) %>%
  add_row(Analyte=k562_hits_location$analyte,Cell="Univar_K562_Loc",Log2FC=k562_hits_location$coef,Q=k562_hits_location$p_adj_bh) %>%
  add_row(Analyte=meta_uni_location_hits$analyte,Cell='Univar_Meta_Loc',Log2FC=meta_uni_location_hits$meta_beta,Q=meta_uni_location_hits$meta_p_adj_bh) %>%
  add_row(Analyte=pbmc_multi_tx_wo_hits$analyte,Cell="Multivar_PBMC_WoHits_Tx",Log2FC=pbmc_multi_tx_wo_hits$beta_Global_KMP_Effect,Q=pbmc_multi_tx_wo_hits$p_adj_bh_Global_KMP_Effect) %>%
  add_row(Analyte=pbmc_multi_loc_wo_hits$analyte,Cell="Multivar_PBMC_WoHits_Loc",Log2FC=pbmc_multi_loc_wo_hits$beta_Location_Effect_AllSamples,Q=pbmc_multi_loc_wo_hits$p_adj_bh_Location_Effect_AllSamples) %>%
  add_row(Analyte=meta_multivar_loc_wohits$analyte,Cell="Multivar_Meta_WoHits_Loc",Log2FC=meta_multivar_loc_wohits$meta_beta,Q=meta_multivar_loc_wohits$meta_p_adj_bh) %>%
  add_row(Analyte=meta_multivar_tx_wohits$analyte,Cell="Multivar_Meta_WoHits_Tx",Log2FC=meta_multivar_tx_wohits$meta_beta,Q=meta_multivar_tx_wohits$meta_p_adj_bh) %>%
  add_row(Analyte=meta_multivar_int_whits$analyte,Cell="Multivar_Meta_WHits_Int",Log2FC=meta_multivar_int_whits$meta_beta,Q=meta_multivar_int_whits$meta_p_adj_bh) %>%
  add_row(Analyte=fst_sig$analyte,Cell='Multivar_PBMC_SensNoFram2_WoHits_Tx',Log2FC=fst_sig$beta_Global_KMP_Effect,Q=fst_sig$p_adj_bh_Global_KMP_Effect) %>%
  arrange(Analyte) %>%
  mutate(Direction = case_when(Log2FC > 0 ~ "Up",Log2FC < 0 ~ "Down",TRUE ~ "Zero")) %>%
  group_by(Analyte,Direction) %>%
  summarise(Cell = paste(unique(Cell), collapse = "; "),Log2FC = first(Log2FC),
    Q = min(Q, na.rm = TRUE),.groups = "drop") %>%
  mutate(!!!setNames(rep(list(NA), length(cols_to_annotate)), cols_to_annotate)) %>%
  select(Analyte, Cell, Log2FC, Q,all_of(cols_to_annotate)) %>%
  arrange(Analyte)
vroom_write(annotate_analyte_df,"single_analyte_to_annotate.tsv")
write_excel_csv(annotate_analyte_df,"single_analyte_to_annotate.csv")

# (uni) pbmc, cd34, hep, k562, hek293, meta. No multi sig
gsea_df = data.frame(Pathway=character(),Cell=character(),NES=numeric(),Padj=numeric()) %>%
  add_row(Pathway=pbmc_gsea_plt$pathway,Cell="PBMC",NES=pbmc_gsea_plt$NES,Padj=pbmc_gsea_plt$padj) %>%
  add_row(Pathway=cd34_gsea_plt$pathway,Cell="CD34",NES=cd34_gsea_plt$NES,Padj=cd34_gsea_plt$padj) %>%
  add_row(Pathway=hep_gsea_plt$pathway,Cell='HEP',NES=hep_gsea_plt$NES,Padj=hep_gsea_plt$padj) %>%
  add_row(Pathway=k562_gsea_plt$pathway,Cell='K562',NES=k562_gsea_plt$NES,Padj=k562_gsea_plt$padj) %>%
  add_row(Pathway=hek_gsea_plt$pathway,Cell='HEK293',NES=hek_gsea_plt$NES,Padj=hek_gsea_plt$padj) %>%
  add_row(Pathway=meta_gsea_plt$pathway,Cell='Meta',NES=meta_gsea_plt$NES,Padj=meta_gsea_plt$padj) %>%
  arrange(Pathway) %>%
  mutate(Direction = case_when(NES > 0 ~ "Up",NES < 0 ~ "Down",TRUE ~ "Zero")) %>%
  group_by(Pathway,Direction) %>%
  summarise(Cell = paste(unique(Cell), collapse = "; "),NES = first(NES),
            Padj = min(Padj, na.rm = TRUE),.groups = "drop")
vroom_write(gsea_df,"gsea_to_annotate.tsv")
