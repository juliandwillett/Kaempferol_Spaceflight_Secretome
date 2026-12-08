# ---- Figure export helper (Cell Press / Molecular Cell) ----
# Saves every figure twice: a vector PDF (preferred for submission; sharp at
# any size) and a 1,000 DPI LZW-compressed TIFF (line-art standard) as backup.
# Takes the same arguments as ggsave(), so calls only change in name.
# The extension in `filename` is ignored; any `dpi` passed in is ignored.
save_fig <- function(filename, plot = ggplot2::last_plot(), width, height,
                     units = "in", dpi = NULL, bg = "white", ...) {
  stem <- tools::file_path_sans_ext(filename)
  ggplot2::ggsave(paste0(stem, ".pdf"), plot = plot, width = width,
                  height = height, units = units, device = grDevices::cairo_pdf,
                  bg = bg, ...)
  ggplot2::ggsave(paste0(stem, ".tiff"), plot = plot, width = width,
                  height = height, units = units, dpi = 1000,
                  compression = "lzw", bg = bg, ...)
  invisible(stem)
}

meta_cols = c("plate_barcode","well_id","Crew_ID","location","compound",
              "Mission","sample_name","cell_type","nomic_sample_id",
              "sample_dilution","sample_comments","sample_passed_qc",
              "Protein Name:","Sample_name","plate_name","sample_well",
              'sname')
nomic_to_hgnc <- c(
  "4-1BB" = "TNFRSF9", "Activin A" = "INHBA", "ADAM17 (TACE)" = "ADAM17",
  "Adiponectin" = "ADIPOQ", "AITRL (GITR Ligand)" = "TNFSF18", "Amyloid beta" = "APP",
  "Angiopoietin-1" = "ANGPT1", "BCMA (TNFRSF17)" = "TNFRSF17", "Beta ig-h3 (TGFBI)" = "TGFBI",
  "C5/C5a" = "C5", "Calbindin" = "CALB1", "CD267 (TACI)" = "TNFRSF13B",
  "CD276 (B7-H3)" = "CD276", "CD80 (B7-1)" = "CD80", "CD86 (B7-2)" = "CD86",
  "Chymase" = "CMA1", "Cytochrome C" = "CYCS", "DPP4 (CD26)" = "DPP4",
  "E-Selectin (CD62E)" = "SELE", "Endoglin (CD105)" = "ENG", "FAS-L" = "FASLG",
  "FGF-7 (KGF)" = "FGF7", "FGFR3 (IIIc)" = "FGFR3", "FLRG (FSTL3)" = "FSTL3",
  "Flt-3 Ligand" = "FLT3LG", "Galectin-1" = "LGALS1", "Galectin-3" = "LGALS3",
  "Galectin-9" = "LGALS9", "G-CSF" = "CSF3", "GDF-11 (BMP-11)" = "GDF11",
  "GDF-15 (MIC-1)" = "GDF15", "GM-CSF" = "CSF2", "Granzyme B" = "GZMB",
  "Growth Hormone (Somatotropin)" = "GH1", "HGF R (c-MET)" = "MET", "ICOSL (B7-H2)" = "ICOSLG",
  "IFN alpha 2 (alpha 2b)" = "IFNA2", "IFN beta" = "IFNB1", "IFN-epsilon" = "IFNE",
  "IFN gamma" = "IFNG", "IGF-1" = "IGF1", "IL-12 p35" = "IL12A",
  "IL-12 p40" = "IL12B", "IL-12 p70" = "IL12A", "IL-15/IL-15R alpha complex" = "IL15",
  "IL-1 alpha" = "IL1A", "IL-1 beta" = "IL1B", "IL-1 R1" = "IL1R1",
  "IL-1 R2" = "IL1R2", "IL-1 RA/RN" = "IL1RN", "Kit (CD117)" = "KIT",
  "Leptin" = "LEP", "LOX1 (OLR1)" = "OLR1", "L-selectin (CD62L)" = "SELL",
  "MBL2 (MBP1)" = "MBL2", "M-CSF" = "CSF1", "M-CSF R (CD115)" = "CSF1R",
  "Oncostatin M (OSM)" = "OSM", "Osteoactivin (GPNMB)" = "GPNMB", "Osteopontin (OPN)" = "SPP1",
  "PCOLCE (PCPE1)" = "PCOLCE", "PD-1" = "PDCD1", "PDGF-BB" = "PDGFB",
  "PD-L1 (B7-H1)" = "CD274", "PTX3 (Pentraxin 3)" = "PTX3", "Resistin" = "RETN",
  "SLAMF1 (CD150)" = "SLAMF1", "ST2 (IL-33R)" = "IL1RL1", "TGF-beta 1 (LAP domain in precursor)" = "TGFB1",
  "TGF-beta 1 (total)" = "TGFB1", "TGF R1 (ALK5)" = "TGFBR1", "TGF R2" = "TGFBR2",
  "Thrombomodulin" = "THBD", "Thrombospondin-1" = "THBS1", "Tie-2" = "TEK",
  "Tissue Factor (TF)" = "F3", "TNF alpha" = "TNF", "TNF beta" = "LTA",
  "TNF RI" = "TNFRSF1A", "TNF RII" = "TNFRSF1B", "TNF RIII (Lymphotoxin Beta R)" = "LTBR",
  "TNFRSF18 (GITR)" = "TNFRSF18", "TNFRSF4 (OX40)" = "TNFRSF4", "TPO (Thrombopoietin)" = "THPO",
  "TRAIL R1" = "TNFRSF10A", "TWEAK" = "TNFSF12", "TWEAK R (CD266)" = "TNFRSF12A",
  "uPA" = "PLAU", "uPA R" = "PLAUR", "VEGF-A (165)" = "VEGFA",
  "VEGF Receptor 2 (Flk-1)" = "KDR", "WISP-1 (CCN4)" = "CCN4", "XCL1 (Lymphotactin)" = "XCL1"
)
get_analyte_cols = function(df) {
  setdiff(names(df), intersect(meta_cols, names(df)))
}
make_master_table = function(process) {
  if (process == "non_imputed") {
    # ie the "masked" dataset
    file1 = "25-00190.1_2025-08-28_791_25-00190.1 (Cornell)_1474__report_zip/excel/Nomic_Results_25-00190.1_(Cornell)_pg_ml_2025.08.28_colrenamed.xlsx"
    file2 = "25-00190.2_2025-10-07_881_25-00190.2 (Cornell)_1627__report_zip/excel/Nomic_Results_25-00190.2_(Cornell)_pg_ml_2025.10.07_colrenamed.xlsx"
  }else if (process == "imputed") {
    file1 = "25-00190.1_2025-08-28_791_25-00190.1 (Cornell)_1474__report_zip/excel/Nomic_Results_25-00190.1_(Cornell)_imputed_pg_ml_2025.08.28_colrenamed.xlsx"
    file2 = "25-00190.2_2025-10-07_881_25-00190.2 (Cornell)_1627__report_zip/excel/Nomic_Results_25-00190.2_(Cornell)_imputed_pg_ml_2025.10.07_colrenamed.xlsx"
  }else if (process == "normalized") {
    file1 = "25-00190.1_2025-08-28_791_25-00190.1 (Cornell)_1474__report_zip/excel/Nomic_Results_25-00190.1_(Cornell)_Normalized_nELISA_Signal_2025.08.28_colrenamed.xlsx"
    file2 = "25-00190.2_2025-10-07_881_25-00190.2 (Cornell)_1627__report_zip/excel/Nomic_Results_25-00190.2_(Cornell)_Normalized_nELISA_Signal_2025.10.07_colrenamed.xlsx"
  }else if (process == "raw_nfi") {
    file1 = "25-00190.1_2025-08-28_791_25-00190.1 (Cornell)_1474__report_zip/excel/Nomic_Results_25-00190.1_(Cornell)_nELISA_Signal_2025.08.28_colrenamed.xlsx"
    file2 = "25-00190.2_2025-10-07_881_25-00190.2 (Cornell)_1627__report_zip/excel/Nomic_Results_25-00190.2_(Cornell)_nELISA_Signal_2025.10.07_colrenamed.xlsx"
  }
  table1 = read_xlsx(file1,skip = 6)
  table1 = table1 %>% mutate(across(all_of(get_analyte_cols(table1)), as.numeric))
  table2 = read_xlsx(file2,skip = 6)
  table2 = table2 %>% mutate(across(all_of(get_analyte_cols(table2)), as.numeric)) %>%
    rename(sample_name = Sample_name)
  bind_rows(table1, table2) %>% change_mission_name() %>%
    filter(is.na(sample_comments) | sample_comments == "") %>%
    mutate(
      sample_name = str_to_lower(str_squish(sample_name)),
      sname = paste(plate_barcode, well_id, location, compound, Mission, sep="_")
    ) %>%
    mutate(compound = ifelse(compound == "Lunar regolith","Lunar_regolith",compound)) %>%
    mutate(location = ifelse(plate_barcode == "Plate 1" & well_id == "F09",'Ground',location)) 
}
plot_proportion_within_lod = function(mt,exclude = NA) {
  fxn_mt = mt
  if (any(!is.na(exclude)))
    fxn_mt = mt %>% select(-all_of(exclude))
  
  analytes <- get_analyte_cols(fxn_mt)
  defined = rowMeans(!is.na(as.matrix(fxn_mt[, analytes])))
  
  plt_df = data.frame(Well_ID = fxn_mt$well_id,
                      Sample = fxn_mt$sample_name,
                      Plate = fxn_mt$plate_barcode,
                      CrewID = fxn_mt$Crew_ID,
                      Location=fxn_mt$location,
                      Compound=fxn_mt$compound,
                      def = defined) %>%
    mutate(Info = paste0(CrewID,Location,Compound))
  
  plt = ggplot(plt_df,aes(x=Info,y=def,fill=Plate)) + 
    geom_col(position = position_dodge(width = 0.8), width = 0.7) + 
    theme_bw() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
    ylab("Proportion Defined Analytes") + ylim(c(0,1))
  print(plt)
  
  return(plt_df)
}
plot_missingness_diagnostics <- function(mt) {
  analyte_cols <- get_analyte_cols(mt)
  
  df <- mt %>%
    tidyr::pivot_longer(
      cols = all_of(analyte_cols),
      names_to = "analyte",
      values_to = "value"
    )
  
  group_cols <- intersect(c("analyte", "location", "compound", "Mission"), colnames(df))
  
  # Calculate max group-wise proportion defined per analyte
  df_summary <- df %>% 
    group_by(across(all_of(group_cols))) %>%
    summarise(prop_defined = mean(!is.na(value)), .groups = "drop") %>%
    group_by(analyte) %>%
    summarise(max_group_defined = max(prop_defined), .groups = "drop")
  
  # Plot 1: Density/Histogram of Detection Proportions
  p1 <- ggplot(df_summary, aes(x = max_group_defined)) +
    geom_histogram(binwidth = 0.05, fill = "steelblue", color = "black", alpha = 0.7) +
    geom_vline(xintercept = 0.6, linetype = "dashed", color = "red", size = 1) +
    geom_vline(xintercept = 0.8, linetype = "dashed", color = "red", size = 1) +
    geom_vline(xintercept = 0.4, linetype = "dashed", color = "red", size = 1) +
    theme_bw() +
    labs(
      title = "Distribution of Max Group-Wise Detection Rates",
      x = "Maximum Proportion Defined in Any One Group",
      y = "Number of Analytes"
    ) +
    annotate("text", x = 0.65, y = max(table(cut(df_summary$max_group_defined, breaks=20))), 
             label = "Threshold = 0.6", color = "red", hjust = 0)
  
  print(p1)
  
  # Plot 2: Sensitivity Curve (Elbow Plot)
  thresholds <- seq(0.1, 0.9, by = 0.05)
  retained_counts <- sapply(thresholds, function(t) {
    sum(df_summary$max_group_defined >= t)
  })
  
  sens_df <- data.frame(Threshold = thresholds, Retained = retained_counts)
  
  p2 <- ggplot(sens_df, aes(x = Threshold, y = Retained)) +
    geom_line(size = 1) +
    geom_point(size = 3) +
    geom_vline(xintercept = 0.6, linetype = "dashed", color = "red", size = 1) +
    geom_vline(xintercept = 0.8, linetype = "dashed", color = "red", size = 1) +
    geom_vline(xintercept = 0.4, linetype = "dashed", color = "red", size = 1)
    theme_bw() +
    labs(
      title = "Analyte Retention vs. Detection Threshold",
      x = "Minimum Group-Wise Detection Threshold",
      y = "Total Analytes Retained"
    )
  
  print(p2)
  
  return(df_summary)
}
identify_analytes_under_percent_missing <- function(mt, cutoff, condition = "group_wise") {
  analyte_cols <- get_analyte_cols(mt)
  
  df <- mt %>%
    tidyr::pivot_longer(
      cols = all_of(analyte_cols),
      names_to = "analyte",
      values_to = "value"
    )
  global_summary = df %>%
    group_by(analyte) %>%
    summarise(
      n_samples = n(),
      n_missing = sum(is.na(value)),
      n_defined = sum(!is.na(value)),
      prop_missing_all_samples = mean(is.na(value)),
      percent_missing_all_samples = 100 * mean(is.na(value)),
      prop_defined_all_samples = mean(!is.na(value)),
      .groups = "drop"
    )
  
  if (condition == "group_wise") {
    # Recommended: Analyte must meet threshold in AT LEAST ONE specific biological group
    message("Using Group-Wise filtering. Analyte must meet cutoff in at least one compound/location/mission block.")
    df_summary <- df %>% 
      group_by(analyte, location, compound, Mission) %>%
      summarise(prop_defined = mean(!is.na(value)), .groups = "drop") %>%
      group_by(analyte) %>%
      # Crucial change: use max() to keep if it survives in any one group
      summarise(max_group_defined = max(prop_defined), .groups = "drop") %>%
      filter(max_group_defined < cutoff)
    
    # check analytes that remain for missingness
    global_summary = global_summary %>% filter(analyte %notin% df_summary$analyte) %>%
      filter(prop_defined_all_samples >= 0.5) 
    print('CTSC' %in% global_summary$analyte) # made it
    print('TFRC' %in% global_summary$analyte) # made it
    n_at_least_50_defined <- global_summary %>% nrow()
    
  } else if (condition == "just_analyte") {
    # Global filtering (Risk of dropping suppressed analytes)
    message("Using Global filtering. Meets defined cutoff by overall dataset proportion.")
    df_summary <- df %>% 
      group_by(analyte) %>%
      summarise(prop_defined = mean(!is.na(value)), .groups = "drop") %>%
      filter(prop_defined < cutoff)
  }
  message(glue::glue(
    "Analytes with at least 50% defined results across all samples: {n_at_least_50_defined}"
  ))
  message(glue::glue("Rows (Analytes) failing to meet cutoff {cutoff}: {nrow(df_summary)}"))
  message(glue::glue("Rows (Analytes) retained: {length(get_analyte_cols(mt)) - nrow(df_summary)}"))
  
  return(unique(df_summary$analyte))
}
make_volcano_data = function(df,groups,mdl = "multi",var_interest,exclude=NA,
                        p_target,remove_negative = FALSE) {
  if (length(groups) != 2)
    stop("Insufficient/too many groups. Please aim for 2")
  else if (groups[[1]] != "Ctrl" & "Ctrl" %in% groups)
    stop("First group not control. Please change groups")
  
  # make DF for the figure
  analyte_cols = get_analyte_cols(df)
  df_long = df %>% filter(!!sym(var_interest) %in% groups) %>%
    mutate(SimpleID=glue("{str_replace(plate_barcode,'Plate ','')}_{well_id}")) %>%
    select(-well_id,
           -nomic_sample_id,-sample_dilution,-sample_comments,
           -sample_passed_qc,-`Protein Name:`,
           -plate_name,-sample_well) %>%
    pivot_longer(cols = all_of(analyte_cols),
      names_to = "analyte",values_to = "value") 

  if (remove_negative)
    df_long = df_long %>% filter(value >= 0)
  
  # get rid of analytes to exclude
  if (!all(is.na(exclude)))
    df_long = df_long %>% filter(analyte %notin% exclude)
  
  return(df_long)
}
correct_plate1_using_mission1_wide <- function(
    df_wide,
    mission_anchor = "Mission 1",
    plate1 = "Plate 1",
    plate3 = "Plate 3",
    id_cols = c("Crew_ID","location","compound","cell_type"),
    analyte_cols = NULL,
    min_pairs_per_analyte = 3,
    verbose = TRUE
){
  req <- c("Mission","plate_barcode", id_cols)
  missing_req <- setdiff(req, colnames(df_wide))
  if(length(missing_req) > 0){
    stop(paste0("Missing required columns: ", paste(missing_req, collapse = ", ")))
  }
  
  if(is.null(analyte_cols)){
    analyte_cols <- get_analyte_cols(df_wide)
  }
  analyte_cols <- intersect(analyte_cols, colnames(df_wide))
  if(length(analyte_cols) == 0) stop("No analyte columns found to correct.")
  
  # Anchor subset (Mission 1) on both plates
  anchor <- df_wide %>%
    dplyr::filter(Mission == mission_anchor, plate_barcode %in% c(plate1, plate3))
  
  if(nrow(anchor) == 0){
    stop("No rows found for anchor mission/plates.")
  }
  
  # Build a biological grouping key (must be stable across plates)
  anchor <- anchor %>%
    dplyr::mutate(.bio_id = do.call(paste, c(dplyr::across(dplyr::all_of(id_cols)), sep = "||")))
  
  # Long + log2 (avoid -Inf)
  anchor_long <- anchor %>%
    dplyr::select(.bio_id, plate_barcode, dplyr::all_of(analyte_cols)) %>%
    tidyr::pivot_longer(cols = dplyr::all_of(analyte_cols),
                        names_to = "analyte",
                        values_to = "value") %>%
    dplyr::filter(!is.na(value) & value > 0) %>%
    dplyr::mutate(log2_value = log2(value))
  
  # Mean per bio_id x plate x analyte
  means <- anchor_long %>%
    dplyr::group_by(.bio_id, plate_barcode, analyte) %>%
    dplyr::summarise(mu = mean(log2_value), .groups = "drop")
  
  # Keep only bio_ids that have BOTH plates for a given analyte, compute delta = P3 - P1
  deltas <- means %>%
    tidyr::pivot_wider(names_from = plate_barcode, values_from = mu) %>%
    dplyr::filter(!is.na(.data[[plate1]]) & !is.na(.data[[plate3]])) %>%
    dplyr::mutate(delta = .data[[plate3]] - .data[[plate1]])
  
  if(nrow(deltas) == 0){
    msg <- paste0(
      "No paired anchor groups across plates found using id_cols = ",
      paste(id_cols, collapse = ", "),
      ". Try adding a more stable identifier (e.g. sample_name or nomic_sample_id) to id_cols."
    )
    stop(msg)
  }
  
  # Robust delta per analyte + require some minimal pairing support
  delta_by_analyte <- deltas %>%
    dplyr::group_by(analyte) %>%
    dplyr::summarise(
      n_pairs = dplyr::n(),
      delta_med = stats::median(delta, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::filter(n_pairs >= min_pairs_per_analyte)
  
  if(nrow(delta_by_analyte) == 0){
    stop("Paired data exist, but not enough pairs per analyte after min_pairs_per_analyte filtering.")
  }
  
  if(verbose){
    message(glue::glue("Plate correction: estimated deltas for {nrow(delta_by_analyte)} analytes."))
    message(glue::glue("Median n_pairs across analytes: {median(delta_by_analyte$n_pairs)}"))
  }
  
  # Apply to Plate 1 rows of anchor mission only
  delta_map <- delta_by_analyte$delta_med
  names(delta_map) <- delta_by_analyte$analyte
  
  df_corr <- df_wide
  
  idx <- which(df_corr$Mission == mission_anchor & df_corr$plate_barcode == plate1)
  if(length(idx) > 0){
    cols_to_fix <- intersect(names(delta_map), colnames(df_corr))
    mult <- 2^(delta_map[cols_to_fix])
    
    # multiply each analyte column by its factor
    for(a in cols_to_fix){
      df_corr[idx, a] <- df_corr[idx, a] * mult[[a]]
    }
  }
  
  list(
    df_corrected = df_corr,
    delta_by_analyte = delta_by_analyte,
    id_cols_used = id_cols,
    mission_anchor = mission_anchor,
    plate1 = plate1,
    plate3 = plate3
  )
}

# Convenience wrapper: correct (wide) then make volcano long
make_volcano_data_plate_corrected <- function(
    df_wide, groups, mdl="multi", var_interest, exclude=NA, p_target,
    remove_negative = FALSE,
    do_plate_correction = TRUE,
    correction_id_cols = c("Crew_ID","location","compound","cell_type"),
    mission_anchor = "Mission 1", plate1 = "Plate 1", plate3 = "Plate 3",
    min_pairs_per_analyte = 3
){
  df_use <- df_wide
  
  if(do_plate_correction){
    corr <- correct_plate1_using_mission1_wide(
      df_wide = df_wide,
      mission_anchor = mission_anchor,
      plate1 = plate1,
      plate3 = plate3,
      id_cols = correction_id_cols,
      min_pairs_per_analyte = min_pairs_per_analyte
    )
    df_use <- corr$df_corrected
  }
  make_volcano_data(df_use, groups, mdl, var_interest, exclude, p_target, remove_negative)
}
calculate_volcano_stats_multivariate2_limma = function(df, strat, strat_vals,
  use_multiplicative_mission = TRUE, return_matrix = FALSE) {
  
  message("Using LIMMA model with log transformation (Censor-Bound Data)")
  message(glue::glue("Mission as multiplicative: {use_multiplicative_mission}."))
  
  treatment_level <- strat_vals[[2]]
  
  # -----------------------
  # Data prep
  # -----------------------
  df <- df %>%
    dplyr::filter(value > 0) %>%
    dplyr::mutate(
      compound = relevel(factor(compound), ref = strat_vals[[1]]),
      location = relevel(factor(location), ref = "Flight"),
      Mission = factor(make.names(Mission)),
      plate_barcode = factor(make.names(plate_barcode))
    )
  
  if ("Crew_ID" %in% colnames(df)) {
    df <- df %>% dplyr::mutate(Crew_ID = factor(Crew_ID))
  }
  
  if ("Mission 1" %in% levels(df$Mission)) {
    df <- df %>% dplyr::mutate(Mission = relevel(Mission, ref = "Mission 1"))
    message("Baseline mission set to Mission 1")
  }
  
  meta_cols <- c("sname", "compound", "location", "Mission", "plate_barcode")
  if ("Crew_ID" %in% colnames(df)) meta_cols <- c(meta_cols, "Crew_ID")
  
  meta <- df %>%
    dplyr::select(dplyr::all_of(meta_cols)) %>%
    dplyr::rename(sample_id = sname) %>%
    dplyr::distinct()
  
  # -----------------------
  # Matrix Construction 
  # -----------------------
  mat <- df %>%
    dplyr::select(sname, analyte, value) %>%
    tidyr::pivot_wider(names_from = sname, values_from = value) %>%
    tibble::column_to_rownames("analyte") %>%
    as.matrix()
  
  mat <- mat[rowSums(is.na(mat)) < ncol(mat), , drop = FALSE]
  mat <- mat[, colSums(is.na(mat)) < nrow(mat), drop = FALSE]
  
  meta <- meta %>%
    dplyr::filter(sample_id %in% colnames(mat)) %>%
    dplyr::arrange(match(sample_id, colnames(mat)))
  
  stopifnot(all(meta$sample_id == colnames(mat)))
  
  # -----------------------
  # Log transform + variance filter
  # -----------------------
  storage.mode(mat) <- "double"
  mat <- log2(pmax(mat, .Machine$double.eps))
  
  vars <- apply(mat, 1, var, na.rm = TRUE)
  mat  <- mat[vars > 0, , drop = FALSE]
  
  # -----------------------
  # Design matrix
  # -----------------------
  form_str <- "~ compound * location"
  
  if (length(unique(meta$Mission)) > 1) {
    if (use_multiplicative_mission) {
      form_str <- "~ compound * location * Mission"
    } else {
      form_str <- "~ compound * location + Mission"
    }
  }
  
  if (length(unique(meta$plate_barcode)) > 1) {
    form_str <- paste0(form_str, " + plate_barcode")
  }
  
  message(glue::glue("Final Design Formula: {form_str}"))
  design <- model.matrix(as.formula(form_str), data = meta)
  colnames(design) <- make.names(colnames(design))
  
  if (return_matrix) return(list(mat = mat, design = design))
  
  # -----------------------
  # Block correlation
  # -----------------------
  has_block <- "Crew_ID" %in% colnames(meta) && length(unique(meta$Crew_ID[!is.na(meta$Crew_ID)])) > 1
  
  if (has_block) {
    message("Estimating within-crew correlation using duplicateCorrelation.")
    corfit <- limma::duplicateCorrelation(mat, design, block = meta$Crew_ID)
    fit <- limma::lmFit(mat, design, block = meta$Crew_ID, correlation = corfit$consensus)
  } else {
    fit <- limma::lmFit(mat, design)
  }
  fit <- limma::eBayes(fit, robust = TRUE, trend = TRUE)
  
  # -----------------------
  # Heterogeneity tests
  # -----------------------
  het_treat_terms <- grep(paste0("^compound", treatment_level, "\\.Mission"), colnames(design), value = TRUE)
  if(length(het_treat_terms) > 0){
    tt_het_treat <- limma::topTable(fit, coef = het_treat_terms, number = Inf, sort.by = "none")
    het_treat_stats <- dplyr::tibble(
      analyte = rownames(tt_het_treat), F_het_treatment = tt_het_treat$F, p_het_treatment = tt_het_treat$P.Value
    ) %>% dplyr::mutate(p_het_treatment_adj_bh = p.adjust(p_het_treatment, method = "BH"), p_het_treatment_qvalue = storey_q(p_het_treatment))
  } else {
    het_treat_stats <- dplyr::tibble(analyte = rownames(mat), F_het_treatment = NA_real_, p_het_treatment = NA_real_, p_het_treatment_adj_bh = NA_real_, p_het_treatment_qvalue = NA_real_)
  }
  
  het_loc_terms <- grep("^locationGround\\.Mission", colnames(design), value = TRUE)
  if(length(het_loc_terms) > 0){
    tt_het_loc <- limma::topTable(fit, coef = het_loc_terms, number = Inf, sort.by = "none")
    het_loc_stats <- dplyr::tibble(
      analyte = rownames(tt_het_loc), F_het_location = tt_het_loc$F, p_het_location = tt_het_loc$P.Value
    ) %>% dplyr::mutate(p_het_location_adj_bh = p.adjust(p_het_location, method = "BH"), p_het_location_qvalue = storey_q(p_het_location))
  } else {
    het_loc_stats <- dplyr::tibble(analyte = rownames(mat), F_het_location = NA_real_, p_het_location = NA_real_, p_het_location_adj_bh = NA_real_, p_het_location_qvalue = NA_real_)
  }
  
  het_int_terms <- grep(paste0("^compound", treatment_level, "\\.locationGround\\.Mission"), colnames(design), value = TRUE)
  if(length(het_int_terms) > 0){
    tt_het_int <- limma::topTable(fit, coef = het_int_terms, number = Inf, sort.by = "none")
    het_int_stats <- dplyr::tibble(
      analyte = rownames(tt_het_int), F_het_interaction = tt_het_int$F, p_het_interaction = tt_het_int$P.Value
    ) %>% dplyr::mutate(p_het_interaction_adj_bh = p.adjust(p_het_interaction, method = "BH"), p_het_interaction_qvalue = storey_q(p_het_interaction))
  } else {
    het_int_stats <- dplyr::tibble(analyte = rownames(mat), F_het_interaction = NA_real_, p_het_interaction = NA_real_, p_het_interaction_adj_bh = NA_real_, p_het_interaction_qvalue = NA_real_)
  }
  
  # -----------------------
  # Mission-specific & Summative / Additive contrasts
  # -----------------------
  if(use_multiplicative_mission && length(unique(meta$Mission)) > 1){
    mission_levels   <- levels(meta$Mission)
    baseline_mission <- mission_levels[1]
    num_missions     <- length(mission_levels)
    contrast_list    <- list()
    
    for(m in mission_levels){
      if(m == baseline_mission){
        contrast_list[[paste0("Treatment_", m)]] <- paste0("compound", treatment_level)
        contrast_list[[paste0("Location_", m)]]  <- "locationGround"
        contrast_list[[paste0("TxLoc_", m)]]     <- paste0("compound", treatment_level, ".locationGround")
      } else {
        contrast_list[[paste0("Treatment_", m)]] <- paste0("compound", treatment_level, " + compound", treatment_level, ".Mission", m)
        contrast_list[[paste0("Location_", m)]]  <- paste0("locationGround + locationGround.Mission", m)
        contrast_list[[paste0("TxLoc_", m)]]     <- paste0("compound", treatment_level, ".locationGround", " + compound", treatment_level, ".locationGround.Mission", m)
      }
    }
    
    treat_strs <- unlist(contrast_list[grep("^Treatment_", names(contrast_list))])
    loc_strs   <- unlist(contrast_list[grep("^Location_", names(contrast_list))])
    int_strs   <- unlist(contrast_list[grep("^TxLoc_", names(contrast_list))])
    
    contrast_list[["Summative_Treatment"]]   <- paste0("(", paste(treat_strs, collapse = " + "), ") / ", num_missions)
    contrast_list[["Summative_Location"]]    <- paste0("(", paste(loc_strs, collapse = " + "), ") / ", num_missions)
    contrast_list[["Summative_Interaction"]] <- paste0("(", paste(int_strs, collapse = " + "), ") / ", num_missions)
    
    contrast_matrix <- limma::makeContrasts(contrasts = unlist(contrast_list), levels = design)
    fit_contr <- limma::contrasts.fit(fit, contrast_matrix)
    fit_contr <- limma::eBayes(fit_contr, robust = TRUE, trend = TRUE)
    
    contrast_stats_list <- lapply(seq_len(ncol(contrast_matrix)), function(i){
      tt <- limma::topTable(fit_contr, coef = i, number = Inf, sort.by = "none")
      dplyr::tibble(
        analyte = rownames(tt), term = colnames(contrast_matrix)[i],
        beta = tt$logFC, t_stat = tt$t, p_value = tt$P.Value
      )
    })
    
    contrast_stats <- dplyr::bind_rows(contrast_stats_list) %>%
      dplyr::group_by(term) %>%
      dplyr::mutate(
        p_adj_bh = p.adjust(p_value, method = "BH"),
        p_qvalue = storey_q(p_value)
      ) %>%
      tidyr::pivot_wider(
        names_from = term,
        values_from = c(beta, t_stat, p_value, p_adj_bh, p_qvalue),
        names_glue = "{.value}_{term}"
      )
  } else {
    # Additive model or single mission: Pull all global terms safely
    coef_treat <- paste0("compound", treatment_level)
    coef_loc   <- "locationGround"
    coef_int   <- paste0("compound", treatment_level, ".locationGround")
    
    res_list <- list()
    
    # 1. Global Treatment
    tt_treat <- limma::topTable(fit, coef = coef_treat, number = Inf, sort.by = "none")
    res_list[["Global_Treatment"]] <- dplyr::tibble(
      analyte = rownames(tt_treat), term = "Global_Treatment",
      beta = tt_treat$logFC, t_stat = tt_treat$t, p_value = tt_treat$P.Value
    )
    
    # 2. Global Location
    if (coef_loc %in% colnames(design)) {
      tt_loc <- limma::topTable(fit, coef = coef_loc, number = Inf, sort.by = "none")
      res_list[["Global_Location"]] <- dplyr::tibble(
        analyte = rownames(tt_loc), term = "Global_Location",
        beta = tt_loc$logFC, t_stat = tt_loc$t, p_value = tt_loc$P.Value
      )
    }
    
    # 3. Global Interaction
    if (coef_int %in% colnames(design)) {
      tt_int <- limma::topTable(fit, coef = coef_int, number = Inf, sort.by = "none")
      res_list[["Global_Interaction"]] <- dplyr::tibble(
        analyte = rownames(tt_int), term = "Global_Interaction",
        beta = tt_int$logFC, t_stat = tt_int$t, p_value = tt_int$P.Value
      )
    }
    
    contrast_stats <- dplyr::bind_rows(res_list) %>%
      dplyr::group_by(term) %>%
      dplyr::mutate(
        p_adj_bh = p.adjust(p_value, method = "BH"),
        p_qvalue = storey_q(p_value)
      ) %>%
      tidyr::pivot_wider(
        names_from = term,
        values_from = c(beta, t_stat, p_value, p_adj_bh, p_qvalue),
        names_glue = "{.value}_{term}"
      )
  }
  
  # -----------------------
  # Combine Final Output
  # -----------------------
  stats <- dplyr::tibble(analyte = rownames(mat)) %>%
    dplyr::left_join(het_treat_stats, by = "analyte") %>%
    dplyr::left_join(het_loc_stats, by = "analyte") %>%
    dplyr::left_join(het_int_stats, by = "analyte") %>%
    dplyr::left_join(contrast_stats, by = "analyte")
  
  return(stats)
}
calculate_volcano_stats_multivariate2_limma_pureadditive = 
  function(df, strat, strat_vals, space_hits = NULL,block_var = NULL) {
  message("Using Optimized Cell Means LIMMA model (Additive Mission/Plate Control)")
  treatment_level <- strat_vals[[2]]
  
  # -----------------------
  # 1. Data Prep & Numeric Matrix Construction
  # -----------------------
  df <- df %>%
    dplyr::filter(value > 0) %>%
    dplyr::mutate(
      compound = factor(compound),
      location = factor(location),
      group = factor(paste(compound, location, sep="_"))
    )
  
  # Safely handle Mission and plate_barcode if they exist
  if ("Mission" %in% colnames(df)) df <- df %>% dplyr::mutate(Mission = factor(make.names(Mission)))
  if ("plate_barcode" %in% colnames(df)) df <- df %>% dplyr::mutate(plate_barcode = factor(make.names(plate_barcode)))
  if ("Crew_ID" %in% colnames(df)) df <- df %>% dplyr::mutate(Crew_ID = factor(Crew_ID))
  
  # Build Wide Matrix
  mat <- df %>%
    dplyr::select(sname, analyte, value) %>%
    tidyr::pivot_wider(names_from = sname, values_from = value) %>%
    tibble::column_to_rownames("analyte") %>%
    as.matrix()
  
  storage.mode(mat) <- "double"
  mat <- log2(pmax(mat, .Machine$double.eps))
  
  # Synchronize Metadata
  meta_cols <- c("sname", "group")
  if ("Mission" %in% colnames(df))
    meta_cols <- c(meta_cols, "Mission")
  if ("plate_barcode" %in% colnames(df))
    meta_cols <- c(meta_cols, "plate_barcode")
  if (!is.null(block_var) && block_var %in% colnames(df))
    meta_cols <- c(meta_cols, block_var)
  
  meta <- df %>%
    dplyr::select(dplyr::all_of(meta_cols)) %>%
    dplyr::distinct() %>%
    dplyr::filter(sname %in% colnames(mat)) %>%
    dplyr::arrange(match(sname, colnames(mat)))
  
  # -----------------------
  # 2. Dynamic Design Matrix
  # -----------------------
  form_str <- "~ 0 + group"
  
  if ("Mission" %in% colnames(meta) && length(unique(meta$Mission)) > 1) {
    form_str <- paste0(form_str, " + Mission")
  }
  
  if ("plate_barcode" %in% colnames(meta) && length(unique(meta$plate_barcode)) > 1) {
    form_str <- paste0(form_str, " + plate_barcode")
  }
  
  design <- model.matrix(as.formula(form_str), data = meta)
  colnames(design) <- make.names(colnames(design))
  
  has_block <- (
    !is.null(block_var) &&
      block_var %in% colnames(meta) &&
      anyDuplicated(meta[[block_var]]) > 0
  )
  
  if (has_block) {
    
    block <- factor(meta[[block_var]])
    
    corfit <- limma::duplicateCorrelation(
      mat,
      design,
      block = block
    )
    
    fit <- limma::lmFit(
      mat,
      design,
      block = block,
      correlation = corfit$consensus
    )
    
  } else {
    
    fit <- limma::lmFit(
      mat,
      design
    )
  }
  
  # -----------------------
  # 3. Contrasts & Empirical Bayes
  # -----------------------
  contrast_matrix <- limma::makeContrasts(
    Global_KMP_Effect =
      (groupKMP_Flight + groupKMP_Ground) / 2 -
      (groupCtrl_Flight + groupCtrl_Ground) / 2,

    KMP_Countermeasure_Interaction =
      (groupKMP_Flight - groupCtrl_Flight) -
      (groupKMP_Ground - groupCtrl_Ground),

    Location_Effect_AllSamples =
      (groupCtrl_Flight + groupKMP_Flight) / 2 -
      (groupCtrl_Ground + groupKMP_Ground) / 2,

    Location_Effect_CtrlOnly =
      groupCtrl_Flight - groupCtrl_Ground,

    levels = design
  )
  
  fit_contr <- limma::contrasts.fit(fit, contrast_matrix)
  fit_contr <- limma::eBayes(fit_contr, robust = TRUE, trend = TRUE)
  
  # -----------------------
  # 4. Results Extraction
  # -----------------------
  results <- lapply(colnames(contrast_matrix), function(coef_name) {
    tt <- limma::topTable(fit_contr, coef = coef_name, number = Inf, sort.by = "none") %>%
      tibble::rownames_to_column("analyte") %>%
      dplyr::mutate(
        term = coef_name,
        beta = logFC,
        t_stat = t
      )
    
    if (!is.null(space_hits)) { tt <- tt %>% dplyr::filter(analyte %in% space_hits) }
    
    tt <- tt %>%
      dplyr::mutate(
        p_adj_bh = p.adjust(P.Value, method = "BH"),
        p_qvalue = storey_q(P.Value) 
      ) %>%
      dplyr::select(analyte, term, beta, t_stat, p_value = P.Value, p_adj_bh, p_qvalue)
    
    return(tt)
  })
  
  final_stats <- dplyr::bind_rows(results) %>%
    tidyr::pivot_wider(
      names_from = term,
      values_from = c(beta, t_stat, p_value, p_adj_bh, p_qvalue),
      names_glue = "{.value}_{term}"
    )
  
  return(final_stats)
}
calculate_volcano_stats_univariate_limma <- function(
    df,
    var_interest,
    baseline_val,
    block_var = NULL
) {
  
  df <- df %>%
    dplyr::filter(value > 0) %>%
    tidyr::drop_na(dplyr::any_of(c(
      var_interest, "Mission", "plate_barcode", "sname"
    ))) %>%
    dplyr::mutate(
      !!sym(var_interest) :=
        relevel(factor(!!sym(var_interest)), ref = baseline_val),
      Mission = factor(make.names(Mission)),
      plate_barcode = factor(make.names(plate_barcode))
    )
  
  # Metadata
  meta_cols <- c(
    "sname",
    var_interest,
    "Mission",
    "plate_barcode"
  )
  
  if (!is.null(block_var) && block_var %in% colnames(df)) {
    meta_cols <- c(meta_cols, block_var)
  }
  
  meta <- df %>%
    dplyr::select(dplyr::all_of(meta_cols)) %>%
    dplyr::rename(sample_id = sname) %>%
    dplyr::distinct()
  
  # Matrix
  mat <- df %>%
    dplyr::select(sname, analyte, value) %>%
    dplyr::group_by(sname, analyte) %>%
    dplyr::summarise(
      value = median(value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    tidyr::pivot_wider(
      names_from = sname,
      values_from = value
    ) %>%
    tibble::column_to_rownames("analyte") %>%
    as.matrix()
  
  mat <- mat[
    rowSums(is.na(mat)) < ncol(mat),
    ,
    drop = FALSE
  ]
  
  mat <- mat[
    ,
    colSums(is.na(mat)) < nrow(mat),
    drop = FALSE
  ]
  
  meta <- meta %>%
    dplyr::filter(sample_id %in% colnames(mat)) %>%
    dplyr::arrange(match(sample_id, colnames(mat)))
  
  mat <- mat[, meta$sample_id, drop = FALSE]
  
  stopifnot(ncol(mat) == nrow(meta))
  
  # Log transformation
  storage.mode(mat) <- "double"
  mat <- log2(pmax(mat, .Machine$double.eps))
  
  vars <- apply(mat, 1, var, na.rm = TRUE)
  mat <- mat[vars > 0, , drop = FALSE]
  
  # Design
  form_str <- paste0("~ ", var_interest)
  
  if (length(unique(meta$Mission)) > 1) {
    form_str <- paste0(form_str, " + Mission")
  }
  
  if (length(unique(meta$plate_barcode)) > 1) {
    form_str <- paste0(form_str, " + plate_barcode")
  }
  
  design <- model.matrix(
    as.formula(form_str),
    data = meta
  )
  
  colnames(design) <- make.names(colnames(design))
  
  # Repeated-measure correlation
  has_block <- (
    !is.null(block_var) &&
      block_var %in% colnames(meta) &&
      anyDuplicated(meta[[block_var]]) > 0
  )
  
  if (has_block) {
    
    block <- factor(meta[[block_var]])
    
    corfit <- limma::duplicateCorrelation(
      mat,
      design,
      block = block
    )
    
    message(
      paste0(
        "Blocking on ", block_var,
        "; consensus correlation = ",
        round(corfit$consensus, 3)
      )
    )
    
    fit <- limma::lmFit(
      mat,
      design,
      block = block,
      correlation = corfit$consensus
    )
    
  } else {
    
    message("No repeated block IDs: fitting ordinary limma model")
    
    fit <- limma::lmFit(
      mat,
      design
    )
  }
  
  fit <- limma::eBayes(
    fit,
    robust = TRUE,
    trend = TRUE
  )
  
  target_coef <- grep(
    paste0("^", var_interest),
    colnames(design),
    value = TRUE
  )[1]
  
  tt <- limma::topTable(
    fit,
    coef = target_coef,
    number = Inf,
    sort.by = "none"
  )
  
  stats <- tibble::tibble(
    analyte = rownames(tt),
    term = target_coef,
    coef = tt$logFC,
    t_stat = tt$t,
    p_value = tt$P.Value
  ) %>%
    dplyr::mutate(
      p_adj_bh = p.adjust(p_value, method = "BH"),
      p_qvalue = storey_q(p_value)
    )
  
  return(stats)
}
storey_q <- function(p) {
  if(all(is.na(p))) return(rep(NA_real_, length(p)))
  qobj <- qvalue::qvalue(p)
  return(qobj$qvalues)
}
build_limma_inputs_from_df <- function(df,block_var = NULL){
  df <- df %>%
    dplyr::filter(value > 0) %>%
    dplyr::mutate(
      compound = factor(compound),
      location = factor(location),
      Mission  = factor(Mission),
      Crew_ID  = if ("Crew_ID" %in% colnames(df)) factor(Crew_ID) else NULL
    )
  
  meta_vars <- c("sname","compound","location","Mission")
  if ("Crew_ID" %in% colnames(df)) meta_vars <- c(meta_vars,"Crew_ID")
  if ("plate_barcode" %in% colnames(df)) meta_vars <- c(meta_vars, "plate_barcode")
  if (!is.null(block_var) && block_var %in% colnames(df))
    meta_vars <- unique(c(meta_vars, block_var))
  
  meta <- df %>%
    dplyr::select(all_of(meta_vars)) %>%
    dplyr::rename(sample_id = sname) %>%
    dplyr::distinct()
  
  mat <- df %>%
    dplyr::mutate(sample_id = sname) %>%
    dplyr::group_by(sample_id, analyte) %>%
    dplyr::summarise(value = median(value, na.rm=TRUE), .groups="drop") %>%
    tidyr::pivot_wider(names_from = analyte, values_from = value)
  
  mat <- as.data.frame(mat)
  
  mat <- mat %>% dplyr::filter(!is.na(sample_id))
  rownames(mat) <- mat$sample_id
  mat$sample_id <- NULL
  
  mat <- mat[, colSums(is.na(mat)) < nrow(mat), drop = FALSE]
  mat <- mat[rowSums(is.na(mat)) < ncol(mat), , drop = FALSE]
  
  meta <- meta %>%
    dplyr::filter(sample_id %in% rownames(mat)) %>%
    dplyr::arrange(match(sample_id, rownames(mat)))
  
  list(mat = mat, meta = meta)
}
prepare_global_matrix <- function(mat, meta,
                                  min_prop_analyte = 0.8,
                                  min_prop_sample  = 0.8) {
  
  mat_global <- mat
  meta_global <- meta
  
  keep_analytes <- colMeans(!is.na(mat_global)) >= min_prop_analyte
  mat_global <- mat_global[, keep_analytes, drop = FALSE]
  
  keep_samples <- rowMeans(!is.na(mat_global)) >= min_prop_sample
  mat_global <- mat_global[keep_samples, , drop = FALSE]
  
  meta_global <- meta_global %>%
    filter(sample_id %in% rownames(mat_global)) %>%
    arrange(match(sample_id, rownames(mat_global)))
  
  impute_halfmin <- function(x) {
    if(all(is.na(x))) return(x)
    mn <- min(x, na.rm = TRUE)
    x[is.na(x)] <- 0.5 * mn
    x
  }
  
  mat_global <- as.matrix(
    as.data.frame(lapply(as.data.frame(mat_global), impute_halfmin))
  )
  
  mat_global <- log2(pmax(mat_global, .Machine$double.eps))
  
  return(list(mat_global = mat_global, meta_global = meta_global))
}
run_global_tests_from_df <- function(df, strat_vals,block_var = NULL) {
  treatment_level <- strat_vals[[2]]
  
  # rebuild matrices
  base_inputs <- build_limma_inputs_from_df(df,block_var = block_var)
  
  global_inputs <- prepare_global_matrix(
    base_inputs$mat,
    base_inputs$meta
  )
  
  mat  <- global_inputs$mat_global
  meta <- global_inputs$meta_global
  
  # ---------- Covariate setup ----------
  meta <- meta %>%
    dplyr::mutate(
      compound = factor(compound),
      location = factor(location),
      Mission  = factor(Mission)
    )
  
  if ("plate_barcode" %in% colnames(meta)) {
    meta <- meta %>% dplyr::mutate(plate_barcode = factor(plate_barcode))
  }
  
  has_block <- (
    !is.null(block_var) &&
      block_var %in% colnames(meta) &&
      anyDuplicated(meta[[block_var]]) > 0
  )
  
  if (has_block) {
    meta[[block_var]] <- factor(meta[[block_var]])
    message(glue::glue(
      "Global fry test: blocking on {block_var}"
    ))
  } else {
    message("Global fry test: no repeated-measure block used")
  }
  
  # ---------- Complete-case filtering ----------
  candidate_vars <- c("compound", "location", "Mission")
  
  if ("plate_barcode" %in% colnames(meta)) {
    candidate_vars <- c(candidate_vars, "plate_barcode")
  }
  
  if (has_block) {
    candidate_vars <- c(candidate_vars, block_var)
  }
  
  message("Rows before complete-case filtering:")
  message(glue::glue("nrow(meta): {nrow(meta)}"))
  message(glue::glue("nrow(mat):  {nrow(mat)}"))
  
  keep <- stats::complete.cases(meta[, candidate_vars, drop = FALSE])
  
  message(glue::glue("Rows kept for design: {sum(keep)} / {length(keep)}"))
  
  meta <- droplevels(meta[keep, , drop = FALSE])
  mat  <- mat[keep, , drop = FALSE]
  
  stopifnot(nrow(meta) == nrow(mat))
  
  # Re-factor after filtering
  meta <- meta %>%
    dplyr::mutate(
      compound = factor(compound),
      location = factor(location),
      Mission  = factor(Mission)
    )
  
  if ("plate_barcode" %in% colnames(meta)) 
    meta <- meta %>% dplyr::mutate(plate_barcode = factor(plate_barcode))
  
  if (has_block)
    meta[[block_var]] <- factor(meta[[block_var]])
  
  # ---------- Dynamic Design Formula AFTER filtering ----------
  n_compound <- nlevels(droplevels(meta$compound))
  n_location <- nlevels(droplevels(meta$location))
  n_mission  <- nlevels(droplevels(meta$Mission))
  
  n_plate <- if ("plate_barcode" %in% colnames(meta)) {
    nlevels(droplevels(meta$plate_barcode))
  } else 0
  
  message("Post-filter factor levels:")
  message(glue::glue("compound: {n_compound}"))
  message(glue::glue("location: {n_location}"))
  message(glue::glue("Mission: {n_mission}"))
  message(glue::glue("plate_barcode: {n_plate}"))
  
  has_compound <- n_compound > 1
  has_location <- n_location > 1
  has_mission  <- n_mission > 1
  has_plate    <- n_plate > 1
  
  terms <- c()
  
  if (has_compound && has_location) {
    terms <- c(terms, "compound * location")
  } else {
    if (has_compound) terms <- c(terms, "compound")
    if (has_location) terms <- c(terms, "location")
  }
  
  if (has_mission) { terms <- c(terms, "Mission") }
  
  if (has_plate) { terms <- c(terms, "plate_barcode") }
  else if ("plate_barcode" %in% colnames(meta))
    message("Skipping plate_barcode because it has only one level after filtering.")
  
  if (length(terms) == 0) {
    stop("No covariates have 2+ levels after filtering. Cannot build global fry design matrix.")
  }
  
  form_str <- paste("~", paste(terms, collapse = " + "))
  
  message(glue::glue("Global fry test formula after filtering: {form_str}"))
  
  design <- model.matrix(as.formula(form_str), data = meta)
  colnames(design) <- make.names(colnames(design))
  
  message("Design dimensions:")
  message(glue::glue("nrow(design): {nrow(design)}"))
  message(glue::glue("ncol(t(mat)): {ncol(t(mat))}"))
  
  stopifnot(nrow(design) == ncol(t(mat)))
  
  message("Design coefficients:")
  print(colnames(design))
  
  # ---------- Blocking ----------
  if (has_block) {
    corfit <- limma::duplicateCorrelation(
      t(mat),
      design,
      block = meta[[block_var]]
    )
    
    fit <- limma::lmFit(
      t(mat),
      design,
      block = meta[[block_var]],
      correlation = corfit$consensus
    )
    
    message(glue::glue(
      "Estimated within-{block_var} correlation: {round(corfit$consensus, 3)}"
    ))
  } else {
    fit <- limma::lmFit(t(mat), design)
  }
  
  fit <- limma::eBayes(fit, robust = TRUE, trend = TRUE)
  coef_names <- colnames(design)
  
  # ---------- Coefficient matching & Testing ----------
  make_contrast <- function(coef_name) {
    if (length(coef_name) != 1) { return(NULL) }
    
    v <- rep(0, ncol(design))
    names(v) <- colnames(design)
    v[coef_name] <- 1
    v
  }
  
  run_fry <- function(contrast_vec) {
    if (is.null(contrast_vec)) {
      return(NULL)
    }
    
    if (has_block) {
      limma::fry(
        t(mat),
        index = seq_len(nrow(t(mat))),
        design = design,
        contrast = contrast_vec,
        block = meta[[block_var]],
        correlation = corfit$consensus
      )
    } else {
      limma::fry(
        t(mat),
        index = seq_len(nrow(t(mat))),
        design = design,
        contrast = contrast_vec
      )
    }
  }
  
  res_list <- list()
  
  # ---------- Treatment effect ----------
  if (has_compound) {
    expected_treat_coef <- make.names(paste0("compound", treatment_level))
    treat_coef <- intersect(expected_treat_coef, coef_names)
    
    if (length(treat_coef) == 1) {
      res_treat <- run_fry(make_contrast(treat_coef))
      
      if (!is.null(res_treat)) {
        res_list[["treatment"]] <- tibble::tibble(
          effect = "treatment",
          p_value = res_treat$PValue,
          direction = res_treat$Direction
        )
      }
    } else {
      message(glue::glue(
        "Skipping treatment effect: coefficient compound{treatment_level} not found. It may be the reference level."
      ))
    }
  } else {
    message("Skipping treatment effect: compound has only one level after filtering.")
  }
  
  # ---------- Location effect ----------
  if (has_location) {
    loc_coef <- grep("^location", coef_names, value = TRUE)
    
    if (length(loc_coef) == 1) {
      res_loc <- run_fry(make_contrast(loc_coef))
      
      if (!is.null(res_loc)) {
        res_list[["location"]] <- tibble::tibble(
          effect = "location",
          p_value = res_loc$PValue,
          direction = res_loc$Direction
        )
      }
    } else if (length(loc_coef) > 1) {
      message("Skipping location effect: multiple location coefficients found:")
      print(loc_coef)
    } else {
      message("Skipping location effect: no location coefficient found.")
    }
  } else {
    message("Skipping location effect: location has only one level after filtering.")
  }
  
  # ---------- Interaction effect ----------
  if (has_compound && has_location) {
    expected_int_coef_1 <- make.names(paste0("compound", treatment_level, ":locationGround"))
    expected_int_coef_2 <- make.names(paste0("compound", treatment_level, ".locationGround"))
    
    int_coef <- intersect(c(expected_int_coef_1, expected_int_coef_2), coef_names)
    
    if (length(int_coef) == 1) {
      res_int <- run_fry(make_contrast(int_coef))
      
      if (!is.null(res_int)) {
        res_list[["interaction"]] <- tibble::tibble(
          effect = "interaction",
          p_value = res_int$PValue,
          direction = res_int$Direction
        )
      }
    } else {
      message(glue::glue(
        "Skipping interaction effect: coefficient for compound{treatment_level}:locationGround not found."
      ))
    }
  } else {
    message("Skipping interaction effect: compound and location do not both have 2+ levels after filtering.")
  }
  
  if (length(res_list) == 0) {
    return(tibble::tibble(
      effect = character(),
      p_value = numeric(),
      direction = character()
    ))
  }
  dplyr::bind_rows(res_list) %>% mutate(cell_type = df$cell_type[[1]],.before='effect')
}
merge_limma_fry_results <- function(results) {
  dplyr::bind_rows(results) |>
    dplyr::mutate(
      q_value = {
        q <- rep(NA_real_, dplyr::n())
        ok <- !is.na(p_value)
        q[ok] <- p.adjust(p_value[ok], method = "BH")
        q
      }
    ) |>
    dplyr::arrange(
      factor(cell_type, levels = c("PBMC", "CD34", "HEP", "K562", "HEK", "HEK293", "Meta across cells")),
      factor(effect, levels = c("Location", "Mission", "Plate", "Treatment", "Treatment x Location"))
    )
}
build_matrix_from_df <- function(
    df,
    sample_id_var = "sname",
    block_var = NULL
) {
  
  df <- df %>%
    dplyr::filter(value > 0) %>%
    dplyr::mutate(
      compound = factor(compound),
      location = factor(location),
      Mission = factor(Mission),
      cell_type = factor(cell_type),
      .sample_id = .data[[sample_id_var]]
    )
  
  if ("Crew_ID" %in% colnames(df))
    df$Crew_ID <- factor(df$Crew_ID)
  
  meta_vars <- c(
    ".sample_id",
    "compound",
    "location",
    "Mission"
  )
  
  if ("Crew_ID" %in% colnames(df))
    meta_vars <- c(meta_vars, "Crew_ID")
  
  if ("cell_type" %in% colnames(df))
    meta_vars <- c(meta_vars, "cell_type")
  
  # Plate is meaningful only when individual plate measurements
  # remain separate observations.
  if (
    sample_id_var == "sname" &&
    "plate_barcode" %in% colnames(df)
  ) {
    meta_vars <- c(meta_vars, "plate_barcode")
  }
  
  if (!is.null(block_var) && block_var %in% colnames(df))
    meta_vars <- unique(c(meta_vars, block_var))
  
  meta <- df %>%
    dplyr::select(dplyr::all_of(meta_vars)) %>%
    dplyr::rename(sample_id = .sample_id) %>%
    dplyr::distinct()
  
  if (anyDuplicated(meta$sample_id) > 0)
    stop("sample_id maps to multiple metadata rows.")
  
  mat <- df %>%
    dplyr::group_by(.sample_id, analyte) %>%
    dplyr::summarise(
      value = median(value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    tidyr::pivot_wider(
      names_from = analyte,
      values_from = value
    )
  
  mat <- as.data.frame(mat)
  
  rownames(mat) <- mat$.sample_id
  mat$.sample_id <- NULL
  
  mat <- mat[
    ,
    colSums(is.na(mat)) < nrow(mat),
    drop = FALSE
  ]
  
  mat <- mat[
    rowSums(is.na(mat)) < ncol(mat),
    ,
    drop = FALSE
  ]
  
  meta <- meta %>%
    dplyr::filter(sample_id %in% rownames(mat)) %>%
    dplyr::arrange(match(sample_id, rownames(mat)))
  
  list(mat = mat, meta = meta)
}
run_permanova_from_long <- function(
    df,
    distance_method = "euclidean",
    permutations = 9999,
    sample_id_var = "sname",
    block_var = NULL,seed = 42
) {
  
  inputs <- build_matrix_from_df(
    df,
    sample_id_var = sample_id_var,
    block_var = block_var
  )
  
  mat  <- inputs$mat
  meta <- inputs$meta
  
  meta <- meta %>%
    dplyr::mutate(
      compound = factor(compound),
      location = factor(location),
      Mission  = factor(Mission))
  
  if ("plate_barcode" %in% colnames(meta)) {
    meta <- meta %>% dplyr::mutate(plate_barcode = factor(plate_barcode))
  }
  
  has_block <- (
    !is.null(block_var) &&
      block_var %in% colnames(meta) &&
      anyDuplicated(meta[[block_var]]) > 0
  )
  
  if (has_block) {
    meta[[block_var]] <- factor(meta[[block_var]])
    message(glue::glue(
      "PERMANOVA: permutations blocked on {block_var}"
    ))
  } else {
    message("PERMANOVA: unblocked permutations")
  }
  
  # -----------------------
  # Impute missing values
  # -----------------------
  impute_halfmin <- function(x){
    if (all(is.na(x))) return(x)
    mn <- min(x, na.rm = TRUE)
    x[is.na(x)] <- 0.5 * mn
    x
  }
  
  # log2 scale to match limma
  mat_imp <- as.matrix(as.data.frame(lapply(as.data.frame(mat), impute_halfmin)))
  mat_imp <- log2(pmax(mat_imp, .Machine$double.eps))
  
  # -----------------------
  # Distance matrix
  # -----------------------
  dist_mat <- vegan::vegdist(mat_imp, method = distance_method)
  
  # -----------------------
  # Dynamic Formula Construction
  # -----------------------
  has_compound <- length(unique(meta$compound[!is.na(meta$compound)])) > 1
  has_location <- length(unique(meta$location[!is.na(meta$location)])) > 1
  has_mission  <- length(unique(meta$Mission[!is.na(meta$Mission)])) > 1
  has_plate    <- "plate_barcode" %in% colnames(meta) && length(unique(meta$plate_barcode[!is.na(meta$plate_barcode)])) > 1
  
  main_terms <- c()
  if (has_compound) main_terms <- c(main_terms, "compound")
  if (has_location) main_terms <- c(main_terms, "location")
  
  if (length(main_terms) == 0) {
    stop("Neither compound nor location have multiple levels. Cannot run PERMANOVA.")
  } else if (length(main_terms) == 1) {
    form_base <- main_terms[1]
    form_margin <- main_terms[1]
  } else {
    form_base <- "compound * location"
    form_margin <- "compound + location"
  }
  
  covariates <- c()
  if (has_mission) covariates <- c(covariates, "Mission")
  if (has_plate) covariates <- c(covariates, "plate_barcode")
  
  cov_string <- if (length(covariates) > 0) paste(" +", paste(covariates, collapse = " + ")) else ""
  
  form_str <- paste("dist_mat ~", form_base, cov_string)
  form_margin_str <- paste("dist_mat ~", form_margin, cov_string)
  
  message(glue::glue("Running full PERMANOVA formula: {form_str}"))
  strata_vec <- if (has_block) meta[[block_var]] else NULL
  
  # -----------------------
  # PERMANOVA
  # -----------------------
  set.seed(seed)
  permanova_res <- vegan::adonis2(
    as.formula(form_str),
    data = meta,
    permutations = permutations,
    strata = strata_vec
  )
  
  set.seed(seed)
  adonis <- vegan::adonis2(
    as.formula(form_margin_str),
    data = meta,
    permutations = permutations,
    by = "margin",
    strata = strata_vec
  )
  print(adonis)
  
  # -----------------------
  # Dispersion diagnostic
  # -----------------------
  disp_var <- if (has_location) "location" else "compound"
  dispersion_res <- vegan::betadisper(dist_mat, meta[[disp_var]])
  
  set.seed(seed)
  dispersion_test <- vegan::permutest(dispersion_res, permutations = permutations)
  
  list(permanova = permanova_res, dispersion_test = dispersion_test, adonis = adonis)
}
run_permanova_by_mission <- function(dist_mat, meta, permutations = 9999) {
  missions <- unique(meta$Mission)
  missions <- missions[!is.na(missions)]
  
  out <- list()
  
  for (m in missions) {
    meta_m <- meta %>% dplyr::filter(Mission == m)
    
    # skip if too small or degenerate
    if (nrow(meta_m) < 4) next
    if (length(unique(meta_m$compound)) < 2) next
    if (length(unique(meta_m$location)) < 2) next
    
    # subset distance matrix to the same rows (must match rownames)
    keep <- rownames(meta_m)
    dist_m <- as.dist(as.matrix(dist_mat)[keep, keep])
    
    # Crew_ID blocking within mission only if it varies
    has_block_m <- "Crew_ID" %in% colnames(meta_m) &&
      length(unique(meta_m$Crew_ID[!is.na(meta_m$Crew_ID)])) > 1
    
    # PERMANOVA: full model
    perm_full <- adonis2(
      dist_m ~ compound * location,
      data = meta_m,
      permutations = permutations,
      strata = if (has_block_m) meta_m$Crew_ID else NULL
    )
    
    # PERMANOVA: marginal terms (compound, location, interaction)
    perm_margin <- adonis2(
      dist_m ~ compound * location,
      data = meta_m,
      permutations = permutations,
      by = "margin",
      strata = if (has_block_m) meta_m$Crew_ID else NULL
    )
    
    # dispersion diagnostics (important for interpreting PERMANOVA)
    disp_loc <- betadisper(dist_m, meta_m$location)
    disp_loc_test <- permutest(disp_loc)
    
    disp_comp <- betadisper(dist_m, meta_m$compound)
    disp_comp_test <- permutest(disp_comp)
    
    out[[as.character(m)]] <- list(
      n = nrow(meta_m),
      table_compound = table(meta_m$compound),
      table_location = table(meta_m$location),
      has_block = has_block_m,
      permanova_full = perm_full,
      permanova_margin = perm_margin,
      dispersion_location = disp_loc_test,
      dispersion_compound = disp_comp_test
    )
  }
  
  out
}
plot_volcano <- function(volcano_stats, b_target, p_target, tags = NULL,
                         save_suffix) {
  
  # Hits eligible for labeling: FDR <= 0.10
  sig_labels <- volcano_stats %>%
    dplyr::filter(!is.na(!!sym(p_target))) %>%
    dplyr::filter(!!sym(p_target) <= 0.10)
  
  if (!is.null(tags)) {
    sig_labels <- sig_labels %>%
      dplyr::filter(analyte %in% tags)
  }
  
  # Label the 20 most statistically significant hits
  top_labels <- sig_labels %>%
    dplyr::arrange(!!sym(p_target)) %>%
    dplyr::slice_head(n = 20)
  
  # Small reproducible jitter for label starting positions
  set.seed(1)
  top_labels <- top_labels %>%
    dplyr::mutate(
      label_nudge_x = runif(dplyr::n(), -0.12, 0.12),
      label_nudge_y = runif(dplyr::n(),  0.05, 0.20)
    )
  
  plt <- ggplot(
    volcano_stats,
    aes(
      x = !!sym(b_target),
      y = -log10(!!sym(p_target)),
      color = !!sym(b_target) >= 0
    )
  ) +
    geom_point(
      alpha = 0.7,
      size = 2
    ) +
    guides(color = "none") +
    
    ggrepel::geom_text_repel(
      data = top_labels,
      aes(label = analyte),
      size = 5,
      nudge_x = top_labels$label_nudge_x,
      nudge_y = top_labels$label_nudge_y,
      max.overlaps = Inf,
      box.padding = 0.8,
      point.padding = 1.0,
      force = 4,
      force_pull = 0.2,
      min.segment.length = 0,
      segment.size = 0.3,
      seed = 1
    ) +
    
    # FDR <= 0.05
    geom_hline(
      yintercept = -log10(0.05),
      linetype = "dashed",
      linewidth = 0.7
    ) +
    
    # Suggestive FDR <= 0.10
    geom_hline(
      yintercept = -log10(0.10),
      linetype = "dotted",
      linewidth = 0.7
    ) +
    
    geom_vline(
      xintercept = c(-1, 1),
      linetype = "dashed",
      linewidth = 0.7
    ) +
    
    labs(
      x = "Log2 Fold Change",
      y = "-log10(FDR)"
    ) +
    
    theme_minimal() +
    theme(
      text = element_text(size = 16)
    ) +
    ggthemes::scale_color_colorblind()
  
  print(plt)
  print(glue::glue("P value modeled: {p_target}"))
  
  save_fig(
    filename = glue("Figs/{save_suffix}.png"),
    plot = plt,
    width = 8,
    height = 5.5,
    units = "in",
    dpi = 300
  )
  
  return(top_labels)
}
plot_abs_volcano_hits = function(df, analytes,save_suffix,rename=NULL) {
  # 1. Prepare the base long data
  long_df_base = df %>% 
    dplyr::select(dplyr::all_of(analytes), compound, location, well_id, Mission) %>% 
    tidyr::pivot_longer(cols = dplyr::all_of(analytes), names_to = "analyte", values_to = "value")
  
  # 2. Create an "All Missions" duplicate of the data
  all_missions_df = long_df_base %>%
    dplyr::mutate(Mission = "All Missions")
  
  # 3. Combine original data with the aggregate data
  long_df_combined = dplyr::bind_rows(long_df_base, all_missions_df) %>%
    dplyr::mutate(Mission = factor(Mission, levels = c("All Missions", unique(long_df_base$Mission))))
  
  # 4. Calculate means per condition/analyte/mission for the bars
  fig_df = long_df_combined %>%
    dplyr::group_by(analyte, compound, location, Mission) %>%
    dplyr::summarise(mean = mean(value, na.rm = TRUE), .groups = "drop")
  
  # rename if opted in
  if (length(rename) > 0) {
    if (length(rename) %% 2 != 0) {stop("rename must contain pattern/replacement pairs.")}
    
    for (i in seq(1, length(rename), by = 2)) {
      fig_df <- fig_df %>%
        mutate(analyte = case_when(
          analyte == rename[i] ~ rename[i + 1],
          TRUE ~ analyte))
      long_df_combined <- long_df_combined %>%
        mutate(analyte = case_when(
          analyte == rename[i] ~ rename[i + 1],
          TRUE ~ analyte))
    }
  }
  
  # 5. Generate the 4-panel plot
  plt = ggplot2::ggplot() +
    # Bar layers for means
    ggplot2::geom_col(data = fig_df, 
                      ggplot2::aes(x = analyte, y = mean, fill = interaction(compound, location)),
                      position = ggplot2::position_dodge(width = 0.8), width = 0.7) +
    # Point layers for individual samples
    ggplot2::geom_point(data = long_df_combined, 
                        ggplot2::aes(x = analyte, y = value, group = interaction(compound, location)),
                        position = ggplot2::position_dodge(width = 0.8),
                        size = 1.5, alpha = 0.6) + 
    # Label well IDs (cleaning up overlaps)
    # ggrepel::geom_text_repel(data = long_df_combined, 
    #                          ggplot2::aes(x = analyte, y = value, label = well_id, group = interaction(compound, location)),
    #                          position = ggplot2::position_dodge(width = 0.8),
    #                          size = 3, max.overlaps = 10) +
    ggplot2::labs(#title = glue::glue("Protein Abundance: Individual Missions vs. Aggregate"),
                  x = "Protein", y = "Value (pg/mL)", fill = "Condition") + 
    ggplot2::theme_bw() + 
    ggplot2::theme(text = ggplot2::element_text(size = 12), 
                   legend.position = "top",
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
    # Create 4 panels (2x2 grid)
    ggplot2::facet_wrap(~ Mission, ncol = 2, scales = "free_y") +
    ggthemes::scale_color_colorblind()
  
  print(plt)
  
  save_fig(
    filename = glue("Figs/{save_suffix}.png"),
    plot = plt,
    width = 8,
    height = 5.5,
    units = "in",
    dpi = 300
  )
  
  return(list(data = long_df_combined, summary = fig_df))
}
histogram_narrow_ci_hits = function(df,stratifier,indices,quantile_threshold = NA,targs = NA) {
  # first column with analyte: 14
  print(glue("Total Analytes: {ncol(df)-17}"))

  # produce data frame 
  analyte_cols = get_analyte_cols(df)
  if (any(!is.na(targs)))
    analyte_cols = analyte_cols %>% append(targs) %>% unique()
  
  df_long = df %>%
    select(-plate_barcode,-well_id,-sample_name,
           -nomic_sample_id,-sample_dilution,-sample_comments,
           -sample_passed_qc,-`Protein Name:`) %>%
    pivot_longer(cols = all_of(analyte_cols),
                 names_to = "analyte",values_to = "value")
  
  # Get CI
  df_summary = df_long %>% group_by(analyte,!!sym(stratifier)) %>%
    summarise(mean = mean(value, na.rm = TRUE),sd = sd(value, na.rm = TRUE),
      n = sum(!is.na(value)),se = sd / sqrt(n),ci_lower = mean - qt(0.975, df = n - 1) * se,
      ci_upper = mean + qt(0.975, df = n - 1) * se,ci_width = ci_upper - ci_lower,.groups = "drop")
  
  # get difference, so narrow around null
  df_wide = df_summary %>% select(analyte,!!sym(stratifier), mean, se) %>%
    pivot_wider(names_from = !!sym(stratifier), values_from = c(mean,se)) %>%
    mutate(delta = mean_Flight - mean_Ground,se_delta = sqrt(se_Flight^2 + se_Ground^2),
      ci_lower_delta = delta - qnorm(0.975) * se_delta,
      ci_upper_delta = delta + qnorm(0.975) * se_delta,
      ci_width_delta = ci_upper_delta - ci_lower_delta)
  
  # select results with narrow CI
  if (!is.na(quantile_threshold)) {
    threshold = quantile(df_wide$ci_width_delta, quantile_threshold)
    df_wide = df_wide %>% group_by(analyte) %>%
      filter(all(ci_width_delta <= threshold)) %>% ungroup()
  }
  
  # make plt
  plt = ggplot(df_wide,aes(x = analyte,y = delta)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7) +
    geom_errorbar(aes(ymin = ci_lower_delta, ymax = ci_upper_delta),
      position = position_dodge(width = 0.8),width = 0.2) +
    labs(title = glue("Grouped Bar Chart with 95% Confidence Intervals. Quantile: {quantile_threshold}"),
      x = "Category",y = "Mean Value") + theme_bw() + 
    theme(text = element_text(size = 14),legend.position = "top",
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  print(plt)
  
  # return df
  return(df_wide)
}
run_pc_analysis = function(df, exclude=NA, min_defined, transpose=FALSE, hits=NA,
                           add_labels=FALSE,file_label) {
  # 1. Pivot the dataframe to wide format for PCA
  # Added a summarise step to ensure strict deduplication
  df_wide = df %>% dplyr::select(sname, analyte, value) %>%
    dplyr::group_by(sname, analyte) %>%
    dplyr::summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = analyte, values_from = value) %>%
    dplyr::mutate(dplyr::across(-sname, log2))

  # 2. Extract metadata and align it with the wide matrix
  meta_cols = setdiff(colnames(df), c("analyte", "value"))
  meta_df = df %>%
    dplyr::select(dplyr::all_of(meta_cols)) %>%
    dplyr::distinct() %>%
    dplyr::arrange(match(sname, df_wide$sname))
  
  # 3. Create the purely numeric matrix
  X = df_wide %>%
    tibble::column_to_rownames("sname") %>%
    as.data.frame()
  X[] = lapply(X, as.numeric)
  
  # 4. Filter by target hits (if provided)
  if (any(!is.na(hits))) { X = X %>% dplyr::select(dplyr::any_of(hits)) }
  
  # 5. Filter missingness based on min_defined threshold
  # print('Not filtering missingness by min-defined in current iteration')
  X = X[, colMeans(!is.na(X)) >= min_defined, drop = FALSE]
  
  # 6. ZERO-VARIANCE FILTER (Fixes the $fittedX error)
  vars = apply(X, 2, var, na.rm = TRUE)
  X = X[, vars > 0, drop = FALSE]
  
  if (ncol(X) < 2) {
    stop("Not enough valid analytes with non-zero variance passed the thresholds for PCA.")
  }
  
  # 7. Execute PCA Imputation & Decomposition
  # Skip missMDA if the matrix is already 100% complete
  if (sum(is.na(X)) == 0) { X_imp = X
  } else {
    max_dims = min(20, ncol(X) - 1, nrow(X) - 1)
    ncp = missMDA::estim_ncpPCA(X, ncp.max = max_dims)  
    imp = missMDA::imputePCA(X, ncp = ncp$ncp)
    X_imp = imp$completeObs
  }
  
  pca = prcomp(X_imp, scale. = TRUE, center = TRUE)
  
  # 8. Extract Variance Statistics
  var_explained = pca$sdev^2 / sum(pca$sdev^2)
  percent_var = round(100 * var_explained, 2)
  names(percent_var) = paste0("PC", seq_along(percent_var))
  
  # 9. Assemble Scores Dataframe
  scores = as.data.frame(pca$x)
  scores$Mission = factor(meta_df$Mission)
  scores$compound = factor(meta_df$compound)
  scores$location = factor(meta_df$location)
  scores$sample_id = meta_df$sample_name
  scores$sname = meta_df$sname
  scores$SimpleID = meta_df$SimpleID
  
  if ("plate_barcode" %in% colnames(meta_df)) scores$Plate = factor(meta_df$plate_barcode)
  if ("cell_type" %in% colnames(meta_df)) scores$cell_type = factor(meta_df$cell_type)
  
  # 10. Render Plot
  if (length(unique(scores$cell_type))>1)
    plt = ggplot(scores, aes(x = PC1, y = PC2, shape = cell_type, color = location,size=Plate)) +
    labs(shape = "Cell Type",color = "Location")
  else
    plt = ggplot(scores, aes(x = PC1, y = PC2, shape = Mission, color = location,size=Plate)) +
    labs(shape = "Source Mission",color = "Location")
  
  plt = plt + geom_point(alpha = 0.7) + theme_bw() + 
    xlab(glue::glue("PC1: {percent_var[[1]]}% variance")) + 
    ylab(glue::glue("PC2: {percent_var[[2]]}% variance")) +
    ggthemes::scale_color_colorblind()
  
  if (add_labels)
    plt = plt + ggrepel::geom_text_repel(aes(label = SimpleID), size = 5, max.overlaps = 50)
  
  print(plt)
  save_fig(filename = glue("Figs/SuppFig1_PC_{file_label}.png"),plot = plt,
    width = 6,height = 5,units = "in",dpi = 300,bg = "white")
  
  out_list = list(X = X, X_imp = X_imp, plot = plt, pca = pca)
  return(out_list)
}
storey_q <- function(p) {
  if(all(is.na(p))) return(rep(NA_real_, length(p)))
  
  qvals <- rep(NA_real_, length(p))
  valid_idx <- !is.na(p)
  
  # Protect against pi0 estimation failure in sparse arrays
  tryCatch({
    qobj <- qvalue::qvalue(p[valid_idx])
    qvals[valid_idx] <- qobj$qvalues
  }, error = function(e) {
    message("Notice: qvalue pi0 estimation failed due to non-uniform nulls. Falling back to BH FDR.")
    qvals[valid_idx] <<- p.adjust(p[valid_idx], method = "BH")
  })
  
  return(qvals)
}
map_nomic_to_hgnc <- function(df, analyte_col = "analyte") {
  df %>%
    mutate(
      # Apply static dictionary first
      hgnc_symbol = case_when(
        !!sym(analyte_col) %in% names(nomic_to_hgnc) ~ nomic_to_hgnc[!!sym(analyte_col)],
        TRUE ~ !!sym(analyte_col)
      ),
      # Regex: Strip hyphens/spaces from systematic families (e.g., IL-6 -> IL6, ADAM-TS 1 -> ADAMTS1)
      hgnc_symbol = str_replace(hgnc_symbol, "^(IL|MMP|FGF|CCL|CXCL|BMP|VEGF|Wnt|CX3CL|CD)-? ?([A-Za-z0-9]+)$", "\\1\\2"),
      hgnc_symbol = str_replace(hgnc_symbol, "^ADAM-TS ", "ADAMTS"),
      hgnc_symbol = str_replace(hgnc_symbol, "^Wnt", "WNT")
    )
}
check_hits_gsea = function(df,minsize=5) {

  # downloaded from: https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp#H
  set.seed(1)
  
  msig_h <- fromJSON("h.all.v2026.1.Hs.txt") #MSigDB Hallmark
  pathways_hallmark <- lapply(msig_h, `[[`, "geneSymbols")
  
  msig_c <- fromJSON("c2.cp.v2026.1.Hs.txt") #MSigDB C2 Canonical pathways
  pathways_c2_canonical <- lapply(msig_c, `[[`, "geneSymbols")
  
  msig_g <- fromJSON("c5.go.bp.v2026.1.Hs.txt") #MSigDB C5 GO Biological process
  pathways_c5_go <- lapply(msig_g, `[[`, "geneSymbols")
  
  msig_i <- fromJSON("c7.immunesigdb.v2026.1.Hs.txt") #MSigDB C7 ImmuneSigDB subset of C7
  pathways_c7_immune <- lapply(msig_i, `[[`, "geneSymbols")
  
  # Map analyte names to GSEA
  df_mapped <- map_nomic_to_hgnc(df, "analyte")
  
  stats_conv <- df_mapped %>%
    filter(!is.na(score)) %>%
    group_by(hgnc_symbol) %>%
    summarise(score = mean(score, na.rm = TRUE), .groups = "drop") %>%
    select(hgnc_symbol, score) %>%
    deframe()
  
  all_pathways <- c(
    pathways_hallmark,
    pathways_c2_canonical,
    pathways_c5_go,
    pathways_c7_immune
  )
  
  fg_h <- fgseaMultilevel(pathways_hallmark,stats_conv, minSize=minsize,maxSize=500,eps = 0,nproc=4)
  fg_c <- fgseaMultilevel(pathways_c2_canonical,stats_conv, minSize=minsize,maxSize=500,eps = 0,nproc=4)
  fg_g <- fgseaMultilevel(pathways_c5_go,stats_conv, minSize=minsize,maxSize=500,eps = 0,nproc=4)
  fg_i = fgseaMultilevel(pathways_c7_immune,stats_conv, minSize=minsize,maxSize=500,eps = 0,nproc=4)

  pathways_reactome <- pathways_c2_canonical[grepl("^REACTOME_", names(pathways_c2_canonical))]
  fg_r <- fgseaMultilevel(pathways_reactome, stats_conv, minSize=minsize, maxSize=500,eps = 0,nproc=4)
  
  unmapped_overlap <- sum(df$analyte %in% unique(unlist(all_pathways)))
  mapped_overlap <- sum(names(stats_conv) %in% unique(unlist(all_pathways)))
  
  print(glue("Pre-mapping GSEA overlap: {unmapped_overlap} / {nrow(df)}"))
  print(glue("Post-mapping GSEA overlap: {mapped_overlap} / {length(stats_conv)}"))
  
  out_list = list(
    hallmark = fg_h,
    canonical = fg_c,
    go_bp = fg_g,
    reactome = fg_r,
    immune = fg_i
  )
  
  for (l in out_list)
    print(glue("Num FDR Significant (padj < 0.25; ie Broad cutoff): {nrow(l %>% filter(padj <= 0.25))}"))
  
  return(out_list)
}
calculate_global_meta_analysis <- function(stats_list, min_presence = 3) {
  print("Input data already log2 transformed.")
  
  # Combine and derive standard error and inverse-variance weights
  df_combined <- dplyr::bind_rows(stats_list, .id = "cell_type") %>%
    dplyr::mutate(
      se = abs(coef / t_stat),
      weight = 1 / (se^2)
    )
  
  meta_res <- df_combined %>%
    dplyr::group_by(analyte) %>%
    dplyr::summarise(
      n_cell_types = dplyr::n(),
      sum_weight = sum(weight, na.rm = TRUE),
      meta_beta = sum(coef * weight, na.rm = TRUE) / sum_weight,
      meta_se = sqrt(1 / sum_weight),
      meta_z = meta_beta / meta_se,
      meta_p_value = 2 * (1 - pnorm(abs(meta_z))),
      
      # Heterogeneity calculation (Cochran's Q and I^2)
      Q = sum(weight * (coef - meta_beta)^2, na.rm = TRUE),
      df = n_cell_types - 1,
      I2 = ifelse(df > 0, pmax(0, (Q - df) / Q) * 100, NA_real_),
      
      .groups = "drop"
    ) %>%
    dplyr::filter(n_cell_types >= min_presence) %>%
    dplyr::mutate(
      meta_p_adj_bh = p.adjust(meta_p_value, method = "BH"),
      meta_qvalue = storey_q(meta_p_value) 
    ) %>%
    dplyr::arrange(meta_p_adj_bh)
  
  return(meta_res)
}
calculate_global_pooled_limma <- function(long_data_list, var_interest = "location", target_val = "Flight", baseline_val = "Ground") {
  
  cell_types <- names(long_data_list)
  if (is.null(cell_types)) stop("Input list must be named.")
  
  df_pooled <- dplyr::bind_rows(long_data_list, .id = "cell_type") %>%
    dplyr::mutate(
      group = factor(paste(cell_type, !!sym(var_interest), sep = "_")),
      Mission = factor(make.names(Mission)),
      plate_barcode = factor(make.names(plate_barcode))
    )
  
  mat_pooled <- df_pooled %>%
    dplyr::select(sname, analyte, value) %>%
    dplyr::group_by(sname, analyte) %>%
    dplyr::summarise(value = median(value, na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = sname, values_from = value) %>%
    tibble::column_to_rownames("analyte") %>%
    as.matrix()
  
  storage.mode(mat_pooled) <- "double"
  mat_pooled <- log2(pmax(mat_pooled, .Machine$double.eps))
  
  meta_pooled <- df_pooled %>%
    dplyr::select(sname, group, Mission, plate_barcode) %>%
    dplyr::distinct() %>%
    dplyr::arrange(match(sname, colnames(mat_pooled)))
  
  design_pooled <- model.matrix(~ 0 + group + Mission + plate_barcode, data = meta_pooled)
  colnames(design_pooled) <- make.names(colnames(design_pooled))
  
  fit_pooled <- limma::lmFit(mat_pooled, design_pooled)
  
  contrast_terms <- sapply(cell_types, function(ct) {
    paste0("(group", ct, "_", target_val, " - group", ct, "_", baseline_val, ")")
  })
  contrast_formula <- paste0("(", paste(contrast_terms, collapse = " + "), ") / ", length(cell_types))
  
  contrast_matrix <- limma::makeContrasts(contrasts = contrast_formula, levels = design_pooled)
  colnames(contrast_matrix) <- "Global_Effect"
  
  fit_contr <- limma::contrasts.fit(fit_pooled, contrast_matrix)
  fit_contr <- limma::eBayes(fit_contr, robust = TRUE, trend = TRUE)
  
  res <- limma::topTable(fit_contr, coef = "Global_Effect", number = Inf, sort.by = "none") %>%
    tibble::rownames_to_column("analyte") %>%
    dplyr::mutate(
      p_adj_bh = p.adjust(P.Value, method = "BH"),
      p_qvalue = storey_q(P.Value)
    ) %>%
    dplyr::arrange(p_adj_bh)
  
  return(res)
}
plot_analyte_forest <- function(stats_list, meta_results, target_analyte, target_term = NULL,
                                save_suffix) {
  
  # 1. Extract univariate/multivariate data for the target analyte
  df_combined <- dplyr::bind_rows(stats_list, .id = "cell_type") %>%
    dplyr::filter(analyte == target_analyte)
  
  if (nrow(df_combined) == 0) {
    stop(glue::glue("Analyte '{target_analyte}' not found in the provided stats_list."))
  }
  
  # Handle multivariate wide format if a target_term is provided
  if (!is.null(target_term)) {
    beta_col <- paste0("beta_", target_term)
    t_col <- paste0("t_stat_", target_term)
    
    if (!all(c(beta_col, t_col) %in% colnames(df_combined))) {
      stop(glue::glue("Columns '{beta_col}' and/or '{t_col}' not found. Check your target_term."))
    }
    
    # Rename for downstream calculations
    df_combined <- df_combined %>%
      dplyr::rename(coef = !!sym(beta_col), t_stat = !!sym(t_col))
  }
  
  # Calculate 95% Confidence Intervals for individual studies
  df_combined <- df_combined %>%
    dplyr::mutate(
      se = abs(coef / t_stat),
      ci_lower = coef - 1.96 * se,
      ci_upper = coef + 1.96 * se,
      type = "Individual",
      label = cell_type
    )
  
  # 2. Extract meta-analysis data
  meta_row <- meta_results %>%
    dplyr::filter(analyte == target_analyte)
  
  if (nrow(meta_row) == 0) {
    stop(glue::glue("Analyte '{target_analyte}' not found in meta_results."))
  }
  
  meta_df <- dplyr::tibble(
    cell_type = "Overall",
    coef = meta_row$meta_beta,
    se = meta_row$meta_se,
    ci_lower = meta_row$meta_beta - 1.96 * meta_row$meta_se,
    ci_upper = meta_row$meta_beta + 1.96 * meta_row$meta_se,
    type = "Summary",
    label = "Overall Meta-Analysis"
  )
  
  # 3. Combine and establish y-axis ordering
  plot_df <- dplyr::bind_rows(df_combined, meta_df) %>%
    dplyr::mutate(
      label = factor(label, levels = c("Overall Meta-Analysis", rev(names(stats_list))))
    )
  
  # 4. Extract summary statistics for the subtitle
  i2_text <- ifelse(is.na(meta_row$I2), "NA", paste0(round(meta_row$I2, 1), "%"))
  p_text <- signif(meta_row$meta_p_adj_bh, 3)
  
  # 5. Generate Plot
  plt <- ggplot2::ggplot(plot_df, ggplot2::aes(x = coef, y = label)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.8) +
    ggplot2::geom_errorbarh(data = subset(plot_df, type == "Individual"),
                            ggplot2::aes(xmin = ci_lower, xmax = ci_upper), 
                            height = 0.2, color = "black", linewidth = 0.6) +
    ggplot2::geom_point(data = subset(plot_df, type == "Individual"),
                        size = 3, color = "dodgerblue4") +
    ggplot2::geom_errorbarh(data = subset(plot_df, type == "Summary"),
                            ggplot2::aes(xmin = ci_lower, xmax = ci_upper), 
                            height = 0, color = "firebrick", linewidth = 1) +
    ggplot2::geom_point(data = subset(plot_df, type == "Summary"),
                        shape = 18, size = 5, color = "firebrick") +
    ggplot2::theme_bw() +
    ggplot2::labs(
      subtitle = glue::glue("Global Heterogeneity (I^2): {i2_text} | Adjusted Global p-value: {p_text}"),
      x = "Log2 Fold Change",
      y = ""
    ) +
    ggplot2::theme(
      text = ggplot2::element_text(size = 14),
      axis.text.y = ggplot2::element_text(
        # face = ifelse(levels(plot_df$label) == "Overall Meta-Analysis", "bold", "plain"),
        size = 12
      ),
      panel.grid.minor.y = ggplot2::element_blank()
    )
  
  print(plt)
  
  save_fig(
    filename = glue("Figs/{save_suffix}.png"),
    plot = plt,
    width = 8,
    height = 5.5,
    units = "in",
    dpi = 300
  )
  
  return(list(plot = plt, data = plot_df))
}
calculate_multivariate_meta_analysis <- function(stats_list, target_term, min_presence = 3,i2_cut) {
  
  # Define the specific columns to extract based on the target interaction/effect
  beta_col <- paste0("beta_", target_term)
  t_col <- paste0("t_stat_", target_term)
  
  # Iterate through the list, extract the specific term, and unify column names
  df_combined <- purrr::map_dfr(names(stats_list), function(ct) {
    df <- stats_list[[ct]]
    
    if (!all(c(beta_col, t_col) %in% colnames(df))) {
      warning(glue::glue("Columns for term '{target_term}' not found in {ct}. Skipping."))
      return(NULL)
    }
    
    df %>%
      dplyr::select(analyte, beta = !!sym(beta_col), t_stat = !!sym(t_col)) %>%
      dplyr::mutate(cell_type = ct)
  })
  
  if (nrow(df_combined) == 0) {
    stop("No valid data extracted. Check your target_term string.")
  }
  
  # Calculate Standard Error, Weights, and run the Meta-Analysis
  meta_res <- df_combined %>%
    dplyr::mutate(
      se = abs(beta / t_stat),
      weight = 1 / (se^2)
    ) %>%
    dplyr::group_by(analyte) %>%
    dplyr::summarise(
      n_cell_types = dplyr::n(),
      sum_weight = sum(weight, na.rm = TRUE),
      meta_beta = sum(beta * weight, na.rm = TRUE) / sum_weight,
      meta_se = sqrt(1 / sum_weight),
      meta_z = meta_beta / meta_se,
      meta_p_value = 2 * (1 - pnorm(abs(meta_z))),
      
      # Heterogeneity (I^2)
      Q = sum(weight * (beta - meta_beta)^2, na.rm = TRUE),
      df = n_cell_types - 1,
      I2 = ifelse(df > 0, pmax(0, (Q - df) / Q) * 100, NA_real_),
      .groups = "drop"
    ) %>%
    dplyr::filter(n_cell_types >= min_presence) %>%
    dplyr::mutate(
      meta_p_adj_bh = ifelse(I2 <= i2_cut,p.adjust(meta_p_value,method='BH'),NA),
      
      #meta_p_adj_bh = p.adjust(meta_p_value, method = "BH"),
      meta_qvalue = storey_q(meta_p_value)
    ) %>%
    dplyr::arrange(meta_p_adj_bh)
  
  return(meta_res)
}
plot_gsea_dotplot <- function(gsea_result, padj_cutoff = 0.25, top_n = 20,save_suffix) {
  print("Making color-blind friendly plot")
  if (nrow(gsea_result) == 0) {
    message("No pathways found in the provided GSEA result.")
    return(NULL)
  }
  
  plot_df <- gsea_result %>%
    dplyr::filter(padj <= padj_cutoff) %>%
    dplyr::slice_max(order_by = abs(NES), n = top_n) %>%
    mutate(pathway_edit = ifelse(str_detect(pathway,"REACTOME_REGULATION_OF_INSULIN_LIKE_GROWTH_FACTOR_IGF_TRANSPORT_AND_UPTAKE_BY_INSULIN_LIKE_GROWTH_FACTOR_BINDING_PROTEINS_IGFBPS"),
                            "REACTOME_IGFBPS-IGF_TRANSPORT_AND_UPTAKE_REGULATION",pathway),
           pathway_edit = ifelse(pathway == "WP_OVERVIEW_OF_PROINFLAMMATORY_AND_PROFIBROTIC_MEDIATORS",
                            "PROINFLAMMATORY_AND_PROFIBROTIC_MEDIATORS",pathway_edit),
           pathway_edit = ifelse(pathway == "WP_SARSCOV2_INNATE_IMMUNITY_EVASION_AND_CELLSPECIFIC_IMMUNE_RESPONSE",
                                 "WP_S-COV2_INNATE_IMMUNITY_EVASION + CELLSPECIFIC_IMMUNITY",pathway_edit),
           pathway_edit = str_replace(pathway_edit,"GOBP",""),
           pathway_edit = str_replace(pathway_edit,"OLIGODENDROCYTE_SPECIFICATION_AND_DIFFERENTIATION_LEADING_TO_MYELIN_COMPONENTS_FOR_CNS",
                                      "OLIGODENDROCYTE_SPECIFICATION/DIFFERENTIATION"),
           pathway_edit = str_replace(pathway_edit,"_NEGATIVE_REGULATION_OF_TRANSMEMBRANE_RECEPTOR_PROTEIN_SERINE_THREONINE_KINASE_SIGNALING_PATHWAY",
                                      "_NEGATIVE_REGULATION_TRANSMEMBRANE_STK_SIGNALING_PATHWAY"),
           pathway_edit = str_replace(pathway_edit,"_NEGATIVE_REGULATION_OF_CELLULAR_RESPONSE_TO_GROWTH_FACTOR_STIMULUS",
                                      "_NEGATIVE_REGULATION_GF_CELLULAR_RESPONSE"))

  if (nrow(plot_df) == 0) {
    message(glue::glue("No pathways met the padj <= {padj_cutoff} threshold."))
    return(NULL)
  }
  
  # Format data for plotting
  plot_df <- plot_df %>%
    dplyr::mutate(
      # Clean MSigDB prefixes and underscores for cleaner y-axis labels
      pathway_clean = stringr::str_replace_all(pathway_edit, "^(HALLMARK|REACTOME|KEGG|GO|WP)_", ""),
      pathway_clean = stringr::str_replace_all(pathway_clean, "_", " "),
      
      # Order the pathways by NES so the plot is sorted top to bottom
      pathway_clean = forcats::fct_reorder(pathway_clean, NES),
      
      # Calculate -log10(padj), using pmax to prevent -Inf if fgsea outputs a literal 0
      neg_log_padj = -log10(pmax(padj, .Machine$double.eps))
    )
  
  # Generate the plot
  plt <- ggplot2::ggplot(plot_df, ggplot2::aes(x = NES, y = pathway_clean)) 
  if (nrow(plot_df) == 1)
    plt = plt + geom_point(
      aes(size = neg_log_padj, fill = NES),
      shape = 21,
      color = "black",
      stroke = 0.6,
      alpha = 0.9
    )
  else
    plt = plt + ggplot2::geom_point(ggplot2::aes(size = neg_log_padj, color = NES), alpha = 0.8) 
  plt = plt + ggplot2::scale_color_gradient2(low = "dodgerblue4", mid = "white", high = "firebrick", midpoint = 0) +
    ggplot2::theme_bw() +
    #guides(size = "none",color = "none") +
    ggplot2::theme(
      text = ggplot2::element_text(size = 14),
      axis.text.y = ggplot2::element_text(size = 10)
    ) +
    ggplot2::labs(
      x = "Normalized Enrichment Score (NES)",
      y = NULL,
      size = "-log10(FDR)",
      color = "NES"
    )
  print(plt)
  
  save_fig(filename = glue("Figs/{save_suffix}.png"),
         plot = plt,
         width = 9, height = 4.5, units = "in", 
         dpi = 300)
  plot_df
}
meta_analyze_permanova_by_covariate <- function(results_list, min_k = 2) {
  
  if (is.null(names(results_list)) || any(names(results_list) == "")) {
    names(results_list) <- paste0("result_", seq_along(results_list))
  }
  
  fisher_p <- function(p) {
    p <- as.numeric(p)
    p <- p[!is.na(p)]
    
    if (length(p) < min_k) return(NA_real_)
    
    p <- pmax(p, .Machine$double.xmin)
    stat <- -2 * sum(log(p))
    df <- 2 * length(p)
    
    stats::pchisq(stat, df = df, lower.tail = FALSE)
  }
  
  extract_one <- function(tab, cell_name) {
    
    if (is.null(tab)) {
      warning(cell_name, ": NULL result")
      return(tibble::tibble())
    }
    
    tab_df <- as.data.frame(tab)
    tab_df$effect <- rownames(tab_df)
    
    message(cell_name, " rows: ", paste(tab_df$effect, collapse = ", "))
    
    p_col <- grep("^Pr", colnames(tab_df), value = TRUE)
    
    if (length(p_col) == 0) {
      warning(cell_name, ": no p-value column found")
      return(tibble::tibble())
    }
    
    tab_df %>%
      dplyr::filter(!effect %in% c("Model", "Residual", "Total")) %>%
      dplyr::transmute(
        cell_type = cell_name,
        effect = as.character(effect),
        Df = if ("Df" %in% colnames(tab_df)) as.numeric(Df) else NA_real_,
        SumOfSqs = if ("SumOfSqs" %in% colnames(tab_df)) as.numeric(SumOfSqs) else NA_real_,
        R2 = if ("R2" %in% colnames(tab_df)) as.numeric(R2) else NA_real_,
        F_value = if ("F" %in% colnames(tab_df)) as.numeric(F) else NA_real_,
        p_value = as.numeric(.data[[p_col[1]]])
      )
  }
  
  long_res <- purrr::imap_dfr(results_list, extract_one)
  
  if (nrow(long_res) == 0) {
    stop("No usable covariate-level PERMANOVA rows found.")
  }
  
  meta_res <- long_res %>%
    dplyr::group_by(effect) %>%
    dplyr::summarise(
      k = sum(!is.na(p_value)),
      included_cell_types = paste(cell_type[!is.na(p_value)], collapse = "; "),
      p_fisher = fisher_p(p_value),
      mean_R2 = if (all(is.na(R2))) NA_real_ else mean(R2, na.rm = TRUE),
      median_R2 = if (all(is.na(R2))) NA_real_ else stats::median(R2, na.rm = TRUE),
      max_R2 = if (all(is.na(R2))) NA_real_ else max(R2, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      q_fisher = stats::p.adjust(p_fisher, method = "BH")
    ) %>%
    dplyr::arrange(q_fisher, p_fisher)
  
  list(
    meta = meta_res,
    long = long_res
  )
}
make_global_table = function(pbmc_permanova_results,cd34_permanova_results,
                             hep_permanova_results,k562_permanova_results,
                             hek_permanova_results,permanova_meta) {
  extract_adonis_table <- function(adonis_obj, cell_type) {
    tab <- as.data.frame(adonis_obj)
    tab$effect <- rownames(tab)
    
    p_col <- grep("^Pr", colnames(tab), value = TRUE)[1]
    
    tab %>%
      dplyr::filter(!effect %in% c("Model", "Residual", "Total")) %>%
      dplyr::transmute(
        cell_type = cell_type,
        model_scope = "Cell-specific",
        effect = as.character(effect),
        Df = if ("Df" %in% colnames(tab)) as.numeric(Df) else NA_real_,
        SumOfSqs = if ("SumOfSqs" %in% colnames(tab)) as.numeric(SumOfSqs) else NA_real_,
        R2 = if ("R2" %in% colnames(tab)) as.numeric(R2) else NA_real_,
        F_value = if ("F" %in% colnames(tab)) as.numeric(F) else NA_real_,
        p_value = as.numeric(.data[[p_col]])
      )
  }
  permanova_cell_table <- dplyr::bind_rows(
    extract_adonis_table(pbmc_permanova_results$adonis, "PBMC"),
    extract_adonis_table(cd34_permanova_results$adonis, "CD34"),
    extract_adonis_table(hep_permanova_results$adonis,  "HEP"),
    extract_adonis_table(k562_permanova_results$adonis, "K562"),
    extract_adonis_table(hek_permanova_results$adonis,  "HEK293")
  ) %>%
    dplyr::mutate(
      q_value = p.adjust(p_value, method = "BH"),
      sig_label = dplyr::case_when(
        is.na(q_value) ~ "",
        q_value < 0.001 ~ "***",
        q_value < 0.01  ~ "**",
        q_value < 0.05  ~ "*",
        TRUE ~ ""
      )
    )
  permanova_meta_table <- permanova_meta$meta %>%
    dplyr::transmute(
      cell_type = "Meta across cells",
      model_scope = "Meta-analysis",
      effect = effect,
      Df = NA_real_,
      SumOfSqs = NA_real_,
      R2 = median_R2,
      F_value = NA_real_,
      p_value = p_fisher,
      q_value = q_fisher,
      sig_label = dplyr::case_when(
        is.na(q_fisher) ~ "",
        q_fisher < 0.001 ~ "***",
        q_fisher < 0.01  ~ "**",
        q_fisher < 0.05  ~ "*",
        TRUE ~ ""
      ),
      k = k,
      included_cell_types = included_cell_types,
      mean_R2 = mean_R2,
      median_R2 = median_R2,
      max_R2 = max_R2
    )
  permanova_full_table <- permanova_cell_table %>%
    dplyr::mutate(
      k = NA_integer_,
      included_cell_types = NA_character_,
      mean_R2 = NA_real_,
      median_R2 = NA_real_,
      max_R2 = NA_real_
    ) %>%
    dplyr::bind_rows(permanova_meta_table) %>%
    dplyr::mutate(
      effect = dplyr::recode(
        effect,
        compound = "Treatment",
        location = "Location",
        Mission = "Mission",
        plate_barcode = "Plate",
        .default = effect
      )
    ) %>%
    dplyr::arrange(
      factor(cell_type, levels = c("PBMC", "CD34", "HEP", "K562", "HEK293", "Meta across cells")),
      effect
    )
  permanova_manuscript_table <- permanova_full_table %>%
    dplyr::select(
      cell_type,
      model_scope,
      effect,
      R2,
      F_value,
      p_value,
      q_value,
      sig_label,
      included_cell_types
    ) %>%
    dplyr::mutate(
      R2 = round(R2, 4),
      F_value = round(F_value, 3),
      p_value = signif(p_value, 3),
      q_value = signif(q_value, 3)
    )
  return(list(full_table=permanova_full_table,manuscript_table=permanova_manuscript_table))
}
make_global_plot = function(permanova_full_table,file_ext) {
  
  effects_to_plot <- c("Treatment", "Location", "Mission", "Plate")
  cell_order <- c("PBMC", "CD34", "HEP", "K562", "HEK293", "Meta across cells")
  
  heatmap_df <- permanova_full_table %>%
    dplyr::mutate(
      effect = dplyr::recode(
        effect,
        compound = "Treatment",
        location = "Location",
        Mission = "Mission",
        plate_barcode = "Plate",
        .default = effect
      ),
      cell_type = factor(cell_type, levels = cell_order),
      effect = factor(effect, levels = effects_to_plot)
    ) %>%
    dplyr::filter(effect %in% effects_to_plot) %>%
    tidyr::complete(
      cell_type = factor(cell_order, levels = cell_order),
      effect = factor(effects_to_plot, levels = effects_to_plot)
    ) %>%
    dplyr::mutate(
      label = dplyr::case_when(
        is.na(R2) ~ "",
        !is.na(sig_label) & sig_label != "" ~ paste0(sprintf("%.3f", R2), "\n", sig_label),
        TRUE ~ sprintf("%.3f", R2)
      ),
      text_color = dplyr::case_when(
        is.na(R2) ~ "black",
        R2 >= 0.04 ~ "white",
        TRUE ~ "black"
      )
    )
  
  p_permanova_heatmap <- ggplot(
    heatmap_df,
    aes(x = effect, y = cell_type, fill = R2)
  ) +
    geom_tile(color = "white", linewidth = 0.8) +
    geom_text(
      aes(label = label, color = text_color),
      size = 3.5,
      lineheight = 0.9
    ) +
    scale_color_identity() +
    scale_fill_viridis_c(
      option = "magma",
      direction = -1,
      na.value = "grey90",
      labels = scales::percent_format(accuracy = 1)
    ) +
    labs(
      x = NULL,
      y = NULL,
      fill = expression(PERMANOVA~R^2),
      title = "PERMANOVA variance explained across cell types",
      subtitle = "Tile color shows R²; asterisks denote BH-FDR significance"
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(face = "bold"),
      legend.position = "right"
    )
  
  print(p_permanova_heatmap)
  
  save_fig(filename = glue("Figs/{file_ext}_permanova_r2_heatmap.png"),
         plot = p_permanova_heatmap,
         width = 6.5, height = 4.5, units = "in", 
         dpi = 300)
  
  return(p_permanova_heatmap)
}
plot_volcano_multi <- function(volcano_list,b_target,p_target,
    analysis_names = names(volcano_list),tags = NULL,
    label_n = 20,p_cutoff = 0.10,lfc_cutoff = 1,
    save_suffix = NULL,out_dir = "Figs",rename=NULL) {
  
  if (is.null(analysis_names) || any(is.na(analysis_names)) || any(analysis_names == "")) {
    analysis_names <- paste0("Analysis ", seq_along(volcano_list))
  }
  
  analysis_levels <- analysis_names
  
  plot_df <- purrr::map2_dfr(volcano_list,analysis_names,~ {
      if (is.null(.x) || nrow(.x) == 0) {
        return(tibble::tibble())
      }
      .x %>%
        dplyr::mutate(
          analysis = .y,
          neg_log10_p = -log10(.data[[p_target]]),
          direction = dplyr::case_when(
            .data[[b_target]] > 0 ~ "Positive",
            .data[[b_target]] < 0 ~ "Negative",
            TRUE ~ "Zero"
          ),
          significant = !is.na(.data[[p_target]]) & .data[[p_target]] <= p_cutoff)}) %>% 
    dplyr::mutate(analysis = factor(analysis, levels = analysis_levels))
  
  # If all volcano_list entries are NULL, create an empty plotting frame
  # with the required columns so ggplot/faceting still works.
  if (nrow(plot_df) == 0) {
    plot_df <- tibble::tibble(
      analyte = character(),
      analysis = factor(character(), levels = analysis_levels),
      neg_log10_p = numeric(),
      direction = character()
    )
    
    plot_df[[b_target]] <- numeric()
    plot_df[[p_target]] <- numeric()
  }
  
  sig_labels <- plot_df %>%
    dplyr::filter(!is.na(.data[[p_target]])) %>%
    dplyr::filter(.data[[p_target]] <= p_cutoff | analyte %in% tags)
  
  if (!is.null(tags)) { sig_labels <- sig_labels %>% dplyr::filter(analyte %in% tags) }
  
  top_labels <- sig_labels %>%
    dplyr::group_by(analysis) %>%
    dplyr::arrange(dplyr::desc(abs(.data[[b_target]])), .by_group = TRUE) %>%
    dplyr::slice_head(n = label_n) %>%
    dplyr::ungroup()
  
  hit_summary <- plot_df %>%
    dplyr::group_by(analysis) %>%
    dplyr::summarise(
      n_analytes = dplyr::n(),
      n_passing_p = sum(.data[[p_target]] <= p_cutoff, na.rm = TRUE),
      n_passing_p_and_lfc = sum(
        .data[[p_target]] <= p_cutoff & abs(.data[[b_target]]) >= lfc_cutoff,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    tidyr::complete(
      analysis = factor(analysis_levels, levels = analysis_levels),
      fill = list(
        n_analytes = 0,
        n_passing_p = 0,
        n_passing_p_and_lfc = 0
      )
    ) 
  
  # rename if desired
  stopifnot(length(rename) %% 2 == 0)
  if (length(rename) > 0) {
    for (i in seq(1, length(rename), by = 2)) {
      pattern <- rename[i]
      replacement <- rename[i + 1]
      top_labels = top_labels %>% mutate(analyte = ifelse(analyte == pattern,replacement,analyte))
    }
  }
  
  plt <- ggplot(plot_df,aes(x = .data[[b_target]],y = neg_log10_p,color = direction)) +
    geom_point(alpha = 0.7, size = 2) +
    ggrepel::geom_text_repel(
      data = top_labels,
      aes(label = analyte),
      size = 4,
      max.overlaps = Inf,
      box.padding = 0.7,
      point.padding = 0.6,
      force = 4,
      force_pull = 0.2,
      min.segment.length = 0,
      segment.size = 0.3,
      seed = 1,
      show.legend = FALSE
    )
  if (!is.null(volcano_list[[2]])) plt = plt + facet_wrap(~analysis, scales = "free_y", drop = FALSE) 
  plt = plt + geom_hline(yintercept = -log10(0.05),linetype = "dashed",linewidth = 0.7) +
    geom_vline(
      xintercept = c(-lfc_cutoff, lfc_cutoff),
      linetype = "dashed",
      linewidth = 0.7
    ) +
    labs(x = "Log2 Fold Change",y = "-log10(FDR)") +
    theme_minimal() +
    theme(
      text = element_text(size = 16),
      legend.position = "none",
      strip.text = element_text(size = 14)
    ) + ggthemes::scale_color_colorblind()
  
  print(plt)
  print(glue::glue("P value modeled: {p_target}"))
  print(hit_summary)
  
  if (!is.null(save_suffix)) {
    if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
    
    save_fig(
      filename = file.path(out_dir, glue::glue("{save_suffix}.png")),
      plot = plt,
      width = 10,
      height = 5.5,
      units = "in",
      dpi = 300
    )
  }
  
  return(list(
    plot = plt,
    top_labels = top_labels,
    hit_summary = hit_summary,
    plot_data = plot_df
  ))
}
leave_mission_out_multi = function(pbmc_impute,pbmc_nonimpute,cd34_stats_wohits,hep_stats_wohits,
      min_defined,comp) {
  multivar_list = list()
  
  for (m in c("Mission 2","Mission 1","Mission 3")) {
    print(glue("Sens w/o {m}"))
    
    # need to recompute analytes to exclude given limited sample set
    pbmc_exclude = identify_analytes_under_percent_missing(pbmc_nonimpute %>% 
      filter(Mission != m),min_defined,condition="group_wise")
    focus_long <- make_volcano_data(pbmc_impute %>% filter(Mission != m),groups = comp, 
      mdl = "multi",var_interest = "compound",exclude = pbmc_exclude, 
      p_target = "none",remove_negative = TRUE)
    
    ### do stats for PBMC only
    multivar_list[[paste0("PBMC_",m)]] = calculate_volcano_stats_multivariate2_limma_pureadditive(
      df = focus_long %>% filter(Mission != m), # filter unnecessary, but sanity check
      strat = "compound",
      strat_vals = comp,
      space_hits = NULL,block_var = "Crew_ID") %>% arrange(p_adj_bh_Global_KMP_Effect)
    
    ### do stats for Meta analysis
    meta_multi_stats_list_no_hits <- list(
      PBMC = multivar_list[[paste0("PBMC_",m)]],
      CD34 = cd34_stats_wohits,
      HEP  = hep_stats_wohits)
    
    # need to get space hits for univar
    multivar_list[[paste0("Meta_Tx_NoHits_",m)]] <- calculate_multivariate_meta_analysis(
      stats_list = meta_multi_stats_list_no_hits,
      target_term = "Global_KMP_Effect",
      min_presence = 3,i2_cut=25
    )
    
    print("Num hits PBMC restricted analysis")
    print(nrow(multivar_list[[paste0("PBMC_",m)]] %>% filter(p_adj_bh_Global_KMP_Effect <= 0.05)))
    
    print("Num hits Meta KMP analysis")
    print(nrow(multivar_list[[paste0("Meta_Tx_NoHits_",m)]] %>% filter(meta_p_adj_bh <= 0.05)))
  }
  return(multivar_list)
}
leave_mission_out_hits <- function(
    pbmc_impute,
    pbmc_nonimpute,
    cd34_stats_whits,
    space_hits,
    min_defined = 1.0,
    comp = c("Ctrl", "KMP"),
    block_var = "Crew_ID"
) {
  
  multivar_list <- list()
  
  # Works whether missions are Fram2/Inspiration4/etc.
  # or Mission 1/Mission 2/Mission 3
  missions <- unique(as.character(pbmc_impute$Mission))
  
  for (m in missions) {
    
    message(glue::glue("Sensitivity without {m}"))
    
    # Recompute QC after removing the mission
    pbmc_exclude <- identify_analytes_under_percent_missing(
      pbmc_nonimpute %>%
        dplyr::filter(Mission != m),
      min_defined,
      condition = "group_wise"
    )
    
    focus_long <- make_volcano_data(
      pbmc_impute %>%
        dplyr::filter(Mission != m),
      groups = comp,
      mdl = "multi",
      var_interest = "compound",
      exclude = pbmc_exclude,
      p_target = "none",
      remove_negative = TRUE
    )
    
    # Keep the ORIGINAL focused spaceflight-hit set.
    # Only remove an analyte if it actually fails QC after mission removal.
    hits_available <- intersect(
      space_hits,
      unique(focus_long$analyte)
    )
    
    message(
      glue::glue(
        "{length(hits_available)} / {length(space_hits)} ",
        "original spaceflight hits available after removing {m}"
      )
    )
    
    pbmc_multi <- calculate_volcano_stats_multivariate2_limma_pureadditive(
      df = focus_long,
      strat = "compound",
      strat_vals = comp,
      space_hits = hits_available,
      block_var = block_var
    )
    
    # CD34 is unchanged by PBMC mission removal
    cd34_use <- cd34_stats_whits %>%
      dplyr::filter(analyte %in% space_hits)
    
    meta_multi_stats_list_hits <- list(
      PBMC = pbmc_multi,
      CD34 = cd34_use
    )
    
    multivar_list[[paste0("drop_", m)]] <-
      calculate_multivariate_meta_analysis(
        stats_list = meta_multi_stats_list_hits,
        target_term = "KMP_Countermeasure_Interaction",
        min_presence = 2,
        i2_cut = 25
      )
  }
  
  return(multivar_list)
}
plot_leave_one_mission_out <- function(leave_obj, target_analyte,
                                       target_term = "Global_KMP_Effect",
                                       save_suffix = NULL) {
  
  beta_col <- "meta_beta"
  se_col   <- "meta_se"
  p_col    <- "meta_p_adj_bh"
  
  plot_df <- purrr::imap_dfr(leave_obj, function(df, nm) {
    
    # only use leave-one-mission-out meta sensitivity results
    if (!grepl("^Meta_Tx_NoHits_", nm)) return(NULL)
    
    excluded_mission <- sub("^Meta_Tx_NoHits_", "", nm)
    
    df %>%
      dplyr::filter(analyte == target_analyte) %>%
      dplyr::mutate(
        excluded_mission = excluded_mission,
        coef = .data[[beta_col]],
        se = .data[[se_col]],
        p_adj = .data[[p_col]],
        ci_lower = coef - 1.96 * se,
        ci_upper = coef + 1.96 * se
      )
  })
  
  if (nrow(plot_df) == 0) {
    stop(glue::glue("Analyte '{target_analyte}' not found in leave-one-mission-out results."))
  }
  
  plot_df <- plot_df %>% 
    dplyr::mutate(
      label = paste0("Without ", excluded_mission),
      label = factor(label, levels = rev(sort(unique(label)))),,
      p_label = paste0("adj p = ", signif(p_adj, 3))
    ) 
  
  plt <- ggplot2::ggplot(plot_df, ggplot2::aes(x = coef, y = label)) +
    ggplot2::geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "gray50",
      linewidth = 0.8
    ) +
    ggplot2::geom_errorbarh(
      ggplot2::aes(xmin = ci_lower, xmax = ci_upper),
      height = 0.2,
      color = "black",
      linewidth = 0.6
    ) +
    ggplot2::geom_point(size = 3, color = "dodgerblue4") +
    ggplot2::geom_text(
      ggplot2::aes(label = p_label),
      hjust = -0.05,vjust = -0.7,
      size = 4
    ) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = glue::glue("Leave-one-mission-out sensitivity: {target_analyte}"),
      x = "Meta-analysis effect estimate",
      y = ""
    ) +
    ggplot2::theme(
      text = ggplot2::element_text(size = 14),
      axis.text.y = ggplot2::element_text(size = 12),
      panel.grid.minor.y = ggplot2::element_blank()
    ) +
    ggplot2::expand_limits(x = max(plot_df$ci_upper, na.rm = TRUE) * 1.25)
  
  print(plt)
  
  if (!is.null(save_suffix)) {
    save_fig(
      filename = glue::glue("Figs/{save_suffix}.png"),
      plot = plt,
      width = 8,
      height = 5.5,
      units = "in",
      dpi = 300
    )
  }
  return(list(plot = plt, data = plot_df))
}
change_mission_name = function(df) {
  df %>% mutate(Mission = ifelse(Mission == "Fram2","Mission 1",
                                 ifelse(Mission == "Inspiration4","Mission 2","Mission 3")))
}
plot_leave_one_mission_out_hits <- function(leave_obj, target_analyte,
                                            save_suffix = NULL) {
  
  plot_df <- purrr::imap_dfr(leave_obj, function(df, nm) {
    
    if (!grepl("^drop_", nm)) return(NULL)
    
    excluded_mission <- sub("^drop_", "", nm)
    
    df %>%
      dplyr::filter(analyte == target_analyte) %>%
      dplyr::mutate(
        excluded_mission = excluded_mission,
        coef = meta_beta,
        se = meta_se,
        p_adj = meta_p_adj_bh,
        ci_lower = coef - 1.96 * se,
        ci_upper = coef + 1.96 * se
      )
  })
  
  if (nrow(plot_df) == 0) {
    stop(glue::glue("Analyte '{target_analyte}' not found in leave-one-mission-out hit results."))
  }
  
  plot_df <- plot_df %>%
    dplyr::mutate(
      label = paste0("Without ", excluded_mission),
      label = factor(label, levels = rev(sort(unique(label)))),,
      p_label = paste0("adj p = ", signif(p_adj, 3))
    )
  
  plt <- ggplot2::ggplot(plot_df, ggplot2::aes(x = coef, y = label)) +
    ggplot2::geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "gray50",
      linewidth = 0.8
    ) +
    ggplot2::geom_errorbarh(
      ggplot2::aes(xmin = ci_lower, xmax = ci_upper),
      height = 0.2,
      color = "black",
      linewidth = 0.6
    ) +
    ggplot2::geom_point(size = 3, color = "dodgerblue4") +
    ggplot2::geom_text(
      ggplot2::aes(label = p_label),
      hjust = -0.05,
      vjust = -0.7,
      size = 4
    ) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = glue::glue("Leave-one-mission-out sensitivity: {target_analyte}"),
      x = "Meta-analysis effect estimate",
      y = ""
    ) +
    ggplot2::theme(
      text = ggplot2::element_text(size = 14),
      axis.text.y = ggplot2::element_text(size = 12),
      panel.grid.minor.y = ggplot2::element_blank()
    ) +
    ggplot2::expand_limits(x = max(plot_df$ci_upper, na.rm = TRUE) * 1.25)
  
  print(plt)
  
  if (!is.null(save_suffix)) {
    save_fig(
      filename = glue::glue("Figs/{save_suffix}.png"),
      plot = plt,
      width = 8,
      height = 5.5,
      units = "in",
      dpi = 300
    )
  }
  
  return(list(plot = plt, data = plot_df))
}
calculate_volcano_stats_multivariate2_limma_sensitivity <- function(
    df, strat, strat_vals, space_hits = NULL,
    sensitivity_model = "primary_mission_plate",
    block_var = NULL) {
  message("Using LIMMA sensitivity model: ", sensitivity_model)
  
  sensitivity_model <- match.arg(
    sensitivity_model,
    choices = c(
      "primary_mission_plate",
      "mission_only","plate_only","group_only",
      "mission_plate_no_crewblock",
      "group_only_no_crewblock"
    )
  )
  
  treatment_level <- strat_vals[[2]]
  
  # -----------------------
  # 1. Data Prep
  # -----------------------
  df <- df %>%
    dplyr::filter(value > 0) %>%
    dplyr::mutate(
      compound = factor(compound),
      location = factor(location),
      group = factor(paste(compound, location, sep = "_"))
    )
  
  if ("Mission" %in% colnames(df)) {
    df <- df %>% dplyr::mutate(Mission = factor(make.names(Mission)))
  }
  
  if ("plate_barcode" %in% colnames(df)) {
    df <- df %>% dplyr::mutate(plate_barcode = factor(make.names(plate_barcode)))
  }
  
  if (!is.null(block_var) && block_var %in% colnames(df)) {
    df[[block_var]] <- factor(df[[block_var]])
  }
  
  # -----------------------
  # 2. Wide Matrix
  # -----------------------
  mat <- df %>%
    dplyr::select(sname, analyte, value) %>%
    tidyr::pivot_wider(names_from = sname, values_from = value) %>%
    tibble::column_to_rownames("analyte") %>%
    as.matrix()
  
  storage.mode(mat) <- "double"
  mat <- log2(pmax(mat, .Machine$double.eps))
  
  # -----------------------
  # 3. Metadata
  # -----------------------
  meta_cols <- c("sname", "group")
  
  if ("Mission" %in% colnames(df)) {
    meta_cols <- c(meta_cols, "Mission")
  }
  
  if ("plate_barcode" %in% colnames(df)) {
    meta_cols <- c(meta_cols, "plate_barcode")
  }
  
  if (!is.null(block_var) && block_var %in% colnames(df)) {
    meta_cols <- unique(c(meta_cols, block_var))
  }
  
  meta <- df %>%
    dplyr::select(dplyr::all_of(meta_cols)) %>%
    dplyr::distinct() %>%
    dplyr::filter(sname %in% colnames(mat)) %>%
    dplyr::arrange(match(sname, colnames(mat)))
  
  mat <- mat[, meta$sname, drop = FALSE]
  
  # -----------------------
  # 4. Choose Covariates Based on Sensitivity Model
  # -----------------------
  use_mission <- sensitivity_model %in% c(
    "primary_mission_plate",
    "mission_only",
    "mission_plate_no_crewblock"
  )
  
  use_plate <- sensitivity_model %in% c(
    "primary_mission_plate",
    "plate_only",
    "mission_plate_no_crewblock"
  )
  
  use_block <- sensitivity_model %in% c(
    "primary_mission_plate",
    "mission_only",
    "plate_only",
    "group_only"
  )
  
  form_str <- "~ 0 + group"
  
  if (
    use_mission &&
    "Mission" %in% colnames(meta) &&
    length(unique(meta$Mission)) > 1
  ) {
    form_str <- paste0(form_str, " + Mission")
  }
  
  if (
    use_plate &&
    "plate_barcode" %in% colnames(meta) &&
    length(unique(meta$plate_barcode)) > 1
  ) {
    form_str <- paste0(form_str, " + plate_barcode")
  }
  
  design <- model.matrix(as.formula(form_str), data = meta)
  colnames(design) <- make.names(colnames(design))
  
  # Rank check: useful because Mission and plate may be partially confounded
  design_rank <- qr(design)$rank
  design_ncol <- ncol(design)
  
  if (design_rank < design_ncol) {
    warning(
      "Design matrix is rank deficient for model: ",
      sensitivity_model,
      ". Non-estimable terms: ",
      paste(limma::nonEstimable(design), collapse = ", ")
    )
  }
  
  # -----------------------
  # 5. Fit LIMMA
  # -----------------------
  has_block <- (
    use_block &&
      !is.null(block_var) &&
      block_var %in% colnames(meta) &&
      anyDuplicated(meta[[block_var]]) > 0
  )
  
  if (has_block) {
    
    block <- factor(meta[[block_var]])
    
    corfit <- limma::duplicateCorrelation(
      mat,
      design,
      block = block
    )
    
    fit <- limma::lmFit(
      mat,
      design,
      block = block,
      correlation = corfit$consensus
    )
    
    block_correlation <- corfit$consensus
    
    message(
      glue::glue(
        "Blocking on {block_var}; consensus correlation = ",
        "{round(block_correlation, 3)}"
      )
    )
    
  } else {
    
    fit <- limma::lmFit(
      mat,
      design
    )
    
    block_correlation <- NA_real_
    
    message("No repeated-measure block used")
  }
  
  # -----------------------
  # 6. Contrasts
  # -----------------------
  contrast_matrix <- limma::makeContrasts(
    Global_KMP_Effect =
      (groupKMP_Flight + groupKMP_Ground) / 2 -
      (groupCtrl_Flight + groupCtrl_Ground) / 2,
    
    KMP_Countermeasure_Interaction =
      (groupKMP_Flight - groupCtrl_Flight) -
      (groupKMP_Ground - groupCtrl_Ground),
    
    Location_Effect_AllSamples =
      (groupCtrl_Flight + groupKMP_Flight) / 2 -
      (groupCtrl_Ground + groupKMP_Ground) / 2,
    
    Location_Effect_CtrlOnly =
      groupCtrl_Flight - groupCtrl_Ground,
    
    levels = design
  )
  
  fit_contr <- limma::contrasts.fit(fit, contrast_matrix)
  fit_contr <- limma::eBayes(fit_contr, robust = TRUE, trend = TRUE)
  
  # -----------------------
  # 7. Extract Results
  # -----------------------
  results <- lapply(colnames(contrast_matrix), function(coef_name) {
    tt <- limma::topTable(
      fit_contr,
      coef = coef_name,
      number = Inf,
      sort.by = "none"
    ) %>%
      tibble::rownames_to_column("analyte") %>%
      dplyr::mutate(
        term = coef_name,
        beta = logFC,
        t_stat = t
      )
    
    if (!is.null(space_hits)) {
      tt <- tt %>% dplyr::filter(analyte %in% space_hits)
    }
    
    tt <- tt %>%
      dplyr::mutate(
        p_adj_bh = p.adjust(P.Value, method = "BH"),
        p_qvalue = storey_q(P.Value)
      ) %>%
      dplyr::select(analyte,term,beta,t_stat,
        p_value = P.Value, p_adj_bh,p_qvalue
      )
    tt
  })
  
  final_stats <- dplyr::bind_rows(results) %>%
    dplyr::mutate(
      sensitivity_model = sensitivity_model,
      design_formula = form_str,
      block_var = if (has_block) block_var else NA_character_,
      block_used = has_block,
      block_correlation = block_correlation,
      design_rank = design_rank,
      design_ncol = design_ncol
    ) %>%
    tidyr::pivot_wider(
      names_from = term,
      values_from = c(beta, t_stat, p_value, p_adj_bh, p_qvalue),
      names_glue = "{.value}_{term}")
  final_stats
}
run_limma_sensitivity_models <- function(
    df,
    strat,
    strat_vals,
    space_hits = NULL,
    block_var = NULL,
    models = c(
      "primary_mission_plate",
      "mission_only",
      "plate_only",
      "group_only",
      "mission_plate_no_crewblock",
      "group_only_no_crewblock"
    )
) {
  
  purrr::map_dfr(models, function(m) {
    
    calculate_volcano_stats_multivariate2_limma_sensitivity(
      df = df,
      strat = strat,
      strat_vals = strat_vals,
      space_hits = space_hits,
      sensitivity_model = m,
      block_var = block_var
    )
    
  })
}
sens_testing_KMP = function(pbmc,cd34,hep) {
  sens_model_names = unique(pbmc$sensitivity_model)
  meta_beta_sens <- lapply(sens_model_names, function(mdl) {
    pbmc_res <- pbmc %>% filter(sensitivity_model == mdl)
    cd34_res <- cd34 %>% filter(sensitivity_model == mdl)
    hep_res <- hep %>% filter(sensitivity_model == mdl)
    calculate_multivariate_meta_analysis(
      stats_list = list(
        PBMC = pbmc_res,
        CD34 = cd34_res,
        HEP = hep_res),
      target_term = "Global_KMP_Effect",
      min_presence = 3,
      i2_cut = 25
    ) %>%
      mutate(model = mdl)})
  meta_beta_sens <- bind_rows(meta_beta_sens)
  meta_beta_sens
}
sens_testing_int = function(pbmc,cd34) {
  sens_model_names = unique(pbmc$sensitivity_model)
  meta_interaction_sens <- lapply(sens_model_names, function(mdl) {
    pbmc_res <- pbmc %>% filter(sensitivity_model == mdl)
    cd34_res <- cd34 %>% filter(sensitivity_model == mdl)
    calculate_multivariate_meta_analysis(
      stats_list = list(
      PBMC = pbmc_res,
      CD34 = cd34_res),
      target_term = "KMP_Countermeasure_Interaction",
      min_presence = 2,
      i2_cut = 25
    ) %>%
      mutate(model = mdl)})
  meta_interaction_sens <- bind_rows(meta_interaction_sens)
  meta_interaction_sens
}
plot_limma_padj <- function(stats_df,
                            p_col,
                            beta_col,
                            padj_cutoff = 0.05,
                            label_top_n = 10,
                            plot_title = NULL,
                            save_suffix = NULL,
                            rename=NULL,focus) {
  
  p_sym <- rlang::sym(p_col)
  beta_sym <- rlang::sym(beta_col)
  
  plot_df <- stats_df %>%
    dplyr::mutate(
      p_adj_highlight = !!p_sym,
      beta_highlight = !!beta_sym,
      neg_log10_padj = -log10(p_adj_highlight),
      significant = (!is.na(p_adj_highlight) & p_adj_highlight < padj_cutoff) | analyte == focus
    )
  
  label_df <- plot_df %>%
    dplyr::filter(significant) %>%
    dplyr::arrange(p_adj_highlight) %>%
    dplyr::slice_head(n = label_top_n)
  
  # rename if opted in
  if (length(rename) > 0) {
    if (length(rename) %% 2 != 0) {stop("rename must contain pattern/replacement pairs.")}
    
    for (i in seq(1, length(rename), by = 2)) {
      plot_df <- plot_df %>%
        mutate(analyte = case_when(
          analyte == rename[i] ~ rename[i + 1],
          TRUE ~ analyte))
      label_df <- label_df %>%
        mutate(analyte = case_when(
          analyte == rename[i] ~ rename[i + 1],
          TRUE ~ analyte))
    }
  }
  
  plt <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = beta_highlight, y = neg_log10_padj)) +
    ggplot2::geom_point(
      ggplot2::aes(color = significant),
      alpha = 0.75,
      size = 2.5) +
    ggplot2::geom_hline(
      yintercept = -log10(padj_cutoff),
      linetype = "dashed",
      color = "gray50",
      linewidth = 0.8) +
    ggplot2::geom_vline(
      xintercept = 0,
      linetype = "dotted",
      color = "gray50",
      linewidth = 0.8) +
    ggrepel::geom_text_repel(
      data = label_df,
      ggplot2::aes(label = analyte),
      size = 4,
      max.overlaps = Inf) +
    ggplot2::scale_color_manual(
      values = c("FALSE" = "grey70", "TRUE" = "red")) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      x = 'Log2FC',
      y = paste0("-log10(FDR)")) +
    ggplot2::theme(
      text = ggplot2::element_text(size = 14),
      axis.text.x = ggplot2::element_text(size = 12),
      axis.text.y = ggplot2::element_text(size = 12),
      axis.title.x = ggplot2::element_text(size = 14),
      axis.title.y = ggplot2::element_text(size = 14),
      plot.title = ggplot2::element_text(size = 15, face = "bold"),
      legend.position = "none",
      panel.grid.minor = ggplot2::element_blank()
    )
  
  print(plt)
  
  if (!is.null(save_suffix)) {
    save_fig(
      filename = glue::glue("Figs/{save_suffix}.png"),
      plot = plt,
      width = 8,
      height = 5.5,
      units = "in",
      dpi = 300
    )
  }
  
  return(list(plot = plt, data = plot_df, labels = label_df))
}
plot_fc_concordance = function(data,
                               prot_fc = "Log2FC",
                               rna_fc = "I4_Multi_RNA_Log2FC",
                               match_col = "MatchingSecretomeRNA",
                               label_col = NULL,
                               max_labels = 10,
                               title = "Proteomics vs. mRNA fold change",
                               save_suffix) {
  
  plot_data = data %>%
    mutate(
      .match = factor(
        case_when(
          .data[[match_col]] == TRUE  ~ "Concordant (sig. both)",
          .data[[match_col]] == FALSE ~ "Discordant (sig. mRNA only)",
          TRUE                         ~ "mRNA not significant"
        ),
        levels = c("Concordant (sig. both)", "Discordant (sig. mRNA only)", "mRNA not significant")
      )
    )
  
  # --- correlation ---
  sig_rna = plot_data %>% filter(I4_Multi_RNA_Q <= 0.05)
  r_val = cor(
    sig_rna[[prot_fc]],
    sig_rna[[rna_fc]],
    use    = "complete.obs",
    method = "pearson"
  )
  r_label = paste0("r = ", round(r_val, 2))
  
  p = ggplot(plot_data, aes(x = .data[[prot_fc]], y = .data[[rna_fc]], color = .match)) +
    geom_hline(yintercept = 0, linewidth = 0.4, linetype = "dashed", color = "grey50") +
    geom_vline(xintercept = 0, linewidth = 0.4, linetype = "dashed", color = "grey50") +
    geom_point(aes(alpha = .match), size = 2.5) +
    annotate(
      "text",
      x = -Inf, y = Inf,
      label  = r_label,
      hjust  = -0.15, vjust = 1.5,
      size   = 4.5,
      color  = "grey20",
      fontface = "italic"
    ) +
    scale_alpha_manual(values = c(
      "Concordant (sig. both)"      = 0.9,
      "Discordant (sig. mRNA only)" = 0.8,
      "mRNA not significant"        = 0.3
    ), guide = "none") +
    scale_color_manual(values = c(
      "Concordant (sig. both)"      = "#2166ac",
      "Discordant (sig. mRNA only)" = "#d6604d",
      "mRNA not significant"        = "grey60"
    )) +
    labs(x = "Proteomics Log2FC", y = "mRNA Log2FC", color = NULL) +
    theme_bw(base_size = 13) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())
  
  if (!is.null(label_col)) {
    top_concordant = plot_data %>%
      filter(.match == "Concordant (sig. both)") %>%
      mutate(.concordance_score = abs(.data[[prot_fc]] * .data[[rna_fc]])) %>%
      slice_max(.concordance_score, n = max_labels)
    
    p = p + ggrepel::geom_text_repel(
      data = top_concordant,
      aes(label = .data[[label_col]]),
      size = 5,
      max.overlaps = Inf,
      box.padding = 0.4,
      segment.color = "grey50",
      segment.size = 0.3
    )
  }
  
  save_fig(filename = glue("Figs/{save_suffix}.png"), plot = p,
         width = 8, height = 5.5, units = "in", dpi = 300)
  p
}
clean_cell_location = function(df) {
  both = c(
    "ACP5",
    "APEX1",
    "B2M",
    "CD226",
    "CD38",
    "CD46",
    "CD48",
    "CD59",
    "CD8A",
    "CDNF",
    "CR2",
    "CTSC",
    "CTSS",
    "CXCL16",
    "EPHB4",
    "F11R",
    "GAPDH",
    "GP6",
    "GRN",
    "GSN",
    "Galectin-1",
    "Galectin-3",
    "HBEGF",
    "HMGN1",
    "IDUA",
    "IFNGR1",
    "IL-16",
    "ISG15",
    "LDLR",
    "LOXL2",
    "LRP1",
    "MIF",
    "PECAM1",
    "PLXNB1",
    "QSOX1",
    "S100A11",
    "S100A4",
    "SCARF1",
    "SELP",
    "TFRC",
    "TXN",
    "Tissue Factor (TF)"
  )
  
  extracellular = c(
    "APOA2",
    "BMP7",
    "Beta ig-h3 (TGFBI)",
    "C1S",
    "CCL2",
    "CCL22",
    "CCL24",
    "CCL3",
    "CFP",
    "COLEC11",
    "CPA2",
    "CXCL1",
    "CXCL11",
    "CXCL12 (beta)",
    "CXCL3",
    "ECM1",
    "ESM1",
    "FGFBP1",
    "FST",
    "Fibulin 3",
    "GC",
    "GNLY",
    "HP",
    "IGFBP6",
    "ITLN1",
    "LGALS3BP",
    "NID1",
    "NOG",
    "PDGFA",
    "PRSS2",
    "SERPINA4",
    "SERPINC1",
    "SERPINE1",
    "SLIT2",
    "TGF-beta 1 (LAP domain in precursor)",
    "TIMP1",
    "WFIKKN1"
  )
  
  intracellular = c(
    "ACP1",
    "ANXA4",
    "CASP3",
    "CFL1",
    "CTBS",
    "Cytochrome C",
    "DIABLO",
    "DNAJB1",
    "EIF2S1",
    "EIF4B",
    "ENO2",
    "EZR",
    "FKBP5",
    "GALNT2",
    "GLB1",
    "GOT1",
    "GPX4",
    "HMOX1",
    "HMOX2",
    "HNRNPK",
    "IRF3",
    "ITGAL",
    "KLRD1",
    "LAMP1",
    "LYN",
    "MAPT",
    "MDH1",
    "MKI67",
    "NFATC3",
    "NRGN",
    "NUB1",
    "PARP1",
    "PLEC",
    "POFUT1",
    "PPIC",
    "PPIF",
    "PPP3CA",
    "PTGES2",
    "ROBO2",
    "S100A1",
    "SERPINH1",
    "SIRT2",
    "SYK",
    "TYMP",
    "YWHAQ"
  )
  
  df = df %>%
    mutate(
      CuratedLocation_Verified = ifelse(
        Analyte %in% both, "Both",
        ifelse(
          Analyte %in% extracellular, "Extracellular",
          ifelse(
            Analyte %in% intracellular, "Intracellular",
            NA_character_
          )
        )
      )
    )
}
plot_location_distribution <- function(df, 
                                       output_file = "Location_Distribution.png") {
  
  plot_df <- df %>%
    filter(
      !is.na(CuratedLocation_Verified),
      CuratedLocation_Verified != ""
    ) %>%
    distinct(Analyte, CuratedLocation_Verified) %>%
    count(CuratedLocation_Verified, name = "n") %>%
    mutate(
      CuratedLocation_Verified = factor(
        CuratedLocation_Verified,
        levels = c("Intracellular", "Both", "Extracellular")
      ),
      pct = 100 * n / sum(n),
      label = paste0(n, "\n(", round(pct, 1), "%)")
    )
  
  plt <- ggplot(
    plot_df,
    aes(
      x = CuratedLocation_Verified,
      y = n,
      fill = CuratedLocation_Verified
    )
  ) +
    geom_col(
      width = 0.68,
      color = "black",
      linewidth = 0.4
    ) +
    geom_text(
      aes(label = label),
      vjust = -0.35,
      size = 4
    ) +
    scale_fill_manual(
      values = c(
        "Intracellular" = "#0072B2",
        "Both"          = "#009E73",
        "Extracellular" = "#D55E00"
      )
    ) +
    scale_x_discrete(
      labels = c(
        "Intracellular" = "Intracellular /\ncell-associated",
        "Both"          = "Both",
        "Extracellular" = "Extracellular /\nsecreted"
      )
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0, 0.15))
    ) +
    labs(
      x = NULL,
      y = "Number of unique analytes"
    ) +
    theme_classic() +
    theme(
      legend.position = "none",
      axis.text.x = element_text(
        size = 11,
        face = "bold"
      ),
      axis.text.y = element_text(size = 11),
      axis.title.y = element_text(size = 12),
      axis.ticks.x = element_blank()
    )
  
  print(plt)
  
  save_fig(
    filename = output_file,
    plot = plt,
    width = 6,
    height = 5,
    dpi = 600
  )
  
  return(plt)
}
# =============================================================================
# KMP x location concordance (flight vs ground scatter panels)
# -----------------------------------------------------------------------------
# Left panel:  Space KMP vs Ground KMP (y)  against  Space Ctrl vs Ground Ctrl (x)
# Right panel: Space KMP vs Space Ctrl (y)  against  Ground KMP vs Ground Ctrl (x)
# In both panels y - x equals KMP_Countermeasure_Interaction, so the spread
# about y = x is the same per-analyte vector; the panels differ in axis spread.
# Model is identical to calculate_volcano_stats_multivariate2_limma_pureadditive().
# Meta row uses the same fixed-effect inverse-variance pooling as
# calculate_multivariate_meta_analysis() (se = posterior SE = |beta / t|).
# Requires: dplyr, tidyr, tibble, purrr, ggplot2, glue, limma, patchwork.
# =============================================================================

kmp_contrast_names <- c("Space_KMP_vs_Ground_KMP", "Space_Ctrl_vs_Ground_Ctrl",
                        "Space_KMP_vs_Space_Ctrl", "Ground_KMP_vs_Ground_Ctrl")

kmp_panel_spec <- tibble::tribble(
  ~panel,               ~x_col,                      ~y_col,                    ~permute_var, ~strata_var,
  "spaceflight_effect", "Space_Ctrl_vs_Ground_Ctrl", "Space_KMP_vs_Ground_KMP", "location",   "compound",
  "kmp_effect",         "Ground_KMP_vs_Ground_Ctrl", "Space_KMP_vs_Space_Ctrl", "compound",   "location"
)

# ---- Model -------------------------------------------------------------------

# Log2 matrix + sample metadata, built the same way as the pureadditive model.
build_kmp_location_inputs <- function(df, block_var = NULL, unit_var = "sample_name") {
  df_clean <- df %>%
    dplyr::filter(value > 0) %>%
    dplyr::mutate(
      compound = as.character(compound),
      location = as.character(location)
    )
  if ("Mission" %in% colnames(df_clean)) {
    df_clean <- df_clean %>% dplyr::mutate(Mission = factor(make.names(Mission)))
  }
  if ("plate_barcode" %in% colnames(df_clean)) {
    df_clean <- df_clean %>% dplyr::mutate(plate_barcode = factor(make.names(plate_barcode)))
  }

  mat <- df_clean %>%
    dplyr::select(sname, analyte, value) %>%
    tidyr::pivot_wider(names_from = sname, values_from = value) %>%
    tibble::column_to_rownames("analyte") %>%
    as.matrix()
  storage.mode(mat) <- "double"
  mat <- log2(pmax(mat, .Machine$double.eps))

  # Biological unit: technical replicates of one aliquot (same unit_var,
  # compound, location) are kept together when labels are shuffled/resampled.
  if (!unit_var %in% colnames(df_clean)) unit_var <- "sname"
  meta_cols <- unique(c("sname", "compound", "location", unit_var,
                        intersect(c("Mission", "plate_barcode"), colnames(df_clean)),
                        block_var))
  meta <- df_clean %>%
    dplyr::select(dplyr::all_of(meta_cols)) %>%
    dplyr::distinct() %>%
    dplyr::filter(sname %in% colnames(mat)) %>%
    dplyr::arrange(match(sname, colnames(mat))) %>%
    dplyr::mutate(unit_id = paste(.data[[unit_var]], compound, location, sep = "|"))
  stopifnot(identical(meta$sname, colnames(mat)))

  list(mat = mat, meta = meta, block_var = block_var)
}

# Cell-means design: ~ 0 + group (+ Mission + plate_barcode when they vary).
build_kmp_location_design <- function(meta) {
  meta <- meta %>%
    droplevels() %>%
    dplyr::mutate(group = factor(paste(compound, location, sep = "_")))
  form_str <- "~ 0 + group"
  if ("Mission" %in% colnames(meta) && dplyr::n_distinct(meta$Mission) > 1) {
    form_str <- paste0(form_str, " + Mission")
  }
  if ("plate_barcode" %in% colnames(meta) && dplyr::n_distinct(meta$plate_barcode) > 1) {
    form_str <- paste0(form_str, " + plate_barcode")
  }
  design <- model.matrix(as.formula(form_str), data = meta)
  colnames(design) <- make.names(colnames(design))
  design
}

# Fit the model and return the four simple contrasts (NULL if a group is absent,
# which can happen in a bootstrap replicate).
# correlation = NULL estimates it with duplicateCorrelation (observed fit);
# refits pass the observed consensus value to save time.
# moderate = FALSE skips eBayes (coefficients only).
fit_kmp_location_contrasts <- function(mat, meta, block_var = NULL,
                                       correlation = NULL, moderate = TRUE) {
  design <- build_kmp_location_design(meta)
  required_groups <- c("groupCtrl_Flight", "groupCtrl_Ground",
                       "groupKMP_Flight", "groupKMP_Ground")
  if (!all(required_groups %in% colnames(design))) return(NULL)

  has_block <- !is.null(block_var) &&
    block_var %in% colnames(meta) &&
    anyDuplicated(meta[[block_var]]) > 0
  # Observed fit had no blocking (correlation NA): keep refits unblocked too,
  # so bootstrap copies of a unit are treated as separate draws
  if (!is.null(correlation) && is.na(correlation)) has_block <- FALSE

  if (has_block) {
    block <- factor(meta[[block_var]])
    if (is.null(correlation)) {
      correlation <- limma::duplicateCorrelation(mat, design, block = block)$consensus
    }
    fit <- limma::lmFit(mat, design, block = block, correlation = correlation)
  } else {
    correlation <- NA_real_
    fit <- limma::lmFit(mat, design)
  }

  contrast_matrix <- limma::makeContrasts(
    Space_KMP_vs_Ground_KMP   = groupKMP_Flight  - groupKMP_Ground,
    Space_Ctrl_vs_Ground_Ctrl = groupCtrl_Flight - groupCtrl_Ground,
    Space_KMP_vs_Space_Ctrl   = groupKMP_Flight  - groupCtrl_Flight,
    Ground_KMP_vs_Ground_Ctrl = groupKMP_Ground  - groupCtrl_Ground,
    levels = design
  )
  fit_contr <- limma::contrasts.fit(fit, contrast_matrix)

  se <- NULL
  if (moderate) {
    fit_contr <- limma::eBayes(fit_contr, robust = TRUE, trend = TRUE)
    # Posterior SE per analyte x contrast (s2.post recycles down each column)
    se <- sqrt(fit_contr$s2.post) * fit_contr$stdev.unscaled
  }

  list(beta = fit_contr$coefficients, se = se, correlation = correlation)
}

# Fixed-effect inverse-variance pooling across cell types, per contrast.
# Keeps analytes estimable in every cell type (min_presence = all).
# Returns beta / se / I2 / weight-share matrices (analyte x contrast).
pool_kmp_location_fits <- function(fit_list, share_cell = "PBMC") {
  long <- purrr::imap_dfr(fit_list, function(fit, cell) {
    beta_long <- tibble::as_tibble(fit$beta, rownames = "analyte") %>%
      tidyr::pivot_longer(-analyte, names_to = "contrast", values_to = "beta")
    se_long <- tibble::as_tibble(fit$se, rownames = "analyte") %>%
      tidyr::pivot_longer(-analyte, names_to = "contrast", values_to = "se")
    beta_long %>%
      dplyr::left_join(se_long, by = c("analyte", "contrast")) %>%
      dplyr::mutate(cell_type = cell)
  }) %>%
    dplyr::filter(!is.na(beta), !is.na(se), se > 0)

  pooled <- long %>%
    dplyr::mutate(weight = 1 / se^2) %>%
    dplyr::group_by(analyte, contrast) %>%
    dplyr::summarise(
      n_cell_types = dplyr::n(),
      meta_beta = sum(beta * weight) / sum(weight),
      meta_se = sqrt(1 / sum(weight)),
      Q = sum(weight * (beta - meta_beta)^2),
      share = sum(weight[cell_type == share_cell]) / sum(weight),
      .groups = "drop"
    ) %>%
    dplyr::filter(n_cell_types == length(fit_list)) %>%
    dplyr::mutate(I2 = pmax(0, (Q - (n_cell_types - 1)) / Q) * 100)

  to_matrix <- function(value_col) {
    pooled %>%
      dplyr::select(analyte, contrast, value = dplyr::all_of(value_col)) %>%
      tidyr::pivot_wider(names_from = contrast, values_from = value) %>%
      tibble::column_to_rownames("analyte") %>%
      as.matrix() %>%
      .[, kmp_contrast_names, drop = FALSE]
  }

  list(beta = to_matrix("meta_beta"), se = to_matrix("meta_se"),
       I2 = to_matrix("I2"), share = to_matrix("share"))
}

# ---- Panel statistics --------------------------------------------------------

# Deming slope; lambda = error variance of y / error variance of x.
deming_slope <- function(x, y, lambda) {
  sxx <- var(x)
  syy <- var(y)
  sxy <- cov(x, y)
  (syy - lambda * sxx + sqrt((syy - lambda * sxx)^2 + 4 * lambda * sxy^2)) / (2 * sxy)
}

# Complete-case x, y and their SEs for one panel.
extract_panel <- function(effects, x_col, y_col) {
  tibble::tibble(
    x = effects$beta[, x_col], y = effects$beta[, y_col],
    se_x = effects$se[, x_col], se_y = effects$se[, y_col]
  ) %>%
    tidyr::drop_na()
}

# r, OLS slope and Deming slope (no intervals); used by the bootstrap.
panel_point_stats <- function(effects, x_col, y_col) {
  panel <- extract_panel(effects, x_col, y_col)
  lambda <- mean(panel$se_y^2) / mean(panel$se_x^2)
  c(r = cor(panel$x, panel$y),
    ols_slope = unname(coef(lm(y ~ x, data = panel))[2]),
    deming_slope = deming_slope(panel$x, panel$y, lambda))
}

# Point estimates plus Fisher-z CI for r and analyte-bootstrap CI for Deming.
compute_panel_stats <- function(effects, x_col, y_col, n_boot, seed) {
  panel <- extract_panel(effects, x_col, y_col)

  r_test <- cor.test(panel$x, panel$y)
  ols_coef <- coef(lm(y ~ x, data = panel))
  lambda <- mean(panel$se_y^2) / mean(panel$se_x^2)
  deming_obs <- deming_slope(panel$x, panel$y, lambda)

  # Analyte bootstrap: treats analytes as independent, so the CI is approximate
  set.seed(seed)
  deming_boot <- purrr::map_dbl(seq_len(n_boot), function(i) {
    rows <- sample.int(nrow(panel), replace = TRUE)
    deming_slope(panel$x[rows], panel$y[rows], lambda)
  })

  tibble::tibble(
    n_analytes = nrow(panel),
    r = unname(r_test$estimate),
    r_ci_low = r_test$conf.int[1],
    r_ci_high = r_test$conf.int[2],
    ols_intercept = unname(ols_coef[1]),
    ols_slope = unname(ols_coef[2]),
    deming_lambda = lambda,
    deming_slope = deming_obs,
    deming_ci_low = unname(quantile(deming_boot, 0.025, na.rm = TRUE)),
    deming_ci_high = unname(quantile(deming_boot, 0.975, na.rm = TRUE))
  )
}

# ---- Permutation test for r (within each panel) ------------------------------

# Relabellings of a binary label within strata. Enumerates every distinct
# relabelling when there are <= n_perm of them, otherwise samples n_perm.
make_label_permutations <- function(labels, strata, n_perm, seed) {
  label_levels <- sort(unique(labels))
  stopifnot(length(label_levels) == 2)
  idx_by_stratum <- split(seq_along(labels), strata, drop = TRUE)

  # Distinct arrangements per stratum = choose(units, units with level 2)
  arrangements <- purrr::map_dbl(idx_by_stratum, function(idx) {
    choose(length(idx), sum(labels[idx] == label_levels[2]))
  })
  n_distinct <- prod(arrangements)
  exact <- n_distinct <= n_perm

  if (exact) {
    # All positions of level-2 labels within each stratum, then all combinations
    options_by_stratum <- purrr::map(idx_by_stratum, function(idx) {
      combn(seq_along(idx), sum(labels[idx] == label_levels[2]), simplify = FALSE)
    })
    option_grid <- expand.grid(purrr::map(options_by_stratum, seq_along))
    perms <- purrr::map(seq_len(nrow(option_grid)), function(i) {
      new_labels <- labels
      for (s in seq_along(idx_by_stratum)) {
        idx <- idx_by_stratum[[s]]
        pos <- options_by_stratum[[s]][[option_grid[i, s]]]
        new_labels[idx] <- label_levels[1]
        new_labels[idx[pos]] <- label_levels[2]
      }
      new_labels
    })
  } else {
    set.seed(seed)
    perms <- purrr::map(seq_len(n_perm), function(i) {
      new_labels <- labels
      for (idx in idx_by_stratum) {
        new_labels[idx] <- labels[idx][sample.int(length(idx))]
      }
      new_labels
    })
  }

  list(perms = perms, n_distinct = n_distinct, exact = exact)
}

# Does any block hold both labels of var within a level of other_var
# (e.g. a donor with Ctrl and KMP at the same location)?
block_spans_labels <- function(meta, block_var, var, other_var) {
  !is.null(block_var) &&
    meta %>%
      dplyr::group_by(.data[[block_var]], .data[[other_var]]) %>%
      dplyr::summarise(n_labels = dplyr::n_distinct(.data[[var]]), .groups = "drop") %>%
      dplyr::pull(n_labels) %>%
      max() > 1
}

# Permutation units for one cell type. Stratify by block only if some block
# holds both labels; a block nested within one label (per-aliquot ID) is held
# together by the unit instead, and stratifying on it would allow no swaps.
make_permutation_setup <- function(inputs, permute_var, strata_var, n_perm, seed) {
  meta <- inputs$meta
  stratify_block <- block_spans_labels(meta, inputs$block_var, permute_var, strata_var)
  block_values <- if (stratify_block) meta[[inputs$block_var]] else ""

  unit_table <- meta %>%
    dplyr::mutate(stratum = paste(.data[[strata_var]], block_values, sep = "|")) %>%
    dplyr::distinct(unit_id, stratum, label = .data[[permute_var]])
  if (anyDuplicated(unit_table$unit_id) > 0) {
    stop("A permutation unit spans more than one stratum; check unit_var / block_var.")
  }

  perm_set <- make_label_permutations(unit_table$label, unit_table$stratum, n_perm, seed)
  list(unit_table = unit_table, perm_set = perm_set, stratify_block = stratify_block)
}

# Apply one relabelling of units to the sample metadata.
relabel_meta <- function(meta, unit_table, new_labels, permute_var) {
  meta[[permute_var]] <- new_labels[match(meta$unit_id, unit_table$unit_id)]
  meta
}

# p from a null distribution of r (two-sided on |r|). An exact set includes
# the observed labelling; a sampled set uses (b + 1) / (n + 1).
permutation_p <- function(r_null, r_obs, exact) {
  n_extreme <- sum(abs(r_null) >= abs(r_obs) - 1e-12)
  if (exact) n_extreme / length(r_null) else (n_extreme + 1) / (length(r_null) + 1)
}

# Single cell type: permutation null for the panel correlation r.
permute_panel_r <- function(inputs, observed, permute_var, strata_var,
                            x_col, y_col, n_perm, seed) {
  setup <- make_permutation_setup(inputs, permute_var, strata_var, n_perm, seed)
  r_obs <- cor(observed$beta[, x_col], observed$beta[, y_col], use = "complete.obs")

  if (setup$perm_set$n_distinct <= 1) {
    warning(glue::glue("No relabellings available for {permute_var}; p not computed."))
    return(tibble::tibble(r_perm_p = NA_real_, n_perm_used = 0L, perm_exact = TRUE,
                          n_distinct_perms = 1, strata_include_block = setup$stratify_block))
  }

  r_null <- purrr::map_dbl(setup$perm_set$perms, function(new_labels) {
    meta_perm <- relabel_meta(inputs$meta, setup$unit_table, new_labels, permute_var)
    refit <- fit_kmp_location_contrasts(inputs$mat, meta_perm, inputs$block_var,
                                        correlation = observed$correlation,
                                        moderate = FALSE)
    cor(refit$beta[, x_col], refit$beta[, y_col], use = "complete.obs")
  })

  tibble::tibble(
    r_perm_p = permutation_p(r_null, r_obs, setup$perm_set$exact),
    n_perm_used = length(r_null),
    perm_exact = setup$perm_set$exact,
    n_distinct_perms = setup$perm_set$n_distinct,
    strata_include_block = setup$stratify_block
  )
}

# Meta row: relabel every cell type independently (one random draw from each
# cell type's relabelling set per permutation), refit, re-pool, recompute r.
permute_meta_panel_r <- function(cell_results, observed_meta, permute_var, strata_var,
                                 x_col, y_col, n_perm, seed) {
  setups <- purrr::map(cell_results, function(res) {
    make_permutation_setup(res$inputs, permute_var, strata_var, n_perm, seed)
  })
  r_obs <- cor(observed_meta$beta[, x_col], observed_meta$beta[, y_col], use = "complete.obs")

  set.seed(seed)
  r_null <- purrr::map_dbl(seq_len(n_perm), function(i) {
    perm_fits <- purrr::map2(cell_results, setups, function(res, setup) {
      draw <- sample.int(length(setup$perm_set$perms), 1)
      meta_perm <- relabel_meta(res$inputs$meta, setup$unit_table,
                                setup$perm_set$perms[[draw]], permute_var)
      fit_kmp_location_contrasts(res$inputs$mat, meta_perm, res$inputs$block_var,
                                 correlation = res$observed$correlation,
                                 moderate = TRUE)
    })
    pooled <- pool_kmp_location_fits(perm_fits)
    cor(pooled$beta[, x_col], pooled$beta[, y_col], use = "complete.obs")
  })

  tibble::tibble(
    r_perm_p = permutation_p(r_null, r_obs, exact = FALSE),
    n_perm_used = length(r_null),
    perm_exact = FALSE,
    n_distinct_perms = prod(purrr::map_dbl(setups, ~ .x$perm_set$n_distinct)),
    strata_include_block = any(purrr::map_lgl(setups, "stratify_block"))
  )
}

# ---- Bootstrap test of left vs right panel -----------------------------------

# Resampling plan. If donors (block_var) carry more than one condition, whole
# donors are resampled so within-donor correlation across conditions is kept;
# otherwise biological units are resampled within compound x location.
make_bootstrap_plan <- function(inputs) {
  meta <- inputs$meta
  block_var <- inputs$block_var
  cluster_on_block <- block_spans_labels(meta, block_var, "compound", "location") ||
    block_spans_labels(meta, block_var, "location", "compound")

  if (cluster_on_block) {
    clusters <- meta %>%
      dplyr::transmute(cluster_id = as.character(.data[[block_var]]), stratum = "all") %>%
      dplyr::distinct()
    cluster_col <- as.character(meta[[block_var]])
  } else {
    clusters <- meta %>%
      dplyr::transmute(cluster_id = unit_id, stratum = paste(compound, location)) %>%
      dplyr::distinct()
    cluster_col <- meta$unit_id
  }

  list(clusters = clusters, cluster_col = cluster_col,
       cluster_on_block = cluster_on_block,
       n_clusters = nrow(clusters))
}

# One bootstrap replicate of a cell type's matrix + metadata. A donor drawn
# twice becomes two blocks, as in a standard cluster bootstrap.
resample_kmp_inputs <- function(inputs, plan) {
  draws <- plan$clusters %>%
    dplyr::group_by(stratum) %>%
    dplyr::slice_sample(prop = 1, replace = TRUE) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(draw = dplyr::row_number())

  sample_index <- tibble::tibble(col = seq_along(plan$cluster_col),
                                 cluster_id = plan$cluster_col)
  sampled <- draws %>%
    dplyr::select(cluster_id, draw) %>%
    dplyr::inner_join(sample_index, by = "cluster_id", relationship = "many-to-many")

  new_meta <- inputs$meta[sampled$col, , drop = FALSE]
  if (plan$cluster_on_block) {
    new_meta[[inputs$block_var]] <- paste(new_meta[[inputs$block_var]], sampled$draw, sep = "_b")
  }
  list(mat = inputs$mat[, sampled$col, drop = FALSE], meta = new_meta)
}

# Left-minus-right differences in r, OLS slope and Deming slope from refits
# on resampled samples. Only the Deming difference is interpretable as a panel
# comparison: raw r and OLS slope are attenuated by noise, more so in the panel
# with the smaller effect, so their differences track signal-to-noise and are
# reported as descriptive values. Each replicate adds a second
# layer of estimation noise, which biases noise-sensitive statistics (raw r,
# OLS slope), so intervals and p use the basic (bias-corrected) bootstrap:
# CI = [2*obs - q97.5, 2*obs - q2.5]; p from the reflected distribution 2*obs - d*.
# pool = TRUE resamples each cell type independently and re-pools (meta row).
bootstrap_panel_difference <- function(cell_results, pool = FALSE,
                                       n_boot_samples = 1000, seed = 1) {
  left <- kmp_panel_spec %>% dplyr::filter(panel == "spaceflight_effect")
  right <- kmp_panel_spec %>% dplyr::filter(panel == "kmp_effect")

  get_effects <- function(fits) {
    if (pool) pool_kmp_location_fits(fits) else fits[[1]]
  }
  panel_deltas <- function(effects) {
    panel_point_stats(effects, left$x_col, left$y_col) -
      panel_point_stats(effects, right$x_col, right$y_col)
  }

  observed_delta <- panel_deltas(get_effects(purrr::map(cell_results, "observed")))
  plans <- purrr::map(cell_results, ~ make_bootstrap_plan(.x$inputs))

  set.seed(seed)
  boot_deltas <- purrr::map(seq_len(n_boot_samples), function(b) {
    fits <- purrr::map2(cell_results, plans, function(res, plan) {
      boot_inputs <- resample_kmp_inputs(res$inputs, plan)
      fit_kmp_location_contrasts(boot_inputs$mat, boot_inputs$meta, res$inputs$block_var,
                                 correlation = res$observed$correlation, moderate = TRUE)
    })
    if (any(purrr::map_lgl(fits, is.null))) return(NULL)
    panel_deltas(get_effects(fits))
  }) %>%
    purrr::compact() %>%
    dplyr::bind_rows()

  n_ok <- nrow(boot_deltas)
  summarise_delta <- function(stat) {
    obs <- unname(observed_delta[stat])
    reflected <- 2 * obs - boot_deltas[[stat]]
    reflected <- reflected[!is.na(reflected)]
    n_valid <- length(reflected)
    p_two_sided <- min(1, 2 * min((sum(reflected <= 0) + 1) / (n_valid + 1),
                                  (sum(reflected >= 0) + 1) / (n_valid + 1)))
    tibble::tibble(
      statistic = stat,
      left_minus_right = obs,
      ci_low = unname(quantile(reflected, 0.025)),
      ci_high = unname(quantile(reflected, 0.975)),
      boot_p = p_two_sided,
      n_boot_valid = n_valid
    )
  }

  purrr::map_dfr(c("r", "ols_slope", "deming_slope"),
                 summarise_delta) %>%
    dplyr::mutate(
      n_boot_ok = n_ok,
      n_boot_requested = n_boot_samples,
      resample_level = paste(purrr::map_chr(plans, ~ if (.x$cluster_on_block) "donor" else "unit"),
                             collapse = ";"),
      n_clusters = paste(purrr::map_int(plans, "n_clusters"), collapse = ";")
    )
}

# ---- Runners -----------------------------------------------------------------

# One cell type: fit, panel statistics, permutation p per panel, and the
# bootstrap test of left vs right.
run_kmp_location_concordance <- function(df, block_var = NULL, cell_label,
                                         unit_var = "sample_name",
                                         n_perm = 999, n_boot = 2000,
                                         n_boot_samples = 1000, seed = 1) {
  inputs <- build_kmp_location_inputs(df, block_var, unit_var)
  observed <- fit_kmp_location_contrasts(inputs$mat, inputs$meta, block_var)

  panel_stats <- kmp_panel_spec %>%
    dplyr::mutate(
      stats = purrr::map2(x_col, y_col, function(x_col, y_col) {
        compute_panel_stats(observed, x_col, y_col, n_boot, seed)
      }),
      perm = purrr::pmap(list(permute_var, strata_var, x_col, y_col),
                         function(permute_var, strata_var, x_col, y_col) {
        message(glue::glue("{cell_label}: permuting {permute_var} ({x_col} vs {y_col})"))
        permute_panel_r(inputs, observed, permute_var, strata_var, x_col, y_col, n_perm, seed)
      })
    ) %>%
    tidyr::unnest(c(stats, perm)) %>%
    dplyr::mutate(cell_type = cell_label,
                  block_correlation = observed$correlation,
                  .before = 1)

  message(glue::glue("{cell_label}: bootstrap of left vs right panel"))
  cell_result <- list(inputs = inputs, observed = observed)
  comparison <- bootstrap_panel_difference(list(cell_result), pool = FALSE,
                                           n_boot_samples = n_boot_samples, seed = seed) %>%
    dplyr::mutate(cell_type = cell_label, .before = 1)

  list(
    inputs = inputs,
    observed = observed,
    effects = tibble::as_tibble(observed$beta, rownames = "analyte"),
    stats = panel_stats,
    comparison = comparison
  )
}

# Meta row from the per-cell results (fixed-effect pooling, no I2 filter;
# I2 and the share_cell weight share are returned per analyte instead).
run_kmp_meta_concordance <- function(cell_results, n_perm = 999, n_boot = 2000,
                                     n_boot_samples = 1000, seed = 1,
                                     share_cell = "PBMC", i2_cut = 25,
                                     label = "Meta") {
  observed <- pool_kmp_location_fits(purrr::map(cell_results, "observed"), share_cell)

  panel_stats <- kmp_panel_spec %>%
    dplyr::mutate(
      stats = purrr::map2(x_col, y_col, function(x_col, y_col) {
        compute_panel_stats(observed, x_col, y_col, n_boot, seed)
      }),
      perm = purrr::pmap(list(permute_var, strata_var, x_col, y_col),
                         function(permute_var, strata_var, x_col, y_col) {
        message(glue::glue("{label}: permuting {permute_var} ({x_col} vs {y_col})"))
        permute_meta_panel_r(cell_results, observed, permute_var, strata_var,
                             x_col, y_col, n_perm, seed)
      }),
      median_share_x = purrr::map_dbl(x_col, ~ median(observed$share[, .x], na.rm = TRUE)),
      median_share_y = purrr::map_dbl(y_col, ~ median(observed$share[, .x], na.rm = TRUE)),
      n_high_I2 = purrr::map2_int(x_col, y_col, function(x_col, y_col) {
        sum(observed$I2[, x_col] > i2_cut | observed$I2[, y_col] > i2_cut, na.rm = TRUE)
      })
    ) %>%
    tidyr::unnest(c(stats, perm)) %>%
    dplyr::rename_with(~ sub("share", paste0(share_cell, "_weight_share"), .x),
                       dplyr::starts_with("median_share")) %>%
    dplyr::mutate(cell_type = label, block_correlation = NA_real_, .before = 1)

  message(glue::glue("{label}: bootstrap of left vs right panel"))
  comparison <- bootstrap_panel_difference(cell_results, pool = TRUE,
                                           n_boot_samples = n_boot_samples, seed = seed) %>%
    dplyr::mutate(cell_type = label, .before = 1)

  # Per-analyte pooled effects with I2 and weight share for each contrast
  effects <- tibble::as_tibble(observed$beta, rownames = "analyte") %>%
    dplyr::left_join(tibble::as_tibble(observed$I2, rownames = "analyte") %>%
                       dplyr::rename_with(~ paste0("I2_", .x), -analyte), by = "analyte") %>%
    dplyr::left_join(tibble::as_tibble(observed$share, rownames = "analyte") %>%
                       dplyr::rename_with(~ paste0(share_cell, "_weight_share_", .x), -analyte),
                     by = "analyte")

  list(observed = observed, effects = effects, stats = panel_stats,
       comparison = comparison, i2_cut = i2_cut)
}

# ---- Plotting ----------------------------------------------------------------

# One scatter panel in the style of the reference figure. If the effects table
# has I2_ columns (meta row), analytes with I2 > i2_cut on either axis are
# drawn in a separate colour.
plot_concordance_panel <- function(effects, stats_row, x_col, y_col, x_lab, y_lab,
                                   lim, x_colour = "black", y_colour = "black",
                                   i2_cut = NULL) {
  has_i2 <- !is.null(i2_cut) && all(paste0("I2_", c(x_col, y_col)) %in% colnames(effects))
  panel_data <- effects %>%
    dplyr::transmute(
      analyte,
      x = .data[[x_col]],
      y = .data[[y_col]],
      high_i2 = if (has_i2) {
        dplyr::coalesce(.data[[paste0("I2_", x_col)]] > i2_cut |
                          .data[[paste0("I2_", y_col)]] > i2_cut, FALSE)
      } else FALSE
    ) %>%
    tidyr::drop_na(x, y)

  in_range <- panel_data %>%
    dplyr::filter(abs(x) <= lim, abs(y) <= lim)

  # Out-of-range analytes drawn as open triangles on the axis limit
  beyond <- panel_data %>%
    dplyr::filter(abs(x) > lim | abs(y) > lim) %>%
    dplyr::mutate(
      glyph = dplyr::case_when(
        x > lim  ~ "\u25B7",
        x < -lim ~ "\u25C1",
        y > lim  ~ "\u25B3",
        TRUE     ~ "\u25BD"
      ),
      x = pmin(pmax(x, -lim), lim),
      y = pmin(pmax(y, -lim), lim)
    )

  # OLS line drawn over the observed x range only
  fit_x <- range(pmin(pmax(panel_data$x, -lim), lim))
  fit_line <- tibble::tibble(x = fit_x,
                             y = stats_row$ols_intercept + stats_row$ols_slope * fit_x)

  p_text <- if (is.na(stats_row$r_perm_p)) "NA" else formatC(stats_row$r_perm_p, format = "g", digits = 2)
  stats_label <- glue::glue(
    "r = {sprintf('%.2f', stats_row$r)} ({sprintf('%.2f', stats_row$r_ci_low)}\u2013{sprintf('%.2f', stats_row$r_ci_high)}), perm. p = {p_text}\n",
    "slope = {sprintf('%.2f', stats_row$ols_slope)} (OLS), ",
    "{sprintf('%.2f', stats_row$deming_slope)} (Deming)"
  )
  footer_label <- glue::glue("\u25B7 beyond \u00B1{lim} ({nrow(beyond)})\n{nrow(panel_data)} analytes")
  if (has_i2) {
    footer_label <- glue::glue("I\u00B2 > {i2_cut}: {sum(panel_data$high_i2)}\n{footer_label}")
  }

  ggplot2::ggplot(in_range, ggplot2::aes(x, y)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                         colour = "grey50", linewidth = 0.4) +
    ggplot2::geom_point(data = dplyr::filter(in_range, !high_i2),
                        colour = "grey30", alpha = 0.35, size = 0.8, stroke = 0) +
    ggplot2::geom_point(data = dplyr::filter(in_range, high_i2),
                        colour = "#CC79A7", alpha = 0.6, size = 0.8, stroke = 0) +
    ggplot2::geom_text(data = beyond, ggplot2::aes(label = glyph),
                       size = 2.2, colour = "grey30") +
    ggplot2::geom_line(data = fit_line, colour = "black", linewidth = 0.8) +
    ggplot2::annotate("text", x = -lim, y = lim, label = stats_label,
                      hjust = 0, vjust = 1, size = 2.4) +
    ggplot2::annotate("text", x = lim, y = -lim, label = footer_label,
                      hjust = 1, vjust = 0, size = 2.4, colour = "grey40") +
    ggplot2::coord_fixed(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    ggplot2::labs(x = x_lab, y = y_lab) +
    ggplot2::theme_classic(base_size = 9) +
    ggplot2::theme(
      axis.title.x = ggplot2::element_text(colour = x_colour),
      axis.title.y = ggplot2::element_text(colour = y_colour),
      plot.subtitle = ggplot2::element_text(size = 7)
    )
}

# Row subtitle with the bootstrap left-vs-right result.
format_comparison_label <- function(comparison) {
  fmt_row <- function(stat, name) {
    row <- comparison %>% dplyr::filter(statistic == stat)
    glue::glue("\u0394{name} = {sprintf('%.2f', row$left_minus_right)} ",
               "({sprintf('%.2f', row$ci_low)}\u2013{sprintf('%.2f', row$ci_high)}), ",
               "p = {formatC(row$boot_p, format = 'g', digits = 2)}")
  }
  glue::glue("Left \u2212 right (bias-corrected sample bootstrap): ",
             "{fmt_row('deming_slope', 'Deming slope')}")
}

# Full figure: one row per entry in concordance_list (cell types, then Meta),
# spaceflight panel left, KMP panel right.
# lim = NULL sets a shared axis limit from the 99th percentile of |log2FC|.
plot_kmp_location_concordance <- function(concordance_list, lim = NULL, save_suffix,
                                          width = 7, height_per_row = 3.6) {
  if (is.null(lim)) {
    all_abs_fc <- concordance_list %>%
      purrr::map(~ .x$effects %>% dplyr::select(dplyr::all_of(kmp_contrast_names)) %>% unlist()) %>%
      unlist() %>%
      abs()
    lim <- max(1, ceiling(quantile(all_abs_fc, 0.99, na.rm = TRUE) * 2) / 2)
  }

  panel_rows <- purrr::imap(concordance_list, function(res, row_label) {
    space_stats <- res$stats %>% dplyr::filter(panel == "spaceflight_effect")
    kmp_stats <- res$stats %>% dplyr::filter(panel == "kmp_effect")

    p_space <- plot_concordance_panel(
      res$effects, space_stats,
      x_col = "Space_Ctrl_vs_Ground_Ctrl", y_col = "Space_KMP_vs_Ground_KMP",
      x_lab = "Space Ctrl vs Ground Ctrl\n(log\u2082 FC)",
      y_lab = "Space KMP vs Ground KMP\n(log\u2082 FC)",
      lim = lim, i2_cut = res$i2_cut
    ) +
      ggplot2::labs(title = row_label,
                    subtitle = format_comparison_label(res$comparison))

    p_kmp <- plot_concordance_panel(
      res$effects, kmp_stats,
      x_col = "Ground_KMP_vs_Ground_Ctrl", y_col = "Space_KMP_vs_Space_Ctrl",
      x_lab = "Ground KMP vs Ground Ctrl\n(log\u2082 FC)",
      y_lab = "Space KMP vs Space Ctrl\n(log\u2082 FC)",
      lim = lim, x_colour = "#D55E00", y_colour = "#0072B2", i2_cut = res$i2_cut
    )

    list(p_space, p_kmp)
  })

  combined <- patchwork::wrap_plots(purrr::flatten(panel_rows), ncol = 2)
  save_fig(filename = glue::glue("Figs/{save_suffix}.png"), plot = combined,
           width = width, height = height_per_row * length(concordance_list))
  combined
}
