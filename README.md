# Kaempferol and the extracellular protein response to spaceflight

Analysis code for:

> Willett JDS\*, Kim J\*, *et al.*, Mason CE. Kaempferol modulates cell-type-specific extracellular protein responses to spaceflight, including reduced extracellular CTBS. *bioRxiv* (2026). https://doi.org/10.64898/2026.12.11.772062 (\*equal contribution)

Preprint: https://www.biorxiv.org/content/10.64898/2026.12.11.772062v1

The study profiled 92 cell-culture supernatants (PBMC, CD34+ haematopoietic progenitors, human erythroid progenitors (HEP), K562 and HEK293) cultured in flight or on the ground during a short-duration (~3.5 day) space mission, with or without kaempferol (KMP). Extracellular proteins were measured with the Nomic Bio nELISA Omni 1000 panel (986 analytes passing vendor QC). This repository contains the R code that turns the Nomic result files into the statistics, figures and supplementary tables reported in the paper.

## Repository contents

| File | Purpose |
|---|---|
| `Main_KMP_Manuscript_120426.R` | Top-level script. Runs the full analysis in order and writes every figure and table. |
| `Functions_120426.R` | Function library sourced by the main script (data loading, QC filters, limma models, PERMANOVA, meta-analysis, GSEA, sensitivity analyses, plotting). |
| `raw_data/` | Nomic nELISA result files (see [Input data](#input-data)). |
| `LICENSE` | Apache License 2.0. |

## Requirements

The code was run in R <!-- TODO: R version, e.g. 4.4.x -->. Package versions used for the manuscript are listed in `sessionInfo.txt` <!-- TODO: add output of sessionInfo() -->.

CRAN packages:

```r
install.packages(c(
"tidyverse", "readxl", "vroom", "glue", "jsonlite", "writexl",
"missMDA", "vegan", "marginaleffects", "patchwork",
"ggrepel", "ggthemes", "scales"
))
```

Bioconductor packages:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("limma", "qvalue", "fgsea"))
```

## Input data

All paths are relative to the working directory, which should be the repository root.

1. **nELISA result files.** `make_master_table()` reads two Nomic report folders, one per plate submission (`25-00190.1_...` and `25-00190.2_...`), each with an `excel/` subfolder. Nomic supplies four versions of each file. The analysis uses the masked pg/mL values (values outside the limits of detection set to missing) for analyte filtering and the imputed pg/mL values for modelling. The normalised and raw nELISA signal files are supported by the loader but not used in the main script. The file names are hard-coded in `make_master_table()` and must match exactly.
2. **MSigDB gene sets.** GSEA uses four MSigDB v2026.1 human collections in JSON format: Hallmark (`h.all.v2026.1.Hs.txt`), C2 canonical pathways (`c2.cp.v2026.1.Hs.txt`), C5 GO biological process (`c5.go.bp.v2026.1.Hs.txt`) and C7 ImmuneSigDB (`c7.immunesigdb.v2026.1.Hs.txt`). These are not redistributed here. Download the JSON bundles from <https://www.gsea-msigdb.org/gsea/msigdb> and save them under the names above.
3. **Analyte annotation table.** `single_analyte_to_annotate_fully_annoted.csv` is a manually curated version of `single_analyte_to_annotate.csv`, which the main script writes. It adds subcellular location and matched mRNA fold changes and q-values for each significant analyte. It is needed only for Supplementary Table 3 and the location plots at the end of the script.

## Running the analysis

```r
setwd("path/to/repo")
dir.create("Figs", showWarnings = FALSE)
dir.create("Tables", showWarnings = FALSE)
source("Main_KMP_Manuscript_120426.R")
```

The main script sources the functions file on its first line. Figures are written to `Figs/` and supplementary tables to `Tables/`. GSEA sets a fixed seed inside `check_hits_gsea()`. PERMANOVA and the dispersion tests do not set a seed, so their permutation p-values can differ slightly between runs. Call `set.seed()` before sourcing the script for exact reproduction.

## Analysis outline

The main script runs these steps in order. Each step matches a commented block in the script.

1. **Data assembly and QC.** The two plate submissions are merged and samples carrying a QC comment are dropped. One PBMC donor (`HR1`) is excluded. For each cell type, an analyte is kept only if it is within the limits of detection in every sample of at least one experimental group.
2. **Study counts.** Aliquot counts by cell type, mission, location and compound (Supplementary Table 1), and the number of analytes kept per cell type.
3. **Principal components.** PCA of the imputed data for each cell type, with PBMC plate subsets.
4. **Global effects.** PERMANOVA and limma `fry` tests for spaceflight, KMP and their interaction in each cell type, followed by a meta-analysis across cell types. Mission and plate are included as covariates where available, and PBMC tests are stratified by donor.
5. **Spaceflight effect per cell type.** Analyte-level limma models of flight vs ground in untreated samples for PBMC, CD34+, HEP, K562 and HEK293, followed by a cross-cell-type meta-analysis.
6. **Pathway enrichment.** fgsea on the ranked limma statistics for each cell type and for the meta-analysis.
7. **KMP and KMP × spaceflight models.** Multivariable limma models with KMP and interaction terms for PBMC, CD34+ and HEP, the cross-cell-type meta-analysis, and GSEA on those results.
8. **Key hits.** Forest plots and absolute-concentration plots for TFRC and CTBS.
9. **Sensitivity analyses.** Leave-one-mission-out refits and alternative model specifications for the key hits.
10. **Annotation.** Export of significant analytes for manual annotation, then the annotated summary table and location plots.

## Outputs

Figure files take their names from the `save_suffix` argument in the main script.

| Manuscript item | Output name(s) | Section |
|---|---|---|
| Figure 2A–D | `Figure2A`–`Figure2D` | Spaceflight effect: PBMC, CD34+, K562, meta-analysis |
| Figure 3A–F | `Figure3A1`–`Figure3F1` | GSEA by cell type and meta-analysis |
| Figure 4A–D | `Figure4A`–`Figure4D` | KMP and interaction models |
| Figure 5A–B | `Figure5A_1`, `Figure5A_2`, `Figure5B_1`, `Figure5B_2` | TFRC and CTBS forest and concentration plots |
| Supplementary Figure 1 | `SF1_*` | PCA by cell type |
| Supplementary Figure 2 | `SuppFig2_permanova_r2_heatmap` | Global PERMANOVA effects |
| Supplementary Figure 3 | `Supplemental_Figure3A`–`C`, `SF3B` | Location distribution of hits; HEK293 volcano |
| Supplementary Figure 4 | `SF4A` | HEP spaceflight volcano |
| Supplementary Figure 5 | `Supplemental_Figure5` | Meta-analysis interaction volcano |
| Supplementary Figure 6 | `SF6A`–`SF6D` | CD34+ and HEP KMP / interaction volcanoes |
| Supplementary Figure 7 | `Supplemental_Figure7A`–`F` | GSEA on KMP and interaction models |
| Supplementary Figure 8 | `Supp_Fig_8A`, `Supp_Fig_8B` | Leave-one-mission-out, TFRC and CTBS |
| Supplementary Figure 9 | `SF9A`, `SF9B` | Model-specification sensitivity, TFRC and CTBS |
| Supplementary Figure 10 | `SF10` | Secretome vs mRNA fold-change concordance (uses the annotation table) |
| Supplementary Table 3 | `Tables/ST3.csv` | Annotated significant analytes |
| Supplementary Table 4 | `Tables/ST4.tsv` | Global PERMANOVA / fry results |
| Supplementary Tables 5–10 | `Tables/ST5.tsv`–`ST10.tsv` | Spaceflight limma results by cell type and meta-analysis |
| Supplementary Tables 11–16 | `Tables/ST11.xlsx`–`ST16.xlsx` | Spaceflight GSEA results |
| Supplementary Tables 17–22 | `Tables/ST17.xlsx`–`ST22.xlsx` | GSEA on KMP and interaction models |
| Supplementary Tables 23–26 | `Tables/ST23.xlsx`, `ST24.xlsx`, `ST25.tsv`, `ST26.tsv` | Sensitivity analyses |
| (exploratory, not reported) | `Supplemental_Figure_KMP_concordance`, `Tables/ST27.xlsx` | KMP flight-vs-ground concordance |

Supplementary Tables 1 and 2 are compiled from counts the script prints to the console. Figure 1 is a study schematic and is not generated by code.

## Citation

If you use this code, please cite the preprint:

> Willett JDS\*, Kim J\*, *et al.*, Mason CE. Kaempferol modulates cell-type-specific extracellular protein responses to spaceflight, including reduced extracellular CTBS. *bioRxiv* (2026). https://doi.org/10.64898/2026.12.11.772062

The manuscript is under peer review. This section will be updated with the journal citation on publication.

## Licence

The code in this repository is released under the Apache License 2.0. See [`LICENSE`](LICENSE).

## Contact

Christopher E. Mason (corresponding author), Weill Cornell Medicine. For questions about the code, open an issue in this repository.
