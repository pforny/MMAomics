# Expression outlier analysis with OUTRIDER.
#
# Panels:
#   ED3a   ACSF3 expression rank and Z-score volcano plots (MMA186, MMA187)
#   ED3b   SUCLA2 (MMA164, MMA192)
#   ED3c   MMAA (MMA206, MMA209)
#   ED3d   MMAB (MMA152)
#
# The autoencoder is fitted with encoding dimension q = 44, the model used for the published panels.
# Fitting takes a while; the fitted model is cached in output/intermediate/outrider_model_q44.rds.

source(file.path("R", "setup.R"))
suppressPackageStartupMessages({
  library(OUTRIDER)
  library(ggplot2)
  library(ggpubr)
  library(dplyr)
  library(patchwork)
  library(ggsci)
})

model_file <- interim_file("outrider_model_q44.rds")

if (!file.exists(model_file)) {
  load(interim_file("rnafiltered_mat.RData"))
  rna_exp0 <- data.frame(ENSG = row.names(rnafiltered_mat), rnafiltered_mat)
  counts0 <- rna_exp0 %>% distinct(ENSG, .keep_all = TRUE)
  rownames(counts0) <- counts0$ENSG
  counts0 <- counts0[, -1]
  counts <- counts0 * 10e3

  # sample annotation (column order: 143 MMUT-deficient, 59 other MMA, 19 controls)
  class1 <- c(rep("MMA", 202), rep("control", 19))
  class2 <- c(rep("deficient", 143), rep("non_deficient", 59), rep("control", 19))
  meta <- data.frame(sampleID = colnames(counts), phenotype_1 = class1, phenotype_2 = class2)

  ods <- OutriderDataSet(countData = round(counts), colData = meta)
  ods <- estimateSizeFactors(ods)
  ods_model <- OUTRIDER(ods, q = 44, verbose = TRUE, iterations = 15)

  # Ensembl IDs -> HGNC symbols (IDs without a symbol are kept)
  HGNC_list_r <- data.table(read.table(resource_file("gene_sets", "ENSG_HGNC_list_r.csv"), header = TRUE))
  setnames(HGNC_list_r, c("ENSG", "HGNC"))
  orig_rownames <- rownames(ods_model)
  new_names <- vapply(orig_rownames, function(id) {
    if (sum(HGNC_list_r$ENSG == id) > 0) HGNC_list_r[ENSG == id, ]$HGNC else id
  }, character(1), USE.NAMES = FALSE)
  ods_model_gnames <- ods_model
  rownames(ods_model_gnames) <- new_names
  saveRDS(ods_model_gnames, model_file)
}
ods_model_gnames <- readRDS(model_file)

rank_plot <- function(gene) {
  plotExpressionRank(ods_model_gnames, gene, norm = TRUE, basePlot = TRUE) +
    theme_pubr() + theme(plot.title = element_text(size = 12), legend.position = "none")
}
volcano_plot <- function(sample) {
  plotVolcano(ods_model_gnames, sample, base = TRUE) + labs(title = sample) +
    theme_pubr() + theme(plot.title = element_text(size = 12))
}

acsf3_combo_plt <- rank_plot("ACSF3") + volcano_plot("MMA186") + volcano_plot("MMA187") + plot_layout(widths = c(2, 1, 1))
save_panel(acsf3_combo_plt, "ED3a", "OUTRIDER_ACSF3", width = 7, height = 3)

sucla2_combo_plt <- rank_plot("SUCLA2") + volcano_plot("MMA164") + volcano_plot("MMA192") + plot_layout(widths = c(2, 1, 1))
save_panel(sucla2_combo_plt, "ED3b", "OUTRIDER_SUCLA2", width = 7, height = 3)

mmaa_combo_plt <- rank_plot("MMAA") + volcano_plot("MMA206") + volcano_plot("MMA209") + plot_layout(widths = c(2, 1, 1))
save_panel(mmaa_combo_plt, "ED3c", "OUTRIDER_MMAA", width = 7, height = 3)

mmab_combo_plt <- rank_plot("MMAB") + volcano_plot("MMA152") + plot_spacer() + plot_layout(widths = c(2, 1, 1))
save_panel(mmab_combo_plt, "ED3d", "OUTRIDER_MMAB", width = 5, height = 3)
