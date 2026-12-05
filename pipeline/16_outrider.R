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
  bpparam <- if (CORES > 1) BiocParallel::MulticoreParam(CORES) else BiocParallel::SerialParam()
  ods_model <- OUTRIDER(ods, q = 44, verbose = TRUE, iterations = 15, BPPARAM = bpparam)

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

# Panels drawn from the fitted model in the layout of the published figure: aberrant points (padj < 0.05)
# in red, only the highlighted samples / gene labelled, no legend. Point layers are rasterised so the PDFs
# stay small; text and axes remain vector graphics.
outlier_red <- "#B2182B"
panel_theme <- theme_pubr() +
  theme(plot.title = element_text(size = 9, hjust = 0.5), axis.title = element_text(size = 8),
        axis.text = element_text(size = 7, color = "black"), legend.position = "none")

rank_plot <- function(gene, label_samples) {
  df <- data.table(sample = colnames(ods_model_gnames),
                   counts = counts(ods_model_gnames, normalized = TRUE)[gene, ] + 1,
                   aberrant = aberrant(ods_model_gnames)[gene, ])
  setorder(df, counts)
  df[, rank := seq_len(.N)]
  ggplot(df, aes(x = rank, y = counts)) +
    ggrastr::rasterise(geom_point(data = df[aberrant == FALSE], color = "grey75", size = 0.8), dpi = 400, dev = "ragg_png") +
    geom_point(data = df[aberrant == TRUE], color = outlier_red, size = 1) +
    geom_text(data = df[sample %in% label_samples], aes(label = sample), hjust = -0.25, size = 2.5) +
    scale_y_log10() +
    labs(title = paste0("Expression rank plot: ", gene), x = "Sample rank", y = "Normalized counts + 1") +
    panel_theme
}

volcano_plot <- function(sample, target) {
  df <- data.table(gene = rownames(ods_model_gnames),
                   z = zScore(ods_model_gnames)[, sample],
                   logp = -log10(pValue(ods_model_gnames)[, sample]),
                   aberrant = aberrant(ods_model_gnames)[, sample])
  ggplot(df, aes(x = z, y = logp)) +
    ggrastr::rasterise(geom_point(data = df[aberrant == FALSE], color = "grey75", size = 0.8), dpi = 400, dev = "ragg_png") +
    geom_point(data = df[aberrant == TRUE], color = outlier_red, size = 1) +
    ggrepel::geom_text_repel(data = df[df$gene == target], aes(label = gene), fontface = "italic", size = 2.5,
                             nudge_x = 2, segment.size = 0.3, min.segment.length = 0.2) +
    labs(title = sample, x = "Z-score", y = expression(-log[10]*"("*italic(P)*"-value)")) +
    panel_theme
}

acsf3_combo_plt <- rank_plot("ACSF3", c("MMA186", "MMA187")) + volcano_plot("MMA186", "ACSF3") + volcano_plot("MMA187", "ACSF3") + plot_layout(widths = c(2, 1, 1))
save_panel(acsf3_combo_plt, "ED3a", "OUTRIDER_ACSF3", width = 6, height = 2.2)

sucla2_combo_plt <- rank_plot("SUCLA2", c("MMA164", "MMA192")) + volcano_plot("MMA164", "SUCLA2") + volcano_plot("MMA192", "SUCLA2") + plot_layout(widths = c(2, 1, 1))
save_panel(sucla2_combo_plt, "ED3b", "OUTRIDER_SUCLA2", width = 6, height = 2.2)

mmaa_combo_plt <- rank_plot("MMAA", c("MMA206", "MMA209")) + volcano_plot("MMA206", "MMAA") + volcano_plot("MMA209", "MMAA") + plot_layout(widths = c(2, 1, 1))
save_panel(mmaa_combo_plt, "ED3c", "OUTRIDER_MMAA", width = 6, height = 2.2)

mmab_combo_plt <- rank_plot("MMAB", "MMA152") + volcano_plot("MMA152", "MMAB") + plot_spacer() + plot_layout(widths = c(2, 1, 1))
save_panel(mmab_combo_plt, "ED3d", "OUTRIDER_MMAB", width = 4.3, height = 2.2)
