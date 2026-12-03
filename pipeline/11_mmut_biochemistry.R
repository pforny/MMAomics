# MMUT transcript, protein and enzyme activity across the cohort.
#
# Panels:
#   Fig1b     MMUT enzyme activity (+AdoCbl) per sub-cohort
#   Fig1e-f   MMUT transcript and protein levels per sample
#   ED2a      MMUT enzyme activity vs PI activity
#   ED2b      MMUT enzyme activity with and without AdoCbl
#   ED2c      PI activity with and without OHCbl
#   ED2f      MMUT transcript/protein levels vs MMUT and PI activity

source(file.path("R", "setup.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggpubr)
  library(cowplot)
  library(ggsci)
  library(tidyverse)
})
data.table <- data.table::data.table; setnames <- data.table::setnames; melt <- data.table::melt

mypal1 <- pal_aaas("default", alpha = 1)(9)
mypal2 <- c(mypal1[2], mypal1[4], mypal1[1])
mypal3 <- c(mypal1[2], mypal1[6], mypal1[4], mypal1[1])
MMUT_ENSG <- "ENSG00000146085"

##################################
# MMUT protein and transcript levels
load(interim_file("prot_mat.RData"))
prot_exp <- data.table(ENSG = row.names(prot_mat), prot_mat)
prot_exp2 <- melt(prot_exp, id = c("ENSG"))
prot_exp2 <- prot_exp2 %>% distinct(ENSG, variable, .keep_all = TRUE)
prot_exp3 <- prot_exp2[ENSG == MMUT_ENSG]
setnames(prot_exp3, c("ENSG", "mma_id", "prot_exp"))
prot_exp3[, mma_id := as.character(mma_id)]
setorder(prot_exp3, "mma_id")
prot_exp3[, sample_no := mma_number(mma_id)]
prot_exp3[, type := ifelse(sample_no < 151, "MMUT def.", ifelse(sample_no > 210, "unaffected", "unknown"))]
prot_exp3$type <- factor(prot_exp3$type, levels = c("MMUT def.", "unknown", "unaffected"))

load(interim_file("rnafiltered_mat.RData"))
rna_exp <- data.table(ENSG = row.names(rnafiltered_mat), rnafiltered_mat)
rna_exp1 <- melt(rna_exp, id = c("ENSG"))
rna_exp2 <- rna_exp1[ENSG == MMUT_ENSG]
setnames(rna_exp2, c("ENSG", "mma_id", "rna_exp"))
rna_exp2[, mma_id := as.character(mma_id)]
rna_exp2[, sample_no := mma_number(mma_id)]
rna_exp2[, type := ifelse(sample_no < 151, "MMUT def.", ifelse(sample_no > 210, "unaffected", "unknown"))]
rna_exp2$type <- factor(rna_exp2$type, levels = c("MMUT def.", "unknown", "unaffected"))

##################################
# phenotype table with biochemistry
# MOESM4 codes mut_category as 0 (mut0) / 1 (mut-) and reports MMUT activities of 0 as 0.01.
pheno_tbl <- fread(interim_file("phenotypes.tsv"))[, c("mma_id", "OHCblMinus", "OHCblPlus", "ratio", "mut_category",
                                                        "AdoCblMinus", "AdoCblPlus"), with = FALSE]
pheno_tbl[, mut_category := c("mut0", "mut-")[mut_category + 1]]
pheno_tbl[AdoCblPlus == 0.01, AdoCblPlus := 0]
pheno_tbl[AdoCblMinus == 0.01, AdoCblMinus := 0]

prot_pheno <- merge(prot_exp3, pheno_tbl, by = "mma_id", all = TRUE)
rna_pheno <- merge(rna_exp2, pheno_tbl, by = "mma_id", all = TRUE)
rna_pheno <- rna_pheno[!is.na(rna_pheno[, rna_exp])]
prot_pheno[sample_no < 151, type_MMUTmut := paste(mut_category)]
prot_pheno[sample_no > 150, type_MMUTmut := type]
prot_pheno$type_MMUTmut <- factor(prot_pheno$type_MMUTmut, levels = c("mut0", "mut-", "unknown", "unaffected"))

##################################
# Fig1e-f: MMUT transcript and protein levels per sample
mmut_level_plot <- function(tbl, value, title, ylabel) {
  pre <- ggplot(tbl, aes(x = sample_no, y = .data[[value]], color = type)) +
    geom_point(alpha = 1) +
    scale_y_log10() +
    annotation_logticks(sides = "l", short = unit(0.5, "mm"), mid = unit(0.5, "mm"), long = unit(1, "mm")) +
    ggtitle(title) +
    ylab(ylabel) +
    xlab("Sample number") +
    scale_color_manual(values = mypal2) +
    theme_pubr() +
    theme(legend.title = element_blank(), legend.position = "right", plot.title = element_text(size = 12))
  ybox <- axis_canvas(pre, axis = "y") +
    geom_boxplot(data = tbl, aes(x = 0, y = .data[[value]], fill = type, color = type, alpha = 0.7)) +
    scale_y_log10() +
    scale_color_manual(values = mypal2) +
    scale_fill_manual(values = mypal2)
  ggdraw(insert_yaxis_grob(pre, ybox, position = "right", clip = "off"))
}
plot_p_MMUT_all <- mmut_level_plot(prot_pheno, "prot_exp", "MMUT protein levels", "Protein level")
plot_r_MMUT_all <- mmut_level_plot(rna_pheno, "rna_exp", "MMUT transcript levels", "Transcript level")
MMUT_levels_plot <- ggarrange(plot_r_MMUT_all, plot_p_MMUT_all, ncol = 2, common.legend = TRUE)
save_panel(MMUT_levels_plot, "Fig1e-f", "MMUT_transcript_protein_levels", width = 10, height = 3)

##################################
# ED2a: MMUT enzyme activity vs PI activity
MMUT_PI_act_plot <- ggplot(prot_pheno[AdoCblPlus != 0], aes(x = AdoCblPlus, y = OHCblPlus)) +
  geom_point(aes(color = type, shape = type), alpha = 1) +
  geom_smooth(method = "lm", color = "black", size = 0.5) +
  stat_cor(size = 3, cor.coef.name = "rho", aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~','~"))) +
  scale_x_log10() +
  scale_y_log10() +
  annotation_logticks(sides = "lb", short = unit(0.5, "mm"), mid = unit(0.5, "mm"), long = unit(1, "mm")) +
  ylab("PI activity\n[pmol/mg protein/16 h]") +
  xlab("MMUT enzyme activity\n[pmol/min/mg protein]") +
  scale_color_manual(values = mypal2) +
  theme_pubr() +
  theme(plot.title = element_blank(), legend.position = "right", legend.title = element_blank())
save_panel(MMUT_PI_act_plot, "ED2a", "MMUT_activity_vs_PI_activity", width = 5, height = 3)

##################################
# ED2f: MMUT transcript and protein levels vs MMUT and PI activity
level_vs_activity <- function(tbl, x, y, xlabel, ylabel) {
  ggplot(tbl, aes(x = .data[[x]], y = .data[[y]])) +
    scale_y_log10() +
    scale_x_log10() +
    annotation_logticks(sides = "lb", short = unit(0.5, "mm"), mid = unit(0.5, "mm"), long = unit(1, "mm")) +
    geom_point(aes(color = type, shape = type), alpha = 1) +
    geom_smooth(method = "lm", se = FALSE, color = "black", size = 0.5) +
    stat_cor(label.y.npc = "bottom", label.x.npc = 0.55, size = 3, cor.coef.name = "rho",
             aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~"))) +
    scale_color_manual(values = mypal2) +
    ylab(ylabel) +
    xlab(xlabel) +
    theme_pubr() +
    theme(plot.title = element_blank(), legend.position = "right", legend.title = element_blank())
}
pi_lab <- "PI activity\n[pmol/mg protein/16 h]"
mmut_lab <- "MMUT enzyme activity\n[pmol/min/mg protein]"
MMUT_lvl_biochem2 <- ggarrange(
  level_vs_activity(rna_pheno, "OHCblPlus", "rna_exp", pi_lab, "MMUT transcript level"),
  level_vs_activity(prot_pheno, "OHCblPlus", "prot_exp", pi_lab, "MMUT protein level"),
  level_vs_activity(rna_pheno[AdoCblPlus != 0], "AdoCblPlus", "rna_exp", mmut_lab, "MMUT transcript level"),
  level_vs_activity(prot_pheno[AdoCblPlus != 0], "AdoCblPlus", "prot_exp", mmut_lab, "MMUT protein level"),
  common.legend = TRUE, legend = "bottom")
save_panel(MMUT_lvl_biochem2, "ED2f", "MMUT_levels_vs_activities", width = 7.1, height = 6, bg = "white")

##################################
# Fig1b, ED2b, ED2c: biochemical activities by sub-cohort
act_MMUT_tbl <- prot_pheno[!is.na(AdoCblPlus), c("AdoCblMinus", "AdoCblPlus", "type"), with = FALSE]
act_MMUT_tbl_melt <- melt(act_MMUT_tbl, id.vars = "type")
setnames(act_MMUT_tbl_melt, c("type", "AdoCbl", "MMUT_activity"))
act_MMUT_tbl_melt[, AdoCbl := ifelse(AdoCbl == "AdoCblMinus", "-", "+")]

act_MMUT_tbl_mut <- prot_pheno[!is.na(AdoCblPlus), c("AdoCblMinus", "AdoCblPlus", "type_MMUTmut"), with = FALSE]
act_MMUT_tbl_mut_melt <- melt(act_MMUT_tbl_mut, id.vars = "type_MMUTmut")
setnames(act_MMUT_tbl_mut_melt, c("type_MMUTmut", "AdoCbl", "MMUT_activity"))
act_MMUT_tbl_mut_melt[, AdoCbl := ifelse(AdoCbl == "AdoCblMinus", "-", "+")]

act_PI_tbl <- prot_pheno[!is.na(OHCblPlus), c("OHCblMinus", "OHCblPlus", "type_MMUTmut"), with = FALSE]
act_PI_tbl_melt <- melt(act_PI_tbl, id.vars = "type_MMUTmut")
setnames(act_PI_tbl_melt, c("type_MMUTmut", "OHCbl", "Prop_incorp"))
act_PI_tbl_melt[, OHCbl := ifelse(OHCbl == "OHCblMinus", "-", "+")]

act_MMUT_mut_plot_ALL <- ggplot(act_MMUT_tbl_mut_melt, aes(x = AdoCbl, y = MMUT_activity, color = type_MMUTmut, fill = type_MMUTmut)) +
  geom_boxplot(alpha = 0.7) +
  scale_y_log10() +
  annotation_logticks(sides = "l", short = unit(0.5, "mm"), mid = unit(0.5, "mm"), long = unit(1, "mm")) +
  facet_grid(~type_MMUTmut) +
  ylab("MMUT enzyme activity\n[pmol/min/mg protein]") +
  scale_color_manual(values = mypal3) +
  scale_fill_manual(values = mypal3) +
  theme_pubr() +
  theme(legend.position = "none", plot.title = element_blank(), strip.background = element_rect(fill = "white"))
save_panel(act_MMUT_mut_plot_ALL, "ED2b", "MMUT_activity_with_without_AdoCbl", width = 5, height = 3)

act_MMUT_plot_ALL_AdoCblPlus <- ggplot(act_MMUT_tbl_melt[AdoCbl == "+" & MMUT_activity > 0], aes(x = type, y = MMUT_activity, color = type, fill = type)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(alpha = 1, width = 0.18, shape = 21, color = "white") +
  scale_y_log10() +
  annotation_logticks(sides = "l", short = unit(0.5, "mm"), mid = unit(0.5, "mm"), long = unit(1, "mm")) +
  stat_compare_means(comparisons = list(c("MMUT def.", "unknown"), c("MMUT def.", "unaffected"), c("unknown", "unaffected")),
                     method = "wilcox.test", size = 3, step.increase = 0.15) +
  ylab("MMUT enzyme activity\n[pmol/min/mg protein]") +
  xlab("") +
  scale_color_manual(values = mypal2) +
  scale_fill_manual(values = mypal2) +
  theme_pubr() +
  theme(legend.title = element_blank(), plot.title = element_blank(), legend.position = c(0.7, 0.2),
        axis.text.x = element_blank(), axis.ticks.x = element_blank())
save_panel(act_MMUT_plot_ALL_AdoCblPlus, "Fig1b", "MMUT_enzyme_activity", width = 2.7, height = 3)

act_PI_plot_ALL <- ggplot(act_PI_tbl_melt, aes(x = OHCbl, y = Prop_incorp, color = type_MMUTmut, fill = type_MMUTmut)) +
  geom_boxplot(alpha = 0.7) +
  scale_y_log10() +
  annotation_logticks(sides = "l", short = unit(0.5, "mm"), mid = unit(0.5, "mm"), long = unit(1, "mm")) +
  facet_grid(~type_MMUTmut) +
  ylab("PI activity\n[pmol/mg protein/16 h]") +
  scale_color_manual(values = mypal3) +
  scale_fill_manual(values = mypal3) +
  theme_pubr() +
  theme(legend.position = "none", plot.title = element_blank(), strip.background = element_rect(fill = "white"))
save_panel(act_PI_plot_ALL, "ED2c", "PI_activity_with_without_OHCbl", width = 5, height = 3)
