# Polar metabolomics in primary fibroblasts (6 MMUT-deficient, 6 control cell lines) and the
# OGDH/GLUD1 protein model used to select them.
#
# Panels:
#   ED6a   sample ranks for the OGDH/GLUD1 protein model by sample group
#   ED6b   total ion current per cell line
#   ED6c   TCA cycle and related metabolites
#   ED6d   metabolites of the OGDC and OADC reactions
#
# Input: MOESM6 (ion intensities, 4 biological x 2 technical replicates per cell line, with annotation).

source(file.path("R", "setup.R"))
suppressPackageStartupMessages({
  library(readxl)
  library(tidyverse)
  library(ggpubr)
  library(ggsci)
})
data.table <- data.table::data.table; setnames <- data.table::setnames; melt <- data.table::melt

########################################################################
## ED6a: OGDH/GLUD1 protein model (formerly get_topdifferences.R)
########################################################################
local({
  source_csrproject()
  mypal1 <- pal_aaas("default", alpha = 1)(9)
  mypal3 <- c(mypal1[2], mypal1[4], mypal1[1])

  pheno0 <- fread(interim_file("phenotypes.tsv"))
  diagnosis <- fread(resource_file("phenotypes", "molecular_diagnosis.tsv"))
  pheno0[, proposed_gene_wgs := diagnosis$gene[match(mma_id, diagnosis$mma_id)]]
  pheno0[is.na(OHCblPlus), OHCblPlus := 10000]

  load(interim_file("prot_mat.RData"))
  exp_mat <- prot_mat
  mmaids <- intersect(pheno0[, mma_id], colnames(exp_mat))
  exp_mat_used <- exp_mat[, match(mmaids, colnames(exp_mat))]
  pheno <- pheno0[match(mmaids, mma_id), ]
  mapping_tbl <- fread(interim_file("protein_coding.bed"), header = TRUE, sep = "\t")
  intersected_ensg <- intersect(rownames(exp_mat_used), mapping_tbl[, ensembl])
  exp_mat_final <- exp_mat_used[match(intersected_ensg, rownames(exp_mat_used)), ]
  pheno[, normedpw := qnorm(rank(OHCblPlus) / (1 + nrow(pheno)))]
  myy <- pheno[, normedpw]
  exp_sc <- scalerRound(exp_mat_final, 7)

  # rank samples by the fitted contribution of the selected proteins (fast_lmm_group)
  get_res <- function(ensembl_list) {
    myindex_l <- list(is.element(rownames(exp_sc), ensembl_list))
    ff <- fast_lmm_group(my_y = myy, my_X = t(exp_sc), indexList = myindex_l)
    RR <- t(exp_sc)[, myindex_l[[1]]] %*% ff$all_betas_l[[1]]
    rownames(RR) <- colnames(exp_sc)
    orderedNames <- rownames(RR)[order(RR)]
    pheno_m <- pheno[match(orderedNames, pheno[, mma_id]), ]
    tblName <- data.table(mma_id = orderedNames, pw = pheno_m[, OHCblPlus], proposed_g = pheno_m[, proposed_gene_wgs],
                          iscase = pheno_m[, case])
    tblName[, ordered_samples := c(1:230)]
    tblName[, type := "is mut"]
    tblName[, ismut := proposed_g == "MMUT"]
    tblName[ismut == FALSE | is.na(ismut), type := "not mut"]
    tblName[iscase == 0, type := "control"]
    tblName
  }

  tt <- get_res(c("ENSG00000148672", "ENSG00000105953")) # GLUD1, OGDH
  tt[, type2 := "unaffected"]
  tt[type == "is mut", type2 := "MMUT def."]
  tt[type == "not mut", type2 := "unknown"]
  tt$type2 <- factor(tt$type2, levels = c("MMUT def.", "unknown", "unaffected"))

  model_ogdh_glud1 <- ggplot(tt, aes(group = type2, fill = type2, x = ordered_samples)) +
    geom_density(alpha = 0.6, color = NA) +
    labs(y = "Density", x = "Sample rank for OGDH/GLUD1 model") +
    scale_fill_manual(values = mypal3) +
    theme_test() +
    theme(legend.title = element_blank(), legend.position = "right", axis.text.x = element_text(color = "black"),
          axis.text.y = element_text(color = "black"))
  save_panel(model_ogdh_glud1, "ED6a", "OGDH_GLUD1_model_sample_ranks", width = 4, height = 2.5)
})

########################################################################
## ED6b-d: fibroblast metabolomics
########################################################################
local({
  # hand-coded mapping between metabolomics sample IDs and cohort IDs
  id_tbl <- data.table(sampleid = c("C4", "C5", "C6", "M4", "M7", "M10", "C8", "C9", "C10", "M1", "M3", "M6", "M8", "M9", "C1", "C2", "C3", "C7"),
                       mmaid = paste0("MMA", c("222", "213", "230", "067", "013", "036", "228", "225", "215", "014", "042", "104",
                                               "030", "138", "219", "221", "227", "226")))

  metabo_int <- as.data.table(read_excel(data_file("moesm6"), sheet = 1))
  metabo_int <- metabo_int[, c("ionIdx", "ionMz", grep("E1|E2", names(metabo_int), value = TRUE), "label"), with = FALSE]
  expid <- grep(" / E", colnames(metabo_int), value = TRUE)
  expcl <- data.table(sampleid = sub("-\\d", "", sub(".+E\\d ", "", expid)), expid = expid)
  expcl[, biorep := sub("\\d+ / ", "", expid)]

  # collapse technical replicates (mean) into biological replicates, then biological replicates (median) per cell line
  biorepnames <- unique(expcl[, biorep])
  metabo_biorep <- do.call("cbind", lapply(biorepnames, function(x) {
    rowMeans(metabo_int[, expcl[biorep == x, expid], with = FALSE])
  }))
  metabo_biorep <- data.table(metabo_biorep)
  setnames(metabo_biorep, biorepnames)
  cellnames <- unique(expcl[, sampleid])
  metabo_biorep <- do.call("cbind", lapply(cellnames, function(x) {
    apply(metabo_biorep[, grep(paste0(" ", x, "-"), biorepnames, value = TRUE), with = FALSE], 1, median)
  }))
  metabo_biorep <- data.table(metabo_biorep)
  setnames(metabo_biorep, cellnames)
  metabo_biorep[, label := metabo_int[, label]]
  metabo_biorep <- melt(metabo_biorep, id.vars = c("label"))
  setnames(metabo_biorep, c("label", "cellname", "value"))
  metabo_biorep[, type := substr(cellname, 1, 1)]

  # ED6b: total ion current per cell line
  TIC_tbl <- metabo_biorep[, .(sum_percell = sum(value)), by = .(cellname, type)]
  TIC_tbl[, type2 := factor(ifelse(type == "M", "MMUT def.", "control"), levels = c("control", "MMUT def."))]
  TIC_total_plt <- ggplot(TIC_tbl, aes(x = type2, y = sum_percell, color = type2, fill = type2)) +
    geom_boxplot(alpha = 0) +
    geom_jitter(shape = 21, width = 0.2, color = "black", fill = "white") +
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.1))) +
    stat_compare_means(comparisons = list(c("control", "MMUT def.")), method = "wilcox.test", label = "p.format", size = 3) +
    scale_color_aaas() +
    scale_fill_aaas() +
    labs(y = "Total ion current") +
    guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_test() +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank(), legend.position = "right",
          legend.title = element_blank(), axis.text.y = element_text(color = "black"))
  save_panel(TIC_total_plt, "ED6b", "total_ion_current", width = 3, height = 2.4)

  # ED6c, ED6d: replicate collapse refined post-publication (Dec 2026); conclusions unchanged. Technical
  # replicates are averaged, biological replicates are summarised by their median to one value per cell line,
  # and values are normalised to the mean of the control cell lines.
  tca_ions_first <- c("Pyruvate", "Alanine", "2-Methylcitric acid", "Glutamine", "Glutamate", "2-oxoglutarate(2-)",
                      "(Iso)Citrate", "Succinate", "Fumarate", "Malate")
  tca_ions_second <- c("(Iso)Citrate", "2-oxoglutarate(2-)", "Aminoadipate", "Oxoadipate")
  tca_mets <- metabo_biorep[label %in% union(tca_ions_first, tca_ions_second)]
  tca_mets[, value := value / mean(value[type == "C"]), by = label]
  tca_mets[, type3 := factor(ifelse(type == "M", "MMUT def.", "control"), levels = c("control", "MMUT def."))]

  ion_names <- c("2-oxoglutarate(2-)" = "2-Oxoglutarate") # display names as in the published figure
  metabolite_plot <- function(ions, nrow, title = NULL) {
    shown <- ifelse(ions %in% names(ion_names), ion_names[ions], ions)
    ggplot(tca_mets[label %in% ions][, variable := factor(label, levels = ions, labels = shown)], aes(x = type3, y = value, color = type3)) +
      geom_boxplot(outlier.shape = NA) +
      geom_jitter(width = 0.2, color = "black", fill = "white", shape = 21, show.legend = FALSE) +
      facet_wrap(~variable, scales = "free_y", nrow = nrow) +
      scale_y_continuous(expand = expansion(mult = c(0.1, 0.1))) +
      stat_compare_means(comparisons = list(c("control", "MMUT def.")), size = 3, method = "wilcox.test", label = "p.format") +
      scale_color_aaas() +
      theme_test() +
      ylab("Relative ion abundance normalized to control") +
      ggtitle(title) +
      theme(axis.title.x = element_blank(), legend.position = "bottom", legend.title = element_blank(),
            strip.background = element_blank(), axis.text.x = element_blank(), axis.text.y = element_text(color = "black"),
            axis.ticks.x = element_blank(), plot.title = element_text(size = 12), strip.text = element_text(size = 9), strip.clip = "off")
  }
  save_panel(metabolite_plot(tca_ions_first, 2, "TCA metabolite levels"), "ED6c", "TCA_metabolites", width = 7, height = 5)
  save_panel(metabolite_plot(tca_ions_second, 2), "ED6d", "OGDC_OADC_metabolites", width = 2.8, height = 5)
})
