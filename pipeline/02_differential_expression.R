# Differential expression analysis with a linear mixed model (D. Lamparter's fast_lmm),
# associating transcript and protein levels with
#   - propionate incorporation activity (PI+, OHCblPlus; "pathwayact"), and
#   - the clinical severity score (cssModif; "wcss"),
# across all samples ("all") or MMUT-deficient samples only ("conditional").
#
# Used by: Fig 3d, Fig 4a, Fig 4b, ED5, ED6a, Supp Fig 4.
#
# Outputs (output/intermediate/):
#   DEAlmm/diff_exp_data_<prot|rnaseq>_<pathwayact|wcss>_<all|conditional>.txt   model results
#   DEA/diff_exp_<prot|rnaseq>_pathwayact_<all|conditional>_annotout.txt          results + gene set annotation

source(file.path("R", "setup.R"))
suppressPackageStartupMessages({
  library(Matrix)
  library(locfdr)
})
source_csrproject()

get_fast_lmm <- function(myy, exp_sc) {
  ee <- fast_lmm(my_y = myy, my_X = t(exp_sc))
  ee_tbl <- data.table(ee)
  ee_tbl[, pval := 1 - pchisq(chi_sq, 1)]
  ee_tbl[, chirank := rank(-abs(chi_sq))]
  rownames(ee_tbl) <- rownames(exp_sc)
  ee_tbl
}

load(interim_file("prot_mat.RData"))
load(interim_file("rnafiltered_mat.RData"))
pheno_all <- fread(interim_file("phenotypes.tsv"))
mapping_tbl <- fread(interim_file("protein_coding.bed"), header = TRUE, sep = "\t")

run_dea <- function(dataset, usecss, conditional) {
  if (dataset == "prot") {
    exp_mat <- prot_mat; type_used_str <- "prot"; locfdrBre <- 50
  } else {
    exp_mat <- rnafiltered_mat; type_used_str <- "rnaseq"; locfdrBre <- 120
  }
  pheno0 <- copy(pheno_all)
  if (conditional) {
    pheno0 <- pheno0[is.element(mma_number(mma_id), 1:150), ]
    cond_str <- "_conditional"
  } else {
    cond_str <- "_all"
  }
  mmaids <- intersect(pheno0[, mma_id], colnames(exp_mat))
  exp_mat_used <- exp_mat[, match(mmaids, colnames(exp_mat))]
  pheno <- pheno0[match(mmaids, mma_id), ]

  if (usecss) {
    pheno_str <- "_wcss"
    pheno[, normedpw := scale(cssModif)]
  } else {
    # quantile-normalised PI+ activity (missing values are ranked last)
    pheno[, normedpw := qnorm(rank(OHCblPlus) / (1 + nrow(pheno)))]
    pheno_str <- "_pathwayact"
  }

  intersected_ensg <- intersect(rownames(exp_mat_used), mapping_tbl[, ensembl])
  exp_mat_final <- exp_mat_used[match(intersected_ensg, rownames(exp_mat_used)), ]
  mapping_final <- mapping_tbl[match(intersected_ensg, ensembl), ]

  myy <- scale(pheno[, normedpw])
  exp_sc <- scalerRound(exp_mat_final, 7)
  out0_tbl <- get_fast_lmm(myy, exp_sc)
  stopifnot(sum(rownames(out0_tbl) != mapping_final[, ensembl]) == 0)
  out_tbl <- cbind(mapping_final, out0_tbl)

  out_tbl[, zsc := -qnorm(pval / 2) * sign(betas)]
  tt <- locfdr(out_tbl[, zsc], bre = locfdrBre, df = 7, pct = 0, pct0 = 1 / 4, nulltype = 1, type = 0, plot = 0)
  estM <- tt$fp0[3, 1]
  estS <- tt$fp0[3, 2]
  out_tbl[, fdr := tt$fdr]
  out_tbl[, zscnorm := (zsc - estM) / estS]
  out_tbl[, pvalnorm := pnorm(-abs(zscnorm)) * 2]
  out_tbl[, chiranknorm := rank(pvalnorm)]
  out_tbl[, ptheornorm := chiranknorm / nrow(out_tbl)]
  out_str <- interim_file("DEAlmm", paste0("diff_exp_data_", type_used_str, pheno_str, cond_str, ".txt"))
  write.table(out_tbl, file = out_str, quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t")
  message("  ", basename(out_str), ": ", sum(out_tbl$fdr < 0.2), " genes with local fdr < 0.2")
  out_str
}

# Annotate results with enzyme / mitochondrial / pull-down / TCA gene sets (formerly prepare_diff_expplot.R).
annotate_dea <- function(infile, type_used_str, cond_str) {
  res_tbl <- fread(infile, header = TRUE)
  enzymes <- fread(resource_file("gene_sets", "all_enzyme_ensg.tbl"), header = FALSE)
  res_tbl[, isenzyme := is.element(ensembl, enzymes[, V4])]
  pulld <- fread(resource_file("gene_sets", "pulldown_mmm.txt"), header = FALSE)
  myg <- pulld[V2 < 0.05, V4]
  res_tbl[, ispulldown := is.element(ensembl, myg)]
  mitog <- fread(resource_file("gene_sets", "mitoglist.txt"), header = FALSE)[, V1]
  tcaprot <- fread(resource_file("gene_sets", "tca_proteins.txt"), header = FALSE)[, V1]
  res_tbl[, ismitog := is.element(ensembl, mitog)]
  res_tbl[, istca := is.element(ensembl, tcaprot)]
  res_tbl[, inpulldown := "not in pulldown"]
  res_tbl[ispulldown == TRUE, inpulldown := "in pulldown"]
  res_tbl[gname == "MMUT", inpulldown := "is MMUT"]
  res_tbl[, p_theor := rank(pval) / (dim(res_tbl)[1] + 1)]
  res_tbl[, pnorm_theor := rank(pvalnorm) / (dim(res_tbl)[1] + 1)]
  outfull_str <- interim_file("DEA", paste0("diff_exp_", type_used_str, "_pathwayact", cond_str, "_annotout.txt"))
  write.table(res_tbl, file = outfull_str, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}

for (dataset in c("prot", "rna")) {
  for (usecss in c(TRUE, FALSE)) {
    for (conditional in c(FALSE, TRUE)) {
      f <- run_dea(dataset, usecss, conditional)
      if (!usecss) annotate_dea(f, ifelse(dataset == "prot", "prot", "rnaseq"), ifelse(conditional, "_conditional", "_all"))
    }
  }
}
