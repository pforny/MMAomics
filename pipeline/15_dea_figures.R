# Figures based on the differential expression analysis (02_differential_expression.R).
#
# Panels:
#   Fig3d   gene set enrichment (fgsea) on DEA effect sizes (PI+ activity and CSS), proteins and transcripts
#   Fig4b   Q-Q and volcano plots of the DEA restricted to mitochondrial enzymes
#   Supp4   proportion of mitochondrial proteins (MitoCarta3.0) by DEA outcome

source(file.path("R", "setup.R"))

########################################################################
## Fig4b: DEA Q-Q and volcano plots
########################################################################
local({

##########################################################################
# volcano plot based on the DEA lmm results
##########################################################################

# required libraries

require(tidyverse)
require(data.table)
require(ggsci)
require(ggpubr)
library(ggrepel)
library(patchwork)

# colors
mypal <- pal_aaas("default", alpha = 1)(9)
mypal2 <- pal_npg("nrc", alpha = 1)(9)


##################################
# create paths

##################################
# import DEA lmm output files

# rna_DEA1 <- fread(interim_file("DEA", "diff_exp_rnaseq_pathwayact_all_annotout.txt"))
rna_DEA1 <- fread(interim_file("DEAlmm", "diff_exp_data_rnaseq_pathwayact_all.txt"))
rna_DEA_cond <- fread(interim_file("DEA", "diff_exp_rnaseq_pathwayact_conditional_annotout.txt"))

# prot_DEA1 <- fread(interim_file("DEA", "diff_exp_prot_pathwayact_all_annotout.txt"))
prot_DEA1 <- fread(interim_file("DEAlmm", "diff_exp_data_prot_pathwayact_all.txt"))
prot_DEA_cond <- fread(interim_file("DEA", "diff_exp_prot_pathwayact_conditional_annotout.txt"))


# David's modifications on file

enzymes = fread(resource_file("gene_sets", "all_enzyme_ensg.tbl"),header=FALSE)
prot_DEA1[,isenzyme:=is.element(ensembl,enzymes[,V4])]
rna_DEA1[,isenzyme:=is.element(ensembl,enzymes[,V4])]

pulld = fread(resource_file("gene_sets", "pulldown_mmm.txt"),header=FALSE)
myg = pulld[V2<0.05,V4]
prot_DEA1[,ispulldown:=is.element(ensembl,myg)]
rna_DEA1[,ispulldown:=is.element(ensembl,myg)]

mitog = fread(resource_file("gene_sets", "mitoglist.txt"),header=FALSE)[,V1]
tcaprot = fread(resource_file("gene_sets", "tca_proteins.txt"), header=FALSE)[,V1]

prot_DEA1[,ismitog:=is.element(ensembl,mitog)]
prot_DEA1[,istca:=is.element(ensembl,tcaprot)]
prot_DEA1[,inpulldown:="not in pulldown"]
prot_DEA1[ispulldown==TRUE,inpulldown:="in pulldown"]
prot_DEA1[gname=="MMUT",inpulldown:="is MMUT"]
prot_DEA1[,p_theor:=rank(pval)/(dim(prot_DEA1)[1]+1)]
prot_DEA1[,pnorm_theor:=rank(pvalnorm)/(dim(prot_DEA1)[1]+1)]

prot_DEA=prot_DEA1[ismitog==TRUE & isenzyme==TRUE,]
prot_DEA[,p_theor:=rank(pval)/(dim(prot_DEA)[1]+1)]


rna_DEA1[,ismitog:=is.element(ensembl,mitog)]
rna_DEA1[,istca:=is.element(ensembl,tcaprot)]
rna_DEA1[,inpulldown:="not in pulldown"]
rna_DEA1[ispulldown==TRUE,inpulldown:="in pulldown"]
rna_DEA1[gname=="MMUT",inpulldown:="is MMUT"]
rna_DEA1[,p_theor:=rank(pval)/(dim(rna_DEA1)[1]+1)]
rna_DEA1[,pnorm_theor:=rank(pvalnorm)/(dim(rna_DEA1)[1]+1)]

rna_DEA=rna_DEA1[ismitog==TRUE & isenzyme==TRUE,]
rna_DEA[,p_theor:=rank(pval)/(dim(rna_DEA)[1]+1)]




### POSITIVE beta value --> RNA is up in samples with high pathway activity
### NEGATIVE beta value --> RNA is down in samples with high pathway activity
### samples with low pathway activity are mostly MMUT deficient samples
### betas and pval according to DL's fast_lmm model



# create gene lists of interest
tca_genes_dt <- fread(resource_file("gene_sets", "tca_geneset_manual_wHGNC.csv"), header = TRUE)
tca_genes <- tca_genes_dt$hgnc_symbol
genes_of_interest <- c("MMUT", "OGDH", "GLUD1", "GLUD2", "PDK4", "DLD", "GOT1", "GOT2", "DLST")
genes_of_interest2_rna_up <- c("ALDH2", "PDK4", "SUCLA2")
# genes_of_interest2_rna_up <- c("PDK4")
genes_of_interest2_rna_down <- c("MMUT")
# genes_of_interest2_prot_up <- c("GLUD1", "ALDH2")
genes_of_interest2_prot_up <- c("GLUD1")
genes_of_interest2_prot_down <- c("MMUT", "OGDH")
# genes_label <- c("MMUT", "OGDH", "GLUD1", "ALDH2")
genes_label <- c("MMUT", "OGDH", "GLUD1", "ALDH2")
genes_label_rna <- c("MMUT", "PDK4", "ALDH2", "SUCLA2")


# prep RNA table
for(i in 1:length(tca_genes)) {
  rna_DEA[which(rna_DEA$gname %in% tca_genes[i]), label := as.character(tca_genes[i])]
}

for(i in 1:length(genes_of_interest)) {
  rna_DEA[which(rna_DEA$gname %in% genes_of_interest[i]), label1 := as.character(genes_of_interest[i])]
}

for(i in 1:length(genes_of_interest2_rna_up)) {
  rna_DEA[which(rna_DEA$gname %in% genes_of_interest2_rna_up[i]), label_rnaUP := as.character(genes_of_interest2_rna_up[i])]
}

for(i in 1:length(genes_of_interest2_rna_down)) {
  rna_DEA[which(rna_DEA$gname %in% genes_of_interest2_rna_down[i]), label_rnaDOWN := as.character(genes_of_interest2_rna_down[i])]
}

for(i in 1:length(genes_label_rna)) {
  rna_DEA[which(rna_DEA$gname %in% genes_label_rna[i]), label4 := as.character(genes_label_rna[i])]
}


rna_DEA[pval<0.001, label3 := gname]
rna_DEA[!is.na(label), ]
rna_DEA[!is.na(label1), ]
rna_DEA[!is.na(label3), ]


# prep protein table
for(i in 1:length(tca_genes)) {
  prot_DEA[which(prot_DEA$gname %in% tca_genes[i]), label := as.character(tca_genes[i])]
}

for(i in 1:length(genes_of_interest)) {
  prot_DEA[which(prot_DEA$gname %in% genes_of_interest[i]), label1 := as.character(genes_of_interest[i])]
}

for(i in 1:length(genes_of_interest2_prot_up)) {
  prot_DEA[which(prot_DEA$gname %in% genes_of_interest2_prot_up[i]), label_protUP := as.character(genes_of_interest2_prot_up[i])]
}

for(i in 1:length(genes_of_interest2_prot_down)) {
  prot_DEA[which(prot_DEA$gname %in% genes_of_interest2_prot_down[i]), label_protDOWN := as.character(genes_of_interest2_prot_down[i])]
}

for(i in 1:length(genes_label)) {
  prot_DEA[which(prot_DEA$gname %in% genes_label[i]), label4 := as.character(genes_label[i])]
}

prot_DEA[pval<0.001, label3 := gname]
prot_DEA[!is.na(label), ]
prot_DEA[!is.na(label1), ]
prot_DEA[!is.na(label3), ]




##################################
# plots volcanos for RNA and protein (limited genes of interest)


rna_FDR <- 
ggplot(rna_DEA, aes(x = -log10(p_theor), y = -log10(pval))) +
  geom_abline(intercept = 0, slope = 1) +
  geom_abline(aes(intercept = 1, slope = 1, color = "FDR<0.1"), linetype = 2) +
  geom_point(color = "lightgrey") +
  geom_point(data = rna_DEA[!is.na(label4), ], color = "black", size = 3) +
  xlab("-log10(p-value) (theoretical)") +
  ylab("-log10(p-value) (empirical)") +
  ggtitle("DEA (PI activity) transcriptomics") +
  geom_text_repel(data = rna_DEA[!is.na(label4), ], aes(label = gname), nudge_x = 0, nudge_y = 0.5, show.legend = FALSE) +
  theme_pubr() +
  theme(plot.title = element_text(size = 12), legend.position = c(0.26, 0.9), legend.title = element_blank(), legend.background = element_rect(fill = alpha('blue', 0)))

prot_FDR <- 
ggplot(prot_DEA, aes(x = -log10(p_theor), y = -log10(pval))) +
  geom_abline(intercept = 0, slope = 1) +
  geom_abline(aes(intercept = 1, slope = 1, color = "FDR<0.1"), linetype = 2) +
  geom_point(color = "lightgrey") +
  geom_point(data = prot_DEA[!is.na(label4), ], color = "black", size = 3) +
  xlab("-log10(p-value) (theoretical)") +
  ylab("-log10(p-value) (empirical)") +
  ggtitle("DEA (PI activity) proteomics") +
  geom_text_repel(data = prot_DEA[!is.na(label4), ], aes(label = gname), nudge_x = 0, nudge_y = 0.5, show.legend = FALSE) +
  theme_pubr() +
  theme(plot.title = element_text(size = 12), legend.position = c(0.26, 0.9), legend.title = element_blank(), legend.background = element_rect(fill = alpha('blue', 0)))




p0 <- 0.01



dea_trans <- 
ggplot(rna_DEA, aes(x = -betas, y = -log10(pval))) +
  geom_hline(yintercept = -log10(p0), linetype = "dashed", alpha = 0.6) +
  geom_vline(xintercept = 0.2, linetype = "dashed", alpha = 0.6) +
  geom_vline(xintercept = -0.2, linetype = "dashed", alpha = 0.6) +
  geom_point(color = "grey", alpha = 0.2) +
  geom_point(data = rna_DEA[!is.na(label4), ], size = 3) +
  geom_text_repel(data = rna_DEA[!is.na(label4), ], aes(label = gname), nudge_x = 0.1, nudge_y = 0.5) +
  xlab("Effect size") +
  ylab("-log10(adjusted p value)") +
  xlim(-0.45, 0.45) +
  ylim(0, 6) +
  scale_color_manual(values = mypal[c(5,2,9)]) +
  theme_pubr() +
  theme(plot.title = element_text(size = 12), legend.position = "none", legend.title = element_blank())


dea_prot <- 
ggplot(prot_DEA, aes(x = -betas, y = -log10(pval))) +
  geom_hline(yintercept = -log10(p0), linetype = "dashed", alpha = 0.6) +
  geom_vline(xintercept = 0.2, linetype = "dashed", alpha = 0.6) +
  geom_vline(xintercept = -0.2, linetype = "dashed", alpha = 0.6) +
  geom_point(color = "grey", alpha = 0.2) +
  geom_point(data = prot_DEA[!is.na(label4), ], size = 3) +
  geom_text_repel(data = prot_DEA[!is.na(label4), ], aes(label = gname), nudge_x = -0.1, nudge_y = 0.5) +
  xlab("Effect size") +
  ylab("-log10(adjusted p value)") +
  coord_cartesian(xlim = c(-0.45, 0.45), ylim = c(0, 6)) + # zoom without dropping the nudged OGDH label
  scale_color_manual(values = mypal[c(5,2,9)]) +
  theme_pubr() +
  theme(plot.title = element_text(size = 12), legend.position = "none", legend.title = element_blank())




dea_plt_main <- 
ggarrange(rna_FDR, dea_trans, ncol = 1) + plot_spacer() + ggarrange(prot_FDR, dea_prot, ncol = 1) +  plot_layout(widths = c(1, 0.15, 1))


ggsave(panel_file("Fig4b", "DEA_qq_volcano"),dea_plt_main, device = "pdf", width = 7, height = 7, bg = "white")


dea_plt_main_rna <- 
rna_FDR+theme(plot.title = element_blank()) + dea_trans + plot_annotation(title = "Differential expression analysis (PI activity) transcriptomics", theme = theme(plot.title = element_text(size = 12)))

dea_plt_main_prot <- 
prot_FDR+theme(plot.title = element_blank()) + dea_prot + plot_annotation(title = "Differential expression analysis (PI activity) proteomics", theme = theme(plot.title = element_text(size = 12)))



# alternative protein plot (different color)

# dea color palette
dea_pal <- c( "#084594","#4292C6")


dea_prot <-
ggplot(prot_DEA, aes(x = -betas, y = -log10(pval))) +
  geom_point(alpha = 0.2) +
  geom_point(data = prot_DEA[gname == "MMUT" | gname == "GLUD1" | gname == "OGDH", ], inherit.aes = FALSE, aes(x = -betas, y = -log10(pval)), color = dea_pal[2], size = 3) +
  geom_text_repel(data = prot_DEA[gname == "MMUT" | gname == "GLUD1" | gname == "OGDH", ], aes(label = gname), color = dea_pal[2], nudge_x = 0, nudge_y = 1) +
  geom_hline(yintercept = -log10(p0), linetype = "dashed", alpha = 0.6) +
  ggtitle("Differential protein expression") +
  xlab("Expression") +
  ylab("-log10(adjusted p value)") +
  theme_pubr() +
  theme(plot.title = element_text(size = 12))






##################################
# plots volcanos for RNA and protein
p0 <- 0.01

dea_plt_rna_p <- 
ggplot(rna_DEA, aes(x = -betas, y = -log(pval), label = label3)) +
  geom_point(alpha = 0.1) +
  geom_text_repel() +
  geom_point(data = rna_DEA[!is.na(label3), ], inherit.aes = FALSE, aes(x = -betas, y = -log(pval), color = mypal[2])) +
  guides(color = FALSE) +
  ggtitle("transcripts_DEA_lowPvals", subtitle = "positive effect size == low OHCblPlus") +
  theme_test()

dea_plt_rna <- 
ggplot(rna_DEA, aes(x = -betas, y = -log(pval), label = label1)) +
  geom_point(alpha = 0.1) +
  geom_hline(yintercept = -log(p0)) +
  geom_text(aes(0 , -log(p0), label = paste("pval=",p0, sep = ""), vjust = -1)) +
  geom_label_repel() +
  geom_point(data = rna_DEA[!is.na(label1), ], inherit.aes = FALSE, aes(x = -betas, y = -log(pval), color = mypal[2])) +
  guides(color = FALSE) +
  ggtitle("transcripts_DEA_interestingGenes", subtitle = "positive effect size == low OHCblPlus") +
  theme_test()


dea_plt_prot_p <- 
ggplot(prot_DEA, aes(x = -betas, y = -log(pval), label = label3)) +
  geom_point(alpha = 0.1) +
  geom_text_repel() +
  geom_point(data = prot_DEA[!is.na(label3), ], inherit.aes = FALSE, aes(x = -betas, y = -log(pval), color = mypal[2])) +
  guides(color = FALSE) +
  ggtitle("prot_DEA_lowPvals", subtitle = "positive effect size == low OHCblPlus") +
  theme_test()

dea_plt_prot <- 
ggplot(prot_DEA, aes(x = -betas, y = -log(pval), label = label1)) +
  geom_point(alpha = 0.1) +
  # geom_hline(yintercept = -log(p0)) +
  # geom_text(aes(0 , -log(p0), label = paste("pval=",p0, sep = ""), vjust = -1)) +
  geom_label_repel() +
  geom_point(data = prot_DEA[!is.na(label1), ], inherit.aes = FALSE, aes(x = -betas, y = -log(pval), color = mypal[2])) +
  guides(color = FALSE) +
  ggtitle("prot_DEA_interestingGenes", subtitle = "positive effect size == low OHCblPlus") +
  theme_test()

volcanos <- ggarrange(dea_plt_prot_p, dea_plt_prot, dea_plt_rna_p, dea_plt_rna)





##################################
# same plots based on clinical severity score instead of OHCblPlus


rna_DEA_css <- fread(interim_file("DEAlmm", "diff_exp_data_rnaseq_wcss_all.txt"))

prot_DEA_css <- fread(interim_file("DEAlmm", "diff_exp_data_prot_wcss_all.txt"))

### POSITIVE beta value --> RNA is up in samples with high pathway activity
### NEGATIVE beta value --> RNA is down in samples with high pathway activity
### samples with low pathway activity are mostly MMUT deficient samples
### betas and pval according to DL's fast_lmm model


# create gene lists of interest
tca_genes_dt <- fread(resource_file("gene_sets", "tca_geneset_manual_wHGNC.csv"), header = TRUE)
tca_genes <- tca_genes_dt$hgnc_symbol
genes_of_interest <- c("MMUT", "OGDH", "GLUD1", "GLUD2", "PDK4", "DLD", "GOT1", "GOT2", "DLST")

# prep RNA table
for(i in 1:length(tca_genes)) {
  rna_DEA_css[which(rna_DEA_css$gname %in% tca_genes[i]), label := as.character(tca_genes[i])]
}

for(i in 1:length(genes_of_interest)) {
  rna_DEA_css[which(rna_DEA_css$gname %in% genes_of_interest[i]), label1 := as.character(genes_of_interest[i])]
}

rna_DEA_css[pval<0.001, label3 := gname]
rna_DEA_css[!is.na(label), ]
rna_DEA_css[!is.na(label1), ]
rna_DEA_css[!is.na(label3), ]


# prep protein table
for(i in 1:length(tca_genes)) {
  prot_DEA_css[which(prot_DEA_css$gname %in% tca_genes[i]), label := as.character(tca_genes[i])]
}

for(i in 1:length(genes_of_interest)) {
  prot_DEA_css[which(prot_DEA_css$gname %in% genes_of_interest[i]), label1 := as.character(genes_of_interest[i])]
}

prot_DEA_css[pval<0.005, label3 := gname]
prot_DEA_css[!is.na(label), ]
prot_DEA_css[!is.na(label1), ]
prot_DEA_css[!is.na(label3), ]


# plots volcanos for RNA and protein
p0 <- 0.01

dea_plt_rna_p <- 
ggplot(rna_DEA_css, aes(x = betas, y = -log(pval), label = label3)) +
  geom_point(alpha = 0.1) +
  geom_text_repel() +
  geom_point(data = rna_DEA_css[!is.na(label3), ], inherit.aes = FALSE, aes(x = betas, y = -log(pval), color = mypal[2])) +
  guides(color = FALSE) +
  ggtitle("RNA_DEA_lowPvals_cnCSS", subtitle = "positive effect size == high CSS") +
  theme_test()

dea_plt_rna <- 
ggplot(rna_DEA_css, aes(x = betas, y = -log(pval), label = label1)) +
  geom_point(alpha = 0.1) +
  geom_hline(yintercept = -log(p0)) +
  geom_text(aes(0 , -log(p0), label = paste("pval=",p0, sep = ""), vjust = -1)) +
  geom_label_repel() +
  geom_point(data = rna_DEA_css[!is.na(label1), ], inherit.aes = FALSE, aes(x = betas, y = -log(pval), color = mypal[2])) +
  guides(color = FALSE) +
  ggtitle("RNA_DEA_interestingGenes_cnCSS", subtitle = "positive effect size == high CSS") +
  theme_test()


dea_plt_prot_p <- 
ggplot(prot_DEA_css, aes(x = betas, y = -log(pval), label = label3)) +
  geom_point(alpha = 0.1) +
  geom_text_repel() +
  geom_point(data = prot_DEA_css[!is.na(label3), ], inherit.aes = FALSE, aes(x = betas, y = -log(pval), color = mypal[2])) +
  guides(color = FALSE) +
  ggtitle("prot_DEA_lowPvals_cnCSS", subtitle = "positive effect size == high CSS") +
  theme_test()

dea_plt_prot <- 
ggplot(prot_DEA_css, aes(x = betas, y = -log(pval), label = label1)) +
  geom_point(alpha = 0.1) +
  geom_hline(yintercept = -log(p0)) +
  # geom_text(aes(0 , -log(p0), label = paste("pval=",p0, sep = ""), vjust = -1)) +
  geom_label_repel() +
  geom_point(data = prot_DEA_css[!is.na(label1), ], inherit.aes = FALSE, aes(x = betas, y = -log(pval), color = mypal[2])) +
  guides(color = FALSE) +
  ggtitle("prot_DEA_interestingGenes_cnCSS", subtitle = "positive effect size == high CSS") +
  theme_test()

volcanos <- ggarrange(dea_plt_prot_p, dea_plt_prot, dea_plt_rna_p, dea_plt_rna)




})

########################################################################
## Fig3d: GSEA on DEA effect sizes
########################################################################
local({



# libraries
library(fgsea)
library(data.table)
library(tidyverse)
library(pheatmap)
library(qusage)
library(ggsci)
library(ggpubr)
library(viridis)


# create figures path



##################################################
# protein analysis


dea_prot <- fread(interim_file("DEAlmm", "diff_exp_data_prot_pathwayact_all.txt"))


# dea_prot <- dea_prot[pval < 0.05, ]
setorder(dea_prot, -betas)
dea_prot[, order := 1:nrow(dea_prot)]

generanks_plt <- 
ggplot(dea_prot, aes(x = order, y = betas)) +
	geom_bar(stat = "identity") +
	xlab("gene rank") +
	ggtitle("Genes ordered according to effect size (lmm DEA)") +
	theme_test()


# pathways downloaded from http://www.gsea-msigdb.org/gsea/msigdb/index.jsp "MSigDB Collections", 28 Dec 2020
ranks <- dea_prot$betas
names(ranks) <- dea_prot$gname
pathways1 <- read.gmt(data_file("msigdb_h"))
set.seed(42)
fgseaRes1 <- fgsea(pathways = pathways1, 
                  stats    = ranks,
                  eps      = 0.0,
                  minSize  = 15,
                  maxSize  = 500)
head(fgseaRes1[order(pval), ], 10)
enrich_oxphos_plt <- plotEnrichment(pathways1[["HALLMARK_OXIDATIVE_PHOSPHORYLATION"]], ranks) + labs(title="HALLMARK_OXIDATIVE_PHOSPHORYLATION")

pathways2 <- read.gmt(data_file("msigdb_kegg"))
set.seed(42)
fgseaRes2 <- fgsea(pathways = pathways2, 
                  stats    = ranks,
                  eps      = 0.0,
                  minSize  = 15,
                  maxSize  = 500)
head(fgseaRes2[order(pval), ], 20)

pathways3 <- read.gmt(data_file("msigdb_c2"))
set.seed(42)
fgseaRes3 <- fgsea(pathways = pathways3, 
                  stats    = ranks,
                  eps      = 0.0,
                  minSize  = 15,
                  maxSize  = 500)
head(fgseaRes3[order(pval), ], 20)

setorder(fgseaRes1, -NES)
fgseaRes1$pathway <- factor(fgseaRes1$pathway, levels = fgseaRes1$pathway)

hallmarkpathways_plt <- 
ggplot(head(fgseaRes1[order(pval), ], 15), aes(x = NES, y = pathway, color = pval, size = size)) +
	geom_point() +
	geom_segment(aes(x = 0, xend = NES, y = pathway, yend = pathway), size = .5) +
	xlab("normalized enrichment score") +
	ggtitle("GSEA_prot_hallmrks") +
	theme_bw()


setorder(fgseaRes2, -NES)
fgseaRes2$pathway <- factor(fgseaRes2$pathway, levels = fgseaRes2$pathway)

keggpathways_plt <- 
ggplot(head(fgseaRes2[order(pval), ], 15), aes(x = NES, y = pathway, color = pval, size = size)) +
	geom_point() +
	geom_segment(aes(x = 0, xend = NES, y = pathway, yend = pathway), size = .5) +
	xlab("normalized enrichment score") +
	ggtitle("GSEA_prot_KEGG") +
	theme_bw()


gsea_prot_plt <- ggarrange(generanks_plt, enrich_oxphos_plt, hallmarkpathways_plt, keggpathways_plt, heights = c(1,2))




# alternative polished plot (GESA on DEA results with pathway activity on all samples)

gsea_select <- head(fgseaRes1[order(pval), ], 8)
new_pathway_names <- c("Oxidative phosphorylation", "Hypoxia","E2F targets", "G2M checkpoint", "Inflammatory response", "Peroxisome", "Cholesterol homeostasis", "MYC targets")
data.table(gsea_select$pathway, new_pathway_names) # be careful here and doulbe check if manual names are correctly assigned
gsea_select[, pathway2 := new_pathway_names]
setorder(gsea_select, -NES)
gsea_select$pathway2 <- factor(gsea_select$pathway2, levels = gsea_select$pathway2)

gsea_PIact <- 
ggplot(gsea_select[order(pval), ], aes(x = NES, y = pathway2, color = pval, size = size)) +
	geom_point() +
	geom_segment(aes(x = 0, xend = NES, y = pathway2, yend = pathway2), size = .5) +
	xlab("Normalized enrichment score") +
	ylab("Gene set") +
	ggtitle("GSEA proteomics (PI activity)") +
	scale_color_viridis(name = "p value", option = "E") +
	guides(color = guide_colorbar(order = 1, barwidth = 15, barheight = 0.5), size = guide_legend(order = 0)) +
	theme_pubr() +
	theme(plot.title = element_text(size = 12), legend.position = "bottom")






# alternative polished plot and analysis (GESA on DEA results with clinical score on all samples)

dea_protCSS <- fread(interim_file("DEAlmm", "diff_exp_data_prot_wcss_all.txt"))


# dea_protCSS <- dea_protCSS[pval < 0.05, ]
setorder(dea_protCSS, -betas)
dea_protCSS[, order := 1:nrow(dea_protCSS)]

generanks_plt <- 
ggplot(dea_protCSS, aes(x = order, y = betas)) +
	geom_bar(stat = "identity") +
	xlab("gene rank") +
	ggtitle("Genes ordered according to effect size (lmm DEA)") +
	theme_test()


# pathways downloaded from http://www.gsea-msigdb.org/gsea/msigdb/index.jsp "MSigDB Collections", 28 Dec 2020
ranks <- dea_protCSS$betas
names(ranks) <- dea_protCSS$gname
pathways2 <- read.gmt(data_file("msigdb_kegg"))
set.seed(42)
fgseaRes2CSS <- fgsea(pathways = pathways2, 
                  stats    = ranks,
                  eps      = 0.0,
                  minSize  = 15,
                  maxSize  = 500)
head(fgseaRes2CSS[order(pval), ], 20)


gsea_select2 <- head(fgseaRes2CSS[order(pval), ], 8)
new_pathway_names2 <- c("Glycolysis/Gluconeogeneiss", "Fructose/Mannose","TCA cycle","Ubiquitin mediated proteolysis", "Arginine/Proline", "Oxidative phosphorylation", "Galactose metabolism", "Parkinsons disease")
data.table(gsea_select2$pathway, new_pathway_names2) # be careful here and doulbe check if manual names are correctly assigned
gsea_select2[, pathway2 := new_pathway_names2]
setorder(gsea_select2, -NES)
gsea_select2$pathway2 <- factor(gsea_select2$pathway2, levels = gsea_select2$pathway2)


gsea_CSS <- 
ggplot(gsea_select2[order(pval), ], aes(x = NES, y = pathway2, color = pval, size = size)) +
	geom_point() +
	geom_segment(aes(x = 0, xend = NES, y = pathway2, yend = pathway2), size = .5) +
	xlab("Normalized enrichment score") +
	ylab("Gene set") +
	ggtitle("GSEA proteomics (clinical score)") +
	scale_color_viridis(name = "p value", option = "E") +
	guides(color = guide_colorbar(order = 1), size = guide_legend(order = 0)) +
	theme_pubr() +
	theme(plot.title = element_text(size = 12), legend.position = "right")








##################################################
# transcript analysis

dea_rna <- fread(interim_file("DEAlmm", "diff_exp_data_rnaseq_pathwayact_all.txt"))
dea_rna <- dea_rna[!duplicated(gname), ]



# dea_rna <- dea_rna[pval < 0.05, ]
setorder(dea_rna, -betas)
dea_rna[, order := 1:nrow(dea_rna)]

generanks_plt <- 
ggplot(dea_rna, aes(x = order, y = betas)) +
	geom_bar(stat = "identity") +
	xlab("gene rank") +
	ggtitle("Genes ordered according to effect size (lmm DEA)") +
	theme_test()


# pathways downloaded from http://www.gsea-msigdb.org/gsea/msigdb/index.jsp "MSigDB Collections", 28 Dec 2020
ranks <- dea_rna$betas
names(ranks) <- dea_rna$gname
pathways1 <- read.gmt(data_file("msigdb_h"))
set.seed(42)
fgseaRes1RNA <- fgsea(pathways = pathways1, 
                  stats    = ranks,
                  eps      = 0.0,
                  minSize  = 15,
                  maxSize  = 500)
head(fgseaRes1RNA[order(pval), ], 30)
enrich_oxphos_plt <- plotEnrichment(pathways1[["HALLMARK_OXIDATIVE_PHOSPHORYLATION"]], ranks) + labs(title="HALLMARK_OXIDATIVE_PHOSPHORYLATION")

pathways2 <- read.gmt(data_file("msigdb_kegg"))
set.seed(42)
fgseaRes2 <- fgsea(pathways = pathways2, 
                  stats    = ranks,
                  eps      = 0.0,
                  minSize  = 15,
                  maxSize  = 500)
head(fgseaRes2[order(pval), ], 20)

pathways3 <- read.gmt(data_file("msigdb_gomf"))
set.seed(42)
fgseaRes3 <- fgsea(pathways = pathways3, 
                  stats    = ranks,
                  eps      = 0.0,
                  minSize  = 15,
                  maxSize  = 500)
head(fgseaRes3[order(pval), ], 20)

setorder(fgseaRes1RNA, -NES)
fgseaRes1RNA$pathway <- factor(fgseaRes1RNA$pathway, levels = fgseaRes1RNA$pathway)

hallmarkpathways_plt <- 
ggplot(head(fgseaRes1RNA[order(pval), ], 15), aes(x = NES, y = pathway, color = pval, size = size)) +
	geom_point() +
	geom_segment(aes(x = 0, xend = NES, y = pathway, yend = pathway), size = .5) +
	xlab("normalized enrichment score") +
	ggtitle("GSEA_rna_hallmrks") +
	theme_bw()


setorder(fgseaRes2, -NES)
fgseaRes2$pathway <- factor(fgseaRes2$pathway, levels = fgseaRes2$pathway)

keggpathways_plt <- 
ggplot(head(fgseaRes2[order(pval), ], 15), aes(x = NES, y = pathway, color = pval, size = size)) +
	geom_point() +
	geom_segment(aes(x = 0, xend = NES, y = pathway, yend = pathway), size = .5) +
	xlab("normalized enrichment score") +
	ggtitle("GSEA_rna_KEGG") +
	theme_bw()


setorder(fgseaRes3, -NES)
fgseaRes3$pathway <- factor(fgseaRes3$pathway, levels = fgseaRes3$pathway)

ggplot(head(fgseaRes3[order(pval), ], 15), aes(x = NES, y = pathway, color = pval, size = size)) +
	geom_point() +
	geom_segment(aes(x = 0, xend = NES, y = pathway, yend = pathway), size = .5) +
	xlab("normalized enrichment score") +
	ggtitle("GSEA_rna_KEGG") +
	theme_bw()


gsea_rna_plt <- ggarrange(generanks_plt, enrich_oxphos_plt, hallmarkpathways_plt, keggpathways_plt, heights = c(1,2))




# alternative polished plot (GESA on DEA results with pathway activity on all samples)

gsea_select3 <- head(fgseaRes1RNA[order(pval), ], 8)
new_pathway_names3 <- c("TNFalpha signalling via NFKB", "Epithelial mesenchymal transition", "Interferon gamma response", "E2F targets", "Hypoxia", "Myogenesis", "MYC targets", "Inflammatory response")
data.table(gsea_select3$pathway, new_pathway_names3) # be careful here and doulbe check if manual names are correctly assigned
gsea_select3[, pathway2 := new_pathway_names3]
setorder(gsea_select3, -NES)
gsea_select3$pathway2 <- factor(gsea_select3$pathway2, levels = gsea_select3$pathway2)

gsea_PIactRNA <- 
ggplot(gsea_select3[order(pval), ], aes(x = NES, y = pathway2, color = pval, size = size)) +
	geom_point() +
	geom_segment(aes(x = 0, xend = NES, y = pathway2, yend = pathway2), size = .5) +
	xlab("Normalized enrichment score") +
	ylab("Gene set") +
	ggtitle("GSEA transcriptomics (PI activity)") +
	guides(color = guide_colorbar(order = 1, barwidth = 15, barheight = 1), size = guide_legend(order = 0)) +
	scale_color_viridis(name = "p value", option = "E") +
	theme_pubr() +
	theme(plot.title = element_text(size = 12), legend.position = "bottom")






# alternative polished plot and analysis (GESA on DEA results with clinical score on all samples)

dea_rnaCSS <- fread(interim_file("DEAlmm", "diff_exp_data_rnaseq_wcss_all.txt"))
dea_rnaCSS <- dea_rnaCSS[!duplicated(gname), ]

# dea_rnaCSS <- dea_rnaCSS[pval < 0.05, ]
setorder(dea_rnaCSS, -betas)
dea_rnaCSS[, order := 1:nrow(dea_rnaCSS)]

generanks_plt <- 
ggplot(dea_rnaCSS, aes(x = order, y = betas)) +
	geom_bar(stat = "identity") +
	xlab("gene rank") +
	ggtitle("Genes ordered according to effect size (lmm DEA)") +
	theme_test()


# pathways downloaded from http://www.gsea-msigdb.org/gsea/msigdb/index.jsp "MSigDB Collections", 28 Dec 2020
ranks <- dea_rnaCSS$betas
names(ranks) <- dea_rnaCSS$gname
pathways2 <- read.gmt(data_file("msigdb_kegg"))
set.seed(42)
fgseaRes2CSSRNA <- fgsea(pathways = pathways2, 
                  stats    = ranks,
                  eps      = 0.0,
                  minSize  = 15,
                  maxSize  = 500)
head(fgseaRes2CSSRNA[order(pval), ], 20)


gsea_select4 <- head(fgseaRes2CSSRNA[order(pval), ], 8)
new_pathway_names4 <- c("Fructose/Mannose", "Biosynthesis unsaturated FA","TCA cycle","Cytokine recepter interaction","Glycolysis/Gluconeogeneiss", "BCAA degradation", "Steroid biosynthesis","Starch/Sucrose")
data.table(gsea_select4$pathway, new_pathway_names4) # be careful here and doulbe check if manual names are correctly assigned
gsea_select4[, pathway2 := new_pathway_names4]
setorder(gsea_select4, -NES)
gsea_select4$pathway2 <- factor(gsea_select4$pathway2, levels = gsea_select4$pathway2)


gsea_CSS_RNA <- 
ggplot(gsea_select4[order(pval), ], aes(x = NES, y = pathway2, color = pval, size = size)) +
	geom_point() +
	geom_segment(aes(x = 0, xend = NES, y = pathway2, yend = pathway2), size = .5) +
	xlab("Normalized enrichment score") +
	ylab("Gene set") +
	ggtitle("GSEA transcriptomics (clinical score)") +
	scale_color_viridis(name = "p value", option = "E") +
	guides(color = guide_colorbar(order = 1), size = guide_legend(order = 0)) +
	theme_pubr() +
	theme(plot.title = element_text(size = 12), legend.position = "right")







gsea_combo_tbl <- rbind(gsea_select[, test := "Proteomics (PI activity)"], gsea_select2[, test := "Proteomics (clinical score)"], gsea_select3[, test := "Transcriptomics (PI activity)"], gsea_select4[, test := "Transcriptomics (clinical score)"])
colnames(gsea_combo_tbl)
setorder(gsea_combo_tbl, -NES)
gsea_combo_tbl$pathway2 <- factor(gsea_combo_tbl$pathway2, levels = unique(gsea_combo_tbl$pathway2), ordered=TRUE)


gsea_combinedProtRNA <- 
ggplot(gsea_combo_tbl, aes(x = NES, y = pathway2, color = pval, size = size)) +
	geom_point() +
	geom_segment(aes(x = 0, xend = NES, y = pathway2, yend = pathway2), size = .5) +
	facet_wrap(.~test, scales = "free") +
	xlab("Normalized enrichment score") +
	ylab("Gene set") +
	ggtitle("Gene set enrichment analysis") +
	scale_color_viridis(name = "p value", option = "E") +
	guides(color = guide_colorbar(order = 1), size = guide_legend(order = 0)) +
	theme_pubr() +
	theme(plot.title = element_text(size = 12), legend.position = "right", strip.background = element_rect(fill="white"), axis.text.y = element_text(size = 10))


ggsave(panel_file("Fig3d", "GSEA_DEA_effect_sizes"), gsea_combinedProtRNA, device = "pdf", width = 10, height = 5)



gsea_Protcombo_tbl <- rbind(gsea_select[, test := "Proteomics (PI activity)"], gsea_select2[, test := "Proteomics (clinical score)"])
colnames(gsea_Protcombo_tbl)
setorder(gsea_Protcombo_tbl, -NES)
gsea_Protcombo_tbl$pathway2 <- factor(gsea_Protcombo_tbl$pathway2, levels = unique(gsea_Protcombo_tbl$pathway2), ordered=TRUE)


gsea_combinedProt <- 
ggplot(gsea_Protcombo_tbl, aes(x = NES, y = pathway2, color = pval, size = size)) +
	geom_point() +
	geom_segment(aes(x = 0, xend = NES, y = pathway2, yend = pathway2), size = .5) +
	facet_wrap(.~test, scales = "free", nrow = 2) +
	xlab("Normalized enrichment score") +
	ylab("Gene set") +
	ggtitle("Gene set enrichment analysis") +
	scale_color_viridis(name = "p value", option = "E") +
	guides(color = guide_colorbar(order = 1), size = guide_legend(order = 0)) +
	theme_pubr() +
	theme(plot.title = element_text(size = 12), legend.position = "right", strip.background = element_rect(fill="white"), axis.text.y = element_text(size = 10))
















})

########################################################################
## Supp4: mitochondrial localization of DEA hits
########################################################################
local({

##################################################################################################################
# Check and compare % of mito. localization in genes above threshold (p<0.01 or 0.05 & ES>|0.2|) and in all genes of DEA #
##################################################################################################################


# required libraries
require(tidyverse)
library(magrittr)
library(rvest)
library(caroline)
require(data.table)
require(ggsci)
require(ggpubr)
require(viridis)


##################################
# create paths


hmitocarta = interim_file("mitocarta_highconfidence.csv")
hmitocarta_tbl = fread(hmitocarta, header = T)

allmitocarta = interim_file("mitocarta_all.csv")
allmitocarta_tbl = fread(allmitocarta, header = T)

##################################
# import DEA lmm output files

# rna_DEA1 <- fread(interim_file("DEA", "diff_exp_rnaseq_pathwayact_all_annotout.txt"))
rna_DEA <- fread(interim_file("DEAlmm", "diff_exp_data_rnaseq_pathwayact_all.txt"))
rna_DEA_cond <- fread(interim_file("DEA", "diff_exp_rnaseq_pathwayact_conditional_annotout.txt"))

# prot_DEA1 <- fread(interim_file("DEA", "diff_exp_prot_pathwayact_all_annotout.txt"))
prot_DEA <- fread(interim_file("DEAlmm", "diff_exp_data_prot_pathwayact_all.txt"))
prot_DEA_cond <- fread(interim_file("DEA", "diff_exp_prot_pathwayact_conditional_annotout.txt"))

### POSITIVE beta value --> RNA is up in samples with high pathway activity
### NEGATIVE beta value --> RNA is down in samples with high pathway activity
### samples with low pathway activity are mostly MMUT deficient samples
### betas and pval according to DL's fast_lmm model


# create gene lists of interest
TCA <- resource_file("gene_sets", "masterTCA_keggPlusmanual_circos.csv") #with master_TCA file generated by script
tca_tbl <- fread(TCA, header = TRUE)[,ENSG]
tca_tbl <- as.data.table(tca_tbl)
colnames(tca_tbl) <- "ENSG"
hgnc_r <- fread(resource_file("gene_sets", "ENSG_HGNC_list_r.csv"))
setnames(hgnc_r, c("ENSG", "HGNC"))
tca_genes_tbl <- inner_join(tca_tbl, hgnc_r, by="ENSG")
tcagenes_new <- tca_genes_tbl$HGNC

tca_genes_dt <- fread(resource_file("gene_sets", "tca_geneset_manual_wHGNC.csv"), header = TRUE)
tca_genes <- tca_genes_dt$hgnc_symbol
# genes_of_interest <- c("MMUT", "OGDH", "GLUD1", "GLUD2", "PDK4", "GOT2", "SUCLA2", "DLD", "GOT1","DLST", "CS")
genes_of_interest_rna <- c("MMUT", "PDK4",  "SUCLA2")
genes_of_interest_prot <- c("MMUT", "OGDH", "GLUD1", "SUCLA2")

# genes_of_interest <- c("MMUT", "PDK4", "SUCLA2") # "DLD", "GOT1","DLST", "CS",

# prep RNA table
for(i in 1:length(tcagenes_new)) {
  rna_DEA[which(rna_DEA$gname %in% tcagenes_new[i]), label := as.character(tcagenes_new[i])]
}

for(i in 1:length(genes_of_interest_rna)) {
  rna_DEA[which(rna_DEA$gname %in% genes_of_interest_rna[i]), label1 := as.character(genes_of_interest_rna[i])]
}

rna_DEA[pval<0.01, label3 := gname]
rna_DEA[!is.na(label), ]
rna_DEA[!is.na(label1), ]
rna_DEA[!is.na(label3), ]


# prep protein table
for(i in 1:length(tcagenes_new)) {
  prot_DEA[which(prot_DEA$gname %in% tcagenes_new[i]), label := as.character(tcagenes_new[i])]
}

for(i in 1:length(genes_of_interest_prot)) {
  prot_DEA[which(prot_DEA$gname %in% genes_of_interest_prot[i]), label1 := as.character(genes_of_interest_prot[i])]
}

prot_DEA[pval<0.01, label3 := gname]
prot_DEA[!is.na(label), ]
prot_DEA[!is.na(label1), ]
prot_DEA[!is.na(label3), ]

#load Uniprot identifiers
wtbl <- setnames(fread(resource_file("uniprot", "uniprot_2021_reviewed_entry_gene_names.tsv")), "Gene names", "Gene.names")

#join relevant information from DEA and uniprot idenfier in master table
#PROTEIN
prot_tbl <- prot_DEA[,c(6,7,8,12)]
joined_prot<- wtbl %>% 
  filter(Status == "reviewed") %>%
  mutate(gname = str_extract(`Gene.names`, "[:graph:]+")) %>%
  select(Entry, gname) %>%
  right_join(prot_tbl)

hmitocarta_tbl<-as.data.frame(hmitocarta_tbl)
allmitocarta_tbl<-as.data.frame(allmitocarta_tbl)
# as an index to A$C
# A$C[A$C %in% B$C]

#for all genes in prot_dea
shared<-hmitocarta_tbl$UniProt[hmitocarta_tbl$UniProt %in% joined_prot$Entry] #563 entries of total 4395 -> 12.81%
sharedall <- allmitocarta_tbl$UniProt[allmitocarta_tbl$UniProt %in% joined_prot$Entry] #4302 entries of 4395 -> 97.88%

#for all genes with p<0.01 & ES>|0.2|
prot_dea_sig <- as.data.table(joined_prot)

prot_dea_sig[, mito := "Other"]
prot_dea_sig[which(prot_dea_sig$Entry %in% hmitocarta_tbl$UniProt), mito := "Mitochondrial"]
prot_dea_sig$mito <- factor(prot_dea_sig$mito)
summary(prot_dea_sig$mito)
prot_dea_sig[, status := NA_character_]

# ≤

pval_cutoff <- 0.01
prot_dea_sig[!is.na(pval) & !is.na(betas) & pval <= pval_cutoff & abs(betas) > 0.2, status := "p<0.01, ES>|0.2|"]
prot_dea_sig[!is.na(pval) & !is.na(betas) & pval > pval_cutoff & abs(betas) < 0.2, status := "Not sign."]
prot_dea_sig[!is.na(pval) & !is.na(betas) & pval <= pval_cutoff & abs(betas) < 0.2, status := "p<0.01"]
prot_dea_sig[!is.na(pval) & !is.na(betas) & pval > pval_cutoff & abs(betas) > 0.2, status := "ES>|0.2|"]
prot_dea_sig$status <- factor(prot_dea_sig$status, levels = c("Not sign.", "p<0.01", "ES>|0.2|", "p<0.01, ES>|0.2|"))
summary(prot_dea_sig$status)




ggplot(prot_dea_sig, aes(x = status, fill = mito)) +
  geom_bar(position = "fill", alpha = 0.6) +
  labs(fill = "Protein\nlocation") +
  ylab("Proportion") +
  ggtitle("Proteomics DEA outcome") +
  scale_fill_jco() +
  theme_pubr() +
  rotate_x_text(angle = 45) +
  guides(fill = guide_legend(nrow = 2)) +
  theme(plot.title = element_text(size =12), legend.position = "bottom", axis.title.x = element_blank())




ggplot(prot_dea_sig, aes(x = status, fill = mito)) +
  geom_bar(position = "fill", alpha = 0.6) +
  labs(fill = "Protein location") +
  ylab("Proportion") +
  ggtitle("Proteomics DEA outcome") +
  scale_fill_jco() +
  coord_flip() +
  theme_pubr() +
  rotate_x_text(angle = 0) +
  guides(fill = guide_legend(nrow = 2)) +
  theme(plot.title = element_text(size =12), legend.position = "right", axis.title.y = element_blank(), axis.ticks.y = element_blank())

ggsave(panel_file("Supp4", "DEA_mitochondrial_localization"), device = "pdf", width = 6, height = 3, bg = "white")


})
