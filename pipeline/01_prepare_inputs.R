# Prepare the shared analysis inputs from the published files.
#
# Outputs (output/intermediate/):
#   prot_mat.RData        proteomics matrix (Ensembl gene x sample), 4,406 x 230
#   rnafiltered_mat.RData RNA-seq RPKM matrix, protein-coding genes expressed in >= half of samples, 14,749 x 221
#   protein_coding.bed    GENCODE protein-coding gene coordinates and names
#   phenotypes.tsv        cohort phenotype / biochemistry table (MOESM4) with an mma_id column
#   mitocarta_*.csv       MitoCarta3.0 inventory sheets
#
# The two omics matrices are identical to the ones built originally from the raw protein report
# and the gene RPKM file (formerly prepare_exp_mats.R); MOESM3 contains exactly these data.

source(file.path("R", "setup.R"))
suppressPackageStartupMessages(library(readxl))

##################################################
## proteomics: protein entry names -> Ensembl gene IDs
##################################################
# UniProt mapping pinned to the release used in 2020 (resources/uniprot); the current UniProt
# release maps a different set of proteins.
prot_tbl0 <- as.data.table(read_excel(data_file("moesm3"), sheet = "Source Data proteomics"))
idmap <- fread(resource_file("uniprot", "uniprot_2020_entryname_to_ensembl.tsv"))

prot_tbl0_subset <- prot_tbl0[is.element(PG.ProteinNames, idmap$entry_name), ]
ordered_idmap <- idmap[match(prot_tbl0_subset$PG.ProteinNames, idmap$entry_name), ]
stopifnot(all(ordered_idmap$entry_name == prot_tbl0_subset$PG.ProteinNames))

prot_mat0 <- as.matrix(prot_tbl0_subset[, 5:ncol(prot_tbl0_subset), with = FALSE])
rownames(prot_mat0) <- ordered_idmap$ensembl_gene
colnames(prot_mat0) <- sub(".*MMA_?(\\d+).*", "MMA\\1", colnames(prot_mat0))
prot_mat <- prot_mat0[, !duplicated(colnames(prot_mat0))]
save(prot_mat, file = interim_file("prot_mat.RData"))

##################################################
## RNA-seq: filtered RPKM matrix
##################################################
rna_tbl <- as.data.table(read_excel(data_file("moesm3"), sheet = "Source Data transcriptomics"))
rnafiltered_mat <- as.matrix(rna_tbl[, -1, with = FALSE])
rownames(rnafiltered_mat) <- rna_tbl[[1]]
save(rnafiltered_mat, file = interim_file("rnafiltered_mat.RData"))

##################################################
## protein-coding gene annotation (GENCODE v31lift37)
##################################################
ww2 <- fread(cmd = paste("gunzip -cf", shQuote(data_file("gencode")), '| grep "\tgene\t" | grep "protein_coding"'), header = FALSE)
myids <- ww2[, sub("ID=", "", sub(";.+", "", V9))]
genenames <- ww2[, sub(".*gene_name=(.+?);.+", "\\1", V9)]
myids2 <- sub("\\..+", "", myids)
stopifnot(all(rownames(rnafiltered_mat) %in% myids2))
ww3 <- ww2[, list(chr = V1, start = V4, end = V5, strand = V7, origin = V2, ensembl = myids2, gname = genenames)]
write.table(ww3, file = interim_file("protein_coding.bed"), row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)

##################################################
## phenotypes (MOESM4)
##################################################
pheno <- as.data.table(read_excel(data_file("moesm4"), na = c("", "NA")))
setnames(pheno, 1, "mma_id")
fwrite(pheno, interim_file("phenotypes.tsv"), sep = "\t")

##################################################
## MitoCarta3.0
##################################################
for (s in list(c("A Human MitoCarta3.0", "mitocarta_highconfidence.csv"),
               c("B Human All Genes", "mitocarta_all.csv"))) {
  mc <- as.data.table(read_excel(data_file("mitocarta"), sheet = s[1], guess_max = 25000))
  fwrite(mc, interim_file(s[2]))
}

message("Prepared: prot_mat ", paste(dim(prot_mat), collapse = " x "),
        ", rnafiltered_mat ", paste(dim(rnafiltered_mat), collapse = " x "),
        ", phenotypes ", paste(dim(pheno), collapse = " x "))
