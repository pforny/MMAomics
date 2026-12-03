# Global structure of the transcriptomics and proteomics data.
#
# Panels:
#   Fig3c     linear discriminant analysis of transcripts, MMUT-deficient vs control
#   Supp2b    principal component analysis of transcriptomics and proteomics
#   Supp2c    sample-sample correlation of DESeq2 variance-stabilised data (transcriptomics, proteomics)

source(file.path("R", "setup.R"))

########################################################################
## Fig3c: linear discriminant analysis
########################################################################
local({

#LDA of MMUT vs CTRL, including density plots
###############################################################


library(data.table)
library(dplyr)
library(tidyverse)
library(corrplot)
library(ggpubr)
library(ggplot2)
library(corrplot)
library(pheatmap)
library(tibble)
library(caret)
library(clipr)
library(ggrepel)
library(ggsci)
library(patchwork)
# LDA
library(MASS)



mypal = c(pal_aaas("default", alpha = 1)(7))





################
# import data
################
TCA <- resource_file("gene_sets", "masterTCA_keggPlusmanual_circos.csv") #

tca_tbl <- fread(TCA, header = TRUE)[,ENSG]

hgnc_r <- fread(resource_file("gene_sets", "ENSG_HGNC_list_r.csv"))
setnames(hgnc_r, c("ENSG", "HGNC"))
hgnc_p <- fread(resource_file("gene_sets", "ENSG_HGNC_list_p.csv"))
setnames(hgnc_p, c("ENSG", "HGNC"))

# load transcriptomics and protein data
load(interim_file("rnafiltered_mat.RData"))
load(interim_file("prot_mat.RData"))



###############################################################
###############################################################
##### prep protein and transcriptome table

prot_exp <- data.table(ENSG = row.names(prot_mat), prot_mat)
summary(unique(prot_exp$ENSG) == prot_exp$ENSG)
prot_exp <- prot_exp %>% distinct(ENSG, .keep_all = TRUE)
prot_exp_samples <- prot_exp[, -"ENSG"]
prot_exp_prots <- t(prot_exp_samples)

rna_exp <- data.table(ENSG = row.names(rnafiltered_mat), rnafiltered_mat)
summary(unique(rna_exp$ENSG) == rna_exp$ENSG)
rna_exp_samples <- rna_exp[, -"ENSG"]
rna_exp_rnas <- t(rna_exp_samples)


##### merge protein and rna, CAVE: only for common genes and samples
rna_exp_common_genes <- rna_exp[which(rna_exp[, ENSG] %in% prot_exp[, ENSG]), ]
kept_samples_prot <- (which(colnames(prot_exp)[-1] %in% colnames(rna_exp)[-1])+1)
prot_exp_common_genes <- prot_exp[, ..kept_samples_prot]
prot_exp_common_genes[, ENSG := prot_exp[, ENSG]]

rna_exp_common_genes_MMUT <-rna_exp_common_genes[,1:144]
rna_exp_common_genes_rest <-rna_exp_common_genes[, c(1,145:222)]

prot_exp_common_genes<- prot_exp_common_genes %>% relocate(ENSG)
prot_exp_common_genes_MMUT <- prot_exp_common_genes[, 1:144]
prot_exp_common_genes_rest <- prot_exp_common_genes[, c(1,145:222)]

# prot_exp_common_genes_rest$ENSG <- prot_exp_common_genes$ENSG
# rna_exp_common_genes_rest$ENSG <- rna_exp_common_genes$ENSG

merged_rna_prot_MMUT <- merge(rna_exp_common_genes_MMUT, prot_exp_common_genes_MMUT,  by = "ENSG") # only genes shared in both
# column 1 -> ENSG
# columns 2:144 -> rna data (noted with .x in name)
# columns 145:287 -> protein data (noted with .y in name)

merged_rna_prot_rest <- merge(rna_exp_common_genes_rest, prot_exp_common_genes_rest, by ="ENSG")
# column 1 -> ENSG
# columns 2:79 -> rna
# columns 80:157 -> protein

# rna exp ALL GENES separated
rna_expression_MMUT <-rna_exp[, 1:144]
rna_expression_REST <-rna_exp[, c(1,145:222)]

# protein exp ALL GENES separated
prot_expression_MMUT <- prot_exp[, 1:151]
prot_expression_REST <- prot_exp[, c(1,152:231)]


######################################
######################################
# RNA DATA prep
######################################
######################################

# rna_exp_common_genes_MMUT$category <- "MMUT"
# rna_exp_common_genes_rest$category<- "CTRL"
rna_exp_MMUT<- as.data.frame(t(rna_exp_common_genes_MMUT))
# rna_exp_MMUT<- as.data.frame(t(rna_expression_MMUT))
names(rna_exp_MMUT)<- rna_exp_MMUT[1,]
rna_exp_MMUT<- rna_exp_MMUT[-1,]
rna_exp_MMUT <- rownames_to_column(rna_exp_MMUT, "patient")

rna_exp_CTRL<- as.data.frame(t(rna_exp_common_genes_rest))
# rna_exp_CTRL<- as.data.frame(t(rna_expression_REST))
names(rna_exp_CTRL) <- rna_exp_CTRL[1,]
rna_exp_CTRL<- rna_exp_CTRL[-1,]
rna_exp_CTRL <- rownames_to_column(rna_exp_CTRL, "patient")

rna_exp_MMUT$cat <- "MMUT def."
rna_exp_CTRL$cat <- "control"

merged_RNA <- bind_rows(rna_exp_MMUT, rna_exp_CTRL)

#######

#prep data for LDA
test_data <- as.data.table(merged_RNA)
# test_data <- bind_cols(test_data[,1:3001], merged_RNA[,4320])
# names(test_data)[4320]<-paste("cat")

d<-test_data
d<-d[,-1]
d$cat<-as.factor(d$cat) #column 'cat' needs to be a factor!
d<-as.data.frame(d)
ncol(d)-1
d[,1:(ncol(d)-1)] <- sapply(d[,1:(ncol(d)-1)], as.numeric)

set.seed(123)
training.samples <- d$cat %>%
  createDataPartition(p = .5, list = FALSE)
train.data <- d[training.samples, ]
test.data <- d[-training.samples, ]

# Estimate preprocessing parameters
#normalization
preproc.param <- train.data %>%
  preProcess(method = c("center", "scale"))
# Transform the data using the estimated parameters
train.transformed <- preproc.param %>% predict(train.data)
test.transformed <- preproc.param %>% predict(test.data)

# Fit  model
model <- lda(cat~., data = train.transformed)

#all coefficents driving the separation
coeffi.dfRNA <- as.data.frame(model$scaling)

coeffi.df_rna <- cbind( "ENSG" = rownames(coeffi.dfRNA), coeffi.dfRNA)
coeffi.df_rna <- left_join(coeffi.df_rna, hgnc_r) %>% 
  mutate(absolute.LD1 = abs(.$LD1))


# Make predictions
predictions <- model %>% predict(test.transformed)
#predicted classes
# head(predictions$class, 10)
# # Predicted probabilities class membership
# head(predictions$posterior, 6) 
# # Linear discriminants
head(predictions$x, 5)

# Model accuracy
mean(predictions$class==test.transformed$cat) 
#accuracy  0.7142857

#plot LDA
lda.data <- cbind(train.transformed, predict(model)$x)
ggplot(lda.data, aes(LD1, 0)) +
  geom_point(aes(color = cat))+
  theme_light()






######################################
######################################
# PROTEIN DATA prep
######################################
######################################

summary(prot_exp_common_genes_MMUT$ENSG == prot_exp_common_genes_rest$ENSG)

prot_exp_MMUT<- as.data.frame(t(prot_exp_common_genes_MMUT))
colnames(prot_exp_common_genes_MMUT)
# prot_exp_MMUT<- as.data.frame(t(prot_expression_MMUT))
names(prot_exp_MMUT)<- prot_exp_MMUT[1,]
prot_exp_MMUT<- prot_exp_MMUT[-1,]
prot_exp_MMUT <- rownames_to_column(prot_exp_MMUT, "patient")


prot_exp_CTRL<- as.data.frame(t(prot_exp_common_genes_rest))
colnames(prot_exp_common_genes_rest)
# prot_exp_CTRL<- as.data.frame(t(prot_expression_REST))
names(prot_exp_CTRL) <- prot_exp_CTRL[1,]
prot_exp_CTRL<- prot_exp_CTRL[-1,]
prot_exp_CTRL <- rownames_to_column(prot_exp_CTRL, "patient")

prot_exp_MMUT$cat <- "MMUT def."
prot_exp_CTRL$cat <- "control"

colnames(prot_exp_MMUT)[1:6]
colnames(prot_exp_CTRL)[1:6]

merged_prot <- bind_rows(prot_exp_MMUT, prot_exp_CTRL)


#####


test_data_prot <- as.data.table(merged_prot)
# test_data <- bind_cols(test_data[,1:3001], merged_RNA[,4320])
# names(test_data_prot)[4320]<-paste("cat")

prot<-test_data_prot
prot<-prot[,-1]
prot$cat<-as.factor(prot$cat) #column 'cat' needs to be a factor!
prot<-as.data.frame(prot)
prot[,1:(ncol(prot)-1)] <- sapply(prot[,1:(ncol(prot)-1)], as.numeric)


set.seed(123)
training.samples_prot <- prot$cat %>%
  createDataPartition(p = 0.5, list = FALSE)
train.data_prot <- prot[training.samples_prot, ]
test.data_prot <- prot[-training.samples_prot, ]

# Estimate preprocessing parameters
#normalization
preproc.param.prot <- train.data_prot %>%
  preProcess(method = c("center", "scale"))
# Transform the data using the estimated parameters
train.transformed.prot <- preproc.param.prot %>% predict(train.data_prot)
test.transformed.prot <- preproc.param.prot %>% predict(test.data_prot)

# Fit  model
# model_prot <- lda(cat~., data = train.transformed.prot)
model_prot<- lda(cat~., data = train.transformed.prot)

#all coefficents driving the separation
coeffi.df <- as.data.frame(model_prot$scaling)

coeffi.df_ <- cbind( "ENSG" = rownames(coeffi.df), coeffi.df)
coeffi.df_ <- left_join(coeffi.df_, hgnc_r) %>% 
  mutate(absolute.LD1 = abs(.$LD1))
# write.csv(coeffi.df_, "LDA_MMUT_CTRL_linear_components.csv")

top20drivers <- coeffi.df %>% 
  top_n(., 20)
df.top20 <- cbind("ENSG" = rownames(top20drivers), top20drivers)
df.top20 <- left_join(df.top20, hgnc_r) 

bottom20divers <- coeffi.df %>% 
  top_n(., -20)
df.bottom20 <- cbind("ENSG" = rownames(bottom20divers), bottom20divers)
df.bottom20 <- left_join(df.bottom20, hgnc_r)

# Make predictions
predictions_prot <- model_prot %>% predict(test.transformed.prot[,-4406])
#predicted classes
# head(predictions_prot$class, 10)
# # Predicted probabilities class membership
# head(predictions_prot$posterior, 6) 
# # Linear discriminants
# head(predictions_prot$x, 5) 

# Model accuracy
mean(predictions_prot$class==test.transformed.prot[,4406]) 
#accuracy 0.6363636


#plot LDA
lda.data.prot <- cbind(train.transformed.prot, predict(model_prot)$x)
colnames(lda.data.prot) <- make.unique(names(lda.data.prot))
ggplot(lda.data.prot, aes(LD1, 1)) +
  geom_point(aes(color = cat))+
  theme_light()
# ggsave("LAD_prot_1D_88.jpg")





######
#density plot rna
plt_rna1 <- 
ggplot(lda.data, aes(x=LD1, fill = cat))+
  geom_density(color = 0, alpha = 0.6) +
  scale_fill_aaas() +
  ylab("Density") +
  xlab("Linear discriminant 1 (LD1)") +
  ggtitle("Transcript-driven separation") +
  theme_pubr() +
  theme(plot.title = element_text(size = 12), legend.position = c(0.2, 0.9), legend.title = element_blank())



#__________________________________________________________
#Plot LD1 of genes ranked with TCA genes labeled
dftest_prot <-coeffi.df_[order(-coeffi.df_$absolute.LD1),]
dftest_prot$nr <- seq(1,length(coeffi.df_[,1]), by =1)
dftest_prot <- as.data.table(dftest_prot)

dftest_rna <-coeffi.df_rna[order(-coeffi.df_rna$absolute.LD1),]
dftest_rna$nr <- seq(1,length(coeffi.df_rna[,1]), by =1)
dftest_rna <- as.data.table(dftest_rna)
colnames(dftest_rna)


ggplot(dftest_prot, aes(x = nr, y = absolute.LD1)) +
  geom_bar(stat = "identity")+
  geom_label_repel(data = dftest_prot[HGNC == "MMUT" | HGNC == "OGDH" | HGNC == "GLUD1", ], aes(label = HGNC), nudge_y = 1)

dftest_rna_interest <- dftest_rna[HGNC == "MMUT" | HGNC == "OGDH" | HGNC == "SUCLA2" | HGNC == "PDHB", ]

plt_rna2 <- 
ggplot(dftest_rna, aes(x = nr, y = absolute.LD1)) +
  geom_bar(stat = "identity", fill = "grey", alpha = 0.8) +
  geom_point(data = dftest_rna_interest, color = "white", fill = "black", shape = 21, size = 3) +
  geom_label_repel(data = dftest_rna_interest, aes(label = HGNC), color = "black", nudge_x = 400) +
  xlab("Transcript rank") +
  ylab("Coefficient of LD1") +
  ggtitle("Driving genes of separation") +
  theme_pubr() +
  theme(plot.title = element_text(size = 12))
plt_rna2



TCA <- resource_file("gene_sets", "masterTCA_keggPlusmanual_circos.csv")
tca_tbl <- fread(TCA, header = TRUE)[,ENSG]
tca_tbl <- as.data.table(tca_tbl)
colnames(tca_tbl) <- "ENSG"

hgnc_r <- fread(resource_file("gene_sets", "ENSG_HGNC_list_r.csv"))
setnames(hgnc_r, c("ENSG", "HGNC"))
tca_genes_tbl <- inner_join(tca_tbl, hgnc_r, by="ENSG")
tcagenes_new <- tca_genes_tbl$HGNC


df.plot<-full_join(dftest_rna, tca_genes_tbl, by = "ENSG")

ggplot(df.plot, aes(x=nr, y= absolute.LD1, label = HGNC.y)) +
  geom_bar(stat = "identity")+
  geom_text_repel(min.segment.length = 1, max.overlaps = 50)#, arrow = arrow(length = unit(0.015, "npc")))


LDA_plt <- 
ggarrange(plt_rna1, plt_rna2, widths = c(1, 1))

ggsave(panel_file("Fig3c", "LDA_transcriptomics"), LDA_plt, device = "pdf", width = 8, height = 3, bg = "white")



LDA_plt2 <- 
plt_rna1/plt_rna2






})

########################################################################
## Supp2b: principal component analysis
########################################################################
local({

# libraries
require(data.table)
require(ggplot2)
require(tidyverse)
require(ggpubr)
library(factoextra)
library(ggsci)
library(patchwork)


#colour_palette
##blue 
#82
#129
#163
myblue=rgb(60, 107, 131, maxColorValue = 255)
#orange
#231
#129
#48
myorange=rgb(231, 129, 48, maxColorValue = 255)
#brown
#180
#100
#36
mybrown=rgb(180, 100, 36, maxColorValue = 255)
#mygrey
#212
#212
#212
mygrey=rgb(180, 180, 180, maxColorValue = 255)

### load some helper functions
source(data_file("csr_norm"))


# create figures path







######################################################################
######################################################################
## PCA plot of protein dataset
######################################################################
######################################################################

load(interim_file("prot_mat.RData"))

prot_exp <- data.table(ENSG = row.names(prot_mat), prot_mat)
prot_exp[,PG.Qvalue:=NULL] 
prot_exp2 <- melt(prot_exp, id = c("ENSG"))

# length(unique(prot_exp2[variable == "MMA001",]$ENSG))
# mma1_genes <- prot_exp2[variable == "MMA001",]$ENSG
# mma1_genes[duplicated(mma1_genes)]
# prot_exp2[ENSG == mma1_genes[duplicated(mma1_genes)],]

# there is a duplicate gene, to be removed:
prot_exp3 <- prot_exp2 %>% distinct(ENSG, variable, .keep_all = TRUE)

prot_exp4 <- dcast(prot_exp3, variable ~ ENSG, value.var = c("value"))

row.names(prot_exp4) <- paste(prot_exp4$variable, row.names(prot_exp4), sep = "_")
prot_exp4$variable <- NULL

# normalize
# prot_exp5 <- scale(prot_exp4)
prot_exp5 <- scalerRound(prot_exp4, 7)
prot_exp5 <- data.table(prot_exp5)

hist(prot_exp4[[1244]], breaks = 30)
hist(prot_exp5[[1244]], breaks = 30)

# PCA plot
prot_exp_pca <- prcomp(prot_exp5)
plot(prot_exp_pca$x[,1], prot_exp_pca$x[,2])

df_out_prot <- as.data.frame(prot_exp_pca$x)
df_out_prot$no <- as.numeric(row.names(prot_exp5))

df_out_prot$type <- ifelse(df_out_prot$no < 151, "MMUT def.", ifelse(df_out_prot$no > 150 & df_out_prot$no < 211, "unknown", "unaffected"))
df_out_prot$type2 <- ifelse(df_out_prot$no < 151, "MMUT def.", "control")
df_out_prot$type2 <- factor(df_out_prot$type2, levels = c("control", "MMUT def."))
df_out_prot <- data.table(df_out_prot)


# add mutation information of MMUT gene

#calculate percentages
perc_prot_pca <- vector("character", nrow(prot_exp_pca$x))

for(i in 1:nrow(prot_exp_pca$x)) {
	perc_prot_pca[i] <- round(((prot_exp_pca$sdev[i])^2) / sum(prot_exp_pca$sdev^2) * 100, 2)
	perc_prot_pca[i] <- paste(colnames(df_out_prot)[i], " (", paste(as.character(perc_prot_pca[i]), "%", ")", sep = ""), sep = "")
}

# scree plot with package factoextra
scree_plot_prot <- 
fviz_eig(prot_exp_pca) +
	ggtitle("Scree plot proteomics PCA") +
	ylab("% of explained variances") +
	theme_pubr() +
	theme(plot.title = element_text(size = 12))


g_prot_pca <-
ggplot(df_out_prot, aes(x = PC1, y = PC2, color = type)) +
	geom_point() +
	ggtitle("Proteomics PCA") +
	xlab(perc_prot_pca[1]) +
	ylab(perc_prot_pca[2]) +
	theme_bw()


g_prot_pca2 <-
ggplot(df_out_prot, aes(x = PC1, y = PC2, color = type2)) +
	geom_point() +
	ggtitle("Proteomics PCA") +
	xlab(perc_prot_pca[1]) +
	ylab(perc_prot_pca[2]) +
	scale_color_aaas() +
	theme_pubr() +
	theme(plot.title = element_text(size = 12), legend.title = element_blank(), legend.position = "bottom")


pcs_and_type <- c("PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "PC7", "PC8", "PC9", "PC10", "PC11", "PC12", "PC13", "PC14", "PC15", "PC16", "PC17", "PC18", "PC19", "PC20", "type")

df_out_prot_melt <- melt(df_out_prot[, ..pcs_and_type])
setnames(df_out_prot_melt, c("type", "PC", "value"))

g_prot_pca_dens <- 
ggplot(df_out_prot_melt, aes(x = value, color = type, fill = type)) +
		geom_density(alpha = 0.5) +
		facet_wrap(.~PC) +
		ggtitle("Single PCs") +
		theme_bw()







# pcs <- c("PC1", "PC2", "PC3", "PC4", "PC5", "PC6")

# g_prot_pca_dens <-
# lapply(pcs,function(xvar){
# 	ggplot(df_out_prot, aes(x = eval(parse(text=xvar)), color = type, fill = type)) +
# 		geom_density(alpha = 0.5) +
# 		theme_bw()
# })

# g_prot_pca_dens[[2]]


# pca_prot <- ggarrange(g_prot_pca, g_prot_pca_dens, scree_plot, ncol = 1)

# ggsave("Figs/systems_plots/pca_plots_prot_scalerRound.png", pca_prot, device = png(), width = 140, height = 220, units = c("mm"), dpi = 600)
# dev.off()


pca_prot2 <- 
g_prot_pca2 / scree_plot_prot



######################################################################
######################################################################
## PCA plot of RNA dataset
######################################################################
######################################################################

load(interim_file("rnafiltered_mat.RData"))


rna_exp <- data.table(ENSG = row.names(rnafiltered_mat), rnafiltered_mat)
rna_exp2 <- melt(rna_exp, id = c("ENSG"))

length(unique(rna_exp2[variable == "MMA001",]$ENSG)) == length(rna_exp2[variable == "MMA001",]$ENSG)
# mma1_genes <- prot_exp2[variable == "MMA001",]$ENSG
# mma1_genes[duplicated(mma1_genes)]
# prot_exp2[ENSG == mma1_genes[duplicated(mma1_genes)],]

rna_exp3 <- dcast(rna_exp2, variable ~ ENSG, value.var = c("value"))

row.names(rna_exp3) <- paste(rna_exp3$variable, row.names(rna_exp3), sep = "_")
rna_exp3$variable <- NULL


# normalize
rna_exp4 <- scalerRound(rna_exp3, 7)
rna_exp4 <- scale(rna_exp3)
rna_exp4 <- data.table(rna_exp4)

hist(rna_exp3[[1244]], breaks = 30)
hist(rna_exp4[[1244]], breaks = 30)


# PCA plot
rna_exp_pca <- prcomp(rna_exp4)
plot(rna_exp_pca$x[,1], rna_exp_pca$x[,2])

df_out_rna <- as.data.frame(rna_exp_pca$x)
df_out_rna$group <- sapply(strsplit(as.character(row.names(rna_exp4)), "_"), "[[", 1 )
df_out_rna$no <- sub("MMA", "", df_out_rna$group)
df_out_rna$no <- as.numeric(df_out_rna$no)
df_out_rna$type <- ifelse(df_out_rna$no < 151, "MMUT def.", ifelse(df_out_rna$no > 150 & df_out_rna$no < 211, "unknown", "unaffected"))
df_out_rna$type2 <- ifelse(df_out_rna$no < 151, "MMUT def.", "control")
df_out_rna$type2 <- factor(df_out_rna$type2, levels = c("control", "MMUT def."))
df_out_rna <- data.table(df_out_rna)


# merge tables for mutations and pca data




#calcluate percentages
perc_rna_pca <- vector("character", nrow(rna_exp_pca$x))

for(i in 1:nrow(rna_exp_pca$x)) {
	perc_rna_pca[i] <- round(((rna_exp_pca$sdev[i])^2) / sum(rna_exp_pca$sdev^2) * 100, 2)
	perc_rna_pca[i] <- paste(colnames(df_out_prot)[i], " (", paste(as.character(perc_rna_pca[i]), "%", ")", sep = ""), sep = "")
}

# scree plot with package factoextra
scree_plot_rna <- 
fviz_eig(rna_exp_pca) +
	ggtitle("Scree plot transcript. PCA") +
	ylab("% of explained variances") +
	theme_pubr() +
	theme(plot.title = element_text(size = 12))

g_rna_pca <-
ggplot(df_out_rna, aes(x = PC1, y = PC2, color = type)) +
	geom_point() +
	ggtitle("Transcriptomics PCA") +
	xlab(perc_rna_pca[1]) +
	ylab(perc_rna_pca[2]) +
	theme_bw()

g_rna_pca2 <-
ggplot(df_out_rna, aes(x = PC1, y = PC2, color = type2)) +
	geom_point() +
	ggtitle("Transcriptomics PCA") +
	xlab(perc_rna_pca[1]) +
	ylab(perc_rna_pca[2]) +
	scale_color_aaas() +
	theme_pubr() +
	theme(plot.title = element_text(size = 12), legend.title = element_blank(), legend.position = "bottom")


df_out_rna <- data.table(df_out_rna)
pcs_and_type <- c("PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "PC7", "PC8", "PC9", "PC10", "PC11", "PC12", "PC13", "PC14", "PC15", "PC16", "PC17", "PC18", "PC19", "PC20", "type")

df_out_rna_melt <- melt(df_out_rna[, ..pcs_and_type])
setnames(df_out_rna_melt, c("type", "PC", "value"))

g_rna_pca_dens <- 
ggplot(df_out_rna_melt, aes(x = value, color = type, fill = type)) +
		geom_density(alpha = 0.5) +
		facet_wrap(.~PC) +
		ggtitle("Single PCs") +
		theme_bw()








# pca_rna <- ggarrange(g_rna_pca, g_rna_pca_dens, scree_plot_rna, ncol = 1)

# ggsave("Figs/systems_plots/pca_plots_rna_colnormed.png", pca_rna, device = png(), width = 120, height = 220, units = c("mm"), dpi = 600)
# dev.off()



pca_rna2 <- 
g_rna_pca2 / scree_plot_rna





pca_mix <- 
g_prot_pca2 / scree_plot_prot | g_rna_pca2 / scree_plot_rna

ggsave(panel_file("Supp2b", "PCA_transcriptomics_proteomics"), pca_mix, device = "pdf", width = 6, height = 5, bg = "white")


























})

########################################################################
## Supp2c: DESeq2 quality control heatmaps
########################################################################
local({

# libraries
library(data.table)
library(tidyverse)
library(DESeq2)
library(pheatmap)
library(ggsci)
library(viridis)
library(ComplexHeatmap)

#colour_palette
##blue 
#82
#129
#163
myblue=rgb(60, 107, 131, maxColorValue = 255)
#orange
#231
#129
#48
myorange=rgb(231, 129, 48, maxColorValue = 255)
#brown
#180
#100
#36
mybrown=rgb(180, 100, 36, maxColorValue = 255)
#mygrey
#212
#212
#212
mygrey=rgb(180, 180, 180, maxColorValue = 255)

# create figures path


mypal <- pal_aaas("default", alpha = 1)(9)
mypal2 <- pal_npg("nrc", alpha = 1)(9)


##############################################
##############################################
# apply DESeq2 package on RNA dataset
load(interim_file("rnafiltered_mat.RData"))
rna_exp0 <- data.table(ENSG = row.names(rnafiltered_mat), rnafiltered_mat)
rna_exp <- rna_exp0 %>% distinct(ENSG, .keep_all = TRUE)
hist(as.numeric(unlist(rna_exp[,3])), breaks = 200)
hist(as.numeric(unlist(rna_exp[4333,])))

# prep meta data tbl
mma_id <- colnames(rna_exp)[2:ncol(rna_exp)]
sample_no <- as.numeric(sub("MMA", "", mma_id))
type <- as.factor(ifelse(sample_no<151, "MMUT def.", ifelse(sample_no>210, "unaffected", "unknown")))
type1 <- as.factor(ifelse(sample_no<151, "MMUT def.", "control"))

meta_tbl <- data.frame(mma_id, sample_no, type, type1)
rownames(meta_tbl) <- colnames(rna_exp)[2:ncol(rna_exp)]

# make ENSG row names and drop ENSG column
rna_exp_raw <- as.data.frame(rna_exp)
rownames(rna_exp_raw) <- rna_exp$ENSG
rna_exp_raw <- subset(rna_exp_raw, select = -c(ENSG))
colnames(rna_exp_raw)

all(rownames(meta_tbl) == colnames(rna_exp_raw)) #TRUE


# create DESeq2 object
dds_rna <- DESeqDataSetFromMatrix(countData = round(rna_exp_raw), colData = meta_tbl, design = ~type1)
dds_rna <- estimateSizeFactors(dds_rna)
sizeFactors(dds_rna)
normalized_rna_counts <- counts(dds_rna, normalized=TRUE)

##############################################
# quality control

# unsupervised clustering analysis
vsd_rna <- vst(dds_rna, blind=TRUE)
# extract the vst matrix from the object
vsd_mat_rna <- assay(vsd_rna)
# compute pairwise correlation values
vsd_cor_rna <- cor(vsd_mat_rna)
# view heatmap
# ann_colors = list(type1 = c("MMUT def." = mypal[2], "control" = mypal[1]))
# plt <- pheatmap(vsd_cor_rna, annotation = select(meta_tbl, type1), annotation_color = ann_colors, show_colnames = FALSE, show_rownames = FALSE, border_color = "NA", color = inferno(100))

open_panel("Supp2c", "DESeq2_heatmap_transcriptomics", width = 6, height = 4.5)
print(Heatmap(vsd_cor_rna, col = cividis(100), name = "Correlation", column_title = "Count matrix (DESeq2 transcriptomics)", row_title = "Samples", show_row_names = FALSE, show_column_names = FALSE, top_annotation = HeatmapAnnotation(Group = meta_tbl$type1, col = list(Group = c("MMUT def." = mypal[2], "control" = mypal[1])))))
dev.off()


# plot PCA

load(interim_file("prot_mat.RData"))
prot_exp0 <- data.table(ENSG = row.names(prot_mat), prot_mat)
prot_exp <- prot_exp0 %>% distinct(ENSG, .keep_all = TRUE)
hist(as.numeric(unlist(prot_exp[,3])), breaks = 200)
colnames(prot_exp)


# prep meta data tbl
mma_id <- colnames(prot_exp)[2:ncol(prot_exp)]
sample_no <- as.numeric(sub("MMA", "", mma_id))
type <- as.factor(ifelse(sample_no<151, "MMUT def.", ifelse(sample_no>210, "unaffected", "unknown")))
type1 <- as.factor(ifelse(sample_no<151, "MMUT def.", "control"))

meta_tbl <- data.frame(mma_id, sample_no, type, type1)
rownames(meta_tbl) <- colnames(prot_exp)[2:ncol(prot_exp)]

# make ENSG row names and drop ENSG column
prot_exp_raw <- as.data.frame(prot_exp)
rownames(prot_exp_raw) <- prot_exp$ENSG
prot_exp_raw <- subset(prot_exp_raw, select = -c(ENSG))
colnames(prot_exp_raw)

all(rownames(meta_tbl) == colnames(prot_exp_raw)) #TRUE


# create DESeq2 object
dds_prot <- DESeqDataSetFromMatrix(countData = round(prot_exp_raw), colData = meta_tbl, design = ~type1)
dds_prot <- estimateSizeFactors(dds_prot)
sizeFactors(dds_prot)
normalized_prot_counts <- counts(dds_prot, normalized=TRUE)

##############################################
# quality control

# unsupervised clustering analysis
vsd_prot <- vst(dds_prot, blind=TRUE)
# extract the vst matrix from the object
vsd_mat_prot <- assay(vsd_prot)
# compute pairwise correlation values
vsd_cor_prot <- cor(vsd_mat_prot)
# view heatmap
# ann_colors = list(type1 = c("MMUT def." = mypal[2], "control" = mypal[1]))
# plt <- pheatmap(vsd_cor_prot, main = "DESeq2 analsyis on proteomics", annotation = select(meta_tbl, type1), annotation_color = ann_colors, border_color = NA, show_colnames = FALSE, show_rownames = FALSE, scale = "none", color = cividis(1000, direction = -1))

open_panel("Supp2c", "DESeq2_heatmap_proteomics", width = 6, height = 4.5)
print(Heatmap(vsd_cor_prot, col = cividis(100), name = "Correlation", column_title = "Count matrix (DESeq2 proteomics)", row_title = "Samples", show_row_names = FALSE, show_column_names = FALSE, top_annotation = HeatmapAnnotation(Group = meta_tbl$type1, col = list(Group = c("MMUT def." = mypal[2], "control" = mypal[1])))))
dev.off()

# plot PCA


})
