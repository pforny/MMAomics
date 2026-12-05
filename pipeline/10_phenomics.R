# Phenomics: clinical severity score (CSS), propionate incorporation (PI) activity and phenotypic traits.
#
# Panels:
#   ED1a        sample collection year and cohort composition
#   Fig2a       correlation matrix of phenotype variables
#   Fig2b       number of phenotype variables per category
#   Fig2c       multiple regression of selected traits against all phenotype variables
#   Fig2d       associations of PI+ activity with phenotype variables
#   Supp1a,b    as Fig2a,c with the complete set of phenotype variables
#   ED4a        discrete clinical variables vs CSS
#   ED4b        age at onset vs CSS
#   ED4c        continuous clinical variables vs PI+ activity
#   ED4d        discrete clinical variables vs PI+ activity
#
# Input: phenotypes.tsv (MOESM4; cleaned phenotype table). Fig 2 excludes nine nonspecific variables
# (resources/phenotypes/label_mapping.txt); Supp Fig 1 uses all variables (label_mapping_all.txt).

source(file.path("R", "setup.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggsci)
  library(tidyverse)
  library(ggridges)
  library(ggpubr)
  library(ggrepel)
  library(pheatmap)
  library(waffle)
  library(viridis)
  library(ggplotify)
})
data.table <- data.table::data.table; setnames <- data.table::setnames; melt <- data.table::melt

mypal1 <- pal_aaas("default", alpha = 1)(9)
mypal2 <- c(mypal1[2], mypal1[4], mypal1[1])

pheno <- fread(interim_file("phenotypes.tsv"))
label_mapping <- fread(resource_file("phenotypes", "label_mapping.txt"))
label_mapping_all <- fread(resource_file("phenotypes", "label_mapping_all.txt"))
# cell lines with a molecular diagnosis (gene listed in Supplementary Table 1)
diagnosed <- fread(resource_file("phenotypes", "molecular_diagnosis.tsv"))$mma_id

# variables removed from the analysis because fewer than three patients were positive
dropped_vars <- c("cardiomyopathy", "drowsiness", "motor_delay", "autistic_behaviour",
                  "hemodialysis", "pancytopenia", "growth_hormone")

relabel <- function(tbl, mapping, name_col_name = "myname") {
  label_tbl <- mapping[, list(compact_name, label_name)]
  if (!is.null(name_col_name)) {
    out <- merge(tbl, label_tbl, by.x = name_col_name, by.y = "compact_name", all.x = TRUE)
  } else {
    tbl_cp <- copy(tbl)
    matcher <- match(colnames(tbl_cp), label_tbl$compact_name)
    if (sum(is.na(matcher)) != 0) stop("column names cannot be mapped correctly.")
    colnames(tbl_cp) <- label_tbl[matcher, ]$label_name
    out <- tbl_cp
  }
  out
}

##########################################
## ED1a: cohort characterization
##########################################
plot_sample_collection <- function(tbl) {
  tbl_coll <- copy(tbl)
  tbl_coll[mma_number(mma_id) <= 150, type := "MMUT def."]
  tbl_coll[mma_number(mma_id) > 150 & mma_number(mma_id) <= 210, type := "unknown"]
  tbl_coll[mma_number(mma_id) > 210, type := "unaffected"]
  tbl_coll$type <- factor(tbl_coll$type, levels = c("MMUT def.", "unknown", "unaffected"))

  sample_year_plt <- ggplot(tbl_coll, aes(x = date_collection, fill = type)) +
    geom_bar() +
    xlab("Year at collection") +
    ylab("Number of samples") +
    scale_fill_manual(values = mypal2) +
    theme_pubr() +
    theme(legend.position = "right", legend.title = element_blank())

  tbl_coll2 <- as.data.table(table(tbl_coll$type))
  setorder(tbl_coll2, -N)
  setnames(tbl_coll2, c("type", "N"))
  tbl_coll2$type <- factor(tbl_coll2$type, levels = c("MMUT def.", "unknown", "unaffected"))

  sample_waffle_plt <- ggplot(tbl_coll2, aes(values = N, fill = type)) +
    geom_waffle(flip = TRUE, color = "white") +
    scale_fill_manual(values = mypal2) +
    ylab("Number of samples") +
    theme_pubr() +
    scale_y_continuous(labels = function(x) x * 10, expand = c(0, 0)) +
    theme(legend.title = element_blank(), legend.position = "right", axis.line.y = element_blank()) +
    guides(x = "none", fill = guide_legend(reverse = TRUE))

  sample_plt <- ggarrange(sample_year_plt, sample_waffle_plt, nrow = 2, common.legend = TRUE)
  save_panel(sample_plt, "ED1a", "sample_collection", width = 3.5, height = 5.5, bg = "white")
}

##########################################
## Fig2b: phenotype variable categories
##########################################
plot_variable_categories <- function(mapping) {
  vars_list_exp_no <- data.table(table(mapping[!compact_name %in% dropped_vars, var_category]))
  setnames(vars_list_exp_no, c("category", "N"))
  vars_list_exp_no$category <- factor(vars_list_exp_no$category,
                                      levels = c("clinical", "clinical/treatment", "clinical/biochemical", "biochemical", "multi-omic"))
  levels(vars_list_exp_no$category) <- c("Symptoms", "Treatment", "Clinical chemistry", "Biochemical", "MMUT multi-omic")
  vars_list_exp_no[, N_alt := paste("N=", vars_list_exp_no$N, sep = "")]

  vars_plt <- ggplot(vars_list_exp_no, aes(x = category, y = N)) +
    geom_col() +
    geom_text(aes(x = category, y = N + 4, label = N_alt), size = 3) +
    ylab("Count") +
    ggtitle("Phenotype variable category") +
    theme_pubr() +
    rotate_x_text(angle = 45) +
    theme(axis.title.x = element_blank(), plot.title = element_text(size = 12))
  save_panel(vars_plt, "Fig2b", "phenotype_variable_categories", width = 2.8, height = 3)
}

##########################################
## phenotype table restricted to the variables of a label mapping
##########################################
select_variables <- function(tbl, mapping) {
  vars <- setdiff(mapping$compact_name, dropped_vars)
  out <- tbl[, vars, with = FALSE]
  cont_vars <- intersect(mapping[cont_vars == TRUE, compact_name], vars)
  out[, (cont_vars) := lapply(.SD, function(x) as.numeric(as.character(x))), .SDcols = cont_vars]
  out
}

##########################################
## linear models of selected variables against all phenotype variables
##########################################
get_lm_results <- function(pheno_tbl, sel_vars) {
  only_scale <- c("cCSS")
  log_n_scale <- setdiff(sel_vars, only_scale)
  ff <- lapply(c(1:dim(pheno_tbl)[2]), function(i) {
    ee3 <- as.numeric(unlist(pheno_tbl[, i, with = FALSE]))
    ee4 <- ee3
    myna <- is.na(ee4)
    if (sum(!myna) < 2 || sd(ee3, na.rm = TRUE) == 0) return(NULL)
    if (names(pheno_tbl)[i] %in% log_n_scale) {
      xx <- scale(log2(ee4[!myna]))
    } else {
      xx <- scale(ee4[!myna])
    }
    outl <- lapply(sel_vars, function(sel_var) {
      yy0 <- pheno_tbl[!myna, ][[sel_var]]
      if (sel_var %in% log_n_scale) yy <- scale(log2(yy0)) else yy <- scale(yy0)
      if (sum(!is.na(yy)) < 2) return(list(pval = NA, ES = NA))
      mycoefs <- summary(lm(yy ~ xx))$coefficients
      if (nrow(mycoefs) == 1) return(list(pval = NA, ES = NA))
      list(pval = mycoefs[2, 4], ES = mycoefs[2, 1])
    })
    res_vec <- c(sapply(outl, function(x) x$pval), sapply(outl, function(x) x$ES))
    names(res_vec) <- c(sel_vars, paste0("ES_", sel_vars))
    out_tbl <- data.table(t(res_vec))
    out_tbl[, myname := names(pheno_tbl)[i]]
    out_tbl
  })
  do.call("rbind", ff)
}

plot_multiple_regression <- function(pheno_tbl, mapping, panel_regression, panel_volcano = NULL,
                                     sel_vars = c("MMA_urine", "ammonia_umolL", "pH", "onset_age", "prot_mut_level",
                                                  "rnaseq_mut_level", "AdoCblMinus", "AdoCblPlus", "OHCblMinus",
                                                  "ratio", "OHCblPlus", "cCSS")) {
  ff3 <- get_lm_results(pheno_tbl, sel_vars)
  tosel <- names(ff3)[!grepl("ES", names(ff3))]
  pval_tbl <- relabel(ff3[, all_of(tosel), with = FALSE], mapping)
  pval_tbl[, prevname := myname][, myname := label_name][, label_name := NULL]
  pval_tbl_mel <- melt(pval_tbl, id.vars = c("myname", "prevname"))
  setnames(pval_tbl_mel, c("myname", "prev_name", "molecular_variable", "pval"))
  tosel <- c(names(ff3)[grepl("ES", names(ff3))], "myname")
  ES_tbl <- relabel(ff3[, all_of(tosel), with = FALSE], mapping)
  ES_tbl[, prevname := myname][, myname := label_name][, label_name := NULL]
  ES_tbl_mel <- melt(ES_tbl, id.vars = c("myname", "prevname"))
  setnames(ES_tbl_mel, c("myname", "prev_name", "molecular_variable", "ES"))
  ESpval_mer <- data.table(pval_tbl_mel, ES = ES_tbl_mel$ES)
  ESpval_mer[, prev_name := NULL]
  ESpval_mer[, pval_adj_global := p.adjust(pval, method = "fdr")]
  ESpval_mer[, pval_adj := p.adjust(pval, method = "fdr"), by = molecular_variable]
  ESpval_mer$molecular_variable <- factor(ESpval_mer$molecular_variable,
                                          levels = c("cCSS", "OHCblPlus", "OHCblMinus", "ratio", "AdoCblPlus", "AdoCblMinus",
                                                     "rnaseq_mut_level", "prot_mut_level", "onset_age", "MMA_urine", "pH", "ammonia_umolL"))
  ESpval_mer2 <- copy(ESpval_mer)
  levels(ESpval_mer2$molecular_variable) <- c("Clinical score", "PI activity +", "PI activity -", "PI ratio", "MMUT activity +",
                                              "MMUT activity -", "MMUT transcript", "MMUT protein", "Age at onset", "MMA (urine)",
                                              "pH", "Ammonia")
  ESpval_mer2[, pval_sig := ifelse(pval_adj > 0.05, 0, 1)]
  ESpval_sigs <- data.table(with(ESpval_mer2, table(molecular_variable, pval_sig)))
  ESpval_sigs1 <- ESpval_sigs[pval_sig == 1, ]
  ESpval_sigs1$molecular_variable <- factor(ESpval_sigs1$molecular_variable, levels = levels(ESpval_mer2$molecular_variable))

  multi_reg_clinvars <- ggplot(ESpval_mer2[ES > -1.2 & ES < 1.2, ], aes(x = pval_adj, y = ES, color = ES)) +
    geom_point(alpha = 0.6) +
    geom_density(aes(x = pval_adj), inherit.aes = FALSE) +
    ylim(-1.5, 2) +
    geom_vline(xintercept = 0.05, linetype = "dashed", size = 0.5, alpha = 0.6) +
    geom_text(data = ESpval_sigs1, aes(label = paste("p<0.05: N=", N, sep = "")),
              x = Inf, y = Inf, hjust = 1, vjust = 2, inherit.aes = FALSE, size = 3) +
    facet_wrap(molecular_variable ~ .) +
    scale_color_viridis(name = "ES", option = "inferno") +
    ggtitle("Multiple regression analysis") +
    xlab("p value (adjusted)") +
    ylab("Effect size (ES)") +
    scale_x_continuous(breaks = c(0, 0.4, 0.8)) +
    theme_pubr() +
    theme(legend.position = "right", plot.title = element_text(size = 12), strip.background = element_rect(color = "white"))
  save_panel(multi_reg_clinvars, panel_regression, "multiple_regression", width = 7, height = 5)

  if (!is.null(panel_volcano)) {
    ESpval_mer_mod <- ESpval_mer[molecular_variable == "OHCblPlus", ]
    ESpval_mer_mod <- ESpval_mer_mod[!myname %in% c("PI activity +", "PI activity + (rel. day control)", "PI activity -",
                                                    "PI activity - (rel. day control)", "MMUT activity +", "MMUT activity -",
                                                    "MMUT activity + (rel. day control)", "MMUT activity - (rel. day control)"), ]
    setorder(ESpval_mer_mod, pval)
    marked_vars <- c("Clinical severity score", "mut-type", "Acidosis", "Base excess", "MMA (plasma)", "pH",
                     "Impaired kidney function", "Protein restriction", "pCO2", "Age at onset")
    ESpval_mer_mod[, pval_readj := p.adjust(pval, method = "fdr")]
    marked_tbl <- ESpval_mer_mod %>% filter(myname %in% marked_vars)
    clinical_vars_volcano_plt <- ggplot(ESpval_mer_mod, aes(x = ES, y = -log10(pval_readj), label = myname)) +
      geom_point(alpha = 0.4) +
      geom_point(data = marked_tbl, color = "red", size = 2) +
      geom_text_repel(data = marked_tbl, nudge_y = 0.4) +
      xlab("Effect size") +
      ylab("-log10(adjusted p value)") +
      xlim(-1, 1) +
      guides(color = "none") +
      ggtitle("Correlation of PI activity to phenotypic variables") +
      theme_pubr() +
      theme(plot.title = element_text(size = 12))
    save_panel(clinical_vars_volcano_plt, panel_volcano, "PI_activity_associations", width = 4, height = 3)
  }
  invisible(ESpval_mer)
}

plot_correlation_matrix <- function(ee2, mapping, panel) {
  ee2x <- relabel(ee2, mapping, name_col_name = NULL)
  ee2x <- apply(ee2x, 2, function(x) as.numeric(as.character(x)))
  ee2x <- data.frame(ee2x, check.names = FALSE)
  ee2xx <- Filter(function(x) sd(x, na.rm = TRUE) != 0, ee2x)
  ee2xx_cormat <- cor(ee2xx, use = "pairwise.complete.obs")
  colnames(ee2xx_cormat) <- colnames(ee2xx)
  rownames(ee2xx_cormat) <- colnames(ee2xx)
  clinical_cor_htmp <- pheatmap(ee2xx_cormat, color = inferno(100), border_color = "NA", silent = TRUE)
  clinical_cor_htmp_gg <- as.ggplot(clinical_cor_htmp) +
    ggtitle("Correlation matrix of clinical variables") +
    theme(plot.title = element_text(size = 22))
  save_panel(clinical_cor_htmp_gg, panel, "phenotype_correlation_matrix", width = 15, height = 15, bg = "white")
}

##########################################
## Extended Data Fig 4
##########################################
# Phenotype table for ED4: samples with a molecular diagnosis
ee0x <- copy(pheno)
ee0x[, diagnosed := mma_id %in% diagnosed]

plot_ED4c <- function() {
  tbl_cont <- ee0x[, c("diagnosed", "mma_id", "OHCblPlus", "onset_age", "MMA_urine", "pH", "base_excess", "pCO2", "cCSS"), with = FALSE]
  tbl_cont[, onset_age := log(onset_age)]
  tbl_cont[, MMA_urine := log(MMA_urine)]
  tbl_cont <- melt(tbl_cont, id.vars = c("diagnosed", "mma_id", "OHCblPlus"))
  tbl_cont[, sample_no := mma_number(mma_id)]
  tbl_cont[, type1 := ifelse(sample_no < 151, "MMUT def.", "control")]
  tbl_cont$type1 <- factor(tbl_cont$type1, levels = c("control", "MMUT def."))
  levels(tbl_cont$variable) <- c("Age at onset", "MMA (urine)", "pH", "Base excess", "pCO2", "CSS")

  PIwithContvars <- ggplot(tbl_cont[diagnosed == TRUE, ], aes(x = value, y = OHCblPlus)) +
    geom_point(alpha = 1, size = 1, aes(color = type1)) +
    geom_smooth(method = "lm", se = FALSE, color = "black", size = 0.5) +
    stat_cor(label.y.npc = 0.1, size = 3, aes(label = paste(after_stat(r.label), after_stat(p.label), sep = "~`,`~")), cor.coef.name = c("rho")) +
    scale_y_log10() +
    annotation_logticks(sides = "l", short = unit(0.5, "mm"), mid = unit(0.5, "mm"), long = unit(1, "mm")) +
    facet_wrap(~variable, scales = "free_x", nrow = 2) +
    ggtitle("Association of clinical variables (continuous) with PI activity +") +
    ylab("PI activity\n[pmol/mg protein/16 h]") +
    scale_color_aaas() +
    theme_pubr() +
    theme(legend.position = "bottom", legend.title = element_blank(), axis.title.x = element_blank(),
          plot.title = element_text(size = 12), strip.background = element_rect("white"))
  save_panel(PIwithContvars, "ED4c", "PI_activity_continuous_variables", width = 7.5, height = 5.5)
}

plot_ED4d <- function() {
  tbl_disc <- ee0x[, c("diagnosed", "mma_id", "OHCblPlus", "acidosis", "any_delay", "diet", "bicarb", "glucose_IV",
                       "cobalamin_responsive", "protein_restriction", "tube_feeding_overall", "impaired_kidney_fct"), with = FALSE]
  tbl_disc <- melt(tbl_disc, id.vars = c("diagnosed", "mma_id", "OHCblPlus"))
  tbl_disc[, value2 := ifelse(value == 1, "Present", "Absent")]
  levels(tbl_disc$variable) <- c("Acidosis", "Developmental delay", "Diet (treatment)", "Bicarbonate (treatment)",
                                 "Glucose IV (treatment)", "Responsive to cobalamin", "Protein restriction", "Tube feeding",
                                 "Impaired kidney function")
  tbl_disc <- tbl_disc[diagnosed == TRUE, ]
  tbl_disc_count <- tbl_disc %>% group_by(variable, value2) %>% summarize(count = n(), .groups = "drop")

  PIwithDiscvars <- ggplot(tbl_disc, aes(x = as.factor(value2), y = OHCblPlus)) +
    geom_boxplot(alpha = 1, outlier.shape = NA, aes(color = as.factor(value))) +
    geom_jitter(width = 0.16, size = 1, alpha = 1, pch = 21, fill = "white", aes(color = as.factor(value))) +
    geom_text(data = tbl_disc_count, aes(x = value2, y = 100000, label = paste0("n=", count)), size = 3) +
    # bracket above the n= labels, as in the published panel (newer ggpubr places it lower)
    stat_compare_means(comparisons = list(c("Present", "Absent")), method = "t.test", size = 3, label.y = log10(3e5)) +
    scale_y_log10(limits = c(50, 5e5)) +
    annotation_logticks(sides = "l", short = unit(0.5, "mm"), mid = unit(0.5, "mm"), long = unit(1, "mm")) +
    facet_wrap(~variable) +
    scale_color_jama() +
    ggtitle("Association of clinical variables (discrete) with PI activity +") +
    guides(color = "none") +
    ylab("PI activity\n[pmol/mg protein/16 h]") +
    xlab("Presence of clinical variable") +
    theme_pubr() +
    theme(plot.title = element_text(size = 12), strip.background = element_rect("white"))
  save_panel(PIwithDiscvars, "ED4d", "PI_activity_discrete_variables", width = 8, height = 7.5)
}

plot_ED4a <- function() {
  tbl_css0 <- ee0x[, c("diagnosed", "mma_id", "cCSS", "acidosis", "hyperammonemia", "musc_hypotonia", "fct_respiratory_abnormality",
                       "dehydration", "dialysis", "diet", "carnitine", "bicarb", "glucose_IV", "protein_restriction"), with = FALSE]
  tbl_css <- melt(tbl_css0, id.vars = c("diagnosed", "mma_id", "cCSS"))
  tbl_css[, cCSS_mod := ifelse(cCSS > 2, 2, cCSS)]
  tbl_css[, cCSS_mod2 := factor(cCSS_mod, levels = c("0", "1", "2"))]
  levels(tbl_css$cCSS_mod2) <- c("0", "1", ">=2")
  tbl_css[, value2 := ifelse(value == 1, "Present", "Absent")]
  levels(tbl_css$variable) <- c("Acidosis", "Hyperammonemia", "Muscular hypotonia", "Respiratory abnormality", "Dehydration",
                                "Dialysis (treatment)", "Diet (treatment)", "Carnitine (treatment)", "Bicarbonate (treatment)",
                                "Glucose IV (treatment)", "Protein restriction")

  CSSwithDiscvars <- ggplot(tbl_css[diagnosed == TRUE, ], aes(x = cCSS_mod2, fill = as.factor(value2))) +
    geom_bar(alpha = 0.8, position = "fill") +
    facet_wrap(~variable) +
    theme_pubr() +
    scale_fill_jama() +
    labs(fill = "Presence of clinical variable") +
    ggtitle("Association of clinical variables (discrete) with clinical severity score (CSS)") +
    xlab("Clinical score") +
    ylab("Relative abundance of clinical variable") +
    theme(legend.position = "bottom", plot.title = element_text(size = 12), strip.background = element_rect("white"))
  save_panel(CSSwithDiscvars, "ED4a", "CSS_discrete_variables", width = 7.5, height = 7.5)
}

plot_ED4b <- function() {
  tbl_cssAoO <- ee0x[, c("mma_id", "cCSS", "onset_age"), with = FALSE]
  tbl_cssAoO[, cCSS_mod := ifelse(cCSS > 2, 2, cCSS)]
  tbl_cssAoO[, cCSS_mod2 := factor(cCSS_mod, levels = c("0", "1", "2"))]
  levels(tbl_cssAoO$cCSS_mod2) <- c("0", "1", ">=2")
  tbl_cssAoO[, onset := ifelse(onset_age > 28, "Late (>28 days)", "Early (<=28 days)")]

  ccss_onset_plt1 <- ggplot(tbl_cssAoO, aes(x = onset_age, y = cCSS_mod2, fill = cCSS_mod2, color = cCSS_mod2)) +
    geom_density_ridges(jittered_points = TRUE, position = position_points_jitter(width = 0.05, height = 0),
                        point_shape = "|", point_size = 3, point_alpha = 1, alpha = 0.7, color = "black") +
    scale_x_log10(breaks = c(1, 28, 100, 10000), labels = c(1, 28, 100, 10000)) +
    annotation_logticks(sides = "b", short = unit(0.5, "mm"), mid = unit(0.5, "mm"), long = unit(1, "mm")) +
    geom_vline(xintercept = 28, linetype = "dashed", alpha = 0.6) +
    scale_fill_rickandmorty() +
    coord_cartesian(clip = "off") +
    ylab("Clinical severity score") +
    xlab("Age at onset [days]") +
    theme_pubr() +
    theme(legend.position = "none", plot.title = element_text(size = 12), plot.subtitle = element_text(size = 10))

  ccss_onset_plt2 <- ggplot(tbl_cssAoO[onset != "", ], aes(x = cCSS_mod2, fill = onset)) +
    geom_bar(alpha = 0.8, position = "fill") +
    theme_pubr() +
    coord_flip() +
    scale_fill_uchicago() +
    ylab("Proportion") +
    xlab("Clinical severity score") +
    labs(fill = "Age at onset") +
    theme(legend.position = "bottom", plot.title = element_text(size = 12), plot.subtitle = element_text(size = 10))

  save_panel(ggarrange(ccss_onset_plt1, ccss_onset_plt2, ncol = 1), "ED4b", "CSS_age_at_onset", width = 5, height = 5)
}

##########################################
## run
##########################################
plot_sample_collection(pheno)
plot_variable_categories(label_mapping)

cases <- pheno[case == 1, ]
# Fig 2: nonspecific variables excluded
fig2_tbl <- select_variables(cases, label_mapping)
plot_multiple_regression(fig2_tbl, label_mapping, panel_regression = "Fig2c", panel_volcano = "Fig2d")
plot_correlation_matrix(fig2_tbl, label_mapping, panel = "Fig2a")
# Supplementary Fig 1: complete set of phenotype variables
supp1_tbl <- select_variables(cases, label_mapping_all)
plot_multiple_regression(supp1_tbl, label_mapping_all, panel_regression = "Supp1b")
plot_correlation_matrix(supp1_tbl, label_mapping_all, panel = "Supp1a")

plot_ED4a()
plot_ED4b()
plot_ED4c()
plot_ED4d()
