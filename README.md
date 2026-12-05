# MMAomics

Analysis code for

> Forny P, Bonilla X, Lamparter D, *et al.* **Integrated multi-omics reveals anaplerotic rewiring in methylmalonyl-CoA mutase deficiency.** *Nature Metabolism* 5, 80–95 (2023). https://doi.org/10.1038/s42255-022-00720-8

## The study

Methylmalonic aciduria (MMA) is an inborn error of metabolism with several monogenic causes, most often
deficiency of methylmalonyl-CoA mutase (MMUT). The study combines whole-genome sequencing, RNA-seq,
proteomics and clinical/biochemical phenotypes of primary fibroblasts from 210 individuals with MMA and
20 controls. It reaches a molecular diagnosis in 84% of cases. Stratifying the data by disease severity points to
dysregulation of the TCA cycle and of its replenishment (anaplerosis) by glutamine. These changes are
supported by metabolomics in a hemizygous *Mmut* mouse model, by physical interactions of MMUT with
glutamine-anaplerotic enzymes, and by stable-isotope tracing.

## Citation

If you use this code or the data, please cite the paper above. For the quantified transcriptomics and
metabolomics data, please also cite the Zenodo record [10.5281/zenodo.15776109](https://doi.org/10.5281/zenodo.15776109).

## Data

No data are stored in this repository. `pipeline/00_fetch_data.R` downloads every input listed in
[`config/sources.csv`](config/sources.csv) into `data/` and checks its MD5 checksum. You can also download
the files yourself and place them at the paths below; files already present with the correct checksum
are not downloaded again.

| File (under `data/`) | Content | Source |
|---|---|---|
| `nature/42255_2022_720_MOESM3_ESM.xlsx` | Transcriptomics (RPKM) and proteomics matrices | Nature Metabolism, Source Data |
| `nature/42255_2022_720_MOESM4_ESM.xlsx` | Phenotypes and biochemical activities | Nature Metabolism, Source Data |
| `nature/42255_2022_720_MOESM5_ESM.xlsx` | Mouse brain RNA-seq | Nature Metabolism, Source Data |
| `nature/42255_2022_720_MOESM6_ESM.xlsx` | Fibroblast metabolomics | Nature Metabolism, Source Data |
| `external/gencode.v31lift37.basic.annotation.gff3.gz` | GENCODE v31 (GRCh37 lift) gene annotation | [GENCODE](https://www.gencodegenes.org) |
| `external/Human.MitoCarta3.0.xls` | MitoCarta3.0 | [Broad Institute](https://www.broadinstitute.org/mitocarta) |
| `external/msigdb/*.gmt` | MSigDB v7.2 (hallmark, C2, KEGG, GO MF) and v7.4 (WikiPathways) gene sets | [MSigDB](https://www.gsea-msigdb.org) |
| `external/csrproject/*.R` | Linear mixed model and normalisation functions (D. Lamparter), pinned commit | [dlampart/csrproject](https://github.com/dlampart/csrproject) |

The exact download URLs and checksums are in [`config/sources.csv`](config/sources.csv).

Further data of the study:
- Quantified transcriptomics and metabolomics data, and an extended phenotype table: Zenodo, [10.5281/zenodo.15776109](https://doi.org/10.5281/zenodo.15776109).
- Raw proteomics and metabolomics data: MassIVE MSV000088791 / PXD038225 and MSV000089082.

Raw genomic and transcriptomic data are not public because of ethical restrictions.

Small annotation and definition files the analyses need (pinned gene identifier mappings, curated gene
sets, phenotype variable labels) are tracked in [`resources/`](resources/README.md).

## Running the pipeline

Requirements: R 4.4 with Bioconductor 3.20. Package versions are recorded in `renv.lock`.

```r
install.packages("renv")
renv::restore()          # install the recorded package versions into a project library
```

Then, from the repository root:

```bash
Rscript run_all.R
```

This downloads the inputs and writes figures to `output/figures/` and intermediate tables to
`output/intermediate/`. Single steps can be run with `Rscript run_all.R 10 11`, once steps 00–02 have run.
Steps 00–02 run in order; the analysis steps 10–19 run side by side, at low CPU priority so the computer
stays usable. The number of CPU cores used is set with the environment variable `MMAOMICS_CORES`
(default 2), e.g. `MMAOMICS_CORES=6 Rscript run_all.R` for a faster run. Logs of each step are written
to `output/logs/`. `data/` and `output/` are excluded from git. Their location can be changed with the
environment variables `MMAOMICS_DATA` and `MMAOMICS_OUTPUT`.

## Pipeline steps and panels

| Step | Content | Panels |
|---|---|---|
| `00_fetch_data.R` | Download and verify inputs | |
| `01_prepare_inputs.R` | Omics matrices, gene annotation, phenotype table | |
| `02_differential_expression.R` | Linear mixed model DEA against PI+ activity and clinical severity score | (used by 13–15, 19) |
| `10_phenomics.R` | Phenotype correlations, regressions, CSS and PI+ associations | Fig2a–d, Supp1a–b, ED1a, ED4a–d |
| `11_mmut_biochemistry.R` | MMUT levels and enzyme / pathway activities | Fig1b, Fig1e–f, ED2a–c, ED2f |
| `12_global_structure.R` | LDA, PCA, DESeq2 quality control | Fig3c, Supp2b–c |
| `13_rna_protein_correlation.R` | Gene ranks, transcript–protein and gene–gene correlations | Fig1g, Fig4c–d, ED2h, ED5a–c, ED5e, Supp2a |
| `14_circos_chord.R` | Circos and chord diagrams of TCA cycle genes | Fig4a, ED5d, ED5f–g |
| `15_dea_figures.R` | GSEA, Q-Q/volcano plots, mitochondrial localisation | Fig3d, Fig4b, Supp4 |
| `16_outrider.R` | Expression outliers (OUTRIDER) | ED3a–d |
| `17_quality_control.R` | Genome sequencing and proteomics QC | ED1b, ED1d |
| `18_mouse_brain_transcriptomics.R` | Mouse brain RNA-seq | Fig3g, Supp3a–b |
| `19_fibroblast_metabolomics.R` | OGDH/GLUD1 model, fibroblast metabolomics | ED6a–d |

`R/setup.R` holds the shared folder layout and helper functions.

## About this version of the code

The code was reorganised after publication, for two reasons:

1. **One pipeline that starts from the published files.** The analyses run as a single pipeline that
   starts directly from the files published with the paper, so they can be reproduced directly and more efficiently.
2. **Code at its post-revision state.** Several panels were changed during peer review; the code now
   matches those final versions.

The analyses themselves are unchanged. Scripts are organised by analysis module rather than by figure.
Each output file is named after the published panel it produces (e.g. `Fig3c_…pdf`, `ED6c_…pdf`,
`Supp2b_…pdf`). Newer package versions can cause small differences from the published figures.
