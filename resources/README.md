# Resources

Small annotation and definition files that the analyses depend on. They are tracked so the pipeline uses
exactly the versions the paper used. They contain no individual-level omics data.

| File | Content | Origin |
|---|---|---|
| `uniprot/uniprot_2020_entryname_to_ensembl.tsv` | UniProt entry name → Ensembl gene ID for the 4,406 mapped proteins in MOESM3 | Subset of UniProt `HUMAN_9606_idmapping_selected.tab` (Aug 2020). Later releases map a different set of proteins. |
| `uniprot/uniprot_2021_reviewed_entry_gene_names.tsv` | UniProt entry ↔ gene names for reviewed human entries measured in the proteomics data | Subset of a UniProt search export (2021) |
| `gene_sets/ENSG_HGNC_list_r.csv`, `ENSG_HGNC_list_p.csv` | Ensembl gene ID → HGNC symbol for the measured transcripts / proteins | Ensembl BioMart |
| `gene_sets/all_enzyme_ensg.tbl` | Human enzymes (ENZYME database) with Ensembl gene IDs | ExPASy ENZYME + UniProt mapping (2021) |
| `gene_sets/mitoglist.txt` | Proteins annotated to the mitochondrion (GO:0005739) | Gene Ontology + UniProt mapping (2021) |
| `gene_sets/pulldown_mmm.txt` | Proteins detected in the pooled MMUT/MCEE/MMAB FLAG pull-down, with ANOVA p-values (p < 0.05 marks "in pull-down") | Study pull-down analysis (significant proteins: Supplementary Table 2) |
| `gene_sets/tca_proteins.txt`, `tca_geneset_manual.csv`, `tca_geneset_manual_wHGNC.csv` | Curated TCA cycle gene set | Curated for the study |
| `gene_sets/masterTCA_keggPlusmanual_circos.csv` | TCA cycle and anaplerotic genes for the circos/chord plots (KEGG + curated) | Curated for the study |
| `gene_sets/genes_in_groups_01_02_21.csv`, `genes_in_groups_order_01_03_21.csv` | Pathway group and plotting order of the circos/chord genes | Curated for the study |
| `phenotypes/label_mapping.txt`, `label_mapping_all.txt` | Phenotype variables: display label, category, continuous / present-absent. `label_mapping.txt` excludes the nine nonspecific variables (Fig. 2); `label_mapping_all.txt` includes them (Supplementary Fig. 1). | Curated for the study |
| `phenotypes/molecular_diagnosis.tsv` | Cell lines with an identified genetic cause, with the gene | Molecular diagnoses of the study (see Supplementary Table 1) |
| `mouse/Mouse2HumanTable.csv` | Mouse → human ortholog table | Ensembl BioMart, 26 Aug 2021 |
| `qc/WGSsummaryStats_MMAproject.tsv` | Whole-genome sequencing QC summary per sample (Picard CollectWgsMetrics / CollectAlignmentSummaryMetrics) | Study QC output, published with the original repository |
