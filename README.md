# plodia-nutrition-virus-transcriptomics
Analysis code for transcriptomic responses to baculovirus infection in Plodia interpunctella under contrasting nutritional environments, examining how resource availability reorganizes host antiviral transcriptional programs.

## Study overview
Host-pathogen interactions are strongly influenced by environmental conditions. This project analyzes a microarray dataset examining how nutritional environment shapes the transcriptional response of *Plodia interpunctella* larvae following infection with *Plodia interpunctella granulosis virus* (PiGV).

The analysis identifies coordinated transcriptional modules and evaluates how resource availability reorganizes host physiological programs during infection.

## Analysis workflow
The analysis pipeline is organized into numbered scripts that should be run in the following order:
1. `R_QC_microarray.R`  
   Import raw Agilent two-color microarray data, perform quality control, background correction, and normalization. Excludes low-quality arrays based on A-value correlation.
2. `R_00_config.R`  
   Define shared configuration, file paths, analysis constants, and plotting defaults used by downstream scripts.
3. `R_01_load_inputs.R`  
   Load and validate QC-normalized data and sample metadata.
4. `R_02_design_matrix.R`  
   Construct the loop design matrix for two-color microarray analysis using limma's modelMatrix approach.
5. `R_03_contrasts.R`  
   Define virus-vs-control contrasts for each diet × time combination.
6. `R_04_limma_fit.R`  
   Fit limma linear models, apply empirical Bayes moderation, and extract differential expression results across all contrasts.
7. `R_05_reporting_barplot.R`  
   Summarize DEP counts per contrast, visualize diet overlap, compute Jaccard similarity between dietary conditions, and export annotated differential-expression results.
8. `R_06_select_DEGs_for_clustering.R`  
   Define the DEP universe for clustering as the union of significant probes across all contrasts.
9. `R_07_cluster_k_sweep.R`
    Evaluate hierarchical clustering solutions across k = 2–5 using silhouette width and within-cluster SSE, and assess bootstrap stability of the chosen k = 4 solution.
10. `R_08_clustering_all_contrasts.R`
    Assign DEPs to four expression clusters using hierarchical clustering with stabilized cluster labels anchored to a biological reference contrast.
11. `R_08b_annotate_clusters.R`
    Map cluster assignments to *Drosophila melanogaster* orthologs via DIAMOND BLASTP results and build the master probe annotation table.

→ Terminal: `diamond_blastp.sh`
Build a DIAMOND database from the *D. melanogaster* UniProt reference proteome and run BLASTP to map *P. interpunctella* protein sequences to their best *Drosophila* ortholog. Produces `plodia_to_dmel.tsv`, required by the next step. See `diamond_blastp.sh` for full commands.
    
12. `R_09_enrichment_GO_clusters.R`
    Perform GO enrichment analysis for each expression cluster using g:Profiler against a custom microarray background.
13. `R_10_cluster_summaries.R`
    Compute cluster-level trajectory summaries and generate mean ± 95% CI expression plots across diet × time.
14. `R_11_immune_gene_evaluation.R`
    Identify immune-annotated probes using GO:BP immune categories and generate heatmaps of immune gene expression across diet × time contrasts.
15. `R_11b_digestion_gene_evaluation.R`
    Map digestion-related GO:BP categories onto microarray probes and build the digestion probe set added during revision.
16. `R_12_immune_pathway_dynamics.R`
    Summarize immune gene dynamics using gene-blocked linear models and test for diet-dependent effects across GO immune categories.
17. `R_12b_digestion_pathway_dynamics.R`
    Visualize digestion-related expression trajectories and test diet × time, phase, diet-main, and variance effects by digestion category.
18. `R_check_proteolysis_gene_identity.R`
    Distinguish trypsin/chymotrypsin/Jonah-family digestive proteases from the broader proteolysis GO category.
19. `R_build_digestion_supp_table.R`
    Assemble the probe-level digestion supplementary table, including digestive-protease classification for proteolysis genes.
20. `R_fill_digestion_gene_names.R`
    Fill missing gene symbols/descriptions in the final digestion supplementary table.
21. `R_13_deg_cluster_enrichment.R`
    Test whether DEPs at each diet × time contrast are non-randomly distributed across expression clusters using Fisher's exact tests.
22. `R_ddPCR_viral_load.R`
    Analyze pooled-larva ddPCR measurements as an independent viral-load validation, normalize viral signal by DNA input and pool size, flag saturated/near-zero wells, and compare viral-load dynamics with DEP counts across the infection time course. Uses `data/processed/ddpcr_data.csv` and produces the viral-load supplementary figure.

## Experimental metadata
The diet formulations reported in Supplementary Table S9 are provided in:
- `data/metadata/diet_composition.csv`
- `data/metadata/cereal_mix_composition.csv`

These files are manually curated experimental metadata rather than analysis outputs.

## External annotation inputs
The ortholog-annotation step (`R:08b_annotate_clusters.R`) uses the array probe annotation file `A-MTAB-618_comments.txt` and the DIAMOND best-hit table `plodia_to_dmel.tsv`. The DIAMOND table is generated by `scripts/diamond_blastp.sh` from the *Plodia interpunctella* protein FASTA and the *Drosophila melanogaster* UniProt reference proteome. The script writes the resulting table to `data/processed/plodia_to_dmel.tsv`.

## Computational environment
All analyses were conducted in R.
Key packages include:

- limma
- tidyverse
- cluster
- pheatmap
- fgsea
- gprofiler2

## Data availability
The raw microarray data and experimental metadata are available through the European Bioinformatics Institute ArrayExpress/BioStudies repository under accession **E-MTAB-5868**:

https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-5868

The complete annotated probe-level differential-expression results are archived on Zenodo:

**DOI:** https://doi.org/10.5281/zenodo.24667009  
**Record:** https://zenodo.org/records/24667009

The Zenodo workbook contains:
- `Significant_DEPs`: all probe × contrast results with BH-adjusted *P* < 0.05.
- `All_probes_high`: complete results for the high-resource diet.
- `All_probes_low`: complete results for the low-resource diet.

The processed-results workbook is named `E-MTAB-5868_differential_expression_results.xlsx` and is generated by `R:05_reporting_barplot.R`.

The ddPCR viral-load validation data used for the supplementary analysis are provided in `data/processed/ddpcr_data.csv`. These measurements are analyzed by `scripts/R_ddPCR_viral_load.R`, which generates the per-larva viral-load plot and the combined viral-load/DEP supplementary figure.
