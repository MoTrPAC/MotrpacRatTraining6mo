# Package index

## Load data

Load data and analysis results used in the publication

- [`list_available_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/list_available_data.md)
  : List available data

### Load sample-level molecular data

- [`load_sample_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_sample_data.md)
  : Load sample-level data
- [`combine_normalized_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/combine_normalized_data.md)
  : Combine normalized sample-level data
- [`plot_feature_normalized_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_normalized_data.md)
  : Plot sample-level data for a feature

### Load feature-level annotation

- [`load_feature_annotation()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_feature_annotation.md)
  : Load feature annotation
- [`load_atac_feature_annotation()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_atac_feature_annotation.md)
  : Load ATAC feature annotation
- [`load_methyl_feature_annotation()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_methyl_feature_annotation.md)
  : Load METHYL feature annotation

### Load differential analysis results

- [`combine_da_results()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/combine_da_results.md)
  : Combine differential analysis results
- [`load_training_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_training_da.md)
  : Load training differential analysis results
- [`load_metab_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_metab_da.md)
  : Load metabolomics differential analysis
- [`plot_feature_logfc()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_logfc.md)
  : Plot differential analysis results for a feature

### Load epigenetic data

Load full epigenetic datasets from Google Cloud Storage

- [`load_epigen_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_epigen_da.md)
  : Load epigenetic differential analysis results
- [`load_methyl_raw_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_methyl_raw_data.md)
  : Load raw METHYL data

### Load data from GCS

Download and read in RData or text files from Google Cloud Storage

- [`get_file_from_url()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/get_file_from_url.md)
  : Load a file from a URL
- [`get_rdata_from_url()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/get_rdata_from_url.md)
  : Load RData from a URL

## Perform differential analysis

### Wrapper functions

Main functions to perform differential analysis for each data type

- [`atac_timewise_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/atac_timewise_da.md)
  : ATAC-seq timewise differential analysis
- [`atac_training_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/atac_training_da.md)
  : ATAC-seq training differential analysis
- [`immuno_timewise_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/immuno_timewise_da.md)
  : Immunoassay timewise differential analysis
- [`immuno_training_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/immuno_training_da.md)
  : Immunoassay training differential analysis
- [`metab_timewise_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/metab_timewise_da.md)
  : Metabolomics timewise differential analysis
- [`metab_training_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/metab_training_da.md)
  : Metabolomics training differential analysis
- [`metab_meta_regression()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/metab_meta_regression.md)
  : Metabolomics meta-regression
- [`proteomics_timewise_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/proteomics_timewise_da.md)
  : Proteomics timewise differential analysis
- [`proteomics_training_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/proteomics_training_da.md)
  : Proteomics training differential analysis
- [`rrbs_differential_analysis()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/rrbs_differential_analysis.md)
  : RRBS differential anlaysis
- [`transcript_timewise_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/transcript_timewise_da.md)
  : RNA-seq timewise differential analysis
- [`transcript_training_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/transcript_training_da.md)
  : RNA-seq training differential analysis

### Ancillary functions

Ancillary functions used within or after the above wrapper functions

- [`atac_prep_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/atac_prep_data.md)
  : Prepare ATAC-seq dataset

- [`analyze_tile()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/analyze_tile.md)
  : Analyze genome tiles

- [`fix_covariates()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/fix_covariates.md)
  : Format covariates for differential analysis

- [`merge_sites_by_clusters()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/merge_sites_by_clusters.md)
  : Merge sites by cluster

- [`run_deseq()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/run_deseq.md)
  :

  Wrapper for
  [`DESeq2::DESeq()`](https://rdrr.io/pkg/DESeq2/man/DESeq.html)

- [`transcript_prep_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/transcript_prep_data.md)
  : Preprocess RNA-seq data

- [`merge_two_dea_dfs()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/merge_two_dea_dfs.md)
  : Concatenate data frames

- [`metabolite_meta_regression()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/metabolite_meta_regression.md)
  : Meta-regression for a metabolite

- [`forest_plot()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/forest_plot.md)
  : Print forest plot

### Metabolomics meta-analysis

Functions used to perform metabolomics meta-analysis, which was
abandoned in favor of meta-regression.

- [`metab_meta_analysis()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/metab_meta_analysis.md)
  : Metabolomics timewise meta-analysis

## Graphical clustering

Perform and explore the Bayesian graphical clustering analysis
effectively used to transforms continuous z-scores (normalized effect
sizes) into discrete states to summarize trajectories of differential
features in a graph.

### Perform Bayesian graphical clustering

- [`bayesian_graphical_clustering()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/bayesian_graphical_clustering.md)
  : Bayesian graphical clustering

- [`repfdr_wrapper()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/repfdr_wrapper.md)
  :

  `repfdr` wrapper

### Extract graphical clusters

- [`extract_top_trajectories()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/extract_top_trajectories.md)
  : Extract top trajectories
- [`extract_main_clusters()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/extract_main_clusters.md)
  : Extract main graphical clusters
- [`get_all_trajectories()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/get_all_trajectories.md)
  : Remove all non-empty trajectories
- [`extract_tissue_sets()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/extract_tissue_sets.md)
  : An auxiliary function for getting the top analyte sets for a set of
  tissues.
- [`filter_edge_sets_by_trajectories()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/filter_edge_sets_by_trajectories.md)
  : Filter edge sets to largest trajectories
- [`get_trajectory_sizes_from_edge_sets()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/get_trajectory_sizes_from_edge_sets.md)
  : Get trajectory sizes
- [`limit_sets_by_regex()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/limit_sets_by_regex.md)
  : Reduce a list of sets by a regex

### Plot graphical clusters

- [`get_tree_plot_for_tissue()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/get_tree_plot_for_tissue.md)
  : Graph representation of feature trajectories
- [`plot_features_per_cluster()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_features_per_cluster.md)
  : Plot feature composition of clusters
- [`plot_feature_trajectories()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_trajectories.md)
  : Plot feature trajectories

## Pathway enrichment

### Perform pathway enrichment analysis

- [`cluster_pathway_enrichment()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/cluster_pathway_enrichment.md)
  : Pathway enrichment for graphical clusters
- [`custom_cluster_pathway_enrichment()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/custom_cluster_pathway_enrichment.md)
  : Custom pathway enrichment for graphical clusters
- [`gene_pathway_enrichment()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/gene_pathway_enrichment.md)
  : Gene pathway enrichment
- [`run_fella()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/run_fella.md)
  : Metabolomics pathway enrichment
- [`make_kegg_db()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/make_kegg_db.md)
  : Make KEGG database

### Visualize pathway enrichment results

- [`enrichment_network_vis()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/enrichment_network_vis.md)
  : Pathway enrichment network
- [`check_cluster_res_format()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/check_cluster_res_format.md)
  : Check clustering results format

### Perform ssGSEA2 and PTM-SEA

- [`ssGSEA2_wrapper()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/ssGSEA2_wrapper.md)
  : Run ssGSEA2 or PTM-SEA
- [`prepare_gsea_input()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/prepare_gsea_input.md)
  : Prepare GCT file for GSEA
- [`prepare_ptmsea_input()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/prepare_ptmsea_input.md)
  : Prepare PTM-SEA input
- [`load_uniprot_human_fasta()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_uniprot_human_fasta.md)
  : Load UniProt human canonical protein FASTA file
- [`find_flanks()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/find_flanks.md)
  : Find human flanks

## Manipulate data

### Normalize data

- [`atac_normalize_counts()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/atac_normalize_counts.md)
  : Filter and normalize raw ATAC-seq counts
- [`transcript_normalize_counts()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/transcript_normalize_counts.md)
  : Filter and normalize raw RNA-seq counts

### Call sample outliers

Call sample outliers in principal component space

- [`call_pca_outliers()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/call_pca_outliers.md)
  : Call PCA outliers
- [`plot_pcs()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_pcs.md)
  : Plot 2D scatter plot of principal components
- [`atac_call_outliers()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/atac_call_outliers.md)
  : Call ATAC-seq sample outliers
- [`transcript_call_outliers()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/transcript_call_outliers.md)
  : Call RNA-seq sample outliers

### Miscellaneous

- [`get_peak_annotations()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/get_peak_annotations.md)
  : Get genomic peak annotations
- [`filter_outliers()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/filter_outliers.md)
  : Filter outliers
- [`viallabel_to_pid()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/viallabel_to_pid.md)
  : Map vial labels to PIDs
- [`df_to_numeric()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/df_to_numeric.md)
  : Make data frame numeric only

## Built-in data objects

- [`STOPWORDS`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/STOPWORDS.md)
  : Stop words
