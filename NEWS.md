# MotrpacRatTraining6mo 1.7.0 (2026-12-05)

* Files that are not included in `MotrpacRatTraining6moData` are now downloaded from a CDN, `https://dphqiv9oyjcoc.cloudfront.net/`,
instead of Google Cloud Storage. This applies to the ATAC and METHYL data and feature annotations, the feature annotations
of the other omes, the differential analysis tables and the GSEA files, and to all functions that download them,
such as `get_rdata_from_url()`, `load_training_da()` and `ssGSEA2_wrapper()` (#57).
* Fix `metab_meta_regression()`, which failed with `metafor` 5 with the error
"length of 'dimnames' [1] not equal to array extent". It now finds the type of each model by argument name
instead of position. Only the table of model types (`meta_regression_models`) was affected.
* `plot_feature_normalized_data()` and `plot_feature_logfc()` draw redesigned figures.
`plot_feature_normalized_data()` shows every animal, the group mean ± SD, the number of animals per group
and the mean of the sedentary controls. With `facet_by_sex = TRUE` it also shows the control mean ± SD as a grey band
and the group means of the other sex as a dashed line.
`plot_feature_logfc()` shows ± 1 SE and the 95% confidence interval, fills the points where the graphical states
(`GRAPH_STATES`) call the feature up- or down-regulated, and writes nominal p-values below 0.05 next to the points.
In both, the title gives the tissue and assay, and the subtitle gives the training FDR (previously "adj. p-value")
and the path of the feature through the graphical states. The arguments and the data returned with
`return_data = TRUE` are unchanged. The x-axis is now continuous, so code that adds a discrete x scale to the
returned plot needs to change. The package now requires `ggplot2` 3.4.0 or later.
* `plot_feature_trajectories()` and `plot_features_per_cluster()` also draw redesigned figures.
`plot_feature_trajectories()` draws each feature as a thin grey line and the average of all features with bands
that contain the middle 50% and 90% of features. It also marks the control average, shows the average of the other sex
as a dashed line and, when all features have the same graph state at a time point, shows that state.
The subtitle gives the number of features by assay and tissue, and the y-axis label says that the values are
z-scores (with the default `center = TRUE` and `scale = TRUE`). The lines are no longer coloured by distance
to the average, so the function no longer needs `viridis` and `viridisLite`, which were removed from Suggests.
`plot_features_per_cluster()` adds a panel with the graph states in each cluster name (for graph nodes, edges
and paths), writes the number of features next to each bar and writes percentages inside the stacked bars.
The arguments and the data returned by `plot_feature_trajectories(return_data = TRUE)` are unchanged.
* Vignette: reformatted, with a new `plot_feature_normalized_data()` example. The three plots drawn with base R
graphics in the vignette now use `ggplot2`. Download links point to the CDN.
* The help page of `plot_feature_normalized_data()` now gives the correct default of `add_adj_p` (`FALSE`).
* Help pages: braces now display in `bayesian_graphical_clustering()` and `extract_tissue_sets()`, and the lists of
models in `metab_meta_regression()` and `metabolite_meta_regression()` display correctly. Links to `ATAC_DA`, `METHYL_DA`,
`ATAC_FEATURE_ANNOT` and `METHYL_FEATURE_ANNOT` point to `MotrpacRatTraining6moData`. The examples for
`metab_meta_analysis()`, `metab_meta_regression()` and `forest_plot()` run only when `metafor` is installed.
* The suggested package `repfdr` was archived on CRAN; it is now installed from its GitHub mirror, `cran/repfdr`.
* `get_peak_annotations()` now builds the TxDb object with `txdbmaker::makeTxDbFromEnsembl()`.
`makeTxDbFromEnsembl()` moved from `GenomicFeatures` to `txdbmaker`, and `GenomicFeatures` 1.64.0 (Bioconductor 3.23)
no longer has it. `txdbmaker` was added to Suggests.
* `LICENSE` now uses the two-line format that R requires. The full MIT license text is in `LICENSE.md`.
* Documentation is generated with roxygen2 8.1.2. `R CMD check` passes with no notes.
* Development: the `document` workflow uses `GITHUB_TOKEN` instead of an expired personal token,
and all workflows use `actions/checkout@v7`. The `R-CMD-check` workflow saves the installed packages
even when the check fails, so later runs do not install them again.

# MotrpacRatTraining6mo 1.6.6 (2024-09-29)

* Fix bug due to backwards incompatibility between `ggraph` 2.1.0 and 2.2.0. Require `ggraph >= 2.2.0`.

# MotrpacRatTraining6mo 1.6.5 (2023-11-08)

* Point to development version of `RCy3` from GitHub to avoid `R-CMD check` error `RCy3: Can't install dependency uchardet`. 
* Install `plotrix` from GitHub instead of CRAN to avoid `R-CMD check` warning `Requires (indirectly) orphaned package: 'plotrix'`. 
  CRAN has marked `plotrix` as orphaned. `plotrix` is a dependency for `mutoss`, which is a dependency for `metap`.
* Increment required `MotrpacRatTraining6moData` version.

# MotrpacRatTraining6mo 1.6.4 (2023-06-02)

* Bug fix in `transcript_timewise_da()` to run with limited contrasts when `tissue="VENACV"`.

# MotrpacRatTraining6mo 1.6.3 (2023-04-28)

* Create a new tag to associate with Zenodo.

# MotrpacRatTraining6mo 1.6.2 (2023-03-09)

* Bug fix in `atac_timewise_da()` and `atac_training_da()` when `n_features = Inf`. 

# MotrpacRatTraining6mo 1.6.1 (2023-02-05)  

* Accommodate RefMet IDs as feature IDs in `plot_feature_normalized_data()` and `plot_feature_logfc()`.  
* Pass the user-supplied version of the feature identifier when `plot_feature_logfc()` is called within `plot_feature_normalized_data()`.  

# MotrpacRatTraining6mo 1.6.0 (2023-01-26)

* Add functions for GSEA and PTM-SEA: `ssGSEA2_wrapper()`, `prepare_gsea_input()`, 
`prepare_ptmsea_input()`, `find_flanks()`, `load_uniprot_human_fasta()`  
* Add `extract_top_trajectories()` function. 

# MotrpacRatTraining6mo 1.5.2 (2023-01-20)

* For `enrichment_network_vis()` with argument `return_html=TRUE`, don't require GNU sed.  

# MotrpacRatTraining6mo 1.5.1 (2023-01-19)

* In `enrichment_network_vis()`, include pathway names in determination of node labels.  
* In `enrichment_network_vis()`, use `MotrpacRatTraining6moData::FEATURE_TO_GENE_FILT` as
`feature_to_gene` default instead of the unfiltered version.  
* Add more details to `enrichment_network_vis()` docs.  

# MotrpacRatTraining6mo 1.5.0 (2023-01-18)

* Add `load_feature_annotation()`.  
* Add `counts` argument to `transcript_normalize_counts()` and `atac_normalize_counts()` 
to allow user-supplied data.  
* Add `tissues`, `assays`, and `cluster` arguments to `enrichment_network_vis()` to 
provide an alternate way for users to specify results from `MotrpacRatTraining6moData::GRAPH_PW_ENRICH`.    
* Add tests for `enrichment_network_vis()`.  
* Use `signif()` instead of `round()` to display values in plot titles. 
* Add note about reproducibility issues to documentation for `transcript_normalize_counts()`.  
* Move `MotrpacRatTraining6moData` from `Imports` to `Depends`. This means `MotrpacRatTraining6moData` is also attached
(not just loaded) when `MotrpacRatTraining6mo` is attached.  
* Replace `fetch_object(name_as_string)` with `.get`, which internally uses `get(name_as_string, envir=as.environment("package:MotrpacRatTraining6moData"))`.  
* Change URLs for `load_methyl_feature_annotation()` and `load_atac_feature_annotation()`.  
* Fix bug in `plot_feature_logfc()` that prevented epigenetic features from being plotted.   
* Speed up `plot_feature_logfc()` for differential epigenetic features.  
* In `get_rdata_from_url()`, calculate log fold-change standard errors for METHYL 
differential analysis results: `logFC_se = logFC/zscore`  

# MotrpacRatTraining6mo 1.4.3 (2023-01-06)

* In `plot_feature_normalized_data()` and `plot_feature_logfc()`, handle input features that don't exist in the data.  

# MotrpacRatTraining6mo 1.4.2 (2023-01-06)

* Dodge points in `plot_feature_normalized_data()` and `plot_feature_logfc()` for readability.  
* Make `plot_feature_normalized_data()` and `plot_feature_logfc()` more accommodating of features with multiple measurements.  
* Add `add_adj_p` parameter to `plot_feature_normalized_data()`.  
* Add `return_data` parameter to `plot_feature_logfc()`. 
* Return NULL instead of error if data doesn't exist for plotting `plot_feature_normalized_data()` in loops. 

# MotrpacRatTraining6mo 1.4.1 (2023-01-05)

* Fix `custom_cluster_pathway_enrichment()` to accept a list of lists as input. 
* Use filtered feature-to-gene map to perform pathway enrichment. 
* In `cluster_pathway_enrichment()`, remove pathway enrichments driven by a single gene
for consistency with the landscape paper.   

# MotrpacRatTraining6mo 1.4.0 (2023-01-05)

* Add `gene_pathway_enrichment()` (wrapper for `gprofiler2::gost()`). 
* Add example to "Get Started" vignette. 

# MotrpacRatTraining6mo 1.3.0 (2023-01-04)

* Add `df_to_numeric()` to easily format data frames. 
* Add `plot_feature_normalized_data()` to plot normalized sample-level data for a single feature. 
* Add `plot_feature_logfc()` to plot differential analysis results for a single feature. 
* Add more examples and screenshots to the "Get Started" vignette.  

# MotrpacRatTraining6mo 1.2.0 (2022-12-27)

* Add functions to perform meta-analysis and meta-regression of redundant metabolites. 
* Add `load_training_da()` to load training summary statistics from GSC.  
* Retain order of input vial labels in result of `viallabel_to_pid()`.  
 
# MotrpacRatTraining6mo 1.1.1 (2022-11-09)

* Use `MotrpacRatTraining6moData::TRAINING_REGULATED_NORM_DATA` 
and add a `training_regulated_only` argument to speed up `plot_feature_trajectories()` 
* Fix bugs in `get_tree_plot_for_tissue()` and `get_trajectory_sizes_from_edge_sets()`
* Add `scale` argument to `call_pca_outliers()` (default `TRUE`)  
* Set default values for arguments `plot` and `verbose` in `call_pca_outliers()` (default `TRUE`)  

# MotrpacRatTraining6mo 1.1.0 (2022-10-10)

* Add `atac_call_outliers()` 
* Bug fix in `atac_prep_data()` 

# MotrpacRatTraining6mo 1.0.2 (2022-10-08)

* Use a hashmap to speed up calculation of similarity scores in `enrichment_network_viz()` (thanks, Jay Yu)
* Improve `visInteraction` settings in `enrichment_network_viz()`, i.e., show edges on zoom and slow down zoom
* Don't run memory-intensive examples and vignette code blocks to prevent GitHub Actions OOM error

# MotrpacRatTraining6mo 1.0.1 (2022-09-21)

* Bug fixes in `transcript_timewise_da()` and `transcript_prep_data()`   
* Keep examples from printing too much output   
* Rename `tutorial.Rmd` to `MotrpacRatTraining6mo`   
* Add `@keywords internal` to functions that are not exported   

# MotrpacRatTraining6mo 1.0.0 (2022-09-20)

First release
