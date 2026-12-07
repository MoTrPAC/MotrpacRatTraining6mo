# Changelog

## MotrpacRatTraining6mo 1.7.0 (2026-12-05)

- Files that are not included in `MotrpacRatTraining6moData` are now
  downloaded from a CDN, `https://dphqiv9oyjcoc.cloudfront.net/`,
  instead of Google Cloud Storage. This applies to the ATAC and METHYL
  data and feature annotations, the feature annotations of the other
  omes, the differential analysis tables and the GSEA files, and to all
  functions that download them, such as
  [`get_rdata_from_url()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/get_rdata_from_url.md),
  [`load_training_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_training_da.md)
  and
  [`ssGSEA2_wrapper()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/ssGSEA2_wrapper.md)
  ([\#57](https://github.com/MoTrPAC/MotrpacRatTraining6mo/issues/57)).
- Fix
  [`metab_meta_regression()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/metab_meta_regression.md),
  which failed with `metafor` 5 with the error “length of ‘dimnames’
  \[1\] not equal to array extent”. It now finds the type of each model
  by argument name instead of position. Only the table of model types
  (`meta_regression_models`) was affected.
- [`plot_feature_normalized_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_normalized_data.md)
  and
  [`plot_feature_logfc()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_logfc.md)
  draw redesigned figures.
  [`plot_feature_normalized_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_normalized_data.md)
  shows every animal, the group mean ± SD, the number of animals per
  group and the mean of the sedentary controls. With
  `facet_by_sex = TRUE` it also shows the control mean ± SD as a grey
  band and the group means of the other sex as a dashed line.
  [`plot_feature_logfc()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_logfc.md)
  shows ± 1 SE and the 95% confidence interval, fills the points where
  the graphical states (`GRAPH_STATES`) call the feature up- or
  down-regulated, and writes nominal p-values below 0.05 next to the
  points. In both, the title gives the tissue and assay, and the
  subtitle gives the training FDR (previously “adj. p-value”) and the
  path of the feature through the graphical states. The arguments and
  the data returned with `return_data = TRUE` are unchanged. The x-axis
  is now continuous, so code that adds a discrete x scale to the
  returned plot needs to change. The package now requires `ggplot2`
  3.4.0 or later.
- [`plot_feature_trajectories()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_trajectories.md)
  and
  [`plot_features_per_cluster()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_features_per_cluster.md)
  also draw redesigned figures.
  [`plot_feature_trajectories()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_trajectories.md)
  draws each feature as a thin grey line and the average of all features
  with bands that contain the middle 50% and 90% of features. It also
  marks the control average, shows the average of the other sex as a
  dashed line and, when all features have the same graph state at a time
  point, shows that state. The subtitle gives the number of features by
  assay and tissue, and the y-axis label says that the values are
  z-scores (with the default `center = TRUE` and `scale = TRUE`). The
  lines are no longer coloured by distance to the average, so the
  function no longer needs `viridis` and `viridisLite`, which were
  removed from Suggests.
  [`plot_features_per_cluster()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_features_per_cluster.md)
  adds a panel with the graph states in each cluster name (for graph
  nodes, edges and paths), writes the number of features next to each
  bar and writes percentages inside the stacked bars. The arguments and
  the data returned by `plot_feature_trajectories(return_data = TRUE)`
  are unchanged.
- Vignette: reformatted, with a new
  [`plot_feature_normalized_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_normalized_data.md)
  example. The three plots drawn with base R graphics in the vignette
  now use `ggplot2`. Download links point to the CDN.
- The help page of
  [`plot_feature_normalized_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_normalized_data.md)
  now gives the correct default of `add_adj_p` (`FALSE`).
- Help pages: braces now display in
  [`bayesian_graphical_clustering()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/bayesian_graphical_clustering.md)
  and
  [`extract_tissue_sets()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/extract_tissue_sets.md),
  and the lists of models in
  [`metab_meta_regression()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/metab_meta_regression.md)
  and
  [`metabolite_meta_regression()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/metabolite_meta_regression.md)
  display correctly. Links to `ATAC_DA`, `METHYL_DA`,
  `ATAC_FEATURE_ANNOT` and `METHYL_FEATURE_ANNOT` point to
  `MotrpacRatTraining6moData`. The examples for
  [`metab_meta_analysis()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/metab_meta_analysis.md),
  [`metab_meta_regression()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/metab_meta_regression.md)
  and
  [`forest_plot()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/forest_plot.md)
  run only when `metafor` is installed.
- The suggested package `repfdr` was archived on CRAN; it is now
  installed from its GitHub mirror, `cran/repfdr`.
- [`get_peak_annotations()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/get_peak_annotations.md)
  now builds the TxDb object with
  [`txdbmaker::makeTxDbFromEnsembl()`](https://rdrr.io/pkg/txdbmaker/man/makeTxDbFromEnsembl.html).
  `makeTxDbFromEnsembl()` moved from `GenomicFeatures` to `txdbmaker`,
  and `GenomicFeatures` 1.64.0 (Bioconductor 3.23) no longer has it.
  `txdbmaker` was added to Suggests.
- `LICENSE` now uses the two-line format that R requires. The full MIT
  license text is in `LICENSE.md`.
- Documentation is generated with roxygen2 8.1.2. `R CMD check` passes
  with no notes.
- Development: the `document` workflow uses `GITHUB_TOKEN` instead of an
  expired personal token, and all workflows use `actions/checkout@v7`.
  The `R-CMD-check` workflow saves the installed packages even when the
  check fails, so later runs do not install them again.

## MotrpacRatTraining6mo 1.6.6 (2024-09-29)

- Fix bug due to backwards incompatibility between `ggraph` 2.1.0 and
  2.2.0. Require `ggraph >= 2.2.0`.

## MotrpacRatTraining6mo 1.6.5 (2023-11-08)

- Point to development version of `RCy3` from GitHub to avoid
  `R-CMD check` error `RCy3: Can't install dependency uchardet`.
- Install `plotrix` from GitHub instead of CRAN to avoid `R-CMD check`
  warning `Requires (indirectly) orphaned package: 'plotrix'`. CRAN has
  marked `plotrix` as orphaned. `plotrix` is a dependency for `mutoss`,
  which is a dependency for `metap`.
- Increment required `MotrpacRatTraining6moData` version.

## MotrpacRatTraining6mo 1.6.4 (2023-06-02)

- Bug fix in
  [`transcript_timewise_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/transcript_timewise_da.md)
  to run with limited contrasts when `tissue="VENACV"`.

## MotrpacRatTraining6mo 1.6.3 (2023-04-28)

- Create a new tag to associate with Zenodo.

## MotrpacRatTraining6mo 1.6.2 (2023-03-09)

- Bug fix in
  [`atac_timewise_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/atac_timewise_da.md)
  and
  [`atac_training_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/atac_training_da.md)
  when `n_features = Inf`.

## MotrpacRatTraining6mo 1.6.1 (2023-02-05)

- Accommodate RefMet IDs as feature IDs in
  [`plot_feature_normalized_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_normalized_data.md)
  and
  [`plot_feature_logfc()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_logfc.md).  
- Pass the user-supplied version of the feature identifier when
  [`plot_feature_logfc()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_logfc.md)
  is called within
  [`plot_feature_normalized_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_normalized_data.md).

## MotrpacRatTraining6mo 1.6.0 (2023-01-26)

- Add functions for GSEA and PTM-SEA:
  [`ssGSEA2_wrapper()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/ssGSEA2_wrapper.md),
  [`prepare_gsea_input()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/prepare_gsea_input.md),
  [`prepare_ptmsea_input()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/prepare_ptmsea_input.md),
  [`find_flanks()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/find_flanks.md),
  [`load_uniprot_human_fasta()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_uniprot_human_fasta.md)  
- Add
  [`extract_top_trajectories()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/extract_top_trajectories.md)
  function.

## MotrpacRatTraining6mo 1.5.2 (2023-01-20)

- For
  [`enrichment_network_vis()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/enrichment_network_vis.md)
  with argument `return_html=TRUE`, don’t require GNU sed.

## MotrpacRatTraining6mo 1.5.1 (2023-01-19)

- In
  [`enrichment_network_vis()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/enrichment_network_vis.md),
  include pathway names in determination of node labels.  
- In
  [`enrichment_network_vis()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/enrichment_network_vis.md),
  use
  [`MotrpacRatTraining6moData::FEATURE_TO_GENE_FILT`](https://motrpac.github.io/MotrpacRatTraining6moData/reference/FEATURE_TO_GENE_FILT.html)
  as `feature_to_gene` default instead of the unfiltered version.  
- Add more details to
  [`enrichment_network_vis()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/enrichment_network_vis.md)
  docs.

## MotrpacRatTraining6mo 1.5.0 (2023-01-18)

- Add
  [`load_feature_annotation()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_feature_annotation.md).  
- Add `counts` argument to
  [`transcript_normalize_counts()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/transcript_normalize_counts.md)
  and
  [`atac_normalize_counts()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/atac_normalize_counts.md)
  to allow user-supplied data.  
- Add `tissues`, `assays`, and `cluster` arguments to
  [`enrichment_network_vis()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/enrichment_network_vis.md)
  to provide an alternate way for users to specify results from
  [`MotrpacRatTraining6moData::GRAPH_PW_ENRICH`](https://motrpac.github.io/MotrpacRatTraining6moData/reference/GRAPH_PW_ENRICH.html).  
- Add tests for
  [`enrichment_network_vis()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/enrichment_network_vis.md).  
- Use [`signif()`](https://rdrr.io/r/base/Round.html) instead of
  [`round()`](https://rdrr.io/r/base/Round.html) to display values in
  plot titles.
- Add note about reproducibility issues to documentation for
  [`transcript_normalize_counts()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/transcript_normalize_counts.md).  
- Move `MotrpacRatTraining6moData` from `Imports` to `Depends`. This
  means `MotrpacRatTraining6moData` is also attached (not just loaded)
  when `MotrpacRatTraining6mo` is attached.  
- Replace `fetch_object(name_as_string)` with `.get`, which internally
  uses
  `get(name_as_string, envir=as.environment("package:MotrpacRatTraining6moData"))`.  
- Change URLs for
  [`load_methyl_feature_annotation()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_methyl_feature_annotation.md)
  and
  [`load_atac_feature_annotation()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_atac_feature_annotation.md).  
- Fix bug in
  [`plot_feature_logfc()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_logfc.md)
  that prevented epigenetic features from being plotted.  
- Speed up
  [`plot_feature_logfc()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_logfc.md)
  for differential epigenetic features.  
- In
  [`get_rdata_from_url()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/get_rdata_from_url.md),
  calculate log fold-change standard errors for METHYL differential
  analysis results: `logFC_se = logFC/zscore`

## MotrpacRatTraining6mo 1.4.3 (2023-01-06)

- In
  [`plot_feature_normalized_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_normalized_data.md)
  and
  [`plot_feature_logfc()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_logfc.md),
  handle input features that don’t exist in the data.

## MotrpacRatTraining6mo 1.4.2 (2023-01-06)

- Dodge points in
  [`plot_feature_normalized_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_normalized_data.md)
  and
  [`plot_feature_logfc()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_logfc.md)
  for readability.  
- Make
  [`plot_feature_normalized_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_normalized_data.md)
  and
  [`plot_feature_logfc()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_logfc.md)
  more accommodating of features with multiple measurements.  
- Add `add_adj_p` parameter to
  [`plot_feature_normalized_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_normalized_data.md).  
- Add `return_data` parameter to
  [`plot_feature_logfc()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_logfc.md).
- Return NULL instead of error if data doesn’t exist for plotting
  [`plot_feature_normalized_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_normalized_data.md)
  in loops.

## MotrpacRatTraining6mo 1.4.1 (2023-01-05)

- Fix
  [`custom_cluster_pathway_enrichment()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/custom_cluster_pathway_enrichment.md)
  to accept a list of lists as input.
- Use filtered feature-to-gene map to perform pathway enrichment.
- In
  [`cluster_pathway_enrichment()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/cluster_pathway_enrichment.md),
  remove pathway enrichments driven by a single gene for consistency
  with the landscape paper.

## MotrpacRatTraining6mo 1.4.0 (2023-01-05)

- Add
  [`gene_pathway_enrichment()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/gene_pathway_enrichment.md)
  (wrapper for
  [`gprofiler2::gost()`](https://rdrr.io/pkg/gprofiler2/man/gost.html)).
- Add example to “Get Started” vignette.

## MotrpacRatTraining6mo 1.3.0 (2023-01-04)

- Add
  [`df_to_numeric()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/df_to_numeric.md)
  to easily format data frames.
- Add
  [`plot_feature_normalized_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_normalized_data.md)
  to plot normalized sample-level data for a single feature.
- Add
  [`plot_feature_logfc()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_logfc.md)
  to plot differential analysis results for a single feature.
- Add more examples and screenshots to the “Get Started” vignette.

## MotrpacRatTraining6mo 1.2.0 (2022-12-27)

- Add functions to perform meta-analysis and meta-regression of
  redundant metabolites.
- Add
  [`load_training_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_training_da.md)
  to load training summary statistics from GSC.  
- Retain order of input vial labels in result of
  [`viallabel_to_pid()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/viallabel_to_pid.md).

## MotrpacRatTraining6mo 1.1.1 (2022-11-09)

- Use
  [`MotrpacRatTraining6moData::TRAINING_REGULATED_NORM_DATA`](https://motrpac.github.io/MotrpacRatTraining6moData/reference/TRAINING_REGULATED_NORM_DATA.html)
  and add a `training_regulated_only` argument to speed up
  [`plot_feature_trajectories()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_trajectories.md)
- Fix bugs in
  [`get_tree_plot_for_tissue()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/get_tree_plot_for_tissue.md)
  and
  [`get_trajectory_sizes_from_edge_sets()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/get_trajectory_sizes_from_edge_sets.md)
- Add `scale` argument to
  [`call_pca_outliers()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/call_pca_outliers.md)
  (default `TRUE`)  
- Set default values for arguments `plot` and `verbose` in
  [`call_pca_outliers()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/call_pca_outliers.md)
  (default `TRUE`)

## MotrpacRatTraining6mo 1.1.0 (2022-10-10)

- Add
  [`atac_call_outliers()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/atac_call_outliers.md)
- Bug fix in
  [`atac_prep_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/atac_prep_data.md)

## MotrpacRatTraining6mo 1.0.2 (2022-10-08)

- Use a hashmap to speed up calculation of similarity scores in
  `enrichment_network_viz()` (thanks, Jay Yu)
- Improve `visInteraction` settings in `enrichment_network_viz()`, i.e.,
  show edges on zoom and slow down zoom
- Don’t run memory-intensive examples and vignette code blocks to
  prevent GitHub Actions OOM error

## MotrpacRatTraining6mo 1.0.1 (2022-09-21)

- Bug fixes in
  [`transcript_timewise_da()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/transcript_timewise_da.md)
  and
  [`transcript_prep_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/transcript_prep_data.md)  
- Keep examples from printing too much output  
- Rename `tutorial.Rmd` to `MotrpacRatTraining6mo`  
- Add `@keywords internal` to functions that are not exported

## MotrpacRatTraining6mo 1.0.0 (2022-09-20)

First release
