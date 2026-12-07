# Key metabolites

## Motivation

This report was motivated by this reviewer comment regarding our
[*Nature*
publication](https://www.nature.com/articles/s41586-023-06877-w):

**Reviewer 1:** Given the extensive collection of metabolomics data
(targeted and untargeted) for so many tissues and temporal timepoints
(Figure 1C) it will be interesting to explore the changes of several key
cellular metabolites in addition to the KEGG pathways. For example, it
will be interesting to see sex- and time-specific changes in the plasma,
muscles, heart of such metabolites as glucose, pyruvate, lactate,
acetate, perhaps key intermediates of glycolysis and the TCA cycle. If
the data is available, it will be also interesting to characterize the
changes in the energy and redox ratios, i.e. ATP/ADP, NADH/NAD+ (or
individual concentrations, such as ATP). Given the central roles of
these metabolites in cellular physiology/health and multiple changes in
the corresponding metabolic pathways (\[Figure 6\]), it will be good to
present and discuss the observed metabolic changes.

``` r

library(MotrpacRatTraining6mo)
library(data.table)
library(ggplot2)
```

## Metabolites manually selected for biological relevance

First, let’s look at metabolites selected for physiological relevance in
the plasma, liver, and skeletal muscle. Heart is excluded because it is
the focus of a companion paper. Just for this section, **we will plot
the metabolites whether or not they are training-regulated**. For each
metabolite, the trajectory of the normalized sample-level data is shown
on the left, and the log fold-changes from the timewise differential
analysis are shown on the right. Multiple traces are shown if multiple
platforms measured the metabolite.

``` r

meta = data.table(METAB_FEATURE_ID_MAP)
features = c()
for(m in c("AMP","ADP","ATP","NAD+","NADH","Glucose","Pyruvic acid","Lactic acid","Oxaloacetic acid","Citric acid","Succinic acid","acetate")){
  # message(m)
  sub = meta[grepl(sprintf("^%s$",gsub("\\+","\\\\+",m)), metabolite_name, ignore.case = TRUE) | 
                     grepl(sprintf("^%s$",gsub("\\+","\\\\+",m)), metabolite_refmet, ignore.case = TRUE)]
  # sub = meta[grepl(m, metabolite_name) | grepl(m, metabolite_refmet)]
  # print(sub[,metabolite_refmet])
  if(nrow(sub) == 0){
    warning(sprintf("%s not found", m))
    next
  }
  features = c(features, m)
}
#> Warning: acetate not found
```

``` r

for(f in features){
  
  for(TISSUE in c("LIVER","SKM-GN","SKM-VL","PLASMA")){

    # sample-level data
    p = plot_feature_normalized_data(feature_ID=f, 
                                     assay="METAB",
                                     tissue=TISSUE,
                                     add_adj_p=TRUE, 
                                     facet_by_sex=TRUE)
    if(!is.null(p)){
      print(p)
    }else{
      next
    }
    
    # log fold-changes
    p = plot_feature_logfc(feature_ID=f, 
                           assay="METAB",
                           tissue=TISSUE,
                           facet_by_sex=TRUE)
    if(!is.null(p)){
      print(p)
    }
  }
}
#> Multiple features correspond to 'METAB;LIVER;AMP'. Plotting them together.
#> Adding differential analysis p-value...
#> 'METAB;SKM-GN;AMP' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-GN normalized data from METAB_NORM_DATA_FLAT
#> Multiple features correspond to 'METAB;SKM-GN;AMP'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_SKMGN_DA_METAREG
#> METAB_SKMGN_DA_METAREG
#> 'METAB;SKM-VL;AMP' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-VL normalized data from METAB_NORM_DATA_FLAT
#> Warning in plot_feature_normalized_data(feature_ID = f, assay = "METAB", :
#> 'AMP' not found in the METAB SKM-VL sample-level data.
#> Multiple features correspond to 'METAB;PLASMA;AMP'. Plotting them together.
#> Adding differential analysis p-value...
#> 'METAB;LIVER;ADP' is not a training-regulated feature. Looking in all sample-level data.
#> METAB LIVER normalized data from METAB_NORM_DATA_FLAT
#> Multiple features correspond to 'METAB;LIVER;ADP'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_LIVER_DA_METAREG
#> METAB_LIVER_DA_METAREG
#> 'METAB;SKM-GN;ADP' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-GN normalized data from METAB_NORM_DATA_FLAT
#> Multiple features correspond to 'METAB;SKM-GN;ADP'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_SKMGN_DA_METAREG
#> METAB_SKMGN_DA_METAREG
#> 'METAB;SKM-VL;ADP' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-VL normalized data from METAB_NORM_DATA_FLAT
#> Warning in plot_feature_normalized_data(feature_ID = f, assay = "METAB", :
#> 'ADP' not found in the METAB SKM-VL sample-level data.
#> 'METAB;PLASMA;ADP' is not a training-regulated feature. Looking in all sample-level data.
#> METAB PLASMA normalized data from METAB_NORM_DATA_FLAT
#> Warning in plot_feature_normalized_data(feature_ID = f, assay = "METAB", :
#> 'ADP' not found in the METAB PLASMA sample-level data.
#> 'METAB;LIVER;ATP' is not a training-regulated feature. Looking in all sample-level data.
#> METAB LIVER normalized data from METAB_NORM_DATA_FLAT
#> Multiple features correspond to 'METAB;LIVER;ATP'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_LIVER_DA_METAREG
#> METAB_LIVER_DA_METAREG
#> 'METAB;SKM-GN;ATP' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-GN normalized data from METAB_NORM_DATA_FLAT
#> Multiple features correspond to 'METAB;SKM-GN;ATP'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_SKMGN_DA_METAREG
#> METAB_SKMGN_DA_METAREG
#> 'METAB;SKM-VL;ATP' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-VL normalized data from METAB_NORM_DATA_FLAT
#> Warning in plot_feature_normalized_data(feature_ID = f, assay = "METAB", :
#> 'ATP' not found in the METAB SKM-VL sample-level data.
#> 'METAB;PLASMA;ATP' is not a training-regulated feature. Looking in all sample-level data.
#> METAB PLASMA normalized data from METAB_NORM_DATA_FLAT
#> Warning in plot_feature_normalized_data(feature_ID = f, assay = "METAB", :
#> 'ATP' not found in the METAB PLASMA sample-level data.
#> 'METAB;LIVER;NAD+' is not a training-regulated feature. Looking in all sample-level data.
#> METAB LIVER normalized data from METAB_NORM_DATA_FLAT
#> Multiple features correspond to 'METAB;LIVER;NAD+'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_LIVER_DA_METAREG
#> METAB_LIVER_DA_METAREG
#> Multiple features correspond to 'METAB;SKM-GN;NAD+'. Plotting them together.
#> Adding differential analysis p-value...
#> 'METAB;SKM-VL;NAD+' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-VL normalized data from METAB_NORM_DATA_FLAT
#> Warning in plot_feature_normalized_data(feature_ID = f, assay = "METAB", :
#> 'NAD+' not found in the METAB SKM-VL sample-level data.
#> 'METAB;PLASMA;NAD+' is not a training-regulated feature. Looking in all sample-level data.
#> METAB PLASMA normalized data from METAB_NORM_DATA_FLAT
#> Warning in plot_feature_normalized_data(feature_ID = f, assay = "METAB", :
#> 'NAD+' not found in the METAB PLASMA sample-level data.
#> 'METAB;LIVER;NADH' is not a training-regulated feature. Looking in all sample-level data.
#> METAB LIVER normalized data from METAB_NORM_DATA_FLAT
#> Multiple features correspond to 'METAB;LIVER;NADH'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_LIVER_DA_METAREG
#> METAB_LIVER_DA_METAREG
#> 'METAB;SKM-GN;NADH' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-GN normalized data from METAB_NORM_DATA_FLAT
#> Multiple features correspond to 'METAB;SKM-GN;NADH'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_SKMGN_DA_METAREG
#> METAB_SKMGN_DA_METAREG
#> 'METAB;SKM-VL;NADH' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-VL normalized data from METAB_NORM_DATA_FLAT
#> Warning in plot_feature_normalized_data(feature_ID = f, assay = "METAB", :
#> 'NADH' not found in the METAB SKM-VL sample-level data.
#> 'METAB;PLASMA;NADH' is not a training-regulated feature. Looking in all sample-level data.
#> METAB PLASMA normalized data from METAB_NORM_DATA_FLAT
#> Warning in plot_feature_normalized_data(feature_ID = f, assay = "METAB", :
#> 'NADH' not found in the METAB PLASMA sample-level data.
#> 'METAB;LIVER;glucose' is not a training-regulated feature. Looking in all sample-level data.
#> METAB LIVER normalized data from METAB_NORM_DATA_FLAT
#> Multiple features correspond to 'METAB;LIVER;glucose'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_LIVER_DA_METAREG
#> METAB_LIVER_DA_METAREG
#> 'METAB;SKM-GN;glucose' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-GN normalized data from METAB_NORM_DATA_FLAT
#> Multiple features correspond to 'METAB;SKM-GN;glucose'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_SKMGN_DA_METAREG
#> METAB_SKMGN_DA_METAREG
#> 'METAB;SKM-VL;glucose' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-VL normalized data from METAB_NORM_DATA_FLAT
#> Warning in plot_feature_normalized_data(feature_ID = f, assay = "METAB", :
#> 'glucose' not found in the METAB SKM-VL sample-level data.
#> Multiple features correspond to 'METAB;PLASMA;glucose'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_PLASMA_DA_METAREG
#> METAB_PLASMA_DA_METAREG
#> 'METAB;LIVER;pyruvate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB LIVER normalized data from METAB_NORM_DATA_FLAT
#> Adding differential analysis p-value...
#> METAB_LIVER_DA_METAREG
#> METAB_LIVER_DA_METAREG
#> 'METAB;SKM-GN;pyruvate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-GN normalized data from METAB_NORM_DATA_FLAT
#> Adding differential analysis p-value...
#> METAB_SKMGN_DA_METAREG
#> METAB_SKMGN_DA_METAREG
#> 'METAB;SKM-VL;pyruvate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-VL normalized data from METAB_NORM_DATA_FLAT
#> Warning in plot_feature_normalized_data(feature_ID = f, assay = "METAB", :
#> 'pyruvate' not found in the METAB SKM-VL sample-level data.
#> 'METAB;PLASMA;pyruvate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB PLASMA normalized data from METAB_NORM_DATA_FLAT
#> Adding differential analysis p-value...
#> METAB_PLASMA_DA_METAREG
#> METAB_PLASMA_DA_METAREG
#> Multiple features correspond to 'METAB;LIVER;Lactate'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_LIVER_DA_METAREG
#> METAB_LIVER_DA_METAREG
#> 'METAB;SKM-GN;Lactate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-GN normalized data from METAB_NORM_DATA_FLAT
#> Adding differential analysis p-value...
#> METAB_SKMGN_DA_METAREG
#> METAB_SKMGN_DA_METAREG
#> 'METAB;SKM-VL;Lactate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-VL normalized data from METAB_NORM_DATA_FLAT
#> Warning in plot_feature_normalized_data(feature_ID = f, assay = "METAB", :
#> 'Lactate' not found in the METAB SKM-VL sample-level data.
#> 'METAB;PLASMA;Lactate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB PLASMA normalized data from METAB_NORM_DATA_FLAT
#> Adding differential analysis p-value...
#> METAB_PLASMA_DA_METAREG
#> METAB_PLASMA_DA_METAREG
#> 'METAB;LIVER;Oxaloacetate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB LIVER normalized data from METAB_NORM_DATA_FLAT
#> Warning in plot_feature_normalized_data(feature_ID = f, assay = "METAB", :
#> 'Oxaloacetate' not found in the METAB LIVER sample-level data.
#> 'METAB;SKM-GN;Oxaloacetate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-GN normalized data from METAB_NORM_DATA_FLAT
#> Warning in plot_feature_normalized_data(feature_ID = f, assay = "METAB", :
#> 'Oxaloacetate' not found in the METAB SKM-GN sample-level data.
#> 'METAB;SKM-VL;Oxaloacetate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-VL normalized data from METAB_NORM_DATA_FLAT
#> Warning in plot_feature_normalized_data(feature_ID = f, assay = "METAB", :
#> 'Oxaloacetate' not found in the METAB SKM-VL sample-level data.
#> Adding differential analysis p-value...
#> 'METAB;LIVER;Citrate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB LIVER normalized data from METAB_NORM_DATA_FLAT
#> Adding differential analysis p-value...
#> METAB_LIVER_DA_METAREG
#> METAB_LIVER_DA_METAREG
#> Multiple features correspond to 'METAB;SKM-GN;Citrate'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_SKMGN_DA_METAREG
#> METAB_SKMGN_DA_METAREG
#> 'METAB;SKM-VL;Citrate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-VL normalized data from METAB_NORM_DATA_FLAT
#> Warning in plot_feature_normalized_data(feature_ID = f, assay = "METAB", :
#> 'Citrate' not found in the METAB SKM-VL sample-level data.
#> Multiple features correspond to 'METAB;PLASMA;Citrate'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_PLASMA_DA_METAREG
#> METAB_PLASMA_DA_METAREG
#> 'METAB;LIVER;Succinate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB LIVER normalized data from METAB_NORM_DATA_FLAT
#> Adding differential analysis p-value...
#> METAB_LIVER_DA_METAREG
#> METAB_LIVER_DA_METAREG
#> 'METAB;SKM-GN;Succinate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-GN normalized data from METAB_NORM_DATA_FLAT
#> Adding differential analysis p-value...
#> METAB_SKMGN_DA_METAREG
#> METAB_SKMGN_DA_METAREG
#> 'METAB;SKM-VL;Succinate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-VL normalized data from METAB_NORM_DATA_FLAT
#> Warning in plot_feature_normalized_data(feature_ID = f, assay = "METAB", :
#> 'Succinate' not found in the METAB SKM-VL sample-level data.
#> Multiple features correspond to 'METAB;PLASMA;Succinate'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_PLASMA_DA_METAREG
#> METAB_PLASMA_DA_METAREG
```

![](key_metabolites_files/figure-html/single%20metab%202-1.png)![](key_metabolites_files/figure-html/single%20metab%202-2.png)![](key_metabolites_files/figure-html/single%20metab%202-3.png)![](key_metabolites_files/figure-html/single%20metab%202-4.png)![](key_metabolites_files/figure-html/single%20metab%202-5.png)![](key_metabolites_files/figure-html/single%20metab%202-6.png)![](key_metabolites_files/figure-html/single%20metab%202-7.png)![](key_metabolites_files/figure-html/single%20metab%202-8.png)![](key_metabolites_files/figure-html/single%20metab%202-9.png)![](key_metabolites_files/figure-html/single%20metab%202-10.png)![](key_metabolites_files/figure-html/single%20metab%202-11.png)![](key_metabolites_files/figure-html/single%20metab%202-12.png)![](key_metabolites_files/figure-html/single%20metab%202-13.png)![](key_metabolites_files/figure-html/single%20metab%202-14.png)![](key_metabolites_files/figure-html/single%20metab%202-15.png)![](key_metabolites_files/figure-html/single%20metab%202-16.png)![](key_metabolites_files/figure-html/single%20metab%202-17.png)![](key_metabolites_files/figure-html/single%20metab%202-18.png)![](key_metabolites_files/figure-html/single%20metab%202-19.png)![](key_metabolites_files/figure-html/single%20metab%202-20.png)![](key_metabolites_files/figure-html/single%20metab%202-21.png)![](key_metabolites_files/figure-html/single%20metab%202-22.png)![](key_metabolites_files/figure-html/single%20metab%202-23.png)![](key_metabolites_files/figure-html/single%20metab%202-24.png)![](key_metabolites_files/figure-html/single%20metab%202-25.png)![](key_metabolites_files/figure-html/single%20metab%202-26.png)![](key_metabolites_files/figure-html/single%20metab%202-27.png)![](key_metabolites_files/figure-html/single%20metab%202-28.png)![](key_metabolites_files/figure-html/single%20metab%202-29.png)![](key_metabolites_files/figure-html/single%20metab%202-30.png)![](key_metabolites_files/figure-html/single%20metab%202-31.png)![](key_metabolites_files/figure-html/single%20metab%202-32.png)![](key_metabolites_files/figure-html/single%20metab%202-33.png)![](key_metabolites_files/figure-html/single%20metab%202-34.png)![](key_metabolites_files/figure-html/single%20metab%202-35.png)![](key_metabolites_files/figure-html/single%20metab%202-36.png)![](key_metabolites_files/figure-html/single%20metab%202-37.png)![](key_metabolites_files/figure-html/single%20metab%202-38.png)![](key_metabolites_files/figure-html/single%20metab%202-39.png)![](key_metabolites_files/figure-html/single%20metab%202-40.png)![](key_metabolites_files/figure-html/single%20metab%202-41.png)![](key_metabolites_files/figure-html/single%20metab%202-42.png)![](key_metabolites_files/figure-html/single%20metab%202-43.png)![](key_metabolites_files/figure-html/single%20metab%202-44.png)![](key_metabolites_files/figure-html/single%20metab%202-45.png)![](key_metabolites_files/figure-html/single%20metab%202-46.png)![](key_metabolites_files/figure-html/single%20metab%202-47.png)![](key_metabolites_files/figure-html/single%20metab%202-48.png)![](key_metabolites_files/figure-html/single%20metab%202-49.png)![](key_metabolites_files/figure-html/single%20metab%202-50.png)![](key_metabolites_files/figure-html/single%20metab%202-51.png)![](key_metabolites_files/figure-html/single%20metab%202-52.png)![](key_metabolites_files/figure-html/single%20metab%202-53.png)![](key_metabolites_files/figure-html/single%20metab%202-54.png)

### Meaningful ratios

Let’s also plot some meaningful ratios. Here, we calculate the ratio of
the normalized sample-level data for two metabolites in matched tissue
samples. The y-axis then presents the average ratio across samples
within a given sex and training time point, where error bars are
standard deviation.

``` r

my_plot_feature_normalized_data = function(assay = NULL, 
                                           tissue = NULL, 
                                           feature_ID = NULL, 
                                           feature = NULL, 
                                           title = NULL, 
                                           add_gene_symbol = FALSE, 
                                           facet_by_sex = FALSE, 
                                           scale_x_by_time = TRUE, 
                                           return_data = FALSE, 
                                           exclude_outliers = TRUE, 
                                           add_adj_p = FALSE){
    curr_feature = feature 
    if(is.null(curr_feature) & any(is.null(c(assay, tissue, feature_ID)))){
      stop("If 'feature' is not specified, 'assay', 'tissue', and 'feature_ID' must all be specified.")
    }
    # for metabolites, accommodate RefMet IDs
    if(is.null(curr_feature)){
      original_feature_ID = feature_ID
      if(assay == "METAB"){
        # check if feature_ID is valid 
        m = data.table(MotrpacRatTraining6moData::METAB_FEATURE_ID_MAP)
        if(!feature_ID %in% m[,feature_ID_sample_data]){
          # is it a RefMet ID?
          if(feature_ID %in% m[,metabolite_refmet]){
            # get feature_ID used in data
            feature_ID = unique(m[metabolite_refmet == feature_ID, feature_ID_sample_data])[1]
          }else{
            stop(sprintf("Feature ID '%s' not found in METAB data. See METAB_FEATURE_ID_MAP for measured metabolites.", feature_ID))
          }
        }
      }
      curr_feature = sprintf("%s;%s;%s", assay, tissue, feature_ID)
    }
  
    if(is.null(tissue)){
      splits = unname(unlist(strsplit(curr_feature, ";")))
      assay = splits[1]
      tissue = splits[2]
      feature_ID = splits[3]
      original_feature_ID = feature_ID
    }
    FEATURE_ID = feature_ID
    ASSAY = assay
    TISSUE = tissue
    FEATURE = curr_feature
    redundant_feature = FEATURE
    differential = TRUE
    training_reg = data.table::as.data.table(MotrpacRatTraining6moData::TRAINING_REGULATED_FEATURES)
    keep_looking = TRUE
    while (keep_looking) {
        if (FEATURE %in% training_reg[, feature]) 
            break
        differential = FALSE
        if (!ASSAY %in% c("METAB", "IMMUNO")) 
            break
        if (FEATURE %in% MotrpacRatTraining6moData::REPEATED_FEATURES$feature) {
            FEATURE = MotrpacRatTraining6moData::REPEATED_FEATURES$new_feature[MotrpacRatTraining6moData::REPEATED_FEATURES$feature == 
                FEATURE]
            differential = TRUE
            FEATURE_ID = MotrpacRatTraining6moData::REPEATED_FEATURES$feature_ID[MotrpacRatTraining6moData::REPEATED_FEATURES$new_feature == 
                FEATURE[1]]
            break
        }
        if (!ASSAY == "METAB") 
            break
        new_feature_id = unique(MotrpacRatTraining6moData::METAB_FEATURE_ID_MAP$feature_ID_metareg[MotrpacRatTraining6moData::METAB_FEATURE_ID_MAP$metabolite_name == 
            FEATURE_ID])
        new_feature_id = unique(new_feature_id[new_feature_id %in% 
            training_reg[assay == ASSAY & tissue == TISSUE, feature_ID]])
        if (length(new_feature_id) == 0) 
            break
        FEATURE = unique(training_reg[feature_ID == new_feature_id & 
            tissue == TISSUE & assay == ASSAY, feature])
        if (length(FEATURE) == 0) 
            break
        differential = TRUE
        keep_looking = FALSE
    }
    if (differential) {
        if (exclude_outliers) {
            all_sample_level_data = data.table::as.data.table(MotrpacRatTraining6moData::TRAINING_REGULATED_NORM_DATA_NO_OUTLIERS)
        }
        else {
            all_sample_level_data = data.table::as.data.table(MotrpacRatTraining6moData::TRAINING_REGULATED_NORM_DATA)
        }
        sample_level_data = all_sample_level_data[feature %in% 
            FEATURE]
    } else {
        message(sprintf("'%s' is not a training-regulated feature. Looking in all sample-level data.", 
            FEATURE))
        all_sample_level_data = data.table::as.data.table(load_sample_data(TISSUE, 
            ASSAY, exclude_outliers = exclude_outliers))
        if (nrow(all_sample_level_data) == 0) {
            warning(sprintf("Sample-level data for %s %s not found.", 
                ASSAY, TISSUE))
            return()
        }
        if (!FEATURE_ID %in% all_sample_level_data[, feature_ID]) {
            warning(sprintf("'%s' not found in the %s %s sample-level data.", 
                FEATURE_ID, ASSAY, TISSUE))
            return()
        }
        sample_level_data = all_sample_level_data[feature_ID == 
            FEATURE_ID]
        sample_level_data[is.na(feature), `:=`(feature, FEATURE)]
    }
    multiple_measurements = FALSE
    if (nrow(sample_level_data) > 1) {
        warning(sprintf("Multiple features correspond to '%s'. Plotting them together.", 
            redundant_feature))
        sample_level_data[, `:=`(feature, dataset)]
        multiple_measurements = TRUE
    }
    if (add_gene_symbol) {
        if (ASSAY %in% c("METHYL", "ATAC") & !differential) {
            feature_to_gene = data.table::data.table(MotrpacRatTraining6moData::FEATURE_TO_GENE)
        }
        else {
            feature_to_gene = data.table::data.table(MotrpacRatTraining6moData::FEATURE_TO_GENE_FILT)
        }
        gene_symbol = feature_to_gene[feature_ID == FEATURE_ID, 
            gene_symbol][1]
    }
    if (is.null(title)) {
        if (add_gene_symbol) {
            title = sprintf("%s (%s)", redundant_feature, gene_symbol)
        }
        else {
            title = redundant_feature
        }
    } else {
        if (add_gene_symbol) {
            title = sprintf("%s (%s)", title, gene_symbol)
        }
    }
    value_cols = colnames(sample_level_data)[grepl("^[0-9]", 
        colnames(sample_level_data))]
    melted_subset = data.table::melt(sample_level_data, id.vars = c("feature"), 
        measure.vars = value_cols, variable.name = "sample")
    melted_subset = melted_subset[!is.na(value)]
    melted_subset[, `:=`(sample, as.character(sample))]
    meta = unique(data.table::as.data.table(MotrpacRatTraining6moData::PHENO[, 
        c("group", "sex", "pid", "viallabel")]))
    meta[, `:=`(pid, as.character(pid))]
    if (all(melted_subset[, sample] %in% meta[, viallabel])) {
        col = "viallabel"
    } else if (all(melted_subset[, sample] %in% meta[, pid])) {
        col = "pid"
        meta[, `:=`(viallabel, NULL)]
        meta = unique(meta)
    } else {
        stop(sprintf("Sample names in sample-level data do not correspond to vial labels or PIDs: %s...", 
            paste(utils::head(melted_subset[, sample]), collapse = ", ")))
    }
    subset_meta = merge(melted_subset, meta, by.x = "sample", 
        by.y = col)
    bygroup = subset_meta[, list(expr = mean(value, na.rm = T), 
        sd = sd(value, na.rm = T)), by = .(sex, group, feature)]
    
    if (add_adj_p) {
      adj_p_value = NULL
      message("Adding differential analysis p-value...")
      da = plot_feature_logfc(assay = ASSAY, tissue = TISSUE, 
          feature_ID = feature_ID, add_adj_p = TRUE, return_data = TRUE)
      if (!is.null(da)) {
          adj_p_value = min(unique(da$selection_fdr), na.rm = TRUE)
      }
    }
    
    if (return_data) {
        subset_meta[,selection_fdr := adj_p_value]
        bygroup[,selection_fdr := adj_p_value]
        return(list(by_sample = as.data.frame(subset_meta),
                    by_group = as.data.frame(bygroup)))
    }
    bygroup[, `:=`(plot_group, sprintf("%s_%s", feature, sex))]
    if (multiple_measurements) {
        if (!facet_by_sex) {
            g = ggplot2::ggplot(bygroup, ggplot2::aes(x = group, 
                y = expr, group = plot_group, colour = sex)) + 
                ggplot2::geom_line(position = ggplot2::position_dodge(width = 0.3)) + 
                ggplot2::geom_point(size = 2, aes(shape = feature), 
                  position = ggplot2::position_dodge(width = 0.3)) + 
                ggplot2::geom_errorbar(ggplot2::aes(ymin = expr - 
                  sd, ymax = expr + sd), width = 0.2, position = ggplot2::position_dodge(width = 0.3)) + 
                ggplot2::theme_classic() + ggplot2::scale_colour_manual(values = c(female = MotrpacRatTraining6moData::SEX_COLORS[["F"]], 
                male = MotrpacRatTraining6moData::SEX_COLORS[["M"]])) + 
                ggplot2::labs(x = "Time trained (weeks)", y = "Normalized value", 
                  title = title) + ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, 
                size = 11), legend.title = ggplot2::element_blank(), 
                plot.subtitle = ggplot2::element_text(hjust = 0.5), 
                legend.position = "top", panel.grid.major = ggplot2::element_blank(), 
                panel.grid.minor = ggplot2::element_blank(), 
                legend.margin = ggplot2::margin(t = -5, b = -5, 
                  unit = "pt"), legend.spacing.y = ggplot2::unit(0, 
                  "pt"))
        } else {
            g = ggplot2::ggplot(bygroup, ggplot2::aes(x = group, 
                y = expr, group = plot_group)) + ggplot2::geom_line(colour = MotrpacRatTraining6moData::TISSUE_COLORS[[TISSUE]], 
                position = ggplot2::position_dodge(width = 0.3)) + 
                ggplot2::geom_point(colour = MotrpacRatTraining6moData::TISSUE_COLORS[[TISSUE]], 
                  aes(shape = feature), position = ggplot2::position_dodge(width = 0.3), 
                  size = 2) + ggplot2::geom_errorbar(aes(ymin = expr - 
                sd, ymax = expr + sd), width = 0.2, colour = MotrpacRatTraining6moData::TISSUE_COLORS[[TISSUE]], 
                position = ggplot2::position_dodge(width = 0.3)) + 
                ggplot2::theme_classic() + ggplot2::labs(x = "Time trained (weeks)", 
                y = "Normalized value", title = title) + ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, 
                size = 11), legend.title = ggplot2::element_blank(), 
                plot.subtitle = ggplot2::element_text(hjust = 0.5), 
                legend.position = "top", panel.grid.major = ggplot2::element_blank(), 
                panel.grid.minor = ggplot2::element_blank(), 
                legend.margin = ggplot2::margin(t = -5, b = -5, 
                  unit = "pt")) + ggplot2::facet_wrap(~sex)
        }
    }
    else {
        if (!facet_by_sex) {
            g = ggplot2::ggplot(bygroup, ggplot2::aes(x = group, 
                y = expr, group = plot_group, colour = sex)) + 
                ggplot2::geom_line(position = ggplot2::position_dodge(width = 0.3)) + 
                ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.3)) + 
                ggplot2::geom_errorbar(ggplot2::aes(ymin = expr - 
                  sd, ymax = expr + sd), width = 0.2, position = ggplot2::position_dodge(width = 0.3)) + 
                ggplot2::theme_classic() + ggplot2::scale_colour_manual(values = c(female = MotrpacRatTraining6moData::SEX_COLORS[["F"]], 
                male = MotrpacRatTraining6moData::SEX_COLORS[["M"]])) + 
                ggplot2::labs(x = "Time trained (weeks)", y = "Normalized value", 
                  title = title) + ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, 
                size = 11), legend.title = ggplot2::element_blank(), 
                plot.subtitle = ggplot2::element_text(hjust = 0.5), 
                legend.position = "top", panel.grid.major = ggplot2::element_blank(), 
                panel.grid.minor = ggplot2::element_blank(), 
                legend.margin = ggplot2::margin(t = -5, b = -5, 
                  unit = "pt"), legend.spacing.y = ggplot2::unit(0, 
                  "pt"))
        }
        else {
            g = ggplot2::ggplot(bygroup, ggplot2::aes(x = group, 
                y = expr, group = plot_group)) + ggplot2::geom_line(colour = MotrpacRatTraining6moData::TISSUE_COLORS[[TISSUE]]) + 
                ggplot2::geom_point(colour = MotrpacRatTraining6moData::TISSUE_COLORS[[TISSUE]]) + 
                ggplot2::geom_errorbar(aes(ymin = expr - sd, 
                  ymax = expr + sd), width = 0.2, colour = MotrpacRatTraining6moData::TISSUE_COLORS[[TISSUE]]) + 
                ggplot2::theme_classic() + ggplot2::labs(x = "Time trained (weeks)", 
                y = "Normalized value", title = title) + ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, 
                size = 11), legend.title = ggplot2::element_blank(), 
                plot.subtitle = ggplot2::element_text(hjust = 0.5), 
                legend.position = "none", panel.grid.major = ggplot2::element_blank(), 
                panel.grid.minor = ggplot2::element_blank()) + 
                ggplot2::facet_wrap(~sex)
        }
    }
    if (scale_x_by_time) {
        g = g + scale_x_discrete(limits = c("control", "1w", 
            "2w", "fill", "4w", rep("fill", 3), "8w"), labels = c("0", 
            "1", "2", "4", "8"), breaks = c("control", "1w", 
            "2w", "4w", "8w"))
    }
    else {
        g = g + scale_x_discrete(limits = c("control", "1w", 
            "2w", "4w", "8w"), labels = c("0", "1", "2", "4", 
            "8"), breaks = c("control", "1w", "2w", "4w", "8w"))
    }
    
    if (add_adj_p & !is.null(adj_p_value)) {
        subtitle = sprintf("adj. p-value: %s", signif(adj_p_value, digits = 2))
        g = g + labs(subtitle = subtitle)
    }
    
    return(g)
}
```

#### NAD+/NADH

``` r

# get all sample-level data
features = c("NADH","NAD+")
for(tissue in c("LIVER","SKM-GN","SKM-VL","PLASMA")){
  subdat = list()
  for(feat in features){
    dat = my_plot_feature_normalized_data(feature_ID=feat, 
                                         tissue=tissue,
                                         assay="METAB",
                                         add_adj_p = TRUE, 
                                         return_data = TRUE)$by_sample
    if(is.null(dat)) next
    dat$feature_ID = feat
    dat$tissue = tissue
    subdat[[feat]] = dat
  }
  # add ratio
  if(length(subdat) < 2) next
  merged = merge(subdat[[1]], subdat[[2]], by=c("sex","group","sample","tissue","feature"), 
                 suffixes = paste0("_", names(subdat)))
  merged$NAD_NADH = merged$`value_NAD+`/merged$value_NADH
  merged = data.table(merged)

  by_group = merged[,list(NAD_NADH = mean(NAD_NADH),
                          NAD_NADH_sd = sd(NAD_NADH)),
                  by=.(sex, group, feature, tissue)]
  by_group[,plotting_group := feature]
  
  for(platform in unique(by_group[,feature])){
    data_df = data.frame(by_group[feature == platform])
    g = ggplot2::ggplot(data_df, ggplot2::aes(y=NAD_NADH, x=group, group=plotting_group, color=tissue)) +
      ggplot2::geom_point(size=2, position=ggplot2::position_dodge(width=0.3)) +
      ggplot2::geom_line(position=ggplot2::position_dodge(width=0.3)) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin=NAD_NADH-NAD_NADH_sd, ymax=NAD_NADH+NAD_NADH_sd),
                             width=0.2, 
                             position=ggplot2::position_dodge(width=0.3)) +
      ggplot2::theme_classic() +
      ggplot2::geom_hline(yintercept = 0,linetype="dotted") +
      ggplot2::facet_wrap(~sex) +
      ggplot2::labs(title=sprintf("%s NAD+/NADH", tissue), x="Time trained (weeks)", y="Ratio") +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust=0.5),
                     plot.subtitle = ggplot2::element_text(hjust=0.5),
                     panel.grid.major = ggplot2::element_blank(),
                     panel.grid.minor = ggplot2::element_blank()) +
      ggplot2::scale_colour_manual(values=TISSUE_COLORS[names(TISSUE_COLORS) %in% by_group[,tissue]],
                                   name="Tissue", guide="none") +
      scale_x_discrete(limits=c('control','1w','2w','fill','4w',rep('fill',3), '8w'),
                       labels=c('0','1','2','4','8'),
                       breaks=c('control','1w','2w','4w','8w'))
    if(length(unique(by_group[,feature])) > 1){
      g = g + labs(subtitle=sprintf("Measured by %s",platform))
    }
    print(g)
  }
}
#> 'METAB;LIVER;NADH' is not a training-regulated feature. Looking in all sample-level data.
#> METAB LIVER normalized data from METAB_NORM_DATA_FLAT
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : Multiple features correspond to 'METAB;LIVER;NADH'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_LIVER_DA_METAREG
#> 'METAB;LIVER;NAD+' is not a training-regulated feature. Looking in all sample-level data.
#> METAB LIVER normalized data from METAB_NORM_DATA_FLAT
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : Multiple features correspond to 'METAB;LIVER;NAD+'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_LIVER_DA_METAREG
#> 'METAB;SKM-GN;NADH' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-GN normalized data from METAB_NORM_DATA_FLAT
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : Multiple features correspond to 'METAB;SKM-GN;NADH'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_SKMGN_DA_METAREG
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : Multiple features correspond to 'METAB;SKM-GN;NAD+'. Plotting them together.
#> Adding differential analysis p-value...
#> 'METAB;SKM-VL;NADH' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-VL normalized data from METAB_NORM_DATA_FLAT
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : 'NADH' not found in the METAB SKM-VL sample-level data.
#> 'METAB;SKM-VL;NAD+' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-VL normalized data from METAB_NORM_DATA_FLAT
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : 'NAD+' not found in the METAB SKM-VL sample-level data.
#> 'METAB;PLASMA;NADH' is not a training-regulated feature. Looking in all sample-level data.
#> METAB PLASMA normalized data from METAB_NORM_DATA_FLAT
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : 'NADH' not found in the METAB PLASMA sample-level data.
#> 'METAB;PLASMA;NAD+' is not a training-regulated feature. Looking in all sample-level data.
#> METAB PLASMA normalized data from METAB_NORM_DATA_FLAT
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : 'NAD+' not found in the METAB PLASMA sample-level data.
```

![](key_metabolites_files/figure-html/NAD/NADH-1.png)![](key_metabolites_files/figure-html/NAD/NADH-2.png)![](key_metabolites_files/figure-html/NAD/NADH-3.png)![](key_metabolites_files/figure-html/NAD/NADH-4.png)

#### Lactate/pyruvate

``` r

# get all sample-level data
features = c("Lactic acid","Pyruvic acid")
for(tissue in c("LIVER","SKM-GN","SKM-VL","PLASMA")){
  subdat = list()
  for(feat in features){
    dat = my_plot_feature_normalized_data(feature_ID=feat, 
                                          tissue=tissue,
                                          assay="METAB",
                                          add_adj_p = TRUE, 
                                          return_data = TRUE)$by_sample
    if(is.null(dat)) next
    dat$feature_ID = feat
    dat$tissue = tissue
    subdat[[feat]] = dat
  }
  # add ratio
  if(length(subdat) < 2) next
  merged = merge(subdat[[1]], subdat[[2]], by=c("sex","group","sample","tissue"), 
                 suffixes = paste0("_", names(subdat)))
  merged$lactate_pyruvate = merged$`value_Lactic acid`/merged$`value_Pyruvic acid`
  merged = data.table(merged)

  # lactate is measured on a single platform, but pyruvate is only measured on one
  by_group = merged[,list(lactate_pyruvate = mean(lactate_pyruvate),
                          lactate_pyruvate_sd = sd(lactate_pyruvate)),
                  by=.(sex, group, `feature_Lactic acid`, tissue)]
  by_group[,plotting_group := `feature_Lactic acid`]
  
  for(platform in unique(by_group[,plotting_group])){
    data_df = data.frame(by_group[plotting_group == platform])
    g = ggplot2::ggplot(data_df, ggplot2::aes(y=lactate_pyruvate, x=group, group=plotting_group, color=tissue)) +
      ggplot2::geom_point(size=2, position=ggplot2::position_dodge(width=0.3)) +
      ggplot2::geom_line(position=ggplot2::position_dodge(width=0.3)) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin=lactate_pyruvate-lactate_pyruvate_sd, ymax=lactate_pyruvate+lactate_pyruvate_sd),
                             width=0.2, 
                             position=ggplot2::position_dodge(width=0.3)) +
      ggplot2::theme_classic() +
      ggplot2::geom_hline(yintercept = 0,linetype="dotted") +
      ggplot2::facet_wrap(~sex) +
      ggplot2::labs(title=sprintf("%s lactate/pyruvate", tissue), 
                    x="Time trained (weeks)", 
                    y="Ratio") +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust=0.5),
                     plot.subtitle = ggplot2::element_text(hjust=0.5),
                     panel.grid.major = ggplot2::element_blank(),
                     panel.grid.minor = ggplot2::element_blank()) +
      ggplot2::scale_colour_manual(values=TISSUE_COLORS[names(TISSUE_COLORS) %in% by_group[,tissue]],
                                   name="Tissue",
                                   guide="none") +
      scale_x_discrete(limits=c('control','1w','2w','fill','4w',rep('fill',3), '8w'),
                       labels=c('0','1','2','4','8'),
                       breaks=c('control','1w','2w','4w','8w'))
    if(length(unique(by_group[,plotting_group])) > 1){
      g = g + labs(subtitle=sprintf("Lactate measured by %s",platform))
    }
    print(g)
  }
}
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : Multiple features correspond to 'METAB;LIVER;Lactate'. Plotting them
#> together.
#> Adding differential analysis p-value...
#> METAB_LIVER_DA_METAREG
#> 'METAB;LIVER;pyruvate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB LIVER normalized data from METAB_NORM_DATA_FLAT
#> Adding differential analysis p-value...
#> METAB_LIVER_DA_METAREG
#> 'METAB;SKM-GN;Lactate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-GN normalized data from METAB_NORM_DATA_FLAT
#> Adding differential analysis p-value...
#> METAB_SKMGN_DA_METAREG
#> 'METAB;SKM-GN;pyruvate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-GN normalized data from METAB_NORM_DATA_FLAT
#> Adding differential analysis p-value...
#> METAB_SKMGN_DA_METAREG
#> 'METAB;SKM-VL;Lactate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-VL normalized data from METAB_NORM_DATA_FLAT
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : 'Lactate' not found in the METAB SKM-VL sample-level data.
#> 'METAB;SKM-VL;pyruvate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-VL normalized data from METAB_NORM_DATA_FLAT
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : 'pyruvate' not found in the METAB SKM-VL sample-level data.
#> 'METAB;PLASMA;Lactate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB PLASMA normalized data from METAB_NORM_DATA_FLAT
#> Adding differential analysis p-value...
#> METAB_PLASMA_DA_METAREG
#> 'METAB;PLASMA;pyruvate' is not a training-regulated feature. Looking in all sample-level data.
#> METAB PLASMA normalized data from METAB_NORM_DATA_FLAT
#> Adding differential analysis p-value...
#> METAB_PLASMA_DA_METAREG
```

![](key_metabolites_files/figure-html/lactate/pyruvate-1.png)![](key_metabolites_files/figure-html/lactate/pyruvate-2.png)![](key_metabolites_files/figure-html/lactate/pyruvate-3.png)![](key_metabolites_files/figure-html/lactate/pyruvate-4.png)![](key_metabolites_files/figure-html/lactate/pyruvate-5.png)

#### AMP/ATP

``` r

# get all sample-level data
features = c("AMP","ATP")
for(tissue in c("LIVER","SKM-GN","SKM-VL","PLASMA")){
  subdat = list()
  for(feat in features){
    dat = my_plot_feature_normalized_data(feature_ID=feat, 
                                          tissue=tissue,
                                          assay="METAB",
                                          add_adj_p = TRUE, 
                                          return_data = TRUE)$by_sample
    if(is.null(dat)) next
    dat$feature_ID = feat
    dat$tissue = tissue
    subdat[[feat]] = dat
  }
  # add ratio
  if(length(subdat) < 2) next
  merged = merge(subdat[[1]], subdat[[2]], by=c("sex","group","sample","tissue","feature"), 
                 suffixes = paste0("_", names(subdat)))
  merged$amp_atp = merged$`value_AMP`/merged$`value_ATP`
  merged = data.table(merged)

  # AMP is measured on 3 platforms; ATP is measured on 2 platforms
  # just use data from overlapping platforms
  by_group = merged[,list(amp_atp = mean(amp_atp),
                          amp_atp_sd = sd(amp_atp)),
                  by=.(sex, group, tissue, feature)]
  
  for(platform in unique(by_group[,feature])){
    data_df = data.frame(by_group[feature == platform])
    g = ggplot2::ggplot(data_df, ggplot2::aes(y=amp_atp, x=group, group=feature, color=tissue)) +
      ggplot2::geom_point(size=2, position=ggplot2::position_dodge(width=0.3)) +
      ggplot2::geom_line(position=ggplot2::position_dodge(width=0.3)) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin=amp_atp-amp_atp_sd, ymax=amp_atp+amp_atp_sd),
                             width=0.2, 
                             position=ggplot2::position_dodge(width=0.3)) +
      ggplot2::theme_classic() +
      ggplot2::geom_hline(yintercept = 0,linetype="dotted") +
      ggplot2::facet_wrap(~sex) +
      ggplot2::labs(title=sprintf("%s AMP/ATP", tissue), 
                    x="Time trained (weeks)", 
                    y="Ratio") +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust=0.5),
                     plot.subtitle = ggplot2::element_text(hjust=0.5),
                     panel.grid.major = ggplot2::element_blank(),
                     panel.grid.minor = ggplot2::element_blank()) +
      ggplot2::scale_colour_manual(values=TISSUE_COLORS[names(TISSUE_COLORS) %in% by_group[,tissue]],
                                   name="Tissue",
                                   guide="none") +
      scale_x_discrete(limits=c('control','1w','2w','fill','4w',rep('fill',3), '8w'),
                       labels=c('0','1','2','4','8'),
                       breaks=c('control','1w','2w','4w','8w'))
    g = g + labs(subtitle=sprintf("Measured by %s",platform))
    print(g)
  }
}
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : Multiple features correspond to 'METAB;LIVER;AMP'. Plotting them together.
#> Adding differential analysis p-value...
#> 'METAB;LIVER;ATP' is not a training-regulated feature. Looking in all sample-level data.
#> METAB LIVER normalized data from METAB_NORM_DATA_FLAT
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : Multiple features correspond to 'METAB;LIVER;ATP'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_LIVER_DA_METAREG
#> 'METAB;SKM-GN;AMP' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-GN normalized data from METAB_NORM_DATA_FLAT
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : Multiple features correspond to 'METAB;SKM-GN;AMP'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_SKMGN_DA_METAREG
#> 'METAB;SKM-GN;ATP' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-GN normalized data from METAB_NORM_DATA_FLAT
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : Multiple features correspond to 'METAB;SKM-GN;ATP'. Plotting them together.
#> Adding differential analysis p-value...
#> METAB_SKMGN_DA_METAREG
#> 'METAB;SKM-VL;AMP' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-VL normalized data from METAB_NORM_DATA_FLAT
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : 'AMP' not found in the METAB SKM-VL sample-level data.
#> 'METAB;SKM-VL;ATP' is not a training-regulated feature. Looking in all sample-level data.
#> METAB SKM-VL normalized data from METAB_NORM_DATA_FLAT
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : 'ATP' not found in the METAB SKM-VL sample-level data.
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : Multiple features correspond to 'METAB;PLASMA;AMP'. Plotting them together.
#> Adding differential analysis p-value...
#> 'METAB;PLASMA;ATP' is not a training-regulated feature. Looking in all sample-level data.
#> METAB PLASMA normalized data from METAB_NORM_DATA_FLAT
#> Warning in my_plot_feature_normalized_data(feature_ID = feat, tissue = tissue,
#> : 'ATP' not found in the METAB PLASMA sample-level data.
```

![](key_metabolites_files/figure-html/amp/atp-1.png)![](key_metabolites_files/figure-html/amp/atp-2.png)![](key_metabolites_files/figure-html/amp/atp-3.png)![](key_metabolites_files/figure-html/amp/atp-4.png)

## Metabolites manually selected from full list of differential metabolites

Now, let’s plot individual metabolites. Each of these metabolites are
significantly training-regulated at 5% FDR. These were manually selected
as potentially interesting metabolites to highlight from the full list
of differential metabolites. For each metabolite, the trajectory of the
normalized sample-level data is shown on the left, and the log
fold-changes from the timewise differential analysis are shown on the
right. Multiple traces are shown if multiple platforms measured the
metabolite.

``` r

v1 = fread("differential_metabolites_1.txt")
v2 = fread("differential_metabolites_2.txt")
```

``` r

metabolites = v1[plot=="X", feature]

for(m in metabolites){
    
  # sample-level data
  p = plot_feature_normalized_data(feature=m, add_adj_p=TRUE, facet_by_sex=TRUE)
  if(!is.null(p)){
    print(p)
  }else{
    next
  }
  
  # log fold-changes
  p = plot_feature_logfc(feature=m, facet_by_sex=TRUE)
  if(!is.null(p)){
    print(p)
  }
}
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;BAT;Aspartic acid'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;LUNG;Aspartic acid'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;WAT-SC;Aspartic acid'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;LIVER;CAR(12:1)'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;BAT;CAR(14:1)'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;LIVER;CAR(18:1(OH))'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;HEART;CAR(4:0(OH))'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;HEART;CAR(4:0)'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;LIVER;CAR(8:0)'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;WAT-SC;CAR(8:0)'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;SKM-GN;CMP'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;KIDNEY;Cer(d18:1/16:0)'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;KIDNEY;Cortisol'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;BAT;Cytidine'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;HIPPOC;Eicosanoyl-EA'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;LUNG;Fumaric acid'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;SKM-GN;meta-reg:GMP'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;LUNG;Glucose'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;PLASMA;Glutamic acid'. Plotting them together.
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;SKM-GN;Guanosine'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;LIVER;Hypoxanthine'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;WAT-SC;Hypoxanthine'. Plotting them together.
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;WAT-SC;Isoleucine'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;LUNG;Kynurenic acid'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;BAT;LPC(16:1)'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;HEART;LPC(16:1)'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;LIVER;LPC(18:1)'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;LIVER;LPC(20:4)'. Plotting them together.
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;HEART;NAD+'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;SKM-GN;NAD+'. Plotting them together.
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;WAT-SC;NADH'. Plotting them together.
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;SKM-GN;NADP+'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;HEART;Oxoglutaric acid'. Plotting them together.
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;LUNG;PE(O-16:1/16:0)'. Plotting them together.
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;HEART;SM(d34:1)'. Plotting them together.
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;LUNG;Sphingosine 1-phosphate'. Plotting them together.
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;HIPPOC;Succinic acid'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;PLASMA;Succinic acid'. Plotting them together.
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;LIVER;Uric acid'. Plotting them together.
#> Adding differential analysis p-value...
#> Multiple features correspond to 'METAB;BAT;Xanthosine'. Plotting them together.
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
#> Adding differential analysis p-value...
```

![](key_metabolites_files/figure-html/single%20metab-1.png)![](key_metabolites_files/figure-html/single%20metab-2.png)![](key_metabolites_files/figure-html/single%20metab-3.png)![](key_metabolites_files/figure-html/single%20metab-4.png)![](key_metabolites_files/figure-html/single%20metab-5.png)![](key_metabolites_files/figure-html/single%20metab-6.png)![](key_metabolites_files/figure-html/single%20metab-7.png)![](key_metabolites_files/figure-html/single%20metab-8.png)![](key_metabolites_files/figure-html/single%20metab-9.png)![](key_metabolites_files/figure-html/single%20metab-10.png)![](key_metabolites_files/figure-html/single%20metab-11.png)![](key_metabolites_files/figure-html/single%20metab-12.png)![](key_metabolites_files/figure-html/single%20metab-13.png)![](key_metabolites_files/figure-html/single%20metab-14.png)![](key_metabolites_files/figure-html/single%20metab-15.png)![](key_metabolites_files/figure-html/single%20metab-16.png)![](key_metabolites_files/figure-html/single%20metab-17.png)![](key_metabolites_files/figure-html/single%20metab-18.png)![](key_metabolites_files/figure-html/single%20metab-19.png)![](key_metabolites_files/figure-html/single%20metab-20.png)![](key_metabolites_files/figure-html/single%20metab-21.png)![](key_metabolites_files/figure-html/single%20metab-22.png)![](key_metabolites_files/figure-html/single%20metab-23.png)![](key_metabolites_files/figure-html/single%20metab-24.png)![](key_metabolites_files/figure-html/single%20metab-25.png)![](key_metabolites_files/figure-html/single%20metab-26.png)![](key_metabolites_files/figure-html/single%20metab-27.png)![](key_metabolites_files/figure-html/single%20metab-28.png)![](key_metabolites_files/figure-html/single%20metab-29.png)![](key_metabolites_files/figure-html/single%20metab-30.png)![](key_metabolites_files/figure-html/single%20metab-31.png)![](key_metabolites_files/figure-html/single%20metab-32.png)![](key_metabolites_files/figure-html/single%20metab-33.png)![](key_metabolites_files/figure-html/single%20metab-34.png)![](key_metabolites_files/figure-html/single%20metab-35.png)![](key_metabolites_files/figure-html/single%20metab-36.png)![](key_metabolites_files/figure-html/single%20metab-37.png)![](key_metabolites_files/figure-html/single%20metab-38.png)![](key_metabolites_files/figure-html/single%20metab-39.png)![](key_metabolites_files/figure-html/single%20metab-40.png)![](key_metabolites_files/figure-html/single%20metab-41.png)![](key_metabolites_files/figure-html/single%20metab-42.png)![](key_metabolites_files/figure-html/single%20metab-43.png)![](key_metabolites_files/figure-html/single%20metab-44.png)![](key_metabolites_files/figure-html/single%20metab-45.png)![](key_metabolites_files/figure-html/single%20metab-46.png)![](key_metabolites_files/figure-html/single%20metab-47.png)![](key_metabolites_files/figure-html/single%20metab-48.png)![](key_metabolites_files/figure-html/single%20metab-49.png)![](key_metabolites_files/figure-html/single%20metab-50.png)![](key_metabolites_files/figure-html/single%20metab-51.png)![](key_metabolites_files/figure-html/single%20metab-52.png)![](key_metabolites_files/figure-html/single%20metab-53.png)![](key_metabolites_files/figure-html/single%20metab-54.png)![](key_metabolites_files/figure-html/single%20metab-55.png)![](key_metabolites_files/figure-html/single%20metab-56.png)![](key_metabolites_files/figure-html/single%20metab-57.png)![](key_metabolites_files/figure-html/single%20metab-58.png)![](key_metabolites_files/figure-html/single%20metab-59.png)![](key_metabolites_files/figure-html/single%20metab-60.png)![](key_metabolites_files/figure-html/single%20metab-61.png)![](key_metabolites_files/figure-html/single%20metab-62.png)![](key_metabolites_files/figure-html/single%20metab-63.png)![](key_metabolites_files/figure-html/single%20metab-64.png)![](key_metabolites_files/figure-html/single%20metab-65.png)![](key_metabolites_files/figure-html/single%20metab-66.png)![](key_metabolites_files/figure-html/single%20metab-67.png)![](key_metabolites_files/figure-html/single%20metab-68.png)![](key_metabolites_files/figure-html/single%20metab-69.png)![](key_metabolites_files/figure-html/single%20metab-70.png)![](key_metabolites_files/figure-html/single%20metab-71.png)![](key_metabolites_files/figure-html/single%20metab-72.png)![](key_metabolites_files/figure-html/single%20metab-73.png)![](key_metabolites_files/figure-html/single%20metab-74.png)![](key_metabolites_files/figure-html/single%20metab-75.png)![](key_metabolites_files/figure-html/single%20metab-76.png)![](key_metabolites_files/figure-html/single%20metab-77.png)![](key_metabolites_files/figure-html/single%20metab-78.png)![](key_metabolites_files/figure-html/single%20metab-79.png)![](key_metabolites_files/figure-html/single%20metab-80.png)![](key_metabolites_files/figure-html/single%20metab-81.png)![](key_metabolites_files/figure-html/single%20metab-82.png)![](key_metabolites_files/figure-html/single%20metab-83.png)![](key_metabolites_files/figure-html/single%20metab-84.png)![](key_metabolites_files/figure-html/single%20metab-85.png)![](key_metabolites_files/figure-html/single%20metab-86.png)![](key_metabolites_files/figure-html/single%20metab-87.png)![](key_metabolites_files/figure-html/single%20metab-88.png)![](key_metabolites_files/figure-html/single%20metab-89.png)![](key_metabolites_files/figure-html/single%20metab-90.png)![](key_metabolites_files/figure-html/single%20metab-91.png)![](key_metabolites_files/figure-html/single%20metab-92.png)![](key_metabolites_files/figure-html/single%20metab-93.png)![](key_metabolites_files/figure-html/single%20metab-94.png)![](key_metabolites_files/figure-html/single%20metab-95.png)![](key_metabolites_files/figure-html/single%20metab-96.png)![](key_metabolites_files/figure-html/single%20metab-97.png)![](key_metabolites_files/figure-html/single%20metab-98.png)![](key_metabolites_files/figure-html/single%20metab-99.png)![](key_metabolites_files/figure-html/single%20metab-100.png)![](key_metabolites_files/figure-html/single%20metab-101.png)![](key_metabolites_files/figure-html/single%20metab-102.png)![](key_metabolites_files/figure-html/single%20metab-103.png)![](key_metabolites_files/figure-html/single%20metab-104.png)![](key_metabolites_files/figure-html/single%20metab-105.png)![](key_metabolites_files/figure-html/single%20metab-106.png)![](key_metabolites_files/figure-html/single%20metab-107.png)![](key_metabolites_files/figure-html/single%20metab-108.png)![](key_metabolites_files/figure-html/single%20metab-109.png)![](key_metabolites_files/figure-html/single%20metab-110.png)![](key_metabolites_files/figure-html/single%20metab-111.png)![](key_metabolites_files/figure-html/single%20metab-112.png)![](key_metabolites_files/figure-html/single%20metab-113.png)![](key_metabolites_files/figure-html/single%20metab-114.png)![](key_metabolites_files/figure-html/single%20metab-115.png)![](key_metabolites_files/figure-html/single%20metab-116.png)![](key_metabolites_files/figure-html/single%20metab-117.png)![](key_metabolites_files/figure-html/single%20metab-118.png)![](key_metabolites_files/figure-html/single%20metab-119.png)![](key_metabolites_files/figure-html/single%20metab-120.png)![](key_metabolites_files/figure-html/single%20metab-121.png)![](key_metabolites_files/figure-html/single%20metab-122.png)![](key_metabolites_files/figure-html/single%20metab-123.png)![](key_metabolites_files/figure-html/single%20metab-124.png)![](key_metabolites_files/figure-html/single%20metab-125.png)![](key_metabolites_files/figure-html/single%20metab-126.png)![](key_metabolites_files/figure-html/single%20metab-127.png)![](key_metabolites_files/figure-html/single%20metab-128.png)![](key_metabolites_files/figure-html/single%20metab-129.png)![](key_metabolites_files/figure-html/single%20metab-130.png)![](key_metabolites_files/figure-html/single%20metab-131.png)![](key_metabolites_files/figure-html/single%20metab-132.png)![](key_metabolites_files/figure-html/single%20metab-133.png)![](key_metabolites_files/figure-html/single%20metab-134.png)![](key_metabolites_files/figure-html/single%20metab-135.png)![](key_metabolites_files/figure-html/single%20metab-136.png)![](key_metabolites_files/figure-html/single%20metab-137.png)![](key_metabolites_files/figure-html/single%20metab-138.png)![](key_metabolites_files/figure-html/single%20metab-139.png)![](key_metabolites_files/figure-html/single%20metab-140.png)![](key_metabolites_files/figure-html/single%20metab-141.png)![](key_metabolites_files/figure-html/single%20metab-142.png)![](key_metabolites_files/figure-html/single%20metab-143.png)![](key_metabolites_files/figure-html/single%20metab-144.png)![](key_metabolites_files/figure-html/single%20metab-145.png)![](key_metabolites_files/figure-html/single%20metab-146.png)![](key_metabolites_files/figure-html/single%20metab-147.png)![](key_metabolites_files/figure-html/single%20metab-148.png)![](key_metabolites_files/figure-html/single%20metab-149.png)![](key_metabolites_files/figure-html/single%20metab-150.png)![](key_metabolites_files/figure-html/single%20metab-151.png)![](key_metabolites_files/figure-html/single%20metab-152.png)![](key_metabolites_files/figure-html/single%20metab-153.png)![](key_metabolites_files/figure-html/single%20metab-154.png)![](key_metabolites_files/figure-html/single%20metab-155.png)![](key_metabolites_files/figure-html/single%20metab-156.png)![](key_metabolites_files/figure-html/single%20metab-157.png)![](key_metabolites_files/figure-html/single%20metab-158.png)![](key_metabolites_files/figure-html/single%20metab-159.png)![](key_metabolites_files/figure-html/single%20metab-160.png)

## Metabolites training-regulated in many tissues

Finally, let’s plot some metabolites that are differential in many
tissues. We include metabolites from above that were training-regulated
in multiple tissues as well as all metabolites that are
training-regulated in at least 8 tissues. Trajectories of log
fold-changes from the timewise differential analysis are shown, with
traces colored by tissue. The training adjusted p-values, which were
used to select differential features at 5% FDR, are indicated in the
legend.

``` r

featureIDs = unique(c(v1[plot=="X", feature_ID], v2[plot=="X", feature_ID]))
for(f in featureIDs){
  # get all training-regulated features
  features = unique(TRAINING_REGULATED_FEATURES$feature[TRAINING_REGULATED_FEATURES$feature_ID==f])
  if(length(features) <= 1){
    next
  }
  # get all logFCs
  data = list()
  for(feat in features){
    data[[feat]] = plot_feature_logfc(feature=feat, add_adj_p = TRUE, return_data = TRUE)
  }
  data = rbindlist(data)
  data[,plotting_group := paste0(tissue,feature)]
  # add adj p to legend
  data[,tissue_p := sprintf("%s (%s)", tissue, signif(selection_fdr, digits=3))]
  labels = unique(data[,tissue_p])
  names(labels) = gsub(" .*","",labels)
  
  data_df = data.frame(data)
  g = ggplot2::ggplot(data_df, ggplot2::aes(y=logFC, x=comparison_group, group=plotting_group, color=tissue)) +
    ggplot2::geom_point(size=2, position=ggplot2::position_dodge(width=0.3)) +
    ggplot2::geom_line(position=ggplot2::position_dodge(width=0.3)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin=logFC-logFC_se, ymax=logFC+logFC_se),
                           width=0.2, 
                           position=ggplot2::position_dodge(width=0.3)) +
    ggplot2::theme_classic() +
    ggplot2::geom_hline(yintercept = 0,linetype="dotted") +
    ggplot2::facet_wrap(~sex) +
    ggplot2::labs(title=f, x="Time trained (weeks)", y="Log fold-change") +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust=0.5),
                   plot.subtitle = ggplot2::element_text(hjust=0.5),
                   panel.grid.major = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank()) +
    ggplot2::scale_colour_manual(values=TISSUE_COLORS[names(TISSUE_COLORS) %in% data[,tissue]], 
                                 name="Tissue",
                                 labels=labels) +
    scale_x_discrete(limits=c('control','1w','2w','fill','4w',rep('fill',3), '8w'),
                     labels=c('0','1','2','4','8'),
                     breaks=c('control','1w','2w','4w','8w'))
  print(g)
}
```

![](key_metabolites_files/figure-html/multi-tissue-1.png)![](key_metabolites_files/figure-html/multi-tissue-2.png)![](key_metabolites_files/figure-html/multi-tissue-3.png)![](key_metabolites_files/figure-html/multi-tissue-4.png)![](key_metabolites_files/figure-html/multi-tissue-5.png)![](key_metabolites_files/figure-html/multi-tissue-6.png)![](key_metabolites_files/figure-html/multi-tissue-7.png)![](key_metabolites_files/figure-html/multi-tissue-8.png)![](key_metabolites_files/figure-html/multi-tissue-9.png)![](key_metabolites_files/figure-html/multi-tissue-10.png)![](key_metabolites_files/figure-html/multi-tissue-11.png)![](key_metabolites_files/figure-html/multi-tissue-12.png)![](key_metabolites_files/figure-html/multi-tissue-13.png)![](key_metabolites_files/figure-html/multi-tissue-14.png)![](key_metabolites_files/figure-html/multi-tissue-15.png)![](key_metabolites_files/figure-html/multi-tissue-16.png)![](key_metabolites_files/figure-html/multi-tissue-17.png)![](key_metabolites_files/figure-html/multi-tissue-18.png)![](key_metabolites_files/figure-html/multi-tissue-19.png)![](key_metabolites_files/figure-html/multi-tissue-20.png)![](key_metabolites_files/figure-html/multi-tissue-21.png)![](key_metabolites_files/figure-html/multi-tissue-22.png)![](key_metabolites_files/figure-html/multi-tissue-23.png)![](key_metabolites_files/figure-html/multi-tissue-24.png)![](key_metabolites_files/figure-html/multi-tissue-25.png)![](key_metabolites_files/figure-html/multi-tissue-26.png)![](key_metabolites_files/figure-html/multi-tissue-27.png)![](key_metabolites_files/figure-html/multi-tissue-28.png)![](key_metabolites_files/figure-html/multi-tissue-29.png)![](key_metabolites_files/figure-html/multi-tissue-30.png)![](key_metabolites_files/figure-html/multi-tissue-31.png)![](key_metabolites_files/figure-html/multi-tissue-32.png)![](key_metabolites_files/figure-html/multi-tissue-33.png)![](key_metabolites_files/figure-html/multi-tissue-34.png)![](key_metabolites_files/figure-html/multi-tissue-35.png)![](key_metabolites_files/figure-html/multi-tissue-36.png)![](key_metabolites_files/figure-html/multi-tissue-37.png)![](key_metabolites_files/figure-html/multi-tissue-38.png)![](key_metabolites_files/figure-html/multi-tissue-39.png)![](key_metabolites_files/figure-html/multi-tissue-40.png)![](key_metabolites_files/figure-html/multi-tissue-41.png)![](key_metabolites_files/figure-html/multi-tissue-42.png)![](key_metabolites_files/figure-html/multi-tissue-43.png)![](key_metabolites_files/figure-html/multi-tissue-44.png)![](key_metabolites_files/figure-html/multi-tissue-45.png)![](key_metabolites_files/figure-html/multi-tissue-46.png)![](key_metabolites_files/figure-html/multi-tissue-47.png)![](key_metabolites_files/figure-html/multi-tissue-48.png)![](key_metabolites_files/figure-html/multi-tissue-49.png)![](key_metabolites_files/figure-html/multi-tissue-50.png)![](key_metabolites_files/figure-html/multi-tissue-51.png)![](key_metabolites_files/figure-html/multi-tissue-52.png)![](key_metabolites_files/figure-html/multi-tissue-53.png)![](key_metabolites_files/figure-html/multi-tissue-54.png)![](key_metabolites_files/figure-html/multi-tissue-55.png)![](key_metabolites_files/figure-html/multi-tissue-56.png)![](key_metabolites_files/figure-html/multi-tissue-57.png)![](key_metabolites_files/figure-html/multi-tissue-58.png)![](key_metabolites_files/figure-html/multi-tissue-59.png)![](key_metabolites_files/figure-html/multi-tissue-60.png)![](key_metabolites_files/figure-html/multi-tissue-61.png)![](key_metabolites_files/figure-html/multi-tissue-62.png)![](key_metabolites_files/figure-html/multi-tissue-63.png)![](key_metabolites_files/figure-html/multi-tissue-64.png)![](key_metabolites_files/figure-html/multi-tissue-65.png)![](key_metabolites_files/figure-html/multi-tissue-66.png)![](key_metabolites_files/figure-html/multi-tissue-67.png)![](key_metabolites_files/figure-html/multi-tissue-68.png)![](key_metabolites_files/figure-html/multi-tissue-69.png)![](key_metabolites_files/figure-html/multi-tissue-70.png)![](key_metabolites_files/figure-html/multi-tissue-71.png)![](key_metabolites_files/figure-html/multi-tissue-72.png)![](key_metabolites_files/figure-html/multi-tissue-73.png)![](key_metabolites_files/figure-html/multi-tissue-74.png)![](key_metabolites_files/figure-html/multi-tissue-75.png)![](key_metabolites_files/figure-html/multi-tissue-76.png)![](key_metabolites_files/figure-html/multi-tissue-77.png)

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] ggplot2_4.0.5                   data.table_1.18.6.1            
#> [3] MotrpacRatTraining6mo_1.7.0     MotrpacRatTraining6moData_2.2.0
#> 
#> loaded via a namespace (and not attached):
#>  [1] tidyselect_1.2.1    viridisLite_0.4.3   dplyr_1.2.1        
#>  [4] farver_2.1.2        viridis_0.6.5       S7_1.0.1           
#>  [7] ggraph_2.2.2        fastmap_1.2.0       TH.data_1.1-5      
#> [10] mathjaxr_2.0-0      tweenr_2.0.3        digest_0.6.39      
#> [13] lifecycle_1.0.5     survival_3.8-12     statmod_1.5.2      
#> [16] r2r_0.1.2           magrittr_2.0.5      compiler_4.6.2     
#> [19] rlang_1.3.0         sass_0.5.0          tools_4.6.2        
#> [22] plotrix_3.8-15      igraph_2.3.4        yaml_2.3.12        
#> [25] knitr_1.52          sn_2.1.3            labeling_0.4.3     
#> [28] graphlayouts_1.3.0  htmlwidgets_1.6.4   mnormt_2.1.2       
#> [31] RColorBrewer_1.1-3  multcomp_1.4-32     withr_3.0.3        
#> [34] purrr_1.2.2         numDeriv_2016.8-1.1 BiocGenerics_0.58.1
#> [37] desc_1.4.3          grid_4.6.2          polyclip_1.10-7    
#> [40] stats4_4.6.2        multtest_2.68.0     edgeR_4.10.7       
#> [43] scales_1.4.0        MASS_7.3-66         cli_3.6.6          
#> [46] mvtnorm_1.5-0       rmarkdown_2.32      ragg_1.5.2         
#> [49] generics_0.1.4      otel_0.3.0          visNetwork_2.1.4   
#> [52] metap_1.14          cachem_1.1.0        ggforce_0.6.0      
#> [55] splines_4.6.2       vctrs_0.7.3         Matrix_1.7-6       
#> [58] sandwich_3.1-3      jsonlite_2.0.0      ggrepel_0.9.8      
#> [61] systemfonts_1.3.5   locfit_1.5-9.12     limma_3.68.5       
#> [64] tidyr_1.3.2         jquerylib_0.1.4     glue_1.8.1         
#> [67] pkgdown_2.2.1       codetools_0.2-20    gtable_0.3.6       
#> [70] tibble_3.3.1        pillar_1.11.1       htmltools_0.5.9    
#> [73] R6_2.6.1            textshaping_1.1.0   Rdpack_2.6.6       
#> [76] tidygraph_1.3.1     Biobase_2.72.0      evaluate_1.0.5     
#> [79] lattice_0.23-1      rbibutils_2.4.1     memoise_2.0.1      
#> [82] qqconf_1.3.2        TFisher_0.2.1       bslib_0.12.0       
#> [85] mutoss_0.1-14       Rcpp_1.1.2          gridExtra_2.3.1    
#> [88] xfun_0.63           fs_2.1.0            zoo_1.9-1          
#> [91] pkgconfig_2.0.3
```
