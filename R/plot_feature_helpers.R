# Internal helpers that draw the figures of plot_feature_normalized_data(),
# plot_feature_logfc(), plot_feature_trajectories() and plot_features_per_cluster().
# The exported functions prepare the data; these functions only draw it. Not exported.

# Readable names for plot titles. Unknown abbreviations are shown as they are.
TISSUE_NAMES = c(
  "ADRNL" = "Adrenal gland",
  "BAT" = "Brown adipose tissue",
  "BLOOD" = "Whole blood",
  "COLON" = "Colon",
  "CORTEX" = "Cerebral cortex",
  "HEART" = "Heart",
  "HIPPOC" = "Hippocampus",
  "HYPOTH" = "Hypothalamus",
  "KIDNEY" = "Kidney",
  "LIVER" = "Liver",
  "LUNG" = "Lung",
  "OVARY" = "Ovaries",
  "PLASMA" = "Plasma",
  "SKM-GN" = "Gastrocnemius muscle",
  "SKM-VL" = "Vastus lateralis muscle",
  "SMLINT" = "Small intestine",
  "SPLEEN" = "Spleen",
  "TESTES" = "Testes",
  "VENACV" = "Vena cava",
  "WAT-SC" = "Subcutaneous white adipose tissue"
)
ASSAY_NAMES = c(
  "ACETYL" = "Acetyl proteomics",
  "ATAC" = "Chromatin accessibility",
  "IMMUNO" = "Multiplexed immunoassays",
  "METAB" = "Metabolomics",
  "METHYL" = "DNA methylation",
  "PHOSPHO" = "Phosphoproteomics",
  "PROT" = "Proteomics",
  "TRNSCRPT" = "Transcriptomics",
  "UBIQ" = "Ubiquityl proteomics"
)

SEX_LABELS = c(female = "Female", male = "Male")
SEX_SHAPES = c(Female = 21, Male = 23)
MEASUREMENT_SHAPES = c(21, 22, 24, 25, 23)
WEEK_LABELS = c("0", "1", "2", "4", "8")

# Shared ggplot2 theme for the feature plots
theme_motrpac = function(base_size = 11){
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.12), hjust = 0,
                                         colour = "#1a1a1a", margin = ggplot2::margin(b = 3)),
      plot.subtitle = ggplot2::element_text(size = ggplot2::rel(0.84), hjust = 0, colour = "#555555",
                                            margin = ggplot2::margin(b = 8)),
      plot.caption = ggplot2::element_text(size = ggplot2::rel(0.76), hjust = 0, colour = "#666666",
                                           lineheight = 1.15, margin = ggplot2::margin(t = 8)),
      plot.title.position = "plot",
      plot.caption.position = "plot",
      axis.title.x = ggplot2::element_text(size = ggplot2::rel(0.95), colour = "#222222",
                                           margin = ggplot2::margin(t = 7)),
      axis.title.y = ggplot2::element_text(size = ggplot2::rel(0.95), colour = "#222222",
                                           margin = ggplot2::margin(r = 7)),
      axis.text = ggplot2::element_text(colour = "#333333", size = ggplot2::rel(0.86)),
      axis.line.x = ggplot2::element_line(colour = "#888888", linewidth = 0.45),
      axis.ticks.x = ggplot2::element_line(colour = "#888888", linewidth = 0.45),
      axis.ticks.length.x = grid::unit(3.5, "pt"),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(colour = "#ebebeb", linewidth = 0.4),
      legend.position = "top",
      legend.justification = "left",
      legend.box.spacing = grid::unit(4, "pt"),
      legend.margin = ggplot2::margin(t = 0, r = 10, b = 2, l = 0),
      legend.title = ggplot2::element_text(size = ggplot2::rel(0.85), face = "bold", colour = "#333333"),
      legend.text = ggplot2::element_text(size = ggplot2::rel(0.85), colour = "#222222"),
      strip.background = ggplot2::element_rect(fill = "#f5f6f7", colour = NA),
      strip.text = ggplot2::element_text(face = "bold", size = ggplot2::rel(0.95), colour = "#1a1a1a",
                                         margin = ggplot2::margin(t = 5, b = 5)),
      panel.spacing = grid::unit(14, "pt"),
      plot.margin = ggplot2::margin(10, 12, 8, 10)
    )
}

# x positions of the five groups: spaced by time (0, 1, 2, 4, 8 weeks) or evenly
week_positions = function(scale_x_by_time){
  x = if(scale_x_by_time) c(0, 1, 2, 4, 8) else c(0, 1, 2, 3, 4)
  stats::setNames(x, c("control", "1w", "2w", "4w", "8w"))
}

tissue_colour = function(tissue){
  if(length(tissue) == 1 && tissue %in% names(MotrpacRatTraining6moData::TISSUE_COLORS)){
    return(MotrpacRatTraining6moData::TISSUE_COLORS[[tissue]])
  }
  "grey30"
}

# Horizontal offsets that spread animals with similar values side by side
# (a deterministic beeswarm), so that every animal stays visible.
spread_points = function(y, y_span, max_spread){
  n = length(y)
  dx = numeric(n)
  if(n <= 1) return(dx)
  y_tol = 0.048 * y_span
  step = max_spread / 3
  candidates = c(0, -1, 1, -2, 2, -3, 3) * step
  ord = order(y)
  ys = y[ord]
  dx_sorted = numeric(n)
  for(i in seq_len(n)[-1]){
    near = which(abs(ys[i] - ys[seq_len(i - 1)]) < y_tol)
    if(length(near) == 0) next
    hits = vapply(candidates, function(cand) sum(abs(cand - dx_sorted[near]) < 0.85 * step), numeric(1))
    dx_sorted[i] = candidates[which.min(hits)]
  }
  dx[ord] = dx_sorted
  dx
}

# Graphical states of a training-regulated feature (see GRAPH_STATES).
# Returns NULL if the feature has no states (e.g. it is not training-regulated).
get_graph_states = function(feature){
  if(length(unique(feature)) != 1) return(NULL)
  gs = as.data.frame(MotrpacRatTraining6moData::GRAPH_STATES)
  gs = gs[gs$feature == feature[1], ]
  if(nrow(gs) != 1) return(NULL)
  states = do.call(rbind, lapply(c("1w", "2w", "4w", "8w"), function(w){
    s = as.character(gs[[paste0("state_", w)]])
    f = suppressWarnings(as.integer(sub("^F(-?[01])_M(-?[01])$", "\\1", s)))
    m = suppressWarnings(as.integer(sub("^F(-?[01])_M(-?[01])$", "\\2", s)))
    data.frame(sex = c("female", "male"), group = w, state = c(f, m))
  }))
  path = as.character(gs$path)
  if(!is.na(path) && nzchar(path)){
    path = gsub("->", " -> ", gsub("_", "", gsub("[1248]w_", "", path)), fixed = TRUE)
  }else{
    path = NULL
  }
  list(states = states, path = path)
}

# Title and subtitle shared by both plots
feature_plot_labels = function(feature_label, assay, tissue, feature_ID, gene_symbol = NULL,
                               title = NULL, add_gene_symbol = FALSE, training_fdr = NULL,
                               path = NULL){
  has_gene = add_gene_symbol && length(gene_symbol) == 1 && !is.na(gene_symbol) && nzchar(gene_symbol)
  if(!is.null(title)){
    main = if(has_gene) sprintf("%s (%s)", title, gene_symbol) else title
  }else{
    id = if(has_gene) gene_symbol else feature_ID[1]
    tissue_name = if(tissue %in% names(TISSUE_NAMES)) TISSUE_NAMES[[tissue]] else tissue
    assay_name = if(assay %in% names(ASSAY_NAMES)) ASSAY_NAMES[[assay]] else assay
    main = sprintf("%s \u00b7 %s (%s)", id, tissue_name, assay_name)
  }
  parts = feature_label[1]
  if(length(training_fdr) == 1 && !is.na(training_fdr)){
    parts = c(parts, sprintf("Training FDR = %s", signif(training_fdr, 2)))
  }
  if(!is.null(path)) parts = c(parts, sprintf("Path: %s", path))
  list(title = main, subtitle = paste(parts, collapse = "  |  "))
}

# Horizontal position of each sex and measurement around its week
lane_offsets = function(sex, feature, facet_by_sex, scale_x_by_time){
  features = unique(feature)
  if(facet_by_sex){
    if(length(features) == 1) return(rep(0, length(sex)))
    off = stats::setNames(seq(-0.22, 0.22, length.out = length(features)), features)
    return(unname(off[feature]))
  }
  if(length(features) == 1){
    d = if(scale_x_by_time) 0.18 else 0.14
    return(unname(c(female = -d, male = d)[sex]))
  }
  series = unique(paste(sex, feature))
  off = stats::setNames(seq(-0.26, 0.26, length.out = length(series)), series)
  unname(off[paste(sex, feature)])
}

# Figure of plot_feature_normalized_data().
# animals: one row per animal (sex, group, feature, value)
# groups: one row per sex, group and feature (sex, group, feature, mean, sd, n)
draw_normalized_data = function(animals, groups, labels, tissue, facet_by_sex, scale_x_by_time){

  week_x = week_positions(scale_x_by_time)
  sex_cols = c(Female = MotrpacRatTraining6moData::SEX_COLORS[["F"]],
               Male = MotrpacRatTraining6moData::SEX_COLORS[["M"]])
  tissue_col = tissue_colour(tissue)

  keep = function(d) d[d$group %in% names(week_x) & d$sex %in% names(SEX_LABELS), ]
  animals = keep(as.data.frame(animals))
  groups = keep(as.data.frame(groups))
  groups$sex_label = factor(SEX_LABELS[groups$sex], levels = SEX_LABELS)
  animals$sex_label = factor(SEX_LABELS[animals$sex], levels = SEX_LABELS)

  features = unique(groups$feature)
  multi = length(features) > 1
  feature_shapes = stats::setNames(rep(MEASUREMENT_SHAPES, length.out = length(features)), features)
  n_series = if(facet_by_sex) length(features) else length(unique(paste(groups$sex, groups$feature)))

  # positions: groups in lanes, animals spread around their group
  groups$x_base = unname(week_x[groups$group])
  groups$x = groups$x_base + lane_offsets(groups$sex, groups$feature, facet_by_sex, scale_x_by_time)
  groups$series = paste(groups$sex, groups$feature)
  groups = groups[order(groups$series, groups$x), ]
  key_g = paste(groups$sex, groups$group, groups$feature)
  key_a = paste(animals$sex, animals$group, animals$feature)
  animals$x = groups$x[match(key_a, key_g)]

  if(multi){
    max_spread = min(0.06, 0.18 / n_series)
  }else if(facet_by_sex){
    max_spread = 0.14
  }else{
    max_spread = 0.48 * (if(scale_x_by_time) 0.18 else 0.14)
  }
  y_span = diff(range(c(animals$value, groups$mean - groups$sd, groups$mean + groups$sd), na.rm = TRUE))
  if(!is.finite(y_span) || y_span <= 0) y_span = 1
  animals$x_animal = animals$x
  for(k in unique(key_a)){
    i = key_a == k
    animals$x_animal[i] = animals$x[i] + spread_points(animals$value[i], y_span, max_spread)
  }

  sd_rows = groups[!is.na(groups$sd), ]
  ctrl = groups[groups$group == "control", ]
  n_total = nrow(animals)
  pt_size = if(multi) 1.45 else 1.9
  pt_alpha = if(multi) 0.35 else 0.5

  if(!facet_by_sex){
    # number of animals under each week, per sex
    present = intersect(names(SEX_LABELS), unique(groups$sex))
    tick_labels = vapply(names(week_x), function(w){
      lines = WEEK_LABELS[match(w, names(week_x))]
      for(s in present){
        ns = unique(stats::na.omit(groups$n[groups$group == w & groups$sex == s]))
        n_str = if(length(ns) == 0) "-" else if(length(ns) == 1) as.character(ns) else sprintf("%d-%d", min(ns), max(ns))
        lines = c(lines, paste0(ifelse(s == "female", "F:", "M:"), n_str))
      }
      paste(lines, collapse = "\n")
    }, character(1))

    g = ggplot2::ggplot()
    if(nrow(ctrl) > 0){
      g = g + ggplot2::geom_segment(data = ctrl,
                                    ggplot2::aes(x = 0, xend = max(week_x) + 0.35, y = mean, yend = mean, colour = sex_label),
                                    linetype = "dashed", linewidth = 0.45, alpha = 0.75, show.legend = FALSE)
    }
    animal_shape = if(multi) ggplot2::aes(shape = feature) else ggplot2::aes(shape = sex_label)
    g = g +
      ggplot2::geom_point(data = animals,
                          ggplot2::aes(x = x_animal, y = value, fill = sex_label, !!!animal_shape),
                          colour = "#3a3a3a", size = pt_size, stroke = 0.35, alpha = pt_alpha, show.legend = FALSE) +
      ggplot2::geom_linerange(data = sd_rows, ggplot2::aes(x = x, ymin = mean - sd, ymax = mean + sd),
                              colour = "#222222", linewidth = 1.45, alpha = 0.22, show.legend = FALSE) +
      ggplot2::geom_linerange(data = sd_rows, ggplot2::aes(x = x, ymin = mean - sd, ymax = mean + sd, colour = sex_label),
                              linewidth = 0.9, show.legend = FALSE) +
      ggplot2::geom_line(data = groups, ggplot2::aes(x = x, y = mean, group = series),
                         colour = "#222222", linewidth = 1.35, alpha = 0.2, show.legend = FALSE) +
      ggplot2::geom_line(data = groups, ggplot2::aes(x = x, y = mean, group = series, colour = sex_label),
                         linewidth = 0.85) +
      ggplot2::geom_point(data = groups, ggplot2::aes(x = x, y = mean, fill = sex_label, !!!animal_shape),
                          colour = "#1f1f1f", size = 3.2, stroke = 0.8) +
      ggplot2::scale_colour_manual(name = NULL, values = sex_cols, drop = TRUE) +
      ggplot2::scale_fill_manual(name = NULL, values = sex_cols, drop = TRUE)
    if(multi){
      # sex keys: filled circles in the sex colour; measurement keys: grey shapes
      g = g + ggplot2::scale_shape_manual(name = "Measurement", values = feature_shapes,
                                          guide = ggplot2::guide_legend(override.aes = list(fill = "#555555"))) +
        ggplot2::guides(fill = ggplot2::guide_legend(override.aes = list(shape = 21)))
    }else{
      g = g + ggplot2::scale_shape_manual(name = NULL, values = SEX_SHAPES, drop = TRUE)
    }
    g = g + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.07))
    caption = sprintf(paste0("Large markers: group mean \u00b1 1 SD; small points: individual animals ",
                             "(N = %d; n per group under each week).\n",
                             "Dashed lines: sedentary control mean of each sex. Each week is a different group of animals."),
                      n_total)
  }else{
    tick_labels = WEEK_LABELS
    other = groups
    other$sex_label = factor(SEX_LABELS[ifelse(other$sex == "female", "male", "female")], levels = SEX_LABELS)
    other = other[other$sex_label %in% groups$sex_label, ]
    n_panel = unique(groups[, c("sex_label", "group", "x_base")])
    n_panel$label = vapply(seq_len(nrow(n_panel)), function(i){
      v = unique(groups$n[groups$sex_label == n_panel$sex_label[i] & groups$group == n_panel$group[i]])
      if(length(v) == 1) paste0("n=", v) else sprintf("n=%d-%d", min(v), max(v))
    }, character(1))

    if(multi){
      animal_layer = ggplot2::geom_point(data = animals, ggplot2::aes(x = x_animal, y = value, shape = feature),
                                         fill = tissue_col, colour = "#3a3a3a", size = pt_size, stroke = 0.35,
                                         alpha = pt_alpha, show.legend = FALSE)
      mean_layer = ggplot2::geom_point(data = groups, ggplot2::aes(x = x, y = mean, shape = feature),
                                       fill = tissue_col, colour = "#1f1f1f", size = 3.2, stroke = 0.8)
    }else{
      animal_layer = ggplot2::geom_point(data = animals, ggplot2::aes(x = x_animal, y = value),
                                         shape = 21, fill = tissue_col, colour = "#3a3a3a", size = pt_size,
                                         stroke = 0.35, alpha = pt_alpha)
      mean_layer = ggplot2::geom_point(data = groups, ggplot2::aes(x = x, y = mean),
                                       shape = 21, fill = tissue_col, colour = "#1f1f1f", size = 3.2, stroke = 0.8)
    }
    g = ggplot2::ggplot()
    ctrl_band = ctrl[!is.na(ctrl$sd), ]
    if(nrow(ctrl_band) > 0){
      g = g + ggplot2::geom_rect(data = ctrl_band, ggplot2::aes(ymin = mean - sd, ymax = mean + sd),
                                 xmin = -Inf, xmax = Inf, fill = "#eceff2", alpha = 0.85)
    }
    if(nrow(ctrl) > 0){
      g = g + ggplot2::geom_hline(data = ctrl, ggplot2::aes(yintercept = mean),
                                  colour = "#7f8c8d", linetype = "dashed", linewidth = 0.45)
    }
    if(nrow(other) > 0){
      g = g + ggplot2::geom_line(data = other, ggplot2::aes(x = x_base, y = mean, group = series),
                                 colour = "#9aa0a6", linetype = "dashed", linewidth = 0.55)
    }
    g = g +
      animal_layer +
      ggplot2::geom_linerange(data = sd_rows, ggplot2::aes(x = x, ymin = mean - sd, ymax = mean + sd),
                              colour = "#222222", linewidth = 1.45, alpha = 0.22) +
      ggplot2::geom_linerange(data = sd_rows, ggplot2::aes(x = x, ymin = mean - sd, ymax = mean + sd),
                              colour = tissue_col, linewidth = 0.9) +
      ggplot2::geom_line(data = groups, ggplot2::aes(x = x, y = mean, group = series),
                         colour = "#222222", linewidth = 1.35, alpha = 0.2) +
      ggplot2::geom_line(data = groups, ggplot2::aes(x = x, y = mean, group = series),
                         colour = tissue_col, linewidth = 0.85) +
      mean_layer +
      ggplot2::geom_text(data = n_panel, ggplot2::aes(x = x_base, label = label), y = -Inf,
                         vjust = -0.55, size = 2.6, colour = "#555555") +
      ggplot2::facet_wrap(~sex_label, nrow = 1) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.11, 0.06)))
    if(multi){
      g = g + ggplot2::scale_shape_manual(name = "Measurement", values = feature_shapes,
                                          guide = ggplot2::guide_legend(override.aes = list(fill = tissue_col)))
    }
    caption = sprintf(paste0("Large markers: group mean \u00b1 1 SD; small points: individual animals (N = %d). ",
                             "Grey band: sedentary control mean \u00b1 1 SD.\n",
                             "Dashed grey line: group means of the other sex. Each week is a different group of animals."),
                      n_total)
  }

  g +
    ggplot2::scale_x_continuous(breaks = unname(week_x), labels = unname(tick_labels),
                                minor_breaks = NULL, expand = ggplot2::expansion(add = 0.45)) +
    ggplot2::labs(title = labels$title, subtitle = labels$subtitle,
                  x = "Time trained (weeks)", y = "Normalized value", caption = caption) +
    theme_motrpac()
}

# Figure of plot_feature_logfc().
# res: one row per sex, comparison group and feature (logFC, logFC_se, p_value),
#   including the control rows (logFC = 0) added by plot_feature_logfc()
# states: output of get_graph_states() or NULL
draw_logfc = function(res, states, labels, tissue, facet_by_sex, scale_x_by_time){

  week_x = week_positions(scale_x_by_time)
  sex_cols = c(Female = MotrpacRatTraining6moData::SEX_COLORS[["F"]],
               Male = MotrpacRatTraining6moData::SEX_COLORS[["M"]])
  tissue_col = tissue_colour(tissue)

  res = as.data.frame(res)
  res = res[res$comparison_group %in% names(week_x) & res$sex %in% names(SEX_LABELS), ]
  if(!"p_value" %in% colnames(res)) res$p_value = NA_real_
  res$sex_label = factor(SEX_LABELS[res$sex], levels = SEX_LABELS)
  features = unique(res$feature)
  multi = length(features) > 1
  feature_shapes = stats::setNames(rep(MEASUREMENT_SHAPES, length.out = length(features)), features)

  res$x_base = unname(week_x[res$comparison_group])
  res$x = res$x_base + lane_offsets(res$sex, res$feature, facet_by_sex, scale_x_by_time)
  res$series = paste(res$sex, res$feature)
  res = res[order(res$series, res$x), ]
  res$se_low = res$logFC - res$logFC_se
  res$se_high = res$logFC + res$logFC_se
  res$ci_low = res$logFC - 1.96 * res$logFC_se
  res$ci_high = res$logFC + 1.96 * res$logFC_se
  is_control = res$comparison_group == "control"

  # filled marker = up- or down-regulated according to the graphical states
  has_states = !is.null(states) && !multi
  if(has_states){
    st = states$states
    res$state = st$state[match(paste(res$sex, res$comparison_group), paste(st$sex, st$group))]
    filled = !is.na(res$state) & res$state != 0
  }else{
    filled = !is_control
  }
  base_col = if(facet_by_sex) rep(tissue_col, nrow(res)) else unname(sex_cols[as.character(res$sex_label)])
  res$fill_col = ifelse(filled, base_col, "white")

  # nominal p-value labels above (or below) the 95% interval
  y_span = diff(range(c(0, res$ci_low, res$ci_high), na.rm = TRUE))
  if(!is.finite(y_span) || y_span <= 0) y_span = 0.1
  lab = res[!is_control & !is.na(res$p_value) & res$p_value < 0.05, ]
  if(nrow(lab) > 0){
    up = lab$logFC >= 0
    lab$label = paste0("p = ", formatC(lab$p_value, format = "g", digits = 2))
    lab$y = ifelse(up, lab$ci_high + 0.05 * y_span, lab$ci_low - 0.05 * y_span)
    # keep labels of the last week inside the panel
    last = lab$x_base == max(week_x)
    lab$hjust = ifelse(last, 1, 0.5)
    lab$x_lab = ifelse(last, lab$x + 0.15, lab$x)
    # stack labels of the same week and side that would overlap
    if(!facet_by_sex){
      for(w in unique(lab$comparison_group)){
        for(side in c(TRUE, FALSE)){
          i = which(lab$comparison_group == w & up == side)
          if(length(i) < 2) next
          i = i[order(lab$y[i], decreasing = !side)]
          for(j in seq_along(i)[-1]){
            gap = if(side) lab$y[i[j]] - lab$y[i[j - 1]] else lab$y[i[j - 1]] - lab$y[i[j]]
            if(gap < 0.07 * y_span){
              lab$y[i[j]] = lab$y[i[j - 1]] + ifelse(side, 1, -1) * 0.07 * y_span
            }
          }
        }
      }
    }
  }

  g = ggplot2::ggplot(res, ggplot2::aes(x = x, y = logFC)) +
    ggplot2::annotate("rect", xmin = -0.42, xmax = 0.42, ymin = -Inf, ymax = Inf, fill = "#eef1f2") +
    ggplot2::annotate("text", x = 0, y = -Inf, label = "Ref.", vjust = -0.8, size = 3, colour = "#666666") +
    ggplot2::geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4)

  if(facet_by_sex){
    other = res
    other$sex_label = factor(SEX_LABELS[ifelse(other$sex == "female", "male", "female")], levels = SEX_LABELS)
    other = other[other$sex_label %in% res$sex_label, ]
    if(nrow(other) > 0){
      g = g + ggplot2::geom_line(data = other, ggplot2::aes(x = x_base, group = series),
                                 colour = "#9aa0a6", linetype = "dashed", linewidth = 0.55)
    }
    point_layer = if(multi){
      ggplot2::geom_point(ggplot2::aes(fill = fill_col, shape = feature), colour = tissue_col, size = 3.3, stroke = 1.1)
    }else{
      ggplot2::geom_point(ggplot2::aes(fill = fill_col), shape = 21, colour = tissue_col, size = 3.3, stroke = 1.1)
    }
    g = g +
      ggplot2::geom_linerange(ggplot2::aes(ymin = ci_low, ymax = ci_high), colour = tissue_col, linewidth = 0.45) +
      ggplot2::geom_linerange(ggplot2::aes(ymin = se_low, ymax = se_high), colour = tissue_col,
                              linewidth = 1.6, alpha = 0.6) +
      ggplot2::geom_line(ggplot2::aes(group = series), colour = tissue_col, linewidth = 0.9) +
      point_layer +
      ggplot2::facet_wrap(~sex_label, nrow = 1)
    if(multi){
      g = g + ggplot2::scale_shape_manual(name = "Measurement", values = feature_shapes,
                                          guide = ggplot2::guide_legend(override.aes = list(fill = tissue_col)))
    }
  }else{
    shape_aes = if(multi) ggplot2::aes(shape = feature) else ggplot2::aes(shape = sex_label)
    g = g +
      ggplot2::geom_linerange(ggplot2::aes(ymin = ci_low, ymax = ci_high, colour = sex_label),
                              linewidth = 0.45, show.legend = FALSE) +
      ggplot2::geom_linerange(ggplot2::aes(ymin = se_low, ymax = se_high, colour = sex_label),
                              linewidth = 1.6, alpha = 0.6, show.legend = FALSE) +
      ggplot2::geom_line(ggplot2::aes(group = series, colour = sex_label), linewidth = 0.9) +
      ggplot2::geom_point(ggplot2::aes(fill = fill_col, colour = sex_label, !!!shape_aes),
                          size = 3.3, stroke = 1.1) +
      ggplot2::scale_colour_manual(name = NULL, values = sex_cols, drop = TRUE)
    if(multi){
      g = g + ggplot2::scale_shape_manual(name = "Measurement", values = feature_shapes,
                                          guide = ggplot2::guide_legend(override.aes = list(fill = "#555555", colour = "#555555")))
    }else{
      g = g + ggplot2::scale_shape_manual(name = NULL, values = SEX_SHAPES, drop = TRUE) +
        ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(fill = unname(sex_cols))))
    }
  }

  if(nrow(lab) > 0){
    g = g + ggplot2::geom_text(data = lab, ggplot2::aes(x = x_lab, y = y, label = label, hjust = hjust),
                               size = 2.9, colour = "#333333", vjust = 0.5)
  }

  caption = paste0("Points: log2 fold-change vs. sex-matched sedentary controls (Ref.); ",
                   "thick bar \u00b1 1 SE, thin bar 95% CI (\u00b1 1.96 SE).")
  if(has_states){
    caption = paste0(caption, "\nFilled = up- or down-regulated (graphical clustering), open = no change.")
  }
  if(nrow(lab) > 0){
    caption = paste0(caption, if(has_states) " " else "\n", "Labels: nominal p < 0.05.")
  }
  if(facet_by_sex) caption = paste0(caption, "\nDashed grey line: the other sex.")

  g +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_x_continuous(breaks = unname(week_x), labels = WEEK_LABELS,
                                minor_breaks = NULL, expand = ggplot2::expansion(add = 0.45)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.08, 0.1))) +
    ggplot2::labs(title = labels$title, subtitle = labels$subtitle, x = "Time trained (weeks)",
                  y = "log2 fold-change vs. sedentary control", caption = caption) +
    theme_motrpac()
}


# ------------------------------------------------------------------ plot_feature_trajectories()

# Graph state shared by all features at each week and sex. Returns a data frame
# (sex, group, state) with only the weeks where every feature has the same state,
# or NULL if any feature is missing from GRAPH_STATES.
shared_graph_states = function(features){
  features = unique(features)
  gs = as.data.frame(MotrpacRatTraining6moData::GRAPH_STATES)
  gs = gs[gs$feature %in% features, ]
  if(nrow(gs) == 0 || !all(features %in% gs$feature)) return(NULL)
  res = do.call(rbind, lapply(c("1w", "2w", "4w", "8w"), function(w){
    s = unique(as.character(gs[[paste0("state_", w)]]))
    if(length(s) != 1 || is.na(s) || !grepl("^F(-?[01])_M(-?[01])$", s)) return(NULL)
    data.frame(sex = c("female", "male"), group = w,
               state = as.integer(c(sub("^F(-?[01])_M(-?[01])$", "\\1", s),
                                    sub("^F(-?[01])_M(-?[01])$", "\\2", s))))
  }))
  res
}

# "PROT 130, PHOSPHO 55, ..." sorted by count
count_text = function(x){
  tab = sort(table(x), decreasing = TRUE)
  paste(sprintf("%s %d", names(tab), as.integer(tab)), collapse = ", ")
}

# Title, subtitle (number of features by assay and tissue) and y-axis label
trajectory_labels = function(features, title, center, scale){
  features = unique(features)
  ome = sub(";.*", "", features)
  tissue = sub("^[^;]*;([^;]*);.*", "\\1", features)
  parts = sprintf("%d feature%s", length(features), if(length(features) == 1) "" else "s")
  if(length(unique(tissue)) == 1){
    name = TISSUE_NAMES[unique(tissue)]
    parts = paste0(parts, " in ", if(is.na(name)) unique(tissue) else tolower(name))
    parts = c(parts, count_text(ome))
  }else{
    parts = c(parts, count_text(tissue), count_text(ome))
  }
  # one line if short, otherwise the assays on a second line
  subtitle = paste(parts, collapse = "  |  ")
  if(nchar(subtitle) > 95){
    subtitle = paste0(paste(parts[-length(parts)], collapse = "  |  "), "\n", parts[length(parts)])
  }
  ylab = if(center && scale){
    "Group mean (z-score per feature)"
  }else if(center){
    "Group mean (centered per feature)"
  }else if(scale){
    "Group mean (scaled per feature)"
  }else{
    "Group mean (normalized value)"
  }
  list(title = if(is.null(title)) "Feature trajectories" else title, subtitle = subtitle, ylab = ylab)
}

# One panel per sex: a thin grey line per feature, the average of all features in
# the sex colour, bands with the middle 50% and 90% of features, a dotted line at
# the control average, a dashed grey line with the average of the other sex and,
# at the top, the graph state shared by all features.
draw_trajectories = function(traj, centroids, states, labels){
  week_x = week_positions(TRUE)
  sex_cols = c(Female = MotrpacRatTraining6moData::SEX_COLORS[["F"]],
               Male = MotrpacRatTraining6moData::SEX_COLORS[["M"]])
  prep = function(d){
    d = as.data.frame(d)
    d = d[!is.na(d$value) & d$group %in% names(week_x) & d$sex %in% names(SEX_LABELS), ]
    d$x = unname(week_x[d$group])
    d$sex_label = factor(unname(SEX_LABELS[d$sex]), levels = SEX_LABELS)
    d
  }
  traj = prep(traj)
  centroids = prep(centroids)
  bands = data.table::as.data.table(traj)[, list(q05 = stats::quantile(value, 0.05),
                                                 q25 = stats::quantile(value, 0.25),
                                                 q75 = stats::quantile(value, 0.75),
                                                 q95 = stats::quantile(value, 0.95)),
                                          by = c("sex_label", "x")]
  bands = as.data.frame(bands)
  # average of the other sex, drawn in each panel
  other = centroids
  other$sex_label = factor(ifelse(other$sex_label == "Female", "Male", "Female"), levels = SEX_LABELS)
  other = other[other$sex_label %in% centroids$sex_label, ]
  control = centroids[centroids$group == "control", ]

  y_range = range(traj$value)
  y_span = max(diff(y_range), 1e-6)
  alpha = min(0.4, 2.5 / sqrt(length(unique(traj$feature))))

  g = ggplot2::ggplot() +
    ggplot2::geom_hline(data = control, ggplot2::aes(yintercept = value),
                        linetype = "22", colour = "#7f8c8d", linewidth = 0.45) +
    ggplot2::geom_line(data = traj, ggplot2::aes(x = x, y = value, group = feature),
                       colour = "#8c939b", alpha = alpha, linewidth = 0.25) +
    ggplot2::geom_ribbon(data = bands, ggplot2::aes(x = x, ymin = q05, ymax = q95, fill = sex_label),
                         alpha = 0.16) +
    ggplot2::geom_ribbon(data = bands, ggplot2::aes(x = x, ymin = q25, ymax = q75, fill = sex_label),
                         alpha = 0.3)
  if(nrow(other) > 0){
    g = g + ggplot2::geom_line(data = other, ggplot2::aes(x = x, y = value),
                               colour = "#7d848c", linetype = "42", linewidth = 0.6)
  }
  g = g +
    ggplot2::geom_line(data = centroids, ggplot2::aes(x = x, y = value),
                       colour = "#222222", alpha = 0.22, linewidth = 2.4) +
    ggplot2::geom_line(data = centroids, ggplot2::aes(x = x, y = value, colour = sex_label),
                       linewidth = 1.3) +
    ggplot2::geom_point(data = centroids, ggplot2::aes(x = x, y = value, fill = sex_label, shape = sex_label),
                        colour = "#1f1f1f", size = 3, stroke = 0.6)

  caption = paste0("Grey lines: individual features. Coloured line: average of all features. ",
                   "Bands: middle 50% and 90% of features.\n",
                   "Dotted line: control average.",
                   if(nrow(other) > 0) " Grey dashed line: average of the other sex." else "")
  if(!is.null(states)){
    states = states[states$sex %in% traj$sex, ]
    states$x = unname(week_x[states$group])
    states$sex_label = factor(unname(SEX_LABELS[states$sex]), levels = SEX_LABELS)
    states$y = y_range[2] + 0.1 * y_span
    g = g +
      ggplot2::geom_point(data = states[states$state == 1, ], ggplot2::aes(x = x, y = y),
                          shape = 24, fill = "#3d3d3d", colour = "#3d3d3d", size = 2.6) +
      ggplot2::geom_point(data = states[states$state == -1, ], ggplot2::aes(x = x, y = y),
                          shape = 25, fill = "#3d3d3d", colour = "#3d3d3d", size = 2.6) +
      ggplot2::geom_point(data = states[states$state == 0, ], ggplot2::aes(x = x, y = y),
                          shape = 21, fill = "#bdbdbd", colour = "#bdbdbd", size = 1.4)
    caption = paste0(caption, "\nTriangles: graph state shared by all features (up or down; dot = no change).")
  }

  g +
    ggplot2::facet_wrap(~sex_label) +
    ggplot2::scale_colour_manual(values = sex_cols, guide = "none") +
    ggplot2::scale_fill_manual(values = sex_cols, guide = "none") +
    ggplot2::scale_shape_manual(values = SEX_SHAPES, guide = "none") +
    ggplot2::scale_x_continuous(breaks = unname(week_x), labels = WEEK_LABELS, minor_breaks = NULL,
                                expand = ggplot2::expansion(add = 0.35)) +
    # no y tick at the row of graph states
    ggplot2::scale_y_continuous(breaks = function(l){
      b = pretty(y_range)
      b[b >= y_range[1] - 0.05 * y_span & b <= y_range[2] + 0.02 * y_span]
    }) +
    ggplot2::labs(x = "Time trained (weeks)", y = labels$ylab, title = labels$title,
                  subtitle = labels$subtitle, caption = caption) +
    theme_motrpac()
}

# ------------------------------------------------------------------ plot_features_per_cluster()

# Graph states in cluster names such as "1w_F1_M1->2w_F1_M1->4w_F1_M1->8w_F1_M1" (path),
# "1w_F1_M1---2w_F1_M1" (edge) or "8w_F1_M1" (node). Returns a data frame
# (cluster, group, sex, state), or NULL if any name is not in this format.
parse_cluster_states = function(clusters){
  pattern = "^(1w|2w|4w|8w)_F(-?[01])_M(-?[01])$"
  res = lapply(clusters, function(cl){
    nodes = strsplit(cl, "->|---")[[1]]
    if(length(nodes) == 0 || !all(grepl(pattern, nodes))) return(NULL)
    week = sub(pattern, "\\1", nodes)
    data.frame(cluster = cl,
               group = rep(week, 2),
               sex = rep(c("female", "male"), each = length(week)),
               state = as.integer(c(sub(pattern, "\\2", nodes), sub(pattern, "\\3", nodes))))
  })
  if(any(vapply(res, is.null, logical(1)))) return(NULL)
  do.call(rbind, res)
}

# One row per cluster, largest at the top. Panels: graph states (if the cluster
# names are graph nodes, edges or paths), number of features, and percentage of
# features by assay and by tissue (each only if there is more than one).
# All panels share one continuous x scale, so each panel uses its own x range:
# graph states 1000-1070, number of features 2000-2100, percentages 0-100.
draw_cluster_composition = function(cluster_res){
  sizes = sort(table(cluster_res$cluster), decreasing = TRUE)
  cl_order = names(sizes)
  n_cl = length(cl_order)
  ypos = stats::setNames(rev(seq_len(n_cl)), cl_order)
  panels = c()
  in_panel = function(d, panel){ d$panel = panel; d }

  # graph states
  states = parse_cluster_states(cl_order)
  if(!is.null(states)){
    week_gx = c("1w" = 7, "2w" = 14, "4w" = 21, "8w" = 28)
    male_shift = 36
    states$x = 1000 + week_gx[states$group] + ifelse(states$sex == "male", male_shift, 0)
    states$y = ypos[states$cluster]
    states = in_panel(states, "Graph states")
    headers = in_panel(data.frame(
      x = 1000 + c(week_gx, week_gx + male_shift, mean(week_gx), mean(week_gx) + male_shift),
      y = c(rep(n_cl + 0.85, 8), rep(n_cl + 1.55, 2)),
      label = c(rep(c("1", "2", "4", "8"), 2), "Female", "Male")), "Graph states")
    states_range = in_panel(data.frame(x = 1000 + c(2, 69), y = 1), "Graph states")
    panels = c(panels, "Graph states")
  }

  # number of features
  totals = in_panel(data.frame(cluster = cl_order, n = as.integer(sizes)), "Features")
  totals$y = ypos[totals$cluster]
  totals$xmin = 2000
  totals$xmax = 2000 + 80 * totals$n / max(totals$n)
  totals_range = in_panel(data.frame(x = c(2000, 2100), y = 1), "Features")
  panels = c(panels, "Features")

  # percentages by assay and by tissue
  stack = function(var, panel){
    tab = as.data.frame(table(cluster = cluster_res$cluster, level = cluster_res[[var]]),
                        stringsAsFactors = FALSE)
    tab = tab[tab$Freq > 0, ]
    tab$pct = 100 * tab$Freq / as.integer(sizes[tab$cluster])
    tab = tab[order(tab$cluster, tab$level), ]
    tab$xmax = stats::ave(tab$pct, tab$cluster, FUN = cumsum)
    tab$xmin = tab$xmax - tab$pct
    tab$y = ypos[tab$cluster]
    in_panel(tab, panel)
  }
  segments = list()
  if(length(unique(cluster_res$ome)) > 1){
    segments$ome = stack("ome", "% by assay")
    panels = c(panels, "% by assay")
  }
  if(length(unique(cluster_res$tissue)) > 1){
    segments$tissue = stack("tissue", "% by tissue")
    panels = c(panels, "% by tissue")
  }
  levels_by_panel = lapply(segments, function(s) sort(unique(s$level)))
  all_levels = unlist(levels_by_panel, use.names = FALSE)
  fills = c(MotrpacRatTraining6moData::ASSAY_COLORS, MotrpacRatTraining6moData::TISSUE_COLORS)[all_levels]
  fills[is.na(fills)] = "#999999"
  names(fills) = all_levels
  legend_breaks = all_levels
  if(length(segments) == 2){
    # empty legend key between the assays and the tissues
    legend_breaks = c(levels_by_panel$ome, " ", levels_by_panel$tissue)
    fills = c(fills, " " = "transparent")
  }

  as_panel = function(d){ d$panel = factor(d$panel, levels = panels); d }
  g = ggplot2::ggplot() +
    ggplot2::geom_rect(data = as_panel(totals), ggplot2::aes(xmin = xmin, xmax = xmax, ymin = y - 0.36, ymax = y + 0.36),
                       fill = "#5b6670") +
    ggplot2::geom_text(data = as_panel(totals), ggplot2::aes(x = xmax + 2, y = y, label = n),
                       hjust = 0, size = 3, colour = "#222222") +
    ggplot2::geom_blank(data = as_panel(totals_range), ggplot2::aes(x = x, y = y))

  if(length(segments) > 0){
    seg = do.call(rbind, segments)
    # percentages inside segments wide enough to hold them
    lab = seg[seg$pct >= 14, ]
    rgb = grDevices::col2rgb(fills[lab$level]) / 255
    lab$text_col = ifelse(0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ] > 0.6, "#1a1a1a", "white")
    lab$label = sprintf("%.0f%%", lab$pct)
    g = g +
      ggplot2::geom_rect(data = as_panel(seg), ggplot2::aes(xmin = xmin, xmax = xmax, ymin = y - 0.36, ymax = y + 0.36,
                                                           fill = level),
                         colour = "white", linewidth = 0.3) +
      ggplot2::geom_text(data = as_panel(lab), ggplot2::aes(x = (xmin + xmax) / 2, y = y, label = label, colour = text_col),
                         size = 2.6) +
      ggplot2::scale_colour_identity() +
      ggplot2::scale_fill_manual(values = fills, breaks = legend_breaks, limits = legend_breaks, name = NULL)
  }

  caption = NULL
  if(!is.null(states)){
    g = g +
      ggplot2::geom_point(data = as_panel(states[states$state == 1, ]), ggplot2::aes(x = x, y = y),
                          shape = 24, fill = "#b2182b", colour = "#b2182b", size = 2.5) +
      ggplot2::geom_point(data = as_panel(states[states$state == -1, ]), ggplot2::aes(x = x, y = y),
                          shape = 25, fill = "#2166ac", colour = "#2166ac", size = 2.5) +
      ggplot2::geom_point(data = as_panel(states[states$state == 0, ]), ggplot2::aes(x = x, y = y),
                          shape = 21, fill = "#c4c4c4", colour = "#c4c4c4", size = 1.3) +
      ggplot2::geom_text(data = as_panel(headers), ggplot2::aes(x = x, y = y, label = label),
                         size = 2.7, colour = "#444444") +
      ggplot2::geom_blank(data = as_panel(states_range), ggplot2::aes(x = x, y = y))
    caption = "Graph states at weeks 1, 2, 4 and 8: up-regulated (red triangle), down-regulated (blue triangle) or no change (grey dot)."
  }

  g +
    ggplot2::facet_grid(~panel, scales = "free_x", space = "free_x") +
    # axis labels only for the percentage panels
    ggplot2::scale_x_continuous(breaks = function(l) if(l[1] > 500) numeric(0) else c(0, 50, 100),
                                labels = function(b) paste0(b, "%"),
                                expand = ggplot2::expansion(mult = c(0, 0.03))) +
    ggplot2::scale_y_continuous(breaks = unname(ypos), labels = names(ypos),
                                expand = ggplot2::expansion(add = c(0.6, if(is.null(states)) 0.6 else 2.1))) +
    ggplot2::labs(x = NULL, y = NULL, caption = caption) +
    theme_motrpac() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(size = ggplot2::rel(0.78)),
                   legend.position = "right",
                   legend.justification = "center",
                   panel.spacing = grid::unit(22, "pt"))
}
