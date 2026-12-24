.okabe_ito_confidence <- c(
  A = "#0072B2",
  B = "#009E73",
  C = "#E69F00",
  D = "#7F7F7F"
)

#' Colorblind-Safe Publication Plots for CSI Markers, Safety Audits & Plasticity
#'
#' Generates publication-ready `'ggplot2'` visualizations using colorblind-safe
#' Okabe-Ito and Viridis palettes:
#' * `plot_csi_markers()`: lollipop plot of top CSI markers or cell
#'   associations colored by confidence class (`A` to `D`).
#' * `plot_organ_safety()`: horizontal bar chart of whole-body vital-organ
#'   off-tumor CSI risk from `audit_gene_safety()` or
#'   `design_therapeutic_gate()`.
#' * `plot_plasticity_heatmap()`: cross-context transcriptional plasticity
#'   matrix from `analyze_cell_plasticity()`.
#' * `plot_disease_comparison()`: diverging bar chart of differential disease vs.
#'   healthy CSI marker shifts from `compare_diseases()`.
#'
#' @param data A `genular_tbl` tibble (`plot_csi_markers`,
#'   `plot_disease_comparison`), `genular_blueprint` (`plot_organ_safety`), or
#'   plasticity list (`plot_plasticity_heatmap`).
#' @param top_n Integer number of top rows to render (default `20L`).
#' @param title Optional plot title string.
#' @return A `ggplot` object.
#' @examples
#' \dontrun{
#' mk <- get_cell_markers("CL0000907", limit = 15)
#' plot_csi_markers(mk)
#' }
#' @export
plot_csi_markers <- function(data, top_n = 20L, title = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    rlang::abort("Install `ggplot2` to use `plot_csi_markers()`.")
  }
  if (nrow(data) == 0L) {
    rlang::abort("Cannot plot an empty markers tibble.")
  }
  df <- utils::head(as.data.frame(data), as.integer(top_n)[1])
  lbl_col <- if ("symbol" %in% names(df) && length(unique(df$symbol)) > 1L) {
    "symbol"
  } else if ("cell_name" %in% names(df)) {
    "cell_name"
  } else {
    names(df)[1]
  }
  sc_col <- if ("score" %in% names(df)) "score" else "associationScore"
  cls_col <- if ("confidenceClass" %in% names(df)) "confidenceClass" else if ("confidence_class" %in% names(df)) "confidence_class" else NULL

  df$.label <- factor(make.unique(as.character(df[[lbl_col]])), levels = rev(make.unique(as.character(df[[lbl_col]]))))
  df$.score <- as.numeric(df[[sc_col]])
  df$.class <- if (!is.null(cls_col)) toupper(as.character(df[[cls_col]])) else "B"
  df$.class[is.na(df$.class) | !df$.class %in% names(.okabe_ito_confidence)] <- "D"

  prov <- genular_provenance(data)
  sub_txt <- sprintf("Release: %s (%s)", prov$release_id %||% "active", prov$version %||% "CSI")

  ggplot2::ggplot(df, ggplot2::aes(x = .data$.score, y = .data$.label, color = .data$.class)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$.score, y = .data$.label, yend = .data$.label), linewidth = 0.9, alpha = 0.7) +
    ggplot2::geom_point(size = 3) +
    ggplot2::scale_color_manual(values = .okabe_ito_confidence, name = "Confidence\nClass") +
    ggplot2::labs(
      title = title %||% "Genular Cell Significance Index (CSI) Profile",
      subtitle = sub_txt,
      x = "Cell Significance Index (CSI) Score (0-100)",
      y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11)
}

#' @rdname plot_csi_markers
#' @export
plot_organ_safety <- function(data, title = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    rlang::abort("Install `ggplot2` to use `plot_organ_safety()`.")
  }
  raw_organs <- if (is.list(data$csi_clean) && is.list(data$csi_clean$organ_safety_map)) {
    unname(data$csi_clean$organ_safety_map)
  } else if (is.list(data$csi_clean) && is.list(data$csi_clean$organs)) {
    data$csi_clean$organs
  } else if (is.list(data$organ_safety_map)) {
    unname(data$organ_safety_map)
  } else if (is.list(data$csi_clean) && is.null(names(data$csi_clean))) {
    data$csi_clean
  } else {
    data$organ_safety %||% list()
  }
  # Strip nested list columns (e.g., `top_hit`) before flattening to 1 row per organ
  clean_organs <- lapply(raw_organs, function(x) {
    if (!is.list(x)) return(NULL)
    x[!vapply(x, is.list, logical(1))]
  })
  clean_organs <- Filter(Negate(is.null), clean_organs)
  df <- as.data.frame(.rows_to_tibble(clean_organs))
  if (nrow(df) == 0L) {
    rlang::abort("No organ safety records found in blueprint.")
  }
  lbl_col <- intersect(c("organ_label", "label", "organ", "organ_id"), names(df))[1]
  val_col <- intersect(c("risk_pct", "max_score", "peak_score", "score", "risk_score"), names(df))[1]
  df$.organ <- factor(as.character(df[[lbl_col]]), levels = rev(unique(as.character(df[[lbl_col]]))))
  df$.val <- if (!is.na(val_col)) as.numeric(df[[val_col]]) else 0
  if (!is.na(val_col) && identical(val_col, "risk_score") && max(df$.val, na.rm = TRUE) <= 1) {
    df$.val <- df$.val * 100
  }
  df$.tier <- ifelse(df$.val >= 50, "High (>=50)", ifelse(df$.val >= 25, "Moderate (25-49)", "Safe (<25)"))

  gene_lbl <- (data$resolved %||% list())$gene %||% (data$resolved %||% list())$cell_name %||% ""
  ggplot2::ggplot(df, ggplot2::aes(x = .data$.val, y = .data$.organ, fill = .data$.tier)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::scale_fill_manual(
      values = c("High (>=50)" = "#D55E00", "Moderate (25-49)" = "#E69F00", "Safe (<25)" = "#009E73"),
      name = "Off-Tumor Risk"
    ) +
    ggplot2::labs(
      title = title %||% trimws(paste("Whole-Body Vital-Organ Safety Audit", gene_lbl)),
      x = "Peak Vital-Organ Off-Tumor CSI Score",
      y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11)
}

#' @rdname plot_csi_markers
#' @export
plot_plasticity_heatmap <- function(data, title = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    rlang::abort("Install `ggplot2` to use `plot_plasticity_heatmap()`.")
  }
  hm <- data$heatmap %||% list()
  x_lbl <- as.character(unlist(hm$x_labels %||% hm$x %||% list()))
  y_lbl <- as.character(unlist(hm$y %||% list()))
  z_rows <- hm$z %||% list()
  if (length(x_lbl) == 0L || length(y_lbl) == 0L || length(z_rows) == 0L) {
    rlang::abort("Plasticity report does not contain a populated `heatmap` matrix.")
  }
  grid <- expand.grid(col_i = seq_along(x_lbl), row_i = seq_along(y_lbl))
  grid$context <- factor(x_lbl[grid$col_i], levels = x_lbl)
  grid$gene <- factor(y_lbl[grid$row_i], levels = rev(y_lbl))
  grid$value <- mapply(function(r, c) as.numeric(z_rows[[r]][[c]] %||% NA_real_), grid$row_i, grid$col_i)

  ggplot2::ggplot(grid, ggplot2::aes(x = .data$context, y = .data$gene, fill = .data$value)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_viridis_c(name = "CSI") +
    ggplot2::labs(
      title = title %||% paste("Cross-Context Transcriptional Plasticity:", data$cell_id %||% ""),
      x = NULL,
      y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))
}

#' @rdname plot_csi_markers
#' @export
plot_disease_comparison <- function(data, top_n = 20L, title = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    rlang::abort("Install `ggplot2` to use `plot_disease_comparison()`.")
  }
  if (nrow(data) == 0L) {
    rlang::abort("Cannot plot an empty disease comparison tibble.")
  }
  df <- utils::head(as.data.frame(data), as.integer(top_n)[1])
  s1 <- as.numeric(df$scoreDisease1 %||% 0)
  s2 <- as.numeric(df$scoreDisease2 %||% 0)
  s1[is.na(s1)] <- 0
  s2[is.na(s2)] <- 0
  df$.delta <- s1 - s2
  df$.sym <- factor(make.unique(as.character(df$symbol)), levels = rev(make.unique(as.character(df$symbol))))
  df$.dir <- ifelse(df$.delta >= 0, "Enriched in Disease 1", "Enriched in Disease 2")

  ggplot2::ggplot(df, ggplot2::aes(x = .data$.delta, y = .data$.sym, fill = .data$.dir)) +
    ggplot2::geom_col(width = 0.72) +
    ggplot2::geom_vline(xintercept = 0, color = "#333333", linewidth = 0.6) +
    ggplot2::scale_fill_manual(
      values = c("Enriched in Disease 1" = "#D55E00", "Enriched in Disease 2" = "#0072B2"),
      name = "Direction"
    ) +
    ggplot2::labs(
      title = title %||% "Differential Disease Marker Rewiring (Genular CSI)",
      x = "Signed CSI Score Shift (Disease 1 - Disease 2)",
      y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11)
}

#' @rdname plot_csi_markers
#' @param cluster Optional character cluster filter for cohort plots.
#' @export
plot_marker_audit_quadrant <- function(data, cluster = NULL, title = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    rlang::abort("Install `ggplot2` to use `plot_marker_audit_quadrant()`.")
  }
  df <- as.data.frame(data)
  if (!is.null(cluster)) df <- df[as.character(df$cluster) == as.character(cluster), , drop = FALSE]
  if (nrow(df) == 0L) rlang::abort("No audited marker rows available to plot.")

  pal <- c(
    "Replicated Canonical Anchor" = "#009E73",
    "Cohort-Specific / Context-Shifted Candidate" = "#0072B2",
    "Pan-Lineage Umbrella Marker" = "#CC79A7",
    "Artifact / Confounder Alert" = "#D55E00",
    "Moderate / Exploratory Support" = "#999999"
  )
  ggplot2::ggplot(df, ggplot2::aes(
    x = as.numeric(.data$cohort_log2fc),
    y = as.numeric(.data$atlas_target_csi_score),
    color = .data$quadrant_label
  )) +
    ggplot2::geom_hline(yintercept = 55, linetype = "dotted", color = "#777777") +
    ggplot2::geom_point(size = 2.6, alpha = 0.86) +
    ggplot2::scale_color_manual(values = pal, name = "Classification") +
    ggplot2::ylim(-4, 106) +
    ggplot2::labs(
      title = title %||% "Genular Cluster Marker Audit Quadrant",
      x = "Cohort Differential Enrichment (Log2FC)",
      y = "CSI Atlas Score in Cluster Lineage (0 to 100)"
    ) +
    ggplot2::theme_minimal(base_size = 11)
}

#' @rdname plot_csi_markers
#' @export
plot_cohort_csi_shift <- function(data, cluster = NULL, title = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    rlang::abort("Install `ggplot2` to use `plot_cohort_csi_shift()`.")
  }
  df <- as.data.frame(data)
  if (!is.null(cluster)) df <- df[as.character(df$cluster) == as.character(cluster), , drop = FALSE]
  df <- df[!is.na(df$atlas_csi_score) & !is.na(df$local_csi_score), , drop = FALSE]
  if (nrow(df) == 0L) rlang::abort("No cohort-vs-atlas rows available to plot.")

  pal <- c(
    "Conserved Core Identity" = "#009E73",
    "Cohort-Induced Program (+\u0394CSI)" = "#0072B2",
    "Loss of Canonical Identity (-\u0394CSI)" = "#E69F00",
    "Suspected Cohort / Ambient Artifact" = "#D55E00",
    "Concordant / Low Shift" = "#999999"
  )
  ggplot2::ggplot(df, ggplot2::aes(
    x = as.numeric(.data$atlas_csi_score),
    y = as.numeric(.data$local_csi_score),
    color = .data$shift_label
  )) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#666666") +
    ggplot2::geom_abline(slope = 1, intercept = 20, linetype = "dotted", color = "#bbbbbb") +
    ggplot2::geom_abline(slope = 1, intercept = -20, linetype = "dotted", color = "#bbbbbb") +
    ggplot2::geom_point(size = 2.4, alpha = 0.86) +
    ggplot2::scale_color_manual(values = pal, name = "Shift Class") +
    ggplot2::xlim(-4, 106) +
    ggplot2::ylim(-4, 106) +
    ggplot2::labs(
      title = title %||% "Cohort Provisional CSI vs. Atlas Consensus (Delta-CSI)",
      x = "Global CSI Reference Consensus Score (0 to 100)",
      y = "Local Donor-Aware Provisional CSI Score (0 to 100)"
    ) +
    ggplot2::theme_minimal(base_size = 11)
}
