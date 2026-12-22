source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "common_functions.R"))
source_project("dataset_configuration.R")

prepare_comparison <- function(validated, config, comparison, stratum = NULL) {
  meta <- validated$meta
  counts <- validated$counts
  if (!is.null(stratum)) meta <- meta[meta[[config$stratum_col]] == stratum, , drop = FALSE]
  meta <- meta[meta[[config$group_col]] %in% c(config$control, comparison), , drop = FALSE]
  samples <- sort(intersect(colnames(counts), meta[[config$sample_col]]))
  if (length(samples) < 2) stop("Insufficient samples for ", comparison, if (!is.null(stratum)) paste0(" / ", stratum) else "")
  meta <- meta[match(samples, meta[[config$sample_col]]), , drop = FALSE]
  rownames(meta) <- meta[[config$sample_col]]
  meta[[config$group_col]] <- factor(meta[[config$group_col]], levels = config$levels)
  matrix <- counts[, samples, drop = FALSE]
  matrix <- matrix[!grepl("NNN", rownames(matrix)), , drop = FALSE]
  matrix <- matrix[rowSums(matrix) > 0, , drop = FALSE]
  list(meta = meta, counts = matrix, samples = samples)
}

heatmap_rna_type <- function(features) {
  result <- rep("other", length(features))
  result[grepl("tRF-3", features, fixed = TRUE)] <- "tRF-3"
  result[grepl("3'tRH", features, fixed = TRUE)] <- "3'tRH"
  result[grepl("i-tRF", features, fixed = TRUE)] <- "i-tRF"
  result[grepl("tRF-5", features, fixed = TRUE)] <- "tRF-5"
  result[grepl("5'tRH", features, fixed = TRUE)] <- "5'tRH"
  factor(result)
}

selected_heatmap_colors <- function(dataset) {
  switch(dataset,
    ipah = c(NOR = "grey", IPAH = "#EF8A47"),
    rat_plasma = c(NC = "grey70", Hyp = "#EF8A47", Hysu = "#F7AA58", MCT = "#FFD06F"),
    rat_tissue = c(Hyp1 = "#EFAC90", Hyp7 = "#F9E1D4", Hyp14 = "#B3D3E3", Hyp21 = "#0C437A"),
    mouse_tissue = c(H2D = "#EF8A47", H4D = "#F7AA58", H1W = "#FFD06F",
                     H2W = "#72BCD5", H3W = "#528FAD", H4W = "#1E466E"),
    rpasmc = c(PDGF = "#E76254")
  )
}

make_selected_heatmap <- function(sig_matrix, groups, group_colors) {
  sig_matrix_scaled <- t(scale(t(sig_matrix)))
  heatmap_data <- as.data.frame(as.table(sig_matrix_scaled), responseName = "Expression",
                                stringsAsFactors = FALSE)
  names(heatmap_data)[1:2] <- c("Gene", "Sample")
  sample_order <- colnames(sig_matrix_scaled)
  heatmap_data$Sample <- factor(heatmap_data$Sample, levels = sample_order)
  heatmap_data$Group <- groups[match(as.character(heatmap_data$Sample), names(groups))]
  heatmap_data$Gene <- factor(heatmap_data$Gene, levels = rownames(sig_matrix_scaled))
  heat_colors <- colorRampPalette(c("#194977", "white", "#B71B1B"))(50)
  annotation_data <- data.frame(Sample = sample_order,
                                Group = unname(groups[match(sample_order, names(groups))]))
  annotation_data$Sample <- factor(annotation_data$Sample, levels = sample_order)
  p_main <- ggplot(heatmap_data, aes(x = Sample, y = Gene, fill = Expression)) +
    geom_tile(color = "white", linewidth = 0.3) +
    scale_fill_gradientn(colors = heat_colors, name = "Row Z-score", limits = c(-2, 2),
                         oob = scales::squish) +
    labs(x = NULL, y = NULL) + theme_minimal(base_size = 10) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = element_text(color = "black", size = 9, face = "plain", margin = margin(r = 5)),
          legend.position = "right", legend.title = element_text(size = 9, face = "plain"),
          legend.text = element_text(size = 8), legend.key.height = grid::unit(0.8, "cm"),
          legend.key.width = grid::unit(0.3, "cm"), panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
          plot.margin = margin(t = 0, r = 5, b = 5, l = 5, unit = "pt")) +
    coord_fixed(ratio = 1)
  p_top <- ggplot(annotation_data, aes(x = Sample, y = 1, fill = Group)) +
    geom_tile(color = "white", linewidth = 0.3) +
    scale_fill_manual(values = group_colors, name = "Group") + theme_void() +
    theme(plot.margin = margin(t = 5, r = 5, b = 0, l = 5, unit = "pt")) +
    coord_fixed(ratio = 1)
  aplot::insert_top(p_main, p_top, height = 0.1)
}

run_reference_heatmaps <- function(validated, config, dataset, selected_by_stratum) {
  suppressPackageStartupMessages(library(ggplot2))
  if (!requireNamespace("aplot", quietly = TRUE))
    stop("Package aplot is required for the source heatmap layout")
  expression <- calc_rpm_log(validated$counts)
  outputs <- character()
  fixed_features <- c("tDR-i-tRF-Arg-TCG-1", "tDR-i-tRF-Arg-TCT-1",
                      "tDR-i-tRF-Gly-CCC-2", "tDR-i-tRF-Trp-CCA-4", "tDR-tRF-3-Glu-TTC-2")
  for (key in names(selected_by_stratum)) {
    stratum <- if (key == "__all__") NULL else key
    meta <- validated$meta
    if (!is.null(stratum)) meta <- meta[meta[[config$stratum_col]] == stratum, , drop = FALSE]
    samples <- intersect(colnames(expression), meta[[config$sample_col]])
    meta <- meta[match(samples, meta[[config$sample_col]]), , drop = FALSE]
    heatmap_levels <- if (dataset == "rat_plasma") c("NC", "Hyp", "Hysu", "MCT") else config$levels
    meta[[config$group_col]] <- factor(meta[[config$group_col]], levels = heatmap_levels)
    sample_order <- samples[order(meta[[config$group_col]])]
    ordered_meta <- meta[match(sample_order, meta[[config$sample_col]]), , drop = FALSE]
    features <- rownames(expression)[rownames(expression) %in% unique(selected_by_stratum[[key]])]
    if (dataset == "ipah") {
      features <- features[as.character(heatmap_rna_type(features)) != "other"]
    }
    if (!length(features)) stop("The source significant-feature heatmap has no non-other features for ", dataset,
                                if (!is.null(stratum)) paste0(" / ", stratum) else "")
    sig_matrix <- expression[features, sample_order, drop = FALSE]
    out_dir <- ensure_output_dir(do.call(output_path, as.list(c("heatmap", dataset, stratum))))
    significant_file <- file.path(out_dir, "significant_features_heatmap.pdf")
    significant_png <- file.path(out_dir, "significant_features_heatmap.png")
    groups <- ordered_meta[[config$group_col]]
    names(groups) <- sample_order
    significant_plot <- make_selected_heatmap(sig_matrix, groups, selected_heatmap_colors(dataset))
    selected_width <- if (dataset == "rat_plasma") 6 else 5
    ggsave(significant_png, significant_plot, height = 3, width = selected_width, bg = "white")
    ggsave(significant_file, significant_plot, height = 3, width = selected_width, bg = "white")
    outputs <- c(outputs, significant_file, significant_png)
    if (dataset != "ipah") {
      chosen <- rownames(expression)[rownames(expression) %in% fixed_features]
      if (!length(chosen)) stop("The five-feature source heatmap has no matching features for ", dataset)
      selected_matrix <- expression[chosen, sample_order, drop = FALSE]
      selected_plot <- make_selected_heatmap(selected_matrix, groups, selected_heatmap_colors(dataset))
      selected_pdf <- file.path(out_dir, "selected_tdrs.pdf")
      selected_png <- file.path(out_dir, "selected_tdrs.png")
      selected_width <- if (dataset == "rat_plasma") 6 else 5
      ggsave(selected_png, selected_plot, height = 3, width = selected_width, bg = "white")
      ggsave(selected_pdf, selected_plot, height = 3, width = selected_width, bg = "white")
      outputs <- c(outputs, selected_png, selected_pdf)
    }
  }
  outputs
}

run_one_deseq2 <- function(prepared, config, comparison, out_dir, log2fc = 1, alpha = 0.05,
                           pairwise = FALSE, plot_name = NULL, control_label = "Nor") {
  suppressPackageStartupMessages({library(DESeq2); library(ggplot2); library(ggrepel)})
  design <- as.formula(paste("~", config$group_col))
  dds <- DESeqDataSetFromMatrix(prepared$counts, prepared$meta, design)
  dds <- DESeq(dds)
  contrast <- c(config$group_col, comparison, config$control)
  result <- as.data.frame(results(dds, contrast = contrast))
  result <- result[!is.na(result[[config$metric]]), , drop = FALSE]
  result <- result[order(result[[config$metric]]), , drop = FALSE]
  result$direction <- "Non-sig"
  result$direction[result$log2FoldChange > log2fc & result[[config$metric]] < alpha] <- "up"
  result$direction[result$log2FoldChange < -log2fc & result[[config$metric]] < alpha] <- "down"
  result$direction <- factor(result$direction, levels = c("down", "up", "Non-sig"))
  result$minus_log10 <- -log10(result[[config$metric]])
  up <- rownames(result)[result$direction == "up"]
  down <- rownames(result)[result$direction == "down"]
  ensure_output_dir(out_dir)
  result_file <- file.path(out_dir, "deseq2_results.csv")
  normalized_file <- file.path(out_dir, "normalized_counts.csv")
  up_file <- file.path(out_dir, "significant_up.rds")
  down_file <- file.path(out_dir, "significant_down.rds")
  write.csv(result, result_file)
  write.csv(as.data.frame(counts(dds, normalized = TRUE)), normalized_file)
  saveRDS(up, up_file); saveRDS(down, down_file)
  label_rows <- result[result$direction != "Non-sig", , drop = FALSE]
  label_rows$feature <- rownames(label_rows)
  label_rows <- rbind(head(label_rows[label_rows$direction == "down", , drop = FALSE], 3),
                      head(label_rows[label_rows$direction == "up", , drop = FALSE], 3))
  gain <- length(up)
  loss <- length(down)
  plot_title <- if (pairwise) plot_name else paste0("Differential expression -", comparison, " vs. ", control_label)
  plot_subtitle <- if (pairwise) paste0("loss=", loss, " | gain=", gain) else paste0("loss", loss, " | gain", gain)
  plot <- ggplot(result, aes(log2FoldChange, minus_log10, color = direction)) +
    geom_point(show.legend = FALSE) +
    scale_color_manual(values = c(down = "#066190", up = "#AA3939", `Non-sig` = "grey80")) +
    geom_vline(xintercept = c(-log2fc, log2fc), linetype = "dashed", color = "grey") +
    geom_hline(yintercept = -log10(alpha), linetype = "dashed", color = "grey") +
    geom_text_repel(data = label_rows, aes(label = feature), size = 2.5, show.legend = FALSE) +
    labs(title = plot_title, subtitle = plot_subtitle,
         x = "log2 Fold Change", y = "-log10 P value") +
    theme_bw() +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5), panel.grid = element_blank())
  pdf_file <- file.path(out_dir, "volcano.pdf"); png_file <- file.path(out_dir, "volcano.png")
  ggsave(pdf_file, plot, width = 3, height = 4)
  ggsave(png_file, plot, width = 3, height = 4, bg = "white")
  list(outputs = c(result_file, normalized_file, up_file, down_file, pdf_file, png_file),
       samples = prepared$samples, up = length(up), down = length(down), selected = c(up, down))
}

run_deseq2_dataset <- function(config, dataset, audit) {
  validated <- validate_dataset(config, dataset)
  selected_by_stratum <- list()
  if (identical(dataset, "rat_plasma")) {
    config$comparisons <- unique(as.character(validated$meta[[config$group_col]]))[-1]
  }
  strata <- if (is.null(config$strata)) NA_character_ else config$strata
  for (stratum in strata) for (comparison in config$comparisons) {
    actual_stratum <- if (is.na(stratum)) NULL else stratum
    prepared <- prepare_comparison(validated, config, comparison, actual_stratum)
    parts <- c("deseq2", dataset, if (!is.null(actual_stratum)) actual_stratum, comparison)
    result <- run_one_deseq2(prepared, config, comparison, do.call(output_path, as.list(parts)))
    key <- if (is.null(actual_stratum)) "__all__" else actual_stratum
    selected_by_stratum[[key]] <- unique(c(selected_by_stratum[[key]], result$selected))
    audit <- audit_add(audit, "outputs", result$outputs)
    audit <- audit_add(audit, "samples", result$samples)
    audit <- audit_add(audit, "intermediate", paste(parts, paste0("up=", result$up), paste0("down=", result$down), collapse = ":"))
  }
  if (isTRUE(config$pairwise_treatments)) {
    for (stratum in strata) {
      actual_stratum <- if (is.na(stratum)) NULL else stratum
      all_degs <- list()
      for (pair in combn(config$comparisons, 2, simplify = FALSE)) {
        pair_config <- config
        pair_config$control <- pair[2]
        pair_config$levels <- c(pair[2], pair[1])
        prepared <- prepare_comparison(validated, pair_config, pair[1], actual_stratum)
        name <- paste0(pair[1], "_vs_", pair[2])
        parts <- c("deseq2", dataset, actual_stratum, name)
        result <- run_one_deseq2(prepared, pair_config, pair[1],
                                do.call(output_path, as.list(parts)), pairwise = TRUE, plot_name = name)
        all_degs[[name]] <- result$selected
        audit <- audit_add(audit, "outputs", result$outputs)
        audit <- audit_add(audit, "samples", result$samples)
      }
      list_file <- do.call(output_path, as.list(c("deseq2", dataset, actual_stratum, "All_DEGs_list.rds")))
      saveRDS(all_degs, list_file)
      audit <- audit_add(audit, "outputs", list_file)
    }
  }
  heatmap_outputs <- run_reference_heatmaps(validated, config, dataset, selected_by_stratum)
  audit <- audit_add(audit, "outputs", heatmap_outputs)
  audit <- audit_add(audit, "inputs", c(input_path(config$metadata), validated$count_path))
  audit
}

if (sys.nframe() == 0) {
  dataset <- get_dataset_arg(datasets)
  run_with_audit("deseq2", dataset, function(audit) run_deseq2_dataset(datasets[[dataset]], dataset, audit))
}
