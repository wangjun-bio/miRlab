
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(DESeq2)
})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
if (is.na(script_path)) script_path <- file.path(getwd(), "make_FigB_PCA_panels.R")
ROOT <- dirname(normalizePath(script_path, winslash = "/"))
INPUT <- file.path(ROOT, "input")
OUT <- file.path(ROOT, "results")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

calc_rpm_log <- function(m) {
  d <- colSums(m)
  if (any(d <= 0)) stop("A sample has zero library size")
  log2(t(t(m) / d) * 1e6 + 1)
}

pca_theme_small <- function() {
  theme_linedraw(base_size = 6) +
    theme(
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.20),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.30),
      axis.line = element_blank(),
      axis.ticks = element_line(colour = "black", linewidth = 0.20),
      axis.ticks.length = unit(0.04, "cm"),
      axis.text = element_text(colour = "black", size = 4.5),
      axis.title = element_text(size = 5.5, colour = "black"),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.box = "vertical",
      legend.title = element_blank(),
      legend.text = element_text(size = 4.2),
      legend.key.size = unit(0.14, "cm"),
      legend.spacing.x = unit(0.03, "cm"),
      legend.spacing.y = unit(0.01, "cm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.background = element_blank(),
      legend.box.background = element_blank(),
      plot.margin = margin(0.02, 0.10, 0.01, 0.02, "cm"),
      plot.title = element_blank(),
      plot.background = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA)
    )
}

make_panel <- function(df, group_var, group_colours, group_labels,
                       shape_values, pc1, pc2, colour_rows) {
  df <- df[is.finite(df$PC1) & is.finite(df$PC2), , drop = FALSE]
  df$group <- factor(df[[group_var]], levels = names(group_colours))
  df$batch <- factor(df$batch, levels = names(shape_values))
  hulls <- do.call(rbind, lapply(split(df, df$group), function(d) {
    d[grDevices::chull(d$PC1, d$PC2), , drop = FALSE]
  }))
  hulls$group <- factor(hulls$group, levels = names(group_colours))
  ggplot(df, aes(PC1, PC2, colour = group, shape = batch)) +
    geom_polygon(data = hulls, aes(PC1, PC2, fill = group),
                 inherit.aes = FALSE, alpha = 0.20, colour = NA) +
    geom_point(size = 0.9, stroke = 0.15, alpha = 0.95) +
    scale_colour_manual(values = group_colours, labels = group_labels, drop = FALSE) +
    scale_fill_manual(values = group_colours, drop = FALSE) +
    scale_shape_manual(values = shape_values, drop = FALSE) +
    labs(x = sprintf("PC1 (%.2f%%)", pc1),
         y = sprintf("PC2 (%.2f%%)", pc2),
         colour = NULL, shape = NULL) +
    pca_theme_small() +
    guides(
      fill = "none",
      colour = guide_legend(nrow = colour_rows, byrow = TRUE,
                            override.aes = list(size = 1.0, stroke = 0.15)),
      shape = guide_legend(nrow = 1, byrow = TRUE,
                           override.aes = list(size = 1.0, stroke = 0.15))
    )
}

save_panel <- function(p, stem, w_cm, h_cm) {
  ggsave(file.path(OUT, paste0(stem, ".pdf")), p,
         width = w_cm, height = h_cm, units = "cm",
         device = grDevices::cairo_pdf)
  ggsave(file.path(OUT, paste0(stem, ".png")), p,
         width = w_cm, height = h_cm, units = "cm", dpi = 600)
  ggsave(file.path(OUT, paste0(stem, "_preview.png")), p,
         width = w_cm * 4, height = h_cm * 4, units = "cm", dpi = 300)
}

mouse_counts <- as.matrix(read.csv(
  file.path(INPUT, "mouse_tdr_type_counts.csv"),
  row.names = 1, check.names = FALSE
))
storage.mode(mouse_counts) <- "numeric"
mouse_manifest_file <- file.path(INPUT, "q3_sample_manifest.csv")
mouse_manifest <- read.csv(mouse_manifest_file,
                           stringsAsFactors = FALSE, check.names = FALSE)
mouse_manifest$tissue <- factor(mouse_manifest$tissue, levels = c("Lung", "RV"))
mouse_manifest$cohort <- factor(mouse_manifest$cohort, levels = c("Discovery", "Validation"))
if ("biological_state" %in% colnames(mouse_manifest)) {
  mouse_manifest$biological_state <- trimws(as.character(mouse_manifest$biological_state))
  if (!all(mouse_manifest$biological_state == "NOR")) {
    stop("Mouse q3 manifest must contain NOR for all biological_state values")
  }
}
mouse_manifest <- mouse_manifest[order(mouse_manifest$cohort,
                                       mouse_manifest$tissue,
                                       mouse_manifest$sample_number), , drop = FALSE]
if (!all(mouse_manifest$count_column %in% colnames(mouse_counts))) {
  stop("Mouse manifest sample missing from mouse matrix")
}
mouse_counts <- mouse_counts[, mouse_manifest$count_column, drop = FALSE]

disc <- mouse_manifest$cohort == "Discovery"
disc_counts <- mouse_counts[, mouse_manifest$count_column[disc], drop = FALSE]
keep <- rowSums(disc_counts >= 5) >= 2
disc_counts <- disc_counts[keep, , drop = FALSE]
coldata <- data.frame(
  tissue = factor(mouse_manifest$tissue[disc], levels = c("RV", "Lung")),
  row.names = mouse_manifest$count_column[disc]
)
dds <- DESeqDataSetFromMatrix(round(disc_counts), colData = coldata, design = ~ tissue)
dds <- DESeq(dds, quiet = TRUE)
mouse_res <- as.data.frame(results(dds, contrast = c("tissue", "Lung", "RV")))
mouse_res$feature <- rownames(mouse_res)
mouse_sig <- mouse_res$feature[!is.na(mouse_res$pvalue) &
                               abs(mouse_res$log2FoldChange) > 1 &
                               mouse_res$pvalue < 0.05]

mouse_expr <- calc_rpm_log(mouse_counts)
mouse_features <- intersect(mouse_sig, rownames(mouse_expr))
mouse_matrix <- t(mouse_expr[mouse_features, mouse_manifest$count_column, drop = FALSE])
mouse_matrix <- mouse_matrix[, apply(mouse_matrix, 2, sd) > 0, drop = FALSE]
mouse_fit <- prcomp(mouse_matrix, center = TRUE, scale. = TRUE)
mouse_var <- 100 * mouse_fit$sdev^2 / sum(mouse_fit$sdev^2)
mouse_scores <- as.data.frame(mouse_fit$x[, 1:2, drop = FALSE])
mouse_scores$count_column <- rownames(mouse_scores)
mouse_plot_data <- merge(
  mouse_scores,
  mouse_manifest[, c("count_column", "cohort", "tissue")],
  by = "count_column", sort = FALSE
)
mouse_plot_data$batch <- factor(
  ifelse(mouse_plot_data$cohort == "Discovery", "Batch 1", "Batch 2"),
  levels = c("Batch 1", "Batch 2")
)
mouse_plot_data$tissue <- factor(mouse_plot_data$tissue, levels = c("Lung", "RV"))

mouse_colours <- c(Lung = "#F4A582", RV = "#009E73")
mouse_labels <- c(Lung = "Lung", RV = "RV")
batch_shapes <- c("Batch 1" = 16, "Batch 2" = 17)
p_mouse <- make_panel(
  mouse_plot_data, "tissue", mouse_colours, mouse_labels, batch_shapes,
  pc1 = mouse_var[1], pc2 = mouse_var[2], colour_rows = 1
)
save_panel(p_mouse, "FigB_PCA_1_mouse_combined_signature", 2.7412, 3.0038)

read_rat_counts <- function() {
  a <- read.csv(file.path(INPUT, "Rat tissue_mergedtDRtype_counts.csv"),
                row.names = 1, check.names = FALSE)
  b <- read.csv(file.path(INPUT, "2611newdata_merged_tdr_type_counts.csv"),
                row.names = 1, check.names = FALSE)
  a <- as.matrix(a); b <- as.matrix(b)
  storage.mode(a) <- "integer"; storage.mode(b) <- "integer"
  shared <- intersect(rownames(a), rownames(b))
  list(batch1 = a[shared, , drop = FALSE], batch2 = b[shared, , drop = FALSE], shared = shared)
}

read_rat_manifest <- function() {
  x <- read.csv(file.path(INPUT, "grouping_sheet1.csv"),
                check.names = FALSE, stringsAsFactors = FALSE)
  x <- x[, 1:5]
  colnames(x) <- c("count_column", "animal_id", "animal_group", "group", "batch")
  x[] <- lapply(x, as.character)
  x$batch <- factor(x$batch, levels = c("Batch1", "Batch2"))
  x$tissue <- factor(sub("^.*_", "", x$group), levels = c("PA", "RV"))
  x$condition <- factor(sub("_.*$", "", x$group), levels = c("NC", "HYP1", "HYP14", "HYP21"))
  x$display_id <- ifelse(x$batch == "Batch1",
                         sub("_data\\.csv$", "", x$count_column), x$animal_id)
  if (anyNA(x$tissue) || anyNA(x$condition)) stop("Unrecognised rat group label")
  if (anyDuplicated(x$count_column)) stop("Duplicated rat count_column")
  x[order(x$batch, x$tissue, x$condition, x$animal_id), , drop = FALSE]
}

rat_de <- function(m, meta, batch, tissue) {
  md <- meta[meta$batch == batch & meta$tissue == tissue, , drop = FALSE]
  md <- md[order(md$condition, md$animal_id), , drop = FALSE]
  cm <- m[, md$count_column, drop = FALSE]
  keep <- rowSums(cm >= 10) >= 3
  cm <- cm[keep, , drop = FALSE]
  cd <- data.frame(condition = factor(as.character(md$condition), levels = c("NC", "HYP1", "HYP14", "HYP21")),
                   row.names = md$count_column)
  dds <- DESeq2::DESeqDataSetFromMatrix(cm, cd, design = ~ condition)
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  out <- list()
  for (case in c("HYP1", "HYP14", "HYP21")) {
    z <- as.data.frame(DESeq2::results(dds, contrast = c("condition", case, "NC")))
    z$feature <- rownames(z)
    z$significant <- !is.na(z$padj) & z$padj < 0.05 & abs(z$log2FoldChange) >= 1
    out[[case]] <- z
  }
  out
}

projection_pca <- function(expression, meta, features, tissue) {
  md1 <- meta[meta$batch == "Batch1" & meta$tissue == tissue, , drop = FALSE]
  md2 <- meta[meta$batch == "Batch2" & meta$tissue == tissue, , drop = FALSE]
  feats <- intersect(features, rownames(expression))
  train <- t(expression[feats, md1$count_column, drop = FALSE])
  test <- t(expression[feats, md2$count_column, drop = FALSE])
  keep <- apply(train, 2, stats::sd, na.rm = TRUE) > 0
  train <- train[, keep, drop = FALSE]
  test <- test[, keep, drop = FALSE]
  fit <- stats::prcomp(train, center = TRUE, scale. = TRUE)
  test_scaled <- sweep(sweep(test, 2, fit$center, "-"), 2, fit$scale, "/")
  projected <- test_scaled %*% fit$rotation
  scores <- rbind(
    data.frame(count_column = rownames(fit$x), PC1 = fit$x[, 1], PC2 = fit$x[, 2]),
    data.frame(count_column = rownames(projected), PC1 = projected[, 1], PC2 = projected[, 2])
  )
  d <- merge(scores, meta[, c("count_column", "animal_id", "display_id", "condition", "batch", "tissue")],
             by = "count_column", sort = FALSE)
  d$condition <- factor(as.character(d$condition), levels = c("NC", "HYP1", "HYP14", "HYP21"))
  d$batch <- factor(as.character(d$batch), levels = c("Batch1", "Batch2"),
                    labels = c("Batch 1", "Batch 2"))
  var <- 100 * fit$sdev^2 / sum(fit$sdev^2)
  list(scores = d, variance = var[1:2], features = colnames(train))
}

rat_data <- read_rat_counts()
rat_meta <- read_rat_manifest()
if (!all(rat_meta$count_column[rat_meta$batch == "Batch1"] %in% colnames(rat_data$batch1)) ||
    !all(rat_meta$count_column[rat_meta$batch == "Batch2"] %in% colnames(rat_data$batch2))) {
  stop("Rat manifest sample missing from batch matrix")
}
b1 <- rat_data$batch1[, rat_meta$count_column[rat_meta$batch == "Batch1"], drop = FALSE]
b2 <- rat_data$batch2[, rat_meta$count_column[rat_meta$batch == "Batch2"], drop = FALSE]
merged <- cbind(b1, b2)
rat_meta <- rat_meta[match(colnames(merged), rat_meta$count_column), , drop = FALSE]
logcpm <- calc_rpm_log(merged)

rat_panels <- list()
rat_colours <- c(NC = "grey60", HYP1 = "#E76254", HYP14 = "#009E73", HYP21 = "#0C437A")
rat_labels <- c(NC = "NOR", HYP1 = "HYP 1D", HYP14 = "HYP 14D", HYP21 = "HYP 21D")
for (tissue in c("PA", "RV")) {
  d1 <- rat_de(b1, rat_meta, "Batch1", tissue)
  signature <- unique(unlist(lapply(d1, function(z) z$feature[z$significant])))
  pca <- projection_pca(logcpm, rat_meta, signature, tissue)
  p <- make_panel(
    pca$scores, "condition", rat_colours, rat_labels, batch_shapes,
    pc1 = pca$variance[1], pc2 = pca$variance[2], colour_rows = 2
  )
  rat_panels[[tissue]] <- p
  save_panel(p, paste0("FigB_PCA_", ifelse(tissue == "PA", "2", "3"),
                       "_rat_", tissue, "_signature"),
             2.7412, 3.0038)
}

combined <- (p_mouse | rat_panels[["PA"]] | rat_panels[["RV"]]) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 6, face = "bold"))
ggsave(file.path(OUT, "FigB_PCA_preview_3panels.png"), combined,
       width = 10.5, height = 4.2, units = "cm", dpi = 600)
ggsave(file.path(OUT, "FigB_PCA_preview_3panels.pdf"), combined,
       width = 10.5, height = 4.2, units = "cm", device = grDevices::cairo_pdf)

cat("FigB rebuilt from expression matrices; mouse features =", length(mouse_features),
    "; output:", OUT, "\n")
