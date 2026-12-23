
args <- commandArgs(FALSE)
script_file <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
script_dir <- dirname(normalizePath(script_file, winslash = "/", mustWork = FALSE))
source(file.path(script_dir, "common_functions.R"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(aplot)
})

project_root <- Sys.getenv("AATRNA_PROJECT_ROOT")
if (!nzchar(project_root)) {
  project_root <- normalizePath(file.path(dirname(script_dir), "data"), winslash = "/", mustWork = FALSE)
}
train_file <- file.path(script_dir, "results", "splits", "ipah", "train_counts.csv")
meta_file <- file.path(project_root, "AAA-tRNA-IPAH", "meta_all_sample.csv")
out_dir <- file.path(script_dir, "results", "heatmap", "ipah")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

features <- c(
  "tDR-tRF-3-Trp-CCA-4",
  "tDR-tRF-3-Leu-CAG-1",
  "tDR-tRF-3-Glu-TTC-2",
  "tDR-i-tRF-Trp-CCA-4",
  "tDR-i-tRF-Gly-CCC-4",
  "tDR-i-tRF-Cys-GCA-24",
  "tDR-i-tRF-Asp-GTC-9",
  "tDR-i-tRF-Arg-TCT-5",
  "tDR-i-tRF-Arg-TCT-1",
  "tDR-i-tRF-Arg-TCG-1",
  "tDR-i-tRF-Arg-ACG-2",
  "tDR-3'tRH-Trp-CCA-4",
  "tDR-3'tRH-Ser-GCT-3",
  "tDR-3'tRH-iMet-CAT-1",
  "tDR-3'tRH-Gly-CCC-1-M3",
  "tDR-3'tRH-Cys-GCA-17"
)

train <- read.csv(train_file, row.names = 1, check.names = FALSE)
meta <- read.csv(meta_file, check.names = FALSE)

expr <- calc_rpm_log(t(as.matrix(train)))
missing_features <- setdiff(features, rownames(expr))
if (length(missing_features)) stop("Missing Figure D features: ", paste(missing_features, collapse = ", "))

groups <- meta$type[match(colnames(expr), meta$sample)]
if (anyNA(groups)) stop("Some training samples lack group metadata")
group <- factor(groups, levels = c("NOR", "IPAH"))
sample_order <- colnames(expr)[order(group)]
ordered_group <- group[match(sample_order, colnames(expr))]

sig <- expr[features, sample_order, drop = FALSE]
sig_scaled <- t(scale(t(sig)))
heatmap_data <- as.data.frame(as.table(sig_scaled), responseName = "Expression", stringsAsFactors = FALSE)
names(heatmap_data)[1:2] <- c("Gene", "Sample")
heatmap_data$Sample <- factor(heatmap_data$Sample, levels = sample_order)
heatmap_data$Group <- ordered_group[match(as.character(heatmap_data$Sample), sample_order)]
heatmap_data$Gene <- factor(heatmap_data$Gene, levels = rev(features))

heat_colors <- colorRampPalette(c("#194977", "white", "#B71B1B"))(50)
annotation_data <- data.frame(Sample = sample_order, Group = ordered_group)
annotation_data$Sample <- factor(annotation_data$Sample, levels = sample_order)

p_main <- ggplot(heatmap_data, aes(x = Sample, y = Gene, fill = Expression)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradientn(colors = heat_colors, name = "Row Z-score", limits = c(-2, 2),
                       oob = scales::squish) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black", size = 8),
    legend.position = "right",
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    legend.key.height = grid::unit(0.8, "cm"),
    legend.key.width = grid::unit(0.3, "cm"),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    plot.margin = margin(t = 0, r = 5, b = 5, l = 5, unit = "pt")
  ) +
  coord_fixed(ratio = 2.2)

p_top <- ggplot(annotation_data, aes(x = Sample, y = 1, fill = Group)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_manual(values = c(NOR = "#4DBBD5", IPAH = "#E64B35"), name = "Group") +
  theme_void() +
  theme(plot.margin = margin(t = 5, r = 5, b = 0, l = 5, unit = "pt")) +
  coord_fixed(ratio = 1)

plot <- aplot::insert_top(p_main, p_top, height = 0.1)
ggsave(file.path(out_dir, "FigureD_training_16features.pdf"), plot,
       width = 7, height = 4.5, bg = "white")
ggsave(file.path(out_dir, "FigureD_training_16features.png"), plot,
       width = 7, height = 4.5, bg = "white", dpi = 600)
cat("Wrote FigureD_training_16features.pdf/png\n")
