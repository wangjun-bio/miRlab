source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "common_functions.R"))
source_project("dataset_configuration.R")

get_roc_df <- function(roc_obj, label) {
  roc_ci <- pROC::ci.se(roc_obj, specificities = seq(0, 1, 0.01))
  data.frame(FPR = 1 - as.numeric(rownames(roc_ci)), TPR = roc_ci[, 2],
             TPR_low = roc_ci[, 1], TPR_up = roc_ci[, 3], Group = label)
}

read_split_counts <- function(path) {
  data <- read.csv(assert_input_file(path), row.names = 1, check.names = FALSE)
  data[] <- lapply(data, as.numeric)
  data
}

split_expression <- function(counts_by_sample, meta, config) {
  samples <- intersect(rownames(counts_by_sample), meta[[config$sample_col]])
  if (length(samples) < 2) stop("Fewer than two metadata/split-matrix samples overlap")
  counts_by_sample <- counts_by_sample[samples, , drop = FALSE]
  sample_meta <- meta[match(samples, meta[[config$sample_col]]), , drop = FALSE]
  expression <- as.data.frame(t(calc_rpm_log(t(as.matrix(counts_by_sample)))))
  expression$group <- factor(sample_meta[[config$group_col]], levels = config$levels)
  expression
}

run_ipah_clinical <- function(config, audit) {
  suppressPackageStartupMessages({library(pROC); library(ggplot2); library(ggpubr)})
  meta_file <- assert_input_file(input_path(config$metadata))
  meta <- read.csv(meta_file, check.names = FALSE)
  train_file <- assert_input_file(output_path("splits", "ipah", "train_counts.csv"))
  test_file <- assert_input_file(output_path("splits", "ipah", "test_counts.csv"))
  train_expr <- split_expression(read_split_counts(train_file), meta, config)
  test_expr <- split_expression(read_split_counts(test_file), meta, config)

  result_dir <- output_path("deseq2", "ipah_train", "IPAH")
  up_file <- assert_input_file(file.path(result_dir, "significant_up.rds"))
  down_file <- assert_input_file(file.path(result_dir, "significant_down.rds"))
  candidates <- unique(c(unlist(readRDS(up_file), use.names = FALSE),
                         unlist(readRDS(down_file), use.names = FALSE)))
  candidates <- intersect(candidates, colnames(train_expr))
  if (!length(candidates)) stop("No training-set significant IPAH features occur in the training matrix")
  roc_objects <- setNames(lapply(candidates, function(feature) {
    roc(train_expr$group, train_expr[[feature]], levels = config$levels, quiet = TRUE)
  }), candidates)
  ranking <- do.call(rbind, lapply(candidates, function(feature) {
    obj <- roc_objects[[feature]]; interval <- ci.auc(obj)
    data.frame(gene = feature, AUC = as.numeric(auc(obj)),
               CI_low = interval[1], CI_high = interval[3])
  }))
  ranking <- ranking[order(-ranking$AUC), , drop = FALSE]

  selected <- c("tDR-tRF-3-Glu-TTC-2",
                "tDR-tRF-3-Leu-CAG-1",
                "tDR-i-tRF-Trp-CCA-4",
                "tDR-3'tRH-Trp-CCA-4",
                "tDR-i-tRF-Arg-TCT-1")
  missing_selected <- setdiff(selected, intersect(colnames(train_expr), colnames(test_expr)))
  if (length(missing_selected)) stop("Source-selected IPAH features missing from a split matrix: ",
                                     paste(missing_selected, collapse = ", "))
  out_dir <- ensure_output_dir(output_path("clinical", "ipah"))
  ranking_file <- file.path(out_dir, "candidate_auc.csv")
  write.csv(ranking, ranking_file, row.names = FALSE)
  outputs <- ranking_file; tests <- list(); zeros <- list(); feature_curves <- list()

  for (feature in selected) {
    frame <- data.frame(group = train_expr$group, expression = train_expr[[feature]])
    p_value <- wilcox.test(expression ~ group, frame)$p.value
    tests[[feature]] <- data.frame(feature = feature, pvalue = p_value)
    zeros[[feature]] <- do.call(rbind, lapply(config$levels, function(level) {
      values <- frame$expression[frame$group == level]
      data.frame(feature = feature, group = level, zero_count = sum(values == 0),
                 total = length(values), zero_ratio = mean(values == 0))
    }))
    p_df <- data.frame(group1 = "NOR", group2 = "IPAH", y.position = max(frame$expression) * 1.1,
                       p_label = if (p_value < 0.001) "p < 0.001" else
                         paste0("p = ", format(round(p_value, 3), nsmall = 3)))
    box <- ggplot(frame, aes(group, expression, fill = group)) +
      geom_boxplot(outlier.shape = NA, alpha = 0.7) +
      geom_jitter(width = 0.15, size = 1.5, alpha = 0.6) + theme_classic() +
      labs(x = "", y = "Log2RPM", title = feature) +
      scale_fill_manual(values = c(NOR = "#4DBBD5", IPAH = "#E64B35")) +
      theme(legend.position = "none", strip.text = element_text(size = 12, face = "bold")) +
      stat_pvalue_manual(p_df, label = "p_label", xmin = "group1", xmax = "group2",
                         y.position = "y.position", tip.length = 0.03, inherit.aes = FALSE)
    safe <- gsub("[^A-Za-z0-9._-]", "_", feature)
    box_pdf <- file.path(out_dir, paste0("boxplot_", safe, ".pdf"))
    box_png <- file.path(out_dir, paste0("boxplot_", safe, ".png"))
    ggsave(box_pdf, box, width = 2.5, height = 3, bg = "white")
    ggsave(box_png, box, width = 2.5, height = 3, bg = "white")
    obj <- roc(train_expr$group, train_expr[[feature]], levels = config$levels, quiet = TRUE)
    feature_curves[[feature]] <- data.frame(FPR = 1 - obj$specificities, TPR = obj$sensitivities,
      Gene = paste0(feature, " (AUC = ", sprintf("%.3f", auc(obj)), ")"))
    outputs <- c(outputs, box_pdf, box_png)
  }

  colors <- c("#E64B35", "#4DBBD5", "#00A087", "#EF8A47", "#FFD06F")
  feature_plot <- ggplot(do.call(rbind, feature_curves), aes(FPR, TPR, color = Gene)) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50", linewidth = 0.4) +
    geom_line(linewidth = 0.8) + scale_color_manual(values = colors) +
    scale_x_continuous(expand = c(0, 0), limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    labs(x = "False Positive Rate (1 - Specificity)", y = "True Positive Rate (Sensitivity)") +
    theme_classic(base_size = 11) +
    theme(text = element_text(color = "black"), axis.text = element_text(color = "black", size = 10),
          axis.title = element_text(size = 11, face = "plain"),
          axis.line = element_line(linewidth = 0.5, color = "black"),
          axis.ticks = element_line(linewidth = 0.5, color = "black"),
          axis.ticks.length = grid::unit(-0.25, "cm"), legend.position = c(0.95, 0.05),
          legend.justification = c(1, 0), legend.background = element_blank(),
          legend.title = element_blank(), legend.text = element_text(size = 9),
          legend.key.size = grid::unit(0.6, "cm"), legend.key = element_blank(),
          plot.margin = margin(t = 5, r = 10, b = 5, l = 5, unit = "pt"), aspect.ratio = 1) +
    coord_fixed(ratio = 1)
  feature_pdf <- file.path(out_dir, "selected_features_roc.pdf")
  feature_png <- file.path(out_dir, "selected_features_roc.png")
  ggsave(feature_pdf, feature_plot, width = 5, height = 5, bg = "white")
  ggsave(feature_png, feature_plot, width = 5, height = 5, bg = "white")

  model_train <- train_expr[, c(selected, "group"), drop = FALSE]
  model_test <- test_expr[, c(selected, "group"), drop = FALSE]
  model <- glm(group ~ ., data = model_train, family = binomial)
  model_train$prob <- predict(model, newdata = model_train, type = "response")
  model_test$prob <- predict(model, newdata = model_test, type = "response")
  model_train$index <- predict(model, newdata = model_train, type = "link")
  model_test$index <- predict(model, newdata = model_test, type = "link")
  roc_train <- roc(model_train$group, model_train$prob, levels = config$levels, quiet = TRUE)
  roc_test <- roc(model_test$group, model_test$prob, levels = config$levels, quiet = TRUE)
  auc_train <- auc(roc_train); auc_test <- auc(roc_test)
  ci_train <- ci.auc(roc_train); ci_test <- ci.auc(roc_test)
  train_curve <- get_roc_df(roc_train, paste0("Train (AUC=", sprintf("%.3f", auc_train),
    ", 95%CI ", sprintf("%.3f", ci_train[1]), "-", sprintf("%.3f", ci_train[3]), ")"))
  test_curve <- get_roc_df(roc_test, paste0("Test (AUC=", sprintf("%.3f", auc_test),
    ", 95%CI ", sprintf("%.3f", ci_test[1]), "-", sprintf("%.3f", ci_test[3]), ")"))
  train_test_plot <- ggplot(rbind(train_curve, test_curve), aes(FPR, TPR, color = Group, fill = Group)) +
    geom_ribbon(aes(ymin = TPR_low, ymax = TPR_up), alpha = 0.15, color = NA) +
    geom_line(linewidth = 1.2) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
    scale_color_manual(values = c("#D55E00", "#0072B2")) +
    scale_fill_manual(values = c("#D55E00", "#0072B2")) +
    labs(x = "False Positive Rate (1 - Specificity)", y = "True Positive Rate (Sensitivity)") +
    theme_classic(base_size = 12) +
    theme(legend.position = c(0.78, 0.20), legend.title = element_blank(),
          legend.background = element_rect(fill = "white", color = "black", linewidth = 0.3),
          legend.text = element_text(size = 9)) + coord_fixed(xlim = c(0, 1), ylim = c(0, 1))
  roc_pdf <- file.path(out_dir, "tsrna_index_roc.pdf")
  roc_png <- file.path(out_dir, "tsrna_index_roc.png")
  ggsave(roc_pdf, train_test_plot, width = 5, height = 5, bg = "white")
  ggsave(roc_png, train_test_plot, width = 5, height = 5, dpi = 600, bg = "white")

  model_train$set <- "Train"; model_test$set <- "Test"
  score_data <- rbind(model_train, model_test)
  score_data$set <- factor(score_data$set, levels = c("Train", "Test"))
  p_rows <- do.call(rbind, lapply(levels(score_data$set), function(set_name) {
    part <- score_data[score_data$set == set_name, , drop = FALSE]
    data.frame(set = set_name, p = wilcox.test(index ~ group, part, exact = FALSE)$p.value)
  }))
  p_rows$group1 <- "NOR"; p_rows$group2 <- "IPAH"
  p_rows$y.position <- max(score_data$index) * 1.08
  p_rows$p_label <- ifelse(p_rows$p < 0.001, "p < 0.001", paste0("p = ", sprintf("%.3f", p_rows$p)))
  score_plot <- ggplot(score_data, aes(group, index, fill = group)) +
    geom_boxplot(width = 0.65, outlier.shape = NA, alpha = 0.75) +
    geom_jitter(width = 0.15, size = 1.6, alpha = 0.65) + facet_wrap(~set, scales = "fixed") +
    stat_pvalue_manual(p_rows, label = "p_label", xmin = "group1", xmax = "group2",
                       y.position = "y.position", tip.length = 0.02, inherit.aes = FALSE) +
    scale_fill_manual(values = c(NOR = "#4DBBD5", IPAH = "#E64B35")) +
    labs(x = NULL, y = "tsRNA Diagnostic Score") + theme_classic(base_size = 12) +
    theme(legend.position = "none", strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = 11))
  box_pdf <- file.path(out_dir, "tsrna_index_boxplot.pdf")
  box_png <- file.path(out_dir, "tsrna_index_boxplot.png")
  ggsave(box_pdf, score_plot, width = 5.5, height = 3.5, bg = "white")
  ggsave(box_png, score_plot, width = 5.5, height = 3.5, dpi = 600, bg = "white")

  detail_files <- file.path(out_dir, c("selected_feature_tests.csv", "selected_feature_zero_ratios.csv",
                                      "index_auc.csv", "index_coefficients.csv", "index_scores.csv"))
  write.csv(do.call(rbind, tests), detail_files[1], row.names = FALSE)
  write.csv(do.call(rbind, zeros), detail_files[2], row.names = FALSE)
  write.csv(data.frame(set = c("Train", "Test"), AUC = c(as.numeric(auc_train), as.numeric(auc_test)),
                       CI_low = c(ci_train[1], ci_test[1]), CI_high = c(ci_train[3], ci_test[3])),
            detail_files[3], row.names = FALSE)
  write.csv(data.frame(term = names(coef(model)), coefficient = unname(coef(model))),
            detail_files[4], row.names = FALSE)
  write.csv(score_data, detail_files[5])
  audit <- audit_add(audit, "inputs", c(meta_file, train_file, test_file, up_file, down_file))
  audit <- audit_add(audit, "outputs", c(outputs, feature_pdf, feature_png, roc_pdf, roc_png,
                                         box_pdf, box_png, detail_files))
  audit <- audit_add(audit, "samples", c(rownames(train_expr), rownames(test_expr)))
  audit_add(audit, "intermediate", c(paste0("selected_features=", length(selected)),
                                     paste0("train=", nrow(train_expr)), paste0("test=", nrow(test_expr))))
}

if (sys.nframe() == 0) {
  run_with_audit("ipah_selected_tdrs_roc", "ipah",
                 function(audit) run_ipah_clinical(datasets$ipah, audit))
}
