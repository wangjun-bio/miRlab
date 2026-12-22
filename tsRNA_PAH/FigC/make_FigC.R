source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "common_functions.R"))
source_project("dataset_configuration.R")
source_project("differential_expression_analysis.R")

run_ipah_train_test <- function(config, audit) {
  validated <- validate_dataset(config, "ipah")

  assignment_file <- Sys.getenv(
    "IPAH_COHORT_ASSIGNMENT",
    file.path(project_root, "splits", "ipah_cohort_assignment.csv")
  )
  assignment_file <- assert_input_file(assignment_file)
  assignment <- read.csv(assignment_file, check.names = FALSE, stringsAsFactors = FALSE)
  required_assignment <- c("ID", "cohort", "group")
  if (!all(required_assignment %in% colnames(assignment))) {
    stop("Cohort assignment must contain ID, cohort and group columns")
  }
  assignment$ID <- trimws(as.character(assignment$ID))
  assignment$cohort <- trimws(as.character(assignment$cohort))
  assignment$group <- trimws(as.character(assignment$group))
  if (anyDuplicated(assignment$ID)) stop("Duplicate IDs in cohort assignment")
  if (!all(assignment$cohort %in% c("Training", "Validation"))) {
    stop("Cohort labels must be Training or Validation")
  }

  samples <- intersect(assignment$ID, intersect(colnames(validated$counts), validated$meta[[config$sample_col]]))
  missing_counts <- setdiff(assignment$ID, colnames(validated$counts))
  missing_meta <- setdiff(assignment$ID, validated$meta[[config$sample_col]])
  if (length(missing_counts) || length(missing_meta)) {
    stop("Cohort assignment IDs missing from counts or metadata")
  }
  if (length(samples) != nrow(assignment)) stop("Not all assigned samples are present")

  meta <- validated$meta[match(samples, validated$meta[[config$sample_col]]), , drop = FALSE]
  rownames(meta) <- samples
  meta[[config$group_col]] <- factor(meta[[config$group_col]], levels = config$levels)
  assignment$meta_group <- ifelse(assignment$group == "Control", "NOR", assignment$group)
  assigned_group <- assignment$meta_group[match(samples, assignment$ID)]
  if (!identical(as.character(meta[[config$group_col]]), assigned_group)) {
    stop("Assignment group does not match metadata group")
  }
  prepared <- list(counts = validated$counts[, samples, drop = FALSE], meta = meta,
                   samples = samples)

  train_samples <- assignment$ID[assignment$cohort == "Training"]
  test_samples <- assignment$ID[assignment$cohort == "Validation"]
  if (length(train_samples) != 78L || length(test_samples) != 32L) {
    stop("Expected fixed split of 78 Training and 32 Validation samples")
  }
  if (length(intersect(train_samples, test_samples))) stop("Training and Validation overlap")
  if (!all(c(train_samples, test_samples) %in% colnames(prepared$counts))) {
    stop("Assigned sample missing from prepared count matrix")
  }

  split_dir <- ensure_output_dir(output_path("splits", "ipah"))
  train_file <- file.path(split_dir, "train_counts.csv")
  test_file <- file.path(split_dir, "test_counts.csv")
  write.csv(t(prepared$counts[, train_samples, drop = FALSE]), train_file)
  write.csv(t(prepared$counts[, test_samples, drop = FALSE]), test_file)

  train <- prepare_comparison(
    list(counts = prepared$counts[, train_samples, drop = FALSE],
         meta = prepared$meta[train_samples, , drop = FALSE]),
    config, "IPAH"
  )
  result <- run_one_deseq2(train, config, "IPAH", output_path("deseq2", "ipah_train", "IPAH"),
                          control_label = "NOR")
  audit <- audit_add(audit, "inputs", c(input_path(config$metadata), validated$count_path, assignment_file))
  audit <- audit_add(audit, "outputs", c(train_file, test_file, result$outputs))
  audit <- audit_add(audit, "samples", c(train_samples, test_samples))
  audit_add(audit, "intermediate", c(
    paste0("assignment_source=", assignment_file),
    paste0("training=", length(train_samples)),
    paste0("validation=", length(test_samples))
  ))
}

if (sys.nframe() == 0) {
  run_with_audit("ipah_train_test", "ipah", function(audit) run_ipah_train_test(datasets$ipah, audit))
}
