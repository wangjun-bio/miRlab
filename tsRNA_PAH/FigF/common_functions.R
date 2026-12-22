script_file <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (!length(hit)) return(normalizePath(".", winslash = "/", mustWork = FALSE))
  normalizePath(sub("^--file=", "", hit[1]), winslash = "/", mustWork = FALSE)
}

project_dir <- function() {
  start <- dirname(script_file())
  if (basename(start) %in% c("entrypoints", "tests")) start <- dirname(start)
  normalizePath(start, winslash = "/", mustWork = FALSE)
}

source_project <- function(relative_path) {
  source(file.path(project_dir(), relative_path), chdir = FALSE)
}

input_path <- function(relative_path) {
  normalizePath(file.path(project_root, relative_path), winslash = "/", mustWork = FALSE)
}

output_path <- function(...) {
  normalizePath(file.path(project_dir(), "results", ...), winslash = "/", mustWork = FALSE)
}

assert_input_file <- function(path) {
  if (!file.exists(path)) stop("path could not be corrected: ", path)
  path
}

assert_input_dir <- function(path) {
  if (!dir.exists(path)) stop("path could not be corrected: ", path)
  path
}

ensure_output_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE)
  path
}

calc_rpm_log <- function(count_matrix) {
  lib_sizes <- colSums(count_matrix)
  if (any(lib_sizes <= 0)) stop("Cannot calculate RPM: a sample has zero library size")
  log2(t(t(count_matrix) / lib_sizes) * 1e6 + 1)
}

read_count_matrix <- function(path, sample_transform = NULL) {
  data <- read.csv(assert_input_file(path), check.names = FALSE, row.names = 1)
  matrix <- as.matrix(data)
  storage.mode(matrix) <- "numeric"
  if (!is.null(sample_transform)) colnames(matrix) <- sample_transform(colnames(matrix))
  matrix
}

resolve_count_matrix_path <- function(config, dataset) {
  mode <- if (is.null(config$matrix_mode)) "cluster" else config$matrix_mode
  if (identical(mode, "raw_gene")) {
    return(output_path("raw_gene_counts", paste0(dataset, "_raw_gene_count_matrix.csv")))
  }
  if (identical(mode, "cluster") || identical(mode, "type")) {
    return(input_path(config$counts))
  }
  stop("Unknown matrix_mode for ", dataset, ": ", mode)
}

validate_dataset <- function(config, dataset) {
  meta <- read.csv(assert_input_file(input_path(config$metadata)), check.names = FALSE)
  if (!is.null(config$metadata_transform)) meta <- config$metadata_transform(meta)
  required <- c(config$sample_col, config$group_col)
  if (!is.null(config$stratum_col)) required <- c(required, config$stratum_col)
  missing <- setdiff(required, colnames(meta))
  if (length(missing)) stop("Metadata columns missing: ", paste(missing, collapse = ", "))
  count_path <- resolve_count_matrix_path(config, dataset)
  counts <- read_count_matrix(count_path, config$sample_transform)
  overlap <- intersect(colnames(counts), meta[[config$sample_col]])
  if (length(overlap) < 2) stop("Fewer than two metadata/count sample IDs overlap")
  list(meta = meta, counts = counts, overlap = overlap, count_path = count_path)
}

new_audit <- function(workflow, dataset = NA_character_) {
  list(workflow = workflow, dataset = dataset, start = Sys.time(),
       inputs = character(), outputs = character(), samples = character(),
       intermediate = character(), status = "running", message = "")
}

audit_add <- function(audit, field, values) {
  audit[[field]] <- unique(c(audit[[field]], as.character(values)))
  audit
}

write_audit <- function(audit) {
  enabled <- tolower(Sys.getenv("AATRNA_AUDIT", "1")) %in% c("1", "true", "yes", "on")
  if (!enabled) return(invisible(audit))
  end <- Sys.time()
  report_file <- file.path(project_dir(), "audit_report.tsv")
  clean <- function(x) gsub("[\t\r\n]+", " ", paste(x, collapse = "|"))
  row <- data.frame(
    timestamp = format(end, "%Y-%m-%dT%H:%M:%S%z"),
    workflow = audit$workflow, dataset = audit$dataset,
    inputs = clean(audit$inputs), outputs = clean(audit$outputs),
    samples = clean(audit$samples), intermediate = clean(audit$intermediate),
    elapsed_seconds = round(as.numeric(difftime(end, audit$start, units = "secs")), 3),
    status = audit$status, message = clean(audit$message),
    stringsAsFactors = FALSE
  )
  write.table(row, report_file, sep = "\t", row.names = FALSE,
              col.names = !file.exists(report_file), append = file.exists(report_file), quote = TRUE)
  print(row)
  invisible(audit)
}

run_with_audit <- function(workflow, dataset, fun) {
  audit <- new_audit(workflow, dataset)
  tryCatch({
    audit <- fun(audit)
    audit$status <- "success"
    write_audit(audit)
  }, error = function(error) {
    audit$status <- "failed"
    audit$message <- conditionMessage(error)
    write_audit(audit)
    stop(error)
  })
}

get_dataset_arg <- function(datasets) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) || !args[1] %in% names(datasets)) {
    stop("Provide one dataset: ", paste(names(datasets), collapse = ", "))
  }
  args[1]
}
