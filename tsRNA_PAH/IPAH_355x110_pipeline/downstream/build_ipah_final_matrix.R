args <- commandArgs(trailingOnly = FALSE)
script_file <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(script_file)) dirname(normalizePath(sub("^--file=", "", script_file[1]), winslash = "/")) else normalizePath(".")
pipeline_dir <- dirname(script_dir)
info_dir <- file.path(pipeline_dir, "per_sample", "tDR_info")
count_dir <- file.path(pipeline_dir, "per_sample", "tDRcounts")
position_file <- file.path(pipeline_dir, "reference", "tRNA_position.csv")
order_file <- file.path(pipeline_dir, "reference", "sample_order.txt")
out_args <- commandArgs(trailingOnly = TRUE)
out_file <- if (length(out_args)) out_args[1] else file.path(pipeline_dir, "output", "IPAH_mergedtDRtype_counts_reproduced.csv")

build_position_levels <- function(position_values, base_levels) {
  update <- as.character(base_levels)
  inserts <- unique(position_values[grepl("i", position_values)])
  for (insert in inserts) {
    if (grepl("-1", insert)) {
      number <- gsub("i|-1", "", insert)
      value <- paste0(number, "-i")
    } else if (grepl("i1", insert)) {
      number <- gsub("i1", "", insert)
      value <- paste0(number, "i")
    } else if (grepl("i2", insert)) {
      number <- gsub("i2", "", insert)
      value <- paste0(number, "ii")
    } else stop("Unrecognized insert format: ", insert)
    at <- match(number, update)
    if (is.na(at)) stop("Insertion anchor is absent from tRNA_position.csv: ", number)
    update <- append(update, value, after = at)
  }
  unique(update)
}

position_range <- function(levels, start, end) {
  first <- match(start, levels)
  last <- match(end, levels)
  if (is.na(first) || is.na(last)) stop("Required position range missing: ", start, "..", end)
  levels[first:last]
}

classify_tdr <- function(info, base_levels, allow_unalkb_rule = TRUE) {
  split <- strsplit(as.character(info$position), "\\..")
  info$Start <- vapply(split, `[`, character(1), 1)
  info$End <- vapply(split, `[`, character(1), 2)
  levels <- build_position_levels(unique(c(info$Start, info$End)), base_levels)
  r5a <- position_range(levels, levels[1], "16")
  r5b <- position_range(levels, levels[1], "24")
  r5c <- position_range(levels, levels[1], "30")
  h5 <- position_range(levels, "30", "40")
  r3start <- position_range(levels, "48", "76")
  r3end <- position_range(levels, "72", "76")
  h3start <- position_range(levels, "30", "36")
  internal <- position_range(levels, "4", "70")
  info$tDRstype <- "other"
  info$tDRstype[info$Start <= 3 & info$End %in% r5c] <- "tRF-5c"
  info$tDRstype[info$Start <= 3 & info$End %in% r5b] <- "tRF-5b"
  info$tDRstype[info$Start <= 3 & info$End %in% r5a] <- "tRF-5a"
  info$tDRstype[info$Start <= 3 & info$End %in% h5] <- "5'tRH"
  info$tDRstype[info$Start %in% r3start & info$End %in% r3end] <- "tRF-3"
  if (allow_unalkb_rule) {
    unalkb <- position_range(levels, "54", "60")
    info$tDRstype[info$Start %in% r3start & info$End %in% unalkb] <- "tRF-3"
    info$tDRstype[info$Start %in% unalkb & info$End %in% r3end] <- "3'tRH"
  }
  info$tDRstype[info$Start %in% h3start & info$End %in% r3end] <- "3'tRH"
  info$tDRstype[info$Start %in% internal & info$End %in% internal] <- "i-tRF"
  info
}

merge_wide <- function(current, incoming, key) {
  if (is.null(current)) return(incoming)
  merge(current, incoming, by = key, all = TRUE)
}

position_data <- read.csv(position_file, header = TRUE, check.names = FALSE)
base_levels <- position_data[[1]]
files <- sort(list.files(info_dir, pattern = "_uniq_tDRs-tDR-info.txt$", full.names = TRUE))
merged_counts <- NULL
samples <- character()
for (path in files) {
  info <- read.table(path, sep = "\t", header = TRUE)
  has_i11 <- any(grepl("i1-1", as.character(info$position), fixed = TRUE))
  base_use <- base_levels
  if (has_i11) base_use <- base_use[!grepl("^e", base_use) & base_use != "20a"]
  info <- classify_tdr(info, base_use, TRUE)
  prefix <- sub("_uniq.*$|-tDR.*$", "", basename(path))
  count_path <- file.path(count_dir, paste0(prefix, "_tDRcounts.txt"))
  counts <- read.table(count_path, header = TRUE, sep = "\t")
  counts$seqname <- vapply(strsplit(as.character(counts$Name), "\\|"), `[`, character(1), 2)
  counts$seqname <- sub(" .*", "", counts$seqname)
  info <- merge(info, counts[, c("seqname", "Count")], by.x = "seq_name", by.y = "seqname")
  info$name <- sub("^tDR-[^-]+:[^-]+-", "", info$tDR_name)
  info$cluster_name <- paste0("tDR-", info$tDRstype, "-", info$name)
  feature <- aggregate(Count ~ cluster_name, info, sum)
  names(feature) <- c("tDR_name", prefix)
  merged_counts <- merge_wide(merged_counts, feature, "tDR_name")
  samples <- c(samples, prefix)
}
merged_counts[is.na(merged_counts)] <- 0
if (file.exists(order_file)) {
  sample_order <- readLines(order_file)
  sample_order <- sample_order[sample_order %in% colnames(merged_counts)]
  merged_counts <- merged_counts[, c("tDR_name", sample_order), drop = FALSE]
} else merged_counts <- merged_counts[, c("tDR_name", samples), drop = FALSE]
write.csv(merged_counts, out_file, row.names = FALSE)
cat("rows:", nrow(merged_counts), "samples:", length(samples), "output:", out_file, "\n")
