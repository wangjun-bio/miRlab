default_project_root <- file.path(project_dir(), "data")

project_root <- normalizePath(
  Sys.getenv("AATRNA_PROJECT_ROOT", default_project_root),
  winslash = "/",
  mustWork = FALSE
)

datasets <- list(
  ipah = list(
    label = "IPAH plasma",
    metadata = "AAA-tRNA-IPAH/meta_all_sample.csv",
    counts = "2604data/IPAH/data/IPAH_mergedtDRtype_counts.csv",
    matrix_mode = "cluster",
    sample_col = "sample",
    group_col = "type",
    control = "NOR",
    comparisons = c("IPAH"),
    levels = c("NOR", "IPAH"),
    metric = "padj",
    tdr_type_available = TRUE,
    info_dir = "AAA-tRNA-IPAH/data/tDR_info",
    info_pattern = "uniq_tDRs-tDR-info.txt$",
    info_format = "table",
    count_dir = "AAA-tRNA-IPAH/data/tDRcounts",
    count_suffix = "_tDRcounts.txt",
    prefix_mode = "uniq",
    allow_unalkb_rule = TRUE
  ),

  rat_plasma = list(
    label = "Rat plasma",
    metadata = "aaa-three type rat plasma/data/meta.csv",
    counts = "2604data/Rat plasma/data/Rat plasma_mergedtDRtype_counts.csv",
    matrix_mode = "cluster",
    pairwise_treatments = TRUE,
    sample_col = "sampleid",
    group_col = "group",
    control = "NC",
    comparisons = c("MCT", "Hysu", "Hyp"),
    levels = c("NC", "MCT", "Hysu", "Hyp"),
    metric = "pvalue",
    tdr_type_available = TRUE,
    info_dir = "aaa-three type rat plasma/data/tDRinfo",
    info_pattern = "uniq_tDRs-tDR-info.txt$",
    info_format = "table",
    count_dir = "aaa-three type rat plasma/data/tDRcounts",
    count_suffix = "_tDRs_counts.txt",
    prefix_mode = "uniq",
    allow_unalkb_rule = TRUE
  ),

  rat_tissue = list(
    label = "Rat tissue",
    metadata = "rno/data/meta.csv",
    counts = "2604data/Rat tissue/data/Rat tissue_mergedtDRtype_counts.csv",
    matrix_mode = "cluster",
    sample_col = "SampleID",
    group_col = "timegroup",
    control = "Con21",
    comparisons = c("Hyp1", "Hyp7", "Hyp14", "Hyp21"),
    levels = c("Con21", "Hyp1", "Hyp7", "Hyp14", "Hyp21"),
    metric = "pvalue",
    stratum_col = "tissue",
    strata = c("PA", "RV"),
    metadata_transform = function(meta) {
      meta <- meta[!grepl("Con1", meta$timegroup), , drop = FALSE]
      meta$SampleID <- gsub("-", "_", meta$SampleID)
      meta$SampleID <- gsub("GDM20240404_", "", meta$SampleID)
      meta
    },
    sample_transform = function(x) gsub("_data.csv$", "", x),
    tdr_type_available = TRUE,
    info_dir = "rno/data/tDR_info",
    info_pattern = "data.csv$",
    info_format = "csv",
    prefix_mode = "data",
    allow_unalkb_rule = FALSE
  ),

  mouse_tissue = list(
    label = "Mouse tissue",
    metadata = "mus/data/meta.csv",
    counts = "2604data/mus/data/mus_mergedtDRtype_counts.csv",
    matrix_mode = "cluster",
    pairwise_treatments = TRUE,
    sample_col = "ID",
    group_col = "TimeGroup",
    control = "Nor",
    comparisons = c("H2D", "H4D", "H1W", "H2W", "H3W", "H4W"),
    levels = c("Nor", "H2D", "H4D", "H1W", "H2W", "H3W", "H4W"),
    metric = "pvalue",
    stratum_col = "TissueGroup",
    strata = c("lung", "heart", "liver"),
    metadata_transform = function(meta) {
      meta$ID <- gsub("-", "_", meta$ID)
      meta
    },
    tdr_type_available = TRUE,
    info_dir = "mus/data/tDR_info",
    info_pattern = "data.csv$",
    info_format = "csv",
    prefix_mode = "data",
    allow_unalkb_rule = FALSE
  ),

  rpasmc = list(
    label = "rPASMC PDGF",
    metadata = "pdgf/data/meta.csv",
    counts = "2604data/rPASMC/data/rPASMC-PDGF_mergedtDRtype_counts.csv",
    matrix_mode = "cluster",
    sample_col = "transid",
    group_col = "group",
    control = "NOR",
    comparisons = c("PDGF"),
    levels = c("NOR", "PDGF"),
    metric = "padj",
    tdr_type_available = TRUE,
    info_dir = "pdgf/data/tDR_info",
    info_pattern = "data.csv$",
    info_format = "csv",
    prefix_mode = "data",
    allow_unalkb_rule = FALSE
  )
)

library_condition_datasets <- list(
  condition_122324 = list(
    label = "293T library conditions",
    metadata = "122324-condition/data/meta.csv",
    sample_col = "V3",
    group_col = "condition",
    matrix_mode = "raw_gene",
    info_dir = "122324-condition/data/tDR_info",
    info_pattern = "_data.csv$",
    info_format = "csv",
    prefix_mode = "data",
    filter_to_metadata = TRUE,
    rna_length_dir = "122324-condition/data/RNA_length",
    metadata_transform = function(meta) {
      meta$condition <- sub("_.*$", "", meta$V1)
      meta
    }
  ),
  neb_test = list(
    label = "293T NEB library test",
    metadata = "neb-test/data/meta.csv",
    sample_col = "V3",
    group_col = "condition",
    matrix_mode = "raw_gene",
    info_dir = "neb-test/data/tDR_info",
    info_pattern = "_data.csv$",
    info_format = "csv",
    prefix_mode = "data",
    filter_to_metadata = TRUE,
    rna_length_dir = "neb-test/data/RNA_length",
    metadata_transform = function(meta) {
      meta$condition <- "NEB"
      meta
    }
  )
)

raw_matrix_datasets <- c(datasets[names(datasets) != "ipah"], library_condition_datasets)
