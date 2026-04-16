# 12_make_stage_level_matrix.R
# ---------------------------------------------------------
# Build stage-condition-level matrices and summary tables
# from selected samples.
#
# Main entry:
#   run_12_make_stage_level_matrix()
# ---------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
})

# =========================================================
# 1. helpers
# =========================================================

make_site_id <- function(dt) {
  dt <- as.data.table(copy(dt))
  
  req_cols <- c("Chr", "Sites", "Strand", "Gene")
  miss <- setdiff(req_cols, colnames(dt))
  if (length(miss) > 0) {
    stop("Missing required columns: ", paste(miss, collapse = ", "))
  }
  
  dt[, site_id := paste(Chr, Sites, Strand, Gene, sep = "_")]
  dt[]
}

prepare_one_sample_for_stage_matrix <- function(dt, sample_name, stage_name, condition_name) {
  dt <- as.data.table(copy(dt))
  
  if (!"site_id" %in% colnames(dt)) {
    dt <- make_site_id(dt)
  }
  
  req_cols <- c("site_id", "Gene", "Ratio", "AGcov", "Acov")
  miss <- setdiff(req_cols, colnames(dt))
  if (length(miss) > 0) {
    stop("Missing required columns in sample ", sample_name, ": ", paste(miss, collapse = ", "))
  }
  
  dt <- dt[, .(site_id, Gene, Ratio, AGcov, Acov)]
  dt[, Ratio := suppressWarnings(as.numeric(Ratio))]
  dt[, AGcov := suppressWarnings(as.numeric(AGcov))]
  dt[, Acov := suppressWarnings(as.numeric(Acov))]
  dt <- unique(dt, by = "site_id")
  
  dt[, sample := sample_name]
  dt[, stage := stage_name]
  dt[, condition := condition_name]
  dt[]
}

build_one_value_matrix <- function(dt_long, value_col) {
  x <- dcast(
    dt_long,
    site_id + Gene ~ sample,
    value.var = value_col,
    fun.aggregate = function(z) {
      z <- z[!is.na(z)]
      if (length(z) == 0) return(NA_real_)
      z[1]
    }
  )
  setorder(x, Gene, site_id)
  x[]
}

make_set_table <- function(dt_long, by_cols, id_col, type_name = c("union", "common")) {
  type_name <- match.arg(type_name)
  by_cols <- as.character(by_cols)
  id_col <- as.character(id_col)
  
  n_sample_dt <- unique(dt_long[, c(by_cols, "sample"), with = FALSE])[
    , .(n_sample_group = uniqueN(sample)), by = by_cols
  ]
  
  id_dt <- unique(dt_long[, c(by_cols, "sample", id_col), with = FALSE])[
    , .(n_present = uniqueN(sample)), by = c(by_cols, id_col)
  ]
  
  id_dt <- merge(id_dt, n_sample_dt, by = by_cols, all.x = TRUE)
  
  if (type_name == "union") {
    out <- id_dt[n_present >= 1]
  } else {
    out <- id_dt[n_present == n_sample_group]
  }
  
  setorder(out, !!!syms_safe(c(by_cols, id_col)))
  out[]
}

# helper to avoid NSE trouble in setorder construction
syms_safe <- function(x) x

# =========================================================
# 2. summaries
# =========================================================

summarize_stage_site <- function(dt_long) {
  dt_long <- as.data.table(copy(dt_long))
  
  out <- dt_long[, .(
    n_present = uniqueN(sample),
    Acov_sum = sum(Acov, na.rm = TRUE),
    AGcov_sum = sum(AGcov, na.rm = TRUE),
    mean_ratio = mean(Ratio, na.rm = TRUE),
    median_ratio = median(Ratio, na.rm = TRUE)
  ), by = .(stage, condition, site_id, Gene)]
  
  sample_n_dt <- unique(dt_long[, .(stage, condition, sample)])[
    , .(n_sample_group = uniqueN(sample)), by = .(stage, condition)
  ]
  
  out <- merge(out, sample_n_dt, by = c("stage", "condition"), all.x = TRUE)
  
  out[, present_rate := n_present / n_sample_group]
  out[, ratio_from_cov := fifelse(AGcov_sum > 0, Acov_sum / AGcov_sum, NA_real_)]
  
  setcolorder(out, c(
    "stage", "condition", "site_id", "Gene",
    "n_sample_group", "n_present", "present_rate",
    "Acov_sum", "AGcov_sum",
    "ratio_from_cov", "mean_ratio", "median_ratio"
  ))
  
  setorder(out, stage, condition, Gene, site_id)
  out[]
}

summarize_stage_gene <- function(site_summary_dt) {
  site_summary_dt <- as.data.table(copy(site_summary_dt))
  
  out <- site_summary_dt[, .(
    n_site = uniqueN(site_id),
    n_site_common = sum(n_present == n_sample_group, na.rm = TRUE),
    mean_ratio_from_cov = mean(ratio_from_cov, na.rm = TRUE),
    median_ratio_from_cov = median(ratio_from_cov, na.rm = TRUE),
    mean_ratio = mean(mean_ratio, na.rm = TRUE),
    median_ratio = median(median_ratio, na.rm = TRUE),
    Acov_sum = sum(Acov_sum, na.rm = TRUE),
    AGcov_sum = sum(AGcov_sum, na.rm = TRUE)
  ), by = .(stage, condition, Gene)]
  
  out[, gene_ratio_from_cov := fifelse(AGcov_sum > 0, Acov_sum / AGcov_sum, NA_real_)]
  
  setcolorder(out, c(
    "stage", "condition", "Gene",
    "n_site", "n_site_common",
    "Acov_sum", "AGcov_sum",
    "gene_ratio_from_cov",
    "mean_ratio_from_cov", "median_ratio_from_cov",
    "mean_ratio", "median_ratio"
  ))
  
  setorder(out, stage, condition, Gene)
  out[]
}

# =========================================================
# 3. main function
# =========================================================

run_12_make_stage_level_matrix <- function(
    sample_info_selected,
    outdir_tab,
    write_matrix = TRUE
) {
  sample_info_selected <- as.data.table(copy(sample_info_selected))
  
  req_cols <- c("stage", "condition", "sample", "file")
  miss <- setdiff(req_cols, colnames(sample_info_selected))
  if (length(miss) > 0) {
    stop("sample_info_selected missing columns: ", paste(miss, collapse = ", "))
  }
  
  if (nrow(sample_info_selected) == 0) {
    stop("sample_info_selected is empty.")
  }
  
  if (anyDuplicated(sample_info_selected$sample)) {
    stop("Duplicated sample names found in sample_info_selected$sample.")
  }
  
  if (any(!file.exists(sample_info_selected$file))) {
    bad_files <- sample_info_selected[!file.exists(file), file]
    stop("These files do not exist:\n", paste(bad_files, collapse = "\n"))
  }
  
  if (!dir.exists(outdir_tab)) dir.create(outdir_tab, recursive = TRUE)
  
  # -------------------------
  # read selected samples
  # -------------------------
  dt_list <- vector("list", length = nrow(sample_info_selected))
  names(dt_list) <- sample_info_selected$sample
  
  for (i in seq_len(nrow(sample_info_selected))) {
    stage_i <- sample_info_selected$stage[i]
    cond_i  <- sample_info_selected$condition[i]
    sample_i <- sample_info_selected$sample[i]
    file_i <- sample_info_selected$file[i]
    
    dt_i <- fread(file_i, sep = "\t")
    dt_i <- prepare_one_sample_for_stage_matrix(
      dt = dt_i,
      sample_name = sample_i,
      stage_name = stage_i,
      condition_name = cond_i
    )
    
    dt_list[[sample_i]] <- dt_i
  }
  
  dt_long <- rbindlist(dt_list, use.names = TRUE, fill = TRUE)
  setorder(dt_long, stage, condition, sample, Gene, site_id)
  
  # -------------------------
  # sample-level matrices
  # -------------------------
  ratio_mat <- build_one_value_matrix(dt_long, "Ratio")
  agcov_mat <- build_one_value_matrix(dt_long, "AGcov")
  acov_mat  <- build_one_value_matrix(dt_long, "Acov")
  
  # -------------------------
  # stage-condition-level summaries
  # -------------------------
  site_summary_dt <- summarize_stage_site(dt_long)
  gene_summary_dt <- summarize_stage_gene(site_summary_dt)
  
  # -------------------------
  # union/common sets
  # -------------------------
  union_site_dt <- unique(dt_long[, .(stage, condition, site_id, Gene)])
  common_site_dt <- unique(site_summary_dt[n_present == n_sample_group, .(stage, condition, site_id, Gene)])
  
  union_gene_dt <- unique(dt_long[, .(stage, condition, Gene)])
  common_gene_dt <- unique(site_summary_dt[n_present == n_sample_group, .(stage, condition, Gene)])
  
  setorder(union_site_dt, stage, condition, Gene, site_id)
  setorder(common_site_dt, stage, condition, Gene, site_id)
  setorder(union_gene_dt, stage, condition, Gene)
  setorder(common_gene_dt, stage, condition, Gene)
  
  # -------------------------
  # write outputs
  # -------------------------
  long_file <- file.path(outdir_tab, "selected_samples_long_table.tsv")
  site_summary_file <- file.path(outdir_tab, "stage_condition_site_summary.tsv")
  gene_summary_file <- file.path(outdir_tab, "stage_condition_gene_summary.tsv")
  union_site_file <- file.path(outdir_tab, "stage_condition_union_sites.tsv")
  common_site_file <- file.path(outdir_tab, "stage_condition_common_sites.tsv")
  union_gene_file <- file.path(outdir_tab, "stage_condition_union_genes.tsv")
  common_gene_file <- file.path(outdir_tab, "stage_condition_common_genes.tsv")
  
  fwrite(dt_long, long_file, sep = "\t", quote = FALSE, na = "NA")
  fwrite(site_summary_dt, site_summary_file, sep = "\t", quote = FALSE, na = "NA")
  fwrite(gene_summary_dt, gene_summary_file, sep = "\t", quote = FALSE, na = "NA")
  fwrite(union_site_dt, union_site_file, sep = "\t", quote = FALSE, na = "NA")
  fwrite(common_site_dt, common_site_file, sep = "\t", quote = FALSE, na = "NA")
  fwrite(union_gene_dt, union_gene_file, sep = "\t", quote = FALSE, na = "NA")
  fwrite(common_gene_dt, common_gene_file, sep = "\t", quote = FALSE, na = "NA")
  
  ratio_mat_file <- NULL
  agcov_mat_file <- NULL
  acov_mat_file <- NULL
  
  if (isTRUE(write_matrix)) {
    ratio_mat_file <- file.path(outdir_tab, "site_by_sample_ratio_matrix.tsv")
    agcov_mat_file <- file.path(outdir_tab, "site_by_sample_agcov_matrix.tsv")
    acov_mat_file  <- file.path(outdir_tab, "site_by_sample_acov_matrix.tsv")
    
    fwrite(ratio_mat, ratio_mat_file, sep = "\t", quote = FALSE, na = "NA")
    fwrite(agcov_mat, agcov_mat_file, sep = "\t", quote = FALSE, na = "NA")
    fwrite(acov_mat, acov_mat_file, sep = "\t", quote = FALSE, na = "NA")
  }
  
  invisible(list(
    dt_long = dt_long,
    ratio_mat = ratio_mat,
    agcov_mat = agcov_mat,
    acov_mat = acov_mat,
    site_summary_dt = site_summary_dt,
    gene_summary_dt = gene_summary_dt,
    union_site_dt = union_site_dt,
    common_site_dt = common_site_dt,
    union_gene_dt = union_gene_dt,
    common_gene_dt = common_gene_dt,
    long_file = long_file,
    site_summary_file = site_summary_file,
    gene_summary_file = gene_summary_file,
    union_site_file = union_site_file,
    common_site_file = common_site_file,
    union_gene_file = union_gene_file,
    common_gene_file = common_gene_file,
    ratio_mat_file = ratio_mat_file,
    agcov_mat_file = agcov_mat_file,
    acov_mat_file = acov_mat_file
  ))
}