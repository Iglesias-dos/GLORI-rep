# 11_single_sample_qc.R
# Single-sample QC for standardized site tables

# =========================================================
# 1. helpers
# =========================================================

read_one_standardized_sample <- function(sample_id) {
  f <- file.path(cfg$dir_standardized_single, paste0(sample_id, cfg$suffix$standardized))
  if (!file.exists(f)) {
    stop("Standardized file not found: ", f)
  }
  dt <- fread(f, sep = "\t", na.strings = cfg$na_tokens)
  return(dt)
}

safe_uniqueN_nonmissing <- function(x) {
  uniqueN(x[!is.na(x) & x != ""])
}

calc_missing_stats_long <- function(dt, sample_id) {
  cols <- names(dt)
  out <- rbindlist(lapply(cols, function(cc) {
    x <- dt[[cc]]
    miss_n <- sum(is.na(x))
    if (is.character(x)) {
      miss_n <- sum(is.na(x) | x == "")
    }
    data.table(
      sample_id = sample_id,
      variable = cc,
      n_missing = miss_n,
      frac_missing = miss_n / nrow(dt)
    )
  }))
  return(out)
}

calc_numeric_summary_long <- function(dt, sample_id,
                                      numeric_cols = c("CR", "AGcov", "Acov", "Genecov", "Ratio", "Pvalue")) {
  numeric_cols <- intersect(numeric_cols, names(dt))
  if (length(numeric_cols) == 0) {
    return(data.table(
      sample_id = character(),
      variable = character(),
      n = integer(),
      n_missing = integer(),
      min = numeric(),
      q1 = numeric(),
      median = numeric(),
      mean = numeric(),
      q3 = numeric(),
      max = numeric()
    ))
  }
  
  out <- rbindlist(lapply(numeric_cols, function(cc) {
    x <- dt[[cc]]
    data.table(
      sample_id = sample_id,
      variable = cc,
      n = length(x),
      n_missing = sum(is.na(x)),
      min = suppressWarnings(min(x, na.rm = TRUE)),
      q1 = suppressWarnings(as.numeric(quantile(x, 0.25, na.rm = TRUE, names = FALSE))),
      median = suppressWarnings(median(x, na.rm = TRUE)),
      mean = suppressWarnings(mean(x, na.rm = TRUE)),
      q3 = suppressWarnings(as.numeric(quantile(x, 0.75, na.rm = TRUE, names = FALSE))),
      max = suppressWarnings(max(x, na.rm = TRUE))
    )
  }), fill = TRUE)
  
  # handle all-NA columns explicitly
  for (i in seq_len(nrow(out))) {
    cc <- out$variable[i]
    x <- dt[[cc]]
    if (all(is.na(x))) {
      out[i, `:=`(min = NA_real_, q1 = NA_real_, median = NA_real_,
                  mean = NA_real_, q3 = NA_real_, max = NA_real_)]
    }
  }
  
  return(out)
}

calc_anomaly_summary <- function(dt, sample_id) {
  out <- data.table(
    sample_id = sample_id,
    n_pvalue_out_of_range = if ("Pvalue" %in% names(dt)) {
      sum(!is.na(dt$Pvalue) & (dt$Pvalue < 0 | dt$Pvalue > 1))
    } else NA_integer_,
    n_negative_AGcov = if ("AGcov" %in% names(dt)) sum(!is.na(dt$AGcov) & dt$AGcov < 0) else NA_integer_,
    n_negative_Acov = if ("Acov" %in% names(dt)) sum(!is.na(dt$Acov) & dt$Acov < 0) else NA_integer_,
    n_negative_Genecov = if ("Genecov" %in% names(dt)) sum(!is.na(dt$Genecov) & dt$Genecov < 0) else NA_integer_,
    n_negative_CR = if ("CR" %in% names(dt)) sum(!is.na(dt$CR) & dt$CR < 0) else NA_integer_,
    n_nonpositive_Sites = if ("Sites" %in% names(dt)) sum(!is.na(dt$Sites) & dt$Sites <= 0) else NA_integer_,
    n_missing_site_id = if ("site_id" %in% names(dt)) sum(is.na(dt$site_id) | dt$site_id == "") else NA_integer_,
    n_missing_Chr = if ("Chr" %in% names(dt)) sum(is.na(dt$Chr) | dt$Chr == "") else NA_integer_,
    n_missing_Strand = if ("Strand" %in% names(dt)) sum(is.na(dt$Strand) | dt$Strand == "") else NA_integer_
  )
  return(out)
}

calc_basic_sample_summary <- function(dt, sample_id) {
  meta_cols <- intersect(c(
    "stage", "stage_order", "stage_tag", "replicate",
    "group", "condition", "is_control"
  ), names(dt))
  
  meta_list <- list()
  for (cc in meta_cols) {
    meta_list[[cc]] <- if (nrow(dt) > 0) dt[[cc]][1] else NA
  }
  
  out <- data.table(
    sample_id = sample_id,
    n_rows = nrow(dt),
    n_unique_site_id = if ("site_id" %in% names(dt)) uniqueN(dt$site_id) else NA_integer_,
    n_duplicated_site_id_rows = if ("site_id" %in% names(dt)) {
      sum(duplicated(dt$site_id) & !is.na(dt$site_id))
    } else NA_integer_,
    n_unique_gene = if ("Gene" %in% names(dt)) safe_uniqueN_nonmissing(dt$Gene) else NA_integer_,
    n_missing_gene = if ("Gene" %in% names(dt)) sum(is.na(dt$Gene) | dt$Gene == "") else NA_integer_,
    frac_missing_gene = if ("Gene" %in% names(dt)) {
      sum(is.na(dt$Gene) | dt$Gene == "") / nrow(dt)
    } else NA_real_,
    n_complete_cases = sum(complete.cases(dt))
  )
  
  for (nm in names(meta_list)) {
    out[, (nm) := meta_list[[nm]]]
  }
  
  setcolorder(out, c(
    "sample_id",
    intersect(c("stage", "stage_order", "stage_tag", "replicate",
                "group", "condition", "is_control"), names(out)),
    setdiff(names(out), c("sample_id", "stage", "stage_order", "stage_tag",
                          "replicate", "group", "condition", "is_control"))
  ))
  
  return(out)
}

build_qc_metrics_table <- function(sample_id, basic_dt, anomaly_dt, missing_dt) {
  # convert summary objects into one long metrics table
  basic_long <- melt(
    basic_dt,
    id.vars = intersect(c("sample_id", "stage", "stage_order", "stage_tag", "replicate",
                          "group", "condition", "is_control"), names(basic_dt)),
    variable.name = "metric",
    value.name = "value",
    variable.factor = FALSE
  )
  
  anomaly_long <- melt(
    anomaly_dt,
    id.vars = "sample_id",
    variable.name = "metric",
    value.name = "value",
    variable.factor = FALSE
  )
  
  missing_long <- copy(missing_dt)
  missing_long[, metric := paste0("missing__", variable)]
  missing_long[, value := as.character(n_missing)]
  missing_long <- missing_long[, .(sample_id, metric, value)]
  
  frac_missing_long <- copy(missing_dt)
  frac_missing_long[, metric := paste0("frac_missing__", variable)]
  frac_missing_long[, value := as.character(frac_missing)]
  frac_missing_long <- frac_missing_long[, .(sample_id, metric, value)]
  
  qc_metrics <- rbindlist(list(
    basic_long[, .(sample_id, metric, value = as.character(value))],
    anomaly_long[, .(sample_id, metric, value = as.character(value))],
    missing_long,
    frac_missing_long
  ), use.names = TRUE, fill = TRUE)
  
  return(qc_metrics)
}

# =========================================================
# 2. QC one sample
# =========================================================
qc_one_sample <- function(sample_id, overwrite = TRUE) {
  dt <- read_one_standardized_sample(sample_id)
  
  basic_dt <- calc_basic_sample_summary(dt, sample_id)
  missing_dt <- calc_missing_stats_long(dt, sample_id)
  numeric_dt <- calc_numeric_summary_long(dt, sample_id)
  anomaly_dt <- calc_anomaly_summary(dt, sample_id)
  
  qc_metrics_dt <- build_qc_metrics_table(
    sample_id = sample_id,
    basic_dt = basic_dt,
    anomaly_dt = anomaly_dt,
    missing_dt = missing_dt
  )
  
  file_metrics <- file.path(cfg$dir_qc_single, paste0(sample_id, ".qc_metrics.tsv"))
  file_numeric <- file.path(cfg$dir_qc_single, paste0(sample_id, ".numeric_summary.tsv"))
  file_missing <- file.path(cfg$dir_qc_single, paste0(sample_id, ".missing_summary.tsv"))
  
  if (!file.exists(file_metrics) || isTRUE(overwrite)) {
    write_dt(qc_metrics_dt, file_metrics, sep = "\t")
  }
  if (!file.exists(file_numeric) || isTRUE(overwrite)) {
    write_dt(numeric_dt, file_numeric, sep = "\t")
  }
  if (!file.exists(file_missing) || isTRUE(overwrite)) {
    write_dt(missing_dt, file_missing, sep = "\t")
  }
  
  # summary row for project-level overview
  qc_summary_row <- cbind(
    basic_dt,
    anomaly_dt[, !("sample_id"), with = FALSE]
  )
  
  # add a few high-value numeric summaries directly into summary row
  add_stat_to_summary <- function(summary_dt, num_dt, var, stat_name, new_col) {
    idx <- num_dt$variable == var
    val <- if (any(idx)) num_dt[[stat_name]][which(idx)[1]] else NA_real_
    summary_dt[, (new_col) := val]
    summary_dt
  }
  
  qc_summary_row <- add_stat_to_summary(qc_summary_row, numeric_dt, "AGcov", "median", "AGcov_median")
  qc_summary_row <- add_stat_to_summary(qc_summary_row, numeric_dt, "Acov", "median", "Acov_median")
  qc_summary_row <- add_stat_to_summary(qc_summary_row, numeric_dt, "Genecov", "median", "Genecov_median")
  qc_summary_row <- add_stat_to_summary(qc_summary_row, numeric_dt, "Ratio", "median", "Ratio_median")
  qc_summary_row <- add_stat_to_summary(qc_summary_row, numeric_dt, "Pvalue", "median", "Pvalue_median")
  
  return(list(
    summary = qc_summary_row,
    metrics = qc_metrics_dt,
    numeric = numeric_dt,
    missing = missing_dt
  ))
}

# =========================================================
# 3. QC all samples
# =========================================================
qc_all_samples <- function(sample_sheet_dt = NULL, overwrite = TRUE) {
  if (is.null(sample_sheet_dt)) {
    sample_sheet_dt <- read_sample_sheet()
  }
  
  if (!"sample_id" %in% names(sample_sheet_dt)) {
    stop("sample_sheet must contain column: sample_id")
  }
  
  res_list <- vector("list", nrow(sample_sheet_dt))
  
  for (i in seq_len(nrow(sample_sheet_dt))) {
    sid <- sample_sheet_dt$sample_id[i]
    res_list[[i]] <- qc_one_sample(sample_id = sid, overwrite = overwrite)
    message("QC finished: ", sid)
  }
  
  summary_dt <- rbindlist(lapply(res_list, `[[`, "summary"), fill = TRUE, use.names = TRUE)
  setorder(summary_dt, stage_order, sample_id)
  
  summary_file <- file.path(cfg$dir_qc_single, "single_sample_qc_summary.tsv")
  write_dt(summary_dt, summary_file, sep = "\t")
  
  message("Single-sample QC summary written: ", summary_file)
  
  invisible(list(
    summary = summary_dt,
    results = res_list
  ))
}

# =========================================================
# 4. helper: inspect one sample quickly
# =========================================================
print_qc_snapshot <- function(sample_id) {
  f <- file.path(cfg$dir_qc_single, paste0(sample_id, ".numeric_summary.tsv"))
  if (!file.exists(f)) {
    stop("QC numeric summary not found: ", f)
  }
  dt <- fread(f, sep = "\t", na.strings = cfg$na_tokens)
  return(dt)
}