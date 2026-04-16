# 10_import_standardize.R
# Import raw single-sample tables, write per-sample standardized tables,
# and build project-level normalized tables:
#   1) sample_table.tsv
#   2) site_table.tsv
#   3) sample_site_value_table.tsv

suppressPackageStartupMessages({
  library(data.table)
})

source("/home/yuyu/Desktop/m6A/m6A_analysis/human_m6A_analysis/scripts/R/00_config.R")
source("/home/yuyu/Desktop/m6A/m6A_analysis/human_m6A_analysis/scripts/R/01_utils_io.R")

# =========================================================
# 1. metadata sanity check
# =========================================================
check_sample_sheet_columns <- function(sample_sheet_dt) {
  required_meta_cols <- c(
    "sample_id", "file_name", "file_path",
    "stage", "stage_order",
    "group", "condition", "is_control"
  )
  miss <- setdiff(required_meta_cols, names(sample_sheet_dt))
  if (length(miss) > 0) {
    stop("sample_sheet is missing required columns: ",
         paste(miss, collapse = ", "))
  }
  invisible(TRUE)
}

# =========================================================
# 2. coerce raw columns to stable types
# =========================================================
coerce_standard_types <- function(dt) {
  stopifnot(is.data.table(dt))
  
  char_cols <- intersect(c("Chr", "Strand", "Gene"), names(dt))
  for (cc in char_cols) {
    set(dt, j = cc, value = as.character(dt[[cc]]))
  }
  
  if ("Sites" %in% names(dt)) {
    suppressWarnings(set(dt, j = "Sites", value = as.integer(dt[["Sites"]])))
  }
  
  num_cols <- intersect(c("CR", "AGcov", "Acov", "Genecov", "Ratio", "Pvalue"), names(dt))
  for (nc in num_cols) {
    suppressWarnings(set(dt, j = nc, value = as.numeric(dt[[nc]])))
  }
  
  return(dt)
}

# =========================================================
# 3. lightweight technical checks
# =========================================================
validate_standardized_content <- function(dt, sample_id = NA_character_) {
  stopifnot(is.data.table(dt))
  
  warn_msgs <- character(0)
  
  if ("Sites" %in% names(dt) && all(is.na(dt$Sites))) {
    warn_msgs <- c(warn_msgs, "Sites are all NA after integer coercion")
  }
  
  if ("Pvalue" %in% names(dt)) {
    bad_p <- sum(!is.na(dt$Pvalue) & (dt$Pvalue < 0 | dt$Pvalue > 1))
    if (bad_p > 0) {
      warn_msgs <- c(warn_msgs, sprintf("Pvalue out of [0,1]: %d rows", bad_p))
    }
  }
  
  if ("Ratio" %in% names(dt) && all(is.na(dt$Ratio))) {
    warn_msgs <- c(warn_msgs, "Ratio are all NA after numeric coercion")
  }
  
  if ("Chr" %in% names(dt) && all(is.na(dt$Chr) | dt$Chr == "")) {
    warn_msgs <- c(warn_msgs, "Chr column is all missing/empty")
  }
  
  if (length(warn_msgs) > 0) {
    warning("Sample ", sample_id, ": ", paste(warn_msgs, collapse = " | "))
  }
  
  invisible(warn_msgs)
}

# =========================================================
# 4. stable column order for per-sample standardized table
# =========================================================
reorder_standard_columns <- function(dt) {
  stopifnot(is.data.table(dt))
  
  preferred_order <- c(
    "sample_id", "file_name", "file_path",
    "stage", "stage_order", "stage_tag",
    "replicate", "batch", "group", "condition", "is_control",
    "Chr", "Sites", "Strand", "Gene",
    "CR", "AGcov", "Acov", "Genecov", "Ratio", "Pvalue",
    "site_id"
  )
  
  existing_cols <- preferred_order[preferred_order %in% names(dt)]
  other_cols <- setdiff(names(dt), existing_cols)
  setcolorder(dt, c(existing_cols, other_cols))
  
  return(dt)
}

# =========================================================
# 5. build one log row
# =========================================================
build_import_log_entry <- function(dt_raw, dt_std, sample_meta_row, out_file, status = "OK") {
  data.table(
    sample_id = sample_meta_row$sample_id,
    stage = sample_meta_row$stage,
    condition = sample_meta_row$condition,
    n_rows_raw = nrow(dt_raw),
    n_rows_standardized = nrow(dt_std),
    n_unique_site_id = if ("site_id" %in% names(dt_std)) uniqueN(dt_std$site_id) else NA_integer_,
    n_unique_gene = if ("Gene" %in% names(dt_std)) uniqueN(dt_std$Gene) else NA_integer_,
    n_missing_gene = if ("Gene" %in% names(dt_std)) sum(is.na(dt_std$Gene) | dt_std$Gene == "") else NA_integer_,
    n_missing_ratio = if ("Ratio" %in% names(dt_std)) sum(is.na(dt_std$Ratio)) else NA_integer_,
    n_missing_pvalue = if ("Pvalue" %in% names(dt_std)) sum(is.na(dt_std$Pvalue)) else NA_integer_,
    output_file = out_file,
    status = status,
    import_time = as.character(Sys.time())
  )
}

# =========================================================
# 6. standardize one sample
# =========================================================
standardize_one_sample <- function(sample_id,
                                   sample_sheet_dt = NULL,
                                   overwrite = TRUE) {
  if (is.null(sample_sheet_dt)) {
    sample_sheet_dt <- read_sample_sheet()
  }
  check_sample_sheet_columns(sample_sheet_dt)
  
  sample_meta_row <- get_sample_row(sample_id, sample_sheet_dt)
  
  out_file <- file.path(
    cfg$dir_standardized_single,
    paste0(sample_id, cfg$suffix$standardized)
  )
  
  if (file.exists(out_file) && !isTRUE(overwrite)) {
    message("Skip existing standardized file: ", out_file)
    return(list(
      output_file = out_file,
      log = data.table(
        sample_id = sample_id,
        stage = sample_meta_row$stage,
        condition = sample_meta_row$condition,
        n_rows_raw = NA_integer_,
        n_rows_standardized = NA_integer_,
        n_unique_site_id = NA_integer_,
        n_unique_gene = NA_integer_,
        n_missing_gene = NA_integer_,
        n_missing_ratio = NA_integer_,
        n_missing_pvalue = NA_integer_,
        output_file = out_file,
        status = "SKIPPED_EXISTING",
        import_time = as.character(Sys.time())
      )
    ))
  }
  
  dt_raw <- read_one_sample_raw(sample_meta_row$file_path[1])
  dt_std <- copy(dt_raw)
  
  dt_std <- coerce_standard_types(dt_std)
  dt_std <- unique(dt_std)               # only exact duplicate rows removed
  dt_std <- make_site_id(dt_std)
  dt_std <- attach_sample_metadata(dt_std, sample_meta_row)
  dt_std <- reorder_standard_columns(dt_std)
  
  validate_standardized_content(dt_std, sample_id = sample_id)
  
  write_dt(dt_std, out_file, sep = "\t")
  
  log_row <- build_import_log_entry(
    dt_raw = dt_raw,
    dt_std = dt_std,
    sample_meta_row = sample_meta_row,
    out_file = out_file,
    status = "OK"
  )
  
  message("Standardized: ", sample_id, " -> ", out_file)
  return(list(output_file = out_file, log = log_row))
}

# =========================================================
# 7. merge all standardized per-sample files into one long table
# =========================================================
merge_all_standardized_files <- function(sample_sheet_dt = NULL) {
  if (is.null(sample_sheet_dt)) {
    sample_sheet_dt <- read_sample_sheet()
  }
  
  files <- file.path(
    cfg$dir_standardized_single,
    paste0(sample_sheet_dt$sample_id, cfg$suffix$standardized)
  )
  files <- files[file.exists(files)]
  
  if (length(files) == 0) {
    stop("No standardized files found in: ", cfg$dir_standardized_single)
  }
  
  dt_list <- lapply(files, function(f) fread(f, sep = "\t", na.strings = cfg$na_tokens))
  merged_dt <- rbindlist(dt_list, use.names = TRUE, fill = TRUE)
  
  out_file <- file.path(cfg$dir_standardized_merged, "all_samples_long.tsv")
  write_dt(merged_dt, out_file, sep = "\t")
  message("Merged long table written: ", out_file)
  
  return(list(data = merged_dt, file = out_file))
}

# =========================================================
# 8. build project-level normalized tables
# =========================================================
build_project_tables <- function(all_samples_long = NULL,
                                 sample_sheet_dt = NULL,
                                 write_files = TRUE) {
  if (is.null(sample_sheet_dt)) {
    sample_sheet_dt <- read_sample_sheet()
  }
  check_sample_sheet_columns(sample_sheet_dt)
  
  if (is.null(all_samples_long)) {
    merged_file <- file.path(cfg$dir_standardized_merged, "all_samples_long.tsv")
    if (!file.exists(merged_file)) {
      stop("all_samples_long.tsv not found: ", merged_file)
    }
    all_samples_long <- fread(merged_file, sep = "\t", na.strings = cfg$na_tokens)
  }
  
  stopifnot(is.data.table(all_samples_long))
  
  # -----------------------------
  # 1) sample_table
  # -----------------------------
  sample_cols <- intersect(c(
    "sample_id", "file_name", "file_path",
    "stage", "stage_order", "stage_tag",
    "replicate", "batch", "group", "condition", "is_control"
  ), names(sample_sheet_dt))
  
  sample_table <- unique(sample_sheet_dt[, ..sample_cols])
  setorder(sample_table, stage_order, sample_id)
  
  # -----------------------------
  # 2) site_table
  # one row per unique site_id
  # -----------------------------
  required_site_cols <- c("site_id", "Chr", "Sites", "Strand")
  miss_site_cols <- setdiff(required_site_cols, names(all_samples_long))
  if (length(miss_site_cols) > 0) {
    stop("Cannot build site_table, missing columns: ",
         paste(miss_site_cols, collapse = ", "))
  }
  
  site_base_cols <- intersect(c("site_id", "Chr", "Sites", "Strand", "Gene"), names(all_samples_long))
  site_table_raw <- unique(all_samples_long[, ..site_base_cols])
  
  # if same site_id maps to multiple Gene values, keep the first non-missing one
  if ("Gene" %in% names(site_table_raw)) {
    site_table <- site_table_raw[
      order(site_id, -(!is.na(Gene) & Gene != ""))
    ][
      , .SD[1], by = site_id
    ]
  } else {
    site_table <- unique(site_table_raw[, .(site_id, Chr, Sites, Strand)])
  }
  
  # remove duplicated site_id column if generated by by=
  site_table <- unique(site_table)
  if ("site_id.1" %in% names(site_table)) {
    site_table[, `site_id.1` := NULL]
  }
  setorder(site_table, Chr, Sites, Strand)
  
  # -----------------------------
  # 3) sample_site_value_table
  # -----------------------------
  value_cols <- intersect(c(
    "sample_id", "site_id",
    "CR", "AGcov", "Acov", "Genecov", "Ratio", "Pvalue"
  ), names(all_samples_long))
  
  required_value_cols <- c("sample_id", "site_id")
  miss_value <- setdiff(required_value_cols, value_cols)
  if (length(miss_value) > 0) {
    stop("Cannot build sample_site_value_table, missing columns: ",
         paste(miss_value, collapse = ", "))
  }
  
  sample_site_value_table <- copy(all_samples_long[, ..value_cols])
  
  # keep exact unique rows only; do not aggregate here
  sample_site_value_table <- unique(sample_site_value_table)
  setorder(sample_site_value_table, sample_id, site_id)
  
  # -----------------------------
  # write out
  # -----------------------------
  if (isTRUE(write_files)) {
    write_dt(sample_table,
             file.path(cfg$dir_standardized_merged, "sample_table.tsv"),
             sep = "\t")
    
    write_dt(site_table,
             file.path(cfg$dir_standardized_merged, "site_table.tsv"),
             sep = "\t")
    
    write_dt(sample_site_value_table,
             file.path(cfg$dir_standardized_merged, "sample_site_value_table.tsv"),
             sep = "\t")
    
    message("Project-level tables written to: ", cfg$dir_standardized_merged)
  }
  
  return(list(
    sample_table = sample_table,
    site_table = site_table,
    sample_site_value_table = sample_site_value_table
  ))
}

# =========================================================
# 9. write import log
# =========================================================
write_import_log <- function(log_dt) {
  stopifnot(is.data.table(log_dt))
  out_file <- file.path(cfg$dir_logs_import, "import_standardize_log.tsv")
  write_dt(log_dt, out_file, sep = "\t")
  message("Import log written: ", out_file)
  invisible(out_file)
}

# =========================================================
# 10. main batch runner
# =========================================================
standardize_all_samples <- function(sample_sheet_dt = NULL,
                                    overwrite = TRUE,
                                    build_project_level_tables = TRUE) {
  if (is.null(sample_sheet_dt)) {
    sample_sheet_dt <- read_sample_sheet()
  }
  check_sample_sheet_columns(sample_sheet_dt)
  
  res_list <- vector("list", nrow(sample_sheet_dt))
  
  for (i in seq_len(nrow(sample_sheet_dt))) {
    sid <- sample_sheet_dt$sample_id[i]
    res_list[[i]] <- standardize_one_sample(
      sample_id = sid,
      sample_sheet_dt = sample_sheet_dt,
      overwrite = overwrite
    )
  }
  
  log_dt <- rbindlist(lapply(res_list, `[[`, "log"), fill = TRUE, use.names = TRUE)
  write_import_log(log_dt)
  
  merged_obj <- merge_all_standardized_files(sample_sheet_dt = sample_sheet_dt)
  
  proj_tables <- NULL
  if (isTRUE(build_project_level_tables)) {
    proj_tables <- build_project_tables(
      all_samples_long = merged_obj$data,
      sample_sheet_dt = sample_sheet_dt,
      write_files = TRUE
    )
  }
  
  invisible(list(
    log = log_dt,
    merged_long = merged_obj,
    project_tables = proj_tables
  ))
}

# =========================================================
# 11. optional helper: standardize only one sample and inspect
# =========================================================
summarize_standardized_sample <- function(sample_id) {
  f <- file.path(cfg$dir_standardized_single, paste0(sample_id, cfg$suffix$standardized))
  if (!file.exists(f)) {
    stop("Standardized file not found: ", f)
  }
  
  dt <- fread(f, sep = "\t", na.strings = cfg$na_tokens)
  
  data.table(
    sample_id = sample_id,
    n_rows = nrow(dt),
    n_unique_site_id = if ("site_id" %in% names(dt)) uniqueN(dt$site_id) else NA_integer_,
    n_unique_gene = if ("Gene" %in% names(dt)) uniqueN(dt$Gene) else NA_integer_,
    n_missing_gene = if ("Gene" %in% names(dt)) sum(is.na(dt$Gene) | dt$Gene == "") else NA_integer_,
    n_missing_ratio = if ("Ratio" %in% names(dt)) sum(is.na(dt$Ratio)) else NA_integer_,
    n_missing_pvalue = if ("Pvalue" %in% names(dt)) sum(is.na(dt$Pvalue)) else NA_integer_
  )
}