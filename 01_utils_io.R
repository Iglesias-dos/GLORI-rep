# 01_utils_io.R
# I/O helpers for mouse_m6A_analysis
# Requires: 00_config.R

suppressPackageStartupMessages({
  library(data.table)
})

source("/home/yuyu/Desktop/m6A/m6A_analysis/human_m6A_analysis/scripts/R/00_config.R")

# =========================================================
# 1. basic write helper
# =========================================================
write_dt <- function(dt, file, sep = "\t", na = "NA") {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  fwrite(dt, file = file, sep = sep, na = na, quote = FALSE)
  invisible(file)
}

is_missing_or_empty_file <- function(file) {
  if (!file.exists(file)) return(TRUE)
  finfo <- file.info(file)
  if (is.na(finfo$size) || finfo$size == 0) return(TRUE)
  return(FALSE)
}

# =========================================================
# 2. read existing sample_sheet
# =========================================================
read_sample_sheet <- function(sample_sheet_file = cfg$file_sample_sheet) {
  if (!file.exists(sample_sheet_file)) {
    stop("sample_sheet.tsv not found: ", sample_sheet_file)
  }
  
  finfo <- file.info(sample_sheet_file)
  if (is.na(finfo$size) || finfo$size == 0) {
    stop("sample_sheet.tsv exists but is empty: ", sample_sheet_file)
  }
  
  dt <- fread(sample_sheet_file, sep = "\t", na.strings = cfg$na_tokens)
  
  if (is.null(dt) || ncol(dt) == 0) {
    stop("sample_sheet.tsv could be read but contains no columns: ", sample_sheet_file)
  }
  
  return(dt)
}

# =========================================================
# 3. helpers for filename parsing
# =========================================================

# fixed suffix confirmed by user
strip_known_suffix <- function(x) {
  suffix <- "_2_body_clean_treated.totalm6A.FDR.csv.filtered.m6A.FDR.csv$"
  sub(suffix, "", x)
}

# extract stage from parent directory: stage_GV -> GV
extract_stage_from_dir <- function(parent_dir) {
  sub("^stage_", "", parent_dir)
}

# extract replicate from sample_id like mMO_100-1 -> 1
# if not matched, return NA

# extract_replicate_from_sample_id <- function(sample_id_vec) {
#   out <- sub("^.*-([^-]+)$", "\\1", sample_id_vec)
#   out[!grepl("^.*-[^-]+$", sample_id_vec)] <- NA_character_
#   return(out)
# }
extract_replicate_from_sample_id <- function(sample_id_vec) {
  out <- sub("^.*_([^_]+)$", "\\1", sample_id_vec)
  out[!grepl("^.*_[^_]+$", sample_id_vec)] <- NA_character_
  return(out)
}


# optional: stage prefix in sample_id, such as mGV / mMII / mMO
# extract_stage_tag_from_sample_id <- function(sample_id_vec) {
#   out <- sub("_.*$", "", sample_id_vec)
#   return(out)
# }

extract_stage_tag_from_sample_id <- function(sample_id_vec) {
  sapply(strsplit(sample_id_vec, "_"), function(x) {
    if (length(x) >= 2) x[2] else NA_character_
  })
}

extract_condition_from_filename <- function(file_name_vec) {
  out <- ifelse(grepl("STM", file_name_vec, ignore.case = FALSE), "STM", "CTRL")
  return(out)
}


# =========================================================
# 4. scan raw files and create sample_sheet automatically
# =========================================================
scan_raw_files_to_sample_sheet <- function(
    raw_root = cfg$dir_raw,
    sample_sheet_file = cfg$file_sample_sheet,
    pattern = "filtered\\.m6A\\.FDR\\.csv$"
) {
  if (!dir.exists(raw_root)) {
    stop("Raw data directory does not exist: ", raw_root)
  }
  
  files <- list.files(
    path = raw_root,
    pattern = pattern,
    recursive = TRUE,
    full.names = TRUE
  )
  
  if (length(files) == 0) {
    stop("No raw files found under: ", raw_root)
  }
  
  dt <- data.table(file_path = normalizePath(files, winslash = "/", mustWork = FALSE))
  dt[, file_name := basename(file_path)]
  dt[, parent_dir := basename(dirname(file_path))]
  
  # stage inferred from directory
  dt[, stage := extract_stage_from_dir(parent_dir)]
  
  # sample_id: remove fixed known suffix
  dt[, sample_id := strip_known_suffix(file_name)]
  
  # optional parsed fields
  dt[, stage_tag := extract_stage_tag_from_sample_id(sample_id)]
  dt[, replicate := extract_replicate_from_sample_id(sample_id)]
  
  # keep batch/group/condition open for future refinement
  dt[, stage_order := NA_integer_]
  dt[, batch := NA_character_]
  dt[, condition := extract_condition_from_filename(file_name)]
  dt[, group := condition]
  dt[, is_control := NA_character_]
  dt[, import_date := as.character(Sys.Date())]
  dt[, notes := "auto-generated from data_raw scan"]
  
  # check uniqueness of sample_id
  dup_ids <- dt[duplicated(sample_id), unique(sample_id)]
  if (length(dup_ids) > 0) {
    warning(
      "Duplicated sample_id found after suffix stripping: ",
      paste(dup_ids, collapse = ", "),
      "\nConsider revising naming rules if needed."
    )
  }
  
  # reorder columns
  dt <- dt[, .(
    sample_id,
    file_name,
    file_path,
    stage,
    stage_order,
    stage_tag,
    replicate,
    batch,
    group,
    condition,
    is_control,
    import_date,
    notes
  )]
  
  setorder(dt, stage, sample_id)
  
  write_dt(dt, sample_sheet_file, sep = "\t")
  message("sample_sheet.tsv created: ", sample_sheet_file)
  
  return(dt)
}

# =========================================================
# 5. create stage_order.tsv automatically if missing
# =========================================================
# create_stage_order_from_samples <- function(
#     sample_sheet_dt,
#     stage_order_file = cfg$file_stage_order,
#     preferred_order = c("GV", "MII", "L1C", "L2C", "4C", "8C", "BL", "MO")
# ) {
#   stopifnot(is.data.table(sample_sheet_dt))
#   
#   stages_found <- unique(sample_sheet_dt$stage)
#   
#   ordered_known <- preferred_order[preferred_order %in% stages_found]
#   remaining <- setdiff(stages_found, ordered_known)
#   
#   # any unknown stages appended alphabetically
#   final_order <- c(ordered_known, sort(remaining))
#   
#   dt_stage <- data.table(
#     stage = final_order,
#     stage_order = seq_along(final_order)
#   )
#   
#   write_dt(dt_stage, stage_order_file, sep = "\t")
#   message("stage_order.tsv created: ", stage_order_file)
#   
#   return(dt_stage)
# }

create_stage_order_from_samples <- function(
    sample_sheet_dt,
    stage_order_file = cfg$file_stage_order,
    preferred_order = c("100", "1k", "1w")
) {
  stopifnot(is.data.table(sample_sheet_dt))
  
  stages_found <- unique(sample_sheet_dt$stage)
  
  ordered_known <- preferred_order[preferred_order %in% stages_found]
  remaining <- setdiff(stages_found, ordered_known)
  
  # any unknown stages appended alphabetically
  final_order <- c(ordered_known, sort(remaining))
  
  dt_stage <- data.table(
    stage = final_order,
    stage_order = seq_along(final_order)
  )
  
  write_dt(dt_stage, stage_order_file, sep = "\t")
  message("stage_order.tsv created: ", stage_order_file)
  
  return(dt_stage)
}


# =========================================================
# 6. read stage_order.tsv
# =========================================================
read_stage_order <- function(stage_order_file = cfg$file_stage_order) {
  if (!file.exists(stage_order_file)) {
    stop("stage_order.tsv not found: ", stage_order_file)
  }
  
  finfo <- file.info(stage_order_file)
  if (is.na(finfo$size) || finfo$size == 0) {
    stop("stage_order.tsv exists but is empty: ", stage_order_file)
  }
  
  dt <- fread(stage_order_file, sep = "\t", na.strings = cfg$na_tokens)
  
  if (is.null(dt) || ncol(dt) == 0) {
    stop("stage_order.tsv could be read but contains no columns: ", stage_order_file)
  }
  
  return(dt)
}

# =========================================================
# 7. initialize metadata files if missing
# =========================================================
initialize_metadata_if_needed <- function() {
  message("Rebuilding sample_sheet.tsv from data_raw scan ...")
  sample_dt <- scan_raw_files_to_sample_sheet()
  
  message("Rebuilding stage_order.tsv from sample_sheet.tsv ...")
  stage_dt <- create_stage_order_from_samples(sample_dt)
  
  sample_dt2 <- merge(
    sample_dt[, !("stage_order"), with = FALSE],
    stage_dt,
    by = "stage",
    all.x = TRUE,
    sort = FALSE
  )
  
  setcolorder(sample_dt2, c(
    "sample_id",
    "file_name",
    "file_path",
    "stage",
    "stage_order",
    "stage_tag",
    "replicate",
    "batch",
    "group",
    "condition",
    "is_control",
    "import_date",
    "notes"
  ))
  
  setorder(sample_dt2, stage_order, sample_id)
  
  write_dt(sample_dt2, cfg$file_sample_sheet, sep = "\t")
  return(list(sample_sheet = sample_dt2, stage_order = stage_dt))
}

# =========================================================
# 8. required column checking
# =========================================================
check_required_columns <- function(dt, required_cols = cfg$required_cols) {
  missing_cols <- setdiff(required_cols, names(dt))
  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }
  invisible(TRUE)
}

# =========================================================
# 9. safely read one sample raw table
# =========================================================
read_one_sample_raw <- function(file_path, na_tokens = cfg$na_tokens) {
  if (!file.exists(file_path)) {
    stop("Input file does not exist: ", file_path)
  }
  
  dt <- fread(
    file_path,
    na.strings = na_tokens,
    sep = "auto"
  )
  
  check_required_columns(dt)
  return(dt)
}

# =========================================================
# 10. create site_id
# =========================================================
make_site_id <- function(
    dt,
    fields = cfg$site_id_fields,
    sep = cfg$site_id_sep
) {
  stopifnot(is.data.table(dt))
  
  missing_cols <- setdiff(fields, names(dt))
  if (length(missing_cols) > 0) {
    stop("Cannot create site_id. Missing columns: ",
         paste(missing_cols, collapse = ", "))
  }
  
  dt[, site_id := do.call(paste, c(.SD, sep = sep)), .SDcols = fields]
  return(dt)
}

# =========================================================
# 11. get one sample metadata row
# =========================================================
get_sample_row <- function(sample_id, sample_sheet_dt = NULL) {
  if (is.null(sample_sheet_dt)) {
    sample_sheet_dt <- read_sample_sheet()
  }
  
  target_sample_id <- sample_id
  x <- sample_sheet_dt[sample_id == target_sample_id]
  
  if (nrow(x) == 0) {
    stop("sample_id not found in sample_sheet: ", sample_id)
  }
  if (nrow(x) > 1) {
    stop("sample_id is not unique in sample_sheet: ", sample_id)
  }
  return(x)
}

# =========================================================
# 12. attach metadata to one sample table
# =========================================================
attach_sample_metadata <- function(dt, sample_meta_row) {
  stopifnot(is.data.table(dt))
  stopifnot(is.data.table(sample_meta_row))
  if (nrow(sample_meta_row) != 1) {
    stop("sample_meta_row must contain exactly one row.")
  }
  
  dt[, sample_id   := sample_meta_row$sample_id]
  dt[, file_name   := sample_meta_row$file_name]
  dt[, file_path   := sample_meta_row$file_path]
  dt[, stage       := sample_meta_row$stage]
  dt[, stage_order := sample_meta_row$stage_order]
  dt[, stage_tag   := sample_meta_row$stage_tag]
  dt[, replicate   := sample_meta_row$replicate]
  dt[, batch       := sample_meta_row$batch]
  dt[, group       := sample_meta_row$group]
  dt[, condition   := sample_meta_row$condition]
  dt[, is_control  := sample_meta_row$is_control]
  
  return(dt)
}

# =========================================================
# 13. standard read for one sample by sample_id
# =========================================================
read_one_sample_with_metadata <- function(sample_id, sample_sheet_dt = NULL) {
  if (is.null(sample_sheet_dt)) {
    sample_sheet_dt <- read_sample_sheet()
  }
  
  target_sample_id <- sample_id
  meta_row <- sample_sheet_dt[sample_id == target_sample_id]
  
  if (nrow(meta_row) == 0) {
    stop("sample_id not found: ", sample_id)
  }
  if (nrow(meta_row) > 1) {
    stop("sample_id is duplicated: ", sample_id)
  }
  
  dt <- read_one_sample_raw(meta_row$file_path[1])
  dt <- make_site_id(dt)
  dt <- attach_sample_metadata(dt, meta_row)
  
  return(dt)
}