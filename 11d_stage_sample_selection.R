# 11d_stage_sample_selection.R
# ---------------------------------------------------------
# Select top-N samples within each stage + condition group.
# If group size < top_n, keep all samples in that group.
#
# Main entry:
#   run_11d_stage_sample_selection()
# ---------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
})

# =========================================================
# 1. helper
# =========================================================
mark_selected_samples <- function(score_dt, top_n = 3) {
  score_dt <- as.data.table(copy(score_dt))
  
  req_cols <- c("stage", "condition", "sample", "rank_in_group", "final_score")
  miss <- setdiff(req_cols, colnames(score_dt))
  if (length(miss) > 0) {
    stop("score_dt missing columns: ", paste(miss, collapse = ", "))
  }
  
  if (nrow(score_dt) == 0) {
    return(data.table())
  }
  
  score_dt[, group_n := .N, by = .(stage, condition)]
  score_dt[, keep := rank_in_group <= top_n, by = .(stage, condition)]
  
  # 在 group_n < top_n 时，其实 rank <= top_n 也已经会全保留
  # 这里逻辑上已经满足“若不足三个则全部纳入”
  score_dt[]
}

# =========================================================
# 2. main function
# =========================================================
run_11d_stage_sample_selection <- function(
    sample_info,
    score_dt,
    outdir_tab,
    top_n = 3
) {
  sample_info <- as.data.table(copy(sample_info))
  score_dt <- as.data.table(copy(score_dt))
  
  # -------------------------
  # check input
  # -------------------------
  req_sample_cols <- c("stage", "condition", "sample", "file")
  miss_sample <- setdiff(req_sample_cols, colnames(sample_info))
  if (length(miss_sample) > 0) {
    stop("sample_info missing columns: ", paste(miss_sample, collapse = ", "))
  }
  
  req_score_cols <- c(
    "stage", "condition", "sample",
    "rank_in_group", "final_score"
  )
  miss_score <- setdiff(req_score_cols, colnames(score_dt))
  if (length(miss_score) > 0) {
    stop("score_dt missing columns: ", paste(miss_score, collapse = ", "))
  }
  
  if (nrow(sample_info) == 0) {
    stop("sample_info is empty.")
  }
  
  if (nrow(score_dt) == 0) {
    stop("score_dt is empty.")
  }
  
  if (!dir.exists(outdir_tab)) dir.create(outdir_tab, recursive = TRUE)
  
  # -------------------------
  # mark keep
  # -------------------------
  score_dt_marked <- mark_selected_samples(
    score_dt = score_dt,
    top_n = top_n
  )
  
  # -------------------------
  # selected score table
  # -------------------------
  score_dt_selected <- copy(score_dt_marked[keep == TRUE])
  
  setorder(score_dt_marked, stage, condition, rank_in_group, sample)
  setorder(score_dt_selected, stage, condition, rank_in_group, sample)
  
  # -------------------------
  # selected sample_info
  # -------------------------
  sample_info_selected <- merge(
    sample_info,
    score_dt_selected[, .(stage, condition, sample)],
    by = c("stage", "condition", "sample"),
    all = FALSE
  )
  
  setorder(sample_info_selected, stage, condition, sample)
  
  # -------------------------
  # write outputs
  # -------------------------
  score_marked_file <- file.path(outdir_tab, "stage_condition_sample_scores_with_keep.tsv")
  score_selected_file <- file.path(outdir_tab, paste0("stage_condition_sample_scores_top", top_n, ".tsv"))
  sample_selected_file <- file.path(outdir_tab, paste0("sample_info_selected_top", top_n, ".tsv"))
  
  fwrite(
    score_dt_marked,
    file = score_marked_file,
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )
  
  fwrite(
    score_dt_selected,
    file = score_selected_file,
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )
  
  fwrite(
    sample_info_selected,
    file = sample_selected_file,
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )
  
  # -------------------------
  # summary message table
  # -------------------------
  selection_summary <- score_dt_marked[, .(
    n_total = unique(group_n),
    n_keep = sum(keep, na.rm = TRUE)
  ), by = .(stage, condition)]
  
  setorder(selection_summary, stage, condition)
  
  invisible(list(
    score_dt_marked = score_dt_marked,
    score_dt_selected = score_dt_selected,
    sample_info_selected = sample_info_selected,
    selection_summary = selection_summary,
    score_marked_file = score_marked_file,
    score_selected_file = score_selected_file,
    sample_selected_file = sample_selected_file
  ))
}