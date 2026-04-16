# 13_stage_reproducibility_qc.R
# 13_stage_reproducibility_qc.R
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggVennDiagram)
})

# =========================================================
# 1. split ELSE / non-ELSE
# =========================================================
split_dt_long_else <- function(dt_long, else_label = "ELSE") {
  dt_long <- as.data.table(dt_long)
  
  required_cols <- c("Gene", "site_id", "sample", "stage", "Ratio")
  if (!all(required_cols %in% colnames(dt_long))) {
    stop("dt_long 必须包含列: ", paste(required_cols, collapse = ", "))
  }
  
  list(
    non_else  = dt_long[Gene != else_label],
    else_only = dt_long[Gene == else_label]
  )
}

# =========================================================
# 2. long -> dt_list
# =========================================================
make_dt_list_from_long <- function(dt_long_stage) {
  dt_long_stage <- as.data.table(dt_long_stage)
  
  required_cols <- c("site_id", "Ratio", "sample")
  if (!all(required_cols %in% colnames(dt_long_stage))) {
    stop("dt_long_stage 必须包含列: site_id, Ratio, sample")
  }
  
  if (nrow(dt_long_stage) == 0) {
    stop("输入数据为空")
  }
  
  dup_check <- dt_long_stage[, .N, by = .(sample, site_id)][N > 1]
  if (nrow(dup_check) > 0) {
    stop("发现 sample 内重复 site_id，请先去重后再作图")
  }
  
  dt_split <- split(dt_long_stage, by = "sample", keep.by = FALSE)
  
  dt_list <- lapply(dt_split, function(x) {
    x[, .(uni_sites = site_id, Ratio)]
  })
  
  dt_list <- dt_list[
    sapply(dt_list, function(x) any(!is.na(x$Ratio)))
  ]
  
  if (length(dt_list) == 0) {
    stop("没有可用 sample（全部 Ratio 为 NA）")
  }
  
  dt_list
}

# =========================================================
# 3. stage stats
# =========================================================
summarize_stage_reproducibility <- function(dt_long, condition_filter = NULL) {
  dt_long <- as.data.table(dt_long)
  
  if (!is.null(condition_filter)) {
    if (!"condition" %in% colnames(dt_long)) {
      stop("dt_long 中没有 condition 列，无法按 condition 筛选")
    }
    dt_long <- dt_long[condition == condition_filter]
  }
  
  sample_stats <- dt_long[
    ,
    .(
      n_site = uniqueN(site_id),
      ratio_non_na = sum(!is.na(Ratio)),
      ratio_median = median(Ratio, na.rm = TRUE)
    ),
    by = .(stage, sample)
  ][order(stage, sample)]
  
  stage_stats <- dt_long[
    ,
    .(
      n_sample = uniqueN(sample),
      n_site_union = uniqueN(site_id)
    ),
    by = .(stage)
  ][order(stage)]
  
  common_stats <- dt_long[
    ,
    .(n_present = uniqueN(sample)),
    by = .(stage, site_id)
  ][
    stage_stats, on = "stage"
  ][
    ,
    .(
      n_site_common_all_samples = sum(n_present == n_sample),
      n_site_present_ge2 = sum(n_present >= 2)
    ),
    by = .(stage)
  ][order(stage)]
  
  stage_stats <- merge(stage_stats, common_stats, by = "stage", all.x = TRUE)
  
  list(
    sample_stats = sample_stats,
    stage_stats = stage_stats
  )
}

# =========================================================
# 4. run pairwise plot by stage
# 依赖你已有的 plot_pairwise()
# =========================================================
run_pairwise_plot_by_stage <- function(
    dt_long,
    outdir,
    condition_filter = NULL,
    scale_to_percent = FALSE,
    tag = NULL
) {
  dt_long <- as.data.table(dt_long)
  
  if (!dir.exists(outdir)) {
    dir.create(outdir, recursive = TRUE)
  }
  
  if (!all(c("stage", "sample", "site_id", "Ratio") %in% colnames(dt_long))) {
    stop("dt_long 必须包含列: stage, sample, site_id, Ratio")
  }
  
  if (!is.null(condition_filter)) {
    if (!"condition" %in% colnames(dt_long)) {
      stop("dt_long 中没有 condition 列，无法按 condition 筛选")
    }
    dt_long <- dt_long[condition == condition_filter]
  }
  
  stage_vec <- sort(unique(dt_long$stage))
  
  plot_list <- vector("list", length(stage_vec))
  names(plot_list) <- stage_vec
  
  for (st in stage_vec) {
    message("Processing pairwise: ", st)
    
    dt_stage <- dt_long[stage == st]
    
    if (nrow(dt_stage) == 0) next
    
    dt_list <- make_dt_list_from_long(dt_stage)
    
    prefix_name <- if (is.null(tag)) {
      paste0("pairwise_", st)
    } else {
      paste0("pairwise_", st, "_", tag)
    }
    
    outfile_prefix <- file.path(outdir, prefix_name)
    
    p <- plot_pairwise(
      dt_list = dt_list,
      outfile_prefix = outfile_prefix,
      scale_to_percent = scale_to_percent
    )
    
    plot_list[[st]] <- p
  }
  
  invisible(plot_list)
}

# =========================================================
# 5. venn by stage
# =========================================================
run_venn_by_stage <- function(
    dt_long,
    outdir,
    condition_filter = NULL,
    tag = NULL,
    max_sets = 5,
    width = 6,
    height = 6
) {
  dt_long <- as.data.table(dt_long)
  
  if (!dir.exists(outdir)) {
    dir.create(outdir, recursive = TRUE)
  }
  
  if (!all(c("stage", "sample", "site_id") %in% colnames(dt_long))) {
    stop("dt_long 必须包含列: stage, sample, site_id")
  }
  
  if (!is.null(condition_filter)) {
    if (!"condition" %in% colnames(dt_long)) {
      stop("dt_long 中没有 condition 列，无法按 condition 筛选")
    }
    dt_long <- dt_long[condition == condition_filter]
  }
  
  stage_vec <- sort(unique(dt_long$stage))
  venn_list <- vector("list", length(stage_vec))
  names(venn_list) <- stage_vec
  
  venn_status <- data.table(
    stage = character(),
    n_sample = integer(),
    status = character(),
    file = character()
  )
  
  for (st in stage_vec) {
    message("Processing venn: ", st)
    
    dt_stage <- dt_long[stage == st]
    sample_vec <- sort(unique(dt_stage$sample))
    n_sample <- length(sample_vec)
    
    if (n_sample < 2) {
      venn_status <- rbind(
        venn_status,
        data.table(stage = st, n_sample = n_sample, status = "skip_<2_samples", file = NA_character_)
      )
      next
    }
    
    if (n_sample > max_sets) {
      venn_status <- rbind(
        venn_status,
        data.table(stage = st, n_sample = n_sample, status = "skip_>max_sets", file = NA_character_)
      )
      next
    }
    
    site_list <- lapply(sample_vec, function(s) {
      unique(dt_stage[sample == s & !is.na(site_id), site_id])
    })
    names(site_list) <- sample_vec
    
    p <- ggVennDiagram(site_list, label_alpha = 0) +
      labs(title = paste0("Site overlap - ", st)) +
      theme_classic()
    
    file_name <- if (is.null(tag)) {
      paste0("venn_", st, ".pdf")
    } else {
      paste0("venn_", st, "_", tag, ".pdf")
    }
    
    ggsave(
      filename = file.path(outdir, file_name),
      plot = p,
      width = width,
      height = height
    )
    
    venn_status <- rbind(
      venn_status,
      data.table(
        stage = st,
        n_sample = n_sample,
        status = "saved",
        file = file.path(outdir, file_name)
      )
    )
    
    venn_list[[st]] <- p
  }
  
  list(
    venn_plot_list = venn_list,
    venn_status = venn_status
  )
}

# =========================================================
# 6. main
# =========================================================
run_stage_reproducibility_qc <- function(
    dt_long,
    fig_base = "/home/yuyu/Desktop/m6A/m6A_analysis/human_m6A_analysis/figures",
    res_base = "/home/yuyu/Desktop/m6A/m6A_analysis/human_m6A_analysis/results",
    condition_filter = "CTRL",
    else_label = "ELSE",
    scale_to_percent = FALSE,
    max_venn_sets = 5,
    write_tables = TRUE
) {
  dt_long <- as.data.table(dt_long)
  
  required_cols <- c("site_id", "Gene", "Ratio", "sample", "stage")
  if (!all(required_cols %in% colnames(dt_long))) {
    stop("dt_long 必须包含列: ", paste(required_cols, collapse = ", "))
  }
  
  # ---------- figure dirs ----------
  fig_pairwise_non  <- file.path(fig_base, "pairwise_plot", "non_else")
  fig_pairwise_else <- file.path(fig_base, "pairwise_plot", "else_only")
  fig_venn_non      <- file.path(fig_base, "venn_plot", "non_else")
  fig_venn_else     <- file.path(fig_base, "venn_plot", "else_only")
  
  # ---------- result dirs ----------
  res_non  <- file.path(res_base, "reproducibility_qc", "non_else")
  res_else <- file.path(res_base, "reproducibility_qc", "else_only")
  
  dir_vec <- c(
    fig_pairwise_non, fig_pairwise_else,
    fig_venn_non, fig_venn_else,
    res_non, res_else
  )
  for (d in dir_vec) {
    if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  }
  
  # ---------- split ----------
  split_res <- split_dt_long_else(dt_long, else_label = else_label)
  
  # ---------- summarize ----------
  stats_non  <- summarize_stage_reproducibility(split_res$non_else,  condition_filter = condition_filter)
  stats_else <- summarize_stage_reproducibility(split_res$else_only, condition_filter = condition_filter)
  
  # ---------- pairwise ----------
  pairwise_non <- run_pairwise_plot_by_stage(
    dt_long = split_res$non_else,
    outdir = fig_pairwise_non,
    condition_filter = condition_filter,
    scale_to_percent = scale_to_percent,
    tag = "non_else"
  )
  
  pairwise_else <- run_pairwise_plot_by_stage(
    dt_long = split_res$else_only,
    outdir = fig_pairwise_else,
    condition_filter = condition_filter,
    scale_to_percent = scale_to_percent,
    tag = "else_only"
  )
  
  # ---------- venn ----------
  venn_non <- run_venn_by_stage(
    dt_long = split_res$non_else,
    outdir = fig_venn_non,
    condition_filter = condition_filter,
    tag = "non_else",
    max_sets = max_venn_sets
  )
  
  venn_else <- run_venn_by_stage(
    dt_long = split_res$else_only,
    outdir = fig_venn_else,
    condition_filter = condition_filter,
    tag = "else_only",
    max_sets = max_venn_sets
  )
  
  # ---------- write tables ----------
  if (write_tables) {
    fwrite(stats_non$sample_stats, file.path(res_non, "sample_stats_non_else.tsv"), sep = "\t")
    fwrite(stats_non$stage_stats,  file.path(res_non, "stage_stats_non_else.tsv"),  sep = "\t")
    fwrite(venn_non$venn_status,   file.path(res_non, "venn_status_non_else.tsv"),  sep = "\t")
    
    fwrite(stats_else$sample_stats, file.path(res_else, "sample_stats_else_only.tsv"), sep = "\t")
    fwrite(stats_else$stage_stats,  file.path(res_else, "stage_stats_else_only.tsv"),  sep = "\t")
    fwrite(venn_else$venn_status,   file.path(res_else, "venn_status_else_only.tsv"),  sep = "\t")
  }
  
  return(list(
    split_res = split_res,
    
    stats_non_else = stats_non,
    stats_else_only = stats_else,
    
    pairwise_non_else = pairwise_non,
    pairwise_else_only = pairwise_else,
    
    venn_non_else = venn_non,
    venn_else_only = venn_else,
    
    figure_dirs = list(
      pairwise_non_else = fig_pairwise_non,
      pairwise_else_only = fig_pairwise_else,
      venn_non_else = fig_venn_non,
      venn_else_only = fig_venn_else
    ),
    result_dirs = list(
      non_else = res_non,
      else_only = res_else
    )
  ))
}