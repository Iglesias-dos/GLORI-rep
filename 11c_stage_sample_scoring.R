# 11c_stage_sample_scoring.R
# ---------------------------------------------------------
# Within each stage + condition group, score samples by:
# 1) mean Jaccard overlap of site_id with all other samples
# 2) mean Pearson correlation of Ratio on intersected site_id
# final_score = mean_overlap + mean_ratio_cor
#
# Main entry:
#   run_11c_stage_sample_scoring()
# ---------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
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

prepare_one_sample_dt <- function(dt, sample_name, stage_name, condition_name) {
  dt <- as.data.table(copy(dt))
  
  # standardized table may already contain site_id; if not, create it
  if (!"site_id" %in% colnames(dt)) {
    dt <- make_site_id(dt)
  }
  
  if (!"Ratio" %in% colnames(dt)) {
    stop("Column 'Ratio' not found in sample: ", sample_name)
  }
  
  dt <- dt[, .(site_id, Ratio)]
  dt[, Ratio := suppressWarnings(as.numeric(Ratio))]
  dt <- unique(dt, by = "site_id")
  
  dt[, sample := sample_name]
  dt[, stage := stage_name]
  dt[, condition := condition_name]
  dt[]
}

calc_pair_metrics <- function(dt1, dt2, min_common_sites = 30) {
  sample1 <- unique(dt1$sample)
  sample2 <- unique(dt2$sample)
  stage1  <- unique(dt1$stage)
  stage2  <- unique(dt2$stage)
  cond1   <- unique(dt1$condition)
  cond2   <- unique(dt2$condition)
  
  if (length(sample1) != 1 || length(sample2) != 1) {
    stop("Each input dt must contain exactly one sample.")
  }
  if (length(stage1) != 1 || length(stage2) != 1 || stage1 != stage2) {
    stop("Pairwise comparison must be within the same stage.")
  }
  if (length(cond1) != 1 || length(cond2) != 1 || cond1 != cond2) {
    stop("Pairwise comparison must be within the same condition.")
  }
  
  site1 <- dt1$site_id
  site2 <- dt2$site_id
  
  inter_sites <- intersect(site1, site2)
  union_sites <- union(site1, site2)
  
  n_site1 <- length(site1)
  n_site2 <- length(site2)
  n_intersect <- length(inter_sites)
  n_union <- length(union_sites)
  
  overlap_jaccard <- if (n_union == 0) NA_real_ else n_intersect / n_union
  
  ratio_cor <- NA_real_
  n_cor_used <- 0L
  
  if (n_intersect >= min_common_sites) {
    sub1 <- dt1[site_id %in% inter_sites, .(site_id, Ratio1 = Ratio)]
    sub2 <- dt2[site_id %in% inter_sites, .(site_id, Ratio2 = Ratio)]
    
    merged <- merge(sub1, sub2, by = "site_id", all = FALSE)
    merged <- merged[
      is.finite(Ratio1) & !is.na(Ratio1) &
        is.finite(Ratio2) & !is.na(Ratio2)
    ]
    
    n_cor_used <- nrow(merged)
    
    if (n_cor_used >= min_common_sites) {
      if (stats::sd(merged$Ratio1) > 0 && stats::sd(merged$Ratio2) > 0) {
        ratio_cor <- suppressWarnings(
          stats::cor(merged$Ratio1, merged$Ratio2, method = "pearson")
        )
      } else {
        ratio_cor <- NA_real_
      }
    }
  }
  
  data.table(
    stage = stage1,
    condition = cond1,
    sample1 = sample1,
    sample2 = sample2,
    n_site1 = n_site1,
    n_site2 = n_site2,
    n_intersect = n_intersect,
    n_union = n_union,
    overlap_jaccard = overlap_jaccard,
    n_cor_used = n_cor_used,
    ratio_cor = ratio_cor
  )
}

summarize_sample_scores <- function(pair_dt) {
  if (nrow(pair_dt) == 0) {
    return(data.table())
  }
  
  dt_a <- pair_dt[, .(
    stage,
    condition,
    sample = sample1,
    partner = sample2,
    overlap_jaccard,
    ratio_cor
  )]
  
  dt_b <- pair_dt[, .(
    stage,
    condition,
    sample = sample2,
    partner = sample1,
    overlap_jaccard,
    ratio_cor
  )]
  
  long_dt <- rbindlist(list(dt_a, dt_b), use.names = TRUE)
  
  score_dt <- long_dt[, .(
    mean_overlap = mean(overlap_jaccard, na.rm = TRUE),
    mean_ratio_cor = mean(ratio_cor, na.rm = TRUE),
    overlap_pairs_n = sum(!is.na(overlap_jaccard)),
    cor_pairs_n = sum(!is.na(ratio_cor))
  ), by = .(stage, condition, sample)]
  
  for (cc in c("mean_overlap", "mean_ratio_cor")) {
    score_dt[is.nan(get(cc)), (cc) := NA_real_]
  }
  
  score_dt[, final_score := mean_overlap + mean_ratio_cor]
  
  setorder(score_dt, stage, condition, -final_score, -mean_overlap, -mean_ratio_cor, sample)
  score_dt[, rank_in_group := frank(-final_score, ties.method = "min"), by = .(stage, condition)]
  
  score_dt[]
}

plot_stage_sample_scores <- function(score_dt, outdir, stage_colors, base_size = 12) {
  if (nrow(score_dt) == 0) return(invisible(NULL))
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
  
  group_dt <- unique(score_dt[, .(stage, condition)])
  
  for (i in seq_len(nrow(group_dt))) {
    st <- group_dt$stage[i]
    cd <- group_dt$condition[i]
    
    sub <- copy(score_dt[stage == st & condition == cd])
    if (nrow(sub) == 0) next
    
    setorder(sub, -final_score, sample)
    sub[, sample := factor(sample, levels = sub$sample)]
    
    y_max <- suppressWarnings(max(sub$final_score, na.rm = TRUE))
    if (!is.finite(y_max) || is.na(y_max) || y_max <= 0) y_max <- 1
    
    fill_col <- "grey70"
    if (!is.null(stage_colors)) {
      tmp_col <- unname(stage_colors[st])
      if (length(tmp_col) > 0 && !is.na(tmp_col)) {
        fill_col <- tmp_col
      }
    }
    
    p <- ggplot(sub, aes(x = sample, y = final_score)) +
      geom_col(fill = fill_col, color = "black", width = 0.7) +
      geom_text(
        aes(label = sprintf("%.3f", final_score)),
        vjust = -0.3,
        size = 3.8
      ) +
      coord_cartesian(
        ylim = c(0, y_max * 1.2),
        clip = "off"
      ) +
      labs(
        title = paste0("Sample score: ", st, " | ", cd),
        x = NULL,
        y = "Final score"
      ) +
      theme_bw(base_size = base_size) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.title = element_text(hjust = 0.5)
      )
    
    ggsave(
      filename = file.path(outdir, paste0("sample_score_", st, "_", cd, ".pdf")),
      plot = p,
      width = 6,
      height = 4.5,
      units = "in"
    )
  }
  
  invisible(NULL)
}

# =========================================================
# 2. main function
# =========================================================
run_11c_stage_sample_scoring <- function(
    sample_info,
    outdir_tab,
    outdir_fig = NULL,
    stage_colors = NULL,
    min_common_sites = 30,
    make_plot = TRUE,
    base_size = 12
) {
  # -------------------------
  # check input
  # -------------------------
  sample_info <- as.data.table(copy(sample_info))
  
  req_cols <- c("stage", "condition", "sample", "file")
  miss <- setdiff(req_cols, colnames(sample_info))
  if (length(miss) > 0) {
    stop("sample_info missing columns: ", paste(miss, collapse = ", "))
  }
  
  if (nrow(sample_info) == 0) {
    stop("sample_info is empty.")
  }
  
  if (anyDuplicated(sample_info$sample)) {
    stop("Duplicated sample names found in sample_info$sample.")
  }
  
  if (any(!file.exists(sample_info$file))) {
    bad_files <- sample_info[!file.exists(file), file]
    stop("These files do not exist:\n", paste(bad_files, collapse = "\n"))
  }
  
  if (!dir.exists(outdir_tab)) dir.create(outdir_tab, recursive = TRUE)
  if (!is.null(outdir_fig) && !dir.exists(outdir_fig)) {
    dir.create(outdir_fig, recursive = TRUE)
  }
  
  # add group key
  sample_info[, group_key := paste(stage, condition, sep = "__")]
  
  # -------------------------
  # read all sample tables
  # -------------------------
  sample_dt_list <- vector("list", length = nrow(sample_info))
  names(sample_dt_list) <- sample_info$sample
  
  for (i in seq_len(nrow(sample_info))) {
    stage_i     <- sample_info$stage[i]
    condition_i <- sample_info$condition[i]
    sample_i    <- sample_info$sample[i]
    file_i      <- sample_info$file[i]
    
    dt_i <- fread(file_i, sep = "\t")
    dt_i <- prepare_one_sample_dt(
      dt = dt_i,
      sample_name = sample_i,
      stage_name = stage_i,
      condition_name = condition_i
    )
    
    sample_dt_list[[sample_i]] <- dt_i
  }
  
  # -------------------------
  # split by stage + condition
  # -------------------------
  group2samples <- split(sample_info$sample, sample_info$group_key)
  
  # -------------------------
  # pairwise comparison
  # -------------------------
  pairwise_res <- list()
  
  for (grp in names(group2samples)) {
    samples_grp <- group2samples[[grp]]
    
    info_grp <- sample_info[group_key == grp]
    stage_grp <- unique(info_grp$stage)
    cond_grp  <- unique(info_grp$condition)
    
    if (length(samples_grp) < 2) {
      message("Skip group ", grp, ": sample number < 2")
      next
    }
    
    cmb <- utils::combn(samples_grp, 2, simplify = FALSE)
    
    res_grp <- lapply(cmb, function(xx) {
      s1 <- xx[1]
      s2 <- xx[2]
      calc_pair_metrics(
        dt1 = sample_dt_list[[s1]],
        dt2 = sample_dt_list[[s2]],
        min_common_sites = min_common_sites
      )
    })
    
    pairwise_res[[grp]] <- rbindlist(res_grp, use.names = TRUE, fill = TRUE)
  }
  
  pairwise_dt <- rbindlist(pairwise_res, use.names = TRUE, fill = TRUE)
  
  # -------------------------
  # summarize score
  # -------------------------
  score_dt <- summarize_sample_scores(pairwise_dt)
  
  sample_nsite_dt <- rbindlist(lapply(sample_dt_list, function(x) {
    data.table(
      stage = unique(x$stage),
      condition = unique(x$condition),
      sample = unique(x$sample),
      n_site = uniqueN(x$site_id)
    )
  }), use.names = TRUE)
  
  if (nrow(score_dt) > 0) {
    score_dt <- merge(
      score_dt,
      sample_nsite_dt,
      by = c("stage", "condition", "sample"),
      all.x = TRUE
    )
    
    setcolorder(score_dt, c(
      "stage", "condition", "sample", "rank_in_group",
      "n_site",
      "mean_overlap", "mean_ratio_cor", "final_score",
      "overlap_pairs_n", "cor_pairs_n"
    ))
    
    setorder(score_dt, stage, condition, rank_in_group, sample)
  }
  
  # -------------------------
  # write outputs
  # -------------------------
  pairwise_file <- file.path(outdir_tab, "pairwise_stage_condition_sample_metrics.tsv")
  score_file    <- file.path(outdir_tab, "stage_condition_sample_scores.tsv")
  
  fwrite(
    pairwise_dt,
    file = pairwise_file,
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )
  
  fwrite(
    score_dt,
    file = score_file,
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )
  
  # -------------------------
  # plot
  # -------------------------
  if (isTRUE(make_plot) && !is.null(outdir_fig) && nrow(score_dt) > 0) {
    plot_stage_sample_scores(
      score_dt = score_dt,
      outdir = outdir_fig,
      stage_colors = stage_colors,
      base_size = base_size
    )
  }
  
  # -------------------------
  # return
  # -------------------------
  invisible(list(
    pairwise_dt = pairwise_dt,
    score_dt = score_dt,
    pairwise_file = pairwise_file,
    score_file = score_file
  ))
}