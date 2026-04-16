# 24_gv_mii_transcription_translation_blocks.R
# ---------------------------------------------------------
# 功能：
# 从 RIBO-lite 数据中提取 GV / MII 两个时期的 gene-level RNA / RPF / TE，
# 先在 replicate-level 进行可检测性过滤，再基于 stage-level 汇总值进行
# GV→MII 的 RNA / RPF 变化分层分块。
#
# 随后，使用 replicate-level 数据绘制热图：
# - RNA heatmap
# - RPF heatmap
# - TE heatmap
#
# 热图绘制口径：
# 1）列：replicate-level（GV_rep1, GV_rep2, MII_rep1, MII_rep2）
# 2）行：按 block_9 排序
# 3）pheatmap 不聚类行（cluster_rows = FALSE）
# 4）使用 gaps_row 在 block 之间加分隔
# 5）annotation_row 只显示 block_9
#
# ---------------------------------------------------------
# 【输入】
# 1）xiong_stage_expr_long
#    来自 res_21$xiong_stage_expr_long
#    必需列：
#    - gene_name
#    - stage
#    - RPF
#    - RNA
#    - TE
#
# 2）xiong_rep_expr_long
#    来自 res_21$xiong_rep_expr_long
#    必需列：
#    - gene_name
#    - stage
#    - rep
#    - RPF
#    - RNA
#    - TE
#
# ---------------------------------------------------------
# 【过滤口径】
# 若某 gene 在 GV 或 MII 的 RNA / RPF 任一项中两个 rep 都为 0，
# 则该 gene 被过滤，不进入 block 和热图分析。
#
# ---------------------------------------------------------
# 【block 口径】
# 变化量由 stage-level 数据定义：
# - log2FC_RNA
# - log2FC_RPF
# - log2FC_TE
#
# 分组规则：
# - log2FC >= fc_cutoff 记为 up
# - log2FC <= -fc_cutoff 记为 down
# - 其余记为 stable
#
# RNA_change_group × RPF_change_group 共形成 9 类 block。
#
# ---------------------------------------------------------
# 【热图口径】
# 热图值使用 replicate-level 数据：
# - RNA：GV_rep1, GV_rep2, MII_rep1, MII_rep2
# - RPF：GV_rep1, GV_rep2, MII_rep1, MII_rep2
# - TE ：由 replicate-level RNA / RPF 重新计算
#
# 默认热图值：
# - log2(value + pseudo) 后 row z-score
#
# ---------------------------------------------------------
# 【输出】
# 返回 res_24 list，主要包括：
# - joint_tbl
# - filter_tbl
# - filter_wide
# - filter_summary
# - block_summary
# - core_summary
# - gene_order
# - block_sizes
# - gaps_row
# - mat_rna_rep
# - mat_rpf_rep
# - mat_te_rep
# - annotation_row
# - annotation_col_rna / rpf / te
# - block9_levels
# - block9_colors
# - plot_scatter
# - plot_bar
# ---------------------------------------------------------

run_24_gv_mii_transcription_translation_blocks <- function(
    xiong_stage_expr_long,
    xiong_rep_expr_long,
    fc_cutoff = 0.5,
    pseudo = 1e-6,
    outdir_tab = NULL,
    outdir_rds = NULL,
    outdir_fig = NULL,
    write_table = TRUE,
    write_rds = TRUE,
    make_plot = TRUE,
    heatmap_scale = c("row_zscore", "log2"),
    cluster_cols = FALSE,
    show_rownames = FALSE,
    fontsize_col = 12,
    fontsize_row = 4,
    heatmap_width = 5,
    heatmap_height = 10
) {
  
  # -----------------------------
  # package check
  # -----------------------------
  pkgs <- c("data.table", "ggplot2", "pheatmap")
  for (pkg in pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package '", pkg, "' is required.")
    }
  }
  
  heatmap_scale <- match.arg(heatmap_scale)
  
  # -----------------------------
  # dir prepare
  # -----------------------------
  if (!is.null(outdir_tab) && !dir.exists(outdir_tab)) {
    dir.create(outdir_tab, recursive = TRUE, showWarnings = FALSE)
  }
  if (!is.null(outdir_rds) && !dir.exists(outdir_rds)) {
    dir.create(outdir_rds, recursive = TRUE, showWarnings = FALSE)
  }
  if (!is.null(outdir_fig) && !dir.exists(outdir_fig)) {
    dir.create(outdir_fig, recursive = TRUE, showWarnings = FALSE)
  }
  
  # -----------------------------
  # input check
  # -----------------------------
  dt_stage <- data.table::as.data.table(data.table::copy(xiong_stage_expr_long))
  dt_rep   <- data.table::as.data.table(data.table::copy(xiong_rep_expr_long))
  
  req_stage <- c("gene_name", "stage", "RPF", "RNA", "TE")
  req_rep   <- c("gene_name", "stage", "rep", "RPF", "RNA", "TE")
  
  miss_stage <- setdiff(req_stage, names(dt_stage))
  miss_rep   <- setdiff(req_rep, names(dt_rep))
  
  if (length(miss_stage) > 0) {
    stop("xiong_stage_expr_long is missing required columns: ",
         paste(miss_stage, collapse = ", "))
  }
  if (length(miss_rep) > 0) {
    stop("xiong_rep_expr_long is missing required columns: ",
         paste(miss_rep, collapse = ", "))
  }
  
  dt_stage[, gene_name := as.character(gene_name)]
  dt_stage[, stage := as.character(stage)]
  
  dt_rep[, gene_name := as.character(gene_name)]
  dt_rep[, stage := as.character(stage)]
  dt_rep[, rep := as.character(rep)]
  
  dt_stage <- dt_stage[stage %in% c("GV", "MII")]
  dt_rep   <- dt_rep[stage %in% c("GV", "MII")]
  
  if (nrow(dt_stage) == 0) stop("No GV/MII rows found in xiong_stage_expr_long.")
  if (nrow(dt_rep) == 0) stop("No GV/MII rows found in xiong_rep_expr_long.")
  
  # -----------------------------
  # helper functions
  # -----------------------------
  .calc_log2fc <- function(x_gv, x_mii, pseudo = 1e-6) {
    log2((x_mii + pseudo) / (x_gv + pseudo))
  }
  
  .assign_change_group <- function(fc, cutoff = 0.5) {
    out <- rep(NA_character_, length(fc))
    out[!is.na(fc) & fc >= cutoff] <- "up"
    out[!is.na(fc) & fc <= -cutoff] <- "down"
    out[!is.na(fc) & fc > -cutoff & fc < cutoff] <- "stable"
    out
  }
  
  .row_zscore_mat <- function(mat) {
    mat <- as.matrix(mat)
    out <- t(apply(mat, 1, function(v) {
      if (all(is.na(v))) return(rep(NA_real_, length(v)))
      s <- stats::sd(v, na.rm = TRUE)
      m <- mean(v, na.rm = TRUE)
      if (is.na(s) || s == 0) {
        rep(0, length(v))
      } else {
        (v - m) / s
      }
    }))
    colnames(out) <- colnames(mat)
    rownames(out) <- rownames(mat)
    out
  }
  
  .save_pdf_expr <- function(expr, filename, width, height) {
    if (is.null(outdir_fig)) return(invisible(NULL))
    grDevices::pdf(file.path(outdir_fig, filename), width = width, height = height)
    on.exit(grDevices::dev.off(), add = TRUE)
    eval.parent(substitute(expr))
  }
  
  .save_jpg_expr <- function(expr, filename, width, height, res = 300) {
    if (is.null(outdir_fig)) return(invisible(NULL))
    grDevices::jpeg(
      file.path(outdir_fig, filename),
      width = width, height = height, units = "in", res = res
    )
    on.exit(grDevices::dev.off(), add = TRUE)
    eval.parent(substitute(expr))
  }
  
  # -----------------------------
  # global block9 color config
  # 低饱和配色，供 scatter / barplot / heatmap annotation 共用
  # -----------------------------
  block9_levels <- c(
    "RNA_up__RPF_up",
    "RNA_up__RPF_stable",
    "RNA_up__RPF_down",
    "RNA_stable__RPF_up",
    "RNA_stable__RPF_stable",
    "RNA_stable__RPF_down",
    "RNA_down__RPF_up",
    "RNA_down__RPF_stable",
    "RNA_down__RPF_down"
  )
  
  block9_colors <- c(
    "RNA_up__RPF_up" = "#B7D7A8",
    "RNA_up__RPF_stable" = "#D9EAD3",
    "RNA_up__RPF_down" = "#F4CCCC",
    "RNA_stable__RPF_up" = "#CFE2F3",
    "RNA_stable__RPF_stable" = "#E6E6E6",
    "RNA_stable__RPF_down" = "#D9D2E9",
    "RNA_down__RPF_up" = "#FCE5CD",
    "RNA_down__RPF_stable" = "#FFF2CC",
    "RNA_down__RPF_down" = "#D5A6BD"
  )
  
  block_levels <- block9_levels
  
  # -----------------------------
  # Step 1: replicate-level filtering
  # 若某 gene 在 GV 或 MII 的 RNA / RPF 任一项两个 rep 都为 0，则过滤
  # -----------------------------
  filter_tbl <- dt_rep[
    ,
    .(
      n_rep = data.table::uniqueN(rep),
      any_RNA_positive = any(RNA > 0, na.rm = TRUE),
      any_RPF_positive = any(RPF > 0, na.rm = TRUE),
      all_RNA_zero = all(RNA == 0 | is.na(RNA)),
      all_RPF_zero = all(RPF == 0 | is.na(RPF))
    ),
    by = .(gene_name, stage)
  ]
  
  filter_wide <- data.table::dcast(
    filter_tbl,
    gene_name ~ stage,
    value.var = c("any_RNA_positive", "any_RPF_positive", "all_RNA_zero", "all_RPF_zero", "n_rep")
  )
  
  needed_filter_cols <- c(
    "any_RNA_positive_GV", "any_RNA_positive_MII",
    "any_RPF_positive_GV", "any_RPF_positive_MII"
  )
  miss_filter <- setdiff(needed_filter_cols, names(filter_wide))
  if (length(miss_filter) > 0) {
    stop("Filtering table missing required GV/MII columns: ",
         paste(miss_filter, collapse = ", "))
  }
  
  filter_wide[, pass_filter :=
                any_RNA_positive_GV &
                any_RNA_positive_MII &
                any_RPF_positive_GV &
                any_RPF_positive_MII
  ]
  
  kept_genes <- filter_wide[pass_filter == TRUE, gene_name]
  
  # -----------------------------
  # Step 2: stage-level wide table and block definition
  # block 用 stage-level 汇总值定义
  # -----------------------------
  dt_stage_filt <- dt_stage[gene_name %in% kept_genes]
  
  dt_wide <- data.table::dcast(
    dt_stage_filt,
    gene_name ~ stage,
    value.var = c("RNA", "RPF", "TE")
  )
  
  rename_map <- c(
    "RNA_GV" = "GV_RNA",
    "RNA_MII" = "MII_RNA",
    "RPF_GV" = "GV_RPF",
    "RPF_MII" = "MII_RPF",
    "TE_GV" = "GV_TE",
    "TE_MII" = "MII_TE"
  )
  for (nm in names(rename_map)) {
    if (nm %in% names(dt_wide)) {
      data.table::setnames(dt_wide, nm, rename_map[[nm]])
    }
  }
  
  needed_wide <- c("gene_name", "GV_RNA", "MII_RNA", "GV_RPF", "MII_RPF", "GV_TE", "MII_TE")
  miss_wide <- setdiff(needed_wide, names(dt_wide))
  if (length(miss_wide) > 0) {
    stop("Wide table is missing required columns after reshape: ",
         paste(miss_wide, collapse = ", "))
  }
  
  joint_tbl <- data.table::copy(dt_wide)
  
  joint_tbl[, log2FC_RNA := .calc_log2fc(GV_RNA, MII_RNA, pseudo = pseudo)]
  joint_tbl[, log2FC_RPF := .calc_log2fc(GV_RPF, MII_RPF, pseudo = pseudo)]
  joint_tbl[, log2FC_TE  := .calc_log2fc(GV_TE,  MII_TE,  pseudo = pseudo)]
  
  joint_tbl[, delta_RNA := MII_RNA - GV_RNA]
  joint_tbl[, delta_RPF := MII_RPF - GV_RPF]
  joint_tbl[, delta_TE  := MII_TE  - GV_TE]
  
  joint_tbl[, RNA_change_group := .assign_change_group(log2FC_RNA, cutoff = fc_cutoff)]
  joint_tbl[, RPF_change_group := .assign_change_group(log2FC_RPF, cutoff = fc_cutoff)]
  joint_tbl[, TE_change_group  := .assign_change_group(log2FC_TE,  cutoff = fc_cutoff)]
  
  grp_levels <- c("up", "stable", "down")
  joint_tbl[, RNA_change_group := factor(RNA_change_group, levels = grp_levels)]
  joint_tbl[, RPF_change_group := factor(RPF_change_group, levels = grp_levels)]
  joint_tbl[, TE_change_group  := factor(TE_change_group,  levels = grp_levels)]
  
  joint_tbl[, block_9 := paste0("RNA_", RNA_change_group, "__RPF_", RPF_change_group)]
  joint_tbl[, block_9 := factor(block_9, levels = block_levels)]
  
  core_levels <- c(
    "RNA_up__RPF_up",
    "RNA_up__RPF_down",
    "RNA_down__RPF_up",
    "RNA_down__RPF_down"
  )
  joint_tbl[, is_core_quadrant := block_9 %in% core_levels]
  
  # -----------------------------
  # Step 3: summaries
  # -----------------------------
  block_summary <- joint_tbl[
    ,
    .(
      n_gene = .N,
      prop_gene = .N / nrow(joint_tbl),
      median_log2FC_RNA = stats::median(log2FC_RNA, na.rm = TRUE),
      median_log2FC_RPF = stats::median(log2FC_RPF, na.rm = TRUE),
      median_log2FC_TE  = stats::median(log2FC_TE,  na.rm = TRUE)
    ),
    by = .(block_9)
  ][match(block_levels, block_9)]
  
  core_summary <- joint_tbl[is_core_quadrant == TRUE][
    ,
    .(
      n_gene = .N,
      prop_gene = .N / sum(joint_tbl$is_core_quadrant, na.rm = TRUE),
      median_log2FC_RNA = stats::median(log2FC_RNA, na.rm = TRUE),
      median_log2FC_RPF = stats::median(log2FC_RPF, na.rm = TRUE),
      median_log2FC_TE  = stats::median(log2FC_TE,  na.rm = TRUE)
    ),
    by = .(block_9)
  ][match(core_levels, block_9)]
  
  filter_summary <- data.table::data.table(
    n_gene_before = data.table::uniqueN(dt_stage$gene_name),
    n_gene_after = data.table::uniqueN(joint_tbl$gene_name),
    n_gene_filtered = data.table::uniqueN(dt_stage$gene_name) - data.table::uniqueN(joint_tbl$gene_name)
  )
  
  # -----------------------------
  # Step 4: gene order
  # 行顺序完全由 block 决定，不由 pheatmap 聚类决定
  # -----------------------------
  joint_tbl[, block_rank := match(as.character(block_9), block_levels)]
  joint_tbl <- joint_tbl[order(block_rank, -log2FC_RNA, -log2FC_RPF, gene_name)]
  
  joint_tbl[, global_order := .I]
  joint_tbl[, order_in_block := seq_len(.N), by = .(block_9)]
  
  gene_order <- joint_tbl[
    ,
    .(
      gene_name,
      block_9,
      RNA_change_group,
      RPF_change_group,
      TE_change_group,
      is_core_quadrant,
      order_in_block,
      global_order
    )
  ]
  
  # block sizes and gaps_row for pheatmap
  block_sizes <- joint_tbl[
    ,
    .(n_gene = .N),
    by = .(block_9)
  ][match(block_levels, block_9)]
  
  block_sizes <- block_sizes[!is.na(block_9) & n_gene > 0]
  gaps_row <- cumsum(block_sizes$n_gene)
  if (length(gaps_row) > 0) {
    gaps_row <- gaps_row[-length(gaps_row)]
  }
  
  # -----------------------------
  # Step 5: build replicate-level matrices
  # 热图列使用 replicate-level 数据
  # -----------------------------
  dt_rep_filt <- dt_rep[gene_name %in% joint_tbl$gene_name]
  
  # RNA replicate matrix
  dt_rna_rep <- dt_rep_filt[, .(gene_name, stage, rep, value = RNA)]
  dt_rna_rep[, col_id := paste(stage, rep, "RNA", sep = "_")]
  mat_rna_rep_dt <- data.table::dcast(
    dt_rna_rep,
    gene_name ~ col_id,
    value.var = "value"
  )
  
  # RPF replicate matrix
  dt_rpf_rep <- dt_rep_filt[, .(gene_name, stage, rep, value = RPF)]
  dt_rpf_rep[, col_id := paste(stage, rep, "RPF", sep = "_")]
  mat_rpf_rep_dt <- data.table::dcast(
    dt_rpf_rep,
    gene_name ~ col_id,
    value.var = "value"
  )
  
  # TE replicate matrix (recalculated)
  dt_te_rep <- data.table::copy(dt_rep_filt)
  dt_te_rep[, value := (RPF + pseudo) / (RNA + pseudo)]
  dt_te_rep[, col_id := paste(stage, rep, "TE", sep = "_")]
  mat_te_rep_dt <- data.table::dcast(
    dt_te_rep[, .(gene_name, col_id, value)],
    gene_name ~ col_id,
    value.var = "value"
  )
  
  desired_rna_cols <- c("GV_rep1_RNA", "GV_rep2_RNA", "MII_rep1_RNA", "MII_rep2_RNA")
  desired_rpf_cols <- c("GV_rep1_RPF", "GV_rep2_RPF", "MII_rep1_RPF", "MII_rep2_RPF")
  desired_te_cols  <- c("GV_rep1_TE",  "GV_rep2_TE",  "MII_rep1_TE",  "MII_rep2_TE")
  
  for (cc in desired_rna_cols) if (!cc %in% names(mat_rna_rep_dt)) mat_rna_rep_dt[, (cc) := NA_real_]
  for (cc in desired_rpf_cols) if (!cc %in% names(mat_rpf_rep_dt)) mat_rpf_rep_dt[, (cc) := NA_real_]
  for (cc in desired_te_cols)  if (!cc %in% names(mat_te_rep_dt))  mat_te_rep_dt[,  (cc) := NA_real_]
  
  mat_rna_rep_dt <- mat_rna_rep_dt[, c("gene_name", desired_rna_cols), with = FALSE]
  mat_rpf_rep_dt <- mat_rpf_rep_dt[, c("gene_name", desired_rpf_cols), with = FALSE]
  mat_te_rep_dt  <- mat_te_rep_dt[,  c("gene_name", desired_te_cols),  with = FALSE]
  
  data.table::setkey(mat_rna_rep_dt, gene_name)
  data.table::setkey(mat_rpf_rep_dt, gene_name)
  data.table::setkey(mat_te_rep_dt,  gene_name)
  
  mat_rna_rep_dt <- mat_rna_rep_dt[gene_order$gene_name]
  mat_rpf_rep_dt <- mat_rpf_rep_dt[gene_order$gene_name]
  mat_te_rep_dt  <- mat_te_rep_dt[gene_order$gene_name]
  
  mat_rna_rep_raw <- as.matrix(mat_rna_rep_dt[, -1])
  rownames(mat_rna_rep_raw) <- mat_rna_rep_dt$gene_name
  
  mat_rpf_rep_raw <- as.matrix(mat_rpf_rep_dt[, -1])
  rownames(mat_rpf_rep_raw) <- mat_rpf_rep_dt$gene_name
  
  mat_te_rep_raw <- as.matrix(mat_te_rep_dt[, -1])
  rownames(mat_te_rep_raw) <- mat_te_rep_dt$gene_name
  
  if (heatmap_scale == "row_zscore") {
    mat_rna_rep <- .row_zscore_mat(log2(mat_rna_rep_raw + pseudo))
    mat_rpf_rep <- .row_zscore_mat(log2(mat_rpf_rep_raw + pseudo))
    mat_te_rep  <- .row_zscore_mat(log2(mat_te_rep_raw  + pseudo))
  } else {
    mat_rna_rep <- log2(mat_rna_rep_raw + pseudo)
    mat_rpf_rep <- log2(mat_rpf_rep_raw + pseudo)
    mat_te_rep  <- log2(mat_te_rep_raw  + pseudo)
  }
  
  # row annotation: only block_9
  annotation_row <- data.frame(
    block_9 = as.character(gene_order$block_9),
    stringsAsFactors = FALSE,
    row.names = gene_order$gene_name
  )
  
  # col annotations
  annotation_col_rna <- data.frame(
    stage = c("GV", "GV", "MII", "MII"),
    rep = c("rep1", "rep2", "rep1", "rep2"),
    row.names = desired_rna_cols,
    stringsAsFactors = FALSE
  )
  
  annotation_col_rpf <- data.frame(
    stage = c("GV", "GV", "MII", "MII"),
    rep = c("rep1", "rep2", "rep1", "rep2"),
    row.names = desired_rpf_cols,
    stringsAsFactors = FALSE
  )
  
  annotation_col_te <- data.frame(
    stage = c("GV", "GV", "MII", "MII"),
    rep = c("rep1", "rep2", "rep1", "rep2"),
    row.names = desired_te_cols,
    stringsAsFactors = FALSE
  )
  
  annotation_colors <- list(
    block_9 = block9_colors
  )
  
  # -----------------------------
  # Step 6: plots
  # -----------------------------
  plot_scatter <- NULL
  plot_bar <- NULL
  
  if (isTRUE(make_plot)) {
    
    plot_scatter <- ggplot2::ggplot(
      joint_tbl,
      ggplot2::aes(x = log2FC_RNA, y = log2FC_RPF, color = block_9)
    ) +
      ggplot2::geom_hline(yintercept = c(-fc_cutoff, fc_cutoff), linetype = "dashed", linewidth = 0.4) +
      ggplot2::geom_vline(xintercept = c(-fc_cutoff, fc_cutoff), linetype = "dashed", linewidth = 0.4) +
      ggplot2::geom_point(alpha = 0.7, size = 1.2) +
      ggplot2::scale_color_manual(values = block9_colors, drop = FALSE) +
      ggplot2::labs(
        title = "GV to MII transcription-translation blocks",
        x = "log2FC RNA (MII / GV)",
        y = "log2FC RPF (MII / GV)",
        color = "Block"
      ) +
      ggplot2::theme_classic() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(size = 13),
        axis.title = ggplot2::element_text(size = 12),
        axis.text = ggplot2::element_text(size = 11),
        legend.title = ggplot2::element_text(size = 11),
        legend.text = ggplot2::element_text(size = 9)
      )
    
    plot_bar <- ggplot2::ggplot(
      block_summary,
      ggplot2::aes(x = block_9, y = n_gene, fill = block_9)
    ) +
      ggplot2::geom_col() +
      ggplot2::scale_fill_manual(values = block9_colors, drop = FALSE) +
      ggplot2::labs(
        title = "Gene counts across 9 RNA-RPF blocks",
        x = "Block",
        y = "Number of genes",
        fill = "Block"
      ) +
      ggplot2::theme_classic() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(size = 13),
        axis.title = ggplot2::element_text(size = 12),
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1, size = 10),
        axis.text.y = ggplot2::element_text(size = 11),
        legend.title = ggplot2::element_text(size = 11),
        legend.text = ggplot2::element_text(size = 9)
      )
    
    if (!is.null(outdir_fig)) {
      ggplot2::ggsave(
        file.path(outdir_fig, "res24_gv_mii_rna_rpf_scatter.pdf"),
        plot_scatter, width = 6.5, height = 5.5, units = "in"
      )
      ggplot2::ggsave(
        file.path(outdir_fig, "res24_gv_mii_rna_rpf_scatter.jpg"),
        plot_scatter, width = 6.5, height = 5.5, units = "in", dpi = 300
      )
      
      ggplot2::ggsave(
        file.path(outdir_fig, "res24_gv_mii_block_barplot.pdf"),
        plot_bar, width = 7.5, height = 4.8, units = "in"
      )
      ggplot2::ggsave(
        file.path(outdir_fig, "res24_gv_mii_block_barplot.jpg"),
        plot_bar, width = 7.5, height = 4.8, units = "in", dpi = 300
      )
      
      # RNA replicate heatmap
      .save_pdf_expr(
        pheatmap::pheatmap(
          mat_rna_rep,
          cluster_rows = FALSE,
          cluster_cols = cluster_cols,
          show_rownames = show_rownames,
          show_colnames = TRUE,
          annotation_row = annotation_row,
          annotation_col = annotation_col_rna,
          annotation_colors = annotation_colors,
          gaps_row = gaps_row,
          fontsize_col = fontsize_col,
          fontsize_row = fontsize_row,
          main = "RNA heatmap (replicates)"
        ),
        filename = "res24_rna_heatmap_rep.pdf",
        width = heatmap_width,
        height = heatmap_height
      )
      
      .save_jpg_expr(
        pheatmap::pheatmap(
          mat_rna_rep,
          cluster_rows = FALSE,
          cluster_cols = cluster_cols,
          show_rownames = show_rownames,
          show_colnames = TRUE,
          annotation_row = annotation_row,
          annotation_col = annotation_col_rna,
          annotation_colors = annotation_colors,
          gaps_row = gaps_row,
          fontsize_col = fontsize_col,
          fontsize_row = fontsize_row,
          main = "RNA heatmap (replicates)"
        ),
        filename = "res24_rna_heatmap_rep.jpg",
        width = heatmap_width,
        height = heatmap_height
      )
      
      # RPF replicate heatmap
      .save_pdf_expr(
        pheatmap::pheatmap(
          mat_rpf_rep,
          cluster_rows = FALSE,
          cluster_cols = cluster_cols,
          show_rownames = show_rownames,
          show_colnames = TRUE,
          annotation_row = annotation_row,
          annotation_col = annotation_col_rpf,
          annotation_colors = annotation_colors,
          gaps_row = gaps_row,
          fontsize_col = fontsize_col,
          fontsize_row = fontsize_row,
          main = "RPF heatmap (replicates)"
        ),
        filename = "res24_rpf_heatmap_rep.pdf",
        width = heatmap_width,
        height = heatmap_height
      )
      
      .save_jpg_expr(
        pheatmap::pheatmap(
          mat_rpf_rep,
          cluster_rows = FALSE,
          cluster_cols = cluster_cols,
          show_rownames = show_rownames,
          show_colnames = TRUE,
          annotation_row = annotation_row,
          annotation_col = annotation_col_rpf,
          annotation_colors = annotation_colors,
          gaps_row = gaps_row,
          fontsize_col = fontsize_col,
          fontsize_row = fontsize_row,
          main = "RPF heatmap (replicates)"
        ),
        filename = "res24_rpf_heatmap_rep.jpg",
        width = heatmap_width,
        height = heatmap_height
      )
      
      # TE replicate heatmap
      .save_pdf_expr(
        pheatmap::pheatmap(
          mat_te_rep,
          cluster_rows = FALSE,
          cluster_cols = cluster_cols,
          show_rownames = show_rownames,
          show_colnames = TRUE,
          annotation_row = annotation_row,
          annotation_col = annotation_col_te,
          annotation_colors = annotation_colors,
          gaps_row = gaps_row,
          fontsize_col = fontsize_col,
          fontsize_row = fontsize_row,
          main = "TE heatmap (replicates)"
        ),
        filename = "res24_te_heatmap_rep.pdf",
        width = heatmap_width,
        height = heatmap_height
      )
      
      .save_jpg_expr(
        pheatmap::pheatmap(
          mat_te_rep,
          cluster_rows = FALSE,
          cluster_cols = cluster_cols,
          show_rownames = show_rownames,
          show_colnames = TRUE,
          annotation_row = annotation_row,
          annotation_col = annotation_col_te,
          annotation_colors = annotation_colors,
          gaps_row = gaps_row,
          fontsize_col = fontsize_col,
          fontsize_row = fontsize_row,
          main = "TE heatmap (replicates)"
        ),
        filename = "res24_te_heatmap_rep.jpg",
        width = heatmap_width,
        height = heatmap_height
      )
    }
  }
  
  # -----------------------------
  # Step 7: write outputs
  # -----------------------------
  if (isTRUE(write_table) && !is.null(outdir_tab)) {
    data.table::fwrite(joint_tbl, file.path(outdir_tab, "res24_joint_tbl.tsv"), sep = "\t")
    data.table::fwrite(filter_tbl, file.path(outdir_tab, "res24_filter_tbl_long.tsv"), sep = "\t")
    data.table::fwrite(filter_wide, file.path(outdir_tab, "res24_filter_tbl_wide.tsv"), sep = "\t")
    data.table::fwrite(filter_summary, file.path(outdir_tab, "res24_filter_summary.tsv"), sep = "\t")
    data.table::fwrite(block_summary, file.path(outdir_tab, "res24_block_summary.tsv"), sep = "\t")
    data.table::fwrite(core_summary, file.path(outdir_tab, "res24_core_summary.tsv"), sep = "\t")
    data.table::fwrite(gene_order, file.path(outdir_tab, "res24_gene_order.tsv"), sep = "\t")
    data.table::fwrite(block_sizes, file.path(outdir_tab, "res24_block_sizes.tsv"), sep = "\t")
    data.table::fwrite(
      data.table::data.table(gap_index = gaps_row),
      file.path(outdir_tab, "res24_gaps_row.tsv"),
      sep = "\t"
    )
    
    data.table::fwrite(
      data.table::data.table(gene_name = rownames(mat_rna_rep), mat_rna_rep),
      file.path(outdir_tab, "res24_mat_rna_rep.tsv"),
      sep = "\t"
    )
    data.table::fwrite(
      data.table::data.table(gene_name = rownames(mat_rpf_rep), mat_rpf_rep),
      file.path(outdir_tab, "res24_mat_rpf_rep.tsv"),
      sep = "\t"
    )
    data.table::fwrite(
      data.table::data.table(gene_name = rownames(mat_te_rep), mat_te_rep),
      file.path(outdir_tab, "res24_mat_te_rep.tsv"),
      sep = "\t"
    )
  }
  
  if (isTRUE(write_rds) && !is.null(outdir_rds)) {
    saveRDS(joint_tbl, file.path(outdir_rds, "res24_joint_tbl.rds"))
    saveRDS(filter_tbl, file.path(outdir_rds, "res24_filter_tbl_long.rds"))
    saveRDS(filter_wide, file.path(outdir_rds, "res24_filter_tbl_wide.rds"))
    saveRDS(filter_summary, file.path(outdir_rds, "res24_filter_summary.rds"))
    saveRDS(block_summary, file.path(outdir_rds, "res24_block_summary.rds"))
    saveRDS(core_summary, file.path(outdir_rds, "res24_core_summary.rds"))
    saveRDS(gene_order, file.path(outdir_rds, "res24_gene_order.rds"))
    saveRDS(block_sizes, file.path(outdir_rds, "res24_block_sizes.rds"))
    saveRDS(gaps_row, file.path(outdir_rds, "res24_gaps_row.rds"))
    saveRDS(mat_rna_rep, file.path(outdir_rds, "res24_mat_rna_rep.rds"))
    saveRDS(mat_rpf_rep, file.path(outdir_rds, "res24_mat_rpf_rep.rds"))
    saveRDS(mat_te_rep, file.path(outdir_rds, "res24_mat_te_rep.rds"))
    saveRDS(annotation_row, file.path(outdir_rds, "res24_annotation_row.rds"))
    saveRDS(annotation_col_rna, file.path(outdir_rds, "res24_annotation_col_rna.rds"))
    saveRDS(annotation_col_rpf, file.path(outdir_rds, "res24_annotation_col_rpf.rds"))
    saveRDS(annotation_col_te, file.path(outdir_rds, "res24_annotation_col_te.rds"))
    saveRDS(block9_levels, file.path(outdir_rds, "res24_block9_levels.rds"))
    saveRDS(block9_colors, file.path(outdir_rds, "res24_block9_colors.rds"))
  }
  
  # -----------------------------
  # return
  # -----------------------------
  return(list(
    joint_tbl = joint_tbl,
    filter_tbl = filter_tbl,
    filter_wide = filter_wide,
    filter_summary = filter_summary,
    block_summary = block_summary,
    core_summary = core_summary,
    gene_order = gene_order,
    block_sizes = block_sizes,
    gaps_row = gaps_row,
    mat_rna_rep = mat_rna_rep,
    mat_rpf_rep = mat_rpf_rep,
    mat_te_rep = mat_te_rep,
    annotation_row = annotation_row,
    annotation_col_rna = annotation_col_rna,
    annotation_col_rpf = annotation_col_rpf,
    annotation_col_te = annotation_col_te,
    block9_levels = block9_levels,
    block9_colors = block9_colors,
    plot_scatter = plot_scatter,
    plot_bar = plot_bar,
    params = list(
      fc_cutoff = fc_cutoff,
      pseudo = pseudo,
      heatmap_scale = heatmap_scale,
      cluster_cols = cluster_cols,
      show_rownames = show_rownames
    )
  ))
}