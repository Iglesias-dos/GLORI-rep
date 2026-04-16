# 25_gv_mii_block_m6A_summary.R
# ---------------------------------------------------------
# 功能：
# 在 res_24 的 RNA/RPF block 框架上，系统比较各 block 中：
# 1）m6A gene 比例
# 2）gene-level m6A 强度与 burden
# 3）site-level m6A 强度分布
# 4）region 组成差异
#
# 并进一步为两个重点 block：
# - RNA_down__RPF_down
# - RNA_up__RPF_up
# 生成 gene list，供 run_17_region_qc() 深描使用。
#
# ---------------------------------------------------------
# 【输入】
# 1）res24_joint_tbl
#    来自 res_24$joint_tbl
#    必需列：
#    - gene_name
#    - block_9
#
# 2）glori_gene_stage_summary
#    来自 res_22$glori_gene_stage_summary
#    必需列：
#    - gene_name
#    - stage
#    - has_glori_site
#    - n_consensus_sites
#    - mean_m6A_lvl
#    - median_m6A_lvl
#
# 3）tx_annot_base
#    例如：
#    "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/results/tx_annot"
#    其中包含：
#    <tx_annot_base>/GV/tx_annot_long.tsv.gz
#    <tx_annot_base>/MII/tx_annot_long.tsv.gz
#
# ---------------------------------------------------------
# 【当前口径】
# 1）m6A gene：GV 或 MII 任一期有 m6A 即算 m6A gene（union）
# 2）site-level 表：union 后保留 stage 标签
# 3）region 分布：先做所有 block 的总比较，再重点看两个 block
# 4）gene-level burden：优先用 union 层面的 n_consensus_sites
#
# ---------------------------------------------------------
# 【输出】
# 返回 res_25 list，主要包括：
# - block_gene_summary
# - block_gene_lists
# - block_gene_m6A_summary
# - block_site_tbl
# - block_region_summary
# - focus_block_gene_lists
# - optional region_qc_focus
# ---------------------------------------------------------

run_25_gv_mii_block_m6A_summary <- function(
    res24_joint_tbl,
    glori_gene_stage_summary,
    tx_annot_base,
    stage_vec = c("GV", "MII"),
    gene_col_site = c("Gene_input", "gene_name", "gene_txmodel"),
    outdir_tab = NULL,
    outdir_rds = NULL,
    outdir_fig = NULL,
    write_table = TRUE,
    write_rds = TRUE,
    make_plot = TRUE,
    run_focus_region_qc = FALSE,
    region_qc_fig_base = NULL,
    region_qc_gene_col = "Gene_input",
    region_qc_mode = "common",
    region_qc_thr = 0.1,
    region_qc_include_none = FALSE,
    region_qc_plot_mode = "count",
    region_qc_write_tables = TRUE,
    region_qc_make_metagene = TRUE
) {
  
  # -----------------------------
  # package check
  # -----------------------------
  pkgs <- c("data.table", "ggplot2")
  for (pkg in pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package '", pkg, "' is required.")
    }
  }
  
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
  # inputs
  # -----------------------------
  dt_block <- data.table::as.data.table(data.table::copy(res24_joint_tbl))
  dt_glori <- data.table::as.data.table(data.table::copy(glori_gene_stage_summary))
  
  req_block <- c("gene_name", "block_9")
  req_glori <- c("gene_name", "stage", "has_glori_site", "n_consensus_sites", "mean_m6A_lvl", "median_m6A_lvl")
  
  miss_block <- setdiff(req_block, names(dt_block))
  miss_glori <- setdiff(req_glori, names(dt_glori))
  
  if (length(miss_block) > 0) {
    stop("res24_joint_tbl is missing required columns: ",
         paste(miss_block, collapse = ", "))
  }
  if (length(miss_glori) > 0) {
    stop("glori_gene_stage_summary is missing required columns: ",
         paste(miss_glori, collapse = ", "))
  }
  
  dt_block[, gene_name := as.character(gene_name)]
  dt_glori[, gene_name := as.character(gene_name)]
  dt_glori[, stage := as.character(stage)]
  
  dt_glori <- dt_glori[stage %in% stage_vec]
  
  if (nrow(dt_glori) == 0) {
    stop("No rows left in glori_gene_stage_summary after filtering stage_vec.")
  }
  
  # -----------------------------
  # helper functions
  # -----------------------------
  .save_pdf <- function(p, filename, width = 6, height = 5) {
    if (is.null(outdir_fig)) return(invisible(NULL))
    ggplot2::ggsave(
      filename = file.path(outdir_fig, filename),
      plot = p,
      device = "pdf",
      width = width,
      height = height,
      units = "in"
    )
  }
  
  .save_jpg <- function(p, filename, width = 6, height = 5, dpi = 300) {
    if (is.null(outdir_fig)) return(invisible(NULL))
    ggplot2::ggsave(
      filename = file.path(outdir_fig, filename),
      plot = p,
      device = "jpeg",
      width = width,
      height = height,
      units = "in",
      dpi = dpi
    )
  }
  
  .pick_gene_col <- function(dt, candidates) {
    hit <- candidates[candidates %in% names(dt)]
    if (length(hit) == 0) {
      stop("No suitable gene column found in tx_annot_long. Candidates checked: ",
           paste(candidates, collapse = ", "))
    }
    hit[1]
  }
  
  .pick_region <- function(x) {
    x <- unique(stats::na.omit(as.character(x)))
    pri <- c("5UTR", "CDS", "3UTR")
    hit <- pri[pri %in% x]
    if (length(hit) > 0) return(hit[1])
    if (length(x) == 0) return(NA_character_)
    x[1]
  }
  
  # block9 colors: if res_24 exported colors, here define same fallback scheme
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
  
  # -----------------------------
  # Step 1: gene-level union summary
  # m6A gene: GV or MII 任一期有 m6A 即算 m6A gene
  # -----------------------------
  gene_union_m6A <- dt_glori[
    ,
    .(
      has_m6A_gene = any(has_glori_site %in% c(TRUE, 1, "TRUE", "True"), na.rm = TRUE),
      n_stage_with_m6A = sum(has_glori_site %in% c(TRUE, 1, "TRUE", "True"), na.rm = TRUE),
      n_consensus_sites_union = sum(n_consensus_sites, na.rm = TRUE),
      mean_m6A_lvl_union = mean(mean_m6A_lvl[has_glori_site %in% c(TRUE, 1, "TRUE", "True")], na.rm = TRUE),
      median_m6A_lvl_union = stats::median(median_m6A_lvl[has_glori_site %in% c(TRUE, 1, "TRUE", "True")], na.rm = TRUE)
    ),
    by = .(gene_name)
  ]
  
  # 修正 all-NA mean/median
  gene_union_m6A[!is.finite(mean_m6A_lvl_union), mean_m6A_lvl_union := NA_real_]
  gene_union_m6A[!is.finite(median_m6A_lvl_union), median_m6A_lvl_union := NA_real_]
  
  # merge to block
  block_gene_m6A_summary <- merge(
    dt_block[, .(gene_name, block_9)],
    gene_union_m6A,
    by = "gene_name",
    all.x = TRUE
  )
  
  block_gene_m6A_summary[is.na(has_m6A_gene), has_m6A_gene := FALSE]
  block_gene_m6A_summary[is.na(n_stage_with_m6A), n_stage_with_m6A := 0L]
  block_gene_m6A_summary[is.na(n_consensus_sites_union), n_consensus_sites_union := 0L]
  
  block_gene_m6A_summary[, block_9 := factor(as.character(block_9), levels = block9_levels)]
  
  # -----------------------------
  # Step 2: block-level gene summary
  # -----------------------------
  # block_gene_summary <- block_gene_m6A_summary[
  #   ,
  #   .(
  #     n_total_gene = .N,
  #     n_m6A_gene = sum(has_m6A_gene, na.rm = TRUE),
  #     prop_m6A_gene = sum(has_m6A_gene, na.rm = TRUE) / .N
  #   ),
  #   by = .(block_9)
  # ][match(block9_levels, block_9)]
  block_gene_summary <- block_gene_m6A_summary[
    ,
    .(
      n_total_gene = as.integer(.N),
      n_m6A_gene = as.integer(sum(has_m6A_gene, na.rm = TRUE)),
      prop_m6A_gene = as.numeric(sum(has_m6A_gene, na.rm = TRUE) / .N)
    ),
    by = .(block_9)
  ][match(block9_levels, block_9)]
  
  # gene lists by block
  block_gene_lists <- split(
    block_gene_m6A_summary$gene_name,
    block_gene_m6A_summary$block_9
  )
  
  # focus blocks
  focus_blocks <- c("RNA_down__RPF_down", "RNA_up__RPF_up")
  focus_block_gene_lists <- block_gene_lists[names(block_gene_lists) %in% focus_blocks]
  
  # -----------------------------
  # Step 3: read tx_annot_long and construct site-level union table
  # union 后保留 stage 标签
  # -----------------------------
  tx_list <- list()
  
  for (st in stage_vec) {
    f_tx <- file.path(tx_annot_base, st, "tx_annot_long.tsv.gz")
    if (!file.exists(f_tx)) {
      warning("Missing tx_annot file: ", f_tx)
      next
    }
    
    dt_tx <- data.table::fread(f_tx)
    gene_col_use <- .pick_gene_col(dt_tx, gene_col_site)
    
    dt_tx[, stage := st]
    data.table::setnames(dt_tx, gene_col_use, "gene_name_site")
    
    # site-level dedup within stage
    keep_cols <- intersect(
      c("site_id", "gene_name_site", "stage", "m6A_lvl", "region", "is_drach"),
      names(dt_tx)
    )
    dt_tx <- dt_tx[, ..keep_cols]
    
    if (!"site_id" %in% names(dt_tx)) stop("tx_annot_long missing site_id in stage ", st)
    if (!"m6A_lvl" %in% names(dt_tx)) stop("tx_annot_long missing m6A_lvl in stage ", st)
    if (!"region" %in% names(dt_tx)) stop("tx_annot_long missing region in stage ", st)
    
    dt_tx_site <- dt_tx[
      ,
      .(
        gene_name = data.table::first(stats::na.omit(gene_name_site)),
        m6A_lvl = mean(m6A_lvl, na.rm = TRUE),
        region = .pick_region(region),
        has_drach = any(is_drach %in% c(TRUE, 1, "TRUE", "True"), na.rm = TRUE)
      ),
      by = .(stage, site_id)
    ]
    
    tx_list[[st]] <- dt_tx_site
  }
  
  if (length(tx_list) == 0) {
    stop("No tx_annot_long files could be read from tx_annot_base.")
  }
  
  block_site_tbl <- data.table::rbindlist(tx_list, fill = TRUE)
  
  # merge block labels
  block_site_tbl <- merge(
    block_site_tbl,
    dt_block[, .(gene_name, block_9)],
    by = "gene_name",
    all.x = FALSE
  )
  
  block_site_tbl[, block_9 := factor(as.character(block_9), levels = block9_levels)]
  
  # -----------------------------
  # Step 4: site-level region summary
  # 先做所有 block 的总比较
  # -----------------------------
  block_region_summary <- block_site_tbl[
    !is.na(region),
    .(n_site = .N),
    by = .(block_9, region)
  ]
  
  block_region_summary[
    ,
    prop_site := n_site / sum(n_site),
    by = .(block_9)
  ]
  
  # -----------------------------
  # Step 5: m6A level and burden summaries
  # -----------------------------
  # site-level m6A summary
  # block_site_m6A_summary <- block_site_tbl[
  #   ,
  #   .(
  #     n_site = .N,
  #     mean_site_m6A = mean(m6A_lvl, na.rm = TRUE),
  #     median_site_m6A = stats::median(m6A_lvl, na.rm = TRUE)
  #   ),
  #   by = .(block_9)
  # ][match(block9_levels, block_9)]
  block_site_m6A_summary <- block_site_tbl[
    ,
    .(
      n_site = as.integer(.N),
      mean_site_m6A = as.numeric(mean(m6A_lvl, na.rm = TRUE)),
      median_site_m6A = as.numeric(stats::median(m6A_lvl, na.rm = TRUE))
    ),
    by = .(block_9)
  ][match(block9_levels, block_9)]
  
  # gene-level burden summary

  block_burden_summary <- block_gene_m6A_summary[
    has_m6A_gene == TRUE,
    .(
      n_m6A_gene = as.integer(.N),
      mean_n_consensus_sites_union = as.numeric(mean(n_consensus_sites_union, na.rm = TRUE)),
      median_n_consensus_sites_union = as.numeric(stats::median(n_consensus_sites_union, na.rm = TRUE)),
      mean_mean_m6A_lvl_union = as.numeric(mean(mean_m6A_lvl_union, na.rm = TRUE)),
      median_mean_m6A_lvl_union = as.numeric(stats::median(mean_m6A_lvl_union, na.rm = TRUE))
    ),
    by = .(block_9)
  ][match(block9_levels, block_9)]
  
  # -----------------------------
  # Step 6: plots
  # -----------------------------
  plot_block_m6A_prop <- NULL
  plot_gene_mean_m6A_violin <- NULL
  plot_gene_burden_violin <- NULL
  plot_region_prop_bar <- NULL
  
  if (isTRUE(make_plot)) {
    
    # 1. m6A gene proportion per block
    plot_block_m6A_prop <- ggplot2::ggplot(
      block_gene_summary,
      ggplot2::aes(x = block_9, y = prop_m6A_gene, fill = block_9)
    ) +
      ggplot2::geom_col() +
      ggplot2::scale_fill_manual(values = block9_colors, drop = FALSE) +
      ggplot2::labs(
        title = "Proportion of m6A genes across RNA/RPF blocks",
        x = "Block",
        y = "Proportion of m6A genes",
        fill = "Block"
      ) +
      ggplot2::theme_classic() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)
      )
    
    # 2. gene-level mean m6A violin
    plot_gene_mean_m6A_violin <- ggplot2::ggplot(
      block_gene_m6A_summary[has_m6A_gene == TRUE & is.finite(mean_m6A_lvl_union)],
      ggplot2::aes(x = block_9, y = mean_m6A_lvl_union, fill = block_9)
    ) +
      ggplot2::geom_violin(scale = "width", trim = TRUE) +
      ggplot2::geom_boxplot(width = 0.12, outlier.shape = NA) +
      ggplot2::scale_fill_manual(values = block9_colors, drop = FALSE) +
      ggplot2::labs(
        title = "Gene-level mean m6A level across RNA/RPF blocks",
        x = "Block",
        y = "mean_m6A_lvl_union",
        fill = "Block"
      ) +
      ggplot2::theme_classic() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)
      )
    
    # 3. gene-level burden violin
    plot_gene_burden_violin <- ggplot2::ggplot(
      block_gene_m6A_summary[has_m6A_gene == TRUE],
      ggplot2::aes(x = block_9, y = n_consensus_sites_union, fill = block_9)
    ) +
      ggplot2::geom_violin(scale = "width", trim = TRUE) +
      ggplot2::geom_boxplot(width = 0.12, outlier.shape = NA) +
      ggplot2::scale_fill_manual(values = block9_colors, drop = FALSE) +
      ggplot2::labs(
        title = "Gene-level m6A burden across RNA/RPF blocks",
        x = "Block",
        y = "n_consensus_sites_union",
        fill = "Block"
      ) +
      ggplot2::theme_classic() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)
      )
    
    # 4. region proportion summary across blocks
    plot_region_prop_bar <- ggplot2::ggplot(
      block_region_summary,
      ggplot2::aes(x = block_9, y = prop_site, fill = region)
    ) +
      ggplot2::geom_col(position = "stack") +
      ggplot2::labs(
        title = "Region composition of m6A sites across RNA/RPF blocks",
        x = "Block",
        y = "Proportion of sites",
        fill = "Region"
      ) +
      ggplot2::theme_classic() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)
      )
    
    .save_pdf(plot_block_m6A_prop, "res25_block_m6A_gene_proportion.pdf", width = 7.5, height = 4.8)
    .save_jpg(plot_block_m6A_prop, "res25_block_m6A_gene_proportion.jpg", width = 7.5, height = 4.8)
    
    .save_pdf(plot_gene_mean_m6A_violin, "res25_block_gene_mean_m6A_violin.pdf", width = 7.5, height = 5.2)
    .save_jpg(plot_gene_mean_m6A_violin, "res25_block_gene_mean_m6A_violin.jpg", width = 7.5, height = 5.2)
    
    .save_pdf(plot_gene_burden_violin, "res25_block_gene_burden_violin.pdf", width = 7.5, height = 5.2)
    .save_jpg(plot_gene_burden_violin, "res25_block_gene_burden_violin.jpg", width = 7.5, height = 5.2)
    
    .save_pdf(plot_region_prop_bar, "res25_block_region_proportion_barplot.pdf", width = 7.8, height = 5.2)
    .save_jpg(plot_region_prop_bar, "res25_block_region_proportion_barplot.jpg", width = 7.8, height = 5.2)
  }
  
  # -----------------------------
  # Step 7: optional run_17_region_qc for focus blocks
  # -----------------------------
  region_qc_focus <- NULL
  
  if (isTRUE(run_focus_region_qc)) {
    if (!exists("run_17_region_qc", mode = "function")) {
      stop("run_focus_region_qc = TRUE, but run_17_region_qc() is not available in the current environment.")
    }
    if (is.null(region_qc_fig_base)) {
      stop("run_focus_region_qc = TRUE requires region_qc_fig_base.")
    }
    
    focus_lists_nonempty <- focus_block_gene_lists[lengths(focus_block_gene_lists) > 0]
    
    region_qc_focus <- run_17_region_qc(
      tx_annot_base = tx_annot_base,
      fig_base = region_qc_fig_base,
      stage_vec = stage_vec,
      mode = region_qc_mode,
      gene_lists = focus_lists_nonempty,
      thr = region_qc_thr,
      gene_col = region_qc_gene_col,
      include_none = region_qc_include_none,
      plot_mode = region_qc_plot_mode,
      write_tables = region_qc_write_tables,
      make_metagene = region_qc_make_metagene
    )
  }
  
  # -----------------------------
  # Step 8: write outputs
  # -----------------------------
  if (isTRUE(write_table) && !is.null(outdir_tab)) {
    data.table::fwrite(block_gene_summary, file.path(outdir_tab, "res25_block_gene_summary.tsv"), sep = "\t")
    data.table::fwrite(block_gene_m6A_summary, file.path(outdir_tab, "res25_block_gene_m6A_summary.tsv"), sep = "\t")
    data.table::fwrite(block_site_tbl, file.path(outdir_tab, "res25_block_site_tbl.tsv"), sep = "\t")
    data.table::fwrite(block_region_summary, file.path(outdir_tab, "res25_block_region_summary.tsv"), sep = "\t")
    data.table::fwrite(block_site_m6A_summary, file.path(outdir_tab, "res25_block_site_m6A_summary.tsv"), sep = "\t")
    data.table::fwrite(block_burden_summary, file.path(outdir_tab, "res25_block_burden_summary.tsv"), sep = "\t")
    
    # gene lists
    for (nm in names(block_gene_lists)) {
      gl <- block_gene_lists[[nm]]
      if (length(gl) == 0) next
      data.table::fwrite(
        data.table::data.table(gene_name = gl),
        file.path(outdir_tab, paste0("res25_gene_list__", nm, ".tsv")),
        sep = "\t"
      )
    }
  }
  
  if (isTRUE(write_rds) && !is.null(outdir_rds)) {
    saveRDS(block_gene_summary, file.path(outdir_rds, "res25_block_gene_summary.rds"))
    saveRDS(block_gene_lists, file.path(outdir_rds, "res25_block_gene_lists.rds"))
    saveRDS(block_gene_m6A_summary, file.path(outdir_rds, "res25_block_gene_m6A_summary.rds"))
    saveRDS(block_site_tbl, file.path(outdir_rds, "res25_block_site_tbl.rds"))
    saveRDS(block_region_summary, file.path(outdir_rds, "res25_block_region_summary.rds"))
    saveRDS(block_site_m6A_summary, file.path(outdir_rds, "res25_block_site_m6A_summary.rds"))
    saveRDS(block_burden_summary, file.path(outdir_rds, "res25_block_burden_summary.rds"))
    saveRDS(focus_block_gene_lists, file.path(outdir_rds, "res25_focus_block_gene_lists.rds"))
    saveRDS(block9_levels, file.path(outdir_rds, "res25_block9_levels.rds"))
    saveRDS(block9_colors, file.path(outdir_rds, "res25_block9_colors.rds"))
    if (!is.null(region_qc_focus)) {
      saveRDS(region_qc_focus, file.path(outdir_rds, "res25_region_qc_focus.rds"))
    }
  }
  
  # -----------------------------
  # return
  # -----------------------------
  return(list(
    block_gene_summary = block_gene_summary,
    block_gene_lists = block_gene_lists,
    block_gene_m6A_summary = block_gene_m6A_summary,
    block_site_tbl = block_site_tbl,
    block_region_summary = block_region_summary,
    block_site_m6A_summary = block_site_m6A_summary,
    block_burden_summary = block_burden_summary,
    focus_block_gene_lists = focus_block_gene_lists,
    region_qc_focus = region_qc_focus,
    block9_levels = block9_levels,
    block9_colors = block9_colors,
    plot_block_m6A_prop = plot_block_m6A_prop,
    plot_gene_mean_m6A_violin = plot_gene_mean_m6A_violin,
    plot_gene_burden_violin = plot_gene_burden_violin,
    plot_region_prop_bar = plot_region_prop_bar,
    params = list(
      stage_vec = stage_vec,
      gene_col_site = gene_col_site,
      run_focus_region_qc = run_focus_region_qc,
      focus_blocks = focus_blocks
    )
  ))
}