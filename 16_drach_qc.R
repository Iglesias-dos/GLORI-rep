# 16_drach_qc.R
# ---------------------------------------------------------
# DRACH QC based on tx annotation results from step 15
# Input:
#   results/tx_annot/<stage>/tx_annot_long.tsv.gz
# 本函数的绘图
#
# Output:
#   figures/drach_qc/count_bar/<non_else|else_only>/*.pdf
#   figures/drach_qc/top10_kmer/<non_else|else_only>/*.pdf
#   results/drach_qc/<non_else|else_only>/*.tsv
# ---------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# =========================================================
# 0. small utils
# =========================================================
`%||%` <- function(x, y) if (is.null(x)) y else x

.dir_create <- function(x) {
  if (!dir.exists(x)) dir.create(x, recursive = TRUE, showWarnings = FALSE)
}

.save_pdf <- function(p, filename, width = 6, height = 4.5) {
  ggplot2::ggsave(
    filename = filename,
    plot = p,
    device = "pdf",
    width = width,
    height = height,
    units = "in"
  )
  invisible(p)
}

# =========================================================
# 1. read one stage tx_annot
# =========================================================
read_tx_annot_one_stage <- function(tx_annot_base, stage) {
  f <- file.path(tx_annot_base, stage, "tx_annot_long.tsv.gz")
  if (!file.exists(f)) {
    stop("tx_annot_long.tsv.gz not found for stage: ", stage, "\nPath: ", f)
  }
  dt <- fread(f)
  dt[, stage := as.character(stage)]
  dt
}

# =========================================================
# 2. annotate DRACH / ELSE group
# =========================================================
prepare_drach_dt <- function(dt, else_label = "ELSE") {
  dt <- copy(as.data.table(dt))
  
  required_cols <- c("kmer", "stage")
  if (!all(required_cols %in% colnames(dt))) {
    stop("输入数据缺少必要列: ", paste(setdiff(required_cols, colnames(dt)), collapse = ", "))
  }
  
  # 兼容 step15 已生成的 is_drach；若没有则重新判断
  if (!"is_drach" %in% colnames(dt)) {
    dt[, is_drach := grepl("^[AGT][AG]AC[ACT]$", kmer)]
  } else {
    dt[, is_drach := as.logical(is_drach)]
    na_idx <- is.na(dt$is_drach) & !is.na(dt$kmer)
    if (any(na_idx)) {
      dt[na_idx, is_drach := grepl("^[AGT][AG]AC[ACT]$", kmer)]
    }
  }
  
  if (!"Gene_input" %in% colnames(dt)) {
    warning("未发现 Gene_input 列，无法区分 ELSE；默认全部归入 non_else")
    dt[, else_group := "non_else"]
  } else {
    dt[, else_group := ifelse(Gene_input == else_label, "else_only", "non_else")]
  }
  
  dt[]
}

# =========================================================
# 3. summary tables
# =========================================================
summarize_drach_count <- function(dt) {
  dt <- copy(as.data.table(dt))
  
  out <- dt[
    ,
    .N,
    by = .(stage, else_group, is_drach)
  ]
  
  out[, type := ifelse(is_drach, "DRACH", "non-DRACH")]
  out[, type := factor(type, levels = c("DRACH", "non-DRACH"))]
  setorder(out, stage, else_group, type)
  out[]
}

summarize_drach_top10 <- function(dt, top_n = 10) {
  dt <- copy(as.data.table(dt))
  
  out <- dt[
    !is.na(kmer) & kmer != "",
    .N,
    by = .(stage, else_group, is_drach, kmer)
  ]
  
  if (nrow(out) == 0L) {
    return(out)
  }
  
  out[, type := ifelse(is_drach, "DRACH", "non-DRACH")]
  out[, type := factor(type, levels = c("DRACH", "non-DRACH"))]
  
  out <- out[order(stage, else_group, type, -N, kmer)]
  out[, rank := seq_len(.N), by = .(stage, else_group, type)]
  out <- out[rank <= top_n]
  
  out[]
}

# =========================================================
# 3b. deduplicate sites
# =========================================================

deduplicate_drach_by_site <- function(dt) {
  dt <- copy(as.data.table(dt))
  
  required_cols <- c("stage", "else_group", "site_id", "is_drach", "kmer")
  if (!all(required_cols %in% colnames(dt))) {
    stop("输入数据缺少必要列: ", paste(setdiff(required_cols, colnames(dt)), collapse = ", "))
  }
  
  if (!"type" %in% colnames(dt)) {
    dt[, type := ifelse(is_drach, "DRACH", "non-DRACH")]
  }
  
  site_dt <- dt[
    ,
    {
      is_drach_site <- any(is_drach %in% TRUE, na.rm = TRUE)
      
      kmer_site <- NA_character_
      if (is_drach_site) {
        kmer_drach <- unique(kmer[is_drach %in% TRUE & !is.na(kmer) & kmer != ""])
        if (length(kmer_drach) > 0) {
          kmer_site <- kmer_drach[1]
        }
      } else {
        kmer_non <- unique(kmer[!is.na(kmer) & kmer != ""])
        if (length(kmer_non) > 0) {
          kmer_site <- kmer_non[1]
        }
      }
      
      list(
        is_drach = is_drach_site,
        type = ifelse(is_drach_site, "DRACH", "non-DRACH"),
        kmer = kmer_site,
        Gene_input = if ("Gene_input" %in% colnames(.SD)) {
          tmp <- Gene_input[!is.na(Gene_input)]
          if (length(tmp) > 0) tmp[1] else NA_character_
        } else {
          NA_character_
        },
        sample_n = if ("sample" %in% colnames(.SD)) uniqueN(sample) else NA_integer_,
        tx_hit_n = .N
      )
    },
    by = .(stage, else_group, site_id)
  ]
  
  site_dt[, type := factor(type, levels = c("DRACH", "non-DRACH"))]
  setorder(site_dt, stage, else_group, site_id)
  site_dt[]
}


# =========================================================
# 4. plotting
# =========================================================

plot_drach_count_bar <- function(count_dt, stage_i, else_group_i) {
  sub_dt <- count_dt[stage == stage_i & else_group == else_group_i]
  
  if (nrow(sub_dt) == 0L) {
    return(NULL)
  }
  
  p <- ggplot(sub_dt, aes(x = type, y = N, fill = type)) +
    geom_col(width = 0.4, color = "black") +
    geom_text(aes(label = N), vjust = -0.4, size = 5) +
    scale_fill_manual(values = c("DRACH" = "#fc8d62", "non-DRACH" = "#66c2a5")) +
    theme_classic(base_size = 16) +
    labs(
      title = paste0(stage_i, " - ", else_group_i, " - DRACH vs non-DRACH"),
      x = NULL,
      y = "Count"
    ) +
    coord_cartesian(ylim = c(0, max(sub_dt$N, na.rm = TRUE) * 1.12)) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
    )
  
  p
}

plot_drach_top10_bar <- function(top10_dt, stage_i, else_group_i) {
  sub_dt <- top10_dt[stage == stage_i & else_group == else_group_i]
  
  if (nrow(sub_dt) == 0L) {
    return(NULL)
  }
  
  sub_dt <- copy(sub_dt)
  
  if (!"type" %in% colnames(sub_dt)) {
    if (!"is_drach" %in% colnames(sub_dt)) {
      stop("top10_dt 必须包含 type 或 is_drach 列")
    }
    sub_dt[, type := ifelse(is_drach, "DRACH", "non-DRACH")]
  }
  
  sub_dt[, type := factor(type, levels = c("DRACH", "non-DRACH"))]
  
  sub_dt <- sub_dt[order(type, N, kmer)]
  sub_dt[, kmer_plot := factor(kmer, levels = unique(kmer)), by = type]
  
  ymax <- max(sub_dt$N, na.rm = TRUE) * 1.12
  
  p <- ggplot(sub_dt, aes(x = kmer_plot, y = N, fill = type)) +
    geom_col(width = 0.7, color = "black") +
    geom_text(aes(label = N), hjust = -0.15, size = 4.2) +
    facet_wrap(~type, scales = "free_y", ncol = 2) +
    scale_fill_manual(values = c("DRACH" = "#fc8d62", "non-DRACH" = "#66c2a5")) +
    scale_y_continuous(limits = c(0, ymax), expand = expansion(mult = c(0, 0.02))) +
    coord_flip(clip = "off") +
    theme_classic(base_size = 16) +
    labs(
      title = paste0(stage_i, " - ", else_group_i, " - Top10 kmers"),
      x = "kmer",
      y = "Count"
    ) +
    theme(
      plot.title = element_text(hjust = 0.5),
      legend.position = "none",
      axis.text.y = element_text(angle = 0, hjust = 1, vjust = 0.5),
      strip.background = element_blank(),
      strip.text = element_text(size = 14),
      plot.margin = margin(5.5, 20, 5.5, 5.5)
    )
  
  p
}

# =========================================================
# 5. main
# =========================================================
run_16_drach_qc <- function(
    tx_annot_base = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/results/tx_annot",
    fig_base = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/figures/drach_qc",
    res_base = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/results/drach_qc",
    else_label = "ELSE",
    top_n = 10,
    stage_vec = NULL,
    write_table = TRUE
) {
  # ---------- stage list ----------
  if (is.null(stage_vec)) {
    stage_vec <- list.dirs(tx_annot_base, full.names = FALSE, recursive = FALSE)
    stage_vec <- sort(stage_vec)
  }
  
  if (length(stage_vec) == 0L) {
    stop("tx_annot_base 下未发现任何 stage 子目录: ", tx_annot_base)
  }
  
  # ---------- output dirs ----------
  fig_count_non  <- file.path(fig_base, "count_bar", "non_else")
  fig_count_else <- file.path(fig_base, "count_bar", "else_only")
  fig_top_non    <- file.path(fig_base, "top10_kmer", "non_else")
  fig_top_else   <- file.path(fig_base, "top10_kmer", "else_only")
  
  res_non  <- file.path(res_base, "non_else")
  res_else <- file.path(res_base, "else_only")
  
  for (d in c(fig_count_non, fig_count_else, fig_top_non, fig_top_else, res_non, res_else)) {
    .dir_create(d)
  }
  
  # ---------- read all stages ----------
  dt_all <- rbindlist(
    lapply(stage_vec, function(st) {
      message("Reading stage: ", st)
      read_tx_annot_one_stage(tx_annot_base = tx_annot_base, stage = st)
    }),
    use.names = TRUE,
    fill = TRUE
  )
  
  if (nrow(dt_all) == 0L) {
    stop("读取后的 tx_annot 数据为空。")
  }
  
  # ---------- annotate DRACH / ELSE ----------
  dt_all <- prepare_drach_dt(dt_all, else_label = else_label)
  
  # ---------- site-level dedup ----------
  message("Deduplicating by stage + else_group + site_id ...")
  dt_site <- deduplicate_drach_by_site(dt_all)
  
  if (nrow(dt_site) == 0L) {
    stop("site-level 去重后数据为空。")
  }
  
  # ---------- summarize (site-level) ----------
  count_dt <- summarize_drach_count(dt_site)
  top10_dt <- summarize_drach_top10(dt_site, top_n = top_n)
  
  # ---------- write tables ----------
  if (write_table) {
    fwrite(
      dt_site[else_group == "non_else"],
      file.path(res_non, "drach_site_level_non_else.tsv"),
      sep = "\t"
    )
    fwrite(
      dt_site[else_group == "else_only"],
      file.path(res_else, "drach_site_level_else_only.tsv"),
      sep = "\t"
    )
    
    fwrite(
      count_dt[else_group == "non_else"],
      file.path(res_non, "drach_vs_non_drach_count_non_else.tsv"),
      sep = "\t"
    )
    fwrite(
      count_dt[else_group == "else_only"],
      file.path(res_else, "drach_vs_non_drach_count_else_only.tsv"),
      sep = "\t"
    )
    
    fwrite(
      top10_dt[else_group == "non_else"],
      file.path(res_non, "drach_top10_kmer_non_else.tsv"),
      sep = "\t"
    )
    fwrite(
      top10_dt[else_group == "else_only"],
      file.path(res_else, "drach_top10_kmer_else_only.tsv"),
      sep = "\t"
    )
  }
  
  # ---------- plotting ----------
  plot_registry <- data.table(
    stage = character(),
    else_group = character(),
    plot_type = character(),
    file = character()
  )
  
  group_vec <- c("non_else", "else_only")
  
  for (st in stage_vec) {
    for (gp in group_vec) {
      # 1) DRACH vs non-DRACH count
      p_count <- plot_drach_count_bar(count_dt, stage_i = st, else_group_i = gp)
      if (!is.null(p_count)) {
        fout <- file.path(
          if (gp == "non_else") fig_count_non else fig_count_else,
          paste0("drach_vs_non_drach_", st, "_", gp, ".pdf")
        )
        .save_pdf(p_count, fout, width = 5.5, height = 4.2)
        
        plot_registry <- rbind(
          plot_registry,
          data.table(stage = st, else_group = gp, plot_type = "count_bar", file = fout)
        )
      }
      
      # 2) DRACH top10 kmer
      p_top <- plot_drach_top10_bar(top10_dt, stage_i = st, else_group_i = gp)
      if (!is.null(p_top)) {
        fout <- file.path(
          if (gp == "non_else") fig_top_non else fig_top_else,
          paste0("drach_top10_kmer_", st, "_", gp, ".pdf")
        )
        .save_pdf(p_top, fout, width = 7.5, height = 5.0)
        
        plot_registry <- rbind(
          plot_registry,
          data.table(stage = st, else_group = gp, plot_type = "top10_kmer", file = fout)
        )
      }
    }
  }
  
  fwrite(plot_registry, file.path(res_base, "plot_registry.tsv"), sep = "\t")
  
  message("run_16_drach_qc finished.")
  
  return(list(
    dt_site = dt_site,
    count_dt = count_dt,
    top10_dt = top10_dt,
    plot_registry = plot_registry,
    figure_dirs = list(
      count_bar_non_else = fig_count_non,
      count_bar_else_only = fig_count_else,
      top10_kmer_non_else = fig_top_non,
      top10_kmer_else_only = fig_top_else
    ),
    result_dirs = list(
      non_else = res_non,
      else_only = res_else
    )
  ))
}

# =========================================================
# Example
# =========================================================
# source("/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/scripts/R/16_drach_qc.R")
#
# res_16 <- run_16_drach_qc(
#   tx_annot_base = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/results/tx_annot",
#   fig_base = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/figures/drach_qc",
#   res_base = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/results/drach_qc",
#   else_label = "ELSE",
#   top_n = 10
# )
#
# head(res_16$count_dt)
# head(res_16$top10_dt)