# 17_region_qc.R
# ---------------------------------------------------------
# Stage-level region QC
# Input:
#   results/tx_annot/<stage>/tx_annot_long.tsv.gz (or .tsv)
#
# Output:
#   figures/region_qc/<mode>/<gene_set_name>/*.pdf
#
# Design:
#   - reusable core functions
#   - main wrapper loops over stages
#   - supports union/common pooling
#   - supports optional gene_list filtering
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

sanitize_name <- function(x) {
  x <- gsub("[^A-Za-z0-9_\\-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  ifelse(nchar(x) == 0, "unnamed", x)
}

# =========================================================
# 1. read one stage tx_annot_long
# =========================================================
read_tx_annot_one_stage <- function(tx_annot_base, stage) {
  f_gz <- file.path(tx_annot_base, stage, "tx_annot_long.tsv.gz")
  f_txt <- file.path(tx_annot_base, stage, "tx_annot_long.tsv")
  
  f <- if (file.exists(f_gz)) f_gz else f_txt
  if (!file.exists(f)) {
    stop("tx_annot_long not found for stage: ", stage, "\nChecked:\n", f_gz, "\n", f_txt)
  }
  
  dt <- fread(f)
  dt[, stage := as.character(stage)]
  dt[]
}

# =========================================================
# 2. stage pooled site table
#
# mode:
#   union  -> site appears in >=1 sample
#   common -> site appears in all samples
#
# site-level representative row rule:
#   prefer non-NA region, then higher support, then higher m6A_lvl,
#   then AGcov, then Acov
# =========================================================
pool_stage_sites_for_region <- function(
    dt_stage,
    mode = c("union", "common")
) {
  mode <- match.arg(mode)
  dt <- copy(as.data.table(dt_stage))
  
  required_cols <- c(
    "stage", "sample", "site_id", "m6A_lvl",
    "region", "ensembl_gene_id", "gene_txmodel"
  )
  miss <- setdiff(required_cols, colnames(dt))
  if (length(miss) > 0) {
    stop("dt_stage 缺少必要列: ", paste(miss, collapse = ", "))
  }
  
  # sample support by site
  site_support <- dt[
    ,
    .(sample_n = uniqueN(sample)),
    by = .(stage, site_id)
  ]
  
  n_sample_stage <- uniqueN(dt$sample)
  
  if (mode == "union") {
    keep_site <- site_support
  } else {
    keep_site <- site_support[sample_n == n_sample_stage]
  }
  
  dt <- merge(
    dt,
    keep_site,
    by = c("stage", "site_id"),
    all = FALSE
  )
  
  if (nrow(dt) == 0L) {
    return(data.table())
  }
  
  # 预先构造排序辅助列，避免 fifelse 长度冲突
  dt[, region_non_na_rank := as.integer(!is.na(region))]
  dt[, m6A_lvl_rank := fifelse(is.na(m6A_lvl), -Inf, m6A_lvl)]
  
  if ("AGcov" %in% colnames(dt)) {
    dt[, AGcov_rank := fifelse(is.na(AGcov), -Inf, AGcov)]
  } else {
    dt[, AGcov_rank := -Inf]
  }
  
  if ("Acov" %in% colnames(dt)) {
    dt[, Acov_rank := fifelse(is.na(Acov), -Inf, Acov)]
  } else {
    dt[, Acov_rank := -Inf]
  }
  
  # choose one representative annotation row per site
  dt_rep <- dt[
    order(
      -region_non_na_rank,
      -sample_n,
      -m6A_lvl_rank,
      -AGcov_rank,
      -Acov_rank
    )
  ][
    ,
    .SD[1],
    by = .(stage, site_id)
  ]
  
  dt_rep[, pool_mode := mode]
  
  # 清理辅助列
  dt_rep[, c("region_non_na_rank", "m6A_lvl_rank", "AGcov_rank", "Acov_rank") := NULL]
  
  dt_rep[]
}

# =========================================================
# 3. build gene-level region table from pooled stage table
#
# If gene_list is NULL, use all genes.
# If gene_list is provided, subset to those genes.
# =========================================================
make_stage_region_table <- function(
    dt_pooled,
    gene_list = NULL,
    thr = 0.1,
    gene_col = c("gene_txmodel", "Gene_input")
) {
  gene_col <- match.arg(gene_col)
  dt <- copy(as.data.table(dt_pooled))
  
  required_cols <- c("site_id", "m6A_lvl", "region", "ensembl_gene_id", gene_col)
  miss <- setdiff(required_cols, colnames(dt))
  if (length(miss) > 0) {
    stop("dt_pooled 缺少必要列: ", paste(miss, collapse = ", "))
  }
  
  dt <- dt[!is.na(m6A_lvl) & m6A_lvl > thr]
  dt <- dt[region %in% c("utr5", "cds", "utr3")]
  
  if (!is.null(gene_list)) {
    gene_list <- unique(as.character(gene_list))
    dt <- dt[get(gene_col) %in% gene_list]
  }
  
  if (nrow(dt) == 0L) {
    return(data.table())
  }
  
  dt[, gene_use := get(gene_col)]
  
  # one site one chosen region row already after pooling;
  # still keep explicit unique just in case
  dt <- unique(
    dt[, .(site_id, ensembl_gene_id, gene_use, region)],
    by = c("site_id", "ensembl_gene_id", "gene_use", "region")
  )
  
  region_dt <- dt[
    ,
    .(N_site = .N),
    by = .(ensembl_gene_id, gene_use, region)
  ]
  
  region_dt[, region := factor(region, levels = c("utr5", "cds", "utr3"))]
  
  region_wide <- dcast(
    region_dt,
    ensembl_gene_id + gene_use ~ region,
    value.var = "N_site",
    fun.aggregate = sum,
    fill = 0
  )
  
  for (nm in c("utr5", "cds", "utr3")) {
    if (!nm %in% colnames(region_wide)) {
      region_wide[, (nm) := 0L]
    }
  }
  
  setnames(region_wide, "gene_use", "gene")
  
  region_wide[
    ,
    m6A_region := fifelse(
      utr5 + cds + utr3 == 0,
      "none",
      paste0(
        ifelse(utr5 > 0, "utr5", ""),
        ifelse(cds  > 0, "cds",  ""),
        ifelse(utr3 > 0, "utr3", "")
      )
    )
  ]
  
  region_wide[
    ,
    m6A_region := factor(
      m6A_region,
      levels = c(
        "none",
        "utr5", "cds", "utr3",
        "utr5cds", "cdsutr3", "utr5utr3",
        "utr5cdsutr3"
      )
    )
  ]
  
  region_wide[]
}

# =========================================================
# 4. summarize region distribution for one stage
#
# output:
#   m6A_region, N, fraction
# =========================================================
summarize_stage_region_distribution <- function(
    region_wide_dt,
    include_none = FALSE
) {
  dt <- copy(as.data.table(region_wide_dt))
  
  if (nrow(dt) == 0L) {
    return(data.table())
  }
  
  if (!include_none) {
    dt <- dt[m6A_region != "none"]
  }
  
  if (nrow(dt) == 0L) {
    return(data.table())
  }
  
  out <- dt[
    ,
    .(N = .N),
    by = m6A_region
  ]
  
  out[, fraction := N / sum(N)]
  out[]
}

# =========================================================
# 5. plot one stage region distribution
# =========================================================
plot_stage_region_distribution <- function(
    region_summary_dt,
    stage,
    mode,
    gene_set_name = "all_genes",
    plot_mode = c("fraction", "count")
) {
  plot_mode <- match.arg(plot_mode)
  dt <- copy(as.data.table(region_summary_dt))
  
  if (nrow(dt) == 0L) {
    return(NULL)
  }
  
  y_col <- if (plot_mode == "fraction") "fraction" else "N"
  y_lab <- if (plot_mode == "fraction") "Fraction" else "Gene count"
  
  pal_region <- c(
    "utr5" = "#F0B400",
    "cds" = "#3BA44D",
    "utr3" = "#A23B72",
    "utr5cds" = "#7FB069",
    "cdsutr3" = "#5E81AC",
    "utr5utr3" = "#D08770",
    "utr5cdsutr3" = "#8FBCBB",
    "none" = "grey80"
  )
  
  dt[, m6A_region := factor(
    m6A_region,
    levels = c("utr5", "cds", "utr3", "utr5cds", "cdsutr3", "utr5utr3", "utr5cdsutr3", "none")
  )]
  
  p <- ggplot(dt, aes(x = m6A_region, y = .data[[y_col]], fill = m6A_region)) +
    geom_col(width = 0.7, color = "black") +
    scale_fill_manual(values = pal_region, drop = FALSE) +
    theme_classic(base_size = 16) +
    labs(
      title = paste0(stage, " - ", mode, " - ", gene_set_name),
      x = NULL,
      y = y_lab,
      fill = "m6A region"
    ) +
    theme(
      plot.title = element_text(hjust = 0.5),
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
    )
  
  if (plot_mode == "fraction") {
    p <- p + scale_y_continuous(limits = c(0, 1))
  }
  
  p
}

# =========================================================
# 6. normalized metagene coordinate for one stage
# =========================================================

make_metagene_coord_dt <- function(
    dt_pooled,
    gene_list = NULL,
    gene_col = c("gene_txmodel", "Gene_input"),
    thr = 0.1
) {
  gene_col <- match.arg(gene_col)
  dt <- copy(as.data.table(dt_pooled))
  
  required_cols <- c(
    "site_id", "m6A_lvl", "region",
    "tx_pos", "utr5_len", "cds_len", "utr3_len"
  )
  miss <- setdiff(required_cols, colnames(dt))
  if (length(miss) > 0) {
    stop("dt_pooled 缺少必要列: ", paste(miss, collapse = ", "))
  }
  
  dt <- dt[!is.na(m6A_lvl) & m6A_lvl > thr]
  dt <- dt[region %in% c("utr5", "cds", "utr3")]
  
  if (!is.null(gene_list)) {
    gene_list <- unique(as.character(gene_list))
    dt <- dt[get(gene_col) %in% gene_list]
  }
  
  if (nrow(dt) == 0L) {
    return(data.table())
  }
  
  dt[, metagene_x := NA_real_]
  
  # utr5: [0, 1)
  dt[
    region == "utr5" & !is.na(utr5_len) & utr5_len > 0,
    metagene_x := (tx_pos - 1) / utr5_len
  ]
  
  # cds: [1, 2)
  dt[
    region == "cds" & !is.na(cds_len) & cds_len > 0 & !is.na(relpos.cds),
    metagene_x := 1 + (relpos.cds - 1) / cds_len
  ]
  
  # utr3: [2, 3]
  dt[
    region == "utr3" & !is.na(utr3_len) & utr3_len > 0,
    metagene_x := 2 + ((tx_pos - (utr5_len + cds_len)) - 1) / utr3_len
  ]
  
  dt <- dt[is.finite(metagene_x)]
  dt[]
}

# =========================================================
# 7. plot normalized pic
# =========================================================

plot_metagene_normalized <- function(
    dt_meta,
    stage,
    mode,
    gene_set_name = "all_genes",
    bins = 120
) {
  dt <- copy(as.data.table(dt_meta))
  
  if (nrow(dt) == 0L) {
    return(NULL)
  }
  
  palval_m6A_region <- c(
    utr5 = "#F0B400",
    cds  = "#3BA44D",
    utr3 = "#A23B72"
  )
  
  p <- ggplot(dt, aes(x = metagene_x, fill = region)) +
    geom_histogram(bins = bins) +
    geom_vline(xintercept = c(1, 2), col = "blue", linetype = 2) +
    scale_fill_manual(
      values = palval_m6A_region,
      labels = c("utr5" = "5'UTR", "cds" = "CDS", "utr3" = "3'UTR")
    ) +
    scale_x_continuous(
      limits = c(0, 3),
      breaks = c(0.5, 1.5, 2.5),
      labels = c("5'UTR", "CDS", "3'UTR"),
      expand = expansion(mult = 0)
    ) +
    scale_y_continuous(expand = expansion(c(0, 0))) +
    labs(
      title = paste0(stage, " - ", mode, " - ", gene_set_name),
      x = NULL,
      y = expression("m"^6*"A sites [N]"),
      fill = "Transcript region"
    ) +
    theme_classic(base_size = 14) +
    theme(
      plot.title = element_text(hjust = 0.5),
      legend.position = "none",
      axis.text.x = element_text(size = 11),
      axis.ticks.x = element_blank()
    )
  
  p
}
# =========================================================
# 8. wrapper
# =========================================================

run_metagene_plot_one_stage <- function(
    dt_stage,
    stage,
    gene_list = NULL,
    gene_set_name = "all_genes",
    mode = c("union", "common"),
    thr = 0.1,
    gene_col = c("gene_txmodel", "Gene_input"),
    outfile = NULL
) {
  mode <- match.arg(mode)
  gene_col <- match.arg(gene_col)
  
  pooled_dt <- pool_stage_sites_for_region(
    dt_stage = dt_stage,
    mode = mode
  )
  
  dt_meta <- make_metagene_coord_dt(
    dt_pooled = pooled_dt,
    gene_list = gene_list,
    gene_col = gene_col,
    thr = thr
  )
  
  p <- plot_metagene_normalized(
    dt_meta = dt_meta,
    stage = stage,
    mode = mode,
    gene_set_name = gene_set_name
  )
  
  if (!is.null(outfile) && !is.null(p)) {
    .dir_create(dirname(outfile))
    .save_pdf(p, outfile, width = 6.0, height = 3.8)
  }
  
  list(
    pooled_dt = pooled_dt,
    metagene_dt = dt_meta,
    plot = p
  )
}
###################
#### main function
###################

run_17_region_qc <- function(
    tx_annot_base = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/results/tx_annot",
    fig_base = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/figures",
    stage_vec = NULL,
    mode = c("union", "common"),
    gene_lists = NULL,
    thr = 0.1,
    gene_col = c("gene_txmodel", "Gene_input"),
    include_none = FALSE,
    plot_mode = c("fraction", "count"),
    write_tables = FALSE,
    res_base = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/results/region_qc",
    make_metagene = TRUE
) {
  mode <- match.arg(mode)
  gene_col <- match.arg(gene_col)
  plot_mode <- match.arg(plot_mode)
  
  # ---------- stage list ----------
  if (is.null(stage_vec)) {
    stage_vec <- list.dirs(tx_annot_base, full.names = FALSE, recursive = FALSE)
    stage_vec <- sort(stage_vec)
  }
  
  if (length(stage_vec) == 0L) {
    stop("tx_annot_base 下未发现任何 stage 子目录: ", tx_annot_base)
  }
  
  # ---------- gene list setting ----------
  # NULL means one default group: all genes
  if (is.null(gene_lists)) {
    gene_lists <- list(all_genes = NULL)
  } else {
    if (!is.list(gene_lists)) {
      stop("gene_lists 必须是 list 或 NULL")
    }
    if (is.null(names(gene_lists)) || any(names(gene_lists) == "")) {
      stop("gene_lists 必须是带名字的 list")
    }
  }
  
  # ---------- figure dirs ----------
  fig_region_dir <- file.path(fig_base, "region_qc", mode)
  .dir_create(fig_region_dir)
  
  fig_meta_dir <- file.path(fig_base, "metagene_qc", mode)
  if (make_metagene) {
    .dir_create(fig_meta_dir)
  }
  
  # ---------- result dirs ----------
  if (write_tables) {
    res_mode_dir <- file.path(res_base, mode)
    .dir_create(res_mode_dir)
  } else {
    res_mode_dir <- file.path(res_base, mode)
  }
  
  # ---------- registry ----------
  registry <- data.table(
    stage = character(),
    mode = character(),
    gene_set_name = character(),
    region_figure_file = character(),
    metagene_figure_file = character(),
    n_gene = integer(),
    n_site = integer()
  )
  
  result_list <- list()
  
  # ---------- loop over stages ----------
  for (st in stage_vec) {
    message("Processing stage: ", st)
    
    dt_stage <- read_tx_annot_one_stage(
      tx_annot_base = tx_annot_base,
      stage = st
    )
    
    # skip empty stage
    if (nrow(dt_stage) == 0L) {
      warning("Skip empty stage: ", st)
      next
    }
    
    # ---------- loop over gene set ----------
    for (nm in names(gene_lists)) {
      gene_set_name <- sanitize_name(nm)
      gene_vec <- gene_lists[[nm]]
      
      # region figure path
      fig_region_out <- file.path(
        fig_region_dir,
        paste0("region_", st, "_", mode, "_", gene_set_name, ".pdf")
      )
      
      # run region plot
      res_region_one <- run_region_plot_one_stage(
        dt_stage = dt_stage,
        stage = st,
        gene_list = gene_vec,
        gene_set_name = nm,
        mode = mode,
        thr = thr,
        gene_col = gene_col,
        include_none = include_none,
        plot_mode = plot_mode,
        outfile = fig_region_out
      )
      
      # metagene figure path
      fig_meta_out <- NA_character_
      res_meta_one <- NULL
      
      if (make_metagene) {
        fig_meta_out <- file.path(
          fig_meta_dir,
          paste0("metagene_", st, "_", mode, "_", gene_set_name, ".pdf")
        )
        
        res_meta_one <- run_metagene_plot_one_stage(
          dt_stage = dt_stage,
          stage = st,
          gene_list = gene_vec,
          gene_set_name = nm,
          mode = mode,
          thr = thr,
          gene_col = gene_col,
          outfile = fig_meta_out
        )
      }
      
      # stats for registry
      n_gene <- if (!is.null(res_region_one$region_wide_dt) &&
                    nrow(res_region_one$region_wide_dt) > 0) {
        uniqueN(res_region_one$region_wide_dt$gene)
      } else {
        0L
      }
      
      n_site <- if (!is.null(res_region_one$pooled_dt) &&
                    nrow(res_region_one$pooled_dt) > 0) {
        uniqueN(res_region_one$pooled_dt$site_id)
      } else {
        0L
      }
      
      registry <- rbind(
        registry,
        data.table(
          stage = st,
          mode = mode,
          gene_set_name = nm,
          region_figure_file = fig_region_out,
          metagene_figure_file = fig_meta_out,
          n_gene = n_gene,
          n_site = n_site
        ),
        use.names = TRUE,
        fill = TRUE
      )
      
      # save tables if requested
      if (write_tables) {
        out_prefix <- file.path(
          res_mode_dir,
          paste0(st, "_", mode, "_", gene_set_name)
        )
        
        if (!is.null(res_region_one$pooled_dt)) {
          fwrite(
            res_region_one$pooled_dt,
            paste0(out_prefix, "_pooled_dt.tsv.gz"),
            sep = "\t"
          )
        }
        
        if (!is.null(res_region_one$region_wide_dt)) {
          fwrite(
            res_region_one$region_wide_dt,
            paste0(out_prefix, "_gene_region_wide.tsv.gz"),
            sep = "\t"
          )
        }
        
        if (!is.null(res_region_one$region_summary_dt)) {
          fwrite(
            res_region_one$region_summary_dt,
            paste0(out_prefix, "_region_summary.tsv.gz"),
            sep = "\t"
          )
        }
        
        if (make_metagene && !is.null(res_meta_one) && !is.null(res_meta_one$metagene_dt)) {
          fwrite(
            res_meta_one$metagene_dt,
            paste0(out_prefix, "_metagene_dt.tsv.gz"),
            sep = "\t"
          )
        }
      }
      
      # store in result list
      result_list[[paste(st, gene_set_name, sep = "__")]] <- list(
        region = res_region_one,
        metagene = res_meta_one
      )
    }
  }
  
  # ---------- write registry ----------
  fwrite(
    registry,
    file.path(fig_region_dir, "plot_registry.tsv"),
    sep = "\t"
  )
  
  message("run_17_region_qc finished.")
  
  invisible(list(
    registry = registry,
    result_list = result_list,
    figure_dirs = list(
      region_dir = fig_region_dir,
      metagene_dir = if (make_metagene) fig_meta_dir else NA_character_
    ),
    result_dir = if (write_tables) res_mode_dir else NA_character_
  ))
}
## 所有基因，画每个时期的 union 图
# source("/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/scripts/R/17_region_qc.R")
# 
# res_17 <- run_17_region_qc(
#   tx_annot_base = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/results/tx_annot",
#   fig_base = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/figures",
#   stage_vec = c("GV", "MII", "L1C", "L2C", "4C", "8C", "MO", "BL"),
#   mode = "union",
#   gene_lists = NULL,
#   thr = 0.1,
#   gene_col = "gene_txmodel",
#   include_none = FALSE,
#   plot_mode = "fraction",
#   write_tables = FALSE,
#   make_metagene = TRUE
# )

## 所有基因，画每个时期的 union 图
# gene_lists <- list(
#   decay_genes = c("Btg4", "Zar1", "Pabpn1l"),
#   writer_genes = c("Mettl3", "Mettl14", "Wtap")
# )
# 
# res_17 <- run_17_region_qc(
#   tx_annot_base = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/results/tx_annot",
#   fig_base = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/figures",
#   stage_vec = c("GV", "MII"),
#   mode = "common",
#   gene_lists = gene_lists,
#   thr = 0.1,
#   gene_col = "gene_txmodel",
#   include_none = FALSE,
#   plot_mode = "count",
#   write_tables = TRUE,
#   make_metagene = TRUE
# )


