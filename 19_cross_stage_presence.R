# 19_cross_stage_presence.R
#
# Purpose
# -------
# Build cross-stage presence/absence framework based on stage-level consensus sites
# produced by 18_make_stage_consensus_sites.R.
#
# Main questions answered
# -----------------------
# 1. Which sites are shared across stages?
# 2. Which sites are stage-specific?
# 3. Which genes repeatedly appear across multiple stages?
# 4. How do sites / genes get retained, gained, or lost between adjacent stages?
#
# Input
# -----
# From step 18:
#   results/stage_consensus/min_reps_<N>/<stage>.consensus_sites.tsv
#
# Required columns in each consensus_sites.tsv:
#   stage, site_id
# Recommended columns:
#   Gene_input
#
# Main outputs (tables)
# ---------------------
# Under:
#   results/cross_stage_presence/min_reps_<N>/
#
# 1) site_presence_long.tsv
#    One row per stage-site combination retained after stage-level consensus.
#
# 2) site_presence_matrix.tsv
#    Binary matrix: one row per site_id, one column per stage (0/1 presence).
#
# 3) site_presence_summary.tsv
#    One row per site_id, summarizing how many stages contain this site and
#    which stages contain it.
#
# 4) stage_specific_sites.tsv
#    Subset of site_presence_summary.tsv where n_stages_present == 1.
#
# 5) gene_presence_long.tsv
#    One row per stage-gene combination derived from consensus sites.
#
# 6) gene_presence_matrix.tsv
#    Binary matrix: one row per gene, one column per stage (0/1 presence).
#
# 7) gene_presence_summary.tsv
#    One row per gene, summarizing how many stages contain this gene and
#    which stages contain it.
#
# 8) stage_specific_genes.tsv
#    Subset of gene_presence_summary.tsv where n_stages_present == 1.
#
# 9) transition_pair_summary_sites.tsv
#    For each adjacent stage pair, count shared / gained / lost sites.
#
# 10) transition_pair_summary_genes.tsv
#     For each adjacent stage pair, count shared / gained / lost genes.
#
# Main outputs (figures)
# ----------------------
# Under:
#   figures/cross_stage_presence/min_reps_<N>/
#
# 1) upset/site_upset.pdf
#    UpSet plot for site presence across stages.
#
# 2) upset/gene_upset.pdf
#    UpSet plot for gene presence across stages.
#
# 3) transitions/site_gain_loss_mirror_bar.pdf
#    Mirror barplot for site gained/lost counts across adjacent stage pairs.
#
# 4) transitions/gene_gain_loss_mirror_bar.pdf
#    Mirror barplot for gene gained/lost counts across adjacent stage pairs.
#
# Notes
# -----
# 1. This script uses stage-level retained consensus sites, not raw sites.
# 2. "shared" and "specific" are based on stage presence/absence only.
# 3. UpSet plotting requires package ComplexUpset.
#    If unavailable, the tabular outputs are still generated, but UpSet plotting
#    will stop with a clear message unless the package is installed.
# 4. Gain/loss plots are shown as mirror barplots:
#      gained = positive
#      lost   = negative
#
# Recommended workflow
# --------------------
# Run step 18 first, then run:
#   run_19_cross_stage_presence(min_reps = 2L)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

source("/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/scripts/R/00_config.R")
source("/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/scripts/R/01_utils_io.R")

# =========================================================
# 0. colors and dirs
# =========================================================
if (is.null(cfg$presence_colors)) {
  cfg$presence_colors <- c(
    gained = "#B5544F",  # brick red
    lost   = "#AFC6D9"   # low-saturation light blue
  )
}

get_19_result_dir <- function(min_reps) {
  outdir <- file.path(cfg$project_root, "results", "cross_stage_presence", paste0("min_reps_", min_reps))
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  outdir
}

get_19_figure_dirs <- function(min_reps) {
  base_dir <- file.path(cfg$dir_figures, "cross_stage_presence", paste0("min_reps_", min_reps))
  dir_upset <- file.path(base_dir, "upset")
  dir_trans <- file.path(base_dir, "transitions")
  
  for (d in c(base_dir, dir_upset, dir_trans)) {
    if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
  
  list(
    base = base_dir,
    upset = dir_upset,
    transitions = dir_trans
  )
}

.save_pdf <- function(p, filename, width = 8, height = 5) {
  ggplot2::ggsave(
    filename = filename,
    plot = p,
    device = "pdf",
    width = width,
    height = height,
    units = "in"
  )
  invisible(filename)
}

# =========================================================
# 1. read consensus sites from step 18
# =========================================================
get_18_consensus_site_file <- function(stage, min_reps) {
  file.path(cfg$dir_results_stage, paste0("min_reps_", min_reps), paste0(stage, ".consensus_sites.tsv"))
}

read_consensus_sites_one_stage <- function(stage, min_reps = 2L) {
  f <- get_18_consensus_site_file(stage, min_reps)
  if (!file.exists(f)) {
    stop("Consensus site file not found: ", f)
  }
  dt <- fread(f, sep = "\t", na.strings = cfg$na_tokens)
  
  required_cols <- c("stage", "site_id")
  miss <- setdiff(required_cols, names(dt))
  if (length(miss) > 0) {
    stop("Consensus site file missing required columns: ",
         paste(miss, collapse = ", "), " | file: ", f)
  }
  
  if (!"Gene_input" %in% names(dt)) {
    dt[, Gene_input := NA_character_]
  }
  
  dt <- unique(dt[, .(stage, site_id, Gene_input)])
  setorder(dt, stage, site_id)
  return(dt)
}

read_consensus_sites_all_stages <- function(stages = NULL, min_reps = 2L) {
  if (is.null(stages)) {
    stages <- cfg$stage_levels
  }
  
  files <- file.path(cfg$dir_results_stage, paste0("min_reps_", min_reps), paste0(stages, ".consensus_sites.tsv"))
  keep <- file.exists(files)
  if (!any(keep)) {
    stop("No consensus site files found under min_reps_", min_reps)
  }
  stages <- stages[keep]
  
  dt_list <- lapply(stages, function(stg) read_consensus_sites_one_stage(stg, min_reps = min_reps))
  dt_long <- rbindlist(dt_list, use.names = TRUE, fill = TRUE)
  dt_long <- unique(dt_long)
  
  if (!is.null(cfg$stage_levels)) {
    dt_long[, stage := factor(stage, levels = cfg$stage_levels)]
    setorder(dt_long, stage, site_id)
    dt_long[, stage := as.character(stage)]
  }
  return(dt_long)
}

# =========================================================
# 2. build site presence matrix and summary
# =========================================================
build_site_presence_matrix <- function(dt_long, stages = NULL) {
  stopifnot(is.data.table(dt_long))
  
  if (is.null(stages)) {
    stages <- if (!is.null(cfg$stage_levels)) cfg$stage_levels else sort(unique(dt_long$stage))
  }
  
  dt_bin <- unique(dt_long[, .(site_id, stage)])
  dt_bin[, present := 1L]
  
  dt_mat <- dcast(
    dt_bin,
    site_id ~ stage,
    value.var = "present",
    fill = 0
  )
  
  # add missing stage columns if absent
  missing_stage_cols <- setdiff(stages, names(dt_mat))
  for (cc in missing_stage_cols) {
    dt_mat[, (cc) := 0L]
  }
  
  keep_order <- c("site_id", stages[stages %in% names(dt_mat)], setdiff(names(dt_mat), c("site_id", stages)))
  setcolorder(dt_mat, keep_order)
  
  # attach one representative gene
  gene_map <- dt_long[
    !is.na(Gene_input) & Gene_input != "",
    .(Gene_input = Gene_input[1]),
    by = site_id
  ]
  
  dt_mat <- merge(dt_mat, gene_map, by = "site_id", all.x = TRUE, sort = FALSE)
  setcolorder(dt_mat, c("site_id", "Gene_input", setdiff(names(dt_mat), c("site_id", "Gene_input"))))
  
  return(dt_mat)
}

summarize_site_presence <- function(dt_mat, stages = NULL) {
  stopifnot(is.data.table(dt_mat))
  
  if (is.null(stages)) {
    stages <- setdiff(names(dt_mat), c("site_id", "Gene_input"))
  }
  
  dt_sum <- copy(dt_mat)
  
  dt_sum[, n_stages_present := rowSums(.SD, na.rm = TRUE), .SDcols = stages]
  
  dt_sum[, stages_present := apply(.SD, 1, function(x) {
    present_stages <- stages[as.logical(x)]
    if (length(present_stages) == 0) NA_character_ else paste(present_stages, collapse = ";")
  }), .SDcols = stages]
  
  dt_sum[, is_stage_specific := n_stages_present == 1L]
  dt_sum[, specific_stage := ifelse(is_stage_specific, sub(";.*$", "", stages_present), NA_character_)]
  
  return(dt_sum)
}

# =========================================================
# 3. build gene presence matrix and summary
# =========================================================
build_gene_presence_long <- function(dt_long) {
  dt_gene <- unique(
    dt_long[!is.na(Gene_input) & Gene_input != "", .(stage, Gene_input)]
  )
  setnames(dt_gene, "Gene_input", "gene")
  setorder(dt_gene, stage, gene)
  dt_gene
}

build_gene_presence_matrix <- function(dt_gene_long, stages = NULL) {
  stopifnot(is.data.table(dt_gene_long))
  
  if (is.null(stages)) {
    stages <- if (!is.null(cfg$stage_levels)) cfg$stage_levels else sort(unique(dt_gene_long$stage))
  }
  
  dt_bin <- unique(dt_gene_long[, .(gene, stage)])
  dt_bin[, present := 1L]
  
  dt_mat <- dcast(
    dt_bin,
    gene ~ stage,
    value.var = "present",
    fill = 0
  )
  
  missing_stage_cols <- setdiff(stages, names(dt_mat))
  for (cc in missing_stage_cols) {
    dt_mat[, (cc) := 0L]
  }
  
  keep_order <- c("gene", stages[stages %in% names(dt_mat)], setdiff(names(dt_mat), c("gene", stages)))
  setcolorder(dt_mat, keep_order)
  
  return(dt_mat)
}

summarize_gene_presence <- function(dt_mat, stages = NULL) {
  stopifnot(is.data.table(dt_mat))
  
  if (is.null(stages)) {
    stages <- setdiff(names(dt_mat), "gene")
  }
  
  dt_sum <- copy(dt_mat)
  dt_sum[, n_stages_present := rowSums(.SD, na.rm = TRUE), .SDcols = stages]
  
  dt_sum[, stages_present := apply(.SD, 1, function(x) {
    present_stages <- stages[as.logical(x)]
    if (length(present_stages) == 0) NA_character_ else paste(present_stages, collapse = ";")
  }), .SDcols = stages]
  
  dt_sum[, is_stage_specific := n_stages_present == 1L]
  dt_sum[, specific_stage := ifelse(is_stage_specific, sub(";.*$", "", stages_present), NA_character_)]
  
  return(dt_sum)
}

# =========================================================
# 4. adjacent stage transitions
# =========================================================
# summarize_pair_transitions <- function(dt_mat, entity_col, stages = NULL) {
#   stopifnot(is.data.table(dt_mat))
#   stopifnot(entity_col %in% names(dt_mat))
#   
#   if (is.null(stages)) {
#     stages <- setdiff(names(dt_mat), entity_col)
#     stages <- stages[stages %in% cfg$stage_levels]
#   }
#   
#   if (length(stages) < 2) {
#     stop("Need at least two stages to summarize transitions.")
#   }
#   
#   out <- vector("list", length(stages) - 1L)
#   
#   for (i in seq_len(length(stages) - 1L)) {
#     s1 <- stages[i]
#     s2 <- stages[i + 1L]
#     
#     x1 <- dt_mat[[s1]]
#     x2 <- dt_mat[[s2]]
#     
#     shared <- sum(x1 == 1L & x2 == 1L, na.rm = TRUE)
#     lost   <- sum(x1 == 1L & x2 == 0L, na.rm = TRUE)
#     gained <- sum(x1 == 0L & x2 == 1L, na.rm = TRUE)
#     
#     out[[i]] <- data.table(
#       stage_from = s1,
#       stage_to = s2,
#       stage_pair = paste0(s1, "->", s2),
#       n_shared = shared,
#       n_lost = lost,
#       n_gained = gained
#     )
#   }
#   
#   rbindlist(out, use.names = TRUE, fill = TRUE)
# }

summarize_pair_transitions <- function(dt_mat, entity_col, stages = NULL) {
  stopifnot(is.data.table(dt_mat))
  stopifnot(entity_col %in% names(dt_mat))
  
  if (is.null(stages) || length(stages) == 0) {
    stages <- setdiff(names(dt_mat), entity_col)
  }
  
  # 强制按 cfg$stage_levels 排序，而不是按字符顺序
  if (!is.null(cfg$stage_levels)) {
    stages <- cfg$stage_levels[cfg$stage_levels %in% stages]
  }
  
  if (length(stages) < 2) {
    stop("Need at least two stages to summarize transitions.")
  }
  
  out <- vector("list", length(stages) - 1L)
  
  for (i in seq_len(length(stages) - 1L)) {
    s1 <- stages[i]
    s2 <- stages[i + 1L]
    
    x1 <- dt_mat[[s1]]
    x2 <- dt_mat[[s2]]
    
    shared <- sum(x1 == 1L & x2 == 1L, na.rm = TRUE)
    lost   <- sum(x1 == 1L & x2 == 0L, na.rm = TRUE)
    gained <- sum(x1 == 0L & x2 == 1L, na.rm = TRUE)
    
    out[[i]] <- data.table(
      stage_from = s1,
      stage_to = s2,
      stage_pair = paste0(s1, "->", s2),
      n_shared = shared,
      n_lost = lost,
      n_gained = gained
    )
  }
  
  dt_out <- rbindlist(out, use.names = TRUE, fill = TRUE)
  
  # 再次按 stage_from 的顺序固定
  if (!is.null(cfg$stage_levels)) {
    dt_out[, stage_from := factor(stage_from, levels = cfg$stage_levels)]
    setorder(dt_out, stage_from)
    dt_out[, stage_from := as.character(stage_from)]
  }
  
  dt_out[, stage_pair := paste0(stage_from, "->", stage_to)]
  
  return(dt_out)
}


# =========================================================
# 5. upset plots
# =========================================================
# plot_upset_from_matrix <- function(dt_mat,
#                                    entity_col,
#                                    stages,
#                                    title_text,
#                                    out_file) {
#   if (!requireNamespace("ComplexUpset", quietly = TRUE)) {
#     stop(
#       "Package 'ComplexUpset' is required for UpSet plotting.\n",
#       "Please install it in R, e.g. install.packages('ComplexUpset')"
#     )
#   }
#   
#   plot_dt <- as.data.frame(copy(dt_mat[, c(entity_col, stages), with = FALSE]))
#   for (cc in stages) {
#     plot_dt[[cc]] <- as.logical(plot_dt[[cc]])
#   }
#   
#   p <- ComplexUpset::upset(
#     plot_dt,
#     intersect = stages,
#     name = "Stages",
#     width_ratio = 0.25,
#     min_size = 1
#   ) +
#     ggplot2::labs(title = title_text) +
#     ggplot2::theme_bw(base_size = 11)
#   
#   .save_pdf(p, out_file, width = 10, height = 5.8)
#   invisible(out_file)
# }
plot_upset_from_matrix <- function(dt_mat,
                                   entity_col,
                                   stages,
                                   title_text,
                                   out_file) {
  if (!requireNamespace("ComplexUpset", quietly = TRUE)) {
    stop(
      "Package 'ComplexUpset' is required for UpSet plotting.\n",
      "Please install it in R, e.g. install.packages('ComplexUpset')"
    )
  }
  
  stopifnot(is.data.table(dt_mat))
  stopifnot(entity_col %in% names(dt_mat))
  
  # 只保留存在于矩阵中的时期列，并严格按传入顺序排列
  stages <- stages[stages %in% names(dt_mat)]
  if (length(stages) == 0) {
    stop("No valid stage columns found in dt_mat.")
  }
  
  plot_dt <- as.data.frame(copy(dt_mat[, c(entity_col, stages), with = FALSE]))
  
  # 强制转 logical，保持列顺序就是时期顺序
  for (cc in stages) {
    plot_dt[[cc]] <- as.logical(plot_dt[[cc]])
  }
  
  p <- ComplexUpset::upset(
    plot_dt,
    intersect = stages,
    name = "Stages",
    width_ratio = 0.25,
    min_size = 1,
    sort_sets = FALSE
  ) +
    ggplot2::labs(title = title_text) +
    ggplot2::theme_bw(base_size = 11)
  
  .save_pdf(p, out_file, width = 20, height = 12)
  invisible(out_file)
}
# =========================================================
# 6. mirror gain/loss plots
# =========================================================


prepare_transition_plot_dt <- function(dt_transition) {
  stopifnot(is.data.table(dt_transition))
  
  # 先按全局时期顺序固定 stage_pair 顺序
  if (!is.null(cfg$stage_levels)) {
    dt_transition[, stage_from := factor(stage_from, levels = cfg$stage_levels)]
    setorder(dt_transition, stage_from)
    dt_transition[, stage_from := as.character(stage_from)]
    dt_transition[, stage_pair := paste0(stage_from, "->", stage_to)]
  }
  
  stage_pair_levels <- unique(dt_transition$stage_pair)
  
  dt_plot <- rbindlist(list(
    dt_transition[, .(stage_pair, direction = "gained", value = n_gained)],
    dt_transition[, .(stage_pair, direction = "lost", value = -n_lost)]
  ), use.names = TRUE, fill = TRUE)
  
  dt_plot[, stage_pair := factor(stage_pair, levels = stage_pair_levels)]
  dt_plot[, direction := factor(direction, levels = c("gained", "lost"))]
  
  return(dt_plot)
}


plot_transition_mirror_bar <- function(dt_transition,
                                       title_text,
                                       y_lab,
                                       out_file) {
  dt_plot <- prepare_transition_plot_dt(dt_transition)
  
  p <- ggplot(dt_plot, aes(x = stage_pair, y = value, fill = direction)) +
    geom_col() +
    geom_hline(yintercept = 0, linewidth = 0.5) +
    scale_fill_manual(values = cfg$presence_colors) +
    labs(
      title = title_text,
      x = NULL,
      y = y_lab
    ) +
    theme_bw(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      plot.title = element_text(hjust = 0.5)
    )
  
  .save_pdf(p, out_file, width = 8, height = 4.8)
  invisible(out_file)
}

# =========================================================
# 7. main runner
# =========================================================
run_19_cross_stage_presence <- function(stages = NULL,
                                        min_reps = 2L,
                                        write_tables = TRUE,
                                        make_plots = TRUE) {
  if (is.null(stages)) {
    stages <- cfg$stage_levels
  }
  
  # -----------------------------
  # read long site presence input
  # -----------------------------
  site_long <- read_consensus_sites_all_stages(
    stages = stages,
    min_reps = min_reps
  )
  
  stages_present <- unique(site_long$stage)
  if (!is.null(cfg$stage_levels)) {
    stages_use <- cfg$stage_levels[cfg$stage_levels %in% stages_present]
  } else {
    stages_use <- sort(stages_present)
  }
  
  # -----------------------------
  # site-level outputs
  # -----------------------------
  site_mat <- build_site_presence_matrix(site_long, stages = stages_use)
  site_sum <- summarize_site_presence(site_mat, stages = stages_use)
  stage_specific_sites <- site_sum[is_stage_specific == TRUE]
  
  # -----------------------------
  # gene-level outputs
  # -----------------------------
  gene_long <- build_gene_presence_long(site_long)
  gene_mat <- build_gene_presence_matrix(gene_long, stages = stages_use)
  gene_sum <- summarize_gene_presence(gene_mat, stages = stages_use)
  stage_specific_genes <- gene_sum[is_stage_specific == TRUE]
  
  # -----------------------------
  # adjacent transitions
  # -----------------------------
  site_trans <- summarize_pair_transitions(
    dt_mat = site_mat[, c("site_id", stages_use), with = FALSE],
    entity_col = "site_id",
    stages = stages_use
  )
  
  gene_trans <- summarize_pair_transitions(
    dt_mat = gene_mat[, c("gene", stages_use), with = FALSE],
    entity_col = "gene",
    stages = stages_use
  )
  
  # -----------------------------
  # write tables
  # -----------------------------
  result_dir <- get_19_result_dir(min_reps)
  
  if (isTRUE(write_tables)) {
    write_dt(site_long, file.path(result_dir, "site_presence_long.tsv"), sep = "\t")
    write_dt(site_mat, file.path(result_dir, "site_presence_matrix.tsv"), sep = "\t")
    write_dt(site_sum, file.path(result_dir, "site_presence_summary.tsv"), sep = "\t")
    write_dt(stage_specific_sites, file.path(result_dir, "stage_specific_sites.tsv"), sep = "\t")
    
    write_dt(gene_long, file.path(result_dir, "gene_presence_long.tsv"), sep = "\t")
    write_dt(gene_mat, file.path(result_dir, "gene_presence_matrix.tsv"), sep = "\t")
    write_dt(gene_sum, file.path(result_dir, "gene_presence_summary.tsv"), sep = "\t")
    write_dt(stage_specific_genes, file.path(result_dir, "stage_specific_genes.tsv"), sep = "\t")
    
    write_dt(site_trans, file.path(result_dir, "transition_pair_summary_sites.tsv"), sep = "\t")
    write_dt(gene_trans, file.path(result_dir, "transition_pair_summary_genes.tsv"), sep = "\t")
  }
  
  # -----------------------------
  # plots
  # -----------------------------
  if (isTRUE(make_plots)) {
    fig_dirs <- get_19_figure_dirs(min_reps)
    
    plot_upset_from_matrix(
      dt_mat = site_mat[, c("site_id", stages_use), with = FALSE],
      entity_col = "site_id",
      stages = stages_use,
      title_text = paste0("Site presence across stages (min_reps = ", min_reps, ")"),
      out_file = file.path(fig_dirs$upset, "site_upset.pdf")
    )
    
    plot_upset_from_matrix(
      dt_mat = gene_mat[, c("gene", stages_use), with = FALSE],
      entity_col = "gene",
      stages = stages_use,
      title_text = paste0("Gene presence across stages (min_reps = ", min_reps, ")"),
      out_file = file.path(fig_dirs$upset, "gene_upset.pdf")
    )
    
    plot_transition_mirror_bar(
      dt_transition = site_trans,
      title_text = paste0("Site gained/lost across adjacent stages (min_reps = ", min_reps, ")"),
      y_lab = "Count (gained positive, lost negative)",
      out_file = file.path(fig_dirs$transitions, "site_gain_loss_mirror_bar.pdf")
    )
    
    plot_transition_mirror_bar(
      dt_transition = gene_trans,
      title_text = paste0("Gene gained/lost across adjacent stages (min_reps = ", min_reps, ")"),
      y_lab = "Count (gained positive, lost negative)",
      out_file = file.path(fig_dirs$transitions, "gene_gain_loss_mirror_bar.pdf")
    )
  }
  
  invisible(list(
    site_long = site_long,
    site_matrix = site_mat,
    site_summary = site_sum,
    stage_specific_sites = stage_specific_sites,
    gene_long = gene_long,
    gene_matrix = gene_mat,
    gene_summary = gene_sum,
    stage_specific_genes = stage_specific_genes,
    site_transition = site_trans,
    gene_transition = gene_trans
  ))
}