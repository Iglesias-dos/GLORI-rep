# # 11b_stage_qc_barplot.R
# # For each stage, make 3 barplots:
# # 1) sample n_unique_site_id + common site_id count
# # 2) sample n_unique_gene + common gene count
# # 3) sample Ratio_median
# #
# # Output:
# #   figures/qc/sites_num/
# #   figures/qc/genes_num/
# #   figures/qc/ratio_median/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})


# =========================================================
# 1. read QC summary
# =========================================================
read_qc_summary <- function() {
  f <- file.path(cfg$dir_qc_single, "single_sample_qc_summary.tsv")
  if (!file.exists(f)) {
    stop("QC summary file not found: ", f)
  }
  fread(f, sep = "\t", na.strings = cfg$na_tokens)
}

# =========================================================
# 2. read one standardized sample
# =========================================================
read_one_standardized_sample <- function(sample_id) {
  f <- file.path(cfg$dir_standardized_single, paste0(sample_id, cfg$suffix$standardized))
  if (!file.exists(f)) {
    stop("Standardized file not found: ", f)
  }
  fread(f, sep = "\t", na.strings = cfg$na_tokens)
}

# =========================================================
# 3. output dirs
# =========================================================
get_stage_qc_plot_dirs <- function() {
  dir_sites <- file.path(cfg$dir_figures, "qc", "sites_num")
  dir_genes <- file.path(cfg$dir_figures, "qc", "genes_num")
  dir_ratio <- file.path(cfg$dir_figures, "qc", "ratio_median")
  
  for (d in c(dir_sites, dir_genes, dir_ratio)) {
    if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
  
  list(
    sites = dir_sites,
    genes = dir_genes,
    ratio = dir_ratio
  )
}

# =========================================================
# 4. save helper
# =========================================================
.save_pdf <- function(p, filename, width = 6, height = 4.5) {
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
# 5. compute strict intersection counts within one stage
# =========================================================
compute_stage_common_counts <- function(stage_name, sample_ids) {
  if (length(sample_ids) == 0) {
    return(list(
      n_common_site_id = NA_integer_,
      n_common_gene = NA_integer_
    ))
  }
  
  dt_list <- lapply(sample_ids, read_one_standardized_sample)
  
  site_sets <- lapply(dt_list, function(dt) unique(dt$site_id[!is.na(dt$site_id) & dt$site_id != ""]))
  gene_sets <- lapply(dt_list, function(dt) unique(dt$Gene[!is.na(dt$Gene) & dt$Gene != ""]))
  
  common_sites <- Reduce(intersect, site_sets)
  common_genes <- Reduce(intersect, gene_sets)
  
  list(
    n_common_site_id = length(common_sites),
    n_common_gene = length(common_genes)
  )
}

# =========================================================
# 6. generic barplot with manual colors
# =========================================================

plot_one_bar <- function(dt_plot, x_col, y_col, fill_col,
                         title_text, y_lab, fill_values) {
  
  y_max <- max(dt_plot[[y_col]], na.rm = TRUE) * 1.2
  
  ggplot(
    dt_plot,
    aes(
      x = .data[[x_col]],
      y = .data[[y_col]],
      fill = .data[[fill_col]]
    )
  ) +
    geom_col(color = "black", width = 0.7) +
    geom_text(
      aes(label = .data[[y_col]]),
      vjust = -0.3,
      size = 4
    ) +
    scale_fill_manual(values = fill_values, drop = FALSE) +
    scale_y_continuous(limits = c(0, y_max)) +
    labs(
      title = title_text,
      x = NULL,
      y = y_lab
    ) +
    theme_bw(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      plot.title = element_text(hjust = 0.5),
      legend.position = "none"
    )
}

# =========================================================
# 7. build per-stage plotting tables
# =========================================================
build_stage_plot_tables <- function(stage_dt) {
  stg <- unique(stage_dt$stage)
  if (length(stg) != 1) stop("stage_dt must contain exactly one stage")
  
  common_res <- compute_stage_common_counts(
    stage_name = stg,
    sample_ids = stage_dt$sample_id
  )
  
  # sites plot table: sample bars + one Common bar
  dt_sites <- copy(stage_dt[, .(label = sample_id, value = n_unique_site_id)])
  dt_sites[, stage := stg]
  dt_sites[, fill_key := stg]
  
  dt_sites <- rbind(
    dt_sites,
    data.table(
      label = "Common",
      value = common_res$n_common_site_id,
      stage = stg,
      fill_key = "Common"
    ),
    fill = TRUE
  )
  
  # genes plot table: sample bars + one Common bar
  dt_genes <- copy(stage_dt[, .(label = sample_id, value = n_unique_gene)])
  dt_genes[, stage := stg]
  dt_genes[, fill_key := stg]
  
  dt_genes <- rbind(
    dt_genes,
    data.table(
      label = "Common",
      value = common_res$n_common_gene,
      stage = stg,
      fill_key = "Common"
    ),
    fill = TRUE
  )
  
  # ratio plot table: sample bars only
  dt_ratio <- copy(stage_dt[, .(label = sample_id, value = Ratio_median)])
  dt_ratio[, stage := stg]
  dt_ratio[, fill_key := stg]
  
  list(
    sites = dt_sites,
    genes = dt_genes,
    ratio = dt_ratio,
    common = data.table(
      stage = stg,
      n_samples = nrow(stage_dt),
      n_common_site_id = common_res$n_common_site_id,
      n_common_gene = common_res$n_common_gene
    )
  )
}

# =========================================================
# 8. main function
# =========================================================
plot_stage_qc_bars <- function(qc_summary_dt = NULL, write_common_table = TRUE) {
  if (is.null(qc_summary_dt)) {
    qc_summary_dt <- read_qc_summary()
  }
  
  required_cols <- c(
    "sample_id", "stage", "stage_order",
    "n_unique_site_id", "n_unique_gene", "Ratio_median"
  )
  miss <- setdiff(required_cols, names(qc_summary_dt))
  if (length(miss) > 0) {
    stop("QC summary missing required columns: ", paste(miss, collapse = ", "))
  }
  
  if ("stage" %in% names(qc_summary_dt) && !is.null(cfg$stage_levels)) {
    qc_summary_dt[, stage := factor(stage, levels = cfg$stage_levels)]
  }
  
  out_dirs <- get_stage_qc_plot_dirs()
  stage_levels <- unique(as.character(qc_summary_dt[order(stage_order)]$stage))
  
  fill_values <- c(cfg$stage_colors, cfg$extra_colors)
  
  common_list <- vector("list", length(stage_levels))
  
  for (i in seq_along(stage_levels)) {
    stg <- stage_levels[i]
    stage_dt <- qc_summary_dt[as.character(stage) == stg][order(sample_id)]
    
    plot_tbls <- build_stage_plot_tables(stage_dt)
    
    p_sites <- plot_one_bar(
      dt_plot = plot_tbls$sites,
      x_col = "label",
      y_col = "value",
      fill_col = "fill_key",
      title_text = paste0(stg, " | n_unique_site_id + common"),
      y_lab = "Unique site_id count",
      fill_values = fill_values
    )
    
    p_genes <- plot_one_bar(
      dt_plot = plot_tbls$genes,
      x_col = "label",
      y_col = "value",
      fill_col = "fill_key",
      title_text = paste0(stg, " | n_unique_gene + common"),
      y_lab = "Unique gene count",
      fill_values = fill_values
    )
    
    p_ratio <- plot_one_bar(
      dt_plot = plot_tbls$ratio,
      x_col = "label",
      y_col = "value",
      fill_col = "fill_key",
      title_text = paste0(stg, " | Ratio_median"),
      y_lab = "Median Ratio",
      fill_values = fill_values
    )
    
    .save_pdf(
      p_sites,
      file.path(out_dirs$sites, paste0(stg, ".sites_num.pdf"))
    )
    
    .save_pdf(
      p_genes,
      file.path(out_dirs$genes, paste0(stg, ".genes_num.pdf"))
    )
    
    .save_pdf(
      p_ratio,
      file.path(out_dirs$ratio, paste0(stg, ".ratio_median.pdf"))
    )
    
    common_list[[i]] <- plot_tbls$common
  }
  
  common_dt <- rbindlist(common_list, use.names = TRUE, fill = TRUE)
  
  if (isTRUE(write_common_table)) {
    out_file <- file.path(cfg$dir_results_stage, "stage_common_counts.tsv")
    write_dt(common_dt, out_file, sep = "\t")
    message("Stage common counts written: ", out_file)
  }
  
  invisible(common_dt)
}