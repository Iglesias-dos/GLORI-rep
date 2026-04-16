# 本脚本承载内容
# 项目根目录与各子目录路径
# 必需列名定义
# 默认筛选阈值
# site_id 规则
# 输出文件命名约定
# 一些全局默认参数（缺失值、绘图尺寸、共识规则等）

# 00_config.R
# Global configuration for mouse_m6A_analysis project

options(stringsAsFactors = FALSE)
options(datatable.print.nrows = 50)
options(datatable.print.topn = 5)

# =========================================================
# 1. Project paths
# =========================================================
cfg <- list()

cfg$project_root <- "/home/yuyu/Desktop/m6A/m6A_analysis/human_m6A_analysis"

cfg$dir_metadata              <- file.path(cfg$project_root, "metadata")
cfg$dir_raw                   <- file.path(cfg$project_root, "data_raw")
cfg$dir_standardized          <- file.path(cfg$project_root, "data_standardized")
cfg$dir_standardized_single   <- file.path(cfg$dir_standardized, "single_sample")
cfg$dir_standardized_merged   <- file.path(cfg$dir_standardized, "merged")

cfg$dir_qc                    <- file.path(cfg$project_root, "qc")
cfg$dir_qc_single             <- file.path(cfg$dir_qc, "single_sample")
cfg$dir_qc_stage              <- file.path(cfg$dir_qc, "stage_level")

cfg$dir_results               <- file.path(cfg$project_root, "results")
cfg$dir_results_filtered      <- file.path(cfg$dir_results, "filtered_sites")
cfg$dir_results_stage         <- file.path(cfg$dir_results, "stage_consensus")
cfg$dir_results_cross_stage   <- file.path(cfg$dir_results, "cross_stage")
cfg$dir_results_dynamic       <- file.path(cfg$dir_results, "dynamic_sites")
cfg$dir_results_gene          <- file.path(cfg$dir_results, "gene_level")
cfg$dir_results_candidates    <- file.path(cfg$dir_results, "candidates")

cfg$dir_figures               <- file.path(cfg$project_root, "figures")
cfg$dir_figures_qc            <- file.path(cfg$dir_figures, "qc")
cfg$dir_figures_single        <- file.path(cfg$dir_figures, "single_sample")
cfg$dir_figures_stage         <- file.path(cfg$dir_figures, "stage_level")
cfg$dir_figures_cross_stage   <- file.path(cfg$dir_figures, "cross_stage")
cfg$dir_figures_gene          <- file.path(cfg$dir_figures, "gene_level")

cfg$dir_scripts               <- file.path(cfg$project_root, "scripts")
cfg$dir_scripts_r             <- file.path(cfg$dir_scripts, "R")
cfg$dir_logs                  <- file.path(cfg$project_root, "logs")
cfg$dir_logs_run              <- file.path(cfg$dir_logs, "run_history")
cfg$dir_logs_import           <- file.path(cfg$dir_logs, "sample_import_logs")

# =========================================================
# 2. Metadata files
# =========================================================
cfg$file_sample_sheet <- file.path(cfg$dir_metadata, "sample_sheet.tsv")
cfg$file_stage_order  <- file.path(cfg$dir_metadata, "stage_order.tsv")
cfg$file_readme       <- file.path(cfg$dir_metadata, "README_metadata.md")

# =========================================================
# 3. Required columns for raw input table
# =========================================================
cfg$required_cols <- c(
  "Chr", "Sites", "Strand", "Gene",
  "CR", "AGcov", "Acov", "Genecov", "Ratio", "Pvalue"
)

# =========================================================
# 4. Site ID definition
# =========================================================
cfg$site_id_fields <- c("Chr", "Sites", "Strand")
cfg$site_id_sep    <- "_"

# =========================================================
# 5. Default filter thresholds
# NOTE:
# These are project defaults for technical filtering only.
# They are adjustable and should not be treated as biological truth.
# =========================================================
cfg$filters <- list(
  min_AGcov   = 10,
  min_Acov    = 3,
  min_Genecov = 10,
  max_Pvalue  = 0.05,
  min_Ratio   = 0
)

# =========================================================
# 6. Missing value definitions
# =========================================================
cfg$na_tokens <- c("", "NA", "NaN", "NULL", "null", ".")

# =========================================================
# 7. Stage-level consensus rules
# =========================================================
cfg$consensus <- list(
  min_samples_present   = 2,
  min_fraction_present  = 0.5
)

# =========================================================
# 8. Output file naming suffixes
# =========================================================
cfg$suffix <- list(
  standardized   = ".standardized.tsv",
  qc_summary     = ".qc_summary.tsv",
  qc_metrics     = ".qc_metrics.tsv",
  filtered       = ".filtered.tsv",
  filter_summary = ".filter_summary.tsv"
)

# =========================================================
# 9. Plot defaults
# =========================================================
cfg$plot <- list(
  width  = 6,
  height = 4,
  dpi    = 300,
  base_size = 12
)

# =========================================================
# 10. Utility helpers
# =========================================================

create_project_dirs <- function(cfg) {
  dir_vec <- c(
    cfg$dir_metadata,
    cfg$dir_raw,
    cfg$dir_standardized,
    cfg$dir_standardized_single,
    cfg$dir_standardized_merged,
    cfg$dir_qc,
    cfg$dir_qc_single,
    cfg$dir_qc_stage,
    cfg$dir_results,
    cfg$dir_results_filtered,
    cfg$dir_results_stage,
    cfg$dir_results_cross_stage,
    cfg$dir_results_dynamic,
    cfg$dir_results_gene,
    cfg$dir_results_candidates,
    cfg$dir_figures,
    cfg$dir_figures_qc,
    cfg$dir_figures_single,
    cfg$dir_figures_stage,
    cfg$dir_figures_cross_stage,
    cfg$dir_figures_gene,
    cfg$dir_logs,
    cfg$dir_logs_run,
    cfg$dir_logs_import
  )
  
  for (d in dir_vec) {
    if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
  
  invisible(TRUE)
}

print_config_summary <- function(cfg) {
  cat("Project root:\n  ", cfg$project_root, "\n\n", sep = "")
  cat("Metadata:\n")
  cat("  sample_sheet:", cfg$file_sample_sheet, "\n")
  cat("  stage_order :", cfg$file_stage_order, "\n\n")
  cat("Required columns:\n  ", paste(cfg$required_cols, collapse = ", "), "\n\n", sep = "")
  cat("Default filters:\n")
  print(cfg$filters)
  cat("\nConsensus rules:\n")
  print(cfg$consensus)
  invisible(cfg)
}

# =========================================================
# 11. Stage color palette
# =========================================================
# cfg$stage_colors <- c(
#   "GV"  = "darkorange",
#   "MII" = "skyblue",
#   "L1C" = "#FFE0C0",
#   "L2C" = "#8BABD3",
#   "4C"  = "#ECE6CA",
#   "8C"  = "#ADDEAD",
#   "BL"  = "#B6EAD7",
#   "MO"  = "#8C96C6"
# )

cfg$stage_colors <- c(
  "100" = "#ECE6CA",
  "1k"  = "#ADDEAD",
  "1w"  = "#8C96C6"
)
