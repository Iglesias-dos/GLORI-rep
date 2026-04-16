# 18_make_stage_consensus_sites.R
#
# Purpose
# -------
# Build stage-level consensus site sets for downstream dynamic analysis.
#
# Biological / analytical role
# ----------------------------
# Before comparing sites across stages, we must first define which sites are
# retained within each stage. Here, "retained" means that a site is supported
# by at least `min_reps` biological replicates within the same stage.
#
# This script therefore serves as the FIRST ENTRY STEP for cross-stage dynamics.
#
# Input
# -----
# For each stage:
#   results/tx_annot/<stage>/tx_annot_long.tsv.gz
#
# Each row in tx_annot_long.tsv.gz is one transcript-space annotation row.
# IMPORTANT: the same genomic site_id may appear in multiple transcript rows.
# Therefore, this script first collapses the annotation-long table into a
# site-level base table using unique(stage, sample, site_id) records.
#
# Key expected input columns
# --------------------------
# site_id, stage, sample, Gene_input
# and optionally:
# m6A_lvl, AGcov, Acov, Chr, Sites, Strand_input
#
# Main parameter
# --------------
# min_reps:
#   1 = keep sites detected in at least 1 replicate within a stage
#   2 = keep sites detected in at least 2 replicates within a stage
#   3 = keep sites detected in all 3 replicates within a stage
#
# Recommended default
# -------------------
# min_reps = 2
# This is usually the most balanced setting for 3-replicate designs.
#
# Output files
# ------------
# Results are written under:
#   results/stage_consensus/min_reps_<N>/
#
# 1) <stage>.site_support.tsv
#    One row per site_id in that stage.
#    Columns typically include:
#      stage, site_id, n_samples_detected, samples_detected,
#      Gene_input, mean_m6A_lvl, median_m6A_lvl, mean_AGcov, mean_Acov
#    Use:
#      - inspect support strength of each site within stage
#      - examine which samples support a site
#      - sensitivity comparison across min_reps settings
#
# 2) <stage>.consensus_sites.tsv
#    Stage-retained sites after applying n_samples_detected >= min_reps.
#    Use:
#      - direct input for cross-stage shared/specific site analysis
#      - direct input for site-level dynamic framework
#
# 3) <stage>.gene_support.tsv
#    Gene-level summary derived from the retained consensus sites of that stage.
#    Columns typically include:
#      stage, Gene_input, n_consensus_sites, n_samples_support_max
#    Use:
#      - identify genes repeatedly supported within a stage
#      - build later gene-level dynamic summaries
#
# 4) stage_consensus_summary.tsv
#    One row per stage.
#    Columns:
#      stage, n_stage_samples, min_reps, n_all_sites, n_consensus_sites,
#      n_all_genes, n_consensus_genes
#    Use:
#      - global overview of how strict replicate filtering changes retained sites
#      - compare stage-level retained site/gene counts
#
# Notes
# -----
# 1. This script does NOT compare stages directly.
# 2. This script does NOT yet split CTRL / STM. It works stage-wide by default.
# 3. If the same site_id maps to multiple transcript rows, counting is based on
#    unique(sample, site_id), not on raw annotation row counts.
# 4. Gene statistics are derived AFTER site consensus filtering.
#
# Typical next steps
# ------------------
# After this script:
#   - cross-stage shared / stage-specific site analysis
#   - site presence/absence matrix construction
#   - cross-stage Ratio / m6A level dynamic analysis
#   - gene-level repeated-occurrence analysis

suppressPackageStartupMessages({
  library(data.table)
})

source("/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/scripts/R/00_config.R")
source("/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/scripts/R/01_utils_io.R")

# =========================================================
# 1. helpers
# =========================================================

get_18_stage_consensus_outdir <- function(min_reps) {
  outdir <- file.path(cfg$dir_results_stage, paste0("min_reps_", min_reps))
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  outdir
}

get_tx_annot_file <- function(stage) {
  file.path(cfg$project_root, "results", "tx_annot", stage, "tx_annot_long.tsv.gz")
}

read_stage_tx_annot <- function(stage) {
  f <- get_tx_annot_file(stage)
  if (!file.exists(f)) {
    stop("tx_annot_long file not found for stage ", stage, ": ", f)
  }
  dt <- fread(f, sep = "\t", na.strings = cfg$na_tokens)
  return(dt)
}

check_tx_annot_columns <- function(dt) {
  required_cols <- c("site_id", "stage", "sample", "Gene_input")
  miss <- setdiff(required_cols, names(dt))
  if (length(miss) > 0) {
    stop("tx_annot_long missing required columns: ", paste(miss, collapse = ", "))
  }
  invisible(TRUE)
}

# =========================================================
# 2. collapse transcript-long annotation into site-level base
# one row per unique(stage, sample, site_id)
# =========================================================
make_stage_site_base <- function(dt_stage) {
  stopifnot(is.data.table(dt_stage))
  check_tx_annot_columns(dt_stage)
  
  # prepare helper columns for stable summarization
  if (!"m6A_lvl" %in% names(dt_stage)) dt_stage[, m6A_lvl := NA_real_]
  if (!"AGcov" %in% names(dt_stage)) dt_stage[, AGcov := NA_real_]
  if (!"Acov" %in% names(dt_stage)) dt_stage[, Acov := NA_real_]
  if (!"Chr" %in% names(dt_stage)) dt_stage[, Chr := NA_character_]
  if (!"Sites" %in% names(dt_stage)) dt_stage[, Sites := NA_integer_]
  if (!"Strand_input" %in% names(dt_stage)) dt_stage[, Strand_input := NA_character_]
  
  # one row per (stage, sample, site_id)
  # for Gene_input / Chr / Sites / Strand_input:
  # take the first non-missing value if possible
  dt_base <- dt_stage[
    ,
    .(
      Gene_input = {
        x <- Gene_input[!is.na(Gene_input) & Gene_input != ""]
        if (length(x) == 0) NA_character_ else x[1]
      },
      m6A_lvl = if (all(is.na(m6A_lvl))) NA_real_ else mean(m6A_lvl, na.rm = TRUE),
      AGcov = if (all(is.na(AGcov))) NA_real_ else mean(AGcov, na.rm = TRUE),
      Acov = if (all(is.na(Acov))) NA_real_ else mean(Acov, na.rm = TRUE),
      Chr = {
        x <- Chr[!is.na(Chr) & Chr != ""]
        if (length(x) == 0) NA_character_ else x[1]
      },
      Sites = {
        x <- Sites[!is.na(Sites)]
        if (length(x) == 0) NA_integer_ else x[1]
      },
      Strand_input = {
        x <- Strand_input[!is.na(Strand_input) & Strand_input != ""]
        if (length(x) == 0) NA_character_ else x[1]
      }
    ),
    by = .(stage, sample, site_id)
  ]
  
  setorder(dt_base, stage, sample, site_id)
  return(dt_base)
}

# =========================================================
# 3. site support table within one stage
# =========================================================
make_stage_site_support <- function(dt_site_base) {
  stopifnot(is.data.table(dt_site_base))
  required_cols <- c("stage", "sample", "site_id", "Gene_input")
  miss <- setdiff(required_cols, names(dt_site_base))
  if (length(miss) > 0) {
    stop("site_base missing required columns: ", paste(miss, collapse = ", "))
  }
  
  dt_support <- dt_site_base[
    ,
    .(
      n_samples_detected = uniqueN(sample),
      samples_detected = paste(sort(unique(sample)), collapse = ";"),
      Gene_input = {
        x <- Gene_input[!is.na(Gene_input) & Gene_input != ""]
        if (length(x) == 0) NA_character_ else x[1]
      },
      mean_m6A_lvl = if ("m6A_lvl" %in% names(dt_site_base) && !all(is.na(m6A_lvl))) mean(m6A_lvl, na.rm = TRUE) else NA_real_,
      median_m6A_lvl = if ("m6A_lvl" %in% names(dt_site_base) && !all(is.na(m6A_lvl))) median(m6A_lvl, na.rm = TRUE) else NA_real_,
      mean_AGcov = if ("AGcov" %in% names(dt_site_base) && !all(is.na(AGcov))) mean(AGcov, na.rm = TRUE) else NA_real_,
      mean_Acov = if ("Acov" %in% names(dt_site_base) && !all(is.na(Acov))) mean(Acov, na.rm = TRUE) else NA_real_,
      Chr = {
        x <- Chr[!is.na(Chr) & Chr != ""]
        if (length(x) == 0) NA_character_ else x[1]
      },
      Sites = {
        x <- Sites[!is.na(Sites)]
        if (length(x) == 0) NA_integer_ else x[1]
      },
      Strand_input = {
        x <- Strand_input[!is.na(Strand_input) & Strand_input != ""]
        if (length(x) == 0) NA_character_ else x[1]
      }
    ),
    by = .(stage, site_id)
  ]
  
  setorder(dt_support, -n_samples_detected, site_id)
  return(dt_support)
}

# =========================================================
# 4. filter consensus sites by min_reps
# =========================================================
filter_stage_consensus_sites <- function(dt_site_support, min_reps = 2L) {
  stopifnot(is.data.table(dt_site_support))
  if (!"n_samples_detected" %in% names(dt_site_support)) {
    stop("dt_site_support must contain n_samples_detected")
  }
  
  dt_consensus <- dt_site_support[n_samples_detected >= min_reps]
  setorder(dt_consensus, -n_samples_detected, site_id)
  return(dt_consensus)
}

# =========================================================
# 5. gene support from retained consensus sites
# =========================================================
make_stage_gene_support <- function(dt_consensus_sites) {
  stopifnot(is.data.table(dt_consensus_sites))
  
  if (nrow(dt_consensus_sites) == 0) {
    return(data.table(
      stage = character(),
      Gene_input = character(),
      n_consensus_sites = integer(),
      n_samples_support_max = integer(),
      n_samples_support_mean = numeric()
    ))
  }
  
  dt_gene <- dt_consensus_sites[
    !is.na(Gene_input) & Gene_input != "",
    .(
      n_consensus_sites = .N,
      n_samples_support_max = max(n_samples_detected, na.rm = TRUE),
      n_samples_support_mean = mean(n_samples_detected, na.rm = TRUE)
    ),
    by = .(stage, Gene_input)
  ]
  
  setorder(dt_gene, -n_consensus_sites, Gene_input)
  return(dt_gene)
}

# =========================================================
# 6. summary row for one stage
# =========================================================
make_stage_consensus_summary_row <- function(stage_name,
                                             dt_site_support,
                                             dt_consensus_sites,
                                             stage_sample_n,
                                             min_reps) {
  data.table(
    stage = stage_name,
    n_stage_samples = stage_sample_n,
    min_reps = min_reps,
    n_all_sites = uniqueN(dt_site_support$site_id),
    n_consensus_sites = uniqueN(dt_consensus_sites$site_id),
    n_all_genes = uniqueN(dt_site_support$Gene_input[!is.na(dt_site_support$Gene_input) & dt_site_support$Gene_input != ""]),
    n_consensus_genes = uniqueN(dt_consensus_sites$Gene_input[!is.na(dt_consensus_sites$Gene_input) & dt_consensus_sites$Gene_input != ""])
  )
}

# =========================================================
# 7. run one stage
# =========================================================
run_18_one_stage <- function(stage, min_reps = 2L, write_output = TRUE) {
  message("Processing stage: ", stage, " | min_reps = ", min_reps)
  
  target_stage <- stage
  
  dt_annot <- read_stage_tx_annot(target_stage)
  check_tx_annot_columns(dt_annot)
  
  # restrict to one stage if file contains mixed stage rows
  dt_annot <- dt_annot[stage == target_stage]
  
  if (nrow(dt_annot) == 0) {
    stop("No rows found for stage ", stage, " in tx_annot_long input.")
  }
  
  stage_sample_n <- uniqueN(dt_annot$sample)
  
  dt_site_base <- make_stage_site_base(dt_annot)
  dt_site_support <- make_stage_site_support(dt_site_base)
  dt_consensus_sites <- filter_stage_consensus_sites(dt_site_support, min_reps = min_reps)
  dt_gene_support <- make_stage_gene_support(dt_consensus_sites)
  
  dt_summary <- make_stage_consensus_summary_row(
    stage_name = stage,
    dt_site_support = dt_site_support,
    dt_consensus_sites = dt_consensus_sites,
    stage_sample_n = stage_sample_n,
    min_reps = min_reps
  )
  
  if (isTRUE(write_output)) {
    outdir <- get_18_stage_consensus_outdir(min_reps)
    
    write_dt(
      dt_site_support,
      file.path(outdir, paste0(stage, ".site_support.tsv")),
      sep = "\t"
    )
    
    write_dt(
      dt_consensus_sites,
      file.path(outdir, paste0(stage, ".consensus_sites.tsv")),
      sep = "\t"
    )
    
    write_dt(
      dt_gene_support,
      file.path(outdir, paste0(stage, ".gene_support.tsv")),
      sep = "\t"
    )
  }
  
  return(list(
    site_base = dt_site_base,
    site_support = dt_site_support,
    consensus_sites = dt_consensus_sites,
    gene_support = dt_gene_support,
    summary = dt_summary
  ))
}

# =========================================================
# 8. run all stages
# =========================================================
run_18_make_stage_consensus_sites <- function(stages = NULL,
                                              min_reps = 2L,
                                              write_output = TRUE) {
  if (!(min_reps %in% c(1L, 2L, 3L))) {
    stop("min_reps must be one of: 1, 2, 3")
  }
  
  if (is.null(stages)) {
    if (!is.null(cfg$stage_levels)) {
      stages <- cfg$stage_levels
    } else {
      # fallback: infer from existing tx_annot dirs
      tx_root <- file.path(cfg$project_root, "results", "tx_annot")
      if (!dir.exists(tx_root)) {
        stop("Cannot infer stages: tx_annot root does not exist: ", tx_root)
      }
      stages <- list.dirs(tx_root, recursive = FALSE, full.names = FALSE)
    }
  }
  
  # keep only stages with available tx_annot files
  stage_files <- file.path(cfg$project_root, "results", "tx_annot", stages, "tx_annot_long.tsv.gz")
  keep <- file.exists(stage_files)
  
  if (!any(keep)) {
    stop("No stage tx_annot_long.tsv.gz files found for requested stages.")
  }
  
  stages <- stages[keep]
  
  res_list <- vector("list", length(stages))
  names(res_list) <- stages
  
  for (i in seq_along(stages)) {
    stg <- stages[i]
    res_list[[i]] <- run_18_one_stage(
      stage = stg,
      min_reps = min_reps,
      write_output = write_output
    )
  }
  
  dt_summary <- rbindlist(lapply(res_list, `[[`, "summary"), fill = TRUE, use.names = TRUE)
  
  if (!is.null(cfg$stage_levels)) {
    dt_summary[, stage := factor(stage, levels = cfg$stage_levels)]
    setorder(dt_summary, stage)
    dt_summary[, stage := as.character(stage)]
  }
  
  if (isTRUE(write_output)) {
    outdir <- get_18_stage_consensus_outdir(min_reps)
    write_dt(
      dt_summary,
      file.path(outdir, "stage_consensus_summary.tsv"),
      sep = "\t"
    )
    message("Stage consensus summary written: ", file.path(outdir, "stage_consensus_summary.tsv"))
  }
  
  invisible(list(
    summary = dt_summary,
    results = res_list
  ))
}
