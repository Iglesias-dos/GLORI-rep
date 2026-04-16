# 15_annotate_sites_to_tx.R
# ---------------------------------------------------------
# Map site-level calls to transcript space using txref built
# by 14_build_txref.R
#
# Main outputs:
#   results/tx_annot/tx_annot_list.rds
#   results/tx_annot/tx_annot_long.tsv.gz
#   results/tx_annot/sample_mapping_stats.tsv
# ---------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(IRanges)
  library(GenomicFeatures)
  library(Biostrings)
})

# =========================================================
# 0. small utils
# =========================================================
`%||%` <- function(x, y) if (is.null(x)) y else x

is_missing_or_empty_dt <- function(dt) {
  is.null(dt) || nrow(dt) == 0L
}

# =========================================================
# 1. parse site_id if needed
# site_id format expected: chr7_45217292_-
# =========================================================
parse_site_id_cols <- function(dt) {
  dt <- copy(as.data.table(dt))
  
  if (all(c("Chr", "Sites", "Strand") %in% colnames(dt))) {
    return(dt)
  }
  
  if (!"site_id" %in% colnames(dt)) {
    stop("dt_long 必须包含 site_id，或已经有 Chr / Sites / Strand 三列。")
  }
  
  # robust parse: capture last _<number>_<strand>
  dt[, Chr := sub("^(.*)_([0-9]+)_([+-])$", "\\1", site_id)]
  dt[, Sites := as.integer(sub("^(.*)_([0-9]+)_([+-])$", "\\2", site_id))]
  dt[, Strand := sub("^(.*)_([0-9]+)_([+-])$", "\\3", site_id)]
  
  bad <- dt[is.na(Sites) | !(Strand %in% c("+", "-"))]
  if (nrow(bad) > 0) {
    stop(
      "有 site_id 无法解析为 Chr / Sites / Strand。示例:\n",
      paste(utils::head(bad$site_id, 5), collapse = "\n")
    )
  }
  
  dt[]
}

# =========================================================
# 2. transcript-space helper annotations
# =========================================================
relpos.cds.gr <- function(gr, txmodel) {
  stopifnot(inherits(gr, "GRanges"))
  tx_dt <- as.data.table(txmodel)[, .(tx_name, utr5_len, cds_len)]
  idx <- match(as.character(seqnames(gr)), tx_dt$tx_name)
  
  out <- rep(NA_integer_, length(gr))
  ok <- !is.na(idx)
  if (any(ok)) {
    pos <- start(gr)[ok]
    out[ok] <- pos - tx_dt$utr5_len[idx[ok]]
  }
  out
}

get_region <- function(gr, txmodel) {
  stopifnot(inherits(gr, "GRanges"))
  tx_dt <- as.data.table(txmodel)[, .(tx_name, utr5_len, cds_len)]
  idx <- match(as.character(seqnames(gr)), tx_dt$tx_name)
  
  region <- rep(NA_character_, length(gr))
  ok <- !is.na(idx)
  if (!any(ok)) {
    return(region)
  }
  
  pos <- start(gr)[ok]
  utr5_end <- tx_dt$utr5_len[idx[ok]]
  cds_end  <- tx_dt$utr5_len[idx[ok]] + tx_dt$cds_len[idx[ok]]
  
  region[ok] <- ifelse(
    pos <= utr5_end, "utr5",
    ifelse(pos <= cds_end, "cds", "utr3")
  )
  
  region
}

get_frame <- function(gr, txmodel) {
  rel <- relpos.cds.gr(gr, txmodel = txmodel)
  region <- get_region(gr, txmodel = txmodel)
  
  frame <- rep(NA_integer_, length(rel))
  cds_idx <- !is.na(rel) & region == "cds" & rel >= 1L
  frame[cds_idx] <- (rel[cds_idx] - 1L) %% 3L
  frame
}

extract_kmer_centered <- function(tx_gr, tx_seqs, flank = 2L) {
  stopifnot(inherits(tx_gr, "GRanges"))
  
  tx_names <- names(tx_seqs)
  idx <- match(as.character(seqnames(tx_gr)), tx_names)
  
  kmer <- rep(NA_character_, length(tx_gr))
  if (length(tx_gr) == 0L) return(kmer)
  
  for (i in seq_along(tx_gr)) {
    j <- idx[i]
    if (is.na(j)) next
    
    center <- start(tx_gr)[i]
    
    # 不再依赖 width(DNAString) 的方法分派
    seq_obj <- tx_seqs[[j]]
    seq_len <- nchar(as.character(seq_obj))
    
    left <- center - flank
    right <- center + flank
    
    if (left < 1L || right > seq_len) {
      kmer[i] <- NA_character_
    } else {
      kmer[i] <- as.character(Biostrings::subseq(seq_obj, start = left, end = right))
    }
  }
  
  kmer
}

is_drach_kmer <- function(kmer) {
  # DRACH in DNA alphabet:
  # D = A/G/T
  # R = A/G
  # A = A
  # C = C
  # H = A/C/T
  grepl("^[AGT][AG]AC[ACT]$", kmer)
}

# =========================================================
# 3. GRanges -> data.table
# =========================================================
tx_gr_to_dt <- function(tx_gr) {
  if (length(tx_gr) == 0L) {
    return(data.table())
  }
  
  dt <- as.data.table(as.data.frame(tx_gr))
  setnames(dt, old = c("seqnames", "start", "end", "width"),
           new = c("tx_name", "tx_pos", "tx_end", "tx_width"),
           skip_absent = TRUE)
  
  # tx_pos is the mapped transcript coordinate
  dt[]
}

# =========================================================
# 4. annotate one sample
# =========================================================
annotate_one_sample_to_tx <- function(dt_sample, txref, sample_name = NULL) {
  dt_sample <- copy(as.data.table(dt_sample))
  
  required_cols <- c(
    "site_id", "Chr", "Sites", "Strand", "Gene", "Ratio"
  )
  if (!all(required_cols %in% colnames(dt_sample))) {
    stop("dt_sample 缺少必要列: ", paste(setdiff(required_cols, colnames(dt_sample)), collapse = ", "))
  }
  
  sample_name <- sample_name %||% unique(dt_sample$sample)[1]
  
  # input GRanges
  gr <- dt_sample[, GRanges(
    seqnames = Chr,
    ranges = IRanges(start = Sites, width = 1L),
    strand = Strand,
    score = Ratio
  )]
  
  # keep xHits through original row order
  mcols(gr)$site_id    <- dt_sample$site_id
  mcols(gr)$Gene_input <- dt_sample$Gene
  mcols(gr)$m6A_lvl    <- dt_sample$Ratio
  
  if ("AGcov" %in% colnames(dt_sample)) mcols(gr)$AGcov <- dt_sample$AGcov
  if ("Acov"  %in% colnames(dt_sample)) mcols(gr)$Acov  <- dt_sample$Acov
  if ("sample" %in% colnames(dt_sample)) mcols(gr)$sample <- dt_sample$sample
  if ("stage" %in% colnames(dt_sample))  mcols(gr)$stage  <- dt_sample$stage
  if ("condition" %in% colnames(dt_sample)) mcols(gr)$condition <- dt_sample$condition
  
  # map to transcript space
  tx <- mapToTranscripts(
    x = gr,
    transcripts = txref$ex_by_tx
  )
  
  if (length(tx) == 0L) {
    return(GRanges())
  }
  
  # xHits returned by mapToTranscripts
  xHits <- mcols(tx)$xHits
  strand(tx) <- "+"
  
  # restore original metadata
  mcols(tx)$site_id    <- mcols(gr)$site_id[xHits]
  mcols(tx)$Gene_input <- mcols(gr)$Gene_input[xHits]
  mcols(tx)$m6A_lvl    <- mcols(gr)$m6A_lvl[xHits]
  mcols(tx)$sample     <- mcols(gr)$sample[xHits]
  
  if ("stage" %in% colnames(mcols(gr))) {
    mcols(tx)$stage <- mcols(gr)$stage[xHits]
  }
  if ("condition" %in% colnames(mcols(gr))) {
    mcols(tx)$condition <- mcols(gr)$condition[xHits]
  }
  if ("AGcov" %in% colnames(mcols(gr))) {
    mcols(tx)$AGcov <- mcols(gr)$AGcov[xHits]
  }
  if ("Acov" %in% colnames(mcols(gr))) {
    mcols(tx)$Acov <- mcols(gr)$Acov[xHits]
  }
  
  # keep original genome coords
  mcols(tx)$Chr <- as.character(seqnames(gr))[xHits]
  mcols(tx)$Sites <- start(gr)[xHits]
  mcols(tx)$Strand_input <- as.character(strand(gr))[xHits]
  
  # tx-level metadata
  tx_meta <- as.data.table(txref$txmodel)[, .(
    tx_name,
    ensembl_gene_id,
    gene,
    tx_type,
    gene_type,
    tx_len,
    utr5_len,
    cds_len,
    utr3_len
  )]
  
  idx_tx <- match(as.character(seqnames(tx)), tx_meta$tx_name)
  mcols(tx)$ensembl_gene_id <- tx_meta$ensembl_gene_id[idx_tx]
  mcols(tx)$gene_txmodel    <- tx_meta$gene[idx_tx]
  mcols(tx)$tx_type         <- tx_meta$tx_type[idx_tx]
  mcols(tx)$gene_type       <- tx_meta$gene_type[idx_tx]
  mcols(tx)$tx_len          <- tx_meta$tx_len[idx_tx]
  mcols(tx)$utr5_len        <- tx_meta$utr5_len[idx_tx]
  mcols(tx)$cds_len         <- tx_meta$cds_len[idx_tx]
  mcols(tx)$utr3_len        <- tx_meta$utr3_len[idx_tx]
  
  # transcript-space annotation
  mcols(tx)$relpos.cds <- relpos.cds.gr(tx, txmodel = txref$txmodel)
  mcols(tx)$frame <- get_frame(tx, txmodel = txref$txmodel)
  mcols(tx)$region <- factor(
    get_region(tx, txmodel = txref$txmodel),
    levels = c("utr5", "cds", "utr3")
  )
  
  # sequence context
  mcols(tx)$kmer <- extract_kmer_centered(tx, tx_seqs = txref$tx_seqs, flank = 2L)
  mcols(tx)$is_drach <- is_drach_kmer(mcols(tx)$kmer)
  
  # relative position within transcript
  tx_len_vec <- mcols(tx)$tx_len
  mcols(tx)$relpos_tx <- ifelse(
    !is.na(tx_len_vec) & tx_len_vec > 0,
    start(tx) / tx_len_vec,
    NA_real_
  )
  
  # sample name fallback
  if (all(is.na(mcols(tx)$sample))) {
    mcols(tx)$sample <- sample_name
  }
  
  tx
}

# =========================================================
# 5. batch annotate
# =========================================================
make_dt_list_from_long_for_tx <- function(dt_long) {
  dt_long <- copy(as.data.table(dt_long))
  split(dt_long, by = "sample", keep.by = FALSE)
}

summarize_one_sample_mapping <- function(dt_input, tx_gr) {
  dt_input <- as.data.table(dt_input)
  
  if (length(tx_gr) == 0L) {
    return(data.table(
      sample = unique(dt_input$sample)[1] %||% NA_character_,
      stage = unique(dt_input$stage)[1] %||% NA_character_,
      condition = unique(dt_input$condition)[1] %||% NA_character_,
      n_input_rows = nrow(dt_input),
      n_input_sites = uniqueN(dt_input$site_id),
      n_mapped_rows = 0L,
      n_mapped_input_sites = 0L,
      n_unique_tx_sites = 0L,
      n_drach_rows = 0L,
      mapping_rate_site = 0
    ))
  }
  
  data.table(
    sample = unique(dt_input$sample)[1] %||% NA_character_,
    stage = unique(dt_input$stage)[1] %||% NA_character_,
    condition = unique(dt_input$condition)[1] %||% NA_character_,
    n_input_rows = nrow(dt_input),
    n_input_sites = uniqueN(dt_input$site_id),
    n_mapped_rows = length(tx_gr),
    n_mapped_input_sites = uniqueN(mcols(tx_gr)$site_id),
    n_unique_tx_sites = uniqueN(paste0(as.character(seqnames(tx_gr)), ":", start(tx_gr))),
    n_drach_rows = sum(mcols(tx_gr)$is_drach, na.rm = TRUE),
    mapping_rate_site = uniqueN(mcols(tx_gr)$site_id) / uniqueN(dt_input$site_id)
  )
}

run_15_annotate_sites_to_tx <- function(
    dt_long,
    txref,
    outdir = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/results/tx_annot",
    condition_filter = NULL,
    min_ratio = NULL,
    use_cache = TRUE,
    overwrite = FALSE,
    write_table = TRUE,
    write_rds = TRUE
) {
  dt_long <- copy(as.data.table(dt_long))
  
  outdir <- normalizePath(outdir, mustWork = FALSE)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  annot_rds_file  <- file.path(outdir, "tx_annot_list.rds")
  annot_long_file <- file.path(outdir, "tx_annot_long.tsv.gz")
  stats_file      <- file.path(outdir, "sample_mapping_stats.tsv")
  
  if (use_cache &&
      !overwrite &&
      file.exists(annot_rds_file) &&
      file.exists(stats_file)) {
    message("Using cached tx annotation: ", annot_rds_file)
    tx_annot_list <- readRDS(annot_rds_file)
    sample_stats <- fread(stats_file)
    
    tx_annot_dt <- NULL
    if (file.exists(annot_long_file)) {
      tx_annot_dt <- fread(annot_long_file)
    }
    
    return(list(
      tx_annot_list = tx_annot_list,
      tx_annot_dt = tx_annot_dt,
      sample_stats = sample_stats,
      files = list(
        annot_rds_file = annot_rds_file,
        annot_long_file = annot_long_file,
        stats_file = stats_file
      )
    ))
  }
  
  required_cols <- c("site_id", "Gene", "Ratio", "sample")
  if (!all(required_cols %in% colnames(dt_long))) {
    stop("dt_long 缺少必要列: ", paste(setdiff(required_cols, colnames(dt_long)), collapse = ", "))
  }
  
  if (!is.null(condition_filter)) {
    if (!"condition" %in% colnames(dt_long)) {
      stop("dt_long 中没有 condition 列，无法按 condition_filter 筛选。")
    }
    dt_long <- dt_long[condition == condition_filter]
  }
  
  if (!is.null(min_ratio)) {
    dt_long <- dt_long[Ratio >= min_ratio]
  }
  
  if (nrow(dt_long) == 0L) {
    stop("筛选后 dt_long 为空。")
  }
  
  dt_long <- parse_site_id_cols(dt_long)
  
  dt_list <- make_dt_list_from_long_for_tx(dt_long)
  
  tx_annot_list <- vector("list", length(dt_list))
  names(tx_annot_list) <- names(dt_list)
  
  stats_list <- vector("list", length(dt_list))
  names(stats_list) <- names(dt_list)
  
  for (i in seq_along(dt_list)) {
    sample_name <- names(dt_list)[i]
    message("Processing sample: ", sample_name)
    
    dt_sample <- dt_list[[i]]
    tx_gr <- annotate_one_sample_to_tx(
      dt_sample = dt_sample,
      txref = txref,
      sample_name = sample_name
    )
    
    tx_annot_list[[sample_name]] <- tx_gr
    stats_list[[sample_name]] <- summarize_one_sample_mapping(dt_sample, tx_gr)
  }
  
  sample_stats <- rbindlist(stats_list, use.names = TRUE, fill = TRUE)
  
  tx_annot_dt <- rbindlist(
    lapply(names(tx_annot_list), function(nm) {
      gr <- tx_annot_list[[nm]]
      if (length(gr) == 0L) return(data.table())
      tx_gr_to_dt(gr)
    }),
    use.names = TRUE,
    fill = TRUE
  )
  
  if (write_rds) {
    saveRDS(tx_annot_list, annot_rds_file)
  }
  
  if (write_table) {
    fwrite(sample_stats, stats_file, sep = "\t")
    fwrite(tx_annot_dt, annot_long_file, sep = "\t")
  }
  
  message("run_15_annotate_sites_to_tx finished.")
  message("Saved: ", annot_rds_file)
  
  list(
    tx_annot_list = tx_annot_list,
    tx_annot_dt = tx_annot_dt,
    sample_stats = sample_stats,
    files = list(
      annot_rds_file = annot_rds_file,
      annot_long_file = annot_long_file,
      stats_file = stats_file
    )
  )
}




# =========================================================
# Example
# =========================================================
# source("/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/scripts/R/15_annotate_sites_to_tx.R")
#
# txref <- readRDS("/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/results/reference/mouse_GRCm39_M33.rds")
#
# res_15 <- run_15_annotate_sites_to_tx(
#   dt_long = res_12$dt_long,
#   txref = txref,
#   outdir = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/results/tx_annot",
#   condition_filter = "CTRL",
#   min_ratio = NULL,
#   use_cache = TRUE,
#   overwrite = FALSE
# )
#
# str(res_15, max.level = 1)
# head(res_15$sample_stats)



run_15_annotate_sites_to_tx_by_stage <- function(
    dt_long,
    txref,
    outdir_base = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/results/tx_annot",
    condition_filter = NULL,
    min_ratio = NULL,
    use_cache = TRUE,
    overwrite = FALSE,
    write_table = TRUE,
    write_rds = TRUE
) {
  library(data.table)
  
  dt_long <- copy(as.data.table(dt_long))
  
  if (!is.null(condition_filter)) {
    if (!"condition" %in% colnames(dt_long)) {
      stop("dt_long 中没有 condition 列，无法按 condition_filter 筛选。")
    }
    dt_long <- dt_long[condition == condition_filter]
  }
  
  if (!is.null(min_ratio)) {
    dt_long <- dt_long[Ratio >= min_ratio]
  }
  
  if (nrow(dt_long) == 0L) {
    stop("筛选后 dt_long 为空。")
  }
  
  stage_vec <- sort(unique(dt_long$stage))
  
  res_list <- vector("list", length(stage_vec))
  names(res_list) <- stage_vec
  
  for (st in stage_vec) {
    message("Processing stage: ", st)
    
    dt_stage <- dt_long[stage == st]
    
    if (nrow(dt_stage) == 0L) {
      message("Skip empty stage: ", st)
      next
    }
    
    outdir_stage <- file.path(outdir_base, st)
    
    res_list[[st]] <- run_15_annotate_sites_to_tx(
      dt_long = dt_stage,
      txref = txref,
      outdir = outdir_stage,
      condition_filter = NULL,
      min_ratio = NULL,
      use_cache = use_cache,
      overwrite = overwrite,
      write_table = write_table,
      write_rds = write_rds
    )
    
    gc()
  }
  
  invisible(res_list)
}