# 14_build_txref.R
# 构建并缓存 transcript reference
# 输出：
# results/reference/txref_human.rds
# 若干辅助表
# 14_build_txref.R
# ---------------------------------------------------------
# Build transcript reference object ("txref") for downstream
# transcript-space annotation, DRACH QC, and region QC.
#
# Main output:
#   results/reference/txref_human_GRCm39_M33.rds
#
# Supplementary outputs:
#   results/reference/txmodel_human_GRCm39_M33.tsv.gz
#   results/reference/canonical_transcripts_human_GRCm39_M33.tsv.gz
#   results/reference/drach_tx_human_GRCm39_M33.tsv.gz
#   results/reference/txref_manifest_human_GRCm39_M33.tsv
#
# Design principles:
#   - cache-aware
#   - explicit object boundaries
#   - robust against BioMart failure
#   - no hidden dependence on external source() side effects
# ---------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
  library(biomaRt)
  library(rtracklayer)
  library(Rsamtools)
  library(Biostrings)
  library(GenomicRanges)
  library(GenomicFeatures)
})

# =========================================================
# 0. small utils
# =========================================================
`%||%` <- function(x, y) if (is.null(x)) y else x

strip_version <- function(x) {
  sub("\\..*$", "", as.character(x))
}

download_if_needed <- function(url, destfile, overwrite = FALSE) {
  if (file.exists(destfile) && !overwrite) {
    message("Using cached file: ", destfile)
    return(invisible(destfile))
  }
  dir.create(dirname(destfile), recursive = TRUE, showWarnings = FALSE)
  message("Downloading: ", url)
  utils::download.file(url = url, destfile = destfile, mode = "wb", quiet = FALSE)
  invisible(destfile)
}

sum_widths_grl <- function(grl, keys = NULL) {
  if (is.null(keys)) {
    keys <- names(grl)
  }
  out <- numeric(length(keys))
  names(out) <- keys
  if (length(grl) == 0) {
    return(out)
  }
  hit <- intersect(keys, names(grl))
  if (length(hit) > 0) {
    out[hit] <- vapply(grl[hit], function(x) sum(width(x)), numeric(1))
  }
  out
}

list_widths_grl <- function(grl, keys = NULL) {
  if (is.null(keys)) {
    keys <- names(grl)
  }
  out <- vector("list", length(keys))
  names(out) <- keys
  if (length(grl) == 0) {
    return(out)
  }
  hit <- intersect(keys, names(grl))
  if (length(hit) > 0) {
    out[hit] <- lapply(grl[hit], width)
  }
  out
}

safe_metadata_col <- function(gr, colname, default = NA_character_) {
  mc <- mcols(gr)
  if (colname %in% colnames(mc)) {
    return(as.character(mc[[colname]]))
  }
  rep(default, length(gr))
}

# =========================================================
# 1. canonical transcripts
# =========================================================
fetch_canonical_transcripts_human <- function(
    out_file = NULL,
    use_cache = TRUE
) {
  if (!is.null(out_file) && use_cache && file.exists(out_file)) {
    message("Loading cached canonical transcript table: ", out_file)
    return(fread(out_file))
  }
  
  message("Querying BioMart canonical transcripts (human)...")
  mart <- biomaRt::useEnsembl(
    biomart = "genes",
    dataset = "mmusculus_gene_ensembl"
  )
  
  dt <- biomaRt::getBM(
    attributes = c(
      "ensembl_gene_id",
      "ensembl_transcript_id",
      "transcript_is_canonical",
      "external_gene_name"
    ),
    filters = "transcript_is_canonical",
    values = TRUE,
    mart = mart
  )
  
  dt <- as.data.table(dt)
  setnames(
    dt,
    old = c("external_gene_name"),
    new = c("gene"),
    skip_absent = TRUE
  )
  
  if (!is.null(out_file)) {
    dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
    fwrite(dt, out_file, sep = "\t")
  }
  
  dt
}

extract_transcript_metadata_from_gtf <- function(gtf_file) {
  message("Importing transcript-level metadata from GTF...")
  gtf_gr <- rtracklayer::import(gtf_file)
  
  gtf_tx <- gtf_gr[gtf_gr$type == "transcript"]
  if (length(gtf_tx) == 0) {
    stop("No transcript features found in GTF: ", gtf_file)
  }
  
  dt <- data.table(
    tx_name = safe_metadata_col(gtf_tx, "transcript_id"),
    gene_id = safe_metadata_col(gtf_tx, "gene_id"),
    gene = safe_metadata_col(gtf_tx, "gene_name"),
    tx_type = safe_metadata_col(gtf_tx, "transcript_type"),
    gene_type = safe_metadata_col(gtf_tx, "gene_type")
  )
  
  dt[, tx_name_base := strip_version(tx_name)]
  dt[, ensembl_gene_id := strip_version(gene_id)]
  
  unique(dt, by = "tx_name")
}

# =========================================================
# 2. build transcript model
# =========================================================
# build_txmodel_from_gtf <- function(gtf_file) {
#   message("Building TxDb from GTF...")
#   txdb <- GenomicFeatures::makeTxDbFromGFF(
#     file = gtf_file,
#     format = "gtf"
#   )
#   
#   tx_gr <- transcripts(
#     txdb,
#     columns = c("tx_id", "tx_name", "gene_id"),
#     use.names = TRUE
#   )
#   
#   tx_dt <- as.data.table(as.data.frame(tx_gr))
#   tx_dt <- unique(tx_dt[, .(tx_id, tx_name, gene_id)], by = "tx_name")
#   
#   ex_by_tx   <- exonsBy(txdb, by = "tx", use.names = TRUE)
#   cds_by_tx  <- cdsBy(txdb, by = "tx", use.names = TRUE)
#   utr5_by_tx <- fiveUTRsByTranscript(txdb, use.names = TRUE)
#   utr3_by_tx <- threeUTRsByTranscript(txdb, use.names = TRUE)
#   
#   tx_names <- tx_dt$tx_name
#   
#   txmodel <- copy(tx_dt)
#   txmodel[, tx_len := sum_widths_grl(ex_by_tx, keys = tx_names)]
#   txmodel[, cds_len := sum_widths_grl(cds_by_tx, keys = tx_names)]
#   txmodel[, utr5_len := sum_widths_grl(utr5_by_tx, keys = tx_names)]
#   txmodel[, utr3_len := sum_widths_grl(utr3_by_tx, keys = tx_names)]
#   txmodel[, cds_exon_len := list_widths_grl(cds_by_tx, keys = tx_names)]
#   
#   txmodel[]
#   list(
#     txdb = txdb,
#     txmodel = txmodel,
#     ex_by_tx = ex_by_tx,
#     cds_by_tx = cds_by_tx,
#     utr5_by_tx = utr5_by_tx,
#     utr3_by_tx = utr3_by_tx
#   )
# }

build_txmodel_from_gtf <- function(gtf_file) {
  message("Building TxDb from GTF...")
  txdb <- txdbmaker::makeTxDbFromGFF(
    file = gtf_file,
    format = "gtf"
  )
  
  tx_gr <- transcripts(
    txdb,
    columns = c("tx_id", "tx_name", "gene_id"),
    use.names = TRUE
  )
  
  tx_dt <- as.data.table(as.data.frame(tx_gr))
  
  # ---- 关键修复：把 list 列 gene_id 压平成普通字符列 ----
  if (is.list(tx_dt$gene_id)) {
    tx_dt[, gene_id := vapply(
      gene_id,
      function(x) {
        if (length(x) == 0 || all(is.na(x))) NA_character_ else as.character(x[[1]])
      },
      character(1)
    )]
  } else {
    tx_dt[, gene_id := as.character(gene_id)]
  }
  
  tx_dt[, tx_name := as.character(tx_name)]
  tx_dt[, tx_id := as.integer(tx_id)]
  
  tx_dt <- unique(tx_dt[, .(tx_id, tx_name, gene_id)], by = "tx_name")
  
  ex_by_tx   <- exonsBy(txdb, by = "tx", use.names = TRUE)
  cds_by_tx  <- cdsBy(txdb, by = "tx", use.names = TRUE)
  utr5_by_tx <- fiveUTRsByTranscript(txdb, use.names = TRUE)
  utr3_by_tx <- threeUTRsByTranscript(txdb, use.names = TRUE)
  
  tx_names <- tx_dt$tx_name
  
  txmodel <- copy(tx_dt)
  txmodel[, tx_len := sum_widths_grl(ex_by_tx, keys = tx_names)]
  txmodel[, cds_len := sum_widths_grl(cds_by_tx, keys = tx_names)]
  txmodel[, utr5_len := sum_widths_grl(utr5_by_tx, keys = tx_names)]
  txmodel[, utr3_len := sum_widths_grl(utr3_by_tx, keys = tx_names)]
  txmodel[, cds_exon_len := list_widths_grl(cds_by_tx, keys = tx_names)]
  
  txmodel[]
  list(
    txdb = txdb,
    txmodel = txmodel,
    ex_by_tx = ex_by_tx,
    cds_by_tx = cds_by_tx,
    utr5_by_tx = utr5_by_tx,
    utr3_by_tx = utr3_by_tx
  )
}



filter_txmodel <- function(
    txmodel,
    transcript_meta = NULL,
    canonical_transcripts = NULL,
    utr5_min = 10L,
    cds_min = 60L,
    cds_max = 10000L,
    utr3_min = 60L
) {
  txmodel <- copy(as.data.table(txmodel))
  
  # merge transcript metadata from GTF
  if (!is.null(transcript_meta)) {
    txmodel <- merge(
      txmodel,
      transcript_meta[, .(
        tx_name,
        tx_name_base,
        gene,
        tx_type,
        gene_type,
        ensembl_gene_id
      )],
      by = "tx_name",
      all.x = TRUE,
      suffixes = c("", ".meta")
    )
  }
  
  # normalize IDs
  if (!"ensembl_gene_id" %in% colnames(txmodel)) {
    txmodel[, ensembl_gene_id := strip_version(gene_id)]
  }
  txmodel[, tx_name_base := strip_version(tx_name)]
  
  # BioMart gene / canonical annotation
  if (!is.null(canonical_transcripts) && nrow(canonical_transcripts) > 0) {
    canon <- copy(as.data.table(canonical_transcripts))
    canon[, ensembl_gene_id := as.character(ensembl_gene_id)]
    canon[, ensembl_transcript_id := as.character(ensembl_transcript_id)]
    
    txmodel <- merge(
      txmodel,
      unique(canon[, .(
        ensembl_gene_id,
        gene_biomart = gene
      )], by = "ensembl_gene_id"),
      by = "ensembl_gene_id",
      all.x = TRUE
    )
    
    txmodel <- merge(
      txmodel,
      unique(canon[, .(
        ensembl_transcript_id,
        transcript_is_canonical
      )], by = "ensembl_transcript_id"),
      by.x = "tx_name_base",
      by.y = "ensembl_transcript_id",
      all.x = TRUE
    )
    
    txmodel[is.na(gene) | gene == "", gene := gene_biomart]
    txmodel[, gene_biomart := NULL]
  }
  
  # longest CDS per gene
  txmodel[!is.na(cds_len), is_longest_cds := {
    x <- cds_len == max(cds_len, na.rm = TRUE)
    hit <- min(which(x))
    out <- rep(FALSE, length(x))
    out[hit] <- TRUE
    out
  }, by = gene_id]
  
  txmodel[is.na(is_longest_cds), is_longest_cds := FALSE]
  
  # QC rule (same spirit as old code)
  txmodel[, is_QC_pass := utr5_len > utr5_min &
            cds_len  > cds_min &
            cds_len  < cds_max &
            utr3_len > utr3_min]
  
  txmodel[, exlen := vapply(
    cds_exon_len,
    function(x) if (length(x) == 0) NA_real_ else mean(x, na.rm = TRUE),
    numeric(1)
  )]
  
  txmodel[, exlen_max := vapply(
    cds_exon_len,
    function(x) if (length(x) == 0) NA_real_ else max(x, na.rm = TRUE),
    numeric(1)
  )]
  
  txmodel_filt <- txmodel[is_longest_cds & is_QC_pass]
  
  # one transcript per gene after filter
  stopifnot(txmodel_filt[, .N, by = gene_id][, max(N)] == 1)
  
  setcolorder(
    txmodel_filt,
    c(
      "tx_id", "tx_name", "tx_name_base",
      "gene_id", "ensembl_gene_id", "gene",
      "tx_type", "gene_type",
      "tx_len", "utr5_len", "cds_len", "utr3_len",
      "exlen", "exlen_max",
      "is_longest_cds", "is_QC_pass",
      setdiff(colnames(txmodel_filt), c(
        "tx_id", "tx_name", "tx_name_base",
        "gene_id", "ensembl_gene_id", "gene",
        "tx_type", "gene_type",
        "tx_len", "utr5_len", "cds_len", "utr3_len",
        "exlen", "exlen_max",
        "is_longest_cds", "is_QC_pass"
      ))
    )
  )
  
  txmodel_filt[]
}

# =========================================================
# 3. transcript-space helper annotations
# =========================================================
relpos.cds.gr <- function(gr, txmodel) {
  stopifnot(inherits(gr, "GRanges"))
  tx_dt <- as.data.table(txmodel)[, .(tx_name, utr5_len, cds_len)]
  idx <- match(as.character(seqnames(gr)), tx_dt$tx_name)
  
  out <- rep(NA_integer_, length(gr))
  ok <- !is.na(idx)
  if (any(ok)) {
    center_pos <- start(gr)[ok]
    out[ok] <- center_pos - tx_dt$utr5_len[idx[ok]]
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
  cds_idx <- !is.na(rel) & region == "cds" & rel >= 1
  frame[cds_idx] <- (rel[cds_idx] - 1L) %% 3L
  frame
}

# extract_tx_sequences <- function(fasta_file, ex_by_tx, tx_names_keep = NULL) {
#   fa <- Rsamtools::FaFile(fasta_file)
#   on.exit(close(fa))
#   open(fa)
#   
#   ex_keep <- ex_by_tx
#   if (!is.null(tx_names_keep)) {
#     ex_keep <- ex_keep[names(ex_keep) %in% tx_names_keep]
#   }
#   
#   ex_keep <- keepStandardChromosomes(ex_keep, pruning.mode = "coarse")
#   tx_seqs <- extractTranscriptSeqs(fa, ex_keep)
#   
#   list(
#     ex_by_tx = ex_keep,
#     tx_seqs = tx_seqs
#   )
# }

extract_tx_sequences <- function(fasta_file, ex_by_tx, tx_names_keep = NULL) {
  if (grepl("\\.gz$", fasta_file)) {
    stop(
      "fasta_file 不能是普通 gzip FASTA:\n  ", fasta_file,
      "\n请提供未压缩 .fa 文件。"
    )
  }
  
  fai_file <- paste0(fasta_file, ".fai")
  if (!file.exists(fai_file)) {
    stop(
      "FASTA 索引不存在:\n  ", fai_file,
      "\n请先运行:\n  samtools faidx ", fasta_file
    )
  }
  
  fa <- Rsamtools::FaFile(fasta_file)
  open(fa)
  on.exit({
    if (isOpen(fa)) close(fa)
  }, add = TRUE)
  
  ex_keep <- ex_by_tx
  if (!is.null(tx_names_keep)) {
    ex_keep <- ex_keep[names(ex_keep) %in% tx_names_keep]
  }
  
  ex_keep <- keepStandardChromosomes(ex_keep, pruning.mode = "coarse")
  tx_seqs <- extractTranscriptSeqs(fa, ex_keep)
  
  list(
    ex_by_tx = ex_keep,
    tx_seqs = tx_seqs
  )
}

find_drach_in_txseqs <- function(tx_seqs, txmodel) {
  stopifnot(inherits(tx_seqs, "DNAStringSet"))
  
  gr_list <- vector("list", length(tx_seqs))
  names(gr_list) <- names(tx_seqs)
  
  for (i in seq_along(tx_seqs)) {
    tx_name <- names(tx_seqs)[i]
    hits <- matchPattern("DRACH", tx_seqs[[i]], fixed = FALSE)
    
    if (length(hits) == 0) {
      gr_list[[i]] <- GRanges()
      next
    }
    
    # center on A (5-mer position 3)
    centers <- start(hits) + 2L
    gr_list[[i]] <- GRanges(
      seqnames = tx_name,
      ranges = IRanges(start = centers, width = 1),
      strand = "+"
    )
  }
  
  drach_gr <- unlist(GRangesList(gr_list), use.names = FALSE)
  
  if (length(drach_gr) == 0) {
    return(GRanges())
  }
  
  # annotate kmer
  tx_idx <- match(as.character(seqnames(drach_gr)), names(tx_seqs))
  kmer <- character(length(drach_gr))
  for (i in seq_along(drach_gr)) {
    txi <- tx_idx[i]
    center <- start(drach_gr)[i]
    kmer[i] <- as.character(subseq(tx_seqs[[txi]], start = center - 2L, width = 5L))
  }
  
  drach_gr$kmer <- kmer
  drach_gr$relpos.cds <- relpos.cds.gr(drach_gr, txmodel = txmodel)
  drach_gr$region <- factor(
    get_region(drach_gr, txmodel = txmodel),
    levels = c("utr5", "cds", "utr3")
  )
  drach_gr$frame <- get_frame(drach_gr, txmodel = txmodel)
  
  codon <- rep(NA_character_, length(drach_gr))
  cds_idx <- !is.na(drach_gr$frame)
  if (any(cds_idx)) {
    codon_start <- 3L - as.integer(drach_gr$frame[cds_idx])
    codon[cds_idx] <- substring(
      text = drach_gr$kmer[cds_idx],
      first = codon_start,
      last = codon_start + 2L
    )
  }
  drach_gr$codon <- codon
  
  drach_gr
}

# =========================================================
# 4. save helpers
# =========================================================
gr_to_dt <- function(gr) {
  if (length(gr) == 0) {
    return(data.table())
  }
  dt <- as.data.table(as.data.frame(gr))
  dt[]
}

write_txref_outputs <- function(txref, outdir, prefix) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  txref_file <- file.path(outdir, paste0(prefix, ".rds"))
  txmodel_file <- file.path(outdir, paste0("txmodel_", prefix, ".tsv.gz"))
  canonical_file <- file.path(outdir, paste0("canonical_transcripts_", prefix, ".tsv.gz"))
  drach_file <- file.path(outdir, paste0("drach_tx_", prefix, ".tsv.gz"))
  manifest_file <- file.path(outdir, paste0("txref_manifest_", prefix, ".tsv"))
  
  saveRDS(txref, txref_file)
  fwrite(as.data.table(txref$txmodel), txmodel_file, sep = "\t")
  fwrite(as.data.table(txref$canonical_transcripts), canonical_file, sep = "\t")
  fwrite(gr_to_dt(txref$drach_tx), drach_file, sep = "\t")
  
  manifest <- data.table(
    item = c(
      "organism", "genome", "release",
      "gtf_file", "fasta_file",
      "n_canonical_transcripts",
      "n_tx_before_filter",
      "n_tx_after_filter",
      "n_ex_by_tx_after_filter",
      "n_tx_sequences",
      "n_drach_sites"
    ),
    value = c(
      txref$meta$organism,
      txref$meta$genome,
      txref$meta$release,
      txref$meta$gtf_file,
      txref$meta$fasta_file,
      nrow(txref$canonical_transcripts),
      txref$meta$n_tx_before_filter,
      nrow(txref$txmodel),
      length(txref$ex_by_tx),
      length(txref$tx_seqs),
      length(txref$drach_tx)
    )
  )
  fwrite(manifest, manifest_file, sep = "\t")
  
  list(
    txref_file = txref_file,
    txmodel_file = txmodel_file,
    canonical_file = canonical_file,
    drach_file = drach_file,
    manifest_file = manifest_file
  )
}

# =========================================================
# 5. main
# =========================================================
run_14_build_txref <- function(
    species = "human",
    genome = "GRCm39",
    release = "M33",
    project_dir = "/home/yuyu/Desktop/m6A/m6A_analysis/human_m6A_analysis",
    resource_dir = NULL,
    outdir = NULL,
    gtf_url = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_M33/gencode.vM33.annotation.gtf.gz",
    fasta_url = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_M33/GRCm39.primary_assembly.genome.fa.gz",
    gtf_file = NULL,
    fasta_file = NULL,
    use_cache = TRUE,
    overwrite = FALSE,
    utr5_min = 10L,
    cds_min = 60L,
    cds_max = 10000L,
    utr3_min = 60L
) {
  if (!identical(species, "human")) {
    stop("当前脚本版本仅实现 human。")
  }
  
  resource_dir <- resource_dir %||% file.path(project_dir, "resources", "reference")
  outdir <- outdir %||% file.path(project_dir, "results", "reference")
  dir.create(resource_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  prefix <- paste(species, genome, release, sep = "_")
  txref_rds <- file.path(outdir, paste0("txref_", prefix, ".rds"))
  canonical_cache <- file.path(outdir, paste0("canonical_transcripts_", prefix, ".tsv.gz"))
  
  if (use_cache && file.exists(txref_rds) && !overwrite) {
    message("Using cached txref: ", txref_rds)
    txref <- readRDS(txref_rds)
    files <- list(
      txref_file = txref_rds,
      txmodel_file = file.path(outdir, paste0("txmodel_", prefix, ".tsv.gz")),
      canonical_file = file.path(outdir, paste0("canonical_transcripts_", prefix, ".tsv.gz")),
      drach_file = file.path(outdir, paste0("drach_tx_", prefix, ".tsv.gz")),
      manifest_file = file.path(outdir, paste0("txref_manifest_", prefix, ".tsv"))
    )
    return(list(txref = txref, files = files))
  }
  
  # ---------- resources ----------
  gtf_file <- gtf_file %||% file.path(resource_dir, basename(gtf_url))
  
  # FASTA: 优先使用已存在的未压缩 .fa，其次才考虑下载的 .fa.gz
  if (is.null(fasta_file)) {
    fasta_gz <- file.path(resource_dir, basename(fasta_url))
    fasta_plain <- sub("\\.gz$", "", fasta_gz)
    
    if (file.exists(fasta_plain)) {
      fasta_file <- fasta_plain
    } else if (file.exists(fasta_gz)) {
      fasta_file <- fasta_gz
    } else {
      # 默认目标路径仍设为 .fa.gz，后面下载后可手动解压或改逻辑自动解压
      fasta_file <- fasta_gz
    }
  }
  
  download_if_needed(gtf_url, gtf_file, overwrite = overwrite)
  
  # 只有目标文件不存在时才下载
  if (!file.exists(fasta_file)) {
    if (grepl("\\.gz$", fasta_file)) {
      download_if_needed(fasta_url, fasta_file, overwrite = overwrite)
    } else {
      # 如果目标是 .fa，但 url 是 .fa.gz，先下载 .gz，再提示用户或后续自行解压
      fasta_gz <- paste0(fasta_file, ".gz")
      download_if_needed(fasta_url, fasta_gz, overwrite = overwrite)
    }
  }
  
  # ---- 前置检查：当前流程要求未压缩 fasta ----
  if (grepl("\\.gz$", fasta_file)) {
    stop(
      "当前 fasta_file 指向 gzip 压缩文件:\n  ", fasta_file,
      "\n请改用未压缩的 .fa 文件，或先解压并建立 .fai 索引。"
    )
  }
  
  fai_file <- paste0(fasta_file, ".fai")
  if (!file.exists(fai_file)) {
    stop(
      "FASTA 索引不存在:\n  ", fai_file,
      "\n请先运行:\n  samtools faidx ", fasta_file
    )
  }
  
  # ---------- canonical transcripts ----------
  canonical_transcripts <- tryCatch(
    fetch_canonical_transcripts_human(
      out_file = canonical_cache,
      use_cache = use_cache
    ),
    error = function(e) {
      warning("BioMart canonical transcript query failed: ", conditionMessage(e))
      warning("Falling back to empty canonical table; gene names will rely on GTF.")
      data.table(
        ensembl_gene_id = character(),
        ensembl_transcript_id = character(),
        transcript_is_canonical = logical(),
        gene = character()
      )
    }
  )
  
  # ---------- transcript metadata / txmodel ----------
  transcript_meta <- extract_transcript_metadata_from_gtf(gtf_file)
  txdat <- build_txmodel_from_gtf(gtf_file)
  
  txmodel_raw <- copy(txdat$txmodel)
  txmodel <- filter_txmodel(
    txmodel = txmodel_raw,
    transcript_meta = transcript_meta,
    canonical_transcripts = canonical_transcripts,
    utr5_min = utr5_min,
    cds_min = cds_min,
    cds_max = cds_max,
    utr3_min = utr3_min
  )
  
  tx_names_keep <- txmodel$tx_name
  ex_by_tx <- txdat$ex_by_tx[names(txdat$ex_by_tx) %in% tx_names_keep]
  
  # ---------- transcript sequences ----------
  seq_res <- extract_tx_sequences(
    fasta_file = fasta_file,
    ex_by_tx = ex_by_tx,
    tx_names_keep = tx_names_keep
  )
  ex_by_tx <- seq_res$ex_by_tx
  tx_seqs <- seq_res$tx_seqs
  
  # keep only transcripts still present after keepStandardChromosomes
  keep_after_seq <- names(tx_seqs)
  txmodel <- txmodel[tx_name %in% keep_after_seq]
  ex_by_tx <- ex_by_tx[names(ex_by_tx) %in% keep_after_seq]
  tx_seqs <- tx_seqs[names(tx_seqs) %in% keep_after_seq]
  
  # ---------- DRACH ----------
  drach_tx <- find_drach_in_txseqs(
    tx_seqs = tx_seqs,
    txmodel = txmodel
  )
  
  # ---------- final object ----------
  txref <- list(
    meta = list(
      organism = "Mus musculus",
      species = species,
      genome = genome,
      release = release,
      gtf_file = normalizePath(gtf_file),
      fasta_file = normalizePath(fasta_file),
      n_tx_before_filter = nrow(txmodel_raw),
      build_time = as.character(Sys.time())
    ),
    canonical_transcripts = canonical_transcripts,
    txmodel = txmodel,
    ex_by_tx = ex_by_tx,
    tx_seqs = tx_seqs,
    drach_tx = drach_tx
  )
  
  files <- write_txref_outputs(
    txref = txref,
    outdir = outdir,
    prefix = prefix
  )
  
  message("txref build finished.")
  message("Saved txref: ", files$txref_file)
  
  list(
    txref = txref,
    files = files
  )
}

# =========================================================
# Example
# =========================================================
# source("14_build_txref.R")
# res_14 <- run_14_build_txref()
# str(res_14$txref, max.level = 1)