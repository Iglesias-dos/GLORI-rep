# 21_import_xiong_expression.R
# ---------------------------------------------------------
# Import Xiong.GSE165782.xlsx with robust handling for:
# 1) numeric-like text cells
# 2) duplicated columns / duplicated keys after pivoting
# ---------------------------------------------------------

run_21_import_xiong_expression <- function(
    xlsx_file,
    sheet_stage = 1,
    sheet_rep = 2,
    outdir_tab = NULL,
    outdir_rds = NULL,
    write_table = TRUE,
    write_rds = TRUE,
    stage_order = c("GV", "LPI", "MII", "E1C", "L1C", "E2C", "L2C", "4C", "8C", "ICM", "mESC"),
    pseudo = 1e-6
) {
  pkgs <- c("readxl", "data.table", "dplyr", "tidyr", "stringr", "tibble")
  for (pkg in pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package '", pkg, "' is required. Please install it first.")
    }
  }
  
  `%>%` <- dplyr::`%>%`
  
  if (!file.exists(xlsx_file)) {
    stop("xlsx_file does not exist: ", xlsx_file)
  }
  
  if (!is.null(outdir_tab) && !dir.exists(outdir_tab)) {
    dir.create(outdir_tab, recursive = TRUE, showWarnings = FALSE)
  }
  if (!is.null(outdir_rds) && !dir.exists(outdir_rds)) {
    dir.create(outdir_rds, recursive = TRUE, showWarnings = FALSE)
  }
  
  # -----------------------------
  # helper: robust numeric coercion
  # -----------------------------
  .safe_as_numeric <- function(x) {
    if (is.numeric(x)) return(x)
    x <- as.character(x)
    x <- trimws(x)
    x[x %in% c("", "NA", "NaN", "NULL")] <- NA_character_
    suppressWarnings(as.numeric(x))
  }
  
  .clean_colnames <- function(x) {
    x <- trimws(x)
    x <- gsub("\\s+", "", x)
    x
  }
  
  # -----------------------------
  # read as text first, then coerce
  # -----------------------------
  tab1_raw <- readxl::read_excel(
    xlsx_file,
    sheet = sheet_stage,
    col_types = "text"
  )
  tab2_raw <- readxl::read_excel(
    xlsx_file,
    sheet = sheet_rep,
    col_types = "text"
  )
  
  tab1_wide <- data.table::as.data.table(tab1_raw)
  tab2_wide <- data.table::as.data.table(tab2_raw)
  
  names(tab1_wide) <- .clean_colnames(names(tab1_wide))
  names(tab2_wide) <- .clean_colnames(names(tab2_wide))
  
  if (ncol(tab1_wide) < 2) stop("Sheet1 seems invalid or empty.")
  if (ncol(tab2_wide) < 2) stop("Sheet2 seems invalid or empty.")
  
  data.table::setnames(tab1_wide, old = names(tab1_wide)[1], new = "gene_name")
  data.table::setnames(tab2_wide, old = names(tab2_wide)[1], new = "gene_name")
  
  tab1_wide[, gene_name := as.character(gene_name)]
  tab2_wide[, gene_name := as.character(gene_name)]
  
  # numeric coercion for all non-gene columns
  for (cc in setdiff(names(tab1_wide), "gene_name")) {
    tab1_wide[, (cc) := .safe_as_numeric(get(cc))]
  }
  for (cc in setdiff(names(tab2_wide), "gene_name")) {
    tab2_wide[, (cc) := .safe_as_numeric(get(cc))]
  }
  
  # -----------------------------
  # Sheet1 long
  # -----------------------------
  tab1_long0 <- tab1_wide %>%
    tibble::as_tibble() %>%
    tidyr::pivot_longer(
      cols = -gene_name,
      names_to = c("stage", "metric"),
      names_pattern = "^(.*)_(RPF|RNA|TE)$",
      values_to = "value",
      values_drop_na = FALSE
    )
  
  # diagnostics: duplicated key before wider
  tab1_dup_key <- tab1_long0 %>%
    dplyr::summarise(
      n = dplyr::n(),
      .by = c(gene_name, stage, metric)
    ) %>%
    dplyr::filter(n > 1L)
  
  # summarise first to avoid list-col
  tab1_long <- tab1_long0 %>%
    dplyr::summarise(
      value = dplyr::first(stats::na.omit(value)),
      .by = c(gene_name, stage, metric)
    )
  
  # if all values are NA in one group, first(na.omit()) becomes length 0
  # repair:
  tab1_long <- tab1_long0 %>%
    dplyr::group_by(gene_name, stage, metric) %>%
    dplyr::summarise(
      value = {
        vv <- value
        vv2 <- vv[!is.na(vv)]
        if (length(vv2) == 0) NA_real_ else vv2[1]
      },
      .groups = "drop"
    )
  
  xiong_stage_expr_long <- tab1_long %>%
    tidyr::pivot_wider(
      names_from = metric,
      values_from = value
    ) %>%
    dplyr::mutate(
      stage = dplyr::recode(stage, "mES" = "mESC"),
      stage = factor(stage, levels = stage_order)
    ) %>%
    dplyr::arrange(gene_name, stage) %>%
    data.table::as.data.table()
  
  for (cc in intersect(c("RPF", "RNA", "TE"), names(xiong_stage_expr_long))) {
    xiong_stage_expr_long[, (cc) := as.numeric(get(cc))]
  }
  
  # -----------------------------
  # Sheet2 long
  # -----------------------------
  tab2_long0 <- tab2_wide %>%
    tibble::as_tibble() %>%
    tidyr::pivot_longer(
      cols = -gene_name,
      names_to = c("stage", "rep", "metric"),
      names_pattern = "^(.*)_(rep[0-9]+)_(RPF|RNA)$",
      values_to = "value",
      values_drop_na = FALSE
    )
  
  tab2_dup_key <- tab2_long0 %>%
    dplyr::summarise(
      n = dplyr::n(),
      .by = c(gene_name, stage, rep, metric)
    ) %>%
    dplyr::filter(n > 1L)
  
  tab2_long <- tab2_long0 %>%
    dplyr::group_by(gene_name, stage, rep, metric) %>%
    dplyr::summarise(
      value = {
        vv <- value
        vv2 <- vv[!is.na(vv)]
        if (length(vv2) == 0) NA_real_ else vv2[1]
      },
      .groups = "drop"
    )
  
  xiong_rep_expr_long <- tab2_long %>%
    tidyr::pivot_wider(
      names_from = metric,
      values_from = value
    ) %>%
    dplyr::mutate(
      stage = dplyr::recode(stage, "mES" = "mESC"),
      stage = factor(stage, levels = stage_order)
    ) %>%
    dplyr::arrange(gene_name, stage, rep) %>%
    data.table::as.data.table()
  
  for (cc in intersect(c("RPF", "RNA"), names(xiong_rep_expr_long))) {
    xiong_rep_expr_long[, (cc) := as.numeric(get(cc))]
  }
  
  xiong_rep_expr_long[, TE := (RPF + pseudo) / (RNA + pseudo)]
  
  # -----------------------------
  # stage means from rep
  # -----------------------------
  xiong_stage_from_rep <- xiong_rep_expr_long[
    ,
    .(
      RPF_mean = mean(RPF, na.rm = TRUE),
      RNA_mean = mean(RNA, na.rm = TRUE),
      TE_mean  = mean(TE,  na.rm = TRUE),
      n_rep    = data.table::uniqueN(rep)
    ),
    by = .(gene_name, stage)
  ][order(gene_name, stage)]
  
  xiong_stage_compare <- merge(
    xiong_stage_expr_long,
    xiong_stage_from_rep,
    by = c("gene_name", "stage"),
    all = TRUE
  )
  
  summary_stage <- xiong_stage_expr_long[
    ,
    .(
      n_gene = data.table::uniqueN(gene_name),
      n_RPF_nonNA = sum(!is.na(RPF)),
      n_RNA_nonNA = sum(!is.na(RNA)),
      n_TE_nonNA  = sum(!is.na(TE))
    ),
    by = .(stage)
  ][order(stage)]
  
  summary_rep <- xiong_rep_expr_long[
    ,
    .(
      n_gene = data.table::uniqueN(gene_name),
      n_row = .N,
      n_RPF_nonNA = sum(!is.na(RPF)),
      n_RNA_nonNA = sum(!is.na(RNA))
    ),
    by = .(stage, rep)
  ][order(stage, rep)]
  
  # -----------------------------
  # write outputs
  # -----------------------------
  if (isTRUE(write_table) && !is.null(outdir_tab)) {
    data.table::fwrite(tab1_dup_key, file.path(outdir_tab, "xiong_sheet1_duplicated_keys.tsv"), sep = "\t")
    data.table::fwrite(tab2_dup_key, file.path(outdir_tab, "xiong_sheet2_duplicated_keys.tsv"), sep = "\t")
    
    data.table::fwrite(xiong_stage_expr_long, file.path(outdir_tab, "xiong_stage_expr_long.tsv"), sep = "\t")
    data.table::fwrite(xiong_rep_expr_long,   file.path(outdir_tab, "xiong_rep_expr_long.tsv"), sep = "\t")
    data.table::fwrite(xiong_stage_from_rep,  file.path(outdir_tab, "xiong_stage_from_rep.tsv"), sep = "\t")
    data.table::fwrite(xiong_stage_compare,   file.path(outdir_tab, "xiong_stage_compare.tsv"), sep = "\t")
    data.table::fwrite(summary_stage,         file.path(outdir_tab, "xiong_stage_summary.tsv"), sep = "\t")
    data.table::fwrite(summary_rep,           file.path(outdir_tab, "xiong_rep_summary.tsv"), sep = "\t")
  }
  
  if (isTRUE(write_rds) && !is.null(outdir_rds)) {
    saveRDS(xiong_stage_expr_long, file.path(outdir_rds, "xiong_stage_expr_long.rds"))
    saveRDS(xiong_rep_expr_long,   file.path(outdir_rds, "xiong_rep_expr_long.rds"))
    saveRDS(xiong_stage_from_rep,  file.path(outdir_rds, "xiong_stage_from_rep.rds"))
    saveRDS(xiong_stage_compare,   file.path(outdir_rds, "xiong_stage_compare.rds"))
    saveRDS(summary_stage,         file.path(outdir_rds, "xiong_stage_summary.rds"))
    saveRDS(summary_rep,           file.path(outdir_rds, "xiong_rep_summary.rds"))
    saveRDS(tab1_dup_key,          file.path(outdir_rds, "xiong_sheet1_duplicated_keys.rds"))
    saveRDS(tab2_dup_key,          file.path(outdir_rds, "xiong_sheet2_duplicated_keys.rds"))
  }
  
  return(list(
    tab1_wide = tab1_wide,
    tab2_wide = tab2_wide,
    xiong_stage_expr_long = xiong_stage_expr_long,
    xiong_rep_expr_long = xiong_rep_expr_long,
    xiong_stage_from_rep = xiong_stage_from_rep,
    xiong_stage_compare = xiong_stage_compare,
    summary_stage = summary_stage,
    summary_rep = summary_rep,
    tab1_dup_key = tab1_dup_key,
    tab2_dup_key = tab2_dup_key
  ))
}