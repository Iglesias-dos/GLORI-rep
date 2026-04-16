# 22_make_glori_gene_stage_summary.R
# ---------------------------------------------------------
# Build GLORI gene-stage summary from:
# 1) stage consensus sites
# 2) tx annotation long tables
# ---------------------------------------------------------

# 22_make_glori_gene_stage_summary.R
# ---------------------------------------------------------
# 功能：
# 从当前 GLORI 项目已有的 stage-level 共识位点结果与 transcript 注释结果中，
# 构建一个可用于后续与 RIBO-lite（Xiong.GSE165782）进行联合分析的
# gene-stage 层级汇总表。
#
# ---------------------------------------------------------
# 【一、为什么需要这个脚本】
# 当前 GLORI 侧的核心数据主要仍然是 site-level（位点层级）：
# 1）stage consensus sites：每行是一个 stage 中保留下来的高置信 m6A 位点
# 2）tx_annot_long：每行是一个 transcript-space 注释行，可能同一个 site_id 对应多行
#
# 但 RIBO-lite 主表 res_21$xiong_stage_expr_long 是 gene-stage 层级：
# 每行 = 一个 gene 在一个 stage 的 RPF / RNA / TE 汇总值。
#
# 因此，在做 GLORI × RIBO-lite 联合分析之前，
# 必须先把 GLORI 从 site-level 聚合到 gene-stage level。
#
# 本脚本的目的就是生成这张标准化的 GLORI gene-stage summary 表，
# 作为后续所有联合分析的基础输入。
#
# ---------------------------------------------------------
# 【二、输入是什么】
# 本脚本需要两个来源的 GLORI 数据：
#
# 1）stage consensus sites
# 路径形式：
#   results/stage_consensus/min_reps_2/<stage>.consensus_sites.tsv
#
# 每行表示：
#   一个 stage 内保留下来的高置信共识 site
#
# 常用列：
#   - stage
#   - site_id
#   - Gene_input
#   - mean_m6A_lvl
#   - median_m6A_lvl（如果存在）
#   - Chr
#   - Sites
#   - Strand_input
#
# 2）transcript annotation long table
# 路径形式：
#   results/tx_annot/<stage>/tx_annot_long.tsv.gz
#
# 每行表示：
#   一个 site 在 transcript 空间上的一条注释记录
#
# 常用列：
#   - site_id
#   - Gene_input
#   - stage
#   - region
#   - is_drach
#   - 以及其他 transcript 注释字段
#
# 注意：
# tx_annot_long 是“长表”，同一个 site_id 可能会对应多个 transcript 注释行，
# 因此不能直接按行数统计 site 数，必须先做 site-level 去重。
#
# ---------------------------------------------------------
# 【三、输出是什么】
# 本脚本的核心输出是：
#
# 1）glori_gene_stage_summary.tsv / .rds
# 每行 = 一个 gene 在一个 stage 的 GLORI 汇总结果
#
# 推荐字段包括：
#   - gene_name
#   - stage
#   - n_consensus_sites
#   - mean_m6A_lvl
#   - median_m6A_lvl
#   - has_glori_site
#   - n_5UTR_sites
#   - n_CDS_sites
#   - n_3UTR_sites
#   - has_drach_site
#   - frac_5UTR_sites
#   - frac_CDS_sites
#   - frac_3UTR_sites
#
# 这张表是后续与：
#   res_21$xiong_stage_expr_long
# 按 (gene_name, stage) 联合的主表。
#
# 2）glori_site_annotation_dedup.tsv / .rds
# 每行 = 一个 (stage, site_id) 去重后的 site-level 注释结果
#
# 主要用于：
#   - 回溯 site-level 注释结果
#   - 检查 region / motif 赋值过程
#   - 后续补充更复杂的 site-level 分析
#
# ---------------------------------------------------------
# 【四、本脚本每一步在做什么】
#
# Step 1. 逐个 stage 读取 stage consensus sites 表
# 目的：
#   获取每个 stage 内高置信 site 的基准集合，
#   并提取这些 site 所属基因及其 stage-level m6A 强度信息。
#
# Step 2. 逐个 stage 读取 tx_annot_long 表
# 目的：
#   获取每个 site 的 transcript-space 注释信息，
#   主要用于后续统计：
#   - 位点落在 5UTR / CDS / 3UTR 的数量
#   - 是否存在 DRACH motif
#
# Step 3. 标准化 gene 列
# 目的：
#   将不同输入表中的 Gene_input 统一映射到 gene_name，
#   便于后续统一按 (gene_name, stage) 聚合和 merge。
#
# Step 4. 从 consensus sites 表构建 gene-stage burden 表
# 目的：
#   在 gene-stage 层级统计 GLORI burden，得到：
#   - n_consensus_sites
#   - mean_m6A_lvl
#   - median_m6A_lvl
#   - has_glori_site
#
# Step 5. 从 tx_annot_long 表做 site-level 去重
# 目的：
#   同一个 site_id 在 tx_annot_long 中可能有多条 transcript 注释，
#   需要先压缩成每个 (stage, site_id) 一行，
#   再统计 region 和 motif burden。
#
# Step 6. 基于去重后的 site-level 注释，构建 gene-stage region/motif 汇总表
# 目的：
#   得到每个 gene 在每个 stage 的：
#   - n_5UTR_sites
#   - n_CDS_sites
#   - n_3UTR_sites
#   - has_drach_site
#
# Step 7. 合并 burden 与注释结果，形成最终 gene-stage summary
# 目的：
#   将共识位点数量、m6A 强度、region 组成、motif 信息
#   统一整合到一张可直接用于联合分析的 gene-stage 表中。
#
# Step 8. 计算 region 比例
# 目的：
#   将绝对 site 数进一步转为组成比例，便于后续分析：
#   - frac_5UTR_sites
#   - frac_CDS_sites
#   - frac_3UTR_sites
#
# ---------------------------------------------------------
# 【五、当前统计口径是什么】
#
# 1）site burden 的统计基准
# 当前使用 stage consensus sites 作为 site 基准。
# 也就是说：
#   n_consensus_sites 统计的是某个 gene 在某个 stage 中
#   被保留为高置信共识位点的唯一 site_id 数目。
#
# 因此，这里的 burden 是“stage consensus burden”，
# 不是原始 sample-level site 数，也不是 tx_annot 行数。
#
# 2）m6A 强度的统计口径
# 当前默认基于 consensus site 表中的 mean_m6A_lvl 进行聚合：
#   - mean_m6A_lvl：同一 gene-stage 内各共识位点 mean_m6A_lvl 的平均值
#   - median_m6A_lvl：同一 gene-stage 内各共识位点 mean_m6A_lvl 的中位数
#
# 注意：
# 这里的 median_m6A_lvl 当前是“对 site 的 mean_m6A_lvl 再取中位数”，
# 并不是直接使用原表中单个位点的 median_m6A_lvl 列。
#
# 3）region 的统计口径
# region 信息来自 tx_annot_long。
# 由于同一个 site_id 可能对应多个 transcript 注释行，
# 当前先将每个 (stage, site_id) 压缩为一条注释记录，再分配一个 region。
#
# 当前 region 赋值采用优先级规则：
#   5UTR > CDS > 3UTR > other
#
# 即：
# 若一个 site 在不同 transcript 注释中同时落在多个 region，
# 则优先赋给 5UTR；若无 5UTR 则赋给 CDS；再无则赋给 3UTR；
# 若都不在，则保留其他第一个可用值。
#
# 因此，当前 region 统计是“site-level 单一 region 归属口径”，
# 而不是“一个 site 同时计入多个 region”的口径。
#
# 4）motif 的统计口径
# has_drach_site 统计的是：
#   某个 gene 在某个 stage 是否至少存在一个 site 被标记为 DRACH。
#
# 当前是布尔口径（TRUE/FALSE），
# 不是 DRACH site 的数量，也不是 DRACH site 比例。
#
# 5）缺失值填充口径
# 对于 merge 后没有对应记录的 gene-stage：
#   - has_glori_site 缺失填 FALSE
#   - n_consensus_sites 缺失填 0
#   - n_5UTR_sites / n_CDS_sites / n_3UTR_sites 缺失填 0
#   - has_drach_site 缺失填 FALSE
#
# region 比例：
#   仅在 n_consensus_sites > 0 时计算；
#   若 n_consensus_sites == 0，则 frac_* 记为 NA。
#
# ---------------------------------------------------------
# 【六、当前结果适合做什么】
# 生成 glori_gene_stage_summary 后，可以直接用于以下 gene-stage 层级分析：
#
# 1）与 RIBO-lite 主表 res_21$xiong_stage_expr_long 按 (gene_name, stage) 联合
# 2）比较 GLORI gene vs non-GLORI gene 的 RPF / RNA / TE 差异
# 3）分析 n_consensus_sites 与 RPF / RNA / TE 的相关性
# 4）分析 region burden / motif burden 是否与翻译层变化相关
#
# ---------------------------------------------------------
# 【七、当前结果不直接等同于什么】
# 1）它不是 sample-level GLORI 汇总表
# 2）它不是 transcript-level 汇总表
# 3）它不是 site-level 差异分析表
# 4）它不直接区分“未检测到”与“不可检测”的全部背景情况
#
# 如果后续需要更严格的背景定义、replicate-level 验证或 site-level 建模，
# 需要再补充相应模块。
# ---------------------------------------------------------


run_22_make_glori_gene_stage_summary <- function(
    stages,
    consensus_dir,
    tx_annot_dir,
    outdir_tab = NULL,
    outdir_rds = NULL,
    write_table = TRUE,
    write_rds = TRUE
) {
  pkgs <- c("data.table")
  for (pkg in pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package '", pkg, "' is required.")
    }
  }
  
  if (!is.null(outdir_tab) && !dir.exists(outdir_tab)) {
    dir.create(outdir_tab, recursive = TRUE, showWarnings = FALSE)
  }
  if (!is.null(outdir_rds) && !dir.exists(outdir_rds)) {
    dir.create(outdir_rds, recursive = TRUE, showWarnings = FALSE)
  }
  
  dt_cons_all <- list()
  dt_annot_all <- list()
  
  # -----------------------------
  # helper: region priority
  # -----------------------------
  region_priority <- c("5UTR", "CDS", "3UTR")
  
  pick_region <- function(x) {
    x <- unique(na.omit(as.character(x)))
    hit <- region_priority[region_priority %in% x]
    if (length(hit) > 0) return(hit[1])
    if (length(x) == 0) return(NA_character_)
    x[1]
  }
  
  for (st in stages) {
    f_cons <- file.path(consensus_dir, paste0(st, ".consensus_sites.tsv"))
    f_annot <- file.path(tx_annot_dir, st, "tx_annot_long.tsv.gz")
    
    if (!file.exists(f_cons)) {
      warning("Missing consensus file: ", f_cons)
      next
    }
    if (!file.exists(f_annot)) {
      warning("Missing tx_annot file: ", f_annot)
      next
    }
    
    dt_cons <- data.table::fread(f_cons)
    dt_annot <- data.table::fread(f_annot)
    
    dt_cons[, stage := st]
    dt_annot[, stage := st]
    
    dt_cons_all[[st]] <- dt_cons
    dt_annot_all[[st]] <- dt_annot
  }
  
  dt_cons_all <- data.table::rbindlist(dt_cons_all, fill = TRUE)
  dt_annot_all <- data.table::rbindlist(dt_annot_all, fill = TRUE)
  
  # -----------------------------
  # standardize gene column
  # -----------------------------
  if (!"gene_name" %in% names(dt_cons_all)) {
    if ("Gene_input" %in% names(dt_cons_all)) {
      dt_cons_all[, gene_name := Gene_input]
    } else {
      stop("No gene column found in consensus table.")
    }
  }
  
  if (!"gene_name" %in% names(dt_annot_all)) {
    if ("Gene_input" %in% names(dt_annot_all)) {
      dt_annot_all[, gene_name := Gene_input]
    } else {
      stop("No gene column found in tx_annot table.")
    }
  }
  
  # -----------------------------
  # 1) gene-stage burden from consensus
  # -----------------------------
  cons_gene_stage <- dt_cons_all[
    ,
    .(
      n_consensus_sites = data.table::uniqueN(site_id),
      mean_m6A_lvl = mean(mean_m6A_lvl, na.rm = TRUE),
      median_m6A_lvl = stats::median(mean_m6A_lvl, na.rm = TRUE),
      has_glori_site = TRUE
    ),
    by = .(gene_name, stage)
  ]
  
  # -----------------------------
  # 2) deduplicate tx annotation to site-level
  # each (stage, site_id) -> one row
  # -----------------------------
  annot_site_dedup <- dt_annot_all[
    ,
    .(
      gene_name = data.table::first(na.omit(gene_name)),
      region = pick_region(region),
      is_drach = any(is_drach %in% c(TRUE, 1, "TRUE", "True"), na.rm = TRUE)
    ),
    by = .(stage, site_id)
  ]
  
  # -----------------------------
  # 3) region / motif burden to gene-stage
  # -----------------------------
  annot_gene_stage <- annot_site_dedup[
    ,
    .(
      n_5UTR_sites = sum(region == "5UTR", na.rm = TRUE),
      n_CDS_sites  = sum(region == "CDS",  na.rm = TRUE),
      n_3UTR_sites = sum(region == "3UTR", na.rm = TRUE),
      has_drach_site = any(is_drach, na.rm = TRUE)
    ),
    by = .(gene_name, stage)
  ]
  
  # -----------------------------
  # 4) merge to gene-stage summary
  # -----------------------------
  glori_gene_stage_summary <- merge(
    cons_gene_stage,
    annot_gene_stage,
    by = c("gene_name", "stage"),
    all = TRUE
  )
  
  glori_gene_stage_summary[is.na(has_glori_site), has_glori_site := FALSE]
  glori_gene_stage_summary[is.na(n_consensus_sites), n_consensus_sites := 0L]
  glori_gene_stage_summary[is.na(n_5UTR_sites), n_5UTR_sites := 0L]
  glori_gene_stage_summary[is.na(n_CDS_sites),  n_CDS_sites  := 0L]
  glori_gene_stage_summary[is.na(n_3UTR_sites), n_3UTR_sites := 0L]
  glori_gene_stage_summary[is.na(has_drach_site), has_drach_site := FALSE]
  
  glori_gene_stage_summary[
    ,
    `:=`(
      frac_5UTR_sites = fifelse(n_consensus_sites > 0, n_5UTR_sites / n_consensus_sites, NA_real_),
      frac_CDS_sites  = fifelse(n_consensus_sites > 0, n_CDS_sites  / n_consensus_sites, NA_real_),
      frac_3UTR_sites = fifelse(n_consensus_sites > 0, n_3UTR_sites / n_consensus_sites, NA_real_)
    )
  ]
  
  data.table::setorder(glori_gene_stage_summary, stage, gene_name)
  
  # -----------------------------
  # write
  # -----------------------------
  if (isTRUE(write_table) && !is.null(outdir_tab)) {
    data.table::fwrite(
      glori_gene_stage_summary,
      file.path(outdir_tab, "glori_gene_stage_summary.tsv"),
      sep = "\t"
    )
    data.table::fwrite(
      annot_site_dedup,
      file.path(outdir_tab, "glori_site_annotation_dedup.tsv"),
      sep = "\t"
    )
  }
  
  if (isTRUE(write_rds) && !is.null(outdir_rds)) {
    saveRDS(
      glori_gene_stage_summary,
      file.path(outdir_rds, "glori_gene_stage_summary.rds")
    )
    saveRDS(
      annot_site_dedup,
      file.path(outdir_rds, "glori_site_annotation_dedup.rds")
    )
  }
  
  return(list(
    glori_gene_stage_summary = glori_gene_stage_summary,
    annot_site_dedup = annot_site_dedup,
    cons_gene_stage = cons_gene_stage,
    annot_gene_stage = annot_gene_stage
  ))
}