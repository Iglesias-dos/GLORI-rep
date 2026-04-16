# =========================================================
# addon_30_glori_publicRNA_correlation.R
# =========================================================
# 功能：
# 1. 读取 GLORI-derived gene FPKM 表
# 2. 与公共 RNA 数据 mii_RNA_dt 按 Geneid 取交集
# 3. 去掉“GLORI 全0 且 公共 RNA 全0”的基因
# 4. 计算样本相关性
# 5. 输出两个相关性热图：
#    (1) 全样本相关性热图
#    (2) GLORI vs 公共 RNA 交叉相关性热图
#
# 热图设置：
# - 格子中显示相关系数数值
# - color bar 固定为 0.2 ~ 1
# - 小于 0.2 的值按 0.2 着色，但格子数字仍显示真实值
# =========================================================

suppressPackageStartupMessages({
  library(data.table)
  library(pheatmap)
})

# ---------------------------------------------------------
# 读取并整理 GLORI FPKM
# 输入：
#   glori_file: GLORI-derived FPKM 文件路径
# 输出：
#   Geneid + 各 GLORI 样本表达矩阵
# ---------------------------------------------------------
.read_glori_fpkm <- function(glori_file) {
  glori_dt <- fread(glori_file)
  
  stopifnot("Geneid" %in% colnames(glori_dt))
  stopifnot("Length" %in% colnames(glori_dt))
  
  sample_cols_glori <- setdiff(colnames(glori_dt), c("Geneid", "Length"))
  if (length(sample_cols_glori) == 0) {
    stop("GLORI 文件中未检测到样本列。")
  }
  
  short_names <- basename(sample_cols_glori)
  short_names <- sub("_2_body_clean_treated_merged.sorted.bam$", "", short_names)
  short_names <- paste0(short_names, "_GLORI")
  
  setnames(glori_dt, old = sample_cols_glori, new = short_names)
  
  glori_dt <- glori_dt[, c("Geneid", short_names), with = FALSE]
  return(glori_dt)
}

# ---------------------------------------------------------
# 整理公共 RNA 数据
# 输入：
#   mii_RNA_dt: 已存在环境中的公共 RNA 表达矩阵
# 输出：
#   Geneid + 各公共 RNA 样本表达矩阵
# ---------------------------------------------------------
.read_public_rna <- function(mii_RNA_dt) {
  rna_dt <- as.data.table(mii_RNA_dt)
  
  stopifnot("Geneid" %in% colnames(rna_dt))
  
  rna_sample_cols <- setdiff(colnames(rna_dt), "Geneid")
  if (length(rna_sample_cols) == 0) {
    stop("公共 RNA 数据中未检测到样本列。")
  }
  
  new_rna_names <- paste0(rna_sample_cols, "_PUBRNA")
  setnames(rna_dt, old = rna_sample_cols, new = new_rna_names)
  
  return(rna_dt)
}

# ---------------------------------------------------------
# 合并并过滤
# 处理逻辑：
#   1. 按 Geneid 取交集
#   2. 去掉“GLORI 全0 且 公共 RNA 全0”的基因
# 输出：
#   merged_dt: 合并后的表达表
#   glori_value_cols: GLORI 样本列名
#   rna_value_cols: 公共 RNA 样本列名
# ---------------------------------------------------------
.merge_and_filter <- function(glori_dt, rna_dt) {
  common_genes <- intersect(glori_dt$Geneid, rna_dt$Geneid)
  if (length(common_genes) == 0) {
    stop("GLORI 与公共 RNA 数据没有 Geneid 交集。")
  }
  
  glori_sub <- glori_dt[Geneid %in% common_genes]
  rna_sub   <- rna_dt[Geneid %in% common_genes]
  
  merged_dt <- merge(glori_sub, rna_sub, by = "Geneid")
  
  glori_value_cols <- grep("_GLORI$", colnames(merged_dt), value = TRUE)
  rna_value_cols   <- grep("_PUBRNA$", colnames(merged_dt), value = TRUE)
  
  glori_mat <- as.matrix(merged_dt[, glori_value_cols, with = FALSE])
  rna_mat   <- as.matrix(merged_dt[, rna_value_cols, with = FALSE])
  
  mode(glori_mat) <- "numeric"
  mode(rna_mat) <- "numeric"
  
  keep <- !((rowSums(glori_mat != 0) == 0) & (rowSums(rna_mat != 0) == 0))
  merged_dt <- merged_dt[keep]
  
  if (nrow(merged_dt) == 0) {
    stop("过滤后没有剩余基因。")
  }
  
  return(list(
    merged_dt = merged_dt,
    glori_value_cols = glori_value_cols,
    rna_value_cols = rna_value_cols
  ))
}

# ---------------------------------------------------------
# 绘制相关性热图
# 说明：
#   - 格子中显示真实相关系数
#   - 着色范围固定 0.2 ~ 1
#   - 小于0.2的值按0.2着色
# ---------------------------------------------------------
.make_cor_heatmap <- function(mat,
                              outfile,
                              main,
                              annotation_col = NULL,
                              annotation_row = NULL,
                              width = 8,
                              height = 7) {
  mat_plot <- mat
  mat_plot[mat_plot < 0.2] <- 0.2
  mat_plot[mat_plot > 1] <- 1
  
  breaks <- seq(0.2, 1, length.out = 101)
  
  pdf(outfile, width = width, height = height)
  pheatmap(
    mat_plot,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    annotation_col = annotation_col,
    annotation_row = annotation_row,
    border_color = NA,
    main = main,
    display_numbers = matrix(sprintf("%.2f", mat), nrow = nrow(mat)),
    number_color = "black",
    fontsize_number = 10,
    color = colorRampPalette(c("white", "#FDD0A2", "#FC8D59", "#D7301F"))(100),
    breaks = breaks,
    legend_breaks = c(0.2, 0.4, 0.6, 0.8, 1.0),
    legend_labels = c("0.2", "0.4", "0.6", "0.8", "1.0")
  )
  dev.off()
}

# ---------------------------------------------------------
# 主函数
# 输入：
#   mii_RNA_dt : 公共 RNA 表达表
#   glori_file : GLORI FPKM 文件
#   outdir     : 输出目录
#   cor_method : 相关性方法，默认 spearman
#
# 输出：
#   返回一个 list，包括：
#   - merged_dt
#   - cor_mat
#   - cross_cor_mat
#   - glori_value_cols
#   - rna_value_cols
# ---------------------------------------------------------
run_addon_30_glori_publicRNA_correlation <- function(
    mii_RNA_dt,
    glori_file = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/data_mii/mouse_mii_batch9_gene_FPKM.txt",
    outdir = "/home/yuyu/Desktop/m6A/m6A_analysis/mouse_m6A_analysis/data_mii",
    cor_method = "spearman"
) {
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
  
  # 1. 读取数据
  glori_dt <- .read_glori_fpkm(glori_file)
  rna_dt   <- .read_public_rna(mii_RNA_dt)
  
  # 2. 合并与过滤
  merged_res <- .merge_and_filter(glori_dt, rna_dt)
  merged_dt <- merged_res$merged_dt
  glori_value_cols <- merged_res$glori_value_cols
  rna_value_cols   <- merged_res$rna_value_cols
  
  # 3. 全样本相关矩阵
  expr_cols <- c(glori_value_cols, rna_value_cols)
  expr_mat <- as.matrix(merged_dt[, expr_cols, with = FALSE])
  mode(expr_mat) <- "numeric"
  rownames(expr_mat) <- merged_dt$Geneid
  
  cor_mat <- cor(
    expr_mat,
    method = cor_method,
    use = "pairwise.complete.obs"
  )
  
  ann_col <- data.frame(
    DataType = c(
      rep("GLORI_FPKM", length(glori_value_cols)),
      rep("Public_RNA", length(rna_value_cols))
    )
  )
  rownames(ann_col) <- colnames(cor_mat)
  
  # 4. GLORI vs 公共 RNA 交叉相关矩阵
  glori_mat2 <- as.matrix(merged_dt[, glori_value_cols, with = FALSE])
  rna_mat2   <- as.matrix(merged_dt[, rna_value_cols, with = FALSE])
  mode(glori_mat2) <- "numeric"
  mode(rna_mat2) <- "numeric"
  
  cross_cor_mat <- cor(
    glori_mat2,
    rna_mat2,
    method = cor_method,
    use = "pairwise.complete.obs"
  )
  
  # 5. 输出表格
  fwrite(
    merged_dt,
    file.path(outdir, "merged_glori_publicRNA_for_correlation.txt"),
    sep = "\t"
  )
  
  write.table(
    cor_mat,
    file = file.path(outdir, "glori_publicRNA_correlation_matrix.txt"),
    sep = "\t",
    quote = FALSE,
    col.names = NA
  )
  
  write.table(
    cross_cor_mat,
    file = file.path(outdir, "glori_vs_publicRNA_cross_correlation_matrix.txt"),
    sep = "\t",
    quote = FALSE,
    col.names = NA
  )
  
  # 6. 输出热图
  .make_cor_heatmap(
    mat = cor_mat,
    outfile = file.path(outdir, "glori_publicRNA_correlation_heatmap.pdf"),
    main = "Sample correlation heatmap",
    annotation_col = ann_col,
    annotation_row = ann_col,
    width = 8,
    height = 7
  )
  
  .make_cor_heatmap(
    mat = cross_cor_mat,
    outfile = file.path(outdir, "glori_vs_publicRNA_cross_correlation_heatmap.pdf"),
    main = "GLORI vs public RNA correlation",
    width = 5,
    height = 4
  )
  
  return(list(
    merged_dt = merged_dt,
    cor_mat = cor_mat,
    cross_cor_mat = cross_cor_mat,
    glori_value_cols = glori_value_cols,
    rna_value_cols = rna_value_cols
  ))
}