plot_pairwise <- function(
    dt_list,
    outfile_prefix = "pairwise_plot",
    scale_to_percent = FALSE
){
  library(data.table)
  library(ggplot2)
  library(GGally)
  library(ggpointdensity)  # if needed
  
  n_sample <- length(dt_list)
  
  message("Detected ", n_sample, " dataset(s).")
  
  ## ==== 共同参数 ====
  xr <- if (scale_to_percent) c(0,100) else c(0,1)
  adjust_k <- 2
  pt_size  <- 0.25
  txt_size <- 5
  
  
  ## =====================================================================
  ## ==== 1) 只有一个样本：单变量分布图 ====
  ## =====================================================================
  if (n_sample == 1) {
    nm <- names(dt_list)[1]
    df <- data.frame(value = dt_list[[1]]$Ratio)
    df <- df[complete.cases(df), ]
    if (scale_to_percent) df$value <- df$value * 100
    
    p_single <- ggplot(df, aes(value)) +
      geom_histogram(bins = 50, fill = "#3498DB", color = "white") +
      theme_minimal(base_size = 14) +
      labs(
        title = paste0("Distribution of ", nm),
        x = nm,
        y = "Count"
      )
    
    out <- paste0(outfile_prefix, "_single.pdf")
    ggsave(out, p_single, width = 5, height = 4)
    message("Saved: ", out)
    
    return(p_single)
  }
  
  
  ## =====================================================================
  ## ==== 2) 两个样本：散点 + 相关性图 ====
  ## =====================================================================
  if (n_sample == 2) {
    
    nm1 <- names(dt_list)[1]
    nm2 <- names(dt_list)[2]
    
    df <- merge(
      dt_list[[1]][, .(uni_sites, v1 = Ratio)],
      dt_list[[2]][, .(uni_sites,  v2 = Ratio)],
      by = "uni_sites"
    )
    df <- df[complete.cases(df), ]
    if (scale_to_percent) df[, `:=`(v1 = v1*100, v2 = v2*100)]
    
    r_val <- suppressWarnings(cor(df$v1, df$v2))
    
    p_two <- ggplot(df, aes(v1, v2)) +
      geom_pointdensity(adjust = adjust_k, size = pt_size) +
      scale_color_distiller(palette="RdBu", direction=1) +
      geom_abline(slope=1, intercept=0, linetype=2) +
      annotate("text", x = Inf, y = -Inf,
               hjust = 1.2, vjust = -1.2,
               label = sprintf("r = %.3f", r_val),
               fontface="bold", size=5) +
      theme_classic(base_size=14) +
      theme(legend.position = "none") +
      labs(title = paste(nm1, "vs", nm2),
           x = nm1, y = nm2)
    
    out <- paste0(outfile_prefix, "_two.pdf")
    ggsave(out, p_two, width = 5, height = 5)
    message("Saved: ", out)
    
    return(p_two)
  }
  
  
  ## =====================================================================
  ## ==== 3) >= 3 样本：成对 ggpairs 图 ====
  ## =====================================================================
  
  ## ==== 生成 wide X matrix ====
  lvl_list <- lapply(names(dt_list), function(nm){
    dt <- dt_list[[nm]][, .(uni_sites, Ratio)]
    setnames(dt, "Ratio", nm)
    dt
  })
  wide_dt <- Reduce(function(x,y) merge(x,y,by="uni_sites",all=TRUE), lvl_list)
  X <- as.data.frame(wide_dt[, -1, with=FALSE])
  
  ## ==== 下三角 ====
  lower_fun <- function(data, mapping, ...){
    x <- GGally::eval_data_col(data, mapping$x)
    y <- GGally::eval_data_col(data, mapping$y)
    df <- data.frame(x=x, y=y)
    df <- df[complete.cases(df), ]
    if (scale_to_percent) { df$x <- df$x * 100; df$y <- df$y * 100 }
    n_intersect <- nrow(df)
    
    ggplot(df, aes(x, y)) +
      geom_pointdensity(method="neighbors", adjust=adjust_k, size=pt_size) +
      scale_color_distiller(palette = "RdBu", direction = -1) +
      geom_abline(slope = 1, intercept = 0, linetype = 2) +
      annotate("text",
               x = xr[1] + 0.08*diff(xr),
               y = xr[2] - 0.08*diff(xr),
               label = paste0("n = ", format(n_intersect, big.mark=",")),
               size = 3.2, fontface = "bold", hjust = 0) +
      coord_equal(xlim=xr, ylim=xr, expand=FALSE) +
      theme_void() +
      theme(
        legend.position = "none",
        aspect.ratio = 1,
        panel.border = element_rect(color="black", fill=NA, linewidth=0.4)
      )
  }
  
  ## ==== 上三角 ====
  upper_fun <- function(data, mapping, ...){
    x <- GGally::eval_data_col(data, mapping$x)
    y <- GGally::eval_data_col(data, mapping$y)
    df <- data.frame(x=x, y=y)
    df <- df[complete.cases(df), ]
    if (scale_to_percent) { df$x <- df$x * 100; df$y <- df$y * 100 }
    r <- suppressWarnings(cor(df$x, df$y))
    
    ggplot() +
      geom_blank() +
      coord_equal(xlim=xr, ylim=xr, expand=FALSE) +
      annotate("text",
               x = mean(xr), y = mean(xr),
               label = sprintf("r = %.3f", r),
               color="#C0392B", fontface="bold", size=txt_size) +
      theme_void() +
      theme(
        aspect.ratio = 1,
        panel.border = element_rect(color="black", fill=NA, linewidth=0.4)
      )
  }
  
  ## ==== 对角 ====
  diag_fun <- function(data, mapping, ...){
    ggplot() + geom_blank() +
      coord_equal(xlim=xr, ylim=xr, expand=FALSE) +
      theme_void() +
      theme(
        aspect.ratio = 1,
        panel.border = element_rect(color="black", fill=NA, linewidth=0.4)
      )
  }
  
  ## ==== 绘制 ggpairs ====
  p_square <- ggpairs(
    X,
    upper = list(continuous = upper_fun),
    lower = list(continuous = lower_fun),
    diag  = list(continuous = diag_fun),
    progress = FALSE
  ) +
    theme(
      panel.spacing = unit(0.05, "lines"),
      strip.background = element_rect(fill = "white"),
      strip.text = element_text(size = 12, face = "bold")
    )
  
  k <- ncol(X)
  out <- paste0(outfile_prefix, "_square.pdf")
  ggsave(out, p_square,
         width = max(5, 1.8 * k),
         height = max(5, 1.8 * k))
  message("Saved: ", out)
  
  return(p_square)
}
