# =============================================================================
# Visium HD Tonsil | Stage 8: GC vs Outside_ROI AICDA+ B-cell QC and analysis
# 接续已完成 FINAL 的 v6；直接读取 v6 输出，不需要重新导入 H5/GeoJSON。
# 目标：检查分组、汇总细胞数、按 GC 多边形统计、H&E 空间显示、可选探索性 DE。
#
# IMPORTANT:
# - Outside_ROI = 不在已画出的 GC/Unknown 内，不代表已被病理验证的 Non-GC。
# - Unknown 和 No_coordinate 一律不能进入主要比较。
# - 单张组织切片的单细胞 FindMarkers 只能作为探索性分析，不能替代生物学重复。
# =============================================================================

# =========================== Stage 8.0 | 配置 ================================
root <- normalizePath(Sys.getenv("VISIUM_DATA_ROOT", unset = "data/raw"), mustWork = TRUE)
v6dir <- file.path(root, "GC_ROI_Results_v6")
outdir <- file.path(v6dir, "Stage8_AICDA_B_analysis")
full_rds <- file.path(v6dir, "VisiumHD_Tonsil_GC_annotated_v6.rds")
roi_rds  <- file.path(v6dir, "QuPath_26_ROI_hires_v6.rds")

# 默认不进行 DE；必须先检查 B-cell 标签和两组细胞数量。
RUN_EXPLORATORY_DE <- FALSE
B_LABELS_REVIEWED <- FALSE
MIN_CELLS_PER_GROUP <- 30L

az_lib <- Sys.getenv("VISIUM_R_LIB", unset = "")
if (nzchar(az_lib) && dir.exists(az_lib)) .libPaths(unique(c(az_lib, .libPaths())))

for (pkg in c("Seurat", "ggplot2", "sf")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("缺少 R 包：", pkg)
  }
}
library(Seurat)
library(ggplot2)

if (!file.exists(full_rds)) {
  stop("未找到 v6 FINAL 输出：\n", full_rds,
       "\n请确认 v6 的 RUN_MODE='FINAL' 已经跑完。");
}
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
cat("\nStage 8.0 | 读取 v6 已标注对象...\n")
tonsil <- readRDS(full_rds)
DefaultAssay(tonsil) <- "Spatial.Polygons"

# ===================== Stage 8.1 | 分组和元数据自检 ===========================
cat("\nStage 8.1 | 校验 AICDA / B-cell / ROI 标签...\n")
needed <- c("ROI_zone_v6", "GC_polygon_id_v6", "AICDA_UMI",
            "AICDA_detected", "Is_Bcell", "Az_coarse", "AICDA_B_group_v6")
meta <- tonsil[[]]
absent <- setdiff(needed, colnames(meta))
if (length(absent)) stop("v6 输出缺少字段：", paste(absent, collapse = ", "))
stopifnot(identical(rownames(meta), colnames(tonsil)))
stopifnot("slice1.polygons" %in% Images(tonsil))

region <- as.character(meta$ROI_zone_v6)
expected_groups <- c("GC_AICDApos_B", "Outside_ROI_AICDApos_B")
group <- as.character(meta$AICDA_B_group_v6)
if (any(!is.na(group) & !group %in% expected_groups)) {
  stop("发现未知 AICDA_B_group_v6 标签，请检查 v6 输出。")
}
qualified <- !is.na(group)
if (any(qualified & (
  is.na(meta$Is_Bcell) | !meta$Is_Bcell |
    is.na(meta$AICDA_UMI) | meta$AICDA_UMI < 1 |
    region %in% c("Unknown", "No_coordinate")
))) {
  stop("主要分组含非 B cell、AICDA 阴性或 Unknown/无坐标细胞，请先检查 v6。")
}
if (any(group == expected_groups[1] & region != "GC", na.rm = TRUE) ||
    any(group == expected_groups[2] & region != "Outside_ROI", na.rm = TRUE)) {
  stop("AICDA_B_group_v6 与 ROI_zone_v6 不一致。")
}
cat("总细胞数：", ncol(tonsil), "\n")
cat("AICDA+ B cells (所有区域)：",
    sum(meta$AICDA_UMI >= 1 & meta$Is_Bcell, na.rm = TRUE), "\n")
cat("主要分析组细胞数：\n")
print(table(factor(group, levels = expected_groups), useNA = "no"))
cat("Azimuth coarse 标注分布（核查 B cell 定义）：\n")
print(sort(table(meta$Az_coarse, useNA = "ifany"), decreasing = TRUE))
cat("实际纳入的 B-cell coarse 标签：\n")
print(sort(unique(as.character(meta$Az_coarse[qualified]))))

# ======================= Stage 8.2 | 计数报表 ================================
cat("\nStage 8.2 | 分区域统计...\n")
zone_levels <- c("GC", "Outside_ROI", "Unknown", "No_coordinate")
summary_zone <- do.call(rbind, lapply(zone_levels, function(z) {
  idx <- !is.na(region) & region == z
  b_idx <- idx & !is.na(meta$Is_Bcell) & meta$Is_Bcell
  aicda_idx <- !is.na(meta$AICDA_UMI) & meta$AICDA_UMI >= 1
  n_b <- sum(b_idx)
  n_ab <- sum(b_idx & aicda_idx)
  data.frame(
    ROI_zone = z,
    All_cells = sum(idx),
    B_cells = n_b,
    AICDA_positive_B_cells = n_ab,
    Percent_AICDA_positive_within_B = if (n_b > 0) round(100 * n_ab / n_b, 3) else NA_real_
  )
}))
print(summary_zone, row.names = FALSE)
write.csv(summary_zone, file.path(outdir, "01_region_summary.csv"), row.names = FALSE)

# 按独立 GC 多边形编号计算细胞数，包括阳性为 0 的 ROI。
if (file.exists(roi_rds)) {
  roi <- readRDS(roi_rds)
  ids <- as.integer(roi$roi_id[roi$region == "GC"])
} else {
  warning("未找到 QuPath_26_ROI_hires_v6.rds，仅统计有细胞命中的 GC polygon。")
  ids <- sort(unique(na.omit(as.integer(meta$GC_polygon_id_v6))))
}
gc_id <- as.integer(meta$GC_polygon_id_v6)
per_gc <- do.call(rbind, lapply(ids, function(i) {
  idx <- !is.na(region) & region == "GC" & !is.na(gc_id) & gc_id == i
  b_idx <- idx & !is.na(meta$Is_Bcell) & meta$Is_Bcell
  pos_idx <- b_idx & !is.na(meta$AICDA_UMI) & meta$AICDA_UMI >= 1
  data.frame(GC_polygon_id = i,
             All_cells = sum(idx), B_cells = sum(b_idx),
             AICDA_positive_B_cells = sum(pos_idx))
}))
print(per_gc, row.names = FALSE)
write.csv(per_gc, file.path(outdir, "02_each_GC_polygon_counts.csv"), row.names = FALSE)

# 导出所有进入比较的细胞 ID、分组和少量 metadata。
selected_meta <- meta[qualified,
  intersect(c("ROI_zone_v6", "GC_polygon_id_v6", "AICDA_UMI",
              "Az_coarse", "Az_fine", "Is_Bcell", "AICDA_B_group_v6",
              "nCount_Spatial.Polygons", "nFeature_Spatial.Polygons"), colnames(meta)),
  drop = FALSE]
selected_meta$cell <- rownames(selected_meta)
selected_meta <- selected_meta[, c("cell", setdiff(names(selected_meta), "cell")), drop = FALSE]
write.csv(selected_meta, file.path(outdir, "03_AICDApos_B_cells_for_comparison.csv"),
          row.names = FALSE)

# ===================== Stage 8.3 | 原始 H&E 分组叠加图 ========================
cat("\nStage 8.3 | 生成 H&E + AICDA+ B 细胞分组图...\n")
coords <- GetTissueCoordinates(
  object = tonsil[["slice1.polygons"]],
  which = "centroids", scale = "hires"
)
stopifnot(all(c("cell", "x", "y") %in% names(coords)))
coords$group <- group[match(coords$cell, rownames(meta))]
plot_df <- coords[!is.na(coords$group) & coords$group %in% expected_groups, , drop = FALSE]
cat("纳入空间叠加图的细胞：", nrow(plot_df),
    "/", sum(qualified), "\n")
if (nrow(plot_df) != sum(qualified)) {
  warning("部分已分组细胞没有找到 centroid；请检查 stage 8 QC 日志。")
}

p_he <- SpatialDimPlot(
  tonsil, images = "slice1.polygons",
  alpha = 0, image.alpha = 1, image.scale = "hires",
  crop = FALSE, plot_segmentations = FALSE
) + NoLegend()

# 采用此前验证有效的同一空间坐标 + inherit.aes=FALSE。
p_groups <- p_he +
  geom_point(
    data = plot_df,
    mapping = aes(x = x, y = y, colour = group),
    inherit.aes = FALSE,
    size = 0.55, alpha = 0.92
  ) +
  scale_colour_manual(
    values = c(GC_AICDApos_B = "#FF2A00",
               Outside_ROI_AICDApos_B = "#00B8FF"),
    breaks = expected_groups, name = "AICDA+ B cells"
  ) +
  guides(fill = "none") +
  theme(legend.position = "bottom") +
  ggtitle("Visium HD: AICDA+ B cells | GC vs Outside_ROI")
print(p_groups)
ggsave(file.path(outdir, "04_AICDApos_B_GC_vs_Outside_on_HE.png"),
       plot = p_groups, width = 9, height = 12, dpi = 220)

# ======================= Stage 8.4 | 结论前检查 ===============================
n_gc <- sum(group == expected_groups[1], na.rm = TRUE)
n_out <- sum(group == expected_groups[2], na.rm = TRUE)
cat("\n========== Stage 8 QC 汇总 ==========\n")
cat("GC AICDA+ B: ", n_gc, "\n", sep = "")
cat("Outside_ROI AICDA+ B: ", n_out, "\n", sep = "")
cat("Unknown 被排除：是\n")
cat("B-cell 标签尚需人工核对；Outside_ROI 不代表病理验证的 Non-GC。\n")
cat("结果目录：", outdir, "\n")
if (min(n_gc, n_out) < MIN_CELLS_PER_GROUP) {
  warning("有一组细胞数少于 ", MIN_CELLS_PER_GROUP,
          "。暂不推荐进行差异表达筛选。")
}

# ================== Stage 8.5 | 可选探索性差异表达 =========================
# 注意：这里按细胞做 Wilcoxon，只是探索性 ranking，不能视为独立供者重复。
if (RUN_EXPLORATORY_DE) {
  if (!B_LABELS_REVIEWED) {
    stop("先人工检查 Az_coarse 的 B-cell 定义，再设置 B_LABELS_REVIEWED=TRUE。")
  }
  if (min(n_gc, n_out) < MIN_CELLS_PER_GROUP) {
    stop("分组样本量不足，停止探索性 DE。")
  }
  cat("\nStage 8.5 | 仅作探索性单切片 DE，不做 donor-level 显著性推断。\n")
  cells_keep <- rownames(meta)[qualified]
  b_subset <- subset(tonsil, cells = cells_keep)
  DefaultAssay(b_subset) <- "Spatial.Polygons"
  b_subset <- NormalizeData(b_subset, assay = "Spatial.Polygons",
                            normalization.method = "LogNormalize",
                            scale.factor = 10000, verbose = FALSE)
  Idents(b_subset) <- "AICDA_B_group_v6"
  de <- FindMarkers(
    object = b_subset,
    ident.1 = expected_groups[1],
    ident.2 = expected_groups[2],
    assay = "Spatial.Polygons", slot = "data",
    test.use = "wilcox", min.pct = 0.10,
    logfc.threshold = 0.25, verbose = FALSE
  )
  de$gene <- rownames(de)
  de <- de[, c("gene", setdiff(names(de), "gene")), drop = FALSE]
  write.csv(de, file.path(outdir, "05_EXPLORATORY_only_FindMarkers.csv"),
            row.names = FALSE)
  saveRDS(b_subset, file.path(outdir, "05_AICDApos_B_normalized_exploratory.rds"))
  cat("探索性 DE 完成；请勿把细胞当作独立生物学重复。\n")
}

cat("\nStage 8 完成。优先查看 01、02、04 这三个结果。\n")

# Volcano output is generated only when exploratory DE was requested.
if (RUN_EXPLORATORY_DE) {
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(ggrepel)

  # 1. 读取 DE 结果
  de <- read_csv(file.path(outdir, "05_EXPLORATORY_only_FindMarkers.csv"), show_col_types = FALSE)

  # 2. 计算 -log10 adjusted p-value
  de <- de %>%
    mutate(
      p_val_adj_plot = ifelse(p_val_adj == 0, 1e-300, p_val_adj),
      neg_log10_padj = -log10(p_val_adj_plot)
    )
  # 保留完整 DEG 作为原始分析结果
  de_all <- de

  # 将筛选用的 AICDA 排除主要 DEG 结果
  de <- de_all[de_all$gene != "AICDA", ]

  # 检查
  dim(de)
  # 3. 选择要标注的基因
  label_df <- de %>%
    filter(abs(avg_log2FC) >= 0.5) %>%
    arrange(p_val_adj) %>%
    slice(1:20)

  # 4. 画图
  p <- ggplot(de, aes(x = avg_log2FC, y = neg_log10_padj)) +
    geom_point(size = 1.5, alpha = 0.7) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_vline(xintercept = c(-0.25, 0.25), linetype = "dotted") +
    geom_hline(yintercept = -log10(0.05), linetype = "dotted") +
    geom_text_repel(
      data = label_df,
      aes(label = gene),
      size = 4,
      max.overlaps = 50
    ) +
    labs(
      title = "Volcano plot: GC_AICDApos_B vs Outside_ROI_AICDApos_B",
      x = "avg_log2FC",
      y = "-log10(adjusted p-value)"
    ) +
    theme_bw()

  print(p)

  # 5. 保存
  ggsave(
    filename = file.path(outdir, "06_volcano_plot_labeled.png"),
    plot = p,
    width = 9,
    height = 7,
    dpi = 300
  )
}
