# =============================================================================
# Visium HD Human Tonsil | GC ROI standalone pipeline v6
# 目标: QuPath 原始 tissue_hires_image.png ROI -> Seurat hires cell centroids
#       -> GC / Unknown / Outside_ROI -> AICDA+ B cells -> RDS
#
# 无需任何此前的 R 对象；不再使用手写 1/3 或手动调整坐标。
# 第一遍 RUN_MODE="QC"：检查坐标、生成 overlay，不进行细胞分类。
# 亲自确认两张 QC 图后：RUN_MODE="FINAL"，ALIGNMENT_CONFIRMED=TRUE。
#
# 特别注意：Outside_ROI = 未落入已画出的 GC 或 Unknown；
#           不自动意味着病理学已确认的真正非 GC。
# =============================================================================

# ============================= Stage 0 | 配置 ================================
RUN_MODE <- "QC"                 # 第一次 QC，确认后改成 "FINAL"
ALIGNMENT_CONFIRMED <- FALSE    # 看过 QC 图，确认后才改 TRUE

root <- normalizePath(Sys.getenv("VISIUM_DATA_ROOT", unset = "data/raw"), mustWork = TRUE)
roi_file <- Sys.getenv("VISIUM_ROI_FILE", unset = file.path("annotations", "VisiumHD_Tonsil_GC_Annotation_v1.geojson"))
hires_file <- file.path(root, "spatial", "tissue_hires_image.png")
az_file <- file.path(root, "segmented_outputs", "cell_types", "Azimuth", "cell_types.csv")
outdir <- file.path(root, "GC_ROI_Results_v6")

az_lib <- Sys.getenv("VISIUM_R_LIB", unset = "")
if (nzchar(az_lib) && dir.exists(az_lib)) .libPaths(unique(c(az_lib, .libPaths())))

stopifnot(RUN_MODE %in% c("QC", "FINAL"))
if (RUN_MODE == "FINAL" && !isTRUE(ALIGNMENT_CONFIRMED)) {
  stop("FINAL 未开放：请先检查输出的 QC 图，并设置 ALIGNMENT_CONFIRMED <- TRUE")
}

pkgs <- c("Seurat", "sf", "png", "ggplot2")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("请先安装缺少的 R 包：", paste(missing_pkgs, collapse = ", "))
}
library(Seurat)
library(sf)
library(ggplot2)

required <- c(
  roi_file, hires_file,
  file.path(root, "segmented_outputs", "filtered_feature_cell_matrix.h5"),
  file.path(root, "segmented_outputs", "cell_segmentations.geojson")
)
not_found <- required[!file.exists(required)]
if (length(not_found)) stop("找不到文件：\n", paste(not_found, collapse = "\n"))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
cat("\nStage 0 | 配置完成，运行模式：", RUN_MODE, "\n")

# ======================= Stage 1 | 从空环境导入 ==============================
cat("\nStage 1 | 正在加载 Visium HD cell-level + hires 图像...\n")
# 关键变化：直接加载 hires，而非载入 lowres 后手动猜测比例。
tonsil <- Load10X_Spatial(
  data.dir = root,
  bin.size = "polygons",
  image.name = "tissue_hires_image.png",
  segmentation.type = "cell",
  compact = TRUE
)
stopifnot("Spatial.Polygons" %in% Assays(tonsil))
stopifnot("slice1.polygons" %in% Images(tonsil))
DefaultAssay(tonsil) <- "Spatial.Polygons"
fov <- tonsil[["slice1.polygons"]]
cat("Images: ", paste(Images(tonsil), collapse = ", "), "\n")
cat("FOV class: ", paste(class(fov), collapse = ", "), "\n")
cat("Cells: ", ncol(tonsil), " ; Genes: ", nrow(tonsil), "\n", sep = "")
cat("Seurat 官方 image scale factors:\n")
sc <- ScaleFactors(fov)
print(sc)
if (is.null(sc[["hires"]]) || !is.finite(sc[["hires"]]) || sc[["hires"]] <= 0) {
  stop("FOV 没有合法的 hires scale factor，不能继续。")
}

# ====================== Stage 2 | 读取原始 GeoJSON ===========================
cat("\nStage 2 | 检查最新版 QuPath ROI...\n")
roi <- sf::st_read(roi_file, quiet = TRUE)
# GeoJSON 是图像的像素坐标，不能将它视为经纬度；这里只清除 CRS，不转换位置。
sf::st_crs(roi) <- NA
if (!"name" %in% names(roi)) stop("GeoJSON 缺少 name 字段。")
name <- tolower(trimws(as.character(roi$name)))
roi$region <- ifelse(name == "gc", "GC", ifelse(name == "unknown", "Unknown", "INVALID"))
roi$roi_id <- seq_len(nrow(roi))
print(table(roi$region))
if (nrow(roi) != 26 || sum(roi$region == "GC") != 24 ||
    sum(roi$region == "Unknown") != 2 || any(roi$region == "INVALID")) {
  stop("ROI 版本与核对过的 24 GC + 2 Unknown 不一致；请先检查文件。")
}
if (!all(sf::st_is_valid(roi))) stop("存在无效的 QuPath 多边形。")
if (!all(sf::st_geometry_type(roi) %in% c("POLYGON", "MULTIPOLYGON"))) {
  stop("GeoJSON 包含非多边形 annotation。")
}

# ======================== Stage 3 | 统一 hires 坐标 ===========================
cat("\nStage 3 | 使用 Seurat 自带比例转换 centroid 到 hires...\n")
# 这一步由 Seurat 的 VisiumV2 GetTissueCoordinates(scale="hires") 完成。
coords <- GetTissueCoordinates(
  object = fov,
  which = "centroids",
  scale = "hires"
)
if (!all(c("x", "y", "cell") %in% names(coords))) {
  stop("GetTissueCoordinates() 未返回预期的 x, y, cell：", paste(names(coords), collapse=", "))
}
if (anyDuplicated(coords$cell)) stop("cell centroid ID 有重复。")
if (!all(coords$cell %in% colnames(tonsil))) stop("部分 centroid cell ID 在表达矩阵中不存在。")
if (any(!is.finite(coords$x) | !is.finite(coords$y))) stop("坐标中出现 NA/Inf。")

# 用当前电脑中的真实 PNG 尺寸检查，而非依靠缩小后的聊天截图。
img <- png::readPNG(hires_file, native = TRUE)
img_width <- ncol(img)
img_height <- nrow(img)
rm(img)
cat("本机 hires PNG 宽 x 高：", img_width, "x", img_height, "\n")
cat("ROI 原始 bbox：\n")
print(sf::st_bbox(roi))
cat("Seurat hires centroid 范围：\n")
print(rbind(x = range(coords$x), y = range(coords$y)))

bbox <- sf::st_bbox(roi)
if (bbox["xmin"] < -1 || bbox["ymin"] < -1 ||
    bbox["xmax"] > img_width + 1 || bbox["ymax"] > img_height + 1) {
  stop(paste0(
    "GeoJSON 坐标超过了本地 hires 图片边界！\n",
    "最大 ROI 坐标：x=", round(bbox["xmax"]), ", y=", round(bbox["ymax"]), "\n",
    "本机 PNG：", img_width, " x ", img_height, "\n",
    "请确认 QuPath 打开的源 PNG 就是此文件，且未经裁剪/重新缩放。",
    "不要手动除以 3。"
  ))
}
centroids_within_image <- with(coords, x >= 0 & x <= img_width & y >= 0 & y <= img_height)
cat("Centroids 落在 hires PNG 边界内：",
    sum(centroids_within_image), "/", nrow(coords), "\n")
if (mean(centroids_within_image) < 0.99) {
  stop("超过 1% 细胞坐标越过 hires 边界；说明坐标系不一致，禁止输出分组。")
}

# ============================= Stage 4 | QC 图 ===============================
cat("\nStage 4 | 生成 H&E + ROI 对齐图...\n")
p_he <- SpatialDimPlot(
  tonsil,
  images = "slice1.polygons",
  alpha = 0,
  image.alpha = 1,
  image.scale = "hires",
  crop = FALSE,
  plot_segmentations = FALSE
) + NoLegend()

# 原始坐标直接画在 hires H&E 上：不改变 x/y 或 geometry。
vertices <- as.data.frame(sf::st_coordinates(roi))
if (!all(c("X", "Y", "L1", "L2") %in% colnames(vertices))) {
  stop("意外的 sf polygon 坐标结构，请检查 GeoJSON。")
}
vertices$path_id <- interaction(vertices$L2, vertices$L1, drop = TRUE)
vertices$region <- roi$region[vertices$L2]

p_roi <- p_he +
  geom_path(
    data = vertices,
    mapping = aes(x = X, y = Y, group = path_id, colour = region),
    inherit.aes = FALSE,
    linewidth = 0.9
  ) +
  scale_colour_manual(values = c(GC = "red", Unknown = "blue")) +
  ggtitle("QC: Original hires H&E + original QuPath ROI") +
  theme(legend.position = "bottom")
print(p_roi)
ggsave(file.path(outdir, "01_hires_ROI_alignment_QC.png"),
       plot = p_roi, width = 8.5, height = 11.5, dpi = 180)

# 抽取 1500 个中心点验证 Seurat 的坐标是否落在同一张 H&E 上。
set.seed(20261020)
idx <- sample.int(nrow(coords), min(1500L, nrow(coords)))
p_centroids <- p_roi +
  geom_point(data = coords[idx, , drop = FALSE],
             mapping = aes(x = x, y = y),
             inherit.aes = FALSE, colour = "#13D7D2", size = 0.25, alpha = 0.85) +
  ggtitle("QC: QuPath ROI + 1500 Seurat cell centroids (cyan)")
print(p_centroids)
ggsave(file.path(outdir, "02_hires_ROI_centroids_QC.png"),
       plot = p_centroids, width = 8.5, height = 11.5, dpi = 180)

cat("\nQC 文件：\n")
cat(file.path(outdir, "01_hires_ROI_alignment_QC.png"), "\n")
cat(file.path(outdir, "02_hires_ROI_centroids_QC.png"), "\n")

if (RUN_MODE == "QC") {
  cat("\n====== QC 到此完成 ======\n")
  cat("检查两个 QC 图的红/蓝边界和青色细胞点，\n")
  cat("尤其检查远离图像中心的组织地标。\n")
  cat("通过后改 RUN_MODE='FINAL' 且 ALIGNMENT_CONFIRMED=TRUE，整份重跑。\n")
  cat("本次不写入最终标签或分析子集。\n")
} else {
  # ================= Stage 5 | 细胞中心点落入 ROI =============================
  cat("\nStage 5 | 计算 point-in-polygon...\n")
  cells_sf <- sf::st_as_sf(coords, coords = c("x", "y"), crs = NA, remove = FALSE)
  gcmask <- roi$region == "GC"
  unknownmask <- roi$region == "Unknown"
  gc_hits <- sf::st_intersects(cells_sf, roi[gcmask, , drop = FALSE])
  unk_hits <- sf::st_intersects(cells_sf, roi[unknownmask, , drop = FALSE])
  in_gc <- lengths(gc_hits) > 0L
  in_unknown <- lengths(unk_hits) > 0L
  cat("同时进入 GC/Unknown 的点：", sum(in_gc & in_unknown), "\n")
  cat("进入多个 GC 的点：", sum(lengths(gc_hits) > 1L), "\n")
  if (any(in_gc & in_unknown)) warning("GC/Unknown 重叠部分优先归为 Unknown。")
  region <- rep("Outside_ROI", nrow(coords))
  region[in_gc] <- "GC"
  region[in_unknown] <- "Unknown"    # Unknown 优先级最高
  gc_ids <- roi$roi_id[gcmask]
  first_gc <- vapply(gc_hits, function(hit) {
    if (!length(hit)) NA_integer_ else gc_ids[hit[[1]]]
  }, integer(1))
  first_gc[region != "GC"] <- NA_integer_

  roi_by_cell <- setNames(rep("No_coordinate", ncol(tonsil)), colnames(tonsil))
  roi_by_cell[coords$cell] <- region
  id_by_cell <- setNames(rep(NA_integer_, ncol(tonsil)), colnames(tonsil))
  id_by_cell[coords$cell] <- first_gc
  tonsil$ROI_zone_v6 <- unname(roi_by_cell[colnames(tonsil)])
  tonsil$GC_polygon_id_v6 <- unname(id_by_cell[colnames(tonsil)])
  print(table(tonsil$ROI_zone_v6))
  if (sum(tonsil$ROI_zone_v6 == "GC") == 0) {
    stop("GC 内没有任何细胞：可能有坐标配准问题！未输出 RDS。")
  }

  # =================== Stage 6 | AICDA 和 Azimuth ============================
  cat("\nStage 6 | 添加 AICDA UMI 与 B-cell 注释...\n")
  aicda_mat <- LayerData(tonsil, assay = "Spatial.Polygons",
                         layer = "counts", features = "AICDA")
  aicda <- as.numeric(aicda_mat)
  names(aicda) <- colnames(aicda_mat)
  stopifnot(all(colnames(tonsil) %in% names(aicda)))
  tonsil$AICDA_UMI <- unname(aicda[colnames(tonsil)])
  tonsil$AICDA_detected <- tonsil$AICDA_UMI >= 1

  if (!file.exists(az_file)) stop("缺少官方 Azimuth 注释：", az_file)
  az <- read.csv(az_file, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c("barcode", "coarse_cell_type") %in% names(az))) {
    stop("Azimuth 注释缺少 barcode 或 coarse_cell_type 列。")
  }
  if (anyDuplicated(az$barcode)) stop("Azimuth barcode 有重复。")
  az_match <- match(colnames(tonsil), az$barcode)
  tonsil$Az_coarse <- az$coarse_cell_type[az_match]
  if ("fine_cell_type" %in% names(az)) tonsil$Az_fine <- az$fine_cell_type[az_match]
  cat("Azimuth barcode 成功匹配：", sum(!is.na(az_match)), "/", ncol(tonsil), "\n")
  cat("Azimuth coarse 标签：\n")
  print(sort(table(tonsil$Az_coarse), decreasing = TRUE))

  # 自动匹配明显的 B-cell 标签，控制台会列出最终选择。
  # 重要：在正式做 DE 前须人工核对识别到的标签，而不能只依赖正则式。
  all_labels <- unique(na.omit(as.character(tonsil$Az_coarse)))
  b_labels <- all_labels[grepl(
    "(^B$|^B[ _-]*cells?($|[ _-])|^B[ _-]*lymph|^memory[ _-]*B|^naive[ _-]*B|^germinal.*B|^centroblast|^centrocyte)",
    all_labels, ignore.case = TRUE
  )]
  cat("被识别为 B-cell 的标签：\n")
  print(b_labels)
  if (!length(b_labels)) stop("没有自动识别到 B-cell coarse 标签；请人工核对 Azimuth 注释。")
  tonsil$Is_Bcell <- !is.na(tonsil$Az_coarse) & tonsil$Az_coarse %in% b_labels

  group <- rep(NA_character_, ncol(tonsil))
  qualify <- tonsil$AICDA_detected & tonsil$Is_Bcell
  group[qualify & tonsil$ROI_zone_v6 == "GC"] <- "GC_AICDApos_B"
  group[qualify & tonsil$ROI_zone_v6 == "Outside_ROI"] <- "Outside_ROI_AICDApos_B"
  tonsil$AICDA_B_group_v6 <- group
  cat("空间位置 x AICDA：\n")
  print(table(tonsil$ROI_zone_v6, tonsil$AICDA_detected))
  cat("AICDA+ B 细胞的分组：\n")
  print(table(tonsil$AICDA_B_group_v6, useNA = "ifany"))

  # ======================= Stage 7 | 输出和保存 ==============================
  cat("\nStage 7 | 保存 RDS 和逐细胞注释...\n")
  meta <- tonsil[[]]
  meta$cell <- rownames(meta)
  write.csv(meta, file.path(outdir, "03_all_cells_metadata_v6.csv"), row.names = FALSE)
  count_table <- as.data.frame(table(
    ROI = tonsil$ROI_zone_v6,
    AICDA_detected = tonsil$AICDA_detected,
    Is_Bcell = tonsil$Is_Bcell
  ))
  write.csv(count_table, file.path(outdir, "04_ROI_AICDA_B_counts_v6.csv"), row.names = FALSE)
  saveRDS(roi, file.path(outdir, "QuPath_26_ROI_hires_v6.rds"))
  saveRDS(tonsil, file.path(outdir, "VisiumHD_Tonsil_GC_annotated_v6.rds"))
  cells_keep <- colnames(tonsil)[!is.na(tonsil$AICDA_B_group_v6)]
  if (length(cells_keep)) {
    saveRDS(subset(tonsil, cells = cells_keep),
            file.path(outdir, "VisiumHD_AICDApos_B_GC_vs_Outside_v6.rds"))
  } else {
    warning("没有 AICDA+ B 细胞满足该分组标准；只保存完整对象。")
  }
  file.copy(roi_file, file.path(outdir, basename(roi_file)), overwrite = TRUE)
  cat("\n完成！所有结果位于：", outdir, "\n")
  cat("注意：Outside_ROI 不等于病理学验证的 Non-GC。\n")
}
