# ============================================
# Visium HD Tonsil 2026
# Stage 1: 检查数据结构与环境
# ============================================

az_lib <- Sys.getenv("VISIUM_R_LIB", unset = "")
if (nzchar(az_lib) && dir.exists(az_lib)) .libPaths(unique(c(az_lib, .libPaths()))) #查询 R 当前使用的软件包库路径

library(Seurat)
library(ggplot2)
# 文件根目录
root <- normalizePath(Sys.getenv("VISIUM_DATA_ROOT", unset = "data/raw"), mustWork = TRUE)

# 检查版本
packageVersion("Seurat")
packageVersion("SeuratObject")

# 检查数据目录
list.files(root)

required <- c(
  "segmented_outputs/filtered_feature_cell_matrix.h5",
  "segmented_outputs/cell_segmentations.geojson",
  "spatial/tissue_lowres_image.png"
)

data.frame(
  File = required,
  Exists = file.exists(file.path(root, required))
)



# ============================================
# Stage 2: 加载 Cell-level 数据   导入官方分割的细胞
# ============================================
# 导入 10x Visium HD 空间转录组数据
#
# Load10X_Spatial() 只需要指定母文件夹 root，
# 函数会根据预设的子文件夹结构和文件名，自动寻找并读取对应文件。
# 因此，数据文件必须符合函数所要求的目录结构和命名规则。
#
# 不同数据类型通过 bin.size 参数选择：
# bin.size = 8 或 16    → 读取对应尺寸的方形 bin 表达数据（单位：µm）
# bin.size = "polygons" → 读取已经完成细胞分割的表达数据
#
# segmentation.type = "cell" → 使用细胞分割边界
# image.name                → 指定需要读取的组织图像文件
# compact = TRUE            → 使用更节省内存的方式存储边界
#
# 注意：这里是读取已有的细胞分割结果，并不是重新进行细胞分割。

tonsil <- Load10X_Spatial( # 10x Visium HD 的细胞分割数据导入方式
  data.dir = root, #
  bin.size = "polygons", #我们要读取细胞分割后的那套数据，而不是普通的方形 bin 数据
  image.name = "tissue_lowres_image.png",
  segmentation.type = "cell",
  compact = TRUE
)

# 检查对象
# tonsil 苏拉对象
#   1. assays（表达数据容器）—— Spatial.Polygons（一个assay的名字）
#        -counts（此assay下的一个layer）
#          存储基因表达量，例如 AICDA 在每个细胞中的 UMI counts。归一化以后还可以存储 normalized data
#           38,606 genes × 715,777 cells 的表达矩阵
#   2. images（空间对象容器）—— slice1.polygons（ [VisiumV2 Object]）
#       保存组织图像、细胞边界、空间坐标和相关缩放信息。
#        - @image 真正的组织切片 PNG 像素数组
#        - @scale.factors 图像坐标缩放系数
#        - @molecules 用来保存单个分子的空间位置；知道检测到的 AICDA RNA 分子分别位于什么位置。
#        - @boundaries 边界数据容器
#           centroids  [Centroids Object] 细胞 ID 与中心坐标
#           "@cells"       "@nsides"      "@radius"      "@theta"       "@coords"      "@bbox"        "proj4string"
#           segmentations 细胞多边形分割边界坐标 [Segmentation Object]
#             - @sf.data边界坐标数据表 —— data.frame（x,y,cell）
#              - "@compact"     "@polygons"    "@plotOrder"   "@bbox"        "@proj4string"
#   3. meta.data（细胞属性表）管理细胞信息和后续分析结果 data.frame结构
#   # 715,772 行：每行对应一个细胞。
#   # 11 列：每列保存一种细胞属性。
#   # Row name：每个细胞的 Cell ID，例如 cellid_000000001-1
#   4. reductions（降维结果）
#       例如 PCA、UMAP，初次导入时通常尚未计算。

tonsil

Assays(tonsil)
Images(tonsil)

DefaultAssay(tonsil) <- "Spatial.Polygons"
##R 会通过 Seurat 定义的方法，返回默认 Assay 的基因名称
# 细胞与基因数量
dim(tonsil)

# 检查 metadata
head(tonsil[[]])


# ============================================
# Stage 3: AICDA 初步检测
# ============================================
# 确认 AICDA 在表达矩阵中
## Seurat 就会返回这个默认 Assay 的基因名称，不需要你手动指定 counts
# 明确进入 Spatial.Polygons 的 counts Layer，提取 AICDA 的原始表达量。
"AICDA" %in% rownames(tonsil)
#rownames(
# LayerData(
#  tonsil,
#  assay = "Spatial.Polygons",
#  layer = "counts"
#   )
#)

aicda_counts <- LayerData(# 输出一个二维矩阵 AICDA X 细胞名字
  tonsil,
  assay = "Spatial.Polygons",
  layer = "counts",
  features = "AICDA"
)

# 统计
n_total <- ncol(tonsil)
n_positive <- sum(aicda_counts > 0)

cat("Total cells:", n_total, "\n")
cat("AICDA detected cells:", n_positive, "\n")
cat(
  "AICDA detection rate:",
  round(100 * n_positive / n_total, 3),
  "%\n"
)

### 先检查这 2737 个细胞的表达强度
# AICDA 原始 counts 转为向量
aicda_vec <- as.numeric(aicda_counts)

# 只提取 AICDA 检出细胞
aicda_pos <- aicda_vec[aicda_vec > 0]

# 1. AICDA UMI 分布
table(aicda_pos)

# 2. 总 AICDA UMI
sum(aicda_pos)

# 3. AICDA 阳性细胞的测序深度
summary(
  tonsil$nCount_Spatial.Polygons[aicda_vec > 0] #当于从 tonsil@meta.data 取出 nCount_Spatial.Polygons
) 
# tonsil$nCount_Spatial.Polygons 取出Metadata 中指定的一列
## [aicda_vec > 0]是一个逻辑索引 等价于 [c(FALSE, TRUE, FALSE, TRUE, FALSE)]
#此时取出来了一个Numeric Vector

# 4. AICDA 阴性细胞的测序深度
summary(
  tonsil$nCount_Spatial.Polygons[aicda_vec == 0]
)

# ============================================
# Stage 4: 保存 AICDA 检出状态
# ============================================

# 确认表达矩阵与对象细胞顺序一致
stopifnot(
  identical(
    colnames(aicda_counts),
    colnames(tonsil) #count的列名就是cell
  )
)
## 添加 AICDA 表达量
# 把 AICDA 的表达量和阳性判断结果放进 tonsil 的 Metadata 里面
## as.numeric() 把二维矩阵变成了一维向量，而一维向量根本没有横排、竖排的概念
# Metadata的dataframe 中创建一列 AICDA_UMI，保存每个细胞的 AICDA 原始 UMI counts
tonsil$AICDA_UMI <- as.numeric(aicda_counts) 
tonsil$AICDA_detected <- tonsil$AICDA_UMI > 0 # 这次保存的是 Logical Vector（TRUE/FALSE）
table(tonsil$AICDA_detected)

# 检查官方提供了哪些文件
list.files(
  file.path(root, "segmented_outputs")
)

# 搜索可能的细胞注释文件
annotation_files <- list.files(
  root, #从母文件夹开始搜索
  recursive = TRUE, #连同所有下级子文件夹一起搜索
  full.names = TRUE, #返回文件的完整路径
  pattern = "azimuth|cell.types|cell_types|annotation", #只寻找文件名符合指定关键词的文件
  ignore.case = TRUE #忽略大小写，例如 Azimuth 和 azimuth 都能匹配
)

print(annotation_files)


# ============================================
# Stage 5: 导入官方细胞注释
# ============================================

# 1. 固定文件路径
az_file <- file.path(
  root, "segmented_outputs",
  "cell_types", "Azimuth", "cell_types.csv"
)

cloud_file <- file.path(
  root, "segmented_outputs",
  "cell_types", "10x_Cloud", "cell_types.csv"
)

# 2. 读取两套注释
az <- read.csv(az_file, stringsAsFactors = FALSE)
cloud <- read.csv(cloud_file, stringsAsFactors = FALSE)

# 检查
dim(az)
dim(cloud)
names(az)
names(cloud)

head(az, 3)
head(cloud, 3)

# 3. 按细胞 ID 匹配，不依赖 CSV 行顺序
### 把 Azimuth 和 10x Cloud 的细胞注释与 tonsil 中的细胞按照 Cell Barcode 一一对应起来，而不是依靠 CSV 文件的行顺序
# 检查 Barcode 有没有重复
stopifnot(
  !anyDuplicated(az$barcode),
  !anyDuplicated(cloud$barcode)
)
# match(x, table) 依次拿 x 里的每个元素，到 table 中寻找它的位置。
az_idx <- match(colnames(tonsil), az$barcode)
cloud_idx <- match(colnames(tonsil), cloud$barcode)
# az_idx 是一个 Integer Vector（整数向量），里面保存的是count的细胞在 Azimuth CSV 对应的行号
cat("Azimuth matched:", sum(!is.na(az_idx)), "\n")
cat("10x Cloud matched:", sum(!is.na(cloud_idx)), "\n")
###最终得到类似于 az_idx <- c(2, 3, NA, 1) 其中 NA 代表这个细胞在 Azimuth 文件中没有找到对应的 Barcode。

# 4. 添加 Azimuth 注释
#从 az 这个 Data.frame 中提取 broad_cell_type 列，得到一个 Vector。
# 根据之前 match() 得到的行号，重新排列这个 Vector，使注释顺序与 tonsil 的细胞顺序一致（其本质是按照az_idx的顺序重新取值）
# 把排列好的注释 Vector 写入 tonsil@meta.data，成为新的一列 Az_broad。
tonsil$Az_broad <- az$broad_cell_type[az_idx] #最宽泛的细胞类型分类
tonsil$Az_coarse <- az$coarse_cell_type[az_idx] #较粗粒度的细胞分类
tonsil$Az_fine <- az$fine_cell_type[az_idx] #更细致的细胞类型或亚群分类
tonsil$Az_unfiltered <- az$coarse_cell_type_unfiltered[az_idx] #未过滤版本的粗分类预测
tonsil$Az_probability <- az$final_level_softmax_prob[az_idx] #分类模型最终层级的 softmax 分数

# 5. 添加 10x Cloud 注释
tonsil$Cloud_coarse <- cloud$coarse_cell_type[cloud_idx]
tonsil$Cloud_fine <- cloud$fine_cell_type[cloud_idx]
tonsil$Cloud_unfiltered <- cloud$coarse_cell_type_unfiltered[cloud_idx]

# 6. 查看主要细胞类型及数量
head(
  sort(table(tonsil$Az_coarse), decreasing = TRUE),
  25
)
#sort为排序
head(
  sort(table(tonsil$Cloud_coarse), decreasing = TRUE),
  25
)

# 7. 寻找 B 细胞相关标签  从 Azimuth 和 10x Cloud 的细胞类型注释中，找出所有名称包含 B 细胞相关关键词的细胞类型。
grep(
  "B cell|germinal|plasma|plasmablast|centro",
  unique(c( #c() 合并两个 Vector把它们连接成一个长向量；unique() 删除重复值
    tonsil$Az_fine,
    tonsil$Cloud_fine
  )),
  value = TRUE, #返回找到的名称，而不是位置编号
  ignore.case = TRUE  #忽略大小写
)


####将AICDA投射到HE上  把所有 AICDA 阳性细胞的位置，作为红点，画到 H&E 组织切片图上。
# 背景：H&E 组织切片图
# 红点：AICDA 阳性细胞
# 每个红点的位置：来自细胞中心坐标
# 哪些细胞画红点：取决于 AICDA 是否大于 0
# ============================================
# 1. 获取与 H&E 对齐的细胞中心坐标
# ============================================
### coords为Data.frame，（x ,y,cell）
coords <- GetTissueCoordinates( #从空间对象里提取每个细胞的中心点坐标。
  tonsil[["slice1.polygons"]], #取出空间图像对象
  which = "centroids", #只取细胞中心点
  scale = "lowres" # 用低分辨率 H&E 图的坐标系统
)

# ============================================
# 2. 按 cell ID 匹配 AICDA counts
# ============================================
# 从表达矩阵里取出 AICDA 这一行 得到1 × 所有细胞数 这是一个Matrix
aicda_mat <- LayerData(
  tonsil,
  assay = "Spatial.Polygons",
  layer = "counts",
  features = "AICDA"
)
# 按照 coords$cell 中的 Cell ID，从 AICDA 矩阵中提取对应的表达量，写入坐标表作为一个新列
coords$AICDA_UMI <- as.numeric(
  aicda_mat["AICDA", coords$cell]
)

coords_pos <- coords[
  !is.na(coords$AICDA_UMI) &
    coords$AICDA_UMI > 0,
]
#coords_pos <- coords[ which() 会返回条件为 TRUE 的位置，并自动忽略 FALSE 和 NA
#  which(coords$AICDA_UMI > 0),
# ]

cat("AICDA+ cells in spatial image:",
    nrow(coords_pos), "\n")

stopifnot(nrow(coords_pos) == 2737)

# ============================================
# 3. 仅绘制 H&E 底图
# ============================================

p_he <- SpatialDimPlot(
  tonsil,
  images = "slice1.polygons",
  alpha = 0,
  image.alpha = 1,
  image.scale = "lowres",
  crop = FALSE,
  plot_segmentations = FALSE
) + NoLegend()

# ============================================
# 4. 只叠加 AICDA+ 红点
# ============================================

p_final <- p_he +
  geom_point(
    data = coords_pos,
    mapping = aes(x = x, y = y),
    inherit.aes = FALSE,
    color = "red",
    size = 0.7,
    alpha = 0.9
  ) +
  ggtitle("AICDA+ cells on H&E — Human Tonsil")

print(p_final)

# ============================================
#高分辨率投射
fov <- tonsil[["slice1.polygons"]]
# 获取缩放参数
sf <- ScaleFactors(fov)
# 低分辨率缩放系数
sf[["lowres"]]
# 高分辨率缩放系数
sf[["hires"]]

# 生成一张按高清比例换算的坐标表
coords_hires <- GetTissueCoordinates(
  tonsil[["slice1.polygons"]],
  which = "centroids",
  scale = "hires"
)

#读取高清 H&E，覆盖原来存储的低清图像
hires_path <- file.path(root, "spatial", "tissue_hires_image.png")
if (!file.exists(hires_path)) hires_path <- file.path(root, "segmented_outputs", "spatial", "tissue_hires_image.png")
stopifnot(file.exists(hires_path))
tonsil@images[["slice1.polygons"]]@image <- png::readPNG(hires_path)

# 按 Cell ID 提取 Metadata 中的 AICDA UMI
coords_hires$AICDA_UMI <- tonsil@meta.data[
  coords_hires$cell,
  "AICDA_UMI"
]

# 筛选 AICDA+ 细胞
coords_hires_pos <- coords_hires[
  which(coords_hires$AICDA_UMI > 0),
]

# 检查数量
nrow(coords_hires_pos)

# 使用高清图像和高清缩放系数作图
p_he_hires <- SpatialDimPlot(
  tonsil,
  images = "slice1.polygons",
  alpha = 0,
  image.alpha = 1,
  image.scale = "hires",
  crop = FALSE,
  plot_segmentations = FALSE
) + NoLegend()


p_final_hires <- p_he_hires +
  geom_point(
    data = coords_hires_pos,
    aes(x = x, y = y),
    inherit.aes = FALSE,
    color = "red",
    size = 0.7,
    alpha = 0.9
  ) +
  ggtitle("AICDA+ cells on H&E — High Resolution")

print(p_final_hires)

ggsave(
  filename = file.path(root, "AICDA_HE_HighRes.png"),
  plot = p_final_hires,
  width = 16,
  height = 12,
  units = "in",
  dpi = 300,
  bg = "white",
  limitsize = FALSE
)
