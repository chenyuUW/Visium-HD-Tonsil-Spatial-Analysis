# Histology-guided spatial analysis of AICDA-expressing B cells in human tonsil using Visium HD

## 1. Background, hypothesis and objectives

Class-switch recombination (CSR) and somatic hypermutation (SHM) are two fundamental processes in B-cell biology, both initiated by activation-induced cytidine deaminase (AID), encoded by *AICDA*. Although both processes have traditionally been associated with germinal center (GC) reactions, their spatial and temporal separation remains an important question in B-cell immunology.

In 2019, [Roco et al.](https://doi.org/10.1016/j.immuni.2019.07.001) demonstrated that CSR occurs predominantly before B cells enter germinal centers and becomes substantially less frequent following GC differentiation. This finding, together with scientific discussions with multiple researchers specializing in B-cell biology, motivated the central working hypothesis of this research: **CSR occurs predominantly outside germinal centers, whereas SHM is primarily associated with B cells within germinal centers.**

Based on this hypothesis, the spatial localization of B cells relative to histologically annotated germinal centers provides a potential biological framework for investigating transcriptional differences between CSR-associated and SHM-associated B-cell states.

As a complementary component of a broader cross-platform spatial transcriptomic investigation, this project uses Visium HD cell-level gene expression data, high-resolution H&E histology, manually annotated GC regions, and existing cell-type annotations to investigate the spatial distribution and transcriptional characteristics of AICDA-expressing B cells in human tonsil tissue.

Specifically, this analysis addresses the following questions:

- How are AICDA-expressing cells spatially distributed across human tonsil tissue?
- How are AICDA-expressing B cells distributed within and outside histologically annotated germinal centers?
- What transcriptional differences distinguish AICDA-expressing B cells across these spatial compartments?
- Can the spatial patterns and candidate transcriptional features observed in Xenium datasets be supported by complementary Visium HD data?

The long-term objective is to identify and evaluate candidate transcriptional signatures that may distinguish CSR-associated from SHM-associated B-cell states at single-cell resolution, thereby providing a foundation for the development of transcriptome-based cell identification approaches in subsequent CSR-focused thesis research.

Because AICDA expression is shared by both CSR and SHM, and spatial localization does not directly establish ongoing recombination activity, this study treats GC localization as a hypothesis-driven biological proxy rather than definitive evidence of either process.

## 2. Dataset and workflow

The analysis starts from cell-level Visium HD expression and segmentation outputs, a high-resolution H&E image, and existing Azimuth annotations. A likely public dataset is the [10x Genomics human tonsil HD 3′ dataset](https://www.10xgenomics.com/datasets/visium-hd-three-prime-human-tonsil-fresh-frozen); the exact local source must be confirmed. See [input instructions](../data/README.md).

![Original H&E](../figures/01_HE_original.png)

*Figure 1. Original tonsil histology, as shown in the project slides.*

The main analysis is divided into two sequential scripts: spatial data import, alignment QC and region assignment (stages 0–7); and group validation, summary reporting, visualization and optional exploratory DE (stage 8).

### Preliminary spatial exploration

The separate preliminary script imports existing Azimuth and 10x Cloud annotations by barcode and examines AICDA raw UMI counts across all cells, before restricting the analysis to B cells. The historical script records 2,737 AICDA-detected cell centroids (`AICDA > 0`) as an expected count; this is a script-recorded value, not a newly verified result. It also summarizes total RNA counts in AICDA-detected versus undetected cells, without implementing a new expression-depth filter. The final workflow uses the precomputed Azimuth coarse labels for B-cell selection.

![All AICDA-detected cells on H&E](../figures/05_all_AICDA_detected_HE.png)

*Supplementary Figure 1. Original user-provided high-resolution visualization of all AICDA-detected cells (red), not a B-cell-specific overlay.*

## 3. Histology-guided spatial annotation

The expression data are loaded with Seurat `Load10X_Spatial()` in cell-polygon mode. The original QuPath GeoJSON is read with `sf` in image-pixel coordinates. The [original manual QuPath ROI export](../annotations/VisiumHD_Tonsil_GC_Annotation_v1.geojson) is included. A static geometry check confirmed 24 GC and 2 Unknown ROIs, all valid polygons. This does not independently validate histological identity or alignment. Cell centroids are obtained using `GetTissueCoordinates(..., scale = "hires")` and Seurat's image scale factors; no guessed manual scaling is used.

QC includes duplicate cell identifiers, finite coordinates, ROI bounds, and a requirement that at least 99% of centroids fall within image boundaries. The QC pass also exports H&E/ROI overlays and a plot containing up to 1,500 sampled centroids for visual review. Final assignment is gated by explicit alignment confirmation.

![GC and unknown ROI annotation](../figures/02_GC_ROI_annotation.png)

*Figure 2. QuPath-derived spatial annotations displayed on H&E (red: GC, blue: Unknown).*

Cell centroids are intersected with polygons using `sf::st_intersects()`. Unknown takes priority if ROIs overlap. Cells outside all annotated polygons receive `Outside_ROI`; cells lacking coordinates are labeled separately. `Outside_ROI` is an operational spatial category, not a histologically validated non-GC compartment.

## 4. Cell annotation and AICDA detection

Existing Azimuth coarse cell labels are matched to Seurat cell identifiers by barcode. Candidate B-cell labels are recognized by a regular expression and require manual review. AICDA detection is defined by at least one raw UMI in the primary workflow. Qualified B cells are grouped into `GC_AICDApos_B` or `Outside_ROI_AICDApos_B`; Unknown and No_coordinate are excluded from the main comparison.

![AICDA-detected B cells](../figures/03_AICDA_B_spatial.png)

*Figure 3. Spatial overlay of AICDA-detected B cells by operational region. Red: within annotated GCs; cyan: outside annotated ROIs. The existing figure shows clusters inside GCs and dispersed cells outside ROIs; the image is not a quantitative estimate of detection frequency.*

The stage 8 script exports region-level cell counts, AICDA-detected fractions among B cells, per-GC counts and selected cell metadata. Region-level count CSVs were not supplied, so no exact B-cell group sizes or percentages are reported here. Add the corresponding aggregate CSVs after checking them locally.

## 5. Exploratory differential expression

The qualifying cells are normalized with Seurat `LogNormalize` (scale factor 10,000). `FindMarkers()` compares GC against Outside_ROI using a Wilcoxon test (`min.pct = 0.10`, `logfc.threshold = 0.25`). At least 30 cells per group are required to run this optional step. AICDA is removed from the volcano display because it is used to select cells; the full DE table is retained. The plot displays the adjusted p-value returned by Seurat and labels selected genes with absolute average log2 fold change of at least 0.5. Positive fold changes indicate higher expression in the GC group.

![Exploratory differential expression](../figures/04_exploratory_DEG.png)

*Figure 4. Existing single-section exploratory volcano plot. Labels include HMGB2, STMN1, TCL1A and RGS13 on the GC-enriched side, and B2M on the outside-enriched side. The figure does not establish donor-level significance or a CSR-specific signature.*

## 6. Interpretation and limitations

- AICDA RNA detection is not a direct measurement of enzyme activity, CSR or SHM; sparse counts and cell assignment errors can affect detection.
- The comparison is restricted to one analyzed section. Cells share a biological sample and may be spatially correlated, so cell-level p-values are exploratory rather than independent donor-level evidence.
- Unannotated GC regions or uncertain histological boundaries can affect the Outside_ROI group; centroid assignment does not capture full cell boundary overlap.
- Existing Azimuth labels and segmentation outputs require review. They were not generated de novo in these scripts.
- Differences in RNA detection depth and B-cell state composition may explain part of the expression contrast.
- The related Xenium analysis is a complementary platform comparison, not a formal replication or independent biological validation. Candidate overlap requires harmonized gene filters and definitions.

## 7. Contribution and next steps

The secondary analysis combines input validation, coordinate handling, custom ROI-based cell classification, metadata integration and exploratory gene-expression analysis. The source dataset and its original segmentation and annotation methods belong to their respective creators. Before public release, verify the dataset identity, confirm permission for the included original ROI file and add aggregate counts if authorized, record the R environment and rerun the updated scripts. Consider additional samples and sensitivity analyses for AICDA thresholds, spatial boundaries and B-cell labels.
