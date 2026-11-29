# Input data and execution

The likely public source is [10x Genomics, Visium HD 3′ Gene Expression Library, Human Tonsil (Fresh Frozen)](https://www.10xgenomics.com/datasets/visium-hd-three-prime-human-tonsil-fresh-frozen) (Space Ranger 4.1.0, CC BY 4.0). Verify the original download identity before relying on this attribution. The following is the expected local layout, inferred from the scripts; the ROI is a secondary annotation, not a vendor output.

```text
data/raw/
├── spatial/
│   └── tissue_hires_image.png
└── segmented_outputs/
    ├── filtered_feature_cell_matrix.h5
    ├── cell_segmentations.geojson
    └── cell_types/
        └── Azimuth/
            └── cell_types.csv
```

Keep the full relevant Space Ranger `spatial/` and `segmented_outputs/` directories, including scale factors and any other files required by Seurat. The listed files are not guaranteed to be sufficient on their own. The original [user-created ROI GeoJSON](../annotations/VisiumHD_Tonsil_GC_Annotation_v1.geojson) is included in `annotations/` and read by script 01 independently of the raw data root. To select another copy, set `VISIUM_ROI_FILE` to its path. Its `name` property identifies 24 GC and 2 Unknown polygons. Use the original unresized H&E image used to draw the ROIs; the supplied display copy is only 1440 × 2048 pixels and does not cover the ROI coordinate extent.

## R requirements

R with a Seurat version that supports polygon-level Visium HD loading, plus `sf`, `png`, `ggplot2`, `dplyr`, `readr`, `ggrepel` and compatible dependencies. Exact package versions have not been established; record `sessionInfo()` after a successful run.

## Run from the repository root

Set the input root (optional if using `data/raw/`):

```bash
export VISIUM_DATA_ROOT=/path/to/Visium_HD_Tonsil_2026
Rscript scripts/01_VisiumHD_GC_ROI_pipeline.R
```

1. Stage 0–4 defaults to QC mode. Review both alignment PNGs under `GC_ROI_Results_v6/` in the input root.
2. Once verified, edit `RUN_MODE <- "FINAL"` and `ALIGNMENT_CONFIRMED <- TRUE` in script 01, and rerun it to save labeled data.
3. Run `Rscript scripts/02_VisiumHD_AICDA_B_analysis.R` to produce region and per-GC summaries and the spatial plot.
4. After reviewing the actual B-cell labels and group sizes, optionally set `RUN_EXPLORATORY_DE <- TRUE` and `B_LABELS_REVIEWED <- TRUE` in script 02 and rerun. A minimum of 30 cells per group is required by the script, not a guarantee of adequate statistical power.

The output directory is inside the selected input root. Do not commit raw data or generated large intermediate files. For public reproduction, confirm permission for the included ROI and add the final aggregated region/GC summary CSVs.

## Draft code edits

The supplied scripts were adapted only to use a configurable data root and optional library path, default to QC and no DE, remove an out-of-scope `b_subset` summary from script 01, and guard the volcano plot behind the DE switch with relative output paths. The original analysis logic is otherwise retained; the edits have not been executed in R. Polygon visualization is written for the validated ROI layout; mixed multipart geometry may need additional handling.

## Optional preliminary visualization

`Rscript scripts/00_AICDApos_HE_projecting.R` is a separate historical exploratory workflow, not a prerequisite for script 01. It imports both precomputed Azimuth and 10x Cloud labels, examines raw AICDA detection and generates low/high-resolution H&E overlays of all AICDA-detected cells. It also requires `spatial/tissue_lowres_image.png` and `segmented_outputs/cell_types/10x_Cloud/cell_types.csv` (plus the usual spatial files). Its original dataset-specific assertion of 2,737 detected centroids is retained; a mismatch must be investigated rather than silently ignored. Input paths were adapted, but the script has not been rerun.
