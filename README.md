# Visium HD Tonsil Spatial Analysis

Histology-guided spatial transcriptomic analysis of AICDA-expressing B cells in human tonsil tissue using Visium HD cell-level data, Seurat, QuPath, and spatial geometry in R. The workflow integrates existing Azimuth labels, high-resolution image coordinates, manually annotated germinal center regions, and exploratory differential expression.

![Spatial distribution of AICDA-expressing B cells](figures/03_AICDA_B_spatial.png)

Representative H&E overlay from the existing secondary analysis. Red: GC; cyan: outside annotated ROIs. 

## Project highlights

- Cell-level import of segmented Visium HD data using `Load10X_Spatial()`.
- High-resolution coordinate alignment with Seurat image scale factors; no manually guessed scaling ratio.
- Spatial annotation of 24 GC and 2 uncertain ROIs using QuPath GeoJSON and `sf` point-in-polygon intersections. The [original manual ROI export](annotations/VisiumHD_Tonsil_GC_Annotation_v1.geojson) is included.
- A two-pass QC/FINAL workflow with explicit alignment review before region assignment.
- Barcode-level integration of existing Azimuth annotations, per-region and per-GC summaries, and exploratory Wilcoxon differential expression.

[Read the full analysis report](reports/Analysis_Report.md) · [Input data and running instructions](data/README.md)

## Repository structure

```text
scripts/   Two sequential main scripts and one preliminary visualization script
annotations/  Original QuPath GeoJSON and annotation documentation
figures/   Selected figures from the existing analysis
reports/   Detailed methods and exploratory results
data/      Input layout and source information
```

## Data source

[10x Genomics — Visium HD 3′ Gene Expression Library, Human Tonsil (Fresh Frozen)](https://www.10xgenomics.com/datasets/visium-hd-three-prime-human-tonsil-fresh-frozen), processed using Space Ranger 4.1.0 and distributed under CC BY 4.0 according to the dataset page. Original expression and segmentation inputs are not redistributed here; manual ROI annotations and selected display images are included. 
