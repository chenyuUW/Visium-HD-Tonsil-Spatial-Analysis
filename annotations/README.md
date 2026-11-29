# Histology-guided spatial annotations

The included GeoJSON is the original user-supplied QuPath export, copied without changing its coordinates or properties. These are manually drawn research regions, not vendor-supplied cell-type labels.

| Region (`name`) | Polygon count |
|---|---:|
| `GC` | 24 |
| `unknown` | 2 |
| Total | 26 |

All 26 geometries are valid polygons in a static geometry check. Their combined bounding box in image-pixel coordinates is x = 429–3909, y = 1911–5333. The original full-resolution H&E image used in QuPath must be obtained from the matching dataset. The display images in `figures/` are not analysis inputs and must not be substituted for it.

The main pipeline reads this file, checks the coordinates and generates QC overlays before assigning cells by centroid intersection. Unknown takes priority over GC when overlapping; `Outside_ROI` is not a pathologist-validated non-GC region. The manual annotations have not been independently validated in this packaging step.

The original QuPath `.qpdata` is not required for the R workflow and is not redistributed here. See [input instructions](../data/README.md).
