# Drone Image Co-registration with AROSICS

A tiled pipeline for aligning multi-temporal drone orthomosaics using AROSICS normalised cross-correlation (NCC).  
Built for comparing temporal drone flights over Bibiani Forest Reserve, Ghana — but applicable to any overlapping drone survey pair.

---

## What is Co-registration?

Drone flights taken at different dates are processed independently, so their orthomosaics often have small spatial offsets caused by GPS error, different flight paths, or varying altitude. Even a 1–2 m offset makes change-detection analysis unreliable.

**Co-registration** aligns the target flight to the reference flight by detecting and correcting these offsets.

| Reference flight | Target flight |
|---|---|
| ![Reference](conceptual_assets/reference.png) | ![Target](conceptual_assets/target.png) |

Both flights cover the same mining-impacted forest area in Ghana. Despite appearing visually similar, subtle spatial misalignment between the two acquisitions must be corrected before any temporal change analysis.

---

## Input Flexibility

The pipeline accepts **either** a folder of tiles **or** a single GeoTIFF for both the reference and target inputs — just set `REFERENCE_GLOB` and `TARGET_GLOB` in `config.py` accordingly:

```python
# Folder of tiles
REFERENCE_GLOB = r"path/to/reference/tiles/*.tif"

# Single GeoTIFF
REFERENCE_GLOB = r"path/to/reference_mosaic.tif"
```

Both are handled identically — a GDAL VRT is built internally before any processing begins, so the rest of the pipeline sees a single seamless mosaic regardless.

---

## Pipeline Overview

The mosaic is partitioned into a regular grid of cells. AROSICS NCC detection runs on a downsampled copy of the full mosaic, then the resulting tie-point table is spatially interpolated to produce a per-cell shift. All corrected cells are mosaicked into the final output.

![Tiled grid concept](conceptual_assets/tiled_grid.png)

```mermaid
flowchart TD
    A["Reference tiles or single GeoTIFF"] --> VRT1[Build reference VRT]
    B["Target tiles or single GeoTIFF"]    --> VRT2[Build target VRT]
    VRT1 --> DOWN[Downsample to AROSICS_MAX_PX]
    VRT2 --> DOWN

    DOWN --> NCC["AROSICS NCC shift detection\n(regular tie-point grid)"]

    NCC --> INTERP["Spatially interpolate shifts\nto each grid cell centre"]

    INTERP --> APPLY["Apply per-cell shift\n(translation or spline warp)"]
    APPLY  --> MOSAIC["Mosaic all tiles → Cloud-Optimized GeoTIFF"]
```

---

## Correction Modes

Two modes are available via `AROSICS_CORRECTION` in `config.py`:

| Mode | Shift model | Pixel resampling | When to use |
|---|---|:---:|---|
| `"translation"` | One constant shift per grid tile | None | Default — GPS drift varies slowly |
| `"spline"` | Thin-plate spline warp per pixel | Bilinear (once) | Strongly non-uniform drift across mosaic |

**Translation mode** — shifts are applied as GeoTransform offsets; pixels are copied bit-for-bit from the source.

**Spline mode** — an RBF thin-plate spline is fitted to all valid tie points and evaluated per-pixel inside every tile via `cv2.remap`. A 64-pixel overlap buffer eliminates seam artefacts at tile boundaries.

---

## Match Visualisation

Running `visualize_matches.py` produces a tie-point scatter map and a GeoPackage for QGIS.

### Shift map

Tie points are colour-coded by absolute shift magnitude (green = small, red = large). Filtered outliers (orange ×) and no-match positions (grey dots) are also shown.

After running, the map is saved to `match_visualizations_arosics/match_map.png`.

### QGIS Verification

Load `matches_arosics.gpkg` into QGIS alongside your reference mosaic to verify the detected shifts geographically. The two layers are:

| Layer | Content |
|---|---|
| `tie_point_stats` | One point per AROSICS tie point with `X_SHIFT_M`, `Y_SHIFT_M`, `ABS_SHIFT`, `RELIABILITY`, and `OUTLIER` attributes. |
| `shift_vectors` | LineString from each tie point to its shifted position. Style as arrows — all arrows should be roughly parallel and short (< 5 m) for a valid correction. |

---

## Installation

### Linux

Install Miniconda if not already present:
```bash
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh
```

Create the environment:
```bash
conda create -n co_reg python=3.12
conda activate co_reg
conda install -c conda-forge rasterio matplotlib numpy tqdm gdal opencv scipy
pip install arosics
```

### Windows

1. Download and install Miniconda: https://repo.anaconda.com/miniconda/Miniconda3-latest-Windows-x86_64.exe
2. Open **Anaconda Prompt**
3. Create the environment:

```
conda create -n co_reg python=3.12
conda activate co_reg
conda install -c conda-forge rasterio matplotlib numpy tqdm gdal opencv scipy
pip install arosics
```

---

## Project Structure

```
drone-image-coregistration/
├── config.py                  ← Edit this first — set your data paths and parameters
│
├── run_arosics_selective.py   # AROSICS NCC co-registration (translation or spline warp)
│
├── visualize_matches.py       # AROSICS shift visualiser — scatter map + GeoPackage
├── remosaic.py                # Re-run mosaic step on existing corrected tiles
│
├── coregistration_utils.py    # Shared utilities (VRT building, tile I/O, mosaic)
├── conceptual_assets/         # Screenshots for this README
└── README.md
```

---

## Configuration

Open **`config.py`** — this is the only file to edit before running:

```python
# ── Data paths ──────────────────────────────────────────────────────────────────
# Accepts a glob pattern for tiles (*.tif) or a path to a single GeoTIFF
REFERENCE_GLOB = r"path/to/reference/tiles/*.tif"
TARGET_GLOB    = r"path/to/target/tiles/*.tif"

# ── Tiling ──────────────────────────────────────────────────────────────────────
TILE_PX = 8192   # output grid cell size in pixels
BAND    = 1      # band used for NCC matching (1 = Red for RGBA drone imagery)
N_CPUS  = 4      # parallel workers

# ── AROSICS settings ─────────────────────────────────────────────────────────────
AROSICS_GRID_RES      = 100           # tie-point grid spacing in pixels (downsampled input)
AROSICS_WIN_SIZE      = (512, 512)    # NCC matching window (cols, rows) in pixels
AROSICS_MAX_SHIFT     = 50            # maximum expected shift in pixels
AROSICS_MAX_PX        = 4096          # mosaic is downsampled to this size for AROSICS
AROSICS_CORRECTION    = "translation" # "translation" (fast, zero resample) or
                                      # "spline" (per-pixel warp, bilinear resample)
AROSICS_SPLINE_EVAL_N = 16            # coarse grid size for spline evaluation per tile
```

---

## Usage

### Step 1 — Run co-registration

```bash
conda activate co_reg
python run_arosics_selective.py
```

Output:
```
coregistration_output_arosics/
├── corrected_tiles/        # per-cell corrected GeoTIFFs
├── _reference_mosaic.vrt
├── _target_mosaic.vrt
└── coregistered_final.tif  # final Cloud-Optimized GeoTIFF
```

Two intermediate downsampled files (`_ref_arosics.tif`, `_tgt_arosics.tif`) are written during shift detection and deleted automatically once the tie-point table is built.

### Step 2 — Visualise shifts

```bash
python visualize_matches.py
```

Outputs to `match_visualizations_arosics/`:

- `match_map.png` — tie-point scatter map coloured by shift magnitude
- `matches_arosics.gpkg` — GeoPackage with `tie_point_stats` and `shift_vectors` layers

---

## Algorithm Details

### Shift detection
1. Both VRTs are downsampled to `AROSICS_MAX_PX` on the longest edge (avoids the large nodata-mask allocation AROSICS performs at init — shifts are in map units so the accuracy is unaffected by downsampling).
2. `COREG_LOCAL.calculate_spatial_shifts()` runs NCC matching on a regular grid (`AROSICS_GRID_RES` × `AROSICS_GRID_RES` px) using `AROSICS_WIN_SIZE` matching windows.
3. AROSICS' own quality filtering (`OUTLIER == False`) retains only reliable tie points.

### Translation correction
- `scipy.griddata` (linear triangulation) interpolates `X_SHIFT_M` / `Y_SHIFT_M` from tie-point map coordinates to each grid-cell centre.
- Cells outside the tie-point convex hull receive zero shift.
- Shifts are applied as GeoTransform offsets — zero pixel resampling.

### Spline correction
- An `RBFInterpolator` thin-plate spline is fitted to all valid tie points.
- Evaluated on a coarse `AROSICS_SPLINE_EVAL_N × AROSICS_SPLINE_EVAL_N` grid per tile then upsampled to full resolution with `cv2.resize`.
- Each tile is warped with `cv2.remap` (bilinear); a 64-pixel overlap buffer eliminates seam artefacts at tile boundaries.

---

## Output Quality Notes

- `FAILED — cell has no valid pixels` → no-data or non-overlapping area between the two flights
- A low tie-point count in AROSICS is normal for dense uniform canopy — AROSICS' NCC handles this better than SIFT keypoints, but featureless areas will still produce fewer valid tie points
- In QGIS, shift vectors should be **roughly parallel** and **short (< 5 m)**; long or scattered arrows indicate problem areas
