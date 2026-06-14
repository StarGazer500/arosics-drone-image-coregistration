"""
config.py — Central configuration for the co-registration pipeline.

Edit REFERENCE_GLOB and TARGET_GLOB to point to your data.
Accepts either a glob pattern matching multiple tiles (*.tif) or a path
to a single GeoTIFF — both are handled transparently.
All other parameters are shared across every script in the project.
"""

# ── Data paths ─────────────────────────────────────────────────────────────────
# Glob patterns that match your reference and target imagery.
# Can be a folder of tiles (e.g. r"path/to/tiles/*.tif") or a single GeoTIFF
# (e.g. r"path/to/mosaic.tif") — both work identically.
REFERENCE_GLOB = r"C:\Users\LENOVO\Rainforest Builder Dropbox\03_RB Ghana - All Team\03_Planning\00_Spatial\04_Drone Imagery\01_Data\01_Forest Reserves\03_Anhwiaso South Compartment\2026\ASO_S13-03-26_E16-03-26_R48\*.tif"
TARGET_GLOB    = r"C:\Users\LENOVO\Rainforest Builder Dropbox\03_RB Ghana - All Team\03_Planning\00_Spatial\04_Drone Imagery\01_Data\01_Forest Reserves\03_Anhwiaso South Compartment\2026\ASO_S21-05-26_E21-05-26_R53\*.tif"

# ── Tiling ──────────────────────────────────────────────────────────────────────
TILE_PX = 8192   # geographic grid cell size (pixels) for correction output tiles
BAND    = 1      # raster band used for AROSICS NCC matching (1 = Red for RGBA imagery)
N_CPUS  = 4      # parallel worker processes

# ── AROSICS local co-registration ───────────────────────────────────────────────
AROSICS_GRID_RES  = 100          # tie-point grid spacing in pixels of the downsampled input
AROSICS_WIN_SIZE  = (512, 512)   # (cols, rows) NCC matching window in pixels
AROSICS_MAX_SHIFT = 50           # maximum expected shift in pixels
AROSICS_MAX_PX    = 4096         # max pixels along the longest edge before passing to AROSICS;
                                 # large mosaics are downsampled to this size to stay within RAM

# Correction strategy after shift detection:
#   "translation" — one constant shift per grid tile (zero pixel resampling;
#                   fast; accurate when shift varies slowly across the mosaic)
#   "spline"      — thin-plate spline warp applied per-pixel inside every tile
#                   (one bilinear resample; handles any spatial shift pattern;
#                   recommended for datasets with strongly non-uniform GPS drift)
AROSICS_CORRECTION    = "translation"  # "translation" or "spline"
                                       # translation: zero pixel resampling, minimal disk use
                                       # spline: per-pixel warp, needs ~2× disk space for tiles
AROSICS_SPLINE_EVAL_N = 16             # only used when AROSICS_CORRECTION = "spline"

