"""
coregistration_utils.py — Shared utilities for AROSICS-based co-registration.

Both the reference and target mosaics are read through VRTs and sliced into
a uniform grid of equal-sized cells so that the correction and mosaic steps
have a consistent, predictable tile layout regardless of how the source files
were originally tiled.
"""

import numpy as np
import rasterio
from rasterio.windows import from_bounds as _wfb
from rasterio.transform import Affine
from rasterio.enums import Resampling


# ── VRT builder ───────────────────────────────────────────────────────────────

def build_vrt(tile_list, vrt_path):
    """Build a GDAL VRT mosaic from a list of tile paths."""
    from osgeo import gdal
    gdal.UseExceptions()
    ds = gdal.BuildVRT(vrt_path, sorted(tile_list))
    if ds is None:
        raise RuntimeError(f"gdal.BuildVRT failed for {vrt_path}")
    ds.FlushCache()
    ds = None
    return vrt_path


# ── Tile grid ─────────────────────────────────────────────────────────────────

def compute_grid(tgt_vrt_path, tile_px=4096):
    """
    Partition the target VRT's full extent into a uniform grid of cells.

    Every cell is at most (tile_px × tile_px) pixels.  Edge cells are
    smaller so the grid exactly covers the mosaic.

    Returns a list of tuples:
        (row, col, left, bottom, right, top, w_px, h_px, res)
    """
    with rasterio.open(tgt_vrt_path) as ds:
        b   = ds.bounds
        res = abs(ds.transform.a)

    tile_map = tile_px * res
    n_cols   = int(np.ceil((b.right - b.left)   / tile_map))
    n_rows   = int(np.ceil((b.top   - b.bottom) / tile_map))

    cells = []
    for r in range(n_rows):
        for c in range(n_cols):
            left   = b.left + c * tile_map
            top    = b.top  - r * tile_map
            right  = min(left + tile_map, b.right)
            bottom = max(top  - tile_map, b.bottom)
            w_px   = max(1, round((right  - left)   / res))
            h_px   = max(1, round((top    - bottom) / res))
            cells.append((r, c, left, bottom, right, top, w_px, h_px, res))

    return cells


# ── Raster I/O ────────────────────────────────────────────────────────────────


def read_tile_all(vrt_path, left, bottom, right, top, h_px, w_px):
    """
    Read ALL bands from a VRT at the given map bounds into an array of
    shape (n_bands, h_px, w_px).  Regions outside VRT coverage are zeros.
    """
    with rasterio.open(vrt_path) as src:
        n_bands  = src.count
        out_dtype = src.dtypes[0]
        sb = src.bounds
        il = max(left,   sb.left);   ir = min(right,  sb.right)
        ib = max(bottom, sb.bottom); it = min(top,    sb.top)

        out = np.zeros((n_bands, h_px, w_px), dtype=out_dtype)
        if ir <= il or it <= ib:
            return out

        px_w = (right - left)   / w_px
        px_h = (top   - bottom) / h_px
        ox   = max(0, round((il - left) / px_w))
        oy   = max(0, round((top - it)  / px_h))
        sw   = min(w_px - ox, max(1, round((ir - il) / px_w)))
        sh   = min(h_px - oy, max(1, round((it - ib) / px_h)))
        if sw <= 0 or sh <= 0:
            return out

        win = _wfb(il, ib, ir, it, src.transform)
        sub = src.read(window=win, out_shape=(n_bands, sh, sw),
                       resampling=Resampling.bilinear)
        out[:, oy:oy + sh, ox:ox + sw] = sub

    return out


# ── Corrected-tile writers ────────────────────────────────────────────────────

def write_translation_tile(tgt_vrt, left, bottom, right, top, h_px, w_px,
                            dx_map, dy_map, res, out_path):
    """
    Read all target bands at the given cell bounds, shift the GeoTransform
    origin by (dx_map, dy_map), and write a compressed GeoTIFF.
    No pixel resampling — pixels are identical to the source.
    """
    with rasterio.open(tgt_vrt) as src:
        nodata = src.nodata
        crs    = src.crs
        dtype  = src.dtypes[0]

    data = read_tile_all(tgt_vrt, left, bottom, right, top, h_px, w_px)

    meta = {
        "driver":    "GTiff",
        "dtype":     dtype,
        "nodata":    nodata,
        "width":     w_px,
        "height":    h_px,
        "count":     data.shape[0],
        "crs":       crs,
        "transform": Affine(res, 0, left + dx_map, 0, -res, top + dy_map),
        "compress":  "lzw",
        "predictor": 2,
        "BIGTIFF":   "IF_SAFER",
        "tiled":     True,
        "blockxsize": 512,
        "blockysize": 512,
    }

    # Cast to source dtype (read_tile_all may return float for edge tiles)
    if np.issubdtype(np.dtype(dtype), np.integer):
        info = np.iinfo(np.dtype(dtype))
        data = np.clip(data.astype(np.float32), info.min, info.max)
    data = data.astype(dtype)

    with rasterio.open(out_path, "w", **meta) as dst:
        dst.write(data)
    return out_path



# ── Final mosaic ──────────────────────────────────────────────────────────────

def mosaic_cog(tile_paths, output_path, tmp_dir):
    """
    Mosaic a list of corrected tiles into a single Cloud-Optimized GeoTIFF.

    Uses gdal.Warp instead of BuildVRT + Translate so that tiles with rotated
    GeoTransforms (from write_affine_geotransform_tile) are included correctly.
    gdal.BuildVRT silently skips rotated inputs; gdal.Warp reprojects them to
    a north-up output grid automatically.
    """
    from osgeo import gdal
    gdal.UseExceptions()

    # Always use GTiff, not the COG driver.  The COG driver writes a full
    # uncompressed intermediate copy (~31 GB for a 126k×62k image) before
    # reordering into COG layout — this causes out-of-space errors.
    # GTiff with TILED+COMPRESS streams directly with no intermediate file.
    opts = gdal.WarpOptions(
        format="GTiff",
        creationOptions=[
            "COMPRESS=LZW", "PREDICTOR=2", "BIGTIFF=IF_SAFER",
            "TILED=YES", "BLOCKXSIZE=512", "BLOCKYSIZE=512",
            "NUM_THREADS=ALL_CPUS",
        ],
    )
    out = gdal.Warp(output_path, list(tile_paths), options=opts)
    if out is None:
        raise RuntimeError(f"gdal.Warp failed mosaicking to {output_path}")

    # Build overview pyramids after the warp (not during) so there is no
    # uncompressed intermediate file on disk.  Without these QGIS reads the
    # full-resolution raster when zoomed out, making large mosaics very slow.
    print("  Building overviews ...")
    gdal.SetConfigOption("COMPRESS_OVERVIEW", "LZW")
    gdal.SetConfigOption("PREDICTOR_OVERVIEW", "2")
    out.BuildOverviews("AVERAGE", [2, 4, 8, 16, 32, 64])
    out.FlushCache()
    out = None

    return output_path
