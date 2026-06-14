"""
visualize_matches.py — AROSICS shift visualiser.

Runs AROSICS COREG_LOCAL.calculate_spatial_shifts() on the full VRT mosaic and
produces a tie-point shift-magnitude scatter map and a GeoPackage with:
  tie_point_stats  (Point)      — one point per tie point with shift attributes
  shift_vectors    (LineString) — start = tie point, end = shifted position

Outputs are written to match_visualizations_arosics/.
"""

import os
import sys
import glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import coregistration_utils as ict

from config import REFERENCE_GLOB as REFERENCE, TARGET_GLOB as TARGET
from config import BAND
from config import N_CPUS, AROSICS_GRID_RES, AROSICS_WIN_SIZE, AROSICS_MAX_SHIFT, AROSICS_MAX_PX

OUTPUT_DIR = "match_visualizations_arosics"

SAVE_GEOPACKAGE = True


# ── Helpers ────────────────────────────────────────────────────────────────────

def _downsample(vrt_path, out_path, max_px):
    from osgeo import gdal
    import rasterio
    with rasterio.open(vrt_path) as ds:
        w, h = ds.width, ds.height
    scale = min(1.0, max_px / max(w, h))
    new_w = max(1, int(round(w * scale)))
    new_h = max(1, int(round(h * scale)))
    print(f"  {os.path.basename(vrt_path)}  {w}×{h}  →  {new_w}×{new_h} px")
    tmp = gdal.Translate(out_path, vrt_path,
                         width=new_w, height=new_h,
                         resampleAlg=gdal.GRA_Average,
                         format='GTiff',
                         creationOptions=['COMPRESS=DEFLATE'])
    tmp.FlushCache()
    tmp = None


def _raster_corners(path):
    import rasterio
    with rasterio.open(path) as ds:
        b = ds.bounds
    return [[b.left, b.top], [b.right, b.top],
            [b.right, b.bottom], [b.left, b.bottom]]


def _run_arosics_shifts(ref_vrt, tgt_vrt):
    from arosics import COREG_LOCAL

    ref_small = os.path.join(OUTPUT_DIR, "_ref_arosics.tif")
    tgt_small = os.path.join(OUTPUT_DIR, "_tgt_arosics.tif")

    print(f"Downsampling inputs to ≤{AROSICS_MAX_PX} px for AROSICS ...")
    _downsample(ref_vrt, ref_small, AROSICS_MAX_PX)
    _downsample(tgt_vrt, tgt_small, AROSICS_MAX_PX)

    print(f"\nRunning AROSICS shift detection  "
          f"(grid_res={AROSICS_GRID_RES} px, "
          f"window={AROSICS_WIN_SIZE}, "
          f"max_shift={AROSICS_MAX_SHIFT} px, "
          f"band={BAND}) ...")
    CRL = COREG_LOCAL(
        ref_small, tgt_small,
        grid_res=AROSICS_GRID_RES,
        window_size=AROSICS_WIN_SIZE,
        max_shift=AROSICS_MAX_SHIFT,
        nodata=(0, 0),
        r_b4match=BAND,
        s_b4match=BAND,
        CPUs=N_CPUS,
        progress=True,
        data_corners_ref=_raster_corners(ref_small),
        data_corners_tgt=_raster_corners(tgt_small),
    )
    CRL.calculate_spatial_shifts()

    for p in (ref_small, tgt_small):
        try:
            os.remove(p)
        except OSError:
            pass

    return CRL.CoRegPoints_table


def _save_shift_map(table, out_path):
    """
    Scatter map of AROSICS tie points coloured by absolute shift magnitude.
    Valid (OUTLIER==False), quality-filtered (OUTLIER==True), and no-match
    (-9999) points are plotted with distinct markers.
    """
    xs = table["X_MAP"].values.astype(float)
    ys = table["Y_MAP"].values.astype(float)

    valid     = table["OUTLIER"].__eq__(False).values
    filtered  = table["OUTLIER"].__eq__(True).values
    unmatched = ~valid & ~filtered

    shifts = (table.loc[table["OUTLIER"].__eq__(False), "ABS_SHIFT"]
              .values.astype(float)
              if "ABS_SHIFT" in table.columns else np.array([]))

    fig, ax = plt.subplots(figsize=(10, 8))
    ax.set_facecolor("#1e1e1e")
    fig.patch.set_facecolor("#1e1e1e")

    if valid.any() and len(shifts) > 0:
        vmax = max(float(shifts.max()), 1e-9)
        sc = ax.scatter(xs[valid], ys[valid], c=shifts,
                        cmap="RdYlGn_r", s=40, zorder=3,
                        vmin=0, vmax=vmax, label=f"Valid ({valid.sum()})")
        cb = plt.colorbar(sc, ax=ax)
        cb.set_label("ABS_SHIFT (map units)", color="white")
        cb.ax.yaxis.set_tick_params(color="white")
        plt.setp(cb.ax.yaxis.get_ticklabels(), color="white")

    if filtered.any():
        ax.scatter(xs[filtered], ys[filtered], c="#ff6633",
                   marker="x", s=40, linewidths=1.2, zorder=4,
                   label=f"Filtered outlier ({filtered.sum()})")

    if unmatched.any():
        ax.scatter(xs[unmatched], ys[unmatched], c="#555555",
                   marker=".", s=15, zorder=2,
                   label=f"No match ({unmatched.sum()})")

    med_shift = float(np.median(shifts)) if len(shifts) > 0 else 0.0
    ax.text(0.02, 0.98,
            f"Total: {len(table)}  |  valid: {int(valid.sum())}  "
            f"filtered: {int(filtered.sum())}  no-match: {int(unmatched.sum())}  |  "
            f"median shift: {med_shift:.3e} map units",
            transform=ax.transAxes, va="top", fontsize=8, color="white",
            bbox=dict(fc="#333333", alpha=0.75, boxstyle="round,pad=0.3"))

    for spine in ax.spines.values():
        spine.set_edgecolor("#555555")
    ax.set_xlabel("X (map units)", color="white")
    ax.set_ylabel("Y (map units)", color="white")
    ax.set_title("AROSICS Local Co-registration — Tie-point Shift Map",
                 fontsize=11, color="white")
    ax.tick_params(colors="white", labelsize=7)
    legend = ax.legend(fontsize=8, facecolor="#333333", edgecolor="#555555")
    for text in legend.get_texts():
        text.set_color("white")

    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight", facecolor="#1e1e1e")
    plt.close(fig)
    print(f"  Shift map saved → {out_path}")


def _save_geopackage(table, ref_vrt, out_path):
    """
    Write two GeoPackage layers:
      tie_point_stats   Point      — one point per tie point with shift attributes
      shift_vectors     LineString — start = tie point, end = shifted position
    """
    from osgeo import gdal as _gdal, ogr as _ogr, osr as _osr

    ds = _gdal.Open(ref_vrt, _gdal.GA_ReadOnly)
    srs = _osr.SpatialReference()
    srs.ImportFromWkt(ds.GetProjection())
    ds = None
    is_geographic = bool(srs.IsGeographic())

    if os.path.exists(out_path):
        os.remove(out_path)

    drv  = _ogr.GetDriverByName("GPKG")
    gpkg = drv.CreateDataSource(out_path)

    attr_fields = [
        ("X_SHIFT_M",   _ogr.OFTReal),
        ("Y_SHIFT_M",   _ogr.OFTReal),
        ("ABS_SHIFT",   _ogr.OFTReal),
        ("ANGLE",       _ogr.OFTReal),
        ("RELIABILITY", _ogr.OFTReal),
        ("OUTLIER",     _ogr.OFTInteger),
    ]

    lyr_pts = gpkg.CreateLayer("tie_point_stats", srs=srs, geom_type=_ogr.wkbPoint)
    for fname, ftype in [("X_MAP", _ogr.OFTReal), ("Y_MAP", _ogr.OFTReal)] + attr_fields:
        lyr_pts.CreateField(_ogr.FieldDefn(fname, ftype))

    lyr_vec = gpkg.CreateLayer("shift_vectors", srs=srs, geom_type=_ogr.wkbLineString)
    for fname, ftype in attr_fields:
        lyr_vec.CreateField(_ogr.FieldDefn(fname, ftype))

    def _col(row, name, default=0.0):
        return float(row[name]) if name in table.columns and row[name] == row[name] else default

    for _, row in table.iterrows():
        x     = float(row["X_MAP"])
        y     = float(row["Y_MAP"])
        dx_m  = _col(row, "X_SHIFT_M")
        dy_m  = _col(row, "Y_SHIFT_M")
        abs_s = _col(row, "ABS_SHIFT")
        angle = _col(row, "ANGLE")
        rel   = _col(row, "RELIABILITY")
        try:
            out = int(row["OUTLIER"]) if "OUTLIER" in table.columns else 0
        except (ValueError, TypeError):
            out = 0

        pt = _ogr.Geometry(_ogr.wkbPoint)
        pt.AddPoint_2D(x, y)
        feat = _ogr.Feature(lyr_pts.GetLayerDefn())
        feat.SetGeometry(pt)
        feat["X_MAP"] = x;        feat["Y_MAP"]     = y
        feat["X_SHIFT_M"] = dx_m; feat["Y_SHIFT_M"] = dy_m
        feat["ABS_SHIFT"]   = abs_s; feat["ANGLE"]       = angle
        feat["RELIABILITY"] = rel;   feat["OUTLIER"]     = out
        lyr_pts.CreateFeature(feat)

        # Skip outFillVal=-9999 rows — they have no valid shift
        if abs(dx_m) >= 9999:
            continue

        if is_geographic:
            lat_rad = np.radians(y)
            dx_crs = dx_m / (111320.0 * max(np.cos(lat_rad), 1e-9))
            dy_crs = dy_m / 111320.0
        else:
            dx_crs, dy_crs = dx_m, dy_m

        line = _ogr.Geometry(_ogr.wkbLineString)
        line.AddPoint_2D(x, y)
        line.AddPoint_2D(x + dx_crs, y + dy_crs)
        feat = _ogr.Feature(lyr_vec.GetLayerDefn())
        feat.SetGeometry(line)
        feat["X_SHIFT_M"] = dx_m; feat["Y_SHIFT_M"] = dy_m
        feat["ABS_SHIFT"]   = abs_s; feat["ANGLE"]       = angle
        feat["RELIABILITY"] = rel;   feat["OUTLIER"]     = out
        lyr_vec.CreateFeature(feat)

    gpkg.FlushCache()
    gpkg = None
    print(f"  GeoPackage saved → {out_path}")
    print(f"    Layers: tie_point_stats, shift_vectors")


# ── Main ───────────────────────────────────────────────────────────────────────

def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    ref_tiles = sorted(glob.glob(REFERENCE))
    tgt_tiles = sorted(glob.glob(TARGET))
    if not ref_tiles:
        raise FileNotFoundError(f"No reference files matched: {REFERENCE}")
    if not tgt_tiles:
        raise FileNotFoundError(f"No target files matched: {TARGET}")

    print(f"Reference : {len(ref_tiles)} file(s)")
    print(f"Target    : {len(tgt_tiles)} file(s)")

    ref_vrt = os.path.join(OUTPUT_DIR, "_ref.vrt")
    tgt_vrt = os.path.join(OUTPUT_DIR, "_tgt.vrt")
    ict.build_vrt(ref_tiles, ref_vrt)
    ict.build_vrt(tgt_tiles, tgt_vrt)

    table = _run_arosics_shifts(ref_vrt, tgt_vrt)

    n_total = len(table)
    if "OUTLIER" in table.columns:
        valid_mask  = table["OUTLIER"].__eq__(False)
        n_valid     = int(valid_mask.sum())
        n_filtered  = int(table["OUTLIER"].__eq__(True).sum())
        n_unmatched = n_total - n_valid - n_filtered
        med_shift   = (float(table.loc[valid_mask, "ABS_SHIFT"].median())
                       if "ABS_SHIFT" in table.columns else 0.0)
    else:
        n_valid = n_total; n_filtered = 0; n_unmatched = 0; med_shift = 0.0

    print(f"\n{n_valid}/{n_total} tie points valid  "
          f"(filtered: {n_filtered}  no-match: {n_unmatched})  "
          f"median shift: {med_shift:.3e} map units")

    map_path = os.path.join(OUTPUT_DIR, "match_map.png")
    _save_shift_map(table, map_path)

    if SAVE_GEOPACKAGE:
        gpkg_path = os.path.join(OUTPUT_DIR, "matches_arosics.gpkg")
        _save_geopackage(table, ref_vrt, gpkg_path)

    for p in (ref_vrt, tgt_vrt):
        try:
            os.remove(p)
        except OSError:
            pass

    print(f"\nDone.  Output folder: {OUTPUT_DIR}/")
    print(f"  Shift map  : match_map.png")
    if SAVE_GEOPACKAGE:
        print(f"  GeoPackage : matches_arosics.gpkg")
        print(f"    Layers   : tie_point_stats, shift_vectors")


if __name__ == "__main__":
    main()
