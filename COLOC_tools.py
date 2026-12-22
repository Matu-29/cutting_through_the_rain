# Coloc Tools
import xarray as xr
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import scipy 

from datetime import datetime
from tqdm import tqdm
from scipy.interpolate import griddata

from pyproj import Transformer

import cartopy.crs as ccrs
import cartopy.feature as cfeature

from shapely.geometry import Polygon, mapping
from shapely.ops import unary_union
from shapely.validation import make_valid

import RAIN_tools as rt


def haversine_vectorized(lons, lats, lon0, lat0):
    R = 6371.0
    lon1, lat1 = np.radians(lons), np.radians(lats)
    lon2, lat2 = np.radians(lon0), np.radians(lat0)

    dlon = lon2 - lon1
    dlat = lat2 - lat1

    a = np.sin(dlat / 2)**2 + np.cos(lat1) * np.cos(lat2) * np.sin(dlon / 2)**2
    c = 2 * np.arctan2(np.sqrt(a), np.sqrt(1 - a))
    distances = R * c
    return distances

def KR_coords_from_matchup_center(lons, lats, lon0, lat0):
    distances = haversine_vectorized(lons, lats, lon0, lat0)
    min_idx = np.unravel_index(np.argmin(distances), distances.shape)
    num_line, num_pixel = min_idx
    return num_line, num_pixel


def local_stats(da, i_line, i_pixel, radius=5, var_suffix="KR_swh"):
    n_lines = da.sizes["num_lines"]
    n_pixels = da.sizes["num_pixels"]

    # neighborhood
    neigh = da.isel(num_lines=slice(max(0, i_line-radius), min(n_lines, i_line+radius+1)),
                    num_pixels=slice(max(0, i_pixel-radius), min(n_pixels, i_pixel+radius+1)))

    vals = neigh.values.ravel()
    vals = vals[~np.isnan(vals)]
    median = np.median(vals)

    return {
        f"mean_{var_suffix}": round(float(np.mean(vals)),2),
        f"std_{var_suffix}": round(float(np.std(vals)),2),
        f"median_{var_suffix}": round(float(median),2),
        f"mad_{var_suffix}": round(float(np.median(np.abs(vals - median))),2),
        f"max_{var_suffix}": round(float(np.max(vals)),2)
    }

def interpolate_IMERG_on_KR(ds_swot, IMERG_ROOT):
    t_vals = pd.to_datetime(ds_swot["time"].values.ravel())
    t_vals = t_vals[~pd.isnull(t_vals)]
    if len(t_vals) == 0:
        #skip_imerg += 1
        return None
    
    t_start = t_vals.min()
    t_end   = t_vals.max()
    t_mid   = t_start + (t_end - t_start) / 2
    ds_swot.close()

    # ── 1. Find closest IMERG granule ─────────────────────────────────────
    f_b, f_a, w_a = rt.imerg_bracket(t_mid, IMERG_ROOT)
    f_c = rt.imerg_closest(t_mid, IMERG_ROOT)
    if f_c is None:
        #miss_imerg += 1
        return None
    if (f_b or f_a) is None:
        print("orpi")
        miss_imerg += 1
        return None

    # ── 3. Read  IMERG ──────────────────────────
    try:
        p_c, lon_i, lat_i = rt.read_imerg_precip(f_c)#, LON_MIN, LON_MAX, LAT_MIN, LAT_MAX)
        p_b, lon_i, lat_i = rt.read_imerg_precip(f_b)
        p_a, lon_i, lat_i = rt.read_imerg_precip(f_a)
    except Exception as exc:
        print(f"  [WARN] IMERG read {f_c.name}: {exc}")
        #skip_imerg += 1 
        return None

    # -- APPLICATION DU MAXI-BULLDOZER -- # 
    # Weighted sum; NaN propagates only if BOTH granules are NaN             
    # DOCUMENTATION: np.where(condition,x,y) <==> where condition True, yield x, otherwise yield y.
    p_interp = np.where(
        np.isfinite(p_b) | np.isfinite(p_a),
        np.where(np.isfinite(p_b), (1 - w_a) * p_b, 0) +
        np.where(np.isfinite(p_a),       w_a  * p_a, 0),
        np.nan,
    )  # shape (lat_imerg, lon_imerg)

    # ── 4. Regrid IMERG onto the common grid ──────────────────────────────────
    # IMERG is already 0.1°; use xarray bilinear interp (works for any GRID_RES)
    da_imerg = xr.DataArray(
        p_interp,
        coords={"lat": lat_i, "lon": lon_i},
        dims=["lat", "lon"],
    )
    da_regrid = da_imerg.interp(lat=ds_swot.latitude, lon=ds_swot.longitude, method="linear")
    ds_imerg_regrid = da_regrid.to_dataset(name="precipitation")
    return ds_imerg_regrid



def extract_swot_edges(ds_swot: xr.Dataset) -> dict:
    """
    Load only the SWOT swath-edge pixels into memory (tiny fraction of the
    full 129 MB dataset).

    Longitude normalisation (2.2): the formula (lon + 180) % 360 - 180 maps
    any value in [0, 360] to [-180, 180] and is a strict no-op for values
    already in [-180, 180].  It is always applied as a safety measure.

    Returns a dict:
        lons, lats  : (n_lines, 4) arrays  — the 4 edge columns, NaN where masked
        valid_mask  : (n_lines,) bool — True where both edge cols are finite
        times       : (n_lines,)  datetime64
        lon_min/max, lat_min/max : tight bbox of all valid edge pixels
    """

    SWOT_EDGE_INDICES = [0, 29, 39, -1]

    lons  = ds_swot.longitude.isel(num_pixels=SWOT_EDGE_INDICES).values  # (lines, 4)
    lons  = (lons + 180) % 360 - 180   # normalise to [-180, 180]  (fix 2.2)
    lats  = ds_swot.latitude.isel(num_pixels=SWOT_EDGE_INDICES).values   # (lines, 4)
    times = ds_swot.time.values                                            # (lines,)

    # Cap rows (top/bottom) connecting the two sub-swaths, mirroring
    # plot_swot_footprint: columns 0..28 and 39..end for first and last line.
    n_pix = ds_swot.sizes["num_pixels"]
    left_cols  = list(range(SWOT_EDGE_INDICES[0], SWOT_EDGE_INDICES[1]))
    right_cols = list(range(SWOT_EDGE_INDICES[2], n_pix))

    cap_lons = np.concatenate([
        ds_swot.longitude.isel(num_lines=0,  num_pixels=left_cols).values,
        ds_swot.longitude.isel(num_lines=0,  num_pixels=right_cols).values,
        ds_swot.longitude.isel(num_lines=-1, num_pixels=left_cols).values,
        ds_swot.longitude.isel(num_lines=-1, num_pixels=right_cols).values,
    ])
    cap_lons = (cap_lons + 180) % 360 - 180   # normalise  (fix 2.2)

    cap_lats = np.concatenate([
        ds_swot.latitude.isel(num_lines=0,  num_pixels=left_cols).values,
        ds_swot.latitude.isel(num_lines=0,  num_pixels=right_cols).values,
        ds_swot.latitude.isel(num_lines=-1, num_pixels=left_cols).values,
        ds_swot.latitude.isel(num_lines=-1, num_pixels=right_cols).values,
    ])

    all_lons = np.concatenate([lons.ravel(), cap_lons])
    all_lats = np.concatenate([lats.ravel(), cap_lats])
    valid    = np.isfinite(all_lons) & np.isfinite(all_lats)

    # Row-level validity mask: a line is usable only if ALL 4 edge cols are finite.
    # This is used in swot_footprint_polygon to drop masked/cut lines (fix 2.1).
    valid_rows = np.all(np.isfinite(lons) & np.isfinite(lats), axis=1)  # axis = 1: on regarde les 4 edges # (lines,) 

    return {
        "lons":       lons,
        "lats":       lats,
        "valid_rows": valid_rows,
        "times":      times,
        "lon_min":    float(np.nanmin(all_lons[valid])),
        "lon_max":    float(np.nanmax(all_lons[valid])),
        "lat_min":    float(np.nanmin(all_lats[valid])),
        "lat_max":    float(np.nanmax(all_lats[valid])),
    }

def _unwrap_longitudes(lons):
    
    #Remove antimeridian jumps by working in a continuous longitude space.
    
    lons = np.asarray(lons, dtype=float)

    rad = np.deg2rad(lons)
    unwrapped = np.rad2deg(np.unwrap(rad, axis=0))

    return unwrapped


def swot_footprint_polygon(edges):
    """
    Build a Shapely geometry from SWOT swath edges (a dict).

    Column layout of edges["lons"] / edges["lats"] (4 cols):
        0 → outer-left   1 → inner-left   2 → inner-right   3 → outer-right

    Fix 2.1: rows where any of the 4 edge columns is NaN (masked pixels on
    cut/partial SWOT tracks, over land, or at the polar boundary) are dropped
    before constructing the polygon rings.  make_valid() is applied to each
    sub-polygon before the union to avoid TopologyException.
    """
    lons = edges["lons"]          # (n_lines, 4)
    lats = edges["lats"]
    ok   = edges["valid_rows"]    # (n_lines,) bool — True where all 4 cols finite

    #lons_ok = lons[ok]
    lons_ok = _unwrap_longitudes(lons[ok])
    lats_ok = lats[ok]

    if lons_ok.shape[0] < 3:
        raise ValueError(
            f"Too few valid edge rows after NaN filtering ({lons_ok.shape[0]}); "
            "SWOT track may be entirely masked."
        )

    step = 50  # 1 point tous les 100 km 
    
    left_outer  = list(zip(lons_ok[::step, 0], lats_ok[::step, 0]))
    left_inner  = list(zip(lons_ok[::step, 1], lats_ok[::step, 1]))
    right_inner = list(zip(lons_ok[::step, 2], lats_ok[::step, 2]))
    right_outer = list(zip(lons_ok[::step, 3], lats_ok[::step, 3]))

    poly_left  = _make_sub_polygon(left_outer  + list(reversed(left_inner)))
    poly_right = _make_sub_polygon(right_inner + list(reversed(right_outer)))

    candidates = [p for p in (poly_left, poly_right) if p is not None]
    if not candidates:
        raise ValueError("Both sub-swath polygons are empty after NaN filtering.")

    combined = unary_union(candidates)
    if not combined.is_valid:
        combined = make_valid(combined)
    return combined




def view_s1_scene_polygon(ds_wv, swot_lon_max=179):
    poly = ds_wv["polygon"].values
    lons, lats = poly[0, :], poly[1, :]
    #lons = np.asarray(row["polygon_lons"], dtype=float).copy()  # -0.1, 0.1 ou 179.9, -179.9 
    if swot_lon_max >= 180:
        # Work in [0,360]
        lons = (lons + 360) % 360  # 359.9, 0.1  ou 179.9, 180.1

        # Crosses Greenwich?
        if np.ptp(lons) > 180:   
            lons[lons < 180] += 360  # 359.9, 360.1

    else:
        # Work in [-180,180]  ==>  # -0.1, 0.1 ou 179.9, -179.9 

        # Crosses the dateline?
        if np.ptp(lons) > 180:  
            lons[lons > 0] -= 360    # -180.1, 179.9
 
    wv_poly = Polygon(zip(lons, lats))

    if not wv_poly.is_valid:
        wv_poly = wv_poly.buffer(0)

    return wv_poly



def _make_sub_polygon(coords):
    """
    Build a single sub-swath polygon from a list of (lon, lat) coordinate pairs,
    applying make_valid() to repair any geometry issues caused by cut/partial tracks.
    Returns None if fewer than 3 valid points remain after NaN filtering.
    """
    # Drop any pairs that slipped through with non-finite values
    clean = [(x, y) for x, y in coords if np.isfinite(x) and np.isfinite(y)]
    if len(clean) < 3:
        return None
    poly = Polygon(clean)
    if not poly.is_valid:
        poly = make_valid(poly)
    # make_valid may return a GeometryCollection; extract only Polygons
    if poly.geom_type == "GeometryCollection":
        polys = [g for g in poly.geoms if g.geom_type in ("Polygon", "MultiPolygon")]
        if not polys:
            return None
        poly = unary_union(polys)
    return poly



def plot_multipolygon(mp, ax, label=None, color="blue"):
    for i, poly in enumerate(mp.geoms):
        x, y = poly.exterior.xy
        ax.plot(x, y, color=color, label=label if i == 0 else None, transform=ccrs.PlateCarree(), rasterized=True)

        # Optional: show holes
        for interior in poly.interiors:
            hx, hy = interior.xy
            ax.plot(hx, hy, color=color, transform=ccrs.PlateCarree())