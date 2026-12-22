# SWOT Tools
import xarray as xr
import shapefile as shp 
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from shapely.geometry import box
from shapely.wkt import loads  # In case your polygons are stored as WKT strings
import scipy 

from datetime import datetime
from tqdm import tqdm
from scipy.interpolate import griddata
from scipy.ndimage import binary_dilation

from pyproj import Transformer

import cartopy.crs as ccrs
import cartopy.feature as cfeature


# ###############
# QUICK FORMAT #
# ###############

def _add_features(ax):
    ax.add_feature(cfeature.LAND, color="lightgrey", zorder=3)
    ax.add_feature(cfeature.COASTLINE, linewidth=0.6, zorder=4)
    ax.add_feature(cfeature.BORDERS, linewidth=0.4, zorder=4)
    gl = ax.gridlines(draw_labels=True, linewidth=0.4, color="gray", alpha=0.5, linestyle="--")
    gl.top_labels = gl.right_labels = False
    #ax.set_extent([LON_MIN, LON_MAX, LAT_MIN, LAT_MAX], crs=ccrs.PlateCarree())


def quick_format_ds_swot(ds_swot, area = [-180, 180, -90, 90], already_flipped=False):
    lon_map_min, lon_map_max, lat_map_min, lat_map_max = [area[i] for i in range(4)]
    if not already_flipped:
        ds_swot.coords["longitude"] = (ds_swot.coords["longitude"] + 180) % 360 - 180

    mask = (ds_swot.longitude >= lon_map_min) & (ds_swot.longitude <= lon_map_max) & (ds_swot.latitude >= lat_map_min) & (ds_swot.latitude <= lat_map_max)
    ds_swot = ds_swot.where(mask, drop=False)

    #print(mask.any().item())
    #print(mask.sum().item())
    #ds_swot = ds_swot.where(ds_swot.notnull().any(dim=["num_pixels", "num_sides"]), drop=True) # on vire les rows où y a que des nan, mais on garde toutes les colonnes, sinon après c'est le zbeul pour s'y retrouver (on garde 69 valeurs en mode SWOT standard)

    t_ini_swot = np.nanmin(ds_swot.time.values)
    # Convert np.datetime64 to Python datetime
    t_ini_swot = t_ini_swot.astype('datetime64[s]').tolist()
    # Format the datetime object to desired string format
    t_ini_swot_formatted = t_ini_swot.strftime("%d/%m/%Y %H:%M:%S")
    
    t_end_swot = np.nanmax(ds_swot.time.values)
    # Convert np.datetime64 to Python datetime
    t_end_swot = t_end_swot.astype('datetime64[s]').tolist()
    # Format the datetime object to desired string format
    t_end_swot_formatted = t_end_swot.strftime("%d/%m/%Y %H:%M:%S")

    return ds_swot, t_ini_swot_formatted, t_end_swot_formatted
    
# ── SWOT opening & per-pass KaRIn mask helpers (from user workflow) ───────────

def open_swot(swot_nc_path, lon_map_min=-180, lon_map_max=180, lat_map_min=-90, lat_map_max=90):
    """
    Open a SWOT file and restrict it to the working area.
    Remaps longitude [0,360] → [-180,180] and drops all-NaN rows.
    """
    ds = xr.open_dataset(swot_nc_path)
    ds.coords['longitude'] = (ds.coords['longitude'] + 180) % 360 - 180
    mask = (ds.longitude >= lon_map_min) & (ds.longitude <= lon_map_max) & (ds.latitude  >= lat_map_min) & (ds.latitude  <= lat_map_max)
    #ds = ds.where(mask, drop=True)

    print(mask.any().item())
    print(mask.sum().item())
    # Drop rows that are entirely NaN (keeps all columns)
    ds = ds.where(ds.notnull().any(dim=["num_pixels", "num_lines"]), drop=True)
    
    return ds


def plot_cmems_quiver(ax, ds_cmems, area, scale=30, step=1): 
    lon_map_min, lon_map_max, lat_map_min, lat_map_max = [area[i] for i in range(4)]
    ds_cmems = ds_cmems.sel(longitude = slice(lon_map_min, lon_map_max), latitude = slice(lat_map_min, lat_map_max))

    # Extraire les données pour depth=0
    lon = ds_cmems.longitude.values
    lat = ds_cmems.latitude.values
    uo = ds_cmems.uo.isel(depth=0).values
    vo = ds_cmems.vo.isel(depth=0).values
    
    step = step  
    ax.quiver(
        lon[::step], lat[::step],  
        uo[::step, ::step], vo[::step, ::step],  
        scale=scale,  
        color="black",
        label="CMEMS geostrophic currents", 
        transform=ccrs.PlateCarree(),
        rasterized=True
    )
    
    ax.set_xlabel("Longitude")
    ax.set_ylabel("Latitude")
    ax.legend(loc="upper center")

    return ax


##########################
# DISPLAY CYCLE AND PASS #
##########################


def find_cycle_and_pass_from_Poseidon_3C(ds_swot_poseidon=None, poseidon_path=None):
    if not ds_swot_poseidon:
        ds_swot_poseidon = xr.open_dataset(poseidon_path)
    
    cycle = str(ds_swot_poseidon.attrs["cycle"])
        
    if len(cycle)==1:
        cycle = "00" + cycle
    elif len(n_pass)==2:
        cycle = "0" + cycle
        
    n_pass = str(ds_swot_poseidon.attrs["relative_pass_number"])
    
    if len(n_pass)==1:
        n_pass = "00" + n_pass
    elif len(n_pass)==2:
        n_pass = "0" + n_pass

    return cycle, n_pass


def find_cycle_and_pass_from_L2_LR_SSH(ds_swot=None, swot_path=None):
    if not ds_swot:
        ds_swot = xr.open_dataset(swot_path)
    
    cycle = str(ds_swot.attrs["cycle_number"])
    
    if len(cycle)==1:
        cycle = "00" + cycle
    elif len(cycle)==2:
        cycle = "0" + cycle
        
    n_pass = str(ds_swot.attrs["pass_number"])
    
    if len(n_pass)==1:
        n_pass = "00" + n_pass
    elif len(n_pass)==2:
        n_pass = "0" + n_pass

    return cycle, n_pass


def remove_islands(arr, min_size=10, connectivity=1, copy=True):
    """
    Remove connected components of non-NaN values smaller than min_size.

    Parameters
    ----------
    arr : ndarray
        Input array with numeric entries and np.nan representing missing data.
    min_size : int
        Components with fewer than min_size pixels will be removed (set to np.nan).
    connectivity : int 
        Neighborhood connectivity: 1 for face-adjacent, arr.ndim for full adjacency.
    copy : bool
        If True, operate on a copy and return it; otherwise modify in-place.
    """
    if not isinstance(arr, np.ndarray):
        arr = np.array(arr)
    if copy:
        out = arr.copy()
    else:
        out = arr

    mask = ~np.isnan(out)  # True where data exists (foreground)
    if not np.any(mask):
        return out  # nothing to do

    island_labels, n_island_labels = _label_with_scipy(mask, connectivity=connectivity)
    if n_island_labels == 0:
        return out

    # compute sizes
    # island_labels are 1..n_island_labels
    counts = np.bincount(island_labels.ravel())
    # counts[0] is background count where label==0 (NaN region)
    # For each label i, counts[i] is component size
    # Identify small_island components
    small_island = np.where(counts < min_size)[0]
    # ignore label 0
    small_island = small_island[small_island != 0]

    show_verbose = False
    if show_verbose:
        print("\n")
        print("counts", counts)
        print("np.where(counts < min_size)[0]", np.where(counts < min_size)[0])
        #print("np.argwhere(counts < min_size)[0]", np.argwhere(counts < min_size)[0])
        print("unique_island_labels", np.unique(island_labels))
        print("island_labels", island_labels)
        print("small_island", small_island)
        print("\n")
    
    if small_island.size == 0:
        return out
    
    # set pixels of small_island components to NaN
    mask_small_island = np.isin(island_labels, small_island)
    if show_verbose:
        print("mask_small_island", mask_small_island)
    out[mask_small_island] = np.nan
    return out

# # Demo 1: 1D
# a1 = np.array([np.nan, 1, 2, np.nan, 3, np.nan, 4, 5, 6, np.nan])
# print("Original 1D:", a1)
# res1 = remove_islands(a1, min_size=2)  # remove components smallder than 2
# print("Removed islands (min_size=2):", res1)

# # Demo 2: 2D example
# a2 = np.array([
#     [np.nan, np.nan, np.nan, np.nan, np.nan, np.nan],
#     [np.nan,  1.0,   2.0,   np.nan, 4.0,   np.nan],
#     [np.nan,  3.0,   np.nan, np.nan, 5.0,   np.nan],
#     [np.nan,  np.nan, np.nan, np.nan, np.nan, np.nan],
#     [np.nan,  7.0,   8.0,   9.0,   np.nan, np.nan]
# ])
# print("\nOriginal 2D:\n", a2)
# res2 = remove_islands(a2, min_size=3, connectivity=1)
# print("\nAfter removing islands < 3 (face connectivity):\n", res2)

# # Demo 3: 2D with full connectivity where diagonal joins count
# a3 = np.array([
#     [np.nan, np.nan, np.nan, np.nan],
#     [np.nan, 1.0,    np.nan, np.nan],
#     [np.nan, np.nan, 2.0,    np.nan],
#     [np.nan, np.nan, np.nan, np.nan]
# ])
# print("\nOriginal diag-joined 2D:\n", a3)
# res3_face = remove_islands(a3, min_size=2, connectivity=1)
# print("\nRemoved with face-connectivity (min_size=2):\n", res3_face)

# res3_full = remove_islands(a3, min_size=2, connectivity=2)  # full connectivity in 2D

# print("\nRemoved with full-connectivity (min_size=2):\n", res3_full)

# # Return variables for user inspection in the notebook
# #a1, res1, a2, res2, a3, res3_face, res3_full



def format_ds_swot(ds_swot, lon_map_min, lon_map_max, lat_map_min, lat_map_max, scale_MAD=2.5, untrustable_hs=40, kernel_size_nan=7, step_to_crop_at_edges=2,remove_rain=True, coef_hs_untrustable = 0.3, window_size=60,native_filtering=True):
    ds_swot.coords['longitude'] = (ds_swot.coords['longitude'] + 180) % 360 - 180
    ## On réduit la zone de SWOT à celle de la région choisie
    ds_swot = ds_swot.where((ds_swot.longitude >= lon_map_min) & (ds_swot.longitude <= lon_map_max) & (ds_swot.latitude >= lat_map_min) & (ds_swot.latitude <= lat_map_max), drop=False)
    ds_swot = ds_swot.where(ds_swot.notnull().any(dim=["num_pixels", "num_sides"]), drop=True) # on vire les rows où y a que des nan, mais on garde toutes les colonnes, sinon après c'est le zbeul pour s'y retrouver (on garde 69 valeurs en mode SWOT standard)
    ### Formatting swot track times for plots
    
    t_ini_swot = np.nanmin(ds_swot.time.values)
    # Convert np.datetime64 to Python datetime
    t_ini_swot = t_ini_swot.astype('datetime64[s]').tolist()
    # Format the datetime object to desired string format
    t_ini_swot_formatted = t_ini_swot.strftime("%d/%m/%Y %H:%M:%S")
    
    t_end_swot = np.nanmax(ds_swot.time.values)
    # Convert np.datetime64 to Python datetime
    t_end_swot = t_end_swot.astype('datetime64[s]').tolist()
    # Format the datetime object to desired string format
    t_end_swot_formatted = t_end_swot.strftime("%d/%m/%Y %H:%M:%S")


    ###########################################
    ###########################################
    ####### S W O T   F I L T E R I N G #######
    ###########################################
    ###########################################
    
    #####################################################################
    # FILTERING BAD QUALITY FLAGS, RAIN & UNTRUSTABLE HS (if necessary) #
    #####################################################################    
    
    # Correction des valeurs de HS de mauvaise qualité
    if native_filtering:
        ds_swot = ds_swot.where(ds_swot.swh_karin_qual == 0)
    if remove_rain:
        # On retire les zones de pluie
        ds_swot = ds_swot.where(ds_swot.rain_flag == 0)
    # Hs bizarres
    ds_swot = ds_swot.where(ds_swot.swh_karin <= untrustable_hs) 

    #################################################################
    # FILTERING UNFILTERED RAIN OR BUMPS IN HS CLEARLY NOT PHYSICAL #
    #################################################################

    columns_not_fully_nan = np.argwhere(np.nansum(ds_swot.swh_karin.values,axis=0) !=0) 
    summed_columns_zero_or_non_zero = np.nansum(ds_swot.swh_karin.values,axis=0) != 0
    transitions = np.diff(summed_columns_zero_or_non_zero.astype(int))
    
    start_idxs = np.where(transitions == 1)[0] + 1  # add 1 because diff shifts by one
    end_idxs = np.where(transitions == -1)[0]       # these are already at the right place
    
    ### Print the corresponding values 
    #print("Start values:", summed_columns_zero_or_non_zero[start_idxs])
    #print("End values:", summed_columns_zero_or_non_zero[end_idxs])
    #print("Start indices:", start_idxs)
    #print("End indices:", end_idxs)

    swh_karin_raw =  ds_swot.swh_karin.values.copy()
    swh_karin_clean = np.nan*np.ones(swh_karin_raw.shape)

    #window_size = 100 # km
    W = window_size // 2 # 50, mais comme les pixels sont séparés de 2 km, ça revient à window size

    #if W > swh_karin_raw.shape[0]:
    #    W = swh_karin_raw.shape[0] # pour être sûr que ça plante pas quand on calcule les médianes en boucle for
    
    # On calcule les diff selon x ou selon y, avec algo de différence centrée - comme on a 2km de résolution, et qu'on prend -1 , +1, ça fait du 2dx = 2dy = 4 km)
    swh_karin_diff_x = np.nan*np.ones(swh_karin_raw.shape)
    swh_karin_diff_y = np.nan*np.ones(swh_karin_raw.shape)
    
    for i in range(2):
        try:
            swh_karin_diff_x[:, start_idxs[i] + 1 : end_idxs[i] - 1] = swh_karin_raw[:,start_idxs[i] + 2 : end_idxs[i]] - swh_karin_raw[:,start_idxs[i] : end_idxs[i] - 2]
            swh_karin_diff_y[1:-1,:] = swh_karin_raw[2:,:] - swh_karin_raw[:-2,:]
        except IndexError:
            print(f"ERROR FOR SWOT PATH ASSOCIATED TO {t_ini_swot} --- {t_end_swot}")
            pass

    nlines = swh_karin_raw.shape[0]
    
    for i in range(nlines):
        i0 = max(0, i - W)
        i1 = min(nlines, i + W + 1)
    
        local_window = swh_karin_raw[i0:i1, :]
    
        hsmed = np.nanmedian(local_window)
        #print(f"hs_med = {round(hsmed,2)} m")

        local_mad = np.nanmedian(np.abs(local_window - hsmed))

        #print(f"################ local_mad = {round(local_mad,2)} m")
        
        if np.isnan(hsmed):
            continue
    
        mask_x = np.abs(swh_karin_diff_x[i, :]) >= scale_MAD*local_mad # n fois le MAD, genre 3*MAD # avant: coef_hs_untrustable * hsmed
        mask_y = np.abs(swh_karin_diff_y[i, :]) >= scale_MAD*local_mad # n fois le MAD, genre 3*MAD # avant: coef_hs_untrustable * hsmed
    
        suspect_values_mask = mask_x | mask_y
        suspect_values_mask = (suspect_values_mask) & (np.abs(swh_karin_raw[i, :]) > 1.5) # > 1.5 m car la pluie a juste tendance à augmenter le Hs, pas à le diminuer
        #print(np.abs(swh_karin_raw[i, :]) > 1)
        # ==> ainsi on garde les effets de côte
        
        swh_karin_clean[i, :] = np.where(~suspect_values_mask,swh_karin_raw[i, :],np.nan)
        

    """
    for k in range(swh_karin_raw.shape[0]//W):
        hsmed = np.nanmedian(swh_karin_raw[k*W : (k+1)*W, :])
        print(f"hs_med = {round(hsmed,2)} m")
        std_hs = np.nanstd(swh_karin_raw[k*W : (k+1)*W, :])
        print(f"std_hs = {round(std_hs,2)} m")
        print(f"Coef_physical_hs = {round(100 * (std_hs / hsmed), 2)} %")

        #coef_hs_untrustable = 3 * std_hs 
                                                 
        # Calcul des masques pour le chunk courant
        chunk_diff_x = swh_karin_diff_x[k*W : (k+1)*W, :]
        chunk_diff_y = swh_karin_diff_y[k*W : (k+1)*W, :]
        
        mask_x = np.abs(chunk_diff_x) >= coef_hs_untrustable * hsmed
        mask_y = np.abs(chunk_diff_y) >= coef_hs_untrustable * hsmed
        suspect_values_mask = mask_x | mask_y
    
        # Appliquer le masque au chunk courant de swh_karin_raw
        swh_karin_clean[k*W : (k+1)*W, :] = np.where(~suspect_values_mask, swh_karin_raw[k*W : (k+1)*W, :], np.nan)


    hsmed = np.nanmedian(swh_karin_raw[(k+1)*W :, :])
    print(f"hs_med end = {round(hsmed,2)} m")
    std_hs = np.nanstd(swh_karin_raw[(k+1)*W :, :])
    print(f"std_hs_end = {round(std_hs,2)} m")
    print(f"Coef_physical_hs_end = {round(100 * (std_hs / hsmed), 2)} %")

    #coef_hs_untrustable = 3 * std_hs 
                                             
    # Calcul des masques pour le chunk courant
    chunk_diff_x = swh_karin_diff_x[(k+1)*W :, :]
    chunk_diff_y = swh_karin_diff_y[(k+1)*W :, :]
    
    mask_x = np.abs(chunk_diff_x) >= coef_hs_untrustable * hsmed
    mask_y = np.abs(chunk_diff_y) >= coef_hs_untrustable * hsmed
    suspect_values_mask = mask_x | mask_y

    # Appliquer le masque au chunk courant de swh_karin_raw
    swh_karin_clean[(k+1)*W :, :] = np.where(~suspect_values_mask, swh_karin_raw[(k+1)*W :, :], np.nan)
    """
    
    """
    hsmed = np.nanmedian(swh_karin_raw) #hs médian et surtout pas hs moyen, vu qu'on veut virer les valeurs aberrantes
    #hsmed = np.nanmedian(swh_karin_raw) = 1.897
    # coef_hs_untrustable = 0.25/1.897 # 13.2 % du Hs médian, ça correspond à un écart de 25 cm pour un Hs médian de 1.897 m
    #coef_hs_untrustable = 0.132 # Un écart >= à 13.2 % en valeur absolue du Hs médian pour 4 km, selon x ou selon y, est considéré comme invalide 
    #coef_hs_untrustable = 0.30
    
    mask_x = np.abs(swh_karin_diff_x) >= coef_hs_untrustable * hsmed
    mask_y = np.abs(swh_karin_diff_y) >= coef_hs_untrustable * hsmed
    suspect_values_mask = (mask_x) | (mask_y)
    
    swh_karin_clean[~suspect_values_mask] = swh_karin_raw[~suspect_values_mask]
    """
    
    ds_swot["swh_karin_clean_step_1"] = (("num_lines", "num_pixels"), swh_karin_clean) # tout propre - ou presque: il reste des "îlots" de valeurs cheloues
    
    swh_karin_clean_encore_plus = remove_islands(swh_karin_clean, min_size=50, connectivity=1, copy=True) # youpi, c'est vla propre
    ds_swot["swh_karin_fully_cleaned"] = (("num_lines", "num_pixels"), swh_karin_clean_encore_plus) 

    ds_swot["dHsdx"] =  (("num_lines", "num_pixels"), swh_karin_diff_x/4) # gradient en m/km
    ds_swot["dHsdy"] =  (("num_lines", "num_pixels"), swh_karin_diff_y/4) # gradient en m/km
    
    extending_nan_clusters = False
    
    if extending_nan_clusters: # This is not used anymore, since the dHs/ds filtering works better
        #################################################################
        # EXTENDING NAN CLUSTERS WHILE PREVENTING NAN EDGES PROPAGATION #
        #################################################################
        
        # Step 1: Get 2D base mask from swh_karin
        base_mask = np.isnan(ds_swot.swh_karin.values)  # shape: (275, 69)
        
        # This is for preventing any narrowing of the swath when applying the coarser nan filter: we set False, so binary_dilatation will think there is no nan in the edges, and won't propagate it - but we already filtered out those values in swh_karin before, with the   flags, so no issue
        if len(start_idxs) >= 2: # On a les deux fauchées qui coupent une IW, donc y a bien deux start et deux end - ou alors, si on est à plus de 2, c'est qu'il y a des bandes de full 0 ou nan en plus, comme en Inde le 17/05/2024
            base_mask[:, 0:start_idxs[0]] = False
            base_mask[:, end_idxs[0] + 1 : start_idxs[1]] = False
            base_mask[:, end_idxs[-1] + 1 :] = False
        elif len(start_idxs) == 1: # on a qu'une seule fauchée qui coupe la IW, donc un seul start et un seul end
            base_mask[:,0:start_idxs[0]] = False
            base_mask[:, end_idxs[0] + 1 :] = False
    
        elif len(start_idxs) == 0: # la IW a du couper la fauchée à son extrémité, on est déjà dans les nan
            base_mask[:,:] = False
            
            
        # Step 2: Expand NaNs using binary dilation (3x3 neighborhood)
        dilated_mask = binary_dilation(base_mask, structure=np.ones((kernel_size_nan, kernel_size_nan)))  # shape: (275, 69)
        # Step 3: Apply mask to swh_karin only
        swh_karin_masked = ds_swot.swh_karin.where(~dilated_mask)
        # Replace the original variable in the dataset
        ds_swot["swh_karin"] = swh_karin_masked
    
    
    ###################################
    # REMOVING THE EDGES OF THE SWATH #
    ###################################

    swh_karin_raw =  ds_swot.swh_karin.values.copy()
    swh_karin_clean =  ds_swot["swh_karin_clean_step_1"].values.copy()
    swh_karin_clean_encore_plus = ds_swot["swh_karin_fully_cleaned"].values.copy()
    
    ds_swot["swh_karin_raw"] = (("num_lines", "num_pixels"), swh_karin_raw)

    
    if len(start_idxs) >= 2: # On a les deux fauchées qui coupent une IW, donc y a bien deux start et deux end
        swh_karin_raw[:,: start_idxs[0] + step_to_crop_at_edges] = np.nan
        swh_karin_raw[:,end_idxs[-1] + 1 - step_to_crop_at_edges :] = np.nan
    elif len(start_idxs) == 1: # on a qu'une seule fauchée qui coupe la IW, donc un seul start et un seul end
        swh_karin_raw[:,: start_idxs[0] + step_to_crop_at_edges] = np.nan
        swh_karin_raw[:,end_idxs[0] + 1 - step_to_crop_at_edges :] = np.nan

    if len(start_idxs) >= 2: # On a les deux fauchées qui coupent une IW, donc y a bien deux start et deux end
        swh_karin_clean[:,: start_idxs[0] + step_to_crop_at_edges] = np.nan
        swh_karin_clean[:,end_idxs[-1] + 1 - step_to_crop_at_edges :] = np.nan
    elif len(start_idxs) == 1: # on a qu'une seule fauchée qui coupe la IW, donc un seul start et un seul end
        swh_karin_clean[:,: start_idxs[0] + step_to_crop_at_edges] = np.nan
        swh_karin_clean[:,end_idxs[0] + 1 - step_to_crop_at_edges :] = np.nan

    if len(start_idxs) >= 2: # On a les deux fauchées qui coupent une IW, donc y a bien deux start et deux end
        swh_karin_clean_encore_plus[:,: start_idxs[0] + step_to_crop_at_edges] = np.nan
        swh_karin_clean_encore_plus[:,end_idxs[-1] + 1 - step_to_crop_at_edges :] = np.nan
    elif len(start_idxs) == 1: # on a qu'une seule fauchée qui coupe la IW, donc un seul start et un seul end
        swh_karin_clean_encore_plus[:,: start_idxs[0] + step_to_crop_at_edges] = np.nan
        swh_karin_clean_encore_plus[:,end_idxs[0] + 1 - step_to_crop_at_edges :] = np.nan

    #print(np.nansum(swh_karin_raw,axis=0) != 0)
    #print(np.nansum(ds_swot.swh_karin.values,axis=0) != 0)
    
    ds_swot["swh_karin_clean_step_1"] = (("num_lines", "num_pixels"), swh_karin_clean)
    ds_swot["swh_karin_fully_cleaned"] = (("num_lines", "num_pixels"), swh_karin_clean_encore_plus)
    ds_swot["swh_karin"] = (("num_lines", "num_pixels"), swh_karin_clean_encore_plus)
    

    return ds_swot, t_ini_swot_formatted, t_end_swot_formatted


