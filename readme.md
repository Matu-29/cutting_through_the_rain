<div align="center"> 

# Dataset description 

</div> 

## Match-up database of Sentinel-1 wave mode and SWOT KaRIn: wave heights and other parameters


---
### Authors: Maturin SIMONNEAU, Antoine GROUAZEL, Alexis MOUCHE, Fabrice ARDHUIN
---


## Overview

This dataset contains global co-located observations up to 6 hours between Sentinel-1 (Wave Mode, WV) Level-2 Ocean (OCN) products and SWOT (Surface Water and Ocean Topography) Level-2 and Level-3 KaRIn and Poseidon-3C nadir altimeter products, enriched with auxiliary precipitation data (NASA GPM IMERG) and numerical model outputs (WAVEWATCH III, ECMWF/IFS). **Its main purpose is to show thanks to Sentinel-1 data that rain is the most common source of error in SWOT KaRIn SWH measurements. A lot of $H_{s,K}$ measurements present in this dataset are rain-contaminated. The user must be aware of this.** Using rain measurements derived from other satellites (IMERG) enables to remove most of
the rain-affected SWOT data. 

---

## Variable Dictionary (49 Columns)

### 1. Co-location & Spatio-Temporal Metadata

| Column Name | Units / Format | Example | Description |
| :--- | :--- | :--- | :--- |
| `id` | String | `S1WV_s1a_20230727T081657_SWOT_20230727T071946` | Unique co-location match-up identifier combining Sentinel-1 sensor/timestamp and SWOT pass start timestamp. |
| `s1_time` | ISO 8601 UTC | `2023-07-27T08:16:57+00:00` | Acquisition timestamp of the Sentinel-1 WV imagette. |
| `swot_time_at_coloc` | ISO 8601 UTC | `2023-07-27T07:28:13.305794816+00:00` | SWOT acquisition timestamp at the co-location point. |
| `time_diff_seconds` | Seconds (`s`) | `2923.694` | Time difference between Sentinel-1 and SWOT acquisitions (`s1_time - swot_time_at_coloc`). |
| `overlap_pct` | Percentage (`%`) | `26.25` | Spatial overlap percentage between the Sentinel-1 WV imagette footprint (20 km × 20 km) and the SWOT KaRIn swath. |
| `s1_lat` | Degrees North (`°`) | `-59.048` | Center latitude of the Sentinel-1 WV imagette. |
| `s1_lon` | Degrees East (`°`) | `-56.126` | Center longitude of the Sentinel-1 WV imagette `[-180, 180]`. |
| `distance_to_coast` | Meters (`m`) | `230000.0` | Distance from the co-location point to the nearest coastline (in meters). From *L2_LR_SSH_WindWave product.* |
| `distance_to_swot_nadir` | Kilometers (`km`) | `68.0` | Cross-track distance from the co-location point to the SWOT nadir ground track. |

### 2. Sentinel-1 WV Metadata & OCN L2 Parameters

| Column Name | Units / Format | Example | Description |
| :--- | :--- | :--- | :--- |
| `s1_sensor` | String | `s1a` | Sentinel-1 satellite platform identifier (`s1a`, `s1b`, `s1c`, `s1d`). |
| `s1_wv_mode` | String | `wv2` | Sentinel-1 Wave Mode beam configuration (`wv1` at ~23° incidence or `wv2` at ~36.5° incidence). |
| `s1_subpath` | String | `S1A_WV_OCN__2SSV_...` | Official ESA Sentinel-1 Level-2 OCN product identifier (SAFE filename). |
| `s1_path_hpc` | String | `/legacy/project/...` | Internal Ifremer/CERSAT archive path of the source Sentinel-1 L2 file. |
| `oswTotalHs` | Meters (`m`) | `3.354` | Significant wave height ($H_{s, S1}$) derived from Sentinel-1 L2 OCN swell spectra (`osw`). |
| `oswTotalHsStdev` | Meters (`m`) | `0.277` | Standard deviation / uncertainty estimate of `oswTotalHs`. |
| `oswIncidenceAngle` | Degrees (`°`) | `35.867` | Radar incidence angle at the center of the Sentinel-1 WV imagette. |
| `oswLandCoverage` | Ratio / Percentage | `0.0` | Fraction of land covered within the Sentinel-1 WV imagette footprint (`0.0` = open ocean). |
| `oswDepth` | Meters (`m`) | `3741.703` | Water depth (bathymetry) at the imagette location from the Sentinel-1 L2 auxiliary grid. |
| `oswWindSpeed` | `m/s` | `12.256` | 10-m neutral wind speed inverted from the Sentinel-1 OCN product. |
| `oswSkew` | Dimensionless | `2.519` | Skewness of the Sentinel-1 SAR image intensity distribution. |
| `oswKurt` | Dimensionless | `10.468` | Kurtosis of the Sentinel-1 SAR image intensity distribution. |
| `oswNv` | Dimensionless | `1.206` | Normalized variance of the Sentinel-1 SAR image intensity (indicator of sea-surface heterogeneity such as rain cells or fronts). |
| `class_1`, `class_2`, `class_3` | String (Code) | `PW`, `WS`, `AF` | Top-3 geophysical phenomena classes predicted by the Sentinel-1 WV deep-learning classifier introduced by C. Wang et al. (2019). The 11 classes are: `AF`: Atmospheric Fronts, `BS`: Biological Slicks, `IB`: Iceberg, `LW`: Low Wind area, `OF`: Oceanic Front, `PW`: Pure ocean Waves, `RC`: Rain Cells, `SI`: Sea Ice, `WC`: Wind Cells, `WS`: Wind Streaks and `TO`: The Other - when classification is unclear. |
| `prob_1`, `prob_2`, `prob_3` | Probability (`[0, 1]`) | `0.603`, `0.239`, `0.079` | Predicted confidence probabilities associated with `class_1`, `class_2`, and `class_3`, respectively. |

### 3. SWOT Metadata, KaRIn (L2 & L3) & Poseidon-3C Nadir Altimeter

| Column Name | Units / Format | Example | Description |
| :--- | :--- | :--- | :--- |
| `swot_cycle` | Integer | `1` | SWOT orbital cycle number. |
| `swot_pass` | Integer | `171` | SWOT orbital pass (half-orbit) number within the cycle. |
| `swot_crid` | String | `PGD0` | Composite Release ID (CRID) indicating the SWOT ground-segment processing baseline (e.g., `PGD0`, `PIC0`, `PID0`). |
| `swot_path_hpc` | String | `/legacy/project/...` | Internal Ifremer/CERSAT archive path of the source SWOT product. |
| `mean_KR_swh_L2` | Meters (`m`) | `3.42` | Spatial mean of SWOT KaRIn Level-2 SWH (after applying the Level-2 quality flag "swh_karin_qual" == 0) within the co-location footprint |
| `median_KR_swh_L2` | Meters (`m`) | `3.408` | Spatial median of SWOT KaRIn Level-2 SWH (idem) within the co-location footprint. |
| `std_KR_swh_L2` | Meters (`m`) | `0.154` | Spatial standard deviation of SWOT KaRIn Level-2 SWH (idem) within the co-location footprint. |
| `swh_swot_l3_20km` | Meters (`m`) | `3.328` | SWOT KaRIn Level-3 SWH averaged over a 22 km window centered on the co-location ($H_{s, K}$) |
| `swh_swot_l3_20km_std` | Meters (`m`) | `0.153` | Standard deviation of SWOT KaRIn Level-3 SWH within the 22 km window ($\sigma_{H, K}$).|
| `swh_swot_l3_20km_nvalid` | Integer | `55` | Number of valid KaRIn pixels contributing to $H_{s, K}$ ($n_K$). Range: `[0 - 121]`.|
| `swh_swot_l3_status` | String | `ok` | Quality status of $H_{s, K}$ (`ok` or `error`). |
| `swh_poseidon` | Meters (`m`) | `3.332` | SWH from the SWOT nadir altimeter (Poseidon-3C) at the closest along-track point. |
| `swh_rms_poseidon` | Meters (`m`) | `0.21` | Root-Mean-Square (RMS) of the Poseidon-3C nadir SWH measurements ($\sigma_{H, P}$). |
| `swh_denoised_poseidon` | Meters (`m`) | `3.227` | Denoised SWH from the Poseidon-3C nadir altimeter ($H_{s, P}$). |

### 4. Precipitation, Sea Ice & Numerical Model Auxiliaries

| Column Name | Units / Format | Example | Description |
| :--- | :--- | :--- | :--- |
| `max_rainrate_IMERG_20km` | `mm/h` | `0.0` | Maximum surface precipitation rate from NASA GPM IMERG (V07B, Resolution: 1/10°, 30 min) over a 22 km window centered on the co-location. |
| `max_rainrate_IMERG_40km` | `mm/h` | `0.0` | Maximum surface precipitation rate from NASA GPM IMERG (V07B,Resolution: 1/10°, 30 min) over a 42 km window centered on the co-location ($R$) |
| `rain_flag_from_IFS` | Float / Flag | `0.0` | Model-based rain flag derived from ECMWF/IFS atmospheric fields included in the SWOT L2 product (`0.0` = no rain). *From L2_LR_SSH_WindWave product*. **THIS SHOULD NOT BE USED FOR SWH FLAGGING** |
| `dynamic_ice_flag` | Float / Flag | `0.0` | Dynamic sea-ice presence flag (`0.0` = ice-free ocean) based on OSI SAF sea ice concentration. *From L2_LR_SSH_WindWave product*. |
| `oswEcmwfWindSpeed` | `m/s` | `11.287` | Co-located 10-m wind speed from the ECMWF atmospheric model (included in Sentinel-1 L2 OCN). |
| `ww3_hs` | Meters (`m`) | `3.461` | Co-located Significant Wave Height from the WAVEWATCH III (WW3) numerical wave model. |
| `ww3_wavenumber_peakedness` | Dimensionless | `10.41` | Spectral wavenumber peakedness parameter derived from WAVEWATCH III (WW3). |

