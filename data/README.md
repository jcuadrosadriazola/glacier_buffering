# Input Data Requirements

This repository does not include the input datasets due to their size.
Below is a description of each required dataset, its source, and expected location.

## JULES-OGGM Coupled Simulations

- **Source:** Mackay et al. (2025), *The Cryosphere*, 19, 685-712
- **File:** `rcp45_ACCESS1-0_degradation_coupled_jules_oggm_00_99.nc` (~32 GB)
- **Variables:** melt, surf_roff, sub_surf_roff, area, perc
- **Coverage:** Daily, 2000-2099, Vilcanota-Urubamba basin
- **Set env var:** `CLARA_ROOT` to the parent directory containing `project/NbS/jules-output/`

## OGGM Per-Glacier Tables

- **Source:** Same as above (OGGM component of coupled model)
- **Files:** `latlon_392.csv`, `*_melt_m3s-1.csv`, `*_rain_m3s-1.csv`, `*_area_m2.csv`, `*_volume_m3.csv`
- **Location:** Under `CLARA_ROOT/rahu_data/JULES_OGGM/cmip_runs_combined_v3/`

## Grid Cell Areas

- **File:** `gridcell_area_km105.nc`
- **Location:** `CLARA_ROOT/rahu_data/netcdf/`

## Hydraulic Conductivity

- **File:** `hydrogeo_k.nc`
- **Location:** `USER_ROOT/gis_layer/groundwater/`

## HydroSHEDS

- **Source:** https://www.hydrosheds.org/
- **Files:** `sa_dir_3s.tif` (flow direction), `sa_dem_3s.tif` (DEM)
- **Location:** `USER_ROOT/HydroSheds/`

## Catchment Boundary

- **File:** `km105.shp` (KM105 sub-basin of Vilcanota-Urubamba)
- **Location:** `USER_ROOT/catchments/`

## Rounce et al. (2023) Glacier Projections

- **Source:** NSIDC (doi:10.5067/P8BN9VO9ZNXL)
- **Files:** `Global_reg_allvns_50sets_2000_2100-ssps.nc` + per-region batch files
- **Location:** `USER_ROOT/new/data/nbs_limits/raw/glacier_projections/`
- **Size:** ~125 GB total

## CHELSA Bioclimatic Variables

- **Source:** https://chelsa-climate.org/
- **File:** `CHELSA_bio15_1981-2010_V.2.1.tif` (precipitation seasonality)
- **Location:** `USER_ROOT/new/data/nbs_limits/raw/chelsa/`

## Demand Overlay Data (Supplementary)

- Population: WorldPop constrained 2020 (`USER_ROOT/datasets/vulnerability/`)
- Water licenses: ANA Peru (`USER_ROOT/datasets/licenses/Derechos_Uso.shp`)
- Agriculture: MIDAGRI Peru (`USER_ROOT/datasets/agriculture/`)

## Environment Variables

Set these to override default data locations:
```bash
export CLARA_ROOT=/path/to/clara_data
export USER_ROOT=/path/to/user_data
```
