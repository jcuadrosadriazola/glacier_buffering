"""
Centralised paths and constants for glacier buffering analysis.

All external data paths are defined here. Override the root directories
via environment variables CLARA_ROOT and USER_ROOT if running on a
different system.
"""
from pathlib import Path
import os

# ---------------------------------------------------------------------------
# Overridable root directories
# ---------------------------------------------------------------------------
CLARA_ROOT = Path(os.environ.get("CLARA_ROOT", "/home/clara"))
USER_ROOT = Path(os.environ.get("USER_ROOT", "/home/jec18"))

# ---------------------------------------------------------------------------
# JULES-OGGM coupled simulation outputs
# ---------------------------------------------------------------------------
ROOT_JULES = CLARA_ROOT / "project/NbS/jules-output"
HIST_BASE_SCEN = "rcp45"
HIST_BASE_MODEL = "ACCESS1-0"
JULES_HIST = (ROOT_JULES / HIST_BASE_SCEN / HIST_BASE_MODEL /
              f"{HIST_BASE_SCEN}_{HIST_BASE_MODEL}_degradation_coupled_jules_oggm_00_99.nc")

# ---------------------------------------------------------------------------
# OGGM per-glacier tables (392 KM105 glaciers)
# ---------------------------------------------------------------------------
ROOT_OGGM = CLARA_ROOT / "rahu_data/JULES_OGGM/cmip_runs_combined_v3"
CROPPING_PATH = ROOT_OGGM / "latlon_392.csv"
MELT_PATH = ROOT_OGGM / f"{HIST_BASE_SCEN}_{HIST_BASE_MODEL}_melt_m3s-1.csv"
RAIN_PATH = ROOT_OGGM / f"{HIST_BASE_SCEN}_{HIST_BASE_MODEL}_rain_m3s-1.csv"
AREA_CSV_PATH = ROOT_OGGM / f"{HIST_BASE_SCEN}_{HIST_BASE_MODEL}_area_m2.csv"
VOLUME_CSV_PATH = ROOT_OGGM / f"{HIST_BASE_SCEN}_{HIST_BASE_MODEL}_volume_m3.csv"

# ---------------------------------------------------------------------------
# Ancillary gridded data
# ---------------------------------------------------------------------------
GRID_AREA_PATH = CLARA_ROOT / "rahu_data/netcdf/gridcell_area_km105.nc"
HYD_COND_PATH = USER_ROOT / "gis_layer/groundwater/hydrogeo_k.nc"

# ---------------------------------------------------------------------------
# HydroSHEDS / catchment
# ---------------------------------------------------------------------------
DIR_PATH = USER_ROOT / "HydroSheds/sa_dir_3s.tif"
DEM_PATH = USER_ROOT / "HydroSheds/sa_dem_3s.tif"
CATCHMENT_PATH = USER_ROOT / "catchments/km105.shp"

# ---------------------------------------------------------------------------
# Rounce et al. (2023) glacier projections
# ---------------------------------------------------------------------------
ROUNCE_DIR = USER_ROOT / "new/data/nbs_limits/raw/glacier_projections"
CHELSA_BIO15 = USER_ROOT / "new/data/nbs_limits/raw/chelsa/CHELSA_bio15_1981-2010_V.2.1.tif"

# ---------------------------------------------------------------------------
# Demand overlay data
# ---------------------------------------------------------------------------
POP_RASTER = USER_ROOT / "datasets/vulnerability/per_ppp_2020_UNadj_constrained.tif"
LICENSES_PATH = USER_ROOT / "datasets/licenses/Derechos_Uso.shp"
AGRI_PATH = USER_ROOT / "datasets/agriculture/SuperficieAgricolaNacional.shp"
COUNTRY_PATH = USER_ROOT / "datasets/OTCA/countries/per_admbnda_adm0_ign_20200714.shp"

# ---------------------------------------------------------------------------
# License field names (demand overlay)
# ---------------------------------------------------------------------------
LICENSE_VOL_FIELD = "Vol_der"
LICENSE_USE_FIELD = "Der_Tip_Us"
EXCLUDED_LICENSE_USES = {"energetico"}

# ---------------------------------------------------------------------------
# Output directories (relative to repo root)
# ---------------------------------------------------------------------------
REPO_ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = REPO_ROOT / "figures"
TABLE_DIR = REPO_ROOT / "tables"
FIG_DIR.mkdir(parents=True, exist_ok=True)
TABLE_DIR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# Physical constants
# ---------------------------------------------------------------------------
RHO = 1000.0               # Water density (kg/m3)
SECONDS_PER_DAY = 86400

# ---------------------------------------------------------------------------
# Nash cascade calibrated parameters (KM105 outlet)
# ---------------------------------------------------------------------------
K0 = 18.59720523            # Time constant (days)
N0 = 22.57835457            # Number of reservoirs
V_UH = 1.0                 # Volume normalisation

# ---------------------------------------------------------------------------
# RCP/SSP scenarios
# ---------------------------------------------------------------------------
SCENARIOS = ["rcp45", "rcp85"]

# ---------------------------------------------------------------------------
# HydroSHEDS flow routing
# ---------------------------------------------------------------------------
HYDROSHEDS_DIRMAP = (64, 128, 1, 2, 4, 8, 16, 32)
STREAM_THRESHOLD_M2 = 20e6  # 20 km2

# ---------------------------------------------------------------------------
# Analysis time windows
# ---------------------------------------------------------------------------
HIST_LOAD_START, HIST_LOAD_END = "2000-01-01", "2018-12-31"
HIST_START, HIST_END = "2002-01-01", "2018-12-31"    # 2-yr spin-up excluded
FUT_LOAD_START, FUT_LOAD_END = "2081-01-01", "2099-12-31"
FUT_START, FUT_END = "2083-01-01", "2099-12-31"       # 2-yr spin-up excluded

# ---------------------------------------------------------------------------
# Figure DPI
# ---------------------------------------------------------------------------
FIG_DPI = 600
