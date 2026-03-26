"""
Core reusable functions for glacier buffering analysis.

This module implements the double mass offset method for quantifying
glacier hydrological buffering as equivalent active storage:

- Nash cascade routing for deep subsurface flow
- Monthly volume computation and offset curve construction
- Seasonal (B_S) and interannual (B_IA) metric extraction
- Block bootstrap for uncertainty quantification
- JULES-OGGM data loading and processing pipeline

Reference: Cuadros et al., "A metric for the Equivalent Active Storage
of glacier runoff buffering".
"""

import numpy as np
import pandas as pd
import xarray as xr
from pathlib import Path
from scipy.special import gamma
from scipy.sparse import spdiags

from . import config as cfg

__all__ = [
    # Routing
    "unit_hydro", "unit_hydrograph_1d", "route_1d", "route_component_basin",
    # Volume and offset curves
    "monthly_volume", "compute_offset_curve",
    "offset_curve_from_monthly", "max_drawdown",
    # Metrics
    "metrics_from_offset", "metrics_from_offset_array",
    "metrics_from_monthly",
    # Bootstrap
    "bootstrap_reliability", "bootstrap_metrics",
    # Data loading and processing
    "normalize_dims", "load_jules_data",
    "remove_surface_melt", "build_no_glacier_dataset",
    "split_runoff_components", "build_component_timeseries",
    "load_and_process", "load_raw_components",
    # Figure style
    "setup_figure_style",
]


# ============================================================
# FIGURE STYLE
# ============================================================
def setup_figure_style():
    """Configure matplotlib rcParams for publication figures."""
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.family": "DejaVu Serif",
        "font.size": 8.5,
        "axes.titlesize": 9.5,
        "axes.labelsize": 8.8,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
    })


# ============================================================
# DIMENSION NORMALISATION
# ============================================================
def normalize_dims(ds):
    """Rename latitude/longitude to lat/lon if needed."""
    rename = {}
    if "latitude" in ds.dims:
        rename["latitude"] = "lat"
    if "longitude" in ds.dims:
        rename["longitude"] = "lon"
    return ds.rename(rename) if rename else ds


# ============================================================
# NASH CASCADE ROUTING
# ============================================================
def unit_hydro(V, k, n, t, er):
    """Route a time series through a Nash cascade using convolution matrices.

    Parameters
    ----------
    V : float
        Volume scaling factor.
    k : float
        Time constant (days).
    n : float
        Number of reservoirs.
    t : array-like
        Time index array (days).
    er : array-like
        Input time series to route.

    Returns
    -------
    DGW : ndarray
        Routed output time series.
    uh : ndarray
        Unit hydrograph kernel.
    """
    uh = np.array(V / (k * gamma(n)) * np.multiply(
        np.exp(-t / k), np.power((t / k), n - 1)))
    uh = uh / np.sum(uh)
    m = er.size
    r = t.size
    nn = r + m - 1
    pmat = spdiags(np.multiply(np.ones(r), np.row_stack(er)),
                   np.arange(0, -er.size, -1), nn, r)
    DGW = pmat * uh
    DGW = DGW[0:er.size]
    return DGW, uh


def unit_hydrograph_1d(V, k, n, nt):
    """Compute a 1D Nash cascade unit hydrograph kernel.

    Parameters
    ----------
    V : float
        Volume normalisation.
    k : float
        Time constant (days).
    n : float
        Number of reservoirs.
    nt : int
        Length of the kernel.

    Returns
    -------
    uh : ndarray
        Normalised unit hydrograph weights.
    """
    t = np.arange(nt, dtype=float)
    uh = V / (k * gamma(n)) * np.exp(-t / k) * (t / k) ** (n - 1)
    return uh / uh.sum()


def route_1d(series_values, k=None, n=None, V=None):
    """Route a 1D daily series through a Nash cascade.

    Parameters
    ----------
    series_values : array-like
        Daily time series values.
    k : float, optional
        Time constant (days). Defaults to calibrated K0.
    n : float, optional
        Number of reservoirs. Defaults to calibrated N0.
    V : float, optional
        Volume normalisation. Defaults to V_UH.

    Returns
    -------
    ndarray
        Routed time series (same length as input).
    """
    if k is None:
        k = cfg.K0
    if n is None:
        n = cfg.N0
    if V is None:
        V = cfg.V_UH
    uh = unit_hydrograph_1d(V, k, n, len(series_values))
    return np.convolve(series_values, uh, mode="full")[:len(series_values)]


def route_component_basin(series, k=None, n=None):
    """Route an xarray DataArray through Nash cascade.

    Parameters
    ----------
    series : xr.DataArray
        Daily time series with time dimension.
    k, n : float, optional
        Nash cascade parameters. Defaults to calibrated values.

    Returns
    -------
    xr.DataArray
        Routed time series with same coordinates.
    """
    if k is None:
        k = cfg.K0
    if n is None:
        n = cfg.N0
    routed_vals = route_1d(series.values, k=k, n=n)
    return xr.DataArray(routed_vals, coords=series.coords,
                        dims=series.dims, name=series.name)


# ============================================================
# VOLUME AND MASS CURVE UTILITIES
# ============================================================
def monthly_volume(series, start, end):
    """Convert daily discharge (m3/s) to monthly volumes (hm3).

    Parameters
    ----------
    series : xr.DataArray
        Daily discharge time series.
    start, end : str
        Date range for windowing (e.g. "2002-01-01").

    Returns
    -------
    xr.DataArray
        Monthly volume in hm3.
    """
    window = series.sel(time=slice(start, end))
    monthly = window.resample(time="MS").mean()
    return (monthly * monthly["time"].dt.days_in_month * cfg.SECONDS_PER_DAY) / 1e6


def compute_offset_curve(base_series, comp_series, start, end):
    """Compute the double mass offset curve from two discharge time series.

    The offset curve is the cumulative sum of (comp - base) after removing
    the mean monthly difference (drift removal).

    Parameters
    ----------
    base_series : xr.DataArray
        Glacierised daily discharge (m3/s).
    comp_series : xr.DataArray
        No-glacier daily discharge (m3/s).
    start, end : str
        Analysis date range.

    Returns
    -------
    base_vol : xr.DataArray
        Monthly volumes for base scenario (hm3).
    comp_vol : xr.DataArray
        Monthly volumes for comparison scenario (hm3).
    offset_curve : xr.DataArray
        Centred cumulative offset (hm3).
    mean_diff : float
        Mean monthly difference removed (hm3/month).
    """
    base_vol = monthly_volume(base_series, start, end)
    comp_vol = monthly_volume(comp_series, start, end).reindex(
        time=base_vol["time"], method=None)
    combined = xr.Dataset({"base": base_vol, "compare": comp_vol}).dropna(
        "time", how="any")
    base_vol, comp_vol = combined["base"], combined["compare"]
    diff = comp_vol - base_vol
    mean_diff = diff.mean().item()
    offset_curve = (diff - mean_diff).cumsum(dim="time")
    return base_vol, comp_vol, offset_curve, mean_diff


def offset_curve_from_monthly(monthly_vol):
    """Compute centred offset curve from a monthly volume series.

    For melt-only analysis where monthly_vol is directly the glacier
    contribution (no paired scenario needed).

    Parameters
    ----------
    monthly_vol : ndarray
        Monthly volume series.

    Returns
    -------
    ndarray
        Centred cumulative offset curve.
    """
    mean_diff = monthly_vol.mean()
    return np.cumsum(monthly_vol - mean_diff)


# ============================================================
# BUFFERING METRICS
# ============================================================
def max_drawdown(offset):
    """Maximum drawdown from any local peak to subsequent local trough.

    This defines the seasonal buffering metric B_S.

    Parameters
    ----------
    offset : array-like
        Offset curve values.

    Returns
    -------
    float
        Maximum peak-to-trough drop (B_S).
    """
    s = pd.Series(offset)
    peaks = s[(s.shift(1) < s) & (s.shift(-1) <= s)]
    troughs = s[(s.shift(1) > s) & (s.shift(-1) >= s)]
    seasonal = 0.0
    for idx, v_peak in peaks.items():
        future_troughs = troughs[troughs.index > idx]
        if future_troughs.empty:
            continue
        drop = float(v_peak - future_troughs.iloc[0])
        if drop > seasonal:
            seasonal = drop
    return seasonal


def metrics_from_offset(offset):
    """Extract B_IA and B_S from an offset curve.

    Parameters
    ----------
    offset : xr.DataArray or pd.Series
        Offset curve.

    Returns
    -------
    interannual : float
        B_IA = max(offset) - min(offset) in hm3.
    seasonal : float
        B_S = maximum peak-to-trough drop in hm3.
    mean_val : float
        Mean of the offset curve.
    """
    if isinstance(offset, xr.DataArray):
        s = offset.to_series().dropna()
    else:
        s = offset.dropna()
    if s.empty:
        return np.nan, np.nan, np.nan
    interannual = float(s.max() - s.min())
    peaks = s[(s.shift(1) < s) & (s.shift(-1) <= s)]
    troughs = s[(s.shift(1) > s) & (s.shift(-1) >= s)]
    seasonal = 0.0
    for t_peak, v_peak in peaks.items():
        future_troughs = troughs[troughs.index > t_peak]
        if future_troughs.empty:
            continue
        drop = float(v_peak - future_troughs.iloc[0])
        if drop > seasonal:
            seasonal = drop
    return interannual, seasonal, float(s.mean())


def metrics_from_offset_array(offset_values):
    """Extract B_IA and B_S from a plain numpy array offset curve.

    Used for bootstrap samples where time indices are not meaningful.

    Parameters
    ----------
    offset_values : ndarray
        Offset curve values.

    Returns
    -------
    interannual : float
        B_IA in hm3.
    seasonal : float
        B_S in hm3.
    """
    s = pd.Series(offset_values).dropna()
    if s.empty:
        return np.nan, np.nan
    interannual = float(s.max() - s.min())
    peaks = s[(s.shift(1) < s) & (s.shift(-1) <= s)]
    troughs = s[(s.shift(1) > s) & (s.shift(-1) >= s)]
    seasonal = 0.0
    for idx, v_peak in peaks.items():
        future_troughs = troughs[troughs.index > idx]
        if future_troughs.empty:
            continue
        drop = float(v_peak - future_troughs.iloc[0])
        if drop > seasonal:
            seasonal = drop
    return interannual, seasonal


def metrics_from_monthly(monthly_vol):
    """Compute B_IA and B_S from a monthly volume series.

    Convenience function for melt-only analysis: builds offset curve
    internally and extracts metrics.

    Parameters
    ----------
    monthly_vol : ndarray
        Monthly volume series.

    Returns
    -------
    bia : float
        Interannual buffering (hm3).
    bs : float
        Seasonal buffering (hm3).
    """
    offset = offset_curve_from_monthly(monthly_vol)
    bia = offset.max() - offset.min()
    bs = max_drawdown(offset)
    return float(bia), float(bs)


# ============================================================
# BOOTSTRAP
# ============================================================
def bootstrap_reliability(year_blocks, n_years_sample, n_boot, rng):
    """Block bootstrap: resample annual blocks, compute B_IA and B_S.

    Parameters
    ----------
    year_blocks : ndarray, shape (n_years, 12)
        Monthly difference series reshaped into annual blocks.
    n_years_sample : int
        Number of years to draw per replicate.
    n_boot : int
        Number of bootstrap replicates.
    rng : numpy.random.Generator
        Random number generator.

    Returns
    -------
    bia_samples : ndarray
        B_IA values for each replicate.
    bs_samples : ndarray
        B_S values for each replicate.
    """
    n_available = len(year_blocks)
    bia_samples = np.empty(n_boot)
    bs_samples = np.empty(n_boot)

    for b in range(n_boot):
        idx = rng.integers(0, n_available, size=n_years_sample)
        synth = year_blocks[idx].ravel()

        # Centre and accumulate
        mean_diff = synth.mean()
        offset = np.cumsum(synth - mean_diff)

        # B_IA = max - min of offset curve
        bia_samples[b] = offset.max() - offset.min()

        # B_S = max drawdown (peak to subsequent trough)
        bs_samples[b] = max_drawdown(offset)

    return bia_samples, bs_samples


def bootstrap_metrics(monthly_vol, n_boot=10_000, seed=42):
    """Block bootstrap (annual blocks) for B_IA and B_S distributions.

    Parameters
    ----------
    monthly_vol : ndarray
        Monthly volume series (must be divisible by 12).
    n_boot : int
        Number of replicates.
    seed : int
        Random seed.

    Returns
    -------
    bia_samples : ndarray
        B_IA distribution.
    bs_samples : ndarray
        B_S distribution.
    """
    rng = np.random.default_rng(seed)
    n_months = len(monthly_vol)
    n_years = n_months // 12
    trimmed = monthly_vol[:n_years * 12]
    blocks = trimmed.reshape(n_years, 12)
    return bootstrap_reliability(blocks, n_years, n_boot, rng)


# ============================================================
# DATA LOADING
# ============================================================
def load_jules_data():
    """Load JULES-OGGM data for KM105 basin.

    Returns
    -------
    historic : xr.Dataset
        JULES variables for 2000-2018.
    component_grid_area : xr.DataArray
        Grid cell areas (m2).
    hyd_cond : xr.DataArray
        Hydraulic conductivity interpolated to JULES grid.
    basin_mask : xr.DataArray
        Boolean mask for KM105 basin cells.
    """
    print("Loading JULES-OGGM NetCDF (this may take a minute)...")
    full_ds = xr.open_dataset(cfg.JULES_HIST)[
        ["melt", "surf_roff", "sub_surf_roff", "area", "perc"]]
    full_ds = normalize_dims(full_ds)
    historic = full_ds.sel(time=slice(cfg.HIST_LOAD_START, cfg.HIST_LOAD_END))

    component_grid_area = xr.open_dataset(str(cfg.GRID_AREA_PATH)).area
    component_grid_area = component_grid_area.where(component_grid_area > 0)
    if "time" in component_grid_area.dims:
        component_grid_area = component_grid_area.isel(time=0, drop=True)

    basin_mask = component_grid_area.notnull()
    historic = historic.where(basin_mask)

    hyd_cond = xr.open_dataset(str(cfg.HYD_COND_PATH)).Band1.fillna(0)
    hyd_cond = hyd_cond.interp(lat=historic.lat, lon=historic.lon,
                                kwargs={"fill_value": 0})

    domain_km2 = float(component_grid_area.where(basin_mask).sum()) / 1e6
    print(f"KM105 domain: {domain_km2:.0f} km², {int(basin_mask.sum())} cells")

    return historic, component_grid_area, hyd_cond, basin_mask


# ============================================================
# MELT REMOVAL AND COUNTERFACTUAL
# ============================================================
def remove_surface_melt(ds, component_grid_area):
    """Remove glacier melt from surface runoff.

    Isolates the rain component of surface runoff by subtracting
    the melt flux. Returns the cleaned dataset plus the rain flux
    on exposed (non-glacier) surfaces.

    Parameters
    ----------
    ds : xr.Dataset
        JULES dataset with melt, surf_roff, perc variables.
    component_grid_area : xr.DataArray
        Grid cell areas (m2).

    Returns
    -------
    cleaned : xr.Dataset
        Dataset with melt removed from surf_roff.
    rain_flux_exposed : xr.DataArray
        Rain flux on non-glacier surfaces (kg/m2/s).
    non_glacier_fraction : xr.DataArray
        1 - glacier fraction.
    """
    non_glacier_fraction = (1 - ds["perc"]).clip(min=0)
    melt_vol = (ds["melt"] / cfg.RHO) * component_grid_area
    surface_vol = (ds["surf_roff"] / cfg.RHO) * component_grid_area
    rain_vol = (surface_vol - melt_vol).clip(min=0.0)
    rain_flux = xr.where(component_grid_area > 0,
                         rain_vol / component_grid_area, 0.0)
    rain_flux_exposed = xr.where(non_glacier_fraction > 0,
                                  rain_flux / non_glacier_fraction, 0.0)
    cleaned = ds.copy(deep=True)
    cleaned["surf_roff"] = rain_flux * cfg.RHO
    return cleaned, rain_flux_exposed, non_glacier_fraction


def build_no_glacier_dataset(ds, rain_flux_exposed, non_glacier_fraction):
    """Build no-glacier counterfactual with replacement runoff.

    Parameters
    ----------
    ds : xr.Dataset
        Cleaned JULES dataset.
    rain_flux_exposed : xr.DataArray
        Rain flux on non-glacier surfaces.
    non_glacier_fraction : xr.DataArray
        1 - glacier fraction.

    Returns
    -------
    result : xr.Dataset
        Counterfactual no-glacier dataset.
    """
    result = ds.copy(deep=True)
    result["melt"] = 0.0 * ds["melt"]
    result["area"] = 0.0 * ds["area"]
    result["perc"] = xr.zeros_like(ds["perc"])
    result["surf_roff"] = rain_flux_exposed * cfg.RHO
    subsurface_scale = xr.where(non_glacier_fraction > 0,
                                 1.0 / non_glacier_fraction, 0.0)
    result["sub_surf_roff"] = ds["sub_surf_roff"] * subsurface_scale
    return result


# ============================================================
# COMPONENT SPLITTING AND ROUTING
# ============================================================
def _flux_to_volume_series(flux_da, component_grid_area):
    """Convert flux DataArray to basin-total volume time series."""
    return ((flux_da / cfg.RHO) * component_grid_area).sum(dim=("lat", "lon"))


def split_runoff_components(ds, hyd_cond, component_grid_area):
    """Split runoff into surface, melt, shallow/deep subsurface components.

    The deep subsurface is defined as the portion of sub_surf_roff below
    the hydraulic conductivity threshold.

    Parameters
    ----------
    ds : xr.Dataset
        JULES dataset.
    hyd_cond : xr.DataArray
        Hydraulic conductivity.
    component_grid_area : xr.DataArray
        Grid cell areas.

    Returns
    -------
    xr.Dataset
        Components: surface, melt, shallow_subsurface, deep_subsurface, total.
    """
    hyd_cond_time = xr.broadcast(hyd_cond * 1000.0, ds["sub_surf_roff"])[0]
    deep_flux = xr.apply_ufunc(np.minimum, ds["sub_surf_roff"], hyd_cond_time)
    shallow_flux = (ds["sub_surf_roff"] - deep_flux).clip(min=0.0)
    components = xr.Dataset({
        "surface": _flux_to_volume_series(ds["surf_roff"], component_grid_area),
        "melt": _flux_to_volume_series(ds["melt"], component_grid_area),
        "shallow_subsurface": _flux_to_volume_series(shallow_flux,
                                                      component_grid_area),
        "deep_subsurface": _flux_to_volume_series(deep_flux,
                                                   component_grid_area),
    })
    components["total"] = (components["surface"] + components["melt"]
                           + components["shallow_subsurface"]
                           + components["deep_subsurface"])
    return components


def build_component_timeseries(ds, hyd_cond, component_grid_area, k=None, n=None):
    """Split, route deep subsurface, and sum components.

    Parameters
    ----------
    ds : xr.Dataset
        JULES dataset.
    hyd_cond : xr.DataArray
        Hydraulic conductivity.
    component_grid_area : xr.DataArray
        Grid cell areas.
    k, n : float, optional
        Nash cascade parameters.

    Returns
    -------
    dict
        Keys "raw" (unrouted) and "uh" (routed) xr.Datasets.
    """
    if k is None:
        k = cfg.K0
    if n is None:
        n = cfg.N0
    raw = split_runoff_components(ds, hyd_cond, component_grid_area)
    routed = raw.copy(deep=True)
    routed["deep_subsurface"] = route_component_basin(
        raw["deep_subsurface"], k=k, n=n)
    routed["total"] = (routed["surface"] + routed["melt"]
                       + routed["shallow_subsurface"]
                       + routed["deep_subsurface"])
    return {"raw": raw, "uh": routed}


def load_and_process(k=None, n=None):
    """Full pipeline: load data, build scenarios, route, return timeseries.

    Parameters
    ----------
    k, n : float, optional
        Nash cascade parameters. Defaults to calibrated values.

    Returns
    -------
    ts_hist : dict
        Glacierised timeseries with "raw" and "uh" keys.
    ts_hist_ng : dict
        No-glacier timeseries with "raw" and "uh" keys.
    component_grid_area : xr.DataArray
        Grid cell areas.
    hyd_cond : xr.DataArray
        Hydraulic conductivity.
    """
    if k is None:
        k = cfg.K0
    if n is None:
        n = cfg.N0
    historic, component_grid_area, hyd_cond, basin_mask = load_jules_data()

    print("Removing surface melt...")
    historic_cleaned, rain_flux, non_glacier_frac = remove_surface_melt(
        historic, component_grid_area)

    print("Building no-glacier counterfactual...")
    historic_ng = build_no_glacier_dataset(
        historic_cleaned, rain_flux, non_glacier_frac)

    print(f"Routing (k={k:.2f}, n={n:.2f})...")
    ts_hist = build_component_timeseries(
        historic_cleaned, hyd_cond, component_grid_area, k=k, n=n)
    ts_hist_ng = build_component_timeseries(
        historic_ng, hyd_cond, component_grid_area, k=k, n=n)

    print("Done.")
    return ts_hist, ts_hist_ng, component_grid_area, hyd_cond


def load_raw_components():
    """Load data and return raw (unrouted) component series for both scenarios.

    Returns
    -------
    raw_pg : xr.Dataset
        Glacierised raw components.
    raw_pn : xr.Dataset
        No-glacier raw components.
    time_coords : xr.DataArray
        Time coordinate array.
    """
    historic, component_grid_area, hyd_cond, basin_mask = load_jules_data()

    print("Removing surface melt...")
    historic_cleaned, rain_flux, non_glacier_frac = remove_surface_melt(
        historic, component_grid_area)

    print("Building no-glacier counterfactual...")
    historic_ng = build_no_glacier_dataset(
        historic_cleaned, rain_flux, non_glacier_frac)

    print("Splitting runoff components (no routing)...")
    raw_pg = split_runoff_components(historic_cleaned, hyd_cond,
                                     component_grid_area)
    raw_pn = split_runoff_components(historic_ng, hyd_cond,
                                     component_grid_area)

    print("Done.")
    return raw_pg, raw_pn, raw_pg["total"].time
