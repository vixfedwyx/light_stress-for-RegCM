#!/usr/bin/env python3
from __future__ import annotations

"""
This implementation corresponds to Section 2.2.4 of the paper methods.

Non-linear Granger-style lag analysis for Obs/sim1/sim2 at pixel scale
using GPP, RECO, RN, and PAR.

Environment
-----------
Python >= 3.10 is recommended.
Required packages:
  numpy, pandas, xarray, scipy, scikit-learn, matplotlib, networkx

Quick install example:
  pip install numpy pandas xarray scipy scikit-learn matplotlib networkx

Input data requirements
-----------------------
The script expects monthly data for 2001-2018 (216 months), and supports
variable aliases listed below.

Obs:
  - GPP file: variable in {"GPPY", "GPP", "gpp"}
  - RN file: variable in {"RNCNY", "RN", "rn"}
  - RECO file: variable in {"RECOY_mean", "RECOY", "RECO", "reco"}
  - PAR directory: 18 yearly files named "{year}-PAR-mean.nc",
    variable in {"par_mean", "PAR_MEAN", "PAR", "par"}

sim1/sim2:
  - CLM file must include:
      GPP in {"GPP", "gpp"}
      ER in {"ER", "er"}
      FSDSVD in {"FSDSVD", "fsdsvd"}
      FSDSVI in {"FSDSVI", "fsdsvi"}
      landmask in {"landmask", "LANDMASK"}
  - SRF file must include:
      rsns in {"rsns", "RSNS"}
      rsnl in {"rsnl", "RSNL"}

Output files
------------
For each run, a timestamped output folder is created under OUT_DIR:
  - all_datasets_pixel_granger_detail.csv
  - obs_sim1_sim2_compare_summary.csv
  - causal_strength_error_metrics.csv
  - metadata.json
  - README_results.txt
  - causal_network_comparison.png
  - causal_strength_scatter.png
  - improvement_comparison.png
  - lag_distribution_<cause>_to_<effect>.png (12 files)
"""

import json
import os
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from time import perf_counter

import matplotlib
import numpy as np
import pandas as pd
import xarray as xr
from scipy.interpolate import griddata
from sklearn.ensemble import RandomForestRegressor

matplotlib.use("Agg")


DATA_ROOT = Path(os.environ.get("NLG_DATA_ROOT", "./data"))

OBS_GPP_FILE = os.environ.get("OBS_GPP_FILE", str(DATA_ROOT / "obs" / "gpp" / "GPPY_time_series.nc"))
OBS_RN_FILE = os.environ.get("OBS_RN_FILE", str(DATA_ROOT / "obs" / "rn" / "RNCNY_time_series.nc"))
OBS_RECO_FILE = os.environ.get("OBS_RECO_FILE", str(DATA_ROOT / "obs" / "reco" / "RECOY_mean_2001_2018.nc"))
OBS_PAR_DIR = os.environ.get("OBS_PAR_DIR", str(DATA_ROOT / "obs" / "par"))

SIM1_CLM_FILE = os.environ.get("SIM1_CLM_FILE", str(DATA_ROOT / "sim1" / "clm2d.nc"))
SIM1_SRF_FILE = os.environ.get("SIM1_SRF_FILE", str(DATA_ROOT / "sim1" / "srf.nc"))
SIM2_CLM_FILE = os.environ.get("SIM2_CLM_FILE", str(DATA_ROOT / "sim2" / "clm2d.nc"))
SIM2_SRF_FILE = os.environ.get("SIM2_SRF_FILE", str(DATA_ROOT / "sim2" / "srf.nc"))

MASK_NC_FOR_GPP = os.environ.get("NLG_MASK_NC", os.environ.get("GRANGER_NC_PATH", SIM1_CLM_FILE))
OUT_DIR = os.environ.get("NLG_OUT_DIR", "./outputs/time_lag6_submission")

FILL = 1.0e20
N_TIME = 216
MAX_LAG = int(os.environ.get("NLG_MAX_LAG", 6))
AR_LAG = int(os.environ.get("NLG_AR_LAG", 3))
MIN_TS_LEN = int(os.environ.get("NLG_MIN_TS_LEN", 72))
TRAIN_RATIO = float(os.environ.get("NLG_TRAIN_RATIO", 0.7))
DELTA_R2_SIG_THRESHOLD = float(os.environ.get("NLG_SIG_DELTA_R2", 0.01))

VARS = ["GPP", "RECO", "RN", "PAR"]
PAIRS = [(cause, effect) for cause in VARS for effect in VARS if cause != effect]


@dataclass(frozen=True)
class GridInfo:
    dim_y: str
    dim_x: str
    coord_y: xr.DataArray
    coord_x: xr.DataArray


def log(msg: str) -> None:
    ts = datetime.now().strftime("%H:%M:%S")
    print(f"[{ts}] {msg}")


def get_var(ds: xr.Dataset, names: list[str]) -> xr.DataArray:
    for name in names:
        if name in ds.data_vars:
            return ds[name]
    raise KeyError(f"Variable not found, candidates: {names}")


def sanitize_values(da: xr.DataArray, nonnegative: bool = False) -> xr.DataArray:
    out = da.where(da < FILL * 0.5)
    out = out.where(np.abs(out) < 1e15)
    if nonnegative:
        out = out.where(out >= 0)
    return out


def to_216_months(da: xr.DataArray) -> np.ndarray:
    nt = int(da.sizes.get("time", da.shape[0]))
    if nt == N_TIME:
        return da.values.astype(float)

    if "time" in da.coords and np.issubdtype(da["time"].dtype, np.datetime64):
        t = pd.to_datetime(np.asarray(da["time"].values))
        ym = t.to_period("M").astype(str).to_numpy()
        first_month = t[0].to_period("M")
        target = pd.period_range(first_month, periods=N_TIME, freq="M").astype(str)
        src = da.values.astype(float)
        out = np.full((N_TIME, src.shape[1], src.shape[2]), np.nan, dtype=float)
        for i, ym_str in enumerate(target):
            mask = ym == ym_str
            if np.any(mask):
                out[i] = np.nanmean(src[mask, :, :], axis=0)
        return out

    if nt > N_TIME and nt % N_TIME == 0:
        k = nt // N_TIME
        src = da.values.astype(float)
        return src.reshape(N_TIME, k, src.shape[1], src.shape[2]).mean(axis=1)

    raise ValueError(f"Cannot convert time length {nt} to {N_TIME}.")


def to_216_months_xr(da: xr.DataArray) -> xr.DataArray:
    arr = to_216_months(da)
    _, d1, d2 = da.dims
    return xr.DataArray(
        arr,
        dims=["time", d1, d2],
        coords={"time": np.arange(N_TIME), d1: da.coords[d1], d2: da.coords[d2]},
    )


def match_spatial_dims_to_template(da: xr.DataArray, tmpl: xr.DataArray) -> xr.DataArray:
    d1, d2 = tmpl.dims[1], tmpl.dims[2]
    s1, s2 = da.dims[1], da.dims[2]
    ren: dict[str, str] = {}
    if s1 != d1:
        ren[s1] = d1
    if s2 != d2:
        ren[s2] = d2
    if ren:
        da = da.rename(ren)
    return da.interp({d1: tmpl.coords[d1], d2: tmpl.coords[d2]}, method="linear")


def spatial_yx_coords_from_2d(da: xr.DataArray) -> tuple[xr.DataArray, xr.DataArray, tuple[int, int]]:
    if da.ndim != 2:
        raise ValueError(f"Expected 2D field, got ndim={da.ndim}, dims={da.dims}")
    dy, dx = da.dims[0], da.dims[1]
    cy = da.coords[dy]
    cx = da.coords[dx]
    if cy.ndim > 1 or cx.ndim > 1:
        raise ValueError("Spatial coordinates for landmask must be 1D.")
    return cy, cx, (int(da.sizes[dy]), int(da.sizes[dx]))


def lat_lon_2d_from_dataset(ds: xr.Dataset) -> tuple[np.ndarray, np.ndarray]:
    for latn, lonn in [("xlat", "xlon"), ("XLAT", "XLON"), ("lat", "lon")]:
        if latn not in ds.variables or lonn not in ds.variables:
            continue
        la = np.asarray(ds[latn].values, dtype=float)
        lo = np.asarray(ds[lonn].values, dtype=float)
        if la.ndim >= 3:
            la = np.asarray(la)[0, ...].squeeze()
        if lo.ndim >= 3:
            lo = np.asarray(lo)[0, ...].squeeze()
        if la.ndim == 2 and lo.ndim == 2 and la.shape == lo.shape:
            return la, lo
    raise ValueError("No valid 2D lat/lon found in reference NetCDF.")


def lat_lon_2d_from_obs_da(da: xr.DataArray) -> tuple[np.ndarray, np.ndarray]:
    for latn, lonn in [("xlat", "xlon"), ("lat", "lon")]:
        if latn in da.coords and lonn in da.coords:
            la = np.asarray(da.coords[latn].values, dtype=float)
            lo = np.asarray(da.coords[lonn].values, dtype=float)
            if la.ndim == 2 and lo.ndim == 2 and la.shape == lo.shape:
                return la, lo

    if da.ndim == 2:
        d1, d2 = da.dims[0], da.dims[1]
    elif da.ndim == 3:
        d1, d2 = da.dims[1], da.dims[2]
    else:
        raise ValueError(f"Expected 2D/3D obs field, got ndim={da.ndim}, dims={da.dims}")

    yv = np.asarray(da.coords[d1].values, dtype=float)
    xv = np.asarray(da.coords[d2].values, dtype=float)
    if yv.ndim == 1 and xv.ndim == 1:
        lon_grid, lat_grid = np.meshgrid(xv, yv)
        return lat_grid, lon_grid
    raise ValueError("Cannot construct 2D lat/lon from observation DataArray.")


def regrid_stack_lonlat(
    data: np.ndarray,
    lat_src: np.ndarray,
    lon_src: np.ndarray,
    lat_tgt: np.ndarray,
    lon_tgt: np.ndarray,
) -> np.ndarray:
    if lat_tgt.shape != lon_tgt.shape:
        raise ValueError("Target lat/lon shapes are inconsistent.")
    if lat_src.shape != lon_src.shape or lat_src.shape != data.shape[1:]:
        raise ValueError("Source data shape does not match source lat/lon shape.")

    nt = data.shape[0]
    out = np.full((nt,) + lat_tgt.shape, np.nan, dtype=float)
    grid_lonlat = np.column_stack((lon_tgt.ravel(), lat_tgt.ravel()))
    for t in range(nt):
        z = data[t]
        valid = np.isfinite(z) & np.isfinite(lat_src) & np.isfinite(lon_src)
        if not np.any(valid):
            continue
        pts = np.column_stack((lon_src[valid], lat_src[valid]))
        vals = z[valid]
        out[t] = griddata(pts, vals, grid_lonlat, method="linear", fill_value=np.nan).reshape(lat_tgt.shape)
    return out


def deseason_detrend(ts: np.ndarray) -> np.ndarray:
    x = np.asarray(ts, dtype=float).copy()
    n = len(x)
    t = np.arange(n, dtype=float)
    ok = np.isfinite(x)
    if np.sum(ok) < max(24, AR_LAG + MAX_LAG + 12):
        return np.full(n, np.nan, dtype=float)

    if not np.all(ok):
        x[~ok] = np.interp(t[~ok], t[ok], x[ok])

    p = np.polyfit(t, x, 1)
    detrended = x - (p[0] * t + p[1])
    out = detrended.copy()
    for m in range(12):
        idx = np.arange(m, n, 12)
        out[idx] = detrended[idx] - np.nanmean(detrended[idx])
    return out


def fit_predict_r2(x_train: np.ndarray, y_train: np.ndarray, x_test: np.ndarray, y_test: np.ndarray) -> float:
    if len(y_train) < 20 or len(y_test) < 8:
        return np.nan

    model = RandomForestRegressor(
        n_estimators=120,
        max_depth=6,
        min_samples_leaf=3,
        random_state=42,
        n_jobs=-1,
    )
    model.fit(x_train, y_train)
    pred = model.predict(x_test)
    ss_res = float(np.sum((y_test - pred) ** 2))
    ss_tot = float(np.sum((y_test - np.mean(y_test)) ** 2))
    if not np.isfinite(ss_tot) or ss_tot <= 1e-12:
        return np.nan
    return 1.0 - ss_res / ss_tot


def granger_metrics(cause_ts: np.ndarray, effect_ts: np.ndarray, lag: int, ar_lag: int) -> tuple[float, float, float, int]:
    max_need = max(ar_lag, lag, 1)
    ys, xb, xf = [], [], []
    for t in range(max_need, len(effect_ts)):
        y = effect_ts[t]
        ar_feats = [effect_ts[t - k] for k in range(1, ar_lag + 1)]
        cause_feat = cause_ts[t - lag]
        if not np.isfinite(y) or np.any(~np.isfinite(ar_feats)) or (not np.isfinite(cause_feat)):
            continue
        ys.append(y)
        xb.append(ar_feats)
        xf.append(ar_feats + [cause_feat])

    if len(ys) < MIN_TS_LEN:
        return np.nan, np.nan, np.nan, int(len(ys))

    yv = np.asarray(ys, dtype=float)
    xb = np.asarray(xb, dtype=float)
    xf = np.asarray(xf, dtype=float)
    cut = int(len(yv) * TRAIN_RATIO)
    if cut < 20 or (len(yv) - cut) < 8:
        return np.nan, np.nan, np.nan, int(len(yv))

    r2_b = fit_predict_r2(xb[:cut], yv[:cut], xb[cut:], yv[cut:])
    r2_f = fit_predict_r2(xf[:cut], yv[:cut], xf[cut:], yv[cut:])
    if not np.isfinite(r2_b) or not np.isfinite(r2_f):
        return np.nan, r2_b, r2_f, int(len(yv))
    return r2_f - r2_b, r2_b, r2_f, int(len(yv))


def analyze_pixel_pair(cause_ts: np.ndarray, effect_ts: np.ndarray) -> dict[str, float]:
    c = deseason_detrend(cause_ts)
    e = deseason_detrend(effect_ts)
    common_ok = np.isfinite(c) & np.isfinite(e)
    if np.sum(common_ok) < MIN_TS_LEN:
        out = {
            "delta_r2": np.nan,
            "optimal_lag": np.nan,
            "r2_baseline": np.nan,
            "r2_full": np.nan,
            "n_valid_samples": int(np.sum(common_ok)),
            "cause_mean": float(np.nanmean(c)) if np.any(np.isfinite(c)) else np.nan,
            "effect_mean": float(np.nanmean(e)) if np.any(np.isfinite(e)) else np.nan,
            "cause_std": float(np.nanstd(c)) if np.any(np.isfinite(c)) else np.nan,
            "effect_std": float(np.nanstd(e)) if np.any(np.isfinite(e)) else np.nan,
            "is_significant": 0,
        }
        for lag in range(0, MAX_LAG + 1):
            out[f"delta_r2_lag{lag}"] = np.nan
        return out

    lags = list(range(0, MAX_LAG + 1))
    metrics = [granger_metrics(c, e, lag=k, ar_lag=AR_LAG) for k in lags]
    dvals = np.array([m[0] for m in metrics], dtype=float)
    r2bs = np.array([m[1] for m in metrics], dtype=float)
    r2fs = np.array([m[2] for m in metrics], dtype=float)
    nsmp = np.array([m[3] for m in metrics], dtype=int)

    out = {
        "delta_r2": np.nan,
        "optimal_lag": np.nan,
        "r2_baseline": np.nan,
        "r2_full": np.nan,
        "n_valid_samples": int(np.nanmax(nsmp)) if len(nsmp) > 0 else 0,
        "cause_mean": float(np.nanmean(c)) if np.any(np.isfinite(c)) else np.nan,
        "effect_mean": float(np.nanmean(e)) if np.any(np.isfinite(e)) else np.nan,
        "cause_std": float(np.nanstd(c)) if np.any(np.isfinite(c)) else np.nan,
        "effect_std": float(np.nanstd(e)) if np.any(np.isfinite(e)) else np.nan,
        "is_significant": 0,
    }
    for lag in lags:
        out[f"delta_r2_lag{lag}"] = float(dvals[lag]) if np.isfinite(dvals[lag]) else np.nan

    if np.any(np.isfinite(dvals)):
        k = int(np.nanargmax(dvals))
        out["delta_r2"] = float(dvals[k])
        out["optimal_lag"] = float(lags[k])
        out["r2_baseline"] = float(r2bs[k]) if np.isfinite(r2bs[k]) else np.nan
        out["r2_full"] = float(r2fs[k]) if np.isfinite(r2fs[k]) else np.nan
        out["n_valid_samples"] = int(nsmp[k])
        out["is_significant"] = int(np.isfinite(out["delta_r2"]) and out["delta_r2"] >= DELTA_R2_SIG_THRESHOLD)
    return out


def load_obs_par_monthly_stack() -> xr.DataArray:
    par_dir = Path(OBS_PAR_DIR)
    if not par_dir.is_dir():
        raise FileNotFoundError(f"PAR directory does not exist: {OBS_PAR_DIR}")

    arrs: list[np.ndarray] = []
    d1 = d2 = None
    c1 = c2 = None
    for year in range(2001, 2019):
        fp = par_dir / f"{year}-PAR-mean.nc"
        if not fp.is_file():
            raise FileNotFoundError(f"Missing PAR annual file: {fp}")
        ds = xr.open_dataset(fp)
        try:
            par_da = sanitize_values(get_var(ds, ["par_mean", "PAR_MEAN", "PAR", "par"]), nonnegative=True)
            if par_da.ndim != 3:
                raise ValueError(f"{fp} PAR variable must be 3D, got ndim={par_da.ndim}, dims={par_da.dims}")
            if int(par_da.sizes[par_da.dims[0]]) != 12:
                raise ValueError(f"{fp} PAR time length must be 12, got {int(par_da.sizes[par_da.dims[0]])}")
            _, sy, sx = par_da.dims
            if d1 is None:
                d1, d2 = sy, sx
                c1, c2 = par_da.coords[sy], par_da.coords[sx]
            arrs.append(par_da.values.astype(float))
        finally:
            ds.close()

    if len(arrs) != 18:
        raise RuntimeError(f"PAR annual file count must be 18, got {len(arrs)}")

    data = np.concatenate(arrs, axis=0)
    return xr.DataArray(
        data,
        dims=["time", d1, d2],
        coords={"time": np.arange(N_TIME), d1: c1, d2: c2},
    )


def load_obs_arrays_on_target_latlon(lat_ref_2d: np.ndarray, lon_ref_2d: np.ndarray) -> dict[str, np.ndarray]:
    ds_gpp = xr.open_dataset(OBS_GPP_FILE)
    ds_rn = xr.open_dataset(OBS_RN_FILE)
    ds_reco = xr.open_dataset(OBS_RECO_FILE)
    try:
        gpp_da = sanitize_values(get_var(ds_gpp, ["GPPY", "GPP", "gpp"]), nonnegative=True)
        rn_da = sanitize_values(get_var(ds_rn, ["RNCNY", "RN", "rn"]))
        reco_da = sanitize_values(get_var(ds_reco, ["RECOY_mean", "RECOY", "RECO", "reco"]), nonnegative=True)
        par_da = load_obs_par_monthly_stack()

        rn_216 = to_216_months(rn_da)
        reco_216 = to_216_months(reco_da)
        gpp_216 = to_216_months(gpp_da)
        par_216 = to_216_months(par_da)
        tcoord = np.arange(N_TIME)

        base_rn = xr.DataArray(rn_216, dims=["time", "y", "x"], coords={"time": tcoord, "y": rn_da["y"], "x": rn_da["x"]})
        gpp_xr = xr.DataArray(gpp_216, dims=["time", "y", "x"], coords={"time": tcoord, "y": gpp_da["y"], "x": gpp_da["x"]})
        gpp_on_rn = gpp_xr.interp(y=base_rn["y"], x=base_rn["x"], method="linear")
        da_rn = xr.DataArray(rn_216, dims=["time", "y", "x"], coords={"time": tcoord, "y": rn_da["y"], "x": rn_da["x"]})

        if reco_da.ndim != 3:
            raise ValueError(f"RECO observation must be 3D, got ndim={reco_da.ndim}, dims={reco_da.dims}")
        d1_reco, d2_reco = reco_da.dims[1], reco_da.dims[2]
        da_reco = xr.DataArray(
            reco_216,
            dims=["time", d1_reco, d2_reco],
            coords={"time": tcoord, d1_reco: reco_da.coords[d1_reco], d2_reco: reco_da.coords[d2_reco]},
        )

        if par_da.ndim != 3:
            raise ValueError(f"PAR observation must be 3D, got ndim={par_da.ndim}, dims={par_da.dims}")
        d1_par, d2_par = par_da.dims[1], par_da.dims[2]
        da_par = xr.DataArray(
            par_216,
            dims=["time", d1_par, d2_par],
            coords={"time": tcoord, d1_par: par_da.coords[d1_par], d2_par: par_da.coords[d2_par]},
        )

        lat_obs, lon_obs = lat_lon_2d_from_obs_da(base_rn.isel(time=0))
        gpp_t = regrid_stack_lonlat(gpp_on_rn.values.astype(float), lat_obs, lon_obs, lat_ref_2d, lon_ref_2d)
        rn_t = regrid_stack_lonlat(da_rn.values.astype(float), lat_obs, lon_obs, lat_ref_2d, lon_ref_2d)

        lat_reco_src, lon_reco_src = lat_lon_2d_from_obs_da(da_reco.isel(time=0))
        reco_t = regrid_stack_lonlat(da_reco.values.astype(float), lat_reco_src, lon_reco_src, lat_ref_2d, lon_ref_2d)

        lat_par_src, lon_par_src = lat_lon_2d_from_obs_da(da_par.isel(time=0))
        par_t = regrid_stack_lonlat(da_par.values.astype(float), lat_par_src, lon_par_src, lat_ref_2d, lon_ref_2d)
        return {"GPP": gpp_t, "RECO": reco_t, "RN": rn_t, "PAR": par_t}
    finally:
        ds_gpp.close()
        ds_rn.close()
        ds_reco.close()


def load_sim_arrays(clm_file: str, srf_file: str) -> tuple[dict[str, np.ndarray], np.ndarray, GridInfo]:
    ds_clm = xr.open_dataset(clm_file)
    ds_srf = xr.open_dataset(srf_file)
    try:
        gpp_da = sanitize_values(get_var(ds_clm, ["GPP", "gpp"]), nonnegative=True)
        er_da = sanitize_values(get_var(ds_clm, ["ER", "er"]), nonnegative=True)
        rsns_da = sanitize_values(get_var(ds_srf, ["rsns", "RSNS"]))
        rsnl_da = sanitize_values(get_var(ds_srf, ["rsnl", "RSNL"]))
        fsdsvd_da = sanitize_values(get_var(ds_clm, ["FSDSVD", "fsdsvd"]), nonnegative=True)
        fsdsvi_da = sanitize_values(get_var(ds_clm, ["FSDSVI", "fsdsvi"]), nonnegative=True)

        gpp_da216 = to_216_months_xr(gpp_da)
        rsns_da216 = to_216_months_xr(rsns_da)
        rsnl_da216 = to_216_months_xr(rsnl_da)
        er_da216 = to_216_months_xr(er_da)
        fsdsvd_da216 = to_216_months_xr(fsdsvd_da)
        fsdsvi_da216 = to_216_months_xr(fsdsvi_da)

        rsnl_on_rsns = match_spatial_dims_to_template(rsnl_da216, rsns_da216)
        rn_da216 = rsns_da216 - rsnl_on_rsns
        rn_da216 = match_spatial_dims_to_template(rn_da216, gpp_da216)
        reco_da216 = match_spatial_dims_to_template(er_da216, gpp_da216)
        par_da216 = match_spatial_dims_to_template(fsdsvd_da216 + fsdsvi_da216, gpp_da216)

        arrays = {
            "GPP": gpp_da216.values.astype(float),
            "RECO": reco_da216.values.astype(float),
            "RN": rn_da216.values.astype(float),
            "PAR": par_da216.values.astype(float),
        }
        landmask = (get_var(ds_clm, ["landmask", "LANDMASK"]).values > 0).astype(bool)
        valid_space = (
            landmask
            & np.isfinite(arrays["GPP"]).any(axis=0)
            & np.isfinite(arrays["RECO"]).any(axis=0)
            & np.isfinite(arrays["RN"]).any(axis=0)
            & np.isfinite(arrays["PAR"]).any(axis=0)
        )
        d1, d2 = gpp_da216.dims[1], gpp_da216.dims[2]
        cy, cx = gpp_da216.coords[d1], gpp_da216.coords[d2]
        return arrays, valid_space, GridInfo(dim_y=d1, dim_x=d2, coord_y=cy, coord_x=cx)
    finally:
        ds_clm.close()
        ds_srf.close()


def resample_sim_to_ref_coords(arrays: dict[str, np.ndarray], sim_grid: GridInfo, ref_grid: GridInfo) -> dict[str, np.ndarray]:
    out: dict[str, np.ndarray] = {}
    for key, arr in arrays.items():
        da = xr.DataArray(
            arr,
            dims=["time", sim_grid.dim_y, sim_grid.dim_x],
            coords={"time": np.arange(N_TIME), sim_grid.dim_y: sim_grid.coord_y, sim_grid.dim_x: sim_grid.coord_x},
        )
        out[key] = da.interp({sim_grid.dim_y: ref_grid.coord_y, sim_grid.dim_x: ref_grid.coord_x}, method="linear").values
    return out


def analyze_dataset(
    dataset_name: str,
    arrays: dict[str, np.ndarray],
    valid_space: np.ndarray,
    lat2d: np.ndarray,
    lon2d: np.ndarray,
    out_subdir: str,
) -> pd.DataFrame:
    os.makedirs(out_subdir, exist_ok=True)
    ny, nx = valid_space.shape
    rows: list[dict] = []
    for i in range(ny):
        for j in range(nx):
            if not valid_space[i, j]:
                continue
            for cause, effect in PAIRS:
                metrics = analyze_pixel_pair(arrays[cause][:, i, j], arrays[effect][:, i, j])
                rows.append(
                    {
                        "dataset": dataset_name,
                        "iy": i,
                        "jx": j,
                        "lat": float(lat2d[i, j]) if np.isfinite(lat2d[i, j]) else np.nan,
                        "lon": float(lon2d[i, j]) if np.isfinite(lon2d[i, j]) else np.nan,
                        "cause": cause,
                        "effect": effect,
                        "delta_r2": metrics["delta_r2"],
                        "optimal_lag": metrics["optimal_lag"],
                        "r2_baseline": metrics["r2_baseline"],
                        "r2_full": metrics["r2_full"],
                        "is_significant": metrics["is_significant"],
                        "n_valid_samples": metrics["n_valid_samples"],
                        "cause_mean": metrics["cause_mean"],
                        "effect_mean": metrics["effect_mean"],
                        "cause_std": metrics["cause_std"],
                        "effect_std": metrics["effect_std"],
                        **{f"delta_r2_lag{k}": metrics[f"delta_r2_lag{k}"] for k in range(0, MAX_LAG + 1)},
                    }
                )

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(out_subdir, f"{dataset_name}_pixel_granger_detail.csv"), index=False, encoding="utf-8-sig")
    return df


def plot_network(df_all: pd.DataFrame, out_dir: str) -> None:
    import matplotlib.pyplot as plt
    import networkx as nx

    fig, axes = plt.subplots(1, 3, figsize=(15, 5), constrained_layout=True)
    datasets = ["Obs", "sim1", "sim2"]
    pos = {"RN": (-1, 0), "PAR": (1, 0), "GPP": (0, -1), "RECO": (0, 1)}
    for ax, ds_name in zip(axes, datasets):
        graph = nx.DiGraph()
        sub = df_all[df_all["dataset"] == ds_name]
        for cause, effect in PAIRS:
            s = sub[(sub["cause"] == cause) & (sub["effect"] == effect)]["delta_r2"]
            w = float(np.nanmedian(s)) if len(s) > 0 else np.nan
            if np.isfinite(w):
                graph.add_edge(cause, effect, w=max(0.0, w))

        if graph.number_of_edges() == 0:
            ax.set_title(f"{ds_name}: no valid edge")
            ax.axis("off")
            continue

        ws = [d["w"] for _, _, d in graph.edges(data=True)]
        mx = max(ws) if ws else 1.0
        widths = [1.0 + 5.0 * w / mx for w in ws]
        nx.draw_networkx_nodes(graph, pos, node_size=1900, node_color="#2C7FB8", ax=ax)
        nx.draw_networkx_labels(graph, pos, font_color="white", font_weight="bold", ax=ax)
        nx.draw_networkx_edges(
            graph,
            pos,
            width=widths,
            edge_color=ws,
            edge_cmap=plt.cm.Reds,
            arrowsize=16,
            arrowstyle="-|>",
            ax=ax,
        )
        labels = {(u, v): f"{d['w']:.3f}" for u, v, d in graph.edges(data=True)}
        nx.draw_networkx_edge_labels(graph, pos, edge_labels=labels, font_size=8, ax=ax)
        ax.set_title(f"{ds_name} causal network")
        ax.axis("off")

    fig.savefig(os.path.join(out_dir, "causal_network_comparison.png"), dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_lag_hist(df_all: pd.DataFrame, out_dir: str) -> None:
    import matplotlib.pyplot as plt

    for cause, effect in PAIRS:
        fig, ax = plt.subplots(figsize=(9, 5.6))
        bins = np.arange(-0.5, MAX_LAG + 1.5, 1.0)
        for name, color in [("Obs", "#1f77b4"), ("sim1", "#d62728"), ("sim2", "#2ca02c")]:
            s = df_all[(df_all["dataset"] == name) & (df_all["cause"] == cause) & (df_all["effect"] == effect)]["optimal_lag"]
            if len(s) > 0:
                ax.hist(s, bins=bins, alpha=0.45, label=name, color=color, density=True)
        ax.set_xticks(range(0, MAX_LAG + 1))
        ax.set_xlabel("Optimal lag (month)")
        ax.set_ylabel("Density")
        ax.set_title(f"Lag distribution: {cause} -> {effect}")
        handles, labels = ax.get_legend_handles_labels()
        if len(handles) > 0 and any(labels):
            ax.legend()
        fig.savefig(os.path.join(out_dir, f"lag_distribution_{cause}_to_{effect}.png"), dpi=220, bbox_inches="tight")
        plt.close(fig)


def plot_strength_scatter(df_all: pd.DataFrame, out_dir: str) -> pd.DataFrame:
    import matplotlib.pyplot as plt

    rows: list[dict] = []
    fig, axes = plt.subplots(3, 4, figsize=(24, 15), constrained_layout=True)
    axes = axes.flatten()

    for ax, (cause, effect) in zip(axes, PAIRS):
        obs = df_all[(df_all["dataset"] == "Obs") & (df_all["cause"] == cause) & (df_all["effect"] == effect)][["iy", "jx", "delta_r2"]]
        obs = obs.rename(columns={"delta_r2": "obs"})
        for sname, color in [("sim1", "#d62728"), ("sim2", "#2ca02c")]:
            sim = df_all[(df_all["dataset"] == sname) & (df_all["cause"] == cause) & (df_all["effect"] == effect)][["iy", "jx", "delta_r2"]]
            sim = sim.rename(columns={"delta_r2": sname})
            merged = obs.merge(sim, on=["iy", "jx"], how="inner")
            if merged.empty:
                continue
            x = merged["obs"].to_numpy(dtype=float)
            y = merged[sname].to_numpy(dtype=float)
            ax.scatter(x, y, s=10, alpha=0.35, label=sname, color=color)
            rmse = float(np.sqrt(np.nanmean((y - x) ** 2)))
            mae = float(np.nanmean(np.abs(y - x)))
            rows.append({"pair": f"{cause}->{effect}", "dataset": sname, "n": int(len(merged)), "rmse": rmse, "mae": mae})

        xlim, ylim = ax.get_xlim(), ax.get_ylim()
        mn = min(xlim[0], ylim[0])
        mx = max(xlim[1], ylim[1])
        ax.plot([mn, mx], [mn, mx], "k--", lw=0.9)
        ax.set_xlabel("Obs Delta-R2")
        ax.set_ylabel("Sim Delta-R2")
        ax.set_title(f"Causal strength: {cause}->{effect}")
        handles, labels = ax.get_legend_handles_labels()
        if len(handles) > 0 and any(labels):
            ax.legend(fontsize=8)

    fig.savefig(os.path.join(out_dir, "causal_strength_scatter.png"), dpi=220, bbox_inches="tight")
    plt.close(fig)
    return pd.DataFrame(rows)


def plot_improvement_compare(df_summary: pd.DataFrame, out_dir: str) -> None:
    import matplotlib.pyplot as plt

    if df_summary.empty:
        return
    labels = df_summary["pair"].tolist()
    x = np.arange(len(labels))
    width = 0.38
    y1 = df_summary["|sim1-obs|"].to_numpy(dtype=float)
    y2 = df_summary["|sim2-obs|"].to_numpy(dtype=float)

    fig, ax = plt.subplots(figsize=(max(10, len(labels) * 0.9), 6))
    ax.bar(x - width / 2, y1, width=width, color="#d62728", alpha=0.8, label="|sim1-obs|")
    ax.bar(x + width / 2, y2, width=width, color="#2ca02c", alpha=0.8, label="|sim2-obs|")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=35, ha="right")
    ax.set_ylabel("Median Delta-R2 absolute error")
    ax.set_title("Improvement comparison against observations")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "improvement_comparison.png"), dpi=220, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    t0 = perf_counter()
    os.makedirs(OUT_DIR, exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    run_dir = os.path.join(OUT_DIR, f"{stamp}_Obs_sim1_sim2_nonlinear_granger")
    os.makedirs(run_dir, exist_ok=True)

    log("Loading reference grid and mask.")
    if not os.path.isfile(MASK_NC_FOR_GPP):
        raise FileNotFoundError(f"Reference mask NetCDF not found: {MASK_NC_FOR_GPP}")
    ds_ref = xr.open_dataset(MASK_NC_FOR_GPP)
    try:
        lm_da = get_var(ds_ref, ["landmask", "LANDMASK"])
        landmask = (lm_da.values > 0).astype(bool)
        ref_y, ref_x, ref_shape = spatial_yx_coords_from_2d(lm_da)
        lat_ref_2d, lon_ref_2d = lat_lon_2d_from_dataset(ds_ref)
    finally:
        ds_ref.close()
    if lat_ref_2d.shape != ref_shape:
        raise ValueError(f"Reference lat/lon shape {lat_ref_2d.shape} does not match landmask shape {ref_shape}.")
    ref_grid = GridInfo(dim_y=lm_da.dims[0], dim_x=lm_da.dims[1], coord_y=ref_y, coord_x=ref_x)

    log("Loading observation arrays.")
    obs_arrays = load_obs_arrays_on_target_latlon(lat_ref_2d, lon_ref_2d)

    log("Loading simulation arrays and resampling to reference grid.")
    sim1_arrays_raw, sim1_mask_raw, sim1_grid = load_sim_arrays(SIM1_CLM_FILE, SIM1_SRF_FILE)
    sim2_arrays_raw, sim2_mask_raw, sim2_grid = load_sim_arrays(SIM2_CLM_FILE, SIM2_SRF_FILE)

    sim1_arrays = resample_sim_to_ref_coords(sim1_arrays_raw, sim1_grid, ref_grid)
    sim2_arrays = resample_sim_to_ref_coords(sim2_arrays_raw, sim2_grid, ref_grid)

    sim1_mask = (
        xr.DataArray(sim1_mask_raw.astype(float), dims=[sim1_grid.dim_y, sim1_grid.dim_x], coords={sim1_grid.dim_y: sim1_grid.coord_y, sim1_grid.dim_x: sim1_grid.coord_x})
        .interp({sim1_grid.dim_y: ref_grid.coord_y, sim1_grid.dim_x: ref_grid.coord_x}, method="nearest")
        .values
        > 0.5
    )
    sim2_mask = (
        xr.DataArray(sim2_mask_raw.astype(float), dims=[sim2_grid.dim_y, sim2_grid.dim_x], coords={sim2_grid.dim_y: sim2_grid.coord_y, sim2_grid.dim_x: sim2_grid.coord_x})
        .interp({sim2_grid.dim_y: ref_grid.coord_y, sim2_grid.dim_x: ref_grid.coord_x}, method="nearest")
        .values
        > 0.5
    )

    common_mask = landmask & sim1_mask & sim2_mask
    for key in VARS:
        common_mask &= np.isfinite(obs_arrays[key]).any(axis=0)
        common_mask &= np.isfinite(sim1_arrays[key]).any(axis=0)
        common_mask &= np.isfinite(sim2_arrays[key]).any(axis=0)

    log(f"Common valid pixels: {int(np.sum(common_mask))}")
    if np.sum(common_mask) == 0:
        raise RuntimeError("No common valid pixels were found.")

    log("Running pixel-wise non-linear Granger analysis.")
    df_obs = analyze_dataset("Obs", obs_arrays, common_mask, lat_ref_2d, lon_ref_2d, os.path.join(run_dir, "obs"))
    df_sim1 = analyze_dataset("sim1", sim1_arrays, common_mask, lat_ref_2d, lon_ref_2d, os.path.join(run_dir, "sim1"))
    df_sim2 = analyze_dataset("sim2", sim2_arrays, common_mask, lat_ref_2d, lon_ref_2d, os.path.join(run_dir, "sim2"))
    df_all = pd.concat([df_obs, df_sim1, df_sim2], ignore_index=True)
    if df_all.empty:
        raise RuntimeError("No valid Granger results were generated.")
    df_all.to_csv(os.path.join(run_dir, "all_datasets_pixel_granger_detail.csv"), index=False, encoding="utf-8-sig")

    log("Creating figures and summary tables.")
    plot_network(df_all, run_dir)
    plot_lag_hist(df_all, run_dir)
    df_err = plot_strength_scatter(df_all, run_dir)
    df_err.to_csv(os.path.join(run_dir, "causal_strength_error_metrics.csv"), index=False, encoding="utf-8-sig")

    pair_rows: list[dict] = []
    for cause, effect in PAIRS:
        s_obs = df_all[(df_all["dataset"] == "Obs") & (df_all["cause"] == cause) & (df_all["effect"] == effect)]["delta_r2"].to_numpy(dtype=float)
        s_s1 = df_all[(df_all["dataset"] == "sim1") & (df_all["cause"] == cause) & (df_all["effect"] == effect)]["delta_r2"].to_numpy(dtype=float)
        s_s2 = df_all[(df_all["dataset"] == "sim2") & (df_all["cause"] == cause) & (df_all["effect"] == effect)]["delta_r2"].to_numpy(dtype=float)
        l_obs = df_all[(df_all["dataset"] == "Obs") & (df_all["cause"] == cause) & (df_all["effect"] == effect)]["optimal_lag"].to_numpy(dtype=float)
        l_s1 = df_all[(df_all["dataset"] == "sim1") & (df_all["cause"] == cause) & (df_all["effect"] == effect)]["optimal_lag"].to_numpy(dtype=float)
        l_s2 = df_all[(df_all["dataset"] == "sim2") & (df_all["cause"] == cause) & (df_all["effect"] == effect)]["optimal_lag"].to_numpy(dtype=float)

        s_obs = s_obs[np.isfinite(s_obs)]
        s_s1 = s_s1[np.isfinite(s_s1)]
        s_s2 = s_s2[np.isfinite(s_s2)]
        l_obs = l_obs[np.isfinite(l_obs)]
        l_s1 = l_s1[np.isfinite(l_s1)]
        l_s2 = l_s2[np.isfinite(l_s2)]
        if len(s_obs) == 0:
            continue

        med_obs = float(np.median(s_obs))
        med_s1 = float(np.median(s_s1)) if len(s_s1) > 0 else np.nan
        med_s2 = float(np.median(s_s2)) if len(s_s2) > 0 else np.nan
        diff_s1 = abs(med_s1 - med_obs) if np.isfinite(med_s1) else np.nan
        diff_s2 = abs(med_s2 - med_obs) if np.isfinite(med_s2) else np.nan
        better = "sim2" if (np.isfinite(diff_s1) and np.isfinite(diff_s2) and diff_s2 < diff_s1) else "sim1/undetermined"
        pair_rows.append(
            {
                "pair": f"{cause}->{effect}",
                "obs_median_delta_r2": med_obs,
                "sim1_median_delta_r2": med_s1,
                "sim2_median_delta_r2": med_s2,
                "|sim1-obs|": diff_s1,
                "|sim2-obs|": diff_s2,
                "strength_better": better,
                "obs_median_lag": float(np.median(l_obs)) if len(l_obs) > 0 else np.nan,
                "sim1_median_lag": float(np.median(l_s1)) if len(l_s1) > 0 else np.nan,
                "sim2_median_lag": float(np.median(l_s2)) if len(l_s2) > 0 else np.nan,
            }
        )
    df_summary = pd.DataFrame(pair_rows)
    df_summary.to_csv(os.path.join(run_dir, "obs_sim1_sim2_compare_summary.csv"), index=False, encoding="utf-8-sig")
    plot_improvement_compare(df_summary, run_dir)

    metadata = {
        "paper_method_mapping": "This implementation corresponds to paper methods Section X.",
        "obs": {
            "gpp_file": OBS_GPP_FILE,
            "rn_file": OBS_RN_FILE,
            "reco_file": OBS_RECO_FILE,
            "par_dir": OBS_PAR_DIR,
            "par_years": "2001-2018",
            "par_var": "par_mean",
        },
        "sim1": {"clm_file": SIM1_CLM_FILE, "srf_file": SIM1_SRF_FILE},
        "sim2": {"clm_file": SIM2_CLM_FILE, "srf_file": SIM2_SRF_FILE},
        "sim_par_mapping": "PAR = FSDSVD + FSDSVI (from CLM)",
        "mask_nc": MASK_NC_FOR_GPP,
        "out_dir": run_dir,
        "n_time": N_TIME,
        "max_lag": MAX_LAG,
        "ar_lag": AR_LAG,
        "min_ts_len": MIN_TS_LEN,
        "train_ratio": TRAIN_RATIO,
        "delta_r2_sig_threshold": DELTA_R2_SIG_THRESHOLD,
        "pairs": [f"{c}->{e}" for c, e in PAIRS],
        "n_common_pixels": int(np.sum(common_mask)),
        "n_results": int(len(df_all)),
    }
    with open(os.path.join(run_dir, "metadata.json"), "w", encoding="utf-8") as f:
        json.dump(metadata, f, ensure_ascii=False, indent=2)

    with open(os.path.join(run_dir, "README_results.txt"), "w", encoding="utf-8") as f:
        f.write("Obs/sim1/sim2 non-linear Granger consistency analysis (GPP, RECO, RN, PAR)\n")
        f.write(f"Output directory: {run_dir}\n")
        f.write(f"Common valid pixels: {metadata['n_common_pixels']}\n")
        f.write(f"Directed paths: {len(PAIRS)} (all pairwise directions among four variables)\n")
        f.write(f"Path list: {', '.join(metadata['pairs'])}\n")
        f.write(f"Significance threshold: Delta-R2 >= {DELTA_R2_SIG_THRESHOLD}\n")
        f.write("Core criterion: |Delta-R2_sim2-Delta-R2_obs| < |Delta-R2_sim1-Delta-R2_obs|\n")
        if not df_summary.empty:
            f.write("\n\nPath summary:\n")
            f.write(df_summary.to_string(index=False))

    log(f"Done. Output directory: {run_dir}; elapsed {perf_counter() - t0:.1f}s")


if __name__ == "__main__":
    main()
