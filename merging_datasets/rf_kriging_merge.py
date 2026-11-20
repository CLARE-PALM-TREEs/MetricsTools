"""
Revised Random Forest + daily Ordinary Kriging (RF-OK) rainfall merging.

Operational merging workflow:
1. Predict RF rainfall on the target grid.
2. Predict RF rainfall at available stations and calculate daily residuals.
3. Krige daily station residuals onto the grid.
4. Add residual corrections to RF predictions and clip final rainfall at zero.

IMPORTANT:
- Using all gauges in the kriging step is operational merging, NOT independent
  validation at those same gauges.
- For independent evaluation, exclude held-out stations from daily kriging.
- Select TARGET_CRS to suit the study domain. EPSG:32737 is only an example
  for part of Kenya, not a universal CRS for all of Kenya.
- rf_model must already have been trained using training-period data only.
"""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from joblib import Parallel, delayed
from pykrige.ok import OrdinaryKriging
from pyproj import Transformer


# ----------------------------- Configuration -------------------------------
TRAIN_END = "2022-12-31"  # Documents the intended training cut-off
TEST_START = "2023-01-01"
TEST_END = "2024-12-31"

TARGET_CRS = "EPSG:32737"  # EXAMPLE ONLY: choose a suitable projected CRS
TIME_COL = "time"
LON_COL = "lon"
LAT_COL = "lat"
OBS_COL = "OBS"

MIN_KRIGING_STATIONS = 5
VARIOGRAM_MODEL = "spherical"
N_JOBS = -1
BATCH_SIZE = "auto"
OUTPUT_CSV = "rf_kriging_test_2023_2024.csv"
LOG_FILE = "rf_kriging.log"

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s | %(levelname)s | %(message)s",
    handlers=[logging.StreamHandler(), logging.FileHandler(LOG_FILE, mode="w")],
)
logger = logging.getLogger(__name__)


def require_columns(df, columns, name):
    missing = sorted(set(columns) - set(df.columns))
    if missing:
        raise ValueError(f"{name} is missing required columns: {missing}")


def add_projected_coordinates(df, transformer, lon_col=LON_COL, lat_col=LAT_COL):
    """Add metric x/y coordinates from longitude/latitude in degrees."""
    out = df.copy()
    lon = pd.to_numeric(out[lon_col], errors="coerce").to_numpy(dtype=float)
    lat = pd.to_numeric(out[lat_col], errors="coerce").to_numpy(dtype=float)
    valid = (
        np.isfinite(lon) & np.isfinite(lat)
        & (lon >= -180) & (lon <= 180)
        & (lat >= -90) & (lat <= 90)
    )
    x = np.full(len(out), np.nan)
    y = np.full(len(out), np.nan)
    if valid.any():
        x[valid], y[valid] = transformer.transform(lon[valid], lat[valid])
    out["x_proj"] = x
    out["y_proj"] = y
    return out


def finite_feature_mask(df, feature_cols):
    """True only where all RF predictors are numeric and finite."""
    try:
        values = df[feature_cols].to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError("All RF feature columns must be numeric.") from exc
    return np.isfinite(values).all(axis=1)


def process_single_day(
    date_val,
    daily_grid,
    daily_stations,
    min_stations=MIN_KRIGING_STATIONS,
    variogram_model=VARIOGRAM_MODEL,
):
    """Krig daily RF residuals; fall back to RF-only when unsuitable."""
    output_cols = [
        TIME_COL, LON_COL, LAT_COL, "rf_pred", "residual_kriged",
        "kriging_variance", "rfrk_final", "n_stations_kriging",
        "kriging_applied", "kriging_status",
    ]
    out = daily_grid[[TIME_COL, LON_COL, LAT_COL, "rf_pred"]].copy()
    out["residual_kriged"] = 0.0
    out["kriging_variance"] = np.nan
    out["n_stations_kriging"] = 0
    out["kriging_applied"] = False
    out["kriging_status"] = "rf_only_no_stations"

    grid_valid = (
        np.isfinite(daily_grid["x_proj"].to_numpy(dtype=float))
        & np.isfinite(daily_grid["y_proj"].to_numpy(dtype=float))
        & np.isfinite(daily_grid["rf_pred"].to_numpy(dtype=float))
    )

    if daily_stations is None or daily_stations.empty:
        out["rfrk_final"] = out["rf_pred"].clip(lower=0)
        return out[output_cols]

    stations = daily_stations.dropna(
        subset=["x_proj", "y_proj", "residual"]
    ).copy()
    station_values = stations[["x_proj", "y_proj", "residual"]].to_numpy(dtype=float)
    stations = stations[np.isfinite(station_values).all(axis=1)]

    # Aggregate duplicate projected coordinates.
    stations = (
        stations.groupby(["x_proj", "y_proj"], as_index=False)
        .agg(residual=("residual", "mean"))
    )
    n_stations = len(stations)
    out["n_stations_kriging"] = n_stations

    if not grid_valid.any():
        out["kriging_status"] = "rf_only_no_valid_grid_points"
        out["rfrk_final"] = out["rf_pred"].clip(lower=0)
        return out[output_cols]

    if n_stations < min_stations:
        out["kriging_status"] = f"rf_only_fewer_than_{min_stations}_stations"
        out["rfrk_final"] = out["rf_pred"].clip(lower=0)
        return out[output_cols]

    coords = stations[["x_proj", "y_proj"]].to_numpy(dtype=float)
    if np.linalg.matrix_rank(coords - coords.mean(axis=0)) < 2:
        out["kriging_status"] = "rf_only_degenerate_station_geometry"
        out["rfrk_final"] = out["rf_pred"].clip(lower=0)
        return out[output_cols]

    try:
        ok = OrdinaryKriging(
            x=stations["x_proj"].to_numpy(dtype=float),
            y=stations["y_proj"].to_numpy(dtype=float),
            z=stations["residual"].to_numpy(dtype=float),
            variogram_model=variogram_model,
            verbose=False,
            enable_plotting=False,
            coordinates_type="euclidean",
        )
        positions = np.flatnonzero(grid_valid)
        residuals, variances = ok.execute(
            style="points",
            xpoints=daily_grid.iloc[positions]["x_proj"].to_numpy(dtype=float),
            ypoints=daily_grid.iloc[positions]["y_proj"].to_numpy(dtype=float),
        )
        residuals = np.asarray(np.ma.filled(residuals, np.nan), dtype=float)
        variances = np.asarray(np.ma.filled(variances, np.nan), dtype=float)
        good = np.isfinite(residuals)

        residual_col = out.columns.get_loc("residual_kriged")
        variance_col = out.columns.get_loc("kriging_variance")
        applied_col = out.columns.get_loc("kriging_applied")
        good_positions = positions[good]

        out.iloc[good_positions, residual_col] = residuals[good]
        out.iloc[good_positions, variance_col] = variances[good]
        out.iloc[good_positions, applied_col] = True
        out["kriging_status"] = "kriging_applied"

    except Exception:
        logger.exception("Kriging failed on %s; falling back to RF-only.", date_val)
        out["residual_kriged"] = 0.0
        out["kriging_variance"] = np.nan
        out["kriging_applied"] = False
        out["kriging_status"] = "rf_only_kriging_error"

    out["rfrk_final"] = (out["rf_pred"] + out["residual_kriged"]).clip(lower=0)
    return out[output_cols]


def run_rf_kriging(
    feature_ds,
    station_df,
    rf_model,
    feature_cols,
    output_csv=OUTPUT_CSV,
    target_crs=TARGET_CRS,
    test_start=TEST_START,
    test_end=TEST_END,
    min_kriging_stations=MIN_KRIGING_STATIONS,
    n_jobs=N_JOBS,
):
    """
    Run RF-OK for a test period.

    feature_ds: xarray Dataset with time/lon/lat and feature_cols.
    station_df: long-format DataFrame with time/lon/lat/OBS and feature_cols.
    rf_model: fitted model trained using training-period data only.
    feature_cols: predictor names in the exact training order.
    """
    require_columns(
        station_df, [TIME_COL, LON_COL, LAT_COL, OBS_COL, *feature_cols],
        "station_df",
    )
    for name in [TIME_COL, LON_COL, LAT_COL]:
        if name not in feature_ds.coords and name not in feature_ds.variables:
            raise ValueError(f"feature_ds must contain '{name}'.")
    
    # Accept predictors stored as either data variables or coordinates.
    available_features = set(feature_ds.data_vars) | set(feature_ds.coords)
    
    missing_features = [
        c for c in feature_cols
        if c not in available_features
    ]
    
    if missing_features:
        raise ValueError(
            f"feature_ds is missing predictors: {missing_features}. "
            f"Available data variables: {list(feature_ds.data_vars)}. "
            f"Available coordinates: {list(feature_ds.coords)}"
        )
   
    # missing_features = [c for c in feature_cols if c not in feature_ds.data_vars]
    # if missing_features:
    #     raise ValueError(f"feature_ds is missing predictors: {missing_features}")

    feature_ds = feature_ds.assign_coords(time=pd.to_datetime(feature_ds["time"].values))
    stations = station_df.copy()
    stations[TIME_COL] = pd.to_datetime(stations[TIME_COL], errors="coerce")
    stations[OBS_COL] = pd.to_numeric(stations[OBS_COL], errors="coerce")
    stations = stations.dropna(subset=[TIME_COL, OBS_COL, LON_COL, LAT_COL])

    test_ds = feature_ds.sel(time=slice(test_start, test_end))
    if test_ds.sizes.get("time", 0) == 0:
        raise ValueError("No gridded feature dates found in the requested test period.")

    grid = test_ds.to_dataframe()

    # Reset only index levels that are not already columns
    index_names = [
        name for name in grid.index.names
        if name is not None and name not in grid.columns
    ]
    
    grid = grid.reset_index(level=index_names)
    grid = grid.loc[:, ~grid.columns.duplicated(keep="last")].copy()
    # grid = test_ds.to_dataframe().reset_index()
    # grid = grid.loc[:, ~grid.columns.duplicated()].copy()
    grid[TIME_COL] = pd.to_datetime(grid[TIME_COL])
    station_test = stations[
        stations[TIME_COL].between(test_start, test_end, inclusive="both")
    ].copy()

    transformer = Transformer.from_crs("EPSG:4326", target_crs, always_xy=True)
    grid = add_projected_coordinates(grid, transformer)
    station_test = add_projected_coordinates(station_test, transformer)

    # RF prediction at grid points.
    trained_features = list(rf_model.feature_names_in_)

    if list(feature_cols) != trained_features:
        raise ValueError(
            "Feature mismatch between merging data and trained RF model.\n"
            f"Expected: {trained_features}\n"
            f"Received: {list(feature_cols)}"
        )
    
    grid_features_valid = finite_feature_mask(grid, feature_cols)
    grid_coords_valid = (
        np.isfinite(grid["x_proj"].to_numpy(dtype=float))
        & np.isfinite(grid["y_proj"].to_numpy(dtype=float))
    )
    grid_mask = grid_features_valid & grid_coords_valid
    grid["rf_pred"] = np.nan
    if grid_mask.any():
        X_grid = grid.loc[grid_mask, feature_cols].astype(float)
        grid.loc[grid_mask, "rf_pred"] = rf_model.predict(X_grid)

    # RF prediction at stations and daily residuals.
    station_features_valid = finite_feature_mask(station_test, feature_cols)
    station_coords_valid = (
        np.isfinite(station_test["x_proj"].to_numpy(dtype=float))
        & np.isfinite(station_test["y_proj"].to_numpy(dtype=float))
    )
    station_obs_valid = np.isfinite(station_test[OBS_COL].to_numpy(dtype=float))
    station_mask = station_features_valid & station_coords_valid & station_obs_valid
    clean_stations = station_test.loc[station_mask].copy()

    if not clean_stations.empty:
        X_station = clean_stations.loc[:, feature_cols].astype(float)
        clean_stations["rf_pred"] = rf_model.predict(X_station)
        clean_stations["residual"] = (
            clean_stations[OBS_COL] - clean_stations["rf_pred"]
        )

    # Normalize to daily timestamps to make grid/station keys consistent.
    grid[TIME_COL] = pd.to_datetime(grid[TIME_COL]).dt.normalize()
    if not clean_stations.empty:
        clean_stations[TIME_COL] = pd.to_datetime(
            clean_stations[TIME_COL]
        ).dt.normalize()

    stations_by_day = {
        day: frame.copy()
        for day, frame in clean_stations.groupby(TIME_COL, sort=False)
    } if not clean_stations.empty else {}

    daily_groups = [
        (day, frame.copy())
        for day, frame in grid.groupby(TIME_COL, sort=True)
    ]

    logger.info(
        "Grid rows=%d, days=%d, usable station rows=%d, target CRS=%s",
        len(grid), len(daily_groups), len(clean_stations), target_crs,
    )

    daily_results = Parallel(n_jobs=n_jobs, batch_size=BATCH_SIZE)(
        delayed(process_single_day)(
            day, daily_grid, stations_by_day.get(day),
            min_stations=min_kriging_stations,
        )
        for day, daily_grid in daily_groups
    )
    result = pd.concat(daily_results, ignore_index=True)

    logger.info(
        "Processing status counts: %s",
        result["kriging_status"].value_counts(dropna=False).to_dict(),
    )
    output_path = Path(output_csv)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output_path, index=False)
    logger.info("Saved result to %s", output_path.resolve())
    return result


# ------------------------------- Example ------------------------------------
# final_test_df = run_rf_kriging(
#     feature_ds=feature_ds,
#     station_df=station_df,
#     rf_model=rf_model,
#     feature_cols=feature_cols,
#     output_csv="outputs/rf_kriging_test_2023_2024.csv",
#     target_crs="EPSG:32737",  # confirm this CRS suits your domain
#     test_start="2023-01-01",
#     test_end="2024-12-31",
#     min_kriging_stations=5,
#     n_jobs=-1,
# )
