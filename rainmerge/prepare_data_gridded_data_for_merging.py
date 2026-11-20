#!/usr/bin/env python3
"""
Prepare station and gridded predictor data for Random Forest + residual Kriging.

Outputs
-------
1. station_features.csv
   Long-format gauge/IMERG training table with OBS, rainfall/time predictors,
   elevation, slope, aspect_sin, aspect_cos, and local terrain_relief.

2. gridded_features.nc
   Xarray Dataset containing those same predictors on the full IMERG grid.

3. station_imerg_matches.csv
   Nearest IMERG grid cell and distance for each station.

4. preparation_report.json
   Row counts, date coverage, missingness, and configuration summary.

Important methodological choices
--------------------------------
- Station observations are matched to the nearest unique IMERG grid cell using
  great-circle distance, with a maximum distance in kilometres.
- Rolling means are computed on a complete daily time axis. Missing days remain
  missing; a 7-day/30-day mean is only available when the full window is valid.
- Gridded features are computed from the complete NetCDF record before any
  optional output-period filtering, so early output dates can use preceding days.
- The training RF predictors must match this script's FEATURE_COLS exactly.
- This script prepares data; it does not train the RF model or perform kriging.
"""

from __future__ import annotations

import argparse
import json
import logging
import re
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.spatial import cKDTree


# =============================================================================
# USER CONFIGURATION — edit paths and variable names for your files
# =============================================================================
DEFAULT_CONFIG = {
    "station_csv": (
        "/home/users/misianih/PhD_project/data/processed/"
        "station_processed/kmd_tahmo_station_long_series.csv"
    ),
    "imerg_csv": (
        "/home/users/misianih/PhD_project/data/processed/"
        "station_processed/imerg_rfe_tahmo_kmd_extracted_refined.csv"
    ),
    "metadata_csv": (
        "/home/users/misianih/PhD_project/data/processed/"
        "station_processed/tahmo_kmd_metadata_with_elevation_refined.csv"
    ),
    "imerg_nc": (
        "/gws/ssde/j25b/palmtrees/observations/IMERG/yearly_files/"
        "IMERG_day_1998-2025_kenya_new.nc"
    ),
    "dem_nc": (
        "/home/users/misianih/PhD_project/data/static/dem/DEM_1_Arc-Minute_reg.nc"
    ),
    "output_dir": "~/PhD_project/outputs/data/rfkrg_data/gridded_data_rf",
    "station_precip_col": None,   # e.g. "precipitation"; None = detect by aliases
    "imerg_precip_col": None,     # CSV precipitation column; None = detect by aliases
    "imerg_nc_var": "precipitation",
    # Configure these paths and variable names for the corresponding daily products.
    "chirps_nc": "/gws/ssde/j25b/palmtrees/observations/CHIRPSv2_kenya/chirps-v2.0.1998-2025_kenya.nc",
    "chirps_nc_var": "precip",
    "tamsat_nc": "/gws/ssde/j25b/palmtrees/observations/TAMSAT_processed/kenya/tamsat_1998-2025_kenya.nc",
    "tamsat_nc_var": "rfe",
    "dem_nc_var": "z_bedrock",
    "max_distance_km": 20.0,
    "output_start": None,         # e.g. "1998-01-01"; None = full period
    "output_end": None,           # e.g. "2024-12-31"; None = full period
    "station_name_col": None,
    "elevation_col": None,
    "latitude_col": None,
    "longitude_col": None,
}


FEATURE_COLS = [
    "P_IMERG",
    "lat",
    "lon",
    "Z",
    "slope",
    "aspect_sin",
    "aspect_cos",
    "terrain_relief",
    "P_IMERG_sq",
    "P_IMERG_7d",
    "P_IMERG_30d",
    "P_IMERG_log",
    "DOY_sin",
    "DOY_cos",
    "DOY_sin2",
    "DOY_cos2",
]

DATE_ALIASES = ["date", "datetime", "date/time", "date_time", "timestamp", "time"]
STATION_ALIASES = [
    "station", "stations", "station_name", "station name",
    "station_id", "station id", "stationid", "name",
]
LAT_ALIASES = ["latitude", "lat", "requested_lat", "y", "y_coord", "dem_grid_latitude"]
LON_ALIASES = ["longitude", "lon", "long", "lng", "requested_lon", "x", "x_coord", "dem_grid_longitude"]
OBS_ALIASES = ["obs", "precip", "precipitation", "rainfall", "rain", "prcp", "value", "obs_precip"]
IMERG_ALIASES = ["p_imerg", "imerg", "precipitation", "precip", "rainfall", "rain", "value"]

LOG = logging.getLogger("prepare_rfkriging")


# =============================================================================
# GENERAL HELPERS
# =============================================================================
def normalize_name(value: str) -> str:
    """Normalize column labels for case/spacing/punctuation-insensitive matching."""
    return re.sub(r"[^a-z0-9]", "", str(value).strip().lower())


def find_column(
    df: pd.DataFrame,
    aliases: list[str],
    explicit: str | None = None,
    required: bool = True,
    label: str = "column",
) -> str | None:
    """Resolve a column using an explicit name first, then ordered aliases."""
    if explicit:
        if explicit not in df.columns:
            raise ValueError(
                f"Configured {label} '{explicit}' not found. "
                f"Available columns: {df.columns.tolist()}"
            )
        return explicit

    normalized = {}
    for col in df.columns:
        normalized.setdefault(normalize_name(col), col)

    for alias in aliases:
        match = normalized.get(normalize_name(alias))
        if match is not None:
            return match

    if required:
        raise ValueError(
            f"Could not identify {label}. Tried aliases {aliases}. "
            f"Available columns: {df.columns.tolist()}"
        )
    return None


def read_csv_clean(path: str | Path) -> pd.DataFrame:
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Input file not found: {path}")
    df = pd.read_csv(path)
    df.columns = [str(c).strip() for c in df.columns]
    if df.columns.duplicated().any():
        duplicated = df.columns[df.columns.duplicated()].tolist()
        raise ValueError(f"{path} contains duplicate column names: {duplicated}")
    return df


def standardize_station_observations(
    path: str | Path,
    precip_col: str | None = None,
    station_col: str | None = None,
    lat_col: str | None = None,
    lon_col: str | None = None,
) -> pd.DataFrame:
    """Read gauge data into date, station, latitude, longitude, OBS columns."""
    raw = read_csv_clean(path)
    date = find_column(raw, DATE_ALIASES, label="station date column")
    station = find_column(
        raw, STATION_ALIASES, explicit=station_col, required=False, label="station ID"
    )
    lat = find_column(raw, LAT_ALIASES, explicit=lat_col, label="station latitude")
    lon = find_column(raw, LON_ALIASES, explicit=lon_col, label="station longitude")
    precip = find_column(raw, OBS_ALIASES, explicit=precip_col, label="gauge precipitation")

    rename = {date: "date", lat: "latitude", lon: "longitude", precip: "OBS"}
    if station is not None:
        rename[station] = "station"
    df = raw.rename(columns=rename).copy()

    if "station" not in df.columns:
        # Stable coordinate-based identifier when station names are unavailable.
        df["station"] = (
            "STN_" + df["latitude"].astype(str) + "_" + df["longitude"].astype(str)
        )

    df["date"] = pd.to_datetime(df["date"], errors="coerce").dt.normalize()
    for col in ["latitude", "longitude", "OBS"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    df["station"] = df["station"].astype("string").str.strip()
    invalid = (
        df["date"].isna()
        | df["station"].isna()
        | df["station"].eq("")
        | ~np.isfinite(df["latitude"])
        | ~np.isfinite(df["longitude"])
        | ~np.isfinite(df["OBS"])
        | ~df["latitude"].between(-90, 90)
        | ~df["longitude"].between(-180, 180)
        | (df["OBS"] < 0)
    )
    LOG.info("Gauge rows read=%d; invalid rows removed=%d", len(df), int(invalid.sum()))
    df = df.loc[~invalid, ["date", "station", "latitude", "longitude", "OBS"]].copy()

    # Duplicate gauge/date records are ambiguous. Average valid records and log them.
    duplicate_mask = df.duplicated(["station", "date"], keep=False)
    if duplicate_mask.any():
        LOG.warning(
            "Found %d rows involved in duplicate station-date records; "
            "aggregating OBS by station/date and retaining mean coordinates.",
            int(duplicate_mask.sum()),
        )
        df = (
            df.groupby(["station", "date"], as_index=False)
            .agg(
                latitude=("latitude", "mean"),
                longitude=("longitude", "mean"),
                OBS=("OBS", "mean"),
            )
        )

    return df.sort_values(["station", "date"]).reset_index(drop=True)


def standardize_imerg_csv(
    path: str | Path,
    precip_col: str | None = None,
) -> pd.DataFrame:
    """Read extracted IMERG values into date, latitude, longitude, P_IMERG."""
    raw = read_csv_clean(path)
    date = find_column(raw, DATE_ALIASES, label="IMERG CSV date column")
    lat = find_column(raw, LAT_ALIASES, label="IMERG CSV latitude")
    lon = find_column(raw, LON_ALIASES, label="IMERG CSV longitude")
    precip = find_column(raw, IMERG_ALIASES, explicit=precip_col, label="IMERG CSV precipitation")

    df = raw.rename(
        columns={date: "date", lat: "latitude", lon: "longitude", precip: "P_IMERG"}
    ).copy()
    df["date"] = pd.to_datetime(df["date"], errors="coerce").dt.normalize()
    for col in ["latitude", "longitude", "P_IMERG"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    valid = (
        df["date"].notna()
        & np.isfinite(df["latitude"])
        & np.isfinite(df["longitude"])
        & np.isfinite(df["P_IMERG"])
        & df["latitude"].between(-90, 90)
        & df["longitude"].between(-180, 180)
        & (df["P_IMERG"] >= 0)
    )
    LOG.info("IMERG CSV rows read=%d; invalid rows removed=%d", len(df), int((~valid).sum()))
    df = df.loc[valid, ["date", "latitude", "longitude", "P_IMERG"]].copy()

    # One value per date/grid point. Averaging handles duplicate records explicitly.
    df = (
        df.groupby(["date", "latitude", "longitude"], as_index=False)
        .agg(P_IMERG=("P_IMERG", "mean"))
    )
    return df.sort_values(["latitude", "longitude", "date"]).reset_index(drop=True)


def load_station_metadata(
    path: str | Path,
    station_col: str | None = None,
    lat_col: str | None = None,
    lon_col: str | None = None,
    elevation_col: str | None = None,
) -> pd.DataFrame:
    """Load one record per station with coordinates and elevation."""
    raw = read_csv_clean(path)
    stn = find_column(raw, STATION_ALIASES, explicit=station_col, label="metadata station ID")
    lat = find_column(raw, LAT_ALIASES, explicit=lat_col, label="metadata latitude")
    lon = find_column(raw, LON_ALIASES, explicit=lon_col, label="metadata longitude")
    elev = find_column(
        raw, ["elevation", "elev", "dem_elevation", "z", "z_bedrock"],
        explicit=elevation_col, label="metadata elevation",
    )
    meta = raw.rename(
        columns={stn: "station", lat: "latitude", lon: "longitude", elev: "Z"}
    )[["station", "latitude", "longitude", "Z"]].copy()

    meta["station"] = meta["station"].astype("string").str.strip()
    for col in ["latitude", "longitude", "Z"]:
        meta[col] = pd.to_numeric(meta[col], errors="coerce")
    meta = meta.dropna(subset=["station", "latitude", "longitude", "Z"])
    meta = meta[
        meta["latitude"].between(-90, 90)
        & meta["longitude"].between(-180, 180)
        & np.isfinite(meta["Z"])
    ].copy()

    # Do not silently pick one of conflicting station metadata records.
    conflicts = meta.groupby("station")[["latitude", "longitude", "Z"]].nunique()
    bad_stations = conflicts.index[(conflicts > 1).any(axis=1)].tolist()
    if bad_stations:
        raise ValueError(
            "Conflicting coordinates/elevation found for metadata station(s): "
            + ", ".join(map(str, bad_stations[:20]))
        )
    return meta.drop_duplicates("station").reset_index(drop=True)


# =============================================================================
# SPATIAL MATCHING
# =============================================================================
def lonlat_to_unit_sphere(lon: np.ndarray, lat: np.ndarray) -> np.ndarray:
    """Convert lon/lat degrees to 3-D unit-sphere coordinates for nearest lookup."""
    lon_r = np.deg2rad(np.asarray(lon, dtype=float))
    lat_r = np.deg2rad(np.asarray(lat, dtype=float))
    return np.column_stack(
        [np.cos(lat_r) * np.cos(lon_r), np.cos(lat_r) * np.sin(lon_r), np.sin(lat_r)]
    )


def haversine_km(lon1, lat1, lon2, lat2):
    """Vectorized great-circle distance in km."""
    earth_radius_km = 6371.0088
    lon1, lat1, lon2, lat2 = map(
        np.deg2rad, [np.asarray(lon1), np.asarray(lat1), np.asarray(lon2), np.asarray(lat2)]
    )
    dlon = lon2 - lon1
    dlat = lat2 - lat1
    a = np.sin(dlat / 2.0) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin(dlon / 2.0) ** 2
    return 2.0 * earth_radius_km * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))


def match_stations_to_imerg(
    gauges: pd.DataFrame,
    imerg: pd.DataFrame,
    metadata: pd.DataFrame,
    max_distance_km: float = 20.0,
) -> pd.DataFrame:
    """
    Match each station to the nearest IMERG CSV grid cell.
    Metadata coordinates are preferred when available; gauge coordinates fill gaps.
    """
    if max_distance_km <= 0:
        raise ValueError("max_distance_km must be positive.")

    gauge_coords = (
        gauges.groupby("station", as_index=False)
        .agg(latitude=("latitude", "median"), longitude=("longitude", "median"))
    )
    station_coords = gauge_coords.merge(
        metadata[["station", "latitude", "longitude"]].rename(
            columns={"latitude": "meta_lat", "longitude": "meta_lon"}
        ),
        on="station", how="left", validate="one_to_one",
    )
    station_coords["match_lat"] = station_coords["meta_lat"].fillna(station_coords["latitude"])
    station_coords["match_lon"] = station_coords["meta_lon"].fillna(station_coords["longitude"])

    grid = imerg[["latitude", "longitude"]].drop_duplicates().reset_index(drop=True)
    if grid.empty:
        raise ValueError("IMERG CSV contains no valid grid coordinates.")

    tree = cKDTree(lonlat_to_unit_sphere(grid["longitude"].to_numpy(), grid["latitude"].to_numpy()))
    query_xyz = lonlat_to_unit_sphere(
        station_coords["match_lon"].to_numpy(), station_coords["match_lat"].to_numpy()
    )
    _, idx = tree.query(query_xyz, k=1)
    nearest = grid.iloc[idx].reset_index(drop=True)

    station_coords["imerg_latitude"] = nearest["latitude"].to_numpy()
    station_coords["imerg_longitude"] = nearest["longitude"].to_numpy()
    station_coords["distance_km"] = haversine_km(
        station_coords["match_lon"].to_numpy(),
        station_coords["match_lat"].to_numpy(),
        station_coords["imerg_longitude"].to_numpy(),
        station_coords["imerg_latitude"].to_numpy(),
    )

    matches = station_coords[
        ["station", "match_lat", "match_lon", "imerg_latitude", "imerg_longitude", "distance_km"]
    ].rename(columns={"match_lat": "station_latitude", "match_lon": "station_longitude"})

    rejected = matches["distance_km"] > max_distance_km
    if rejected.any():
        LOG.warning(
            "%d/%d stations exceed max matching distance %.1f km and will be excluded. "
            "Largest distance=%.2f km.",
            int(rejected.sum()), len(matches), max_distance_km,
            float(matches["distance_km"].max()),
        )
    matches = matches.loc[~rejected].copy()
    if matches.empty:
        raise ValueError("No stations matched within max_distance_km.")

    return matches.reset_index(drop=True)


# =============================================================================
# STATION FEATURES
# =============================================================================
def add_daily_rolling_features(
    frame: pd.DataFrame,
    group_col: str,
    value_col: str = "P_IMERG",
) -> pd.DataFrame:
    """
    Calculate rolling means over calendar days, not merely adjacent available rows.
    Each group is reindexed to daily frequency before rolling, then original rows
    are restored. Missing IMERG days remain NaN and invalidate affected windows.
    """
    outputs = []
    for key, group in frame.groupby(group_col, sort=False):
        group = group.sort_values("date").copy()
        group = group.drop_duplicates("date", keep="last")
        indexed = group.set_index("date")
        daily_index = pd.date_range(indexed.index.min(), indexed.index.max(), freq="D")
        daily = indexed[[value_col]].reindex(daily_index)
        daily.index.name = "date"
        daily["P_IMERG_7d"] = daily[value_col].rolling(7, min_periods=7).mean()
        daily["P_IMERG_30d"] = daily[value_col].rolling(30, min_periods=30).mean()

        # Return only dates originally present in the group.
        original_dates = indexed.index
        features = daily.loc[original_dates, ["P_IMERG_7d", "P_IMERG_30d"]].reset_index()
        features[group_col] = key
        outputs.append(features)

    if not outputs:
        return pd.DataFrame(columns=["date", group_col, "P_IMERG_7d", "P_IMERG_30d"])
    return pd.concat(outputs, ignore_index=True)


def build_station_features(
    gauges: pd.DataFrame,
    imerg: pd.DataFrame,
    metadata: pd.DataFrame,
    matches: pd.DataFrame,
    dem_nc: str | Path | None = None,
    dem_var: str = "z_bedrock",
) -> pd.DataFrame:
    """
    Join gauge observations to matched IMERG pixels and build RF predictors.

    Rolling predictors are calculated from the full daily IMERG pixel time
    series for each station, BEFORE joining to gauge observations. This avoids
    accidentally treating days with missing gauge observations as missing IMERG
    days in the rolling windows.
    """
    # Build a station-specific IMERG time series from every date available at
    # that station's assigned grid cell, independently of gauge data availability.
    pixel_map = matches[
        ["station", "imerg_latitude", "imerg_longitude", "distance_km"]
    ].copy()
    imerg_grid = imerg.rename(
        columns={"latitude": "imerg_latitude", "longitude": "imerg_longitude"}
    )
    pixel_series = pixel_map.merge(
        imerg_grid,
        on=["imerg_latitude", "imerg_longitude"],
        how="left",
        validate="many_to_many",
    )
    pixel_series = pixel_series[
        ["station", "date", "P_IMERG", "distance_km"]
    ].copy()
    pixel_series["P_IMERG"] = pd.to_numeric(pixel_series["P_IMERG"], errors="coerce")
    pixel_series = pixel_series.sort_values(["station", "date"]).reset_index(drop=True)

    # Calculate current-day transformations.
    pixel_series["P_IMERG_sq"] = pixel_series["P_IMERG"] ** 2
    pixel_series["P_IMERG_log"] = np.log1p(pixel_series["P_IMERG"].clip(lower=0))

    # Daily rolling windows are computed across the full IMERG time series,
    # with absent calendar dates explicitly represented as NaN.
    rolling = add_daily_rolling_features(pixel_series, group_col="station")
    pixel_features = pixel_series.merge(
        rolling,
        on=["station", "date"],
        how="left",
        validate="one_to_one",
    )

    # Add static elevation. Require one metadata record per station.
    pixel_features = pixel_features.merge(
        metadata[["station", "Z"]],
        on="station",
        how="left",
        validate="many_to_one",
    )

    # Attach DEM-derived terrain metrics at each station's matched IMERG cell.
    dem = load_dataarray(
        dem_nc or DEFAULT_CONFIG["dem_nc"], dem_var,
        ["z_bedrock", "elevation", "dem", "z"], "DEM",
    )
    grid_lats = np.sort(pd.to_numeric(pixel_map["imerg_latitude"], errors="coerce").dropna().unique())
    grid_lons = np.sort(pd.to_numeric(pixel_map["imerg_longitude"], errors="coerce").dropna().unique())
    template = xr.DataArray(
        np.zeros((len(grid_lats), len(grid_lons)), dtype=np.float32),
        coords={"lat": grid_lats, "lon": grid_lons}, dims=("lat", "lon"),
    )
    terrain = derive_terrain_features(align_static_to_grid(dem, template, "DEM"))
    terrain_df = terrain.to_dataframe().reset_index()
    pixel_features = pixel_features.merge(
        terrain_df, left_on=["imerg_latitude", "imerg_longitude"],
        right_on=["lat", "lon"], how="left", validate="many_to_one",
    ).drop(columns=["lat", "lon"], errors="ignore")

    # Add cyclic day-of-year predictors, matching the gridded feature formulas.
    angle = (
        2.0 * np.pi
        * pixel_features["date"].dt.dayofyear.astype(np.float32)
        / np.float32(365.25)
    )
    pixel_features["DOY_sin"] = np.sin(angle).astype(np.float32)
    pixel_features["DOY_cos"] = np.cos(angle).astype(np.float32)
    pixel_features["DOY_sin2"] = np.sin(2.0 * angle).astype(np.float32)
    pixel_features["DOY_cos2"] = np.cos(2.0 * angle).astype(np.float32)

    # Merge features onto gauge observation dates only after rolling features
    # have been computed from the full satellite time series.
    out = gauges.merge(
        pixel_features[
            ["station", "date", "P_IMERG", "P_IMERG_sq", "P_IMERG_log",
             "P_IMERG_7d", "P_IMERG_30d", "Z", "slope", "aspect_sin",
             "aspect_cos", "terrain_relief", "DOY_sin", "DOY_cos",
             "DOY_sin2", "DOY_cos2", "distance_km"]
        ],
        on=["station", "date"],
        how="left",
        validate="one_to_one",
    )

    # Keep the original coordinate names for traceability and add standardized
    # model predictors matching the gridded dataset.
    out["lat"] = pd.to_numeric(out["latitude"], errors="coerce").astype(np.float32)
    out["lon"] = pd.to_numeric(out["longitude"], errors="coerce").astype(np.float32)

    # Guard against duplicate columns after joins/renames; retain the last copy.
    out = out.loc[:, ~out.columns.duplicated(keep="last")].copy()

    required = ["date", "station", "latitude", "longitude", "OBS", *FEATURE_COLS]
    out = out.dropna(subset=required).copy()
    numeric_cols = ["OBS", *FEATURE_COLS]
    finite = np.isfinite(out[numeric_cols].to_numpy(dtype=float)).all(axis=1)
    out = out.loc[finite].copy()
    out = out[out["OBS"] >= 0]
    out = out.sort_values(["date", "station"]).reset_index(drop=True)

    LOG.info(
        "Station features: gauge rows=%d, model-ready rows=%d, stations=%d",
        len(gauges), len(out), out["station"].nunique(),
    )
    return out


# =============================================================================
# GRIDDED FEATURES
# =============================================================================
def infer_coord_name(ds: xr.Dataset, candidates: list[str], label: str) -> str:
    for candidate in candidates:
        if candidate in ds.coords or candidate in ds.variables:
            return candidate
    raise ValueError(f"Could not find {label}; tried {candidates}. Found: {list(ds.variables)}")


def load_dataarray(
    path: str | Path,
    variable: str | None,
    candidate_names: list[str],
    label: str,
) -> xr.DataArray:
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"{label} file not found: {path}")
    ds = xr.open_dataset(path)
    if variable and variable in ds.data_vars:
        da = ds[variable]
    elif variable and variable not in ds.data_vars:
        if len(ds.data_vars) == 1:
            LOG.warning("%s variable '%s' not found; using only variable '%s'.",
                        label, variable, next(iter(ds.data_vars)))
            da = ds[next(iter(ds.data_vars))]
        else:
            matches = [n for n in candidate_names if n in ds.data_vars]
            if len(matches) != 1:
                ds.close()
                raise ValueError(
                    f"Could not select {label} variable '{variable}'. "
                    f"Available data variables: {list(ds.data_vars)}"
                )
            da = ds[matches[0]]
    else:
        matches = [n for n in candidate_names if n in ds.data_vars]
        if len(matches) != 1:
            ds.close()
            raise ValueError(
                f"Specify a variable for {label}. Candidate matches={matches}; "
                f"available={list(ds.data_vars)}"
            )
        da = ds[matches[0]]

    # Load into memory before closing the backing file.
    da = da.load()
    ds.close()
    return da


def normalize_grid_dataarray(da: xr.DataArray, label: str) -> xr.DataArray:
    """Standardize spatial/time dimension names and sort coordinates."""
    rename = {}
    for dim in da.dims:
        low = dim.lower()
        if low in {"latitude", "y"}:
            rename[dim] = "lat"
        elif low in {"longitude", "x"}:
            rename[dim] = "lon"
        elif low in {"valid_time", "datetime", "date"}:
            rename[dim] = "time"
    da = da.rename(rename)

    if "lat" not in da.dims or "lon" not in da.dims:
        raise ValueError(f"{label} must have latitude and longitude dimensions; got {da.dims}")

    if "time" in da.dims:
        da = da.transpose("time", "lat", "lon")
        da = da.assign_coords(time=pd.to_datetime(da["time"].values).normalize())
        # Duplicate daily timestamps are aggregated by mean.
        if pd.Index(da["time"].values).duplicated().any():
            da = da.groupby("time").mean()
        da = da.sortby("time")
    else:
        da = da.transpose("lat", "lon")

    da = da.sortby("lat").sortby("lon")
    return da


def align_static_to_grid(static: xr.DataArray, target: xr.DataArray, label: str) -> xr.DataArray:
    """Align a static raster to the IMERG grid using nearest-neighbour interpolation."""
    static = normalize_grid_dataarray(static, label)
    if "time" in static.dims:
        raise ValueError(f"{label} must be a static 2-D raster, but has time dimension.")
    return static.interp(lat=target["lat"], lon=target["lon"], method="nearest")


def derive_terrain_features(dem: xr.DataArray) -> xr.Dataset:
    """Derive slope (degrees), aspect sine/cosine, and 3x3-cell local relief (m)."""
    dem = dem.transpose("lat", "lon").astype(np.float32)
    z = np.asarray(dem.values, dtype=np.float64)
    lat = np.asarray(dem["lat"].values, dtype=np.float64)
    lon = np.asarray(dem["lon"].values, dtype=np.float64)
    if z.ndim != 2 or len(lat) < 2 or len(lon) < 2:
        raise ValueError("DEM must be a 2-D lat/lon grid with at least 2 cells per axis.")

    # Convert geographic grid spacing to approximate metres for terrain gradients.
    dy = float(np.nanmedian(np.abs(np.gradient(lat))) * 111320.0)
    dx = float(np.nanmedian(np.abs(np.gradient(lon))) * 111320.0 *
               np.cos(np.deg2rad(float(np.nanmean(lat)))))
    if not np.isfinite(dx + dy) or dx <= 0 or dy <= 0:
        raise ValueError("Could not determine DEM grid spacing in metres.")

    dz_dy, dz_dx = np.gradient(z, dy, dx)
    slope = np.degrees(np.arctan(np.hypot(dz_dx, dz_dy)))
    # Downslope aspect azimuth clockwise from north; flat cells use zero components.
    aspect = np.arctan2(-dz_dx, -dz_dy)
    aspect_sin, aspect_cos = np.sin(aspect), np.cos(aspect)
    flat = np.hypot(dz_dx, dz_dy) < 1e-8
    aspect_sin[flat] = 0.0
    aspect_cos[flat] = 0.0

    dem_da = xr.DataArray(z, coords={"lat": lat, "lon": lon}, dims=("lat", "lon"))
    relief = (dem_da.rolling(lat=3, lon=3, center=True, min_periods=1).max() -
              dem_da.rolling(lat=3, lon=3, center=True, min_periods=1).min()).values
    coords = {"lat": lat, "lon": lon}
    return xr.Dataset({
        "slope": xr.DataArray(slope.astype(np.float32), coords=coords, dims=("lat", "lon")),
        "aspect_sin": xr.DataArray(aspect_sin.astype(np.float32), coords=coords, dims=("lat", "lon")),
        "aspect_cos": xr.DataArray(aspect_cos.astype(np.float32), coords=coords, dims=("lat", "lon")),
        "terrain_relief": xr.DataArray(relief.astype(np.float32), coords=coords, dims=("lat", "lon")),
    })


def build_gridded_features(
    imerg_nc: str | Path,
    imerg_var: str,
    dem_nc: str | Path,
    dem_var: str,
    output_start: str | None = None,
    output_end: str | None = None,
) -> xr.Dataset:
    """Create gridded RF predictors with daily rolling features."""
    p = load_dataarray(
        imerg_nc, imerg_var,
        ["precipitation", "precip", "IMERG", "imerg", "P_IMERG"],
        "IMERG",
    )
    p = normalize_grid_dataarray(p, "IMERG")

    # Reindex to a complete daily calendar. Missing dates remain NaN, preventing
    # row-based rolling windows from spanning more than their nominal days.
    time_values = pd.DatetimeIndex(p["time"].values)
    if len(time_values) == 0:
        raise ValueError("IMERG NetCDF has no time records.")
    daily_index = pd.date_range(time_values.min(), time_values.max(), freq="D")
    p = p.reindex(time=daily_index)

    z = load_dataarray(dem_nc, dem_var, ["z_bedrock", "elevation", "dem", "z"], "DEM")
    z = align_static_to_grid(z, p, "DEM")
    terrain = derive_terrain_features(z)

    p = p.astype(np.float32)
    ds = xr.Dataset()
    ds["P_IMERG"] = p
    ds["P_IMERG_sq"] = (p ** 2).astype(np.float32)
    ds["P_IMERG_log"] = np.log1p(p.clip(min=0)).astype(np.float32)

    # Match station feature definitions: full 7- and 30-calendar-day windows.
    ds["P_IMERG_7d"] = p.rolling(time=7, min_periods=7).mean().astype(np.float32)
    ds["P_IMERG_30d"] = p.rolling(time=30, min_periods=30).mean().astype(np.float32)
    ds["Z"] = z.astype(np.float32)
    for terrain_name in ["slope", "aspect_sin", "aspect_cos", "terrain_relief"]:
        ds[terrain_name] = terrain[terrain_name].astype(np.float32)

    # Spatial coordinates are predictors too; broadcast them over the grid.
    # Xarray broadcasts these 2-D fields over time when they are used with
    # time-varying predictors, while keeping the stored arrays compact.
    lat_grid, lon_grid = xr.broadcast(p["lat"], p["lon"])
    ds["lat"] = lat_grid.transpose("lat", "lon").astype(np.float32)
    ds["lon"] = lon_grid.transpose("lat", "lon").astype(np.float32)

    # Cyclic day-of-year features: same formula and float32 dtype as stations.
    angle = (
        2.0 * np.pi * ds["time"].dt.dayofyear.astype(np.float32)
        / np.float32(365.25)
    )
    ds["DOY_sin"] = np.sin(angle).astype(np.float32)
    ds["DOY_cos"] = np.cos(angle).astype(np.float32)
    ds["DOY_sin2"] = np.sin(2.0 * angle).astype(np.float32)
    ds["DOY_cos2"] = np.cos(2.0 * angle).astype(np.float32)

    # Keep only the requested output dates AFTER calculating rolling features
    # from the full record, preserving history before output_start.
    if output_start or output_end:
        start = output_start if output_start else str(pd.Timestamp(ds.time.values.min()).date())
        end = output_end if output_end else str(pd.Timestamp(ds.time.values.max()).date())
        ds = ds.sel(time=slice(start, end))

    # Use the same feature naming/order as station training.
    ds = ds[FEATURE_COLS]
    ds.attrs.update({
        "description": "Daily IMERG predictors prepared for RF rainfall correction and residual kriging",
        "rolling_window_definition": "Calendar-day rolling mean; complete 7/30-day windows required",
        "predictor_columns": ", ".join(FEATURE_COLS),
    })
    return ds


# =============================================================================
# MULTI-PRODUCT PREPARATION: CHIRPS + TAMSAT + IMERG, with gauge targets
# =============================================================================
def prepare_multi_product(config: dict) -> None:
    """Create aligned station and gridded datasets for CHIRPS/TAMSAT/IMERG merging.

    Gauge observations (KMD and TAHMO in the configured station CSV) are the
    target OBS. All satellite predictors are regridded to the IMERG grid using
    nearest-neighbour interpolation, and only dates common to all products are
    retained to ensure comparable product merging.
    """
    output_dir = Path(config["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)

    gauges = standardize_station_observations(
        config["station_csv"], precip_col=config.get("station_precip_col"),
        station_col=config.get("station_name_col"), lat_col=config.get("latitude_col"),
        lon_col=config.get("longitude_col"),
    )

    # Read each daily product from NetCDF and normalize dimensions/coordinates.
    product_specs = [
        ("IMERG", config["imerg_nc"], config.get("imerg_nc_var", "precipitation")),
        ("CHIRPS", config["chirps_nc"], config.get("chirps_nc_var", "precipitation")),
        ("TAMSAT", config["tamsat_nc"], config.get("tamsat_nc_var", "precipitation")),
    ]
    products = {}
    for product, path, var in product_specs:
        da = load_dataarray(
            path, var,
            [var, product.lower(), product, "precipitation", "precip", "rainfall", "rain"],
            product,
        )
        da = normalize_grid_dataarray(da, product)
        if "time" not in da.dims:
            raise ValueError(f"{product} dataset must contain a daily time dimension.")
        # Negative fill values are invalid rainfall; convert them to NaN.
        da = da.where(da >= 0).astype(np.float32)
        products[product] = da

    # IMERG defines the reference grid. Regrid CHIRPS/TAMSAT to it and align
    # the temporal period to the dates available in all three products.
    reference = products["IMERG"]
    common_dates = pd.DatetimeIndex(reference.time.values)
    for product in ["CHIRPS", "TAMSAT"]:
        common_dates = common_dates.intersection(pd.DatetimeIndex(products[product].time.values))
    common_dates = common_dates.sort_values()
    if common_dates.empty:
        raise ValueError("No common dates exist across IMERG, CHIRPS and TAMSAT.")

    aligned = {}
    for product, da in products.items():
        if product != "IMERG":
            da = da.interp(lat=reference.lat, lon=reference.lon, method="nearest")
        da = da.sel(time=common_dates)
        aligned[product] = da

    # Restrict gauge observations to product overlap and optional requested dates.
    start = config.get("output_start")
    end = config.get("output_end")
    if start:
        common_dates = common_dates[common_dates >= pd.Timestamp(start)]
    if end:
        common_dates = common_dates[common_dates <= pd.Timestamp(end)]
    if common_dates.empty:
        raise ValueError("No common product dates remain after output_start/output_end filters.")
    aligned = {k: v.sel(time=common_dates) for k, v in aligned.items()}
    gauges = gauges[gauges["date"].isin(common_dates)].copy()
    if gauges.empty:
        raise ValueError("No KMD/TAHMO gauge observations overlap the common satellite period.")

    # Static terrain and coordinates on the IMERG reference grid.
    dem = load_dataarray(
        config["dem_nc"], config.get("dem_nc_var", "z_bedrock"),
        ["z_bedrock", "elevation", "dem", "z"], "DEM",
    )
    dem = align_static_to_grid(dem, reference, "DEM")
    terrain = derive_terrain_features(dem)

    grid = xr.Dataset()
    for product, da in aligned.items():
        name = f"P_{product}"
        grid[name] = da
        grid[f"{name}_sq"] = (da ** 2).astype(np.float32)
        grid[f"{name}_log"] = np.log1p(da.clip(min=0)).astype(np.float32)
        grid[f"{name}_7d"] = da.rolling(time=7, min_periods=7).mean().astype(np.float32)
        grid[f"{name}_30d"] = da.rolling(time=30, min_periods=30).mean().astype(np.float32)

    grid["Z"] = dem.astype(np.float32)
    for name in ["slope", "aspect_sin", "aspect_cos", "terrain_relief"]:
        grid[name] = terrain[name].astype(np.float32)
    # Keep lat/lon as indexed 1-D dimension coordinates. Do not create
    # data variables named "lat" or "lon": doing so overwrites the indexes
    # and makes grid.sel(lat=..., lon=...) fail with "no index found".
    angle = 2.0 * np.pi * grid["time"].dt.dayofyear.astype(np.float32) / np.float32(365.25)
    grid["DOY_sin"] = np.sin(angle).astype(np.float32)
    grid["DOY_cos"] = np.cos(angle).astype(np.float32)
    grid["DOY_sin2"] = np.sin(2.0 * angle).astype(np.float32)
    grid["DOY_cos2"] = np.cos(2.0 * angle).astype(np.float32)

    feature_cols = [
        "P_IMERG", "P_CHIRPS", "P_TAMSAT", "lat", "lon", "Z", "slope",
        "aspect_sin", "aspect_cos", "terrain_relief",
        *[f"P_{p}_{suffix}" for p in ["IMERG", "CHIRPS", "TAMSAT"]
          for suffix in ["sq", "log", "7d", "30d"]],
        "DOY_sin", "DOY_cos", "DOY_sin2", "DOY_cos2",
    ]
    # Keep spatial coordinates as coordinates (not data variables). Xarray
    # will still preserve them in NetCDF and expose them when converting to a
    # DataFrame. Select only actual predictor variables here.
    grid = grid[[name for name in feature_cols if name not in {"lat", "lon"}]]
    grid.attrs.update({
        "description": "Aligned CHIRPS, TAMSAT and IMERG predictors for gauge-targeted merging",
        "reference_grid": "IMERG; CHIRPS and TAMSAT regridded by nearest neighbour",
        "target": "KMD/TAHMO gauge OBS in station_features.csv",
        "predictor_columns": ", ".join(feature_cols),
    })

    # Sample each product at the nearest grid cell for each gauge coordinate.
    # Sampling uses the same IMERG reference grid as the gridded output.
    station_rows = []
    static_names = ["Z", "slope", "aspect_sin", "aspect_cos", "terrain_relief"]
    for row in gauges.itertuples(index=False):
        point = {"lat": float(row.latitude), "lon": float(row.longitude)}
        sampled = grid.sel(lat=point["lat"], lon=point["lon"], method="nearest")
        record = {
            "date": pd.Timestamp(row.date), "station": str(row.station),
            "latitude": point["lat"], "longitude": point["lon"], "OBS": float(row.OBS),
        }
        # Latitude and longitude are indexed coordinates, not data variables.
        record["lat"] = float(sampled["lat"].values)
        record["lon"] = float(sampled["lon"].values)
        for name in feature_cols:
            if name in {"lat", "lon"}:
                continue
            val = (
                sampled[name].sel(time=record["date"]).values
                if "time" in sampled[name].dims
                else sampled[name].values
            )
            record[name] = float(np.asarray(val)) if np.asarray(val).size == 1 else np.nan
        station_rows.append(record)
    station_df = pd.DataFrame(station_rows)
    # Require all model predictors and valid gauge targets; rolling warm-up rows
    # without complete antecedent windows are excluded consistently.
    finite_cols = ["OBS", *feature_cols]
    station_df = station_df.replace([np.inf, -np.inf], np.nan).dropna(subset=finite_cols)
    station_df = station_df[(station_df["OBS"] >= 0) & (station_df["P_IMERG"] >= 0)
                            & (station_df["P_CHIRPS"] >= 0) & (station_df["P_TAMSAT"] >= 0)]
    station_df = station_df.sort_values(["date", "station"]).reset_index(drop=True)
    if station_df.empty:
        raise ValueError("No complete station rows remain after sampling all three products and features.")

    station_csv = output_dir / "station_features.csv"
    grid_nc = output_dir / "gridded_features.nc"
    matches_csv = output_dir / "station_product_matches.csv"
    report_path = output_dir / "preparation_report.json"
    station_df.to_csv(station_csv, index=False, float_format="%.6f")
    grid.to_netcdf(grid_nc, encoding={
        name: {"zlib": True, "complevel": 4, "dtype": "float32"}
        for name in grid.data_vars
    })
    station_df[["station", "latitude", "longitude"]].drop_duplicates().to_csv(matches_csv, index=False)
    report = {
        "station_rows": int(len(station_df)),
        "station_count": int(station_df["station"].nunique()),
        "station_date_min": str(station_df["date"].min().date()),
        "station_date_max": str(station_df["date"].max().date()),
        "grid_dims": {k: int(v) for k, v in grid.sizes.items()},
        "grid_date_min": str(pd.Timestamp(grid.time.values.min()).date()),
        "grid_date_max": str(pd.Timestamp(grid.time.values.max()).date()),
        "products": ["IMERG", "CHIRPS", "TAMSAT"],
        "target": "OBS from configured station_csv (KMD and TAHMO records should be combined there)",
        "feature_cols": feature_cols,
        "missing_fraction": {c: float(station_df[c].isna().mean()) for c in ["OBS", *feature_cols]},
        "outputs": {"station_features": str(station_csv), "gridded_features": str(grid_nc),
                    "station_matches": str(matches_csv)},
    }
    report_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    LOG.info("Saved multi-product station table: %s", station_csv.resolve())
    LOG.info("Saved aligned gridded predictors: %s", grid_nc.resolve())
    LOG.info("Saved preparation report: %s", report_path.resolve())
    LOG.info("Predictor columns: %s", feature_cols)


# =============================================================================
# MAIN
# =============================================================================
def prepare(config: dict) -> None:
    return prepare_multi_product(config)
    output_dir = Path(config["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)

    gauges = standardize_station_observations(
        config["station_csv"],
        precip_col=config.get("station_precip_col"),
        station_col=config.get("station_name_col"),
        lat_col=config.get("latitude_col"),
        lon_col=config.get("longitude_col"),
    )
    imerg = standardize_imerg_csv(
        config["imerg_csv"],
        precip_col=config.get("imerg_precip_col"),
    )
    metadata = load_station_metadata(
        config["metadata_csv"],
        station_col=config.get("station_name_col"),
        lat_col=config.get("latitude_col"),
        lon_col=config.get("longitude_col"),
        elevation_col=config.get("elevation_col"),
    )

    # Keep only stations that have both metadata and gauge observations.
    known = set(metadata["station"])
    no_meta = sorted(set(gauges["station"]) - known)
    if no_meta:
        LOG.warning("%d gauge station IDs have no metadata elevation; these records will be excluded.", len(no_meta))
    gauges = gauges[gauges["station"].isin(known)].copy()
    if gauges.empty:
        raise ValueError("No gauge stations remain after matching station IDs to metadata.")

    matches = match_stations_to_imerg(
        gauges, imerg, metadata, max_distance_km=float(config["max_distance_km"])
    )
    station_features = build_station_features(
        gauges, imerg, metadata, matches,
        dem_nc=config["dem_nc"], dem_var=config.get("dem_nc_var", "z_bedrock"),
    )

    # Standardize station feature names to match the gridded predictors.
    # build_station_features creates lat/lon aliases while retaining the source
    # latitude/longitude columns for validation; drop the source-name duplicates
    # from the final model-ready table. Elevation is already represented by Z.
    station_features = station_features.drop(
        columns=["latitude", "longitude", "elevation"], errors="ignore"
    )
    station_features = station_features.loc[
        :, ~station_features.columns.duplicated(keep="last")
    ].copy()

    if station_features.empty:
        raise ValueError(
            "No station rows remain after feature engineering. Check rainfall columns, "
            "station/grid date overlap, and 30-day rolling-window coverage."
        )

    grid_features = build_gridded_features(
        imerg_nc=config["imerg_nc"],
        imerg_var=config.get("imerg_nc_var", "precipitation"),
        dem_nc=config["dem_nc"],
        dem_var=config.get("dem_nc_var", "z_bedrock"),
        output_start=config.get("output_start"),
        output_end=config.get("output_end"),
    )

    # Save model-ready station table.
    station_csv = output_dir / "station_features.csv"
    station_features.to_csv(station_csv, index=False, float_format="%.6f")

    # Save gridded predictors in NetCDF, preserving dimensions/coordinates.
    grid_nc = output_dir / "gridded_features.nc"
    encoding = {
        name: {"zlib": True, "complevel": 4, "dtype": "float32"}
        for name in grid_features.data_vars
    }
    grid_features.to_netcdf(grid_nc, encoding=encoding)

    matches_csv = output_dir / "station_imerg_matches.csv"
    matches.to_csv(matches_csv, index=False)

    report = {
        "station_rows": int(len(station_features)),
        "station_count": int(station_features["station"].nunique()),
        "station_date_min": str(station_features["date"].min().date()),
        "station_date_max": str(station_features["date"].max().date()),
        "grid_dims": {k: int(v) for k, v in grid_features.sizes.items()},
        "grid_date_min": str(pd.Timestamp(grid_features.time.values.min()).date()),
        "grid_date_max": str(pd.Timestamp(grid_features.time.values.max()).date()),
        "feature_cols": FEATURE_COLS,
        "max_station_grid_distance_km": float(matches["distance_km"].max()),
        "median_station_grid_distance_km": float(matches["distance_km"].median()),
        "station_missing_fraction": {
            col: float(station_features[col].isna().mean())
            for col in ["OBS", *FEATURE_COLS]
        },
        "outputs": {
            "station_features": str(station_csv),
            "gridded_features": str(grid_nc),
            "station_matches": str(matches_csv),
        },
    }
    report_path = output_dir / "preparation_report.json"
    report_path.write_text(json.dumps(report, indent=2), encoding="utf-8")

    LOG.info("Saved station features: %s", station_csv.resolve())
    LOG.info("Saved gridded features: %s", grid_nc.resolve())
    LOG.info("Saved station matches: %s", matches_csv.resolve())
    LOG.info("Saved preparation report: %s", report_path.resolve())
    LOG.info("RF feature columns: %s", FEATURE_COLS)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Prepare aligned CHIRPS, TAMSAT and IMERG features for gauge-targeted merging."
    )
    parser.add_argument(
        "--config-json",
        default=None,
        help="Optional JSON file overriding DEFAULT_CONFIG values.",
    )
    parser.add_argument("--output-dir", default=None)
    parser.add_argument("--max-distance-km", type=float, default=None)
    parser.add_argument("--output-start", default=None)
    parser.add_argument("--output-end", default=None)
    return parser.parse_args()


if __name__ == "__main__":
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
    )
    args = parse_args()
    config = DEFAULT_CONFIG.copy()

    if args.config_json:
        with open(args.config_json, "r", encoding="utf-8") as f:
            config.update(json.load(f))
    if args.output_dir:
        config["output_dir"] = args.output_dir
    if args.max_distance_km is not None:
        config["max_distance_km"] = args.max_distance_km
    if args.output_start:
        config["output_start"] = args.output_start
    if args.output_end:
        config["output_end"] = args.output_end

    prepare(config)
