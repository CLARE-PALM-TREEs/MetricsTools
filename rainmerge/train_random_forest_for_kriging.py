"""
Train a global Random Forest rainfall model for the RF–Kriging workflow.

Training period: 2018-01-01 through 2022-12-31 (inclusive).
The final model is saved separately from metadata so it can be loaded directly
by the revised RF–Kriging script.

Expected station_df columns:
    date or time, OBS, P_IMERG, Z, P_IMERG_sq, P_IMERG_7d,
    P_IMERG_30d, P_IMERG_log

Important:
- Create rolling/lagged features causally (using current/past data only).
- Do not use 2023–2024 observations to select hyperparameters or features.
- The temporal validation below uses 2022 as a holdout for diagnostics, then
  refits the final model on all 2018–2022 records.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score


# =============================================================================
# CONFIGURATION
# =============================================================================
FEATURE_COLS = [
    "P_IMERG",
    "Z",
    "P_IMERG_sq",
    "P_IMERG_7d",
    "P_IMERG_30d",
    "P_IMERG_log",
]

TARGET_COL = "OBS"
DATE_CANDIDATES = ("time", "date", "datetime", "date/time")

TRAIN_START = "2018-01-01"
TRAIN_END_EXCLUSIVE = "2023-01-01"

# Hold out the final year of the training period for a temporal diagnostic.
# Set to None to skip this diagnostic (final model will still fit all training data).
VALIDATION_START = "2022-01-01"
VALIDATION_END_EXCLUSIVE = "2023-01-01"

MODEL_PATH = Path("random_forest_model_2018-2022.joblib")
METADATA_PATH = Path("random_forest_model_2018-2022_metadata.json")

RF_PARAMS = {
    "n_estimators": 300,
    "min_samples_leaf": 3,
    "min_samples_split": 2,
    "max_depth": 6,
    "max_features": 0.5130784635120442,
    "bootstrap": True,
    "random_state": 42,
    "n_jobs": -1,
}

LOG_PATH = Path("train_random_forest.log")


# =============================================================================
# LOGGING
# =============================================================================
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s | %(levelname)s | %(message)s",
    handlers=[logging.StreamHandler(), logging.FileHandler(LOG_PATH, mode="w")],
)
logger = logging.getLogger(__name__)


def standardize_time_column(
    df: pd.DataFrame,
    candidates: tuple[str, ...] = DATE_CANDIDATES,
) -> pd.DataFrame:
    """Return a copy with a standardized datetime column named 'time'."""
    out = df.copy()

    if "time" in out.columns:
        source_col = "time"
    else:
        source_col = next((c for c in candidates if c in out.columns), None)

    if source_col is None:
        raise ValueError(
            f"No date/time column found. Expected one of: {list(candidates)}"
        )

    out["time"] = pd.to_datetime(out[source_col], errors="coerce")
    bad_dates = int(out["time"].isna().sum())
    if bad_dates:
        logger.warning("Dropping %d rows with invalid/missing dates.", bad_dates)
        out = out.loc[out["time"].notna()].copy()

    return out


def clean_training_data(
    station_df: pd.DataFrame,
    feature_cols: list[str] = FEATURE_COLS,
    target_col: str = TARGET_COL,
    train_start: str = TRAIN_START,
    train_end_exclusive: str = TRAIN_END_EXCLUSIVE,
) -> pd.DataFrame:
    """Standardize, filter the date range, coerce numerics, and remove invalid rows."""
    required = set(feature_cols + [target_col])
    missing = sorted(required - set(station_df.columns))
    if missing:
        raise ValueError(f"station_df is missing required columns: {missing}")

    df = standardize_time_column(station_df)

    # Inclusive start, exclusive end prevents ambiguity at midnight on 1 Jan 2023.
    start = pd.Timestamp(train_start)
    end = pd.Timestamp(train_end_exclusive)
    df = df.loc[(df["time"] >= start) & (df["time"] < end)].copy()

    if df.empty:
        raise ValueError(
            f"No station records found in [{train_start}, {train_end_exclusive})."
        )

    for col in feature_cols + [target_col]:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    numeric = df[feature_cols + [target_col]].to_numpy(dtype=float)
    finite_rows = np.isfinite(numeric).all(axis=1)
    removed = int((~finite_rows).sum())
    if removed:
        logger.warning("Dropping %d rows with missing/non-finite predictors or target.", removed)
    df = df.loc[finite_rows].copy()

    # Negative gauge precipitation is generally invalid. Keep zero rainfall.
    negative_target = df[target_col] < 0
    if negative_target.any():
        logger.warning(
            "Dropping %d rows with negative %s values.",
            int(negative_target.sum()), target_col,
        )
        df = df.loc[~negative_target].copy()

    if df.empty:
        raise ValueError("No valid training rows remain after cleaning.")

    # Stable chronological order for reproducibility and easier auditing.
    sort_cols = ["time"]
    if "station" in df.columns:
        sort_cols.append("station")
    elif "STATION" in df.columns:
        sort_cols.append("STATION")
    df = df.sort_values(sort_cols).reset_index(drop=True)

    return df


def calculate_metrics(y_true, y_pred) -> dict[str, float]:
    """Compute common continuous rainfall metrics on finite pairs."""
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)
    valid = np.isfinite(y_true) & np.isfinite(y_pred)
    y_true = y_true[valid]
    y_pred = y_pred[valid]

    if y_true.size == 0:
        return {
            "n": 0,
            "bias": np.nan,
            "mae": np.nan,
            "rmse": np.nan,
            "r2": np.nan,
            "pearson_r": np.nan,
        }

    error = y_pred - y_true
    if y_true.size >= 2 and np.std(y_true) > 0 and np.std(y_pred) > 0:
        pearson_r = float(np.corrcoef(y_true, y_pred)[0, 1])
    else:
        pearson_r = np.nan

    return {
        "n": int(y_true.size),
        "bias": float(np.mean(error)),
        "mae": float(mean_absolute_error(y_true, y_pred)),
        "rmse": float(np.sqrt(mean_squared_error(y_true, y_pred))),
        "r2": float(r2_score(y_true, y_pred)) if y_true.size >= 2 else np.nan,
        "pearson_r": pearson_r,
    }


def temporal_validation(
    df: pd.DataFrame,
    feature_cols: list[str] = FEATURE_COLS,
    target_col: str = TARGET_COL,
    validation_start: str = VALIDATION_START,
    validation_end_exclusive: str = VALIDATION_END_EXCLUSIVE,
    rf_params: dict = RF_PARAMS,
) -> dict | None:
    """
    Fit on earlier training years and evaluate on the held-out validation year.
    This is a diagnostic only; the final model is refitted on all 2018–2022 data.
    """
    if validation_start is None:
        logger.info("Temporal validation disabled.")
        return None

    val_start = pd.Timestamp(validation_start)
    val_end = pd.Timestamp(validation_end_exclusive)

    fit_df = df.loc[df["time"] < val_start].copy()
    val_df = df.loc[(df["time"] >= val_start) & (df["time"] < val_end)].copy()

    if fit_df.empty or val_df.empty:
        logger.warning(
            "Skipping temporal validation: fit rows=%d, validation rows=%d.",
            len(fit_df), len(val_df),
        )
        return None

    model = RandomForestRegressor(**rf_params)
    model.fit(
        fit_df[feature_cols].to_numpy(dtype=np.float32),
        fit_df[target_col].to_numpy(dtype=np.float32),
    )
    pred = model.predict(val_df[feature_cols].to_numpy(dtype=np.float32))
    metrics = calculate_metrics(val_df[target_col].to_numpy(), pred)

    logger.info(
        "Temporal validation (%s to %s): %s",
        validation_start,
        (val_end - pd.Timedelta(days=1)).date(),
        metrics,
    )
    return {
        "validation_start": validation_start,
        "validation_end_exclusive": validation_end_exclusive,
        "n_fit": int(len(fit_df)),
        "n_validation": int(len(val_df)),
        "metrics": metrics,
    }


def train_and_save_rf(
    station_df: pd.DataFrame,
    feature_cols: list[str] = FEATURE_COLS,
    target_col: str = TARGET_COL,
    model_path: str | Path = MODEL_PATH,
    metadata_path: str | Path = METADATA_PATH,
    rf_params: dict = RF_PARAMS,
) -> RandomForestRegressor:
    """Clean data, optionally validate temporally, fit final RF, and save artifacts."""
    df = clean_training_data(
        station_df=station_df,
        feature_cols=feature_cols,
        target_col=target_col,
    )

    logger.info(
        "Final training data: %d rows, %d predictors, dates %s to %s.",
        len(df),
        len(feature_cols),
        df["time"].min().date(),
        df["time"].max().date(),
    )
    if "station" in df.columns:
        logger.info("Unique stations: %d", df["station"].nunique())
    elif "STATION" in df.columns:
        logger.info("Unique stations: %d", df["STATION"].nunique())

    val_results = temporal_validation(
        df=df,
        feature_cols=feature_cols,
        target_col=target_col,
        rf_params=rf_params,
    )

    X = df[feature_cols].to_numpy(dtype=np.float32)
    y = df[target_col].to_numpy(dtype=np.float32)

    final_model = RandomForestRegressor(**rf_params)
    final_model.fit(X, y)

    model_path = Path(model_path)
    metadata_path = Path(metadata_path)
    model_path.parent.mkdir(parents=True, exist_ok=True)
    metadata_path.parent.mkdir(parents=True, exist_ok=True)

    # Save the estimator directly so the RF–Kriging script can load it as rf_model.
    joblib.dump(final_model, model_path, compress=3)

    metadata = {
        "model_type": "RandomForestRegressor",
        "target": target_col,
        "feature_cols": feature_cols,
        "training_start": TRAIN_START,
        "training_end_inclusive": (
            pd.Timestamp(TRAIN_END_EXCLUSIVE) - pd.Timedelta(days=1)
        ).strftime("%Y-%m-%d"),
        "n_training_rows": int(len(df)),
        "n_stations": int(
            df["station"].nunique() if "station" in df.columns
            else df["STATION"].nunique() if "STATION" in df.columns
            else 0
        ),
        "rf_params": rf_params,
        "temporal_validation": val_results,
        "sklearn_model_feature_names": list(getattr(final_model, "feature_names_in_", [])),
    }
    with metadata_path.open("w", encoding="utf-8") as f:
        json.dump(metadata, f, indent=2, allow_nan=True)

    # Report impurity-based feature importance as a diagnostic, not as proof of
    # causal/independent feature contribution.
    importance = pd.Series(
        final_model.feature_importances_, index=feature_cols
    ).sort_values(ascending=False)
    logger.info("Feature importances:\n%s", importance.to_string())
    logger.info("Saved model: %s", model_path.resolve())
    logger.info("Saved metadata: %s", metadata_path.resolve())

    return final_model


# =============================================================================
# USAGE
# =============================================================================
# station_df must already be loaded in your environment.
#
# rf_model = train_and_save_rf(
#     station_df=station_df,
#     feature_cols=FEATURE_COLS,
#     model_path="random_forest_model_2018-2022.joblib",
#     metadata_path="random_forest_model_2018-2022_metadata.json",
# )
#
# The revised RF–Kriging script can then use this rf_model and FEATURE_COLS:
# rf_model = joblib.load("random_forest_model_2018-2022.joblib")
# feature_cols = json.load(
#     open("random_forest_model_2018-2022_metadata.json", encoding="utf-8")
# )["feature_cols"]
