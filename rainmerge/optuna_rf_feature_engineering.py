"""
Optuna feature selection and Random Forest tuning for rainfall correction.

Input CSV must contain date (or DATE/time), OBS, and P_IMERG.
Optional columns: station, lon, lat, Z/elevation.
TRAIN_END is exclusive: 2023-01-01 means fit/tune on records before 2023.
"""

import json
from pathlib import Path

import joblib
import numpy as np
import optuna
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_squared_error, mean_absolute_error, r2_score
from sklearn.model_selection import TimeSeriesSplit

# --------------------------- USER SETTINGS ---------------------------
INPUT_CSV = "~/PhD_project/outputs/data/rfkrg_data/gridded_data_rf/station_features.csv"
OUTPUT_DIR = "/home/users/misianih/PhD_project/outputs/data/rfkrg_data/gridded_data_rf/optuna_rf_outputs"
TRAIN_END = "2023-01-01"
N_TRIALS = 60
TIMEOUT_SECONDS = 1800
N_SPLITS = 5
RANDOM_STATE = 42
N_JOBS = -1

optuna.logging.set_verbosity(optuna.logging.WARNING)

# --------------------------- PREPARE DATA ---------------------------
def find_col(df, candidates, required=True):
    lookup = {str(c).strip().lower(): c for c in df.columns}
    for name in candidates:
        if name.lower() in lookup:
            return lookup[name.lower()]
    if required:
        raise ValueError(f"Missing one of {candidates}. Available: {list(df.columns)}")
    return None


def prepare_data(path):
    df = pd.read_csv(path)

    date_col = find_col(df, ["date", "DATE", "time", "datetime", "date_time", "timestamp"])
    df = df.rename(columns={date_col: "date"})
    df["date"] = pd.to_datetime(df["date"], errors="coerce")

    target_col = find_col(df, ["OBS", "target", "rainfall", "precipitation"])
    satellite_col = find_col(df, ["P_IMERG", "IMERG", "imerg_precip", "PIMERG"])
    df = df.rename(columns={target_col: "OBS", satellite_col: "P_IMERG"})

    station_col = find_col(df, ["station", "STATION", "Stations", "station_name", "station_id"], False)
    if station_col:
        df = df.rename(columns={station_col: "station"})

    for standard, aliases in {
        "lon": ["lon", "longitude"],
        "lat": ["lat", "latitude"],
        "Z": ["Z", "elevation", "elev", "altitude"],
    }.items():
        if standard not in df:
            alias = find_col(df, aliases, False)
            if alias:
                df = df.rename(columns={alias: standard})

    df["OBS"] = pd.to_numeric(df["OBS"], errors="coerce")
    df["P_IMERG"] = pd.to_numeric(df["P_IMERG"], errors="coerce")
    df = df.dropna(subset=["date", "OBS", "P_IMERG"])
    df = df[(df["OBS"] >= 0) & (df["P_IMERG"] >= 0)].copy()

    sort_cols = (["station"] if "station" in df else []) + ["date"]
    df = df.sort_values(sort_cols).reset_index(drop=True)

    # Engineer predictors if they do not already exist.
    if "P_IMERG_sq" not in df:
        df["P_IMERG_sq"] = df["P_IMERG"] ** 2
    if "P_IMERG_log" not in df:
        df["P_IMERG_log"] = np.log1p(df["P_IMERG"])

    group = df.groupby("station", sort=False)["P_IMERG"] if "station" in df else None
    if "P_IMERG_7d" not in df:
        if group is not None:
            df["P_IMERG_7d"] = group.transform(lambda s: s.rolling(7, min_periods=7).mean())
        else:
            df["P_IMERG_7d"] = df["P_IMERG"].rolling(7, min_periods=7).mean()
    if "P_IMERG_30d" not in df:
        if group is not None:
            df["P_IMERG_30d"] = group.transform(lambda s: s.rolling(30, min_periods=30).mean())
        else:
            df["P_IMERG_30d"] = df["P_IMERG"].rolling(30, min_periods=30).mean()

    angle = 2 * np.pi * (df["date"].dt.dayofyear - 1) / 365.25
    for name, values in {
        "DOY_sin": np.sin(angle),
        "DOY_cos": np.cos(angle),
        "DOY_sin2": np.sin(2 * angle),
        "DOY_cos2": np.cos(2 * angle),
    }.items():
        if name not in df:
            df[name] = values

    df = df.replace([np.inf, -np.inf], np.nan)
    return df


def temporal_splits(df, n_splits):
    """
    Expanding-window temporal CV.

    All stations on the same calendar date are kept in the same fold.
    Each validation period occurs after its training period.
    """
    dates = pd.to_datetime(df["date"], errors="coerce").dt.normalize()

    if dates.isna().any():
        raise ValueError(
            f"{dates.isna().sum()} rows have invalid dates. "
            "Clean the date column before cross-validation."
        )

    unique_dates = np.sort(dates.unique())

    if len(unique_dates) <= n_splits:
        raise ValueError(
            f"Only {len(unique_dates)} unique dates available for "
            f"{n_splits} folds. Reduce N_SPLITS or provide more data."
        )

    splitter = TimeSeriesSplit(n_splits=n_splits)
    splits = []

    for fold, (train_date_idx, val_date_idx) in enumerate(
        splitter.split(unique_dates), start=1
    ):
        train_dates = unique_dates[train_date_idx]
        val_dates = unique_dates[val_date_idx]

        train_idx = np.flatnonzero(
            dates.isin(train_dates).to_numpy()
        )
        val_idx = np.flatnonzero(
            dates.isin(val_dates).to_numpy()
        )

        if len(train_idx) == 0 or len(val_idx) == 0:
            raise ValueError(
                f"Fold {fold} is empty: "
                f"training rows={len(train_idx)}, "
                f"validation rows={len(val_idx)}. "
                "Check date parsing and the training-period filter."
            )

        # Confirm chronological separation.
        if dates.iloc[train_idx].max() >= dates.iloc[val_idx].min():
            raise ValueError(
                f"Fold {fold} has temporal leakage: "
                "training dates overlap validation dates."
            )

        splits.append((train_idx, val_idx))

        print(
            f"Fold {fold}: "
            f"train={len(train_idx):,} rows "
            f"({dates.iloc[train_idx].min().date()} to "
            f"{dates.iloc[train_idx].max().date()}), "
            f"validation={len(val_idx):,} rows "
            f"({dates.iloc[val_idx].min().date()} to "
            f"{dates.iloc[val_idx].max().date()})"
        )

    return splits

def main():
    outdir = Path(OUTPUT_DIR)
    outdir.mkdir(parents=True, exist_ok=True)

    df = prepare_data(INPUT_CSV)
    train_end = pd.Timestamp(TRAIN_END)
    train_df = df[df["date"] < train_end].copy()
    future_df = df[df["date"] >= train_end].copy()
    if train_df.empty:
        raise ValueError(f"No training rows before {TRAIN_END}.")

    # candidates = [
    #     "lon", "lat", "Z", "P_IMERG_sq", "P_IMERG_log",
    #     "P_IMERG_7d", "P_IMERG_30d",
    #     "DOY_sin", "DOY_cos", "DOY_sin2", "DOY_cos2",
    # ]
    # candidates = [c for c in candidates if c in train_df.columns]

    candidates = [
        # Spatial and terrain predictors
        "lon",
        "lat",
        "Z",
        "slope",
        "aspect_sin",
        "aspect_cos",
        "terrain_relief",
    
        # Rainfall transformations and antecedent conditions
        "P_IMERG_sq",
        "P_IMERG_log",
        "P_IMERG_7d",
        "P_IMERG_30d",
    
        # Seasonal predictors
        "DOY_sin",
        "DOY_cos",
        "DOY_sin2",
        "DOY_cos2",
    ]

    candidates = [c for c in candidates if c in train_df.columns]
    
    terrain_features = [
        "slope",
        "aspect_sin",
        "aspect_cos",
        "terrain_relief",
    ]
    
    missing_terrain = [
        c for c in terrain_features
        if c not in train_df.columns
    ]
    
    if missing_terrain:
        print(
            "WARNING: Terrain predictors missing from training data:",
            missing_terrain,
        )
    else:
        print("All terrain predictors are available.")
    
    splits = temporal_splits(train_df, N_SPLITS)

    def objective(trial):
        # P_IMERG is mandatory; Optuna selects the remaining feature subset.
        features = ["P_IMERG"]
        for feature in candidates:
            if trial.suggest_categorical(f"use_{feature}", [True, False]):
                features.append(feature)

        params = {
            "n_estimators": trial.suggest_int("n_estimators", 200, 700, step=100),
            "max_depth": trial.suggest_int("max_depth", 4, 30),
            "min_samples_split": trial.suggest_int("min_samples_split", 2, 25),
            "min_samples_leaf": trial.suggest_int("min_samples_leaf", 1, 12),
            "max_features": trial.suggest_float("max_features", 0.3, 1.0),
            "bootstrap": trial.suggest_categorical("bootstrap", [True, False]),
            "random_state": RANDOM_STATE,
            "n_jobs": N_JOBS,
        }

        scores = []
        for tr_idx, va_idx in splits:
            tr, va = train_df.iloc[tr_idx], train_df.iloc[va_idx]
            Xtr = tr[features].replace([np.inf, -np.inf], np.nan)
            Xva = va[features].replace([np.inf, -np.inf], np.nan)
            medians = Xtr.median().fillna(0)
            Xtr = Xtr.fillna(medians)
            Xva = Xva.fillna(medians)
            model = RandomForestRegressor(**params)
            model.fit(Xtr, tr["OBS"])
            pred = np.clip(model.predict(Xva), 0, None)
            scores.append(np.sqrt(mean_squared_error(va["OBS"], pred)))

        trial.set_user_attr("selected_features", features)
        trial.set_user_attr("fold_rmse", [float(v) for v in scores])
        return float(np.mean(scores))

    study = optuna.create_study(
        direction="minimize",
        sampler=optuna.samplers.TPESampler(seed=RANDOM_STATE),
        study_name="rainfall_rf_feature_selection",
    )
    study.optimize(objective, n_trials=N_TRIALS, timeout=TIMEOUT_SECONDS)

    best = study.best_trial
    features = best.user_attrs["selected_features"]
    p = best.params
    params = {
        key: p[key] for key in [
            "n_estimators", "max_depth", "min_samples_split",
            "min_samples_leaf", "max_features", "bootstrap"
        ]
    }
    params.update({"random_state": RANDOM_STATE, "n_jobs": N_JOBS})

    # Recreate out-of-fold predictions using the selected configuration.
    oof = []
    for fold, (tr_idx, va_idx) in enumerate(splits, start=1):
        tr, va = train_df.iloc[tr_idx], train_df.iloc[va_idx]
        Xtr = tr[features].replace([np.inf, -np.inf], np.nan)
        Xva = va[features].replace([np.inf, -np.inf], np.nan)
        medians = Xtr.median().fillna(0)
        model = RandomForestRegressor(**params)
        model.fit(Xtr.fillna(medians), tr["OBS"])
        pred = np.clip(model.predict(Xva.fillna(medians)), 0, None)
        part = va[["date", "OBS"]].copy()
        if "station" in va:
            part["station"] = va["station"].values
        part["fold"] = fold
        part["prediction"] = pred
        oof.append(part)

    oof_df = pd.concat(oof, ignore_index=True)
    oof_df.to_csv(outdir / "temporal_cv_predictions.csv", index=False)
    metrics = {
        "RMSE": float(np.sqrt(mean_squared_error(oof_df["OBS"], oof_df["prediction"]))),
        "MAE": float(mean_absolute_error(oof_df["OBS"], oof_df["prediction"])),
        "Bias_pred_minus_obs": float((oof_df["prediction"] - oof_df["OBS"]).mean()),
        "R2": float(r2_score(oof_df["OBS"], oof_df["prediction"])),
    }

    # Fit final model only on the pre-2023 training data.
    X = train_df[features].replace([np.inf, -np.inf], np.nan)
    medians = X.median().fillna(0)
    final_model = RandomForestRegressor(**params)
    final_model.fit(X.fillna(medians), train_df["OBS"])

    joblib.dump(
        {
            "model": final_model,
            "features": features,
            "imputation_medians": medians.to_dict(),
            "best_params": params,
            "train_end_exclusive": TRAIN_END,
        },
        outdir / "best_rf_model.joblib",
    )
    pd.DataFrame({
        "feature": features,
        "importance": final_model.feature_importances_,
    }).sort_values("importance", ascending=False).to_csv(
        outdir / "feature_importance.csv", index=False
    )
    study.trials_dataframe().to_csv(outdir / "optuna_trials.csv", index=False)

    with open(outdir / "best_configuration.json", "w", encoding="utf-8") as f:
        json.dump({
            "train_end_exclusive": TRAIN_END,
            "selected_features": features,
            "best_params": params,
            "best_temporal_cv_rmse": float(study.best_value),
            "pooled_temporal_cv_metrics": metrics,
            "n_trials_completed": len(study.trials),
            "future_rows_excluded_from_tuning": int(len(future_df)),
            "cv_method": "expanding-window TimeSeriesSplit over unique dates",
        }, f, indent=2)

    print("\n=== Optuna feature-selection results ===")
    print(f"Best temporal CV RMSE: {study.best_value:.4f} mm/day")
    print("Selected features:", features)
    print("Best RF parameters:", params)
    print("Pooled temporal CV metrics:", metrics)
    print(f"Rows at/after {TRAIN_END} excluded from tuning: {len(future_df):,}")
    print(f"Outputs saved to: {outdir.resolve()}")


if __name__ == "__main__":
    main()

