#!/usr/bin/env python3
"""
SHAP analysis for the Optuna-tuned multi-product Random Forest.

Compatible with outputs from optuna_rf_feature_engineering_multi_product.py:
    optuna_rf_outputs/best_rf_model.joblib
    optuna_rf_outputs/best_configuration.json
and the input station_features.csv produced by the multi-product preparation
script.

The Optuna model predicts OBS (gauge rainfall), not a separate P_MERGED field.
This script explains the fitted RF merging/bias-correction model's predictions
and groups SHAP contributions by satellite product, including selected
engineered features (e.g. P_IMERG_sq, P_IMERG_log, P_IMERG_7d).

For Turkana/Kitui analysis, the input must either contain a county/region column
or a station-to-county lookup CSV must be supplied.
"""

from __future__ import annotations

import argparse
import json
import re
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shap
import joblib


SEASONS = {
    "MAM": [3, 4, 5],
    "JJAS": [6, 7, 8, 9],
    "OND": [10, 11, 12],
}
CASE_STUDIES = ["Turkana", "Kitui"]
PRODUCTS = ["IMERG", "CHIRPS", "TAMSAT"]


def parse_args():
    parser = argparse.ArgumentParser(
        description="Explain the Optuna-tuned multi-product RF with SHAP."
    )
    parser.add_argument("--input", default="station_features.csv",
                        help="Prepared station_features.csv used by Optuna.")
    parser.add_argument("--model", default="optuna_rf_outputs/best_rf_model.joblib",
                        help="Optuna output best_rf_model.joblib.")
    parser.add_argument("--configuration",
                        default="optuna_rf_outputs/best_configuration.json",
                        help="Optuna output best_configuration.json (optional).")
    parser.add_argument("--output-dir", default="optuna_shap_outputs")
    parser.add_argument("--date-column", default="date")
    parser.add_argument("--region-column", default="county",
                        help="County/region column if present in input/lookup.")
    parser.add_argument("--station-column", default="station")
    parser.add_argument("--lookup", default=None,
                        help="Optional CSV with station and county columns.")
    parser.add_argument("--min-rows", type=int, default=30,
                        help="Minimum usable rows per county-season.")
    parser.add_argument("--max-shap-rows", type=int, default=5000,
                        help="Maximum rows sampled per county-season for SHAP.")
    parser.add_argument("--include-training-period", action="store_true",
                        help="Also explain rows before the model's training cutoff. "
                             "By default, SHAP is computed on rows at/after the "
                             "training cutoff when a cutoff is present.")
    return parser.parse_args()


def find_column(df, candidates, required=False):
    lookup = {str(c).strip().lower(): c for c in df.columns}
    for candidate in candidates:
        if candidate.lower() in lookup:
            return lookup[candidate.lower()]
    if required:
        raise KeyError(
            f"Could not find any of {candidates}. Available columns: {list(df.columns)}"
        )
    return None


def normalize_name(value):
    return re.sub(r"[^a-z0-9]+", "", str(value).strip().lower())


def standardize_input(path, date_column, station_column):
    df = pd.read_csv(path)

    date_actual = find_column(
        df, [date_column, "date", "DATE", "time", "datetime", "date_time", "timestamp"],
        required=True,
    )
    if date_actual != "date":
        df = df.rename(columns={date_actual: "date"})
    df["date"] = pd.to_datetime(df["date"], errors="coerce")

    target_actual = find_column(df, ["OBS", "target", "rainfall", "precipitation"], True)
    if target_actual != "OBS":
        df = df.rename(columns={target_actual: "OBS"})

    aliases = {
        "P_IMERG": ["P_IMERG", "IMERG", "imerg_precip", "PIMERG"],
        "P_CHIRPS": ["P_CHIRPS", "CHIRPS", "chirps_precip", "PCHIRPS"],
        "P_TAMSAT": ["P_TAMSAT", "TAMSAT", "tamsat_precip", "PTAMSAT"],
    }
    rename = {}
    for standard, candidates in aliases.items():
        actual = find_column(df, candidates, True)
        if actual != standard:
            rename[actual] = standard
    df = df.rename(columns=rename)

    station_actual = find_column(
        df, [station_column, "station", "STATION", "Stations", "station_name", "station_id"]
    )
    if station_actual and station_actual != "station":
        df = df.rename(columns={station_actual: "station"})

    # Standardize common metadata/terrain aliases used by the Optuna script.
    alias_groups = {
        "lon": ["lon", "longitude"],
        "lat": ["lat", "latitude"],
        "Z": ["Z", "elevation", "elev", "altitude"],
        "slope": ["slope", "terrain_slope"],
        "aspect_sin": ["aspect_sin"],
        "aspect_cos": ["aspect_cos"],
        "terrain_relief": ["terrain_relief", "relief"],
    }
    for standard, candidates in alias_groups.items():
        if standard not in df:
            actual = find_column(df, candidates)
            if actual is not None:
                df = df.rename(columns={actual: standard})

    for col in ["OBS", "P_IMERG", "P_CHIRPS", "P_TAMSAT"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    df = df.replace([np.inf, -np.inf], np.nan)
    df = df.dropna(subset=["date", "OBS"])
    df = df[df["OBS"] >= 0].copy()
    # Keep rows with some predictor data; imputation uses medians saved with model.
    df = df.loc[df[["P_IMERG", "P_CHIRPS", "P_TAMSAT"]].notna().any(axis=1)].copy()

    sort_cols = (["station"] if "station" in df.columns else []) + ["date"]
    df = df.sort_values(sort_cols).reset_index(drop=True)
    return df


def ensure_engineered_features(df):
    """Reproduce feature engineering used by the Optuna script."""
    df = df.copy()

    for product in PRODUCTS:
        base = f"P_{product}"
        if f"{base}_sq" not in df:
            df[f"{base}_sq"] = df[base] ** 2
        if f"{base}_log" not in df:
            df[f"{base}_log"] = np.log1p(df[base].clip(lower=0))

        for window in (7, 30):
            name = f"{base}_{window}d"
            if name not in df:
                if "station" in df:
                    df[name] = df.groupby("station", sort=False)[base].transform(
                        lambda s, w=window: s.rolling(w, min_periods=w).mean()
                    )
                else:
                    df[name] = df[base].rolling(window, min_periods=window).mean()

    angle = 2 * np.pi * df["date"].dt.dayofyear / 365.25
    cyclical = {
        "DOY_sin": np.sin(angle),
        "DOY_cos": np.cos(angle),
        "DOY_sin2": np.sin(2 * angle),
        "DOY_cos2": np.cos(2 * angle),
    }
    for name, values in cyclical.items():
        if name not in df:
            df[name] = values

    # Convert any model candidate features to numeric where available.
    for col in df.columns:
        if col.startswith("P_") or col in {
            "lon", "lat", "Z", "slope", "aspect_sin", "aspect_cos",
            "terrain_relief", "DOY_sin", "DOY_cos", "DOY_sin2", "DOY_cos2",
        }:
            df[col] = pd.to_numeric(df[col], errors="coerce")

    return df.replace([np.inf, -np.inf], np.nan)


def add_county_labels(df, args):
    if args.region_column in df.columns:
        return df

    if not args.lookup:
        raise KeyError(
            f"No '{args.region_column}' column found. Supply --lookup with "
            f"columns '{args.station_column}' and '{args.region_column}'."
        )
    if "station" not in df.columns:
        raise KeyError("Input data has no station column to join to the lookup.")

    lookup = pd.read_csv(args.lookup)
    station_col = find_column(
        lookup, [args.station_column, "station", "Stations", "station_name"], True
    )
    county_col = find_column(
        lookup, [args.region_column, "county", "region", "case_study"], True
    )
    lookup = lookup.rename(columns={station_col: "station", county_col: args.region_column})
    lookup = lookup[["station", args.region_column]].drop_duplicates()
    return df.merge(lookup, on="station", how="left")


def load_model_bundle(model_path):
    bundle = joblib.load(model_path)
    if not isinstance(bundle, dict) or "model" not in bundle or "features" not in bundle:
        raise ValueError(
            "Expected Optuna joblib bundle containing 'model', 'features', "
            "and 'imputation_medians'."
        )
    model = bundle["model"]
    features = list(bundle["features"])
    medians = bundle.get("imputation_medians", {})
    cutoff = bundle.get("train_end_exclusive")
    return model, features, medians, cutoff


def group_feature(feature):
    """Map raw/engineered features to a satellite product or 'Other features'."""
    for product in PRODUCTS:
        if feature == f"P_{product}" or feature.startswith(f"P_{product}_"):
            return product
    return "Other features"


def explain_group(group, county, season, model, features, medians,
                  cutoff, args, outdir):
    group = group.sort_values(["date", "station"] if "station" in group else ["date"]).copy()

    if cutoff and not args.include_training_period:
        cutoff_ts = pd.Timestamp(cutoff)
        group = group[group["date"] >= cutoff_ts].copy()

    missing_features = [f for f in features if f not in group.columns]
    if missing_features:
        raise KeyError(
            f"Missing model features for {county} {season}: {missing_features}. "
            "Make sure the input is the same prepared dataset used by the Optuna script."
        )

    group = group.dropna(subset=["OBS"])
    group = group.loc[group[features].notna().any(axis=1)].copy()

    if len(group) < args.min_rows:
        warnings.warn(
            f"Skipping {county} {season}: {len(group)} usable rows after date "
            f"filter; minimum is {args.min_rows}. Use --include-training-period "
            "to include training-period rows if appropriate."
        )
        return None

    # Use exactly the features and imputation medians saved by Optuna.
    X = group[features].replace([np.inf, -np.inf], np.nan)
    median_series = pd.Series(medians, dtype=float).reindex(features)
    # The Optuna script stores 0 for all-missing medians; fill missing entries defensively.
    median_series = median_series.fillna(X.median()).fillna(0)
    X = X.fillna(median_series)

    if len(X) > args.max_shap_rows:
        X_explain = X.sample(args.max_shap_rows, random_state=42)
        explain_rows = group.loc[X_explain.index]
    else:
        X_explain = X
        explain_rows = group.loc[X_explain.index]

    # The Optuna artifact is a RandomForestRegressor, not a sklearn Pipeline.
    explainer = shap.TreeExplainer(model)
    raw_values = explainer.shap_values(X_explain, check_additivity=False)
    shap_values = np.asarray(raw_values)
    if shap_values.ndim == 3 and shap_values.shape[-1] == 1:
        shap_values = shap_values[..., 0]
    if shap_values.ndim != 2 or shap_values.shape[1] != len(features):
        raise ValueError(
            f"Unexpected SHAP array shape {shap_values.shape}; expected "
            f"(n_rows, {len(features)})."
        )

    # Feature-level results.
    feature_importance = pd.DataFrame({
        "county": county,
        "season": season,
        "feature": features,
        "feature_group": [group_feature(f) for f in features],
        "mean_abs_shap": np.abs(shap_values).mean(axis=0),
        "mean_shap": shap_values.mean(axis=0),
        "n_explained_rows": len(X_explain),
    }).sort_values("mean_abs_shap", ascending=False)

    stem = f"{county}_{season}".replace(" ", "_")
    feature_importance.to_csv(
        outdir / f"shap_feature_importance_{stem}.csv", index=False
    )

    shap_df = pd.DataFrame(shap_values, columns=features)
    shap_df.insert(0, "date", explain_rows["date"].to_numpy())
    if "station" in explain_rows:
        shap_df.insert(1, "station", explain_rows["station"].to_numpy())
    shap_df.to_csv(outdir / f"shap_values_{stem}.csv", index=False)

    # Group each row's SHAP values by source product first, then compute
    # mean absolute group contribution. This consolidates each product's
    # raw, squared, log-transformed and rolling features.
    grouped_values = {}
    for j, feature in enumerate(features):
        key = group_feature(feature)
        grouped_values.setdefault(key, np.zeros(len(shap_values), dtype=float))
        grouped_values[key] += shap_values[:, j]

    grouped_rows = []
    for key, row_contribution in grouped_values.items():
        grouped_rows.append({
            "county": county,
            "season": season,
            "product_group": key,
            "mean_abs_grouped_shap": float(np.mean(np.abs(row_contribution))),
            "mean_grouped_shap": float(np.mean(row_contribution)),
            "n_explained_rows": len(shap_values),
        })
    grouped_importance = pd.DataFrame(grouped_rows)
    denom = grouped_importance["mean_abs_grouped_shap"].sum()
    grouped_importance["relative_importance_percent"] = (
        100 * grouped_importance["mean_abs_grouped_shap"] / denom
        if denom > 0 else 0.0
    )
    grouped_importance = grouped_importance.sort_values(
        "mean_abs_grouped_shap", ascending=False
    )
    grouped_importance.to_csv(
        outdir / f"shap_product_importance_{stem}.csv", index=False
    )

    # Product-level bar plot (product group values include all selected transforms).
    plot_df = grouped_importance.sort_values("mean_abs_grouped_shap")
    fig, ax = plt.subplots(figsize=(7.2, 4.5))
    ax.barh(plot_df["product_group"], plot_df["mean_abs_grouped_shap"])
    ax.set_xlabel("Mean absolute grouped SHAP value (mm/day)")
    ax.set_title(f"{county} — {season}: product-level SHAP contribution")
    ax.grid(axis="x", linestyle="--", alpha=0.3)
    fig.tight_layout()
    fig.savefig(outdir / f"shap_product_bar_{stem}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Feature-level beeswarm, which shows sign and spread.
    plt.figure()
    shap.summary_plot(
        shap_values, X_explain, feature_names=features,
        show=False, max_display=min(25, len(features))
    )
    plt.title(f"{county} — {season}: feature-level SHAP summary")
    plt.tight_layout()
    plt.savefig(outdir / f"shap_summary_{stem}.png", dpi=300, bbox_inches="tight")
    plt.close("all")

    return grouped_importance, feature_importance


def main():
    args = parse_args()
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    df = standardize_input(args.input, args.date_column, args.station_column)
    df = ensure_engineered_features(df)
    df = add_county_labels(df, args)

    model, features, medians, cutoff = load_model_bundle(args.model)

    # Validate the saved model's feature order and model's n_features_in_.
    n_features = getattr(model, "n_features_in_", len(features))
    if n_features != len(features):
        raise ValueError(
            f"Model expects {n_features} features but bundle lists {len(features)}."
        )

    # Save a concise run manifest for reproducibility.
    manifest = {
        "input": str(Path(args.input).resolve()),
        "model": str(Path(args.model).resolve()),
        "features_from_optuna_bundle": features,
        "training_cutoff_exclusive": cutoff,
        "default_explanation_period": (
            f"date >= {cutoff}" if cutoff and not args.include_training_period
            else "all available dates"
        ),
        "counties": CASE_STUDIES,
        "seasons": SEASONS,
        "interpretation": (
            "SHAP explains the Optuna RF prediction of OBS (gauge rainfall). "
            "Product groups combine each product's raw and selected engineered features."
        ),
    }
    with open(outdir / "shap_run_manifest.json", "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)

    grouped_results = []
    feature_results = []

    for county in CASE_STUDIES:
        county_mask = df[args.region_column].map(normalize_name).eq(normalize_name(county))
        county_df = df.loc[county_mask].copy()

        if county_df.empty:
            warnings.warn(
                f"No rows found for {county} in '{args.region_column}'. "
                "Check spelling and station-to-county lookup."
            )
            continue

        for season, months in SEASONS.items():
            seasonal = county_df.loc[county_df["date"].dt.month.isin(months)].copy()
            result = explain_group(
                seasonal, county, season, model, features, medians,
                cutoff, args, outdir
            )
            if result is not None:
                grouped_results.append(result[0])
                feature_results.append(result[1])

    if not grouped_results:
        raise RuntimeError(
            "No county-season analyses completed. Check county labels, date "
            "coverage after the model cutoff, selected model features, and --min-rows."
        )

    all_grouped = pd.concat(grouped_results, ignore_index=True)
    all_features = pd.concat(feature_results, ignore_index=True)
    all_grouped.to_csv(outdir / "shap_product_importance_all_counties_seasons.csv", index=False)
    all_features.to_csv(outdir / "shap_feature_importance_all_counties_seasons.csv", index=False)

    products_only = all_grouped[all_grouped["product_group"].isin(PRODUCTS)].copy()
    if not products_only.empty:
        pivot = products_only.pivot_table(
            index=["county", "season"],
            columns="product_group",
            values="relative_importance_percent",
            aggfunc="mean",
        ).fillna(0)
        ax = pivot.plot(
            kind="bar", stacked=True, figsize=(10, 5.5), colormap="tab20"
        )
        ax.set_ylabel("Relative grouped mean |SHAP| (%)")
        ax.set_xlabel("County and season")
        ax.set_title("Satellite-product SHAP contributions by county and season")
        ax.legend(title="Satellite product", bbox_to_anchor=(1.02, 1), loc="upper left")
        ax.grid(axis="y", linestyle="--", alpha=0.3)
        plt.tight_layout()
        plt.savefig(
            outdir / "shap_product_comparison.png",
            dpi=300,
            bbox_inches="tight",
        )
        plt.close()

    print(f"\nSHAP analysis complete. Results saved to: {outdir.resolve()}")
    print("Primary comparison: shap_product_importance_all_counties_seasons.csv")
    print("Interpretation target: Optuna RF predictions of OBS (gauge rainfall).")


if __name__ == "__main__":
    main()

#--------------------------
# Running the Script
#--------------------------
    
# If your prepared data already contain a county column:

# python seasonal_shap_optuna_output.py --input station_features.csv --model optuna_rf_outputs/best_rf_model.joblib --output-dir optuna_shap_outputs

# If the data identify stations but do not have a county column, create station_county_lookup.csv with station and county columns, then run:

# python seasonal_shap_optuna_output.py \
#     --input ~/PhD_project/outputs/data/rfkrg_data/gridded_data_rf/station_features.csv \
#     --model /home/users/misianih/PhD_project/outputs/data/rfkrg_data/gridded_data_rf/optuna_rf_outputs/best_rf_model.joblib \
#     --lookup /home/users/misianih/PhD_project/outputs/data/rfkrg_data/station_county_lookup.csv \
#     --output-dir /home/users/misianih/PhD_project/outputs/data/rfkrg_data/gridded_data_rf/optuna_shap_outputs