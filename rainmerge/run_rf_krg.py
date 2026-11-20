import revised_rf_kriging_merge as rfkrg
import pandas as pd
import xarray as xr
import joblib
import os

feature_nc = '/home/users/misianih/PhD_project/outputs/data/rfkrg_data/gridded_features.nc'
station = '/home/users/misianih/PhD_project/outputs/data/rfkrg_data/station_features.csv'
model = '/home/users/misianih/PhD_project/outputs/data/rfkrg_data/optuna_rf_outputs/best_rf_model.joblib'
output_dir = '/home/users/misianih/PhD_project/outputs/data/rfkrg_data/'
# feature_cols = ['P_IMERG', 'lat', 'lon', 'Z', 'P_IMERG_sq', 'P_IMERG_7d', 'P_IMERG_30d', 'P_IMERG_log', 'DOY_sin', 'DOY_cos', 'DOY_sin2', 'DOY_cos2']

feature_ds = xr.open_dataset(feature_nc)
station_df = pd.read_csv(station)
# rf_model = joblib.load(model)

# Load the RF Model and Feature Columns
model_bundle = joblib.load(model)

rf_model = model_bundle["model"]
feature_cols = model_bundle["features"]
imputation_medians = model_bundle["imputation_medians"]

print("RF model:", type(rf_model).__name__)
print("RF features:", feature_cols)
print("Training ended before:", model_bundle["train_end_exclusive"])

 # Standardize station feature column names
station_df = station_df.copy()

station_df = station_df.rename(columns={
        "date": "time",
        "DATE": "time",
        "datetime": "time",
        "latitude": "lat",
        "longitude": "lon",
        "elevation": "Z",
    })

# Remove duplicate column names, retaining the last occurrence
station_df = station_df.loc[
        :, ~station_df.columns.duplicated(keep="last")
    ].copy()

 # Standardize time values
station_df["time"] = pd.to_datetime(
        station_df["time"], errors="coerce"
    )

# Run the model and save the outputs

final_test_df = rfkrg.run_rf_kriging(
    feature_ds=feature_ds,
    station_df=station_df,
    rf_model=rf_model,
    feature_cols=feature_cols,
    output_csv="/home/users/misianih/PhD_project/outputs/data/rfkrg_data/rf_kriging_test_2023_2024_updated.csv",
    target_crs="EPSG:32737",  # confirm this CRS suits your domain
    test_start="2023-01-01",
    test_end="2024-12-31",
    min_kriging_stations=5,
    n_jobs=-1,
)

print('Converting dataframe to netcdf format')

ds_test = (final_test_df.set_index(["time", "lat", "lon"]).to_xarray());ds_test

print('...  Saving file to netcdf  ...')

ds_test.to_netcdf(os.path.join(output_dir,"rfkrg_merged_data_2023-2024.nc"), mode="w")

print(f"File saved to: {output_dir}rfkrg_merged_data_2023-2024.nc")