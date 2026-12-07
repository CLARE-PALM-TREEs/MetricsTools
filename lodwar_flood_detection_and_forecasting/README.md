
*Remote sensing and machine learning for flood mapping and early warning in Lodwar Town, Turkwel Basin, Kenya*

## Author
**Haileyesus Belay Lakew**
Centre for Water Research, Institute of Water, Environment, and Climate Research, Addis Ababa University,  and International Water Management Institute (IWMI), Addis Ababa, Ethiopia 
Co-authors: Meron Teferi Taye, O. Lino, E. Dyer

## Introduction

### What is this metric/tool useful for?
This tool maps flood-inundated areas in Lodwar Town and supports flood forecasting in a data-sparse dryland river basin. It combines satellite-derived water indices (NDWI) with satellite rainfall data and machine learning.

### Which extreme(s) is it related to?
Heavy rainfall, flash floods, and riverine and pluvial flooding along the Turkwel River. It is not a drought or temperature-extremes tool.

### Is there a relevant publication for the metric?
Lakew, H. B., Taye, M. T., Lino, O., & Dyer, E. (2025). Remote sensing and machine learning integration to detect and forecast floods in Lodwar Town, Turkwel Basin, Kenya. *Frontiers in Water, 7*, 1683545.
https://doi.org/10.3389/frwa.2025.1683545

## Metric Overview
1. **Flood detection:** Sentinel-2 NDWI compares wet (80th percentile) and dry (20th percentile) conditions. Pixels where the difference exceeds 0.2 are classified as flooded.
2. **Flood forecasting:** A Decision Tree Regressor predicts daily NDWI from CHIRPS rainfall, lagged rainfall, and meteorological variables.

## What does the metric/tool do?
1. Loads Sentinel-2 imagery (2016–2023) for Lodwar Town and filters cloudy scenes.
2. Computes NDWI = (Green − NIR) / (Green + NIR).
3. Maps flood-inundated areas from the wet-minus-dry NDWI difference.
4. Converts flooded pixels to polygons and exports a shapefile.
5. Prepares rainfall, lagged rainfall, and meteorological inputs.
6. Trains a Decision Tree Regressor to predict daily NDWI as a flood indicator.

## How has the metric/tool been used?
It was applied in Lodwar Town, Turkwel Basin, Kenya, to improve flood detection and early-warning capability (Lakew et al., 2025).

## How to use the code responsibly
- Validate satellite rainfall against local gauges where possible.
- Interpret NDWI flood maps alongside rainfall, terrain, drainage, and local flood reports.
- Cloud cover, 10 m pixel size, and urban surfaces can cause omission or false detection.
- Treat the 0.2 threshold as adjustable and test it for your area.
- Use the forecast as decision support, not as a standalone warning system.

## Step-by-Step Method

### Programming language
- Google Earth Engine (JavaScript): NDWI, flood mapping, shapefile export.
- Python: rainfall preparation and machine-learning forecasting.

### System requirements
A standard laptop with internet access. No GPU is needed. A Google Earth Engine account and Python 3.9+ are required.

### Setup and run
1. Open the Google Earth Engine Code Editor.
2. Paste and run `code/Lodwar_Flood_Mapping_GEE.js`.
3. Start the export task in the **Tasks** tab.
4. Download the exported files from Google Drive and zip the shapefile parts.
5. Install Python packages: `pip install numpy pandas scikit-learn matplotlib geopandas`

## Input Data Requirements
| Data | Format |
|---|---|
| Sentinel-2 imagery | Google Earth Engine collection |
| Daily NDWI | CSV, date + NDWI |
| CHIRPS rainfall | CSV or Earth Engine, mm/day |
| Meteorological data | CSV |
| Lodwar Town extent | Earth Engine geometry or shapefile |

## Data Preprocessing Requirements
- Remove duplicate dates and check date order.
- Flag or fill missing values; do not treat gaps as zero rainfall.
- Remove negative or unrealistic values.
- Align rainfall and NDWI dates before building lag variables.

## Metric Outputs
- Flood-extent polygons (shapefile ZIP)
- Flood-extent map
- Daily NDWI time series
- Forecast outputs and model-performance statistics

## Example Outputs

**Output:** Flood-extent map, Lodwar Town, Turkwel Basin, Kenya.

![Flood Extent Map of Lodwar Town](https://github.com/user-attachments/assets/934fcf88-b53c-4224-b58a-6ebe35eba8f7)

*Figure 1. Flood-inundated areas (red/purple) from Sentinel-2 NDWI analysis, overlaid on satellite imagery. Basemap imagery: Google/Airbus/CNES.*

Files: `data/Lodwar_Flood_Extent.zip` and `code/Lodwar_Flood_Mapping_GEE.js`

## Acknowledgements
This work was conducted at the International Water Management Institute (IWMI). The authors acknowledge the Sentinel-2, Aqua MODIS, and CHIRPS data providers.

## References
- Lakew, H. B., Taye, M. T., Lino, O., & Dyer, E. (2025). *Frontiers in Water, 7*, 1683545. https://doi.org/10.3389/frwa.2025.1683545
- Funk, C., et al. (2015). The climate hazards infrared precipitation with stations (CHIRPS). *Scientific Data, 2*, 150066.
- McFeeters, S. K. (1996). The use of the Normalized Difference Water Index (NDWI) in the delineation of open water features. *International Journal of Remote Sensing, 17*(7), 1425–1432.
