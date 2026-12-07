# Methodology: Flood Mapping in Lodwar Town

## Study area
Lodwar Town, Turkana County, Kenya, in the Turkwel Basin.
Extent (lon/lat): 35.55, 3.06, 35.64, 3.13.

## Data
- Sentinel-2 imagery (Earth Engine collection COPERNICUS/S2)
- Period: 2016-01-01 to 2023-12-31
- Cloud filter: CLOUDY_PIXEL_PERCENTAGE < 10

## Steps
1. Compute NDWI = (B3 - B8) / (B3 + B8) for each image.
2. Compute the 20th percentile (dry) and 80th percentile (wet) NDWI.
3. Subtract dry from wet to get the NDWI difference.
4. Classify pixels with difference > 0.2 as flooded.
5. Clip to the Lodwar Town extent.
6. Convert flooded pixels to polygons at 10 m scale.
7. Compute polygon area in hectares.
8. Export polygons as a shapefile.

## Limitations
- The map shows a relative wet-versus-dry difference, not a single flood event.
- The 0.2 threshold is adjustable.
- Cloud cover and mixed pixels can cause errors.

## Citation
Lakew, H. B., Taye, M. T., Lino, O., & Dyer, E. (2025). Frontiers in Water, 7, 1683545.
https://doi.org/10.3389/frwa.2025.1683545
