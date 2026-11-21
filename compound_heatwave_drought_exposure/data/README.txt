Put the input data here (or set PALMTREES_DATA to another folder). Nothing in this folder is included in the package.

data/
  precip/              AgERA5_precipitation_1995.zip ... AgERA5_precipitation_2025.zip
  ref_evap_transp/     reference_evapotranspiration_1995.zip ... reference_evapotranspiration_2025.zip
  t2m_max/             AgERA5_T2m_24hMax_1995.zip ... AgERA5_T2m_24hMax_2025.zip
  shapefile/Mayo_Louti/    one polygon (GADM 4.1, level 2) of Mayo-Louti, as .shp/.shx/.dbf/.prj

Each zip holds one NetCDF per day downloaded from the Copernicus Climate Data Store
("Agrometeorological indicators from 1979 to present derived from reanalysis"), area-subset over the Cameroon-DRC box.
If your zip names or the shapefile location differ, see the header of scripts/prep_AgERA5_daily_CMR_DRC.sh
(ZIP_PATTERN, IN_DIR) or set SHP_NORTH_CAMEROON=/path/to/folder.
