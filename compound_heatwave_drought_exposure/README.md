# Compound heatwave–drought exposure metrics (frequency, maximum duration, severity): Mayo-Louti, Guider, North Cameroon, dry season using AgERA5.

**PALM-TREEs project**

Giresse Kuete<sup>1\*</sup>, Ellen Dyer<sup>2</sup>, Wilfried Pokam<sup>1</sup>  
<sup>1</sup>University of Yaoundé 1; <sup>2</sup>University of Oxford  
Email: giresseturin@yahoo.fr

## Introduction

- **Useful for:** quantifying, for every 0.1° grid cell, how often, for how long and how intensely heatwaves and droughts occur together (a compound event) in the dry season (November–May) in Guider; Mayo-Louti, North Cameroon. It provides the physical exposure layer of the PALM-TREEs project, to be combined later with household-level vulnerability (sensitivity and adaptive capacity) of communities in the onion value chain around Guider.

- **Extremes:** heatwave (daily maximum temperature), drought (atmospheric water-balance deficit, precipitation minus reference evapotranspiration) and their compound occurrence.

- **Publication:** none yet for this implementation. It follows established approaches: percentile-based heatwaves with a minimum persistence (Perkins and Alexander, 2013), a water-balance drought indicator in the spirit of the SPEI (Vicente-Serrano et al., 2010), and the compound-event framing of Zscheischler et al., 2018, 2020. Data: AgERA5 (Copernicus Climate Change Service, 2020).

- **Why we applied it in PALM-TREEs:** PALM-TREEs links physical climate exposure to how people actually experience extreme events, and treats risk as exposure combined with household vulnerability. This metric provides the exposure side for the Mayo-Louti dry season, where heatwaves and drought occur together, which single-hazard indicators would miss. Its compound-day counts are matched with the household survey to test whether living in a cell with more compound heat–drought days explains the impact households report, once their vulnerability is taken into account. In our analysis it does not: reported impact follows household vulnerability far more than compound exposure. This supports defining an extreme event from lived experience and not from climate thresholds alone, so the metric should be read as one exposure layer next to vulnerability, never as a stand-alone measure of risk.

## Metric Overview: what does the metric/tool do?

- **Description:** daily maximum temperature (Tmax), precipitation (P) and reference evapotranspiration (ET0) are converted into heatwave days and drought days for each grid cell. A compound day is a day that belongs to both. Three metrics summarise the compound days of the November–May season over the 30 complete seasons (November 1995–May 1996 to November 2024–May 2025).

- **What it does:** produces, for each cell inside the Mayo-Louti polygon:

  - **Frequency:** mean seasonal number of compound events (an event is an unbroken run of compound days).

  - **Maximum duration:** length in days of the longest compound event found in the 30 seasons.

  - **Severity:** for each compound day, the heat exceedance (Tmax minus its threshold) and the drought exceedance (drought threshold minus the 30-day deficit), each divided by the standard deviation of that exceedance in the cell, are added; the sum over the compound days of a season is averaged over the seasons (seasons without an event count as 0). Unit-less.

- **How it has been used:** exploratory PALM-TREEs analysis of Mayo-Louti (no publication yet; to be added). Across the 36 cells, frequency ranges from 0 to 2.27 events per season (mean 0.54), maximum duration from 0 to 26 days (mean 8.0) and severity from 0 to 8.61 (mean 1.98). Values are highest in the south-east (frequency up to 2.27 near 14.1°E, 9.8°N; severity up to 8.61 near 13.9°E, 9.8°N; longest event, 26 days, near 13.8°E, 9.7°N) and close to zero in the north-west; 10 of the 36 cells had no compound event in 30 seasons.

- **Using it responsibly:**

  - **Where it is valid (physical context):** designed for a semi-arid, strongly seasonal climate such as Mayo-Louti, where the November–May dry season has almost no rain. There a heatwave–drought pairing is meaningful and the water-balance deficit mainly reflects evaporative demand. As with the SPI, which makes little sense as a drought measure in arid areas, the indicator should not be moved unchanged to humid or bimodal-rainfall regions, to a rainy season, or to mountains and coasts, where drought would be driven by rainfall variability. In those cases re-check the season, thresholds and persistence first.

  - **Input datasets (use or avoid):** the method needs daily Tmax, precipitation and reference evapotranspiration on the same grid for about 30 years or more, because the thresholds are percentiles of that record. AgERA5 meets this. Avoid monthly data (3- and 7-day persistence cannot be computed), records much shorter than 30 years (thresholds become unstable) and products without ET0 (the drought indicator cannot be built). AgERA5 precipitation and ET0 are reanalysis-based and rainfall in reanalyses is uncertain in the Sahel–Sudan zone, so the drought component should be cross-checked with station or satellite rainfall (for example CHIRPS); this has not been done yet.

  - **Do not use it for:** predicting impacts or yields, forecasts, soil-moisture or agricultural drought, or trend claims. Thresholds are percentiles of the local record, so the same value means different weather in different places: do not compare absolute values between regions unless the same definitions and thresholds are applied and reported.

  - **Testing it in another region or climate:** before applying it elsewhere, check that heatwaves and droughts occur often enough in the chosen season to give events, and that the drought indicator still means what you intend there (evaporative demand in a dry season, a rainfall deficit in a wet one). Report how the results change when the percentiles and the minimum durations change, and describe the local climate (season length, rainfall regime) next to the results.

  - **General cautions (all uses):** the points below cover the parameters, thresholds, drought indicator, resolution and record length.

  - Read the metrics as relative exposure (between cells, seasons or periods). They are not impact probabilities or forecasts and have not yet been validated against station data or reported impacts.

  - Event counts depend on the chosen parameters (90th and 10th percentiles, 3-day and 7-day persistence). Percentile thresholds make events rare by construction, so always report the parameters; a sensitivity test (for example 90th versus 95th percentile) is recommended before final results.

  - Thresholds are pooled over all cells of the territory (“regional”), which preserves real spatial differences. With per-cell (“local”) thresholds, the frequency of heat and drought days is about the same everywhere by construction.

  - The drought indicator is an atmospheric water-balance deficit. From November to March there is almost no rain, so it mainly reflects evaporative demand, not a rainfall deficit or a soil-moisture/agricultural drought.

  - AgERA5 is a 0.1° product derived from the ERA5 reanalysis (native resolution about 30 km): small differences between neighbouring cells should not be over-interpreted. Averaging over the territory would hide local extremes, which is why the metrics are computed cell by cell.

  - The record is short (30 seasons) and compound events are few, so trend tests have little power: do not claim a trend from these metrics.

  - Across cells, frequency and severity are almost the same map (correlation 0.98), so in this version severity adds little independent spatial information; maximum duration is more distinct (correlation with frequency 0.63).

## Step-by-step method: how is the metric calculated/how does the tool work?

- **Programming language:** Python 3 (numpy, pandas, matplotlib, and xarray with netCDF4 to read the NetCDF files) and, for the optional cleaning step, Bash with the Climate Data Operators (CDO).

- **Install, set up and run:**

  - Create a Python environment with the packages in `requirements.txt` (`pip install -r requirements.txt`). CDO is only needed for the cleaning step (Linux or macOS).

  - Optional: if the cleaned AgERA5 files do not exist yet, clean each AgERA5 variable: `VAR=tmax bash scripts/prep_AgERA5_daily_CMR_DRC.sh`, then `VAR=precip …` and `VAR=et0 …`. Each run writes one multi-year file (1995–2025) over a Cameroon–DRC box.

  - Put the cleaned files and the Mayo-Louti shapefile under `./data` (layout in `data/README.txt`; the shapefile in `data/shapefile/Mayo_Louti`).

  - Run `python scripts/compound_heatdrought_maps.py --data ./data --shapefile ./data/shapefile/Mayo_Louti --out ./output` from this folder: it computes the metrics for every cell and writes the two figures (`Map_Compound` and `Map_Components`) and `cell_metrics_north_cameroon.csv`. Add `--local` for per-cell thresholds.

  - System requirements: an ordinary laptop; no cloud or HPC. The cleaning step is the heaviest (31 years of daily global-subset files per variable) and needs a few GB of free disk space per variable; the map script itself is light (36 cells).

- **What each script does:**

  - `prep_AgERA5_daily_CMR_DRC.sh`: optional cleaning step. It unzips the yearly archives, checks dates and variable names, masks fill values and out-of-range values, converts K to °C, subsets the Cameroon–DRC box, merges the days in time order and writes a quality-control summary.

  - `compound_heatdrought_maps.py`: reads the three cleaned files, keeps the AgERA5 cells whose centre is inside the Mayo-Louti polygon, pools the thresholds over the cells, applies the heatwave, drought and compound definitions to each cell, computes frequency, maximum duration and severity, and draws the two figures.

- **Metric calculation, step by step (per cell):**

  - Season: 1 November–31 May; a season is labelled by the year of its November. Seasons with less than 90% of valid days are dropped (the partial 1994/95 and 2025/26 seasons), leaving 30.

  - Heat day: Tmax above the calendar-day 90th percentile, taken from a 15-day window (±7 days) pooled over all years and all cells (for example about 36 °C in mid-January and 41 °C on 1 April).

  - Heatwave: at least 3 consecutive heat days; the whole run counts, and runs are cut at season boundaries.

  - Water-balance deficit D30: trailing 30-day sum of P minus ET0. Drought day: D30 below its calendar-day 10th percentile (same window and pooling). Drought spell: at least 7 consecutive drought days.

  - Compound day: a day inside both a heatwave and a drought spell. A compound event is an unbroken run of compound days.

  - Per season: number of events, number of compound days, longest event and severity. Across the 30 seasons: mean events (frequency), maximum of the longest event (maximum duration) and mean severity.

- **Inputs and format:** AgERA5 daily NetCDF files, one file per day inside one zip per year (0.1°, 1995–2025): 2 m air temperature maximum 24 h (K), precipitation flux (mm/day) and reference evapotranspiration Penman–Monteith FAO-56 (mm/day). Boundary: shapefile of Mayo-Louti (GADM 4.1, level 2).

- **Preprocessing:** extract the zips and map each file to its date; check the variable name and units; mask fill values (−9999) and out-of-range values; convert K to °C; clip tiny negative precipitation and ET0 values to 0; keep the box 8–32°E, 14°S–14°N; merge the days into one multi-year file per variable. Missing days are not filled (the data end on 25 December 2025); the shapefile is reprojected to latitude/longitude if needed.

## Metric/Tool Summary: what is output?

- **Outputs:** (1) `cell_metrics_north_cameroon.csv`: one row per cell (centre longitude and latitude, frequency, maximum duration, severity, mean compound days per season, percentage of seasons with an event, mean heatwave and drought days per season, number of seasons). (2) `Map_Compound` (frequency, maximum duration, severity) and `Map_Components` (mean heatwave, drought and compound days per season) inside the Mayo-Louti outline (PNG and PDF).

- **Example:** Figure 1, Figure 2 and Table 1 show the metrics for the November–May seasons, 1995/96–2024/25.

![Maps of compound heatwave-drought frequency, maximum duration and severity in Mayo-Louti](../images_for_READMEs/compound_heatwave_drought_exposure_fig1.png)

**Figure 1.** Compound heatwave–drought exposure in Mayo-Louti, November–May seasons 1995/96–2024/25 (AgERA5, 0.1° cells, regional thresholds): frequency (left), maximum duration (centre) and severity (right).

![Seasonal mean heatwave, drought and compound days per cell in Mayo-Louti](../images_for_READMEs/compound_heatwave_drought_exposure_fig2.png)

**Figure 2.** Seasonal mean number of heatwave days (left), drought days (centre) and compound days (right) per November–May season in Mayo-Louti, 1995/96–2024/25 (AgERA5, 0.1° cells, regional thresholds).

**Table 1.** Definition and range of the three metrics.

| **Metric**           | **Definition (per grid cell)**                                                                                 | **Unit**                   | **Result, Mayo-Louti (36 cells)** |
|----------------------|----------------------------------------------------------------------------------------------------------------|----------------------------|-----------------------------------|
| **Frequency**        | Mean number of compound events per season (an event is an unbroken run of compound days), over 30 seasons      | events per season          | 0 – 2.27 (mean 0.54)              |
| **Maximum duration** | Length of the longest compound event in the 30 seasons                                                         | days                       | 0 – 26 (mean 8.0)                 |
| **Severity**         | Sum over compound days of the standardised heat and drought exceedances, averaged over seasons (0 if no event) | unit-less index per season | 0 – 8.61 (mean 1.98)              |

## Acknowledgements

AgERA5 data: “Generated using Copernicus Climate Change Service information” (data from the Copernicus Climate Change Service, ECMWF/Wageningen Environmental Research; licence CC-BY). Administrative boundaries: GADM version 4.1. \[Project funding and colleagues to be added by the authors.\]

## References

Allen, R. G., Pereira, L. S., Raes, D., and Smith, M. (1998). Crop evapotranspiration: guidelines for computing crop water requirements. FAO Irrigation and Drainage Paper 56. FAO, Rome.

Copernicus Climate Change Service (2020). Agrometeorological indicators from 1979 to present derived from reanalysis. Copernicus Climate Change Service (C3S) Climate Data Store (CDS). https://doi.org/10.24381/cds.6c68c9bb

GADM (2022). Database of Global Administrative Areas, version 4.1. https://gadm.org

Hersbach, H., et al. (2020). The ERA5 global reanalysis. Quarterly Journal of the Royal Meteorological Society, 146, 1999–2049. https://doi.org/10.1002/qj.3803

Perkins, S. E., and Alexander, L. V. (2013). On the measurement of heat waves. Journal of Climate, 26, 4500–4517. https://doi.org/10.1175/JCLI-D-12-00383.1

Vicente-Serrano, S. M., Beguería, S., and López-Moreno, J. I. (2010). A multiscalar drought index sensitive to global warming: the standardized precipitation evapotranspiration index. Journal of Climate, 23, 1696–1718. https://doi.org/10.1175/2009JCLI2909.1

Zscheischler, J., et al. (2020). A typology of compound weather and climate events. Nature Reviews Earth & Environment, 1, 333–347. https://doi.org/10.1038/s43017-020-0060-z

Zscheischler, J., Westra, S., van den Hurk, B.J.J.M. *et al.* Future climate risk from compound events. *Nature Clim Change* 8, 469–477 (2018). <https://doi.org/10.1038/s41558-018-0156-3>
