# White Volta Basin Integrated Drought Risk Analyser (WVB-IDRA)

A Python-based graphical user interface (GUI) that integrates physical drought  hazard indices with household survey-derived social vulnerability and adaptive  capacity indicators to produce a district-level Drought Risk Index (DRI) for  the White Volta Basin, Ghana, across three seasonal windows (Annual, Rainy  season May–October, Dry season November–April).

## Author Name/s, Affiliation and Contact Details

| Author | Affiliation | Role | Contact |
|----------|----------|----------|----------|
| Joshua Asamoah | KNUST, Ghana | Lead developer & analyst | joshuaasamoah19@gmail.com |
| Thompson Annor | KNUST, Ghana | Analyst & Reviewer | tommykak@yahoo.com |
| Isaac Larbi | UESD, Ghana | Reviewer | ilarbi@uesd.edu.gh |
| Andrew Limantol | UESD, Ghana | Reviewer | amlimantol@uesd.edu.gh |

## Introduction

### What is this metric/tool useful for?

The WVB-IDRA is designed for researchers, planners, and policymakers who need to characterise and map integrated drought risk at the sub-national (district) level in data-sparse dryland environments. It is particularly suited to contexts where:

- Physical drought hazard data exist at a coarser spatial resolution than the administrative units of interest (e.g. ERA5-Land grid points vs district polygons);
- Household survey data are available to characterise social sensitivity and adaptive capacity, but a formal integration framework is needed;
- Decision-makers require seasonally differentiated risk outputs to plan rainy-season agricultural support versus dry-season water management interventions;
- Methodological robustness is a requirement: the tool implements Monte Carlo weight sensitivity analysis and AR (1) pre-whitening before trend tests to ensure results are statistically defensible.

### Which extreme/s is it related to?

| Drought Type | Index Used | Threshold | Physical Basis |
|----------|----------|----------|----------|
| Meteorological | SPI-6 | SPI ≤ −1.0 | 6-month precipitation deficit below climatological norm |
| Climatological | SPEI-6 | SPEI ≤ −1.0 | Climatic water balance (P − PET) deficit; accounts for temperature-driven evapotranspiration |
| Agricultural | SMCI | SMCI ≤ 40th percentile | Soil moisture condition index; soil moisture available to crops |

### Is there a relevant publication for the metric?

The methodology is described in full in:

Asamoah, J., Annor, T., Larbi, I., Limantol, A. M., Abiodun, B., Ansah, S. O., Awuah, A. (2026). *Integrating Physical Drought Indices and Social Vulnerability for Drought Risk Mapping in the White Volta Basin of Ghana*. Natural Hazards Research. [https://doi.org/10.1016/j.nhres.2026.08.005](https://doi.org/10.1016/j.nhres.2026.08.005)

## Metric Overview

### What does the metric/tool do?

The WVB-IDRA computes a district-level Integrated Drought Risk Index (DRI) by combining three complementary physical drought indices with household-survey social vulnerability and adaptive capacity indicators. For each of 10 districts and three seasonal windows, it produces:

- Physical Hazard Index (PHI): Composite of SPI-6, SPEI-6, and SMCI at 55 grid points, spatially joined to district polygons and combined using Monte Carlo-optimised weights.
- Vulnerability Index (VI): Z-score standardised composite of household survey variables capturing drought sensitivity (crop loss, income impact, perceived severity).
- Adaptive Capacity Index (ACI): Z-score composite of adaptation measures, community support, governance effectiveness, and access to climate services.
- Drought Risk Index (DRI): DRI = normalise_{10,100} (PHI × VI / (ACI + ε)). Computed separately for Annual, Rainy, and Dry season windows.

### How have you used the metric/tool?

The tool was applied to the White Volta Basin, Ghana (10 districts, 30 communities, 700 survey respondents, 1991–2020 climate data. Key findings include:

- Mamprugu Moagduri consistently recorded the highest integrated drought risk across all seasonal windows, driven by compound social vulnerability and low adaptive capacity despite only moderate physical hazard;
- North Gonja recorded the highest physical hazard (PHI) but ranked lower in integrated risk owing to a relatively higher adaptive capacity, demonstrating the importance of the social dimension;
- SPEI-6 showed a statistically significant decreasing trend (p < 0.05) in the annual and rainy-season windows, indicating drying beyond precipitation change alone;
- Monte Carlo analysis (5,000 Dirichlet samples) confirmed near-equal optimal index weights (SPI = 0.341, SPEI = 0.324, SMCI = 0.335), validating the equal-weight assumption empirically.

### How to use the metric/tool responsibly?

Appropriate use contexts:

- Agricultural drought risk characterisation in sub-Saharan African dryland basins with unimodal or bimodal rainfall regimes;
- Informing district-level drought preparedness plans and early warning threshold setting where seasonal differentiation is important;
- Supporting academic drought risk assessment requiring multi-index physical characterisation integrated with social data.

Situations where the tool should NOT be used without adaptation:

- Urban drought assessment where SMCI is less relevant than infrastructure and water supply metrics;
- Flood or compound flood-drought risk assessment. The tool does not include a flood hazard component;
- Projecting future risk under climate scenarios. The tool analyses historical observations only.

## Step-by-Step Method

### Programming language and system requirements

| Component | Requirement |
|----------|----------|
| Python | 3.10 or later |
| Operating system | Windows 10/11, macOS 12+, Ubuntu 22.04+ |
| RAM | Minimum 8 GB (16 GB recommended for the all-seasons batch) |
| Storage | 2 GB for software + ~10 GB for data downloads |
| Display | 1920 × 1080 minimum (GUI layout) |

### Installation

#### Step 1: Install Python dependencies

```bash
pip install pandas numpy scipy matplotlib geopandas pyreadstat
pip install netCDF4 scikit-learn seaborn shapely pyproj
```

#### Step 2: Download the tool

```bash
# Clone integrated_drought_risk_gui.py
python integrated_drought_risk_gui.py
```

#### Step 3: Prepare input data

Four categories of input data are required:

| Data | Source | Format | Resolution |
|----------|----------|----------|----------|
| Precipitation | TAMSAT + Gauge observation | CSV (monthly, rows=months, cols=grid pts) | 4km × 4km |
| Temperature (min/max) | ERA5-Land | CSV (monthly) | Regridded from 9km to 4km × 4km |
| Soil moisture | ERA5-Land | CSV (monthly) | Regridded from 9km to 4km × 4km |
| Survey data | survey | SPSS, CSV | Household level |
| Grid coordinates | Manual | CSV: GridPoint, Longitude, Latitude | Point |
| District shapefile | GADM | Shapefile (.shp) | District polygons |
| Basin / River | GADM / HydroSHEDS | Shapefiles | Basin |

### GUI Tab Structure and Workflow

The tool is organised into 9 tabs. Each tab corresponds to one analysis stage:

| Tab | Name | Function |
|----------|----------|----------|
| 1 | Physical Data | Load SPI/SPEI/SMCI CSV files, coordinate file, and set thresholds |
| 2 | Survey Data | Load SPSS file; set community column (dc) and district column (dc2) |
| 3 | Variable Names | Map SPSS column names to vulnerability and adaptive capacity roles |
| 4 | Hazard Aggregation | Set district shapefile for spatial join; optionally load community-level physical CSVs (Method D) |
| 5 | Config | Set output directory, season window, epsilon, DPI, all-seasons batch flag |
| 6 | Run | Execute the full analysis pipeline; monitor progress in log window |
| 7 | Stat Tests | Standalone Mann-Kendall trend test with AR(1) pre-whitening |
| 8 | Plots | Generate all choropleth maps, seasonal panels, bar charts |
| 9 | Quick Maps | Standalone choropleth generator from pre-computed district-level CSVs |

### Analysis Pipeline (Tab 6: Run)

Clicking ‘Run Analysis’ executes the following steps in sequence:

1. SPI-6 computation: gamma distribution fitted to 30-year monthly precipitation; SPI-6 values computed for all months and all grid points; six drought metrics extracted per grid point.
2. SPEI-6 computation: log-logistic distribution fitted to climatic water balance (P − PET); SPEI-6 values and six metrics extracted.
3. SMCI computation: 40th percentile threshold applied to NDVI-derived soil moisture index; six metrics extracted.
4. Physical Hazard Index (PHI):
   - Grid-point composite score = mean of 6 normalised metrics per index;
   - Monte Carlo weight optimisation (5,000 Dirichlet samples, MARD minimisation);
   - District-level PHI via spatial join of 55 grid points to district polygons;
   - Physical_Hazard_District.csv saved.
5. Vulnerability Index (VI): Z-score standardisation of survey sensitivity variables; aggregated by district column (dc2); Vulnerability_Index_District.csv saved.
6. Adaptive Capacity Index (ACI): Z-score composite of adaptation variables; Adaptive_Capacity_Index_District.csv saved.
7. Integrated Drought Risk Index (DRI): DRI_s = normalise_{10,100}(PHI_s × VI / (ACI + ε)) for each season s; District_Indices.csv saved.
8. Statistical tests: Mann-Kendall with AR(1) pre-whitening applied to each index time series; Kruskal-Wallis test across districts; results saved to Excel.
9. Epsilon sensitivity: DRI recomputed for ε ∈ {0.001, 0.01, 0.05, 0.10, 0.50, 1.00}; rank invariance confirmed; Epsilon_Sensitivity.csv and plot saved.
```
### Required Input Formats
 
#### Physical index CSVs (Tabs 1 and 4)
 
```text
# SPI_metrics.csv / SPEI_metrics.csv / SMCI_metrics.csv
# One row per grid point, columns = metric names
GridPoint, Total_Events, Annual_Freq, Avg_Duration, Max_Duration, Avg_Intensity, Avg_Severity
GP01, 4.0, 0.44, 3.2, 7.0, -1.42, 18.3
GP02, 3.0, 0.33, 4.1, 9.0, -1.55, 22.1
...
```
 
#### Survey file (Tab 2)
 
```text
# SPSS .sav file
# Required columns (names can be remapped in Tab 3):
# - Community column (dc): community/village name
# - District column (dc2): district name (must match shapefile NAME_2)
# - VI variables: crop loss, financial loss, drought frequency,
# perceived severity, income impact
# - ACI variables: adaptation adoption, community membership,
# community support, governance rating,
# climate-tolerant seed access, insurance awareness
```
 
#### Grid-point coordinates (Tab 8 — Plots)
 
```text
# GridPoint_Coordinates.csv
GridPoint, Longitude, Latitude
GP01, -1.25, 9.75
GP02, -1.50, 9.75
...
```
 
#### District-level quick-plot CSV (Tab 9 — Quick Maps)
 
```text
# District_Indices.csv (output of Tab 6 Run, or user-compiled)
District, Hazard, Vulnerability, Adaptive_Capacity, Risk
North Gonja, 100.0, 22.5, 75.1, 72
Mamprugu Moagduri, 58.9, 100.0, 12.0, 100
...
```

## Metric / Tool Summary: Outputs

### Output CSV files

| File | Columns | Description |
|----------|----------|----------|
| Physical_Hazard_Combined.csv | GridPoint, Hazard_Index, SPI_Score, SPEI_Score, SMCI_Score | PHI at 55 grid-point level for each season |
| Physical_Hazard_District.csv | District (NAME_2), Hazard_Index | District PHI from spatial join |
| Vulnerability_Index_District.csv | District, Vulnerability_Index | District VI from survey |
| Adaptive_Capacity_Index_District.csv | District, Adaptive_Capacity_Index | District ACI from survey |
| District_Indices.csv | District, Hazard, Vulnerability, Adaptive_Capacity, Risk, Risk_Category | Primary district-level output: all components + DRI per season |
| MannKendall_Summary.xlsx | Index, Series, τ, p, Trend, Lag1_AC, PreWhitened | Trend test results with pre-whitening flags |
| MC_Weight_Sensitivity.csv | w_SPI, w_SPEI, w_SMCI, mean_rank_dev | Full 5,000-sample MC weight distribution |
| Epsilon_Sensitivity.csv | District, ε, Risk_Index_norm, Rank | DRI sensitivity to ε choice |
| Survey_Descriptive_Statistics.csv | Community, N_Respondents, HH_Size_Mean, Female_Pct, Primary_Livelihood | Respondent profile per community |

### Output maps and figures

| Figure file | Content |
|----------|----------|
| QM_Hazard_Seasonal_Panel.png | 1×3 panel: Annual \| Rainy \| Dry Physical Hazard Index by district (shared colour scale) |
| QM_Risk_Seasonal_Panel.png | 1×3 panel: Annual \| Rainy \| Dry Drought Risk Index by district (shared colour scale, YlOrRd) |
| QM_Vulnerability.png | Single choropleth: Vulnerability Index by district |
| QM_Adaptive_Capacity.png | Single choropleth: Adaptive Capacity Index by district |
| QM_{Season}_Hazard.png | Individual season Hazard choropleth |
| QM_{Season}_Risk.png | Individual season Risk choropleth |
| Vulnerability_bar.png | Bar chart: VI ranked by district |
| AdaptiveCapacity_bar.png | Bar chart: ACI ranked by district |
| MC_Weight_Sensitivity.png | Histogram: Monte Carlo weight distribution per index |
| Epsilon_Sensitivity.png | Risk index and rank vs ε on log scale; confirms rank invariance |

### Risk classification

The DRI is categorised using tertile thresholds computed across all 10 districts for each season:

| Category | DRI Range (indicative) | Description |
|----------|----------|----------|
| Low | 10 – 40 | Districts with lower compound hazard×vulnerability relative to basin average; most exposed to seasonal drought but with higher adaptive capacity |
| Moderate | 40 – 70 | Districts with moderate combined risk; targeted capacity-building interventions recommended |
| High | 70 – 100 | Districts with the highest compound drought risk; priority for integrated drought management, early warning, and livelihood support |


![Figure 1: Combined Physical Hazard Index for each seasonal window](/images_for_READMEs/WVB_IDRA_figure1.png)
Figure 1: Combined Physical Hazard Index for each seasonal window


![Figure 2: Drought Risk maps for each seasonal window considering physical hazard and social vulnerability](/images_for_READMEs/WVB_IDRA_figure2.png)
Figure 2: Drought Risk maps for each seasonal window considering physical hazard and social vulnerability

## Acknowledgements
The tool was developed as part of research enabled through the PALM TREEs Project. The authors acknowledge the household respondents across the White Volta Basin whose lived experience of drought informed the social dimension of this analysis. 

## References 

Hunt, E. D., et al. (2009). The development and evaluation of a soil moisture index. International Journal of Climatology, 29. 

Kim, H., Park, J., Yoo, J., & Kim, T. W. (2015). Assessment of drought hazard, vulnerability, and risk. Natural Hazards, 79. 

McKee, T. B., Doesken, N. J., & Kleist, J. (1993). The relationship of drought frequency and duration to time scales. 8th Conference on Applied Climatology. 

Nardo, M., et al. (2005). Handbook on constructing composite indicators. OECD Statistics Working Papers, 2005/03. 

UNDRR. (2015). Sendai Framework for Disaster Risk Reduction 2015-2030. 

Vicente-Serrano, S. M., Beguía, S., & López-Moreno, J. I. (2010). A multiscalar drought index sensitive to global warming: SPEI. Journal of Climate, 23(7). 

Yue, S., & Wang, C. Y. (2002). Applicability of prewhitening to eliminate the influence of serial correlation on the Mann-Kendall test. Water Resources Research, 38(6). 

Stagge, J. H., et al. (2015). Candidate distributions for climatological drought indices (SPI and SPEI). International Journal of Climatology, 35(13). 

Yiran, G. A. B., Stringer, L. C., & Attua, E. M. (2012). Mapping vulnerability to multiple hazards in the savannah zone of Ghana. GeoJournal, 77(6). 

 
