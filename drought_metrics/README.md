# Drought Metrics: Standardised Precipitation Index (SPI), Standardised Precipitation Evapotranspiration Index (SPEI) and Soil Moisture Index (SMI)

## Author name/s with affiliation and contact details

| Author | Affiliation | Role | Contact |
|----------|----------|----------|----------|
| Adedoyin Azeez Bello | University of Cape Town | Early Career Researcher | bllade005@myuct.ac.za / doyinbello1@gmail.com 

## Introduction

### Name of metric/tool

- Standardised Precipitation Index (SPI).
- Standardised Precipitation Evapotranspiration Index (SPEI).
- Soil Moisture Index (SMI).

### What is this metric/tool useful for?

- Useful for identifying drought frequency, duration, and severity.
- Measures drought using both precipitation and atmospheric evaporative demand (through evapotranspiration).
- Helps identify agricultural drought by indicating whether available soil water is below or above normal conditions.

### Which extreme/s is it related to?

Agricultural drought, including meteorological and soil-moisture drought and their impacts on crop productivity.

### Is there a relevant publication for the metric?

Yes. These publications provide established methodological foundations for drought characterisation, agricultural drought assessment, and crop-response modelling. For SPI, the original McKee et al. (1993) reference is particularly important. For SPEI, Vicente-Serrano et al. (2010) is the key methodological citation. For SMI, Hunt et al. (2008) is directly relevant, while Carrão et al. (2016) is especially useful if you are using remotely sensed soil moisture.

## Metric Overview: what does the metric/tool do?

**Standardised Precipitation Index (SPI):** Measures meteorological drought based on precipitation deficits over different time scales. Useful for identifying drought frequency, duration, and severity.

**Standardised Precipitation Evapotranspiration Index (SPEI):** Measures drought using both precipitation and atmospheric evaporative demand (through evapotranspiration). It captures the effects of warming and increased water demand better than SPI alone.

**Soil Moisture Index (SMI):** Measures soil moisture conditions and helps identify agricultural drought by indicating whether available soil water is below or above normal conditions.

### How have you used the metric/tool? Include any publications you have authored using the metric/tool here

I have been diving into the Standardised Precipitation Index (SPI), Standardised Precipitation Evapotranspiration Index (SPEI), and Soil Moisture Index (SMI) to explore the spatial and temporal aspects of agricultural drought in Kwara State, Nigeria. These indices help me analyze drought frequency, duration, magnitude, and identify hotspots, all while leveraging GIS for spatial analysis and mapping.

These metrics are a key part of my PhD journey, focusing on agricultural drought and its effects on farming communities in Kwara State. Additionally, I'm utilising the Decision Support System for Agrotechnology Transfer (DSSAT) model ([link](https://dssat.net/about/)) to evaluate how drought and climate variability influence crop growth and yield.

Ongoing manuscript development:

> “Spatio-Temporal Assessment of Agricultural Drought Hotspots in Kwara State, Nigeria: Causes, Impact, and Mitigation Strategies. In this work, I use SPI, SPEI, and SMI to analyze agricultural drought patterns and hotspots in the region”.

### How to use the metric code/tool responsibly? Guidance on situations for which it is appropriate to use

To effectively assess drought conditions, it's important to utilise quality-controlled climate and satellite data, ensuring that the time scales are consistent and the drought thresholds are clearly defined. Instead of relying solely on SPI, SPEI, and SMI as standalone indicators of agricultural impacts, these metrics should be used in conjunction with observed or local agricultural data whenever possible for validation.

### Step-by-step method: how is the metric calculated/how does the tool work?
 
**SPI:** Aggregate precipitation over a selected time scale, fit a probability distribution, and transform the values to a standardised scale to identify wet and dry conditions.
 
**SPEI:** Calculate climatic water balance (precipitation minus potential evapotranspiration), aggregate it over a selected time scale, and standardise the values.
 
**SMI:** Standardise soil-moisture observations relative to their historical range or distribution to identify soil-moisture deficits.
 
GIS can be used to integrate spatial datasets (e.g. outputs from the SPI, SPEI and SMI metrics code), process and analyse them, and produce maps showing drought patterns and hotspots.
 
### What programming language is it written in?
 
R is used for the SPI, SPEI and SMI analysis and data processing.
 
### Step-by-step method of how to install, set up, and run the tool/metric. What are the system requirements (e.g. laptop capacity, cloud-based processing)?
 
Install R/RStudio and the required packages, import and quality-check the datasets, configure the analysis parameters, and run the scripts.
 
### Step-by-step method of what the code does (for each script)
 
1. Import the required datasets.
2. Check and clean the data.
3. Calculate SPI, SPEI or SMI.
4. Classify drought conditions using defined thresholds.
5. Calculate drought frequency, duration and magnitude.
6. Generate tables, graphs and spatial outputs.
7. Export results for GIS mapping and further analysis.
 
### Inputs required and in what format
 
**SPI:** Precipitation data, preferably monthly, in CSV/Excel format.
 
**SPEI:** Precipitation and temperature or PET data, preferably monthly, in CSV/Excel format.
 
**SMI:** Soil-moisture data with dates and spatial coordinates/grid information.
 
### Preprocessing needs for input data
 
Check for missing values, outliers, duplicate records and inconsistent units; ensure consistent dates and spatial reference systems; align datasets to the same spatial and temporal scales; and quality-control climate and satellite data before calculating the indices.
 
## Metric/Tool Summary: what is output?
 
SPI, SPEI, and SMI: These metrics generate standardised drought values that highlight the severity, frequency, and duration of both dry and wet conditions. I can expect outputs like time-series plots, drought classifications, summary tables, and spatial drought maps.
 
GIS can be used to create maps, using outputs from the SPI, SPEI and SMI metrics code, that illustrate the spatial distribution and hotspots of agricultural drought, pinpointing areas that experience recurrent or severe drought conditions.
 
### Include a few plots/outputs to demonstrate the outputs
 
- An SPI/SPEI time-series plot that showcases the dry and wet periods throughout the study period.
- An SMI time-series or spatial map that illustrates soil moisture conditions.
- An agricultural drought hotspot map that displays the spatial distribution of drought across Kwara State.
 
## Acknowledgements
 
This work forms part of my PhD research under the PALM-TREEs project, with support from my supervisors, project team, research collaborators and participating communities in Kwara State, Nigeria.
 
## References
 
Gavasso-Rita, A., et al. (2024). Crop models and their use in assessing crop production and food security: A review. Food and Energy Security, 13, e503. Useful for DSSAT and crop modelling. The review specifically discusses DSSAT applications for crop growth, yield, climate impacts and food security.
 
Mwinjuma, M., Wang, R., Mtupili, M., & Twaha, M. (2026). Comparisons of SPI and SPEI in capturing drought dynamics: A global assessment across arid and humid regions. Atmospheric Research, 329, 108475. Very relevant for your SPI/SPEI comparison, particularly for understanding drought dynamics under differing climatic conditions.
 
Rawat, M., Nguyen-Huy, T., Sena, D. R., & Ali, A. (2026). Advances in remote sensing techniques for surface soil moisture estimation: A systematic review of recent developments (2019–2024). Computers and Electronics in Agriculture, 251, 111983. Useful for your SMI/soil-moisture component and remote sensing methodology.
