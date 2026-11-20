# Extreme Rainfall Characterization using ETCCDI Indices with L-Moment Regional Frequency Analysis (dual-method rainfall-hotspot identification framework)

## Author

**Samuel Owusu Ansah**  
PhD Candidate, Department of Meteorology and Climate Science  
Kwame Nkrumah University of Science and Technology (KNUST), Kumasi, Ghana  
PALM-TREEs Project (Supervised by Prof. Thompson Annor)

**Contact:** ansahsamuelowusu2014@gmail.com

---

# Introduction

## What is this metric/tool useful for?

This tool characterizes extreme rainfall behaviour at the community/station level and identifies which locations within a river basin are most exposed to compound rainfall extremes (severity, frequency, intensity, and duration), producing a defensible, triangulated ranking of flood-hazard rainfall hotspots. It is designed for data-sparse, monsoonal river basins where a single statistical approach might be an artifact of index choice or distributional assumptions - the tool's core value is using two independent statistical frameworks (ETCCDI indices and L-moment regional frequency analysis) to cross-validate the same hotspot ranking, rather than relying on either alone.


## Which extreme(s) is it related to?

Extreme/heavy/very-heavy daily rainfall (precipitation extremes) and, by downstream consequence, pluvial and riverine flood hazard. It is not a temperature-extremes or drought tool, though the same L-moment machinery could in principle be repointed at other skewed hydro-climatic variables.



## Is there a relevant publication for the metric?

The ETCCDI index framework follows Zhang et al. (2011) and the broader ETCCDI/CLIMDEX core indices definitions; The L-moment methodology follows Hosking (1990) and Hosking & Wallis (1997) for regional frequency analysis, discordancy, and heterogeneity testing. 

A Manuscript on this metric has been published in the Wiley Advances in Meteorology Journal: Ansah et al. (2026), Extreme Rainfall Analysis in the White Volta Basin Using L-Moments and ETCCDI [https://doi.org/10.1155/adme/5542473](https://doi.org/10.1155/adme/5542473)


# Metric Overview

The tool has two complementary halves that are run and cross-checked against each other. Half one computes five ETCCDI extreme-rainfall indices (R99p, R95p, R20, SDII, CWD) per station/community, normalizes and weights them into a composite Overall Weighted Score, and ranks locations to identify rainfall hotspots. Half two independently fits L-moment-based regional frequency distributions (GEV, GLO, GPD, PE3) to the same stations' annual-maximum rainfall, tests regional homogeneity and per-station discordancy, and separately ranks the same locations by L1 (magnitude), L2 (variability) and T3 (skewness toward extremes). Agreement between the two independently derived hotspot rankings is the tool's core validation logic. 

## What does the metric/tool do?

Concretely, the tool: (1) validates gridded/satellite rainfall against station gauges across five products and six intensity thresholds to select the most reliable rainfall input; (2) computes the five ETCCDI indices per station per year and runs Mann-Kendall trend/Sen's-slope analysis on each; (3) builds a normalized, weighted composite hotspot score per station and interpolates it spatially (IDW, validated against kriging via leave-one-out cross-validation); (4) independently computes L-moment ratios per station, tests candidate distributions via L-moment ratio diagrams and four goodness-of-fit statistics (RMSE, AIC, PPCC, KS), and selects the best-fitting regional distribution; (5) runs Hosking & Wallis discordancy/heterogeneity tests to confirm the region is statistically poolable; (6) cross-compares the ETCCDI-based and L-moment-based hotspot rankings for convergence. 


## How has the metric/tool been used?

A Manuscript on this metric has been published in the Wiley Advances in Meteorology Journal: Ansah et al. (2026), Extreme Rainfall Analysis in the White Volta Basin Using L-Moments and ETCCDI [https://doi.org/10.1155/adme/5542473](https://doi.org/10.1155/adme/5542473)


## How to use the metric code/tool responsibly? Guidance on situations for which it is appropriate to use 

Responsible use requires: (a) a minimum of roughly 20–30 years of daily rainfall records per station (shorter records inflate L-moment/ETCCDI sampling uncertainty); (b) checking the Hosking & Wallis heterogeneity statistic (H1) before pooling stations regionally — do not proceed with regional frequency analysis if H1 exceeds 1; (c) treating any station flagged discordant (D > 3) as a candidate for exclusion or separate investigation, not silent inclusion; (d) recognizing the stationarity assumption — this framework assumes the statistical behaviour of extremes is time-invariant, so it is not appropriate, without modification, for strongly non-stationary climate-change contexts where a time-varying/covariate GEV formulation would be more defensible; and (e) validating any gridded/satellite rainfall product against local gauges before use, since satellite products in this application showed systematic underestimation of extreme rainfall peaks specifically — performance at low-to-moderate rainfall does not guarantee performance at the extremes that matter for flood hazard.


# Step-by-Step Method

## Programming Language
Python (primary analysis, indices computation, L-moment fitting, trend analysis) with ArcGIS used separately for spatial interpolation (IDW) and hotspot map production. Key Python libraries: numpy, pandas, scipy.stats (distribution fitting), and a custom L-moments implementation following Hosking (1990). 

---

## Step-by-step method of how to install, setup and run the tool / metric. System requirements (e.g. laptop capacity, cloud-based processing)?

(1) Standard scientific Python environment (Python 3.9+, numpy, pandas, scipy, matplotlib); no GPU or cloud compute required — a standard laptop is sufficient given station-count data volumes (tens of stations × tens of years of daily values, not gridded/raster-scale computation). (2) Install dependencies via pip (numpy, pandas, scipy, matplotlib). (3) Place daily rainfall CSVs (one column per station, date-indexed) in the working input directory. (4) Run the ETCCDI index-computation script to produce per-station index values and Mann-Kendall trend statistics. (5) Run the L-moment script to compute L1/L2/T3/T4 per station, generate the L-moment ratio diagram, and run discordancy/heterogeneity tests. (6) Export both sets of rankings and cross-compare, or hand off the ETCCDI composite scores to ArcGIS (or a Python GIS library such as geopandas) for IDW spatial interpolation and hotspot mapping.

---

# Step-by-step method of what the code does (for each script)

Script 1 (data validation): reads daily station and satellite rainfall, spatially collocates them, and computes continuous (correlation, bias, PBIAS, RMSE) and categorical (POD, FAR, CSI) skill metrics across six intensity thresholds (1, 5, 10, 15, 20, 50 mm) to select the most reliable rainfall product.

Script 2 (ETCCDI indices): computes R99p, R95p, R20, SDII, and CWD per station per year from validated daily rainfall, then runs Mann-Kendall trend tests and Sen's slope on each index's time series.

Script 3 (composite hotspot score): min-max normalizes each index into a Mean-Based Weight, combines the four hazard dimensions (severity, intensity, frequency, duration) into an Overall Weighted Score per station using literature-based weights, and ranks stations.

Script 4 (L-moments): computes L1, L2, T3, T4 per station from annual-maximum rainfall, generates the L-moment ratio diagram against theoretical GEV/GLO/GPD/PE3 curves, runs the four goodness-of-fit statistics to select the best distribution, and runs the Hosking & Wallis discordancy and heterogeneity tests. 

Script 5 (cross-validation): compares the ETCCDI-based and L-moment-based station rankings for convergence and flags any discrepant stations for closer inspection.

---

# Input Data Requirements

Daily rainfall time series per station/community, in CSV format with a date column (YYYY-MM-DD) and one value column per station (mm/day). Station metadata (name, latitude, longitude) is required separately for the spatial interpolation step. For the satellite-validation step, gridded/satellite rainfall extracted at station coordinates in the same date-indexed format is also required. No minimum record length is hard-coded, but shorter series (well under ~20 years) should be treated cautiously given the L-moment and trend-test uncertainty this implies.

---

# Data Preprocessing Requirements

Gap-filling or explicit missing-data flagging is required before index computation, since ETCCDI indices and annual-maximum series are sensitive to missing days being silently treated as zero rainfall. Daily series should be checked for duplicate dates, non-monotonic date ordering, and obviously erroneous values (e.g., negative rainfall) before computation. For the L-moment analysis specifically, only complete calendar years should contribute an annual-maximum value — partial years should be excluded rather than included with an artificially low annual maximum. 

---

# Metric Outputs

Two independently derived station/community rankings — one from ETCCDI composite hotspot scores, one from L-moment magnitude/variability/skewness rankings — plus the diagnostic outputs that justify each: an L-moment ratio diagram showing which theoretical distribution best fits the region, a multi-statistic goodness-of-fit comparison across candidate distributions, per-index Mann-Kendall trend results, and a final spatially-interpolated hotspot map. In the White Volta Basin application, the two independent rankings converged on the same two districts (Talensi and Bawku West) as the most exposed, which is the tool's key validation output.

---

## Example Outputs

![Output : Final composite hotspot map (IDW-interpolated), White Volta Basin.](/images_for_READMEs/extreme_rainfall_characterization_figure1.png)

Output : Final composite hotspot map (IDW-interpolated), White Volta Basin.


# Acknowledgements

This work was conducted under the PALM-TREEs (Pan-African and Transdisciplinary Lens on the Margins: Tackling the Risks of Extreme Events) project. The author thanks the Ghana Meteorological Agency (GMet) for station rainfall data access, and Prof. Thompson Annor (KNUST) for supervision of the underlying PhD research. 

---

# References

Hosking, J. R. M. (1990). L-moments: Analysis and estimation of distributions using linear combinations of order statistics. Journal of the Royal Statistical Society: Series B, 52(1), 105–124. 
 

Hosking, J. R. M., & Wallis, J. R. (1997). Regional Frequency Analysis: An Approach Based on L-Moments. Cambridge University Press. 
 

Zhang, X., Alexander, L., Hegerl, G. C., Jones, P., Tank, A. K., Peterson, T. C., Trewin, B., & Zwiers, F. W. (2011). Indices for monitoring changes in extremes based on daily temperature and precipitation data. WIREs Climate Change, 2(6), 851–870. 
 

Funk, C., et al. (2015). The climate hazards infrared precipitation with stations (CHIRPS). Scientific Data, 2, 150066. 
 

Maidment, R. I., et al. (2017). Data descriptor: TAMSAT daily rainfall estimates. Scientific Data, 4, 170063. 
 
