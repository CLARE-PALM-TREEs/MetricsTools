# Extreme Rainfall Characterization using ETCCDI Indices with L-Moment Regional Frequency Analysis

## Author

**Samuel Owusu Ansah**  
PhD Candidate, Department of Meteorology and Climate Science  
Kwame Nkrumah University of Science and Technology (KNUST), Kumasi, Ghana  
PALM-TREEs Project (Supervised by Prof. Thompson Annor)

**Contact:** ansahsamuelowusu2014@gmail.com

---

# Introduction

## What is this metric/tool useful for?

This tool characterizes extreme rainfall behaviour at the community/station level and identifies locations within a river basin that are most exposed to compound rainfall extremes (severity, frequency, intensity, and duration). It produces a defensible, triangulated ranking of flood-hazard rainfall hotspots.

The framework is designed for data-sparse, monsoonal river basins where dependence on a single statistical method may introduce bias. Its key strength is the use of two independent statistical approaches:

1. ETCCDI extreme rainfall indices.
2. L-moment regional frequency analysis.

These methods are used to independently identify hotspots and cross-validate the resulting rankings.

---

## Which extreme(s) is it related to?

- Extreme rainfall
- Heavy rainfall
- Very heavy daily rainfall
- Precipitation extremes
- Pluvial flood hazard
- Riverine flood hazard

The tool is not designed for:
- Temperature extremes
- Heatwaves
- Droughts

Although the L-moment methodology can be adapted to other hydro-climatic variables.

---

## Is there a relevant publication for the metric?

The methodology follows:

- Zhang et al. (2011) and the ETCCDI/CLIMDEX framework for extreme rainfall indices.
- Hosking (1990) for L-moments.
- Hosking & Wallis (1997) for Regional Frequency Analysis (RFA), discordancy testing, and heterogeneity assessment.

---

# Metric Overview

## What does the metric/tool do?

The tool consists of two complementary and independent components:

### Component 1: ETCCDI-Based Hotspot Analysis

Computes five ETCCDI extreme-rainfall indices:

- R99p
- R95p
- R20
- SDII
- CWD

The indices are normalized, weighted, combined into a composite score, and used to rank communities/stations according to rainfall hazard.

### Component 2: L-Moment Regional Frequency Analysis

Uses annual maximum rainfall data to:

- Calculate L-moment statistics.
- Assess regional homogeneity.
- Evaluate station discordancy.
- Fit regional frequency distributions.
- Rank stations according to:
  - L1 (mean magnitude)
  - L2 (variability)
  - T3 (skewness)

Agreement between ETCCDI and L-moment rankings serves as a validation mechanism.

---

## What does it do?

The workflow:

1. Validates gridded/satellite rainfall data against station observations.
2. Calculates ETCCDI indices for each station and year.
3. Performs Mann-Kendall trend analyses and Sen's slope estimation.
4. Develops a normalized and weighted hotspot ranking.
5. Creates spatial hotspot maps using interpolation.
6. Computes station-level L-moments.
7. Fits multiple candidate probability distributions.
8. Tests regional homogeneity and station discordancy.
9. Identifies the best-fitting regional distribution.
10. Cross-compares ETCCDI and L-moment hotspot rankings.

---

## How has the metric/tool been used?

A manuscript based on this methodology is currently under review in the journal **Advances in Meteorology (Wiley)**.

---

## Responsible Use Guidance

The framework should only be applied when:

### Data Requirements

- At least 20–30 years of daily rainfall observations are available per station.

### Regional Frequency Analysis Requirements

- Hosking & Wallis Heterogeneity Statistic (H1) should be assessed.
- Regional pooling should not proceed if:

```text
H1 > 1
```

### Discordancy Requirements

Stations with:

```text
D > 3
```

should be investigated separately or excluded from regional analysis.

### Stationarity Assumption

The framework assumes stationary extreme-rainfall behaviour.

It is therefore not ideal for:

- Rapidly changing climates
- Strongly non-stationary environments

without implementation of non-stationary GEV approaches.

### Rainfall Product Validation

Satellite or gridded rainfall products should always be validated against local gauges before application.

---

# Step-by-Step Method

## Programming Language

### Core Analysis

- Python

### Spatial Analysis

- ArcGIS

### Primary Python Libraries

- numpy
- pandas
- scipy.stats
- matplotlib
- Custom L-moments implementation

---

## Installation and Setup

### System Requirements

- Python 3.9+
- Standard laptop or workstation
- No GPU required
- No cloud computing required

### Required Python Packages

```bash
pip install numpy pandas scipy matplotlib
```

### Setup Procedure

1. Install Python dependencies.
2. Place daily rainfall CSV files into the input directory.
3. Run ETCCDI index computation.
4. Run trend analysis.
5. Run L-moment analysis.
6. Export hotspot rankings.
7. Perform spatial interpolation and mapping using ArcGIS or Python GIS tools.
8. Compare ETCCDI and L-moment hotspot rankings.

---

# Script-by-Script Workflow

## Script 1: Rainfall Data Validation

### Inputs

- Daily gauge rainfall
- Daily satellite/gridded rainfall

### Procedure

1. Read station rainfall observations.
2. Read satellite rainfall estimates.
3. Spatially collocate datasets.
4. Calculate continuous skill metrics:
   - Correlation
   - Bias
   - PBIAS
   - RMSE
5. Calculate categorical verification metrics:
   - POD
   - FAR
   - CSI
6. Evaluate six rainfall thresholds:
   - 1 mm
   - 5 mm
   - 10 mm
   - 15 mm
   - 20 mm
   - 50 mm
7. Identify the best-performing rainfall product.

### Outputs

- Product performance scores
- Best-performing rainfall dataset

---

## Script 2: ETCCDI Extreme Rainfall Indices

### Inputs

- Validated daily rainfall data

### Procedure

1. Calculate annual:
   - R99p
   - R95p
   - R20
   - SDII
   - CWD
2. Generate annual index time series.
3. Perform Mann-Kendall trend tests.
4. Calculate Sen's slope.

### Outputs

- ETCCDI indices
- Trend statistics
- Sen's slope estimates

---

## Script 3: Composite Hotspot Scoring

### Inputs

- ETCCDI indices

### Procedure

1. Apply min-max normalization.
2. Compute Mean-Based Weights.
3. Represent four hazard dimensions:
   - Severity
   - Intensity
   - Frequency
   - Duration
4. Combine weighted indices into:
   - Overall Weighted Score
5. Rank all stations.

### Outputs

- Composite hotspot scores
- Station rankings

---

## Script 4: L-Moment Regional Frequency Analysis

### Inputs

- Annual maximum rainfall series

### Procedure

1. Compute:
   - L1
   - L2
   - T3
   - T4
2. Generate L-moment ratio diagrams.
3. Compare against:
   - GEV
   - GLO
   - GPD
   - PE3
4. Evaluate candidate distributions using:
   - RMSE
   - AIC
   - PPCC
   - KS
5. Identify best-fitting distribution.
6. Run:
   - Discordancy testing
   - Heterogeneity testing

### Outputs

- L-moment statistics
- Ratio diagrams
- Distribution fit metrics
- Discordancy results
- Heterogeneity results

---

## Script 5: Cross-Validation of Hotspots

### Inputs

- ETCCDI hotspot rankings
- L-moment hotspot rankings

### Procedure

1. Compare station rankings.
2. Identify convergence between methods.
3. Flag disagreements.
4. Investigate discrepant stations.

### Outputs

- Agreement statistics
- Validated hotspot rankings
- Discrepant station reports

---

# Input Data Requirements

## Required Inputs

### Rainfall Time Series

CSV format:

```text
Date,Station_A,Station_B,Station_C
1981-01-01,0.0,2.1,0.0
1981-01-02,5.4,0.0,3.5
...
```

Requirements:

- Daily temporal resolution
- Date format: YYYY-MM-DD
- Rainfall units: mm/day

### Station Metadata

```text
Station_Name
Latitude
Longitude
```

### Satellite Validation Data

Date-indexed gridded rainfall extracted at station locations.

---

# Data Preprocessing Requirements

Before analysis:

1. Check for missing values.
2. Fill gaps or explicitly flag missing values.
3. Remove duplicate dates.
4. Ensure chronological ordering.
5. Remove invalid rainfall values.
6. Exclude incomplete calendar years from annual-maximum analyses.

### Important

Missing days should **not** be treated as:

```text
0 mm rainfall
```

Doing so will bias ETCCDI calculations and annual maximum series.

---

# Metric Outputs

## Output Summary

The tool produces:

1. ETCCDI-based hotspot rankings.
2. L-moment-based hotspot rankings.
3. Mann-Kendall trend results.
4. Sen’s slope estimates.
5. L-moment ratio diagrams.
6. Distribution goodness-of-fit assessments.
7. Regional homogeneity diagnostics.
8. Station discordancy diagnostics.
9. Spatial rainfall hotspot maps.

In the White Volta Basin application, both approaches independently identified:

- Talensi
- Bawku West

as the most highly exposed districts, providing strong validation of hotspot identification.

---

## Example Outputs

### Tables

- Station hotspot rankings
- Trend statistics
- Distribution fit diagnostics

### Figures

- ETCCDI hotspot rankings
- L-moment ratio diagram
- Mann-Kendall trend plots
- Goodness-of-fit comparisons

### Spatial Products

- IDW-interpolated hotspot map
- Rainfall hazard maps
- Hotspot intensity maps

---

# Acknowledgements

This work was conducted under the **PALM-TREEs (Pan-African and Transdisciplinary Lens on the Margins: Tackling the Risks of Extreme Events)** project.

The author acknowledges:

- Ghana Meteorological Agency (GMet) for rainfall station data.
- Prof. Thompson Annor (KNUST) for supervision and scientific guidance.

---

# References

1. Hosking, J. R. M. (1990). *L-moments: Analysis and estimation of distributions using linear combinations of order statistics*. Journal of the Royal Statistical Society: Series B, 52(1), 105–124.

2. Hosking, J. R. M., & Wallis, J. R. (1997). *Regional Frequency Analysis: An Approach Based on L-Moments*. Cambridge University Press.

3. Zhang, X., Alexander, L., Hegerl, G. C., Jones, P., Tank, A. K., Peterson, T. C., Trewin, B., & Zwiers, F. W. (2011). *Indices for monitoring changes in extremes based on daily temperature and precipitation data*. Wiley Interdisciplinary Reviews: Climate Change.
