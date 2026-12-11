# Multivariate Standardised Drought Index (MSDI)

## Author name/s with affiliation and contact details

**Stella Songwe Tikeng**  
University of Yaoundé 1, Yaoundé, Cameroon

## Introduction

The Multivariate Standardised Drought Index (MSDI), introduced by Hao and AghaKouchak (2013), integrates the probabilistic behaviour of both the Standardised Precipitation Index (SPI) and the Standardised Soil Moisture Index (SSMI), thereby encompassing meteorological and agricultural drought conditions to provide a more robust characterisation across varying temporal scales. The MSDI is used for drought classification. It allows for symmetrical consideration, making it suitable for capturing both extreme wet and dry soil conditions.

**Useful for :**
The MSDI is calculated on a monthly basis to describe how wet or dry a month is, taking into account both rainfall and soil moisture. It is useful for:

- detecting and classifying wet and dry months in a single index that combines a meteorological signal (rainfall, as in the SPI) and an agricultural signal (soil moisture, as in the SSMI);
- pre-selecting months of interest for event-scale studies. In this repository, MSDI classes are used as an initial filter: months classified as 'extreme wet' are examined day by day to detect extreme compound rainfall–soil moisture events, while months classified as 'extreme dry' are examined week by week to detect flash droughts.
- mapping the spatial extent of dry or wet anomalies over a region, month by month.
- Comparing the behaviour of the two variables, since the notebook also produces separate SPI and SSMI fields, as well as maps of the best-fitting distributions and copulas.

**Extremes :**

The MSDI is a standardised index: values are expressed in units of a standard normal variable (mean 0, standard deviation 1). Negative values are drier than usual, positive values wetter than usual. Extremes are defined by thresholds on the index. The commonly used classes, inherited from the SSMI (Carrão et al. (2013)), are:
| MSDI value        | Class            |
|-------------------|------------------|
| ≥ 2.0             | Extreme wet      |
| 1.5 to 2          | Severe wet       |
| 1.0 to 1.5        | Moderate wet     |
| −1.0 to 1.0       | Near normal      |
| −1.0 to −1.5      | Moderate dry     |
| −1.5 to −2.0      | Severe dry       |
| ≤ −2.0            | Extreme dry      |

Note: The classification itself is **not** done in this notebook. It is applied afterwards to the MSD output.

**Why we applied it:**

Rainfall alone does not tell whether the land surface actually became wet or dry. In tropical regions, such as Central Africa, a rainfall deficit can be buffered by soil moisture stored during the previous rainy months. Conversely, heavy rainfall on already saturated soil produces much stronger hydrological impacts than the same rainfall on dry soil. Soil moisture alone, on the other hand, responds slowly and can miss the onset of an event.

The MSDI combines the two variables through their **joint probability**. A month is therefore classified as extreme only when the combination of rainfall and soil moisture is rare. We applied it over three case studies in Central Africa (Mbanza_Ngungu in DRC, Guider and Foumbot in Cameroon) for 1980–2020 to:

1. identify the months where rainfall and soil moisture were jointly extreme, and
2. use those months as the starting point for the detection of daily compound extreme wet events and weekly flash droughts within each case study.

## Metric Overview: what does the metric/tool do?

**Description:**

The MSDI (Hao and AghaKouchak, 2013) extends the Standardised Precipitation Index (SPI) to several variables. For rainfall *P* and soil moisture *S* at a given grid point:

1. Each variable is converted to a non-exceedance probability with its own fitted distribution (the *marginal* distributions):
   - u = F_P(p) → SPI = Φ⁻¹(u).
   - v = F_S(s) → SSMI = Φ⁻¹(v).
2. The dependence between the two probabilities is modelled with a **copula** C, which gives the joint probability:
   - q = P(P ≤ p, S ≤ s) = C(u, v).
3. The joint probability is transformed back to a standard normal value:
   - MSDI = Φ⁻¹( C(u, v) )

Φ⁻¹ is the inverse of the standard normal cumulative distribution function (`scipy.stats.norm.ppf`).

**What it does**

For every land grid point, this notebook:

1. chooses, among 10 candidate distributions, the one that best fits the rainfall series and, separately, the soil-moisture series. The best fit is the one with the smallest Kolmogorov–Smirnov (KS) statistic.
2. computes the SPI and the SSMI from these fitted distributions,
3. chooses, among 4 candidate copulas (Gaussian, Clayton, Frank, Gumbel), the one that best reproduces the empirical joint distribution of the two probabilities, again using a KS-type statistic,
4. computes the MSDI from the selected copula and saves it as a NetCDF file.

It also produces maps of the selected distribution and copula at each grid point, with their spatial frequency of occurrence, so the choices can be inspected.

**How it has been used**

- Data: monthly ERA5-Land total precipitation (`tp`) and volumetric soil water of layer 1 (`swvl1`, 0–7 cm), 1980–2020.
- Domain: 25° S – 25° N, 5° E – 40° E. Distribution statistics are summarised over Central Africa (15° S – 15° N, 5° E – 30° E).
- Time scale: one month (no accumulation over several months).
- Downstream use: MSDI months classified as *extreme wet* and *extreme dry* were exported as date lists (CSV). These lists were then used to:
  - classify extreme wet months into **daily compound extreme rainfall–soil moisture events** (instantaneous and lagged co-occurrence in the Mbanza-Ngungu watersheds),
  - classify extreme dry months into **weekly flash droughts** (precipitation-deficit and heatwave flash droughts).
  
**Where it is valid (physical context):**
– Climates where both rainfall and soil moisture vary meaningfully from month to month, such as humid and sub-humid tropics or monsoon and savanna regions. The method was developed and tested for Central Africa.
- **Monthly time scale.** The index describes monthly anomalies. It is not designed to describe sub-monthly events directly. The daily and weekly analyses in this repository use the MSDI only to select months.
- **Surface soil moisture.** `swvl1` represents the top 0–7 cm. It reacts quickly to rainfall and evaporation. The index therefore reflects near-surface (agricultural or flash) conditions, not deep soil water or groundwater.

**Input datasets (use or avoid):**
**Suitable:**
- ERA5-Land monthly averaged data (used here), which gives consistent rainfall and soil moisture on the same grid.
- ERA5 (single level) rainfall and soil moisture, at coarser resolution.
- Other pairs of gridded products, for example CHIRPS rainfall with GLEAM or ESA CCI soil moisture, after gap checking.
- Series of **at least 30 years**, so the distributions and copulas can be fitted reliably.

**Avoid or use with care:**
- Short records (fewer than about 30 years of months). The fits and the KS selection become unstable.
- Satellite soil moisture with large gaps (for example, under dense forest or during early years of ESA CCI). Gaps reduce the sample and can bias the copula fit.
- Datasets with breaks or inhomogeneities (sensor changes, assimilation changes). These would be read as wet or dry anomalies.
- Climate-model projections, unless you have considered bias and non-stationarity. The fit assumes a stable climate over the whole period.
– Mixing products on different grids without regridding. The notebook assumes both variables share exactly the same coordinates.


**Cautions:**

- **No accumulation period.** The index is computed on single months (equivalent to SPI-1). Multi-month droughts are not accumulated.
- **Run time.** Every grid point fits 10 distributions for each variable, refits the selected ones, and fits 4 copulas. At the native ERA5-Land resolution (0.1°), a 50° × 35° domain contains about 175,000 grid points, so the full run can take a very long time. Test on a small box first, regrid to a coarser resolution, or parallelise the loops.


## Step-by-step method: how is the metric calculated/how does the tool work?
**Programming language:**

Python 3 (developed with Python 3.10) run as a Jupyter notebook.

**Package**

- Copulas
- SciPy
- Numpy
- Xarray
- matplotlib
- cartopy
- netcdf4
- pandas

**Run**

**1. Fitting of candidate distributions.**
Ten candidate parametric distributions (normal, exponential, uniform, lognormal, log-uniform, log-gamma, gamma, Cauchy, alpha and Student's t) are fitted to the rainfall series and, separately, to the soil-moisture series by maximum likelihood estimation. Candidates whose fit fails to converge are discarded. For each fitted candidate, the KS statistic is computed between the empirical and the fitted cumulative distribution functions (Smirnov, 1939). 

**2. Computation of the marginal cumulative distribution functions.**
The selected distribution is used to transform each monthly value into a non-exceedance probability. Unlike traditional approaches that develop univariate indices independently, these marginal probabilities are kept and combined in a single joint probability, so that the final index accounts for the dependence between rainfall and soil moisture.

**3. Computation of the univariate indices (SPI and SSMI).**
As an intermediate product, the marginal probabilities are converted to the Standardised Precipitation Index and the Standardised Soil Moisture Index using the inverse of the standard normal distribution function these indices are used for comparison with the MSDI.

**4. Selection of the best-fitting copula. and of the MSDI**
Four copula families are used: Gaussian, Clayton, Frank, and Gumbel (Ross, 2012). For each fitted copula, a KS-type statistic is computed between the fitted copula, $C$, and the empirical joint cumulative distribution, $C_n$, at the observed pairs.
The selected copula gives the joint probability that rainfall and soil moisture are both at or below their observed values. The joint probabilities are placed back on the full time axis, with missing values where the input was missing.

**5. Derivation of the MSDI.**
The joint cumulative probability is transformed with the inverse of the standard normal distribution function (Hao & AghaKouchak, 2013). Negative values indicate drier than usual conditions and positive values wetter than usual conditions.

**6. Classification (separate step).**
Each month is classified according to the MSDI thresholds (extreme, severe and moderate wet; near normal; moderate, severe and extreme dry). The dates of each class are exported for the event-scale analyses.

![Figure 1: Schematic diagram illustrating the methodology of drought classification using the threshold-based approach defined by Carrão et al. (2013) and the Multivariate Standardised Drought Index (MSDI) formulated by Hao and AghaKouchak (2013)](/images_for_READMEs/multivariate_standardised_drought_index_figure1.png)

Figure 1: Schematic diagram illustrating the methodology of drought classification using the threshold-based approach defined by Carrão et al. (2013) and the Multivariate Standardised Drought Index (MSDI) formulated by Hao and AghaKouchak (2013). 

 

## Metric/Tool Summary: what is output? 
The MSDI time series at a given grid point shows a pattern close to that of SPI and SSI (see Fig. 2). Using the threshold defined by Carrao et al. (2013), the MSDI is used to perform drought classification at the monthly scale (see Fig. 1). The subsequent time series of severe to extreme dryness and wetness are constructed for each of our case study locations.

![Figure 2: Sample time series of the monthly SPI, SSMI, and MSDI for a grid cell in Central Africa.](/images_for_READMEs/multivariate_standardised_drought_index_figure2.png)

Figure 2: Sample time series of the monthly SPI, SSMI, and MSDI for a grid cell in Central Africa.

## Acknowledgements 
This work was funded by UK aid from the UK government and by the International Development Research Centre, Ottawa, Canada as part of the PALM-TREEs project (grant no. 110002-002) through the Climate Adaptation and Resilience (CLARE) research programme. The views expressed herein do not necessarily represent those of the UK government, IDRC or its Board of Governors. ERA5-Land is produced by the European Centre for Medium-Range Weather Forecasts (ECMWF) and distributed through the Copernicus Climate Data Store. Neither the European Commission nor ECMWF is responsible for any use of this information.
 

## References 

Carrao, H., Russo, S., Sepulcre, G., & Barbosa, P. (2013, December). Agricultural drought assessment in latin america based on a standardized soil moisture index. In ESA Living Planet Symposium (Vol. 722, p. 127). 

Hao, Z., & AghaKouchak, A. (2013). Multivariate standardized drought index: a parametric multi-index model. Advances in water resources, 57, 12 18. https://doi.org/10.1016/j.advwatres.2013.03.009 

Ross, S. (2012). The Multivariate Normal Distribution and Copulas. Simulation (Fifth Edition), 97-109. https://doi.org/10.1016/B978-0-12-415825-2.00006-1 

Smirnov, N. V. (1939). On the estimation of the discrepancy between empirical curves of distribution for two independent samples. Bull. Math. Univ. Moscou, 2(2), 3-14.

Muñoz-Sabater, J., et al. (2021). ERA5-Land: a state-of-the-art global reanalysis dataset for land applications. *Earth System Science Data*, 13, 4349–4383. https://doi.org/10.5194/essd-13-4349-2021
