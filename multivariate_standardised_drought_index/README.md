# Multivariate Standardised Drought Index (MSDI)

## Author name/s with affiliation and contact details

**Stella Songwe Tikeng**  
University of Yaoundé 1, Yaoundé, Cameroon

## Introduction

The Multivariate Standardised Drought Index (MSDI), introduced by Hao and AghaKouchak (2013), integrates the probabilistic behaviour of both the Standardised Precipitation Index (SPI) and the Standardised Soil Moisture Index (SSMI), thereby encompassing meteorological and agricultural drought conditions to provide a more robust characterisation across varying temporal scales. The MSDI is used for drought classification. It allows for symmetrical consideration, making it suitable for capturing both extreme wet and dry soil conditions.

## Metric Overview: what does the metric/tool do?

The MSDI quantifies the deviation from the historical monthly mean of the standard normal distribution of the joint probability of rainfall and soil moisture. This agro-meteorological index operates on a dual wet/dry scale to capture extreme soil moisture conditions that could affect agricultural productivity.

We apply a multi-threshold-based approach to the MSDI to perform a monthly drought classification of each grid point, ranging from extreme dryness to extreme wetness. The resulting time series of monthly severe to extreme dry soil conditions were used as a baseline for identifying extreme dry agricultural weather hazards, while the time series of severe to extreme wet soil conditions were used for identifying extreme wet agricultural weather hazards in our case study of Central Africa.

Compared to indices such as the SPI and the SSMI, the MSDI is more effective in identifying agricultural weather hazards. However, it is not appropriate for short-term agricultural risk assessments.

## Step-by-step method: how is the metric calculated/how does the tool work?

The MSDI was computed using monthly 3-dimensional (Time, Latitude, Longitude) soil moisture and rainfall data from the ERA5-Land reanalysis dataset.

The metric is implemented in Python, utilizing the libraries:

- Copulas
- SciPy
- Numpy
- Xarray

The computation operates on input data provided in NetCDF file format.

The computational framework of this index, detailed in Fig. 1, includes the following steps:

1. Estimation of the rainfall and soil moisture distribution using the non-parametric Kolmogorov–Smirnov (KS) test (Smirnov, 1939);

2. Computation of the marginal cumulative distribution functions of soil moisture and rainfall; Unlike traditional approaches that develop univariate indices independently;

3. Computation of the joint cumulative probability of soil moisture and rainfall using a copula function (Ross, 2012). We used the Gumbel copula function to treat positive and negative extremes equally;

4. Derive the MSDI from this joint cumulative probability using the standard normal distribution function.

![Figure 1: Schematic diagram illustrating the methodology of drought classification using the threshold-based approach defined by Carrão et al. (2013) and the Multivariate Standardised Drought Index (MSDI) formulated by Hao and AghaKouchak (2013)](/images_for_READMEs/multivariate_standardised_drought_index_figure1.png)

Figure 1: Schematic diagram illustrating the methodology of drought classification using the threshold-based approach defined by Carrão et al. (2013) and the Multivariate Standardised Drought Index (MSDI) formulated by Hao and AghaKouchak (2013). 

 

## Metric/Tool Summary: what is output? 
The MSDI time series at a given grid point shows a pattern close to that of SPI and SSI (see Fig. 2). Using the threshold defined by Carrao et al. (2013), the MSDI is used to perform drought classification at the monthly scale (see Fig. 1). The subsequent time series of severe to extreme dryness and wetness are constructed for each of our case study locations.

![Figure 2: Sample time series of the monthly SPI, SSMI, and MSDI for a grid cell in Central Africa.](/images_for_READMEs/multivariate_standardised_drought_index_figure2.png)

Figure 2: Sample time series of the monthly SPI, SSMI, and MSDI for a grid cell in Central Africa.

## Acknowledgements 

 

## References 

Carrao, H., Russo, S., Sepulcre, G., & Barbosa, P. (2013, December). Agricultural drought assessment in latin america based on a standardized soil moisture index. In ESA Living Planet Symposium (Vol. 722, p. 127). 

Hao, Z., & AghaKouchak, A. (2013). Multivariate standardized drought index: a parametric multi-index model. Advances in water resources, 57, 12 18. https://doi.org/10.1016/j.advwatres.2013.03.009 

Ross, S. (2012). The Multivariate Normal Distribution and Copulas. Simulation (Fifth Edition), 97-109. https://doi.org/10.1016/B978-0-12-415825-2.00006-1 

Smirnov, N. V. (1939). On the estimation of the discrepancy between empirical curves of distribution for two independent samples. Bull. Math. Univ. Moscou, 2(2), 3-14.
