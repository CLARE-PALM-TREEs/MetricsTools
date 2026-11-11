# Extended Heat Index

## Author/s
Catherine Bradshaw, Met Office catherine.bradshaw@metoffice.gov.uk 

## Introduction: 

The Extended Heat Index (EHI) is a human heat-stress metric that combines air temperature and humidity to estimate how hot conditions actually feel and how they affect human physiology. It is based on a thermoregulation model of the human body, linking atmospheric conditions to heat balance (sweating, heat exchange, etc.). Its key advance is that it extends the traditional heat index to all combinations of temperature and humidity, including extreme conditions where the classic index fails.  It can be mapped onto physiological responses such as heat exhaustion, heat stroke and lethal heat stress. Practical uses include assessing human heat stress and health risk, evaluating future climate impacts and habitability and supporting climate-health risk assessments and adaptation planning. 

The relevant publication for the metric is Lu and Romps, 2022 (refer to References for full citation) 

## Metric Overview: what does the metric/tool do? 

The Extended Heat Index (EHI) is a physically based metric of human heat stress that combines air temperature and humidity to estimate the apparent temperature experienced by the human body. It extends the traditional heat index so that it remains valid across the full range of climatic conditions, including extreme hot–humid environments increasingly encountered under climate change. The metric is derived from a human thermoregulation model, linking environmental conditions to physiological responses such as the ability to maintain core body temperature. 

The metric Converts temperature + relative humidity into a physiologically meaningful “feels-like” temperature.

In White et al. (2026), the EHI was used to assess spatial and temporal patterns of human heat stress in Limpopo (South Africa) and Guangdong (China). The metric was applied to: 

- Quantify exposure to dangerous hot-humid conditions across contrasting climatic regimes 
- Characterise compound temperature-humidity extremes, rather than temperature alone 
- Compare regional differences in heat stress risk under present-day climate conditions 
- Identify periods where conditions approach or exceed physiological stress thresholds, with implications for labour productivity, health risk, and adaptation planning 

The EHI is most appropriate for analyses of human heat stress and health risk, investigation of compound hot-humid extremes, climate change impact assessments and studies focused on outdoor exposure (e.g. agriculture, labour productivity). 

Key assumptions and limitations are that it assumes an idealised human: (i.e. healthy, well-hydrated) and that is assumes that person is in the shade, with light wind and appropriate clothing. It does not explicitly account for: solar radiation (direct sunlight can substantially increase stress), activity level or metabolic heat production or social vulnerability (age, health, infrastructure, adaptation capacity). 

## Step-by-step method: how is the metric calculated/how does the tool work? 

### System requirements: 

For point-based or small-tabular applications, the tool can be run on a standard laptop. 

Minimum requirements: 

- Standard laptop or desktop computer 
- Python 3 environment 
- Sufficient memory for the input data 
- No specialist hardware required 

For gridded climate data: 

For applications to large climate datasets, such as daily or sub-daily gridded temperature and humidity files, requirements depend mainly on data volume rather than the metric itself. 
Recommended setup: 
- At least 8–16 GB RAM for regional daily datasets 
- More memory, or chunked processing with dask, for multi-decadal or high-resolution gridded datasets 
- NetCDF-compatible tools such as xarray, netCDF4, or iris 
- Cloud or HPC processing may be useful if applying the metric to large ensembles, global datasets, or long future scenario simulations 

The computational cost of the metric itself is modest; the main bottleneck is usually reading, preprocessing, and writing large climate datasets.

### Option 1: the PALM-TREEs workflow 

The EHI workflow used in maxwhitemet/heat_stress_indices is written in Python. The repository contains scripts including lu_and_romps_yearly.py and create_algorithm_cubes.py, and is described as the code repository for the paper Heat Index Algorithms and Heat Stress Exposure/Hazard in Limpopo Province, South Africa and Guangdong Province, China.  
#### Installation, setup and running the tool 
- Step 1: Clone or download the repository: 
git clone https://github.com/maxwhitemet/heat_stress_indices.git 
cd heat_stress_indices 

- Step 2: Set up a Python environment: 
A typical setup would use a scientific Python environment with packages for handling gridded climate data: 
conda create -n heat_stress_indices python=3.10 numpy scipy pandas xarray netcdf4 dask 
conda activate heat_stress_indices 
conda install -c conda-forge iris 

- Step 3: Prepare the input data: 
Input files should normally be in NetCDF or another format readable by Python climate-data tools such as Iris or xarray. Edit the code to point to the near-surface air temperature and relative humidity (or variables from which relative humidity can be derived) data 

- Step 4: Run the EHI calculation script: 
python lu_and_romps_yearly.py 

- Step 5: Create algorithm output cubes: 
The repository also includes a script called create_algorithm_cubes.py, which is used to create Iris cubes for each heat-stress metric. This step organises the calculated outputs into gridded cube structures suitable for further analysis, mapping, comparison between metrics, or regional extraction. Run this script: 
python create_algorithm_cubes.py 

#### Step-by-step method: what the code does 

**Script 1: lu_and_romps_yearly.py**
- Step 1: Load temperature and humidity data 
The script reads near-surface air temperature and humidity data for the analysis region and time period.  

- Step 2: Check and convert units: 
The EHI calculation requires: 
    - temperature in Kelvin 
    - relative humidity as a fraction from 0 to 1 
 
Therefore, input data may need to be converted before the metric is calculated. 
For example: 
T_K = T_C + 273.15 
RH_frac = RH_percent / 100.0 
 
- Step 3: Apply the Lu and Romps Extended Heat Index algorithm: 
The script calculates the Extended Heat Index for each grid cell and time step. Conceptually, the algorithm: 
    - takes air temperature and relative humidity as inputs; 
    - calculates the relevant moisture and thermodynamic quantities; 
    - evaluates the human heat-balance / thermoregulation model; 
    - identifies the relevant physiological heat-stress regime; 
    - solves for the equivalent heat-index temperature; 
    - returns the Extended Heat Index. 

- Step 4: Store annual or time-resolved outputs 
The output is the Extended Heat Index, in Kelvin. The resulting fields can then be used to calculate annual maxima, exceedance frequencies, heat-stress days, or other hazard indicators. 

**Script 2: create_algorithm_cubes.py**

This script creates structured gridded data outputs for one or more heat-stress algorithms.  

- Step 1: Load calculated metric fields: 
The script reads the calculated EHI outputs and potentially other heat-stress-index outputs. 

- Step 2: Attach spatial and temporal metadata: 
The outputs are organised into climate-data cube structures with appropriate: 
    - latitude / longitude coordinates; 
    - time coordinates; 
    - units; 
    - variable names; 
    - metadata describing the heat-stress metric. 

- Step 3: Create Iris cubes: 
The calculated heat-stress fields are converted into Iris cube format. This makes the outputs easier to analyse consistently alongside other gridded climate datasets. 

- Step 4: Save output files: 
The resulting cubes can be saved to NetCDF or another suitable climate-data format for downstream analysis. These outputs can then be used for: 

    - mapping EHI; 
    - comparing EHI with other heat-stress metrics; 
    - extracting regional summaries; 
    - calculating exceedance statistics; 
    - producing figures for climate-health assessments. 

### Option 2: Code from Lu and Romps 
A new heatindex package is also available directly from the metric authors, with a C++ core wrapped for Python and R, installable via pip for Python or through R package installation. It provides a faster implementation of heat-stress tools, including a heat-index function, based on a C++ core wrapped for Python. 

#### Installation, setup and running the tool  

- Step 1: Install the package: 
pip install heatindex 

- Step 2: Run the package: 
import heatindex as hi 
T = 310.0 
RH = 0.50 
HI = hi.heatindex(T, RH) 
print(HI) 

In this implementation, the heatindex() function takes temperature in Kelvin and relative humidity from 0 to 1, and returns heat index in Kelvin. The function is vectorised using NumPy, so it can be applied efficiently to arrays. 

#### Step-by-step method: what the code does 
The precise structure depends on whether the original script or the package is used, but conceptually the workflow is as follows. 

- Step 1: Read input variables 
The function requires: 
    - Near-surface air temperature, T 
    - Relative humidity, RH 

- Step 2: Calculate saturation vapour pressure 
The code calculates the saturation vapour pressure of water as a function of temperature. This is required to represent atmospheric moisture conditions and the evaporative cooling potential of the human body. 

- Step 3: Represent the human heat-balance problem 
The code uses a thermoregulatory model based on the Steadman heat-index framework. Lu and Romps (2022) extended this model so that the heat index remains defined across all temperature-humidity combinations, including extreme hot-humid conditions where the traditional heat index can fail. 

- Step 4: Determine the physiological regime 
The model determines which physiological heat-balance regime applies under the specified temperature and humidity conditions. These regimes relate to the body’s ability to regulate heat through mechanisms such as skin blood flow, sweating, and evaporative cooling. 

- Step 5: Solve for the equivalent heat-index temperature 
The code finds the reference temperature that would produce the same physiological response under standard heat-index assumptions. This gives the Extended Heat Index value. 

- Step 6: Return output 
The output is the Extended Heat Index, usually returned in Kelvin. For interpretation, it is commonly converted to Celsius: 

Python 
HI_C = HI_K - 273.15 

The metric can then be analysed as a time series, mapped spatially, or compared against heat-stress thresholds. 

## Metric/Tool Summary: what is output? 

The outputs of the EHI PALM-TREEs workflow are gridded fields of the Extended Heat Index, provided at the same spatial and temporal resolution as the input climate data (e.g. daily or sub-daily). These outputs represent the apparent temperature experienced by the human body, incorporating both air temperature and humidity effects. The results are usually stored as NetCDF or Iris cube datasets with full spatial coordinates, time dimensions, and metadata. 

The outputs of the new heatindex package (Lu & Romps code implementation) are numerical values of the heat index (apparent temperature) corresponding to the input air temperature and relative humidity. For individual inputs, the function returns a scalar heat-index value in Kelvin, representing the temperature that would produce the same physiological heat stress under standard conditions. When applied to arrays, the function produces vectorised outputs (NumPy arrays) with the same shape as the input data, enabling efficient calculation across large datasets.  

![The spatial distribution of average daily maximum EHI and the associated risk region](/images_for_READMEs/extended_heat_index_figure1.png)

The spatial distribution of average daily maximum EHI and the associated risk region

## Acknowledgements 
We acknowledge Yi‑Chuan Lu and David M. Romps for the development of the Extended Heat Index and its underlying thermophysiological framework. This work also benefited from the use of publicly available code and data resources.  
We also thank Max White for contributing to the heat_stress_indices repository for implementing and adapting the metric for gridded climate-data applications. 

## References 
Lu, Y.-C., & Romps, D. M. (2022). Extending the heat index. Journal of Applied Meteorology and Climatology, 61(10), 1367–1383. https://doi.org/10.1175/JAMC-D-22-0021.1 
Lu, Y.-C., & Romps, D. M. (2025). heatindex: Tools for calculating heat stress (Version 0.0.2). https://heatindex.org 
White, M.R., Bradshaw, C.D., Davie, J.C., Crocker, T., Wilson, D.R., Blamey, R.C., Dyer, E. and Zhang, P. (2026). Heat Index Algorithms and Heat Stress Hazard in Limpopo Province, South Africa and Guangdong Province, China. Weather and Climate Extremes, p.100911. 

 
