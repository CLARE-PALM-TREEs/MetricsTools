# Rainmerge

## Author name/s with affiliation and contact details 

Herbert Omondi Misiani 
University of Nairobi, Kenya 
Email: misianihabat@gmail.com 

## Introduction: 

Accurate precipitation data underpins a wide range of applications, from agricultural planning and drought monitoring to flood early warning and climate change attribution. Yet no single observational source provides both the accuracy and spatial completeness that these applications demand.

Rain gauges offer the most reliable point measurements of precipitation and serve as the metrological reference standard against which all other sources are calibrated and validated (Kidd et al., 2017). Their fundamental limitation is spatial: gauge networks are unevenly distributed, and sparse over remote and complex terrain, leaving vast areas with little to no ground-truth precipitation data. Satellite-derived rainfall estimates (SREs) address the coverage gap by providing near-continuous, spatially consistent fields across the globe. However, SREs are indirect measurements subject to several biases some of which are systematic.

Combining the point accuracy of gauges with the spatial completeness of satellite estimates, consistently outperforms either source alone, and represents the current state of the art in operational precipitation analysis (Xie & Xiong, 2011; Baez-Villanueva et al., 2020). 

## Metric Overview: what does the metric/tool do? 
The tool enhances the spatial resolution and accuracy of daily precipitation estimates through the integration of in-situ gauge observations and satellite-derived rainfall estimates. It ingests quality-controlled station observations and gridded satellite precipitation data, incorporating auxiliary predictors such as elevation (DEM). A Random Forest (RF) model is trained using satellite rainfall estimates and relevant predictor variables at collocated gauge locations to establish relationships between satellite-derived and observed precipitation. The trained model is subsequently applied across the entire satellite grid to generate spatially continuous, bias-corrected daily precipitation estimates, thereby improving the accuracy of the original satellite rainfall products. 

### What does it do?
The tool provides an end-to-end, reproducible pipeline for merging in-situ rain gauge observations with gridded satellite rainfall estimates to produce spatially enhanced daily precipitation analyses. The tool incorporates scripts for performing quality control of in-situ rain gauge observations, SRE bias correction, merging process and evaluation of the output (including relevant figures). 

### How have you used the metric/tool? Include any publications you have authored using the metric/tool here 

In progress 

### How to use the metric code/tool responsibly? Guidance on situations for which it is appropriate to use 

The tool is designed for researchers, national meteorological services, and climate practitioners working in data-sparse regions where the gap between gauge-based and satellite-derived precipitation is widest. 

## Step-by-step method: how is the metric calculated/how does the tool work? 
### What programming language is it written in? 
The tool is written in Python programming language 

### Step-by-step method of how to install, setup and run the tool / metric. What are the system requirements (e.g. laptop capacity, cloud-based processing)? 

The pipeline is designed with computational flexibility as a core principle, scaling from a researcher's personal laptop to a multi-node high-performance computing (HPC) cluster without changes to the core codebase. The appropriate deployment environment depends on the size of the study domain, the length of the satellite record being processed, the density of the station network, and the number of Random Forest estimators configured. 

### Step-by-step method of what the code does (for each script) 

The pipeline is organised as a sequence of four modular, independently executable scripts, each corresponding to a distinct methodological stage including data preprocessing, feature engineering/tuning, rainfall merging and analysis of feature attribution. Scripts are invoked individually to generate data for the next stage. Figure 1 present the framework.

![Figure 1: Conceptual framework.](../images_for_READMEs/rain_merge_figure2.jpg)
*Figure 1: Conceptual framework for merging satellite estimates with station records. Each stage generates data required for the next stage.*

### Inputs required and in what format 

A deliberate design decision was made to ingest raw, uncorrected satellite precipitation estimates rather than pre-adjusted or gauge-blended products such as IMERG Final Run or CHIRPS. This choice reflects a core objective of the pipeline: to perform the bias correction and spatial merging internally, using co-located station observations, so that the correction is traceable, reproducible, and tailored to the specific station network and climatological regime of the target domain. Ingesting already-adjusted products would conflate external correction procedures with those applied internally, undermining the interpretability of the merged output and the validity of the cross-validation framework.

### preprocessing needs for input data 

The pipeline ingests station precipitation data in the Climate Data Tool (CDT) CSV format (Figure 1), a standard adopted by many National Meteorological and Hydrological Services (NMHSs) across Africa and other data-sparse regions (Dinku et al., 2022). This design choice is deliberate: since CDT is already embedded in the operational workflows of most NMHSs, practitioners can leverage its built-in quality control environment — including homogeneity testing, missing data flagging, and station metadata management — before passing the output to this pipeline. 

![Figure 2: Station data format](/images_for_READMEs/rainmerge_figure1.png)

*Figure 2: Sample station data format from the Climate Data Tool (CDT) software. The tool ingests this format and converts to long series format.*

Gridded satellite rainfall estimates are ingested in standard NetCDF3 or NetCDF4 format (.nc), the internationally recognised format for gridded climate and earth observation data. The pipeline has been tested with the IMERG-LR products which do not incorporate station bias adjustment. However, any NetCDF product conforming to the CF (Climate and Forecast) Metadata Conventions and containing lat, lon, time, and a precipitation variable is compatible with the pipeline. 

## Metric/Tool Summary: what is output? 
The tool generates the merged data, validation metrics and plots

## Acknowledgements 

Acknowledge PALM-TREEs project, under the CLARE (Climate Adaptation and Resilience) programme, for securing the funding and access to the computing infrastructure, that made it possible to complete this task. This work used JASMIN, the UK’s collaborative data analysis environment ( https://www.jasmin.ac.uk ). 

## References 

Baez-Villanueva, O.M. et al. (2020). RF-MEP: A novel Random Forest method for merging gridded precipitation products and ground-based measurements. Remote Sensing of Environment, 239, 111606. 

Dinku, T., Faniriantsoa, R., Islam, S., Nsengiyumva, G., & Grossi, A. (2022). The climate data tool: enhancing climate services across Africa. Frontiers in Climate, 3, 787519. 

Kidd, C. et al. (2017). So, how much of the Earth's surface is covered by rain gauges? Bulletin of the American Meteorological Society, 98(1), 69–78. 

Lawrence, B. N. , Bennett, V. L., Churchill, J., Juckes, M., Kershaw, P., Pascoe, S., Pepler, S., Pritchard, M. and Stephens, A. (2013) Storing and manipulating environmental big data with JASMIN. In: IEEE Big Data, October 6-9, 2013, San Francisco.

Xie, P. & Xiong, A.Y. (2011). A conceptual model for constructing high-resolution gauge–satellite merged precipitation analyses. Journal of Geophysical Research: Atmospheres, 116(D21), D21106. 

 

