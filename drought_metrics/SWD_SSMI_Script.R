###############################################################
# SPEI CALCULATION (3, 6, 12 & 24 MONTHS)
#
# CHANGE ONLY THIS LINE:
# LGA <- "ASA"
###############################################################
##############################
# Install once
##############################
# install.packages(c("readxl","writexl","SPEI"))
##############################
# Load packages
##############################
library(readxl)
library(writexl)
library(SPEI)
##############################
# CHANGE ONLY THIS
##############################
LGA <- "ASA"

LGAs <- c("ASA","BARUTEN","EDU","IFELODUN","KAIMA","Moro","Oyun","PATIGI")
##############################
# Create file names automatically
##############################
for (LGA in LGAs) {
  
  cat("\n=====================================\n")
  cat("Processing:", LGA, "\n")
  cat("=====================================\n")
  

input_file <- paste0(
  "C:/Users/Bello/Desktop/Agricultural_Drought_Indices_Data/",
  LGA,
  "_PTTS.xlsx"
)
output_file <- paste0(
  "C:/Users/Bello/Desktop/Agricultural_Drought_Indices_Data/Output/",
  LGA,
  "_SMI_Results.xlsx"
)
##############################
# Check file exists
##############################
if(!file.exists(input_file)){
  stop(paste("Input file not found:", input_file))
}
##############################
# Read Excel file
##############################
data <- read_excel(input_file)

##############################
# Check required columns
##############################
required <- c(
  "Year",
  "Month",
  "SW1D",
  "SW2D",
  "SW3D",
  "Latitude (°N)"
)
missing <- setdiff(required, names(data))
if(length(missing)>0){
  stop(
    paste(
      "Missing column(s):",
      paste(missing, collapse=", ")
    )
  )
  
}
##############################
# Check for missing values
##############################
if(any(is.na(data$SW1D)))
  stop("Soil moisture first layer contains missing values.")
if(any(is.na(data$SW2D)))
  stop("Soil moisture second layer contains missing values.")
if(any(is.na(data$SW2D)))
  stop("Soil moisture third layer contains missing values.")
##############################
# Latitude
##############################
lat <- data$`Latitude (°N)`[1]
##############################

##############################
# Create time series
##############################
SW1D_ts <- ts(
  data$SW1D,
  start=c(min(data$Year),min(data$Month)),
  frequency=12
)

SW2D_ts <- ts(
  data$SW2D,
  start=c(min(data$Year),min(data$Month)),
  frequency=12
)

SW3D_ts <- ts(
  data$SW3D,
  start=c(min(data$Year),min(data$Month)),
  frequency=12
)

##############################
# Calculate SMI
##############################
SW1D3  <- spi(SW1D_ts, scale=3)
SW1D6  <- spi(SW1D_ts, scale=6)
SW1D12 <- spi(SW1D_ts, scale=12)
SW1D24 <- spi(SW1D_ts, scale=24)

SW2D3  <- spi(SW2D_ts, scale=3)
SW2D6  <- spi(SW2D_ts, scale=6)
SW2D12 <- spi(SW2D_ts, scale=12)
SW2D24 <- spi(SW2D_ts, scale=24)

SW3D3  <- spi(SW3D_ts, scale=3)
SW3D6  <- spi(SW3D_ts, scale=6)
SW3D12 <- spi(SW3D_ts, scale=12)
SW3D24 <- spi(SW3D_ts, scale=24)



##############################
# Add results
##############################
####################################################
#### First Layer
data$SW1D_smi3  <- as.numeric(SW1D3$fitted)

data$SW1D_smi6  <- as.numeric(SW1D6$fitted)

data$SW1D_smi12 <- as.numeric(SW1D12$fitted)

data$SW1D_smi24 <- as.numeric(SW1D24$fitted)

####################################################
#### Second Layer

data$SW2D_smi3  <- as.numeric(SW2D3$fitted)

data$SW2D_smi6  <- as.numeric(SW2D6$fitted)

data$SW2D_smi12 <- as.numeric(SW2D12$fitted)

data$SW2D_smi24 <- as.numeric(SW2D24$fitted)
####################################################
#### Third Layer 

data$SW3D_smi3  <- as.numeric(SW3D3$fitted)

data$SW3D_smi6  <- as.numeric(SW3D6$fitted)

data$SW3D_smi12 <- as.numeric(SW3D12$fitted)

data$SW3D_smi24 <- as.numeric(SW3D24$fitted)
##############################
# Save Results
##############################

write_xlsx(
  data,
  output_file
)

cat("Completed:", LGA, "\n")
}
##############################
# Finished
##############################
cat("\n")
cat("=============================================\n")
cat("SPEI CALCULATION COMPLETED SUCCESSFULLY\n")
cat("=============================================\n")
cat("LGA         :",LGA,"\n")
cat("Input File  :",basename(input_file),"\n")
cat("Output File :",basename(output_file),"\n")
cat("Saved To    : Desktop\n")
cat("=============================================\n")
####################################################
# library(writexl)
# 
# write_xlsx(
#   data,
#   "C:/Users/Bello/Desktop/ASA_SPEI_Results.xlsx")
  