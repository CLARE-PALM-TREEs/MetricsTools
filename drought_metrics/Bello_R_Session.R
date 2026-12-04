# Load the required package
library(ncdf4)

# Define the path to your NetCDF file
file_path <- "path_to_your_file.nc"

# Open the NetCDF file
nc_data <- nc_open(file_path)

# Print general information about the file
print(nc_data)

# List all variables in the NetCDF file
var_names <- names(nc_data$var)
print(var_names)

# Access the temperature variable (adjust based on your file's variable names)
temperature_data <- ncvar_get(nc_data, "temperature")
print(temperature_data)

# Access the time dimension
time_data <- ncvar_get(nc_data, "time")
print(time_data)

# Close the NetCDF file
nc_close(nc_data)

R version 4.4.1 (2024-06-14 ucrt) -- "Race for Your Life"
Copyright (C) 2024 The R Foundation for Statistical Computing
Platform: x86_64-w64-mingw32/x64

R is free software and comes with ABSOLUTELY NO WARRANTY.
You are welcome to redistribute it under certain conditions.
Type 'license()' or 'licence()' for distribution details.

R is a collaborative project with many contributors.
Type 'contributors()' for more information and
'citation()' on how to cite R or R packages in publications.

Type 'demo()' for some demos, 'help()' for on-line help, or
'help.start()' for an HTML browser interface to help.
Type 'q()' to quit R.

[Workspace loaded from ~/.RData]