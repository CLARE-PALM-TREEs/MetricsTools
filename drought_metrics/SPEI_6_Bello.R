# Load necessary packages
library(SPEI)
library(dplyr)

# Read the CSV file
input_path <- "C:/Users/joshu/OneDrive/Documents/CDT/PhD/Bello/Data worked on/transformed_data/transformed_Boriya.csv"
# Define output path in the same directory
output_dir <- dirname(input_path)
output_file <- file.path(output_dir, "SPEI_results_Boriya.csv")

# Read the data
data <- read.csv(input_path)

# Define the latitude
latitude <- 8.5

# Calculate PET using the Thornthwaite method
data <- data %>%
  mutate(PET = thornthwaite(TMED, lat = latitude))

# Calculate the Water Balance (P - PET)
data <- data %>%
  mutate(WB = PRCP - PET)

# Calculate SPEI
spei_data <- spei(data$WB, scale = 6) # scale can be adjusted as needed

# Print the SPEI result
print(spei_data)

# Plot the SPEI result
plot(spei_data)

# Create a data frame with dates and SPEI values
dates <- seq(as.Date(paste0(start_year, "-01-01")), 
             by = "month", 
             length.out = length(spei_values))

spei_df <- data.frame(
  Date = format(dates, "%Y-%m"),
  Year = as.numeric(format(dates, "%Y")),
  Month = as.numeric(format(dates, "%m")),
  SPEI = spei_values
)

# Save SPEI data to CSV with explicit path
tryCatch({
  write.csv(spei_df, output_file, row.names = FALSE)
  cat("\nSPEI data successfully saved to:", output_file, "\n")
}, error = function(e) {
  cat("\nError saving file:", e$message, "\n")
})

# Print the first few rows of the SPEI data
cat("\nFirst few rows of the SPEI data:\n")
print(head(spei_df))

# Print the SPEI result
print(spei_data)