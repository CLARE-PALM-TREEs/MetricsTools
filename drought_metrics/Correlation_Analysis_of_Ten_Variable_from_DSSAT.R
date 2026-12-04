# ============================================================
# CORRELATION ANALYSIS: TEN VARIABLES
# Dataset: Zammaz_16.xlsx
# Methods: Pearson and Spearman
# Outputs: Matrices, p-values, FDR, heatmaps, scatterplots, CSVs

# ============================================================

# 1. INSTALL AND LOAD PACKAGES
packages <- c("readxl", "corrplot")

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

library(readxl)
library(corrplot)

# 2. SET INPUT AND OUTPUT FOLDERS
# This is the folder specified in your previous script.
input_dir <- "C:/Users/Bello/Desktop/Sammaz_data"

if (!dir.exists(input_dir)) {
  stop(
    "INPUT FOLDER NOT FOUND: ", input_dir,
    "\nPlease correct input_dir to the folder containing your Excel file."
  )
}

# ============================================================
# CORRELATION ANALYSIS: TEN VARIABLES
# Dataset: icmsiv_millet.xlsx
# Methods: Pearson and Spearman
# Outputs: Matrices, p-values, FDR, Droughtmaps, scatterplots, CSVs
# ============================================================

# 1. INSTALL AND LOAD PACKAGES
packages <- c("readxl", "corrplot")

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

library(readxl)
library(corrplot)

# 2. SET INPUT AND OUTPUT FOLDERS

input_dir <- "C:/Users/Bello/Desktop/Sammaz_data"

# List every Excel file in the folder
excel_files <- list.files(
  input_dir,
  pattern = "\\.xlsx$",
  full.names = TRUE,
  ignore.case = TRUE
)

# Display the actual filenames
print(basename(excel_files))

target_file <- excel_files[
  tolower(basename(excel_files)) == "icmsiv_millet.xlsx"
]

if (length(target_file) == 1) {
  file_path <- target_file
  print(file_path)
} else {
  stop("Excel file not found. Check the filename printed by list.files().")
}

# 11. CREATE TABLES OF UNIQUE VARIABLE PAIRS

make_pair_table <- function(result, method_name) {
  
  R <- result$correlation
  P <- result$p_value
  A <- result$adjusted_p
  N <- result$sample_size
  
  idx <- which(upper.tri(R), arr.ind = TRUE)
  
  out <- data.frame(
    Variable_1 = rownames(R)[idx[, 1]],
    Variable_2 = colnames(R)[idx[, 2]],
    Method = method_name,
    Correlation = R[upper.tri(R)],
    P_value = P[upper.tri(P)],
    FDR_adjusted_P = A[upper.tri(A)],
    Sample_size = N[upper.tri(N)]
  )
  
  # Classify the correlation direction
  out$Direction <- ifelse(
    out$Correlation > 0, "Positive",
    ifelse(out$Correlation < 0, "Negative", "Zero")
  )
  
  # Classify correlation strength
  out$Strength <- cut(
    abs(out$Correlation),
    breaks = c(-Inf, 0.19, 0.39, 0.59, 0.79, Inf),
    labels = c(
      "Very weak", "Weak", "Moderate",
      "Strong", "Very strong"
    )
  )
  
  # Identify statistically significant results after FDR correction
  out$Significant_FDR_0_05 <- ifelse(
    is.na(out$FDR_adjusted_P),
    NA,
    out$FDR_adjusted_P < 0.05
  )
  
  # Sort by absolute correlation strength
  out <- out[order(-abs(out$Correlation)), ]
  rownames(out) <- NULL
  
  return(out)
}

# Run after Pearson and Spearman calculations
pearson_table <- make_pair_table(pearson, "Pearson")
spearman_table <- make_pair_table(spearman, "Spearman")

# Display the ten strongest pairs
print(head(pearson_table, 10))
print(head(spearman_table, 10))

# 12. DISPLAY THE STRONGEST CORRELATIONS
cat("\n========== TOP 10 PEARSON PAIRS ==========\n")
print(head(pearson_table, 10), row.names = FALSE)

cat("\n========== TOP 10 SPEARMAN PAIRS ==========\n")
print(head(spearman_table, 10), row.names = FALSE)

cat("\n========== SIGNIFICANT PEARSON PAIRS (FDR < 0.05) ==========\n")
print(
  subset(pearson_table, Significant_FDR_0_05 == TRUE),
  row.names = FALSE
)

cat("\n========== SIGNIFICANT SPEARMAN PAIRS (FDR < 0.05) ==========\n")
print(
  subset(spearman_table, Significant_FDR_0_05 = TRUE),
  row.names = FALSE
)
# Calculate Pearson and Spearman correlations

pearson <- calculate_correlations(df, "pearson")
spearman <- calculate_correlations(df, "spearman")

# Check that both objects have been created
print(round(pearson$correlation, 3))
print(round(spearman$correlation, 3))
# 13. SAVE A TEXT SUMMARY OF THE MAIN RESULTS
sink(file.path(output_dir, "Correlation_Analysis_Summary.txt"))

cat("CORRELATION ANALYSIS SUMMARY\n")
cat("============================\n")
cat("Input file:", file_path, "\n")
cat("Observations:", nrow(df), "\n")
cat("Variables:", ncol(df), "\n")
cat("Unique variable pairs:", choose(ncol(df), 2), "\n\n")

cat("PEARSON CORRELATION MATRIX\n")
print(round(pearson$correlation, 3))

cat("\nSPEARMAN CORRELATION MATRIX\n")
print(round(spearman$correlation, 3))

cat("\nTOP 10 PEARSON PAIRS\n")
print(head(pearson_table, 10), row.names = FALSE)

cat("\nTOP 10 SPEARMAN PAIRS\n")
print(head(spearman_table, 10), row.names = FALSE)

cat("\nPEARSON PAIRS SIGNIFICANT AFTER FDR CORRECTION\n")
print(
  subset(pearson_table, Significant_FDR_0_05 = TRUE),
  row.names = FALSE
)

cat("\nSPEARMAN PAIRS SIGNIFICANT AFTER FDR CORRECTION\n")
print(
  subset(spearman_table, Significant_FDR_0_05 = TRUE),
  row.names = FALSE
)

sink()

# 14. COMPLETION MESSAGE
cat("\n============================================\n")
cat("CORRELATION ANALYSIS COMPLETED SUCCESSFULLY\n")
cat("============================================\n")
cat("Results saved in:\n", output_dir, "\n")
cat("Pearson and Spearman analyses completed.\n")
cat("The droughtmaps and scatterplot matrix were saved as PNG files.\n")
cat("CSV tables and a text summary were also saved.\n")

