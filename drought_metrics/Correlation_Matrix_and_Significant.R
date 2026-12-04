
  # ============================================================
  # CORRELATION ANALYSIS: TEN VARIABLES
  # Dataset: Sammaz_Cerel.xlsx
  # Methods: Pearson and Spearman
  # Outputs:
  # 1. Correlation matrices
  # 2. P-value matrices
  # 3. FDR-adjusted p-value matrices
  # 4. Pairwise sample-size matrices
  # 5. Correlation droughtmaps (PNG)
  # 6. Scatterplots (PNG and PDF)
  # 7. CSV statistical outputs
  # 8. Summary report
  #
  # ============================================================
  # ============================================================
  # 1. INSTALL AND LOAD PACKAGES
  # ============================================================
  
  packages <- c("readxl", "ggplot2")
  
  for (pkg in packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
  }
  
  library(readxl)
  library(ggplot2)
  
  # ============================================================
  # 2. DEFINE INPUT AND OUTPUT DIRECTORIES
  # ============================================================
  
  input_dir <- "C:/Users/Bello/Desktop/Sammaz_data"
  
  # Define output folder
  output_dir <- file.path(input_dir, "Correlation_Analysis_Results")
  
  # Create output folder automatically
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  cat("\nOutput directory:\n")
  cat(output_dir, "\n")
  
  # ============================================================
  # 3. LOCATE AND IMPORT EXCEL FILE
  # ============================================================
  excel_files <- list.files(
    input_dir,
    pattern = "\\.xlsx$",
    full.names = TRUE,
    ignore.case = TRUE
  )
  
  # Display all Excel files found
  cat("\nExcel files available in the folder:\n")
  print(basename(excel_files))
  
  # Find target file (case-insensitive)
  target_file <- excel_files[
    tolower(basename(excel_files)) == "sammaz_cerel.xlsx"
  ]
  
  # Check whether file exists
  if (length(target_file) == 0) {
    stop(
      "Sammaz_Cerel.xlsx was not found.\n",
      "Check the filename displayed above and the input directory."
    )
  }
  
  # Select file
  file_path <- target_file[1]
  
  cat("\nSelected Excel file:\n")
  print(file_path)
  
  # Import first worksheet
  data <- read_excel(file_path, sheet = 1)
  
  cat("\nDataset successfully imported.\n")
  cat("Dimensions:\n")
  print(dim(data))
  
  cat("\nColumn names:\n")
  print(names(data))
  
  # ============================================================
  # 4. SELECT TEN VARIABLES
  # ============================================================
  
  variables <- c(
    "Crop Yeild",
    "Vegetative Yield",
    "Total Soil Moisture",
    "Total Extractable",
    "Total Layer 1",
    "Total Layer 2",
    "Pot_ET",
    "ET_daily",
    "ET_layer1",
    "ET_layer2"
  )
  
  missing_variables <- setdiff(variables, names(data))
  
  if (length(missing_variables) > 0) {
    stop(
      "Missing variables: ",
      paste(missing_variables, collapse = ", ")
    )
  }
  
  df <- as.data.frame(data[, variables, drop = FALSE])
  
  
  # ============================================================
  # 5. CONVERT VARIABLES TO NUMERIC
  # ============================================================
  
  for (v in variables) {
    
    if (!is.numeric(df[[v]])) {
      
      original <- df[[v]]
      
      converted <- suppressWarnings(
        as.numeric(as.character(original))
      )
      
      invalid <- !is.na(original) & is.na(converted)
      
      if (any(invalid)) {
        stop("Non-numeric values detected in column: ", v)
      }
      
      df[[v]] <- converted
    }
  }
  
  
  # ============================================================
  # 6. DATA QUALITY ASSESSMENT
  # ============================================================
  
  cat("\n========================================\n")
  cat("MISSING VALUE ASSESSMENT\n")
  cat("========================================\n")
  
  print(colSums(is.na(df)))
  
  cat("\n========================================\n")
  cat("SUMMARY STATISTICS\n")
  cat("========================================\n")
  
  print(summary(df))
  
  # Check constant variables
  constant_vars <- names(df)[
    vapply(
      df,
      function(x) length(unique(x[!is.na(x)])) < 2,
      logical(1)
    )
  ]
  
  if (length(constant_vars) > 0) {
    stop(
      "Constant or entirely missing variables: ",
      paste(constant_vars, collapse = ", ")
    )
  }
  
  # ============================================================
  # 7. CORRELATION ANALYSIS FUNCTION
  # ============================================================
  
  calculate_correlations <- function(dat, method) {
    
    p <- ncol(dat)
    nm <- names(dat)
    
    # Correlation coefficients
    R <- cor(
      dat,
      method = method,
      use = "pairwise.complete.obs"
    )
    
    # Initialize matrices
    P <- matrix(
      NA_real_,
      p, p,
      dimnames = list(nm, nm)
    )
    
    N <- matrix(
      NA_integer_,
      p, p,
      dimnames = list(nm, nm)
    )
    
    # Calculate pairwise tests
    for (i in seq_len(p)) {
      
      for (j in seq_len(p)) {
        
        ok <- complete.cases(dat[, c(i, j), drop = FALSE])
        
        x <- dat[[i]][ok]
        y <- dat[[j]][ok]
        
        N[i, j] <- length(x)
        
        if (i != j &&
            length(x) >= 3 &&
            length(unique(x)) > 1 &&
            length(unique(y)) > 1) {
          
          test <- suppressWarnings(
            cor.test(
              x,
              y,
              method = method,
              exact = FALSE
            )
          )
          
          P[i, j] <- test$p.value
        }
      }
    }
    
    # Benjamini-Hochberg FDR correction
    # Only the 45 unique variable pairs are adjusted.
    
    upper <- upper.tri(P)
    
    adjusted <- matrix(
      NA_real_,
      p, p,
      dimnames = list(nm, nm)
    )
    
    valid <- upper & !is.na(P)
    
    adjusted[valid] <- p.adjust(
      P[valid],
      method = "BH"
    )
    
    # Mirror adjusted values
    adjusted[lower.tri(adjusted)] <-
      t(adjusted)[lower.tri(adjusted)]
    
    list(
      correlation = R,
      p_value = P,
      adjusted_p = adjusted,
      sample_size = N
    )
  }
  
  # ============================================================
  # 8. RUN PEARSON AND SPEARMAN ANALYSES
  # ============================================================
  
  pearson <- calculate_correlations(df, "pearson")
  
  spearman <- calculate_correlations(df, "spearman")
  
  # ============================================================
  # 9. DISPLAY RESULTS IN RSTUDIO CONSOLE
  # ============================================================
  
  cat("\n========================================\n")
  cat("PEARSON CORRELATION MATRIX\n")
  cat("========================================\n")
  
  print(round(pearson$correlation, 3))
  
  
  cat("\n========================================\n")
  cat("SPEARMAN CORRELATION MATRIX\n")
  cat("========================================\n")
  
  print(round(spearman$correlation, 3))
  
  
  cat("\n========================================\n")
  cat("PEARSON P-VALUES\n")
  cat("========================================\n")
  
  print(round(pearson$p_value, 4))
  
  
  cat("\n========================================\n")
  cat("SPEARMAN P-VALUES\n")
  cat("========================================\n")
  
  print(round(spearman$p_value, 4))
  
  
  cat("\n========================================\n")
  cat("PEARSON FDR-ADJUSTED P-VALUES\n")
  cat("========================================\n")
  
  print(round(pearson$adjusted_p, 4))
  
  
  cat("\n========================================\n")
  cat("SPEARMAN FDR-ADJUSTED P-VALUES\n")
  cat("========================================\n")
  
  print(round(spearman$adjusted_p, 4))
  
  cat("\n========================================\n")
  cat("PAIRWISE SAMPLE SIZES\n")
  cat("========================================\n")
  
  print(pearson$sample_size)
  
  # ============================================================
  # 10. FUNCTION TO PLOT CORRELATIONS WITH SIGNIFICANCE LEVELS
  # ============================================================
  
  # The plot displays the correlation coefficient in each cell.
  # Significance stars are based on Benjamini-Hochberg FDR-adjusted
  # p-values, rather than unadjusted p-values.
  #
  # *   FDR-adjusted p < 0.05
  # **  FDR-adjusted p < 0.01
  # *** FDR-adjusted p < 0.001
  
  plot_correlation_heatmap <- function(
    correlation_matrix,
    adjusted_p_matrix,
    title,
    filename,
    output_dir) {
    
    # Confirm that the correlation and p-value matrices match.
    if (!all(dim(correlation_matrix) == dim(adjusted_p_matrix))) {
      stop("The correlation and adjusted p-value matrices must have the same dimensions.")
    }
    
    variable_names <- colnames(correlation_matrix)
    
    # Convert the matrices into a data frame for ggplot2.
    plot_data <- expand.grid(
      row = seq_len(nrow(correlation_matrix)),
      col = seq_len(ncol(correlation_matrix))
    )
    
    plot_data$correlation <- correlation_matrix[
      cbind(plot_data$row, plot_data$col)
    ]
    
    plot_data$adjusted_p <- adjusted_p_matrix[
      cbind(plot_data$row, plot_data$col)
    ]
    
    # Keep the upper triangle, including the diagonal, to avoid
    # displaying each variable pair twice.
    plot_data <- plot_data[plot_data$row <= plot_data$col, ]
    
    # Assign significance symbols using FDR-adjusted p-values.
    plot_data$significance <- ifelse(
      is.na(plot_data$adjusted_p),
      "",
      ifelse(
        plot_data$adjusted_p < 0.001, "***",
        ifelse(
          plot_data$adjusted_p < 0.01, "**",
          ifelse(plot_data$adjusted_p < 0.05, "*", "")
        )
      )
    )
    
    # Display the coefficient and its significance symbol together.
    
        plot_data$label <- ifelse(
          plot_data$row == plot_data$col,
          "1.00",
          paste0(sprintf("%.2f", plot_data$correlation), plot_data$significance)
        )
        
        # Set factor levels so that the first variable appears at the top-left.
        plot_data$x <- factor(
          variable_names[plot_data$col],
          levels = variable_names
        )
        
        plot_data$y <- factor(
          variable_names[plot_data$row],
          levels = rev(variable_names)
        )
        
        correlation_plot <- ggplot(
          plot_data,
          aes(x = x, y = y, fill = correlation)
        ) +
          geom_tile(colour = "white", size = 0.5) +
          geom_text(
            aes(label = label),
            colour = "black",
            size = 3.5
          ) +
          scale_fill_gradient2(
            low = "#2166AC",
            mid = "white",
            high = "#B2182B",
            midpoint = 0,
            limits = c(-1, 1),
            breaks = c(-1, -0.5, 0, 0.5, 1),
            name = "Correlation"
          ) +
          scale_x_discrete(position = "top") +
          coord_fixed() +
          labs(
            title = title,
            subtitle = "Upper triangle: correlation coefficients and FDR-adjusted significance",
            x = NULL,
            y = NULL,
            caption = paste(
              "Benjamini-Hochberg adjusted p-values:",
              "* p < 0.05; ** p < 0.01; *** p < 0.001."
            )
          ) +
          theme_minimal(base_size = 11) +
          theme(
            plot.title = element_text(
              hjust = 0.5,
              face = "bold",
              size = 14
            ),
            plot.subtitle = element_text(
              hjust = 0.5,
              size = 9
            ),
            axis.text.x = element_text(
              angle = 45,
              hjust = 0,
              vjust = 0,
              colour = "black",
              size = 9
            ),
            axis.text.y = element_text(
              colour = "black",
              size = 9
            ),
            axis.ticks = element_blank(),
            panel.grid = element_blank(),
            legend.title = element_text(face = "bold"),
            plot.caption = element_text(
              hjust = 0,
              size = 8
            )
          )
        
        # Save a high-resolution PNG image.
        ggsave(
          filename = file.path(output_dir, filename),
          plot = correlation_plot,
          width = 11,
          height = 9,
          units = "in",
          dpi = 300,
          bg = "white"
        )
        
        # Save a PDF version for publication and further editing.
        pdf_filename <- sub("\\.png$", ".pdf", filename, ignore.case = TRUE)
        
        ggsave(
          filename = file.path(output_dir, pdf_filename),
          plot = correlation_plot,
          width = 11,
          height = 9,
          units = "in",
          device = "pdf",
          bg = "white"
        )
        
        # Display the plot in the RStudio Plots window.
        print(correlation_plot)
        
        cat("\nSaved correlation plot: ", filename, "\n")
        cat("Saved correlation plot: ", pdf_filename, "\n")
        
        invisible(correlation_plot)
  }
  
  
  # ============================================================
  # 11. PEARSON CORRELATION MATRIX WITH SIGNIFICANCE LEVELS
  # ============================================================
  
  plot_correlation_heatmap(
    pearson$correlation,
    pearson$adjusted_p,
    "Pearson Correlation Matrix",
    "Pearson_Correlation_Heatmap.png",
    output_dir
  )
  
  
  # ============================================================
  # 12. SPEARMAN CORRELATION MATRIX WITH SIGNIFICANCE LEVELS
  # ============================================================
  
  plot_correlation_heatmap(
    spearman$correlation,
    spearman$adjusted_p,
    "Spearman Correlation Matrix",
    "Spearman_Correlation_Heatmap.png",
    output_dir
  )
  
  
  # ============================================================
  # 13. SCATTERPLOT MATRIX
  # ============================================================
  
  # Display Pearson scatterplot matrix in RStudio
  pairs(
    df,
    main = "Scatterplot Matrix: Ten Study Variables",
    pch = 19,
    col = "steelblue",
    cex = 0.7
  )
  
  # Save scatterplot matrix as PDF
  pdf(
    file.path(output_dir, "Scatterplot_Matrix.pdf"),
    width = 14,
    height = 14
  )
  
  pairs(
    df,
    main = "Scatterplot Matrix: Ten Study Variables",
    pch = 19,
    col = "steelblue",
    cex = 0.7
  )
  
  dev.off()
  
    # ============================================================
    # 14. SAVE INDIVIDUAL SCATTERPLOTS
    # ============================================================
    
    scatter_dir <- file.path(output_dir, "Individual_Scatterplots")
    
    dir.create(
      scatter_dir,
      showWarnings = FALSE,
      recursive = TRUE
    )
    
    pairs_list <- combn(variables, 2, simplify = FALSE)
    
    for (pair in pairs_list) {
      
      xvar <- pair[1]
      yvar <- pair[2]
      
      filename <- paste0(
        gsub("[^A-Za-z0-9]+", "_", xvar),
        "_vs_",
        gsub("[^A-Za-z0-9]+", "_", yvar),
        ".png"
      )
      
      png(
        file.path(scatter_dir, filename),
        width = 1800,
        height = 1400,
        res = 250
      )
      
      plot(
        df[[xvar]],
        df[[yvar]],
        pch = 19,
        col = "steelblue",
        xlab = xvar,
        ylab = yvar,
        main = paste(yvar, "vs", xvar)
      )
      
      abline(
        lm(df[[yvar]] ~ df[[xvar]]),
        col = "red",
        lwd = 2
      )
      
      dev.off()
    }
    
    # ============================================================
    # 15. EXPORT CORRELATION MATRICES TO CSV
    # ============================================================
    
    write.csv(
      pearson$correlation,
      file.path(output_dir, "Pearson_Correlation.csv")
    )
    
    write.csv(
      spearman$correlation,
      file.path(output_dir, "Spearman_Correlation.csv")
    )
    
    write.csv(
      pearson$p_value,
      file.path(output_dir, "Pearson_P_values.csv")
    )
    
    write.csv(
      spearman$p_value,
      file.path(output_dir, "Spearman_P_values.csv")
    )
    
    write.csv(
      pearson$adjusted_p,
      file.path(output_dir, "Pearson_FDR_Adjusted.csv")
    )
    
    write.csv(
      spearman$adjusted_p,
      file.path(output_dir, "Spearman_FDR_Adjusted.csv")
    )
    
    write.csv(
      pearson$sample_size,
      file.path(output_dir, "Pairwise_Sample_Sizes.csv")
    )
    
    # ============================================================
    # 16. EXPORT COMBINED STATISTICAL RESULTS
    # ============================================================
    
    combined_results <- do.call(
      rbind,
      lapply(seq_along(pairs_list), function(i) {
        
        pair <- pairs_list[[i]]
        
        xvar <- pair[1]
        yvar <- pair[2]
        
        data.frame(
          Variable_1 = xvar,
          Variable_2 = yvar,
          
          Pearson_r = pearson$correlation[xvar, yvar],
          Pearson_p = pearson$p_value[xvar, yvar],
          Pearson_FDR = pearson$adjusted_p[xvar, yvar],
          
          Spearman_rho = spearman$correlation[xvar, yvar],
          Spearman_p = spearman$p_value[xvar, yvar],
          Spearman_FDR = spearman$adjusted_p[xvar, yvar],
          
          Sample_Size = pearson$sample_size[xvar, yvar]
        )
      })
    )
    
    write.csv(
      combined_results,
      file.path(output_dir, "Combined_Correlation_Results.csv"),
      row.names = FALSE
    )
    
    # ============================================================
    # 17. GENERATE SUMMARY REPORT
    # ============================================================
    
    sink(
      file.path(output_dir, "Correlation_Analysis_Report.txt")
    )
    
    cat("CORRELATION ANALYSIS REPORT\n")
    cat("===========================\n\n")
    
    cat("Dataset: Sammaz_Cerel.xlsx\n")
    cat("Number of observations:", nrow(df), "\n")
    cat("Number of variables:", ncol(df), "\n\n")
    
    cat("VARIABLES ANALYSED:\n")
    print(variables)
    
    cat("\nPEARSON CORRELATION MATRIX:\n")
    print(round(pearson$correlation, 3))
    
    cat("\nSPEARMAN CORRELATION MATRIX:\n")
    print(round(spearman$correlation, 3))
    
    cat("\nPEARSON FDR-ADJUSTED P-VALUES:\n")
    print(round(pearson$adjusted_p, 4))
    
    cat("\nSPEARMAN FDR-ADJUSTED P-VALUES:\n")
    print(round(spearman$adjusted_p, 4))
    
    cat("\nPAIRWISE SAMPLE SIZES:\n")
    print(pearson$sample_size)
    
    cat("\nEND OF REPORT\n")
    
    sink()
    
    # ============================================================
    # 18. FINAL OUTPUT SUMMARY
    # ============================================================
    
    cat("\n\n")
    cat("====================================================\n")
    cat("CORRELATION ANALYSIS COMPLETED SUCCESSFULLY\n")
    cat("====================================================\n")
    
    cat("\nResults saved in:\n")
    cat(output_dir, "\n")
    
    cat("\nMain output files:\n")
    
    print(list.files(output_dir, recursive = TRUE))
    
    cat("\n====================================================\n")
