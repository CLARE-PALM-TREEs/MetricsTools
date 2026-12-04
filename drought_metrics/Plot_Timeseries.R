###############################################################
# AUTOMATIC DROUGHT TIME SERIES PLOTTER
# SPI, SPEI, SW1D_SMI, SW2D_SMI, SW3D_SMI
#
# Compatible with yearly datasets
# Works for 3-, 6- and 12-month indices
###############################################################

# Install once if necessary
# install.packages(c("readxl","ggplot2"))

#library(ggplot2)
#library(readxl)


###############################################################
# Select Excel file
###############################################################

df <- read_excel("C:/Users/Bello/Desktop/In_R/ASA_6_Yearly.xlsx")

###############################################################
# Convert Year
###############################################################
# SPI_6 TIME SERIES PLOT
  ###############################################################
  
  library(ggplot2)
  
  ggplot(df, aes(x = Year, y = SPI_6)) +
    
    # Drought severity zones
    annotate("rect",
             xmin = -Inf, xmax = Inf,
             ymin = -3, ymax = -2,
             fill = "red",
             alpha = 0.15) +
    
    annotate("rect",
             xmin = -Inf, xmax = Inf,
             ymin = -2, ymax = -1.5,
             fill = "orange",
             alpha = 0.15) +
    
    annotate("rect",
             xmin = -Inf, xmax = Inf,
             ymin = -1.5, ymax = -1,
             fill = "yellow",
             alpha = 0.15) +
    
    # Threshold lines
    geom_hline(yintercept = 0,
               colour = "black",
               linewidth = 0.8) +
    
    geom_hline(yintercept = -1,
               colour = "goldenrod",
               linetype = "dashed",
               linewidth = 0.8) +
    
    geom_hline(yintercept = -1.5,
               colour = "orange",
               linetype = "dashed",
               linewidth = 0.8) +
    
    geom_hline(yintercept = -2,
               colour = "red",
               linetype = "dashed",
               linewidth = 0.8) +
    
    # Time series
    geom_line(colour = "blue",
              linewidth = 1.2) +
    
    geom_point(colour = "blue",
               size = 2.5) +
    
    scale_x_continuous(
      breaks = seq(min(df$Year),
                   max(df$Year),
                   by = 5)
    ) +
    
    labs(
      title = "Annual SPI-6 Time Series",
      x = "Year",
      y = "SPI-6"
    ) +
    
    theme_bw(base_size = 14) +
    
    theme(
      plot.title = element_text(face = "bold",
                                hjust = 0.5),
      axis.title = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      legend.position = "none"
    )
  
  ###############################################################
  # Save figure
  ###############################################################
  
  ggsave("SPI_6_TimeSeries.png",
         width = 11,
         height = 6,
         dpi = 600)

###############################################################
# Finished
###############################################################

cat("========================================\n")
cat(" Finished!\n")
cat(" Figures saved in:\n")
cat(getwd(),"/Drought_TimeSeries\n")
cat("========================================\n")
