###########################################################################
# BOXPLOT OF DROUGHT SEVERITY CATEGORIES
# ASA LGA
#
# Produces boxplots for:
# SPI-6
# SPEI-6
# SMI (0–15 cm)
# SMI (15–30 cm)
# SMI (30–60 cm)
#
###########################################################################

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)

###########################################################################
# READ DATA
###########################################################################

df <- read_excel("C:/Users/Bello/Desktop/In_R/ASA_6_Yearly.xlsx")

###########################################################################
# Convert to long format
###########################################################################

df_long <- df %>%
  pivot_longer(
    cols = -Year,
    names_to = "Index",
    values_to = "Value"
  )

###########################################################################
# Classify drought severity
###########################################################################

df_long <- df_long %>%
  mutate(
    Severity = case_when(
      
      Value <= -2.00 ~ "Extreme",
      
      Value > -2.00 &
        Value <= -1.50 ~ "Severe",
      
      Value > -1.50 &
        Value <= -1.00 ~ "Moderate",
      
      TRUE ~ NA_character_
      
    )
  ) %>%
  filter(!is.na(Severity))

###########################################################################
# Order factors
###########################################################################

df_long$Severity <- factor(
  df_long$Severity,
  levels = c("Moderate","Severe","Extreme")
)

###########################################################################
# Plot
###########################################################################

p <- ggplot(df_long,
            aes(x = Severity,
                y = Value,
                fill = Severity))

p <- p +
  
  geom_boxplot(
    width = 0.60,
    linewidth = 1,
    outlier.size = 2
  ) +
  
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,
    size = 3.8,
    fill = "yellow",
    colour = "black"
  ) +
  
  facet_wrap(
    ~Index,
    nrow = 1
  ) +
  
  scale_fill_manual(values = c(
    
    "Moderate" = "#FFD700",
    "Severe"   = "#F7941D",
    "Extreme"  = "#D7191C"
    
  )) +
  
  geom_hline(
    yintercept = -1,
    linetype = "dashed",
    colour = "#D4A017"
  ) +
  
  geom_hline(
    yintercept = -1.5,
    linetype = "dashed",
    colour = "orange"
  ) +
  
  geom_hline(
    yintercept = -2,
    linetype = "dashed",
    colour = "red"
  ) +
  
  labs(
    
    title="ASA LGA Drought Severity Distribution (1984–2024)",
    
    x="Drought Severity",
    
    y="Drought Index"
    
  ) +
  
  coord_cartesian(ylim=c(-3,1.8)) +
  
  theme_classic(base_size=15)+
  
  theme(
    
    legend.position="none",
    
    plot.title=element_text(
      face="bold",
      size=20,
      hjust=.5
    ),
    
    axis.title=element_text(
      face="bold",
      size=16
    ),
    
    axis.text=element_text(
      face="bold",
      size=12
    ),
    
    strip.text=element_text(
      face="bold",
      size=13
    )
    
  )

print(p)

###########################################################################
# SAVE FIGURES
###########################################################################

ggsave(
  "ASA_Drought_Boxplot.png",
  plot=p,
  width=14,
  height=6,
  dpi=600
)

ggsave(
  "ASA_Drought_Boxplot.tiff",
  plot=p,
  width=14,
  height=6,
  dpi=600,
  compression="lzw"
)
