#########################################################
##############################################################
# load data
cross1 <- read.csv("January.csv")
cross2 <- read.csv("September.csv")

################################################################
# calculate size

# cross 1
data1_clean <- cross1

# Function to find radius and volume
find_volume <- function(Area){
  r <- sqrt(Area/(3.14))
  volume <-  (4/3)*3.14*(r^3)
}
# Add volume and transform the data 
data1_clean <- data1_clean %>%
  mutate(Volume = find_volume(Area.µm.2), logArea = log(Area.µm.2), sqrtArea = sqrt(Area.µm.2)) %>%
  mutate(logVol = log(Volume), sqrtVol = sqrt(Volume))

write.csv(data1_clean, "January_add.volumn.csv")

# cross 2
data2_clean <- cross2

# Add volume and transform the data 
data2_clean <- data2_clean %>%
  mutate(Volume = find_volume(Area.µm.2), logArea = log(Area.µm.2), sqrtArea = sqrt(Area.µm.2)) %>%
  mutate(logVol = log(Volume), sqrtVol = sqrt(Volume))

write.csv(data2_clean, "September_add.volumn.csv")

################################################################
# analysis and plot

# Load libraries
library(readr)
library(dplyr)
library(ggplot2)
library(broom)
library(purrr)
library(tidyr)
library(effectsize)
library(lme4)

# Read data
df <- read.csv("merge.size_clean.csv")

# Convert relevant columns
df <- df %>%
  mutate(
    oocyst_type = as.factor(oocyst_type),
    cross = as.factor(cross),
    cage = as.factor(cage),
    DPI = as.numeric(DPI),
    total_count = as.numeric(total_count)
  )

model_results <- df %>%
  group_by(cross) %>%
  group_split() %>%
  map_df(function(d) {
    model <- lm(volume ~ DPI * oocyst_type + total_count, data = d)
    tidy(model) %>%
      mutate(
        r_squared = summary(model)$r.squared,
        adj_r_squared = summary(model)$adj.r.squared,
        cross = unique(d$cross)
      )
  })

##############################################################################
# Fit linear model 
model1.v2 <- lm(volume ~ DPI + oocyst_type + total_count, data = df[df$cross == "Cross1",])
> summary(model1.v2)

Call:
lm(formula = volume ~ DPI + oocyst_type + total_count, data = df[df$cross == 
    "Cross1", ])

Residuals:
   Min     1Q Median     3Q    Max 
-60296 -19653  -5651  13461 140649 

Coefficients:
                   Estimate Std. Error t value Pr(>|t|)    
(Intercept)       -18342.80    5501.85  -3.334 0.000868 ***
DPI                 5820.76     542.20  10.736  < 2e-16 ***
oocyst_typeOrange   9542.15    1279.22   7.459 1.17e-13 ***
oocyst_typeRed     11429.44    1464.27   7.806 8.44e-15 ***
total_count          -24.28      14.49  -1.675 0.093979 .  
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 27860 on 2665 degrees of freedom
Multiple R-squared:  0.07116,   Adjusted R-squared:  0.06977 
F-statistic: 51.05 on 4 and 2665 DF,  p-value: < 2.2e-16

model2.v2 <- lm(volume ~ DPI + oocyst_type + total_count, data = df[df$cross == "Cross2",])

> summary(model2.v2)

Call:
lm(formula = volume ~ DPI + oocyst_type + total_count, data = df[df$cross == 
    "Cross2", ])

Residuals:
   Min     1Q Median     3Q    Max 
-60513 -23203  -5912  16641 132479 

Coefficients:
                  Estimate Std. Error t value Pr(>|t|)    
(Intercept)       22334.18    3926.39   5.688 1.39e-08 ***
DPI                2033.18     358.93   5.665 1.60e-08 ***
oocyst_typeOrange -2183.03    1852.59  -1.178 0.238734    
oocyst_typeRed    12490.58    1248.80  10.002  < 2e-16 ***
total_count        -159.60      41.16  -3.877 0.000108 ***
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 30930 on 3351 degrees of freedom
Multiple R-squared:  0.07107,   Adjusted R-squared:  0.06996 
F-statistic: 64.09 on 4 and 3351 DF,  p-value: < 2.2e-16

##############################################################################


##############################################################################
##############################################################################
## for review updated model. 12.28.2025
setwd("C:/Users/xli/TX Biomed Dropbox/Xue Li/Emily/4.P01/0.1_P01.MS/13.color.cross_mosquito/4.size.related")
df <- read.csv("merge.size_clean.csv")
library(lmerTest)

df$DPI_c <- scale(df$DPI, scale = FALSE)
model1.v2_mixed_cross1_3 <- lmer(volume ~ DPI_c * oocyst_type + total_count + (1 | mosquito_ID),data = df[df$cross == "Cross1",])
model1.v2_mixed_cross2_3 <- lmer(volume ~ DPI_c * oocyst_type + total_count + (1 | mosquito_ID),data = df[df$cross == "Cross2",])

> summary(model1.v2_mixed_cross1_3)
Linear mixed model fit by REML. t-tests use Satterthwaite''s method ['lmerModLmerTest']
Formula: volume ~ DPI_c * oocyst_type + total_count + (1 | mosquito_ID)
   Data: df[df$cross == "Cross1", ]

REML criterion at convergence: 61767.9

Scaled residuals: 
    Min      1Q  Median      3Q     Max 
-2.6034 -0.6186 -0.1521  0.4805  4.6156 

Random effects:
 Groups      Name        Variance  Std.Dev.
 mosquito_ID (Intercept) 171607031 13100   
 Residual                630604225 25112   
Number of obs: 2670, groups:  mosquito_ID, 131

Fixed effects:
                        Estimate Std. Error       df t value Pr(>|t|)    
(Intercept)             34434.86    2380.11   174.27  14.468  < 2e-16 ***
DPI_c                    5469.79    1356.97   328.18   4.031 6.91e-05 ***
oocyst_typeOrange       10144.70    1279.97  2585.66   7.926 3.34e-15 ***
oocyst_typeRed          11195.62    1498.30  2603.47   7.472 1.07e-13 ***
total_count               -19.78      47.07    94.65  -0.420   0.6753    
DPI_c:oocyst_typeOrange -2653.17    1226.86  2636.14  -2.163   0.0307 *  
DPI_c:oocyst_typeRed      485.73    1331.97  2661.70   0.365   0.7154    
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Correlation of Fixed Effects:
            (Intr) DPI_c  ocys_O ocys_R ttl_cn DPI_:_O
DPI_c       -0.444                                    
ocyst_typOr -0.335  0.228                             
ocyst_typRd -0.304  0.208  0.529                      
total_count -0.673  0.163  0.002  0.013               
DPI_c:cys_O  0.141 -0.542 -0.392 -0.221 -0.001        
DPI_c:cys_R  0.140 -0.522 -0.236 -0.421 -0.009  0.554 
> model1.v2_mixed_cross2_3 <- lmer(volume ~ DPI_c * oocyst_type + total_count + (1 | mosquito_ID),data = df[df$cross == "Cross2",])
> summary(model1.v2_mixed_cross2_3)
Linear mixed model fit by REML. t-tests use Satterthwaite''s method ['lmerModLmerTest']
Formula: volume ~ DPI_c * oocyst_type + total_count + (1 | mosquito_ID)
   Data: df[df$cross == "Cross2", ]

REML criterion at convergence: 78413.3

Scaled residuals: 
    Min      1Q  Median      3Q     Max 
-2.3854 -0.6803 -0.1399  0.5141  4.3937 

Random effects:
 Groups      Name        Variance  Std.Dev.
 mosquito_ID (Intercept) 218556845 14784   
 Residual                773727854 27816   
Number of obs: 3356, groups:  mosquito_ID, 224

Fixed effects:
                        Estimate Std. Error       df t value Pr(>|t|)    
(Intercept)             40182.09    2681.86   228.46  14.983   <2e-16 ***
DPI_c                    1565.60     868.50   488.56   1.803   0.0721 .  
oocyst_typeOrange        -953.45    1805.16  3303.19  -0.528   0.5974    
oocyst_typeRed          12124.41    1271.87  3337.58   9.533   <2e-16 ***
total_count              -124.03      97.83   155.17  -1.268   0.2068    
DPI_c:oocyst_typeOrange -2666.28    1036.58  3344.83  -2.572   0.0101 *  
DPI_c:oocyst_typeRed       57.36     718.77  3332.09   0.080   0.9364    
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Correlation of Fixed Effects:
            (Intr) DPI_c  ocys_O ocys_R ttl_cn DPI_:_O
DPI_c       -0.299                                    
ocyst_typOr -0.243 -0.169                             
ocyst_typRd -0.338 -0.270  0.516                      
total_count -0.820  0.445  0.002 -0.005               
DPI_c:cys_O -0.119 -0.427  0.077  0.221  0.015        
DPI_c:cys_R -0.158 -0.602  0.224  0.396 -0.001  0.508 

############# make plots 
##############################################################################
df <- read.csv("merge.size_clean.csv")
 
library(tidyverse)
library(ggplot2)

df$oocyst_type <- factor(df$oocyst_type, levels = c("Green", "Orange", "Red"))
df$cross <- factor(df$cross, levels = c("Cross1", "Cross2"))
df$mosquito_ID <- factor(df$mosquito_ID)
df$DPI <- as.numeric(df$DPI)

# 1) Collapse to mosquito-level means (replicate = mosquito)
mos_level <- df %>%
  group_by(cross, DPI, oocyst_type, mosquito_ID) %>%
  summarise(mean_vol_mos = mean(volume, na.rm = TRUE), .groups = "drop")

# 2) Summarise across mosquitoes: mean ± SE (or 95% CI)
sum_df <- mos_level %>%
  group_by(cross, DPI, oocyst_type) %>%
  summarise(
    n_mos = n(),                         # number of mosquitoes contributing
    mean_volume = mean(mean_vol_mos),
    sd_mos = sd(mean_vol_mos),
    se = sd_mos / sqrt(n_mos),
    .groups = "drop"
  ) %>%
  mutate(
    # Avoid CI issues when n_mos is small
    tcrit = ifelse(n_mos > 1, qt(0.975, df = n_mos - 1), NA_real_),
    ci_low  = mean_volume - tcrit * se,
    ci_high = mean_volume + tcrit * se
  )

# Choose error type: SE or CI
use_ci <- FALSE  # FALSE = SE bars

sum_df <- sum_df %>%
  mutate(
    ymin = ifelse(use_ci & n_mos > 1, ci_low,  mean_volume - se),
    ymax = ifelse(use_ci & n_mos > 1, ci_high, mean_volume + se)
  )

# Colors + shapes
col_map <- c("Green" = "darkgreen", "Orange" = "orange", "Red" = "red")
shape_map <- c("Green" = 16, "Orange" = 17, "Red" = 15)

# Plot: points + error bars + lines
P.size.over.time <- ggplot(sum_df,
                           aes(x = DPI, y = mean_volume,
                               color = oocyst_type, shape = oocyst_type,
                               group = oocyst_type)) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = ymin, ymax = ymax), width = 0.25, linewidth = 0.6) +
  facet_grid(rows = vars(cross), scales = "free_x", space = "free_x") +
  scale_color_manual(values = col_map) +
  scale_shape_manual(values = shape_map) +
  coord_cartesian(ylim = c(0, 80000)) +
  labs(
    x = "Days Post-Infection (DPI)",
    y = expression("Oocyst size ("*mu*m^3*")"),
    color = "Oocyst Type",
    shape = "Oocyst Type"
  ) +
  theme_bw(base_size = 16) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

P.size.over.time


pdf('P.size.over.time_12.28.2025.pdf', width=8, height=6)
P.size.over.time
dev.off()


  ylim(0, 150000) +
  labs(x = "Days Post-Infection (DPI)",
       y = expression("Oocyst size ("*mu*m^3*")"),
       fill = "Oocyst Type") +
  theme_bw(base_size = 16) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
 