#########################################################
library(HardyWeinberg) 
library(genetics)
library(ggplot2)

##############################################################
######################  Table 2 ##############################
##############################################################
# load data
S.data <- read.csv("Summary.Data_05.20.2025.csv", header=T, sep=",")
S.data$Day <- as.factor(S.data$Day)
> S.data
   ID    Cross Day Red Green Orange Total
1   1 Crosss 1   8  90    66    186   342
2   2 Crosss 1   9 275   402    697  1374
3   3 Crosss 1  10 329   331    504  1164
4   4 Crosss 1  11 123   153    210   486
5   5 Crosss 1  12  59    66     70   195
6   6 Crosss 1  13  10    25     17    52
7   7 Crosss 2   7 654   133    443  1230
8   8 Crosss 2   8 596   100    329  1025
9   9 Crosss 2   9 512    76    274   862
10 10 Crosss 2  10 566    82    197   845
11 11 Crosss 2  11 285    38    116   439
12 12 Crosss 2  12 163    41     57   261
13 13 Crosss 2  13  69    25     25   119
14 14 Crosss 2  14  99    28     19   146

genotype_matrix <- cbind(S.data$Green, S.data$Orange, S.data$Red)
colnames(genotype_matrix) <- c("AA", "AB", "BB")
rownames(genotype_matrix) <- S.data$ID

# 
cross1.Ternary <- HWTernaryPlot(genotype_matrix[c(1:6),], hwcurve=TRUE, vbounds = FALSE, axis = 0, region=1, alpha = 0.05, pch = 21, cex = 0.75, cc = 0, connect = FALSE, curtyp = "dashed", ssf="median", pvaluetype = "selome")
cross2.Ternary <- HWTernaryPlot(genotype_matrix[c(7:14),], hwcurve=TRUE, vbounds = FALSE, axis = 0, region=1, alpha = 0.05, pch = 21, cex = 0.75, cc = 0, connect = FALSE, curtyp = "dashed", ssf="median", pvaluetype = "selome")

# Initialize summary dataframe
summary_df <- data.frame(
  ID = rownames(genotype_matrix),
  AA = genotype_matrix[, "AA"],
  AB = genotype_matrix[, "AB"],
  BB = genotype_matrix[, "BB"],
  Total = rowSums(genotype_matrix),
  HWE_p = NA,
  FIS = NA,
  stringsAsFactors = FALSE
)

# Calculate HWE p-value and FIS using HardyWeinberg functions
for (i in 1:nrow(genotype_matrix)) {
  genos <- genotype_matrix[i, ]

  # Hardy-Weinberg equilibrium test (chi-square)
  hwe_test <- HWChisq(genos, cc = 0, verbose = FALSE)
  summary_df$HWE_p[i] <- hwe_test$pval

  # Inbreeding coefficient
  summary_df$FIS[i] <- round(HWf(genos), 4)
}

# save the summary
write.csv(summary_df, file = "HWE_FIS_summary.csv", row.names = FALSE)

########################################################################
# plot summary: bar plot
library(tidyr)
library(ggplot2)
library(patchwork)

S.data$Red.freq <- S.data$Red/S.data$Total
S.data$Green.freq <- S.data$Green/S.data$Total
S.data$Orange.freq <- S.data$Orange/S.data$Total

oocyst_long <- pivot_longer(
  S.data[,c(2,3,8,9,10)],
  cols = c("Red.freq", "Green.freq", "Orange.freq"),
  names_to = "Type",
  values_to = "Frequency"
)

oocyst_long$Type <- factor(oocyst_long$Type, levels = c('Red.freq', 'Green.freq', 'Orange.freq'))

p.cross1 <- 
  ggplot(oocyst_long[oocyst_long$Cross == "Crosss 1", ], aes(x = Day, y = Frequency, fill = Type)) +
  geom_bar(position="stack", stat="identity", color = "black", alpha = 1, width=.5,size=0.25) +
  scale_fill_manual(values = c("Green.freq" = "green","Orange.freq" = "orange", "Red.freq" = "red")) + 
  labs(x = "Days Post-Infection", y = "Oocyst Proportion", fill = "Oocyst Type") +
  theme_classic()
p.cross1

p.cross2 <- 
  ggplot(oocyst_long[oocyst_long$Cross == "Crosss 2", ], aes(x = Day, y = Frequency, fill = Type)) +
  geom_bar(position="stack", stat="identity", color = "black", alpha = 1, width=.5,size=0.25) +
  scale_fill_manual(values = c("Green.freq" = "green","Orange.freq" = "orange", "Red.freq" = "red")) + 
  labs(x = "Days Post-Infection", y = "Oocyst Proportion", fill = "Oocyst Type") +
  theme_classic()
p.cross2

combined_plot <- p.cross1 + p.cross2 + plot_layout(ncol = 2, widths = c(6, 8))
ggsave("Oocyst.proportion.by.day_05.25.2025.pdf", plot = combined_plot, width = 10, height = 3)


########################################################################
###################### Individual midgut Table S1 ######################
########################################################################

data <- read.csv("RawData.clean.for.analysis_filt0_05.20.2025.csv", header=T, sep=",")
data$Day <- as.factor(data$Day)

genotype_matrix <- cbind(data$Red, data$Orange, data$Green)
colnames(genotype_matrix) <- c("AA", "AB", "BB")
rownames(genotype_matrix) <- data$ID

# Initialize summary dataframe
summary_df <- data.frame(
  ID = rownames(genotype_matrix),
  AA = genotype_matrix[, "AA"],
  AB = genotype_matrix[, "AB"],
  BB = genotype_matrix[, "BB"],
  Total = rowSums(genotype_matrix),
  HWE_p = NA,
  FIS = NA,
  stringsAsFactors = FALSE
)

# Calculate HWE p-value and FIS using HardyWeinberg functions
for (i in 1:nrow(genotype_matrix)) {
  genos <- genotype_matrix[i, ]

  # Hardy-Weinberg equilibrium test (chi-square)
  hwe_test <- HWChisq(genos, cc = 0, verbose = FALSE)
  summary_df$HWE_p[i] <- hwe_test$pval

  # Inbreeding coefficient
  summary_df$FIS[i] <- round(HWf(genos), 4)
}

# save the summary
write.csv(summary_df, file = "HWE_FIS_Individual.midgut.csv", row.names = FALSE)

########################################################################
# plot: Total oocyst per mosquito
Color1.Jan <- data[data$Cross == "Color.F1.Jan.2021", ]

p.C1.Total.oocyst <- ggplot(Color1.Jan, aes(x=Day, y=Total)) + 
        geom_boxplot(fill = "white", color = "black", notch=FALSE, outlier.shape = NA) +
		theme_classic() + scale_fill_brewer(palette="RdBu") +
		geom_jitter(shape=21, color = "black", fill = "grey", position=position_jitter(0.2), size=1.5) +
		labs(x="Days Post-Infection", y = "Oocyst No.")
p.C1.Total.oocyst

p.C1.green <- ggplot(Color1.Jan, aes(x=Day, y=Green)) + 
        geom_boxplot(fill = "white", color = "black", notch=FALSE, outlier.shape = NA) +
		theme_classic() + scale_fill_brewer(palette="RdBu") +
		geom_jitter(shape=21, color = "black", fill = "green", position=position_jitter(0.2), size=1.5) +
		labs(x="Days Post-Infection", y = "Oocyst No.")
p.C1.green

p.C1.red <- ggplot(Color1.Jan, aes(x=Day, y=Red)) + 
        geom_boxplot(fill = "white", color = "black", notch=FALSE, outlier.shape = NA) +
		theme_classic() + scale_fill_brewer(palette="RdBu") +
		geom_jitter(shape=21, color = "black", fill = "red", position=position_jitter(0.2), size=1.5) +
		labs(x="Days Post-Infection", y = "Oocyst No.")
p.C1.red
			
p.C1.orange <- ggplot(Color1.Jan, aes(x=Day, y=Orange)) + 
        geom_boxplot(fill = "white", color = "black", notch=FALSE, outlier.shape = NA) +
		theme_classic() + scale_fill_brewer(palette="RdBu") +
		geom_jitter(shape=21, color = "black", fill = "orange", position=position_jitter(0.2), size=1.5) +
		labs(x="Days Post-Infection", y = "Oocyst No.")
p.C1.orange


Color2.Sep <- data[data$Cross == "Color.F1.Sep.2021", ]

p.C2.Total.oocyst <- ggplot(Color2.Sep, aes(x=Day, y=Total)) + 
        geom_boxplot(fill = "white", color = "black", notch=FALSE, outlier.shape = NA) +
		theme_classic() + scale_fill_brewer(palette="RdBu") +
		geom_jitter(shape=21, color = "black", fill = "grey", position=position_jitter(0.2), size=1.5) +
		labs(x="Days Post-Infection", y = "Oocyst No.")
p.C2.Total.oocyst

p.C2.green <- ggplot(Color2.Sep, aes(x=Day, y=Green)) + 
        geom_boxplot(fill = "white", color = "black", notch=FALSE, outlier.shape = NA) +
		theme_classic() + scale_fill_brewer(palette="RdBu") +
		geom_jitter(shape=21, color = "black", fill = "green", position=position_jitter(0.2), size=1.5) +
		labs(x="Days Post-Infection", y = "Oocyst No.")
p.C2.green

p.C2.red <- ggplot(Color2.Sep, aes(x=Day, y=Red)) + 
        geom_boxplot(fill = "white", color = "black", notch=FALSE, outlier.shape = NA) +
		theme_classic() + scale_fill_brewer(palette="RdBu") +
		geom_jitter(shape=21, color = "black", fill = "red", position=position_jitter(0.2), size=1.5) +
		labs(x="Days Post-Infection", y = "Oocyst No.")
p.C2.red
			
p.C2.orange <- ggplot(Color2.Sep, aes(x=Day, y=Orange)) + 
        geom_boxplot(fill = "white", color = "black", notch=FALSE, outlier.shape = NA) +
		theme_classic() + scale_fill_brewer(palette="RdBu") +
		geom_jitter(shape=21, color = "black", fill = "orange", position=position_jitter(0.2), size=1.5) +
		labs(x="Days Post-Infection", y = "Oocyst No.")
p.C2.orange

library(ggpubr)

pdf('Figure_oocyst.per.mosquito.over.time.pdf', width=12, height=6)
ggarrange(
p.C1.Total.oocyst,p.C1.red, p.C1.green, p.C1.orange,
p.C2.Total.oocyst,p.C2.red, p.C2.green, p.C2.orange,
labels = c("A", "B", "C", "D", "E", "F", "G", "H"),
          ncol = 4, nrow = 2)
dev.off()


##############################################################
#################### Figure 2 ################################
##############################################################
df <- read.csv("Fis.over.time.csv", stringsAsFactors = FALSE)

# Filter and process
df <- df %>%
  mutate(
    DIP = as.numeric(DIP),
    Fis = as.numeric(Fis),
    p = as.numeric(p),
    Total.Oocyst.Count = as.numeric(Total.Oocyst.Count)
  ) %>%
  filter(Total.Oocyst.Count > 10) %>%
  mutate(label = ifelse(p < 0.05, "*", ""))

# Summary stats using standard deviation
summary_df <- df %>%
  group_by(cross, DIP) %>%
  summarise(
    mean_val = mean(Fis, na.rm = TRUE),
    sd_val = sd(Fis, na.rm = TRUE),
    .groups = "drop"
  )

# Merge
df <- df %>%
  left_join(summary_df, by = c("cross", "DIP"))

# Plot with SD error bars
P.Fis <- ggplot(df, aes(x = DIP, y = Fis)) +
  # Jittered individual points
  geom_jitter(shape = 21, fill = "white", color = "black", size = 2.5, width = 0.3, alpha = 0.7) +
  
  # Error bars: mean ± SD in red
  geom_errorbar(aes(y = mean_val, ymin = mean_val - sd_val, ymax = mean_val + sd_val),
                width = 0.3, color = "red", linewidth = 0.75) +
  geom_point(aes(y = mean_val), shape = 21, fill = "red", color = "black", size = 3.5) +
  
  # Large red stars for significant points
  geom_text(aes(label = label), vjust = -1, color = "darkred", size = 5) +

  # Facet by cross with free Y axis
  facet_wrap(~ cross, scales = "free_y") +

  ylim(-1, 1) +
  
  # Labels and theme
  labs(
    x = "Days Post-Infection (DIP)",
    y = "Fis",
    title = "Fis over time by cross",
    subtitle = "White = individual, Red = mean ± SD, '*' = p < 0.05"
  ) +
  theme_classic(base_size = 16)
P.Fis 
  
pdf('Figure_Fis over time.pdf', width=10, height=5)
P.Fis
dev.off()
