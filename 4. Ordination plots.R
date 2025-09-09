#######################################################################
############## Ordination plots, diversities & PERMANOVA ##############
#######################################################################

# Prepared by: Juliana Hernandez || j.a.hernandezvargas@umcutrecht.nl

### 1. Load libraries
pacman::p_load(rio, haven, tidyverse, dplyr, ggsci, mixOmics, ggpubr, vegan,
               Amelia, phyloseq, lubridate, ape, pcaMethods, doParallel, missMDA)

### 2. Custom theme for figures 
theme_fig <- function(base_size = 20, base_family = "sans") {
  library(grid)
  library(ggthemes)
  library(stringr)
  
  theme_foundation(base_size = base_size, base_family = base_family) +
    theme(
      plot.title = element_text(face = "bold", size = rel(1.2), hjust = 0.5),
      text = element_text(color = "black", size = base_size),
      panel.background = element_blank(),
      plot.background = element_blank(),
      panel.border = element_blank(),
      axis.title = element_text(face = "bold", size = rel(1.1)),
      axis.title.y = element_text(angle = 90, vjust = 2),
      axis.title.x = element_text(vjust = -0.2),
      axis.text = element_text(size = rel(1)),
      axis.line = element_line(colour = "black", linewidth = 0.4),
      axis.ticks = element_line(linewidth = 0.4),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.key = element_blank(),
      legend.position = "bottom",
      legend.text = element_text(size = rel(1)),
      legend.title = element_text(size = rel(1.1), face = "bold"),
      legend.key.size = unit(0.5, "cm"),
      legend.spacing = unit(0.3, "cm"),
      plot.margin = margin(10, 10, 10, 10),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = rel(1.1))
    )
}

# RM palette 
rm_palette <- c("#DD8452", "#4C72B0", "#117733")

# PPA palette 
ppa_palette <- c("#55A868", "#C44E52", "#E1B000") 

### 3. Set working directory
dir <- "/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/E_ResearchData/0_DataPreparation/1_SourceData/"
setwd(dir)

### 4. Load metadata
tc <- readRDS(str_c(dir, "ProcessedData/phyloseq_rarefied_metadata_nexfin.RDS"))
ma <- readRDS(str_c(dir, "ProcessedData/metadata_nexfin.RDS"))

### 5. Beta diversity: ordination plots

# Setting up parallel processing
num_cores <- detectCores()
registerDoParallel(cores = num_cores)

# Method 1: Calculate Weighted unifrac
wunifrac <- UniFrac(tc, normalized = T, weighted = T, parallel = T)
saveRDS(wunifrac, file = "/Volumes/datamanagement-6/Research/CVH/HELIUS-microbiome/F_DataAnalysis/wunifrac_distance_matrix_paper2.rds")

# PCoA
pcoord <- ape::pcoa(wunifrac, correction = "cailliez")
expl_variance <- pcoord$values$Rel_corr_eig * 100
x_comp <- paste0('Axis.',1)
y_comp <- paste0('Axis.',2)

# Get PCoA coordinates
dfpc <- pcoord$vectors[, c(x_comp, y_comp)]
dfpc <- as.data.frame(dfpc)

# Add metadata / covariates
dfpc$ID <- as.integer(rownames(dfpc))
dfpc <- left_join(dfpc, ma, by = 'ID')

# Plotting the results

# 1) PCoA - reflection magnitude (tertiles)
pu1 <- dfpc %>%
  ggplot(aes(Axis.1, Axis.2, color = RM_tert)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm", size = 0.6) +
  scale_color_lancet(name = "Tertiles RM", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Weighted UniFrac)") +
  theme_fig()
pu1

ggsave("/Volumes/datamanagement/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_RMtert.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_RMtert.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 2) PCoA - pulse pressure amplification (tertiles) ---- Measured with Nexfin
pu2 <- dfpc %>%
  ggplot(aes(Axis.1, Axis.2, color = PPA_tert_nexfin)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm", size = 0.6) +
  scale_color_lancet(name = "Tertiles PPA", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Weighted UniFrac)") +
  theme_fig()
pu2

ggsave("/Volumes/datamanagement/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_PPAtertnexfin.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_PPAtertnexfin.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 3) PCoA - pulse pressure amplification (tertiles) ---- Measured with Arteriograph
pu3 <- dfpc %>%
  ggplot(aes(Axis.1, Axis.2, color = PPA_tert_arterio)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm", size = 0.6) +
  scale_color_lancet(name = "Tertiles PPA", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Weighted UniFrac)") +
  theme_fig()
pu3

ggsave("/Volumes/datamanagement/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_PPAtertarterio.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_PPAtertarterio.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 4) PCoA - reflection magnitude (high vs normal)

pu4 <- dfpc %>%
  ggplot(aes(Axis.1, Axis.2, color = high_RM)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm", size = 0.6) +
  scale_color_manual(values = rm_palette, name = "High RM", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Weighted UniFrac)") +
  theme_fig()

pu4
ggsave("/Volumes/datamanagement/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_RMhigh.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_RMhigh.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 5) PCoA - PPA (low vs normal) --- Nexfin

pu5 <- dfpc %>%
  ggplot(aes(Axis.1, Axis.2, color = low_PPA_nexfin)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm", size = 0.6) +
  scale_color_manual(values = ppa_palette, name = "Low PPA", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Weighted UniFrac)") +
  theme_fig()
pu5
ggsave("/Volumes/datamanagement/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_PPAlownexfin.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_PPAlownexfin.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 6) PCoA - PPA (low vs normal) --- Arteriograph

pu6 <- dfpc %>%
  ggplot(aes(Axis.1, Axis.2, color = low_PPA_arterio)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm", size = 0.6) +
  scale_color_manual(values = ppa_palette, name = "Low PPA", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Weighted UniFrac)") +
  theme_fig()
pu6
ggsave("/Volumes/datamanagement/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_PPAlowarterio.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_PPAlowarterio.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Method 2: Calculate Bray-Curtis distance using the vegan package

#mat <- as(tc@otu_table, 'matrix')
mat <- as.data.frame(t(as.matrix(tc@otu_table)))
bray <- vegan::vegdist(mat, method = 'bray') # Calculate Bray-Curtis dissimilarities
saveRDS(bray, file = "/Volumes/datamanagement-6/Research/CVH/HELIUS-microbiome/F_DataAnalysis/bray_distance_matrix_paper2.rds")

#PCoA
pcoord <- ape::pcoa(bray, correction = "cailliez") 
expl_variance <- pcoord$values$Rel_corr_eig * 100
x_comp <- paste0('Axis.',1)
y_comp <- paste0('Axis.',2)
dbray <- pcoord$vectors[, c(x_comp, y_comp)]
dbray <- as.data.frame(dbray)

# Add metadata / covariates
dbray$ID <- as.integer(rownames(dbray))
dbray <- left_join(dbray, ma, by = 'ID')
head(dbray)

# Plotting the results

# 1) PCoA - RM tertiles --- Nexfin
pb1 <-  dbray  %>% 
  ggplot(aes(Axis.1, Axis.2, color = RM_tert)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm", size = 0.6) +
  scale_color_lancet(name = "Tertiles RM", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Bray-Curtis)") +
  theme_fig()
pb1

ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_RMtert.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_RMtert.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 2) PCoA - PPA tertiles --Nexfin
pb2 <- dbray  %>% 
  ggplot(aes(Axis.1, Axis.2, color = PPA_tert_nexfin)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm", size = 0.6) +
  scale_color_lancet(name = "Tertiles PPA", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Bray-Curtis)") +
  theme_fig()
pb2

ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_PPAtertnexfin.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_PPAtertnexfin.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 3) PCoA - PPA tertiles --Arteriograph
pb3 <- dbray  %>% 
  ggplot(aes(Axis.1, Axis.2, color = PPA_tert_arterio)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm", size = 0.6) +
  scale_color_lancet(name = "Tertiles PPA", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Bray-Curtis)") +
  theme_fig()
pb3

ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_PPAtertarterio.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_PPAtertarterio.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 4) PCoA - reflection magnitude (high vs normal)

pb4 <- dbray %>%
  ggplot(aes(Axis.1, Axis.2, color = high_RM)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm", size = 0.6) +
  scale_color_manual(values = rm_palette, name = "High RM", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Bray-Curtis)") +
  theme_fig()

pb4
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_RMhigh.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_RMhigh.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 5) PCoA - PPA (low vs normal) ---Nexfin

pb5 <- dbray %>%
  ggplot(aes(Axis.1, Axis.2, color = low_PPA_nexfin)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm", size = 0.6) +
  scale_color_manual(values = ppa_palette, name = "Low PPA", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Bray-Curtis)") +
  theme_fig()
pb5
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_PPAlownexfin.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_PPAlownexfin.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 6) PCoA - PPA (low vs normal) ---Arteriograph

pb6 <- dbray %>%
  ggplot(aes(Axis.1, Axis.2, color = low_PPA_arterio)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm", size = 0.6) +
  scale_color_manual(values = ppa_palette, name = "Low PPA", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Bray-Curtis)") +
  theme_fig()
pb6
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_PPAlowarterio.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_PPAlowarterio.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

## PERMANOVA / Adonis
set.seed(1590)
# distance matrix and metadata (df with the outcome / covariates) must have the same sample order as bray distance matrix / distance object
# you can use bray distance or weighted unifrac distance
all(ma$ID == sample_names(tc)) # TRUE

# Sample data to data frame
class(ma)
mb <- sample_data(ma)
mb <- data.frame(mb)
class(mb)
dim(mb)

##################################################################
# Performing Adonis: First for Weighted UniFrac distance
##################################################################

# 1) Tertiles RM - Nexfin
r <- adonis2(wunifrac ~ RM_tert, data = mb, na.action = na.omit) # Unadjusted
r

res <- adonis2(wunifrac ~ Age + Sex + Ethnicity2 + Education + RM_tert, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2 and Education
res 

res2 <- adonis2(wunifrac ~ Age + Sex + Ethnicity2 + Education + Squash_minutes + Curr_smoker +
                  Alcohol_dich + BMI + SBP + DBP + DM + RM_tert, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2, Education, 
# Squash_minutes, Curr_smoker, Alcohol_dich, BMI, SBP, DBP, DM
res2 

## Weighted UniFrac with PERMANOVA annotation
pu1.1 <- dfpc %>% 
  ggplot(aes(Axis.1, Axis.2, color = RM_tert)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm") +
  scale_color_manual(values = rm_palette, name = "Tertiles RM", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Weighted UniFrac)") +
  theme_fig() +
  annotate("text", 
           x = max(dfpc$Axis.1) * 0.8,  
           y = max(dfpc$Axis.2) * 0.9,  
           label = paste0("R² = ", formatC(res2[1, "R2"], digits = 2),
                          ", adj. p = ", formatC(res2[1, "Pr(>F)"], digits = 3)),
           size = 6, fontface = "bold")
pu1.1 

ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_RMtert_permanova.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_RMtert_permanova.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 2) Tertiles PPA ---Nexfin
r <- adonis2(wunifrac ~ PPA_tert_nexfin, data = mb, na.action = na.omit) # Unadjusted
r

res <- adonis2(wunifrac ~ Age + Sex + Ethnicity2 + Education + PPA_tert_nexfin, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2 and Education
res 

res2 <- adonis2(wunifrac ~ Age + Sex + Ethnicity2 + Education + Squash_minutes + Curr_smoker +
                  Alcohol_dich + BMI + SBP + DBP + DM + PPA_tert_nexfin, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2, Education, 
# Squash_minutes, Curr_smoker, Alcohol_dich, BMI, SBP, DBP, DM
res2 

## Weighted UniFrac with PERMANOVA annotation
pu2.1 <- dfpc %>% 
  ggplot(aes(Axis.1, Axis.2, color = PPA_tert_nexfin)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm") +
  scale_color_manual(values = ppa_palette, name = "Tertiles PPA", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Weighted UniFrac)") +
  theme_fig() +
  annotate("text", 
           x = max(dfpc$Axis.1) * 0.8,  
           y = max(dfpc$Axis.2) * 0.9,  
           label = paste0("R² = ", formatC(res2[1, "R2"], digits = 2),
                          ", adj. p = ", formatC(res2[1, "Pr(>F)"], digits = 3)),
           size = 6, fontface = "bold")
pu2.1 

ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_PPAtert_permanova_nexfin.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_PPAtert_permanova_nexfin.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 3) Tertiles PPA --- Arteriograph
r <- adonis2(wunifrac ~ PPA_tert_arterio, data = mb, na.action = na.omit) # Unadjusted
r

res <- adonis2(wunifrac ~ Age + Sex + Ethnicity2 + Education + PPA_tert_arterio, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2 and Education
res 

res2 <- adonis2(wunifrac ~ Age + Sex + Ethnicity2 + Education + Squash_minutes + Curr_smoker +
                  Alcohol_dich + BMI + SBP + DBP + DM + PPA_tert_arterio, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2, Education, 
# Squash_minutes, Curr_smoker, Alcohol_dich, BMI, SBP, DBP, DM
res2 

## Weighted UniFrac with PERMANOVA annotation
pu3.1 <- dfpc %>% 
  ggplot(aes(Axis.1, Axis.2, color = PPA_tert_arterio)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm") +
  scale_color_lancet(name = "Tertiles PPA", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Weighted UniFrac)") +
  theme_fig() +
  annotate("text", 
           x = max(dfpc$Axis.1) * 0.8,  
           y = max(dfpc$Axis.2) * 0.9,  
           label = paste0("R² = ", formatC(res2[1, "R2"], digits = 2),
                          ", adj. p = ", formatC(res2[1, "Pr(>F)"], digits = 3)),
           size = 6, fontface = "bold")
pu3.1 

ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_PPAtert_permanova_arterio.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_PPAtert_permanova_arterio.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 4) RM (High vs normal) - Nexfin
r <- adonis2(wunifrac ~ high_RM, data = mb, na.action = na.omit) # Unadjusted
r

res <- adonis2(wunifrac ~ Age + Sex + Ethnicity2 + Education + high_RM, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2 and Education
res 

res2 <- adonis2(wunifrac ~ Age + Sex + Ethnicity2 + Education + Squash_minutes + Curr_smoker +
                  Alcohol_dich + BMI + SBP + DBP + DM + high_RM, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2, Education, 
# Squash_minutes, Curr_smoker, Alcohol_dich, BMI, SBP, DBP, DM
res2 

## Weighted UniFrac with PERMANOVA annotation
pu4.1 <- dfpc %>% 
  ggplot(aes(Axis.1, Axis.2, color = high_RM)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm") +
  scale_color_manual(values = rm_palette, name = "RM (High vs Normal)", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Weighted UniFrac)") +
  theme_fig() +
  annotate("text", 
           x = max(dfpc$Axis.1) * 0.8,  
           y = max(dfpc$Axis.2) * 0.9,  
           label = paste0("R² = ", formatC(res2[1, "R2"], digits = 2),
                          ", adj. p = ", formatC(res2[1, "Pr(>F)"], digits = 3)),
           size = 6, fontface = "bold")
pu4.1 

ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_RMhigh_permanova.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_RMhigh_permanova.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 5) PPA (Low vs normal) - Nexfin
r <- adonis2(wunifrac ~ low_PPA_nexfin, data = mb, na.action = na.omit) # Unadjusted
r

res <- adonis2(wunifrac ~ Age + Sex + Ethnicity2 + Education + low_PPA_nexfin, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2 and Education
res 

res2 <- adonis2(wunifrac ~ Age + Sex + Ethnicity2 + Education + Squash_minutes + Curr_smoker +
                  Alcohol_dich + BMI + SBP + DBP + DM + low_PPA_nexfin, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2, Education, 
# Squash_minutes, Curr_smoker, Alcohol_dich, BMI, SBP, DBP, DM
res2 

## Weighted UniFrac with PERMANOVA annotation
pu5.1 <- dfpc %>% 
  ggplot(aes(Axis.1, Axis.2, color = low_PPA_nexfin)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm") +
  scale_color_manual(values = ppa_palette, name = "PPA (Low vs Normal)", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Weighted UniFrac)") +
  theme_fig() +
  annotate("text", 
           x = max(dfpc$Axis.1) * 0.8,  
           y = max(dfpc$Axis.2) * 0.9,  
           label = paste0("R² = ", formatC(res2[1, "R2"], digits = 2),
                          ", adj. p = ", formatC(res2[1, "Pr(>F)"], digits = 3)),
           size = 6, fontface = "bold")
pu5.1 

ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_PPAlow_permanova_nexfin.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_PPAlow_permanova_nexfin.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 6) PPA (Low vs normal) - Arteriograph
r <- adonis2(wunifrac ~ low_PPA_arterio, data = mb, na.action = na.omit) # Unadjusted
r

res <- adonis2(wunifrac ~ Age + Sex + Ethnicity2 + Education + low_PPA_arterio, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2 and Education
res 

res2 <- adonis2(wunifrac ~ Age + Sex + Ethnicity2 + Education + Squash_minutes + Curr_smoker +
                  Alcohol_dich + BMI + SBP + DBP + DM + low_PPA_arterio, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2, Education, 
# Squash_minutes, Curr_smoker, Alcohol_dich, BMI, SBP, DBP, DM
res2 

## Weighted UniFrac with PERMANOVA annotation
pu6.1 <- dfpc %>% 
  ggplot(aes(Axis.1, Axis.2, color = low_PPA_arterio)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm") +
  scale_color_manual(values = ppa_palette, name = "PPA (Low vs Normal)", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Weighted UniFrac)") +
  theme_fig() +
  annotate("text", 
           x = max(dfpc$Axis.1) * 0.8,  
           y = max(dfpc$Axis.2) * 0.9,  
           label = paste0("R² = ", formatC(res2[1, "R2"], digits = 2),
                          ", adj. p = ", formatC(res2[1, "Pr(>F)"], digits = 3)),
           size = 6, fontface = "bold")
pu6.1 

ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_PPAlow_permanova_arterio.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_WeightedUnifrac_PPAlow_permanova_arterio.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

#################################
# Now for Bray Curtis distance
#################################

# 1) Tertiles RM - Nexfin
r <- adonis2(bray ~ RM_tert, data = mb, na.action = na.omit) # Unadjusted
r

res <- adonis2(bray ~ Age + Sex + Ethnicity2 + Education + RM_tert, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2 and Education
res 

res2 <- adonis2(bray ~ Age + Sex + Ethnicity2 + Education + Squash_minutes + Curr_smoker +
                  Alcohol_dich + BMI + SBP + DBP + DM + RM_tert, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2, Education, 
# Squash_minutes, Curr_smoker, Alcohol_dich, BMI, SBP, DBP, DM
res2 

## Bray Curtis with PERMANOVA annotation
pb1.1 <- dbray %>% 
  ggplot(aes(Axis.1, Axis.2, color = RM_tert)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm") +
  scale_color_manual(values = rm_palette, name = "Tertiles RM", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Bray Curtis)") +
  theme_fig() +
  annotate("text", 
           x = max(dbray$Axis.1) * 0.8,  
           y = max(dbray$Axis.2) * 0.9,  
           label = paste0("R² = ", formatC(res2[1, "R2"], digits = 2),
                          ", adj. p = ", formatC(res2[1, "Pr(>F)"], digits = 3)),
           size = 6, fontface = "bold")
pb1.1 

ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_RMtert_permanova.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_RMtert_permanova.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 2) Tertiles PPA ---Nexfin
r <- adonis2(bray ~ PPA_tert_nexfin, data = mb, na.action = na.omit) # Unadjusted
r

res <- adonis2(bray ~ Age + Sex + Ethnicity2 + Education + PPA_tert_nexfin, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2 and Education
res 

res2 <- adonis2(bray ~ Age + Sex + Ethnicity2 + Education + Squash_minutes + Curr_smoker +
                  Alcohol_dich + BMI + SBP + DBP + DM + PPA_tert_nexfin, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2, Education, 
# Squash_minutes, Curr_smoker, Alcohol_dich, BMI, SBP, DBP, DM
res2 

## Bray Curtis with PERMANOVA annotation
pb2.1 <- dbray %>% 
  ggplot(aes(Axis.1, Axis.2, color = PPA_tert_nexfin)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm") +
  scale_color_manual(values = ppa_palette, name = "Tertiles PPA", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Bray Curtis)") +
  theme_fig() +
  annotate("text", 
           x = max(dbray$Axis.1) * 0.8,  
           y = max(dbray$Axis.2) * 0.9,  
           label = paste0("R² = ", formatC(res2[1, "R2"], digits = 2),
                          ", adj. p = ", formatC(res2[1, "Pr(>F)"], digits = 3)),
           size = 6, fontface = "bold")
pb2.1 

ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_PPAtert_permanova_nexfin.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_PPAtert_permanova_nexfin.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 3) Tertiles PPA --- Arteriograph
r <- adonis2(bray ~ PPA_tert_arterio, data = mb, na.action = na.omit) # Unadjusted
r

res <- adonis2(bray ~ Age + Sex + Ethnicity2 + Education + PPA_tert_arterio, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2 and Education
res 

res2 <- adonis2(bray ~ Age + Sex + Ethnicity2 + Education + Squash_minutes + Curr_smoker +
                  Alcohol_dich + BMI + SBP + DBP + DM + PPA_tert_arterio, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2, Education, 
# Squash_minutes, Curr_smoker, Alcohol_dich, BMI, SBP, DBP, DM
res2 

## Bray Curtis with PERMANOVA annotation
pb3.1 <- dbray %>% 
  ggplot(aes(Axis.1, Axis.2, color = PPA_tert_arterio)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm") +
  scale_color_lancet(name = "Tertiles PPA", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Bray Curtis)") +
  theme_fig() +
  annotate("text", 
           x = max(dbray$Axis.1) * 0.8,  
           y = max(dbray$Axis.2) * 0.9,  
           label = paste0("R² = ", formatC(res2[1, "R2"], digits = 2),
                          ", adj. p = ", formatC(res2[1, "Pr(>F)"], digits = 3)),
           size = 6, fontface = "bold")
pb3.1 

ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_PPAtert_permanova_arterio.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_PPAtert_permanova_arterio.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 4) RM (High vs normal) - Nexfin
r <- adonis2(bray ~ high_RM, data = mb, na.action = na.omit) # Unadjusted
r

res <- adonis2(bray ~ Age + Sex + Ethnicity2 + Education + high_RM, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2 and Education
res 

res2 <- adonis2(bray ~ Age + Sex + Ethnicity2 + Education + Squash_minutes + Curr_smoker +
                  Alcohol_dich + BMI + SBP + DBP + DM + high_RM, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2, Education, 
# Squash_minutes, Curr_smoker, Alcohol_dich, BMI, SBP, DBP, DM
res2 

## Bray Curtis with PERMANOVA annotation
pb4.1 <- dbray %>% 
  ggplot(aes(Axis.1, Axis.2, color = high_RM)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm") +
  scale_color_manual(values = rm_palette, name = "RM (High vs Normal)", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Bray Curtis)") +
  theme_fig() +
  annotate("text", 
           x = max(dbray$Axis.1) * 0.8,  
           y = max(dbray$Axis.2) * 0.9,  
           label = paste0("R² = ", formatC(res2[1, "R2"], digits = 2),
                          ", adj. p = ", formatC(res2[1, "Pr(>F)"], digits = 3)),
           size = 6, fontface = "bold")
pb4.1 

ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_RMhigh_permanova.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_RMhigh_permanova.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 5) PPA (Low vs normal) - Nexfin
r <- adonis2(bray ~ low_PPA_nexfin, data = mb, na.action = na.omit) # Unadjusted
r

res <- adonis2(bray ~ Age + Sex + Ethnicity2 + Education + low_PPA_nexfin, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2 and Education
res 

res2 <- adonis2(bray ~ Age + Sex + Ethnicity2 + Education + Squash_minutes + Curr_smoker +
                  Alcohol_dich + BMI + SBP + DBP + DM + low_PPA_nexfin, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2, Education, 
# Squash_minutes, Curr_smoker, Alcohol_dich, BMI, SBP, DBP, DM
res2 

## Bray Curtis with PERMANOVA annotation
pb5.1 <- dbray %>% 
  ggplot(aes(Axis.1, Axis.2, color = low_PPA_nexfin)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm") +
  scale_color_manual(values = ppa_palette, name = "PPA (Low vs Normal)", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Bray Curtis)") +
  theme_fig() +
  annotate("text", 
           x = max(dbray$Axis.1) * 0.8,  
           y = max(dbray$Axis.2) * 0.9,  
           label = paste0("R² = ", formatC(res2[1, "R2"], digits = 2),
                          ", adj. p = ", formatC(res2[1, "Pr(>F)"], digits = 3)),
           size = 6, fontface = "bold")
pb5.1 

ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_PPAlow_permanova_nexfin.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_PPAlow_permanova_nexfin.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# 6) PPA (Low vs normal) - Arteriograph
r <- adonis2(bray ~ low_PPA_arterio, data = mb, na.action = na.omit) # Unadjusted
r

res <- adonis2(bray ~ Age + Sex + Ethnicity2 + Education + low_PPA_arterio, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2 and Education
res 

res2 <- adonis2(bray ~ Age + Sex + Ethnicity2 + Education + Squash_minutes + Curr_smoker +
                  Alcohol_dich + BMI + SBP + DBP + DM + low_PPA_arterio, data = mb, na.action = na.omit) # Adjusted by Age, Sex, Ethnicity2, Education, 
# Squash_minutes, Curr_smoker, Alcohol_dich, BMI, SBP, DBP, DM
res2 

## Bray Curtis with PERMANOVA annotation
pb6.1 <- dbray %>% 
  ggplot(aes(Axis.1, Axis.2, color = low_PPA_arterio)) +
  geom_point(size = 2.5, alpha = 0.9) +
  stat_ellipse(type = "norm") +
  scale_color_manual(values = ppa_palette, name = "PPA (Low vs Normal)", na.translate = FALSE) +
  xlab(paste0("PCo1 (", round(expl_variance[1], 1), "%)")) +
  ylab(paste0("PCo2 (", round(expl_variance[2], 1), "%)")) +
  ggtitle("PCoA (Bray Curtis)") +
  theme_fig() +
  annotate("text", 
           x = max(dbray$Axis.1) * 0.8,  
           y = max(dbray$Axis.2) * 0.9,  
           label = paste0("R² = ", formatC(res2[1, "R2"], digits = 2),
                          ", adj. p = ", formatC(res2[1, "Pr(>F)"], digits = 3)),
           size = 6, fontface = "bold")
pb6.1 

ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_PPAlow_permanova_arterio.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/PCoA_BrayCurtis_PPAlow_permanova_arterio.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

### 6. Alpha diversity: Within variability

## Shannon index
# Transpose OTU table
otu_t <- as.data.frame(t(as.matrix(tc@otu_table)))
shannon <- vegan::diversity(otu_t, index = 'shannon')
df_shan <- data.frame(ID = as.integer(names(shannon)), shannon = shannon)
df_shan <- left_join(df_shan, ma, by = "ID")

# Graph 1: RM tertiles
df_shan_filtered <- df_shan %>%
  filter(!is.na(RM_tert))

max_y <- max(df_shan_filtered$shannon, na.rm = TRUE)
ps1<- ggplot(data = df_shan_filtered, aes(x = RM_tert, y = shannon, fill = RM_tert)) +
  geom_violin() +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  scale_fill_manual (name = "Tertiles RM", values = rm_palette) +
  labs(title = "Alpha diversity (Shannon)", y = "Shannon index", x = "Tertiles RM") +
  stat_compare_means(method = "kruskal.test", label.x = 1.8, label.y = max_y * 1.1, size = 6, fontface = "bold") +
  guides (fill = "none")
ps1
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Shannon_RMtert.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Shannon_RMtert.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Graph 2: PPA tertiles ---- Nexfin
df_shan_filtered <- df_shan %>%
  filter(!is.na(PPA_tert_nexfin))

max_y <- max(df_shan_filtered$shannon, na.rm = TRUE)
ps2 <- ggplot(data = df_shan_filtered, aes(x = PPA_tert_nexfin, y = shannon, fill = PPA_tert_nexfin)) +
  geom_violin() +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  scale_fill_manual (name = "Tertiles PPA", values = ppa_palette) +
  labs(title = "Alpha diversity (Shannon)", y = "Shannon index", x = "Tertiles PPA") +
  stat_compare_means(method = "kruskal.test", label.x = 1.8, label.y = max_y * 1.1, size = 6, fontface = "bold") +
  guides (fill = "none")
ps2
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Shannon_PPAtert_nexfin.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Shannon_PPAtert_nexfin.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Graph 3: PPA tertiles ---- Arteriograph
df_shan_filtered <- df_shan %>%
  filter(!is.na(PPA_tert_arterio))

max_y <- max(df_shan_filtered$shannon, na.rm = TRUE)
ps3 <- ggplot(data = df_shan_filtered, aes(x = PPA_tert_arterio, y = shannon, fill = PPA_tert_arterio)) +
  geom_violin() +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  scale_fill_manual (name = "Tertiles PPA", values = ppa_palette) +
  labs(title = "Alpha diversity (Shannon)", y = "Shannon index", x = "Tertiles PPA") +
  stat_compare_means(method = "kruskal.test", label.x = 1.8, label.y = max_y * 1.1, size = 6, fontface = "bold") +
  guides (fill = "none")
ps3
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Shannon_PPAtert_arterio.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Shannon_PPAtert_arterio.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Graph 4: RM (high vs normal)
df_shan_filtered <- df_shan %>%
  filter(!is.na(high_RM))

max_y <- max(df_shan_filtered$shannon, na.rm = TRUE)
ps4 <- ggplot(data = df_shan_filtered, aes(x = high_RM, y = shannon, fill = high_RM)) +
  geom_violin() +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  labs(title = "Alpha diversity (Shannon)", y = "Shannon index", x = "") +
  scale_fill_manual (values = rm_palette, name = "RM (High vs Normal)") +
  stat_compare_means(method = "wilcox.test", label.x = 1.5, label.y = max_y * 1.1, size = 6, fontface = "bold")
ps4
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Shannon_RMhigh.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Shannon_RMhigh.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Graph 5: PPA (low vs normal) ------- Nexfin
df_shan_filtered <- df_shan %>%
  filter(!is.na(low_PPA_nexfin))

max_y <- max(df_shan_filtered$shannon, na.rm = TRUE)
ps5 <- ggplot(data = df_shan_filtered, aes(x = low_PPA_nexfin, y = shannon, fill = low_PPA_nexfin)) +
  geom_violin() +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  scale_fill_lancet() +
  labs(title = "Alpha diversity (Shannon)", y = "Shannon index", x = "") +
  scale_fill_manual (values = ppa_palette, name = "PPA (Low vs Normal)") +
  stat_compare_means(method = "wilcox.test", label.x = 1.5, label.y = max_y * 1.1, size = 6, fontface = "bold")
ps5
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Shannon_PPAlow_nexfin.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Shannon_PPAlow_nexfin.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Graph 6: PPA (low vs normal) ------- Nexfin
df_shan_filtered <- df_shan %>%
  filter(!is.na(low_PPA_arterio))

max_y <- max(df_shan_filtered$shannon, na.rm = TRUE)
ps6 <- ggplot(data = df_shan_filtered, aes(x = low_PPA_arterio, y = shannon, fill = low_PPA_arterio)) +
  geom_violin() +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  scale_fill_lancet() +
  labs(title = "Alpha diversity (Shannon)", y = "Shannon index", x = "") +
  scale_fill_manual (values = ppa_palette, name = "PPA (Low vs Normal)") +
  stat_compare_means(method = "wilcox.test", label.x = 1.5, label.y = max_y * 1.1, size = 6, fontface = "bold")
ps6
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Shannon_PPAlow_arterio.pdf", device = "pdf", width = 9, height = 7, dpi = 800)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Shannon_PPAlow_arterio.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")


## Richness (ASV / Species)
richness <- vegan::specnumber(otu_t)
dfveg <- data.frame(ID = as.integer(names(richness)), richness = richness)
dfveg <- left_join(dfveg, ma, by = "ID")

# Graph 1: RM tertiles

df_veg_filtered <- dfveg %>%
  filter(!is.na(RM_tert))
max_y <- max(df_veg_filtered$richness, na.rm = TRUE)

pr1 <- ggplot(data = df_veg_filtered, aes(x = RM_tert, y = richness, fill = RM_tert)) +
  geom_violin()+
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  scale_fill_manual(name = "Tertiles RM", values = rm_palette) +
  labs(title = "Species richness", y = "Number of species", x = "Tertiles RM") +
  stat_compare_means(method = "kruskal.test", label.x = 1.8, label.y = max_y * 1.1, size = 6, fontface = "bold") +
  guides (fill = "none")
pr1
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Richness_RMtert.pdf", device = "pdf", width = 9, height = 7)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Richness_RMtert.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Graph 2: PPA tertiles - Nexfin

df_veg_filtered <- dfveg %>%
  filter(!is.na(PPA_tert_nexfin))
max_y <- max(df_veg_filtered$richness, na.rm = TRUE)

pr2 <- ggplot(data = df_veg_filtered, aes(x = PPA_tert_nexfin, y = richness, fill = PPA_tert_nexfin)) +
  geom_violin()+
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  scale_fill_manual (name = "Tertiles PPA", values = ppa_palette) +
  labs(title = "Species richness", y = "Number of species", x = "Tertiles PPA") +
  stat_compare_means(method = "kruskal.test", label.x = 1.8, label.y = max_y * 1.1, size = 6, fontface = "bold") +
  guides (fill = "none")
pr2
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Richness_PPAtert_nexfin.pdf", device = "pdf", width = 9, height = 7)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Richness_PPAtert_nexfin.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Graph 3: PPA tertiles - Arteriograph

df_veg_filtered <- dfveg %>%
  filter(!is.na(PPA_tert_arterio))
max_y <- max(df_veg_filtered$richness, na.rm = TRUE)

pr3 <- ggplot(data = df_veg_filtered, aes(x = PPA_tert_arterio, y = richness, fill = PPA_tert_arterio)) +
  geom_violin()+
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  scale_fill_lancet() +
  labs(title = "Species richness", y = "Number of species", x = "") +
  scale_fill_manual (name = "Tertiles PPA", values = ppa_palette) +
  stat_compare_means(method = "kruskal.test", label.x = 1.8, label.y = max_y * 1.1, size = 6, fontface = "bold")
pr3
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Richness_PPAtert_arterio.pdf", device = "pdf", width = 9, height = 7)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Richness_PPAtert_arterio.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Graph 4: RM (high vs normal)

df_veg_filtered <- dfveg %>%
  filter(!is.na(high_RM))
max_y <- max(df_veg_filtered$richness, na.rm = TRUE)

pr4 <- ggplot(data = df_veg_filtered, aes(x = high_RM, y = richness, fill = high_RM)) +
  geom_violin()+
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  scale_fill_lancet() +
  labs(title = "Species richness", y = "Number of species", x = "") +
  scale_fill_manual (values = rm_palette, name = "RM (High vs Normal)") +
  stat_compare_means(method = "wilcox.test", label.x = 1.5, label.y = max_y * 1.1, size = 6, fontface = "bold")
pr4
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Richness_RMhigh.pdf", device = "pdf", width = 9, height = 7)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Richness_RMhigh.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Graph 5: PPA (low vs normal) ---- Nexfin

df_veg_filtered <- dfveg %>%
  filter(!is.na(low_PPA_nexfin))
max_y <- max(df_veg_filtered$richness, na.rm = TRUE)

pr5 <- ggplot(data = df_veg_filtered, aes(x = low_PPA_nexfin, y = richness, fill = low_PPA_nexfin)) +
  geom_violin()+
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  scale_fill_lancet() +
  labs(title = "Species richness", y = "Number of species", x = "") +
  scale_fill_manual (values = rm_palette, name = "PPA (Low vs Normal)") +
  stat_compare_means(method = "wilcox.test", label.x = 1.5, label.y = max_y * 1.1, size = 6, fontface = "bold")
pr5
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Richness_PPAlow_nexfin.pdf", device = "pdf", width = 9, height = 7)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Richness_PPAlow_nexfin.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Graph 6: PPA (low vs normal) ---- Arteriograph

df_veg_filtered <- dfveg %>%
  filter(!is.na(low_PPA_arterio))
max_y <- max(df_veg_filtered$richness, na.rm = TRUE)

pr6 <- ggplot(data = df_veg_filtered, aes(x = low_PPA_arterio, y = richness, fill = low_PPA_arterio)) +
  geom_violin()+
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  scale_fill_lancet() +
  labs(title = "Species richness", y = "Number of species", x = "") +
  scale_fill_manual (values = ppa_palette, name = "PPA (Low vs Normal)") +
  stat_compare_means(method = "wilcox.test", label.x = 1.5, label.y = max_y * 1.1, size = 6, fontface = "bold")
pr6
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Richness_PPAlow_arterio.pdf", device = "pdf", width = 9, height = 7)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Richness_PPAlow_arterio.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")


# Faith's PD
faith <- picante::pd(otu_t, tree = tc@phy_tree)
dffai <- as.data.frame(faith)
dffai$ID <- as.integer(rownames(faith))
dffai <- left_join(dffai, ma, by = "ID")

# Graph 1: RM tertiles

dffai_filtered <- dffai %>%
  filter(!is.na(RM_tert))
max_y <- max(dffai_filtered$PD, na.rm = TRUE)

pf1 <- ggplot(data = dffai_filtered, aes(x = RM_tert, y = PD, fill = RM_tert)) +
  geom_violin()+
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  scale_fill_manual (name = "Tertiles RM", values = rm_palette) +
  labs(title = "Faith's phylogenetic diversity", y = "Faith's PD", x = "Tertiles RM") +
  stat_compare_means(method = "kruskal.test", label.x = 1.8, label.y = max_y * 1.1, size = 6, fontface = "bold") +
  guides (fill = "none")
pf1
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Faiths_RMtert.pdf", device = "pdf", width = 9, height = 7)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Faiths_RMtert.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Graph 2: PPA tertiles - Nexfin

dffai_filtered <- dffai %>%
  filter(!is.na(PPA_tert_nexfin))
max_y <- max(dffai_filtered$PD, na.rm = TRUE)

pf2 <- ggplot(data = dffai_filtered, aes(x = PPA_tert_nexfin, y = PD, fill = PPA_tert_nexfin)) +
  geom_violin()+
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  scale_fill_manual (name = "Tertiles PPA", values = ppa_palette) +
  labs(title = "Faith's phylogenetic diversity", y = "Faith's PD", x = "Tertiles PPA") +
  stat_compare_means(method = "kruskal.test", label.x = 1.8, label.y = max_y * 1.1, size = 6, fontface = "bold") +
  guides (fill = "none")
pf2
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Faiths_PPAtert_nexfin.pdf", device = "pdf", width = 9, height = 7)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Faiths_PPAtert_nexfin.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Graph 3: PPA tertiles - Arteriograph

dffai_filtered <- dffai %>%
  filter(!is.na(PPA_tert_arterio))
max_y <- max(dffai_filtered$PD, na.rm = TRUE)

pf3 <- ggplot(data = dffai_filtered, aes(x = PPA_tert_arterio, y = PD, fill = PPA_tert_arterio)) +
  geom_violin()+
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  scale_fill_lancet() +
  labs(title = "Faith's phylogenetic diversity", y = "Faith's PD", x = "") +
  scale_fill_manual (name = "Tertiles PPA", values = ppa_palette) +
  stat_compare_means(method = "kruskal.test", label.x = 1.8, label.y = max_y * 1.1, size = 6, fontface = "bold")
pf3
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Faiths_PPAtert_arterio.pdf", device = "pdf", width = 9, height = 7)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Faiths_PPAtert_arterio.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Graph 4: RM (high vs normal)

dffai_filtered <- dffai %>%
  filter(!is.na(high_RM))
max_y <- max(dffai_filtered$PD, na.rm = TRUE)

pf4 <- ggplot(data = dffai_filtered, aes(x = high_RM, y = PD, fill = high_RM)) +
  geom_violin()+
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  scale_fill_lancet() +
  labs(title = "Faith's phylogenetic diversity", y = "Faith's PD", x = "") +
  scale_fill_manual (values = rm_palette, name = "RM (high vs normal)") +
  stat_compare_means(method = "wilcox.test", label.x = 1.5, label.y = max_y * 1.1, size = 6, fontface = "bold")
pf4
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Faiths_RMhigh.pdf", device = "pdf", width = 9, height = 7)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Faiths_RMhigh.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Graph 5: PPA (low vs normal) - Nexfin

dffai_filtered <- dffai %>%
  filter(!is.na(low_PPA_nexfin))
max_y <- max(dffai_filtered$PD, na.rm = TRUE)

pf5 <- ggplot(data = dffai_filtered, aes(x = low_PPA_nexfin, y = PD, fill = low_PPA_nexfin)) +
  geom_violin()+
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  scale_fill_lancet() +
  labs(title = "Faith's phylogenetic diversity", y = "Faith's PD", x = "") +
  scale_fill_manual (values = ppa_palette, name = "PPA (low vs normal)") +
  stat_compare_means(method = "wilcox.test", label.x = 1.5, label.y = max_y * 1.1, size = 6, fontface = "bold")
pf5
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Faiths_RMlow_nexfin.pdf", device = "pdf", width = 9, height = 7)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Faiths_RMlow_nexfin.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Graph 6: PPA (low vs normal) - Arteriograph

dffai_filtered <- dffai %>%
  filter(!is.na(low_PPA_arterio))
max_y <- max(dffai_filtered$PD, na.rm = TRUE)

pf6 <- ggplot(data = dffai_filtered, aes(x = low_PPA_arterio, y = PD, fill = low_PPA_arterio)) +
  geom_violin()+
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  theme_fig() + 
  scale_fill_lancet() +
  labs(title = "Faith's phylogenetic diversity", y = "Faith's PD", x = "") +
  scale_fill_manual (values = ppa_palette, name = "PPA (low vs normal)") +
  stat_compare_means(method = "wilcox.test", label.x = 1.5, label.y = max_y * 1.1, size = 6, fontface = "bold")
pf6
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Faiths_RMlow_arterio.pdf", device = "pdf", width = 9, height = 7)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Faiths_RMlow_arterio.tiff", device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Merging alpha (Shannon) and beta diversity (Bray-Curtis) plots for paper 2 -- PPA and RM (tertiles)
ggarrange(ps1, pb1.1, ps2, pb2.1, labels = c("A", "B", "C", "D"), 
          font.label = list(size = 18, face = "bold"),
          label.x = 0.01, label.y = 0.99,
          align = "hv", ncol = 2, nrow = 2)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Alpha_beta_paper2.pdf", device = "pdf", width = 40, height = 20, dpi = 600)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Alpha_beta_paper2.jpeg", device = "jpeg", width = 40, height = 20, dpi = 600)
ggsave("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Alpha_beta_paper2.tiff", device = "tiff", width = 40, height = 20, dpi = 600, units = "in", 
       compression = "lzw")

# Merging Richness, Faith's and WU distance plots for paper 2 -- PPA and RM (tertiles)
ggarrange(pr1, pf1, pu1.1, pr2, pf2, pu2.1, labels = c("A", "B", "C", "D", "E", "F"), 
          font.label = list(size = 18, face = "bold"),
          label.x = 0.01, label.y = 0.99,
          align = "hv", ncol = 3, nrow = 2)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Richness_Faiths_WU_paper2.pdf", device = "pdf", width = 40, height = 20, dpi = 600)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Richness_Faiths_WU_paper2.jpeg", device = "jpeg", width = 40, height = 20, dpi = 600)
ggsave("/Volumes/datamanagement-1/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Richness_Faiths_WU_paper2.tiff", device = "tiff", width = 40, height = 20, dpi = 600, units = "in", 
       compression = "lzw")


