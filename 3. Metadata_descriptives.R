#######################################################################
############## Metadata: descriptive statistics & table 1 #############
#######################################################################

# Prepared by: Juliana Hernandez || j.a.hernandezvargas@umcutrecht.nl

### 1. Load libraries
pacman::p_load(rio, tidyverse, dplyr, ggsci, ggpubr, vegan, ggplot2, ggpubr,
               Amelia, lubridate, tableone)

### 2. Custom team for figures 
theme_fig <- function(base_size = 20, base_family = "sans") {
  library(grid)
  library(ggthemes)
  library(stringr)
  (theme_foundation(base_size=base_size, base_family=base_family)
    + theme(plot.title = element_text(face = "bold",
                                      size = rel(0.8), hjust = 0.5),
            text = element_text(),
            panel.background = element_rect(colour = NA),
            plot.background = element_rect(colour = NA),
            panel.border = element_rect(colour = NA),
            axis.title = element_text(face = "bold",size = rel(0.8)),
            axis.title.y = element_text(angle=90,vjust =2),
            axis.title.x = element_text(vjust = -0.2),
            axis.text = element_text(), 
            axis.line = element_line(colour="black"),
            axis.ticks = element_line(),
            panel.grid.major = element_line(colour="#f0f0f0"),
            panel.grid.minor = element_blank(),
            legend.key = element_rect(colour = NA),
            legend.position = "bottom",
            # legend.direction = "horizontal",
            legend.key.size= unit(0.2, "cm"),
            legend.spacing  = unit(0, "cm"),
            # legend.title = element_text(face="italic"),
            plot.margin=unit(c(10,5,5,5),"mm"),
            strip.background=element_rect(colour="#f0f0f0",fill="#f0f0f0"),
            strip.text = element_text(face="bold")
    ))
  
} 

### 3. Set working directory
dir <- "/Volumes/datamanagement-7/Research/CVH/HELIUS-microbiome/E_ResearchData/0_DataPreparation/1_SourceData/"
setwd(dir)

### 4. Load metadata (merged with microbiota information)
ma <- readRDS(str_c(dir, "ProcessedData/metadata_nexfin.RDS"))
mdata <- data.frame(ma)
class(mdata)
names(mdata)
str(mdata)
summary(mdata)
table(mdata$Ethnicity, useNA = "always")
table(mdata$Ethnicity2, useNA = "always")

### 5. Checking the distribution of numerical variables 

normal_plots <- function (data, col) {
  x <- data [, col]
  hist(x, breaks = "FD", col = "skyblue", main = paste("Histogram of", col))
  qqnorm(x, col = "orchid", main = paste("Q-Q plot of", col ))
  boxplot(x, col = "skyblue", border = "blue",  main = paste("Boxplot of", col))
  return(normal_plots)
}

# Extending the function to all numeric variables with a for-loop

par(mfrow = c(1,3)) 
num_vars <- c("Age", "Squash_minutes", "BMI", "SBP", "DBP", "Glucose", "HbA1C", "Chol", "HDL", "LDL", "Trig", 
              "Total_MDS", "aPWV_mean", "cSBP_mean", "cAIx_mean", "bSBP_mean", "PPA_arterio", "PPA_nexfin", "MAP_mean", 
              "Ref_magnitude", "PP_mean", "HR_mean", "ABI", "CKDEPI", "Fibre_Sum")

for (i in num_vars) {
  normal_plots(mdata, i)
}

# Correlation between PPA_arterio and PPA_nexfin
cor.test(ma$PPA_arterio, ma$PPA_nexfin, method = "spearman")
# r = 0.6522

### 6. Descriptive tables

##########################################################################################
######## Paper 2: GM and reflection magnitude (RM) and pulse pressure amplification (PPA)
##########################################################################################

### Table 1 by sex
table1 <- mdata %>% 
  dplyr::select(Age, Sex, Ethnicity2, Marital_status, Education, Occupat_level, 
                Squash_minutes, Curr_smoker, Alcohol_dich, Total_MDS,  Fibre_Sum, 
                SBP, DBP, BMI, HT_WHO, DM, MetSyn, CKDEPI, HbA1C, Chol, HDL, LDL, 
                Trig, Any_LBPmed, DM_med, Lipid_med) %>% 
  CreateTableOne(data=., strata = 'Sex', addOverall = TRUE, test = TRUE)
df <- as.data.frame(print(table1, nonnormal=c("Age", "Squash_minutes", "Total_MDS", 
                                              "BMI","SBP", "DBP", "Fibre_Sum", "CKDEPI", "HbA1C", 
                                              "Chol", "HDL", "LDL","Trig"), 
                          contDigits = 1, noSpaces = TRUE, missing = TRUE))
df$number <- 170-round((as.numeric(df$Missing)/100)*170)
colnames(df) <- gsub("\\.", " ", colnames(df))
print(df)
write.csv(df, file = "/Volumes/datamanagement/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Tables/170625_paper2_table1_sex.csv")


### Table 1.1 by ethnic group
table1.1 <- mdata %>% 
  dplyr::select(Age, Sex, Ethnicity2, Marital_status, Education, Occupat_level, 
                Squash_minutes, Curr_smoker, Alcohol_dich, Total_MDS,  Fibre_Sum, 
                SBP, DBP, BMI, HT_WHO, DM, MetSyn, CKDEPI, HbA1C, Chol, HDL, LDL, 
                Trig, Any_LBPmed, DM_med, Lipid_med)  %>% 
  CreateTableOne(data=., strata = 'Ethnicity2', addOverall = TRUE, test = TRUE)
df_2 <- as.data.frame(print(table1.1, nonnormal=c("Age", "Squash_minutes", "Total_MDS", 
                                                  "BMI","SBP", "DBP", "Fibre_Sum", "CKDEPI", "HbA1C", 
                                                  "Chol", "HDL", "LDL","Trig"), 
                            contDigits = 1, noSpaces = TRUE, missing = TRUE))
df_2$number <- 170-round((as.numeric(df_2$Missing)/100)*170)
colnames(df_2) <- gsub("\\.", " ", colnames(df_2))
print(df_2)
write.csv(df_2, file = "/Volumes/datamanagement/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Tables/170625_paper2_table1_ethnic.csv")

### Table 1.2 by ethnic group, presented separately per sex

# Select the relevant columns
table_men <- mdata %>%
  filter(Sex == "Male") %>% 
  dplyr::select(Age, Ethnicity2, Marital_status, Education, Occupat_level, 
                Squash_minutes, Curr_smoker, Alcohol_dich, Total_MDS, Fibre_Sum, 
                SBP, DBP, BMI, HT_WHO, DM, MetSyn, CKDEPI, HbA1C, Chol, HDL, LDL, 
                Trig, Any_LBPmed, DM_med, Lipid_med) %>%
  CreateTableOne(data = ., strata = 'Ethnicity2', addOverall = TRUE, test = TRUE)

# Convert the table to a data frame for men
df_men <- as.data.frame(print(table_men, 
                              nonnormal = c("Age", "Squash_minutes", "Total_MDS", "BMI", "SBP", "DBP", 
                                            "Fibre_Sum", "CKDEPI", "HbA1C", "Chol", "HDL", "LDL", "Trig"), 
                              contDigits = 1, noSpaces = TRUE, missing = TRUE))

# Separate data by sex for women
table_women <- mdata %>%
  filter(Sex == "Female") %>%
  dplyr::select(Age, Ethnicity2, Marital_status, Education, Occupat_level, 
                Squash_minutes, Curr_smoker, Alcohol_dich, Total_MDS, Fibre_Sum, 
                SBP, DBP, BMI, HT_WHO, DM, MetSyn, CKDEPI, HbA1C, Chol, HDL, LDL, 
                Trig, Any_LBPmed, DM_med, Lipid_med) %>%
  CreateTableOne(data = ., strata = 'Ethnicity2', addOverall = TRUE, test = TRUE)

# Convert the table to a data frame for women
df_women <- as.data.frame(print(table_women, 
                                nonnormal = c("Age", "Squash_minutes", "Total_MDS", "BMI", "SBP", "DBP", 
                                              "Fibre_Sum", "CKDEPI", "HbA1C", "Chol", "HDL", "LDL", "Trig"), 
                                contDigits = 1, noSpaces = TRUE, missing = TRUE))

# Combine tables for men and women
combined_df <- rbind(df_men, df_women)

# Clean up the column names
colnames(combined_df) <- gsub("\\.", " ", colnames(combined_df))
print(combined_df)
write.csv(combined_df, file = "/Volumes/datamanagement/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Tables/170625_paper2_table1_ethnic_sex_combined.csv")

### Table 2. Outcomes by sex

table2 <- mdata %>% 
  dplyr::select(Sex, aPWV_mean, cSBP_mean, cAIx_mean, Ref_magnitude, high_RM, RM_tert, 
                RM_quart, PPA_arterio, low_PPA_arterio, PPA_tert_arterio, PPA_quart_arterio, 
                PPA_nexfin, low_PPA_nexfin, PPA_tert_nexfin, PPA_quart_nexfin, ABI) %>% 
  CreateTableOne(data=., strata = 'Sex', addOverall = TRUE, test = TRUE)
df_4 <- as.data.frame(print(table2, nonnormal = c("aPWV_mean", "cSBP_mean", 
                                                  "cAIx_mean", "Ref_magnitude", 
                                                  "PPA_mean", "PPA_arterio", "PPA_nexfin", "ABI"), 
                            contDigits = 1, noSpaces = TRUE, missing = TRUE))
df_4$number <- 170-round((as.numeric(df_4$Missing)/100)*170)
colnames(df_4) <- gsub("\\.", " ", colnames(df_4))
print(df_4)
write.csv(df_4, file = "/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Tables/170625_paper2_table2_sex.csv")


### Table 2.1. Outcomes by ethnic group

table2.1 <- mdata %>% 
  dplyr::select(Ethnicity2,  aPWV_mean, cSBP_mean, cAIx_mean, Ref_magnitude, high_RM, RM_tert, 
                RM_quart, PPA_arterio, low_PPA_arterio, PPA_tert_arterio, PPA_quart_arterio, 
                PPA_nexfin, low_PPA_nexfin, PPA_tert_nexfin, PPA_quart_nexfin, ABI) %>% 
  CreateTableOne(data=., strata = 'Ethnicity2', addOverall = TRUE, test = TRUE)
df_5 <- as.data.frame(print(table2.1, nonnormal = c("aPWV_mean", "cSBP_mean", 
                                                    "cAIx_mean", "Ref_magnitude", 
                                                    "PPA_mean", "PPA_arterio", "PPA_nexfin", "ABI"), 
                            contDigits = 1, noSpaces = TRUE, missing = TRUE))
df_5$number <- 170-round((as.numeric(df_5$Missing)/100)*170)
colnames(df_5) <- gsub("\\.", " ", colnames(df_5))
print(df_5)
write.csv(df_5, file = "/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Tables/170625_paper2_table2_ethnic.csv")

################################################################################
#### Boxplots to compare RM and PPA distribution by ethnic group and sex
################################################################################

# Reorder Ethnicity factor
mdata$Ethnicity <- factor(mdata$Ethnicity, 
                          levels = unique(mdata$Ethnicity))

# Custom colors for Sex
sex_colors <- c("Male" = "#7B68EE", 
                "Female" = "#3CB371")

# Shared filtered dataset for violin plots
#violin_data <- mdata %>%
# filter(!is.na(PPA_mean), !is.na(Ref_magnitude), !is.na(Sex), !is.na(Ethnicity))

# Violin Plot for RM (legend removed here)
RM_ethnicsex <- ggplot(mdata, aes(x = Sex, y = Ref_magnitude, fill = Sex)) +
  geom_violin(trim = FALSE, alpha = 0.9, color = NA) +
  geom_boxplot(width = 0.15, position = position_dodge(0.9),
               outlier.shape = NA, fill = "white", color = "black", alpha = 0.8) +
  stat_compare_means(comparisons = list(c("Male", "Female")),
                     method = "wilcox.test", label = "p.signif",
                     hide.ns = FALSE, bracket.size = 0.5,
                     tip.length = 0.02, vjust = -0.5) +
  scale_fill_manual(values = sex_colors) +
  labs(y = "RM (%)") +
  facet_wrap(~Ethnicity, scales = "free_x") +
  theme_fig() +
  theme(
    legend.position = "none",
    plot.title = element_blank(),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 11),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "#e5e5e5", size = 0.3),
    panel.grid.minor = element_blank()
  )

# Violin Plot for PPA (legend kept for combining) -- PPA nexfin
PPA_ethnicsex <- ggplot(mdata, aes(x = Sex, y = PPA_nexfin, fill = Sex)) +
  geom_violin(trim = FALSE, alpha = 0.9, color = NA) +
  geom_boxplot(width = 0.15, position = position_dodge(0.9),
               outlier.shape = NA, fill = "white", color = "black", alpha = 0.8) +
  stat_compare_means(comparisons = list(c("Male", "Female")),
                     method = "wilcox.test", label = "p.signif",
                     hide.ns = FALSE, bracket.size = 0.5,
                     tip.length = 0.02, vjust = -0.5) +
  scale_fill_manual(values = sex_colors) +
  labs(y = "PPA", fill = "Sex") +
  facet_wrap(~Ethnicity, scales = "free_x") +
  theme_fig() +
  theme(
    plot.title = element_blank(),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 11),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "#e5e5e5", size = 0.3),
    panel.grid.minor = element_blank()
  )

# Violin Plot for PPA (legend kept for combining) -- PPA arteriograph
PPA_ethnicsex2 <- ggplot(mdata, aes(x = Sex, y = PPA_arterio, fill = Sex)) +
  geom_violin(trim = FALSE, alpha = 0.9, color = NA) +
  geom_boxplot(width = 0.15, position = position_dodge(0.9),
               outlier.shape = NA, fill = "white", color = "black", alpha = 0.8) +
  stat_compare_means(comparisons = list(c("Male", "Female")),
                     method = "wilcox.test", label = "p.signif",
                     hide.ns = FALSE, bracket.size = 0.5,
                     tip.length = 0.02, vjust = -0.5) +
  scale_fill_manual(values = sex_colors) +
  labs(y = "PPA", fill = "Sex") +
  facet_wrap(~Ethnicity, scales = "free_x") +
  theme_fig() +
  theme(
    plot.title = element_blank(),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 11),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "#e5e5e5", size = 0.3),
    panel.grid.minor = element_blank()
  )

# Combine plots (Nexfin)
finalplot1 <- ggarrange(RM_ethnicsex, PPA_ethnicsex + theme(legend.position = "bottom"), 
                        labels = c("A", "B"), 
                        font.label = list(size = 18, face = "bold"),
                        label.x = 0.01, label.y = 0.99,
                        align = "hv", ncol = 2, nrow = 1, 
                        common.legend = TRUE, legend = "bottom")
finalplot1
ggsave("/Volumes/datamanagement-7/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/RMandPPA_by_ethnicity_sex_paper2_nexfin.pdf", finalplot1, device = "pdf", width = 18, height = 9, dpi = 600, units = "in")
ggsave("/Volumes/datamanagement-7/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/RMandPPA_by_ethnicity_sex_paper2_nexfin.jpeg", finalplot1, device = "jpeg", width = 18, height = 9, dpi = 600, units = "in")
ggsave("/Volumes/datamanagement-7/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/RMandPPA_by_ethnicity_sex_paper2_nexfin.tiff", finalplot1, device = "tiff", width = 18, height = 9, dpi = 600, units = "in", compression = "lzw")

# Combine plots (PPA arteriograph)
finalplot2 <- ggarrange(RM_ethnicsex, PPA_ethnicsex2 + theme(legend.position = "bottom"), 
                        labels = c("A", "B"), 
                        font.label = list(size = 18, face = "bold"),
                        label.x = 0.01, label.y = 0.99,
                        align = "hv", ncol = 2, nrow = 1, 
                        common.legend = TRUE, legend = "bottom")
finalplot2
ggsave("/Volumes/datamanagement-7/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/RMandPPA_by_ethnicity_sex_paper2_arterio.pdf", finalplot2, device = "pdf", width = 18, height = 9, dpi = 600, units = "in")
ggsave("/Volumes/datamanagement-7/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/RMandPPA_by_ethnicity_sex_paper2_arterio.jpeg", finalplot2, device = "jpeg", width = 18, height = 9, dpi = 600, units = "in")
ggsave("/Volumes/datamanagement-7/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/RMandPPA_by_ethnicity_sex_paper2_arterio.tiff", finalplot2, device = "tiff", width = 18, height = 9, dpi = 600, units = "in", compression = "lzw")