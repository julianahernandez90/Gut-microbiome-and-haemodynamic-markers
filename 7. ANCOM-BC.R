################################################################################
### Analysis of compositions of microbiomes with bias correction (ANCOM-BC) ####
################################################################################

# Prepared by: Juliana Hernandez || j.a.hernandezvargas@umcutrecht.nl

### 1. Install packages and load libraries

# Installing required packages 
#if (!require("BiocManager", quietly = TRUE))
#install.packages("BiocManager")

#BiocManager::install("ANCOMBC", force = T)
#BiocManager::install("microbiome")

# Loading libraries
pacman::p_load(rio, haven, tidyverse, dplyr, phyloseq, microbiome, ANCOMBC, ggsci, mixOmics, ggpubr, readr, patchwork)

### 2. Custom theme for figures 
theme_ancombc <- function(base_size = 20, base_family = "sans") {
  library(grid)
  library(ggthemes)
  library(stringr)
  (theme_foundation(base_size = base_size, base_family = base_family)
    + theme(plot.title = element_text(face = "bold",
                                      size = rel(1.0), hjust = 0.5),
            text = element_text(),
            panel.background = element_rect(colour = NA),
            plot.background = element_rect(colour = NA),
            panel.border = element_rect(colour = NA),
            axis.title = element_text(face = "bold", size = rel(1)),
            axis.title.y = element_text(angle = 90, vjust = 2),
            axis.title.x = element_text(angle = 45, hjust = 1), 
            axis.text = element_text(), 
            axis.line = element_line(colour = "black"),
            axis.ticks = element_line(),
            panel.grid.major = element_line(colour = "#f0f0f0"),
            panel.grid.minor = element_blank(),
            legend.key = element_rect(colour = NA),
            legend.position = "right",
            legend.key.size = unit(0.4, "cm"),
            legend.spacing  = unit(0, "cm"),
            legend.text = element_text(size = rel(0.7)),
            plot.margin = unit(c(10,5,5,5),"mm"),
            strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
            strip.text = element_text(face = "bold")
    ))
  
} 

### 3. Set working directory
dir <- "/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/E_ResearchData/0_DataPreparation/1_SourceData/"
setwd(dir)

output_dir <- "/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/F_DataAnalysis/ANCOM-BC/SignificantResults/"

### 4. Load phyloseq object and metadata
tc <- readRDS(str_c(dir, "ProcessedData/phyloseq_rarefied_metadata_nexfin.RDS"))
ma <- readRDS(str_c(dir, "ProcessedData/metadata_nexfin.RDS"))

### 5. Phyloseq prep

## Subset by groups of interest according to outcomes
tc1 <- subset_samples(tc, high_RM %in% c("Yes", "No")) # RM dicho (high vs normal)
tc2 <- subset_samples(tc, RM_tert %in% c("Low", "Medium", "High")) # RM tertiles
tc3 <- subset_samples(tc, low_PPA_nexfin %in% c("Yes", "No")) # PPA dicho (low vs normal) - Nexfin
tc4 <- subset_samples(tc, PPA_tert_nexfin %in% c("Low", "Medium", "High")) # PPA tertiles Nexfin
tc5 <- subset_samples(tc, low_PPA_arterio %in% c("Yes", "No")) # PPA dicho (low vs normal) - Arteriograph
tc6 <- subset_samples(tc, PPA_tert_arterio %in% c("Low", "Medium", "High")) # PPA tertiles Arteriograph

### 6. Run ANCOM-BC function by outcome and visualize significant results at species level

################################
# a. RM dicho (high vs normal)
################################

# Run ANCOM-BC function

out1 = ancombc2(data = tc1, assay_name = "counts", tax_level = "Species", 
                fix_formula = "Age + Sex + Ethnicity2 + Education + Squash_minutes + 
               Curr_smoker + Alcohol_dich + BMI + SBP + DBP + DM + high_RM",
                p_adj_method = "BH",
                prv_cut = 0.2, lib_cut = 1000, s0_perc = 0.05, group = "high_RM",
                struc_zero = TRUE, neg_lb = TRUE, alpha = 0.05, global = TRUE,
                iter_control = list(tol = 1e-5, max_iter = 100, verbose = FALSE))

res1 = out1$res

# Take a look at the results for RM (high vs normal)
res_rmhigh <- res1[,c("taxon", "lfc_high_RMYes", "se_high_RMYes",
                      "W_high_RMYes", "p_high_RMYes", "q_high_RMYes",
                      "diff_high_RMYes")]
colnames(res_rmhigh) <- c("taxon", "lfc", "se", "W", "p", "q", "diff")

# Nice taxonomy names at species level
res_rmhigh$taxon_clean <- sapply(strsplit(as.character(res_rmhigh$taxon), "_"), function(x) {
  x <- x[!is.na(x) & x != ""]
  n <- length(x)
  na_tail_count <- sum(rev(x) == "NA")
  is_informative <- function(s) grepl("[A-Za-z]", s) && !grepl("^\\d+$", s)
  
  # Full species name (no NA)
  if (na_tail_count == 0 && n >= 2) {
    last_two <- tail(x[sapply(x, is_informative)], 2)
    
    # Check if genus is a special code (e.g., UCG, group, numbers)
    genus <- last_two[1]
    family <- x[grepl("aceae$", x)]
    
    if (length(family) > 0 && grepl("[0-9]|UCG|CAG|group", genus)) {
      return(paste(c(tail(family, 1), last_two), collapse = "_", sep = " "))
    } else {
      return(paste(last_two, collapse = " "))
    }
  }
  
  # One NA — handle special compound names correctly
  if (na_tail_count == 1 && n >= 2) {
    group_idx <- which(grepl("group|UCG|CAG", x))
    family_idx <- which(grepl("aceae$", x))
    
    if (length(family_idx) > 0 && length(group_idx) > 0 && any(family_idx < group_idx)) {
      start_idx <- min(family_idx)
      end_idx <- max(group_idx)
      chunk <- x[start_idx:end_idx]
      
      # Remove repeated family name if it appears twice
      chunk_unique <- chunk[!duplicated(chunk)]
      return(paste0(paste(chunk_unique, collapse = "_"), " spp."))
    }
    
    # Fallback for standard genus
    pre_na <- x[n - 1]
    pre_na2 <- if (n >= 3) x[n - 2] else ""
    
    if (grepl("[0-9]|UCG|CAG|group", pre_na)) {
      return(paste0(pre_na2, "_", pre_na, " spp."))
    } else {
      return(paste0(pre_na, " spp."))
    }
  }
  
  # Two+ NAs — fallback to family only
  if (na_tail_count >= 2) {
    family <- x[grepl("aceae$", x)]
    if (length(family) > 0) {
      return(paste0(tail(family, 1), " spp."))
    }
  }
  
  return("Unknown spp.")
})

res_rmhigh 

# Lets visualize the significant results

res_rmhigh$Direction <- "Positive LFC"
res_rmhigh[res_rmhigh$lfc < 0, "Direction"] <- "Negative LFC"
res_rmhigh_sign <- res_rmhigh[res_rmhigh$diff == TRUE,]

# Reorder taxa based on positive or negative LFC and arrange by absolute values of LFC
res_rmhigh_sign <- res_rmhigh %>%
  filter(diff == TRUE, abs(lfc) > 0.2) %>%
  distinct(taxon_clean, .keep_all = TRUE) %>%
  mutate(Direction = ifelse(lfc < 0, "Negative LFC", "Positive LFC")) %>%
  arrange(Direction, desc(abs(lfc)))
res_rmhigh_sign$taxon_clean <- factor(res_rmhigh_sign$taxon_clean, levels = res_rmhigh_sign$taxon_clean)

# Save significant results to CSV
write.csv(res_rmhigh_sign, file = file.path(output_dir, "RMhigh_species_significant_results.csv"), row.names = FALSE)
write.csv(res_rmhigh_sign, file = file.path(output_dir, "RMhigh_species_significant_results_prev10.csv"), row.names = FALSE)

p_rmhigh = ggplot(data = res_rmhigh_sign,
                  aes(x = taxon_clean, y = lfc, fill = Direction, color = Direction)) +
  geom_bar(stat = "identity", width = 0.7, position = position_dodge(width = 0.4)) +
  geom_errorbar(aes(ymin = lfc - se, ymax = lfc + se), width = 0.2, position = position_dodge(0.7), color = "black") +
  scale_fill_manual(values = c("Positive LFC" = "red", "Negative LFC" = "blue")) +  
  scale_color_manual(values = c("Positive LFC" = "red", "Negative LFC" = "blue")) + 
  labs(x = NULL, y = "Log fold change",
       title = "Log fold changes at species level - RM (High vs. Normal)") +
  theme_minimal() +  
  theme(plot.title = element_text(hjust = 0.5, size = rel(0.8), face = "bold"),
        axis.text.x = element_text(angle = 60, hjust = 1, size = rel(0.8)),
        axis.text.y = element_text(size = rel(0.8)),
        axis.title.y = element_text(size = rel(0.8)),
        legend.position = "right")
p_rmhigh
ggsave(p_rmhigh, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/RMhigh_species.pdf"), device = "pdf", width = 8, height = 4)
ggsave(p_rmhigh, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/RMhigh_species_prev10.pdf"), device = "pdf", width = 8, height = 4)


########################################
# b. PPA dicho (low vs normal) - Nexfin
########################################

# Run ANCOM-BC function

out2 = ancombc2(data = tc3, assay_name = "counts", tax_level = "Species", 
                fix_formula = "Age + Sex + Ethnicity2 + Education + Squash_minutes + 
               Curr_smoker + Alcohol_dich + BMI + SBP + DBP + DM + low_PPA_nexfin",
                p_adj_method = "BH",
                prv_cut = 0.2, lib_cut = 1000, s0_perc = 0.05, group = "low_PPA_nexfin",
                struc_zero = TRUE, neg_lb = TRUE, alpha = 0.05, global = TRUE,
                iter_control = list(tol = 1e-5, max_iter = 100, verbose = FALSE))

res2 = out2$res

# Take a look at the results for PPA (low vs normal)
res_ppalow <- res2[,c("taxon", "lfc_low_PPA_nexfinYes", "se_low_PPA_nexfinYes",
                      "W_low_PPA_nexfinYes", "p_low_PPA_nexfinYes", "q_low_PPA_nexfinYes",
                      "diff_low_PPA_nexfinYes")]
colnames(res_ppalow) <- c("taxon", "lfc", "se", "W", "p", "q", "diff")

# Nice taxonomy names at species level
res_ppalow$taxon_clean <- sapply(strsplit(as.character(res_ppalow$taxon), "_"), function(x) {
  x <- x[!is.na(x) & x != ""]
  n <- length(x)
  na_tail_count <- sum(rev(x) == "NA")
  is_informative <- function(s) grepl("[A-Za-z]", s) && !grepl("^\\d+$", s)
  
  # Full species name (no NA)
  if (na_tail_count == 0 && n >= 2) {
    last_two <- tail(x[sapply(x, is_informative)], 2)
    
    # Check if genus is a special code (e.g., UCG, group, numbers)
    genus <- last_two[1]
    family <- x[grepl("aceae$", x)]
    
    if (length(family) > 0 && grepl("[0-9]|UCG|CAG|group", genus)) {
      return(paste(c(tail(family, 1), last_two), collapse = "_", sep = " "))
    } else {
      return(paste(last_two, collapse = " "))
    }
  }
  
  # One NA — handle special compound names correctly
  if (na_tail_count == 1 && n >= 2) {
    group_idx <- which(grepl("group|UCG|CAG", x))
    family_idx <- which(grepl("aceae$", x))
    
    if (length(family_idx) > 0 && length(group_idx) > 0 && any(family_idx < group_idx)) {
      start_idx <- min(family_idx)
      end_idx <- max(group_idx)
      chunk <- x[start_idx:end_idx]
      
      # Remove repeated family name if it appears twice
      chunk_unique <- chunk[!duplicated(chunk)]
      return(paste0(paste(chunk_unique, collapse = "_"), " spp."))
    }
    
    # Fallback for standard genus
    pre_na <- x[n - 1]
    pre_na2 <- if (n >= 3) x[n - 2] else ""
    
    if (grepl("[0-9]|UCG|CAG|group", pre_na)) {
      return(paste0(pre_na2, "_", pre_na, " spp."))
    } else {
      return(paste0(pre_na, " spp."))
    }
  }
  
  # Two+ NAs — fallback to family only
  if (na_tail_count >= 2) {
    family <- x[grepl("aceae$", x)]
    if (length(family) > 0) {
      return(paste0(tail(family, 1), " spp."))
    }
  }
  
  return("Unknown spp.")
})

res_ppalow 

# Lets visualize the significant results

res_ppalow$Direction <- "Positive LFC"
res_ppalow[res_ppalow$lfc < 0, "Direction"] <- "Negative LFC"
res_ppalow_sign <- res_ppalow[res_ppalow$diff == TRUE,]

# Reorder taxa based on positive or negative LFC and arrange by absolute values of LFC
res_ppalow_sign <- res_ppalow %>%
  filter(diff == TRUE, abs(lfc) > 0.2) %>%
  distinct(taxon_clean, .keep_all = TRUE) %>%
  mutate(Direction = ifelse(lfc < 0, "Negative LFC", "Positive LFC")) %>%
  arrange(Direction, desc(abs(lfc)))
res_ppalow_sign$taxon_clean <- factor(res_ppalow_sign$taxon_clean, levels = res_ppalow_sign$taxon_clean)

# Save significant results to CSV
write.csv(res_ppalow_sign, file = file.path(output_dir, "PPAlowNexfin_species_significant_results.csv"), row.names = FALSE)
write.csv(res_ppalow_sign, file = file.path(output_dir, "PPAlowNexfin_species_significant_results_prev10.csv"), row.names = FALSE)

p_ppalow = ggplot(data = res_ppalow_sign,
                  aes(x = taxon_clean, y = lfc, fill = Direction, color = Direction)) +
  geom_bar(stat = "identity", width = 0.7, position = position_dodge(width = 0.4)) +
  geom_errorbar(aes(ymin = lfc - se, ymax = lfc + se), width = 0.2, position = position_dodge(0.7), color = "black") +
  scale_fill_manual(values = c("Positive LFC" = "red", "Negative LFC" = "blue")) +  
  scale_color_manual(values = c("Positive LFC" = "red", "Negative LFC" = "blue")) + 
  labs(x = NULL, y = "Log fold change",
       title = "Log fold changes at species level - PPA (Low vs. Normal)") +
  theme_minimal() +  
  theme(plot.title = element_text(hjust = 0.5, size = rel(0.8), face = "bold"),
        axis.text.x = element_text(angle = 60, hjust = 1, size = rel(0.8)),
        axis.text.y = element_text(size = rel(0.8)),
        axis.title.y = element_text(size = rel(0.8)),
        legend.position = "right")
p_ppalow
ggsave(p_ppalow, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/PPAlow_species.pdf"), device = "pdf", width = 8, height = 4)
ggsave(p_ppalow, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/PPAlow_species_prev10.pdf"), device = "pdf", width = 8, height = 4)


#######################
# c. RM tertiles
#######################

# Run ANCOM-BC function

out3 = ancombc2(data = tc2, assay_name = "counts", tax_level = "Species", 
                fix_formula = "Age + Sex + Ethnicity2 + Education + Squash_minutes + 
               Curr_smoker + Alcohol_dich + BMI + SBP + DBP + DM + RM_tert",
                p_adj_method = "BH",
                prv_cut = 0.2, lib_cut = 1000, s0_perc = 0.05, group = "RM_tert",
                struc_zero = TRUE, neg_lb = TRUE, alpha = 0.05, global = TRUE,
                iter_control = list(tol = 1e-5, max_iter = 100, verbose = FALSE))

res3 = out3$res

# Take a look at the results for the tertiles of RM  high vs low)
res_RM_tert <- res3[,c("taxon", "lfc_RM_tertHigh", "se_RM_tertHigh",
                       "W_RM_tertHigh", "p_RM_tertHigh", "q_RM_tertHigh",
                       "diff_RM_tertHigh")]
colnames(res_RM_tert) <- c("taxon", "lfc", "se", "W", "p", "q", "diff")


# Nice taxonomy names at species level
res_RM_tert$taxon_clean <- sapply(strsplit(as.character(res_RM_tert$taxon), "_"), function(x) {
  x <- x[!is.na(x) & x != ""]
  n <- length(x)
  na_tail_count <- sum(rev(x) == "NA")
  is_informative <- function(s) grepl("[A-Za-z]", s) && !grepl("^\\d+$", s)
  
  # Full species name (no NA)
  if (na_tail_count == 0 && n >= 2) {
    last_two <- tail(x[sapply(x, is_informative)], 2)
    
    # Check if genus is a special code (e.g., UCG, group, numbers)
    genus <- last_two[1]
    family <- x[grepl("aceae$", x)]
    
    if (length(family) > 0 && grepl("[0-9]|UCG|CAG|group", genus)) {
      return(paste(c(tail(family, 1), last_two), collapse = "_", sep = " "))
    } else {
      return(paste(last_two, collapse = " "))
    }
  }
  
  # One NA — handle special compound names correctly
  if (na_tail_count == 1 && n >= 2) {
    group_idx <- which(grepl("group|UCG|CAG", x))
    family_idx <- which(grepl("aceae$", x))
    
    if (length(family_idx) > 0 && length(group_idx) > 0 && any(family_idx < group_idx)) {
      start_idx <- min(family_idx)
      end_idx <- max(group_idx)
      chunk <- x[start_idx:end_idx]
      
      # Remove repeated family name if it appears twice
      chunk_unique <- chunk[!duplicated(chunk)]
      return(paste0(paste(chunk_unique, collapse = "_"), " spp."))
    }
    
    # Fallback for standard genus
    pre_na <- x[n - 1]
    pre_na2 <- if (n >= 3) x[n - 2] else ""
    
    if (grepl("[0-9]|UCG|CAG|group", pre_na)) {
      return(paste0(pre_na2, "_", pre_na, " spp."))
    } else {
      return(paste0(pre_na, " spp."))
    }
  }
  
  # Two+ NAs — fallback to family only
  if (na_tail_count >= 2) {
    family <- x[grepl("aceae$", x)]
    if (length(family) > 0) {
      return(paste0(tail(family, 1), " spp."))
    }
  }
  
  return("Unknown spp.")
})

res_RM_tert 

# Lets visualize the significant results
res_RM_tert$Direction <- "Positive LFC"
res_RM_tert[res_RM_tert$lfc < 0, "Direction"] <- "Negative LFC"
res_RMtert_sign <- res_RM_tert[res_RM_tert$diff == TRUE,]

# Reorder taxa based on positive or negative LFC and arrange by absolute values of LFC
res_RMtert_sign <- res_RM_tert %>%
  filter(diff == TRUE, abs(lfc) > 0.2) %>%
  distinct(taxon_clean, .keep_all = TRUE) %>%
  mutate(Direction = ifelse(lfc < 0, "Negative LFC", "Positive LFC")) %>%
  arrange(Direction, desc(abs(lfc)))
res_RMtert_sign$taxon_clean <- factor(res_RMtert_sign$taxon_clean, levels = res_RMtert_sign$taxon_clean)

# Save significant results to CSV
write.csv(res_RMtert_sign, file = file.path(output_dir, "RMtertiles_species_significant_results.csv"), row.names = FALSE)
write.csv(res_RMtert_sign, file = file.path(output_dir, "RMtertiles_species_significant_results_prev10.csv"), row.names = FALSE)

# Create the gradient plot for RM tertiles
p_RMtert = ggplot(data = res_RMtert_sign,
                  aes(x = taxon_clean, y = lfc, fill = Direction, color = Direction)) +
  geom_bar(stat = "identity", width = 0.7, position = position_dodge(width = 0.4)) +
  geom_errorbar(aes(ymin = lfc - se, ymax = lfc + se), width = 0.2, position = position_dodge(0.7), color = "black") +
  scale_fill_manual(values = c("Positive LFC" = "red", "Negative LFC" = "blue")) +  
  scale_color_manual(values = c("Positive LFC" = "red", "Negative LFC" = "blue")) + 
  labs(x = NULL, y = "Log fold change",
       title = "Log fold changes at species level - Tertiles RM (high vs low)") +
  theme_minimal() +  
  theme(plot.title = element_text(hjust = 0.5, size = rel(0.8), face = "bold"),
        axis.text.x = element_text(angle = 60, hjust = 1, size = rel(0.8)),
        axis.text.y = element_text(size = rel(0.8)),
        axis.title.y = element_text(size = rel(0.8)),
        legend.position = "right")
p_RMtert

ggsave(p_RMtert, filename = str_c("/Volumes/datamanagement-5/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/RM_species_tert.pdf"), device = "pdf", width = 10, height = 6, units = "in", dpi = 300)
ggsave(p_RMtert, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/RM_species_tert_prev10.pdf"), device = "pdf", width = 10, height = 6, units = "in", dpi = 300)

###########################
# d. PPA tertiles - Nexfin
##########################

# Run ANCOM-BC function

out4 = ancombc2(data = tc4, assay_name = "counts", tax_level = "Species", 
                fix_formula = "Age + Sex + Ethnicity2 + Education + Squash_minutes + 
               Curr_smoker + Alcohol_dich + BMI + SBP + DBP + DM + PPA_tert_nexfin",
                p_adj_method = "BH",
                prv_cut = 0.2, lib_cut = 1000, s0_perc = 0.05, group = "PPA_tert_nexfin",
                struc_zero = TRUE, neg_lb = TRUE, alpha = 0.05, global = TRUE,
                iter_control = list(tol = 1e-5, max_iter = 100, verbose = FALSE))

res4 = out4$res

# Take a look at the results for the tertiles of RM  high vs low)
res_PPA_tert <- res4[,c("taxon", "lfc_PPA_tert_nexfinHigh", "se_PPA_tert_nexfinHigh",
                        "W_PPA_tert_nexfinHigh", "p_PPA_tert_nexfinHigh", "q_PPA_tert_nexfinHigh",
                        "diff_PPA_tert_nexfinHigh")]
colnames(res_PPA_tert) <- c("taxon", "lfc", "se", "W", "p", "q", "diff")


# Nice taxonomy names at species level
res_PPA_tert$taxon_clean <- sapply(strsplit(as.character(res_PPA_tert$taxon), "_"), function(x) {
  x <- x[!is.na(x) & x != ""]
  n <- length(x)
  na_tail_count <- sum(rev(x) == "NA")
  is_informative <- function(s) grepl("[A-Za-z]", s) && !grepl("^\\d+$", s)
  
  # Full species name (no NA)
  if (na_tail_count == 0 && n >= 2) {
    last_two <- tail(x[sapply(x, is_informative)], 2)
    
    # Check if genus is a special code (e.g., UCG, group, numbers)
    genus <- last_two[1]
    family <- x[grepl("aceae$", x)]
    
    if (length(family) > 0 && grepl("[0-9]|UCG|CAG|group", genus)) {
      return(paste(c(tail(family, 1), last_two), collapse = "_", sep = " "))
    } else {
      return(paste(last_two, collapse = " "))
    }
  }
  
  # One NA — handle special compound names correctly
  if (na_tail_count == 1 && n >= 2) {
    group_idx <- which(grepl("group|UCG|CAG", x))
    family_idx <- which(grepl("aceae$", x))
    
    if (length(family_idx) > 0 && length(group_idx) > 0 && any(family_idx < group_idx)) {
      start_idx <- min(family_idx)
      end_idx <- max(group_idx)
      chunk <- x[start_idx:end_idx]
      
      # Remove repeated family name if it appears twice
      chunk_unique <- chunk[!duplicated(chunk)]
      return(paste0(paste(chunk_unique, collapse = "_"), " spp."))
    }
    
    # Fallback for standard genus
    pre_na <- x[n - 1]
    pre_na2 <- if (n >= 3) x[n - 2] else ""
    
    if (grepl("[0-9]|UCG|CAG|group", pre_na)) {
      return(paste0(pre_na2, "_", pre_na, " spp."))
    } else {
      return(paste0(pre_na, " spp."))
    }
  }
  
  # Two+ NAs — fallback to family only
  if (na_tail_count >= 2) {
    family <- x[grepl("aceae$", x)]
    if (length(family) > 0) {
      return(paste0(tail(family, 1), " spp."))
    }
  }
  
  return("Unknown spp.")
})

res_PPA_tert 

# Lets visualize the significant results
res_PPA_tert$Direction <- "Positive LFC"
res_PPA_tert[res_PPA_tert$lfc < 0, "Direction"] <- "Negative LFC"
res_PPAtert_sign <- res_PPA_tert[res_PPA_tert$diff == TRUE,]

# Reorder taxa based on positive or negative LFC and arrange by absolute values of LFC
res_PPAtert_sign <- res_PPA_tert %>%
  filter(diff == TRUE, abs(lfc) > 0.2) %>%
  distinct(taxon_clean, .keep_all = TRUE) %>%
  mutate(Direction = ifelse(lfc < 0, "Negative LFC", "Positive LFC")) %>%
  arrange(Direction, desc(abs(lfc)))
res_PPAtert_sign$taxon_clean <- factor(res_PPAtert_sign$taxon_clean, levels = res_PPAtert_sign$taxon_clean)

# Save significant results to CSV
write.csv(res_PPAtert_sign, file = file.path(output_dir, "PPAtertiles_species_significant_results.csv"), row.names = FALSE)
write.csv(res_PPAtert_sign, file = file.path(output_dir, "PPAtertiles_species_significant_results_prev10.csv"), row.names = FALSE)

# Create the gradient plot for RM tertiles
p_PPAtert = ggplot(data = res_PPAtert_sign,
                   aes(x = taxon_clean, y = lfc, fill = Direction, color = Direction)) +
  geom_bar(stat = "identity", width = 0.7, position = position_dodge(width = 0.4)) +
  geom_errorbar(aes(ymin = lfc - se, ymax = lfc + se), width = 0.2, position = position_dodge(0.7), color = "black") +
  scale_fill_manual(values = c("Positive LFC" = "red", "Negative LFC" = "blue")) +  
  scale_color_manual(values = c("Positive LFC" = "red", "Negative LFC" = "blue")) + 
  labs(x = NULL, y = "Log fold change",
       title = "Log fold changes at species level - Tertiles PPA (high vs low)") +
  theme_minimal() +  
  theme(plot.title = element_text(hjust = 0.5, size = rel(0.8), face = "bold"),
        axis.text.x = element_text(angle = 60, hjust = 1, size = rel(0.8)),
        axis.text.y = element_text(size = rel(0.8)),
        axis.title.y = element_text(size = rel(0.8)),
        legend.position = "right")
p_PPAtert

ggsave(p_PPAtert, filename = str_c("/Volumes/datamanagement/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/PPA_species_tert.pdf"), device = "pdf", width = 10, height = 6, units = "in", dpi = 300)
ggsave(p_PPAtert, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/PPA_species_tert_prev10.pdf"), device = "pdf", width = 10, height = 6, units = "in", dpi = 300)


################################################################################
######## Forest plot to show the results of ANCOM-BC2 models (prev20%) #########
################################################################################

# Load ANCOM-BC2 significant results for all outcomes 
rm_high_spec <- read.csv(file.path(output_dir, "RMhigh_species_significant_results.csv"))
rm_tert_spec <- read.csv(file.path(output_dir, "RMtertiles_species_significant_results.csv"))
ppa_low_spec <- read.csv(file.path(output_dir, "PPAlowNexfin_species_significant_results.csv"))
ppa_tert_spec <- read.csv(file.path(output_dir, "PPAtertiles_species_significant_results.csv"))

##################################
######### Forest plot for RM High
##################################

# Order taxa by effect size for better visualization
rm_high_spec <- rm_high_spec %>%
  filter(taxon_clean != "Unknown spp.") %>%   # ← Removes 'Unknown spp.'
  arrange(desc(lfc)) %>%
  mutate(taxon_clean = factor(taxon_clean, levels = rev(taxon_clean)))

# Plot
fplot_rm <- ggplot(rm_high_spec, aes(x = lfc, y = taxon_clean, color = Direction)) +
  geom_point(size = 2) +
  geom_errorbarh(aes(xmin = lfc - se, xmax = lfc + se, color = Direction), height = 0.3, linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey30", linewidth = 0.5) +
  scale_color_manual(
    values = c("Positive LFC" = "red", "Negative LFC" = "blue")
  ) +
  scale_x_continuous(limits = c(-0.60, 0.60), expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_discrete(expand = expansion(mult = c(0.01, 0.01))) + 
  labs(
    x = "Log Fold Change (LFC) and 95% CI",
    y = " ",
    #title = "Differentially Abundant Species - RM (High vs Normal)"
  ) +
  theme_minimal(base_size = 18) +
  theme(
    axis.text.y = element_text(size = 13, hjust = 1, color = "black", lineheight = 4),
    axis.text.x = element_text(size = 13, color = "black"),
    axis.title.x = element_text(face = "bold", size = 14, margin = margin(t = 10)),
    axis.title.y = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 14),
    panel.grid.major.y = element_line(color = "grey95"),
    panel.grid.minor = element_blank(),
    plot.margin = margin(10, 10, 10, 10)
  )
fplot_rm
ggsave(fplot_rm, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_rm_prev20.pdf"), device = "pdf", width = 10, height = 12, units = "in", dpi = 400)
ggsave(fplot_rm, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_rm_prev20.jpeg"), device = "jpeg", width = 10, height = 12, dpi = 600)
ggsave(fplot_rm, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_rm_prev20.tiff"), device = "tiff", width = 10, height = 12, dpi = 600, units = "in", 
       compression = "lzw")

##############################################
######### Forest plot for PPA (Low vs normal)
##############################################

# Order taxa by effect size for better visualization
ppa_low_spec <- ppa_low_spec %>%
  filter(taxon_clean != "Unknown spp.") %>%   # ← Removes 'Unknown spp.'
  arrange(desc(lfc)) %>%
  mutate(taxon_clean = factor(taxon_clean, levels = rev(taxon_clean)))

# Plot
fplot_ppa <- ggplot(ppa_low_spec, aes(x = lfc, y = taxon_clean, color = Direction)) +
  geom_point(size = 2) +
  geom_errorbarh(aes(xmin = lfc - se, xmax = lfc + se, color = Direction), height = 0.3, linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey30", linewidth = 0.5) +
  scale_color_manual(
    values = c("Positive LFC" = "red", "Negative LFC" = "blue")
  ) +
  scale_x_continuous(limits = c(-0.80, 0.80), expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_discrete(expand = expansion(mult = c(0.01, 0.01))) + 
  labs(
    x = "Log Fold Change (LFC) and 95% CI",
    y = " ",
    #title = "Differentially Abundant Species - PPA (Low vs Normal)"
  ) +
  theme_minimal(base_size = 18) +
  theme(
    axis.text.y = element_text(size = 13, hjust = 1, color = "black", lineheight = 4),
    axis.text.x = element_text(size = 13, color = "black"),
    axis.title.x = element_text(face = "bold", size = 14, margin = margin(t = 10)),
    axis.title.y = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 14),
    panel.grid.major.y = element_line(color = "grey95"),
    panel.grid.minor = element_blank(),
    plot.margin = margin(10, 10, 10, 10)
  )
fplot_ppa
ggsave(fplot_ppa, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_ppa_prev20.pdf"), device = "pdf", width = 10, height = 12, units = "in", dpi = 400)
ggsave(fplot_ppa, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_ppa_prev20.jpeg"), device = "jpeg", width = 10, height = 12, dpi = 600)
ggsave(fplot_ppa, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_ppa_prev20.tiff"), device = "tiff", width = 10, height = 12, dpi = 600, units = "in", 
       compression = "lzw")

#### Merging both plots 
plot_ANCOM_combined <- patchwork::wrap_plots(fplot_rm, fplot_ppa, ncol = 2, guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(
    legend.position = "bottom",
    legend.justification = "center"  # centers the legend horizontally
  )
plot_ANCOM_combined

ggsave(plot_ANCOM_combined, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_PPA_and_RM_prev20.pdf"), device = "pdf", width = 25, height = 20, units = "in", dpi = 400)
ggsave(plot_ANCOM_combined, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_PPA_and_RM_prev20.jpeg"), device = "jpeg", width = 25, height = 20, dpi = 600)
ggsave(plot_ANCOM_combined, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_PPA_and_RM_prev20.tiff"), device = "tiff", width = 25, height = 20, dpi = 600, units = "in", 
       compression = "lzw")

#############################################################################################
###### Extracting names of differentially abundant species for each outcome (prev 20%) ######
#############################################################################################

# Load significant results for RM and PPA binary comparisons
rm_species <- read_csv(file.path(output_dir, "RMhigh_species_significant_results.csv"), show_col_types = FALSE)
ppa_species <- read_csv(file.path(output_dir, "PPAlowNexfin_species_significant_results.csv"), show_col_types = FALSE)

# Load tax table 
tax <- readRDS(str_c(dir, "ProcessedData/tax_table.RDS"))

# Prepare tax table
tax_df <- tax %>%
  rename (OTU_ID = ASV)%>%
  mutate(
    taxon = paste(Kingdom, Phylum, Class, Order, Family, Genus, Species, sep = "_")
  )

# Generate taxon_clean using the same logic as ANCOM-BC results
tax_df$taxon_clean <- sapply(strsplit(as.character(tax_df$taxon), "_"), function(x) {
  x <- x[!is.na(x) & x != ""]
  n <- length(x)
  na_tail_count <- sum(rev(x) == "NA")
  is_informative <- function(s) grepl("[A-Za-z]", s) && !grepl("^\\d+$", s)
  
  if (na_tail_count == 0 && n >= 2) {
    last_two <- tail(x[sapply(x, is_informative)], 2)
    genus <- last_two[1]
    family <- x[grepl("aceae$", x)]
    if (length(family) > 0 && grepl("[0-9]|UCG|CAG|group", genus)) {
      return(paste(c(tail(family, 1), last_two), collapse = "_", sep = " "))
    } else {
      return(paste(last_two, collapse = " "))
    }
  }
  
  if (na_tail_count == 1 && n >= 2) {
    group_idx <- which(grepl("group|UCG|CAG", x))
    family_idx <- which(grepl("aceae$", x))
    if (length(family_idx) > 0 && length(group_idx) > 0 && any(family_idx < group_idx)) {
      start_idx <- min(family_idx)
      end_idx <- max(group_idx)
      chunk <- x[start_idx:end_idx]
      chunk_unique <- chunk[!duplicated(chunk)]
      return(paste0(paste(chunk_unique, collapse = "_"), " spp."))
    }
    pre_na <- x[n - 1]
    pre_na2 <- if (n >= 3) x[n - 2] else ""
    if (grepl("[0-9]|UCG|CAG|group", pre_na)) {
      return(paste0(pre_na2, "_", pre_na, " spp."))
    } else {
      return(paste0(pre_na, " spp."))
    }
  }
  
  if (na_tail_count >= 2) {
    family <- x[grepl("aceae$", x)]
    if (length(family) > 0) {
      return(paste0(tail(family, 1), " spp."))
    }
  }
  
  return("Unknown spp.")
})

# Merge ANCOM-BC2 results with taxonomy tables
rm_species_final <- rm_species %>%
  filter(taxon_clean != "Unknown spp.") %>%
  distinct(taxon_clean, lfc) %>%
  mutate(direction = ifelse(lfc > 0, "Positive", "Negative")) %>%
  left_join(tax_df, by = "taxon_clean") %>%
  filter(!is.na(OTU_ID)) %>%
  transmute(OTU_ID, taxon = taxon_clean, direction) %>%
  arrange(taxon)

ppa_species_final <- ppa_species %>%
  filter(taxon_clean != "Unknown spp.") %>%
  distinct(taxon_clean, lfc) %>%
  mutate(direction = ifelse(lfc > 0, "Positive", "Negative")) %>%
  left_join(tax_df, by = "taxon_clean") %>%
  filter(!is.na(OTU_ID)) %>%
  transmute(OTU_ID, taxon = taxon_clean, direction) %>%
  arrange(taxon)

# Save files
write.table(rm_species_final, file.path(output_dir, "significant_species_RMhigh_prev20.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

write.table(ppa_species_final, file.path(output_dir, "significant_species_PPAlow_prev20.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

################################################################################
######## Forest plot to show the results of ANCOM-BC2 models (prev10%) #########
################################################################################

# Load ANCOM-BC2 significant results for all outcomes 
rm_high_spec <- read.csv(file.path(output_dir, "RMhigh_species_significant_results_prev10.csv"))
rm_tert_spec <- read.csv(file.path(output_dir, "RMtertiles_species_significant_results_prev10.csv"))
ppa_low_spec <- read.csv(file.path(output_dir, "PPAlowNexfin_species_significant_results_prev10.csv"))
ppa_tert_spec <- read.csv(file.path(output_dir, "PPAtertiles_species_significant_results_prev10.csv"))

##################################
######### Forest plot for RM High
##################################

# Order taxa by effect size for better visualization
rm_high_spec <- rm_high_spec %>%
  filter(taxon_clean != "Unknown spp.") %>%   # ← Removes 'Unknown spp.'
  arrange(desc(lfc)) %>%
  mutate(taxon_clean = factor(taxon_clean, levels = rev(taxon_clean)))

# Plot
fplot_rm <- ggplot(rm_high_spec, aes(x = lfc, y = taxon_clean, color = Direction)) +
  geom_point(size = 2) +
  geom_errorbarh(aes(xmin = lfc - se, xmax = lfc + se, color = Direction), height = 0.3, linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey30", linewidth = 0.5) +
  scale_color_manual(
    values = c("Positive LFC" = "red", "Negative LFC" = "blue")
  ) +
  scale_x_continuous(limits = c(-1.00, 1.00), expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_discrete(expand = expansion(mult = c(0.01, 0.01))) + 
  labs(
    x = "Log Fold Change (LFC) and 95% CI",
    y = " ",
    #title = "Differentially Abundant Species - RM (High vs Normal)"
  ) +
  theme_minimal(base_size = 18) +
  theme(
    axis.text.y = element_text(size = 13, hjust = 1, color = "black", lineheight = 4),
    axis.text.x = element_text(size = 13, color = "black"),
    axis.title.x = element_text(face = "bold", size = 14, margin = margin(t = 10)),
    axis.title.y = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 14),
    panel.grid.major.y = element_line(color = "grey95"),
    panel.grid.minor = element_blank(),
    plot.margin = margin(10, 10, 10, 10)
  )
fplot_rm
ggsave(fplot_rm, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_rm_prev10.pdf"), device = "pdf", width = 10, height = 12, units = "in", dpi = 400)
ggsave(fplot_rm, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_rm_prev10.jpeg"), device = "jpeg", width = 10, height = 12, dpi = 600)
ggsave(fplot_rm, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_rm_prev10.tiff"), device = "tiff", width = 10, height = 12, dpi = 600, units = "in", 
       compression = "lzw")

##############################################
######### Forest plot for PPA (Low vs normal)
##############################################

# Order taxa by effect size for better visualization
ppa_low_spec <- ppa_low_spec %>%
  filter(taxon_clean != "Unknown spp.") %>%   # ← Removes 'Unknown spp.'
  arrange(desc(lfc)) %>%
  mutate(taxon_clean = factor(taxon_clean, levels = rev(taxon_clean)))

# Plot
fplot_ppa <- ggplot(ppa_low_spec, aes(x = lfc, y = taxon_clean, color = Direction)) +
  geom_point(size = 2) +
  geom_errorbarh(aes(xmin = lfc - se, xmax = lfc + se, color = Direction), height = 0.3, linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey30", linewidth = 0.5) +
  scale_color_manual(
    values = c("Positive LFC" = "red", "Negative LFC" = "blue")
  ) +
  scale_x_continuous(limits = c(-0.80, 0.80), expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_discrete(expand = expansion(mult = c(0.01, 0.01))) + 
  labs(
    x = "Log Fold Change (LFC) and 95% CI",
    y = " ",
    #title = "Differentially Abundant Species - PPA (Low vs Normal)"
  ) +
  theme_minimal(base_size = 18) +
  theme(
    axis.text.y = element_text(size = 13, hjust = 1, color = "black", lineheight = 4),
    axis.text.x = element_text(size = 13, color = "black"),
    axis.title.x = element_text(face = "bold", size = 14, margin = margin(t = 10)),
    axis.title.y = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 14),
    panel.grid.major.y = element_line(color = "grey95"),
    panel.grid.minor = element_blank(),
    plot.margin = margin(10, 10, 10, 10)
  )
fplot_ppa
ggsave(fplot_ppa, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_ppa_prev10.pdf"), device = "pdf", width = 10, height = 12, units = "in", dpi = 400)
ggsave(fplot_ppa, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_ppa_prev10.jpeg"), device = "jpeg", width = 10, height = 12, dpi = 600)
ggsave(fplot_ppa, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_ppa_prev10.tiff"), device = "tiff", width = 10, height = 12, dpi = 600, units = "in", 
       compression = "lzw")

#### Merging both plots 
plot_ANCOM_combined <- patchwork::wrap_plots(fplot_rm, fplot_ppa, ncol = 2, guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(
    legend.position = "bottom",
    legend.justification = "center"  # centers the legend horizontally
  )
plot_ANCOM_combined

ggsave(plot_ANCOM_combined, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_PPA_and_RM_prev10.pdf"), device = "pdf", width = 25, height = 20, units = "in", dpi = 400)
ggsave(plot_ANCOM_combined, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_PPA_and_RM_prev10.jpeg"), device = "jpeg", width = 25, height = 20, dpi = 600)
ggsave(plot_ANCOM_combined, filename = str_c("/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/ANCOM_BC/Forestplot_ANCOM_PPA_and_RM_prev10.tiff"), device = "tiff", width = 25, height = 20, dpi = 600, units = "in", 
       compression = "lzw")


#############################################################################################
###### Extracting names of differentially abundant species for each outcome (prev 10%) ######
#############################################################################################

# Load significant results for RM and PPA binary comparisons
rm_species <- read_csv(file.path(output_dir, "RMhigh_species_significant_results_prev10.csv"), show_col_types = FALSE)
ppa_species <- read_csv(file.path(output_dir, "PPAlowNexfin_species_significant_results_prev10.csv"), show_col_types = FALSE)

# Load tax table 
tax <- readRDS(str_c(dir, "ProcessedData/tax_table.RDS"))

# Prepare tax table
tax_df <- tax %>%
  rename (OTU_ID = ASV)%>%
  mutate(
    taxon = paste(Kingdom, Phylum, Class, Order, Family, Genus, Species, sep = "_")
  )

# Generate taxon_clean using the same logic as ANCOM-BC results
tax_df$taxon_clean <- sapply(strsplit(as.character(tax_df$taxon), "_"), function(x) {
  x <- x[!is.na(x) & x != ""]
  n <- length(x)
  na_tail_count <- sum(rev(x) == "NA")
  is_informative <- function(s) grepl("[A-Za-z]", s) && !grepl("^\\d+$", s)
  
  if (na_tail_count == 0 && n >= 2) {
    last_two <- tail(x[sapply(x, is_informative)], 2)
    genus <- last_two[1]
    family <- x[grepl("aceae$", x)]
    if (length(family) > 0 && grepl("[0-9]|UCG|CAG|group", genus)) {
      return(paste(c(tail(family, 1), last_two), collapse = "_", sep = " "))
    } else {
      return(paste(last_two, collapse = " "))
    }
  }
  
  if (na_tail_count == 1 && n >= 2) {
    group_idx <- which(grepl("group|UCG|CAG", x))
    family_idx <- which(grepl("aceae$", x))
    if (length(family_idx) > 0 && length(group_idx) > 0 && any(family_idx < group_idx)) {
      start_idx <- min(family_idx)
      end_idx <- max(group_idx)
      chunk <- x[start_idx:end_idx]
      chunk_unique <- chunk[!duplicated(chunk)]
      return(paste0(paste(chunk_unique, collapse = "_"), " spp."))
    }
    pre_na <- x[n - 1]
    pre_na2 <- if (n >= 3) x[n - 2] else ""
    if (grepl("[0-9]|UCG|CAG|group", pre_na)) {
      return(paste0(pre_na2, "_", pre_na, " spp."))
    } else {
      return(paste0(pre_na, " spp."))
    }
  }
  
  if (na_tail_count >= 2) {
    family <- x[grepl("aceae$", x)]
    if (length(family) > 0) {
      return(paste0(tail(family, 1), " spp."))
    }
  }
  
  return("Unknown spp.")
})

# Merge ANCOM-BC2 results with taxonomy tables
rm_species_final <- rm_species %>%
  filter(taxon_clean != "Unknown spp.") %>%
  distinct(taxon_clean, lfc) %>%
  mutate(direction = ifelse(lfc > 0, "Positive", "Negative")) %>%
  left_join(tax_df, by = "taxon_clean") %>%
  filter(!is.na(OTU_ID)) %>%
  transmute(OTU_ID, taxon = taxon_clean, direction) %>%
  arrange(taxon)

ppa_species_final <- ppa_species %>%
  filter(taxon_clean != "Unknown spp.") %>%
  distinct(taxon_clean, lfc) %>%
  mutate(direction = ifelse(lfc > 0, "Positive", "Negative")) %>%
  left_join(tax_df, by = "taxon_clean") %>%
  filter(!is.na(OTU_ID)) %>%
  transmute(OTU_ID, taxon = taxon_clean, direction) %>%
  arrange(taxon)

# Save files
write.table(rm_species_final, file.path(output_dir, "significant_species_RMhigh_prev10.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

write.table(ppa_species_final, file.path(output_dir, "significant_species_PPAlow_prev10.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)


