################################################################################
##############################  Heatmap  #######################################
################################################################################

# Prepared by: Juliana Hernandez || j.a.hernandezvargas@umcutrecht.nl

### 1. Load libraries
pacman::p_load(
  rio, tidyverse, dplyr, readr, phyloseq, ComplexHeatmap, ggplot2,
  corrplot, corrr, broom, Hmisc, glue, ggsci, ggpubr, ggtext, patchwork,
  purrr, RColorBrewer, aplot, metagMisc, scales, forcats, cowplot, circlize
)

### 2. Set directories
dir <- "/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/E_ResearchData/0_DataPreparation/1_SourceData/"
setwd(dir)

output_fig <- "/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures"
dir.create(output_fig, recursive = TRUE, showWarnings = FALSE)

### 3. Load metadata as a proper data frame and select relevant variables
ma <- readRDS(file.path(dir, "ProcessedData/metadata_nexfin.RDS"))
ma <- data.frame(ma)
ma <- dplyr::select(ma, ID, Age, Sex, Ethnicity2, Education, Squash_minutes, Curr_smoker, Alcohol_dich, 
                    BMI, SBP, DBP, DM, Glucose, Chol, Trig, HDL, LDL, Total_MDS, aPWV_mean, Ref_magnitude, 
                    high_RM, RM_tert, PPA_nexfin, PPA_arterio, low_PPA_nexfin, low_PPA_arterio, 
                    PPA_tert_nexfin, PPA_tert_arterio, Fibre_Sum, Alcohol_Sum, Sugar_sweetened_beverages, 
                    Processed_meat)
ma$ID <- as.character(ma$ID)

### 4. Load phyloseq object and taxonomy table
tc <- readRDS(file.path(dir, "ProcessedData/phyloseq_rarefied_metadata_nexfin.RDS"))
tax <- as.data.frame(tax_table(tc))
tax$OTU_ID <- rownames(tax)

# Generate taxon_clean variable
generate_taxon_clean <- function(x) {
  x <- gsub("[^a-zA-Z0-9]", "_", x)
  x <- gsub("_+", "_", x)
  return(x)
}
tax$taxon_clean <- apply(tax, 1, function(x) paste(na.omit(x), collapse = "_"))
tax$taxon_clean <- sapply(tax$taxon_clean, generate_taxon_clean)

### 5. Load significant species results
rm_spec <- rio::import("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/F_DataAnalysis/ANCOM-BC/SignificantResults/significant_species_RMhigh.txt")
ppa_spec <- rio::import("/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/F_DataAnalysis/ANCOM-BC/SignificantResults/significant_species_PPAlow.txt")

# Combine and deduplicate significant taxa
combined_spec <- bind_rows(rm_spec, ppa_spec) %>%
  distinct(OTU_ID, .keep_all = TRUE)

### 6. Variables of interest (continuous only)
vars <- c("Age", "Squash_minutes", "BMI", 
          "SBP", "DBP", "Glucose", "Chol", "Trig", "HDL", "LDL", "Total_MDS", 
          "Fibre_Sum", "Alcohol_Sum", "Sugar_sweetened_beverages", "Processed_meat",
          "Ref_magnitude", "PPA_nexfin")

### 7. Merge significant taxa with abundance counts
merge_with_phyloseq_species <- function(sig_species, tax, tc) {
  taxa_data <- sig_species %>%
    dplyr::left_join(tax, by = "OTU_ID") %>%
    dplyr::rename(Taxon = taxon)
  
  otu_counts <- as.data.frame(otu_table(tc))
  otu_counts$OTU_ID <- rownames(otu_counts)
  
  otu_long <- otu_counts %>%
    tidyr::pivot_longer(cols = -OTU_ID, names_to = "ID", values_to = "Abundance") %>%
    dplyr::inner_join(taxa_data, by = "OTU_ID")
  
  aggregated_data <- otu_long %>%
    dplyr::group_by(ID, Taxon) %>%
    dplyr::summarize(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = Taxon, values_from = Abundance)
  
  return(aggregated_data)
}

### 8. Heatmap function 
draw_outcome_heatmap <- function(df_clinical, df_species, vars, outcome_label) {
  df_species$ID <- as.character(df_species$ID)
  
  df_c <- df_clinical %>%
    dplyr::select(ID, all_of(vars)) %>%
    mutate(across(-ID, as.numeric))
  
  combined <- dplyr::left_join(df_c, df_species, by = "ID") %>%
    drop_na()
  
  res <- Hmisc::rcorr(as.matrix(combined[,-1]), type = "spearman")
  r <- res$r
  p <- res$P
  
  n_vars <- length(vars)
  if (ncol(r) <= n_vars) {
    stop("Too few columns to subset correlation matrix.")
  }
  
  r_sub <- r[(n_vars+1):ncol(r), 1:n_vars]
  p_sub <- p[(n_vars+1):ncol(p), 1:n_vars]
  
  stars <- symnum(p_sub, corr = FALSE, na = FALSE,
                  cutpoints = c(0, 0.001, 0.01, 0.05, 1),
                  symbols = c("***", "**", "*", ""))
  
  col_fun <- circlize::colorRamp2(c(-0.5, 0, 0.5), c("dodgerblue4", "white", "firebrick"))
  
  # Replace variable names for better display
  clean_labels <- c(
    "Age" = "Age",
    "Squash_minutes" = "Physical activity",
    "BMI" = "BMI",
    "SBP" = "SBP",
    "DBP" = "DBP",
    "Glucose" = "Glucose",
    "Chol" = "Total Chol",
    "Trig" = "Triglycerides",
    "HDL" = "HDL",
    "LDL" = "LDL",
    "Total_MDS" = "MDS",
    "Fibre_Sum" = "Fibre intake",
    "Alcohol_Sum" = "Alcohol intake",
    "Sugar_sweetened_beverages" = "Sugar sweetened beverages intake",
    "Processed_meat" = "Processed meat intake", 
    "Ref_magnitude" = "Reflection magnitude", 
    "PPA_nexfin" = "Pulse pressure amplification"
  )
  
  col_labels <- clean_labels[vars]
  
  Heatmap(r_sub,
          name = glue("rho: {outcome_label}"),
          col = col_fun,
          rect_gp = gpar(col = "white", lwd = 1),
          cluster_columns = FALSE,
          cluster_rows = TRUE,
          column_order = vars,    
          column_labels = col_labels,
          row_names_side = "right",
          row_dend_side = "left",    
          row_names_gp = gpar(fontsize = 12),
          column_names_gp = gpar(fontsize = 12),
          row_names_max_width = unit(10, "cm"),  
          column_names_rot = 45,
          cell_fun = function(j, i, x, y, width, height, fill) {
            grid.text(stars[i, j], x, y, gp = gpar(fontsize = 12))
          },
          heatmap_legend_param = list(title = "Spearman's rho"))
  
}

### 9. Prepare data
otu_combined <- merge_with_phyloseq_species(combined_spec, tax, tc)
otu_combined$ID <- as.character(otu_combined$ID)

### 10. Save heatmaps
pdf(file.path(output_fig, "heatmap_combined_RM_PPA.pdf"), width = 15, height = 20)
draw(draw_outcome_heatmap(ma, otu_combined, vars, outcome_label = "RM and PPA"))
dev.off()

jpeg(file.path(output_fig, "heatmap_combined_RM_PPA.jpeg"), width = 3800, height = 3200, res = 300)
draw(draw_outcome_heatmap(ma, otu_combined, vars, outcome_label = "RM and PPA"))
dev.off()

tiff(file.path(output_fig, "heatmap_combined_RM_PPA.tiff"), width = 3800, height = 3200, res = 300, compression = "lzw")
draw(draw_outcome_heatmap(ma, otu_combined, vars, outcome_label = "RM and PPA"))

