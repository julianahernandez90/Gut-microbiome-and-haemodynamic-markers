#######################################################################
######################## Microbiota boxplots ##########################
#######################################################################

# Prepared by: Juliana Hernandez || j.a.hernandezvargas@umcutrecht.nl

### 1. Load libraries
pacman::p_load(rio, haven, tidyverse, dplyr, ggsci, mixOmics, ggpubr, vegan,
               Amelia, phyloseq, lubridate, ape, pcaMethods)

### 2. Custom theme for figures 
theme_composition <- function(base_size = 20, base_family = "sans") {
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
            axis.title.x = element_text(vjust = -0.2),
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
dir <- "/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/E_ResearchData/0_DataPreparation/1_SourceData/"
setwd(dir)

### 4. Load phyloseq object and metadata
tc <- readRDS(str_c(dir, "ProcessedData/phyloseq_rarefied_metadata_nexfin.RDS"))
ma <- readRDS(str_c(dir, "ProcessedData/metadata_nexfin.RDS"))

## 5. Create relevant objects
(rarefaction_level <- sample_sums(tc)[1]) #rarefied to 14,932
phy <- tax_glom(tc, taxrank="Phylum")
fam <- tax_glom(tc, taxrank="Family")
gen <- tax_glom(tc, taxrank="Genus")
spec <- tax_glom(tc, taxrank="Species")

ma <- as_tibble(as.data.frame(ma)) %>% arrange(ID)

## 6. Boxplots at genus level

#########################################
############# RM tertiles ##############
########################################

gen2 <- filter_taxa(gen, function(x) sum(x > 3) > (0.3 * length(x)), TRUE)
output_dir <- "/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Genus_boxplots_RMtert"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)  

# Create empty vector for significant results
significant_genera <- c()

# Remove NA values in metadata before merging
ma <- ma %>% filter(!is.na(RM_tert))

for(i in 1:nrow(gen2@tax_table)){
  gen_name <- gen2@tax_table[i, "Genus"][[1]]
  
  # Skip missing genus names
  if (is.na(gen_name) || gen_name == "") {
    next
  }
  
  gensub <- subset_taxa(gen2, Genus == gen_name)
  
  # Ensure at least 1 taxon exists
  if (ntaxa(gensub) < 1) {  
    next
  }
  
  df <- as.data.frame(t(as.matrix(gensub@otu_table@.Data)))
  
  # Ensure the dataframe is not empty
  if (ncol(df) == 0 || nrow(df) == 0) {
    next
  }
  
  # Convert to relative abundance
  df <- (df / rarefaction_level) * 100
  df$ID <- as.integer(rownames(df))
  
  # Merge with metadata and remove NAs
  dfa <- left_join(df, ma, by = "ID") %>% filter(!is.na(RM_tert))
  
  # Ensure factor conversion
  dfa$RM_tert <- factor(dfa$RM_tert, levels = c("Low", "Medium", "High"))
  
  # Kruskal Wallis test
  test_result <- kruskal.test(dfa[,1] ~ dfa$RM_tert, data = dfa, na.action = na.omit)
  p_value <- test_result$p.value
  
  # Store significant genera
  if (p_value < 0.05) {
    significant_genera <- c(significant_genera, gen_name)
  }
  
  # Ensure non-empty dataframe before plotting
  if (nrow(dfa) > 0) {
    dfa$RM_tert <- factor(dfa$RM_tert, levels = c("Low", "Medium", "High"))
    abundance_col <- names(dfa)[1]
    y_max <- max(dfa[[abundance_col]], na.rm = TRUE)
    label_positions <- c(y_max * 1.1, y_max * 1.05)
    
    bxgen <- ggplot(data = dfa, aes(x = RM_tert, y = dfa[,1])) +
      geom_violin(aes(fill = RM_tert)) +
      geom_boxplot(fill = "white", width = 0.1, outlier.shape = NA) +
      scale_fill_manual(values = rm_palette, guide = FALSE) +
      theme_fig() +
      labs(title = gen_name, x = "", y = "Relative abundance (%)") +
      stat_compare_means(
        comparisons = list(c("Low", "High"), c("Medium", "High")),
        method = "wilcox.test", 
        label = "p.signif",     
        size = 6
      )
    
    ggsave(bxgen, filename = file.path (output_dir, str_c("gen_", str_to_lower(gen_name), ".pdf")), 
           device = "pdf", width = 12, height = 8)
  }
}

# Print significant genera
print(significant_genera)

#########################################
######## PPA tertiles - Nexfin ##########
########################################

gen2 <- filter_taxa(gen, function(x) sum(x > 3) > (0.3 * length(x)), TRUE)
output_dir <- "/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Genus_boxplots_PPAtertnexfin"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)  

# Create empty vector for significant results
significant_genera <- c()

# Remove NA values in metadata before merging
ma <- ma %>% filter(!is.na(PPA_tert_nexfin))

for(i in 1:nrow(gen2@tax_table)){
  gen_name <- gen2@tax_table[i, "Genus"][[1]]
  
  # Skip missing genus names
  if (is.na(gen_name) || gen_name == "") {
    next
  }
  
  gensub <- subset_taxa(gen2, Genus == gen_name)
  
  # Ensure at least 1 taxon exists
  if (ntaxa(gensub) < 1) {  
    next
  }
  
  df <- as.data.frame(t(as.matrix(gensub@otu_table@.Data)))
  
  # Ensure the dataframe is not empty
  if (ncol(df) == 0 || nrow(df) == 0) {
    next
  }
  
  # Convert to relative abundance
  df <- (df / rarefaction_level) * 100
  df$ID <- as.integer(rownames(df))
  
  # Merge with metadata and remove NAs
  dfa <- left_join(df, ma, by = "ID") %>% filter(!is.na(PPA_tert_nexfin))
  
  # Ensure factor conversion
  dfa$PPA_tert_nexfin <- factor(dfa$PPA_tert_nexfin, levels = c("Low", "Medium", "High"))
  
  # Kruskal Wallis test
  test_result <- kruskal.test(dfa[,1] ~ dfa$PPA_tert_nexfin, data = dfa, na.action = na.omit)
  p_value <- test_result$p.value
  
  # Store significant genera
  if (p_value < 0.05) {
    significant_genera <- c(significant_genera, gen_name)
  }
  
  # Ensure non-empty dataframe before plotting
  if (nrow(dfa) > 0) {
    dfa$PPA_tert_nexfin <- factor(dfa$PPA_tert_nexfin, levels = c("Low", "Medium", "High"))
    abundance_col <- names(dfa)[1]
    y_max <- max(dfa[[abundance_col]], na.rm = TRUE)
    label_positions <- c(y_max * 1.1, y_max * 1.05)
    
    bxgen <- ggplot(data = dfa, aes(x = PPA_tert_nexfin, y = dfa[,1])) +
      geom_violin(aes(fill = PPA_tert_nexfin)) +
      geom_boxplot(fill = "white", width = 0.1, outlier.shape = NA) +
      scale_fill_manual(values = ppa_palette, guide = FALSE) +
      theme_fig() +
      labs(title = gen_name, x = "", y = "Relative abundance (%)") +
      stat_compare_means(
        comparisons = list(c("Low", "High"), c("Medium", "High")),
        method = "wilcox.test", 
        label = "p.signif",     
        size = 6
      )
    
    ggsave(bxgen, filename = file.path (output_dir, str_c("gen_", str_to_lower(gen_name), ".pdf")), 
           device = "pdf", width = 12, height = 8)
  }
}

# Print significant genera
print(significant_genera)
