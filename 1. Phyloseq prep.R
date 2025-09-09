#######################################################################
######################## Phyloseq preparation  ########################
#######################################################################

# Prepared by: Juliana Hernandez || j.a.hernandezvargas@umcutrecht.nl

### 1. Install packages

install.packages("mixOmics")
install.packages("breakerofchains")
install.packages("pacman")

# To install "mixOmixs"

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("mixOmics")
# to install "breakerofchains"

# install.packages("remotes")
remotes::install_github("MilesMcBain/breakerofchains")

# What is a BioConductor?
# It is a repository of R packages that facilitates rigorous and reproducible
# analysis of data from current and emerging assays

# RDS file contains the phyloseq object. 
# It has all the layers of the microbiome data 

# How to install it?
# https://joey711.github.io/phyloseq/install.html
# https://bioconductor.org/install/

# This code did not work because of the R version:
source('http://bioconductor.org/biocLite.R')
biocLite('phyloseq')

# Then, I tried this one: Installing general packages
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install()

# Install specific packages 

# GitHub resources phyloseq package: 
# https://github.com/joey711/phyloseq


### 2. Load libraries
pacman::p_load(rio, haven, tidyverse, dplyr, ggsci, mixOmics, ggpubr, vegan,
               breakerofchains, Amelia, phyloseq, lubridate, readr, stringr)
# For "breakerofchains" -- put mouse cursor on the %>%  and press Ctrl + Shift + B 

### 3. Set working directory
dir <- "/Volumes/datamanagement-9/Research/CVH/HELIUS-microbiome/E_ResearchData/0_DataPreparation/1_SourceData/"
setwd(dir)

### 4. Save otu table, tax table and phy tree in a phyloseq object:
# These files were provided separately 

# Reading in these three files 
otu_table <- read_csv(str_c(dir, "RawData/Microbiome/HELUIS.Vargas.otu_table.csv"))
tax_table <- read.csv(str_c(dir, "RawData/Microbiome/HELUIS.Vargas.tax_table.csv"))
phy_tree <- ape::read.tree(str_c(dir, "RawData/Microbiome/HELUIS.Vargas.phy_tree.tree"))

# Checking files structure
View(otu_table)
class(otu_table) #data.frame
names(otu_table)
View(tax_table)
class(tax_table) #data.frame

# Assigning row names from the otu column
otu_table <- otu_table %>%
  tibble::column_to_rownames("...1") 

tax_table <- tax_table %>%
  tibble::column_to_rownames("X") 

# Validating row names
View(otu_table)
View(tax_table)

# Transforming otu and tax tables into matrixes
otu_mat <- as.matrix(otu_table)
tax_mat <- as.matrix(tax_table)

# Transforming to phyloseq objects

OTU = otu_table(otu_mat, taxa_are_rows = TRUE)
TAX = tax_table(tax_mat)
phy_tree = phy_tree(phy_tree)

phylo <- phyloseq(OTU, TAX, phy_tree)
phylo

# Saving phyloseq as RDS file
saveRDS(phylo, str_c(dir, "RawData/Microbiome/HELUIS.Vargas.pyloseq.RDS"))

### 5. Inspect phyloseq object
ntaxa(phylo)  # 21,783 taxa
nsamples(phylo) # 3,070 samples (individuals)
sample_names(phylo) # Returns a list of patient's IDs

### 6. Phyloseq preparation (microbiome data)

## Rarefaction
trare<- rarefy_even_depth(phylo, rngseed = 4321, replace = F, trimOTUs = T, verbose = T)
ntaxa(trare) 
nsamples(trare)

## Checking if data is already rarefied
sum(phylo@otu_table[1,])
hist(colSums(phylo@otu_table)) ##Looks like an uniform distribution
colSums(phylo@otu_table)

## Remove constant/empty ASVs
tb <- prune_taxa(taxa_sums(trare) > 0, trare)
ntaxa(tb) # No changes

## Remove positive controls 
tc <- prune_samples(!str_detect(sample_names(tb), "POS.CTR"), tb)
ntaxa(tc) # No changes, positive controls were already removed

## Fix ASV taxonomy
tax <- as.data.frame(as(tb@tax_table, 'matrix'))
head(tax)

sum(!is.na(tax$Species)) / nrow(tax) * 100 # only 1.99 % of all ASVs have species level
sum(!is.na(tax$Genus)) / nrow(tax) * 100 # 82.01 % of all ASVs have genus level
sum(!is.na(tax$Family)) / nrow(tax) * 100 # 97.14 % of all ASVs have family level
sum(!is.na(tax$Phylum)) / nrow(tax) * 100 # 99.92 % of all ASVs have phylum level
nrow(tax)

## Get top 300 ASV by abundance 
ss <- taxa_sums(tb)
view(ss)
ss <- ss[order(ss, decreasing = T)]
ss <- ss[1:300]
top300 <- names(ss)
tax300 <- tax[rownames(tax) %in% top300, ]
view (tax300)

sum(!is.na(tax300$Species)) / nrow(tax300) * 100 # 28% of top 300 ASVs have species level
sum(!is.na(tax300$Genus)) / nrow(tax300) * 100 # 84% of top 300 ASVs  have genus level
sum(!is.na(tax300$Family)) / nrow(tax300) * 100 # 97.33% of top 300 ASVs have family level
sum(!is.na(tax300$Phylum)) / nrow(tax300) * 100 # 100% of top 300 ASVs have phylum level
nsamples(tb) #Same number of individuals (3,070)

## Get 'nice' taxonomy for ASVs
tax <- tax %>% 
  mutate(Tax = case_when(
    !is.na(Genus) & !is.na(Species) ~ paste(Genus, Species),
    !is.na(Genus) & is.na(Species) ~ paste(Genus, 'spp.'),
    !is.na(Family) & is.na(Genus) ~ paste(Family, 'spp.'),
    !is.na(Order) & is.na(Family) ~ paste(Order, 'spp.'),
    !is.na(Class) & is.na(Order) ~ paste(Class, 'spp.'),
    !is.na(Phylum) & is.na(Class) ~ paste(Phylum, 'spp.'),
    !is.na(Kingdom) & is.na(Phylum) ~ paste(Kingdom, 'spp.'),
    is.na(Kingdom) ~ 'unclassified'),
    ASV = rownames(.)
  )
unique(tax$Tax)   
View(tax)

## Save tb in phyloseq object (rarefied)

saveRDS(tb, str_c(dir, "ProcessedData/phyloseq_rarefied.RDS"))
saveRDS(tax, str_c(dir, "ProcessedData/tax_table.RDS"))

##################################### End #####################################

