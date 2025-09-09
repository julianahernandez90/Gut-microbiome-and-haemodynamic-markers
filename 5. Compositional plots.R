#######################################################################
######################## Compositional plots ##########################
#######################################################################

# Prepared by: Juliana Hernandez || j.a.hernandezvargas@umcutrecht.nl

### 1. Load libraries
pacman::p_load(rio, haven, tidyverse, dplyr, ggsci, mixOmics, ggpubr, vegan, ggthemes, forcats,
               Amelia, phyloseq, lubridate, ape, pcaMethods, ggtext, RColorBrewer)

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

cols <- c("darkgreen", 'firebrick', "navy", "dodgerblue",  "goldenrod2", "chartreuse4", "darkorange2", "rosybrown1", "darkred", "lightskyblue",
          "seagreen", "gold1", "olivedrab", "royalblue", "linen", "maroon4", "mediumturquoise", "plum2", "darkslateblue", "sienna", "grey70", "grey90")

cols2 <- c("royalblue", "orange2", "seagreen", "red3", "plum", "brown", "lemonchiffon3", "olivedrab", "dodgerblue", "goldenrod2", "darkslateblue","rosybrown1", "sienna3", 
           "salmon1", "mediumturquoise", "maroon4", "linen", "darkgreen", "lightskyblue", "gold3", "palevioletred", "grey70", "grey90")

### 3. Set working directory
dir <- "/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/E_ResearchData/0_DataPreparation/1_SourceData/"
setwd(dir)

### 4. Output folder
output_dir <- "/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)  

### 5. Load phyloseq object and metadata
ma <- readRDS(str_c(dir, "ProcessedData/metadata_nexfin.RDS")) # Metadata
phylorare <- readRDS(str_c(dir, "ProcessedData/phyloseq_rarefied_metadata_nexfin.RDS"))
tax <- readRDS(str_c(dir, "ProcessedData/tax_table.RDS"))

otu_t <- as(phylorare@otu_table, 'matrix') 
counts <- sample_sums(phylorare@otu_table)
otu_t <- as.data.frame(t(otu_t/sample_sums(phylorare))*100)
dim(otu_t)
rowSums(otu_t) # samples should all sum up to 100%

### 6. Compositional plots at genus level 

N <- 20
d <- otu_t %>% 
  rownames_to_column(var = 'Sample') %>% 
  pivot_longer(-Sample, names_to = 'ASV', values_to = 'Abundance') %>% 
  mutate(sampleID = Sample)
d$Genus <- tax$Genus[match(d$ASV, tax$ASV)]

top_gen <- d %>%
  group_by(Genus, Sample) %>%
  summarise(Abundance = sum(Abundance)) %>%
  group_by(Genus) %>% 
  summarise(Abundance = mean(Abundance)) %>% 
  arrange(-Abundance) %>%
  dplyr::select(Genus) %>%
  filter(Genus != 'ambiguous') %>%
  head(N) %>%
  unlist()
top_gen

########################################
###### RM dicho (high vs normal) #######
########################################

dx_genus <- d %>% mutate(
  Genus2 = case_when(
    Genus %in% top_gen ~ paste(Genus),
    is.na(Genus) ~ paste("Unknown"),
    !(Genus %in% top_gen) ~ paste("Other genera")
  ),
  Genus2 = as.factor(Genus2)
) %>% 
  group_by(Genus2, Sample) %>% 
  summarise(Abundance = sum(Abundance)) %>% 
  mutate(high_RM = ma$high_RM[match(Sample, ma$ID)]) %>% 
  group_by(Genus2, high_RM) %>% 
  summarise(Abundance = mean(Abundance)) %>% 
  mutate(group = "all samples",
         Genus2 = fct_reorder(Genus2, Abundance),
         Genus2 = fct_relevel(Genus2, "Other genera", after = 0L),
         Genus2 = fct_relevel(Genus2, "Unknown", after = 0L)
  )

lev <- levels(dx_genus$Genus2)

set.seed(1523)
comp_genus1 <- dx_genus %>% 
  ggplot(aes(x = high_RM, y = Abundance, fill = Genus2)) +
  geom_bar(stat = "identity", color = "black") +
  scale_fill_manual(values = rev(cols2), labels = lev) +
  guides(fill = guide_legend(ncol = 1)) +
  labs(y="Composition (%)", x = "", title = "RM (high vs normal)", fill = "") +
  scale_y_continuous(expand = c(0, 0)) +
  theme_composition()
comp_genus1

ggsave(comp_genus1, filename = file.path (output_dir, "Composition_Genus_highRM.pdf"), device = "pdf", width = 9, height = 7, dpi = 800)
ggsave(comp_genus1, filename = file.path (output_dir, "Composition_Genus_highRM.tiff"), device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")


#########################################
############# RM tertiles ##############
########################################

dx_genus <- d %>% mutate(
  Genus2 = case_when(
    Genus %in% top_gen ~ paste(Genus),
    is.na(Genus) ~ paste("Unknown"),
    !(Genus %in% top_gen) ~ paste("Other genera")
  ),
  Genus2 = as.factor(Genus2)
) %>% 
  group_by(Genus2, Sample) %>% 
  summarise(Abundance = sum(Abundance)) %>% 
  mutate(RM_tert = ma$RM_tert[match(Sample, ma$ID)]) %>% 
  group_by(Genus2, RM_tert) %>% 
  summarise(Abundance = mean(Abundance)) %>% 
  mutate(group = "all samples",
         Genus2 = fct_reorder(Genus2, Abundance),
         Genus2 = fct_relevel(Genus2, "Other genera", after = 0L),
         Genus2 = fct_relevel(Genus2, "Unknown", after = 0L)
  )

lev <- levels(dx_genus$Genus2)

set.seed(1523)
comp_genus2 <- dx_genus %>% 
  ggplot(aes(x = RM_tert, y = Abundance, fill = Genus2)) +
  geom_bar(stat = "identity", color = "black") +
  scale_fill_manual(values = rev(cols2), labels = lev) +
  guides(fill = guide_legend(ncol = 1)) +
  labs(y="Composition (%)", x = "", title = "Tertiles RM", fill = "") +
  scale_y_continuous(expand = c(0, 0)) +
  theme_composition()
comp_genus2

ggsave(comp_genus2, filename = file.path (output_dir, "Composition_Genus_RMtert.pdf"), device = "pdf", width = 9, height = 7, dpi = 800)
ggsave(comp_genus2, filename = file.path (output_dir, "Composition_Genus_RMtert.tiff"), device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

##########################################
### PPA dicho (low vs normal) - Nexfin ###
##########################################

dx_genus <- d %>% mutate(
  Genus2 = case_when(
    Genus %in% top_gen ~ paste(Genus),
    is.na(Genus) ~ paste("Unknown"),
    !(Genus %in% top_gen) ~ paste("Other genera")
  ),
  Genus2 = as.factor(Genus2)
) %>% 
  group_by(Genus2, Sample) %>% 
  summarise(Abundance = sum(Abundance)) %>% 
  mutate(low_PPA_nexfin = ma$low_PPA_nexfin[match(Sample, ma$ID)]) %>% 
  group_by(Genus2, low_PPA_nexfin) %>% 
  summarise(Abundance = mean(Abundance)) %>% 
  mutate(group = "all samples",
         Genus2 = fct_reorder(Genus2, Abundance),
         Genus2 = fct_relevel(Genus2, "Other genera", after = 0L),
         Genus2 = fct_relevel(Genus2, "Unknown", after = 0L)
  )

lev <- levels(dx_genus$Genus2)

set.seed(1523)
comp_genus3 <- dx_genus %>% 
  ggplot(aes(x = low_PPA_nexfin, y = Abundance, fill = Genus2)) +
  geom_bar(stat = "identity", color = "black") +
  scale_fill_manual(values = rev(cols2), labels = lev) +
  guides(fill = guide_legend(ncol = 1)) +
  labs(y="Composition (%)", x = "", title = "PPA (low vs normal)", fill = "") +
  scale_y_continuous(expand = c(0, 0)) +
  theme_composition()
comp_genus3

ggsave(comp_genus3, filename = file.path (output_dir, "Composition_Genus_lowPPA_nexfin.pdf"), device = "pdf", width = 9, height = 7, dpi = 800)
ggsave(comp_genus3, filename = file.path (output_dir, "Composition_Genus_lowPPA_nexfin.tiff"), device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")


################################################
### PPA dicho (low vs normal) - Arteriograph ###
################################################

dx_genus <- d %>% mutate(
  Genus2 = case_when(
    Genus %in% top_gen ~ paste(Genus),
    is.na(Genus) ~ paste("Unknown"),
    !(Genus %in% top_gen) ~ paste("Other genera")
  ),
  Genus2 = as.factor(Genus2)
) %>% 
  group_by(Genus2, Sample) %>% 
  summarise(Abundance = sum(Abundance)) %>% 
  mutate(low_PPA_arterio = ma$low_PPA_arterio[match(Sample, ma$ID)]) %>% 
  group_by(Genus2, low_PPA_arterio) %>% 
  summarise(Abundance = mean(Abundance)) %>% 
  mutate(group = "all samples",
         Genus2 = fct_reorder(Genus2, Abundance),
         Genus2 = fct_relevel(Genus2, "Other genera", after = 0L),
         Genus2 = fct_relevel(Genus2, "Unknown", after = 0L)
  )

lev <- levels(dx_genus$Genus2)

set.seed(1523)
comp_genus4 <- dx_genus %>% 
  filter(!is.na(low_PPA_arterio)) %>% 
  ggplot(aes(x = low_PPA_arterio, y = Abundance, fill = Genus2)) +
  geom_bar(stat = "identity", color = "black") +
  scale_fill_manual(values = rev(cols2), labels = lev) +
  guides(fill = guide_legend(ncol = 1)) +
  labs(y="Composition (%)", x = "", title = "PPA (low vs normal)", fill = "") +
  scale_y_continuous(expand = c(0, 0)) +
  theme_composition()
comp_genus4

ggsave(comp_genus4, filename = file.path (output_dir, "Composition_Genus_lowPPA_arterio.pdf"), device = "pdf", width = 9, height = 7, dpi = 800)
ggsave(comp_genus4, filename = file.path (output_dir, "Composition_Genus_lowPPA_arterio.tiff"), device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

##########################################
########## PPA tertiles - Nexfin #########
##########################################

dx_genus <- d %>% mutate(
  Genus2 = case_when(
    Genus %in% top_gen ~ paste(Genus),
    is.na(Genus) ~ paste("Unknown"),
    !(Genus %in% top_gen) ~ paste("Other genera")
  ),
  Genus2 = as.factor(Genus2)
) %>% 
  group_by(Genus2, Sample) %>% 
  summarise(Abundance = sum(Abundance)) %>% 
  mutate(PPA_tert_nexfin = ma$PPA_tert_nexfin[match(Sample, ma$ID)]) %>% 
  group_by(Genus2, PPA_tert_nexfin) %>% 
  summarise(Abundance = mean(Abundance)) %>% 
  mutate(group = "all samples",
         Genus2 = fct_reorder(Genus2, Abundance),
         Genus2 = fct_relevel(Genus2, "Other genera", after = 0L),
         Genus2 = fct_relevel(Genus2, "Unknown", after = 0L)
  )

lev <- levels(dx_genus$Genus2)

set.seed(1523)
comp_genus5 <- dx_genus %>% 
  ggplot(aes(x = PPA_tert_nexfin, y = Abundance, fill = Genus2)) +
  geom_bar(stat = "identity", color = "black") +
  scale_fill_manual(values = rev(cols2), labels = lev) +
  guides(fill = guide_legend(ncol = 1)) +
  labs(y="Composition (%)", x = "", title = "Tertiles PPA", fill = "") +
  scale_y_continuous(expand = c(0, 0)) +
  theme_composition()
comp_genus5

ggsave(comp_genus5, filename = file.path (output_dir, "Composition_Genus_PPAtert_nexfin.pdf"), device = "pdf", width = 9, height = 7, dpi = 800)
ggsave(comp_genus5, filename = file.path (output_dir, "Composition_Genus_PPAtert_nexfin.tiff"), device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

################################################
########## PPA tertiles - Arteriograph #########
################################################

dx_genus <- d %>% mutate(
  Genus2 = case_when(
    Genus %in% top_gen ~ paste(Genus),
    is.na(Genus) ~ paste("Unknown"),
    !(Genus %in% top_gen) ~ paste("Other genera")
  ),
  Genus2 = as.factor(Genus2)
) %>% 
  group_by(Genus2, Sample) %>% 
  summarise(Abundance = sum(Abundance)) %>% 
  mutate(PPA_tert_arterio = ma$PPA_tert_arterio[match(Sample, ma$ID)]) %>% 
  group_by(Genus2, PPA_tert_arterio) %>% 
  summarise(Abundance = mean(Abundance)) %>% 
  mutate(group = "all samples",
         Genus2 = fct_reorder(Genus2, Abundance),
         Genus2 = fct_relevel(Genus2, "Other genera", after = 0L),
         Genus2 = fct_relevel(Genus2, "Unknown", after = 0L)
  )

lev <- levels(dx_genus$Genus2)

set.seed(1523)
comp_genus6 <- dx_genus %>% 
  filter(!is.na(PPA_tert_arterio)) %>% 
  ggplot(aes(x = PPA_tert_arterio, y = Abundance, fill = Genus2)) +
  geom_bar(stat = "identity", color = "black") +
  scale_fill_manual(values = rev(cols2), labels = lev) +
  guides(fill = guide_legend(ncol = 1)) +
  labs(y="Composition (%)", x = "", title = "Tertiles PPA", fill = "") +
  scale_y_continuous(expand = c(0, 0)) +
  theme_composition()
comp_genus6

ggsave(comp_genus6, filename = file.path (output_dir, "Composition_Genus_PPAtert_arterio.pdf"), device = "pdf", width = 9, height = 7, dpi = 800)
ggsave(comp_genus6, filename = file.path (output_dir, "Composition_Genus_PPAtert_arterio.tiff"), device = "tiff", width = 9, height = 7, dpi = 800, units = "in", 
       compression = "lzw")

# Merging compositional plots for paper 1
final_plot <- ggarrange(
  comp_genus2, comp_genus5,
  labels = c("A", "B"),
  font.label = list(size = 20, face = "bold"),
  label.x = 0.01, label.y = 0.99,
  ncol = 2, nrow = 1,
  widths = c(1, 1),
  heights = c(1, 1)
)
final_plot
ggsave(final_plot, filename = file.path (output_dir, "Composition_paper2.pdf"), device = "pdf", width = 20, height = 10, dpi = 800)
ggsave(final_plot, filename = file.path (output_dir, "Composition_paper2.jpeg"), device = "jpeg", width = 20, height = 10, dpi = 800)
ggsave(final_plot, filename = file.path (output_dir, "Composition_paper2.tiff"), device = "tiff", width = 20, height = 10, dpi = 800, units = "in", 
       compression = "lzw")

## Microbiota descriptives paper 2
GM_descript <- ggarrange(
  comp_genus2, ps1, pb1.1, comp_genus5, ps2, pb2.1,
  labels = c("A", "B", "C", "D", "E", "F"),
  font.label = list(size = 20, face = "bold"),
  label.x = 0.01, label.y = 0.99,
  ncol = 3, nrow = 2,
  widths = c(1, 1),
  heights = c(1, 1)
)
GM_descript
ggsave(GM_descript, filename = file.path (output_dir, "GM descriptives_paper2.pdf"), device = "pdf", width = 40, height = 18, dpi = 800)
ggsave(GM_descript, filename = file.path (output_dir, "GM descriptives_paper2.jpeg"), device = "jpeg", width = 40, height = 18, dpi = 800)
ggsave(GM_descript, filename = file.path (output_dir, "GM descriptives_paper2.tiff"), device = "tiff", width = 40, height = 18, dpi = 800, units = "in", 
       compression = "lzw")