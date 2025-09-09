################################################################################
########################### Modelling key taxa #################################
################################################################################

# Prepared by: Juliana Hernandez || j.a.hernandezvargas@umcutrecht.nl

### 1. Loading libraries and set working directory
pacman::p_load(rio, tidyverse, dplyr, readr, phyloseq, microbiome, mixOmics, ggplot2, broom, openxlsx,
               ggsci, ggpubr, ggtext, patchwork, purrr, broom, RColorBrewer, aplot, metagMisc, scales, forcats, cowplot)

dir <- "/Volumes/datamanagement-25/Research/CVH/HELIUS-microbiome/E_ResearchData/0_DataPreparation/1_SourceData/"
setwd(dir)

output_dir <- "/Volumes/datamanagement-25/Research/CVH/HELIUS-microbiome/F_DataAnalysis/Multivariate models"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)  

output_fig <- "/Volumes/datamanagement-25/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Multivariate_models"
dir.create(output_fig, recursive = TRUE, showWarnings = FALSE)  

### 2. Load and filter metadata
ma <- readRDS(str_c(dir, "ProcessedData/metadata_nexfin.RDS"))
ma <- data.frame(ma)  
# Select only the variables of interest
ma <- dplyr::select(ma, ID, Age, Sex, Ethnicity2, Education, Squash_minutes, Curr_smoker, Alcohol_dich, 
                    BMI, SBP, DBP, DM, Total_MDS, aPWV_mean, Ref_magnitude, high_RM, RM_tert, PPA_nexfin, PPA_arterio,
                    low_PPA_nexfin, low_PPA_arterio, PPA_tert_nexfin, PPA_tert_arterio)
ma$ID <- as.character(ma$ID)

### 3. Load other data
tc <- readRDS(str_c(dir, "ProcessedData/phyloseq_rarefied_metadata_nexfin.RDS"))
tax <- readRDS(str_c(dir, "ProcessedData/tax_table.RDS"))

# Load ANCOM-BC2 significant results for all outcomes 
rm_high_spec <- rio::import('/Volumes/datamanagement-25/Research/CVH/HELIUS-microbiome/F_DataAnalysis/ANCOM-BC/SignificantResults/significant_species_RMhigh_prev10.txt')
ppa_low_spec <- rio::import('/Volumes/datamanagement-25/Research/CVH/HELIUS-microbiome/F_DataAnalysis/ANCOM-BC/SignificantResults/significant_species_PPAlow_prev10.txt')

################################################################################
################# Aggregating abundances at the species level ##################
################################################################################

# Convert tax_table to data frame and add OTU_ID
tax <- as.data.frame(tax_table(tc))
tax$OTU_ID <- rownames(tax)

# Create a taxon_clean column (same method used to join ANCOM-BC results)
tax$taxon_clean <- apply(tax, 1, function(x) {
  paste(na.omit(x), collapse = "_")
})
tax$taxon_clean <- sapply(tax$taxon_clean, generate_taxon_clean)

# Function to merge significant species with abundance data
merge_with_phyloseq_species <- function(sig_species, tax, tc) {
  taxa_data <- sig_species %>%
    dplyr::left_join(tax, by = "OTU_ID") %>%
    dplyr::rename(Taxon = taxon)
  
  otu_counts <- as.data.frame(otu_table(tc))
  otu_counts$OTU_ID <- rownames(otu_counts)
  
  otu_long <- otu_counts %>%
    tidyr::pivot_longer(cols = -OTU_ID, names_to = "SampleID", values_to = "Abundance") %>%
    dplyr::inner_join(taxa_data, by = "OTU_ID")
  
  aggregated_data <- otu_long %>%
    dplyr::group_by(SampleID, Taxon) %>%
    dplyr::summarize(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop")
  
  aggregated_data <- aggregated_data %>%
    dplyr::left_join(ma, by = c("SampleID" = "ID"))
  
  return(aggregated_data)
}

# Run function separately for RM and PPA
species_data_rm <- merge_with_phyloseq_species(rm_high_spec, tax, tc)
species_data_ppa <- merge_with_phyloseq_species(ppa_low_spec, tax, tc)

################################################################################
########################### Linear regression models ########################### 
################################################################################

### 5. Define outcomes and fixed effects
outcomes <- c("Ref_magnitude", "PPA_nexfin", "PPA_arterio")
fixed_effects_1 <- c("Age", "Sex", "Ethnicity2", "Education")
fixed_effects_2 <- c(fixed_effects_1, "Squash_minutes", "Curr_smoker", "Alcohol_dich", "BMI", "SBP", "DBP", "DM")
fixed_effects_3 <- c(fixed_effects_2, "Total_MDS")

### 6. Updated Generalized function for linear regression models with error handling and debugging
run_linear_regression_species <- function(df, outcome) {
  results <- data.frame()
  message("Starting linear regression for outcome: ", outcome)
  
  for (taxon in unique(df$Taxon)) {
    taxon_data <- df %>% filter(Taxon == taxon)
    
    if (nrow(taxon_data) == 0 || all(taxon_data$Abundance == 0, na.rm = TRUE)) {
      message("No data or zero abundances for taxon: ", taxon)
      next
    }
    
    tryCatch({
      model_1 <- lm(as.formula(paste(outcome, "~ log2(Abundance + 1) +", paste(fixed_effects_1, collapse = "+"))), data = taxon_data)
      model_2 <- lm(as.formula(paste(outcome, "~ log2(Abundance + 1) +", paste(fixed_effects_2, collapse = "+"))), data = taxon_data)
      model_3 <- lm(as.formula(paste(outcome, "~ log2(Abundance + 1) +", paste(fixed_effects_3, collapse = "+"))), data = taxon_data)
      
      row <- data.frame(
        Taxon = taxon,
        Outcome = outcome,
        Model1_Estimate = coef(model_1)["log2(Abundance + 1)"],
        Model1_CI_Lower = confint(model_1)["log2(Abundance + 1)", 1],
        Model1_CI_Upper = confint(model_1)["log2(Abundance + 1)", 2],
        Model1_P = coef(summary(model_1))["log2(Abundance + 1)", "Pr(>|t|)"],
        
        Model2_Estimate = coef(model_2)["log2(Abundance + 1)"],
        Model2_CI_Lower = confint(model_2)["log2(Abundance + 1)", 1],
        Model2_CI_Upper = confint(model_2)["log2(Abundance + 1)", 2],
        Model2_P = coef(summary(model_2))["log2(Abundance + 1)", "Pr(>|t|)"],
        
        Model3_Estimate = coef(model_3)["log2(Abundance + 1)"],
        Model3_CI_Lower = confint(model_3)["log2(Abundance + 1)", 1],
        Model3_CI_Upper = confint(model_3)["log2(Abundance + 1)", 2],
        Model3_P = coef(summary(model_3))["log2(Abundance + 1)", "Pr(>|t|)"]
      )
      
      results <- rbind(results, row)
      message("Added results for taxon: ", taxon, " and outcome: ", outcome)
      
    }, error = function(e) {
      message("Error in taxon: ", taxon, " - ", e$message)
    })
  }
  
  return(results)
}

### 7. Run linear regression for each outcome at species level
results_species <- data.frame()

for (outcome in outcomes) {
  if (grepl("PPA", outcome)) {
    tmp_results <- run_linear_regression_species(species_data_ppa, outcome)
  } else {
    tmp_results <- run_linear_regression_species(species_data_rm, outcome)
  }
  
  results_species <- rbind(results_species, tmp_results)
}

### 8. Adjust p-values using Benjamini-Hochberg method
results_species <- results_species %>%
  mutate(
    Model1_Q = p.adjust(Model1_P, method = "BH"),
    Model2_Q = p.adjust(Model2_P, method = "BH"),
    Model3_Q = p.adjust(Model3_P, method = "BH")
  )

### 9. Save results
write.csv(results_species, file = file.path(output_dir,  "linear_regression_results_PPA_RM_prev10.csv"), row.names = FALSE)

### 10. Forest plots

# Keep only relevant outcomes
results_species <- results_species %>%
  filter(Outcome %in% c("Ref_magnitude", "PPA_nexfin"))

# Store a label for plotting
outcome_labels <- c("Ref_magnitude" = "Reflection Magnitude", 
                    "PPA_nexfin" = "Pulse Pressure Amplification")

# Convert to long format
plot_data <- results_species %>%
  pivot_longer(
    cols = starts_with("Model"),
    names_to = c("Model", ".value"),
    names_pattern = "Model([123])_(.*)"
  ) %>%
  mutate(
    Model = factor(paste("Model", Model), levels = c("Model 1", "Model 2", "Model 3")),
    Outcome_label = factor(outcome_labels[Outcome], levels = outcome_labels)
  )

# Reorder taxa alphabetically (A-Z top to bottom) per outcome
plot_data <- plot_data %>%
  group_by(Outcome_label) %>%
  mutate(Taxon = fct_rev(fct_relevel(Taxon, sort(unique(Taxon))))) %>%
  ungroup()

# Model colors
model_colors <- c("Model 1" = "#E69F00", "Model 2" = "#0072B2", "Model 3" = "#009E73")

# Forest plot per outcome
plot_list <- purrr::map(split(plot_data, plot_data$Outcome_label), function(data) {
  ggplot(data, aes(x = Estimate, y = Taxon, color = Model)) +
    geom_point(position = position_dodge(width = 0.6), size = 2) +
    geom_errorbarh(aes(xmin = CI_Lower, xmax = CI_Upper),
                   height = 0.3, position = position_dodge(width = 0.6), linewidth = 0.6) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray30") +
    scale_color_manual(values = model_colors) +
    labs(
      title = unique(data$Outcome_label),
      x = "Coefficient (95% CI)", y = NULL, color = NULL
    ) +
    theme_minimal(base_size = 15) +
    theme(
      axis.text.y = element_text(size = 12, margin = margin(r = 8)),
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
      legend.position = "bottom",
      legend.key.size = unit(0.8, "lines"),
      legend.text = element_text(size = 12),
      panel.border = element_rect(color = "black", fill = NA),
      panel.spacing.y = unit(2.5, "lines"),
      panel.grid.major.y = element_line(color = "#f0f0f0"),
      panel.grid.minor.y = element_blank(),
      axis.title.x = element_text(face = "bold", margin = margin(t = 10))
    )
})

# Combine plots
combined_plot <- patchwork::wrap_plots(plot_list, ncol = 2, guides = "collect") +
  plot_annotation(tag_levels = "A") & 
  theme(legend.position = "bottom")

combined_plot

# Save in multiple formats
ggsave(file.path(output_fig, "Forestplot_linear_paper2_prev10.pdf"),
       plot = combined_plot, width = 20, height = 30, dpi = 600, units = "in")

ggsave(file.path(output_fig, "Forestplot_linear_paper2_prev10.jpeg"),
       plot = combined_plot, width = 20, height = 30, dpi = 600)

ggsave(file.path(output_fig, "Forestplot_linear_paper2_prev10.tiff"),
       plot = combined_plot, width = 20, height = 30, dpi = 600, compression = "lzw")

################################################################################
#################### Linear models: testing interactions #######################
################################################################################

# Define outcomes and covariates
outcomes <- c("Ref_magnitude", "PPA_nexfin")
fixed_effects_1 <- c("Age", "Sex", "Ethnicity2", "Education")
fixed_effects_2 <- c(fixed_effects_1, "Squash_minutes", "Curr_smoker", "Alcohol_dich", "BMI", "SBP", "DBP", "DM")
fixed_effects_3 <- c(fixed_effects_2, "Total_MDS")
interaction_vars <- c("Sex", "Ethnicity2")

# Function to compute interaction effects
compute_beta_coefficients <- function(model, main_effect_name, interaction_var, interaction_var_levels) {
  coef_data <- summary(model)$coefficients
  vcov_matrix <- vcov(model)
  coef_names <- rownames(coef_data)
  
  results <- data.frame()
  
  if (main_effect_name %in% coef_names) {
    est <- coef_data[main_effect_name, "Estimate"]
    se <- sqrt(vcov_matrix[main_effect_name, main_effect_name])
    ci <- est + c(-1.96, 1.96) * se
    pval <- 2 * (1 - pnorm(abs(est / se)))
    
    results <- rbind(results, data.frame(
      Level = "Reference", Estimate = est, Std_Error = se,
      CI_Lower = ci[1], CI_Upper = ci[2], P_Value = pval,
      Interaction_Term_P = NA
    ))
  }
  
  for (level in interaction_var_levels) {
    interaction_term <- paste0(main_effect_name, ":", interaction_var, level)
    
    if (interaction_term %in% coef_names) {
      est <- coef_data[main_effect_name, "Estimate"] + coef_data[interaction_term, "Estimate"]
      se <- sqrt(
        vcov_matrix[main_effect_name, main_effect_name] +
          vcov_matrix[interaction_term, interaction_term] +
          2 * vcov_matrix[main_effect_name, interaction_term]
      )
      ci <- est + c(-1.96, 1.96) * se
      pval <- 2 * (1 - pnorm(abs(est / se)))
      
      interaction_p <- coef_data[interaction_term, "Pr(>|t|)"]
      
      results <- rbind(results, data.frame(
        Level = level, Estimate = est, Std_Error = se,
        CI_Lower = ci[1], CI_Upper = ci[2], P_Value = pval,
        Interaction_Term_P = interaction_p
      ))
    }
  }
  return(results)
}

# Function to fit models with interaction terms
run_interaction_models_species <- function(df, outcome, interaction_var) {
  all_results <- data.frame()
  for (taxon in unique(df$Taxon)) {
    taxon_data <- df[df$Taxon == taxon, ]
    if (nrow(taxon_data) == 0 || all(taxon_data$Abundance == 0)) next
    
    tryCatch({
      formulas <- list(
        Model1 = as.formula(paste(outcome, "~ log2(Abundance + 1)*", interaction_var, "+", paste(fixed_effects_1, collapse = "+"))),
        Model2 = as.formula(paste(outcome, "~ log2(Abundance + 1)*", interaction_var, "+", paste(fixed_effects_2, collapse = "+"))),
        Model3 = as.formula(paste(outcome, "~ log2(Abundance + 1)*", interaction_var, "+", paste(fixed_effects_3, collapse = "+")))
      )
      
      for (model_name in names(formulas)) {
        model <- lm(formulas[[model_name]], data = taxon_data)
        interaction_levels <- setdiff(unique(taxon_data[[interaction_var]]), levels(taxon_data[[interaction_var]])[1])
        
        betas <- compute_beta_coefficients(model, "log2(Abundance + 1)", interaction_var, interaction_levels)
        betas$Taxon <- taxon
        betas$Outcome <- outcome
        betas$Interaction_Var <- interaction_var
        betas$Model <- model_name
        
        all_results <- rbind(all_results, betas)
      }
    }, error = function(e) message("Error for taxon ", taxon, ": ", e$message))
  }
  return(all_results)
}

# Run models for all species, outcomes, and interaction variables
results_interaction <- data.frame()

for (outcome in outcomes) {
  df <- if (grepl("PPA", outcome)) species_data_ppa else species_data_rm
  for (interaction_var in interaction_vars) {
    message("Running: ", outcome, " - ", interaction_var)
    res <- run_interaction_models_species(df, outcome, interaction_var)
    results_interaction <- rbind(results_interaction, res)
  }
}

# Save results
write.csv(results_interaction, file = file.path(output_dir,  "linear_interaction_results_PPA_RM.csv"), row.names = FALSE)

#########################################
##### Now plotting interaction results
#########################################

# Load interaction results
results_interaction <- read_csv(file.path(output_dir, "linear_interaction_results_PPA_RM.csv"))

# Define outcomes of interest
outcomes_to_plot <- c("Ref_magnitude", "PPA_nexfin")

# 1. Interaction by SEX
sex_data <- results_interaction %>%
  filter(
    Interaction_Var == "Sex",
    Model == "Model2",
    Outcome %in% outcomes_to_plot
  ) %>%
  mutate(
    Outcome_label = factor(Outcome, levels = outcomes_to_plot, labels = c("Reflection Magnitude", "Pulse Pressure Amplification")),
    Group = ifelse(Level == "Reference", "Male", Level)
  )

# 2. Interaction by ETHNICITY
ethnicity_data <- results_interaction %>%
  filter(
    Interaction_Var == "Ethnicity2",
    Model == "Model2",
    Outcome %in% outcomes_to_plot
  ) %>%
  mutate(
    Outcome_label = factor(Outcome, levels = outcomes_to_plot, labels = c("Reflection Magnitude", "Pulse Pressure Amplification")),
    Group = ifelse(Level == "Reference", "Dutch", Level)
  )

# Define ethnicity order and colors
ethnicity_order <- c("Dutch", "African Surinamese", "Ghanaian", "Moroccan", "South-Asian Surinamese", "Turkish")
ethnicity_palette <- c(
  "Dutch" = "#1f77b4", "African Surinamese" = "#2ca02c", "Ghanaian" = "#ff7f0e",
  "Moroccan" = "#d62728", "South-Asian Surinamese" = "#9467bd", "Turkish" = "#8c564b"
)

# Plotting function
make_simple_forest_plot <- function(data, group_type, outcome_label) {
  group_colors <- if (group_type == "Ethnicity2") ethnicity_palette else c("Male" = "#1f77b4", "Female" = "#d62728")
  
  x_min <- min(data$CI_Lower[data$Outcome_label == outcome_label], na.rm = TRUE)
  x_max <- max(data$CI_Upper[data$Outcome_label == outcome_label], na.rm = TRUE)
  buffer <- 0.05 * (x_max - x_min)
  x_limits <- c(x_min - buffer, x_max + buffer)
  
  data %>%
    filter(Outcome_label == outcome_label) %>%
    mutate(
      Taxon = gsub("_", " ", Taxon),
      Taxon = fct_rev(factor(Taxon))
    ) %>%
    ggplot(aes(x = Estimate, y = Taxon, color = Group)) +
    geom_point(position = position_dodge(width = 0.8), size = 1.8) +
    geom_errorbarh(aes(xmin = CI_Lower, xmax = CI_Upper),
                   height = 0.4, position = position_dodge(width = 0.8), linewidth = 0.4) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.4) +
    scale_color_manual(values = group_colors) +
    scale_x_continuous(limits = x_limits) +
    labs(
      title = outcome_label,
      x = "Coefficient (95% CI)", y = NULL, color = NULL
    ) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(size = 15, face = "bold", hjust = 0), 
      axis.text.y = element_text(size = 11, margin = margin(r = 10)),
      legend.text = element_text(size = 11),
      legend.title = element_blank(),
      legend.position = "bottom",
      axis.title.x = element_text(face = "bold", margin = margin(t = 10)),
      panel.grid.major.x = element_line(color = "gray90"),  
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.spacing.y = unit(3, "lines")
    )
}

# Create plots
# --- For SEX
p_sex_rm  <- make_simple_forest_plot(sex_data, "Sex", "Reflection Magnitude")
p_sex_ppa <- make_simple_forest_plot(sex_data, "Sex", "Pulse Pressure Amplification")

# --- For ETHNICITY
p_eth_rm  <- make_simple_forest_plot(ethnicity_data, "Ethnicity2", "Reflection Magnitude")
p_eth_ppa <- make_simple_forest_plot(ethnicity_data, "Ethnicity2", "Pulse Pressure Amplification")

# Merge panels
plot_sex_combined <- patchwork::wrap_plots(p_sex_rm, p_sex_ppa, ncol = 2, guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(
    legend.position = "bottom",
    legend.justification = "center"  # centers the legend horizontally
  )

plot_eth_combined <- patchwork::wrap_plots(p_eth_rm, p_eth_ppa, ncol = 2, guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(
    legend.position = "bottom",
    legend.justification = "center",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.title = element_blank(),
    legend.text = element_text(size = 9),
    legend.key.width = unit(1.3, "cm"),
    legend.spacing.x = unit(0.4, "cm")
  ) &
  guides(color = guide_legend(nrow = 1, byrow = TRUE)) 

# Display plots
plot_sex_combined
plot_eth_combined

# Saving the plots 

# Sex interaction 
ggsave(file.path(output_fig, "Forestplot_Interaction_Sex_paper2.pdf"),
       plot = plot_sex_combined, width = 15, height = 20, dpi = 600, units = "in")

ggsave(file.path(output_fig, "Forestplot_Interaction_Sex_paper2.jpeg"),
       plot = plot_sex_combined, width = 15, height = 20, dpi = 600)

ggsave(file.path(output_fig, "Forestplot_Interaction_Sex_paper2.tiff"),
       plot = plot_sex_combined, width = 15, height = 20, dpi = 600, compression = "lzw")

# Ethnicity interaction
ggsave(file.path(output_fig, "Forestplot_Interaction_Ethnicity_paper2.pdf"),
       plot = plot_eth_combined, width = 15, height = 35, dpi = 600, units = "in")

ggsave(file.path(output_fig, "Forestplot_Interaction_Ethnicity_paper2.jpeg"),
       plot = plot_eth_combined, width = 15, height = 35,  dpi = 600)

ggsave(file.path(output_fig, "Forestplot_Interaction_Ethnicity_paper2.tiff"),
       plot = plot_eth_combined, width = 15, height = 35,  dpi = 600, compression = "lzw")





############## To be deleted - not important for the final script ###############



################################################################################
########################### Logistic regression models ######################### 
################################################################################

### 1. Define outcomes and fixed effects
outcomes <- c("aor_stiff", "alter_cSBP", "high_AIx2", "RM_tert", "PPA_tert")
fixed_effects_1 <- c("Age", "Sex", "Ethnicity2", "Education")
fixed_effects_2 <- c(fixed_effects_1, "Squash_minutes", "Curr_smoker", "Alcohol_dich", "BMI", "SBP", "DBP", "DM")
fixed_effects_3 <- c(fixed_effects_2, "Total_MDS")

### 2. Updated Generalized function for logistic regression models with error handling and debugging
run_logistic_regression <- function(df, outcome, model_name) {
  results <- data.frame()
  message("Starting logistic regression for outcome:", outcome)
  
  for (taxon in unique(df[[model_name]])) {
    taxon_data <- df %>% filter(!!sym(model_name) == taxon)
    
    # Skip if there is no data or if Abundance is all zeros
    if (nrow(taxon_data) == 0 || all(taxon_data$Abundance == 0, na.rm = TRUE)) {
      message("No data or zero abundances for taxon:", taxon)
      next
    }
    
    tryCatch({
      # Model fitting
      model_1 <- glm(as.formula(paste(outcome, "~ log2(Abundance + 1) +", paste(fixed_effects_1, collapse = "+"))), data = taxon_data, family = "binomial")
      model_2 <- glm(as.formula(paste(outcome, "~ log2(Abundance + 1) +", paste(fixed_effects_2, collapse = "+"))), data = taxon_data, family = "binomial")
      model_3 <- glm(as.formula(paste(outcome, "~ log2(Abundance + 1) +", paste(fixed_effects_3, collapse = "+"))), data = taxon_data, family = "binomial")
      
      # Extract and format results
      row <- data.frame(
        Taxon = taxon,
        Outcome = outcome,
        Model1_Estimate = exp(coef(model_1)["log2(Abundance + 1)"]),
        Model1_CI_Lower = exp(confint(model_1)["log2(Abundance + 1)", 1]),
        Model1_CI_Upper = exp(confint(model_1)["log2(Abundance + 1)", 2]),
        Model1_P = coef(summary(model_1))["log2(Abundance + 1)", "Pr(>|z|)"],
        
        Model2_Estimate = exp(coef(model_2)["log2(Abundance + 1)"]),
        Model2_CI_Lower = exp(confint(model_2)["log2(Abundance + 1)", 1]),
        Model2_CI_Upper = exp(confint(model_2)["log2(Abundance + 1)", 2]),
        Model2_P = coef(summary(model_2))["log2(Abundance + 1)", "Pr(>|z|)"],
        
        Model3_Estimate = exp(coef(model_3)["log2(Abundance + 1)"]),
        Model3_CI_Lower = exp(confint(model_3)["log2(Abundance + 1)", 1]),
        Model3_CI_Upper = exp(confint(model_3)["log2(Abundance + 1)", 2]),
        Model3_P = coef(summary(model_3))["log2(Abundance + 1)", "Pr(>|z|)"]
      )
      
      results <- rbind(results, row)  # Append to results
      message("Added results for taxon:", taxon, "and outcome:", outcome)
      
    }, error = function(e) {
      message("Error in taxon:", taxon, "-", e$message)
    })
  }
  
  return(results)
}

### 3. Run logistic regression for each outcome and tax level
results_family <- data.frame()
results_genus <- data.frame()

for (outcome in outcomes) {
  family_results <- run_logistic_regression(family_data, outcome, "Family")
  results_family <- rbind(results_family, family_results)
  
  genus_results <- run_logistic_regression(genus_data, outcome, "Genus")
  results_genus <- rbind(results_genus, genus_results)
}

### 4. Combine and save results
combined_results <- bind_rows(results_family, results_genus)
output_dir <- "/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/F_DataAnalysis/Multivariate models"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)  
write.csv(combined_results, file = file.path(output_dir,  "logistic_regression_results.csv"), row.names = FALSE)

# Check the structure to ensure `Outcome` column exists and inspect the data
print("Preview of combined results:")
print(head(combined_results))

### 5. Simplified Plotting function with updated outcome labels and fixed x-axis limits
plot_forest <- function(results, outcome) {
  # Define custom labels for the outcomes
  outcome_labels <- c(
    "aor_stiff" = "Arterial Stiffness",
    "alter_cSBP" = "High Central SBP",
    "high_AIx2" = "Augmentation Index (T3 vs T2 and T1)",
    "RM_tert" = "Reflection Magnitude (High vs. Low tertile)",
    "PPA_tert" = "Pulse Pressure Amplification (High vs. Low tertile)"
  )
  
  # Use the custom label for the title
  title_text <- outcome_labels[outcome]
  
  plot_data <- results %>% filter(Outcome == outcome)
  
  # Reshape data for plotting
  plot_data_long <- plot_data %>%
    dplyr::select(Taxon, Outcome, 
                  Model1_Estimate, Model1_CI_Lower, Model1_CI_Upper, Model1_P,
                  Model2_Estimate, Model2_CI_Lower, Model2_CI_Upper, Model2_P,
                  Model3_Estimate, Model3_CI_Lower, Model3_CI_Upper, Model3_P) %>%
    pivot_longer(
      cols = starts_with("Model"),
      names_to = c("Model", ".value"),
      names_pattern = "(Model[123])_(Estimate|CI_Lower|CI_Upper|P)"
    ) %>%
    mutate(
      Taxon = factor(Taxon, levels = unique(Taxon)),
      Model = factor(Model, levels = c("Model1", "Model2", "Model3"))
    )
  
  # Create the plot with fixed x-axis limits
  ggplot(plot_data_long, aes(x = Taxon, y = Estimate, color = Model)) +
    geom_point(position = position_dodge(width = 0.7), size = 2) +
    geom_errorbar(aes(ymin = CI_Lower, ymax = CI_Upper), width = 0.2, position = position_dodge(width = 0.7)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black") +
    theme_minimal() +
    labs(title = title_text, x = "Taxon", y = "Odds Ratio (95% CI)") +
    scale_y_log10(limits = c(0.25, 2.50)) +
    coord_flip() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      axis.text.y = element_text(size = 10),
      axis.text.x = element_text(size = 10),
      axis.title.x = element_text(size = 12),
      legend.position = "right",
      legend.title = element_blank()
    )
}

### 6. Generating forest plots for each outcome
output_dir <- "/Volumes/datamanagement-4/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Multivariate_models"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
for (outcome in outcomes) {
  plot <- plot_forest(combined_results, outcome)
  ggsave(filename = file.path(output_dir, paste0("forest_plot_", outcome, ".pdf")), 
         plot = plot, width = 8, height = 16, units = "in", dpi = 400)
}

################################################################################################
### Combined forest plot (logistic models) for paper 1 (outcomes: AS, high cSBP, AIx tert) #####
################################################################################################

# Define path to results file
results_file <- "/Volumes/datamanagement-5/Research/CVH/HELIUS-microbiome/F_DataAnalysis/Multivariate models/logistic_regression_results.csv"

# Read the logistic model results
logistic_results <- read_csv(results_file, show_col_types = FALSE)
print(head(logistic_results))

# Define the selected outcomes
selected_outcomes <- c("aor_stiff", "alter_cSBP", "high_AIx2")

# Rename outcomes for clearer labels
outcome_labels <- c(
  "aor_stiff" = "Arterial Stiffness",
  "alter_cSBP" = "High Central SBP",
  "high_AIx2" = "High AIx Tertile"
)

# Filter only relevant outcomes
filtered_results <- logistic_results %>%
  filter(Outcome %in% selected_outcomes) %>%
  mutate(Outcome = factor(Outcome, levels = selected_outcomes, labels = outcome_labels)) 

print(head(filtered_results))

# Identify families & genera correctly
filtered_results <- filtered_results %>%
  mutate(TaxonGroup = ifelse(grepl("aceae$", Taxon), "Families", "Genera")) %>%
  mutate(TaxonGroup = factor(TaxonGroup, levels = c("Families", "Genera")))

filtered_results$TaxonGroup[filtered_results$Taxon == "XIII"] <- "Families"

print(table(filtered_results$TaxonGroup))

# Convert to long format to include all models
plot_data <- filtered_results %>%
  pivot_longer(
    cols = starts_with("Model"),
    names_to = c("Model", ".value"),
    names_pattern = "(Model[123])_(Estimate|CI_Lower|CI_Upper|P)"
  ) %>%
  mutate(
    Model = factor(Model, levels = c("Model1", "Model2", "Model3"), labels = c("Model 1", "Model 2", "Model 3")),
    Outcome = factor(Outcome, levels = c("Arterial Stiffness", "High Central SBP", "High AIx Tertile"))
  )

# Identify statistically significant taxa (Model 2 p-value < 0.05)
significant_taxa <- filtered_results %>%
  filter(Model2_P < 0.05) %>%
  pull(Taxon)

# Modify Taxon labels: Bold if significant in Model 2
plot_data <- plot_data %>%
  mutate(
    Taxon = ifelse(Taxon %in% significant_taxa, paste0("**", Taxon, "**"), Taxon)
  )

# Order taxa alphabetically within their respective groups (A to Z)
plot_data <- plot_data %>%
  arrange(TaxonGroup, Outcome, Taxon) %>%  
  mutate(Taxon = fct_relevel(Taxon, unique(Taxon)))

# Define colors for models
model_colors <- c("Model 1" = "#E41A1C", "Model 2" = "#377EB8", "Model 3" = "#4DAF4A")  

# Define dynamic x-axis limits for each outcome
x_limits <- plot_data %>%
  group_by(Outcome) %>%
  summarise(x_min = min(CI_Lower, na.rm = TRUE), x_max = max(CI_Upper, na.rm = TRUE))

# Generate Forest Plot
fp_combined <- ggplot(plot_data, aes(x = Estimate, y = fct_rev(Taxon), color = Model)) +
  geom_point(size = 1.5, position = position_dodge(width = 0.6)) +  
  geom_errorbarh(aes(xmin = CI_Lower, xmax = CI_Upper), 
                 height = 0.3, linewidth = 0.5, position = position_dodge(width = 0.6)) +  
  geom_vline(xintercept = 1, linetype = "dashed", color = "black") + 
  scale_color_manual(values = model_colors) +  
  
  # Facet by TaxonGroup (Families vs Genera) and Outcome with dynamic x-axis
  facet_grid(TaxonGroup ~ Outcome, scales = "free", space = "free_y", 
             labeller = labeller(Outcome = as_labeller(outcome_labels))) +  
  
  # Labels and theme adjustments
  labs(x = "Odds Ratio (95% CI)", y = "Taxa", color = "Model") +
  theme_minimal() +
  theme(
    strip.text.x = element_text(face = "bold", size = 12, color = "black", hjust = 0.5), 
    strip.background.x = element_rect(fill = "gray90"),  
    strip.text.y = element_text(face = "bold", size = 12, color = "black"),  
    strip.background.y = element_rect(fill = "white"),  
    axis.text.y = element_markdown(size = 9, hjust = 1),  # Enable markdown for bold text
    axis.text.x = element_text(size = 10),
    legend.position = "bottom",
    legend.text = element_text(size = 9),
    legend.box.spacing = unit(0.3, "cm"),
    panel.spacing.y = unit(1.8, "lines"),  
    panel.spacing.x = unit(1.5, "lines"),  
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    panel.grid.major.y = element_line(color = "grey90"),  
    panel.grid.minor.y = element_blank(), 
    plot.margin = margin(t = 10, r = 10, b = 10, l = 10),  
    axis.title.x = element_text(margin = margin(t = 12), face = "bold"),
    axis.title.y = element_text(face = "bold")
  )
print(fp_combined)

# Define output path and save the figure
output_path <- "/Volumes/datamanagement-5/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Multivariate_models/Forestplot_combined_logistic_paper1.pdf"
ggsave(output_path, plot = fp_combined, device = "pdf", width = 12, height = 20, units = "in", dpi = 600)
ggsave("/Volumes/datamanagement-5/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Multivariate_models/Forestplot_combined_logistic_paper1.jpeg", 
       plot = fp_combined, device = "jpeg", width = 12, height = 20, units = "in", dpi = 600)
ggsave("/Volumes/datamanagement-5/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Multivariate_models/Forestplot_combined_logistic_paper1.tiff", 
       plot = fp_combined, device = "tiff", width = 12, height = 20, units = "in", dpi = 600, compression = "lzw")

################################################################################
#### Alternative forest plot (including suggestions from reviewers)
## Plotting only genera, using a cleaner style 

# Load logistic regression results
results_file <- "/Volumes/datamanagement-5/Research/CVH/HELIUS-microbiome/F_DataAnalysis/Multivariate models/logistic_regression_results.csv"
logistic_results <- read_csv(results_file, show_col_types = FALSE)

# Define outcomes and labels
selected_outcomes <- c("aor_stiff", "alter_cSBP", "high_AIx2")
outcome_labels <- c(
  "aor_stiff" = "Arterial Stiffness",
  "alter_cSBP" = "High Central SBP",
  "high_AIx2" = "High AIx Tertile"
)

# Filter and relabel outcomes
filtered_results <- logistic_results %>%
  filter(Outcome %in% selected_outcomes) %>%
  mutate(
    Outcome = factor(Outcome, levels = selected_outcomes, labels = outcome_labels),
    TaxonGroup = ifelse(grepl("aceae$", Taxon), "Families", "Genera")
  )

# Keep only genera
filtered_results <- filtered_results %>%
  filter(TaxonGroup == "Genera")

# Pivot to long format for plotting
plot_data <- filtered_results %>%
  pivot_longer(
    cols = starts_with("Model"),
    names_to = c("Model", ".value"),
    names_pattern = "(Model[123])_(Estimate|CI_Lower|CI_Upper|P)"
  ) %>%
  mutate(
    Model = factor(Model, levels = c("Model1", "Model2", "Model3"),
                   labels = c("Model 1", "Model 2", "Model 3")),
    Outcome = factor(Outcome, levels = outcome_labels)
  )

# Identify taxa significant in either Model 2 or 3
sig_taxa <- filtered_results %>%
  filter(Model2_P < 0.05 | Model3_P < 0.05) %>%
  pull(Taxon) %>% unique()

# Bold labels for significant taxa
plot_data <- plot_data %>%
  mutate(
    Taxon = ifelse(Taxon %in% sig_taxa, paste0("**", Taxon, "**"), Taxon)
  )

# Order taxa alphabetically (top to bottom)
plot_data <- plot_data %>%
  mutate(Taxon = factor(Taxon, levels = sort(unique(Taxon)))) %>%
  mutate(Taxon = fct_rev(Taxon))  # Flip to top-down

# Define colors
model_colors <- c("Model 1" = "#D62728", "Model 2" = "#1F77B4", "Model 3" = "#2CA02C")

# Generate the plot
fp_final <- ggplot(plot_data, aes(x = Estimate, y = Taxon, color = Model)) +
  geom_point(size = 2, position = position_dodge(width = 0.6)) +
  geom_errorbarh(aes(xmin = CI_Lower, xmax = CI_Upper),
                 height = 0.25, linewidth = 0.5,
                 position = position_dodge(width = 0.6)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "black") +
  scale_color_manual(values = model_colors) +
  facet_wrap(~ Outcome, scales = "free_x", nrow = 1) +
  labs(x = "Odds Ratio (95% CI)", y = "Genera", color = "Model") +
  theme_minimal(base_size = 14) +
  theme(
    strip.text = element_text(face = "bold", size = 15),
    axis.text.y = element_markdown(size = 12, lineheight = 1.4),
    axis.text.x = element_text(size = 12),
    axis.title.x = element_text(face = "bold", size = 14, margin = margin(t = 10)),
    axis.title.y = element_text(face = "bold", size = 14),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 13),
    legend.text = element_text(size = 12),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.spacing.x = unit(1.5, "lines"),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 10)
  )

print(fp_final)

# Define output path and save the figure
output_path <- "/Volumes/datamanagement-5/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Multivariate_models/Forestplot_combined_logistic_paper1_adjusted.pdf"
ggsave(output_path, plot = fp_final, device = "pdf", width = 12, height = 20, units = "in", dpi = 600)
ggsave("/Volumes/datamanagement-5/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Multivariate_models/Forestplot_combined_logistic_paper1_adjusted.jpeg", 
       plot = fp_final, device = "jpeg", width = 12, height = 20, units = "in", dpi = 600)
ggsave("/Volumes/datamanagement-5/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Multivariate_models/Forestplot_combined_logistic_paper1_adjusted.tiff", 
       plot = fp_final, device = "tiff", width = 12, height = 20, units = "in", dpi = 600, compression = "lzw")

################################################################################################
### Combined forest plot (logistic models) for paper 2 (outcomes: RM tert, PPA tert) #####
################################################################################################

# Define path to results file
results_file <- "/Volumes/datamanagement-2/Research/CVH/HELIUS-microbiome/F_DataAnalysis/Multivariate models/logistic_regression_results.csv"

# Read the logistic model results
logistic_results <- read_csv(results_file, show_col_types = FALSE)
print(head(logistic_results))

# Define the selected outcomes
selected_outcomes <- c("RM_tert", "PPA_tert")

# Rename outcomes for clearer labels
outcome_labels <- c(
  "RM_tert" = "RM Tertiles (High vs Low)",
  "PPA_tert" = "PPA Tertiles (High vs Low)"
)

# Filter only relevant outcomes
filtered_results <- logistic_results %>%
  filter(Outcome %in% selected_outcomes) %>%
  mutate(Outcome = factor(Outcome, levels = selected_outcomes, labels = outcome_labels)) 

print(head(filtered_results))

# Identify families & genera correctly
filtered_results <- filtered_results %>%
  mutate(TaxonGroup = ifelse(grepl("aceae$", Taxon), "Families", "Genera")) %>%
  mutate(TaxonGroup = factor(TaxonGroup, levels = c("Families", "Genera")))

filtered_results$TaxonGroup[filtered_results$Taxon == "XIII"] <- "Families"

print(table(filtered_results$TaxonGroup))

# Convert to long format to include all models
plot_data <- filtered_results %>%
  pivot_longer(
    cols = starts_with("Model"),
    names_to = c("Model", ".value"),
    names_pattern = "(Model[123])_(Estimate|CI_Lower|CI_Upper|P)"
  ) %>%
  mutate(
    Model = factor(Model, levels = c("Model1", "Model2", "Model3"), labels = c("Model 1", "Model 2", "Model 3")),
    Outcome = factor(Outcome, levels = c("RM Tertiles (High vs Low)", "PPA Tertiles (High vs Low)"))
  )

# Identify statistically significant taxa (Model 2 p-value < 0.05)
significant_taxa <- filtered_results %>%
  filter(Model2_P < 0.05) %>%
  pull(Taxon)

# Modify Taxon labels: Bold if significant in Model 2
plot_data <- plot_data %>%
  mutate(
    Taxon = ifelse(Taxon %in% significant_taxa, paste0("**", Taxon, "**"), Taxon)
  )

# Order taxa alphabetically within their respective groups (A to Z)
plot_data <- plot_data %>%
  arrange(TaxonGroup, Outcome, Taxon) %>%  
  mutate(Taxon = fct_relevel(Taxon, unique(Taxon)))

# Define colors for models
model_colors <- c("Model 1" = "#E41A1C", "Model 2" = "#377EB8", "Model 3" = "#4DAF4A")  

# Define dynamic x-axis limits for each outcome
x_limits <- plot_data %>%
  group_by(Outcome) %>%
  summarise(x_min = min(CI_Lower, na.rm = TRUE), x_max = max(CI_Upper, na.rm = TRUE))

# Generate Forest Plot
fp_combined2 <- ggplot(plot_data, aes(x = Estimate, y = fct_rev(Taxon), color = Model)) +
  geom_point(size = 1.5, position = position_dodge(width = 0.6)) +  
  geom_errorbarh(aes(xmin = CI_Lower, xmax = CI_Upper), 
                 height = 0.3, linewidth = 0.5, position = position_dodge(width = 0.6)) +  
  geom_vline(xintercept = 1, linetype = "dashed", color = "black") + 
  scale_color_manual(values = model_colors) +  
  
  # Facet by TaxonGroup (Families vs Genera) and Outcome with dynamic x-axis
  facet_grid(TaxonGroup ~ Outcome, scales = "free", space = "free_y", 
             labeller = labeller(Outcome = as_labeller(outcome_labels))) +  
  
  # Labels and theme adjustments
  labs(x = "Odds Ratio (95% CI)", y = "Taxa", color = "Model") +
  theme_minimal() +
  theme(
    strip.text.x = element_text(face = "bold", size = 12, color = "black", hjust = 0.5), 
    strip.background.x = element_rect(fill = "gray90"),  
    strip.text.y = element_text(face = "bold", size = 12, color = "black"),  
    strip.background.y = element_rect(fill = "white"),  
    axis.text.y = element_markdown(size = 9, hjust = 1),  # Enable markdown for bold text
    axis.text.x = element_text(size = 10),
    legend.position = "bottom",
    legend.text = element_text(size = 9),
    legend.box.spacing = unit(0.3, "cm"),
    panel.spacing.y = unit(1.8, "lines"),  
    panel.spacing.x = unit(1.5, "lines"),  
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    panel.grid.major.y = element_line(color = "grey90"),  
    panel.grid.minor.y = element_blank(), 
    plot.margin = margin(t = 10, r = 10, b = 10, l = 10),  
    axis.title.x = element_text(margin = margin(t = 12), face = "bold"),
    axis.title.y = element_text(face = "bold")
  )
print(fp_combined2)

# Define output path and save the figure
output_path <- "/Volumes/datamanagement-35/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Multivariate_models/Forestplot_combined_logistic_paper2.pdf"
ggsave(output_path, plot = fp_combined2, device = "pdf", width = 10, height = 20, units = "in", dpi = 400)


################################################################################
#################### Logistic models: testing interactions #####################
################################################################################

# Define outcomes and fixed effects for logistic regression with interactions
outcomes <- c("aor_stiff", "alter_cSBP", "high_AIx2", "RM_tert", "PPA_tert")
fixed_effects_1 <- c("Age", "Sex", "Ethnicity2", "Education")
fixed_effects_2 <- c(fixed_effects_1, "Squash_minutes", "Curr_smoker", "Alcohol_dich", "BMI", "SBP", "DBP", "DM")
fixed_effects_3 <- c(fixed_effects_2, "Total_MDS")
interaction_vars <- c("Sex", "Ethnicity2")

# Function to compute odds ratios for all levels of the interaction variable
compute_odds_ratios <- function(model, main_effect_name, interaction_var, interaction_var_levels) {
  coef_data <- summary(model)$coefficients
  coef_names <- rownames(coef_data)
  vcov_matrix <- vcov(model) 
  
  results <- data.frame(
    Level = character(),
    Estimate = numeric(),
    CI_Lower = numeric(),
    CI_Upper = numeric(),
    P_Value = numeric(),
    stringsAsFactors = FALSE
  )
  
  # Compute OR for Reference Level (Main Effect Only)
  if (main_effect_name %in% coef_names) {
    main_effect <- coef_data[main_effect_name, ]
    std_error <- sqrt(vcov_matrix[main_effect_name, main_effect_name])  
    ci <- exp(main_effect["Estimate"] + c(-1.96, 1.96) * std_error)  
    
    # Compute p-value using correct Z-score method
    z_score <- main_effect["Estimate"] / std_error
    p_value <- 2 * (1 - pnorm(abs(z_score)))
    
    results <- rbind(results, data.frame(
      Level = "Reference",
      Estimate = exp(main_effect["Estimate"]),
      CI_Lower = ci[1],
      CI_Upper = ci[2],
      P_Value = p_value
    ))
  } else {
    message("Main effect not found: ", main_effect_name)
  }
  
  # Compute ORs for Interaction Levels
  for (level in interaction_var_levels) {
    interaction_term <- paste0(main_effect_name, ":", interaction_var, level) 
    
    if (interaction_term %in% coef_names) {
      main_effect_estimate <- coef_data[main_effect_name, "Estimate"]
      interaction_effect <- coef_data[interaction_term, ]
      
      combined_estimate <- main_effect_estimate + interaction_effect["Estimate"]
      
      # Corrected Standard Error for Interaction Term
      combined_std_error <- sqrt(
        vcov_matrix[main_effect_name, main_effect_name] +
          vcov_matrix[interaction_term, interaction_term] +
          2 * vcov_matrix[main_effect_name, interaction_term]
      )
      
      combined_ci <- exp(combined_estimate + c(-1.96, 1.96) * combined_std_error) 
      
      # Compute p-value using Wald test for the combined effect
      z_score_combined <- combined_estimate / combined_std_error
      p_value_combined <- 2 * (1 - pnorm(abs(z_score_combined)))
      
      results <- rbind(results, data.frame(
        Level = level,
        Estimate = exp(combined_estimate),
        CI_Lower = combined_ci[1],
        CI_Upper = combined_ci[2],
        P_Value = p_value_combined  
      ))
    } else {
      message("Interaction term not found for level: ", level)
    }
  }
  
  return(results)
}

# Function to run hierarchical logistic models with interactions
run_logistic_interaction_models_hierarchical <- function(df, outcome, taxon_column, interaction_var) {
  results_with_odds_ratios <- data.frame(
    Taxon = character(),
    Outcome = character(),
    Interaction_Var = character(),
    Level = character(),
    Model = character(),
    Estimate = numeric(),
    CI_Lower = numeric(),
    CI_Upper = numeric(),
    P_Value = numeric(),
    stringsAsFactors = FALSE
  )
  
  for (taxon in unique(df[[taxon_column]])) {
    taxon_data <- df %>% filter((!!sym(taxon_column)) == taxon)
    
    if (nrow(taxon_data) == 0 || all(taxon_data$Abundance == 0, na.rm = TRUE)) {
      message("Skipping taxon with no data or zero abundances: ", taxon)
      next
    }
    
    tryCatch({
      # Define model formulas
      formulas <- list(
        Model1 = as.formula(paste(outcome, "~ log2(Abundance + 1) *", interaction_var, "+", paste(fixed_effects_1, collapse = "+"))),
        Model2 = as.formula(paste(outcome, "~ log2(Abundance + 1) *", interaction_var, "+", paste(fixed_effects_2, collapse = "+"))),
        Model3 = as.formula(paste(outcome, "~ log2(Abundance + 1) *", interaction_var, "+", paste(fixed_effects_3, collapse = "+")))
      )
      
      # Fit models and collect results
      for (model_name in names(formulas)) {
        model <- glm(formulas[[model_name]], data = taxon_data, family = "binomial")
        
        # Detect levels of the interaction variable
        interaction_var_levels <- unique(taxon_data[[interaction_var]])
        
        # Compute odds ratios
        odds_ratio_results <- compute_odds_ratios(model, "log2(Abundance + 1)", interaction_var, interaction_var_levels)
        
        # Append taxon and outcome information
        odds_ratio_results <- odds_ratio_results %>%
          mutate(
            Taxon = taxon,
            Outcome = outcome,
            Interaction_Var = interaction_var,
            Model = model_name
          )
        
        results_with_odds_ratios <- bind_rows(results_with_odds_ratios, odds_ratio_results)
      }
      
    }, error = function(e) {
      message("Error with taxon: ", taxon, ", outcome: ", outcome, ", interaction: ", interaction_var, " - ", e$message)
    })
  }
  
  return(results_with_odds_ratios)
}

# Run the hierarchical logistic models for each outcome and interaction variable
results_interaction <- data.frame()

for (outcome in outcomes) {
  for (interaction_var in interaction_vars) {
    family_results <- run_logistic_interaction_models_hierarchical(family_data, outcome, "Family", interaction_var)
    results_interaction <- bind_rows(results_interaction, family_results)
    
    genus_results <- run_logistic_interaction_models_hierarchical(genus_data, outcome, "Genus", interaction_var)
    results_interaction <- bind_rows(results_interaction, genus_results)
  }
}

# Save results
output_dir <- "/Volumes/datamanagement-5/Research/CVH/HELIUS-microbiome/F_DataAnalysis/Multivariate models"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(results_interaction, file = file.path(output_dir, "logistic_interaction_results.csv"), row.names = FALSE)


###### Now plotting the interaction results 

# Set output directory
output_inter <- "/Volumes/datamanagement-5/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Multivariate_models/logistic_interaction"
dir.create(output_inter, recursive = TRUE, showWarnings = FALSE)

# Load results of logistic regression interaction models
results_interaction <- read.csv(file.path(output_dir, "logistic_interaction_results.csv"))

# Ensure Model is correctly formatted as a factor
results_interaction <- results_interaction %>%
  mutate(
    Model = factor(Model, levels = unique(Model), labels = c("Model 1", "Model 2", "Model 3")),
    Level = case_when( # Rename reference categories
      Interaction_Var == "Sex" & Level == "Reference" ~ "Male",
      Interaction_Var == "Ethnicity2" & Level == "Reference" ~ "Dutch",
      TRUE ~ Level
    )
  )

# Filter results but retain all levels of the interaction variable for comparison
filtered_results_ethnicity <- results_interaction %>%
  filter(Interaction_Var == "Ethnicity2" & Level != "Other") %>%  # Remove "Other"
  mutate(TaxonGroup = ifelse(grepl("aceae$", Taxon), "Families", "Genera"),
         Level = factor(Level, levels = sort(unique(Level))))  # Sort ethnicity panels alphabetically

filtered_results_sex <- results_interaction %>%
  filter(Interaction_Var == "Sex") %>%
  mutate(TaxonGroup = ifelse(grepl("aceae$", Taxon), "Families", "Genera"))

# Check if filtered data is empty
if (nrow(filtered_results_ethnicity) == 0) {
  message("⚠️ Warning: No significant results found for Ethnicity interactions! No plots will be generated.")
}
if (nrow(filtered_results_sex) == 0) {
  message("⚠️ Warning: No significant results found for Sex interactions! No plots will be generated.")
}

# Define model colors
model_colors <- c("Model 1" = "#E41A1C", "Model 2" = "#377EB8", "Model 3" = "#4DAF4A")  

# Define function to determine dynamic x-axis limits **per outcome and interaction**
determine_x_limits <- function(data, outcome_label, interaction_var) {
  outcome_x_limits <- data %>%
    filter(Outcome == outcome_label & Interaction_Var == interaction_var) %>%
    summarise(
      x_min = min(CI_Lower, na.rm = TRUE),
      x_max = max(CI_Upper, na.rm = TRUE)
    )
  
  return(outcome_x_limits)
}

# Function to create forest plots for logistic regression interactions
plot_forest_interactions_logistic <- function(data, outcome_label, interaction_var) {
  
  # Get dynamic x-axis limits for the specific outcome-interaction combination
  x_limits <- determine_x_limits(data, outcome_label, interaction_var)
  
  ggplot(data %>% filter(Outcome == outcome_label), 
         aes(x = Estimate, 
             y = fct_reorder(Taxon, desc(Taxon)),  
             color = Model)) +  
    geom_point(size = 1.5, position = position_dodge(width = 0.6)) +  
    geom_errorbarh(aes(xmin = CI_Lower, xmax = CI_Upper), 
                   height = 0.3, linewidth = 0.4, position = position_dodge(width = 0.6)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "black") +  
    scale_x_log10(limits = c(x_limits$x_min, x_limits$x_max)) +  # **Outcome-Interaction specific limits**
    scale_color_manual(values = model_colors, name = "Model") +  
    coord_cartesian(xlim = c(x_limits$x_min, x_limits$x_max)) +  
    
    # Facet by TaxonGroup and Level
    facet_grid(TaxonGroup ~ Level, scales = "free_y", space = "free_y") +  
    
    # Labels and theme adjustments
    labs(x = "Odds Ratio (95% CI)", y = "Taxa", color = "Model") + 
    
    theme_minimal() +
    theme(
      strip.text.x = element_text(face = "bold", size = 12, color = "black", hjust = 0.5), 
      strip.background.x = element_rect(fill = "gray90"),  
      strip.text.y = element_text(face = "bold", size = 12, color = "black"),  
      strip.background.y = element_rect(fill = "white"),  
      axis.text.y = element_text(size = 10, hjust = 1),  
      axis.text.x = element_text(size = 10),
      legend.position = "bottom",
      legend.text = element_text(size = 9),
      legend.box.spacing = unit(0.3, "cm"),
      panel.spacing.y = unit(3, "lines"),  
      panel.spacing.x = unit(1.5, "lines"),  
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      panel.grid.major.y = element_line(color = "grey90"),  
      panel.grid.minor.y = element_blank(), 
      plot.margin = margin(t = 10, r = 10, b = 10, l = 10),  
      axis.title.x = element_text(margin = margin(t = 12), face = "bold"),
      axis.title.y = element_text(face = "bold")
    )
}

# Generate and Save Plots for Ethnicity2
if (nrow(filtered_results_ethnicity) > 0) {
  for (outcome in unique(filtered_results_ethnicity$Outcome)) {
    plot <- plot_forest_interactions_logistic(filtered_results_ethnicity, outcome, "Ethnicity2")
    ggsave(filename = file.path(output_inter, paste0("ethnicity_interaction_plot_", outcome, ".pdf")), 
           plot = plot, width = 20, height = 16, dpi = 400)
  }
}

# Generate and Save Plots for Sex
if (nrow(filtered_results_sex) > 0) {
  for (outcome in unique(filtered_results_sex$Outcome)) {
    plot <- plot_forest_interactions_logistic(filtered_results_sex, outcome, "Sex")
    ggsave(filename = file.path(output_inter, paste0("sex_interaction_plot_", outcome, ".pdf")), 
           plot = plot, width = 10, height = 13, dpi = 400)
  }
}


########## Plots to show interaction by ethnicity in logistic models - Paper 1 ###########

# Set output directory
output_inter <- "/Volumes/datamanagement-5/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Multivariate_models/logistic_interaction"
dir.create(output_inter, recursive = TRUE, showWarnings = FALSE)

# Load logistic interaction model results
results_interaction <- read.csv(file.path(output_dir, "logistic_interaction_results.csv"))

# Define outcomes to include
outcomes_to_plot <- c("aor_stiff", "alter_cSBP", "high_AIx2")

# Define ethnicity order and color palette
ethnicity_order <- c("Dutch", "African Surinamese", "Ghanaian", "Moroccan", "South-Asian Surinamese", "Turkish")
ethnicity_palette <- c(
  "Dutch" = "#1f77b4",
  "African Surinamese" = "#2ca02c",
  "Ghanaian" = "#ff7f0e",
  "Moroccan" = "#d62728",
  "South-Asian Surinamese" = "#9467bd",
  "Turkish" = "#8c564b"
)

# Filter for Model 2 and genus level interactions by ethnicity
ethnicity_data <- results_interaction %>%
  filter(
    Interaction_Var == "Ethnicity2",
    Model == "Model 2",
    Outcome %in% outcomes_to_plot,
    !grepl("aceae$", Taxon) # Keep only genus-level
  )

# Split reference (Dutch) and non-reference rows
ref_rows <- ethnicity_data %>% filter(Level == "Dutch")
nonref_rows <- ethnicity_data %>% filter(Level != "Dutch")

# Join reference and comparison groups
merged <- inner_join(nonref_rows, ref_rows,
                     by = c("Taxon", "Outcome"),
                     suffix = c("_nonref", "_ref"))

# Identify genera with opposite direction and significance in any group
merged_consistent <- merged %>%
  filter(
    ((Estimate_nonref > 1 & Estimate_ref < 1) | (Estimate_nonref < 1 & Estimate_ref > 1)) &
      (P_Value_nonref < 0.05 | P_Value_ref < 0.05)
  )

# Identify relevant genera
significant_taxa <- unique(merged_consistent$Taxon)

# Expand all taxa/outcome combinations to include in plot
all_taxa_outcomes <- expand.grid(
  Taxon = significant_taxa,
  Outcome = outcomes_to_plot
)

# Prepare data for plotting
plot_data <- ethnicity_data %>%
  inner_join(all_taxa_outcomes, by = c("Taxon", "Outcome")) %>%
  mutate(
    Outcome = factor(Outcome,
                     levels = c("aor_stiff", "alter_cSBP", "high_AIx2"),
                     labels = c("Arterial Stiffness", "High Central SBP", "High AIx Tertile")),
    Taxon = gsub("_", " ", Taxon),
    Taxon = fct_rev(factor(Taxon)),
    Group = ifelse(Level == "Reference", "Dutch", Level),
    Group = factor(Group, levels = rev(ethnicity_order))
  )

# Define common x-axis breaks based on full range
x_min <- floor(min(plot_data$CI_Lower, na.rm = TRUE) * 10) / 10
x_max <- ceiling(max(plot_data$CI_Upper, na.rm = TRUE) * 10) / 10
tick_breaks <- pretty(c(x_min, x_max), n = 5)

# Create the plot
p_ethnicity_logist <- ggplot(plot_data, aes(x = Estimate, y = Taxon, color = Group, group = Group)) +
  geom_point(position = position_dodge(width = 0.7), size = 1.6) +
  geom_errorbarh(aes(xmin = CI_Lower, xmax = CI_Upper),
                 position = position_dodge(width = 0.7), height = 0.3, linewidth = 0.3) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray40", linewidth = 0.3) +
  facet_wrap(~Outcome, ncol = 3, scales = "free_x") +
  scale_x_continuous(breaks = tick_breaks) +
  scale_color_manual(
    values = ethnicity_palette[rev(ethnicity_order)],
    breaks = ethnicity_order
  ) +
  labs(
    x = "Odds Ratio (95% CI)",
    y = NULL,
    color = "Ethnic group"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    axis.text.y = element_text(size = 8),
    axis.text.x = element_text(size = 8),
    strip.text = element_text(size = 10, face = "bold"),
    axis.title.x = element_text(face = "bold", margin = margin(t = 10)),
    panel.grid = element_blank(),
    panel.spacing = unit(2, "lines")
  )

p_ethnicity_logist

# Saving the plots 
output_inter <- "/Volumes/datamanagement-5/Research/CVH/HELIUS-microbiome/G_Output/3_OtherOutput/Figures/Multivariate_models/logistic_interaction"
dir.create(output_inter, recursive = TRUE, showWarnings = FALSE)

ggsave(file.path(output_inter, "Interaction_Ethnicity_Model2_Genus_logistic.pdf"),
       plot = p_ethnicity_logist, width = 12, height = 20, device = pdf)

ggsave(file.path(output_inter, "Interaction_Ethnicity_Model2_Genus_logistic.jpeg"),
       plot = p_ethnicity_logist, width = 12, height = 20, dpi = 300)

ggsave(file.path(output_inter, "Interaction_Ethnicity_Model2_Genus_logistic.tiff"),
       plot = p_ethnicity_logist, width = 12, height = 20, dpi = 300,
       device = "tiff", compression = "lzw")





