#######################################################################
############# Metadata cleaning and preparation  ######################
#######################################################################

# Prepared by: Juliana Hernandez || j.a.hernandezvargas@umcutrecht.nl

### 1. Load libraries
pacman::p_load(rio, haven, tidyverse, dplyr, ggsci, mixOmics, ggpubr, vegan,
               Amelia, phyloseq, lubridate, naniar, readr, stringr)

### 2. Set working directory
dir <- "/Volumes/datamanagement-15/Research/CVH/HELIUS-microbiome/E_ResearchData/0_DataPreparation/1_SourceData/"
setwd(dir)

### 3. Load metadata
meta_data <- as.data.frame(haven::read_sav(str_c(dir,"RawData/230727_HELIUS data Juliana Hernandez Vargas2.sav")))

head(meta_data)
View(meta_data)
names(meta_data)
rownames(meta_data) <- meta_data$Heliusnr

### 3. Get a clean dataframe

# Select the important variables for the project
clean_mdata <- meta_data %>% ## Rename the variables
  dplyr::select(ID = Heliusnr, Age = H1_lft, Sex = H1_geslacht, Ethnicity = H1_EtnTotaal, 
                Marital_status = H1_Burgsta, Education = H1_Opleid, Occupation = H1_Arbeidsparticipatie, 
                Occupat_level = H1_BeroepsNiveau, Squash_minutes = H1_Squash_totmwk, Squash_score = H1_Squash_totscor, 
                Squash_goal = H1_Squash_rlbew, Smoking = H1_Roken, Pack_years = H1_PackYears, 
                Alcohol_dich = H1_AlcoholJN, Alcohol_cat = H1_AlcoholConsumption, BMI = H1_LO_BMI, 
                Waist_circ = H1_LO_GemMiddel, Hip_circ = H1_LO_GemHeup, WHR = H1_LO_WHR, Fat_percent = H1_BIA_FatPercent, 
                SBP = H1_LO_GemBPSysZit, DBP = H1_LO_GemBPDiaZit, HRate = H1_LO_GemBPHRZit, HT_WHO = H1_HT_BPMed, 
                Any_LBPmed = H1_Antihypertensiva, Anti_HT2 = H1_AntihypertensivaC02, Diuretics = H1_AntihypertensivaC03,
                Bblockers = H1_AntihypertensivaC07, CCblockers = H1_AntihypertensivaC08, 
                ARBs = H1_AntihypertensivaC09,  DM = H1_Diabetes_GlucMed, DM_med = H1_Diabetesmiddelen, 
                Lipid_med = H1_Antilipaemica, MetSyn = H1_MetSyn_MetabolicSyndrome, Creat_clear = H1_eCC, MDRD = H1_MDRD_eGFR, 
                CKDEPI = H1_CKDEPI_eGFR, CKDEPI_stage = H1_CKDEPI_stage, Microalbum = H1_Microalbuminurie, 
                Microalbum_cat = H1_ACR_KDIGO, CKD_risk = H1_CKDrisk_KDIGO, eGFR_norace = H1_CKDEPIcr21_eGFR_corrected, 
                CKD_stagenorace = H1_CKDEPIcr21_stage_corrected, CKD_risknorace = H1_CKDrisk_KDIGO_cr21_corrected,
                Antibiotics = H1_Antibiotica, Antithromb = H1_Antithrombotica, Corticosteroid = H1_Corticosteroiden,
                System_steroids = H1_SystSteroiden, ### CV Risk scores (pending)
                Glucose = H1_Lab_UitslagGLUC, HbA1C = H1_Lab_UitslagIH1C, Chol = H1_Lab_UitslagCHOL, 
                HDL = H1_Lab_UitslagHDLS, LDL = H1_Lab_uitslagRLDL, Trig = H1_Lab_UitslagTRIG,
                Creatin_blood = H1_Lab_UitslagKREA_HP, Ref_magnitude = RM, AIx_brachial1 = H1_LO_AixBrachial1, 
                AIx_aortic1 = H1_LO_AixAortic1, Ejection_dur1 = H1_LO_ED1, Return_time1 = H1_LO_RT1, 
                Jug_symp_dist1 = H1_LO_JUGSY1, PWV_aortic1 = H1_LO_PWVao1, PP_aortic1 = H1_LO_PPao1, 
                SBP_aortic1 = H1_LO_SbPao1, SBP_brachial1 = H1_LO_Sys1, DBP_brachial1 = H1_LO_Dia1, 
                MAP1 = H1_LO_MAP1, PP_brach1 = H1_LO_PP1, HR1 = H1_LO_HR1, AIx_brachial2 = H1_LO_AixBrachial2, 
                AIx_aortic2 = H1_LO_AixAortic2, Ejection_dur2 = H1_LO_ED2, Return_time2 = H1_LO_RT2, 
                Jug_symp_dist2 = H1_LO_JUGSY2, PWV_aortic2 = H1_LO_PWVao2, PP_aortic2 = H1_LO_PPao2, 
                SBP_aortic2 = H1_LO_SbPao2, SBP_brachial2 = H1_LO_Sys2, DBP_brachial2 = H1_LO_Dia2, 
                MAP2 = H1_LO_MAP2, PP_brach2 = H1_LO_PP2, HR2 = H1_LO_HR2, ABI_rasys1 = H1_LO_EAIRArm1Sys, 
                RRsysfin, Rrdiasfin, RRsys, RRdias, 
                ABI_rlsys1 = H1_LO_EAIRBeen1Sys, ABI_radia1 = H1_LO_EAIRArm1Dia, ABI_rldias1 = H1_LO_EAIRBeen1Dia,
                ABI_rasys2 = H1_LO_EAIRArm2Sys, ABI_rlsys2 = H1_LO_EAIRBeen2Sys, ABI_radia2 = H1_LO_EAIRArm2Dia, 
                ABI_rldias2 = H1_LO_EAIRBeen2Dia, ABI_lasys1 = H1_LO_EAILArm1Sys, ABI_llsys1 = H1_LO_EAILBeen1Sys, 
                ABI_ladia1 = H1_LO_EAILArm1Dia, ABI_lldias1 = H1_LO_EAILBeen1Dia, ABI_lasys2 = H1_LO_EAILArm2Sys, 
                ABI_llsys2 = H1_LO_EAILBeen2Sys, ABI_ladia2 = H1_LO_EAILArm2Dia, ABI_lldias2 = H1_LO_EAILBeen2Dia,
                Sleep_hrs = H1_SlaapInUren, Probiotics_dich = H1_Feces_q1a, Antibiot_3months = H1_Feces_q2, 
                Diarrhea = H1_Feces_q3, Red_meat:Total_MDS) %>% 
  # Adjust variables' format
  mutate(ID = as.integer(ID), 
         across(c("Sex", "Ethnicity", "Marital_status", "Education", "Occupation", "Occupat_level", "Squash_goal", 
                  "Smoking", "Alcohol_dich", "Alcohol_cat", "HT_WHO", "Any_LBPmed", "Anti_HT2", "Diuretics", 
                  "Bblockers", "CCblockers", "ARBs", "DM", "DM_med", "Lipid_med", "MetSyn", "CKDEPI_stage", 
                  "Microalbum_cat", "CKD_risk", "CKD_stagenorace", "CKD_risknorace", "Antibiotics", "Antithromb",
                  "Corticosteroid", "System_steroids", "Probiotics_dich", "Antibiot_3months", "Diarrhea"), 
                ~as_factor(.x, levels = c("labels"), ordered = FALSE)), 
         across(c("Squash_goal", "Any_LBPmed", "Anti_HT2", "Diuretics", "Bblockers", "CCblockers", "ARBs",
                  "DM_med", "Lipid_med", "Antibiotics","Antithromb","Corticosteroid", "System_steroids"),
                ~fct_recode(.x, "Yes" = "yes", "No" = "no")), # Re-code categories -- standardized response category labels
         across(where(is.numeric), as.numeric),
         # Create new variables needed for the analysis
         # Outcome variables (RM and PPA, measured with Nexfin)
         aPWV_mean = ((PWV_aortic1 + PWV_aortic2) / 2), # aPWV: aortic pulse wave velocity (m/s) --> reflects central arterial stiffness
         cSBP_mean = ((SBP_aortic1 + SBP_aortic2) / 2), # cSBP: central (aortic) SBP (mmHg) 
         cAIx_mean = ((AIx_aortic1 + AIx_aortic2) / 2), # cAIx: central (aortic) AIx (%) --> Still negative values 
         bSBP_mean = ((SBP_brachial1 + SBP_brachial2) / 2), #bSPB: brachial SBP (mmHg)
         bPP_mean = ((PP_brach1 + PP_brach2) / 2), # Brachial Pulse Pressure (mmHg)
         cPP_mean = ((PP_aortic1 + PP_aortic1) / 2), # Central Pulse Pressure (mmHg)
         PPA_nexfin = ((RRsysfin - Rrdiasfin) / (RRsys - RRdias)), # PPA (pulse pressure amplification) measured with Nexfin (finger PP/Aortic PP)
         low_PPA_nexfin = case_when(PPA_nexfin >=1.30 ~ "No", 
                                    PPA_nexfin <1.30 ~ "Yes"), #Cut-off based on Huang Q, et al (2024)
         low_PPA_nexfin = as.factor(low_PPA_nexfin),
         PPA_tert_nexfin = cut(PPA_nexfin, 
                               breaks = c(-Inf, quantile(PPA_nexfin, probs = c(1/3, 2/3), na.rm = T), Inf), 
                               labels = c("Low", "Medium", "High"), 
                               include.lowest = T),
         PPA_quart_nexfin = cut(PPA_nexfin, 
                                breaks = c(-Inf, quantile(PPA_nexfin, probs = c(0.25, 0.5, 0.75), na.rm = T), Inf), 
                                labels = c("Low", "Lower-Mid", "Upper-Mid", "High"), 
                                include.lowest = T),
         PPA_nexfin_abs = ((RRsysfin - Rrdiasfin) - (RRsys - RRdias)), # PPA (pulse pressure amplification) measured with Nexfin (finger PP-Aortic PP)
         PPA_arterio = (bPP_mean/cPP_mean), # PPA: PPbrachial /PPcentral -- measured by Arteriograph
         low_PPA_arterio = case_when(PPA_arterio >=1.30 ~ "No", 
                                     PPA_arterio <1.30 ~ "Yes"), #Cut-off based on Huang Q, et al (2024)
         low_PPA_arterio = as.factor(low_PPA_arterio),
         PPA_tert_arterio = cut(PPA_arterio, 
                                breaks = c(-Inf, quantile(PPA_arterio, probs = c(1/3, 2/3), na.rm = T), Inf), 
                                labels = c("Low", "Medium", "High"), 
                                include.lowest = T),
         PPA_quart_arterio = cut(PPA_arterio, 
                                 breaks = c(-Inf, quantile(PPA_arterio, probs = c(0.25, 0.5, 0.75), na.rm = T), Inf), 
                                 labels = c("Low", "Lower-Mid", "Upper-Mid", "High"), 
                                 include.lowest = T),
         PPA_arterio_abs = bPP_mean - cPP_mean, # PPA: PPbrachial - PPcentral -- measured by Arteriograph
         Ref_magnitude = (Ref_magnitude * 100), # Presented as a percentage based on previous HELIUS Study (Bouwmeester T, et al. 2022)
         high_RM = case_when(Ref_magnitude <60~ "No", 
                             Ref_magnitude >=60 ~ "Yes"), #Cut-off based on Zamani & Chirinos (MESA Study)
         high_RM = as.factor(high_RM),
         RM_tert = cut(Ref_magnitude, 
                       breaks = c(-Inf, quantile(Ref_magnitude, probs = c(1/3, 2/3), na.rm = T), Inf), 
                       labels = c("Low", "Medium", "High"), 
                       include.lowest = T),
         RM_quart = cut(Ref_magnitude, 
                        breaks = c(-Inf, quantile(Ref_magnitude, probs = c(0.25, 0.5, 0.75), na.rm = T), Inf), 
                        labels = c("Low", "Lower-Mid", "Upper-Mid", "High"), 
                        include.lowest = T),
         
         # Other haemodynamics (mean of two measurements)
         MAP_mean = ((MAP1 + MAP2) / 2), # Mean Arterial Pressure (mmHg)
         HR_mean = ((HR1 + HR2) / 2), # Heart rate (bpm)
         
         # Demographics
         Education = fct_recode(Education, "None/elementary" = "never been to school or elementary schooling only", 
                                "Lower vocational/secondary" = "lower vocational schooling or lower secondary schooling", 
                                "Intermediate vocational/secondary" = "intermediate vocational schooling or intermediate/higher secondary schooling (general)",
                                "Higher vocational/university" = "higher vocational schooling or university"),
         Ethnicity2 = fct_recode(Ethnicity, "Dutch" = "Dutch", 
                                 "South-Asian Surinamese" = "South-Asian Surinamese", 
                                 "African Surinamese" = "African Surinamese", 
                                 "Ghanaian" = "Ghanaian",
                                 "Turkish" = "Turkish", 
                                 "Moroccan" = "Moroccan", 
                                 "Other" = "Javanese Surinamese", 
                                 "Other" = "Other/unknown Surinamese", 
                                 "Other" = "Other/unknown"),
         
         # Lifestyles
         Curr_smoker = fct_recode(Smoking, "Yes" = "Yes", 
                                  "No" = "No, I have nevver smoked", 
                                  "No" = "No, but I used to smoke"),
         Curr_smoker = fct_relevel(Curr_smoker, "Yes", after = 2L), 
         Alcohol_dich = fct_relevel(Alcohol_dich, "Yes", after = 3L), 
         Alcohol_cat = fct_recode(Alcohol_cat, "Low" = "low (men 0-4 gl/w, women 0-2 gl/w)", 
                                  "Moderate" = "moderate (men 5-14 gl/w, women 3-7 gl/w)", 
                                  "High" = "high (men >14 gl/w, women >7 gl/wk)"),
         Obesity = case_when( BMI<30 ~ "No", 
                              BMI >=30 ~ "Yes"),
         Obesity = as.factor(Obesity)
         
  ) %>% 
  naniar::replace_with_na_all(condition = ~(.x == "Missing")) %>% 
  droplevels(.)   %>% 
  filter(!is.na(PPA_nexfin)) %>% 
  filter(Antibiot_3months != "Yes" | is.na(Antibiot_3months)) %>%
  filter(Diarrhea != "Yes" | is.na(Diarrhea))  %>% # Excluding participants who either had diarrhoea (week prior) (n=286)
  # or used antibiotics (within 3 weeks) prior to collection (n=303)
  # Only diarrhoea (n=238), only antibiotics (n=253), both (n=48)
  filter(!(Ethnicity %in% c("Javanese Surinamese", "Other/unknown Surinamese", "Other/unknown"))) # Filtering ethnic groups with very low sample size

# Ankle-Brachial index (ABI) calculation
# Create an empty vector to store ABI values
clean_mdata$ABI <- numeric(length = nrow(clean_mdata))

# Loop over each row of the dataset
for (i in 1:nrow(clean_mdata)) {
  # Step 1: Determine the highest brachial pressure
  highest_brachial <- max(clean_mdata[i, c("ABI_rasys1", "ABI_rasys2", 
                                           "ABI_lasys1", "ABI_lasys2")])
  
  # Step 2: Determine the highest ankle pressure for each leg
  highest_ankle_right <- max(clean_mdata[i, c("ABI_rlsys1", "ABI_rlsys2")])
  highest_ankle_left <- max(clean_mdata[i, c("ABI_llsys1", "ABI_llsys2")])
  
  # Step 3: Calculate ABI for each leg
  abi_right <- highest_ankle_right / highest_brachial
  abi_left <- highest_ankle_left / highest_brachial
  
  # Take the minimum ABI value from both legs
  clean_mdata$ABI[i] <- min(abi_right, abi_left)
  
  # Create PAD (yes/no)
  clean_mdata$PAD = case_when(clean_mdata$ABI <0.90 ~ "Yes", # PAD using <0.90 as cut-off (2023 ESC guidelines)
                              clean_mdata$ABI >=0.90 ~ "No")
  clean_mdata$PAD = as.factor(clean_mdata$PAD)
}

summary(clean_mdata$ABI)
summary(clean_mdata$PAD)

## Check clean metadata
head(clean_mdata)
View(clean_mdata)
summary(clean_mdata)


### 4. Merge the phyloseq object with sample meta-data

## Assign IDs as rownames 
clean_mdata <- as.data.frame(clean_mdata) 
row.names(clean_mdata) <- clean_mdata$ID
sample_names(clean_mdata) #NULL

#clean_mdata <- clean_mdata %>% 
# tibble::column_to_rownames("ID") 

## Load rarefied physeq object (tb)
tb <-readRDS(str_c(dir, "ProcessedData/phyloseq_rarefied.RDS"))
ntaxa(tb)
nsamples(tb)
sample_names(tb)

clean_metadata <- merge_phyloseq(tb, sample_data(clean_mdata))
nsamples(clean_metadata) #1,968 individuals (metadata (those who met the inclusion criteria (excluding underrepresented ethnic groups)) + microbiota)
sample_names(clean_metadata)
clean_metadata

saveRDS(clean_metadata@sam_data, str_c(dir, "ProcessedData/metadata_nexfin.RDS"))
saveRDS(clean_metadata, str_c(dir, "ProcessedData/phyloseq_rarefied_metadata_nexfin.RDS"))


##################################### End ######################################
