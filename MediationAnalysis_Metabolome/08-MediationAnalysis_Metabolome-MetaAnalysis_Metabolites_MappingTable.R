library(readxl)
library(vroom)
library(tidyverse)
library(fuzzyjoin)


# --- Variable and directory settings ---
ID_mapping_dir <- "MediationAnalysis_Metabolome/MetaAnalysis/MetaboliteID_MappingTable/"
dir.create(ID_mapping_dir, showWarnings = FALSE, recursive = TRUE)

CLSA_ID_list <- "MediationAnalysis_Metabolome/CLSA/ReferenceData/NatGenet_ChenY_2023_SupplementaryTables.xlsx"
CLSA_GCST_num_list <- "MediationAnalysis_Metabolome/CLSA/ReferenceData/CLSA_Metabolite_ID_Name.txt"
METSIM_ID_list <- "MediationAnalysis_Metabolome/METSIM/ReferenceData/NatCommun_YinX_2022_SupplementaryTables.xlsx"


# --- Load metabolites lists from each cohort ---
# CLSA
CLSA_metab <- read_excel(CLSA_ID_list, 
                         sheet = "ST2", range = "A3:S1094")

CLSA_metab2 <- CLSA_metab %>%
  select(Metabolon_ID = `Compound ID (Metabolon)`, Metabolites_CLSA = Metabolites) %>%
  mutate(Metabolon_ID = str_replace_all(Metabolon_ID, "X", "C")) %>%  # Link METSIM metabolites with Metabolon IDs.
  mutate(Metabolites_key1 = str_to_lower(paste0(Metabolites_CLSA, " levels")))  # 1091 metabolites

CLSA_fileID <- vroom(CLSA_GCST_num_list,
                     col_select = c(CLSA_GCST_num = "accessionId", "Metabolites_key2" = reportedTrait)) %>%
  mutate(Metabolites_key2 = str_to_lower(Metabolites_key2)) %>%
  filter(!str_detect(Metabolites_key2, "ratio"))  # Metabolite ratios were not used.


# METSIM
METSIM_metab <- read_excel(METSIM_ID_list, 
                         sheet = "Sheet1", range = "A17:M1561")

METSIM_metab2 <- METSIM_metab %>%
  filter(N != "-") %>%  # Filter for measured metabolites only.
  select(Metabolon_ID = `Metabolite ID`, Metabolites_METSIM = `Biochemical name`)  # 1391 metabolites



# --- Link CLSA Metabolon IDs to GCST numbers. ---
## Step 1: Join based on exact matches.
exact_matches <- inner_join(
  CLSA_metab2, 
  CLSA_fileID, 
  by = c("Metabolites_key1" = "Metabolites_key2")
) 

## Step 2: Isolate the remaining unmatched data from each set.
unmatched_metab <- anti_join(CLSA_metab2, exact_matches, by = "Metabolites_key1")
unmatched_fileID <- anti_join(CLSA_fileID, exact_matches, by = c("Metabolites_key2" = "Metabolites_key1"))

## Step 3: Perform a fuzzy join on the unmatched data.
fuzzy_matches_raw <- stringdist_join(
  unmatched_metab,
  unmatched_fileID,
  by = c("Metabolites_key1" = "Metabolites_key2"),
  mode = "left",
  method = "jw",      # Jaro-Winkler method
  max_dist = 0.25,  
  distance_col = "distance"
)

# For multiple potential matches, select the best one based on the closest string distance (i.e., the most similar).
fuzzy_matches <- fuzzy_matches_raw %>%
  group_by(Metabolon_ID, Metabolites_CLSA, Metabolites_key1) %>%
  slice_min(order_by = distance, n = 1, with_ties = FALSE) %>%
  ungroup()

## Step 4: Combine the results and clean up the columns.
# Vertically stack the results from the exact-match and fuzzy joins.
fuzzy_matches_clean <- fuzzy_matches %>%
  select(
    Metabolon_ID, 
    CLSA_GCST_num,
    Metabolites_CLSA
  )

# Vertically stack the results from the exact-match and fuzzy joins.
CLSA_metab_ID <- bind_rows(
  exact_matches %>% select(Metabolon_ID, CLSA_GCST_num, Metabolites_CLSA),
  fuzzy_matches_clean
)

## Step 5: Manually review the matches for accuracy.
# Manually correct or link any entries that were incorrectly matched.
CLSA_metab_ID$CLSA_GCST_num[CLSA_metab_ID$Metabolon_ID == "C100000792"] = "GCST90199673" # DHEA-S
CLSA_metab_ID$CLSA_GCST_num[CLSA_metab_ID$Metabolon_ID == "C100003151"] = "GCST90199916" # carnitine c18:2



# --- Link metabolites from CLSA and METSIM using Metabolon IDs. ---
CLSA_METSIM_metab <- full_join(CLSA_metab_ID, METSIM_metab2, by = "Metabolon_ID")


# Save the result
write_tsv(CLSA_METSIM_metab,
          file = paste0(ID_mapping_dir, "All_MetaboliteIDs_Mapping.tsv"))



