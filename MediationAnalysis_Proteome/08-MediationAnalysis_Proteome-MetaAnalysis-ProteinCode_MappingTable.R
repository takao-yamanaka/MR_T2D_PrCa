library(readxl)
library(readr)
library(SomaScan.db)
library(stringr)
library(vroom)
library(magrittr)
library(dplyr)
library(openxlsx)


# --- Variable and directory settings ---
ID_mapping_dir <- "MediationAnalysis_Proteome/MetaAnalysis/ProteinID_MappingTable/"
dir.create(ID_mapping_dir, showWarnings = FALSE, recursive = TRUE)

deCODE_ID_list <- "MediationAnalysis_Proteome/deCODE/ReferenceData/NatureGenet_EgilFerkingstad_2021_SupplementaryTables.xlsx"
UKBPPP_ID_list <- "MediationAnalysis_Proteome/UKBPPP/ReferenceData/olink_protein_map_3k_v1.tsv"
Fenland_ID_list <- "MediationAnalysis_Proteome/Fenland/ReferenceData/somamer.mapping.csv"


# --- Load protein lists from each cohort ---
# deCODE
deCODE_uni_prot <- read_excel(path = deCODE_ID_list,
                              sheet = "ST01",
                              range = "A3:L5287") %>%
  filter(`Included in\r\nanalysis` == "Yes") %>%
  filter(!duplicated(`Protein (short name)`)) %>%
  select(SomaScanID = SeqId)  # 4,719 unique proteins

# UKBPPP
UKBPPP_uni_prot <- vroom(UKBPPP_ID_list,
                         col_select = c(SYMBOL = Assay, UNIPROT = UniProt, OlinkID, olink_target_fullname)) %>% 
  mutate(olinkID = paste(SYMBOL, UNIPROT, OlinkID, sep = "_")) %>% 
  mutate(SYMBOL = gsub("_", "|", SYMBOL),
         UNIPROT = gsub("_", "|", UNIPROT)) %>%
  filter(!duplicated(UNIPROT))  # 2,923 unique proteins

# Fenland
Fenland_uni_prot <- vroom(Fenland_ID_list) %>%
  filter(!is.na(TargetName)) %>%
  filter(!duplicated(Target)) %>%
  mutate(SomaScanID = gsub("-", "_", SomamerID)) %>%
  select(SomaScanID, PROBEID = SomamerID, Target)  # 4775 unique proteins


# --- Create a mapping table between SomaScan and Olink protein IDs ---
# Since all proteins in deCODE are included in Fenland cohort, extract proteins shared between Fenland and UKBPPP first
# Annotate Fenland proteins with gene symbols using SomaScan.db
Fenland_gene_list <- AnnotationDbi::select(SomaScan.db, 
                                           keys = Fenland_uni_prot$PROBEID,
                                           columns = "SYMBOL") %>%
  group_by(PROBEID) %>%
  arrange(SYMBOL) %>%
  summarise(SYMBOL = paste(unique(SYMBOL), collapse = "|"), .groups = "drop") %>%   # If a SomaScanID is associated with multiple gene symbols, concatenate them with "|"
  left_join(Fenland_uni_prot, by = "PROBEID")


# Count the number of entries per gene symbol in Fenland and UKBPPP
symbol_counts <- function(df, col_name) {
  df %>% group_by(SYMBOL) %>% summarise(!!col_name := n(), .groups = "drop")
}

Fenland_counts <- symbol_counts(Fenland_gene_list, "Fenland_count")
UKBPPP_counts  <- symbol_counts(UKBPPP_uni_prot, "UKBPPP_count")

# Merge gene symbol counts from both cohorts
symbol_relationships <- full_join(Fenland_counts, UKBPPP_counts, by = "SYMBOL")  # Gene symbols associated with multiple proteins existed in Fenland but not in UKBPPP.

# Extract correspondence between number of gene symbols in Fenland and UKBPPP
detect_relation <- function(condition) {
  symbol_relationships %>%
    filter(!!enquo(condition)) %>%
    pull(SYMBOL)
}

symbol_one_to_one <- detect_relation(Fenland_count == 1 & UKBPPP_count == 1)               # 1,777 symbols (One-to-One correspondence)
symbol_many_to_one <- detect_relation(Fenland_count > 1 & UKBPPP_count == 1)               # 29 symbols (multiple Fenland gene symbols to one UKBPPP gene symbol)
symbol_only_in_Fenland <- detect_relation(!is.na(Fenland_count) & is.na(UKBPPP_count))     # 2,884 symbols (Present in Fenland but Not in UKBPPP)
symbol_only_in_UKBPPP <- detect_relation(is.na(Fenland_count) & !is.na(UKBPPP_count))      # 1,117 symbols (Present in UKBPPP but Not in Fenland)


# List of protein IDs, gene symbols, and protein names by category
protein_Fenland_one_UKBPPP_one <- filter(Fenland_gene_list, SYMBOL %in% symbol_one_to_one) %>% left_join(UKBPPP_uni_prot, by = "SYMBOL")        # 1,777 proteins (If present in deCODE → common_all; If absent in deCODE → common_UKBPPP_Fenland)
protein_Fenland_many_UKBPPP_one <- filter(Fenland_gene_list, SYMBOL %in% symbol_many_to_one) %>% left_join(UKBPPP_uni_prot, by = "SYMBOL")      # 70 proteins (Manually match with "olink_target_full_name" in UKBPPP: If matched → classify as shared with UKBPPP; If not matched → classify as Fenland only. And then check whether they are also present in deCODE.
protein_Fenland_one_UKBPPP_none <- filter(Fenland_gene_list, SYMBOL %in% symbol_only_in_Fenland)                                                # 2,928 proteins (If present in deCODE → common_deCODE_Fenland; If absent in deCODE → unique_Fenland)
protein_Fenland_none_UKBPPP_one <- filter(UKBPPP_uni_prot, SYMBOL %in% symbol_only_in_UKBPPP)                                                   # 1,117 proteins (All classified as unique to UKBPPP) 


# Classify proteins with one-to-one gene symbol correspondence (1,777 proteins)
protein_Fenland_one_UKBPPP_one_in_deCODE <- filter(protein_Fenland_one_UKBPPP_one, SomaScanID %in% deCODE_uni_prot$SomaScanID)                  # 1,772 proteins (common_all)
protein_Fenland_one_UKBPPP_one_not_in_deCODE <- filter(protein_Fenland_one_UKBPPP_one, !(SomaScanID %in% deCODE_uni_prot$SomaScanID))           # 5 proteins (common_UKBPPP_Fenland)


# Classify proteins with many-to-one gene symbol correspondence (70 proteins)
# For gene symbols from the Fenland study that were associated with multiple proteins, the entry corresponding to the protein name in the UKB-PPP was manually identified.
ID_Fenland_many_UKBPPP_one_in_UKBPPP <- c("2381_52", "2558_51", "2597_8", "2677_1", "2754_50", "2790_54", "2913_1", "2961_1",
                                          "2966_65", "3028_36", "3453_87", "3723_1", "4124_24", "4131_72", "4151_6", "4500_50",
                                          "4544_4", "4867_15", "4876_32", "4878_3", "4890_10", "5111_15", "5316_54", "5584_21",
                                          "5954_62", "6123_69", "7202_107", "7655_11", "8825_4", "8969_49", "9204_33", "10699_52",
                                          "13676_46", "15433_4", "15569_15", "16323_8", "16751_15", "16765_52", "17165_1",
                                          "19437_61", "19523_215")


protein_Fenland_many_UKBPPP_one_in_UKBPPP <- filter(protein_Fenland_many_UKBPPP_one, SomaScanID %in% ID_Fenland_many_UKBPPP_one_in_UKBPPP)
protein_Fenland_many_UKBPPP_one_not_in_UKBPPP <- filter(protein_Fenland_many_UKBPPP_one, !(SomaScanID %in% ID_Fenland_many_UKBPPP_one_in_UKBPPP)) 

protein_Fenland_many_UKBPPP_one_in_UKBPPP_in_deCODE <- filter(protein_Fenland_many_UKBPPP_one_in_UKBPPP, SomaScanID %in% deCODE_uni_prot$SomaScanID)                    # 41 proteins (common_all)
protein_Fenland_many_UKBPPP_one_in_UKBPPP_not_in_deCODE <- filter(protein_Fenland_many_UKBPPP_one_in_UKBPPP, !(SomaScanID %in% deCODE_uni_prot$SomaScanID))             # no protein
protein_Fenland_many_UKBPPP_one_not_in_UKBPPP_in_deCODE <- filter(protein_Fenland_many_UKBPPP_one_not_in_UKBPPP, SomaScanID %in% deCODE_uni_prot$SomaScanID)            # 29 proteins (common_Fenland_deCODE)
protein_Fenland_many_UKBPPP_one_not_in_UKBPPP_not_in_deCODE <- filter(protein_Fenland_many_UKBPPP_one_not_in_UKBPPP, !(SomaScanID %in% deCODE_uni_prot$SomaScanID))     # no protein


# Classify proteins with one-to-none gene symbol correspondence (2,929 proteins)
protein_Fenland_one_UKBPPP_none_in_deCODE <- filter(protein_Fenland_one_UKBPPP_none, SomaScanID %in% deCODE_uni_prot$SomaScanID)                 # 2,877 proteins (common_Fenland_deCODE)
protein_Fenland_one_UKBPPP_none_not_in_deCODE <- filter(protein_Fenland_one_UKBPPP_none, !(SomaScanID %in% deCODE_uni_prot$SomaScanID))          # 51 proteins (only in Fenland)



# --- Summarise results ---
# Proteins overlapping across all three cohorts
protein_common_all <- bind_rows(protein_Fenland_one_UKBPPP_one_in_deCODE, protein_Fenland_many_UKBPPP_one_in_UKBPPP_in_deCODE) %>% 
  select(gene = SYMBOL, SomaScanID, SomaScan_protein = Target, olinkID, olink_protein = olink_target_fullname) %>%
  arrange(gene)  # 1,813 proteins 

# Proteins overlapping between deCODE and Fenland
protein_common_deCODE_Fenland  <- bind_rows(protein_Fenland_many_UKBPPP_one_not_in_UKBPPP_in_deCODE, protein_Fenland_one_UKBPPP_none_in_deCODE) %>% 
  select(gene = SYMBOL, SomaScanID, SomaScan_protein = Target) %>%
  arrange(gene)  # 2,906 proteins

# Proteins overlapping between UKBPPP and Fenland
protein_common_UKBPPP_Fenland  <- protein_Fenland_one_UKBPPP_one_not_in_deCODE %>% 
  select(gene = SYMBOL, SomaScanID, SomaScan_protein = Target, olinkID, olink_protein = olink_target_fullname) %>%
  arrange(gene)  # 5 proteins

# Proteins unique to UKBPPP
protein_only_in_UKBPPP <- protein_Fenland_none_UKBPPP_one %>% 
  select(gene = SYMBOL, olinkID, olink_protein = olink_target_fullname) %>%
  arrange(gene)  # 1,117 proteins

# Proteins unique to Fenland
protein_only_in_Fenland <- protein_Fenland_one_UKBPPP_none_not_in_deCODE %>% 
  select(gene = SYMBOL, SomaScanID, SomaScan_protein = Target) %>%
  arrange(gene)  # 51 proteins


# There were no proteins shared exclusively between deCODE and UKBPPP, and no proteins unique to deCODE.



# --- Export results ---
ID_mapping_list <- list(
  common_all = protein_common_all,
  common_deCODE_Fenland = protein_common_deCODE_Fenland,
  common_UKBPPP_Fenland = protein_common_UKBPPP_Fenland,
  unique_UKBPPP = protein_only_in_UKBPPP,
  unique_Fenland = protein_only_in_Fenland
)

all_protein_ID_map <- bind_rows(ID_mapping_list) %>% 
  arrange(gene)



wb <- createWorkbook()
for(name in names(ID_mapping_list)) {
  addWorksheet(wb, name)
  writeData(wb, name, ID_mapping_list[[name]]) 
}
saveWorkbook(wb, paste0(ID_mapping_dir, "ProteinID_Mapping_by_Cohort.xlsx"), overwrite = TRUE)


write_tsv(all_protein_ID_map,
          file = paste0(ID_mapping_dir, "All_ProteinIDs_Mapping.tsv"))



