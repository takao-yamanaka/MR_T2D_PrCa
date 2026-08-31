library(SomaScan.db)
library(readxl)
library(biomaRt)
library(dplyr)


ref_data_dir <- "MediationAnalysis_Proteome/deCODE/ReferenceData/"


# Obtain a table mapping SomaScan v4 SeqId to Ensembl ID from the supplementary table of the deCODE paper
deCODE_proteins <- read_excel(
  path = paste0(ref_data_dir, "NatureGenet_EgilFerkingstad_2021_SupplementaryTables.xlsx"),
  sheet = "ST01",
  range = "A3:L5287")

# Extract only the data for proteins on which GWAS was performed
deCODE_SeqId_list <- deCODE_proteins %>%
  filter(`Included in\r\nanalysis` == "Yes") %>%
  dplyr::select(SeqId) %>%
  mutate(SeqId = gsub("_", "-", SeqId))

# Extract Ensembl IDs corresponding to SeqIds from the SomaScan database
deCODE_Ensembl_ID_list <- biomaRt::select(SomaScan.db,
                                       keys = deCODE_SeqId_list$SeqId,
                                       columns = "ENSEMBL")

# Get the start position of genes corresponding to the IDs from Ensembl
deCODE_gene_region <- getBM(
  attributes=c('ensembl_gene_id', 'chromosome_name', 'start_position'),
  filters = 'ensembl_gene_id',
  values = unique(deCODE_Ensembl_ID_list$ENSEMBL),
  mart = useEnsembl(biomart="ensembl", dataset="hsapiens_gene_ensembl"))

deCODE_gene_region_SeqId <- full_join(deCODE_Ensembl_ID_list, deCODE_gene_region, by = c("ENSEMBL" = "ensembl_gene_id")) %>%
  filter(chromosome_name %in% 1:22) %>% # Exclude genes on the X chromosome
  mutate(PROBEID = gsub("-", "_", PROBEID))


write.table(deCODE_gene_region_SeqId,
            file = paste0(ref_data_dir, "deCODE_GeneRegionList.txt"),
                      sep = "\t", quote = F, row.names = F)