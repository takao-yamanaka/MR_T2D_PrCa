library(SomaScan.db)
library(vroom)
library(biomaRt)
library(dplyr)


ref_data_dir <- "MediationAnalysis_Proteome/Fenland/ReferenceData/"


# Obtain a list of SomaScan v4 SeqId for proteins on which GWAS was performed
Fenland_SeqId_list <- vroom(paste0(ref_data_dir, "somamer.mapping.csv"),
                                col_select = c(SeqId = "SomamerID")) 

# Extract Ensembl IDs corresponding to SeqIds from the SomaScan database
Fenland_Ensembl_ID_list <- biomaRt::select(SomaScan.db,
                                       keys = Fenland_SeqId_list$SeqId,
                                       columns = "ENSEMBL")

# Get the start position of genes corresponding to the IDs from Ensembl
Fenland_gene_region <- getBM(
  attributes=c('ensembl_gene_id', 'chromosome_name', 'start_position'),
  filters = 'ensembl_gene_id',
  values = unique(Fenland_Ensembl_ID_list$ENSEMBL),
  mart = useEnsembl(biomart="ensembl", dataset="hsapiens_gene_ensembl"))

Fenland_gene_region_SeqId <- full_join(Fenland_Ensembl_ID_list, Fenland_gene_region, by = c("ENSEMBL" = "ensembl_gene_id")) %>%
  filter(chromosome_name %in% 1:22) %>% # Exclude genes on the X chromosome
  mutate(PROBEID = gsub("-", "_", PROBEID))


write.table(Fenland_gene_region_SeqId,
            file = paste0(ref_data_dir, "Fenland_GeneRegionList.txt"),
                      sep = "\t", quote = F, row.names = F)