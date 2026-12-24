library(tidyverse)
library(data.table)
library(ggplot2)
library(cowplot)                #install.packages("cowplot")
library(patchwork)
library(dplyr)
library(tidyr)
library(rlang)
library(readr)

# setting working directory 
setwd("/home/gospozha/haifa/hiba/sp_align/hub_genes/")


# Import the table
# hub_genes <- read.csv("../wgcna/WGCNA_top200_hub_genes.csv", header = TRUE, row.names = 1) %>%
#   rownames_to_column(var = "gene_id")
# 
# datExpr <- read.csv("../wgcna/WGCNA_datExpr.csv", header = TRUE)
# 
# MetaData <- read.csv("../wgcna/WGCNA_MetaData.csv", header = TRUE)
# hub_genes <- read.csv("../wgcna/WGCNA_top20_hub_genes.zoox.csv", header = TRUE, row.names = 1) %>%
#   rownames_to_column(var = "gene_id")
hub_genes <- read.csv("../wgcna/WGCNA_geneInfo.zoox.full.csv", header = TRUE, row.names = 1) %>%
  rownames_to_column(var = "gene_id")

datExpr <- read.csv("../wgcna/WGCNA_datExpr.zoox.csv", header = TRUE)

MetaData <- read.csv("../wgcna/WGCNA_MetaData.zoox.csv", header = TRUE)

sp_genes <- read_tsv("../sp_genes.tsv") %>%
  mutate(gene_id = paste0("LOC", `NCBI GeneID`))

# 
# # top20 hub genes per module
# hub20 <- hub_genes %>%
#   filter(module != "ME0") %>%
#   group_by(module) %>%
#   slice_max(order_by = kME, n = 20, with_ties = FALSE) %>%
#   arrange(desc(kME), .by_group = TRUE) %>%
#   mutate(hub_rank = row_number()) %>%
#   ungroup() %>%
#   arrange(as.numeric(sub("ME", "", module)), hub_rank)
# 
# # join annotations
# hub20_annotated <- hub20 %>%
#   dplyr::select(gene_id, module, moduleColor, kME, p.kME, rank) %>%
#   left_join(sp_genes, by = "gene_id")
# 
# write.csv(hub20_annotated, "WGCNA_top20_hub_genes_annotated.zoox.csv", row.names = FALSE)
# 
# # write.csv(hub20_annotated, "WGCNA_top20_hub_genes_annotated.csv", row.names = FALSE)


#### identify candidate hub genes ####

# Select module membership columns
mm_pattern <- "^(?:MM|kME)[._]?(?:ME)?[._]?([0-9]+)$"

hub_genes <- hub_genes %>%
  select(gene_id, module, matches(mm_pattern)) %>%
  pivot_longer(
    cols = matches(mm_pattern),
    names_to = "MM_module",
    names_pattern = mm_pattern,
    values_to = "MM"
  ) %>%
  mutate(MM_module = paste0("ME", MM_module)) %>%
  filter(module == MM_module,
         module != "ME0",
         MM >= 0.7) %>%
  select(-MM_module) %>%
  left_join(
    sp_genes %>% distinct(gene_id, .keep_all = TRUE),
    by = "gene_id"
  ) %>%
  group_by(module) %>%
  arrange(desc(MM), .by_group = TRUE) %>%
  mutate(Rank = row_number()) %>%
  ungroup() %>%
  arrange(parse_number(module), Rank) %>%
  select(module, Rank, gene_id, Description, MM, everything())

# Save all candidate hub genes
write.csv(hub_genes, "WGCNA_hub_genes_MM.csv", row.names = FALSE)

# summary
hub_summary <- hub_genes %>%
  group_by(module) %>%
  summarise(
    N_hub = n(),
    Mean_MM = mean(MM),
    Max_MM = max(MM),
    .groups = "drop"
  ) %>%
  arrange(parse_number(module))

hub_summary

# export
top_hub_genes <- hub_genes %>%
  group_by(module) %>%
  slice_max(MM, n = 10, with_ties = FALSE) %>%
  ungroup()

write.csv(top_hub_genes, "WGCNA_top10_hub_genes_MM.csv",
          row.names = FALSE)