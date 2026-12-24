library(tidyverse)
library(fgsea)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(ggplot2)


setwd("/home/gospozha/haifa/hiba/sp_align/gene sets/")

geneInfo <- read.csv("WGCNA_geneInfo.zoox.full.csv", stringsAsFactors = FALSE)
sp_genes <- read.delim("../sp_genes.tsv", check.names = FALSE)

# Check column names
colnames(geneInfo)
colnames(sp_genes)

#### add gene annotation ####

annotation <- sp_genes %>%
  mutate(gene_id = paste0("LOC", `NCBI GeneID`)) %>%
  select(gene_id, Description) %>%
  distinct(gene_id, .keep_all = TRUE)

geneInfo <- geneInfo %>%
  left_join(annotation, by = "gene_id")

# Check annotation success
sum(is.na(geneInfo$Description))

# save annotated geneInfo
#write.csv(geneInfo, "WGCNA_geneInfo_annotated.csv", row.names = FALSE)

#### prepare gene sets ####
gene_id_col <- "gene.ID" 
gene_set_dir <- "./single_cell_sets/"

xp_to_loc <- read.delim(
  "xp_to_loc.tsv",
  header = FALSE, stringsAsFactors = FALSE,
  col.names = c("XP", "Symbol")
) %>%
  mutate(XP = as.character(XP), Symbol = as.character(Symbol)) %>%
  filter(!is.na(XP), !is.na(Symbol), XP != "", Symbol != "") %>%
  distinct(XP, Symbol)

auto_gene_sets <- list.files(gene_set_dir, pattern = "\\.tsv$", full.names = TRUE) %>%
  set_names(~ tools::file_path_sans_ext(basename(.x))) %>%
  map(~ read.delim(.x, stringsAsFactors = FALSE) %>%
        transmute(
          original_id = as.character(.data[[gene_id_col]]),
          XP = str_replace(original_id, "^Spis_(XP_[0-9]+)_([0-9]+)$", "\\1.\\2")
        ) %>%
        left_join(xp_to_loc, by = "XP") %>%
        pull(Symbol) %>%
        unique() %>%
        na.omit() %>%
        as.character())

biomin_gene_set <- readLines(
  file.path("genes.biomin.accessions.e10.txt"),
  warn = FALSE
) %>%
  str_trim() %>%
  discard(~ is.na(.x) || .x == "") %>%
  unique()

auto_gene_sets[["biomineralization"]] <- biomin_gene_set

#### module universe ####

# All genes included in WGCNA, including grey module (ME0)
universe <- unique(geneInfo$gene_id)
length(universe)

# Modules to be tested (excluding grey module)
modules <- setdiff(unique(geneInfo$module), "ME0")

# Restrict reference gene sets to the WGCNA universe
gene_sets <- lapply(auto_gene_sets, function(x) 
  intersect(unique(x), universe))

# Summarize gene set representation in WGCNA
set_summary <- tibble(
  GeneSet = names(auto_gene_sets),
  Original = lengths(auto_gene_sets),
  In_WGCNA = lengths(gene_sets)
) %>%
  mutate(Percent = round(100 * In_WGCNA / Original, 1))

set_summary

# Remove empty gene sets
gene_sets <- gene_sets[lengths(gene_sets) > 0]

#### Fisher's test ####

# All modules except ME0
modules <- setdiff(unique(geneInfo$module), "ME0")

# Fisher's exact test
fisher_results <- tidyr::expand_grid(Module = modules, GeneSet = names(gene_sets)) %>%
  mutate(result = purrr::map2(Module, GeneSet, function(mod, gs) {
    
    mod_genes <- intersect(geneInfo$gene_id[geneInfo$module == mod], universe)
    set_genes <- gene_sets[[gs]]
    
    a <- length(intersect(mod_genes, set_genes))
    b <- length(mod_genes) - a
    c <- length(set_genes) - a
    d <- length(universe) - a - b - c
    
    ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2),
                      alternative = "greater")
    
    tibble(
      Overlap = a,
      ModuleSize = length(mod_genes),
      GeneSetSize = length(set_genes),
      Expected = length(mod_genes) * length(set_genes) / length(universe),
      FoldEnrichment = ifelse(length(set_genes) > 0, a / Expected, NA_real_),
      OddsRatio = unname(ft$estimate),
      P = ft$p.value,
      Genes = paste(intersect(mod_genes, set_genes), collapse = ", ")
    )
  })) %>%
  tidyr::unnest(result) %>%
  mutate(FDR = p.adjust(P, method = "BH")) %>%
  arrange(FDR, desc(FoldEnrichment))

fisher_results_signif <- fisher_results %>% filter(FDR < 0.05)

write.csv(fisher_results, "WGCNA_Fisher_gene_sets.csv", row.names = FALSE)

#### heatmap ###

heatmap_data <- fisher_results %>%
  mutate(
    Module = factor(Module, levels = paste0("ME", 1:17)),
    Significance = ifelse(FDR < 0.05, "*", ""),
    log2FE = log2(FoldEnrichment)
  )

fisher_heatmap <- ggplot(heatmap_data,
                         aes(x = Module, y = GeneSet, fill = log2FE)) +
  geom_tile(color = "white") +
  geom_text(aes(label = Significance), size = 5) +
  scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick",
                       midpoint = 0, na.value = "grey90") +
  labs(x = "WGCNA module", y = "Gene set",
       fill = "log2 fold enrichment") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

fisher_heatmap

ggsave("WGCNA_Fisher_heatmap.pdf", fisher_heatmap,
       width = 11, height = 6)

#### genes responsible for each enrichment ####
geneInfo %>%
  filter(module == "ME6",
         gene_id %in% gene_sets[["biomineralization"]]) %>%
  select(gene_id, Description, everything())


#### genes responsible for each significant enrichment ####

dir.create("enriched_genes", showWarnings = FALSE)

fisher_results_signif <- fisher_results %>%
  filter(FDR < 0.05)

for (i in seq_len(nrow(fisher_results_signif))) {
  
  mod <- fisher_results_signif$Module[i]
  gs <- fisher_results_signif$GeneSet[i]
  
  enriched_genes <- geneInfo %>%
    filter(module == mod,
           gene_id %in% gene_sets[[gs]]) %>%
    select(gene_id, Description, everything())
  
  write.csv(
    enriched_genes,
    file.path("enriched_genes", paste0(mod, "_", gs, ".csv")),
    row.names = FALSE
  )
}


#### combined table of enriched genes ####

all_enriched_genes <- map2_dfr(
  fisher_results_signif$Module,
  fisher_results_signif$GeneSet,
  function(mod, gs) {
    
    geneInfo %>%
      filter(module == mod,
             gene_id %in% gene_sets[[gs]]) %>%
      mutate(GeneSet = gs) %>%
      select(module, GeneSet, gene_id, Description, everything())
  }
)

write.csv(
  all_enriched_genes,
  "WGCNA_enriched_genes_all.csv",
  row.names = FALSE
)

#### enrichment of settlement genes ####
gene_set_dir <- "./relaxed"

styl_gene_sets <- list.files(gene_set_dir, pattern = "\\genes.txt$", full.names = TRUE) %>%
  set_names(~ tools::file_path_sans_ext(basename(.x))) %>%
  map(~ readLines(.x, warn = FALSE) %>%
        str_trim() %>%
        discard(~ is.na(.x) || .x == "") %>%
        unique())

names(styl_gene_sets)
lengths(styl_gene_sets)

# gene universe
# Restrict settlement gene sets to the same WGCNA universe
styl_gene_sets <- lapply(styl_gene_sets, function(x)
  intersect(unique(x), universe))

# Remove empty gene sets
styl_gene_sets <- styl_gene_sets[lengths(styl_gene_sets) > 0]

# Fisher's exact test
fisher_results <- tidyr::expand_grid(Module = modules, GeneSet = names(styl_gene_sets)) %>%
  mutate(result = purrr::map2(Module, GeneSet, function(mod, gs) {
    
    mod_genes <- intersect(geneInfo$gene_id[geneInfo$module == mod], universe)
    set_genes <- styl_gene_sets[[gs]]
    
    a <- length(intersect(mod_genes, set_genes))
    b <- length(mod_genes) - a
    c <- length(set_genes) - a
    d <- length(universe) - a - b - c
    
    ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2),
                      alternative = "greater")
    
    tibble(
      Overlap = a,
      ModuleSize = length(mod_genes),
      GeneSetSize = length(set_genes),
      Expected = length(mod_genes) * length(set_genes) / length(universe),
      FoldEnrichment = ifelse(length(set_genes) > 0, a / Expected, NA_real_),
      OddsRatio = unname(ft$estimate),
      P = ft$p.value,
      Genes = paste(intersect(mod_genes, set_genes), collapse = ", ")
    )
  })) %>%
  tidyr::unnest(result) %>%
  mutate(FDR = p.adjust(P, method = "BH")) %>%
  arrange(FDR, desc(FoldEnrichment))

fisher_results_signif <- fisher_results %>% filter(FDR < 0.05)

write.csv(fisher_results, "WGCNA_Fisher_settlement.csv", row.names = FALSE)
# only "up in CCA"