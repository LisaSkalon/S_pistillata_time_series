library("tidyverse")
library("DESeq2")
library("RColorBrewer")
library("WGCNA")
library("flashClust")
library("gridExtra")
library("ComplexHeatmap")
#library("goseq")
library("dplyr")
#library("clusterProfiler")
#library("simplifyEnrichment")
library(dendsort)
library(edgeR)
library(multcompView)
library(ggforce)
library(gridExtra)
library(tibble)
library(ggpattern)
library(mgcv)
library(circlize)


load("WGCNA.zoox.Rdata")

# setting working directory 
setwd("/home/gospozha/haifa/hiba/sp_align/wgcna")


# reading count matrix from a file
#countData  <- read.csv2('../CountMatrix.csv', header=TRUE, row.names=1, sep=',', check.names = F)
countData  <- read.csv2('../CountMatrix.zoox.csv', header=TRUE, row.names=1, sep=',', check.names = F)
# reading metadata file
MetaData <- read.csv2('../MetaData_cluster.csv', header=TRUE, sep=",")

MetaData$depth <- as.factor(MetaData$depth)
MetaData$month <- as.factor(MetaData$month)
MetaData$species <- as.factor(MetaData$species)
MetaData$id <- as.character(MetaData$id)
MetaData$cluster <- as.factor(MetaData$cluster)
# 
# # add cluster info
# cluster_id <- read.csv("../snp/admixture/sample.cluster.table.admixture.csv")
# MetaData$cluster <- cluster_id$dominant_cluster[match(MetaData$id, cluster_id$id)]
# # refactor
# MetaData$cluster <- factor(MetaData$cluster, levels = paste0("Cluster", 1:5))
# 
# # Check matching
# sum(is.na(MetaData$cluster))
# 
# # add clusters for clonal samples
# clones <- read.csv("../snp/pruned/clones_table.csv")
# 
# clones$ID1 <- as.character(clones$ID1)
# clones$ID2 <- as.character(clones$ID2)
# 
# # Keep only clonal pairs
# clones <- clones[clones$rel_type == "Clone", ]
# 
# for (i in seq_len(nrow(clones))) {
#   id1 <- clones$ID1[i]
#   id2 <- clones$ID2[i]
#   
#   idx1 <- match(id1, MetaData$id)
#   idx2 <- match(id2, MetaData$id)
#   
#   if (is.na(idx1) || is.na(idx2)) next
#   
#   c1 <- MetaData$cluster[idx1]
#   c2 <- MetaData$cluster[idx2]
#   
#   if (!is.na(c1) && is.na(c2)) MetaData$cluster[idx2] <- c1
#   if (is.na(c1) && !is.na(c2)) MetaData$cluster[idx1] <- c2
#   
#   if (!is.na(c1) && !is.na(c2) && c1 != c2) {
#     warning("Conflicting cluster assignments: ", id1, " and ", id2)
#   }
# }
# 
# 
# # Check whether clonemates now have matching clusters
# clone_check <- data.frame(
#   ID1 = clones$ID1,
#   ID2 = clones$ID2,
#   Cluster1 = MetaData$cluster[match(clones$ID1, MetaData$id)],
#   Cluster2 = MetaData$cluster[match(clones$ID2, MetaData$id)]
# )
# 
# clone_check
# 
# # Fill missing clusters using clone_check
# for (i in seq_len(nrow(clone_check))) {
#   id1 <- as.character(clone_check$ID1[i])
#   id2 <- as.character(clone_check$ID2[i])
#   
#   idx1 <- match(id1, MetaData$id)
#   idx2 <- match(id2, MetaData$id)
#   
#   if (is.na(idx1) || is.na(idx2)) next
#   
#   c1 <- clone_check$Cluster1[i]
#   c2 <- clone_check$Cluster2[i]
#   
#   if (is.na(MetaData$cluster[idx1]) && !is.na(c2)) MetaData$cluster[idx1] <- c2
#   if (is.na(MetaData$cluster[idx2]) && !is.na(c1)) MetaData$cluster[idx2] <- c1
# }
# 
# # Check remaining missing assignments
# sum(is.na(MetaData$cluster))
# # now missing clusters present only in missingness-filtered sample
# MetaData$cluster <- as.character(MetaData$cluster)
# 
# MetaData <- MetaData[order(MetaData$id), , drop = FALSE]
# countData <- countData[ , order(colnames(countData)), drop=F]
# all(colnames(countData) == (MetaData$id))

# remove low counts
smallestGroupSize <- 17 # filter by 90% 
keep <- rowSums(countData >= 10) >= smallestGroupSize
countData <- countData[keep,]


#### vst transform ####
dds <- DESeqDataSetFromMatrix(countData = countData,
                              colData = MetaData,
                              design = ~ depth + month)
vsd <- vst(dds, blind = FALSE)
expr <- assay(vsd)   # genes x samples
dim(vsd) #11556   165
# we won't filter by variance

#### check for outliers ####
sampleTree <- hclust(dist(t(expr)), method = "average")
# Plot the sample tree
par(cex = 0.6)
par(mar = c(0, 4, 2, 0))
plot(sampleTree,
     main = "Sample clustering to detect outliers", sub = "", xlab = "", cex.lab = 1.5,
     cex.axis = 1.5, cex.main = 2
)
#Plot a line showing the cut-off
abline(h = 110, col = "red")

# potential outliers: 92, 14, 125, 126, 128, 102, 121, 122, 56, 58, 44
# check lib sizes
qc <- data.frame(
  id = colnames(countData),
  LibrarySize = colSums(countData),
  DetectedGenes = colSums(countData > 0),
  Genes10 = colSums(countData >= 10)
)

qc$Outlier <- qc$id %in% c("92", "14", "125", "126", "128", 
                           "102", "121", "122", "56", "58", "44")

ggplot(qc, aes(x = LibrarySize, y = DetectedGenes, color = Outlier)) +
  geom_point(size = 2) +
  geom_text(aes(label = ifelse(Outlier, id, "")), vjust = -0.6, size = 3) +
  scale_x_log10() +
  theme_classic()
# 44, 58, 56 are in the middle, 121-122 can try to leave, others are in the lower end - removing

# removing outliers
datExpr <- as.data.frame(t(expr))

removeSamples <- c("92", "14", "102", "125", "126", "128")

keepSamples <- !(rownames(datExpr) %in% removeSamples)

datExpr <- datExpr[keepSamples, , drop = FALSE]
MetaData <- MetaData[match(rownames(datExpr), MetaData$id), , drop = FALSE]

# Check
stopifnot(identical(rownames(datExpr), as.character(MetaData$id)))
dim(datExpr)
# 159 11611
# 11556 with zoox

# Check for missing values
gsg <- goodSamplesGenes(datExpr, verbose = 3)
gsg$allOK


# write.csv(datExpr, "WGCNA_datExpr.csv", row.names = FALSE)
# write.csv(MetaData, "WGCNA_MetaData.csv", row.names = FALSE)

write.csv(datExpr, "WGCNA_datExpr.zoox.csv", row.names = FALSE)
write.csv(MetaData, "WGCNA_MetaData.zoox.csv", row.names = FALSE)
#### pick soft power threshold ####
disableWGCNAThreads()

powers <- 1:15

sft <- pickSoftThreshold(datExpr,
                         powerVector = powers,
                         dataIsExpr = TRUE,
                         corFnc = cor,
                         networkType = "signed",
                         verbose = 5)

sft_df <- data.frame(sft$fitIndices) %>%
  dplyr::mutate(model_fit = -sign(slope) * SFT.R.sq)

ggplot(sft_df, aes(x = Power, y = model_fit, label = Power)) +
  # Plot the points
  geom_point() +
  # We'll put the Power labels slightly above the data points
  geom_text(nudge_y = 0.1) +
  # We will plot what WGCNA recommends as an R^2 cutoff
  geom_hline(yintercept = 0.80, col = "red") +
  # Just in case our values are low, we want to make sure we can still see the 0.80 level
  ylim(c(min(sft_df$model_fit), 1.05)) +
  # We can add more sensible labels for our axis
  xlab("Soft Threshold (power)") +
  ylab("Scale Free Topology Model Fit, signed R^2") +
  ggtitle("Scale independence") +
  # This adds some nicer aesthetics to our plot
  theme_classic()
# 7, 8 looks good

# mean connectivity plot
sft_df <- data.frame(sft$fitIndices) %>%
  mutate(model_fit = -sign(slope) * SFT.R.sq)

names(sft_df)
ggplot(sft_df, aes(x = Power, y = mean.k., label = Power)) +
  geom_point() +
  geom_text(nudge_y = 0.1) +
  xlab("Soft Threshold (power)") +
  ylab("Mean connectivity") +
  ggtitle("Mean connectivity") +
  theme_classic()
# manual calculations
softPower=7 

#### get modules ####
# automatic modules
bwnet <- blockwiseModules(datExpr,
                          maxBlockSize = 16000, # What size chunks (how many genes) the calculations should be run in
                          TOMType = "signed", # topological overlap matrix
                          networkType = "signed",
                          corType = "pearson",
                          power = softPower, # soft threshold for network construction
                          numericLabels = TRUE, # Let's use numbers instead of colors for module labels
                          randomSeed = 1234, # there's some randomness associated with this calculation
                          # so we should set a seed
                          minModuleSize = 30,
                          saveTOMs = T,
                          saveTOMFileBase = "ER",
                          mergeCutHeight = 0.25,
                          deepSplit = 2)

readr::write_rds(bwnet,
                 file = file.path("wgcna.70.zoox.RDS"))
bwnet <- read_rds("wgcna.70.zoox.RDS")

# readr::write_rds(bwnet,
#                  file = file.path("wgcna.70.RDS"))
# bwnet <- read_rds("wgcna.70.RDS")

# n of genes in each module
table(bwnet$colors) 
# 3966 are not assigned (zoox)
# 17 modules
#3777 are not assigned
# 18 modules
# plotting dendrogram
mergedColors = labels2colors(bwnet$colors)
plotDendroAndColors(bwnet$dendrograms[[1]], mergedColors[bwnet$blockGenes[[1]]],
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)

module_eigengenes <- bwnet$MEs

# correlation between eigengenes
MEs <- orderMEs(bwnet$MEs)
MEcor <- cor(MEs, use = "pairwise.complete.obs")

labeledHeatmap(
  Matrix = MEcor,
  xLabels = colnames(MEs),
  yLabels = colnames(MEs),
  colors = blueWhiteRed(50),
  colorLabels = FALSE,
  main = "Module eigengene correlations"
)


# Print out a preview
head(module_eigengenes)
# We can also see if our eigengenes relate to our metadata labels. 
# First we double check that our samples are still in order.

all.equal(MetaData$id, rownames(module_eigengenes))


#### module-trait correlation

# Extract module eigengenes
MEs <- orderMEs(bwnet$MEs)

# Match metadata to expression samples
MetaData$id <- as.character(MetaData$id)
MetaData <- MetaData[match(rownames(datExpr), MetaData$id), , drop = FALSE]

stopifnot(!anyNA(MetaData$id), identical(rownames(datExpr), MetaData$id))
stopifnot(nrow(MEs) == nrow(datExpr))

rownames(MEs) <- rownames(datExpr)

# Prepare variables
MetaData$depth <- factor(MetaData$depth, levels = c("5", "10", "25", "40"))
MetaData$month <- factor(MetaData$month, levels = c("Dec", "Jan", "Feb", "Mar", "Apr", "May",
                                                    "Jun", "Jul", "Aug", "Sep", "Oct", "Nov"))
MetaData$species <- factor(MetaData$species)
MetaData$cluster <- factor(MetaData$cluster, levels = paste0("Cluster", 1:5))

table(MetaData$depth, MetaData$cluster, useNA = "ifany")
table(MetaData$month, MetaData$cluster, useNA = "ifany")


# Create binary trait matrices
depth_traits <- model.matrix(~ depth - 1, data = MetaData)
month_traits <- model.matrix(~ month - 1, data = MetaData)

colnames(depth_traits) <- paste0("Depth_", levels(MetaData$depth))
colnames(month_traits) <- paste0("Month_", levels(MetaData$month))

# Genetic clusters (keep missing assignments as NA)
cluster_traits <- sapply(levels(MetaData$cluster), function(x) {
  ifelse(is.na(MetaData$cluster), NA_real_, as.numeric(MetaData$cluster == x))
})
colnames(cluster_traits) <- levels(MetaData$cluster)

# Combine
datTraits <- data.frame(depth_traits, month_traits, cluster_traits, check.names = FALSE)
rownames(datTraits) <- MetaData$id

# Correlations and P values
# since we have missing cluster info for 13 samples we use "complete obs"
moduleTraitCor <- cor(MEs, datTraits, use = "pairwise.complete.obs")
moduleTraitN <- outer(seq_len(ncol(MEs)), seq_len(ncol(datTraits)),
                      Vectorize(function(i, j) sum(complete.cases(MEs[, i], datTraits[, j]))))

moduleTraitP <- corPvalueStudent(moduleTraitCor, nSamples = moduleTraitN)
moduleTraitFDR <- matrix(p.adjust(moduleTraitP, method = "BH"), nrow = nrow(moduleTraitP),
                         dimnames = dimnames(moduleTraitP))

# heatmap

textMatrix <- matrix(paste0(sprintf("%.2f", moduleTraitCor), "\n(",
                            formatC(moduleTraitFDR, format = "e", digits = 1), ")"),
                     nrow = nrow(moduleTraitCor), dimnames = dimnames(moduleTraitCor))

#pdf("WGCNA_ModuleTrait_Heatmap.pdf", width = 14, height = 10)
pdf("WGCNA_ModuleTrait_Heatmap.zoox.pdf", width = 14, height = 10)

par(mar = c(9, 9, 3, 3))

labeledHeatmap(
  Matrix = moduleTraitCor,
  xLabels = colnames(datTraits), yLabels = rownames(moduleTraitCor),
  ySymbols = rownames(moduleTraitCor),
  colorLabels = FALSE, colors = blueWhiteRed(50),
  textMatrix = textMatrix, setStdMargins = FALSE,
  cex.text = 0.5, cex.lab = 0.7,
  zlim = c(-1, 1), main = "Module–trait relationships"
)

dev.off()

#### Depth x Cluster heatmap ####

# Select depth and genetic cluster traits
traits_dc <- c(paste0("Depth_", c(5, 10, 25, 40)), paste0("Cluster", 1:5))

heatmapcor <- moduleTraitCor[, traits_dc]
heatmappval <- signif(moduleTraitP[, traits_dc], 1)
heatmapFDR <- moduleTraitFDR[, traits_dc]

# Module colors
htmap.colors <- labels2colors(as.numeric(sub("ME", "", rownames(heatmapcor))))

# Cluster both rows and columns
row_dend <- dendsort(hclust(dist(heatmapcor), method = "average"))
col_dend <- dendsort(hclust(dist(t(heatmapcor)), method = "average"))

# Heatmap
ht <- Heatmap(
  heatmapcor, name = "Correlation", column_title = "Depth and genetic cluster",
  col = colorRamp2(c(-1, 0, 1), c("#4575b4", "white", "#d73027")),
  cluster_rows = row_dend, cluster_columns = col_dend,
  row_names_side = "left", row_dend_side = "left",
  width = unit(9, "cm"), height = unit(12, "cm"),
  rect_gp = gpar(col = "white", lwd = 0.5),
  
  cell_fun = function(j, i, x, y, w, h, col) {
    if (!is.na(heatmappval[i, j])) {
      grid.text(sprintf("%s", heatmappval[i, j]), x, y,
                gp = gpar(fontsize = 8,
                          fontface = ifelse(!is.na(heatmapFDR[i, j]) && heatmapFDR[i, j] < 0.05, "bold", "plain")))
    }
  },
  
  row_names_gp = gpar(fontsize = 8, fill = htmap.colors),
  column_names_gp = gpar(fontsize = 8),
  column_dend_height = unit(2, "cm"),
  row_dend_width = unit(2, "cm")
)

draw(ht)

#pdf("WGCNA_Depth_Cluster_Heatmap.pdf", width = 14, height = 10)
pdf("WGCNA_Depth_Cluster_Heatmap.zoox.pdf", width = 14, height = 10)
draw(ht)
dev.off()

#### correlation between depth and cluster ####
cluster_id <- read.csv("../snp/admixture/sample.cluster.table.admixture.csv")

cluster_id$depth <- factor(cluster_id$depth, levels = c(5, 10, 25, 40))
cluster_id$dominant_cluster <- factor(cluster_id$dominant_cluster, levels = paste0("Cluster", 1:5))

# Binary indicator matrices
depth_mat <- model.matrix(~ depth - 1, data = cluster_id)
cluster_mat <- model.matrix(~ dominant_cluster - 1, data = cluster_id)

colnames(depth_mat) <- paste0("Depth_", c(5, 10, 25, 40))
colnames(cluster_mat) <- paste0("Cluster", 1:5)

# Pearson correlations
depth_cluster_cor <- cor(depth_mat, cluster_mat)

# Heatmap
ht <- Heatmap(depth_cluster_cor, name = "Correlation",
              col = colorRamp2(c(-1, 0, 1), c("#4575b4", "white", "#d73027")),
              cluster_rows = TRUE, cluster_columns = TRUE,
              rect_gp = gpar(col = "white"),
              cell_fun = function(j, i, x, y, w, h, fill) {
                grid.text(sprintf("%.2f", depth_cluster_cor[i, j]), x, y, gp = gpar(fontsize = 10))
              },
              row_names_gp = gpar(fontsize = 9), column_names_gp = gpar(fontsize = 9),
              width = unit(7, "cm"), height = unit(5, "cm"))

draw(ht)

pdf("WGCNA_Depth_Cluster_Cor.pdf", width = 6, height = 5)
draw(ht)
dev.off()

# Contingency table
tab <- table(cluster_id$depth, cluster_id$dominant_cluster)
tab

# Proportion of each lineage at each depth
round(prop.table(tab, margin = 1), 2)

# Test association
chi <- chisq.test(tab, simulate.p.value = TRUE, B = 10000)

# Cramér's V
n <- sum(tab)
cramersV <- sqrt(sum((tab - outer(rowSums(tab), colSums(tab)) / n)^2 /
                       (outer(rowSums(tab), colSums(tab)) / n)) /
                   (n * min(nrow(tab) - 1, ncol(tab) - 1)))

chi$p.value # signif
cramersV # 0.62 - there is an association

cluster_prop <- ggplot(cluster_id, aes(x = depth, fill = dominant_cluster)) +
  geom_bar(position = "fill", color = "white", linewidth = 0.2) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Depth (m)", y = "Proportion of samples", fill = "Genetic cluster") +
  theme_classic()

cluster_prop

ggsave("cluster_prop.jpg", cluster_prop, width = 6, height = 5)

# monthly distribution
table(MetaData$depth, MetaData$month, MetaData$cluster)



# #### models fro each module - check ####
# # fit the associations
# # Combine module eigengenes and metadata
# MEdata <- cbind(MetaData, MEs)
# 
# # Select samples with complete trait information
# MEdata <- MEdata[complete.cases(MEdata[, c("depth", "month", "cluster")]), ]
# MEdata <- droplevels(MEdata)
# 
# # Check model estimability
# design <- model.matrix(~ depth + month + cluster, data = MEdata)
# c(samples = nrow(design), parameters = ncol(design), rank = qr(design)$rank)
# 
# # Fit models for all modules
# results <- lapply(colnames(MEs), function(me) {
#   fit <- lm(reformulate(c("depth", "month", "cluster"), response = me), data = MEdata)
#   a <- drop1(fit, test = "F")
#   data.frame(Module = me, Trait = rownames(a)[-1], P = a[-1, "Pr(>F)"])
# })
# 
# results <- bind_rows(results) %>%
#   group_by(Trait) %>%
#   mutate(FDR = p.adjust(P, method = "BH")) %>%
#   ungroup()
# 
# results
# 
# # visualize the results
# ggplot(results, aes(x = Trait, y = Module, fill = -log10(pmax(FDR, .Machine$double.xmin)))) +
#   geom_tile(color = "white") +
#   geom_text(aes(label = ifelse(FDR < 0.05, "*", "")), size = 4) +
#   scale_fill_gradient(low = "white", high = "#313695", name = "-log10(FDR)") +
#   labs(x = NULL, y = "WGCNA module") +
#   theme_minimal() +
#   theme(axis.text.x = element_text(size = 10), axis.text.y = element_text(size = 9),
#         panel.grid = element_blank())
# 
# #### monthly eigengene trajectories for M1 ###
# MEdata_all <- cbind(MetaData, MEs)
# 
# ggplot(MEdata_all, aes(x = month, y = ME1, color = depth, group = depth)) +
#   stat_summary(fun = mean, geom = "line", linewidth = 0.7) +
#   stat_summary(fun = mean, geom = "point", size = 2) +
#   stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2) +
#   labs(x = "Month", y = "Module eigengene", color = "Depth") +
#   theme_classic()
# 
# # with sample display
# ggplot(MEdata_all, aes(x = month, y = ME1, color = depth, group = depth)) +
#   geom_point(position = position_jitter(width = 0.12, height = 0), alpha = 0.45, size = 1.5) +
#   stat_summary(fun = mean, geom = "line", linewidth = 0.7) +
#   stat_summary(fun = mean, geom = "point", size = 2) +
#   labs(x = "Month", y = "Module eigengene", color = "Depth") +
#   theme_classic()
# 
# # check model fit
# fit2 <- lm(ME1 ~ depth * month, data = MEdata_all)
# anova(fit2)
# 
# #### ME variation according to month ####
# ME_long <- cbind(MetaData, MEs) %>%
#   pivot_longer(cols = all_of(colnames(MEs)), names_to = "Module", values_to = "Eigengene")
# 
# monthly <- ggplot(ME_long, aes(x = month, y = Eigengene, color = depth, group = depth)) +
#   stat_summary(fun = mean, geom = "line", linewidth = 0.5) +
#   stat_summary(fun = mean, geom = "point", size = 0.8) +
#   facet_wrap(~ Module, scales = "free_y", ncol = 3) +
#   labs(x = "Month", y = "Module eigengene", color = "Depth") +
#   theme_classic() +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
#         strip.text = element_text(size = 8))
# 
# monthly
# 
# #ggsave("monthly_variation.pdf", monthly, width = 8, height = 10)
# 
# ggsave("monthly_variation.zoox.pdf", monthly, width = 8, height = 10)
# 
# #### harmonic regression ####
# 
# months <- c("Dec", "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov")
# 
# stopifnot(identical(as.character(MetaData$id), rownames(datExpr)), nrow(MEs) == nrow(datExpr))
# 
# MEdata_all <- data.frame(MetaData, MEs)
# MEdata_all$depth <- factor(MEdata_all$depth, levels = c(5, 10, 25, 40))
# MEdata_all$month <- factor(MEdata_all$month, levels = months)
# MEdata_all$cluster <- factor(MEdata_all$cluster)
# 
# # Convert months to numerical positions
# MEdata_all$month_num <- match(as.character(MEdata_all$month), months)
# 
# # Annual harmonics
# MEdata_all$sin1 <- sin(2*pi*(MEdata_all$month_num-1)/12)
# MEdata_all$cos1 <- cos(2*pi*(MEdata_all$month_num-1)/12)
# MEdata_all$sin2 <- sin(4*pi*(MEdata_all$month_num-1)/12)
# MEdata_all$cos2 <- cos(4*pi*(MEdata_all$month_num-1)/12)
# 
# # Samples with reliable cluster assignments
# MEdata <- droplevels(MEdata_all[!is.na(MEdata_all$cluster), ])
# 
# table(MEdata$depth, MEdata$cluster)
# 
# # no seasonality for ME1
# fit0 <- lm(ME1 ~ depth + cluster, data = MEdata)
# 
# # seasonal trajectory is the same for each depth
# fit1 <- lm(ME1 ~ depth + cluster + sin1 + cos1 + sin2 + cos2, data = MEdata)
# 
# # seasonal trajectory is different at each depth
# fit2 <- lm(ME1 ~ depth * (sin1 + cos1 + sin2 + cos2) + cluster, data = MEdata)
# 
# # compare models
# anova(fit0, fit1)  # Shared seasonality across depths
# anova(fit1, fit2)  # Do seasonal trajectories differ among depths?
# anova(fit0, fit2)  # Any seasonal variation, including depth-specific patterns?
# 
# summary(fit2)
# 
# # checking if the model is estimable
# X <- model.matrix(~ depth * (sin1 + cos1 + sin2 + cos2) + cluster, data = MEdata)
# c(parameters = ncol(X), rank = qr(X)$rank)
# 
# 
# # analysis for all modules
# seasonal_results <- do.call(rbind, lapply(colnames(MEs), function(me) {
#   
#   f0 <- as.formula(paste(me, "~ depth + cluster"))
#   f1 <- as.formula(paste(me, "~ depth + cluster + sin1 + cos1 + sin2 + cos2"))
#   f2 <- as.formula(paste(me, "~ depth * (sin1 + cos1 + sin2 + cos2) + cluster"))
#   
#   m0 <- lm(f0, data = MEdata)
#   m1 <- lm(f1, data = MEdata)
#   m2 <- lm(f2, data = MEdata)
#   
#   data.frame(
#     Module = me,
#     P_season = anova(m0, m2)[2, "Pr(>F)"],
#     P_depth_season = anova(m1, m2)[2, "Pr(>F)"],
#     Adj_R2 = summary(m2)$adj.r.squared
#   )
# }))
# 
# seasonal_results$FDR_season <- p.adjust(seasonal_results$P_season, method = "BH")
# seasonal_results$FDR_depth_season <- p.adjust(seasonal_results$P_depth_season, method = "BH")
# 
# seasonal_results <- seasonal_results[order(seasonal_results$FDR_season), ]
# seasonal_results
# 
# 
# # plot
# pred <- expand.grid(month_num = seq(1, 12, length.out = 240), depth = levels(MEdata$depth), cluster = "Cluster3")
# pred$depth <- factor(pred$depth, levels = levels(MEdata$depth))
# pred$cluster <- factor(pred$cluster, levels = levels(MEdata$cluster))
# 
# pred$sin1 <- sin(2*pi*(pred$month_num-1)/12)
# pred$cos1 <- cos(2*pi*(pred$month_num-1)/12)
# pred$sin2 <- sin(4*pi*(pred$month_num-1)/12)
# pred$cos2 <- cos(4*pi*(pred$month_num-1)/12)
# 
# pred$fit <- predict(fit2, newdata = pred)
# pred$centered <- ave(pred$fit, pred$depth, FUN = function(x) x - mean(x))
# 
# ggplot(pred, aes(x = month_num, y = centered, color = depth)) +
#   geom_line(linewidth = 0.9) +
#   scale_x_continuous(breaks = 1:12, labels = months) +
#   labs(x = "Month", y = "Centered fitted module eigengene", color = "Depth") +
#   theme_classic()
# 
# 
# # fit the harmonic models for all modules
# # Fit harmonic models for all modules
# models <- setNames(lapply(colnames(MEs), function(me) {
#   lm(as.formula(paste(me, "~ depth * (sin1 + cos1 + sin2 + cos2) + cluster")), data = MEdata)
# }), colnames(MEs))
# 
# months <- c("Dec", "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov")
# 
# # Prediction grid
# pred <- expand.grid(month_num = seq(1, 13, length.out = 241), depth = levels(MEdata$depth))
# pred$depth <- factor(pred$depth, levels = levels(MEdata$depth))
# pred$cluster <- factor("Cluster3", levels = levels(MEdata$cluster))
# 
# # Calculate harmonics
# pred$sin1 <- sin(2*pi*(pred$month_num-1)/12)
# pred$cos1 <- cos(2*pi*(pred$month_num-1)/12)
# pred$sin2 <- sin(4*pi*(pred$month_num-1)/12)
# pred$cos2 <- cos(4*pi*(pred$month_num-1)/12)
# 
# # Predict all modules
# pred_long <- bind_rows(lapply(names(models), function(me) {
#   transform(pred, Module = me, Fit = as.numeric(predict(models[[me]], newdata = pred)))
# }))
# 
# # Center each depth-specific trajectory
# pred_long <- pred_long %>%
#   group_by(Module, depth) %>%
#   mutate(Centered = Fit - mean(Fit)) %>%
#   ungroup()
# 
# pred_long$Module <- factor(pred_long$Module, levels = colnames(MEs))
# 
# depth_colors <- c("5" = "#D55E00", "10" = "#0072B2", "25" = "#009E73", "40" = "#8172B3")
# 
# # y either Centered (so th expression differences don't matter, only seasonal) 
# # or Fit (actual MEs)
# p_all <- ggplot(pred_long, aes(x = month_num, y = Centered, color = depth)) +
#   geom_hline(yintercept = 0, color = "grey80", linewidth = 0.3) +
#   geom_line(linewidth = 0.8) +
#   facet_wrap(~ Module, ncol = 3, scales = "free_y") +
#   scale_color_manual(values = depth_colors) +
#   scale_x_continuous(breaks = c(1, 3, 5, 7, 9, 11, 13),
#                      labels = c("Dec", "Feb", "Apr", "Jun", "Aug", "Oct", "Dec")) +
#   labs(x = "Month", y = "Centered module eigengene", color = "Depth (m)") +
#   theme_classic() +
#   theme(axis.text.x = element_text(size = 7, angle = 45, hjust = 1),
#         axis.text.y = element_text(size = 7),
#         axis.title = element_text(size = 9),
#         strip.text = element_text(size = 9, face = "bold"),
#         legend.position = "bottom")
# 
# p_all
# 
# #ggsave("WGCNA_harmonic_trajectories_centered.pdf", p_all, width = 12, height = 15)
# ggsave("WGCNA_harmonic_trajectories_centered.zoox.pdf", p_all, width = 12, height = 15)
# 
# p_all <- ggplot(pred_long, aes(x = month_num, y = Fit, color = depth)) +
#   geom_hline(yintercept = 0, color = "grey80", linewidth = 0.3) +
#   geom_line(linewidth = 0.8) +
#   facet_wrap(~ Module, ncol = 3, scales = "free_y") +
#   scale_color_manual(values = depth_colors) +
#   scale_x_continuous(breaks = c(1, 3, 5, 7, 9, 11, 13),
#                      labels = c("Dec", "Feb", "Apr", "Jun", "Aug", "Oct", "Dec")) +
#   labs(x = "Month", y = "Centered module eigengene", color = "Depth (m)") +
#   theme_classic() +
#   theme(axis.text.x = element_text(size = 7, angle = 45, hjust = 1),
#         axis.text.y = element_text(size = 7),
#         axis.title = element_text(size = 9),
#         strip.text = element_text(size = 9, face = "bold"),
#         legend.position = "bottom")
# 
# p_all
# 
# #ggsave("WGCNA_harmonic_trajectories.pdf", p_all, width = 12, height = 15)
# ggsave("WGCNA_harmonic_trajectories.zoox.pdf", p_all, width = 12, height = 15)
# 
# 
# 
# #### cluster vs depth for cluster 2 ####
# 
# # Cluster2 at 5 and 10 m
# d2 <- MEdata_all %>%
#   filter(cluster == "Cluster2", depth %in% c("5", "10")) %>%
#   droplevels()
# 
# table(d2$month, d2$depth)
# 
# # Shared seasonal trajectory
# m1 <- lm(ME1 ~ depth + sin1 + cos1 + sin2 + cos2, data = d2)
# 
# # Different trajectories by depth
# m2 <- lm(ME1 ~ depth * (sin1 + cos1 + sin2 + cos2), data = d2)
# 
# anova(m1, m2)
# 
# # for all modules
# 
# cluster2_results <- bind_rows(lapply(setdiff(colnames(MEs), "ME0"), function(me) {
#   
#   m0 <- lm(as.formula(paste(me, "~ depth")), data = d2)
#   m1 <- lm(as.formula(paste(me, "~ depth + sin1 + cos1 + sin2 + cos2")), data = d2)
#   m2 <- lm(as.formula(paste(me, "~ depth * (sin1 + cos1 + sin2 + cos2)")), data = d2)
#   
#   data.frame(
#     Module = me,
#     P_season = anova(m0, m1)[2, "Pr(>F)"],
#     P_depth_season = anova(m1, m2)[2, "Pr(>F)"]
#   )
# }))
# 
# cluster2_results <- cluster2_results %>%
#   mutate(FDR_season = p.adjust(P_season, method = "BH"),
#          FDR_depth_season = p.adjust(P_depth_season, method = "BH")) %>%
#   arrange(FDR_season)
# 
# cluster2_results
# 
# # seasonal changes are prominent within Cluster2
# # no evidence that temporal organization differs between 5 and 10 m
# 
# cluster2_depth <- bind_rows(lapply(setdiff(colnames(MEs), "ME0"), function(me) {
#   
#   m0 <- lm(as.formula(paste(me, "~ sin1 + cos1 + sin2 + cos2")), data = d2)
#   m1 <- lm(as.formula(paste(me, "~ depth + sin1 + cos1 + sin2 + cos2")), data = d2)
#   
#   data.frame(Module = me, P_depth = anova(m0, m1)[2, "Pr(>F)"],
#              Depth_dR2 = summary(m1)$r.squared - summary(m0)$r.squared)
# })) %>%
#   mutate(FDR_depth = p.adjust(P_depth, method = "BH")) %>%
#   arrange(FDR_depth)
# 
# cluster2_depth
# 
# # Similar seasonal trajectories but different average eigengene values
# 
# 
# #### cluster vs depth for depth 40 ####
# d40 <- MEdata %>%
#   filter(depth == "40", cluster %in% c("Cluster1", "Cluster5")) %>%
#   droplevels()
# 
# table(d40$month, d40$cluster)
# 
# cluster40_results <- bind_rows(lapply(setdiff(colnames(MEs), "ME0"), function(me) {
#   
#   m0 <- lm(as.formula(paste(me, "~ cluster")), data = d40)
#   m1 <- lm(as.formula(paste(me, "~ cluster + sin1 + cos1 + sin2 + cos2")), data = d40)
#   m2 <- lm(as.formula(paste(me, "~ cluster * (sin1 + cos1 + sin2 + cos2)")), data = d40)
#   
#   data.frame(Module = me,
#              P_season = anova(m0, m1)[2, "Pr(>F)"],
#              P_cluster_season = anova(m1, m2)[2, "Pr(>F)"])
# })) %>%
#   mutate(FDR_season = p.adjust(P_season, method = "BH"),
#          FDR_cluster_season = p.adjust(P_cluster_season, method = "BH")) %>%
#   arrange(FDR_cluster_season)
# 
# cluster40_results
# 
# # again no variation between clusters, although season adds difference 
# 
# # with zoox dataset: This suggests that ME17 does not follow a common 
# # seasonal trajectory across Cluster1 and Cluster5, 
# # but its temporal dynamics differ significantly between them.
# # differences in average expression? even though it follows the same pattern
# cluster40_baseline <- bind_rows(lapply(setdiff(colnames(MEs), "ME0"), function(me) {
#   
#   m0 <- lm(as.formula(paste(me, "~ sin1 + cos1 + sin2 + cos2")), data = d40)
#   m1 <- lm(as.formula(paste(me, "~ cluster + sin1 + cos1 + sin2 + cos2")), data = d40)
#   
#   data.frame(Module = me,
#              P_cluster = anova(m0, m1)[2, "Pr(>F)"],
#              Cluster_dR2 = summary(m1)$r.squared - summary(m0)$r.squared)
# })) %>%
#   mutate(FDR_cluster = p.adjust(P_cluster, method = "BH")) %>%
#   arrange(FDR_cluster)
# 
# cluster40_baseline
# 
# # visualization
# 
# m <- lm(ME9 ~ cluster * (sin1 + cos1 + sin2 + cos2), data = d40)
# 
# pred <- expand.grid(month_num = seq(1, 12, length.out = 241),
#                     cluster = levels(d40$cluster))
# 
# pred$sin1 <- sin(2*pi*(pred$month_num-1)/12)
# pred$cos1 <- cos(2*pi*(pred$month_num-1)/12)
# pred$sin2 <- sin(4*pi*(pred$month_num-1)/12)
# pred$cos2 <- cos(4*pi*(pred$month_num-1)/12)
# pred$fit <- predict(m, newdata = pred)
# 
# # ggplot() +
# #   geom_point(data = d40, aes(month_num, ME9, color = cluster), alpha = 0.7) +
# #   geom_line(data = pred, aes(month_num, fit, color = cluster), linewidth = 1) +
# #   scale_x_continuous(breaks = 1:12, labels = months) +
# #   labs(x = "Month", y = "ME9", color = "Genetic cluster") +
# #   theme_classic()
# 
# ggplot() +
#   geom_point(data = d40, aes(month_num, ME17, color = cluster), alpha = 0.7) +
#   geom_line(data = pred, aes(month_num, fit, color = cluster), linewidth = 1) +
#   scale_x_continuous(breaks = 1:12, labels = months) +
#   labs(x = "Month", y = "ME17", color = "Genetic cluster") +
#   theme_classic()

#### extract module genes ####

# Check sample alignment
stopifnot(identical(rownames(datExpr), rownames(MEs)))
stopifnot(all(rownames(datExpr) %in% rownames(datTraits)))
stopifnot(!anyNA(datExpr), !anyNA(MEs))

traitData <- datTraits[rownames(datExpr), , drop = FALSE]

# Module labels
moduleLabels <- bwnet$colors
if (!is.null(names(moduleLabels))) moduleLabels <- moduleLabels[colnames(datExpr)]
stopifnot(length(moduleLabels) == ncol(datExpr), !anyNA(moduleLabels))

# Module Membership (MM)
geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "pairwise.complete.obs"))
MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples = nrow(datExpr)))

# Gene Significance (GS)
geneTraitSignificance <- as.data.frame(cor(datExpr, traitData, use = "pairwise.complete.obs"))

# Number of samples for each trait (accounts for missing cluster assignments)
traitN <- colSums(!is.na(traitData))

GSPvalue <- as.data.frame(sapply(seq_len(ncol(geneTraitSignificance)), function(j) {
  corPvalueStudent(geneTraitSignificance[, j], nSamples = traitN[j])
}))
names(GSPvalue) <- names(geneTraitSignificance)

# Gene and module information
geneInfo <- data.frame(
  gene_id = colnames(datExpr),
  module = paste0("ME", moduleLabels),
  moduleColor = labels2colors(as.numeric(moduleLabels))
)

# Add Gene Significance and P values
names(geneTraitSignificance) <- paste0("GS.", names(traitData))
names(GSPvalue) <- paste0("p.GS.", names(traitData))

geneInfo <- cbind(geneInfo, geneTraitSignificance, GSPvalue)

# Add Module Membership and P values for all modules
modNames <- sub("^ME", "", names(geneModuleMembership))

for (mod in seq_along(modNames)) {
  geneInfo[[paste0("MM.", modNames[mod])]] <- geneModuleMembership[, mod]
  geneInfo[[paste0("p.MM.", modNames[mod])]] <- MMPvalue[, mod]
}

# Remove unassigned genes
geneInfo <- geneInfo[geneInfo$module != "ME0", ]

# Extract MM and P value corresponding to each gene's own module
geneInfo$kME <- as.matrix(geneModuleMembership)[cbind(
  match(geneInfo$gene_id, rownames(geneModuleMembership)),
  match(geneInfo$module, colnames(geneModuleMembership))
)]

geneInfo$p.kME <- as.matrix(MMPvalue)[cbind(
  match(geneInfo$gene_id, rownames(MMPvalue)),
  match(geneInfo$module, colnames(MMPvalue))
)]

# Order by module and decreasing kME
geneInfo <- geneInfo[order(as.numeric(sub("ME", "", geneInfo$module)), -geneInfo$kME), ]

# Rank genes within each module
geneInfo <- geneInfo %>%
  group_by(module) %>%
  mutate(rank = row_number()) %>%
  ungroup()

#write.csv(geneInfo, "WGCNA_geneInfo.csv", row.names = FALSE)

write.csv(geneInfo, "WGCNA_geneInfo.zoox.csv", row.names = FALSE)

#### geneInfo with M0 ####

# Check sample alignment
stopifnot(identical(rownames(datExpr), rownames(MEs)))
stopifnot(all(rownames(datExpr) %in% rownames(datTraits)))
stopifnot(!anyNA(datExpr), !anyNA(MEs))

traitData <- datTraits[rownames(datExpr), , drop = FALSE]

# Module labels
moduleLabels <- bwnet$colors
if (!is.null(names(moduleLabels))) moduleLabels <- moduleLabels[colnames(datExpr)]
stopifnot(length(moduleLabels) == ncol(datExpr), !anyNA(moduleLabels))

# Module Membership (MM)
geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "pairwise.complete.obs"))
MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples = nrow(datExpr)))

# Gene Significance (GS)
geneTraitSignificance <- as.data.frame(cor(datExpr, traitData, use = "pairwise.complete.obs"))

# Number of samples for each trait (accounts for missing cluster assignments)
traitN <- colSums(!is.na(traitData))

GSPvalue <- as.data.frame(sapply(seq_len(ncol(geneTraitSignificance)), function(j) {
  corPvalueStudent(geneTraitSignificance[, j], nSamples = traitN[j])
}))
names(GSPvalue) <- names(geneTraitSignificance)

# Gene and module information
geneInfo <- data.frame(
  gene_id = colnames(datExpr),
  module = paste0("ME", moduleLabels),
  moduleColor = labels2colors(as.numeric(moduleLabels))
)

# Add Gene Significance and P values
names(geneTraitSignificance) <- paste0("GS.", names(traitData))
names(GSPvalue) <- paste0("p.GS.", names(traitData))

geneInfo <- cbind(geneInfo, geneTraitSignificance, GSPvalue)

# Add Module Membership and P values for all modules
modNames <- sub("^ME", "", names(geneModuleMembership))

for (mod in seq_along(modNames)) {
  geneInfo[[paste0("MM.", modNames[mod])]] <- geneModuleMembership[, mod]
  geneInfo[[paste0("p.MM.", modNames[mod])]] <- MMPvalue[, mod]
}

# # Remove unassigned genes
# geneInfo <- geneInfo[geneInfo$module != "ME0", ]

# Extract MM and P value corresponding to each gene's own module
geneInfo$kME <- as.matrix(geneModuleMembership)[cbind(
  match(geneInfo$gene_id, rownames(geneModuleMembership)),
  match(geneInfo$module, colnames(geneModuleMembership))
)]

geneInfo$p.kME <- as.matrix(MMPvalue)[cbind(
  match(geneInfo$gene_id, rownames(MMPvalue)),
  match(geneInfo$module, colnames(MMPvalue))
)]

# Order by module and decreasing kME
geneInfo <- geneInfo[order(as.numeric(sub("ME", "", geneInfo$module)), -geneInfo$kME), ]

# Rank genes within each module
geneInfo <- geneInfo %>%
  group_by(module) %>%
  mutate(rank = row_number()) %>%
  ungroup()

#write.csv(geneInfo, "WGCNA_geneInfo.csv", row.names = FALSE)

write.csv(geneInfo, "WGCNA_geneInfo.zoox.full.csv", row.names = FALSE)

#### hub genes ####
# Top 200 hub genes per module
hub_df <- geneInfo %>%
  filter(!is.na(p.kME), p.kME < 0.05, kME > 0) %>%
  group_by(module) %>%
  slice_max(order_by = kME, n = 200, with_ties = FALSE) %>%
  ungroup()

# Sort by module and kME
hub_df <- hub_df[order(as.numeric(sub("ME", "", hub_df$module)), -hub_df$kME), ]

write.csv(hub_df, "WGCNA_top200_hub_genes.csv", row.names = FALSE)

## hub 

# Top 200 hub genes per module
hub_df <- geneInfo %>%
  filter(!is.na(p.kME), p.kME < 0.05, kME > 0) %>%
  group_by(module) %>%
  slice_max(order_by = kME, n = 200, with_ties = FALSE) %>%
  ungroup()

# Sort by module and kME
hub_df <- hub_df[order(as.numeric(sub("ME", "", hub_df$module)), -hub_df$kME), ]

write.csv(hub_df, "WGCNA_top200_hub_genes.zoox.csv", row.names = FALSE)

save.image("WGCNA.zoox.Rdata")
#### GAM with cyclic splines ####

#### export module eigengenes ####

MEs_export <- as.data.frame(bwnet$MEs)

MEs_export <- data.frame(
  id = rownames(MEs_export),
  MEs_export
)

write.csv(
  MEs_export,
  "WGCNA_module_eigengenes.csv",
  row.names = FALSE
)