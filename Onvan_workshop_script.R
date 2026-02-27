# package install
install.packages("dplyr")
install.packages("tidyverse")
install.packages("devtools")
install.packages("Seurat", version = "5.1.0")
install.packages(c("fields","KernSmooth","ROCR"))
# pkgbuild::has_build_tools(debug = TRUE) # if error
install.packages("parallelly", type = "source")
install.packages("devtools")
devtools::install_version("Matrix", version = "1.6-4", repos = "http://cran.us.r-project.org", type = "source")
install.packages("remotes")
options(timeout = 600)
remotes::install_github('chris-mcginnis-ucsf/DoubletFinder', force = TRUE)
install.packages("BiocManager")
BiocManager::install("scDblFinder", force = T)
install.packages("https://mghp.osn.xsede.org/bir190004-bucket01/archive.bioconductor.org%2Fpackages%2F3.17%2Fbioc%2Fsrc%2Fcontrib%2FscDblFinder_1.14.0.tar.gz", repos = NULL, type = "source")
install.packages("ggplot2")
install.packages("https://mghp.osn.xsede.org/bir190004-bucket01/archive.bioconductor.org%2Fpackages%2F3.18%2Fbioc%2Fsrc%2Fcontrib%2FbiomaRt_2.58.2.tar.gz", repos = NULL, type = "source")
install.packages("https://mghp.osn.xsede.org/bir190004-bucket01/archive.bioconductor.org%2Fpackages%2F3.17%2Fbioc%2Fsrc%2Fcontrib%2FKEGGREST_1.40.1.tar.gz", repos = NULL, type = "source")
install.packages("https://mghp.osn.xsede.org/bir190004-bucket01/archive.bioconductor.org%2Fpackages%2F3.17%2Fbioc%2Fsrc%2Fcontrib%2FAnnotationDbi_1.62.2.tar.gz", repos = NULL, type = "source")
remotes::install_github("YuLab-SMU/createKEGGdb", force = T)
install.packages("https://mghp.osn.xsede.org/bir190004-bucket01/archive.bioconductor.org%2Fpackages%2F3.17%2Fbioc%2Fsrc%2Fcontrib%2FclusterProfiler_4.8.3.tar.gz", repos = NULL, type = "source")
install.packages("https://cran.r-project.org/src/contrib/Archive/RSQLite/RSQLite_2.3.9.tar.gz", repos = NULL, type = "source")
BiocManager::install("org.Hs.eg.db", force = T, type = "source")
remotes::install_github('satijalab/seurat-wrappers')

# load package ####
library(Seurat)
library(DoubletFinder)
library(scDblFinder)
library(tidyverse)
library(dplyr)
library(ggplot2)
library(SeuratWrappers)

setwd('download PATH')
set.seed(1234)

# DMSO pre-processing ####
DMSO <-  Read10X(data.dir = "DMSO")
DMSO <- CreateSeuratObject(counts = DMSO, project = 'DMSO', min.cells = 3, min.features = 200)
DMSO[["percent.mt"]] <- PercentageFeatureSet(DMSO, pattern = "^MT-")
VlnPlot(DMSO, features = c("nCount_RNA", "nFeature_RNA", "percent.mt"), ncol = 3)
summary(DMSO$nFeature_RNA)
DMSO <- subset(DMSO, subset = nFeature_RNA > 200 & nFeature_RNA < 7000 & percent.mt < 5) #  cell count = 15276 > 13693
DMSO <- NormalizeData(DMSO)
DMSO <- FindVariableFeatures(DMSO, selection.method = "vst", nfeatures = 6500)
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes
DMSO <- CellCycleScoring(DMSO, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
DMSO <- ScaleData(DMSO, features = rownames(DMSO))
DMSO <- RunPCA(DMSO, features = VariableFeatures(DMSO))
ElbowPlot(DMSO, ndims = 50)
DMSO <- FindNeighbors(DMSO, dims = 1:10)
DMSO <- FindClusters(DMSO, resolution = 0.5)
DMSO <- RunUMAP(DMSO, dims = 1:10)

# rm(DMSO)
# load(file = 'DMSO.R')

# doublet filtering - DoubletFinder
set.seed(1234)
sweep.DMSO <- paramSweep(DMSO, PCs = 1:15, sct = F)
sweep.DMSO <- summarizeSweep(sweep.DMSO, GT = F)
bcmvn_DMSO <- find.pK(sweep.DMSO)
ggplot(bcmvn_DMSO, aes(pK, BCmetric, group = 1)) + geom_point() + geom_line()
homotypic.prop <- modelHomotypic(DMSO@meta.data$seurat_clusters)
nEXP_poi <- round(0.073*nrow(DMSO@meta.data))
nEXP_poi.adj <- round(nEXP_poi*(1-homotypic.prop))
pK_DMSO <- as.numeric(as.character(bcmvn_DMSO$pK[which.max(bcmvn_DMSO$BCmetric)]))
DMSO <- doubletFinder(DMSO, PCs = 1:15, pN = 0.25, pK= pK_DMSO, nExp = nEXP_poi, reuse.pANN = NULL, sct = F)
DMSO@meta.data <- DMSO@meta.data %>% rename_with(~"DoubletFinder", matches("^DF"))
table(DMSO$DoubletFinder)
DimPlot(DMSO, reduction = 'umap', group.by = "DoubletFinder") + ggtitle(paste0('DoubletFinder DMSO Singlet: ',table(DMSO$DoubletFinder)[2],' Doublet: ',table(DMSO$DoubletFinder)[1]))
# doublet filtering - scDblfinder
set.seed(1234)
scdbl_DMSO <- scDblFinder(GetAssayData(DMSO, slot = 'counts'), clusters = Idents(DMSO))
DMSO@meta.data$scDblFinder <- scdbl_DMSO$scDblFinder.class
table(DMSO$scDblFinder)
DimPlot(DMSO, group.by = 'scDblFinder', cols = c('darkslategray3','salmon2')) + ggtitle(paste0('scDblFinder DMSO Singlet: ',table(DMSO$scDblFinder)[1],' Doublet: ',table(DMSO$scDblFinder)[2]))
Doublet_DMSO <- which(grepl("Doublet", DMSO$DoubletFinder) & grepl("doublet", DMSO$scDblFinder))
DMSO@meta.data$Doublet <- 'Singlet'
DMSO@meta.data[Doublet_DMSO,'Doublet'] <- 'Doublet'
table(DMSO$Doublet)
DimPlot(DMSO, group.by = 'Doublet', cols = c('salmon2','darkslategray3')) + ggtitle(paste0('overlap DMSO Singlet: ',table(DMSO$Doublet)[2],' Doublet: ',table(DMSO$Doublet)[1]))
rm(Doublet_DMSO, sweep.DMSO, homotypic.prop, nEXP_poi, nEXP_poi.adj, pK_DMSO, bcmvn_DMSO, scdbl_DMSO)

# Same pre-processing about Onvantertib-treated data

# data merge ####
# merge <- merge(DMSO, Onvan,  add.cell.ids = c("D", "O"), project = "sw1271", merge.data = TRUE)
# merge <- subset(merge, Doublet %in% 'Singlet')
merge <- readRDS(file = 'merge.rds')
# rm(DMSO, Onvan)
merge <- NormalizeData(merge)
merge <- FindVariableFeatures(merge, selection.method = "vst", nfeatures = 6500)
merge <- ScaleData(merge, features = rownames(merge))
merge <- RunPCA(merge, features = VariableFeatures(merge))
merge <- FindNeighbors(merge, dims = 1:10) 
merge <- FindClusters(merge, resolution = 0.4)
merge <- RunUMAP(merge, dims = 1:10)
DimPlot(merge, group.by = 'Phase', label = T, label.size = 4) + ggtitle('')
FeaturePlot(merge, 'PLK1', label = T, label.size = 4)
FeaturePlot(merge, 'PLK1', label = T, label.size = 4, split.by = 'orig.ident')

# DEG
clu7 <- FindMarkers(merge, ident.1 = 7, ident.2 = 6)
clu8 <- FindMarkers(merge, ident.1 = 8, ident.2 = 6)

# DEG_KEGG_GO ####
library(biomaRt)
library(KEGGREST)
library(AnnotationDbi)
library(createKEGGdb)
library(RSQLite)
library(clusterProfiler)
library(org.Hs.eg.db)

load(file = 'G2M7.R')

G2M7$gene <- rownames(G2M7)
G2M7_up <- subset(G2M7, avg_log2FC > 1)
G2M7_down <- subset(G2M7, avg_log2FC < -1)

ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
# ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
clu <- G2M7_down ##
mapping <- getBM(filters = "hgnc_symbol", attributes = c("hgnc_symbol", "ensembl_gene_id"), values = clu$gene, mart = ensembl)
geneList <- clu$gene
ensembl_ids <- mapping$ensembl_gene_id[match(geneList, mapping$hgnc_symbol)]
geneList[!is.na(ensembl_ids)] <- ensembl_ids[!is.na(ensembl_ids)]
clu$gene_ensembl <- geneList
sum(is.na(geneList))
rm(ensembl_ids, mapping, clu)
enGO <- enrichGO(geneList , OrgDb = org.Hs.eg.db, keyType = 'ENSEMBL', ont  = "BP", pAdjustMethod = "BH",pvalueCutoff  = 0.05,
                 qvalueCutoff  = 0.05)
enGO@result <- subset(enGO@result, qvalue < 0.05 & pvalue < 0.05)
dotplot(enGO,label_format = 80, showCategory=10)
# View(enGO@result)

# rm(list = ls())
# gc()

# Tissue ####
# load(file = 'Tissue.R')
# VlnPlot(tissue, features = c("nCount_RNA", "nFeature_RNA", "percent.mt"), ncol = 3)
# tissue <- subset(tissue, subset = nFeature_RNA > 1000 & nFeature_RNA < 8000 & percent.mt < 5)
# VlnPlot(tissue, features = c("nCount_RNA", "nFeature_RNA", "percent.mt"), ncol = 3)
# tissue <- NormalizeData(tissue)
# tissue <- FindVariableFeatures(tissue, selection.method = "vst", nfeatures = 2000)
# tissue <- ScaleData(tissue, features = rownames(tissue))
# tissue <- RunPCA(tissue, features = VariableFeatures(tissue))
# ElbowPlot(tissue, ndims = 50)
# tissue <- FindNeighbors(tissue, dims = 1:10)
# tissue <- FindClusters(tissue, resolution = 0.5)
# tissue <- RunUMAP(tissue, dims = 1:10)
# DimPlot(tissue, label = T)
#  FeaturePlot(tissue, features = c('PTPRC','CD3E','CD4','CD8A',"CD79A",'LYZ', 'CD1C','MS4A2','EPCAM','ACTA2','COL1A1','PECAM1'), label = T)
# table(tissue$seurat_clusters)
# dim(tissue)

# mye <- subset(tissue, seurat_clusters %in% c('2','6','7','11'))



