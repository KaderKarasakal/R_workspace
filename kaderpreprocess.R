library(Seurat)
library(Matrix)
library(SeuratObject)
library(dplyr)
library(patchwork)
library(ggplot2)
library(scDblFinder)
library(scuttle)
library(readr)
library(SeuratWrappers)
library(monocle3)
library(harmony)
library(clusterProfiler)
library(org.Hs.eg.db)
library(slingshot)


data_dir <- "C:\\Users\\deniz\\Desktop\\GSE138266_RAW"  

matrix_files <- list.files(data_dir, pattern = "_matrix.mtx.gz$", full.names = TRUE)
features_files <- list.files(data_dir, pattern = "_genes.tsv.gz$", full.names = TRUE)
barcodes_files <- list.files(data_dir, pattern = "_barcodes.tsv.gz$", full.names = TRUE)

matrix_files <- sort(matrix_files)
features_files <- sort(features_files)
barcodes_files <- sort(barcodes_files)

seurat_list <- list()

for (i in seq_along(matrix_files)) {
  sample_name <- gsub("_.*", "", basename(matrix_files[i]))
  
  counts <- readMM(matrix_files[i])
  features <- read.delim(features_files[i], header = FALSE)
  barcodes <- read.delim(barcodes_files[i], header = FALSE)
  
  features$V2 <- gsub("_", "-", features$V2)
  
  
  if (!is.na(nrow(counts)) && !is.na(length(features$V2)) && nrow(counts) != length(features$V2)) {
    features <- features[1:nrow(counts), ]
  }
  
  if (!is.na(ncol(counts)) && !is.na(length(barcodes$V1)) && ncol(counts) != length(barcodes$V1)) {
    barcodes <- barcodes[1:ncol(counts), ]
  }
  
  
  if (anyDuplicated(features$V2)) {
    features$V2 <- make.unique(features$V2)
  }
  
  rownames(counts) <- features$V2
  colnames(counts) <- barcodes$V1
  
  merged_seurat_obj <- CreateSeuratObject(
    counts = counts,
    project = sample_name,
    min.cells = 3,
    min.features = 200
  )
  
  seurat_list[[sample_name]] <- merged_seurat_obj
}

merged_seurat_obj <- Reduce(function(x, y) merge(x, y), seurat_list)

saveRDS(merged_seurat_obj, file = "merged_seurat_obj.rds")

print(merged_seurat_obj)



min_cells <- 15       # Minimum number of cells
min_features <- 200   # Minimum number of features

merged_seurat_obj <- subset(merged_seurat_obj, subset = nFeature_RNA > min_features & nCount_RNA > min_cells)
merged_seurat_obj[["percent.mt"]] <- PercentageFeatureSet(merged_seurat_obj, pattern = "^MT-")
merged_seurat_obj <- subset(merged_seurat_obj, subset = percent.mt < 15)
merged_seurat_obj <- NormalizeData(merged_seurat_obj)

merged_seurat_obj <- FindVariableFeatures(merged_seurat_obj, selection.method = "vst", nfeatures = 2500)

merged_seurat_obj <- ScaleData(object = merged_seurat_obj, features = VariableFeatures(merged_seurat_obj), verbose = TRUE)

top20 <- head(VariableFeatures(merged_seurat_obj), 20)

plot1 <- VariableFeaturePlot(merged_seurat_obj) +
  theme(legend.position="top20")
plot2 <- LabelPoints(plot = plot1, points = top20, repel = TRUE) +
  theme(legend.position="none")
plot1 + plot2

merged_seurat_obj <- RunPCA(merged_seurat_obj, features = VariableFeatures(object = merged_seurat_obj), verbose = TRUE)
merged_seurat_obj <- RunHarmony(object = merged_seurat_obj, group.by.vars = "orig.ident")
DimPlot(merged_seurat_obj, reduction = "pca", label=TRUE)

ElbowPlot(merged_seurat_obj,ndims=30)

merged_seurat_obj <- FindNeighbors(merged_seurat_obj, dims = 1:15)
merged_seurat_obj <- FindClusters(merged_seurat_obj, resolution = 0.5)

merged_seurat_obj <- RunUMAP(merged_seurat_obj, dims = 1:15)

merged_seurat_obj <- JoinLayers(merged_seurat_obj)

cluster_markers <- FindAllMarkers(merged_seurat_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

write.csv(cluster_markers, "cluster_markers_csv", row.names = FALSE)

umap<- DimPlot(merged_seurat_obj, reduction = "umap", label=TRUE, pt.size = 0.1)

save.image("D:/deniz/kader/kader.RData")
