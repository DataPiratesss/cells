library(Seurat)
library(Matrix)
library(tidyverse)

###-------------Processing scRNA-seq-------------------------###
#loading the data
rna<-read.csv(file = "../data/scRNA_seq.csv", header = TRUE)
rna_MAT <- as.matrix(rna)
rna_MAT <- t(rna_MAT)
#rownames(rna_MAT) <- paste0("RNA_", rownames(rna_MAT))

rm(rna)

# Convert matrix to data frame
df1 <- as.data.frame(rna_MAT)

# Set the first row as row names and remove it from the data
row_names1 <- as.character(df1[1, ])
df1 <- df1[-1, ]
colnames(df1) <- row_names1

rm(row_names1)

rna_MAT = as.matrix(df1)

rm(df1)

#Creating Seurat Object
s.rna = CreateSeuratObject(counts = rna_MAT)
View(s.rna)
s.rna

rm(rna_MAT)

###-------------Processing Proteins---------------------------###
#loading the data
prot<-read.csv(file = "../data/Protein.csv", header = TRUE)
prot_MAT <- as.matrix(prot)
prot_MAT <- t(prot_MAT)
#rownames(prot_MAT) <- paste0("Prot_", rownames(prot_MAT))

rm(prot)

# Convert matrix to data frame
df2 <- as.data.frame(prot_MAT)

# Set the first row as row names and remove it from the data
row_names2 <- as.character(df2[1, ])
df2 <- df2[-1, ]
colnames(df2) <- row_names2

rm(row_names2)

prot_MAT = as.matrix(df2)

rm(df2)

#Creating Seurat Object
s.prot = CreateSeuratObject(counts = prot_MAT)
View(s.prot)
View(s.prot@meta.data)
s.prot

rm(prot_MAT)

###-----Merging all Seurat Object----------###
s.merged1 = merge(s.rna, y = c(s.prot))
View(s.merged1@meta.data)
View(s.merged1)

rm(s.prot)
rm(s.rna)

saveRDS(s.merged1, "MergedSeurat.RDS")

s.merged1 = readRDS("MergedSeurat.RDS")


###--Normalizing-###
s.merged1 = NormalizeData(s.merged1, normalization.method = "LogNormalize", scale.factor = 10000)

###--Finding Highly Variable Features--###
#s.merged1 = FindVariableFeatures(s.merged1, selection.method = "vst", nfeatures = 2000)
#s.merged1
#We can see that there are only 25 highly variable features

all_features <- rownames(s.merged1)  # Get all features (genes)
VariableFeatures(s.merged1) <- all_features

rm(all_features)

###--Data Scaling--###
s.merged1 = ScaleData(s.merged1)

all.features = rownames(s.merged1)
s.merged1 = ScaleData(s.merged1, features = all.features)

rm(all.features)

###--Dimension Reduction--###
s.merged1 = RunPCA(s.merged1, npcs = 50)
ElbowPlot(s.merged1, ndims = 50, reduction = "pca")
#We can use first 5 to reduce dimensionality, but we will go with 10 as it is required!

###--Clustering--###
s.merged1 = FindNeighbors(s.merged1, dims = 1:24)
s.merged1 = FindClusters(s.merged1, resolution = 0.07) #Resolution is set so we have 8 clusters!

###--Creating UMAP---##
s.merged1 = RunUMAP(s.merged1, dims = 1:24)
DimPlot(s.merged1, reduction = "umap", label = TRUE, repel = TRUE)
View(s.merged1)

###--Getting Cell Cluster Info--###
clusters = s.merged1@meta.data$seurat_clusters
cell_names = rownames(s.merged1@meta.data)

output = data.frame('Index' = cell_names, 'Expected' = as.integer(clusters))
write.csv(output, 'Seurat_clusters.csv', row.names = FALSE, quote = FALSE)
View(s.merged1)
