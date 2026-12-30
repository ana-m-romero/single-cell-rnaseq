#--------------------------------------------------------#
#               Project 1 scRNA-Seq                      #
#       Beatriz Parada and Ana María Romero              #
#               November 23rd, 2025                      #
#---------------------------------------------------------
#           Universität des Saarlandes                   #    
#              Saarbrücken, Germany                      #
#--------------------------------------------------------#

##########################################################
#                       WEEK 1                           #
##########################################################

#-------------Load packages for the analysis--------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(spatstat.explore)
  library(spatstat.model)
  library(Seurat)
  library(patchwork)
  library(DoubletFinder)
  library(SingleR)
  library(enrichR)
  library(SingleCellExperiment)
  library(SeuratWrappers)
  library(tidyverse)
})

#--------------Identify data directory---------------------------------
data_dir <- "C:/Users/anamr/OneDrive/Documentos/single-cell/data"
doublet_folder <- file.path("C:/Users/anamr/OneDrive/Documentos/single-cell/", 'Doublet_detection') # subfolder for Doublet detection results

#Read data
mat_556 <- readRDS(file.path(data_dir, "GSM4557329_GSM4557329_556_cell.counts.matrices.rds"))
mat_557 <- readRDS(file.path(data_dir, "GSM4557330_GSM4557330_557_cell.counts.matrices.rds"))
mat_558 <- readRDS(file.path(data_dir, "GSM4557331_GSM4557331_558_cell.counts.matrices.rds"))
mat_HIP<- readRDS(file.path(data_dir, "GSM4557337_GSM4557337_HIP043_cell.counts.matrices.rds"))

#Identify object type and dimensions
mat_556
class(mat_556) #the file type
dim(mat_556) #the file dimensions

mat_557
class(mat_557) 
dim(mat_557)

mat_558
class(mat_558) 
dim(mat_558)

mat_HIP
class(mat_HIP) 
dim(mat_HIP)

#Files are lists of 3 matrices, one of which is only of exons
#Select only exons counts
count_556 <- mat_556$exon
count_557 <- mat_557$exon
count_558 <- mat_558$exon
count_HIP <- mat_HIP$exon

#Create Seurat object
obj_556 <- CreateSeuratObject(counts = count_556, project = "covid556")
obj_557 <- CreateSeuratObject(counts = count_557, project = "covid557")
obj_558 <- CreateSeuratObject(counts = count_558, project = "covid558")
obj_HIP <- CreateSeuratObject(counts = count_HIP, project = "HIP043")

#Check dimensions and Seurat objects
dim(count_556)
obj_556

dim(count_557)
obj_557

dim(count_558)
obj_558

dim(count_HIP)
obj_HIP

#Label samples with metadata
#Add samples column 
obj_556$Sample <- "covid_556"
obj_557$Sample <- "covid_557"
obj_558$Sample <- "covid_558"
obj_HIP$Sample <- "HIP043"

#Add donors column
obj_556$Donor <- "C2"
obj_557$Donor <- "C3"
obj_558$Donor <- "C4"
obj_HIP$Donor <- "H4"

#Add replicates column
obj_556$Replicate <- "T1"
obj_557$Replicate <- "T1"
obj_558$Replicate <- "T1"
obj_HIP$Replicate <- "T1"

#Add sex column
obj_556$Sex <- "F"
obj_557$Sex <- "M"
obj_558$Sex <- "M"
obj_HIP$Sex <- "F"

#Save RDS files
saveRDS(obj_556, "obj_556_part1.rds")
saveRDS(obj_557, "obj_557_part1.rds")
saveRDS(obj_558, "obj_558_part1.rds")
saveRDS(obj_HIP, "obj_HIP_part1.rds")

################################################
#                  WEEK 2                      #
################################################

#Read saved RDS files
obj_556 <- readRDS("obj_556_part1.rds")
obj_557 <- readRDS("obj_557_part1.rds")
obj_558 <- readRDS("obj_558_part1.rds")
obj_HIP <- readRDS("obj_HIP_part1.rds")

#Create object list to apply QC
sample_list <- list(
  c_556 = obj_556,
  c_557 = obj_557,
  c_558 = obj_558,
  HIP = obj_HIP
)

#Check metadata in Seurat objects
for (sample in sample_list){
  print(ncol(sample))
  print(nrow(sample))
  print(head(sample@meta.data))
}

#------------------Add mitochondrial percentage to each object--------------
for (s_name in names(sample_list)) {
  sample <- sample_list[[s_name]] #Select Seurat Object
  
  sample[["percent.mt"]] <- PercentageFeatureSet(sample,pattern = "^MT-") #The [[ operator adds percentage mt metadata column
  
  sample_list[[s_name]] <- sample #Adds metadata to Seurat Object
  assign(paste0("obj_", sub("^c_", "", s_name)), sample)
}

#----------------Visualize QC metrics as violin plot--------------------------

#n Features --> Unique genes per cell with at least one UMI
#n Count --> UMIs per cell (sum of counts of genes)
#percent.mt --> UMIs from MT genes per cell
for (s_name in names(sample_list)) {
  
  sample <- sample_list[[s_name]]
  
  print(VlnPlot(sample, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
        ncol = 3) + ggtitle(paste("Violin plots for", s_name)))
}

#Check percentage of cells lost to established cut-offs
mean(obj_556$nFeature_RNA > 2500)
mean(obj_557$nFeature_RNA > 4000)
mean(obj_558$nFeature_RNA > 3000)
mean(obj_HIP$nFeature_RNA > 2500)

mean(obj_556$nFeature_RNA <200)
mean(obj_557$nFeature_RNA <200)
mean(obj_558$nFeature_RNA <200)
mean(obj_HIP$nFeature_RNA <200)

#---------------Scatter plots to check on parameters--------
for (s_name in names(sample_list)) {
  sample <- sample_list[[s_name]]
  
  #nCount_RNA vs nFeature_RNA plot
  print(FeatureScatter(sample, feature1 ="nCount_RNA", feature2 ="nFeature_RNA") + 
          ggtitle(paste("Scatterplot:", s_name, "- nCount vs nFeature")))
  
  #percent.mt vs nFeature_RNA plot
  print(FeatureScatter(sample, feature1 = "percent.mt", feature2 = "nFeature_RNA") +
          ggtitle(paste("Scatterplot:", s_name, "- percent.mt vs nFeature")))
}

#-----------------FILTERING----------------------------------
obj_556 <- subset(obj_556, subset = nFeature_RNA > 200 &
                  nFeature_RNA<2500 & percent.mt < 15)

obj_557 <- subset(obj_557, subset = nFeature_RNA > 200 &
                    nFeature_RNA<4000 & percent.mt < 15)

obj_558 <- subset(obj_558, subset = nFeature_RNA > 200 &
                    nFeature_RNA<3000 & percent.mt < 15)

obj_HIP <- subset(obj_HIP, subset = nFeature_RNA > 200 &
                    nFeature_RNA<2500 & percent.mt < 15)

#Number of genes and cells
for (s_name in names(sample_list)){
  sample <- sample_list[[s_name]]
  message(paste0(s_name, " has ", ncol(sample), " cells and ",
          nrow(sample), " genes"))
}

#----------------Normalization and feature selection-------------------------------
for (s_name in names(sample_list)) {
  
  sample <- sample_list[[s_name]]
  
  #Normalize data
  sample <- NormalizeData(sample, normalization.method = "LogNormalize", scale.factor = 10000)
  
  #Find variable features
  sample <- FindVariableFeatures(sample, selection.method = "vst", nfeatures = 2000)
  
  #Save in sample_list
  sample_list[[s_name]] <- sample
  
  #Save in objects
  assign(paste0("obj_", sub("^c_", "", s_name)), sample)
  
  cat("Done:", paste0("obj_", sub("^c_", "", s_name)), "\n")
}

#------------Plotting of variable features---------

for (s_name in names(sample_list)) {
  sample <- sample_list[[s_name]]
  
  # Identify the 10 most highly variable genes
  top10 <- head(VariableFeatures(sample), 10)

  # plot variable features with and without labels
  plot1 <- VariableFeaturePlot(sample)
  plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE, xnudge = 0, ynudge = 0)
  print(plot1 + plot2+ ggtitle(paste("Top 10 variable features:", s_name)))
}

#-----------Scale the data-----------------------------
for (s_name in names(sample_list)) {
  
  sample <- sample_list[[s_name]]
  
  # Scale the data
  #nCount_RNA and percent.mt effects are reversed so they are not influencing in PCA
  sample <- ScaleData(sample, vars.to.regress = c("nCount_RNA", "percent.mt"))
  
  # Save back to list
  sample_list[[s_name]] <- sample
  
  # Save to individual object
  assign(paste0("obj_", sub("^c_", "", s_name)), sample)
  
  cat("Scaled:", s_name, "\n")
}

#-----------------PCA analysis------------------------
for (s_name in names(sample_list)) {
  sample <- sample_list[[s_name]]
  
  #Do PCA analysis for 20 PCs
  sample <- RunPCA(sample, features = VariableFeatures(sample),
            npcs = 20, assay = "RNA",verbose = FALSE)
  
  #Save PCA
  sample_list[[s_name]] <- sample
  
  #Save in seurat objects
  assign(paste0("obj_", sub("^c_", "", s_name)), sample)
  print(ElbowPlot(sample)+ggtitle("Elbow Plot: ", s_name))
}

#----------UMAP per sample as QC analysis---------------
for (s_name in names(sample_list)) {
  sample <- sample_list[[s_name]]
  sample <- FindNeighbors(sample, dims = 1:10)
  
  # Clustering
  sample <- FindClusters(sample, resolution = 0.5)
  
  # UMAP using 10 PCs
  sample <- RunUMAP(sample, dims = 1:10)
  
  #Save in sample
  sample_list[[s_name]] <- sample
  print(DimPlot(sample, reduction = "umap") + ggtitle(paste("UMAP:", s_name)))
}

#--------------------Doublet finder------------------------------
#Official 10X table on multiplet rates
multiplet_rates_10x <- data.frame(
  Multiplet_rate = c(0.004, 0.008, 0.0160, 0.023, 0.031, 0.039, 0.046, 0.054, 0.061, 0.069, 0.076),
  Loaded_cells    = c(800, 1600, 3200, 4800, 6400, 8000, 9600, 11200, 12800, 14400, 16000),
  Recovered_cells = c(500, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000)
)

#Function to identify doublets
get_doublets <- function(sample){
  #Find homotypic neighbors and clustering
  sample <- FindNeighbors(sample, dims = 1:10)
  sample <- FindClusters(sample, resolution = 0.5)
  
  #Generate sweep parameters considering 10PCs as maximum
  sweep_list <- paramSweep(sample, PCs = 1:10, sct = FALSE)
  sweep_stats <- summarizeSweep(sweep_list, GT = FALSE)
  pk_table <- find.pK(sweep_stats)
  
  #Find best pK value per sample
  best.pk <- pk_table %>%
    dplyr::filter(BCmetric == max(BCmetric)) %>%
    dplyr::select(pK)
  best.pK <- as.numeric(as.character(best.pk[[1]]))
  message("Selected pK = ", best.pK)
  
  #Obtain homotypic clusters in data to do correction in case same cell types mix in the data
  homotypic.prop <- modelHomotypic(sample$seurat_clusters)
  
  #Calculate multiplet rate according to recovered cells and table of 10X
  ncells <- nrow(sample@meta.data)
  
  multiplet_rate <- multiplet_rates_10x %>%
    dplyr::filter(Recovered_cells < ncells) %>%
    dplyr::slice(which.max(Recovered_cells)) %>%
    pull(Multiplet_rate)
  
  message("Multiplet rate selected = ", multiplet_rate)
  
  #Calculate expected amount of doublets in data with multiplet rate
  nExp_poi <- round(ncells * multiplet_rate)
  nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))
  
  message("Expected doublets adjusted = ", nExp_poi.adj)
  
  #Find doublets
  sample <- doubletFinder(
    seu=sample,
    PCs = 1:10,
    pK = best.pK,
    nExp = nExp_poi.adj,
  )
  
  #Change the name of doublet finder column so it can be accessed more easily
  colnames(sample@meta.data)[grepl('DF.classification.*', colnames(sample@meta.data))] <- "doublet_finder"
  double_finder_res <- sample@meta.data['doublet_finder']
  
  return(double_finder_res)
}

#Find doublets in samples
for (s_name in names(sample_list)){
  sample <- sample_list[[s_name]]
  
  #Get metadata on doublets from the function
  doubletfinders.meta <- get_doublets(sample)
  
  #Assign metadata of doublets to a new column in the sample
  sample@meta.data$doublet_finder <- doubletfinders.meta$doublet_finder
  
  message("Singlets: ", sum(doubletfinders.meta$doublet_finder == "Singlet")," in ",s_name)
  message("Doublets: ", sum(doubletfinders.meta$doublet_finder == "Doublet")," in ",s_name)
  
  #Save in the seurat object
  sample_list[[s_name]] <- sample
  assign(paste0("obj_", sub("^c_", "", s_name)), sample)
}

#--------------------Remove doublets------------------------------
#Create seurat objects with only the singlets
#New objects are as follows: obj_556_singlet, obj_557_singlet, obj_558_singlet, obj_HIP_singlet
for (s_name in names(sample_list)) {
  
  sample <- sample_list[[s_name]]
  
  #Select only singlets in the seurat objects and create a new seurat object with those
  sample_singlet <- subset(sample, subset = doublet_finder == "Singlet")
  
  #Save as a new object
  assign(paste0("obj_", sub("^c_", "", s_name), "_singlet"), sample_singlet)
  
  message("Singlets version ", s_name)
}


#Create sample list with new objects
sample_list <- list(
  c_556 = obj_556_singlet,
  c_557 = obj_557_singlet,
  c_558 = obj_558_singlet,
  HIP  = obj_HIP_singlet
)

# -------------------Merge no batch correction--------------------------------------
#Merge all samples into one dataset
combined_nobatch <- merge(
  #Takes the first sample as first element
  x = sample_list[[1]],
  #Adds other samples to the first element
  y = sample_list[2:4],
  #Adds sample id to cell name so they won't clash
  add.cell.ids = names(sample_list),
  project = "covid_PBMC"
)

#Normalize the combined dataset
combined_nobatch <- NormalizeData(combined_nobatch)

#Find most variable features in the dataset
combined_nobatch <- FindVariableFeatures(combined_nobatch)

#Scale only most variable genes
combined_nobatch <- ScaleData(combined_nobatch, features = VariableFeatures(combined_nobatch))

#Create PCA and Elbow Plot
combined_nobatch <- RunPCA(combined_nobatch, features = VariableFeatures(combined_nobatch), 
                           npcs = 20, verbose = FALSE)

ElbowPlot(combined_nobatch)

#Do a UMAP with the data considering 11PCs
combined_nobatch <- RunUMAP(combined_nobatch, dims = 1:11,verbose = FALSE)

#--------------Merge using data integration----------
# Normalize and select variable features for each sample
sample_list <- lapply(sample_list, function(sample) {
  sample <- NormalizeData(sample)
  sample <- FindVariableFeatures(sample)
  return (sample)
})

# Find anchors and integrate
anchors <- FindIntegrationAnchors(object.list = sample_list, dims = 1:30)
integrated <- IntegrateData(anchorset = anchors, dims = 1:30)

#Set integrated assay to be used as a default in the next analysis
DefaultAssay(integrated) <- "integrated"

#Scale only most variable genes
integrated <- ScaleData(integrated)

#Do a PCA and ElbowPlot to identify required PCs
integrated <- RunPCA(integrated, npcs=30)
ElbowPlot(integrated)

#Do a UMAP with the data employing only 11PCs
integrated <- RunUMAP(integrated, dims = 1:11)

#Comparison of UMAPs
p1 <- DimPlot(combined_nobatch, reduction = "umap", group.by = "orig.ident") + 
  ggtitle("Before Integration")

p2 <- DimPlot(integrated, reduction = "umap", group.by = "orig.ident") + 
  ggtitle("After Integration")

p1 + p2

#-----------------Clustering-----------------------------
#Find nearest neighbors
integrated <- FindNeighbors(integrated, dims = 1:11)

#Find clusters using Louvain algorithm
integrated <- FindClusters(integrated, resolution = 0.3, 
              algorithm = 1, cluster.name = "louvain")

#Find clusters using Leiden algorithm
integrated <- FindClusters(integrated, resolution = 0.3,
              algorithm = 4, cluster.name = "leiden")

#Comparison of clustering Louvain against Leiden
u1 <- DimPlot(integrated, reduction = "umap", group.by = "louvain")
u2 <- DimPlot(integrated, reduction = "umap", group.by = "leiden")
u1+u2

#Save as new seurat objects
saveRDS(obj_556, "obj_556_part2.rds")
saveRDS(obj_557, "obj_557_part2.rds")
saveRDS(obj_558, "obj_558_part2.rds")
saveRDS(obj_HIP, "obj_HIP_part2.rds")
saveRDS(integrated, "integrated_part2.rds")

#####################################
#              WEEK 3               #
#####################################
#Read saved RDS files
obj_556 <- readRDS("obj_556_part2.rds")
obj_557 <- readRDS("obj_557_part2.rds")
obj_558 <- readRDS("obj_558_part2.rds")
obj_HIP <- readRDS("obj_HIP_part2.rds")
integrated <- readRDS("integrated_part2.rds")

#--------------Cell automatic annotation------------
#Load celldex library
suppressPackageStartupMessages({
  library(SingleR)
  library(celldex)
})

#Change default assay as the real expression is needed for automatic annotation
DefaultAssay(integrated) <- "RNA"

#Group all data layers present in integrated seurat object
data.layers <- Layers(integrated)[grepl("^data", Layers(integrated))]

#Load HuamnPrimaryAtlasCellData to compare with the dataset
hpca <- celldex::HumanPrimaryCellAtlasData()

#Create vector to save annotations
labels_all <- rep(NA, ncol(integrated))
names(labels_all) <- colnames(integrated)

#Function to annotation in each data layer
for(layer in data.layers){
  
  #Extract normalized matrix from layer
  mat <- GetAssayData(integrated, layer = layer)
  
  #Use SingleR in the extracted matrix from layer
  auto.annotated <- SingleR(test = mat, ref = hpca, assay.type.test=1,
    labels = hpca$label.main)
  
  #Save annotations in the vector
  labels_all[colnames(mat)] <- auto.annotated$labels
}

#Add labels to integrated seurat object from the vector
integrated$auto_label <- labels_all

#Show automatic annotation
DimPlot(integrated, reduction = "umap", group.by = "auto_label", 
        label = TRUE) + ggtitle("Automatic Annotation")


#----------------Manual annotation---------------------------------------
integrated <- JoinLayers(integrated)

#Find gene markers in each cluster
Idents(integrated) <- "leiden"
markers <- FindAllMarkers(integrated, only.pos = TRUE)
colnames(markers)

#Obtain top 30 differentially expresed genes in each cluster
top30 <- markers %>% group_by(cluster) %>% top_n(30, wt = avg_log2FC)
View(top30)

#Do list with new names for the clusters in order from cluster 1 to 11
new.cluster.ids <- c(
  "Other_nonidentified_cells",
  "Natural_killer (NK)",
  "CD4_T_cells (CD4)",
  "Plasma",
  "B_Cells (B)",
  "CD14_Monocytes (CD14)",
  "Granulocyte_monocyte_progenitors (GMP)",
  "Plasma",
  "Other_nonidentified_cells_2",
  "Erythrocytes",
  "Proliferating_cells"
)

#Assign names of the cell typs to each cluster in the leiden identity
names(new.cluster.ids) <- levels(integrated$leiden)

integrated <- RenameIdents(integrated, new.cluster.ids)

#Show clusters with the manually annotated types
DimPlot(integrated, reduction = "umap", label = TRUE, pt.size = 0.5) + NoLegend()

#Show the expression of 3 marker genes as a violin plot in the different clusters
VlnPlot(
  integrated,
  features = c("CD3D", "CD14", "HBB"),
  pt.size = 0
)

#Show the expression of 3 marker genes as a UMAP
FeaturePlot(integrated, features = c("CD3D", "CD14", "HBB"))

#Assign each cluster to a cell type group
integrated$manual_label <- Idents(integrated)

#----------------Calculate cell type proportions-------------------------
#Obtain the quantity of cells per cell type per sample
cell_counts <- integrated@meta.data %>%
  group_by(Sample, manual_label) %>%
  summarise(cells = n()) %>%
  ungroup()

#Obtain the sum of all cells per sample and compute proportion with respect to this sum
cell_proportion <- cell_counts %>%
  group_by(Sample) %>%
  mutate(proportion = cells / sum(cells)) %>%
  ungroup()

#Plot the cell type proportions in each sample
library(ggplot2)

ggplot(cell_proportion, aes(x = Sample, y = proportion, fill = manual_label)) +
  geom_bar(stat = "identity", position = "fill") + ylab("Cell-type proportion") +
  xlab("Sample") + ggtitle("Cell-type proportions per sample") + theme_minimal()+ 
  theme(plot.title = element_text(size = 16, face = "bold"),
  axis.text.x = element_text(angle = 45,hjust=1))

#-------------Differential Expression Analysis in cell types----------
library(EnhancedVolcano)

B_vs_T <- FindMarkers(integrated, ident.1 = "B_Cells (B)", ident.2 = "CD4_T_cells (CD4)")

EnhancedVolcano(B_vs_T, lab = rownames(B_vs_T), x = 'avg_log2FC', y = 'p_val_adj',
  title = 'DE of B cells vs T cells')

T_vs_Monocytes <- FindMarkers(integrated, ident.1 = "CD4_T_cells (CD4)",
                ident.2 = "CD14_Monocytes (CD14)")

EnhancedVolcano(T_vs_Monocytes, lab = rownames(T_vs_Monocytes), x = 'avg_log2FC', y = 'p_val_adj',
                title = 'DE of T cells vs Monocytes')

#-----------------Memory formation on cells-------------------------------
integrated$covid_status <- ifelse(integrated$Sample == "HIP043", "Healthy",
                                  "COVID")

Idents(integrated) <- integrated$covid_status

covid_vs_healthy <- FindMarkers(integrated, ident.1 = "Healthy",ident.2 = "COVID")

EnhancedVolcano(covid_vs_healthy, lab = rownames(covid_vs_healthy), x = 'avg_log2FC', y = 'p_val_adj',
                title = 'DE of Healthy vs COVID cells')

#-----------------Differential Expression Analysis on groups-----------------
#Obtain top 5 differentially expressed genes in B vs T cells
top5_B_vs_T <- B_vs_T %>% arrange(p_val_adj) %>% head(5) %>%
  mutate(gene = rownames(.), significance = -log10(p_val_adj + 1e-300))

#Generate table with differential expression on the B and T cells 
table_top5_B_vs_T <- expand.grid(gene = top5_B_vs_T$gene,
                                 celltype = c("B_Cells (B)", "CD4_T_cells (CD4)")) %>%
  left_join(top5_B_vs_T %>% select(gene, avg_log2FC, significance),by = "gene") %>%
  mutate(avg_log2FC_plot = ifelse(celltype == "B_Cells (B)", avg_log2FC, -avg_log2FC)  # invert FC for T cells
  )

#Dotplot of the top 5 differentially expressed genes
ggplot(table_top5_B_vs_T, aes(x = celltype, y = gene, size = significance, color = avg_log2FC_plot)) +
  geom_point() + scale_color_gradient2(low = "grey", mid = "white", high = "red", midpoint = 0) +
  theme_minimal() + ggtitle("Top 5 DE genes: B cells vs T cells") + xlab("Cell type") +
  ylab("Gene")

#Obtain top 5 differentially expressed genes in T vs Monocytes
top5_T_vs_M <- T_vs_Monocytes %>% arrange(p_val_adj) %>% head(5) %>%
  mutate(gene = rownames(.), significance = -log10(p_val_adj + 1e-300))

#Generate table with differential expression on the T vs Monocytes
table_top5_T_vs_M <- expand.grid(gene = top5_T_vs_M$gene,
                                 celltype = c("CD4_T_cells (CD4)", "CD14_Monocytes (CD14)")) %>%
  left_join(top5_T_vs_M %>% select(gene, avg_log2FC, significance),by = "gene")%>%
  mutate(avg_log2FC_plot = ifelse(celltype == "CD4_T_cells (CD4)", avg_log2FC, -avg_log2FC)  # invert FC for T cells
  )

#Dotplot of the top 5 differentially expressed genes
ggplot(table_top5_T_vs_M, aes(x = celltype, y = gene, size = significance,     
                              color = avg_log2FC_plot)) + geom_point() + 
  scale_color_gradient2(low = "grey",mid = "white",high = "red",midpoint = 0) + 
  theme_minimal() + ggtitle("Top 5 DE genes: T cells vs Monocytes") +
  xlab("Cell type") + ylab("Gene")


#-------------Differential Expression Analysis in cell types----------
Idents(integrated) <- integrated$manual_label

#Find differentially expressed genes
T_vs_B <- FindMarkers(integrated, ident.1 = "CD4_T_cells (CD4)", ident.2 = "B_Cells (B)")

#Obtain top 5 differentially expressed genes in B vs T cells
top5_T_vs_B <- T_vs_B %>% arrange(p_val_adj) %>% head(5) 
top5_T_vs_B 


#-----------Pathway analysis---------------------------------
#Do enrich plot using GO terms
DEenrichRPlot(
  integrated,
  ident.1 = "B_Cells (B)",
  ident.2 = "CD4_T_cells (CD4)",
  balanced = TRUE,
  logfc.threshold = 0.25,
  max.genes = 200,
  test.use = "wilcox",
  p.val.cutoff = 0.05,
  enrich.database = "GO_Biological_Process_2021",
  num.pathway = 10,
  return.gene.list = FALSE)
