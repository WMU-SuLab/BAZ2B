library(Seurat)
library(harmony)
library(ggplot2)

# 1. Set paths relative to the project root.
data_dir <- "scRNA_MusRetina4w"
out_dir <- "result/mus/W4"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Read each 10x matrix and plot QC metrics before filtering.
read_sample <- function(folder, sample_id, max_features) {
  path <- file.path(data_dir, folder, "step3", "filtered_feature_bc_matrix")
  obj <- CreateSeuratObject(counts = Read10X(path), project = sample_id,
                            min.cells = 3, min.features = 200)
  obj$percent.mt <- PercentageFeatureSet(obj, pattern = "^mt-")
  qc <- VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                layer = "counts", pt.size = 0, ncol = 3)
  ggsave(file.path(out_dir, paste0(sample_id, "_QC.pdf")), plot = qc, width = 10, height = 4)

  # Keep cells with >400 detected genes and <10% mitochondrial counts.
  subset(obj, subset = nFeature_RNA > 400 & nFeature_RNA < max_features & percent.mt < 10)
}

# Use sample-specific upper limits for the number of detected genes.
W4_KO <- read_sample("six", "W4_KO", 5500)
W4_con <- read_sample("flox", "W4_con", 6000)

# 3. Merge samples and prefix cell barcodes with sample IDs.
NR <- merge(W4_KO, y = W4_con, add.cell.ids = c("W4_KO", "W4_con"), project = "NR")

# 4. Normalize counts with SCTransform and run PCA on variable genes.
NR <- SCTransform(NR, assay = "RNA")
NR <- RunPCA(NR, assay = "SCT")

# 5. Correct sample effects with Harmony. With one sample per condition,
# correction may also reduce genuine differences between conditions.
NR <- RunHarmony(NR, group.by.vars = "orig.ident", project.dim = FALSE)

# 6. Use the first 30 Harmony dimensions for clustering and UMAP.
dims_use <- 1:30
NR <- FindNeighbors(NR, reduction = "harmony", dims = dims_use)
NR <- FindClusters(NR, resolution = 0.8, cluster.name = "clusters_harmony")
NR <- RunUMAP(NR, reduction = "harmony", dims = dims_use, reduction.name = "umap.harmony",
              min.dist = 0.3, n.neighbors = 30, spread = 1)


# 7. Compare sample distribution and cluster assignments on the same UMAP.
plot_umap <- function(group, title, label = FALSE) {
  DimPlot(NR, reduction = "umap.harmony", group.by = group, label = label,
          repel = label, pt.size = 0.5) +
    labs(title = title, x = "UMAP 1", y = "UMAP 2", color = title)
}

p_sample <- plot_umap("orig.ident", "Sample")
p_cluster <- plot_umap("clusters_harmony", "Cluster", label = TRUE)
ggsave(file.path(out_dir, "UMAP_sample.pdf"), plot = p_sample, width = 7, height = 6)
ggsave(file.path(out_dir, "UMAP_cluster.pdf"), plot = p_cluster, width = 9, height = 7)

# 8. Save the clustered object for downstream annotation.
saveRDS(NR, file.path(out_dir, "NR_SCT_4W_clustered.rds"))
