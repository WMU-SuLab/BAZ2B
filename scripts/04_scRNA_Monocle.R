library(Seurat)
library(monocle3)
library(ggplot2)

# 1. Select nine retinal cell types from the annotated PCW Seurat object.
set.seed(1234)
out_dir <- "result/PCW/Monocle3"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out <- function(name) file.path(out_dir, name)
obj <- readRDS("pcw.rds")

# 2. Build the Monocle3 obj.
cds <- as.cell_data_set(obj)

# 3. Normalize counts and retain 50 principal components.
cds <- preprocess_cds(cds, method = "PCA", num_dim = 50, norm_method = "log")
variance <- plot_pc_variance_explained(cds) + theme_bw() + labs(title = "PCA variance explained")
ggsave(out("PCA_variance.pdf"), variance, width = 6, height = 4)

# 4. Use the same Seurat coordinates for clustering, graph learning and plotting.
umap <- Embeddings(obj, reduction = "umap")[colnames(cds), 1:2, drop = FALSE]
stopifnot(identical(rownames(umap), colnames(cds)), all(is.finite(umap)))
SingleCellExperiment::reducedDim(cds, "UMAP") <- umap
cds <- cluster_cells(cds, reduction_method = "UMAP", resolution = 1e-3)
cds <- learn_graph(cds, use_partition = FALSE, close_loop = FALSE,
                   learn_graph_control = list(minimal_branch_len = 10))
root_node <- get_earliest_principal_node(mycds1, target_cell_type = "RPCs")
cds2 <- order_cells(cds, root_pr_nodes = root_node)

plot_cells(
  cds,
  color_cells_by = "celltype",
  label_cell_groups = TRUE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  cell_size = 1,
  trajectory_graph_segment_size = 1.5
) + theme_bw()

ggsave("figure/trajectory.pdf", width = 5, height = 4)

