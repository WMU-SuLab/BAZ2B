library(Seurat)
library(harmony)
library(WGCNA)
library(hdWGCNA)
library(ggplot2)
library(patchwork)
theme_set(theme_cowplot())

# 1. Load the PCW Seurat object and prepare the RNA assay.
enableWGCNAThreads(nThreads = 8)
out_dir <- "result/PCW/hdWGCNA"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out <- function(name) file.path(out_dir, name)
obj <- readRDS("pcw.rds")


# 2. Correct the existing PCA embedding before selecting retinal cell types.
obj <- RunHarmony(obj, group.by.vars = "orig.ident")

# 3. Retain genes detected in at least 5% of the selected cells.
obj <- SetupForWGCNA(obj, gene_select = "fraction", fraction = 0.05, wgcna_name = "NR")

# 4. Build metacells separately within each cell type and sample.
obj <- MetacellsByGroups(
  seurat_obj = obj, group.by = c("celltype", "orig.ident"),
  reduction = "harmony", k = 25, max_shared = 10, ident.group = "celltype"
)
obj <- NormalizeMetacells(obj)

# 5. Pool normalized metacells across cell types for a single signed network.
obj <- SetDatExpr(obj, group_name = types, group.by = "celltype",
                  assay = "RNA", layer = "data")
obj <- TestSoftPowers(obj, networkType = "signed")
p <- wrap_plots(PlotSoftPowers(obj), ncol = 2)


# 6. Detect co-expression modules using the automatically selected soft power.
obj <- ConstructNetwork(
  obj, tom_name = "AllCells_TOM", tom_dir = ("TOM"),
  networkType = "signed", TOMType = "signed", minModuleSize = 30, deepSplit = 2
)

# 7. Adjust module eigengenes for sample effects and calculate gene membership (kME).
obj <- ModuleEigengenes(obj, group.by.vars = "orig.ident")
obj <- ModuleConnectivity(obj, group.by = "celltype", group_name = types)
obj <- ResetModuleNames(obj, new_name = "ALL-M")

# 8. Save the fitted object, gene assignments and cell-level module eigengenes.
saveRDS(obj, ("dat_hd.rds"))
