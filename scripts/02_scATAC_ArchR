library(Seurat)
library(ArchR)
library(ggplot2)
library(BSgenome.Mmusculus.UCSC.mm10)

# 1. Run from the project root. Keep new Arrow files separate from previous runs.
addArchRThreads(threads = 16)
addArchRGenome("mm10")
data_dir <- "result/mus/W4/files"
files <- c(BAZ = "BAZ/outs/fragments.tsv.gz", C57 = "C57/outs/fragments.tsv.gz")
files[] <- normalizePath(file.path(data_dir, files), mustWork = TRUE)
out_dir <- file.path(data_dir, "ArchR_full")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Filter cells and build tile and gene score matrices.
min_tss <- 4
min_frags <- 1000
# Write Arrow files inside the output directory and restore the working directory.
make_arrows <- function() {
  previous <- setwd(out_dir)
  on.exit(setwd(previous))
  paths <- createArrowFiles(
    inputFiles = files, sampleNames = names(files),
    outputNames = names(files),
    minTSS = min_tss, minFrags = min_frags,
    addTileMat = TRUE, addGeneScoreMat = TRUE
  )
  paths[] <- normalizePath(paths, mustWork = TRUE)
  paths
}
arrows <- make_arrows()

# 3. Score potential doublets before creating the project.
addDoubletScores(input = arrows, k = 10, knnMethod = "UMAP", LSIMethod = 1)
proj <- ArchRProject(ArrowFiles = arrows, outputDirectory = file.path(out_dir, "Project"),
                     copyArrows = TRUE)

# 4. Inspect cells retained by the initial filters before removing doublets.
qc <- getCellColData(proj, select = c("log10(nFrags)", "TSSEnrichment"))
p_qc <- ggPoint(
  x = qc[, 1], y = qc[, 2], colorDensity = TRUE, continuousSet = "sambaNight",
  xlabel = "Log10 unique fragments", ylabel = "TSS enrichment"
) +
  geom_vline(xintercept = log10(min_frags), linetype = "dashed") +
  geom_hline(yintercept = min_tss, linetype = "dashed")

plotPDF(p_qc, plotFragmentSizes(ArchRProj = proj), plotTSSEnrichment(ArchRProj = proj),
        name = "QC.pdf", ArchRProj = proj, addDOC = FALSE, width = 6, height = 5)
proj <- filterDoublets(proj)

# 5. Learn accessibility patterns from genomic tiles using iterative LSI.
proj <- addIterativeLSI(
  ArchRProj = proj, useMatrix = "TileMatrix", name = "IterativeLSI",
  iterations = 2, varFeatures = 25000, dimsToUse = 1:30,
  clusterParams = list(resolution = 0.2, sampleCells = 10000, n.start = 10)
)

# 6. Correct sample effects and cluster cells in Harmony space.
# If sample and condition coincide, correction may reduce biological differences.
proj <- addHarmony(ArchRProj = proj, reducedDims = "IterativeLSI", name = "Harmony",
                   groupBy = "Sample", theta = 2)
proj <- addClusters(input = proj, reducedDims = "Harmony", method = "Seurat",
                    name = "Clusters", resolution = 1)

# 7. Display sample and cluster labels on the same UMAP coordinates.
set.seed(1234)
proj <- addUMAP(ArchRProj = proj, reducedDims = "Harmony", name = "UMAP_Harmony",
                nNeighbors = 30, minDist = 1, metric = "cosine")

for (field in c("Sample", "Clusters")) {
  p <- plotEmbedding(ArchRProj = proj, colorBy = "cellColData", name = field,
                     embedding = "UMAP_Harmony")
  plotPDF(p, name = paste0("UMAP_", field, ".pdf"), ArchRProj = proj,
          addDOC = FALSE, width = 6, height = 5)
}

# 8. Identify cluster markers from gene activity scores.
marker_test <- function(project, matrix_name, group) {
  getMarkerFeatures(ArchRProj = project, useMatrix = matrix_name, groupBy = group,
                    bias = c("TSSEnrichment", "log10(nFrags)"), testMethod = "wilcoxon")
}
save_heatmap <- function(hm, filename) {
  plotPDF(hm, name = filename, ArchRProj = proj, addDOC = FALSE, width = 10, height = 8)
}
gs <- marker_test(proj, "GeneScoreMatrix", "Clusters")
saveRDS(gs, file.path(out_dir, "GeneScore_markers.rds"))
gs_cut <- "FDR <= 0.01 & Log2FC >= 1.25"
genes <- c("Rho", "Nrl", "Arr3", "Pcp2", "Gad1", "Lhx1", "Rlbp1", "Rpe65", "Sncg", "Ccnd1")
save_heatmap(plotMarkerHeatmap(seMarker = gs, cutOff = gs_cut, labelMarkers = genes,
                               transpose = TRUE), "GeneScore_markers.pdf")

# 9. Transfer RNA labels from the annotated Seurat reference produced by script 01.
ref <- readRDS("result/mus/W4/NR_SCT_4W_annotated.rds")
DefaultAssay(ref) <- "RNA"
stopifnot("identity.celltype" %in% colnames(ref[[]]), !anyNA(ref$identity.celltype))
proj <- addGeneIntegrationMatrix(
  ArchRProj = proj, useMatrix = "GeneScoreMatrix", matrixName = "GeneIntegrationMatrix",
  reducedDims = "Harmony", seRNA = ref, groupRNA = "identity.celltype", addToArrow = TRUE,
  nameCell = "predictedCell_Un", nameGroup = "predictedGroup_Un", nameScore = "predictedScore_Un"
)
write.csv(as.matrix(table(proj$Clusters, proj$predictedGroup_Un)),
          file.path(out_dir, "Clusters_by_RNA_label.csv"))
plot_labels <- function(project, field) {
  p <- plotEmbedding(ArchRProj = project, colorBy = "cellColData", name = field,
                     embedding = "UMAP_Harmony")
  plotPDF(p, name = paste0("UMAP_", field, ".pdf"), ArchRProj = project,
          addDOC = FALSE, width = 7, height = 6)
}
plot_labels(proj, "predictedGroup_Un")

# 10. Build pseudo-bulk coverage tracks for each annotated cell type.
macs2 <- Sys.getenv("MACS2", unset = Sys.which("macs2"))
if (!nzchar(macs2)) macs2 <- file.path(data_dir, "ArchR/bin/macs2")
if (file.access(macs2, 1) != 0) stop("Set MACS2 to the executable path.")
proj <- addGroupCoverages(ArchRProj = proj, groupBy = "CellType")

# 11. Call reproducible peaks and quantify accessibility per cell.
proj <- addReproduciblePeakSet(ArchRProj = proj, groupBy = "CellType",
                               pathToMacs2 = normalizePath(macs2))
proj <- addPeakMatrix(ArchRProj = proj)
saveRDS(getPeakSet(proj), file.path(out_dir, "Reproducible_peaks.rds"))

# 12. Identify peaks preferentially accessible in each cell type.
peaks <- marker_test(proj, "PeakMatrix", "CellType")
peak_cut <- "FDR <= 0.05 & MeanDiff > 0"
saveRDS(peaks, file.path(out_dir, "Peak_statistics.rds"))
saveRDS(getMarkers(peaks, cutOff = peak_cut, returnGR = TRUE),
        file.path(out_dir, "Marker_peaks.rds"))
save_heatmap(plotMarkerHeatmap(seMarker = peaks, cutOff = peak_cut, transpose = TRUE),
             "Marker_peaks.pdf")

# 13. Test CIS-BP motif enrichment in cell type-specific marker peaks.
proj <- addMotifAnnotations(ArchRProj = proj, motifSet = "cisbp", annoName = "Motif")
enrichment <- peakAnnoEnrichment(seMarker = peaks, ArchRProj = proj,
                                 peakAnnotation = "Motif", cutOff = peak_cut)
saveRDS(enrichment, file.path(out_dir, "Motif_enrichment.rds"))
save_heatmap(plotEnrichHeatmap(enrichment, n = 7, transpose = FALSE), "Motif_enrichment.pdf")

# 14. Compute chromVAR motif accessibility Z-scores using matched background peaks.
proj <- addBgdPeaks(ArchRProj = proj)
proj <- addDeviationsMatrix(ArchRProj = proj, peakAnnotation = "Motif",
                            matrixName = "MotifMatrix", out = "z")

# 15. Save all matrices and retain only the selected cells in the final project.
saveArchRProject(ArchRProj = proj, outputDirectory = file.path(out_dir, "SavedProject"),
                 dropCells = TRUE, load = FALSE)
