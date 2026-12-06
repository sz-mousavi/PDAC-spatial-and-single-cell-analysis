#!/usr/bin/env Rscript

# ============================================================================
# scRNA-seq integration of PDAC tumor and adjacent-normal tissue (GSE155698)
# ============================================================================
# Dataset: Steele et al., Nature Cancer, 2020
#   Multimodal Mapping of the Tumor and Peripheral Blood Immune Landscape
#   in Human Pancreatic Cancer. GEO: GSE155698
#
# This script performs per-sample QC, CCA integration of adjacent-normal
# (CTRL) versus tumor (PC) tissue, clustering, manual cluster annotation,
# and differential expression (tumor vs adjacent normal, overall and per
# cell type).
#
# Saved RDS objects are intended as input for downstream trajectory or
# CellChat analysis, which are not run here.
#
# Cluster annotation was assigned manually from marker genes for this run.
# Cluster numbers can differ with another Seurat version or a new run, so
# check markers before reusing the mapping below.
# ============================================================================

# Libraries --------------------------------------------------------------------
# BiocManager is not required at runtime.
# The metap package is needed only for FindConservedMarkers() (not run here).
suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(patchwork)
})

# ---------------- Settings ----------------------------------------------------
# Run from the repository root, or edit these paths to match your setup.
# Input: 10x count matrices (matrix.mtx, features.tsv, barcodes.tsv, or .gz)
# in data/AdjNorm/<GSM>/ and data/TUMOR/<GSM>/.
data_dir <- "data"
out_dir  <- "results"
qc_dir   <- file.path(out_dir, "qc")
dir.create(qc_dir, showWarnings = FALSE, recursive = TRUE)

# Per-sample QC thresholds come from visual inspection of each sample's
# violin plots in the original analysis. All 17 tumor and 3 control samples
# are included (set include = FALSE to drop a sample).
samples <- tibble::tribble(
  ~sample_id, ~gsm,         ~condition, ~subdir,   ~geo_title,          ~nFeature_max, ~nCount_max, ~percent.mt_max, ~include,
  "CTRLI",    "GSM4710706", "CTRL",     "AdjNorm", "AdjNorm_TISSUE_1",   9000,          200000,      20,              TRUE,
  "CTRLII",   "GSM4710707", "CTRL",     "AdjNorm", "AdjNorm_TISSUE_2",   9000,          250000,      20,              TRUE,
  "CTRLIII",  "GSM4710708", "CTRL",     "AdjNorm", "AdjNorm_TISSUE_3",   7500,          300000,      20,              TRUE,
  "T1",       "GSM4710689", "PC",       "TUMOR",   "PDAC_TISSUE_1",     10500,          150000,      20,              TRUE,
  "T2",       "GSM4710690", "PC",       "TUMOR",   "PDAC_TISSUE_2",      7500,           50000,      20,              TRUE,
  "T3",       "GSM4710691", "PC",       "TUMOR",   "PDAC_TISSUE_3",      9500,          100000,      20,              TRUE,
  "T4",       "GSM4710692", "PC",       "TUMOR",   "PDAC_TISSUE_4",     10000,          100000,      20,              TRUE,
  "T5",       "GSM4710693", "PC",       "TUMOR",   "PDAC_TISSUE_5",      9000,          100000,      20,              TRUE,
  "T6",       "GSM4710694", "PC",       "TUMOR",   "PDAC_TISSUE_6",      9000,          100000,      20,              TRUE,
  "T7",       "GSM4710695", "PC",       "TUMOR",   "PDAC_TISSUE_7",      9000,           70000,      20,              TRUE,
  "T8",       "GSM4710696", "PC",       "TUMOR",   "PDAC_TISSUE_8",      9000,          100000,      25,              TRUE,
  "T9",       "GSM4710697", "PC",       "TUMOR",   "PDAC_TISSUE_9",      6000,           50000,      25,              TRUE,
  "T10",      "GSM4710698", "PC",       "TUMOR",   "PDAC_TISSUE_10",     7500,           50000,      20,              TRUE,
  "T11",      "GSM4710699", "PC",       "TUMOR",   "PDAC_TISSUE_11A",    3000,           12000,      20,              TRUE,
  "T12",      "GSM4710700", "PC",       "TUMOR",   "PDAC_TISSUE_11B",    9500,          200000,      20,              TRUE,
  "T13",      "GSM4710701", "PC",       "TUMOR",   "PDAC_TISSUE_12",     7500,           60000,      25,              TRUE,
  "T14",      "GSM4710702", "PC",       "TUMOR",   "PDAC_TISSUE_13",     7500,           60000,      25,              TRUE,
  "T15",      "GSM4710703", "PC",       "TUMOR",   "PDAC_TISSUE_14",     5000,           50000,      20,              TRUE,
  "T16",      "GSM4710704", "PC",       "TUMOR",   "PDAC_TISSUE_15",     9500,          125000,      20,              TRUE,
  "T17",      "GSM4710705", "PC",       "TUMOR",   "PDAC_TISSUE_16",     8000,           50000,      20,              TRUE
)

# Manual cluster-to-cell-type mapping from marker genes in the original run.
# Re-evaluate markers before reusing this mapping on a new clustering result.
cluster_annotation <- c(
  "0"  = "T_cell",
  "1"  = "T_cell",
  "2"  = "Epithelial",
  "3"  = "Macrophage",
  "4"  = "Neutrophil",
  "5"  = "Macrophage",
  "6"  = "Epithelial",
  "7"  = "Epithelial",
  "8"  = "Neutrophil",
  "9"  = "Monocyte",
  "10" = "Epithelial",
  "11" = "CMP",
  "12" = "Epithelial",
  "13" = "NK_cell",
  "14" = "Fibroblast",
  "15" = "Monocyte",
  "16" = "B_cell",
  "17" = "Tissue_stem_cell",
  "18" = "Epithelial",
  "19" = "B_cell",
  "20" = "Epithelial",
  "21" = "T_cell",
  "22" = "Epithelial",
  "23" = "Endothelial",
  "24" = "T_cell",
  "25" = "Epithelial",
  "26" = "B_cell",
  "27" = "T_cell"
)

# ---------------- Load, QC, and normalize one sample --------------------------
# Thresholds are applied with a logical vector rather than Seurat's
# subset(..., subset = ...) so that the per-sample cutoffs can be passed
# in as variables (non-standard evaluation would not see them).
process_sample <- function(sample_id, gsm, condition, subdir,
                           nFeature_max, nCount_max, percent.mt_max, ...) {
  sample_dir <- file.path(data_dir, subdir, gsm)
  if (!dir.exists(sample_dir)) {
    stop("Directory not found: ", sample_dir)
  }
  message("Loading ", sample_id, " (", gsm, ", ", condition, ")")

  counts <- Read10X(data.dir = sample_dir)
  obj <- CreateSeuratObject(
    counts       = counts,
    project      = condition,
    min.cells    = 3,
    min.features = 200
  )
  obj$sample_id <- sample_id
  obj$gsm       <- gsm
  obj$status    <- condition
  obj           <- PercentageFeatureSet(obj, pattern = "^MT-", col.name = "percent.mt")

  vln <- VlnPlot(
    obj,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    ncol     = 3
  ) + plot_annotation(title = paste0(sample_id, " (", gsm, ")"))
  ggsave(
    file.path(qc_dir, paste0(sample_id, "_", gsm, "_violin.png")),
    vln, width = 12, height = 4.5, dpi = 150
  )

  n_before <- ncol(obj)
  keep <- obj$nFeature_RNA < nFeature_max &
    obj$nCount_RNA < nCount_max &
    obj$percent.mt < percent.mt_max
  obj <- obj[, keep]
  n_after <- ncol(obj)
  message(
    "  QC: nFeature_RNA < ", nFeature_max,
    ", nCount_RNA < ", nCount_max,
    ", percent.mt < ", percent.mt_max,
    " | cells ", n_before, " -> ", n_after
  )

  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
  obj
}

samples_use <- dplyr::filter(samples, include)
qc_log <- samples_use[, c(
  "sample_id", "gsm", "condition", "geo_title",
  "nFeature_max", "nCount_max", "percent.mt_max"
)]
write.csv(qc_log, file.path(out_dir, "qc_thresholds.csv"), row.names = FALSE)

obj_list <- pmap(samples_use, process_sample)
names(obj_list) <- samples_use$sample_id

# ---------------- Merge by condition, then integrate --------------------------
ctrl_ids <- samples_use$sample_id[samples_use$condition == "CTRL"]
pc_ids   <- samples_use$sample_id[samples_use$condition == "PC"]
ctrl_list <- obj_list[ctrl_ids]
pc_list   <- obj_list[pc_ids]

CTRL <- merge(
  ctrl_list[[1]],
  y            = ctrl_list[-1],
  add.cell.ids = names(ctrl_list)
)
PC <- merge(
  pc_list[[1]],
  y            = pc_list[-1],
  add.cell.ids = names(pc_list)
)
rm(obj_list, ctrl_list, pc_list)

CTRL <- JoinLayers(CTRL)
PC   <- JoinLayers(PC)

CTRL$status <- "CTRL"
PC$status   <- "PC"

message("Finding integration anchors (CTRL vs PC), dims 1:20")
pc_ctrl.anchor <- FindIntegrationAnchors(
  object.list = list(CTRL, PC),
  dims        = 1:20
)
pc_ctrl.combined <- IntegrateData(anchorset = pc_ctrl.anchor, dims = 1:20)
rm(pc_ctrl.anchor, CTRL, PC)

# ---------------- Integrated analysis -----------------------------------------
DefaultAssay(pc_ctrl.combined) <- "integrated"

pc_ctrl.combined <- ScaleData(pc_ctrl.combined, verbose = FALSE)
pc_ctrl.combined <- RunPCA(pc_ctrl.combined, npcs = 30, verbose = FALSE)

p_elbow <- ElbowPlot(pc_ctrl.combined)
ggsave(file.path(out_dir, "elbow.png"), p_elbow, width = 6, height = 4, dpi = 150)

# UMAP, neighbors, and clustering use dims 1:20 (unchanged from the original
# script; the elbow plot is saved for inspection only).
pc_ctrl.combined <- RunUMAP(pc_ctrl.combined, reduction = "pca", dims = 1:20)
pc_ctrl.combined <- FindNeighbors(pc_ctrl.combined, reduction = "pca", dims = 1:20)
pc_ctrl.combined <- FindClusters(pc_ctrl.combined, resolution = 0.4)

# Metadata column for condition is "status" (values CTRL / PC), not "PC".
p1 <- DimPlot(pc_ctrl.combined, reduction = "umap", group.by = "status", raster = FALSE)
p2 <- DimPlot(pc_ctrl.combined, reduction = "umap", label = TRUE, raster = FALSE)
ggsave(file.path(out_dir, "umap_status.png"), p1, width = 8, height = 6, dpi = 300)
ggsave(file.path(out_dir, "umap_clusters.png"), p2, width = 8, height = 6, dpi = 300)
ggsave(file.path(out_dir, "umap_status_and_clusters.png"), p1 + p2, width = 14, height = 6, dpi = 300)

p_split <- DimPlot(
  pc_ctrl.combined,
  raster    = FALSE,
  reduction = "umap",
  split.by  = "status",
  label     = TRUE
)
ggsave(file.path(out_dir, "umap_clusters_split_status.png"), p_split, width = 12, height = 6, dpi = 300)

saveRDS(pc_ctrl.combined, file.path(out_dir, "PCCTRL.combined.RDS"))

n_clusters <- length(levels(pc_ctrl.combined))
message("Number of clusters: ", n_clusters)

count_table <- table(
  pc_ctrl.combined$seurat_clusters,
  pc_ctrl.combined$orig.ident
)
write.csv(count_table, file.path(out_dir, "count_table.csv"))

# ---------------- Manual annotation -------------------------------------------
# Assigned from marker genes for this run. Cluster IDs may change with a
# different Seurat version, random seed, or re-run; confirm markers first.
current_clusters <- sort(unique(as.character(Idents(pc_ctrl.combined))))
expected_clusters <- names(cluster_annotation)
if (!identical(sort(current_clusters), sort(expected_clusters))) {
  warning(
    "Current clusters are: ", paste(current_clusters, collapse = ", "),
    ". The manual mapping expects clusters 0-27. ",
    "Inspect markers before using this annotation; unmapped clusters ",
    "will trigger an error below."
  )
}

new_ids <- unname(cluster_annotation[as.character(Idents(pc_ctrl.combined))])
if (any(is.na(new_ids))) {
  missing <- sort(unique(as.character(Idents(pc_ctrl.combined))[is.na(new_ids)]))
  stop(
    "No annotation for cluster(s): ", paste(missing, collapse = ", "),
    ". Check markers and update cluster_annotation before continuing."
  )
}
Idents(pc_ctrl.combined) <- new_ids
pc_ctrl.combined$celltype <- Idents(pc_ctrl.combined)

message("Annotated cell types: ", paste(levels(pc_ctrl.combined), collapse = ", "))

p_ann <- DimPlot(pc_ctrl.combined, raster = FALSE, label = TRUE)
p_ann_split <- DimPlot(
  pc_ctrl.combined,
  raster    = FALSE,
  reduction = "umap",
  split.by  = "status",
  label     = TRUE
)
ggsave(file.path(out_dir, "umap_celltype.png"), p_ann, width = 8, height = 6, dpi = 300)
ggsave(file.path(out_dir, "umap_celltype_split_status.png"), p_ann_split, width = 12, height = 6, dpi = 300)

# Subsets for downstream trajectory / CellChat analysis (not run here).
pc_ctrl.combined_CTRL <- subset(x = pc_ctrl.combined, subset = status == "CTRL")
pc_ctrl.combined_PC   <- subset(x = pc_ctrl.combined, subset = status == "PC")
saveRDS(pc_ctrl.combined_CTRL, file.path(out_dir, "Traject_CellChat_CTRL.RDS"))
saveRDS(pc_ctrl.combined_PC,   file.path(out_dir, "Traject_CellChat_PC.RDS"))
rm(pc_ctrl.combined_CTRL, pc_ctrl.combined_PC)

# Conserved markers across conditions (not run).
# FindConservedMarkers() requires the metap package. If you uncomment this,
# use grouping.var = "status" (the metadata column is "status", not "PC")
# and run it on the RNA assay after JoinLayers().
# DefaultAssay(pc_ctrl.combined) <- "RNA"
# cluster6 <- FindConservedMarkers(
#   pc_ctrl.combined, ident.1 = 6, grouping.var = "status", verbose = FALSE
# )
# write.csv(cluster6, file.path(out_dir, "cluster6.csv"))

# ---------------- Differential expression on the RNA assay --------------------
# DE must be run on the RNA assay, not the integrated assay used for
# clustering. JoinLayers() is required in Seurat v5 before FindMarkers().
DefaultAssay(pc_ctrl.combined) <- "RNA"
pc_ctrl.combined <- JoinLayers(pc_ctrl.combined)

# Overall tumor (PC) vs adjacent normal (CTRL).
markers <- FindMarkers(
  pc_ctrl.combined,
  ident.1         = "PC",
  ident.2         = "CTRL",
  group.by        = "status",
  min.pct         = 0.1,
  logfc.threshold = 0.25
)
write.csv(markers, file.path(out_dir, "DEG_total_PC_vs_CTRL.csv"))

# Per-cell-type DE: tumor vs adjacent normal, only for types present in both.
pc_ctrl.combined$celltype.status <- paste(
  pc_ctrl.combined$celltype,
  pc_ctrl.combined$status,
  sep = "_"
)
Idents(pc_ctrl.combined) <- "celltype.status"

saveRDS(pc_ctrl.combined, file.path(out_dir, "PCCTRL.combined_annotated.RDS"))

celltypes <- sort(unique(as.character(pc_ctrl.combined$celltype)))
idents_present <- unique(as.character(Idents(pc_ctrl.combined)))

for (ct in celltypes) {
  ident_1 <- paste0(ct, "_PC")
  ident_2 <- paste0(ct, "_CTRL")
  if (!(ident_1 %in% idents_present && ident_2 %in% idents_present)) {
    message("Skipping DEG for ", ct, ": not present in both conditions")
    next
  }
  message("FindMarkers: ", ident_1, " vs ", ident_2)
  de <- FindMarkers(
    pc_ctrl.combined,
    ident.1 = ident_1,
    ident.2 = ident_2,
    verbose = FALSE
  )
  write.csv(de, file.path(out_dir, paste0("DEG_", ct, ".csv")))
}

writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, "sessionInfo_scRNA.txt")
)

message("Done. Results written to: ", out_dir)

