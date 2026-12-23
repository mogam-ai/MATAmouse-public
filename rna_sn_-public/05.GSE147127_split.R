# ============================================================
# GSE147127_aging: Split into 24mo / 30mo → Harmony + UMAP
# ============================================================

library(Seurat)
library(harmony)
library(ggplot2)

ann_dir <- "atlas_annotation/"
out_dir <- "atlas_annotation/"

# ============================================================
# 1. Load annotated object
# ============================================================

sobj <- readRDS(file.path(ann_dir, "GSE147127_aging_annotated.rds"))

# ============================================================
# 2. Split + re-process
# ============================================================

process_subset <- function(sobj_full, keep_conditions, label) {
  cat("\nProcessing:", label, "\n")
  sobj_sub <- subset(sobj_full, condition %in% keep_conditions)
  cat("  Cells:", ncol(sobj_sub), "\n")
  
  sobj_sub <- NormalizeData(sobj_sub, verbose = FALSE)
  sobj_sub <- FindVariableFeatures(sobj_sub, nfeatures = 2000, verbose = FALSE)
  sobj_sub <- ScaleData(sobj_sub, verbose = FALSE)
  sobj_sub <- RunPCA(sobj_sub, npcs = 30, verbose = FALSE)
  sobj_sub <- RunHarmony(sobj_sub, group.by.vars = "sample", dims.use = 1:20)
  sobj_sub <- RunUMAP(sobj_sub, reduction = "harmony", dims = 1:20, verbose = FALSE)
  
  # UMAP plots
  p1 <- DimPlot(sobj_sub, group.by = "celltype", label = TRUE, repel = TRUE) + NoLegend()
  p2 <- DimPlot(sobj_sub, group.by = "condition")
  ggsave(file.path(out_dir, paste0(label, "_UMAP.pdf")), p1 + p2, width = 14, height = 6)
  
  saveRDS(sobj_sub, file.path(out_dir, paste0(label, "_annotated.rds")))
  cat("  Saved:", label, "\n")
  return(sobj_sub)
}

sobj_24M <- process_subset(sobj, c("5 month", "24 month"), "GSE147127_ctrl_vs_24M")
sobj_30M <- process_subset(sobj, c("5 month", "30 month"), "GSE147127_ctrl_vs_30M")

cat("\nDone!\n")
