# ============================================================
# Atlas DEG Pipeline: Cell type-specific DEG across all datasets (MAST)
# ============================================================

library(Seurat)
library(dplyr)

ann_dir <- "atlas_annotation/"
out_dir <- "atlas_DEG/"
dir.create(out_dir, showWarnings = FALSE)

# ============================================================
# DEG function: per cell type, MAST
# ============================================================

run_DEG <- function(sobj_sub, label, test_condition, ctrl_condition) {
  cat("\n  Running DEG for:", label, "\n")
  Idents(sobj_sub) <- "celltype"
  celltypes <- unique(sobj_sub$celltype)
  
  deg_results <- list()
  
  for (ct in celltypes) {
    ct_sub <- subset(sobj_sub, celltype == ct)
    n_test <- sum(ct_sub$condition == test_condition)
    n_ctrl <- sum(ct_sub$condition == ctrl_condition)
    if (n_test < 10 || n_ctrl < 10) {
      cat("    Skipping", ct, "(test:", n_test, "ctrl:", n_ctrl, ")\n")
      next
    }
    
    cat("    DEG:", ct, "(", n_test, "vs", n_ctrl, ")\n")
    Idents(ct_sub) <- "condition"
    
    markers <- tryCatch(
      FindMarkers(ct_sub, ident.1 = test_condition, ident.2 = ctrl_condition,
                  test.use = "MAST", min.pct = 0.1, logfc.threshold = 0.25, verbose = FALSE),
      error = function(e) { cat("      Error:", e$message, "\n"); NULL }
    )
    
    if (!is.null(markers) && nrow(markers) > 0) {
      markers$gene <- rownames(markers)
      markers$celltype <- ct
      deg_results[[ct]] <- markers
    }
  }
  
  if (length(deg_results) > 0) {
    deg_all <- do.call(rbind, deg_results)
    rownames(deg_all) <- NULL
    write.csv(deg_all, file.path(out_dir, paste0(label, "_DEG.csv")), row.names = FALSE)
    cat("    Total DEGs (adj.P < 0.05):", nrow(deg_all[deg_all$p_val_adj < 0.05, ]), "\n")
  }
}

# ============================================================
# Dataset definitions
# ============================================================

datasets <- list(
  list(file = "E-MTAB-13874_aging_annotated.rds", 
       label = "E-MTAB-13874_aging", test = "Old", ctrl = "Young"),
  list(file = "GSE147127_ctrl_vs_24M_annotated.rds", 
       label = "GSE147127_ctrl_vs_24M", test = "24 month", ctrl = "5 month"),
  list(file = "GSE147127_ctrl_vs_30M_annotated.rds", 
       label = "GSE147127_ctrl_vs_30M", test = "30 month", ctrl = "5 month"),
  list(file = "GSE183802_denerve_annotated.rds", 
       label = "GSE183802_denerve", test = "Denervated", ctrl = "Innervated"),
  list(file = "GSE267913_denerve_GA_annotated.rds", 
       label = "GSE267913_denerve_GA", test = "Denervated", ctrl = "Innervated"),
  list(file = "GSE267913_denerve_TA_annotated.rds", 
       label = "GSE267913_denerve_TA", test = "Denervated", ctrl = "Innervated"),
  list(file = "GSE272085_cancer_annotated.rds", 
       label = "GSE272085_cancer", test = "Cachexia", ctrl = "Control"),
  list(file = "ZN11090497_cancer_annotated.rds", 
       label = "ZN11090497_cancer", test = "Cachexia", ctrl = "Control")
)

# ============================================================
# Run DEG for all datasets
# ============================================================

for (ds in datasets) {
  cat("\n========================================\n")
  cat("Processing:", ds$label, "\n")
  cat("========================================\n")
  
  fpath <- file.path(ann_dir, ds$file)
  if (!file.exists(fpath)) { cat("  File not found:", ds$file, "\n"); next }
  
  sobj <- readRDS(fpath)
  cat("  Cells:", ncol(sobj), "\n")
  cat("  Conditions:", unique(sobj$condition), "\n")
  
  run_DEG(sobj, ds$label, ds$test, ds$ctrl)
  rm(sobj); gc(verbose = FALSE)
}

cat("\n\nAll done! DEG results saved to:", out_dir, "\n")
