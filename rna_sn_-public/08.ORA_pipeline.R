# ============================================================
# Atlas ORA Pipeline: DEG results → Over-Representation Analysis
# clusterProfiler enricher(), C2 + Hallmark
# ============================================================

library(clusterProfiler)
library(dplyr)
library(data.table)

deg_dir <- "atlas_DEG/"
out_dir <- "atlas_ORA/"
dir.create(out_dir, showWarnings = FALSE)

db_dir <- "./Data_list/DB"
ginfo_path <- "./Data_list/gene_info.Rdata"

# ============================================================
# 1. Load gene info (Symbol → Entrez mapping)
# ============================================================

load(ginfo_path)  # ginfo1: Ensembl, Entrez, Symbol
symbol2entrez <- setNames(as.character(ginfo1$Entrez), ginfo1$Symbol)

# ZN11090497 was aligned to GRCm38 (mm10), so its symbols are mapped to Entrez IDs
# with a GRCm38 (Ensembl release 102) table made by 07.make_GRCm38_gene_info.py
ginfo38_path <- "ginfo1_GRCm38_102.csv"
g38 <- fread(ginfo38_path, colClasses = "character")
g38 <- g38[!duplicated(Symbol)]
symbol2entrez_GRCm38 <- setNames(g38$Entrez, g38$Symbol)

# ============================================================
# 2. Load pathway databases
# ============================================================

# C2 (KEGG + Reactome + WP) — entrez-based
c2_db <- fread(file.path(db_dir, "C2_pathway_2026.1.Hs.csv"))
c2_term2gene <- c2_db[, .(gs_name, entrez_gene)]
colnames(c2_term2gene) <- c("term", "gene")

# Hallmark — entrez-based
hm_db <- fread(file.path(db_dir, "H_pathway_2026.1.Hs.csv"))
hm_term2gene <- hm_db[, .(gs_name, entrez_gene)]
colnames(hm_term2gene) <- c("term", "gene")

cat("C2 pathways:", length(unique(c2_term2gene$term)), "\n")
cat("Hallmark pathways:", length(unique(hm_term2gene$term)), "\n")

# ============================================================
# 3. ORA function
# ============================================================

run_ORA_for_dataset <- function(deg_file, seurat_file, label, s2e = symbol2entrez) {
  cat("\n========================================\n")
  cat("ORA:", label, "\n")
  cat("========================================\n")
  
  # Load DEG
  deg <- fread(deg_file)
  if (nrow(deg) == 0) { cat("  No DEGs found, skipping.\n"); return() }
  
  # Load Seurat for background genes
  sobj <- readRDS(seurat_file)
  
  celltypes <- unique(deg$celltype)
  ora_results <- list()
  
  for (ct in celltypes) {
    cat("  Processing:", ct, "\n")
    
    # Background: genes expressed in this cell type
    ct_sub <- subset(sobj, celltype == ct)
    bg_genes <- rownames(ct_sub)[rowSums(GetAssayData(ct_sub, layer = "counts") > 0) > 0]
    bg_entrez <- unique(na.omit(s2e[bg_genes]))
    
    # DEG for this cell type
    deg_ct <- deg[celltype == ct & p_val_adj < 0.05 & abs(avg_log2FC) > 0.25]
    if (nrow(deg_ct) == 0) next
    
    # Up / Down / All
    for (direction in c("Up", "Down", "All")) {
      if (direction == "Up") {
        genes_symbol <- deg_ct$gene[deg_ct$avg_log2FC > 0]
      } else if (direction == "Down") {
        genes_symbol <- deg_ct$gene[deg_ct$avg_log2FC < 0]
      } else {
        genes_symbol <- deg_ct$gene
      }
      
      genes_entrez <- unique(na.omit(s2e[genes_symbol]))
      if (length(genes_entrez) < 3) next
      
      # C2
      c2_res <- tryCatch(
        enricher(gene = as.character(genes_entrez), 
                 universe = as.character(bg_entrez),
                 TERM2GENE = as.data.frame(c2_term2gene),
                 pAdjustMethod = "fdr", 
                 minGSSize = 10, maxGSSize = 500,
                 pvalueCutoff = 1, qvalueCutoff = 1),
        error = function(e) NULL
      )
      if (!is.null(c2_res) && nrow(c2_res@result) > 0) {
        res <- c2_res@result
        res$celltype <- ct
        res$direction <- direction
        res$database <- "C2"
        ora_results[[paste(ct, direction, "C2")]] <- res
      }
      
      # Hallmark
      hm_res <- tryCatch(
        enricher(gene = as.character(genes_entrez), 
                 universe = as.character(bg_entrez),
                 TERM2GENE = as.data.frame(hm_term2gene),
                 pAdjustMethod = "fdr",
                 minGSSize = 10, maxGSSize = 500,
                 pvalueCutoff = 1, qvalueCutoff = 1),
        error = function(e) NULL
      )
      if (!is.null(hm_res) && nrow(hm_res@result) > 0) {
        res <- hm_res@result
        res$celltype <- ct
        res$direction <- direction
        res$database <- "Hallmark"
        ora_results[[paste(ct, direction, "HM")]] <- res
      }
    }
  }
  
  # Combine and save
  if (length(ora_results) > 0) {
    ora_all <- do.call(rbind, ora_results)
    rownames(ora_all) <- NULL
    # Keep standard columns
    keep_cols <- c("ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", 
                   "qvalue", "Count", "celltype", "direction", "database")
    ora_all <- ora_all[, intersect(keep_cols, colnames(ora_all))]
    write.csv(ora_all, file.path(out_dir, paste0(label, "_ORA.csv")), row.names = FALSE)
    cat("  Saved:", nrow(ora_all), "rows\n")
  } else {
    cat("  No ORA results.\n")
  }
  
  rm(sobj); gc(verbose = FALSE)
}

# ============================================================
# 4. Run ORA for all datasets
# ============================================================

ann_dir <- "atlas_annotation/"

datasets <- list(
  list(deg = "E-MTAB-13874_aging_DEG.csv", 
       seurat = "E-MTAB-13874_aging_annotated.rds", label = "E-MTAB-13874_aging"),
  list(deg = "GSE147127_ctrl_vs_24M_DEG.csv", 
       seurat = "GSE147127_ctrl_vs_24M_annotated.rds", label = "GSE147127_ctrl_vs_24M"),
  list(deg = "GSE147127_ctrl_vs_30M_DEG.csv", 
       seurat = "GSE147127_ctrl_vs_30M_annotated.rds", label = "GSE147127_ctrl_vs_30M"),
  list(deg = "GSE183802_denerve_DEG.csv", 
       seurat = "GSE183802_denerve_annotated.rds", label = "GSE183802_denerve"),
  list(deg = "GSE267913_denerve_GA_DEG.csv", 
       seurat = "GSE267913_denerve_GA_annotated.rds", label = "GSE267913_denerve_GA"),
  list(deg = "GSE267913_denerve_TA_DEG.csv", 
       seurat = "GSE267913_denerve_TA_annotated.rds", label = "GSE267913_denerve_TA"),
  list(deg = "GSE272085_cancer_DEG.csv", 
       seurat = "GSE272085_cancer_annotated.rds", label = "GSE272085_cancer"),
  list(deg = "ZN11090497_cancer_DEG.csv", 
       seurat = "ZN11090497_cancer_annotated.rds", label = "ZN11090497_cancer")
)

for (ds in datasets) {
  deg_path <- file.path(deg_dir, ds$deg)
  seurat_path <- file.path(ann_dir, ds$seurat)
  
  if (!file.exists(deg_path)) { cat("DEG not found:", ds$deg, "\n"); next }
  if (!file.exists(seurat_path)) { cat("Seurat not found:", ds$seurat, "\n"); next }
  
  s2e <- if (ds$label == "ZN11090497_cancer") symbol2entrez_GRCm38 else symbol2entrez
  run_ORA_for_dataset(deg_path, seurat_path, ds$label, s2e)
}

cat("\n\nAll done! ORA results saved to:", out_dir, "\n")
