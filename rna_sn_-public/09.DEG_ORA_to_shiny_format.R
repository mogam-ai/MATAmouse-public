# ============================================================
# DEG / ORA output → Shiny app format converter
#
# DEG:  atlas_DEG/*_DEG.csv   (from DEG_pipeline.R)
#         columns: p_val, avg_log2FC, pct.1, pct.2, p_val_adj, gene, celltype
#       → Data/GSE_DEG_DATA/{study}.csv
#         columns: Symbol, logFC, pvalue, adj_pvalue, celltype, pct.1, pct.2
#
# ORA:  atlas_ORA/*_ORA.csv   (from ORA_pipeline.R)
#         columns identical to Shiny format → filename remap + relocate only
#       → Data/{study}.csv
# ============================================================

library(data.table)


deg_dir     <- "atlas_DEG/"
ora_dir     <- "atlas_ORA/"
deg_out_dir <- "Data/GSE_DEG_DATA/"
ora_out_dir <- "Data/"
dir.create(deg_out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(ora_out_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# File-name mapping: pipeline label -> Shiny study_id
# (aging is split into ctrl0_24M / ctrl0_30M in the app)
# ============================================================

name_map <- c(
  "E-MTAB-13874_aging"     = "E-MTAB-13874_aging",
  "GSE147127_ctrl_vs_24M"  = "GSE147127_aging_ctrl0_24M",
  "GSE147127_ctrl_vs_30M"  = "GSE147127_aging_ctrl0_30M",
  "GSE183802_denerve"      = "GSE183802_denerve",
  "GSE267913_denerve_GA"   = "GSE267913_denerve_GA",
  "GSE267913_denerve_TA"   = "GSE267913_denerve_TA",
  "GSE272085_cancer"       = "GSE272085_cancer",
  "ZN11090497_cancer"      = "ZN11090497_cancer"
)

# ============================================================
# 1. DEG conversion (column rename + reorder)
# ============================================================

cat("=== DEG → Shiny format ===\n")
deg_files <- list.files(deg_dir, pattern = "_DEG\\.csv$", full.names = TRUE)

for (fpath in deg_files) {
  label <- gsub("_DEG\\.csv$", "", basename(fpath))
  study_id <- name_map[label]
  if (is.na(study_id)) { cat("  Skipping (no mapping):", label, "\n"); next }

  deg <- fread(fpath)
  setnames(deg, old = c("gene", "avg_log2FC", "p_val", "p_val_adj"),
                new = c("Symbol", "logFC", "pvalue", "adj_pvalue"))
  deg <- deg[, .(Symbol, logFC, pvalue, adj_pvalue, celltype, pct.1, pct.2)]

  out_path <- file.path(deg_out_dir, paste0(study_id, ".csv"))
  fwrite(deg, out_path)
  cat("  Written:", basename(out_path), "(", nrow(deg), "rows )\n")
}

# ============================================================
# 2. ORA conversion (columns identical → filename remap only)
# ============================================================

cat("\n=== ORA → Shiny format ===\n")
ora_files <- list.files(ora_dir, pattern = "_ORA\\.csv$", full.names = TRUE)

for (fpath in ora_files) {
  label <- gsub("_ORA\\.csv$", "", basename(fpath))
  study_id <- name_map[label]
  if (is.na(study_id)) { cat("  Skipping (no mapping):", label, "\n"); next }

  ora <- fread(fpath)   # columns already match Shiny format
  out_path <- file.path(ora_out_dir, paste0(study_id, ".csv"))
  fwrite(ora, out_path)
  cat("  Written:", basename(out_path), "(", nrow(ora), "rows )\n")
}

cat("\nDone!\n")
cat("  DEG →", deg_out_dir, "\n")
cat("  ORA →", ora_out_dir, "\n")
