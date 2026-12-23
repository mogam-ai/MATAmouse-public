# ============================================================
# MATAmouse Atlas: QC Filtering + Doublet Removal Pipeline
# Input: CellBender-filtered h5 files
# Output: QC-filtered, doublet-removed Seurat objects per dataset
# ============================================================

library(Seurat)
library(hdf5r)
library(scDblFinder)
library(SingleCellExperiment)
library(BiocParallel)

data_dir <- "atlas_cellbender_data/"
out_dir <- "atlas_qc_output/"
dir.create(out_dir, showWarnings = FALSE)

# ============================================================
# 1. Dataset definitions: samples + QC criteria per dataset
# ============================================================

datasets <- list(
  "E-MTAB-13874_aging" = list(
    # Kedlian et al. 2024 (PMID 38622407)
    samples = c("5386STDY7599664", "5386STDY7599665", "5386STDY7599666", "5386STDY7599667",
                "5386STDY7600828", "5386STDY7600829", "5386STDY7600830", "5386STDY7600831",
                "5386STDY7600832", "5386STDY7600833", "5386STDY7600834", "5386STDY7600835",
                "mus_SNuc7465038", "mus_SNuc7503536", "mus_SNuc7503537"),
    prefix = "E-MTAB-13874",
    min_genes = 400, max_genes = 5000, max_mito = 5
  ),
  "GSE147127_aging" = list(
    # Petrany et al. 2021 (PMID 33311464)
    # 5-month (control): max 3200, others (24M, 30M): max 4000
    samples = c("aging_24M", "aging_30M", "aging_control"),
    prefix = "merged_fastq",
    min_genes = 200, max_genes = 4000, max_mito = 100,
    sample_max_genes = c("aging_control" = 3200, "aging_24M" = 4000, "aging_30M" = 4000)
  ),
  "GSE183802_denerve" = list(
    # Lin et al. 2022 (PMID 35726356)
    samples = c("SRR15831489", "SRR15831490", "SRR15831491",
                "SRR15831492", "SRR15831493", "SRR15831494"),
    prefix = "GSE183802",
    min_genes = 200, max_genes = Inf, max_mito = 0.8
  ),
  "GSE267913_denerve" = list(
    # Ham et al. 2025 (PMID 40044687)
    samples = c("Denervated_control_GA1", "Denervated_control_GA2",
                "Denervated_control_TA1", "Denervated_control_TA2",
                "Denervated_GA1", "Denervated_GA2",
                "Denervated_TA1", "Denervated_TA2"),
    prefix = "merged_fastq",
    min_genes = 500, max_genes = Inf, max_mito = 5
  ),
  "GSE272085_cancer" = list(
    # Zhang et al. 2024 (PMID 39116208) - LLC cachexia
    # Original: nCount_RNA 400~25000, mito 20%, no nFeature filter
    samples = c("Cachexia", "WT"),
    prefix = "GSE272085",
    min_genes = 0, max_genes = Inf, max_mito = 20,
    min_umi = 400, max_umi = 25000
  ),
  "ZN11090497_cancer" = list(
    # Agca et al. 2024 (PMID 39001644) - KIC cachexia
    samples = c("WT", "cachexia"),
    prefix = "ZN11090497",
    min_genes = 200, max_genes = 5000, max_mito = 1
  )
)

# ============================================================
# 2. Helper: Load CellBender h5
# ============================================================

load_cellbender_h5 <- function(file_path, assay = "Gene Expression") {
  h5 <- H5File$new(file_path, mode = "r")
  
  all_features <- h5[["matrix/features/name"]][]
  barcodes <- h5[["matrix/barcodes"]][]
  dims <- h5[["matrix/shape"]][]
  
  mat <- Matrix::sparseMatrix(
    i = h5[["matrix/indices"]][] + 1L,
    p = h5[["matrix/indptr"]][],
    x = h5[["matrix/data"]][],
    dims = dims,
    dimnames = list(all_features, barcodes)
  )
  
  # Filter by feature_type if available (e.g., multiome h5 with RNA + ATAC)
  if ("feature_type" %in% h5[["matrix/features"]]$ls()$name) {
    ft <- h5[["matrix/features/feature_type"]][]
    if (!all(is.na(ft))) {
      keep_idx <- which(ft == assay)
      if (length(keep_idx) > 0 && length(keep_idx) < nrow(mat)) {
        mat <- mat[keep_idx, ]
        cat("    Filtered to", assay, ":", nrow(mat), "features\n")
      }
    }
  }
  
  h5$close_all()
  mat
}

# ============================================================
# 3. Main pipeline: per dataset
# ============================================================

qc_summary <- list()

for (ds_name in names(datasets)) {
  cat("\n========================================\n")
  cat("Processing:", ds_name, "\n")
  cat("========================================\n")
  
  ds <- datasets[[ds_name]]
  seurat_list <- list()
  
  # --- Load samples ---
  for (samp in ds$samples) {
    fname <- paste0(ds$prefix, "_", samp, "_cellbender_filtered.h5")
    fpath <- file.path(data_dir, fname)
    if (!file.exists(fpath)) {
      cat("  WARNING: File not found -", fname, "\n")
      next
    }
    cat("  Loading:", samp, "\n")
    mat <- load_cellbender_h5(fpath)
    colnames(mat) <- paste0(samp, "_", colnames(mat))
    obj <- CreateSeuratObject(counts = mat, project = ds_name, min.cells = 1)
    obj$sample <- samp
    obj$dataset <- ds_name
    seurat_list[[samp]] <- obj
  }
  
  if (length(seurat_list) == 0) { cat("  No samples loaded, skipping.\n"); next }
  
  # --- Merge ---
  if (length(seurat_list) == 1) {
    sobj <- seurat_list[[1]]
  } else {
    sobj <- merge(seurat_list[[1]], seurat_list[-1])
  }
  cat("  Merged:", ncol(sobj), "nuclei\n")
  
  # --- QC metrics ---
  sobj[["percent.mt"]] <- PercentageFeatureSet(sobj, pattern = "^mt-")
  
  n_before <- ncol(sobj)
  
  # --- QC filtering (per-dataset criteria) ---
  cells_keep <- sobj$nFeature_RNA >= ds$min_genes & sobj$percent.mt <= ds$max_mito
  
  # max_genes: sample-specific if provided, otherwise dataset-wide
  if (!is.null(ds$sample_max_genes)) {
    for (samp in names(ds$sample_max_genes)) {
      is_samp <- sobj$sample == samp
      cells_keep[is_samp] <- cells_keep[is_samp] & sobj$nFeature_RNA[is_samp] <= ds$sample_max_genes[samp]
    }
  } else {
    cells_keep <- cells_keep & sobj$nFeature_RNA <= ds$max_genes
  }
  
  # Optional UMI filter (if specified in dataset config)
  if (!is.null(ds$min_umi)) cells_keep <- cells_keep & sobj$nCount_RNA >= ds$min_umi
  if (!is.null(ds$max_umi)) cells_keep <- cells_keep & sobj$nCount_RNA <= ds$max_umi
  
  sobj <- sobj[, cells_keep]
  n_after_qc <- ncol(sobj)
  cat("  After QC filter:", n_after_qc, "nuclei (",
      round((n_before - n_after_qc) / n_before * 100, 1), "% removed)\n")
  
  # --- Doublet removal with scDblFinder ---
  cat("  Running scDblFinder...\n")
  sce <- as.SingleCellExperiment(sobj)
  set.seed(42)
  sce <- scDblFinder(sce, samples = "sample", BPPARAM = SerialParam())
  
  # Transfer results back
  sobj$scDblFinder.score <- sce$scDblFinder.score
  sobj$scDblFinder.class <- sce$scDblFinder.class
  
  n_doublets <- sum(sobj$scDblFinder.class == "doublet")
  cat("  Doublets detected:", n_doublets, "(", round(n_doublets / n_after_qc * 100, 1), "%)\n")
  
  # Save pre-doublet-removal object (for before/after comparison)
  saveRDS(sobj, file.path(out_dir, paste0(ds_name, "_qc_with_doublets.rds")))
  
  # Remove doublets
  sobj <- subset(sobj, scDblFinder.class == "singlet")
  n_final <- ncol(sobj)
  cat("  Final:", n_final, "nuclei\n")
  
  # --- Save ---
  saveRDS(sobj, file.path(out_dir, paste0(ds_name, "_qc_filtered.rds")))
  
  # --- Summary ---
  qc_summary[[ds_name]] <- data.frame(
    dataset = ds_name,
    min_genes = ds$min_genes,
    max_genes = ds$max_genes,
    max_mito = ds$max_mito,
    n_raw = n_before,
    n_after_qc = n_after_qc,
    n_doublets = n_doublets,
    doublet_rate = round(n_doublets / n_after_qc * 100, 1),
    n_final = n_final,
    stringsAsFactors = FALSE
  )
}

# ============================================================
# 4. Save QC summary table
# ============================================================

qc_table <- do.call(rbind, qc_summary)
write.csv(qc_table, file.path(out_dir, "QC_summary_table.csv"), row.names = FALSE)
cat("\n\nDone! QC summary saved to:", file.path(out_dir, "QC_summary_table.csv"), "\n")
print(qc_table)
