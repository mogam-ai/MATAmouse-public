# ============================================================
# Interactive Cell Type Annotation Template
# 사용법: ds_name 바꿔서 데이터셋별로 실행
# ============================================================

library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(clustree)

qc_dir <- "atlas_qc_output/"
out_dir <- "atlas_annotation/"
dir.create(out_dir, showWarnings = FALSE)

# ============================================================
# ★ 여기만 바꿔서 데이터셋 선택 ★
# ============================================================

ds_name <- "ZN11090497_cancer"  # ← 바꿔서 사용
# "E-MTAB-13874_aging"
# "GSE147127_aging"
# "GSE183802_denerve"
# "GSE267913_denerve"
# "GSE272085_cancer"
# "ZN11090497_cancer"


# ============================================================
# Marker gene list
# ============================================================

marker_genes <- list(
  "Type I"      = c("Myh7"),
  "Type IIA"    = c("Myh2"),
  "Type IIX"    = c("Myh1"),
  "Type IIB"    = c("Myh4"),
  "MuSC"        = c("Pax7"),
  "NMJ"         = c("Ache", "Ncam1"),
  "MTJ"         = c("Col22a1", "Maml2"),
  "Tenocyte"    = c("Tnmd", "Mkx"),
  "SMC"         = c("Myh11", "Acta2"),
  "Pericyte"    = c("Rgs5", "Kcnj8"),
  "EC"          = c("Pecam1", "Cdh5"),
  "LymphEC"     = c("Mmrn1", "Ccl21a"),
  "FB"          = c("Pdgfra", "Dcn"),
  "MAC"         = c("F13a1", "Clec10a"),
  "Adipocyte"   = c("Adipoq", "Cyp2e1"),
  "Denervated"  = c("Ncam1"),
  "Catabolic"   = c("Tmem140")
)
all_markers <- unique(unlist(marker_genes))

# ============================================================
# 1. Load processed object
# ============================================================

sobj <- readRDS(file.path(qc_dir, paste0(ds_name, "_qc_filtered.rds")))
cat("Dataset:", ds_name, "\n")
cat("Nuclei:", ncol(sobj), "\n")

# E-MTAB-13874: scRNA (mus_SNuc7465038, 7503537) + 1year (mus_SNuc7503536) 제거
if (ds_name == "E-MTAB-13874_aging") {
  remove_samples <- c("mus_SNuc7465038", "mus_SNuc7503536", "mus_SNuc7503537")
  sobj <- subset(sobj, subset = !(sample %in% remove_samples))
  cat("  Removed scRNA/1year samples. Remaining:", ncol(sobj), "\n")
}

# ============================================================
# Condition mapping (DEG 분석용)
# ============================================================

condition_map <- list(
  "E-MTAB-13874_aging" = c(
    "5386STDY7599664" = "Young", "5386STDY7599665" = "Old",
    "5386STDY7599666" = "Young", "5386STDY7599667" = "Old",
    "5386STDY7600828" = "Young", "5386STDY7600829" = "Old",
    "5386STDY7600830" = "Young", "5386STDY7600831" = "Old",
    "5386STDY7600832" = "Young", "5386STDY7600833" = "Old",
    "5386STDY7600834" = "Young", "5386STDY7600835" = "Old"
  ),
  "GSE147127_aging" = c(
    "aging_control" = "5 month", "aging_24M" = "24 month", "aging_30M" = "30 month"
  ),
  "GSE183802_denerve" = c(
    "SRR15831489" = "Innervated", "SRR15831490" = "Innervated", "SRR15831491" = "Innervated",
    "SRR15831492" = "Denervated", "SRR15831493" = "Denervated", "SRR15831494" = "Denervated"
  ),
  "GSE267913_denerve" = c(
    "Denervated_control_GA1" = "Innervated", "Denervated_control_GA2" = "Innervated",
    "Denervated_control_TA1" = "Innervated", "Denervated_control_TA2" = "Innervated",
    "Denervated_GA1" = "Denervated", "Denervated_GA2" = "Denervated",
    "Denervated_TA1" = "Denervated", "Denervated_TA2" = "Denervated"
  ),
  "GSE272085_cancer" = c("WT" = "Control", "Cachexia" = "Cachexia"),
  "ZN11090497_cancer" = c("WT" = "Control", "cachexia" = "Cachexia")
)
sobj$condition = 0
sobj$condition <- as.character(condition_map[[ds_name]][sobj$sample])

tail(sobj$condition)
tail(sobj$sample)
cat("  Conditions:", unique(sobj$condition), "\n")

# ============================================================
# 2. Standard preprocessing
# ============================================================

sobj <- NormalizeData(sobj, verbose = FALSE)
sobj <- FindVariableFeatures(sobj, nfeatures = 2000, verbose = FALSE)
sobj <- ScaleData(sobj, verbose = FALSE)
sobj <- RunPCA(sobj, npcs = 50, verbose = FALSE)

# Elbow plot → dims 결정
ElbowPlot(sobj, ndims = 50)

# ============================================================
# 3. Multi-resolution clustering → clustree
# ============================================================

dims_use <- 1:20  # ← ElbowPlot 보고 조정

sobj <- FindNeighbors(sobj, dims = dims_use, verbose = FALSE)
sobj <- FindClusters(sobj, resolution = 1.2, verbose = FALSE)

sobj <- RunUMAP(sobj, dims = dims_use, verbose = FALSE)

# # Clustree: 적절한 resolution 선택
# p_tree <- clustree(sobj, prefix = "RNA_snn_res.")
# ggsave(file.path(out_dir, paste0(ds_name, "_clustree.pdf")), p_tree, width = 12, height = 10)

# ============================================================
# 4. Resolution 선택 후 시각화
# ============================================================

res_use <- 1.2  # ← clustree 보고 결정

Idents(sobj) <- paste0("RNA_snn_res.", res_use)

# UMAP + cluster labels
DimPlot(sobj, label = TRUE, label.size = 4, repel = TRUE) + NoLegend() +
  labs(title = paste0(ds_name, " — res ", res_use))

DimPlot(sobj, label = TRUE, label.size = 4, repel = TRUE, split.by = "condition") + NoLegend() +
  labs(title = paste0(ds_name, " — res ", res_use))

# ============================================================
# 5. Marker gene visualization
# ============================================================

markers_in_data <- intersect(all_markers, rownames(sobj))

# DotPlot
DotPlot(sobj, features = markers_in_data, cluster.idents = TRUE) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8)) +
  labs(title = paste0(ds_name, " — res ", res_use))

# FeaturePlot (주요 markers)
FeaturePlot(sobj, features = c("Myh2", "Myh1", "Myh4"),
            ncol = 4, pt.size = 0.1, order = TRUE)

FeaturePlot(sobj, features = c("Tnfrsf11a", "Csf1r", "Ibsp"),
            ncol = 4, pt.size = 0.1, order = TRUE)

# ============================================================
# 6. QC per cluster (low-quality 판단용)
# ============================================================
sobj$nCount_RNA_log10 = log10(sobj$nCount_RNA)
sobj$nFeature_RNA_log10 = log10(sobj$nFeature_RNA)
VlnPlot(sobj, features = c("nCount_RNA_log10", "nFeature_RNA_log10", "percent.mt"), 
        pt.size = 0, ncol = 3)

# ============================================================
# 9. Low-quality cluster 제거
# ============================================================
# saveRDS(sobj, file.path(out_dir, paste0(ds_name, "_pre_annotated.rds")))
sobj = readRDS(file.path(out_dir, paste0(ds_name, "_pre_annotated.rds")))
remove_clusters <- c("26", "12" )  # ← 제거할 클러스터 번호 (doublet 의심)
sobj <- subset(sobj, idents = remove_clusters, invert = TRUE)


# ============================================================
# 2. Standard preprocessing
# ============================================================

sobj <- NormalizeData(sobj, verbose = FALSE)
sobj <- FindVariableFeatures(sobj, nfeatures = 2000, verbose = FALSE)
sobj <- ScaleData(sobj, verbose = FALSE)
sobj <- RunPCA(sobj, npcs = 50, verbose = FALSE)

# Elbow plot → dims 결정
ElbowPlot(sobj, ndims = 50)

# ============================================================
# 3. Multi-resolution clustering → clustree
# ============================================================

dims_use <- 1:20  # ← ElbowPlot 보고 조정

# Harmony integration (sample간 batch correction)
library(harmony)
sobj <- RunHarmony(sobj, group.by.vars = "sample", dims.use = dims_use)

sobj <- FindNeighbors(sobj, reduction = "harmony", dims = dims_use, verbose = FALSE)

sobj <- RunUMAP(sobj, reduction = "harmony", dims = dims_use, verbose = FALSE)

res_use <- 2
sobj <- FindClusters(sobj, resolution = res_use, verbose = FALSE)

# ============================================================
# 4. Resolution 선택 후 시각화
# ============================================================

Idents(sobj) <- paste0("RNA_snn_res.", res_use)

# UMAP + cluster labels
DimPlot(sobj, label = TRUE, label.size = 4, repel = TRUE) + NoLegend() +
  labs(title = paste0(ds_name, " — res ", res_use))

DimPlot(sobj, label = TRUE, label.size = 4, repel = TRUE, split.by = "condition") + NoLegend() +
  labs(title = paste0(ds_name, " — res ", res_use))

# ============================================================
# 5. Marker gene visualization
# ============================================================

markers_in_data <- intersect(all_markers, rownames(sobj))

# DotPlot
DotPlot(sobj, features = markers_in_data, cluster.idents = TRUE) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8)) +
  labs(title = paste0(ds_name, " — res ", res_use))

# FeaturePlot (주요 markers)
FeaturePlot(sobj, features = c("Myh2", "Myh1", "Myh4"),
            ncol = 3, pt.size = 0.1, order = TRUE)
FeaturePlot(sobj, features = c("Cidec", "Spp1"),
            ncol = 2, pt.size = 0.1, order = TRUE)
FeaturePlot(sobj, features = c("Rgs5", "Acta1"),
            ncol = 2, pt.size = 0.1, order = TRUE)
# FeaturePlot (주요 markers)
FeaturePlot(sobj, features = c("Tmem140", "Fbxo32", "Trim63"),
            ncol = 3, pt.size = 0.1, order = TRUE, split.by = "condition")
DotPlot(sobj, features = c("Myh2", "Myh1", "Myh4", "Tmem140", "Fbxo32", "Trim63"), cluster.idents = TRUE) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8)) +
  labs(title = paste0(ds_name, " — res ", res_use))

FeaturePlot(sobj, features = all_markers[1:19],
            ncol = 4, pt.size = 0.1, order = TRUE)

# ============================================================
# 8. Annotation 적용
# ============================================================

# 예시: cluster 번호 → cell type 매핑
annotation <- c(
  "5" = "Type IIA",
  "10" = "Type IIA",
  "13" = "Type IIX",
  "4" = "Type IIX",
  "9" = "Type IIX",
  "11" = "Type IIX",
  "3" = "Type IIB",
  "7" = "Type IIB",
  "6" = "Catabolic",
  "2" = "Catabolic",
  "1" = "Catabolic",
  "0" = "Catabolic",
  "12" = "Catabolic",
  "14" = "Catabolic",
  "22" = "NMJ",
  "15" = "MTJ",
  "19" = "Pericyte",
  "20" = "MAC",
  "23" = "Tenocyte",
  "24" = "LymphEC",
  "16" = "EC",
  "18" = "MuSC",
  "8" = "FB",
  "21" = "FB",
  "17" = "FB"
)
sobj$celltype = "Unclassified"
sobj$celltype <- as.character(annotation[as.character(Idents(sobj))])
DimPlot(sobj, label = TRUE, label.size = 4, repel = TRUE, group.by = "celltype") + NoLegend() +
  labs(title = paste0(ds_name, " — res ", res_use))


# ============================================================
# 10. 저장
# ============================================================

# 최종 annotated object 저장
saveRDS(sobj, file.path(out_dir, paste0(ds_name, "_annotated.rds")))
# sobj = readRDS(file.path(out_dir, paste0(ds_name, "_annotated.rds")))
