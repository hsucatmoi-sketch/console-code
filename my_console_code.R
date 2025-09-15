install.packages("ggpubr")
install.packages("ggpubr")
library(ggpubr)
library(ggplot2)
library(ggpubr)
ggviolin(
apc_df_q1q4,
x = "group", y = "score",
fill = "group", palette = c("#E64B35", "#00A087"),
add = "jitter",
ylab = "APC Score",
xlab = "",
legend = "none"
) +
stat_compare_means(method = "wilcox.test", label = "p.format")
ggviolin(
apc_df_q1q4,
x = "group", y = "score",
fill = "group", palette = c("#E64B35", "#00A087"),
add = "jitter",
ylab = "APC Score",
xlab = "",
legend = "none"
) +
stat_compare_means(
method = "wilcox.test",
label = "p.format",
comparisons = list(c("MYADM_high", "MYADM_low"))
)
write.table(apc_genes, file = "apc_score_genes.txt", quote = FALSE, row.names = FALSE, col.names = FALSE)
getwd()
apc_score_genes.txt
cat(apc_genes, sep = "\n")
write.table(apc_genes,
file = "~/Desktop/apc_score_genes.txt",
quote = FALSE, row.names = FALSE, col.names = FALSE)
apc_genes <- read.table("apc_score_genes.txt", header = FALSE, stringsAsFactors = FALSE)[,1]
genes_present <- apc_genes[apc_genes %in% rownames(seurat_obj)]
seurat_obj <- AddModuleScore(
object = seurat_obj,
features = list(genes_present),
name = "APC_Score"
)
apc_genes <- read.table("apc_score_genes.txt", header = FALSE, stringsAsFactors = FALSE)[,1]
genes_present <- apc_genes[apc_genes %in% rownames(seurat_obj)]
seurat_obj <- AddModuleScore(
object = seurat_obj,
features = list(genes_present),
name = "APC_Score"
)
length(genes_present)
head(genes_present)
library(Seurat)
apc_genes <- read.table("apc_score_genes.txt", header = FALSE, stringsAsFactors = FALSE)[,1]
genes_present <- apc_genes[apc_genes %in% rownames(seurat_obj)]
cat("Matched genes:", length(genes_present), "\n")
seurat_obj <- AddModuleScore(
object = seurat_obj,
features = list(genes_present),
name = "APC_Score"
)
VlnPlot(
seurat_obj,
features = "APC_Score1",
group.by = "MYADM_group",
pt.size = 0.5
)
missing_genes <- setdiff(apc_genes, rownames(seurat_obj))
cat("Missing genes:", length(missing_genes), "\n")
print(missing_genes)
DotPlot(seurat_obj, features = genes_present, group.by = "MYADM_group") + RotatedAxis()
DotPlot(seurat_obj,
features = genes_present,
group.by = "MYADM_group",
idents = c("MYADM_high", "MYADM_low")) +
RotatedAxis()
table(seurat_obj$MYADM_group)
VlnPlot(seurat_obj, features = "MYADM", group.by = "MYADM_group")
DimPlot(seurat_obj, group.by = "seurat_clusters", label = TRUE) +
ggtitle("Clusters with MYADM_high highlighted") +
theme_minimal()
DimPlot(seurat_obj, cells = WhichCells(seurat_obj, expression = MYADM > 1.5),
group.by = "seurat_clusters", cols = "red")
DimPlot(seurat_obj, group.by = "seurat_clusters",
cells.highlight = WhichCells(seurat_obj, expression = MYADM > 1.5),
cols = c("lightgrey", "red")) +
ggtitle("Clusters with MYADM_high highlighted")
quantiles <- quantile(seurat_obj@assays$RNA@data["MYADM", ], probs = c(0.25, 0.75))
myadm_expr <- GetAssayData(seurat_obj, slot = "data")["MYADM", ]
quantiles <- quantile(myadm_expr, probs = c(0.25, 0.75))
seurat_obj$MYADM_quartile <- "Q2Q3"
seurat_obj$MYADM_quartile[myadm_expr <= quantiles[1]] <- "Q1"
seurat_obj$MYADM_quartile[myadm_expr >= quantiles[2]] <- "Q4"
table(seurat_obj$MYADM_quartile)
VlnPlot(seurat_obj, features = "APC_Score1", group.by = "MYADM_quartile", pt.size = 0.5) +
stat_compare_means(method = "wilcox.test",
comparisons = list(c("Q1", "Q4")),
label = "p.format")
myadm_expr <- GetAssayData(seurat_obj, slot = "data")["MYADM", ]
quantiles <- quantile(myadm_expr, probs = c(0.25, 0.75))
seurat_obj$MYADM_quartile <- "Q2Q3"
seurat_obj$MYADM_quartile[myadm_expr < quantiles[1]] <- "Q1"
seurat_obj$MYADM_quartile[myadm_expr > quantiles[2]] <- "Q4"
table(seurat_obj$MYADM_quartile)
VlnPlot(seurat_obj, features = "APC_Score1", group.by = "MYADM_quartile", pt.size = 0.5) +
stat_compare_means(method = "wilcox.test",
comparisons = list(c("Q1", "Q4")),
label = "p.format")
myadm_expr <- GetAssayData(seurat_obj, slot = "data")["MYADM", ]
quantiles <- quantile(myadm_expr, probs = c(0.25, 0.75))
seurat_obj$MYADM_quartile <- "Q2Q3"
seurat_obj$MYADM_quartile[myadm_expr <= quantiles[1]] <- "Q1"
seurat_obj$MYADM_quartile[myadm_expr >= quantiles[2]] <- "Q4"
table(seurat_obj$MYADM_quartile)
myadm_rank <- rank(myadm_expr, ties.method = "random")
cut_points <- quantile(myadm_rank, probs = c(0.25, 0.75))
seurat_obj$MYADM_quartile <- "Q2Q3"
seurat_obj$MYADM_quartile[myadm_rank <= cut_points[1]] <- "Q1"
seurat_obj$MYADM_quartile[myadm_rank >= cut_points[2]] <- "Q4"
table(seurat_obj$MYADM_quartile)
m <- Read10X(data.dir = "/Users/hsutzuyi/Desktop/資料庫處理-2/single cell MQ RNA seq data/解壓縮")
m <- Read10X(data.dir = "/Users/hsuyzuyi/Downloads/scdata/")
library(Seurat)
m <- Read10X(data.dir = "/Users/hsuyzuyi/Downloads/scdata/")
install.packages("Seurat")
library(Seurat)
m <- Read10X(data.dir = "/Users/hsuyzuyi/Downloads/scdata/")
m <- Read10X(data.dir = "/Users/hsutzuyi/Downloads/scdata/")
dim(m)
m[1:5, 1:5]
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
seu <- CreateSeuratObject(
counts = m,
project = "scRNA",
min.cells = 3,
min.features = 200
)
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern="^MT-")
nf <- seu$nFeature_RNA
nc <- seu$nCount_RNA
mt <- seu$percent.mt
nf_lo_q   <- as.numeric(quantile(nf, 0.05, na.rm=TRUE))
nf_lo_mad <- median(nf) - 3*mad(nf)
nf_lo     <- max(200, floor(max(nf_lo_q, nf_lo_mad, na.rm=TRUE)))
nf_hi_q   <- as.numeric(quantile(nf, 0.995, na.rm=TRUE))
nf_hi_mad <- median(nf) + 3*mad(nf)
nf_hi     <- ceiling(min(nf_hi_q, nf_hi_mad, na.rm=TRUE))
nc_hi_q   <- as.numeric(quantile(nc, 0.995, na.rm=TRUE))
nc_hi_mad <- median(nc) + 3*mad(nc)
nc_hi     <- ceiling(min(nc_hi_q, nc_hi_mad, na.rm=TRUE))
mt_hi <- 12
cat(sprintf("[建議] nFeature_RNA: >= %d 且 <= %d；nCount_RNA <= %d；percent.mt <= %d%%\n",
nf_lo, nf_hi, nc_hi, mt_hi))
VlnPlot(seu, features=c("nFeature_RNA","nCount_RNA","percent.mt"), ncol=3, pt.size=0)
seu <- subset(seu, subset =
nFeature_RNA >= nf_lo &
nFeature_RNA <= nf_hi &
nCount_RNA   <= nc_hi &
percent.mt   <= mt_hi
)
VlnPlot(seu, features=c("nFeature_RNA","nCount_RNA","percent.mt"), ncol=3, pt.size=0)
n_before <- ncol(seu)
n_after  <- ncol(seu)
c(n_before = n_before, n_after = n_after, kept_ratio = n_after/n_before)
FeatureScatter(seu, feature1="nCount_RNA", feature2="nFeature_RNA")
FeatureScatter(seu, feature1="percent.mt", feature2="nCount_RNA")
seu_loose <- subset(seu, subset =
nFeature_RNA >= 500 & percent.mt <= 15
)
c(n_after = ncol(seu), n_loose = ncol(seu_loose))
VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
seu <- subset(seu, subset = nFeature_RNA >= 500 & nFeature_RNA <= 6000 & percent.mt <= 10)
c(n_after = ncol(seu), n_loose = ncol(seu_loose))
FeatureScatter(seu, feature1="nCount_RNA", feature2="nFeature_RNA") +
FeatureScatter(seu, feature1="percent.mt", feature2="nCount_RNA")
VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
library(Seurat)
DefaultAssay(seu) <- "RNA"
seu <- NormalizeData(seu, normalization.method = "LogNormalize",
scale.factor = 1e4, verbose = FALSE)
seu <- FindVariableFeatures(seu, selection.method = "vst",
nfeatures = 2000, verbose = FALSE)
seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
seu <- RunPCA(seu, features = VariableFeatures(seu), verbose = FALSE)
use.dims <- 1:30
seu <- FindNeighbors(seu, dims = use.dims)
seu <- FindClusters(seu, resolution = 0.6)
seu <- RunUMAP(seu, dims = use.dims)
DimPlot(seu, reduction = "umap", label = TRUE)
ElbowPlot(seu)
seu <- JackStraw(seu, num.replicate = 100)
seu <- ScoreJackStraw(seu, dims = 1:20)
JackStrawPlot(seu, dims = 1:20)
library(Seurat)
library(patchwork)
set.seed(1234)
run_once <- function(obj, dims_use, res = 0.6, title_prefix = "") {
obj <- FindNeighbors(obj, dims = dims_use, verbose = FALSE)
obj <- FindClusters(obj, resolution = res, verbose = FALSE)
obj <- RunUMAP(obj, dims = dims_use, verbose = FALSE)
p <- DimPlot(obj, reduction = "umap", label = TRUE) +
ggplot2::ggtitle(sprintf("%s PC %d–%d | res=%.2f | k=%d",
title_prefix, min(dims_use), max(dims_use), res,
length(levels(Idents(obj)))))
return(list(obj=obj, plot=p))
}
dims_list <- list(`PC1-10`=1:10, `PC1-15`=1:15, `PC1-20`=1:20)
res_val   <- 0.6
out_10 <- run_once(seu, dims_list[[1]], res=res_val, title_prefix="A")
out_15 <- run_once(seu, dims_list[[2]], res=res_val, title_prefix="B")
out_20 <- run_once(seu, dims_list[[3]], res=res_val, title_prefix="C")
(out_10$plot | out_15$plot) / out_20$plot
markers <- FindAllMarkers(seu, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
head(markers)
top10 <- markers %>% group_by(cluster) %>% top_n(10, avg_log2FC)
library(dplyr)
markers_clean <- markers %>%
filter(!grepl("^MT-", gene),!grepl("^RPL|^RPS", gene))
top10 <- markers_clean %>%
group_by(cluster) %>%
slice_max(order_by = avg_log2FC, n = 10) %>%
ungroup()
feat <- unique(top10$gene)
DoHeatmap(seu, features = feat)
DotPlot(seu, features = feat) + RotatedAxis()
DotPlot(seu, features = c("CSF1R","CD68","MRC1","LST1","HLA-DRA","HLA-DRB1","B2M","TAP1","TAP2","CD74")) +
RotatedAxis()
length(unique(Idents(seu)))
seu@graphs
seu@meta.data$seurat_clusters %>% table()
use.dims <- 1:10
seu <- FindNeighbors(seu, dims = use.dims)
seu <- FindClusters(seu, resolution = 0.6)
seu <- RunUMAP(seu, dims = use.dims)
DimPlot(seu, reduction = "umap", label = TRUE)
DotPlot(seu, features = c("CD14", "LYZ", "CD68", "CSF1R", "MRC1", "HLA-DRA")) + RotatedAxis()
top_markers <- markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
DoHeatmap(seu, features = top_markers$gene) + NoLegend()
FeaturePlot(seu, features = "MYADM")
VlnPlot(seu, features = "MYADM", group.by = "seurat_clusters")
FeaturePlot(seu, features = "MYADM")
myadm_expr <- FetchData(seu, vars = "MYADM")[,1]
seu$MYADM_group <- cut(myadm_expr,
breaks = quantile(myadm_expr, probs = c(0, 0.25, 0.75, 1)),
labels = c("Q1_low","Q2_mid","Q3_mid","Q4_high"),
include.lowest = TRUE)
myadm_expr <- FetchData(seu, vars = "MYADM")[,1]
brks <- unique(quantile(myadm_expr, probs = c(0, 0.25, 0.75, 1)))
seu$MYADM_group <- cut(myadm_expr,
breaks = brks,
labels = c("Low","Mid","High")[1:(length(brks)-1)],
include.lowest = TRUE)
table(seu$MYADM_group)
myadm <- FetchData(seu, "MYADM")[,1]
q <- quantile(myadm, c(0.25, 0.75), na.rm = TRUE)
if (q[1] == q[2]) q <- quantile(myadm, c(0.20, 0.80), na.rm = TRUE)
grp <- rep("mid", length(myadm))
grp[myadm <= q[1]] <- "MYADM_low"
grp[myadm >= q[2]] <- "MYADM_high"
seu$MYADM_group <- factor(grp, levels = c("MYADM_low","mid","MYADM_high"))
table(seu$MYADM_group)
x <- FetchData(seu, "MYADM")[,1]
summary(x); table(x == 0); length(unique(x))
x <- FetchData(seu, "MYADM")[,1]
r <- rank(x, ties.method = "average")
qr <- quantile(r, c(0.25, 0.75))
grp <- rep("mid", length(r))
grp[r <= qr[1]] <- "MYADM_low"
grp[r >= qr[2]] <- "MYADM_high"
seu$MYADM_group <- factor(grp, levels = c("MYADM_low","mid","MYADM_high"))
table(seu$MYADM_group)
VlnPlot(seu, features = "MYADM", group.by = "MYADM_group", pt.size = 0)
x <- FetchData(seu, "MYADM")[,1]
grp <- ifelse(x == 0, "MYADM_zero", NA)
nz <- which(x > 0)
q  <- quantile(x[nz], c(0.25, 0.75))
grp[nz] <- "mid"
grp[nz][x[nz] <= q[1]] <- "MYADM_low"
grp[nz][x[nz] >= q[2]] <- "MYADM_high"
seu$MYADM_group <- factor(grp, levels = c("MYADM_zero","MYADM_low","mid","MYADM_high"))
table(seu$MYADM_group)
VlnPlot(seu, features = "MYADM", group.by = "MYADM_group", pt.size = 0)
grep("MYADM", rownames(seu), value = TRUE)
expr_myadm <- FetchData(seu, vars = "MYADM")[,1]
expr_nonzero <- expr_myadm[expr_myadm > 0]
q1 <- quantile(expr_nonzero, 0.25)
q4 <- quantile(expr_nonzero, 0.75)
seu$MYADM_group <- "Mid"
seu$MYADM_group[expr_myadm <= q1 & expr_myadm > 0] <- "MYADM_low"
seu$MYADM_group[expr_myadm >= q4] <- "MYADM_high"
seu$MYADM_group[expr_myadm == 0]  <- "Zero"   # 零表達單獨留一組（可視需要丟掉）
table(seu$MYADM_group)
expr_myadm <- FetchData(seu, vars = "MYADM")[,1]
seu$MYADM_group <- ifelse(expr_myadm == 0, "Zero", NA)
expr_nonzero <- expr_myadm[expr_myadm > 0]
q1 <- quantile(expr_nonzero, 0.25)
q4 <- quantile(expr_nonzero, 0.75)
seu$MYADM_group[expr_myadm > 0 & expr_myadm <= q1] <- "MYADM_low"
seu$MYADM_group[expr_myadm > 0 & expr_myadm >= q4] <- "MYADM_high"
seu$MYADM_group <- factor(seu$MYADM_group,
levels = c("Zero","MYADM_low","MYADM_high"))
table(seu$MYADM_group, useNA="ifany")
library(fgsea)
install.packages("fgsea")
library(fgsea)
if (!requireNamespace("BiocManager", quietly = TRUE))
install.packages("BiocManager")
BiocManager::install("fgsea")
library(fgsea)
library(fgsea)
DefaultAssay(seu) <- "RNA"
mhci_gmt  <- gmtPathways("/Users/hsutzuyi/Downloads/APC/REACTOME_CLASS_I_MHC_MEDIATED_ANTIG_PROCESSING_PRESENTATION.v2025.1.Hs.gmt")
mhci_gmt <- gmtPathways(file.choose())
mhcii_gmt <- gmtPathways(file.choose())
genes_mhci_raw  <- unname(mhci_gmt[[1]])
genes_mhcii_raw <- unname(mhcii_gmt[[1]])
genes_mhci  <- intersect(toupper(genes_mhci_raw),  rownames(seu))
genes_mhcii <- intersect(toupper(genes_mhcii_raw), rownames(seu))
cat(sprintf("Matched — MHC-I: %d genes, MHC-II: %d genes\n",
length(genes_mhci), length(genes_mhcii)))
DefaultAssay(seu) <- "RNA"
seu <- AddModuleScore(seu, features = list(genes_mhci),  name = "MHC_I")
seu <- AddModuleScore(seu, features = list(genes_mhcii), name = "MHC_II")
seu_lh <- subset(seu, subset = MYADM_group %in% c("MYADM_low","MYADM_high"))
VlnPlot(seu_lh, features = c("MHC_I1","MHC_II1"),
group.by = "MYADM_group", pt.size = 0)
wilcox.test(MHC_I1  ~ MYADM_group, data = seu_lh@meta.data)
wilcox.test(MHC_II1 ~ MYADM_group, data = seu_lh@meta.data)
genes_mhc <- union(genes_mhci, genes_mhcii)
seu <- AddModuleScore(seu, features = list(genes_mhc), name = "MHC_total")
VlnPlot(seu, features = "MHC_total1", group.by = "MYADM_group", pt.size = 0)
wilcox.test(MHC_total1 ~ MYADM_group, data = seu@meta.data)
seu_lh <- subset(seu, subset = MYADM_group %in% c("MYADM_low","MYADM_high"))
seu_lh$MYADM_group <- droplevels(seu_lh$MYADM_group)
table(seu_lh$MYADM_group)
colnames(seu_lh@meta.data)[grepl("MHC_total", colnames(seu_lh@meta.data))]
wilcox.test(MHC_total1 ~ MYADM_group, data = seu_lh@meta.data)
VlnPlot(seu_lh, features = "MHC_total1", group.by = "MYADM_group", pt.size = 0)
if (!requireNamespace("ggpubr", quietly = TRUE)) install.packages("ggpubr")
library(ggplot2)
library(ggpubr)
seu_lh <- subset(seu, subset = MYADM_group %in% c("MYADM_low","MYADM_high"))
seu_lh$MYADM_group <- droplevels(seu_lh$MYADM_group)
seu_lh$MYADM_group <- factor(seu_lh$MYADM_group, levels = c("MYADM_low","MYADM_high"))
df <- FetchData(seu_lh, vars = c("MYADM_group","MHC_total1"))
colnames(df) <- c("group","score")
p <- ggplot(df, aes(x = group, y = score, fill = group)) +
geom_violin(trim = FALSE, scale = "width", color = NA) +
geom_boxplot(width = 0.15, outlier.shape = NA, color = "black") +
stat_summary(fun = median, geom = "point", size = 2, color = "white") +
stat_compare_means(
comparisons = list(c("MYADM_low","MYADM_high")),
method = "wilcox.test",
label = "p.format",
tip.length = 0.01
) +
labs(x = NULL, y = "APC score (MHC I ∪ II)", title = "MHC_total1") +
scale_fill_manual(values = c("MYADM_low" = "#F8766D", "MYADM_high" = "#00BFC4")) +
theme_classic(base_size = 12) +
theme(legend.position = "none")
print(p)
if (!requireNamespace("effsize", quietly = TRUE)) install.packages("effsize")
library(effsize)
cliff.delta(score ~ group, data = df)
library(dplyr)
df_summary <- df %>%
group_by(Identity) %>%
summarise(
mean = mean(APC_score),
sem = sd(APC_score)/sqrt(n())  # SEM = SD / sqrt(n)
)
colnames(df)
head(df)
library(dplyr)
df_summary <- df %>%
group_by(group) %>%
summarise(
mean = mean(score),
sem  = sd(score)/sqrt(n())   # SEM = SD / sqrt(n)
)
df_summary
library(ggplot2)
ggplot(df_summary, aes(x = group, y = mean, fill = group)) +
geom_bar(stat = "identity", width = 0.6, color = "black") +
geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem),
width = 0.2, size = 0.8) +
ylab("APC score (mean ± SEM)") +
theme_minimal() +
theme(
legend.position = "none",axis.title.x = element_blank()   # 移除 X 軸標題
)
pval <- t.test(score ~ group, data = df)$p.value
ggplot(df_summary, aes(x = group, y = mean, fill = group)) +
geom_bar(stat = "identity", width = 0.6, color = "black") +
geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem),
width = 0.2, size = 0.8) +
ylab("APC score (mean ± SEM)") +
theme_minimal() +
theme(
legend.position = "none",
axis.title.x = element_blank()
) +
annotate("text", x = 1.5, y = max(df_summary$mean + df_summary$sem) + 0.01,
label = paste0("p = ", signif(pval, 3)))
colnames(seu@meta.data)
Idents(seu) <- "RNA_snn_res.0.6"
DotPlot(seu, features = c("CD14", "CD68", "CD163", "B2M", "CD38", "CD19")) + RotatedAxis()
DefaultAssay(seu) <- "RNA"
genes <- c("CD14","CD68","CD163","B2M","CD38","CD19")
expr_range <- range(unlist(lapply(genes, function(g) FetchData(seu, g)[,1])),
na.rm = TRUE)
library(ggplot2)
plist <- FeaturePlot(
seu, features = genes, reduction = "umap",
cols = c("grey90", "royalblue"),order = TRUE, pt.size = 0.6,
combine = FALSE)
plist <- lapply(seq_along(plist), function(i){
plist[[i]] +
ggtitle(genes[i]) +
scale_color_gradient(limits = expr_range, low = "grey90", high = "royalblue") +
theme_void(base_size = 12) +theme(
plot.title = element_text(hjust = 0.5, face = "bold"),
legend.title = element_blank()
)
})
library(patchwork)panel <- wrap_plots(plist, ncol = 2) +
library(patchwork)
panel <- wrap_plots(plist, ncol = 2) +
plot_annotation(title = "hESC-iMAC", theme = theme(
plot.title = element_text(hjust = 0.5, size = 16, face = "bold")
))
panel
ggsave("UMAP_feature_panel.png", panel, width = 8, height = 10, dpi = 300)
stopifnot("percent.mt" %in% colnames(seu@meta.data))
df_mt <- data.frame(percent_mt = seu$percent.mt)
cut10 <- 10
cut12 <- 12
n_total <- nrow(df_mt)
n_le10  <- sum(df_mt$percent_mt <= cut10, na.rm = TRUE)
n_10_12 <- sum(df_mt$percent_mt > cut10 & df_mt$percent_mt <= cut12, na.rm = TRUE)
n_gt12  <- sum(df_mt$percent_mt > cut12, na.rm = TRUE)
cat(sprintf("Total = %d | ≤10%%: %d (%.1f%%) | 10–12%%: %d (%.1f%%) | >12%%: %d (%.1f%%)\n",
n_total,
n_le10,  100*n_le10/n_total,
n_10_12, 100*n_10_12/n_total,
n_gt12,  100*n_gt12/n_total))
library(ggplot2)
p_hist <- ggplot(df_mt, aes(x = percent_mt)) +
geom_histogram(aes(y = after_stat(density)), bins = 40, fill = "grey80", color = "grey40") +
geom_density(linewidth = 0.8, na.rm = TRUE) +
geom_vline(xintercept = cut10, linetype = "dashed", linewidth = 0.7) +
geom_vline(xintercept = cut12, linetype = "dotted", linewidth = 0.7) +
annotate("text", x = cut10, y = Inf, vjust = 1.5, label = "10% (used)", fontface = "bold") +
annotate("text", x = cut12, y = Inf, vjust = 1.5, label = "12% (suggested)") +
labs(x = "Mitochondrial % (percent.mt)", y = "Density",
title = "Distribution of percent.mt with 10% and 12% cutoffs") +
theme_classic(base_size = 12)
print(p_hist)
ggsave("QC_percent_mt_hist_density.png", p_hist, width = 6.5, height = 4.2, dpi = 300)
p_vln <- VlnPlot(seu, features = "percent.mt", pt.size = 0) +
coord_cartesian(ylim = c(0, 20)) +  # 視覺上拉高一點，避免看起來被切掉
geom_hline(yintercept = cut10, linetype = "dashed") +
geom_hline(yintercept = cut12, linetype = "dotted") +
ggtitle("percent.mt (violin) with 10% / 12% cut lines")
print(p_vln)
ggsave("QC_percent_mt_violin.png", p_vln, width = 4.8, height = 4.8, dpi = 300)
Idents(seu) <- "seurat_clusters"
p_vln_by_cluster <- VlnPlot(seu, features = "percent.mt", group.by = "seurat_clusters", pt.size = 0) +
coord_cartesian(ylim = c(0, 20)) +
geom_hline(yintercept = cut10, linetype = "dashed") +
geom_hline(yintercept = cut12, linetype = "dotted") +
ggtitle("percent.mt by cluster (with 10% / 12% lines)")
print(p_vln_by_cluster)
ggsave("QC_percent_mt_by_cluster.png", p_vln_by_cluster, width = 7.5, height = 4.8, dpi = 300)
VlnPlot(obj_afterQC, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"))
cand <- Filter(function(x) inherits(get(x), "Seurat"), ls())
cand
ncol(seu)
summary(seu$percent.mt)
range(seu$nFeature_RNA); range(seu$nCount_RNA)
max(seu$percent.mt)
VlnPlot(seu, features = c("nFeature_RNA","nCount_RNA","percent.mt"),
pt.size = 0, ncol = 3)
r1 <- cor(seu$nCount_RNA, seu$nFeature_RNA, method="spearman", use="pairwise.complete.obs")
FeatureScatter(seu, feature1="nCount_RNA", feature2="nFeature_RNA") +
ggplot2::ggtitle(sprintf("rho = %.2f", r1))
r2 <- cor(seu$percent.mt, seu$nCount_RNA, method="spearman", use="pairwise.complete.obs")
FeatureScatter(seu, feature1="percent.mt", feature2="nCount_RNA") +
ggplot2::ggtitle(sprintf("rho = %.2f", r2))
library(dplyr)
seu@meta.data %>%
group_by(seurat_clusters) %>%
summarise(nFeature_med = median(nFeature_RNA),
nCount_med   = median(nCount_RNA),
mt_med       = median(percent.mt),
mt_p90       = quantile(percent.mt, 0.9))
savehistory("my_analysis.Rhistory")
save(seu, file = "seu_afterQC.RData")
savehistory("my_scRNA_analysis.Rhistory")
source("scRNA_pipeline.R")
getwd()
list.files()
source("scRNA_pipeline.R")
list.files()
apc_genes <- readLines("apc_score_genes.txt")
print(apc_genes)
apc_genes_list <- list(apc_genes)
savehistory("my_console_history.Rhistory")
