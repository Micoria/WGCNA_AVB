
## ---------- Paths & basic setup ----------
project_dir   <- "/Users/micoria/Documents/research_projects/WGCNA"
dataset_name  <- "SRP140558"
setwd(project_dir)

plots_dir   <- file.path(project_dir, "plots")
results_dir <- file.path(project_dir, "results")
data_dir    <- file.path(project_dir, "data", dataset_name)
dir.create(plots_dir,   showWarnings = FALSE, recursive = TRUE)
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

data_file     <- file.path(data_dir, paste0(dataset_name, ".tsv"))
metadata_file <- file.path(data_dir, paste0("metadata_", dataset_name, ".tsv"))
stopifnot(file.exists(data_file), file.exists(metadata_file))

set.seed(1234)
options(stringsAsFactors = FALSE)

## ---------- Packages (Bioc first) ----------
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

pkgs_bioc <- c("DESeq2", "ComplexHeatmap", "preprocessCore", "impute")
for (p in pkgs_bioc) {
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, update = FALSE, ask = FALSE)
}

pkgs_cran <- c("WGCNA", "ggplot2", "ggforce", "readr", "dplyr", "tibble", "stringr", "circlize", "limma")
for (p in pkgs_cran) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(WGCNA)
  library(ggplot2)
  library(ggforce)
  library(readr)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(ComplexHeatmap)
  library(limma)
})

allowWGCNAThreads()
cor <- WGCNA::cor  

## ---------- Load & basic filtering ----------
metadata <- readr::read_tsv(metadata_file)
counts   <- readr::read_tsv(data_file) %>% tibble::column_to_rownames("Gene")


stopifnot(all(metadata$refinebio_accession_code %in% colnames(counts)))
counts <- counts %>% dplyr::select(metadata$refinebio_accession_code)
stopifnot(isTRUE(all.equal(colnames(counts), metadata$refinebio_accession_code)))


counts <- round(as.matrix(counts))
keep_gene <- rowSums(counts) >= 50
counts <- counts[keep_gene, , drop = FALSE]
message("Genes kept after total-count ≥50: ", nrow(counts))


metadata <- metadata %>%
  mutate(
    time_point = case_when(
      str_detect(refinebio_title, "_AV_") ~ "acute illness",
      str_detect(refinebio_title, "_CV_") ~ "recovering",
      TRUE ~ NA_character_
    ),
    time_point = factor(time_point, levels = c("acute illness", "recovering"))
  )
if (any(is.na(metadata$time_point))) {
  bad <- which(is.na(metadata$time_point))
  warning("Samples with undefined time_point removed: ",
          paste(metadata$refinebio_accession_code[bad], collapse = ", "))
  metadata <- metadata[-bad, , drop = FALSE]
  counts   <- counts[, metadata$refinebio_accession_code, drop = FALSE]
}

## ---------- VST ----------
dds <- DESeqDataSetFromMatrix(countData = counts, colData = metadata, design = ~ 1)
dds_norm <- vst(dds, blind = TRUE)

expr_gxs <- assay(dds_norm)                 # genes x samples
nz_var   <- apply(expr_gxs, 1, var) > 0     
expr_gxs <- expr_gxs[nz_var, , drop = FALSE]

## ---------- datExpr (samples x genes) & QC ----------
datExpr0 <- t(expr_gxs) %>% as.data.frame()   # samples x genes

# QC
gsg <- goodSamplesGenes(datExpr0, verbose = 3)
if (!gsg$allOK) {
  datExpr0 <- datExpr0[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
  metadata <- metadata[gsg$goodSamples, , drop = FALSE]
}

#sample Tree
sampleTree0 <- hclust(dist(datExpr0), method = "average")
pdf(file.path(plots_dir, "01_sample_clustering.pdf"), 8, 6)
plot(sampleTree0, main = "Sample clustering (diagnostic)", sub = "", xlab = "")
dev.off()

# PCA
pca0 <- prcomp(datExpr0, scale. = TRUE)
pdat0 <- data.frame(PC1 = pca0$x[,1], PC2 = pca0$x[,2],
                    time_point = metadata$time_point,
                    sample = rownames(metadata))
gp <- ggplot(pdat0, aes(PC1, PC2, color = time_point)) +
  geom_point(size = 2) + theme_classic() + ggtitle("PCA of samples (diagnostic)")
ggsave(file.path(plots_dir, "02_PCA_diagnostic.png"), gp, width = 6, height = 4, dpi = 300)

## ---------- Soft-threshold pick with "saturation" rule ----------
sft <- pickSoftThreshold(datExpr0, dataIsExpr = TRUE, corFnc = cor, networkType = "signed")

sft_df <- as.data.frame(sft$fitIndices) %>%
  dplyr::arrange(Power) %>%
  dplyr::mutate(
    model_fit = -sign(slope) * SFT.R.sq,      
    delta     = c(NA, diff(model_fit))        
  )

r2_thresh  <- 0.80       
slope_tol  <- 0.01       
consec_n   <- 2          
min_mean_k <- ifelse(ncol(datExpr0) > 50, 50, 10)  

choose_power <- function(df, r2_thresh, slope_tol, consec_n, min_mean_k){
  cand <- df[df$model_fit >= r2_thresh & df$mean.k. >= min_mean_k, , drop = FALSE]
  if (nrow(cand) > 0){
    for (pw in cand$Power){
      i <- which(df$Power == pw)
      j <- min(nrow(df), i + consec_n)
      deltas <- df$delta[i:j]
      if (all(!is.na(deltas)) && all(abs(deltas) <= slope_tol)) return(pw)
    }
    return(min(cand$Power))
  }
  cand2 <- df[df$model_fit >= r2_thresh, , drop = FALSE]
  if (nrow(cand2) > 0) return(min(cand2$Power))
  return(df$Power[which.max(df$model_fit)])
}

power <- choose_power(sft_df, r2_thresh, slope_tol, consec_n, min_mean_k)
message("Chosen soft-threshold power = ", power,
        " (R^2 saturation ≥ ", r2_thresh, ", mean.k. ≥ ", min_mean_k, ")")

p_sft <- ggplot(sft_df, aes(Power, model_fit, label = Power)) +
  geom_line() + geom_point() +
  geom_text(nudge_y = 0.05, size = 3) +
  geom_hline(yintercept = r2_thresh, col = "red") +
  geom_vline(xintercept = power, linetype = 2) +
  ylim(c(min(sft_df$model_fit), 1.05)) +
  xlab("Soft Threshold (power)") +
  ylab("Scale Free Topology Model Fit, signed R^2") +
  ggtitle("Scale independence (with chosen power)") +
  theme_classic()
ggsave(file.path(plots_dir, "03_scale_independence.png"), p_sft, width = 6, height = 4, dpi = 300)

p_k <- ggplot(sft_df, aes(Power, mean.k.)) +
  geom_line() + geom_point() +
  geom_vline(xintercept = power, linetype = 2) +
  geom_hline(yintercept = min_mean_k, linetype = 3) +
  xlab("Soft Threshold (power)") + ylab("Mean connectivity (k)") +
  ggtitle("Mean connectivity vs power") +
  theme_classic()
ggsave(file.path(plots_dir, "03_mean_connectivity.png"), p_k, width = 6, height = 4, dpi = 300)

readr::write_tsv(sft_df, file.path(results_dir, "sft_fit_indices.tsv"))

## ---------- Network construction & module detection ----------
bwnet <- blockwiseModules(
  datExpr0,
  power = power,
  networkType = "signed",
  TOMType = "signed",
  corType = "pearson",
  maxPOutliers = 1,
  numericLabels = TRUE,
  randomSeed = 1234,
  verbose = 3
)

saveRDS(bwnet, file = file.path(results_dir, paste0(dataset_name, "_wgcna_results.rds")))

MEs <- bwnet$MEs
stopifnot(isTRUE(all.equal(metadata$refinebio_accession_code, rownames(MEs))))
readr::write_tsv(
  MEs %>% tibble::rownames_to_column("sample"),
  file.path(results_dir, paste0(dataset_name, "_module_eigengenes.tsv"))
)

gene_module_key <- tibble::enframe(bwnet$colors, name = "gene", value = "module") %>%
  mutate(module = paste0("ME", module))
readr::write_tsv(gene_module_key, file.path(results_dir, paste0(dataset_name, "_gene_to_module.tsv")))

## ---------- Module–trait association (limma on MEs) ----------
design <- model.matrix(~ metadata$time_point)   # 截距+组别
fit <- lmFit(t(MEs), design) %>% eBayes()
stats_df <- limma::topTable(fit, coef = 2, number = ncol(MEs)) %>%
  tibble::rownames_to_column("module") %>%
  arrange(P.Value)
readr::write_tsv(stats_df, file.path(results_dir, paste0(dataset_name, "_module_trait_limma.tsv")))

## ---------- Example ME boxplots (Top-1 & all MEs optional) ----------
# Top module
top1_mod <- stats_df$module[1]
MEs_long <- MEs %>%
  as.data.frame() %>%
  tibble::rownames_to_column("sample") %>%
  inner_join(metadata %>% dplyr::select(refinebio_accession_code, time_point),
             by = c("sample" = "refinebio_accession_code"))

plot_me_box <- function(df, me_name) {
  ggplot(df, aes(time_point, .data[[me_name]], color = time_point)) +
    geom_boxplot(width = 0.25, outlier.shape = NA) +
    ggforce::geom_sina(maxwidth = 0.3, size = 1.8) +
    xlab("time_point") + ylab(me_name) + theme_classic() +
    ggtitle(paste0(me_name, " by group"))
}

p_top1 <- plot_me_box(MEs_long, top1_mod)
ggsave(file.path(plots_dir, paste0("04_ME_boxplot_", top1_mod, ".png")),
       p_top1, width = 6, height = 4, dpi = 300)


## ---------- ComplexHeatmap for significant modules ----------
# choose top N significant modules to plot heatmaps
topN <- min(3, nrow(stats_df))
sig_modules <- stats_df$module[seq_len(topN)]

make_module_heatmap <- function(module_name,
                                expression_mat_sxg = datExpr0,  # samples x genes
                                metadata_df = metadata,
                                gene_module_key_df = gene_module_key,
                                module_eigengenes_df = MEs) {
  
  col_annot_df <- metadata_df %>%
    dplyr::select(refinebio_accession_code, time_point, refinebio_subject) %>%
    inner_join(module_eigengenes_df %>% as.data.frame() %>%
                 tibble::rownames_to_column("refinebio_accession_code") %>%
                 dplyr::select(refinebio_accession_code, all_of(module_name)),
               by = "refinebio_accession_code") %>%
    arrange(time_point, refinebio_subject) %>%
    tibble::column_to_rownames("refinebio_accession_code")
  
  col_annot <- ComplexHeatmap::HeatmapAnnotation(
    time_point = col_annot_df$time_point,
    module_eigengene = ComplexHeatmap::anno_barplot(col_annot_df[, module_name, drop = FALSE]),
    col = list(time_point = c("recovering" = "#f1a340", "acute illness" = "#998ec3"))
  )
  
  module_genes <- gene_module_key_df %>%
    filter(module == module_name) %>% pull(gene)
  if (length(module_genes) == 0) {
    warning("No genes for ", module_name); return(NULL)
  }

  mod_mat <- expression_mat_sxg[, module_genes, drop = FALSE] %>% t()
  mod_mat <- mod_mat[, rownames(col_annot_df), drop = FALSE]
  
  mod_mat <- t(scale(t(mod_mat)))
  color_func <- circlize::colorRamp2(c(-2, 0, 2), c("#67a9cf", "#f7f7f7", "#ef8a62"))
  
  ComplexHeatmap::Heatmap(
    mod_mat, name = module_name, col = color_func,
    bottom_annotation = col_annot,
    cluster_columns = FALSE, show_row_names = FALSE, show_column_names = FALSE
  )
}

for (m in sig_modules) {
  hm <- make_module_heatmap(m)
  if (!is.null(hm)) {
    png(file.path(plots_dir, paste0("05_module_heatmap_", m, ".png")),
        width = 1500, height = 1000, res = 200)
    draw(hm)
    dev.off()
  }
}

message("All done. Results in: ", results_dir, " | Plots in: ", plots_dir)

