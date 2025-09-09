setwd("/Users/micoria/Documents/research_projects/WGCNA")

if (!dir.exists("data")) {
  dir.create("data")
}
plots_dir <- "plots"
if (!dir.exists(plots_dir)) {
  dir.create(plots_dir)
}
results_dir <- "results"
if (!dir.exists(results_dir)) {
  dir.create(results_dir)
}
data_dir <- file.path("data/", "SRP140558")
data_file <- file.path(data_dir, "SRP140558.tsv")
metadata_file <- file.path(data_dir, "metadata_SRP140558.tsv")
file.exists(data_file)
file.exists(metadata_file)

if (!("DESeq2" %in% installed.packages())) {
  # Install this package if it isn't installed yet
  BiocManager::install("DESeq2", update = FALSE)
}

if (!("impute" %in% installed.packages())) {
  # Install this package if it isn't installed yet
  BiocManager::install("impute")
}

if (!("WGCNA" %in% installed.packages())) {
  # Install this package if it isn't installed yet
  install.packages("WGCNA")
}

if (!("ggforce" %in% installed.packages())) {
  # Install this package if it isn't installed yet
  install.packages("ggforce")
}

if (!("ComplexHeatmap" %in% installed.packages())) {
  # Install this package if it isn't installed yet
  install.packages("ComplexHeatmap")
}

library(DESeq2)
library(magrittr)
library(WGCNA)
library(ggplot2)

metadata <- readr::read_tsv(metadata_file)
df <- readr::read_tsv(data_file) %>%
  tibble::column_to_rownames("Gene")

df <- df %>%
  dplyr::select(metadata$refinebio_accession_code)

# Check if this is in the same order
all.equal(colnames(df), metadata$refinebio_accession_code)

df <- round(df) %>%
  # The next steps require a data frame and round() returns a matrix
  as.data.frame() %>%
  # Only keep rows that have total counts above the cutoff
  dplyr::filter(rowSums(.) >= 50)

metadata <- metadata %>%
  dplyr::mutate(
    time_point = dplyr::case_when(
      # Create our new variable based on refinebio_title containing AV/CV
      stringr::str_detect(refinebio_title, "_AV_") ~ "acute illness",
      stringr::str_detect(refinebio_title, "_CV_") ~ "recovering"
    ),
    # It's easier for future items if this is already set up as a factor
    time_point = as.factor(time_point)
  )

levels(metadata$time_point)  
# Create a `DESeqDataSet` object
dds <- DESeqDataSetFromMatrix(
  countData = df, # Our prepped data frame with counts
  colData = metadata, # Data frame with annotation for our samples
  design = ~1 # Here we are not specifying a model
)

# Normalize and transform the data in the `DESeqDataSet` object using the `vst()`
# function from the `DESEq2` R package
dds_norm <- vst(dds)

library(WGCNA)
allowWGCNAThreads()
library(SummarizedExperiment)
library(DESeq2)
# 1) 准备 WGCNA 输入: datExpr = samples x genes
expr_mat <- assay(dds_norm)   # genes x samples

datExpr0  <- as.data.frame(t(expr_mat))     # samples x genes

# 可选：先用 WGCNA 的质量检查，去掉全0/NA/常数基因或坏样本
gsg <- goodSamplesGenes(datExpr0, verbose = 3)
gsg$allOK
## returns True, means no outliers
sampleTree0 <- hclust(dist(datExpr0), method = "average")
pdf(file.path(plots_dir, "01_sample_clustering_before_outlier_removal.pdf"), width = 8, height = 6)
plot(sampleTree0, main = "Sample clustering (before outlier removal)", sub = "", xlab = "")
dev.off()
##no outliers

sft <- pickSoftThreshold(datExpr0,
                         dataIsExpr = TRUE,
                         corFnc = cor,
                         networkType = "signed"
)

sft_df <- data.frame(sft$fitIndices) %>%
  dplyr::mutate(model_fit = -sign(slope) * SFT.R.sq)

ggplot(sft_df, aes(x = Power, y = model_fit, label = Power)) +
  # Plot the points
  geom_point() +
  # We'll put the Power labels slightly above the data points
  geom_text(nudge_y = 0.1) +
  # We will plot what WGCNA recommends as an R^2 cutoff
  geom_hline(yintercept = 0.80, col = "red") +
  # Just in case our values are low, we want to make sure we can still see the 0.80 level
  ylim(c(min(sft_df$model_fit), 1.05)) +
  # We can add more sensible labels for our axis
  xlab("Soft Threshold (power)") +
  ylab("Scale Free Topology Model Fit, signed R^2") +
  ggtitle("Scale independence") +
  # This adds some nicer aesthetics to our plot
  theme_classic()
library(WGCNA)
cor <- WGCNA::cor

bwnet <- blockwiseModules(
  datExpr0,
  power = 3,
  networkType = "signed",
  TOMType = "signed",
  corType = "pearson",     # 显式指定相关类型
  maxPOutliers = 1,        # 与 pearson 一起用没问题；用 bicor 时可调如 0.1
  numericLabels = TRUE,
  randomSeed = 1234,
  verbose = 3
)

readr::write_rds(bwnet,
                 file = file.path("results", "SRP140558_wgcna_results.RDS")
)
module_eigengenes <- bwnet$MEs

# Print out a preview
head(module_eigengenes)

all.equal(metadata$refinebio_accession_code, rownames(module_eigengenes))
des_mat <- model.matrix(~ metadata$time_point)
# lmFit() needs a transposed version of the matrix
fit <- limma::lmFit(t(module_eigengenes), design = des_mat)

# Apply empirical Bayes to smooth standard errors
fit <- limma::eBayes(fit)

stats_df <- limma::topTable(fit, number = ncol(module_eigengenes)) %>%
  tibble::rownames_to_column("module")
head(stats_df)
module_21_df <- module_eigengenes %>%
  tibble::rownames_to_column("accession_code") %>%
  # Here we are performing an inner join with a subset of metadata
  dplyr::inner_join(metadata %>%
                      dplyr::select(refinebio_accession_code, time_point),
                    by = c("accession_code" = "refinebio_accession_code")
  )
ggplot(
  module_21_df,
  aes(
    x = time_point,
    y = ME19,
    color = time_point
  )
) +
  # a boxplot with outlier points hidden (they will be in the sina plot)
  geom_boxplot(width = 0.2, outlier.shape = NA) +
  # A sina plot to show all of the individual data points
  ggforce::geom_sina(maxwidth = 0.3) +
  theme_classic()
gene_module_key <- tibble::enframe(bwnet$colors, name = "gene", value = "module") %>%
  # Let's add the `ME` part so its more clear what these numbers are and it matches elsewhere
  dplyr::mutate(module = paste0("ME", module))
gene_module_key %>%
  dplyr::filter(module == "ME21")
readr::write_tsv(gene_module_key,
                 file = file.path("results", "SRP140558_wgcna_gene_to_module.tsv")
)

make_module_heatmap <- function(module_name,
                                expression_mat = datExpr0,
                                metadata_df = metadata,
                                gene_module_key_df = gene_module_key,
                                module_eigengenes_df = module_eigengenes) {
  module_eigengene <- module_eigengenes_df %>%
    dplyr::select(all_of(module_name)) %>%
    tibble::rownames_to_column("refinebio_accession_code")
  
  # Set up column annotation from metadata
  col_annot_df <- metadata_df %>%
    # Only select the treatment and sample ID columns
    dplyr::select(refinebio_accession_code, time_point, refinebio_subject) %>%
    # Add on the eigengene expression by joining with sample IDs
    dplyr::inner_join(module_eigengene, by = "refinebio_accession_code") %>%
    # Arrange by patient and time point
    dplyr::arrange(time_point, refinebio_subject) %>%
    # Store sample
    tibble::column_to_rownames("refinebio_accession_code")
  
  # Create the ComplexHeatmap column annotation object
  col_annot <- ComplexHeatmap::HeatmapAnnotation(
    # Supply treatment labels
    time_point = col_annot_df$time_point,
    # Add annotation barplot
    module_eigengene = ComplexHeatmap::anno_barplot(dplyr::select(col_annot_df, module_name)),
    # Pick colors for each experimental group in time_point
    col = list(time_point = c("recovering" = "#f1a340", "acute illness" = "#998ec3"))
  )
  
  # Get a vector of the Ensembl gene IDs that correspond to this module
  module_genes <- gene_module_key_df %>%
    dplyr::filter(module == module_name) %>%
    dplyr::pull(gene)
  
  # Set up the gene expression data frame
  mod_mat <- expression_mat %>%
    t() %>%
    as.data.frame() %>%
    # Only keep genes from this module
    dplyr::filter(rownames(.) %in% module_genes) %>%
    # Order the samples to match col_annot_df
    dplyr::select(rownames(col_annot_df)) %>%
    # Data needs to be a matrix
    as.matrix()
  
  # Normalize the gene expression values
  mod_mat <- mod_mat %>%
    # Scale can work on matrices, but it does it by column so we will need to
    # transpose first
    t() %>%
    scale() %>%
    # And now we need to transpose back
    t()
  
  # Create a color function based on standardized scale
  color_func <- circlize::colorRamp2(
    c(-2, 0, 2),
    c("#67a9cf", "#f7f7f7", "#ef8a62")
  )
  
  # Plot on a heatmap
  heatmap <- ComplexHeatmap::Heatmap(mod_mat,
                                     name = module_name,
                                     # Supply color function
                                     col = color_func,
                                     # Supply column annotation
                                     bottom_annotation = col_annot,
                                     # We don't want to cluster samples
                                     cluster_columns = FALSE,
                                     # We don't need to show sample or gene labels
                                     show_row_names = FALSE,
                                     show_column_names = FALSE
  )
  
  # Return heatmap
  return(heatmap)
}
library(ComplexHeatmap)
mod_21_heatmap <- make_module_heatmap(module_name = "ME21")
mod_21_heatmap
png(file.path("results", "SRP140558_module_21_heatmap.png"))
mod_21_heatmap
dev.off()

