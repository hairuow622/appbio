#!/usr/bin/env Rscript

# PCA plot, scree plot, sample correlation heatmap and gene heatmap
# from a design file and a raw count matrix.
#
# Steps:
#   1. Keep genes with at least MIN_COUNT reads in as many samples as the
#      smallest group.
#   2. Variance-stabilize the raw counts with DESeq2 (blind to the design).
#      Every plot below uses these log-scale values.
#   3. When a DE table is given, pick the gene set: all, de or nonde.
#      DE genes pass FDR < FDR_CUTOFF and |log2FC| >= MIN_LFC.
#   4. PCA on the TOP_N most variable genes of the set (0 = all of them).
#      Axes show the percent variance and the subtitle shows the
#      no-structure baseline 100% / (samples - 1).
#   5. Gene heatmap of row z-scores, split into up and down genes, with
#      named genes labeled first.
#
# Point and column colors come from the design's color column when present.

# Input sample design. Columns: sample, group and optionally color.
DESIGN_FILE = "design.csv"

# Input raw gene counts. Columns: id, name, one column per sample.
COUNT_FILE = "csv/gene_counts.csv"

# Optional DE table with id, log2FC and FDR columns.
DE_FILE = ""

# Gene set: all, de or nonde. de and nonde need a DE table.
GENE_SET = "all"

# Output prefix. Files are PREFIX_pca.png, PREFIX_scree.png,
# PREFIX_samples.png, PREFIX_heatmap.png and PREFIX_pca.csv.
PREFIX = "results/all"

# Keep genes with at least this many reads in the smallest group.
MIN_COUNT = 10

# DE cutoffs.
FDR_CUTOFF = 0.05
MIN_LFC = 0

# Number of most variable genes used by the PCA. 0 uses every gene.
TOP_N = 500

# Cap the heatmap color scale at this many standard deviations.
Z_LIMIT = 2

# Gene names to label on the heatmap.
N_LABELS = 40

# Skip the gene heatmap.
NO_HEATMAP = FALSE

suppressPackageStartupMessages(library(optparse))

option_list = list(
  make_option(c("-d", "--design_file"), default = DESIGN_FILE, dest = "design_file",
              help = "input sample design [%default]"),
  make_option(c("-c", "--count_file"), default = COUNT_FILE, dest = "count_file",
              help = "input raw gene counts [%default]"),
  make_option(c("-r", "--de_file"), default = DE_FILE, dest = "de_file",
              help = "optional DE table with id, log2FC and FDR columns [%default]"),
  make_option(c("-s", "--set"), default = GENE_SET, dest = "gene_set",
              help = "gene set: all, de or nonde [%default]"),
  make_option(c("-o", "--prefix"), default = PREFIX, dest = "prefix",
              help = "output prefix [%default]"),
  make_option(c("-m", "--mincount"), default = MIN_COUNT, type = "integer", dest = "min_count",
              help = "keep genes with this many reads in the smallest group [%default]"),
  make_option(c("-f", "--fdr"), default = FDR_CUTOFF, type = "double", dest = "fdr",
              help = "FDR cutoff for DE genes [%default]"),
  make_option(c("-l", "--lfc"), default = MIN_LFC, type = "double", dest = "lfc",
              help = "minimum |log2FC| for DE genes [%default]"),
  make_option(c("-t", "--top"), default = TOP_N, type = "integer", dest = "top_n",
              help = "most variable genes used by the PCA, 0 = all [%default]"),
  make_option(c("-z", "--zlimit"), default = Z_LIMIT, type = "double", dest = "z_limit",
              help = "cap the heatmap color scale at this z-score [%default]"),
  make_option(c("-n", "--labels"), default = N_LABELS, type = "integer", dest = "n_labels",
              help = "gene names labeled on the heatmap [%default]"),
  make_option(c("--no_heatmap"), action = "store_true", default = NO_HEATMAP, dest = "no_heatmap",
              help = "skip the gene heatmap")
)
opt = parse_args(OptionParser(option_list = option_list))

if (!opt$gene_set %in% c("all", "de", "nonde")) stop("--set must be all, de or nonde")
if (opt$gene_set != "all" && opt$de_file == "") stop("--set ", opt$gene_set, " needs --de_file")

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(ComplexHeatmap)
  library(grid)
})

cat("#\n# PCA and heatmaps of the gene count matrix\n#\n")

# ---- Design -------------------------------------------------------------

design <- read.csv(opt$design_file, strip.white = TRUE, stringsAsFactors = FALSE)
if (!all(c("sample", "group") %in% names(design))) stop("Design needs sample and group columns")
design$group <- factor(design$group, levels = unique(design$group))
groups <- levels(design$group)

# One color per group: the design's color column, else a fixed palette.
if ("color" %in% names(design)) {
  group_col <- setNames(design$color[match(groups, design$group)], groups)
} else {
  group_col <- setNames(c("#005B8E", "#AA4B00", "#1B9E77", "#7570B3")[seq_along(groups)], groups)
}
cat("# Design:", nrow(design), "samples in groups", paste(groups, collapse = ", "), "\n")

# ---- Counts -------------------------------------------------------------

counts <- read.csv(opt$count_file, strip.white = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
missing <- setdiff(design$sample, names(counts))
if (length(missing)) stop("Count file is missing samples: ", paste(missing, collapse = ", "))
mat <- round(as.matrix(counts[, design$sample]))
storage.mode(mat) <- "integer"
rownames(mat) <- counts$id
gene_name <- setNames(ifelse(is.na(counts$name) | counts$name == "", counts$id, counts$name), counts$id)

n_small <- min(table(design$group))
keep <- rowSums(mat >= opt$min_count) >= n_small
mat <- mat[keep, ]
cat("# Genes with >=", opt$min_count, "reads in >=", n_small, "samples:", nrow(mat), "of", length(keep), "\n")

# ---- Variance-stabilizing transform (always on all filtered genes) ------

coldata <- data.frame(group = design$group, row.names = design$sample)
dds <- DESeqDataSetFromMatrix(mat, coldata, design = ~group)
vsd <- assay(vst(dds, blind = TRUE))

# ---- Gene set -----------------------------------------------------------

de <- NULL
if (opt$de_file != "") {
  de <- read.csv(opt$de_file, strip.white = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  if (!all(c("id", "log2FC", "FDR") %in% names(de))) stop("DE table needs id, log2FC and FDR columns")
  de <- de[de$id %in% rownames(vsd), ]
  is_de <- de$FDR < opt$fdr & abs(de$log2FC) >= opt$lfc
  de_ids <- de$id[is_de]
  cat("# DE genes (FDR <", opt$fdr, ", |log2FC| >=", opt$lfc, "):", length(de_ids),
      "| up:", sum(de$log2FC[is_de] > 0), "| down:", sum(de$log2FC[is_de] < 0), "\n")
}

ids <- switch(opt$gene_set,
  all   = rownames(vsd),
  de    = de_ids,
  nonde = setdiff(rownames(vsd), de_ids)
)
if (length(ids) < 3) stop("Fewer than 3 genes in the set: ", opt$gene_set)
x <- vsd[ids, , drop = FALSE]
cat("# Gene set:", opt$gene_set, "with", nrow(x), "genes\n")

dir.create(dirname(opt$prefix), showWarnings = FALSE, recursive = TRUE)
out <- function(suffix) paste0(opt$prefix, "_", suffix)
set_label <- c(all = "all expressed genes", de = "DE genes", nonde = "non-DE genes")[[opt$gene_set]]

# ---- PCA ----------------------------------------------------------------

rv <- apply(x, 1, var)
top <- if (opt$top_n > 0) head(order(rv, decreasing = TRUE), opt$top_n) else seq_along(rv)
pca <- prcomp(t(x[top, , drop = FALSE]), center = TRUE, scale. = FALSE)
pct <- 100 * pca$sdev^2 / sum(pca$sdev^2)
n_pc <- nrow(design) - 1
pct <- pct[seq_len(n_pc)]
baseline <- 100 / n_pc

cat(sprintf("# PCA on %d genes. Baseline %.1f%%. %s\n", length(top), baseline,
            paste(sprintf("PC%d %.1f%%", seq_along(pct), pct), collapse = ", ")))

scores <- data.frame(sample = design$sample, group = design$group,
                     PC1 = pca$x[, 1], PC2 = pca$x[, 2])
write.csv(data.frame(scores, PC1_pct = round(pct[1], 2), PC2_pct = round(pct[2], 2)),
          out("pca.csv"), row.names = FALSE, quote = FALSE)

subtitle <- sprintf("%s, top %d by variance | baseline %.0f%% per PC | PC1/PC2 = %.1f",
                    set_label, length(top), baseline, pct[1] / pct[2])

p <- ggplot(scores, aes(PC1, PC2, color = group)) +
  geom_point(size = 4) +
  geom_text_repel(aes(label = sample), size = 3.5, show.legend = FALSE, seed = 1) +
  scale_color_manual(values = group_col) +
  labs(x = sprintf("PC1: %.1f%% variance", pct[1]),
       y = sprintf("PC2: %.1f%% variance", pct[2]),
       title = "PCA of samples", subtitle = subtitle, color = "Group") +
  theme_bw(base_size = 12) +
  theme(aspect.ratio = 1)
ggsave(out("pca.png"), p, width = 7, height = 6, dpi = 150)

scree <- data.frame(PC = factor(paste0("PC", seq_along(pct)), levels = paste0("PC", seq_along(pct))), pct = pct)
s <- ggplot(scree, aes(PC, pct)) +
  geom_col(fill = "grey45") +
  geom_hline(yintercept = baseline, linetype = "dashed", color = "firebrick") +
  annotate("text", x = n_pc, y = baseline, label = sprintf("baseline %.0f%%", baseline),
           vjust = -0.6, hjust = 1, color = "firebrick", size = 3.5) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), vjust = -0.4, size = 3.5) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Percent of variance", title = "Variance explained per PC", subtitle = set_label) +
  theme_bw(base_size = 12)
ggsave(out("scree.png"), s, width = 6, height = 4, dpi = 150)

# ---- Sample-to-sample correlation ---------------------------------------

top_anno <- HeatmapAnnotation(group = design$group, col = list(group = group_col),
                              show_annotation_name = FALSE)
cr <- cor(x[top, , drop = FALSE], method = "pearson")
cr_ht <- Heatmap(cr, name = "Pearson r",
  col = circlize::colorRamp2(c(min(cr), 1), c("white", "#08306B")),
  top_annotation = top_anno,
  cell_fun = function(j, i, xx, yy, w, h, fill) {
    grid.text(sprintf("%.3f", cr[i, j]), xx, yy,
              gp = gpar(fontsize = 9, col = if (cr[i, j] > mean(range(cr))) "white" else "black"))
  },
  column_title = paste("Sample correlation,", set_label))
png(out("samples.png"), width = 7, height = 6, units = "in", res = 150)
draw(cr_ht)
invisible(dev.off())

# ---- Gene heatmap -------------------------------------------------------

if (!opt$no_heatmap) {
  z <- t(scale(t(x)))
  z <- z[apply(x, 1, sd) > 0, , drop = FALSE]
  z[z > opt$z_limit] <- opt$z_limit
  z[z < -opt$z_limit] <- -opt$z_limit

  # Split DE genes by direction. Other sets are clustered as one block.
  split <- NULL
  if (!is.null(de) && opt$gene_set == "de") {
    lfc <- de$log2FC[match(rownames(z), de$id)]
    split <- factor(ifelse(lfc > 0, paste("up in", groups[2]), paste("down in", groups[2])),
                    levels = paste(c("up in", "down in"), groups[2]))
  }

  # Label named genes first (most significant, or most variable), then locus tags.
  if (!is.null(de) && opt$gene_set != "all") {
    rank <- order(de$FDR[match(rownames(z), de$id)])
  } else {
    rank <- order(apply(x[rownames(z), , drop = FALSE], 1, var), decreasing = TRUE)
  }
  named <- gene_name[rownames(z)] != rownames(z)
  rank <- c(rank[named[rank]], rank[!named[rank]])
  mark <- head(rank, opt$n_labels)

  right <- rowAnnotation(names = anno_mark(at = mark, labels = gene_name[rownames(z)][mark],
                                           labels_gp = gpar(fontsize = 7)))
  ht <- Heatmap(z, name = "z-score\n(VST)",
    col = circlize::colorRamp2(c(-opt$z_limit, 0, opt$z_limit), c("#2166AC", "#F7F7F7", "#B2182B")),
    top_annotation = top_anno, right_annotation = right,
    row_split = split, cluster_row_slices = FALSE,
    clustering_distance_rows = "pearson",
    show_row_names = FALSE, show_row_dend = TRUE, row_dend_width = unit(10, "mm"),
    column_names_rot = 0, column_names_centered = TRUE,
    column_title = sprintf("%s (%d genes)", set_label, nrow(z)),
    use_raster = nrow(z) > 300, raster_quality = 2)
  png(out("heatmap.png"), width = 7, height = 9, units = "in", res = 150)
  draw(ht, merge_legend = TRUE)
  invisible(dev.off())
  cat("# Heatmap rows:", nrow(z), "| labeled:", length(mark), "\n")
}

cat("# Saved:", paste(list.files(dirname(opt$prefix), pattern = basename(opt$prefix)), collapse = " "), "\n")
