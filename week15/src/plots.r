#!/usr/bin/env Rscript

# Plots of the GO enrichment results made by src/enrich.r.
#
#   dotplot.png   top ORA terms, up and down side by side.
#                 x = gene ratio, size = gene count, color = adjusted p-value
#   barplot.png   the same terms as a diverging bar plot of -log10(p.adjust),
#                 down-regulated terms to the left, up-regulated to the right
#   heatmap.png   per-sample mean z-score of the DE genes in each term
#   network.png   term overlap network of the up and down terms
#                 (edges join terms that share many genes)
#   gsea_es.png   GSEA running enrichment score for the top terms
#   ridge.png     GSEA ridgeplot: rank-statistic distribution of the core genes

suppressPackageStartupMessages({
  library(optparse)
  library(ggplot2)
  library(clusterProfiler)
  library(enrichplot)
  library(ComplexHeatmap)
  library(patchwork)
})

option_list = list(
  make_option(c("-c", "--de_file"), default = "csv/edger.csv",
              help = "differential expression table [%default]"),
  make_option(c("-d", "--design_file"), default = "design.csv",
              help = "sample design [%default]"),
  make_option(c("-e", "--enrich"), default = "csv/",
              help = "prefix of the src/enrich.r outputs [%default]"),
  make_option(c("-t", "--top"), default = 10, type = "integer",
              help = "terms shown per direction [%default]"),
  make_option(c("-o", "--outdir"), default = "results",
              help = "output directory [%default]")
)
opt = parse_args(OptionParser(option_list = option_list))
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
out <- function(name) file.path(opt$outdir, name)

ora <- read.csv(paste0(opt$enrich, "ora_simple.csv"), stringsAsFactors = FALSE)
obj <- readRDS(paste0(opt$enrich, "enrich.rds"))

# "12/345" -> 0.0348
ratio <- function(x) sapply(strsplit(x, "/"), function(v) as.numeric(v[1]) / as.numeric(v[2]))

# Wrap long term names so the axis stays readable.
wrap <- function(x, n = 45) sapply(x, function(s) paste(strwrap(s, n), collapse = "\n"))

# Top terms per direction by adjusted p-value.
top <- do.call(rbind, lapply(c("up", "down"), function(d) {
  x <- ora[ora$direction == d, ]
  head(x[order(x$p.adjust), ], opt$top)
}))
top$GeneRatio <- ratio(top$GeneRatio)
top$direction <- factor(top$direction, levels = c("up", "down"),
                        labels = c("Up in Dex", "Down in Dex"))
top$label <- wrap(top$Description)
cat("# Plotting", nrow(top), "terms\n")

# 1. Dot plot.
order_terms <- function(x) {
  # Each panel is sorted by gene ratio, largest on top.
  # The key includes the direction, because a term can be enriched in both.
  x$key <- paste(x$label, x$direction, sep = "___")
  x$key <- factor(x$key, levels = x$key[order(x$direction, x$GeneRatio)])
  x
}
p <- ggplot(order_terms(top), aes(GeneRatio, key)) +
  scale_y_discrete(labels = function(k) sub("___.*", "", k)) +
  geom_point(aes(size = Count, color = p.adjust)) +
  scale_color_viridis_c(trans = "log10", direction = -1, name = "p.adjust") +
  scale_size_area(max_size = 8) +
  facet_wrap(~direction, scales = "free_y") +
  labs(x = "Gene ratio (term genes / DE genes)", y = NULL,
       title = "GO biological process ORA (simplified), Dex vs Ctrl") +
  theme_bw(base_size = 11)
ggsave(out("dotplot.png"), p, width = 13, height = 7, dpi = 150)

# 2. Diverging bar plot.
bars <- top
bars$score <- -log10(bars$p.adjust) * ifelse(bars$direction == "Up in Dex", 1, -1)
bars$label <- factor(bars$label, levels = unique(bars$label[order(bars$score)]))
p <- ggplot(bars, aes(score, label, fill = direction)) +
  geom_col() +
  geom_vline(xintercept = 0) +
  scale_fill_manual(values = c("Up in Dex" = "#C0392B", "Down in Dex" = "#2E6DB4"), name = NULL) +
  scale_x_continuous(labels = abs) +
  labs(x = "-log10(adjusted p-value)", y = NULL,
       title = "Top GO terms for up- and down-regulated genes") +
  theme_bw(base_size = 11)
ggsave(out("barplot.png"), p, width = 10, height = 8, dpi = 150)

# 3. Heatmap of mean z-scores per term and sample.
design <- read.csv(opt$design_file, stringsAsFactors = FALSE)
de <- read.csv(opt$de_file, stringsAsFactors = FALSE, check.names = FALSE)
de <- de[!is.na(de$name) & de$name != "" & !duplicated(de$name), ]
expr <- log2(as.matrix(de[, design$sample]) + 1)
rownames(expr) <- de$name
z <- t(scale(t(expr)))
z <- z[complete.cases(z), ]

term_z <- t(sapply(seq_len(nrow(top)), function(i) {
  genes <- intersect(strsplit(top$geneID[i], "/")[[1]], rownames(z))
  colMeans(z[genes, , drop = FALSE])
}))
rownames(term_z) <- top$Description
colnames(term_z) <- design$sample

png(out("heatmap.png"), width = 10, height = 8, units = "in", res = 150)
ht <- Heatmap(term_z, name = "mean z",
              col = circlize::colorRamp2(c(-1.2, 0, 1.2), c("#2E6DB4", "white", "#C0392B")),
              cluster_columns = FALSE,
              column_split = factor(design$group, levels = unique(design$group)),
              row_split = top$direction, cluster_row_slices = FALSE,
              row_names_max_width = unit(10, "cm"),
              column_title_gp = gpar(fontsize = 11),
              row_title_gp = gpar(fontsize = 11),
              cell_fun = function(j, i, x, y, w, h, fill)
                grid.text(sprintf("%.1f", term_z[i, j]), x, y, gp = gpar(fontsize = 7)))
draw(ht, column_title = "Mean z-score of the DE genes in each GO term")
invisible(dev.off())

# 4. Term overlap networks, built from the Jaccard similarity of gene sets.
net <- function(res, title) {
  res <- pairwise_termsim(res)
  emapplot(res, showCategory = 25) + ggtitle(title)
}
p <- net(obj$up, "Up in Dex") + net(obj$down, "Down in Dex")
ggsave(out("network.png"), p, width = 18, height = 9, dpi = 150, bg = "white")

# 5. GSEA running enrichment score: the two strongest terms in each direction.
gsea <- as.data.frame(obj$gsea)
gsea <- gsea[order(gsea$p.adjust, -abs(gsea$NES)), ]
ids <- c(head(gsea$ID[gsea$NES > 0], 2), head(gsea$ID[gsea$NES < 0], 2))
idx <- match(ids, obj$gsea@result$ID)
p <- gseaplot2(obj$gsea, geneSetID = idx, pvalue_table = FALSE,
               title = "GSEA running enrichment score (Dex vs Ctrl)")
ggsave(out("gsea_es.png"), p, width = 10, height = 7, dpi = 150)

# 6. GSEA ridgeplot of the core enrichment genes.
p <- ridgeplot(obj$gsea, showCategory = 20, label_format = 50) +
  labs(x = "sign(log2FC) * -log10(PValue)",
       title = "GSEA: rank statistic of the core genes in each term")
ggsave(out("ridge.png"), p, width = 10, height = 10, dpi = 150)

cat("# Saved plots to:", opt$outdir, "\n")
print(list.files(opt$outdir))
