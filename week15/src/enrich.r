#!/usr/bin/env Rscript

# GO enrichment of an edgeR / DESeq2 result table with clusterProfiler.
#
# ORA:  enrichGO on up- and down-regulated genes separately.
#       The background is every tested gene that has a name,
#       not the whole genome, so the test only asks about genes
#       that could have been selected in this experiment.
# GSEA: gseGO on all tested genes, ranked by
#       sign(log2FC) * -log10(PValue).
#       This rank combines the direction with the strength of evidence,
#       so low-count genes with noisy fold changes do not dominate.
#
# Outputs (the prefix is set with -o):
#   <prefix>ora.csv         all significant ORA terms, with a direction column
#   <prefix>ora_simple.csv  the same, with redundant terms removed by simplify()
#   <prefix>gsea.csv        significant GSEA terms
#   <prefix>enrich.rds      the clusterProfiler objects, for plotting

suppressPackageStartupMessages({
  library(optparse)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

option_list = list(
  make_option(c("-c", "--de_file"), default = "csv/edger.csv",
              help = "differential expression table [%default]"),
  make_option(c("-n", "--name"), default = "name",
              help = "gene symbol column [%default]"),
  make_option(c("-f", "--fdr"), default = 0.05, type = "double",
              help = "FDR cutoff for DE genes [%default]"),
  make_option(c("-l", "--lfc"), default = 0, type = "double",
              help = "minimum |log2FC| for DE genes [%default]"),
  make_option(c("-g", "--ontology"), default = "BP",
              help = "GO ontology: BP, MF or CC [%default]"),
  make_option(c("-q", "--qval"), default = 0.05, type = "double",
              help = "adjusted p-value cutoff for terms [%default]"),
  make_option(c("--min_size"), default = 10, type = "integer",
              help = "smallest GO term size [%default]"),
  make_option(c("--max_size"), default = 500, type = "integer",
              help = "largest GO term size [%default]"),
  make_option(c("-o", "--out"), default = "csv/",
              help = "output prefix [%default]")
)
opt = parse_args(OptionParser(option_list = option_list))

set.seed(1)

cat("# GO enrichment with clusterProfiler\n")
cat("# Loading:", opt$de_file, "\n")
de <- read.csv(opt$de_file, stringsAsFactors = FALSE, check.names = FALSE)

# Keep genes that have a symbol. If a symbol repeats, keep the best-ranked row.
de$symbol <- de[[opt$name]]
de <- de[!is.na(de$symbol) & de$symbol != "", ]
de <- de[order(de$PValue), ]
de <- de[!duplicated(de$symbol), ]
cat("# Tested genes with a symbol:", nrow(de), "\n")

is_de <- de$FDR < opt$fdr & abs(de$log2FC) >= opt$lfc
up   <- de$symbol[is_de & de$log2FC > 0]
down <- de$symbol[is_de & de$log2FC < 0]
universe <- de$symbol
cat("# Selection: FDR <", opt$fdr, "and |log2FC| >=", opt$lfc, "\n")
cat("# Up genes:", length(up), "\n")
cat("# Down genes:", length(down), "\n")

# How many symbols the annotation package knows about.
known <- keys(org.Hs.eg.db, keytype = "SYMBOL")
cat("# Symbols found in org.Hs.eg.db:",
    sum(universe %in% known), "of", length(universe), "\n")

run_ora <- function(genes, label) {
  cat("# enrichGO on", length(genes), label, "genes\n")
  enrichGO(gene = genes, universe = universe, OrgDb = org.Hs.eg.db,
           keyType = "SYMBOL", ont = opt$ontology,
           pAdjustMethod = "BH", pvalueCutoff = opt$qval, qvalueCutoff = 1,
           minGSSize = opt$min_size, maxGSSize = opt$max_size,
           readable = FALSE)
}

as_table <- function(res, label) {
  tab <- as.data.frame(res)
  if (!nrow(tab)) return(NULL)
  tab$direction <- label
  tab
}

ora_up   <- run_ora(up, "up")
ora_down <- run_ora(down, "down")

# simplify() merges terms whose semantic similarity is above the cutoff,
# keeping the one with the lowest adjusted p-value.
cat("# Removing redundant terms with simplify(cutoff = 0.7)\n")
simple_up   <- simplify(ora_up, cutoff = 0.7)
simple_down <- simplify(ora_down, cutoff = 0.7)

ora <- rbind(as_table(ora_up, "up"), as_table(ora_down, "down"))
ora_simple <- rbind(as_table(simple_up, "up"), as_table(simple_down, "down"))
cat("# ORA terms up:", nrow(as.data.frame(ora_up)),
    "down:", nrow(as.data.frame(ora_down)), "\n")
cat("# After simplify up:", nrow(as.data.frame(simple_up)),
    "down:", nrow(as.data.frame(simple_down)), "\n")

# GSEA on the full ranked list.
rank <- sign(de$log2FC) * -log10(de$PValue)
names(rank) <- de$symbol
rank <- sort(rank, decreasing = TRUE)
cat("# gseGO on", length(rank), "ranked genes\n")
gsea <- gseGO(geneList = rank, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
              ont = opt$ontology, minGSSize = opt$min_size,
              maxGSSize = opt$max_size, pvalueCutoff = opt$qval,
              pAdjustMethod = "BH", eps = 0, seed = TRUE, verbose = FALSE)
gsea_tab <- as.data.frame(gsea)
cat("# GSEA terms:", nrow(gsea_tab),
    "(positive NES:", sum(gsea_tab$NES > 0),
    "negative NES:", sum(gsea_tab$NES < 0), ")\n")

dir.create(dirname(paste0(opt$out, "x")), showWarnings = FALSE, recursive = TRUE)
write.csv(ora, paste0(opt$out, "ora.csv"), row.names = FALSE)
write.csv(ora_simple, paste0(opt$out, "ora_simple.csv"), row.names = FALSE)
write.csv(gsea_tab, paste0(opt$out, "gsea.csv"), row.names = FALSE)
saveRDS(list(up = simple_up, down = simple_down, gsea = gsea, rank = rank),
        paste0(opt$out, "enrich.rds"))
cat("# Saved:", paste0(opt$out, c("ora.csv", "ora_simple.csv", "gsea.csv", "enrich.rds")), "\n")
