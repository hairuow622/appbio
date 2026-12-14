# Functional enrichment of the airway RNA-Seq counts (Dex vs Ctrl)

# The data URLs
DATA_URL = https://data.biostarhandbook.com/data
RSCRIPT_URL = https://data.biostarhandbook.com/rscript

# The R interpreter
# (needs edgeR, clusterProfiler, org.Hs.eg.db, enrichplot, ComplexHeatmap, ggplot2, patchwork, optparse)
RSCRIPT = Rscript

# The input files
DESIGN = design.csv
COUNTS = csv/gene_counts.csv

# The differential expression results
EDGER = csv/edger.csv

# DE gene selection for ORA
FDR = 0.05
LFC = 0

# GO ontology: BP, MF or CC
ONT = BP

# The enrichment outputs
ORA = csv/ora.csv

# The plot directory
PLOTS = results

# --- All definitions above this line. All code below this line ---

# First target is the help.
help:
	@echo "# "
	@echo "# make data      # download the design and the counts"
	@echo "# make edger     # run edgeR (Dex vs Ctrl)"
	@echo "# make enrich    # GO ORA (up/down) and GSEA with clusterProfiler"
	@echo "# make plots     # plot the enrichment results"
	@echo "# "
	@echo "# make all       # all of the above"
	@echo "# make clean     # remove the results"
	@echo "# "

# Download the design and the counts.
${DESIGN}:
	curl -fsSL ${DATA_URL}/design.airway.2026.csv > $@

${COUNTS}:
	mkdir -p csv
	curl -fsSL ${DATA_URL}/gene_counts.airway.2026.csv > $@

data: ${DESIGN} ${COUNTS}
	ls -lh $^

# Download the course edgeR script.
src/edger.r:
	mkdir -p src
	curl -fsSL ${RSCRIPT_URL}/edger.2026.r > $@

# Differential expression with edgeR.
${EDGER}: src/edger.r ${DESIGN} ${COUNTS}
	${RSCRIPT} src/edger.r -d ${DESIGN} -c ${COUNTS} -o ${EDGER}

edger: ${EDGER}
	ls -lh ${EDGER}

# GO enrichment: ORA on up and down genes, GSEA on the ranked list.
${ORA}: src/enrich.r ${EDGER}
	${RSCRIPT} src/enrich.r -c ${EDGER} -f ${FDR} -l ${LFC} -g ${ONT} -o csv/

enrich: ${ORA}
	ls -lh csv/ora*.csv csv/gsea.csv

# Plot the enrichment results.
plots: src/plots.r ${ORA}
	${RSCRIPT} src/plots.r -c ${EDGER} -d ${DESIGN} -e csv/ -o ${PLOTS}

all: plots

clean:
	rm -rf ${PLOTS} ${EDGER} csv/ora.csv csv/ora_simple.csv csv/gsea.csv csv/enrich.rds

.PHONY: help data edger enrich plots all clean

# Additional Makefile settings
SHELL := bash
.DELETE_ON_ERROR:
.ONESHELL:
.SHELLFLAGS := -eu -o pipefail -c
MAKEFLAGS += --warn-undefined-variables --no-print-directory
