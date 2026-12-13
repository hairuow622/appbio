# PCA plots and heatmaps of the MRSA RNA-Seq counts (NT vs NaP)

# The data URLs
DATA_URL = https://data.biostarhandbook.com/data
RSCRIPT_URL = https://data.biostarhandbook.com/rscript

# The R interpreter (needs DESeq2, edgeR, ComplexHeatmap, ggplot2, ggrepel, optparse)
RSCRIPT = Rscript

# The input files
DESIGN = design.csv
COUNTS = csv/gene_counts.csv

# The differential expression results
EDGER = csv/edger.csv

# The FDR cutoff for DE genes
FDR = 0.05

# The output directories
MINE = results/mine
COURSE = results/course

# --- All definitions above this line. All code below this line ---

# First target is the help.
help:
	@echo "# "
	@echo "# make data      # download the design and the counts"
	@echo "# make scripts   # download the course R scripts"
	@echo "# make edger     # run edgeR (NaP vs NT)"
	@echo "# make mine      # my PCA, scree, correlation and heatmap plots"
	@echo "# make course    # the course PCA and heatmap plots, for comparison"
	@echo "# "
	@echo "# make all       # all of the above"
	@echo "# make clean     # remove the results"
	@echo "# "

# Download the design and the counts.
${DESIGN}:
	curl -fsSL ${DATA_URL}/design.mrsa.2026.csv > $@

${COUNTS}:
	mkdir -p csv
	curl -fsSL ${DATA_URL}/gene_counts.mrsa.2026.csv > $@

data: ${DESIGN} ${COUNTS}
	ls -lh $^

# Download the course scripts.
src/edger.r src/pca.r src/heatmap.r &:
	mkdir -p src
	curl -fsSL ${RSCRIPT_URL}/edger.2026.r > src/edger.r
	curl -fsSL ${RSCRIPT_URL}/pca.2026.r > src/pca.r
	curl -fsSL ${RSCRIPT_URL}/heatmap.2026.r > src/heatmap.r

scripts: src/edger.r src/pca.r src/heatmap.r
	ls -lh $^

# Differential expression with edgeR.
${EDGER}: src/edger.r ${DESIGN} ${COUNTS}
	${RSCRIPT} src/edger.r -d ${DESIGN} -c ${COUNTS} -o ${EDGER}

edger: ${EDGER}
	ls -lh ${EDGER}

# My plots for three gene sets: all expressed genes, DE genes, non-DE genes.
mine: src/plots.r ${EDGER}
	${RSCRIPT} src/plots.r -d ${DESIGN} -c ${COUNTS} -o ${MINE}/all
	${RSCRIPT} src/plots.r -d ${DESIGN} -c ${COUNTS} -r ${EDGER} -f ${FDR} -s de -t 0 -o ${MINE}/de
	${RSCRIPT} src/plots.r -d ${DESIGN} -c ${COUNTS} -r ${EDGER} -f ${FDR} -s nonde -o ${MINE}/nonde

# The course plots on the same data.
course: src/pca.r src/heatmap.r ${EDGER}
	mkdir -p ${COURSE}
	${RSCRIPT} src/pca.r -d ${DESIGN} -c ${COUNTS} -o ${COURSE}/pca_all.png
	${RSCRIPT} src/pca.r -d ${DESIGN} -c ${EDGER} -f ${FDR} -o ${COURSE}/pca_de.png
	${RSCRIPT} src/pca.r -d ${DESIGN} -c ${EDGER} -f ${FDR} --invert -o ${COURSE}/pca_nonde.png
	${RSCRIPT} src/heatmap.r -d ${DESIGN} -c ${EDGER} -f ${FDR} -o ${COURSE}/heatmap_de.png

all: mine course
	ls -1 ${MINE} ${COURSE}

clean:
	rm -rf results ${EDGER}

.PHONY: help data scripts edger mine course all clean

# Additional Makefile settings
SHELL := bash
.DELETE_ON_ERROR:
.ONESHELL:
.SHELLFLAGS := -eu -o pipefail -c
MAKEFLAGS += --warn-undefined-variables --no-print-directory
