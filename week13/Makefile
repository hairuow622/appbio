# Evaluate edgeR and DESeq2 on simulated RNA-Seq counts

# The URL for the course R scripts
RSCRIPT_URL = https://data.biostarhandbook.com/rscript

# The R interpreter (needs PROPER, edgeR, DESeq2, optparse)
RSCRIPT = Rscript

# The simulation seed. Use 0 for a random seed.
SEED = 84

# The within-group dispersion: zero, low, medium, high
DISPERSION = low

# The number of replicates per group
NREPS = 3

# The FDR cutoff
FDR = 0.05

# The seeds used by the seeds target
SEEDS = 84 1 2 3 4 5 6 7 8 9 10

# The output directory for one simulation
DIR = results/seed${SEED}

# The simulated design and counts
DESIGN = ${DIR}/simulated_design.csv
COUNTS = ${DIR}/simulated_counts.csv

# The differential expression results
EDGER = ${DIR}/edger.csv
DESEQ2 = ${DIR}/deseq2.csv

# The evaluation results
EVAL = ${DIR}/evaluation.csv
ERRORS = ${DIR}/errors.csv

# The combined evaluation over many seeds
ALL_SEEDS = results/evaluation_seeds.csv

# --- All definitions above this line. All code below this line ---

# First target is the help.
help:
	@echo "# "
	@echo "# SEED=${SEED}"
	@echo "# DISPERSION=${DISPERSION}"
	@echo "# NREPS=${NREPS}"
	@echo "# DIR=${DIR}"
	@echo "# "
	@echo "# make scripts      # download the course R scripts"
	@echo "# make simulate     # simulate the counts"
	@echo "# make edger        # run edgeR"
	@echo "# make deseq2       # run DESeq2"
	@echo "# make evaluate     # count TP, FP, TN, FN"
	@echo "# "
	@echo "# make all          # all of the above for one seed"
	@echo "# make seeds        # repeat for SEEDS and combine"
	@echo "# make repeat       # check that the same seed gives the same result"
	@echo "# "

# Download the course scripts.
src/simulate_counts.r src/edger.r src/deseq2.r &:
	mkdir -p src
	curl -fsSL ${RSCRIPT_URL}/simulate_counts.2026.r > src/simulate_counts.r
	curl -fsSL ${RSCRIPT_URL}/edger.2026.r > src/edger.r
	curl -fsSL ${RSCRIPT_URL}/deseq2.2026.r > src/deseq2.r

scripts: src/simulate_counts.r src/edger.r src/deseq2.r
	ls -lh $^

# Simulate the design and the counts.
${DESIGN} ${COUNTS} &: src/simulate_counts.r
	mkdir -p ${DIR}
	${RSCRIPT} src/simulate_counts.r -s ${SEED} -e ${DISPERSION} -r ${NREPS} -d ${DESIGN} -o ${COUNTS}

simulate: ${COUNTS}
	ls -lh ${DESIGN} ${COUNTS}

# Differential expression with edgeR.
${EDGER}: src/edger.r ${DESIGN} ${COUNTS}
	${RSCRIPT} src/edger.r -d ${DESIGN} -c ${COUNTS} -o ${EDGER}

edger: ${EDGER}
	ls -lh ${EDGER}

# Differential expression with DESeq2.
${DESEQ2}: src/deseq2.r ${DESIGN} ${COUNTS}
	${RSCRIPT} src/deseq2.r -d ${DESIGN} -c ${COUNTS} -o ${DESEQ2}

deseq2: ${DESEQ2}
	ls -lh ${DESEQ2}

# Compare both methods with the simulated truth.
${EVAL} ${ERRORS} &: src/evaluate.r ${COUNTS} ${EDGER} ${DESEQ2}
	${RSCRIPT} src/evaluate.r -t ${COUNTS} -r ${EDGER},${DESEQ2} -n edgeR,DESeq2 -f ${FDR} -o ${EVAL} -e ${ERRORS}

evaluate: ${EVAL}
	cat ${EVAL}

all: evaluate

# Run every seed, then stack the evaluations with a seed column.
seeds:
	for s in ${SEEDS}; do make SEED=$$s all > /dev/null; done
	head=1
	for s in ${SEEDS}; do
		awk -v s=$$s -v h=$$head 'NR == 1 { if (h) print "seed," $$0; next } { print s "," $$0 }' results/seed$$s/evaluation.csv
		head=0
	done > ${ALL_SEEDS}
	cat ${ALL_SEEDS}

# Simulate the same seed twice and compare the files.
repeat:
	make SEED=${SEED} DIR=results/repeat1 simulate > /dev/null
	make SEED=${SEED} DIR=results/repeat2 simulate > /dev/null
	cmp results/repeat1/simulated_counts.csv results/repeat2/simulated_counts.csv && echo "# Seed ${SEED}: identical counts"

.PHONY: help scripts simulate edger deseq2 evaluate all seeds repeat

# Additional Makefile settings
SHELL := bash
.DELETE_ON_ERROR:
.ONESHELL:
.SHELLFLAGS := -eu -o pipefail -c
MAKEFLAGS += --warn-undefined-variables --no-print-directory
