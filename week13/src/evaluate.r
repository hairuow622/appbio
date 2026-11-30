#!/usr/bin/env Rscript

# Evaluate differential expression results against a simulated ground truth.
#
# The truth is the simulated count file: its status column says whether a gene
# was changed or unchanged in the simulation.
#
# Each result file is the output of edger.r or deseq2.r. A gene is called
# significant when its FDR is below the cutoff. Genes that a method filtered out
# are not in its result file, so they count as not significant.
#
# The universe is every gene with at least one read. Genes with no reads can
# never be changed and can never be detected, so they would only inflate TN.

# Input simulated counts with the true status.
TRUTH_FILE = "simulated_counts.csv"

# Comma separated result files.
RESULT_FILES = "edger.csv,deseq2.csv"

# Comma separated method names, one per result file.
METHOD_NAMES = "edgeR,DESeq2"

# The FDR cutoff.
FDR = 0.05

# Output summary table.
SUMMARY_FILE = "evaluation.csv"

# Output table of misclassified genes.
ERRORS_FILE = "errors.csv"

# Install the optparse package automatically.
if(!require(optparse, quietly=T)){
  install.packages("optparse", repos="http://cran.us.r-project.org")
  library(optparse)
}

option_list = list(

  make_option(c("-t", "--truth"), action="store", default=TRUTH_FILE, dest="truth_file", type="character",
              help="simulated counts with the true status [%default]"),

  make_option(c("-r", "--results"), action="store", default=RESULT_FILES, dest="result_files", type="character",
              help="comma separated result files [%default]"),

  make_option(c("-n", "--names"), action="store", default=METHOD_NAMES, dest="method_names", type="character",
              help="comma separated method names [%default]"),

  make_option(c("-f", "--fdr"), action="store", default=FDR, dest="fdr", type="double",
              help="FDR cutoff [%default]"),

  make_option(c("-o", "--output"), action="store", default=SUMMARY_FILE, dest="summary_file", type="character",
              help="output summary table [%default]"),

  make_option(c("-e", "--errors"), action="store", default=ERRORS_FILE, dest="errors_file", type="character",
              help="output table of FP and FN genes [%default]")
)

opt = parse_args(OptionParser(option_list=option_list))

result_files = strsplit(opt$result_files, ",")[[1]]
method_names = strsplit(opt$method_names, ",")[[1]]
cutoff = opt$fdr

if (length(result_files) != length(method_names)) {
  stop("Give one method name per result file")
}

cat("#\n")
cat("# Evaluate differential expression against the simulation\n")
cat("#\n")

# The ground truth.
cat("# Loading truth from:", opt$truth_file, "\n")
truth = read.csv(opt$truth_file, check.names = FALSE, stringsAsFactors = FALSE)
samples = setdiff(colnames(truth), c("id", "status", "filter"))
truth$total = rowSums(truth[, samples])

# Keep only the genes that have data.
truth = truth[truth$total > 0, ]
is_changed = truth$status == "changed"
cat("# Genes with data:", nrow(truth), "\n")
cat("# Changed:", sum(is_changed), "\n")
cat("# Unchanged:", sum(!is_changed), "\n")
cat("# FDR cutoff:", cutoff, "\n")

# Single number scores from the confusion matrix.
scores = function(tp, fp, tn, fn) {
  # Return 0 instead of NaN when the denominator is 0.
  ratio = function(a, b) if (b == 0) 0 else a / b
  precision = ratio(tp, tp + fp)
  recall = ratio(tp, tp + fn)
  # MCC uses doubles to avoid integer overflow.
  mcc_den = sqrt(as.numeric(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  c(
    precision = precision,
    recall = recall,
    specificity = ratio(tn, tn + fp),
    F1 = ratio(2 * precision * recall, precision + recall),
    MCC = ratio(as.numeric(tp) * tn - as.numeric(fp) * fn, mcc_den)
  )
}

summary = data.frame()
errors = data.frame()
calls = list()

for (i in seq_along(result_files)) {
  name = method_names[i]
  cat("#\n# Method:", name, "from", result_files[i], "\n")
  res = read.csv(result_files[i], check.names = FALSE, stringsAsFactors = FALSE)

  # Genes not in the result file were filtered out: FDR = 1.
  fdr = res$FDR[match(truth$id, res$id)]
  tested = !is.na(fdr)
  fdr[!tested] = 1
  called = fdr < cutoff
  calls[[name]] = truth$id[called]

  tp = sum(is_changed & called)
  fp = sum(!is_changed & called)
  tn = sum(!is_changed & !called)
  fn = sum(is_changed & !called)

  # False negatives that were never tested versus tested but missed.
  fn_untested = sum(is_changed & !tested)

  s = scores(tp, fp, tn, fn)
  cat(sprintf("# Tested: %d genes\n", sum(tested)))
  cat(sprintf("# TP=%d  FP=%d  TN=%d  FN=%d (%d of the FN were filtered out)\n",
              tp, fp, tn, fn, fn_untested))
  cat(sprintf("# Precision=%.3f  Recall=%.3f  F1=%.3f  MCC=%.3f\n",
              s["precision"], s["recall"], s["F1"], s["MCC"]))

  summary = rbind(summary, data.frame(
    method = name, tested = sum(tested), significant = sum(called),
    TP = tp, FP = fp, TN = tn, FN = fn, FN_filtered = fn_untested,
    t(round(s, 3))
  ))

  # Keep the misclassified genes with their raw counts for inspection.
  wrong = (called & !is_changed) | (!called & is_changed)
  if (any(wrong)) {
    idx = match(truth$id[wrong], res$id)
    errors = rbind(errors, data.frame(
      method = name,
      call = ifelse(called[wrong], "FP", "FN"),
      truth[wrong, c("id", "status", "filter", "total")],
      log2FC = res$log2FC[idx],
      FDR = fdr[wrong],
      truth[wrong, samples],
      check.names = FALSE
    ))
  }
}

# Compare the significant genes of the first two methods.
if (length(calls) >= 2) {
  a = calls[[1]]
  b = calls[[2]]
  cat("#\n")
  cat(sprintf("# Significant in both %s and %s: %d\n", names(calls)[1], names(calls)[2], length(intersect(a, b))))
  cat(sprintf("# Only in %s: %d\n", names(calls)[1], length(setdiff(a, b))))
  cat(sprintf("# Only in %s: %d\n", names(calls)[2], length(setdiff(b, a))))
}

dir.create(dirname(opt$summary_file), showWarnings = FALSE, recursive = TRUE)
cat("#\n# Saving summary to:", opt$summary_file, "\n")
write.csv(summary, opt$summary_file, row.names = FALSE, quote = FALSE)

dir.create(dirname(opt$errors_file), showWarnings = FALSE, recursive = TRUE)
cat("# Saving FP and FN genes to:", opt$errors_file, "\n")
write.csv(errors, opt$errors_file, row.names = FALSE, quote = FALSE)
