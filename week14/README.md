# Week 14: Generate visualization plots

For the MRSA count matrix (3 NT vs 3 NaP samples, 2,928 genes), I wrote `src/plots.r` to generate a PCA plot, scree plot, sample correlation heatmap, and gene heatmap. I ran edgeR to call DE genes, then compared my plots against the course scripts on the same data.

## 1. How to run

Requires R with `DESeq2`, `edgeR`, `ComplexHeatmap`, `ggplot2`, `ggrepel`, and `optparse` (the `stats` environment).

```bash
make data      # download design.csv and csv/gene_counts.csv
make scripts   # download the course scripts (edger.r, pca.r, heatmap.r) into src/
make edger     # edgeR, NaP vs NT -> csv/edger.csv
make mine      # my plots -> results/mine/
make course    # the course plots -> results/course/
make all       # mine + course
```

`make mine` runs `src/plots.r` once per gene set:

| Prefix | Genes | PCA uses |
|---|---|---|
| `results/mine/all_*` | all 1,806 expressed genes | top 500 by variance |
| `results/mine/de_*` | 972 DE genes (edgeR FDR < 0.05) | all 972 |
| `results/mine/nonde_*` | 834 non-DE genes | top 500 by variance |

Each run outputs `_pca.png`, `_scree.png`, `_samples.png`, `_heatmap.png`, and `_pca.csv` (PC coordinates and variance percentages). Run `Rscript src/plots.r -h` to see all options.

## 2. What my script does

1. Filters to genes with at least 10 reads in at least 3 samples (the smallest group size), leaving 1,806 of 2,928 genes.
2. Applies DESeq2's `vst(blind = TRUE)` to raw counts so every plot uses the same log-scale values.
3. Subsets to all, DE, or non-DE genes based on the edgeR results.
4. Runs `prcomp` to draw PC1 vs PC2 and a scree plot with the random baseline of 100% / (6 − 1) = 20%.
5. Plots a sample-to-sample Pearson correlation heatmap.
6. Plots a row z-score gene heatmap, splitting DE genes into "up in NaP" and "down in NaP" blocks.

## 3. What the plots show

### PCA of all expressed genes

![My PCA, all genes](results/mine/all_pca.png)

![Scree plot](results/mine/all_scree.png)

NT and NaP separate cleanly along PC1, which accounts for about 92% of the variance. That is well above the 20% baseline and far larger than PC2 at 4%, so treatment dominates the data. The NaP replicates cluster tightly and NT1 and NT2 nearly overlap. NT3 sits slightly apart on PC2, which is a minor effect given how little variance PC2 explains.

### Sample correlation

![Sample correlation](results/mine/all_samples.png)

Within-group correlations are all above 0.97, while between-group correlations sit around 0.70. Matching the PCA, NT3 has the lowest correlation within NT, yet it is still much closer to NT1 and NT2 than to any NaP sample. It looks like a slightly noisier replicate rather than a swapped or failed one.

### Heatmap of the DE genes

![My heatmap, DE genes](results/mine/de_heatmap.png)

edgeR calls 972 DE genes, slightly over half of those tested, split roughly evenly between up and down in NaP. Samples cluster by group on their own, and the expression blocks are consistent across replicates, though NT3 is slightly paler across part of the down-regulated block.

The top labeled genes group cleanly by pathway:

- **Down in NaP:** the `spl` protease operon, toxins like `lukS-PV` and `hlgABC`, immune evasion genes `sbi` and `scn`, and purine and riboflavin synthesis genes.
- **Up in NaP:** glycolysis genes like `gap` and `tpiA`, oxidative stress genes `ahpC` and `ahpF`, the `pmt` export system, and the `mnh` antiporter.

### PCA of DE and non-DE genes

![My PCA, non-DE genes](results/mine/nonde_pca.png)

Using only DE genes gives almost the same PCA as all genes, with PC1 still around 92%, since over half of expressed genes are DE. On non-DE genes, PC1 and PC2 drop to about 33% and 27%, both close to the 20% baseline. Most of the treatment signal is gone and NT3 alone drives PC1. A slight group split remains along PC2, likely because with only three replicates per group, small real changes miss the FDR cutoff and stay in the non-DE set.

## 4. Does this look like a successful experiment? Is the data robust?

Yes. The treatment signal is clear and consistent: groups separate cleanly on PC1, nearly a thousand genes are DE, and whole operons like `spl`, `pur`, `pmt`, and `mnh` shift together. Within-group agreement is much stronger than between-group correlation, and every plot points to the same result. NT3 is the noisiest replicate and worth checking for basic QC like library size or alignment rate, though it does not affect the conclusions.

## 5. Comparison with the course scripts

Both sets of scripts give the same result:

| Gene set | Mine, PC1 / PC2 | Course, PC1 / PC2 |
|---|---|---|
| all genes | 92% / 4% | 92% / 4% |
| DE genes | 92% / 4% | 93% / 3% |
| non-DE genes | 33% / 27% | 39% / 28% |

The small differences come from the inputs: the course DE and non-DE scripts re-transform TMM-normalized counts from `edger.csv`, whereas my script runs VST once on the raw counts and subsets afterward. Both heatmaps show the same two blocks and column clustering.

| Course PCA, all genes | Course heatmap, DE genes |
|---|---|
| ![](results/course/pca_all.png) | ![](results/course/heatmap_de.png) |

## 6. Improvements I made

- The heatmap computes z-scores on log-scale VST values instead of linear counts, splits DE genes by direction, and labels top named genes rather than evenly spaced locus tags.
- I added a scree plot with the random baseline and a sample correlation heatmap to check replicate quality directly.
- Running VST once before subsetting keeps all plots on the same scale, while `ggrepel`, `design.csv` colors, and `_pca.csv` exports keep the figures readable and reproducible.
- One parameterized script handles every gene set and cutoff through command-line flags.
