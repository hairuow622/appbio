# Week 15: Functional enrichment analysis

I ran edgeR on the airway RNA-Seq dataset to call DE genes between Ctrl and dexamethasone-treated cells, then ran GO Biological Process ORA and GSEA in clusterProfiler and plotted the results.

## 1. How to run

Requires R with `edgeR`, `clusterProfiler`, `org.Hs.eg.db`, `enrichplot`, `ggridges`, `ComplexHeatmap`, `ggplot2`, `patchwork` and `optparse`. I ran it inside the `stats` micromamba environment:

```bash
micromamba run -n stats make all
```

or step by step:

```bash
make data      # download design.csv and csv/gene_counts.csv
make edger     # edgeR, Dex vs Ctrl -> csv/edger.csv
make enrich    # ORA + GSEA -> csv/ora.csv, csv/ora_simple.csv, csv/gsea.csv
make plots     # plots -> results/
```

Parameters can be changed on the command line, for example `make enrich FDR=0.01 LFC=1 ONT=MF`.

## 2. What I did

1. **Differential expression.** edgeR calls 1,161 DE genes at FDR < 0.05 after filtering low-count genes, matching the course result.
2. **Background.** ORA uses the tested expressed genes with `org.Hs.eg.db` annotations as the background rather than the whole genome.
3. **ORA.** `enrichGO` is run separately on up- and down-regulated genes for GO Biological Process, then `simplify()` removes redundant terms before plotting.
4. **GSEA.** All tested genes are ranked by `sign(log2FC) * -log10(PValue)` so noisy low-count genes do not dominate the ends of the list, and `gseGO` finds 41 significant terms.

## 3. Results

### ORA: top terms in each direction

![Dot plot](results/dotplot.png)

![Bar plot](results/barplot.png)

In the up-regulated genes, "cellular response to hormone stimulus" shows up near the top and includes known glucocorticoid targets like PER1, KLF9, and FOXO1. Cell adhesion, actin cytoskeleton, and muscle process terms are also enriched, which makes sense for airway smooth muscle cells responding to dexamethasone.

The down-regulated terms point mostly to developmental signalling and extracellular matrix genes, including axon guidance, Notch, Hedgehog, TGF-β/BMP, and several collagens. Labels like "heart development" or "sensory organ morphogenesis" appear because those GO terms reuse the same general growth-factor and ECM genes, not because those organs are involved here.

"Vasculature development" shows up in both directions, driven by different genes on each side such as ADM and PPARG going up versus VEGFA and COL1A1 going down. Splitting ORA into up and down sets makes this much easier to interpret than pooling all DE genes together.

### Expression of the term genes

![Heatmap](results/heatmap.png)

Every term separates Ctrl and Dex cleanly, with consistent expression shifts across the replicates. `Dex_N61311` shows a noticeably weaker response than the other treated lines, while `Dex_N052611` and `Dex_N061011` respond most strongly.

### Term overlap network

![Network](results/network.png)

Up-regulated terms split into a few distinct clusters: hormone response, actin/adhesion and vasculature, extracellular matrix organization, muscle processes, and MAPK signalling. Down-regulated terms collapse into one dense cluster because the developmental categories share largely the same signalling genes, so even after `simplify()` they reflect one broad signal.

### GSEA

![GSEA running score](results/gsea_es.png)

![Ridgeplot](results/ridge.png)

Without needing a DE cutoff, GSEA picks up the same main up-regulated signals as ORA: hormone response, actin cytoskeleton, and cell adhesion. It also highlights glucose import and insulin response terms that ORA missed, fitting the metabolic effects of glucocorticoids. On the down-regulated side, it matches ORA on developmental terms like neuron fate commitment and additionally picks up tRNA aminoacylation, suggesting reduced translation activity after treatment.
