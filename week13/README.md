# Week 13: Evaluate differential expression on simulated data

I simulated RNA-Seq counts with a known answer (3 A vs 3 B, 10,000 genes, low dispersion), ran edgeR and DESeq2, and compared their calls (`FDR < 0.05`) with the truth.

## 1. How to run

Requires R with `PROPER`, `edgeR`, `DESeq2`, and `optparse` (the `stats` environment).

```bash
make scripts         # download the course scripts into src/
make all             # simulate, run edgeR and DESeq2, evaluate (SEED=84)
make seeds           # repeat for 11 seeds -> results/evaluation_seeds.csv
make repeat          # simulate the same seed twice and compare
```

My evaluation script is `src/evaluate.r`. Results go to `results/seed<N>/`. `evaluation.csv` holds the scores, and `errors.csv` lists every FP and FN gene.

- Genes a method filtered out count as not significant, so a filtered changed gene is a FN.
- Only the 3,408 genes with at least one read are counted. The others have zero reads and would only add TN.

## 2. How many TP, FP, TN, and FN did you get?

With seed 84, 163 of the 3,408 genes are changed.

| Method | TP | FP | TN | FN |
|---|---|---|---|---|
| edgeR | 46 | 4 | 3241 | 117 |
| DESeq2 | 57 | 18 | 3227 | 106 |

Both methods miss most changed genes. More than half of edgeR's FN (63 of 117) were removed by its filter before testing.

Examples (counts are A1-A3 | B1-B3):

- **GENE-7570**, FP for both (302 326 372 | 821 944 712): B is consistently about 2.5 times higher, so the data looks like a real change.
- **GENE-7232**, FP for DESeq2 only (1 5 5 | 14 86 15): the call comes from one outlier, B2 = 86.
- **GENE-813**, FN for edgeR only (8 20 14 | 3 1 2): too few reads, so edgeR's filter removed it before testing.

## 3. Do edgeR and DESeq2 produce the same results?

No, but they agree where both make a call. All 50 edgeR genes are also significant in DESeq2. DESeq2 adds 25 more: 11 TP and 14 FP.

The differences come from two places:

- **Filtering.** DESeq2 tests 2,804 genes and edgeR tests 2,201, so edgeR loses more low-count changed genes before testing.
- **Testing.** DESeq2 is less cautious with noisy genes, such as GENE-7232.

## 4. Which method seems to be more accurate?

My scoring formulas:

- **Precision** = TP / (TP + FP). **Observed FDR** = 1 - precision.
- **Recall** = TP / (TP + FN).
- **F1** = 2 · precision · recall / (precision + recall).
- **MCC** = (TP·TN - FP·FN) / sqrt((TP+FP)(TP+FN)(TN+FP)(TN+FN)), my main score.

Accuracy is misleading here. Only 5% of genes changed, so calling nothing still scores 0.95. MCC uses all four cells and is near 0 for such a method.

Averages over 11 seeds:

| Method | Precision | Observed FDR | Recall | F1 | MCC |
|---|---|---|---|---|---|
| edgeR | 0.956 | 0.043 | 0.367 | 0.529 | 0.581 |
| DESeq2 | 0.846 | 0.152 | 0.423 | 0.563 | 0.585 |

I consider edgeR more accurate. Its observed FDR (4.3%) matches the 5% it claims. DESeq2 finds about 10 more real genes per run, but its observed FDR is 15%, three times what it reports. MCC is essentially tied. Use DESeq2 if finding more candidates matters more than a clean list.

## 5. If you rerun the simulation, do you get the same results?

- **Same seed: yes.** `make repeat` produces byte-identical counts.
- **No seed: no.** The script's default picks a random seed from 1 to 100.
- **Different seeds: the numbers change, but the pattern holds.** Across 11 seeds, edgeR TP ranges from 46 to 78 and DESeq2 TP from 57 to 86. In every seed, edgeR has the higher precision and DESeq2 the higher recall.
