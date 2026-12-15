# Output harmonization

SpaCCBench compares methods after converting raw outputs into a common
cell-by-ligand-receptor score matrix. This document describes that common
format and how the manuscript scripts harmonized the ten evaluated methods.

## Common score matrix

Each evaluated method is represented as a `pandas.DataFrame`:

| Axis | Requirement |
|---|---|
| Rows | Cell or spot barcodes, aligned to `adata.obs_names` for the sample |
| Columns | Ligand-receptor pairs formatted as `Ligand-Receptor` |
| Values | Per-cell or per-spot communication scores; larger values mean stronger inferred communication |

Each row represents a location such as a cell, bin or capture spot. Use the
native location-level score when available. For COMMOT and stCase, sum
incoming and outgoing weights and count each self-edge once. For SPIDER,
assign each interface score to both endpoints and sum the incident scores at
each location. StereoSiTE reports outgoing intensity and Spacia reports a
receiver-side score. The benchmark does not assign a cluster average to every
cell. Supply the converted location-by-pair matrix to the public loader.
Supplementary Table S4 describes all ten conversions.

## Normalization rules used in the manuscript scripts

The shared implementation is `spaccbench.harmonization.harmonize_score_matrix`.
Both the package adapters and `manuscript_scripts/run_benchmark.py` call this
function. The key rules are:

1. **Cell alignment.** Each raw matrix is reindexed to `adata.obs_names`.
   Rows are aligned to the benchmark cell index with `0.0` used for cells without an emitted score.
   A non-empty matrix with no matching barcodes is rejected rather than
   interpreted as an all-zero result.
2. **Numeric coercion.** Numeric values are standardized and unavailable entries are represented as `0.0`.
3. **LR naming.** LR names are normalized to `Ligand-Receptor` by replacing
   separators such as `^`, `_`, or `::` where needed.
4. **Multi-receptor pairs.** For names such as `TGFB1-TGFBR1_TGFBR2`, the
   public harmonizer keeps the first receptor (`TGFB1-TGFBR1`).
5. **Duplicate columns.** If LR names become duplicated after normalization,
   columns are summed.
6. **LR-pair coverage.** Pairs absent from a method output remain absent; each
   downstream metric records or skips them according to its documented rule.

These choices provide a common row index, LR naming convention, and numeric
missing-value policy without claiming that every method emits the same LR set.

## Expected final handoff files

The shared evaluation loader expects the following final score matrices.

| Method | Final handoff pattern | Loader behavior or prerequisite |
|---|---|---|
| LIANA | `{sample}_spotxLR.csv` | Columns normalized with first-receptor matching. |
| LARIS | `{sample}_prepare_CellByLR.csv` | `Ligand::Receptor` columns are converted to `Ligand-Receptor`. |
| stLearn | `{sample}_SPOTxLR_lr_scores.csv` | Uses `spot_id` as index when present. |
| StereoSiTE | `{sample}/{sample}_LR_intensity_matrix.csv` or `{sample}_LR_intensity_matrix.csv` | Supports nested and flat layouts. |
| COMMOT | `{sample}/{sample}.csv` | Uses the first column as the cell/spot index. |
| SPIDER | `{sample}/{sample}.csv` or first CSV in matched sample directory | Supports exact and suffix-matched sample directories. |
| Spacia | `{sample}_cellxLR_spacia.csv` | Per-interaction outputs must be aggregated before handoff. |
| CellAgentChat | `{sample}/out/cell_receiving_scores_FINAL.csv` | The index must already contain cell barcodes; integer indices are not repaired by this loader. |
| stCase | `{sample}/{sample}.csv` | Uses the first column as the cell/spot index. |
| SpaCcLink | `{sample}_ALL_LR_cellxLR.csv` or `{sample}_LR_scores.csv` | Converts first `_` separator to `-` when no hyphen is present. |

## Public adapter contract

For the installable package, a method adapter only needs to implement:

```python
def load_scores(self, scenario: str) -> pandas.DataFrame:
    ...
```

The returned matrix should already follow the common score-matrix contract
above. See [`extending.md`](extending.md) for a minimal adapter example.

## How harmonized outputs enter D1-D4

After harmonization, SpaCCBench evaluates each method on the same section-specific
panel of up to 25 LR pairs. D1 uses the retained panel size as its denominator.

- **D1 candidate-panel coverage** counts pairs with a positive score at any location.
- **D2 local expression concordance** averages evaluable Pearson correlations
  with the Gaussian-smoothed local reference.
- **D3 spatial autocorrelation** averages evaluable Moran's I values on a
  symmetric binary six-nearest-neighbour graph. Geary's C is an extra diagnostic.
- **D4 receptor-pathway concordance:** agreement between detected LR scores and
  receptor-associated KEGG pathway activity.

The composite score is calculated from rank-normalized D1-D4 scores, so the
benchmark summarizes cross-perspective consistency rather than a single
absolute accuracy value.
