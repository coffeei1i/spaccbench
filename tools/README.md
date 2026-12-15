# Data preparation tools

These scripts create local SpaCCBench scenario bundles and harmonized method
score files. Large generated files are deliberately not packaged or committed
to Git.

| Script | Purpose | Inputs | Outputs |
|---|---|---|---|
| `build_scenario.py` | Per-scenario AnnData, candidate LR list, expression-derived reference signal, pathway activity | Full-gene AnnData, LR database, optional activity table or GMT | `<scn>.h5ad`, `<scn>_top25.csv`, `<scn>_gt_signal.parquet`, `<scn>_pw_act.parquet` |
| `build_adapter_scores.py` | Normalize a final cell-by-LR matrix | final CSV or parquet matrix | `<method>_<scn>_scores.parquet` |

`build_adapter_scores.py` accepts any method name when its input is already a
final cell-by-LR matrix. Its row index must already contain the correct cell or
spot barcodes; the tool does not infer barcodes from integer row numbers.
For LIANA and COMMOT, the generated filename is recognized by the built-in
file-backed adapters. For other method names, the parquet file is only a
standardized artifact; provide a custom adapter or place the corresponding CSV
in the manuscript handoff layout. This command does not register an adapter.

Install the preparation dependencies first:

```bash
pip install -e ".[data,pathway]"
```

The extras provide parquet output and the GSVA dependency used for D4.

## Preparing the reference and candidate panel

Build a separate bundle for each tissue section. Keep the original full gene
set and the stored, nonnegative `adata.X` with its gene names and location
identifiers. Gene symbols must match the LR database exactly, including case.
The panel and D2 reference use `X` by default, even when `raw` or a counts
layer is present. An archived `X` can contain non-integer expression values.
Substituting a counts layer can change both the panel and its order.

| Section key | Annotation in obs | Preferred coordinates | Rescale local ligand mean for panel ranking |
|---|---|---|---|
| `tha`, `ctx` | `subclass` | obs columns `x` and `y` | No |
| `e9.5` | `annotation` | `obsm["spatial"]` | Yes |
| `5xfad` | `annotation` | obs columns `imagerow` and `imagecol` | No |

The builder recognises `E9.5_E2S2.MOSTA` and `mouse_5XFAD_241` as aliases
and uses the short keys for output files. It falls back to `obsm["spatial"]`
or `obsm["X_spatial"]` if the specified columns are unavailable. It writes
the coordinates used for scoring to `obsm["spatial"]` in the output copy.

1. Convert each row of the selected matrix to counts per million using the
   full row total, then apply log1p. Divide each gene by its section maximum.
   Average ligand expression over the focal location and five nearest
   neighbours with equal weights. In E9.5, divide the local ligand mean by its
   section maximum once more. Multiply by the local receptor value. Score
   each pair by the mean of the largest 10% of products, rounding the number
   of locations down with a minimum of one, times its database source count.
2. Take the highest-scoring 25 pairs before type filtering. For each endpoint
   require at least 50 locations of its type, at least 5% expressing the gene
   and mean log1p CPM of at least 0.1. Choose the qualifying type with the
   highest mean for each gene. When both types coincide, use the next eligible
   receiver if available. Discard pairs missing either endpoint without
   refilling the panel. D1 divides by the number retained. The legacy suffix
   `_top25.csv` therefore denotes **up to 25 pairs** at default settings.
3. Build D2 separately from the selected matrix before the log-CPM transform.
   Scale each gene by its section maximum. Use Gaussian weights over the focal
   location and five neighbours, with bandwidth equal to their mean non-self
   distance. Rescale the smoothed ligand by its maximum and multiply by the
   focal receptor. The optional panel rescaling does not change D2 for a given pair.

For new datasets, `--expression-source raw` or `--expression-source layer:NAME`
is an explicit alternative for the panel and D2. Override annotations with
`--cell-type-col`. Other section keys default to `cell_type` and no additional
ligand rescaling. Use `--rescale-panel-ligand` or `--no-rescale-panel-ligand`
to override this setting. `--skip-type-filter` omits filtering and endpoint
labels for exploratory data without annotations. Record these choices when
comparing analyses.

## Pathway activity for D4

The mouse workflow reads the packaged GMT with mouse gene capitalisation,
for example `CD44` becomes `Cd44`, before matching genes to expression.
For a custom GMT use `load_gmt(path, species="mouse")` to apply the same
conversion explicitly. The original gene-set file is unchanged.

- To reproduce scores from a prepared analysis, pass `--pw-activity` with
  the matching location-by-pathway matrix. Use a CSV with location IDs in
  column one, or a parquet table indexed by location. Supply unique pathway
  names matching the GMT and exactly the same location IDs as the section.
  Rows are reordered by ID. Use the same pathway definitions during scoring.
- For a new GSVA analysis, supply `--kegg` and `--d4-input counts` to normalise
  full-gene `X` to 10,000 per location and log1p transform it. Use
  `--d4-input log1p` for already normalised and logged `X`. THA and CTX default
  to counts for this command. For other sections, specify the scale. The
  panel's `--expression-source` does not select the input to fresh GSVA.
- For D1–D3 alone, use `--skip-pw-act` in a fresh directory and request
  `--dims d1 d2 d3` during evaluation, or call `load_scenario(name, with_pathways=False)`.

The archived adult and non-adult analyses used different activity inputs.
The adult analyses used GSVA. The non-adult workflow normalised each row of
X to one million, applied log1p and summed the matched genes with equal
weights using WSUM. Supply these matrices through `--pw-activity` when
reproducing historical scores. Fresh GSVA and WSUM can produce different
pathway rankings and D4 values. The builder does not regenerate WSUM matrices.
The activity matrices and original method outputs are external inputs.

## Example commands

Use a directory separate from your source files.

~~~bash
# Reuse a prepared activity matrix
python tools/build_scenario.py --scenario tha \
    --adata /path/to/THA.h5ad \
    --lr-db spaccbench/data/unified_lr_db_mouse.csv \
    --pw-activity /path/to/THA_activity.csv \
    --output-dir /path/to/spaccbench_scenarios

# Build the panel and D2 reference only
python tools/build_scenario.py --scenario 5xfad \
    --adata /path/to/5XFAD.h5ad \
    --lr-db spaccbench/data/unified_lr_db_mouse.csv \
    --skip-pw-act --output-dir /path/to/spaccbench_scenarios

# Compute new activities from counts in X
python tools/build_scenario.py --scenario ctx \
    --adata /path/to/CTX.h5ad \
    --lr-db spaccbench/data/unified_lr_db_mouse.csv \
    --kegg spaccbench/data/kegg_mouse.gmt --d4-input counts \
    --output-dir /path/to/spaccbench_scenarios

# Harmonize a final location-by-LR score matrix
python tools/build_adapter_scores.py --method LIANA --scenario tha \
    --input-csv /path/to/THA_spotxLR.csv \
    --output-dir /path/to/spaccbench_scenarios
python tools/build_adapter_scores.py --method COMMOT --scenario tha \
    --input-csv /path/to/THA_commot.csv \
    --output-dir /path/to/spaccbench_scenarios
~~~

Set `SPACCBENCH_DATA_DIR` to the generated scenario directory before
evaluation. Keep generated `.h5ad`, parquet, method-output, and manuscript
output files outside Git; the repository ignores these large artifacts.
