# Data access

All spatial transcriptomics datasets analysed in the manuscript were obtained
from public repositories. Raw datasets are not duplicated in this Git
repository.

| Scenario | Public source |
|---|---|
| THA and CTX mouse adult-brain MERFISH | Allen Brain Cell Atlas, MERFISH-C57BL6J-638850: https://alleninstitute.github.io/abc_atlas_access/descriptions/MERFISH-C57BL6J-638850.html |
| Postnatal mouse brain Stereo-seq | CNGB accession CNP0003837: https://db.cngb.org/search/?q=CNP0003837 ; processed record: https://doi.org/10.12412/BSDC.1699433096.20001 |
| Mouse organogenesis Stereo-seq | MOSTA, CNGB STOmics DB: processed dataset STDS0000058 (https://doi.org/10.26036/STDS0000058); raw Stereo-seq accession CNP0001543; portal: https://db.cngb.org/stomics/mosta/ |
| Mouse intracerebral haemorrhage Stereo-seq | CNGB STOmics DB accession STT0000047: https://db.cngb.org/stomics/stmich/ |
| Mouse 5XFAD 10x Visium | Gene Expression Omnibus accession GSE174321: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE174321 |

## Prepared scenario files

The built-in section keys are `tha`, `ctx`, `e9.5` and `5xfad`. Use
[the preparation guide](../tools/README.md) for matrix, annotation and
coordinate conventions. The source datasets above cover additional sections.
Their historical input bundles and method outputs are not packaged.

For each section key, `tools/build_scenario.py` produces the following files.

- `<key>.h5ad`
- `<key>_top25.csv`
- `<key>_gt_signal.parquet`
- `<key>_pw_act.parquet` for runs including D4

Store them outside the repository and set `SPACCBENCH_DATA_DIR` to that
directory. The loader uses the packaged `kegg_mouse.gmt` unless an external
file with the same name is supplied.

## D4 inputs by section

THA and CTX used GSVA. For the other entries, the archived workflow used
equal-weight gene sums (WSUM) after normalising each location to one million
counts and applying `log1p`. To reproduce D4, pass the matching activity matrix
to [the preparation tool](../tools/README.md#pathway-activity-for-d4) with
`--pw-activity`. Recomputing these matrices with GSVA can change the scores.

## Repository contents

The repository distributes the unified mouse and human LR tables, the mouse
KEGG gene-set file, static manuscript summary tables, and the shared metric
implementation. Given prepared scenario files and final external-method
matrices, `manuscript_scripts/run_benchmark.py` recomputes THA and CTX metric and cohort
tables that can be used for independent plotting and method comparison.
