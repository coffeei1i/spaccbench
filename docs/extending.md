# Extending SpaCCBench with your own method

Install the data dependencies with `python -m pip install -e ".[data]"` from
the repository root. [Prepare the THA section](../tools/README.md), including
its pathway activity matrix, and set `SPACCBENCH_DATA_DIR` to that directory.
Run the Python blocks in order.

## 1. Generate your method scores

For a scenario such as `tha`, run your method on the scenario AnnData:

```python
from spaccbench.scenarios import load_scenario

scenario = load_scenario("tha")
adata = scenario.adata          # THA has 9,773 cells, 500 genes and 50 blank probes
candidate_lr = scenario.top25_lr  # expression-informed candidate LR strings

# Use adata and candidate_lr to generate your method's scores.
```

Save your predictions to `./my_outputs/tha.csv`. Put cell identifiers matching
`scenario.adata.obs_names` in the first column, then one numeric column per pair
such as `agt-agtr1a`. Each row must correspond to the original cell identifier.

## 2. Write your adapter

```python
import pandas as pd
from spaccbench import BaseAdapter, evaluate

class MyMethodAdapter(BaseAdapter):
    name = "MyMethod"

    def __init__(self, scores_dir):
        self.scores_dir = scores_dir

    def load_scores(self, scenario: str) -> pd.DataFrame:
        return pd.read_csv(f"{self.scores_dir}/{scenario}.csv", index_col=0)

adapter = MyMethodAdapter(scores_dir="./my_outputs")
result = evaluate(method=adapter, scenario=scenario, n_perm=200, seed=42)
print(result["d1"]["fraction"])
print(result["d2"]["pearson_r"])
```

The example uses 200 D4 permutations with the archived random seed of 42.
The default seed is 0. Set `n_perm=0` to skip the permutation test when you
only need the four scores.

## 3. Comparing methods within a section

For this comparison, place `liana_tha_scores.parquet` and
`commot_tha_scores.parquet` in `SPACCBENCH_DATA_DIR`. The built-in adapters
also accept CSV files with the same base names.

```python
from spaccbench import compose_cohort, evaluate

methods = ["LIANA", "COMMOT"]
results = [evaluate(m, scenario, n_perm=200, seed=42) for m in methods]
results.append(result)

table = compose_cohort(results)
print(table[["d1_fraction", "d2_pearson_r", "d3_morans_i", "d4_mean_auc",
             "composite_geo"]].sort_values("composite_geo", ascending=False))
```

The `composite_geo` column is the geometric mean of the four rank-normalised
scores described in the manuscript Methods.

## 4. Tips

### Column-name normalisation

`evaluate()` normalises common pair separators, numeric values, and duplicate
LR columns through `spaccbench.harmonize_score_matrix`. Canonical keys retain
hyphens inside gene symbols, such as `H2-aa-Cd4`. The preparation helper
[`tools/build_adapter_scores.py`](../tools/build_adapter_scores.py) applies the
same rules before writing parquet.

### Cell alignment

`evaluate()` reorders rows to match `scenario.adata.obs_names`. Missing cells
and unavailable values receive zeros. The evaluator rejects score matrices
with no matching cell identifiers.

### Computing individual metrics

Use the same aligned inputs when calling individual metric functions.

```python
from spaccbench import harmonize_score_matrix
from spaccbench.core import d1_detection, d2_fidelity, d3_spatial, d4_pathway

scores = harmonize_score_matrix(
    adapter.load_scores(scenario.name), cell_index=scenario.adata.obs_names
)
pairs = scenario.top25_lr
d1_result = d1_detection(scores, top25_lr=pairs)
d2_result = d2_fidelity(scores, reference=scenario.gt_signal, top25_lr=pairs)
d3_result = d3_spatial(scores, coords=scenario.coords, top25_lr=pairs, k=6)
d4_result = d4_pathway(
    scores, pw_act=scenario.pw_act, top25_lr=pairs,
    kegg=scenario.kegg, n_perm=200, seed=42,
)
```

### Custom scenarios

For an unregistered section, construct a [`Scenario`](../spaccbench/scenarios.py)
with `name`, `title`, `species`, `platform`, `adata`, `top25_lr`, `top25_table`,
`gt_signal`, `pw_act` and `kegg`. Provide the coordinates in
`adata.obsm["spatial"]` and pass the object directly to `evaluate`.
