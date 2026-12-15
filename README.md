# SpaCCBench: a scenario-aware four-dimensional benchmark for spatial cell-cell communication

[![CI](https://github.com/coffeei1i/spaccbench/actions/workflows/ci.yml/badge.svg)](https://github.com/coffeei1i/spaccbench/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

SpaCCBench compares spatial cell–cell communication methods within each tissue
section. It evaluates predictions at individual cells, bins or spots using four
metrics and combines their within-section ranks.

## Getting started with v0.2.0

- [Inspect the THA and CTX results](examples/results/README.md) or [verify the reported ranks](#checking-the-reported-ranks).
- [Prepare a section](tools/README.md) and [evaluate your own method](docs/extending.md).
- [Find the source datasets and required inputs](docs/data_access.md) for the 24 benchmark entries.

The package includes four section configurations and two summary tables.
Rebuild older bundles with the current section-specific settings. Align scores
to the original location identifiers before comparing methods.

## Benchmark overview

![Overview of the SpaCCBench four-dimensional evaluation framework](docs/figures/figure1.png)

*Figure 1. Overview of the SpaCCBench four-dimensional evaluation framework.*

## Installation

~~~bash
python -m pip install "spaccbench[data] @ git+https://github.com/coffeei1i/spaccbench.git@v0.2.0"
~~~

Use Python 3.9 or later. For a local checkout, run
`python -m pip install -e ".[data]"` from the repository root.
Install `.[data,pathway]` to compute new GSVA activities.

## Four-dimensional framework

| Dimension | Primary metric | Evaluation question |
|---|---|---|
| D1 | Candidate-panel coverage | What fraction of candidate pairs receive a positive score at one or more locations? |
| D2 | Pearson correlation | Do location-level scores agree with the Gaussian-smoothed local expression reference? |
| D3 | Moran's I | Are inferred communication scores spatially coherent? |
| D4 | Mean AUC | Do detected interactions track receptor-associated pathway activity? |

Within each section, tied values receive their average rank. The composite
score is the geometric mean of the four rank scores. D3 uses a symmetric
binary graph formed by the union of six-nearest-neighbour links.

## Checking the reported ranks

![Four-dimensional evaluation of ten spatial CCC methods on THA and CTX MERFISH](docs/figures/figure2.png)

*Figure 2. Four-dimensional evaluation of ten spatial CCC methods on THA and CTX MERFISH.*

[THA](examples/results/THA_method_scores.csv) and [CTX](examples/results/CTX_method_scores.csv)
contain the method-level scores for Figure 2. Run the following commands from
the repository root to recompute the ranks and composites from D1–D4.

~~~bash
python -m pip install -e ".[dev]"
python -m pytest tests/test_manuscript_examples.py
~~~

## Evaluating another method

[Prepare a section](tools/README.md) and set `SPACCBENCH_DATA_DIR` to its
directory. The example reads `my_outputs/tha.csv` with cell identifiers in
the first column and one column per ligand–receptor pair. Supply your own
predictions and the corresponding pathway activity matrix.

~~~python
import pandas as pd
from spaccbench import BaseAdapter, evaluate


class MyMethodAdapter(BaseAdapter):
    name = "MyMethod"

    def __init__(self, scores_path):
        self.scores_path = scores_path

    def load_scores(self, scenario):
        return pd.read_csv(self.scores_path, index_col=0)


result = evaluate(
    method=MyMethodAdapter("my_outputs/tha.csv"),
    scenario="tha",
    n_perm=200,
    seed=42,
)
~~~

See the [adapter tutorial](docs/extending.md) and [score matrix format](docs/output_harmonization.md).
To compare all ten methods on THA and CTX, follow the [batch instructions](manuscript_scripts/README.md)
using the [method versions and input files](docs/method_runs.md).

## Citation

~~~bibtex
@article{spaccbench2026,
  title  = {SpaCCBench: a scenario-aware four-dimensional benchmark for spatial cell-cell communication},
  author = {Xu, Yiheng and Zhang, Zimu and Liu, Shuqi and Wang, Lifang and He, Youzhe and Li, Xiao-Ming and Yu, Bin},
  year   = {2026},
  note   = {Submitted to BMC Bioinformatics}
}
~~~

## Development

~~~bash
git clone https://github.com/coffeei1i/spaccbench.git
cd spaccbench
pip install -e ".[dev]"
pytest tests/
~~~

See [tests/README.md](tests/README.md) for the scope of each test module.

## License

MIT. See LICENSE.
