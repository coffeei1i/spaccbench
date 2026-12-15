"""Unified ligand-receptor database accessor.

Provides the species-stratified merged LR tables used by SpaCCBench. Each row
records its contributing resources in `sources`; the tables are not method
score outputs.
"""

from __future__ import annotations

import pandas as pd

from spaccbench.resources import resolve_data_file


def load_lr_db(species: str) -> pd.DataFrame:
    """Load the unified ligand-receptor database.

    Parameters
    ----------
    species : {"mouse", "human"}
        Species. Mouse pool: 8234 pairs; human pool: 7056 pairs.

    Returns
    -------
    pd.DataFrame
        Columns: ``ligand``, ``receptor``, ``n_sources``, ``sources``.

        - ``ligand`` / ``receptor``: gene symbols as stored in the species table.
        - ``n_sources``: number of source databases containing the pair.
        - ``sources``: semicolon-joined source DB names.

    Notes
    -----
    The mouse pool combines eligible native LR resources from the evaluated
    methods. Pairs present in multiple databases get a higher ``n_sources``
    weight in the candidate selection (see ``tools/build_scenario.py``), which
    may over-represent well-studied interactions.
    """
    species_lower = species.strip().lower()
    if species_lower not in {"mouse", "human"}:
        raise ValueError(f"species must be 'mouse' or 'human', got {species!r}")

    filename = f"unified_lr_db_{species_lower}.csv"
    try:
        return pd.read_csv(resolve_data_file(filename))
    except FileNotFoundError as e:
        raise FileNotFoundError(
            f"Unified LR database for {species!r} ({filename!r}) is not "
            f"available. See README for data setup."
        ) from e
