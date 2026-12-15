"""Scenario registry and loader.

A scenario bundles everything needed to evaluate a method on a specific
dataset:

- AnnData (cells, genes, spatial coords, cell type metadata)
- Panel of up to 25 LR pairs (lowercased ``ligand-receptor`` strings)
- Expression-derived reference signal E (cells × selected pairs)
- Pre-computed pathway activity matrix (cells × pathways)
- Species ("mouse" or "human")

Only small resources are packaged. Prepared scenario files must be supplied
through SPACCBENCH_DATA_DIR.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from spaccbench.resources import resolve_data_file

SCENARIO_REGISTRY: dict[str, dict[str, Any]] = {}
for _name, _title, _platform, _n in [
    ("tha", "Mouse hypothalamus (MERFISH)", "MERFISH", 9773),
    ("ctx", "Mouse cortico-striatal coronal section (MERFISH)", "MERFISH", 9943),
    ("e9.5", "Mouse embryo at E9.5", "Stereo-seq", 4356),
    ("5xfad", "Mouse 5XFAD section", "Visium", 2615),
]:
    SCENARIO_REGISTRY[_name] = {
        "name": _name,
        "title": _title,
        "species": "mouse",
        "platform": _platform,
        "n_cells_expected": _n,
        "files": {
            "adata": f"{_name}.h5ad",
            "top25": f"{_name}_top25.csv",
            "gt": f"{_name}_gt_signal.parquet",
            "pw_act": f"{_name}_pw_act.parquet",
            "kegg": "kegg_mouse.gmt",
        },
    }


@dataclass
class Scenario:
    """Container for everything an ``evaluate`` call needs."""

    name: str
    title: str
    species: str
    platform: str
    adata: Any  # AnnData
    top25_lr: list[str]  # lowercased ligand-receptor strings
    top25_table: pd.DataFrame  # original candidate panel CSV (with sender/receiver cell-type, scores, ...)
    gt_signal: pd.DataFrame  # cells × selected pairs reference signal E
    pw_act: pd.DataFrame  # locations × pathways
    kegg: pd.DataFrame  # long-format pathway-gene table

    @property
    def coords(self) -> np.ndarray:
        """Return spatial coordinates from ``adata.obsm['spatial']``."""
        if "spatial" not in self.adata.obsm:
            raise KeyError(f"Scenario {self.name!r}: adata.obsm has no 'spatial' field.")
        return np.asarray(self.adata.obsm["spatial"], dtype=float)


# ----- Data resolution --------------------------------------------------------


def _resource_path(filename: str) -> Path:
    """Resolve a prepared scenario file from external or packaged data."""
    try:
        return resolve_data_file(filename)
    except FileNotFoundError as e:
        raise FileNotFoundError(
            f"Prepare scenario data file {filename!r} with "
            f"python tools/build_scenario.py or place the prepared file "
            f"under SPACCBENCH_DATA_DIR."
        ) from e


# ----- Public API -------------------------------------------------------------


def list_scenarios() -> list[dict[str, Any]]:
    """Return registered scenario metadata without checking data files."""
    return [
        {
            "name": meta["name"],
            "title": meta["title"],
            "species": meta["species"],
            "platform": meta["platform"],
            "n_cells_expected": meta["n_cells_expected"],
        }
        for meta in SCENARIO_REGISTRY.values()
    ]


def load_scenario(name: str, *, with_pathways: bool = True) -> Scenario:
    """Load a scenario by name.

    Parameters
    ----------
    name : str
        Section key as listed by list_scenarios().
    with_pathways : bool
        Set to False for D1-D3 only. The pathway and KEGG tables will be empty.

    Returns
    -------
    Scenario
        Container with adata, top25_lr, gt_signal, pw_act, kegg ready for
        ``evaluate``.

    Raises
    ------
    KeyError
        If ``name`` is not in the registry.
    FileNotFoundError
        If one or more required prepared data files are missing.
    """
    if name not in SCENARIO_REGISTRY:
        raise KeyError(f"Unknown scenario {name!r}. Known: {sorted(SCENARIO_REGISTRY)}")
    meta = SCENARIO_REGISTRY[name]

    # Lazy import: anndata is heavy.
    import anndata as ad

    adata_path = _resource_path(meta["files"]["adata"])
    top25_path = _resource_path(meta["files"]["top25"])
    gt_path = _resource_path(meta["files"]["gt"])

    adata = ad.read_h5ad(adata_path)
    top25_table = pd.read_csv(top25_path)

    if "lr" in top25_table.columns:
        top25_lr = [str(x).lower().strip() for x in top25_table["lr"].tolist()]
    elif {"ligand", "receptor"}.issubset(top25_table.columns):
        top25_lr = [
            f"{str(ligand).lower().strip()}-{str(receptor).lower().strip()}"
            for ligand, receptor in zip(top25_table["ligand"], top25_table["receptor"])
        ]
    else:
        raise ValueError(
            f"top25 table for {name!r} must contain either an 'lr' column or "
            f"both 'ligand' and 'receptor' columns. Got {list(top25_table.columns)}"
        )

    gt_signal = _read_table(gt_path)
    if with_pathways:
        from spaccbench.core.d4_pathway import load_gmt

        pw_act = _read_table(_resource_path(meta["files"]["pw_act"]))
        kegg = load_gmt(_resource_path(meta["files"]["kegg"]), species=meta["species"])
    else:
        pw_act, kegg = pd.DataFrame(), pd.DataFrame()

    return Scenario(
        name=name,
        title=meta["title"],
        species=meta["species"],
        platform=meta["platform"],
        adata=adata,
        top25_lr=top25_lr,
        top25_table=top25_table,
        gt_signal=gt_signal,
        pw_act=pw_act,
        kegg=kegg,
    )


def _read_table(path: Path) -> pd.DataFrame:
    """Read CSV or parquet by suffix."""
    suffix = path.suffix.lower()
    if suffix == ".parquet":
        return pd.read_parquet(path)
    if suffix in {".csv", ".tsv"}:
        sep = "," if suffix == ".csv" else "\t"
        return pd.read_csv(path, sep=sep, index_col=0)
    raise ValueError(f"Unsupported table format: {path}")
