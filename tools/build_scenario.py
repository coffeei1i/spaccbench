"""Build a local scenario bundle from one AnnData section.

The candidate panel uses log1p CPM, equal local weights and database support.
D2 uses a separate Gaussian reference on the supplied expression matrix.
For historical sections use the original stored X and annotations. See tools/README.md.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# The four checked sections have distinct storage and panel conventions.
_ALIASES = {"e9.5_e2s2.mosta": "e9.5", "mouse_5xfad_241": "5xfad"}
_GROUPS = {"tha": "subclass", "ctx": "subclass", "e9.5": "annotation", "5xfad": "annotation"}
_COORD_COLUMNS = {"tha": ("x", "y"), "ctx": ("x", "y"), "5xfad": ("imagerow", "imagecol")}


def section_key(name):
    name = name.lower()
    return _ALIASES.get(name, name)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scenario", required=True, help="Section key such as tha, ctx, e9.5 or 5xfad")
    p.add_argument("--adata", required=True, type=Path, help="Full-gene AnnData section")
    p.add_argument("--lr-db", required=True, type=Path, help="Unified LR database CSV")
    p.add_argument("--kegg", type=Path, help="KEGG GMT for fresh GSVA calculation")
    p.add_argument("--output-dir", required=True, type=Path)
    p.add_argument("--cell-type-col", help="Override the section's annotation column")
    p.add_argument(
        "--expression-source", default="X", help="Panel and D2 input: X, raw or layer:NAME"
    )
    p.add_argument(
        "--skip-type-filter",
        action="store_true",
        help="Exploratory only: skip both cell-type filtering and annotation",
    )
    p.add_argument("--top-n", type=int, default=25)
    p.add_argument("--k-neighbours", type=int, default=5)
    p.add_argument("--top-pct-mean", type=float, default=0.10)
    p.add_argument(
        "--rescale-panel-ligand",
        action=argparse.BooleanOptionalAction,
        help="Rescale the local ligand mean before ranking (on by default only for E9.5)",
    )
    mode = p.add_mutually_exclusive_group()
    mode.add_argument(
        "--pw-activity", type=Path, help="Use a prepared location-by-pathway CSV or parquet"
    )
    mode.add_argument("--skip-pw-act", action="store_true", help="Prepare only D1-D3 inputs")
    mode.add_argument(
        "--d4-input",
        choices=["counts", "log1p"],
        help="State of full-gene X for a fresh GSVA run (default: counts for THA/CTX)",
    )
    args = p.parse_args()
    args.scenario = section_key(args.scenario)
    if (
        not args.scenario
        or Path(args.scenario).name != args.scenario
        or args.scenario in {".", ".."}
    ):
        p.error("Use a section name without a directory path.")
    if not args.skip_pw_act and args.pw_activity is None:
        if args.kegg is None:
            p.error("Fresh GSVA requires --kegg.")
        if args.d4_input is None:
            if args.scenario not in ("tha", "ctx"):
                p.error("Specify --d4-input for fresh GSVA, --pw-activity or --skip-pw-act.")
            args.d4_input = "counts"
    return args


def spatial_coordinates(adata, scenario):
    """Read coordinates in observation order, including the original Visium layout."""
    columns = _COORD_COLUMNS.get(section_key(scenario))
    if columns and all(col in adata.obs for col in columns):
        coords = adata.obs[list(columns)].to_numpy(dtype=float)
    elif "spatial" in adata.obsm:
        coords = np.asarray(adata.obsm["spatial"], dtype=float)
    elif "X_spatial" in adata.obsm:
        coords = np.asarray(adata.obsm["X_spatial"], dtype=float)
    else:
        raise ValueError(f"Missing spatial coordinates for {scenario!r}. Check obs and obsm.")
    if coords.ndim != 2 or coords.shape[0] != adata.n_obs or coords.shape[1] < 2:
        raise ValueError("Expected one row of at least two coordinates per location.")
    if not np.isfinite(coords[:, :2]).all():
        raise ValueError("Spatial coordinates must be finite.")
    return coords[:, :2]


def _expression(adata, source):
    """Keep gene names paired with the matrix they index, including AnnData.raw."""
    if source == "X":
        return adata.X, adata.var_names
    if source == "raw" and getattr(adata, "raw", None) is not None:
        return adata.raw.X, adata.raw.var_names
    if source.startswith("layer:") and source[6:] in getattr(adata, "layers", {}):
        return adata.layers[source[6:]], adata.var_names
    raise ValueError(f"Unavailable expression source {source!r}. Use X, raw or layer:NAME.")


def _annotate_panel(panel, labels, log_cpm):
    """Filter the already ranked panel. Do not backfill rejected pairs."""
    if labels.isna().any():
        raise ValueError("Missing cell-type labels. Supply complete annotations.")
    names = labels.astype(str).str.replace(" ", "_", regex=False)
    if names.str.fullmatch(r"\d+").all():
        names = "C" + names
    types, group, sizes = np.unique(names.to_numpy(), return_inverse=True, return_counts=True)
    group = group.ravel()

    def eligible(gene):
        values = log_cpm(gene)
        mean = np.bincount(group, weights=values) / sizes
        fraction = np.bincount(group, weights=(values > 0).astype(float)) / sizes
        valid = (sizes >= 50) & (fraction >= 0.05) & (mean >= 0.1)
        idx = np.flatnonzero(valid)
        # Stable sort preserves alphabetical order on tied group means.
        return types[idx[np.argsort(-mean[idx], kind="stable")]]

    rows = []
    for pair in panel.to_dict("records"):
        senders = eligible(pair["ligand"])
        receivers = eligible(pair["receptor"])
        if not len(senders) or not len(receivers):
            continue
        sender = senders[0]
        receiver = receivers[0]
        if sender == receiver and len(receivers) > 1:
            receiver = receivers[1]
        rows.append(dict(pair, sender_celltype=sender, receiver_celltype=receiver))
    if not rows:
        raise ValueError("No pair passed the historical cell-type filters. Check the annotations.")
    return pd.DataFrame(rows)


def _scale_by_max(x: np.ndarray) -> np.ndarray:
    return x / max(float(np.max(x)), 1e-12)


def _local_weights(coords: np.ndarray, k: int):
    """Reuse one neighbourhood for the uniform panel and Gaussian D2 averages."""
    from scipy.spatial import cKDTree

    n = len(coords)
    if not n or k < 0:
        raise ValueError("Expected at least one location and nonnegative k.")
    k = min(k, n - 1)
    focal = np.arange(n)[:, None]
    if not k:
        return focal, np.ones((n, 1))
    distances, idx = cKDTree(coords).query(coords, k=k + 1)
    other = idx != focal
    use = other & (other.cumsum(axis=1) <= k)
    idx = np.column_stack((focal, idx[use].reshape(n, k)))
    dist = np.column_stack((np.zeros(n), distances[use].reshape(n, k)))
    sigma = dist[:, 1:].mean(axis=1)
    positive = sigma[sigma > 0]
    sigma[sigma <= 0] = np.median(positive) if positive.size else 1.0
    weights = np.exp(-(dist**2) / (2 * sigma[:, None] ** 2 + 1e-12))
    return idx, weights / weights.sum(axis=1, keepdims=True)


def select_top25(
    adata,
    lr_db: pd.DataFrame,
    top_n: int = 25,
    k: int = 5,
    top_pct_mean: float = 0.10,
    cell_type_col: str | None = None,
    rescale_panel_ligand: bool | None = None,
    *,
    scenario: str = "",
    expression_source: str = "X",
    skip_type_filter: bool = False,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return the filtered panel and its location-by-pair D2 reference."""
    if top_n < 1 or not 0 < top_pct_mean <= 1:
        raise ValueError("Use a positive panel size and a top fraction in (0, 1].")
    key = section_key(scenario)
    cell_type_col = cell_type_col or _GROUPS.get(key, "cell_type")
    if not skip_type_filter and cell_type_col not in adata.obs:
        raise ValueError(f"Missing annotation {cell_type_col!r}. Specify --cell-type-col.")
    if not pd.Index(adata.obs_names).is_unique:
        raise ValueError("Location identifiers must be unique.")
    if rescale_panel_ligand is None:
        rescale_panel_ligand = key == "e9.5"
    matrix, genes = _expression(adata, expression_source)
    var_idx = {str(g): j for j, g in enumerate(genes)}
    if len(var_idx) != len(genes):
        raise ValueError("Gene names must be unique.")
    coords = spatial_coordinates(adata, key)
    n_cells = adata.n_obs
    neighbours, gaussian = _local_weights(coords, k)
    # Keep the stored reduction order for float32 sparse matrices.
    totals = np.asarray(matrix.sum(axis=1), dtype=float).ravel()
    if hasattr(matrix, "tocsc"):
        matrix = matrix.tocsc()
        values = matrix.data
    else:
        values = np.asarray(matrix)
    if not np.isfinite(values).all() or np.any(values < 0):
        raise ValueError("Expression must be finite and nonnegative.")
    per_million = 1e6 / np.maximum(totals, 1e-12)

    def expression(gene):
        column = matrix[:, var_idx[gene]]
        if hasattr(column, "toarray"):
            column = column.toarray()
        return np.asarray(column, dtype=float).ravel()

    def log_cpm(gene):
        return np.log1p(expression(gene) * per_million)

    rows = []
    print(f"[1/3] Scoring {len(lr_db)} candidate LR pairs ...", flush=True)
    for row in lr_db.itertuples(index=False):
        lig, rec = str(row.ligand).strip(), str(row.receptor).strip()
        if lig not in var_idx or rec not in var_idx:
            continue
        ligand = _scale_by_max(log_cpm(lig))
        receptor = _scale_by_max(log_cpm(rec))
        local_mean = ligand[neighbours].mean(axis=1)
        if rescale_panel_ligand:
            local_mean = _scale_by_max(local_mean)
        panel_signal = receptor * local_mean
        n_top = max(int(n_cells * top_pct_mean), 1)
        mean_top = float(np.partition(panel_signal, -n_top)[-n_top:].mean())
        n_sources = int(getattr(row, "n_sources", 1))
        rows.append(
            {
                "ligand": lig,
                "receptor": rec,
                "lr": f"{lig}-{rec}".lower(),
                "n_sources": n_sources,
                "score": n_sources * mean_top,
            }
        )

    if not rows:
        raise ValueError("No matched LR pair. Check exact gene symbols in the expression matrix.")
    scored = pd.DataFrame(rows).sort_values("score", ascending=False, kind="stable")
    top25 = scored.head(top_n).reset_index(drop=True)
    if not skip_type_filter:
        top25 = _annotate_panel(top25, adata.obs[cell_type_col], log_cpm)
    if top25.lr.duplicated().any():
        raise ValueError("Selected LR identifiers must be unique after lowercasing.")

    # D2 uses the selected input matrix directly, without the panel's log-CPM step.
    e_columns = {}
    for pair in top25.itertuples():
        ligand = _scale_by_max(expression(pair.ligand))
        receptor = _scale_by_max(expression(pair.receptor))
        smoothed = (ligand[neighbours] * gaussian).sum(axis=1)
        e_columns[pair.lr] = receptor * _scale_by_max(smoothed)
    return top25, pd.DataFrame(e_columns, index=adata.obs_names)


def _read_activity(path, obs_names):
    """Align a complete, precomputed activity matrix to location identifiers."""
    if path.suffix.lower() == ".parquet":
        activity = pd.read_parquet(path)
    elif path.suffix.lower() == ".csv":
        import csv

        with path.open(encoding="utf-8-sig", newline="") as handle:
            header = next(csv.reader(handle), [])[1:]
        if not header or not all(header) or len(header) != len(set(header)):
            raise ValueError("Pathway names must be unique and nonempty.")
        activity = pd.read_csv(path, dtype={0: str}, keep_default_na=False)
        activity = activity.set_index(activity.columns[0])
    else:
        raise ValueError("Use a CSV or parquet pathway matrix.")
    activity.index = activity.index.astype(str)
    expected = pd.Index(obs_names).astype(str)
    if (
        not activity.index.is_unique
        or not expected.is_unique
        or len(activity.index.symmetric_difference(expected))
        or "" in activity.index
    ):
        raise ValueError("Pathway matrix location identifiers must match the section exactly.")
    if (
        activity.empty
        or not activity.columns.is_unique
        or not all(isinstance(c, str) and c.strip() for c in activity.columns)
    ):
        raise ValueError("Expected unique named pathways.")
    activity = activity.loc[expected].astype(float)
    if not np.isfinite(activity.to_numpy()).all():
        raise ValueError("Pathway activity must be finite.")
    return activity


def main():
    args = parse_args()
    scn = args.scenario
    directory = args.output_dir
    h5ad_path = directory / f"{scn}.h5ad"
    top25_path = directory / f"{scn}_top25.csv"
    gt_path = directory / f"{scn}_gt_signal.parquet"
    pw_path = directory / f"{scn}_pw_act.parquet"
    sources = {p.resolve() for p in (args.adata, args.lr_db, args.pw_activity, args.kegg) if p}
    if any(p.resolve() in sources for p in (h5ad_path, top25_path, gt_path, pw_path)):
        raise ValueError("Use a separate output directory to protect the input files.")
    if args.skip_pw_act and pw_path.exists():
        raise ValueError("Existing pathway file would be stale. Use a fresh output directory.")

    import anndata as ad

    print(f"[0/3] Loading adata: {args.adata}", flush=True)
    adata = ad.read_h5ad(args.adata)
    adata.obsm["spatial"] = spatial_coordinates(adata, scn)
    panel, gt = select_top25(
        adata,
        pd.read_csv(args.lr_db),
        top_n=args.top_n,
        k=args.k_neighbours,
        top_pct_mean=args.top_pct_mean,
        cell_type_col=args.cell_type_col,
        rescale_panel_ligand=args.rescale_panel_ligand,
        scenario=scn,
        expression_source=args.expression_source,
        skip_type_filter=args.skip_type_filter,
    )

    print("[2/3] Preparing pathway input ...")
    activity = None
    if args.pw_activity is not None:
        activity = _read_activity(args.pw_activity, adata.obs_names)
    elif not args.skip_pw_act:
        from spaccbench.core.d4_pathway import compute_pathway_activity, load_gmt

        net = load_gmt(args.kegg, species="mouse" if scn in _GROUPS else None)
        activity = compute_pathway_activity(adata, net, input_state=args.d4_input)

    print(f"[3/3] Writing {len(panel)} pairs and scenario inputs to {directory} ...")
    directory.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(h5ad_path, compression="gzip")
    panel.to_csv(top25_path, index=False)
    gt.to_parquet(gt_path)
    if activity is not None:
        activity.to_parquet(pw_path)


if __name__ == "__main__":
    sys.exit(main())
