"""Run the whole analysis and return plain numbers."""
from __future__ import annotations

from collections import Counter

import numpy as np

from . import data, features, leaks, models, splits

MODELS = ["mean_baseline", "linear_4_descriptors", "random_forest", "shipped_predictions"]
SPLITS = ["random", "scaffold"]


def prepare(path=data.DEFAULT_PATH):
    df = data.load(path)
    smi = df["smiles"].tolist()
    return {
        "df": df,
        "y": df["measured"].to_numpy(),
        "shipped": df["shipped"].to_numpy(),
        "X4": features.descriptor_matrix(smi),
        "Xfp": features.fingerprint_matrix(smi),
        "fps": features.fingerprints(smi),
        "canon": [features.canonical(s) for s in smi],
        "scaffolds": [features.scaffold(s) for s in smi],
    }


def dataset_audit(prep) -> dict:
    """Facts about the table itself, before any model is trained."""
    canon, y = prep["canon"], prep["y"]
    counts = Counter(canon)
    dup_groups = {c: n for c, n in counts.items() if n > 1}
    by = {}
    for c, v in zip(canon, y):
        by.setdefault(c, []).append(float(v))
    spreads = [max(v) - min(v) for c, v in by.items() if len(v) > 1]
    sc = Counter(prep["scaffolds"])
    return {
        "rows": len(canon),
        "unique_molecules": len(counts),
        "duplicate_groups": len(dup_groups),
        "rows_in_duplicate_groups": int(sum(dup_groups.values())),
        "duplicate_groups_with_different_measurements": int(sum(1 for s in spreads if s > 0)),
        "largest_measurement_gap_between_duplicates": float(max(spreads)) if spreads else 0.0,
        "unique_scaffolds": len(sc),
        "molecules_with_no_ring": int(sc.get("", 0)),
        "scaffolds_seen_once": int(sum(1 for s, n in sc.items() if n == 1 and s)),
    }


def replication(prep) -> dict:
    """Part A: does a fresh fit of the same four-input form match what shipped?"""
    y, shipped, X4 = prep["y"], prep["shipped"], prep["X4"]
    lin = models.make_linear().fit(X4, y)
    refit = lin.predict(X4)
    return {
        "n": int(len(y)),
        "shipped_vs_measured": {"rmse": models.rmse(y, shipped), "mae": models.mae(y, shipped), "r2": models.r2(y, shipped)},
        "refit_vs_measured_in_sample": {"rmse": models.rmse(y, refit), "mae": models.mae(y, refit), "r2": models.r2(y, refit)},
        "refit_vs_shipped": {
            "pearson_r": float(np.corrcoef(refit, shipped)[0, 1]),
            "rmse_between_them": models.rmse(shipped, refit),
            "max_abs_difference": float(np.max(np.abs(shipped - refit))),
        },
        "refit_coefficients": dict(zip(features.FOUR, map(float, lin.coef_))) | {"intercept": float(lin.intercept_)},
    }


def one_split(prep, kind: str, seed: int, test_fraction: float = 0.2) -> dict:
    y = prep["y"]
    n = len(y)
    if kind == "random":
        tr, te = splits.random_split(n, test_fraction, seed)
    elif kind == "scaffold":
        tr, te = splits.scaffold_split(prep["scaffolds"], test_fraction, seed)
    else:
        raise ValueError(kind)
    Xall = np.hstack([prep["Xfp"], prep["X4"]])
    preds = {
        "mean_baseline": models.MeanBaseline().fit(None, y[tr]).predict(te),
        "linear_4_descriptors": models.make_linear().fit(prep["X4"][tr], y[tr]).predict(prep["X4"][te]),
        "random_forest": models.make_forest(seed).fit(Xall[tr], y[tr]).predict(Xall[te]),
        "shipped_predictions": prep["shipped"][te],
    }
    sim = leaks.nearest_train_similarity(prep["fps"], tr, te)
    return {
        "kind": kind,
        "seed": seed,
        "n_train": int(len(tr)),
        "n_test": int(len(te)),
        "metrics": {m: {"rmse": models.rmse(y[te], p), "mae": models.mae(y[te], p), "r2": models.r2(y[te], p)} for m, p in preds.items()},
        "leak_check": {
            "test_molecules_identical_to_a_training_molecule": leaks.exact_overlap(prep["canon"], tr, te),
            "test_molecules_sharing_a_scaffold_with_training": leaks.scaffold_overlap(prep["scaffolds"], tr, te),
            "median_similarity_to_nearest_training_molecule": float(np.median(sim)),
            "share_of_test_with_similarity_at_least_0.7": float(np.mean(sim >= 0.7)),
        },
    }


def summarise(runs) -> dict:
    out = {}
    for kind in SPLITS:
        rs = [r for r in runs if r["kind"] == kind]
        out[kind] = {"seeds": len(rs), "n_test_min": min(r["n_test"] for r in rs), "n_test_max": max(r["n_test"] for r in rs), "models": {}, "leak_check": {}}
        for m in MODELS:
            for metric in ("rmse", "mae", "r2"):
                v = np.array([r["metrics"][m][metric] for r in rs])
                out[kind]["models"].setdefault(m, {})[metric] = {"mean": float(v.mean()), "sd": float(v.std(ddof=1)) if len(v) > 1 else 0.0, "min": float(v.min()), "max": float(v.max())}
        for k in rs[0]["leak_check"]:
            v = np.array([r["leak_check"][k] for r in rs], dtype=float)
            out[kind]["leak_check"][k] = {"mean": float(v.mean()), "min": float(v.min()), "max": float(v.max())}
    return out


def run_all(path=data.DEFAULT_PATH, seeds=range(10), test_fraction: float = 0.2) -> dict:
    prep = prepare(path)
    runs = [one_split(prep, kind, s, test_fraction) for kind in SPLITS for s in seeds]
    return {
        "data": {"url": data.URL, "sha256": data.SHA256},
        "dataset_audit": dataset_audit(prep),
        "replication": replication(prep),
        "summary": summarise(runs),
        "runs": runs,
    }
