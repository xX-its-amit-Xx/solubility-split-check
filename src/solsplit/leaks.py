"""Checks for information crossing from the training set into the test set."""
from __future__ import annotations

import numpy as np
from rdkit import DataStructs


def exact_overlap(canon, train_idx, test_idx) -> int:
    """How many test molecules are the very same molecule as a training one."""
    train = {canon[i] for i in train_idx}
    return sum(1 for i in test_idx if canon[i] in train)


def scaffold_overlap(scaffolds, train_idx, test_idx) -> int:
    """How many test molecules share a ring skeleton with a training molecule.

    Molecules with no rings (empty scaffold) are not counted: "no ring" is not a
    shared skeleton.
    """
    train = {scaffolds[i] for i in train_idx if scaffolds[i]}
    return sum(1 for i in test_idx if scaffolds[i] and scaffolds[i] in train)


def nearest_train_similarity(fps, train_idx, test_idx) -> np.ndarray:
    """For each test molecule, Tanimoto similarity to its closest training molecule.

    Tanimoto similarity = shared substructure flags / flags present in either.
    1.0 means identical fingerprints, 0.0 means nothing in common.
    """
    train_fps = [fps[i] for i in train_idx]
    return np.array([max(DataStructs.BulkTanimotoSimilarity(fps[i], train_fps)) for i in test_idx])
