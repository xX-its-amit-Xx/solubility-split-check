"""Fast tests that need no download."""
import numpy as np
import pytest

from solsplit import features, leaks, models, splits


def test_four_descriptors_of_benzene():
    logp, mw, rot, arom = features.four_descriptors("c1ccccc1")
    assert mw == pytest.approx(78.11, abs=0.02)
    assert rot == 0
    assert arom == 1.0
    assert logp > 1.0


def test_aromatic_proportion_of_toluene_is_six_sevenths():
    assert features.four_descriptors("Cc1ccccc1")[3] == pytest.approx(6 / 7)


def test_canonical_form_finds_the_same_molecule_written_two_ways():
    assert features.canonical("OCC") == features.canonical("CCO")


def test_scaffold_ignores_side_chains_and_is_empty_without_rings():
    assert features.scaffold("Cc1ccccc1") == features.scaffold("CCCc1ccccc1") == "c1ccccc1"
    assert features.scaffold("CCO") == ""


def test_unreadable_smiles_raises():
    with pytest.raises(ValueError):
        features.mol("not a molecule")


def test_random_split_is_a_partition_and_repeatable():
    tr, te = splits.random_split(100, 0.2, seed=3)
    assert len(te) == 20 and len(tr) == 80
    assert set(tr) | set(te) == set(range(100)) and not set(tr) & set(te)
    assert np.array_equal(te, splits.random_split(100, 0.2, seed=3)[1])


def test_scaffold_split_never_shares_a_group():
    groups = ["a"] * 30 + ["b"] * 5 + ["c"] * 5 + ["d"] * 5 + ["e"] * 5 + [f"s{i}" for i in range(50)]
    for seed in range(20):
        tr, te = splits.scaffold_split(groups, 0.2, seed)
        assert not {groups[i] for i in tr} & {groups[i] for i in te}
        assert set(tr) | set(te) == set(range(100))
        assert 20 <= len(te) <= 24
        assert "a" not in {groups[i] for i in te}, "a group bigger than the test budget stays in training"


def test_leak_counters():
    canon = ["A", "B", "A", "C"]
    scaf = ["x", "", "x", ""]
    assert leaks.exact_overlap(canon, [0, 1], [2, 3]) == 1
    assert leaks.scaffold_overlap(scaf, [0, 1], [2, 3]) == 1, "empty scaffolds must not count as shared"


def test_nearest_similarity_is_one_for_an_identical_molecule():
    fps = features.fingerprints(["CCO", "c1ccccc1", "CCO"])
    sim = leaks.nearest_train_similarity(fps, [0, 1], [2])
    assert sim[0] == pytest.approx(1.0)


def test_metrics_on_a_known_case():
    y, p = [0.0, 2.0], [1.0, 1.0]
    assert models.rmse(y, p) == pytest.approx(1.0)
    assert models.mae(y, p) == pytest.approx(1.0)
    assert models.r2(y, p) == pytest.approx(0.0)
    assert models.r2(y, y) == pytest.approx(1.0)


def test_mean_baseline_predicts_the_training_mean():
    m = models.MeanBaseline().fit(None, [1.0, 3.0])
    assert list(m.predict([0, 0, 0])) == [2.0, 2.0, 2.0]
