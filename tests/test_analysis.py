"""Tests that run the real analysis on the real table (downloads about 100 KB once)."""
import pytest

from solsplit import evaluate

pytestmark = pytest.mark.filterwarnings("ignore")


@pytest.fixture(scope="module")
def prep():
    try:
        return evaluate.prepare()
    except OSError as e:  # no network
        pytest.skip(f"cannot download the table: {e}")


def test_table_shape_and_audit(prep):
    a = evaluate.dataset_audit(prep)
    assert a["rows"] == 1128
    assert a["unique_molecules"] == 1117
    assert a["duplicate_groups"] == 11


def test_shipped_predictions_score_as_recorded(prep):
    rep = evaluate.replication(prep)
    assert rep["shipped_vs_measured"]["rmse"] == pytest.approx(0.910, abs=0.005)
    assert rep["refit_vs_shipped"]["pearson_r"] > 0.95


def test_scaffold_split_has_no_overlap_and_random_split_does(prep):
    sc = evaluate.one_split(prep, "scaffold", seed=0)
    rd = evaluate.one_split(prep, "random", seed=0)
    assert sc["leak_check"]["test_molecules_sharing_a_scaffold_with_training"] == 0
    assert sc["leak_check"]["test_molecules_identical_to_a_training_molecule"] == 0
    assert rd["leak_check"]["test_molecules_sharing_a_scaffold_with_training"] > 50


def test_every_model_beats_the_mean_baseline_on_both_splits(prep):
    for kind in ("random", "scaffold"):
        m = evaluate.one_split(prep, kind, seed=1)["metrics"]
        for name in ("linear_4_descriptors", "random_forest"):
            assert m[name]["rmse"] < m["mean_baseline"]["rmse"]


def test_a_run_is_repeatable(prep):
    a = evaluate.one_split(prep, "scaffold", seed=2)["metrics"]["random_forest"]["rmse"]
    b = evaluate.one_split(prep, "scaffold", seed=2)["metrics"]["random_forest"]["rmse"]
    assert a == b
