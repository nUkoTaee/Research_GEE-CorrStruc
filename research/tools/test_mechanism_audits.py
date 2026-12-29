"""Fast checks for the added diagnostics, not a new simulation."""
import sys
from pathlib import Path
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from deep_failure_audit import separation, bernoulli_bounds
from audit_residual_structures import read_fev1, equal_cluster_bins
from gee_engine import Data


@pytest.mark.parametrize("x,y,expected", [
    ([-2, -1, 1, 2], [0, 0, 1, 1], "complete"),
    ([-1, 0, 0, 1], [0, 0, 1, 1], "quasi_complete"),
    ([-1, -1, 1, 1], [0, 1, 0, 1], "overlap"),
])
def test_separation_classification(x, y, expected):
    design = np.column_stack([np.ones(4), x])[:, None, :]
    data = Data(design, np.asarray(y, dtype=float)[:, None], np.zeros((4, 1)),
                np.ones((4, 1), bool), "binary")
    assert separation(data)["classification"] == expected


def test_binary_feasibility_is_stricter_than_matrix_positive_definiteness():
    matrix = np.array([[[1., .9], [.9, 1.]]])
    assert np.linalg.eigvalsh(matrix).min() > 0
    audit = bernoulli_bounds(np.array([[.2, .8]]), matrix, np.ones((1, 2), bool))
    assert audit["pairs_checked"] == 1 and audit["violating_pairs"] == 1
    assert audit["maximum_violation"] == pytest.approx(.65)


def test_residual_bins_weight_subjects_not_pairs():
    bins = equal_cluster_bins(np.ones(3), np.array([0., 0., 3.]), np.array([0, 0, 1]), np.array([0., 2.]))
    assert bins[0]["mean"] == 1.5
    assert bins[0]["subjects"] == 2 and bins[0]["pairs_or_observations"] == 3


def test_fev1_design_and_time_units():
    if not (Path(__file__).resolve().parents[2] / "dat/FEV1.txt").is_file():
        pytest.skip("Optional local FEV1 data missing (dat/FEV1.txt)")
    data, meta = read_fev1()
    assert data.n == 300 and data.mask.sum() == 1994
    assert meta["time_unit"] == "years"
    assert np.linalg.matrix_rank(data.x[data.mask]) == 6
    assert np.all(data.time[data.mask] >= 0)
