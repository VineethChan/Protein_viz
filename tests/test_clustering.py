"""Unit tests for the spatial-clustering primitives."""
import numpy as np

from analysis import (
    _radius_of_gyration,
    _single_linkage_clusters,
    compute_contact_numbers,
)


def test_single_linkage_two_separate_clusters():
    # Two tight triplets far apart along x.
    coords = np.array(
        [
            [0, 0, 0], [1, 0, 0], [2, 0, 0],       # cluster A
            [100, 0, 0], [101, 0, 0], [102, 0, 0],  # cluster B
        ],
        dtype=float,
    )
    groups = _single_linkage_clusters(list(range(6)), coords, eps=5.0)
    sizes = sorted(len(g) for g in groups)
    assert sizes == [3, 3]


def test_single_linkage_merges_within_eps():
    coords = np.array([[0, 0, 0], [3, 0, 0], [6, 0, 0]], dtype=float)
    groups = _single_linkage_clusters([0, 1, 2], coords, eps=4.0)
    assert len(groups) == 1
    assert sorted(groups[0]) == [0, 1, 2]


def test_seq_gap_filter_rejects_backbone_adjacent():
    # Three points within eps, but sequence-consecutive residues 10,11,12.
    coords = np.array([[0, 0, 0], [3, 0, 0], [6, 0, 0]], dtype=float)
    resn = np.array([10, 11, 12])
    groups = _single_linkage_clusters(
        [0, 1, 2], coords, eps=4.0, residue_numbers=resn, seq_gap=4
    )
    # With the gap filter, no sequence-distal contacts remain -> all singletons.
    assert sorted(len(g) for g in groups) == [1, 1, 1]


def test_seq_gap_filter_keeps_distal_contacts():
    coords = np.array([[0, 0, 0], [3, 0, 0]], dtype=float)
    resn = np.array([10, 200])  # far apart in sequence
    groups = _single_linkage_clusters(
        [0, 1], coords, eps=4.0, residue_numbers=resn, seq_gap=4
    )
    assert len(groups) == 1


def test_radius_of_gyration_compact_vs_elongated():
    compact = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]], dtype=float)
    elongated = np.array([[0, 0, 0], [10, 0, 0], [20, 0, 0], [30, 0, 0]], dtype=float)
    assert _radius_of_gyration(compact) < _radius_of_gyration(elongated)


def test_radius_of_gyration_single_point_is_zero():
    assert _radius_of_gyration(np.array([[1.0, 2.0, 3.0]])) == 0.0


def test_contact_numbers_core_higher_than_surface():
    # A dense cluster plus one isolated (surface-like) point.
    coords = np.array(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [50, 50, 50]],
        dtype=float,
    )
    counts = compute_contact_numbers(coords, radius=5.0)
    assert counts[-1] == 0            # isolated point has no neighbours
    assert counts[0] >= 3            # core point is surrounded
    assert counts[:4].min() > counts[-1]
