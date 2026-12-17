"""Tests for choppy.constraints: the overlap grid, condition maps and the conditions.

Tests marked xfail document known bugs (see the reason). xfail is strict, so once a bug
is fixed the test starts to "XPASS" and fails the run: remove the marker then.
"""
import re
import warnings
from dataclasses import dataclass

import numpy as np
import pytest

from choppy.constraints import (
    AbstractProfiler,
    AbstractScorer,
    BackgroundKmers,
    BGHomology,
    BoundaryMotif,
    Condition,
    KmerHomology,
    LinearPenalty,
    LocalCondition,
    LocalHomology,
    MapStore,
    OverlapGrid,
    OverlapMap,
    OverlapProfile,
    SelfHomology,
    check_seq,
    encode_kmers,
    invalid_bases,
    reverse_complement,
    valid_kmers,
)

BASES = "ACGT"


def random_seq(n: int, seed: int = 0) -> str:
    rng = np.random.default_rng(seed)
    return "".join(rng.choice(list(BASES), n))


def kmer_code(kmer: str) -> int:
    code = 0
    for b in kmer:
        code = code * 4 + BASES.index(b)
    return code


# --------------------------------------------------------------------------- helpers


def test_reverse_complement():
    assert reverse_complement("AACGTT") == "AACGTT"
    assert reverse_complement("AAAC") == "GTTT"
    assert reverse_complement("") == ""


@pytest.mark.parametrize("kmer", [2, 4, 7, 16])
def test_encode_kmers_matches_base4(kmer):
    seq = random_seq(60, seed=kmer)
    enc = encode_kmers(seq, kmer)
    assert enc.dtype == np.uint64
    assert len(enc) == len(seq) - kmer + 1
    expected = [kmer_code(seq[p:p + kmer]) for p in range(len(seq) - kmer + 1)]
    assert enc.tolist() == expected


def test_check_seq_rejects_non_acgt():
    assert check_seq("ACGTACGT") == "ACGTACGT"
    with pytest.raises(ValueError, match="outside ACGT"):
        check_seq("ACGTNACGT")
    with pytest.raises(ValueError, match="position 0"):
        check_seq("acgt")


def test_invalid_bases_positions():
    assert invalid_bases("ACGT").tolist() == []
    assert invalid_bases("ANCGnT").tolist() == [1, 4]


@pytest.mark.parametrize(
    "seq,kmer,expected",
    [
        ("ACGTA", 3, [True, True, True]),
        ("ACNTA", 3, [False, False, False]),
        ("ACGTNACGT", 3, [True, True, False, False, False, True, True]),
        ("AC", 3, []),
    ],
)
def test_valid_kmers(seq, kmer, expected):
    assert valid_kmers(seq, kmer).tolist() == expected



# --------------------------------------------------------------------------- OverlapGrid


@pytest.fixture
def grid():
    return OverlapGrid(seq_len=50, min_len=5, max_len=9)


def test_grid_shape(grid):
    assert grid.shape == (46, 5)


def test_grid_cell_overlap_roundtrip_scalar(grid):
    assert grid.cell(10, 17) == (10, 2)
    assert grid.overlap(10, 2) == (10, 17)


def test_grid_cell_overlap_roundtrip_arrays(grid):
    i, j = np.meshgrid(np.arange(grid.shape[0]), np.arange(grid.shape[1]), indexing="ij")
    start, end = grid.overlap(i, j)
    i2, j2 = grid.cell(start, end)
    np.testing.assert_array_equal(i2, i)
    np.testing.assert_array_equal(j2, j)


@pytest.mark.parametrize("start,end", [(0, 4), (0, 10), (3, 3)])
def test_grid_cell_rejects_bad_length(grid, start, end):
    with pytest.raises(ValueError):
        grid.cell(start, end)


@pytest.mark.parametrize("i,j", [(-1, 0), (46, 0), (0, -1), (0, 5)])
def test_grid_overlap_rejects_out_of_bounds(grid, i, j):
    with pytest.raises(ValueError):
        grid.overlap(i, j)


@pytest.mark.parametrize("start", [-1, 46, 100])
def test_grid_cell_rejects_out_of_bounds_start(grid, start):
    with pytest.raises(ValueError, match="out of bounds"):
        grid.cell(start, start + 5)


def test_grid_cell_allows_end_past_sequence(grid):
    """The grid deliberately holds cells whose overlap runs past the end of the sequence;
    edge_mask is what drops them."""
    assert grid.cell(45, 54) == (45, 4)


def test_grid_broadcast_axes(grid):
    assert grid.starts.shape == (grid.shape[0], 1)
    assert grid.lengths.shape == (1, grid.shape[1])
    assert grid.ends.shape == grid.shape
    assert grid.starts[:, 0].tolist() == list(range(46))
    assert grid.lengths[0].tolist() == [5, 6, 7, 8, 9]
    i, j = 7, 3
    assert grid.ends[i, j] == grid.overlap(i, j)[1]


@pytest.mark.parametrize("min_edge_len", [19, 20, 30])
def test_grid_edge_mask_matches_brute_force(grid, min_edge_len):
    mask = grid.edge_mask(min_edge_len)
    assert mask.shape == grid.shape
    for i in range(grid.shape[0]):
        for j in range(grid.shape[1]):
            start, end = grid.overlap(i, j)
            first_ok = end >= min_edge_len                    # [0, end) is long enough
            last_ok = grid.seq_len - start >= min_edge_len    # [start, L) is long enough
            assert mask[i, j] == (first_ok and last_ok), (start, end)


def test_grid_edge_mask_drops_overlaps_past_end_when_min_edge_exceeds_twice_max_len(grid):
    # The invariant Fragmentor._check_lengths relies on: min_edge_len > 2 * max_len
    mask = grid.edge_mask(2 * grid.max_len + 1)
    assert not np.any(mask & (grid.ends > grid.seq_len))


@pytest.mark.parametrize(
    "start,end",
    [(None, None), (10, 30), (None, 20), (40, None), (0, 5), (44, 50), (45, 50), (10, 13), (46, None)],
)
def test_grid_rows_inside_are_the_rows_holding_an_overlap_inside(grid, start, end):
    rows = np.flatnonzero(grid.edge_mask(grid.min_len, start, end).any(axis=1))
    expected = (int(rows[0]), int(rows[-1])) if rows.size else None
    assert grid.rows_inside(start, end) == expected


def test_grid_rows_inside_clips_to_the_grid(grid):
    assert grid.rows_inside(-5, 8) == (0, 3)
    assert grid.rows_inside(None, 60) == (0, 45)


# --------------------------------------------------------------------------- OverlapMap


def test_overlap_map_lookups(grid):
    values = np.arange(np.prod(grid.shape)).reshape(grid.shape)
    m = OverlapMap(grid, values)
    assert m.get_cell(3, 2) == values[3, 2]
    assert m.get_overlap(3, 3 + 7) == values[3, 2]


@pytest.mark.parametrize("min_len,max_len", [(5, 9), (5, 5), (7, 8), (9, 9)])
def test_grid_slices_map_each_sub_cell_to_the_same_overlap(grid, min_len, max_len):
    sub = OverlapGrid(grid.seq_len, min_len, max_len)
    rows, cols = grid.slices(sub)
    np.testing.assert_array_equal(grid.starts[rows], sub.starts)
    np.testing.assert_array_equal(grid.ends[rows, cols], sub.ends)


@pytest.mark.parametrize(
    "sub,match",
    [
        (OverlapGrid(49, 5, 9), "sequence of 49"),
        (OverlapGrid(50, 4, 9), "not within"),
        (OverlapGrid(50, 6, 10), "not within"),
    ],
)
def test_grid_slices_rejects_a_grid_that_does_not_fit(grid, sub, match):
    with pytest.raises(ValueError, match=match):
        grid.slices(sub)


def test_overlap_map_view_shares_memory(grid):
    m = OverlapMap(grid, np.arange(np.prod(grid.shape), dtype=np.float16).reshape(grid.shape), 3.0, -2.0)
    sub = OverlapGrid(grid.seq_len, 6, 8)
    v = m.view(sub)
    assert v.grid == sub and v.scale == 3.0 and v.offset == -2.0
    assert np.shares_memory(v.values, m.values)
    assert v.get_overlap(10, 17) == m.get_overlap(10, 17)


# --------------------------------------------------------------------------- scorer and condition


@dataclass(frozen=True, eq=False)
class ConstScorer(AbstractScorer):
    """Fills the map from a fixed array, to test the base classes in isolation.

    Compared by identity, as the array cannot be hashed: two instances are two scorers.
    """
    fill: object = None
    __eq__ = object.__eq__
    __hash__ = object.__hash__

    def _fill(self, seq, grid, values):
        if self.fill is not None:
            values[:] = self.fill
        return 0.0, 1.0


def bound(scorer, seq, grid, **thresholds) -> Condition:
    """A condition on scorer, bound to the map it builds over grid."""
    c = Condition(scorer, **thresholds)
    c.bind(scorer.build_map(seq, grid))
    return c


def admitted(c: Condition) -> np.ndarray:
    """The overlaps c admits, with or without a penalty."""
    return np.isfinite(c.feasible())


def test_abstract_scorer_cannot_be_instantiated():
    with pytest.raises(TypeError):
        AbstractScorer()


def test_scorers_are_frozen_and_hashed_by_parameters():
    assert BoundaryMotif("GC") == BoundaryMotif("GC")
    assert hash(BoundaryMotif("GC")) == hash(BoundaryMotif("GC"))
    assert BoundaryMotif("GC") != BoundaryMotif("CG")
    with pytest.raises(AttributeError):
        BoundaryMotif("GC").motif = "CG"


@pytest.mark.parametrize(
    "kwargs",
    [
        {"min_val": 0.5},
        {"max_val": 0.5},
        {"opt_val": 0.0},
        {"opt_val": 0.0, "min_val": 0.1, "max_val": 0.9},
    ],
)
def test_condition_accepts_any_single_threshold(grid, kwargs):
    c = Condition(ConstScorer(), **kwargs)
    assert c.map is None and c.grid is None
    m = ConstScorer().build_map("A" * grid.seq_len, grid)
    c.bind(m)
    assert c.map is m and c.grid == grid


def test_condition_rejects_no_threshold():
    """With no threshold at all a condition is neither a constraint nor an objective,
    which is almost certainly a mistake in the caller."""
    with pytest.raises(ValueError, match="neither a constraint nor an objective"):
        Condition(ConstScorer())


def test_threshold_changes_bump_the_version_once_per_change():
    c = Condition(BoundaryMotif(), max_val=1)
    assert c.version == 0
    c.max_val = 2
    assert c.version == 1 and c.max_val == 2
    c.max_val = 2                      # same value: nothing changed
    c.update(max_val=2, opt_val=None)  # likewise
    assert c.version == 1
    c.update(min_val=0.5, max_val=3)   # two values, one change
    assert c.version == 2 and (c.min_val, c.max_val) == (0.5, 3)


def test_update_keeps_omitted_thresholds_and_none_removes_one():
    c = Condition(BoundaryMotif(), min_val=0.1, max_val=1)
    c.update(max_val=None)
    assert (c.min_val, c.max_val, c.opt_val) == (0.1, None, None)


def test_update_checks_the_new_thresholds_as_a_whole():
    """A constraint can become an objective in one call, though removing its last
    threshold first would leave none."""
    c = Condition(BoundaryMotif(), max_val=1)
    c.update(max_val=None, opt_val=0.0)
    assert not c.is_constraint and c.is_objective
    assert c.version == 1


@pytest.mark.parametrize("change", [
    lambda c: c.update(max_val=None),
    lambda c: setattr(c, "max_val", None),
])
def test_removing_the_last_threshold_is_refused_and_changes_nothing(change):
    c = Condition(BoundaryMotif(), max_val=1)
    with pytest.raises(ValueError, match="neither a constraint nor an objective"):
        change(c)
    assert c.max_val == 1 and c.version == 0


def test_name_changes_do_not_bump_the_version():
    c = Condition(BoundaryMotif(), max_val=1)
    c.name = "gc"
    assert c.version == 0 and c.label == "gc"


def test_scorer_is_fixed_once_bound(grid):
    c = Condition(BoundaryMotif("GC"), max_val=0)
    c.scorer = BoundaryMotif("CG")  # unbound: still free to change
    c.bind(c.scorer.build_map("A" * grid.seq_len, grid))
    with pytest.raises(AttributeError, match="cannot be changed"):
        c.scorer = BoundaryMotif("GC")
    assert c.scorer == BoundaryMotif("CG")


def test_conditions_compare_by_identity():
    scorer = BoundaryMotif("GC")
    assert Condition(scorer, max_val=0) != Condition(scorer, max_val=0)


def test_build_map_checks_seq_length(grid):
    with pytest.raises(ValueError, match="long but the grid"):
        ConstScorer().build_map("A" * (grid.seq_len - 1), grid)


def test_build_map_leaves_unwritten_cells_nan(grid):
    m = ConstScorer().build_map("A" * grid.seq_len, grid)
    assert m.values.dtype == np.float16
    assert m.values.shape == grid.shape
    assert m.grid == grid
    assert np.all(np.isnan(m.values))


def test_bind_rejects_a_second_map(grid):
    c = bound(ConstScorer(), "A" * grid.seq_len, grid, max_val=0.5)
    with pytest.raises(ValueError, match="already bound"):
        c.bind(ConstScorer().build_map("A" * grid.seq_len, grid))


def test_build_map_sets_overlaps_past_the_end_nan(grid):
    values = ConstScorer(fill=0.0).build_map("A" * grid.seq_len, grid).values
    past_end = grid.ends > grid.seq_len
    assert past_end.any() and (~past_end).any()
    assert np.all(np.isnan(values[past_end]))
    assert np.all(values[~past_end] == 0.0)


def test_feasible_requires_map():
    with pytest.raises(ValueError, match="bound to a map"):
        Condition(ConstScorer(), max_val=0.5).feasible()


VALUES = np.array([[0.0, 0.25, 0.5], [0.75, 1.0, np.nan]], dtype=np.float16)
SMALL_GRID = OverlapGrid(seq_len=3, min_len=2, max_len=4)  # shape (2, 3)


@pytest.mark.parametrize(
    "kwargs,expected",
    [
        ({"max_val": 0.5}, [[1, 1, 1], [0, 0, 0]]),
        ({"min_val": 0.5}, [[0, 0, 1], [1, 1, 0]]),
        ({"min_val": 0.25, "max_val": 0.75}, [[0, 1, 1], [1, 0, 0]]),
    ],
)
def test_feasible_thresholds(kwargs, expected):
    c = bound(ConstScorer(), "AAA", SMALL_GRID, **kwargs)
    c.map.values[:] = VALUES  # bypass the past-end rule: this tests the thresholds alone
    np.testing.assert_array_equal(c.feasible(), np.where(np.array(expected, dtype=bool), 0.0, np.inf))



# --------------------------------------------------------------------------- objectives


def test_feasible_objective_charges_the_distance_from_opt_val():
    c = bound(ConstScorer(), "AAA", SMALL_GRID, opt_val=0.25)
    c.map.values[:] = VALUES
    # LinearPenalty(1) by default; a NaN score cannot be used, so it is forbidden
    np.testing.assert_array_equal(c.feasible(), [[0.25, 0.0, 0.25], [0.5, 0.75, np.inf]])


def test_feasible_objective_uses_the_given_penalty():
    c = bound(ConstScorer(), "AAA", SMALL_GRID, opt_val=0.5, penalty=lambda v, opt: (v - opt) ** 2)
    c.map.values[:] = VALUES
    np.testing.assert_array_equal(c.feasible(), [[0.25, 0.0625, 0.0], [0.0625, 0.25, np.inf]])


def test_feasible_objective_adds_to_the_constraint_and_its_relaxed_penalty():
    c = bound(ConstScorer(), "AAA", SMALL_GRID, max_val=0.5, opt_val=0.0, penalty=LinearPenalty(2.0))
    c.map.values[:] = VALUES
    c.add_relaxed(max_val=0.75, extra_penalty=3.0)
    # passing outright still pays the objective; passing relaxed pays both; failing is inf
    np.testing.assert_array_equal(c.feasible(), [[0.0, 0.5, 1.0], [4.5, np.inf, np.inf]])


@pytest.mark.parametrize("start,end", [(10, 30), (None, 30), (10, None)])
def test_feasible_objective_applies_inside_its_area_only(grid, start, end):
    c = bound(ConstScorer(np.ones(grid.shape)), "A" * grid.seq_len, grid, opt_val=0.0,
              start=start, end=end)
    inside = in_area(grid, start, end)
    past_end = grid.ends > grid.seq_len  # NaN there, so forbidden wherever the area takes it in
    expected = np.where(inside, np.where(past_end, np.inf, 1.0), 0.0)
    np.testing.assert_array_equal(c.feasible(), expected)


def test_linear_penalty():
    np.testing.assert_array_equal(LinearPenalty()(np.array([0.0, 1.0, 3.0]), 1.0), [1.0, 0.0, 2.0])
    np.testing.assert_array_equal(LinearPenalty(0.5)(np.array([0.0, 4.0]), 1.0), [0.5, 1.5])
    assert Condition(ConstScorer(), opt_val=0).penalty == LinearPenalty(1.0)


@pytest.mark.parametrize("weight", [-1.0, np.nan, np.inf])
def test_linear_penalty_refuses_a_weight_that_is_not_finite_and_positive(weight):
    with pytest.raises(ValueError, match="weight"):
        LinearPenalty(weight)


@pytest.mark.parametrize(
    "penalty,error,match",
    [
        (3, TypeError, "callable"),
        (lambda v: v, TypeError, r"must take \(scores, opt_val\)"),
        (lambda v, o: 1.0 if v > o else 0.0, ValueError, "failed on the scores"),  # not on arrays
        (lambda v, o: 0.0, ValueError, "shape"),                                    # one number for all
        (lambda v, o: v - o, ValueError, "negative"),
        (lambda v, o: np.where(v > o, np.nan, 0.0), ValueError, "NaN"),
        (lambda v, o: np.where(v > o, np.inf, 0.0), ValueError, "inf"),
        (lambda v, o: np.abs(v - o) + 1, ValueError, "must be 0 there"),
    ],
)
def test_a_penalty_that_is_not_one_is_refused_when_the_condition_is_made(penalty, error, match):
    with pytest.raises(error, match=match):
        Condition(ConstScorer(), opt_val=0.5, penalty=penalty)


def test_a_penalty_is_checked_again_on_the_real_scores(grid):
    # fine around opt_val, where it is tried first, but negative far from it
    c = bound(ScaledScorer(np.ones(grid.shape), scale=500.0), "A" * grid.seq_len, grid, opt_val=0.0,
              penalty=lambda v, o: np.where(v - o > 100, -1.0, np.abs(v - o)))
    with pytest.raises(ValueError, match=r"negative value.* at the overlap \(0, 5\), score 500"):
        c.feasible()


def test_the_penalty_is_fixed_once_the_condition_is_made():
    c = Condition(ConstScorer(), opt_val=0.0)
    with pytest.raises(AttributeError, match="fixed"):
        c.penalty = LinearPenalty(2.0)
    assert c.penalty == LinearPenalty(1.0) and c.version == 0

# --------------------------------------------------------------------------- condition area


def in_area(grid, start, end):
    """Cells inside [start, end); an open end leaves even the past-end cells inside."""
    inside = grid.starts >= (0 if start is None else start)
    return inside & (grid.ends <= end) if end is not None else inside & np.ones(grid.shape, bool)


@pytest.mark.parametrize("start,end", [(10, 30), (None, 30), (10, None), (0, 50)])
def test_feasible_admits_everything_outside_the_area(grid, start, end):
    c = bound(ConstScorer(fill=1.0), "A" * grid.seq_len, grid, max_val=0.5, start=start, end=end)
    np.testing.assert_array_equal(admitted(c), ~in_area(grid, start, end))


def test_feasible_applies_the_thresholds_inside_the_area(grid):
    fill = np.random.default_rng(1).random(grid.shape).astype(np.float16)
    c = bound(ConstScorer(fill=fill), "A" * grid.seq_len, grid, min_val=0.2, max_val=0.7,
              start=5, end=40)
    values = c.map.values
    inside = in_area(grid, 5, 40)
    np.testing.assert_array_equal(admitted(c)[inside], ((values >= 0.2) & (values <= 0.7))[inside])
    assert admitted(c)[~inside].all()


def test_area_without_bounds_changes_nothing(grid):
    """No start/end: feasible is exactly the thresholds, past-end cells included."""
    c = bound(ConstScorer(fill=0.0), "A" * grid.seq_len, grid, max_val=0.5)
    np.testing.assert_array_equal(admitted(c), grid.ends <= grid.seq_len)


@pytest.mark.parametrize("start,end", [(10, 10), (20, 10)])
def test_empty_area_is_rejected(start, end):
    with pytest.raises(ValueError, match="less than end"):
        Condition(ConstScorer(), max_val=0.5, start=start, end=end)


@pytest.mark.parametrize("bad", [1.5, "3", True])
def test_area_bounds_must_be_ints(bad):
    with pytest.raises(TypeError, match="must be an int"):
        Condition(ConstScorer(), max_val=0.5, start=bad)


def test_area_accepts_numpy_ints():
    c = Condition(ConstScorer(), max_val=0.5, start=np.int64(3), end=np.int32(9))
    assert (c.start, c.end) == (3, 9) and type(c.start) is int


def test_negative_start_is_cut_back_with_a_warning():
    with pytest.warns(UserWarning, match="before the sequence start"):
        c = Condition(ConstScorer(), max_val=0.5, start=-5, end=20)
    assert c.start == 0


def test_end_past_the_sequence_is_cut_back_on_bind(grid):
    c = Condition(ConstScorer(), max_val=0.5, end=grid.seq_len + 10)
    assert c.end == grid.seq_len + 10  # the length is not known before binding
    with pytest.warns(UserWarning, match="past the sequence end"):
        c.bind(ConstScorer().build_map("A" * grid.seq_len, grid))
    assert c.end == grid.seq_len
    assert c.version == 0  # fitting on bind is not a change


def test_area_outside_the_sequence_is_refused_on_bind(grid):
    c = Condition(ConstScorer(), max_val=0.5, start=grid.seq_len)
    with pytest.raises(ValueError, match="outside the sequence"):
        c.bind(ConstScorer().build_map("A" * grid.seq_len, grid))
    assert c.map is None


def test_area_shorter_than_any_overlap_warns(grid):
    c = Condition(ConstScorer(fill=1.0), max_val=0.5, start=10, end=10 + grid.min_len - 1)
    with pytest.warns(UserWarning, match="shorter than the shortest overlap"):
        c.bind(ConstScorer(fill=1.0).build_map("A" * grid.seq_len, grid))
    assert admitted(c).all()


def test_area_changes_bump_the_version():
    c = Condition(BoundaryMotif(), max_val=1)
    c.start = 10
    assert c.version == 1 and c.start == 10
    c.update(start=10, end=None)  # nothing changed
    assert c.version == 1
    c.update(start=0, end=30)
    assert c.version == 2 and (c.start, c.end) == (0, 30)
    c.end = None
    assert c.version == 3 and c.end is None


def test_area_update_is_checked_as_a_whole_and_refused_atomically():
    c = Condition(BoundaryMotif(), max_val=1, start=10, end=20)
    c.update(start=30, end=40)  # moving past the old end is fine in one call
    assert (c.start, c.end) == (30, 40)
    with pytest.raises(ValueError, match="less than end"):
        c.start = 50
    assert (c.start, c.end, c.version) == (30, 40, 1)


def test_area_update_on_a_bound_condition_is_cut_back(grid):
    c = bound(ConstScorer(), "A" * grid.seq_len, grid, max_val=0.5)
    with pytest.warns(UserWarning, match="past the sequence end"):
        c.update(start=10, end=grid.seq_len + 1)
    assert (c.start, c.end) == (10, grid.seq_len)
    with pytest.raises(ValueError, match="outside the sequence"):
        c.start = grid.seq_len + 3
    assert c.start == 10


@pytest.mark.parametrize(
    "start,end,rows",
    [(None, None, None), (10, 30, (10, 25)), (None, 20, (0, 15)), (40, None, (40, 45)),
     (10, 13, None)],  # 3 bp holds no overlap of 5 or more
)
def test_area_rows(grid, start, end, rows):
    c = Condition(ConstScorer(), max_val=0.5, start=start, end=end)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        c.bind(ConstScorer().build_map("A" * grid.seq_len, grid))
    assert c.area_rows() == rows


# --------------------------------------------------------------------------- BackgroundKmers


@pytest.mark.parametrize("kmer", [1, 17])
def test_background_kmer_range(kmer):
    with pytest.raises(ValueError, match="between 2 and 16"):
        BackgroundKmers.from_seqs(["ACGTACGT"], kmer)


def test_background_counts_both_strands():
    bg = BackgroundKmers.from_seqs(["AAAAA"], 3)
    # 3 x AAA on the forward strand, 3 x TTT on the reverse strand
    assert bg.lookup("AAA").tolist() == [3]
    assert bg.lookup("TTT").tolist() == [3]
    assert bg.lookup("ACG").tolist() == [0]
    assert np.all(np.diff(bg.keys.astype(np.int64)) > 0)  # sorted, unique


def test_background_lookup_against_counter():
    seqs = [random_seq(200, seed=1), random_seq(150, seed=2)]
    k = 4
    bg = BackgroundKmers.from_seqs(seqs, k)
    allseqs = seqs + [reverse_complement(s) for s in seqs]
    query = random_seq(80, seed=3)
    expected = [
        sum(s[p:p + k] == query[q:q + k] for s in allseqs for p in range(len(s) - k + 1))
        for q in range(len(query) - k + 1)
    ]
    assert bg.lookup(query).tolist() == expected


def test_background_ignores_kmers_with_unknown_bases():
    with pytest.warns(UserWarning, match="outside ACGT"):
        bg = BackgroundKmers.from_seqs(["AAANAAA"], 3)
    # AAA at 0 and at 4 only; the three kmers covering the N are dropped on each strand
    assert bg.lookup("AAA").tolist() == [2]
    assert bg.lookup("TTT").tolist() == [2]
    assert len(bg.keys) == 2  # AAA and TTT


def test_background_uppercases_sequences():
    ref = BackgroundKmers.from_seqs(["ACGTACGT"], 4)
    low = BackgroundKmers.from_seqs(["acgtacgt"], 4)
    np.testing.assert_array_equal(low.keys, ref.keys)
    np.testing.assert_array_equal(low.counts, ref.counts)


def test_background_warns_and_skips_short_sequences():
    with pytest.warns(UserWarning, match="shorter than kmer"):
        bg = BackgroundKmers.from_seqs(["ACGTACGT", "AC"], 4)
    np.testing.assert_array_equal(bg.keys, BackgroundKmers.from_seqs(["ACGTACGT"], 4).keys)


def test_background_all_sequences_too_short():
    with pytest.raises(ValueError, match="as long as kmer"), pytest.warns(UserWarning):
        BackgroundKmers.from_seqs(["AC", "GT"], 4)


def test_background_no_valid_kmer():
    with pytest.raises(ValueError, match="No valid 3-mer"), pytest.warns(UserWarning):
        BackgroundKmers.from_seqs(["NNNNN"], 3)


def test_bg_homology_scores_unknown_background_region_as_zero(tmp_path):
    fasta = write_fasta(tmp_path / "bg.fa", ["AAAAAAAANNNNNNNN"])
    with pytest.warns(UserWarning, match="outside ACGT"):
        c = BGHomology(kmer=4, bg_fasta=fasta)
    assert c.bg.lookup("AAAA")[0] > 0
    assert c.bg.lookup("NNNN")[0] == 0  # the N kmer encodes as TTTT, which was dropped


def test_background_save_load_roundtrip(tmp_path):
    bg = BackgroundKmers.from_seqs([random_seq(100)], 5)
    path = tmp_path / "bg.npz"
    bg.save(str(path))
    loaded = BackgroundKmers.load(str(path))
    assert int(loaded.kmer) == 5
    np.testing.assert_array_equal(loaded.keys, bg.keys)
    np.testing.assert_array_equal(loaded.counts, bg.counts)


def test_background_from_fasta_uppercases(tmp_path):
    fasta = tmp_path / "bg.fa"
    fasta.write_text(">a\nacgtac\n>b\nGGGG\n")
    bg = BackgroundKmers.from_fasta(str(fasta), 3)
    ref = BackgroundKmers.from_seqs(["ACGTAC", "GGGG"], 3)
    np.testing.assert_array_equal(bg.keys, ref.keys)
    np.testing.assert_array_equal(bg.counts, ref.counts)


# --------------------------------------------------------------------------- KmerHomology


@dataclass(frozen=True, eq=False)
class StubHomology(KmerHomology):
    """KmerHomology with fixed per-kmer scores, to test the sliding-window max.

    Compared by identity, as the scores array cannot be hashed."""
    scores: object = None
    __eq__ = object.__eq__
    __hash__ = object.__hash__

    def _kmer_scores(self, seq):
        return np.asarray(self.scores, dtype=np.float16), 1.0


def brute_force_kmer_map(scores, grid, kmer):
    out = np.empty(grid.shape, dtype=np.float16)
    for i in range(grid.shape[0]):
        for j in range(grid.shape[1]):
            s, e = grid.overlap(i, j)
            if e > grid.seq_len:
                out[i, j] = np.nan                   # runs past the end of the sequence
            elif e - s < kmer:
                out[i, j] = 0.0                      # holds no complete kmer: nothing against it
            else:
                out[i, j] = scores[s:e - kmer + 1].max()
    return out


@pytest.mark.parametrize("kmer,min_len,max_len", [(4, 4, 4), (4, 5, 9), (3, 8, 12), (5, 5, 20)])
def test_kmer_homology_is_window_max(kmer, min_len, max_len):
    L = 40
    rng = np.random.default_rng(kmer * 100 + min_len)
    scores = rng.random(L - kmer + 1).astype(np.float16) * 0.9
    grid = OverlapGrid(L, min_len, max_len)
    m = StubHomology(kmer=kmer, scores=scores).build_map("A" * L, grid)
    np.testing.assert_array_equal(m.values, brute_force_kmer_map(scores, grid, kmer))


@pytest.mark.parametrize("kmer,min_len,max_len", [(6, 5, 8), (9, 5, 12), (12, 4, 10)])
def test_kmer_homology_short_overlaps_pass(kmer, min_len, max_len):
    """An overlap shorter than kmer holds no complete kmer, so nothing counts against it."""
    L = 40
    rng = np.random.default_rng(kmer)
    scores = (rng.random(L - kmer + 1) * 0.9 + 0.1).astype(np.float16)  # all non-zero
    grid = OverlapGrid(L, min_len, max_len)
    m = StubHomology(kmer=kmer, scores=scores).build_map("A" * L, grid)
    short = m.values[:, :kmer - min_len]
    assert np.all(short[(grid.ends <= L)[:, :kmer - min_len]] == 0.0)
    np.testing.assert_array_equal(m.values, brute_force_kmer_map(scores, grid, kmer))


def test_kmer_homology_all_overlaps_shorter_than_kmer_pass():
    grid = OverlapGrid(40, 5, 8)
    m = StubHomology(kmer=20, scores=np.ones(21)).build_map("A" * 40, grid)
    inside = grid.ends <= grid.seq_len
    assert np.all(m.values[inside] == 0.0)
    assert np.all(np.isnan(m.values[~inside]))
    assert m.offset == 0.0 and m.scale == 1.0


def write_fasta(path, seqs):
    path.write_text("".join(f">s{i}\n{s}\n" for i, s in enumerate(seqs)))
    return str(path)


def test_bg_homology_scores_are_capped_counts(tmp_path):
    fasta = write_fasta(tmp_path / "bg.fa", ["A" * 30])  # AAAA x27, TTTT x27
    c = BGHomology(kmer=4, cap=10, bg_fasta=fasta)
    assert c.cap == 10
    assert c.bg.counts.max() == 10
    scores, multiplier = c._kmer_scores("AAAAC")
    assert scores.dtype == np.float16
    assert scores.tolist() == [1.0, 0.0]
    assert multiplier == 10


def test_bg_homology_cap_lowered_to_max_count(tmp_path):
    fasta = write_fasta(tmp_path / "bg.fa", ["ACGTTGCA"])
    c = BGHomology(kmer=3, bg_fasta=fasta)
    assert c.cap == c.bg.counts.max()


def test_bg_homology_requires_background():
    with pytest.raises(ValueError, match="No background"):
        BGHomology(kmer=4)


def test_bg_homology_rejects_large_cap(tmp_path):
    fasta = write_fasta(tmp_path / "bg.fa", ["ACGTACGT"])
    with pytest.raises(ValueError, match="cap"):
        BGHomology(kmer=3, cap=4096, bg_fasta=fasta)


def test_bg_homology_kmer_mismatch_with_npz(tmp_path):
    npz = tmp_path / "bg.npz"
    BackgroundKmers.from_seqs(["ACGTACGTAC"], 5).save(str(npz))
    with pytest.raises(ValueError, match="kmer mismatch"):
        BGHomology(kmer=4, bg_npz=str(npz))


def test_bg_homology_from_npz_builds_map(tmp_path):
    npz = tmp_path / "bg.npz"
    BackgroundKmers.from_seqs([random_seq(300, seed=5)], 4).save(str(npz))
    seq = random_seq(60, seed=6)
    c = BGHomology(kmer=4, bg_npz=str(npz))
    grid = OverlapGrid(len(seq), 6, 10)
    m = c.build_map(seq, grid)
    scores, multiplier = c._kmer_scores(seq)
    expected = brute_force_kmer_map(scores, grid, 4)
    np.testing.assert_array_equal(m.values, expected)
    assert m.offset == 0.0 and m.scale == multiplier == c.cap


def test_bg_homology_equality_ignores_the_loaded_background(tmp_path):
    """Equal source, kmer and cap make equal scorers, though each loaded its own copy."""
    fasta = write_fasta(tmp_path / "bg.fa", ["A" * 30])
    a, b = BGHomology(kmer=4, cap=10, bg_fasta=fasta), BGHomology(kmer=4, cap=10, bg_fasta=fasta)
    assert a.bg is not b.bg
    assert a == b and hash(a) == hash(b)
    assert a != BGHomology(kmer=4, cap=5, bg_fasta=fasta)


def test_bg_homology_lowered_cap_takes_part_in_equality(tmp_path):
    """cap is settled at construction, so caps that both clamp to the max count are equal."""
    fasta = write_fasta(tmp_path / "bg.fa", ["ACGTTGCA"])
    assert BGHomology(kmer=3, cap=100, bg_fasta=fasta) == BGHomology(kmer=3, cap=2048, bg_fasta=fasta)


def test_bg_homology_fasta_wins_over_npz(tmp_path):
    fasta = write_fasta(tmp_path / "bg.fa", ["AAAAAAAA"])
    npz = tmp_path / "bg.npz"
    BackgroundKmers.from_seqs(["ACGTACGTAC"], 4).save(str(npz))
    with pytest.warns(UserWarning, match="bg_fasta takes priority"):
        c = BGHomology(kmer=4, bg_fasta=fasta, bg_npz=str(npz))
    assert c.bg.lookup("AAAA")[0] > 0
    assert c.bg.lookup("ACGT")[0] == 0


@pytest.mark.parametrize("cap", [0, -1, 4096])
def test_bg_homology_rejects_bad_cap(tmp_path, cap):
    fasta = write_fasta(tmp_path / "bg.fa", ["ACGTACGT"])
    with pytest.raises(ValueError, match="cap must be between 1 and 2048"):
        BGHomology(kmer=3, cap=cap, bg_fasta=fasta)


# --------------------------------------------------------------------------- SelfHomology


def test_self_homology_unique_sequence_scores_zero():
    seq = "GTATCGGCTACCGCAAAAATAGTACCCTAT"  # every 5-mer unique on both strands
    assert BackgroundKmers.from_seqs([seq], 5).counts.max() == 1
    scores, multiplier = SelfHomology(kmer=5)._kmer_scores(seq)
    assert np.all(scores == 0)
    assert multiplier == 1


def test_self_homology_flags_repeats_and_inverted_repeats():
    unit = "GATTACA"
    seq = unit + "CCCGC" + reverse_complement(unit) + "GCGCC"
    scores, _ = SelfHomology(kmer=7)._kmer_scores(seq)
    assert scores[0] == 1.0                     # the repeat unit, via its reverse complement
    assert scores[len(unit) + 5] == 1.0         # and the reverse complement itself
    assert scores[1] == 0.0


def test_self_homology_penalises_palindromic_kmer():
    """Deliberate: a self-complementary kmer can anneal to itself and disturb the assembly,
    so it is counted on both strands and penalised even as a single occurrence."""
    seq = "ACGT" + "CAGGTCCTTGAGATTC"  # ACGT is its own reverse complement, occurs once
    scores, _ = SelfHomology(kmer=4)._kmer_scores(seq)
    assert scores[0] > 0.0


# --------------------------------------------------------------------------- BoundaryMotif


def brute_force_motif_map(seq, grid, motif):
    pattern = re.compile(motif)
    opens = {p for p in range(len(seq)) if pattern.match(seq, p)}
    closes = {m.end() for p in range(len(seq)) for m in [pattern.match(seq, p)] if m}
    out = np.ones(grid.shape, dtype=np.float16)
    for i in range(grid.shape[0]):
        for j in range(grid.shape[1]):
            s, e = grid.overlap(i, j)
            if e > grid.seq_len:
                out[i, j] = np.nan
            elif s in opens and e in closes:
                out[i, j] = 0.0
    return out


def test_boundary_motif_non_overlapping_occurrences():
    seq = "AAGCAAAAGCAAAAAAAGCTTGCAAA"
    grid = OverlapGrid(len(seq), 4, 12)
    c = bound(BoundaryMotif(motif="GC"), seq, grid, max_val=0)
    expected = brute_force_motif_map(seq, grid, "GC")
    np.testing.assert_array_equal(c.map.values, expected)
    assert c.map.get_overlap(2, 10) == 0.0   # GCAAAAGC
    assert admitted(c).sum() == (expected == 0).sum()


def test_boundary_motif_regex():
    seq = "AAGCAAAACGAAAA"
    grid = OverlapGrid(len(seq), 4, 10)
    m = BoundaryMotif(motif="[GC][GC]").build_map(seq, grid)
    assert m.get_overlap(2, 10) == 0.0   # GC ... CG
    assert m.get_overlap(2, 9) == 1.0


def test_boundary_motif_overlapping_occurrences():
    seq = "AGGGAAAAAAGGGA"
    grid = OverlapGrid(len(seq), 4, 12)
    m = BoundaryMotif(motif="GG").build_map(seq, grid)
    expected = brute_force_motif_map(seq, grid, "GG")
    np.testing.assert_array_equal(m.values, expected)


def test_boundary_motif_past_end_is_nan_when_sequence_ends_on_motif():
    seq = "ACGTACGTAA"
    grid = OverlapGrid(len(seq), 2, 4)
    m = BoundaryMotif(motif="A").build_map(seq, grid)
    np.testing.assert_array_equal(m.values, brute_force_motif_map(seq, grid, "A"))
    assert m.values[8, 0] == 0.0 and np.isnan(m.values[8, 1:]).all()   # only (8, 10) is a real overlap


# --------------------------------------------------------------------------- row minima


@dataclass(frozen=True, eq=False)
class ScaledScorer(ConstScorer):
    """A ConstScorer whose stored scores stand for offset + scale * stored."""
    offset: float = 0.0
    scale: float = 1.0

    def _fill(self, seq, grid, values):
        super()._fill(seq, grid, values)
        return self.offset, self.scale


@pytest.mark.parametrize("offset,scale", [(0.0, 1.0), (3.0, 2.0), (1.0, -1.0)])
def test_row_minima_are_the_row_minima_of_the_real_values(grid, offset, scale):
    fill = np.random.default_rng(5).random(grid.shape).astype(np.float16)
    c = bound(ScaledScorer(fill=fill, offset=offset, scale=scale), "A" * grid.seq_len, grid, max_val=9.0)
    expected = np.nanmin(c.map.get_values(), axis=1)  # the last rows are partly NaN, none wholly
    np.testing.assert_array_equal(c.row_minima(), expected)
    np.testing.assert_array_equal(c.row_minima(10, 20), expected[10:20])


def test_row_minima_of_a_row_without_usable_overlaps_is_nan(grid):
    c = bound(ConstScorer(), "A" * grid.seq_len, grid, max_val=0.5)  # every cell left NaN
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # the All-NaN warning is silenced
        assert np.isnan(c.row_minima(0, 3)).all()


def test_row_minima_requires_map():
    with pytest.raises(ValueError, match="bound to a map"):
        Condition(ConstScorer(), max_val=0.5).row_minima()


@pytest.mark.parametrize("a,b", [(-1, 2), (2, 2), (3, 1), (0, 10**6)])
def test_row_minima_rejects_bad_range(grid, a, b):
    c = bound(ConstScorer(), "A" * grid.seq_len, grid, max_val=0.5)
    with pytest.raises(ValueError, match="Row range"):
        c.row_minima(a, b)


# --------------------------------------------------------------------------- plotting


@pytest.fixture
def plt():
    """pyplot on the non-interactive backend; skips when the `plot` extra is not installed."""
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    yield plt
    plt.close("all")


def plotted_points(ax) -> tuple[np.ndarray, np.ndarray]:
    """x and y of the scatter plot_rows draws."""
    offsets = np.asarray(ax.collections[0].get_offsets())
    return offsets[:, 0], offsets[:, 1]


def test_plot_rows_takes_each_row_min_over_lengths(plt):
    grid = OverlapGrid(seq_len=10, min_len=2, max_len=4)  # shape (9, 3)
    fill = np.array(
        [[0.5, 0.25, 0.75], [1.0, 0.5, 0.125], [0.0, 1.0, 1.0], [0.75, 0.75, 0.75]] + [[1.0] * 3] * 5,
        dtype=np.float16,
    )
    c = bound(ConstScorer(fill=fill), "A" * 10, grid, max_val=0.5)
    x, y = plotted_points(c.plot_rows(0, 4))
    assert list(x) == [0, 1, 2, 3]
    assert list(y) == [0.25, 0.125, 0.0, 0.75]


@pytest.mark.parametrize(
    "kwargs,labels",
    [
        ({"max_val": 0.5}, ["max_val"]),
        ({"opt_val": 0.0}, ["opt_val"]),
        ({"min_val": 0.1, "max_val": 0.9, "opt_val": 0.2}, ["min_val", "max_val", "opt_val"]),
    ],
)
def test_plot_rows_draws_only_set_thresholds(plt, grid, kwargs, labels):
    c = bound(ConstScorer(fill=0.3), "A" * grid.seq_len, grid, **kwargs)
    ax = c.plot_rows(0, 2)
    drawn = [line.get_label().split(" =")[0] for line in ax.lines]
    assert drawn == labels
    for line, name in zip(ax.lines, labels):
        assert list(line.get_ydata()) == pytest.approx([kwargs[name]] * 2)


def shaded_spans(ax) -> list[tuple[float, float]]:
    """x extents of the axvspan patches."""
    return [(p.get_x(), p.get_x() + p.get_width()) for p in ax.patches]


def test_plot_rows_shades_the_area(plt, grid):
    c = bound(ConstScorer(fill=0.3), "A" * grid.seq_len, grid, max_val=0.5, start=10, end=30)
    ax = c.plot_rows(0, 20)  # area rows are 10..25, the plot shows 0..19
    assert shaded_spans(ax) == [(9.5, 19.5)]
    assert "area [10, 30)" in ax.get_legend_handles_labels()[1]


def test_plot_rows_does_not_shade_without_an_area_or_outside_the_range(plt, grid):
    c = bound(ConstScorer(fill=0.3), "A" * grid.seq_len, grid, max_val=0.5)
    assert shaded_spans(c.plot_rows(0, 20)) == []
    c = bound(ConstScorer(fill=0.3), "A" * grid.seq_len, grid, max_val=0.5, start=30)
    assert shaded_spans(c.plot_rows(0, 20)) == []


def test_plot_rows_draws_the_bounds_of_a_relaxed_version_over_its_rows(plt, grid):
    c = bound(ConstScorer(fill=0.3), "A" * grid.seq_len, grid, min_val=0.2, max_val=0.5,
              start=10, end=30)
    rid = c.add_relaxed(min_val=0.1, max_val=0.9, extra_penalty=2.0, start=15, end=30)
    ax = c.plot_rows(0, 40)
    rows = c.relaxed_rows(c.relaxed[0])
    lines = [(line.get_label(), list(line.get_xdata()), list(line.get_ydata()))
             for line in ax.lines if line.get_xdata()[0] == rows[0] - 0.5]
    assert [ys for _, _, ys in lines] == [[0.1, 0.1], [0.9, 0.9]]
    assert all(xs == [rows[0] - 0.5, rows[1] + 0.5] for _, xs, _ in lines)
    # one legend entry per version, whatever the number of bounds
    assert ax.get_legend_handles_labels()[1].count(f"relaxed #{rid} (+2)") == 1


def test_plot_rows_draws_only_the_bounds_a_relaxed_version_sets(plt, grid):
    c = bound(ConstScorer(fill=0.3), "A" * grid.seq_len, grid, min_val=0.2, max_val=0.5)
    c.add_relaxed(max_val=0.9)  # min_val follows the main one, so it is already drawn
    ax = c.plot_rows(0, 20)
    assert [list(line.get_ydata()) for line in ax.lines
            if "relaxed" in line.get_label()] == [[0.9, 0.9]]


def test_plot_rows_clips_relaxed_bounds_to_the_view_and_skips_those_outside(plt, grid):
    c = bound(ConstScorer(fill=0.3), "A" * grid.seq_len, grid, max_val=0.5)
    c.add_relaxed(max_val=0.9, start=10, end=grid.seq_len)
    inside, = [line for line in c.plot_rows(0, 15).lines if "relaxed" in line.get_label()]
    assert list(inside.get_xdata()) == [9.5, 14.5]
    assert [line for line in c.plot_rows(0, 5).lines if "relaxed" in line.get_label()] == []


def test_plot_rows_draws_nothing_relaxed_without_relaxed_versions(plt, grid):
    c = bound(ConstScorer(fill=0.3), "A" * grid.seq_len, grid, max_val=0.5)
    assert [line for line in c.plot_rows(0, 20).lines if "relaxed" in line.get_label()] == []


def test_plot_rows_uses_given_axes(plt, grid):
    c = bound(ConstScorer(), "A" * grid.seq_len, grid, max_val=0.5)
    _, ax = plt.subplots()
    assert c.plot_rows(0, 1, ax=ax) is ax


def test_plot_rows_titles_with_the_scorer(plt, grid):
    c = bound(BoundaryMotif(), "A" * grid.seq_len, grid, max_val=0.5)
    assert c.plot_rows(0, 1).get_title().startswith("BoundaryMotif:")


def test_plot_rows_titles_with_the_name_when_set(plt, grid):
    scorer = BoundaryMotif()
    c = Condition(scorer, max_val=0.5, name="gc ends")
    c.bind(scorer.build_map("A" * grid.seq_len, grid))
    assert c.plot_rows(0, 1).get_title().startswith("gc ends:")


def test_plot_rows_requires_map(plt):
    with pytest.raises(ValueError, match="bound to a map"):
        Condition(ConstScorer(), max_val=0.5).plot_rows(0, 1)


@pytest.mark.parametrize("a,b", [(-1, 2), (2, 2), (3, 1), (0, 10**6)])
def test_plot_rows_rejects_bad_range(plt, grid, a, b):
    c = bound(ConstScorer(), "A" * grid.seq_len, grid, max_val=0.5)
    with pytest.raises(ValueError, match="Row range"):
        c.plot_rows(a, b)


# --------------------------------------------------------------------------- shared maps


def view_scorers(tmp_path, seq):
    """One scorer of each kind, with a kmer that falls inside the union length range."""
    L = len(seq)
    fasta = write_fasta(tmp_path / "bg.fa", [random_seq(400, seed=11), seq[10:60]])
    scores = np.random.default_rng(3).random(L - 7 + 1).astype(np.float16)
    return [
        BoundaryMotif("[GC]"),
        StubHomology(kmer=7, scores=scores),
        SelfHomology(kmer=7),
        BGHomology(kmer=7, bg_fasta=fasta),
    ]


@pytest.mark.parametrize("min_len,max_len", [(4, 6), (8, 12), (15, 20), (4, 20)])
def test_view_of_a_union_map_equals_a_standalone_map(tmp_path, min_len, max_len):
    """Every score depends on the overlap alone, not on the grid it is laid out on, so a
    level reading a slice of a wider map sees exactly the map it would build itself."""
    seq = random_seq(80, seed=12)
    union = OverlapGrid(len(seq), 4, 20)
    sub = OverlapGrid(len(seq), min_len, max_len)
    for scorer in view_scorers(tmp_path, seq):
        own = scorer.build_map(seq, sub)
        view = scorer.build_map(seq, union).view(sub)
        np.testing.assert_array_equal(view.values, own.values, err_msg=type(scorer).__name__)
        assert (view.offset, view.scale) == (own.offset, own.scale)


def test_map_store_builds_each_scorer_once(grid):
    store = MapStore("A" * grid.seq_len, grid)
    scorer = BoundaryMotif("A")
    assert scorer not in store
    m = store.get(scorer)
    assert scorer in store and len(store) == 1
    assert store.get(scorer) is m
    assert store.get(BoundaryMotif("A")) is m        # equal, not identical
    assert store.get(BoundaryMotif("AA")) is not m
    assert len(store) == 2


def test_map_store_views_share_one_map(grid):
    store = MapStore(random_seq(grid.seq_len), grid)
    scorer = BoundaryMotif("[GC]")
    a = store.view(scorer, OverlapGrid(grid.seq_len, 5, 7))
    b = store.view(BoundaryMotif("[GC]"), OverlapGrid(grid.seq_len, 6, 9))
    assert len(store) == 1
    assert np.shares_memory(a.values, b.values)


def test_map_store_maps_are_read_only(grid):
    store = MapStore("A" * grid.seq_len, grid)
    m = store.get(BoundaryMotif("A"))
    with pytest.raises(ValueError, match="read-only"):
        m.values[0, 0] = 0.5
    with pytest.raises(ValueError, match="read-only"):
        store.view(BoundaryMotif("A"), OverlapGrid(grid.seq_len, 6, 7)).values[0, 0] = 0.5


def test_map_store_checks_seq_length(grid):
    with pytest.raises(ValueError, match="long but the grid"):
        MapStore("A" * (grid.seq_len + 1), grid)


# --------------------------------------------------------------------------- relaxed constraints


def test_relaxed_versions_give_the_smallest_penalty_that_passes():
    c = bound(ConstScorer(), "AAA", SMALL_GRID, max_val=0.25)
    c.map.values[:] = VALUES
    c.add_relaxed(max_val=0.75, extra_penalty=2.0)
    c.add_relaxed(max_val=1.0, extra_penalty=5.0)  # added after, still loses where both pass
    np.testing.assert_array_equal(c.feasible(), [[0, 0, 2], [2, 5, np.inf]])


def test_relaxed_bound_left_none_follows_the_main_one():
    c = bound(ConstScorer(), "AAA", SMALL_GRID, min_val=0.25, max_val=0.5)
    c.map.values[:] = VALUES
    c.add_relaxed(min_val=0.0, extra_penalty=1.0)  # max_val follows the main 0.5
    np.testing.assert_array_equal(c.feasible(), [[1, 0, 0], [np.inf, np.inf, np.inf]])
    c.max_val = 0.75  # and keeps following it
    np.testing.assert_array_equal(c.feasible(), [[1, 0, 0], [0, np.inf, np.inf]])


def test_relaxed_version_can_apply_to_part_of_the_area(grid):
    c = bound(ConstScorer(fill=1.0), "A" * grid.seq_len, grid, max_val=0.5)
    c.add_relaxed(max_val=1.0, extra_penalty=3.0, start=10, end=30)
    np.testing.assert_array_equal(c.feasible(), np.where(in_area(grid, 10, 30), 3.0, np.inf))


def test_relaxed_area_defaults_to_the_main_one(grid):
    c = bound(ConstScorer(fill=1.0), "A" * grid.seq_len, grid, max_val=0.5, start=10, end=30)
    c.add_relaxed(max_val=1.0, extra_penalty=3.0)
    np.testing.assert_array_equal(c.feasible(), np.where(in_area(grid, 10, 30), 3.0, 0.0))


@pytest.mark.parametrize("area,match", [({"start": 5}, "before main"), ({"end": 45}, "after main"),
                                        ({"start": 20, "end": 20}, "outside the sequence|less than end")])
def test_relaxed_area_must_lie_within_the_main_one(grid, area, match):
    c = bound(ConstScorer(fill=1.0), "A" * grid.seq_len, grid, max_val=0.5, start=10, end=40)
    with pytest.raises(ValueError, match=match):
        c.add_relaxed(max_val=1.0, extra_penalty=1.0, **area)


@pytest.mark.parametrize(
    "main,relaxed,match",
    [
        ({"max_val": 0.5}, {"max_val": 0.4}, "lower than main"),
        ({"min_val": 0.5}, {"min_val": 0.6}, "higher than main"),
        ({"max_val": 0.5}, {"min_val": 0.1}, "higher than main"),  # a floor where there was none
        ({"max_val": 0.5}, {"max_val": np.nan}, "NaN"),
        ({"min_val": 0.5}, {"min_val": 0.2, "max_val": 0.1}, "above max_val"),
        ({"max_val": 0.5}, {"max_val": 1.0, "extra_penalty": -1.0}, "non-negative"),
        ({"max_val": 0.5}, {"max_val": 1.0, "extra_penalty": np.nan}, "non-negative"),
        ({"opt_val": 0.0}, {"max_val": 1.0}, "Only a constraint"),
    ],
)
def test_add_relaxed_rejects_bad_versions_and_changes_nothing(grid, main, relaxed, match):
    c = bound(ConstScorer(fill=0.0), "A" * grid.seq_len, grid, **main)
    with pytest.raises(ValueError, match=match):
        c.add_relaxed(**relaxed)
    assert c.relaxed == () and c.version == 0


def test_add_relaxed_needs_a_map():
    with pytest.raises(ValueError, match="bound to a map"):
        Condition(ConstScorer(), max_val=0.5).add_relaxed(max_val=1.0)


def test_add_relaxed_bumps_the_version_and_relaxed_cannot_be_assigned(grid):
    c = bound(ConstScorer(fill=0.0), "A" * grid.seq_len, grid, max_val=0.5)
    c.add_relaxed(max_val=1.0, extra_penalty=1.0)
    assert c.version == 1 and len(c.relaxed) == 1
    with pytest.raises(AttributeError, match="add_relaxed"):
        c.relaxed = ()


def test_remove_relaxed_by_id_restores_the_main_rule():
    c = bound(ConstScorer(), "AAA", SMALL_GRID, max_val=0.25)
    c.map.values[:] = VALUES
    loose = c.add_relaxed(max_val=1.0, extra_penalty=5.0)
    medium = c.add_relaxed(max_val=0.75, extra_penalty=2.0)
    assert (loose, medium) == (0, 1)
    assert [r.id for r in c.relaxed] == [loose, medium]  # sorted by penalty, largest first
    c.remove_relaxed(medium)
    np.testing.assert_array_equal(c.feasible(), [[0, 0, 5], [5, 5, np.inf]])
    c.remove_relaxed(loose)
    np.testing.assert_array_equal(c.feasible(), [[0, 0, np.inf], [np.inf, np.inf, np.inf]])
    assert c.version == 4
    assert c.add_relaxed(max_val=1.0, extra_penalty=1.0) == 2  # ids are not reused


def test_remove_relaxed_without_id_removes_all(grid):
    c = bound(ConstScorer(fill=0.0), "A" * grid.seq_len, grid, max_val=0.5)
    c.remove_relaxed()  # nothing to remove: not a change
    assert c.version == 0
    c.add_relaxed(max_val=1.0, extra_penalty=1.0)
    c.add_relaxed(max_val=2.0, extra_penalty=3.0)
    c.remove_relaxed()
    assert c.relaxed == () and c.version == 3


def test_remove_relaxed_rejects_an_unknown_id(grid):
    c = bound(ConstScorer(fill=0.0), "A" * grid.seq_len, grid, max_val=0.5)
    rid = c.add_relaxed(max_val=1.0, extra_penalty=1.0)
    with pytest.raises(KeyError, match="current ids: \\[0\\]"):
        c.remove_relaxed(rid + 1)
    assert len(c.relaxed) == 1 and c.version == 1


def test_relaxed_versions_are_not_shared_between_conditions(grid):
    a = bound(ConstScorer(fill=0.0), "A" * grid.seq_len, grid, max_val=0.5)
    b = bound(ConstScorer(fill=0.0), "A" * grid.seq_len, grid, max_val=0.5)
    a.add_relaxed(max_val=1.0, extra_penalty=1.0)
    assert b.relaxed == () and b.add_relaxed(max_val=1.0) == 0


# ------------------------------------------------------------------- local profiles


@dataclass(frozen=True, eq=False)
class ConstProfiler(AbstractProfiler):
    """Profiles from fixed per-level boundaries, to test the base classes in isolation.

    One profiled position per base (unit 1), and a level above the highest one given
    repeats the highest. Compared by identity, as the rows cannot be hashed.
    """
    rows: object = None  # {level: (lo, hi)}, one entry per base
    __eq__ = object.__eq__
    __hash__ = object.__hash__

    @property
    def unit(self) -> int:
        return 1

    def _prepare(self, seq):
        return len(seq)

    def _level_boundaries(self, state, level):
        lo, hi = self.rows[min(level, max(self.rows))]
        return np.array(lo, dtype=np.int64), np.array(hi, dtype=np.int64)


def local(seq, grid, profiler=None, **thresholds) -> Condition:
    """A local condition on profiler, bound to the profile it builds over grid."""
    profiler = LocalHomology(max_range=grid.seq_len, kmer=4) if profiler is None else profiler
    c = Condition(profiler, **thresholds)
    c.bind(profiler.build_profile(seq, grid))
    return c


def copies_of(seq: str, kmer: int, x: int, include_reverse: bool = True) -> list[int]:
    """Every other position carrying the k-mer at x, the slow way."""
    target, rc = seq[x:x + kmer], reverse_complement(seq[x:x + kmer])
    return [j for j in range(len(seq) - kmer + 1)
            if j != x and (seq[j:j + kmer] == target
                           or (include_reverse and seq[j:j + kmer] == rc))]


def test_abstract_profiler_cannot_be_instantiated():
    with pytest.raises(TypeError):
        AbstractProfiler(max_range=10)


def test_profilers_are_frozen_and_hashed_by_parameters():
    a, b = LocalHomology(max_range=100, kmer=8), LocalHomology(max_range=100, kmer=8)
    assert a == b and hash(a) == hash(b) and len({a, b}) == 1
    assert a != LocalHomology(max_range=100, kmer=9)
    assert a != LocalHomology(max_range=100, kmer=8, include_reverse=False)
    with pytest.raises(Exception):  # frozen
        a.kmer = 9


@pytest.mark.parametrize("max_range, error", [(0, ValueError), (-5, ValueError),
                                              (1.5, TypeError), (True, TypeError)])
def test_profiler_rejects_a_bad_max_range(max_range, error):
    with pytest.raises(error):
        LocalHomology(max_range=max_range)


@pytest.mark.parametrize("kmer", [1, 17, 0])
def test_local_homology_rejects_a_kmer_outside_the_encodable_range(kmer):
    with pytest.raises(ValueError, match="kmer must be between 2 and 16"):
        LocalHomology(max_range=100, kmer=kmer)


def test_local_homology_boundaries_reach_to_the_nearest_copy():
    kmer = 6
    motif = "ACGTTC"
    # one copy 30 bp on, so the k-mer at 20 is bounded on the right and the one at 50 on
    # the left; a range may hold up to kmer - 1 bases of the copy, never all of it
    seq = "A" * 20 + motif + "T" * 24 + motif + "C" * 20
    p = LocalHomology(max_range=1000, kmer=kmer).build_profile(seq, OverlapGrid(len(seq), 8, 12))
    lo, hi = p.ensure(1)
    assert (lo[20], hi[20]) == (0, 50 + kmer - 1)
    assert (lo[50], hi[50]) == (21, len(seq))
    assert seq[lo[20]:hi[20]].count(motif) == 1  # its own, and no whole copy
    assert seq[lo[50]:hi[50]].count(motif) == 1


@pytest.mark.parametrize("include_reverse, bounded", [(True, True), (False, False)])
def test_local_homology_counts_the_reverse_complement_only_when_asked(include_reverse, bounded):
    kmer, motif = 6, "ACGTTG"
    seq = "A" * 20 + motif + "T" * 24 + reverse_complement(motif) + "C" * 20
    profiler = LocalHomology(max_range=1000, kmer=kmer, include_reverse=include_reverse)
    lo, hi = profiler.build_profile(seq, OverlapGrid(len(seq), 8, 12)).ensure(1)
    assert bool(hi[20] < len(seq)) is bounded
    if bounded:
        assert hi[20] == 50 + kmer - 1


def test_local_homology_palindrome_is_not_a_copy_of_itself():
    pal = "ACGCGT"
    assert reverse_complement(pal) == pal
    seq = "A" * 30 + pal + "T" * 30
    lo, hi = LocalHomology(max_range=1000, kmer=6).build_profile(
        seq, OverlapGrid(len(seq), 8, 12)).ensure(1)
    assert (lo[30], hi[30]) == (0, len(seq))


def test_local_homology_levels_reach_the_nth_copy():
    kmer, motif = 5, "ACGTT"
    gap = "T" * 20
    seq = motif + gap + motif + gap + motif + gap + motif          # four copies, 25 bp apart
    p = LocalHomology(max_range=1000, kmer=kmer).build_profile(seq, OverlapGrid(len(seq), 8, 12))
    want = [(0 + 1, 50 + kmer - 1),      # the nearest copy either way: 0 behind, 50 ahead
            (0, 75 + kmer - 1),          # no second copy behind, 75 is the second ahead
            (0, len(seq))]               # no third copy either way
    for level, (want_lo, want_hi) in enumerate(want, start=1):
        lo, hi = p.ensure(level)
        assert (lo[25], hi[25]) == (want_lo, want_hi), level


@pytest.mark.parametrize("include_reverse", [True, False])
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_local_homology_boundaries_match_brute_force(include_reverse, seed):
    n, kmer = 300, 5  # a short k-mer, so copies are plentiful
    seq = random_seq(n, seed=seed)
    p = LocalHomology(max_range=n, kmer=kmer,
                      include_reverse=include_reverse).build_profile(seq, OverlapGrid(n, 10, 20))
    for level in (1, 2, 3):
        lo, hi = p.ensure(level)
        for x in range(n - kmer + 1):
            copies = copies_of(seq, kmer, x, include_reverse)
            before = [j for j in copies if j < x][-level:]
            after = [j for j in copies if j > x][:level]
            assert lo[x] == (before[0] + 1 if len(before) == level else 0), (level, x)
            assert hi[x] == (after[-1] + kmer - 1 if len(after) == level else n), (level, x)


def test_profile_builds_no_level_until_one_is_read():
    seq = random_seq(200)
    p = LocalHomology(max_range=200, kmer=4).build_profile(seq, OverlapGrid(200, 10, 20))
    assert p.levels == []
    p.cell_ranges(0)
    assert p.levels == [1]           # max_val 0 is answered by the first copy
    p.cell_ranges(2)
    assert p.levels == [1, 2, 3]     # tolerating two copies needs the third
    p.cell_ranges(0)
    assert p.levels == [1, 2, 3]     # nothing new built for a level in hand


def test_profile_level_growth_stops_once_nothing_deeper_exists():
    seq = "ACGT" * 3 + "TTTTTTTT"   # only a handful of repeated 4-mers
    p = LocalHomology(max_range=100, kmer=4).build_profile(seq, OverlapGrid(len(seq), 6, 8))
    p.ensure(12)
    deepest = p.rows[max(p.levels)]
    # every level past the one that found no further copy is that same row, not a new build
    assert p.rows[12] is deepest and len(p.levels) == 12


def test_profile_rejects_a_level_below_one():
    p = LocalHomology(max_range=50, kmer=4).build_profile("A" * 60, OverlapGrid(60, 6, 8))
    with pytest.raises(ValueError, match="at least 1"):
        p.ensure(0)


def test_profile_level_of_counts_one_past_the_tolerated_copies():
    profiler = LocalHomology(max_range=50, kmer=4)
    assert [profiler.level_of(m) for m in (0, 1, 5)] == [1, 2, 6]


@pytest.mark.parametrize("min_len, max_len, kmer", [(10, 20, 5), (4, 9, 6), (8, 8, 4), (2, 12, 11)])
def test_profile_cell_ranges_intersect_the_positions_of_the_overlap(min_len, max_len, kmer):
    n = 200
    seq, grid = random_seq(n, seed=min_len), OverlapGrid(n, min_len, max_len)
    p = LocalHomology(max_range=n, kmer=kmer).build_profile(seq, grid)
    lo_pos, hi_pos = p.ensure(1)
    cell_lo, cell_hi = p.cell_ranges(0)
    for i in range(grid.shape[0]):
        for j in range(grid.shape[1]):
            start, end = grid.overlap(i, j)
            xs = [x for x in range(start, end - kmer + 1) if x < len(lo_pos)]
            # an overlap too short to hold a whole k-mer has no evidence against it
            assert cell_lo[i, j] == max((lo_pos[x] for x in xs), default=0)
            assert cell_hi[i, j] == min((hi_pos[x] for x in xs), default=n)


def test_profile_cell_reach_stops_at_max_range_and_the_range_saturates_there():
    n, reach = 400, 50
    grid = OverlapGrid(n, 10, 30)
    seq = random_seq(n, seed=7)  # no 12-mer repeats by chance, so nothing bounds a cell
    p = LocalHomology(max_range=reach, kmer=12).build_profile(seq, grid)

    # the reach of each side stops at the horizon, or at the sequence edge before it
    back, forward = p.cell_reach(0)
    np.testing.assert_array_equal(back, np.minimum(grid.ends, reach))
    np.testing.assert_array_equal(forward, np.broadcast_to(np.minimum(n - grid.starts, reach),
                                                           grid.shape))
    # and a side the horizon alone bounds constrains nothing, so it reads as the edge
    lo, hi = p.cell_ranges(0)
    np.testing.assert_array_equal(lo, np.zeros(grid.shape, dtype=np.int64))
    np.testing.assert_array_equal(hi, np.full(grid.shape, n))


def test_a_copy_beyond_max_range_leaves_that_side_unbounded():
    kmer, at, length, n = 8, 200, 40, 1200
    far = 600                                    # the copy, well past the near horizon
    seq = list(random_seq(n, seed=3))
    seq[far:far + length] = seq[at:at + length]
    seq, grid = "".join(seq), OverlapGrid(n, 20, 30)
    held = grid.cell(at, at + 20)                # an overlap sitting in the first copy

    near, wide = (LocalHomology(max_range=r, kmer=kmer).build_profile(seq, grid)
                  for r in (far - at - 100, far - at + 100))
    # the copy is the same copy; only whether the profiler looked far enough differs
    assert wide.cell_ranges(0)[1][held] == far + kmer - 1
    assert near.cell_ranges(0)[1][held] == n


@pytest.mark.parametrize("max_range, dtype", [(1000, np.uint16), (2 ** 16, np.int32)])
def test_profile_keeps_its_reaches_in_the_smallest_dtype_that_holds_them(max_range, dtype):
    n = max_range + 200
    grid = OverlapGrid(n, 10, 11)
    p = LocalHomology(max_range=max_range, kmer=12).build_profile(random_seq(n, seed=2), grid)
    assert all(a.dtype == dtype for a in p.cell_reach(0))
    # the reaches are what a profile keeps; the positions are derived and not cached
    assert list(p.reaches) == [1]
    assert all(a.dtype == np.int64 for a in p.cell_ranges(0))


def test_a_local_condition_refuses_a_horizon_shorter_than_a_shortest_edge():
    c = local(random_seq(200), OverlapGrid(200, 8, 12),
              LocalHomology(max_range=40, kmer=4), max_val=0)
    c.applied_ranges(40)                                   # just far enough
    with pytest.raises(ValueError, match="cannot see far enough"):
        c.applied_ranges(41)


def test_profile_view_shares_its_rows_and_agrees_with_the_slice():
    n, grid = 200, OverlapGrid(200, 4, 20)
    seq = random_seq(n, seed=4)
    full = LocalHomology(max_range=60, kmer=5).build_profile(seq, grid)
    sub = full.view(OverlapGrid(n, 8, 15))
    sub.cell_ranges(0)
    assert full.levels == [1] and full.rows[1] is sub.rows[1]  # one build, shared both ways
    rows, cols = grid.slices(sub.grid)
    for seen, whole in zip(sub.cell_ranges(0), full.cell_ranges(0)):
        np.testing.assert_array_equal(seen, whole[rows, cols])


def test_profile_view_rejects_a_grid_that_does_not_fit():
    grid = OverlapGrid(100, 8, 12)
    p = LocalHomology(max_range=50, kmer=4).build_profile("A" * 100, grid)
    with pytest.raises(ValueError, match="not within"):
        p.view(OverlapGrid(100, 4, 12))


def test_build_profile_checks_the_sequence_length():
    with pytest.raises(ValueError, match="but the grid is for"):
        LocalHomology(max_range=50, kmer=4).build_profile("A" * 99, OverlapGrid(100, 8, 12))


# ------------------------------------------------------------------ local conditions


def test_a_condition_on_a_profiler_is_a_local_condition():
    c = Condition(LocalHomology(max_range=100, kmer=4), max_val=0)
    assert type(c) is LocalCondition and c.is_local and c.is_constraint
    assert not Condition(ConstScorer(), max_val=0).is_local
    assert c.label == "LocalHomology"


def test_a_local_condition_can_be_built_directly_but_not_from_a_scorer():
    assert type(LocalCondition(LocalHomology(max_range=100, kmer=4), max_val=1)) is LocalCondition
    with pytest.raises(TypeError, match="needs a profiler"):
        LocalCondition(ConstScorer(), max_val=0)


def test_a_local_condition_survives_a_copy():
    import copy
    c = Condition(LocalHomology(max_range=100, kmer=4), max_val=0, name="local")
    clone = copy.copy(c)
    assert type(clone) is LocalCondition and clone.name == "local" and clone.max_val == 0


@pytest.mark.parametrize("thresholds", [{"min_val": 1}, {"opt_val": 0}, {"min_val": 0, "max_val": 2}])
def test_a_local_condition_takes_only_max_val(thresholds):
    with pytest.raises(ValueError, match="A local condition has no"):
        Condition(LocalHomology(max_range=100, kmer=4), **thresholds)


def test_a_local_condition_needs_max_val():
    with pytest.raises(ValueError, match="needs max_val"):
        Condition(LocalHomology(max_range=100, kmer=4), start=10, end=50)


@pytest.mark.parametrize("max_val", [-1, 0.5, np.nan])
def test_a_local_condition_takes_only_a_whole_count_of_violations(max_val):
    with pytest.raises(ValueError):
        Condition(LocalHomology(max_range=100, kmer=4), max_val=max_val)


def test_a_local_condition_updates_its_ceiling_and_bumps_the_version():
    grid = OverlapGrid(200, 8, 12)
    c = local(random_seq(200), grid, max_val=0)
    c.update(max_val=2)
    assert c.max_val == 2 and c.version == 1
    c.max_val = 2          # not a change
    assert c.version == 1
    with pytest.raises(ValueError):
        c.update(max_val=1.5)
    assert c.max_val == 2 and c.version == 1


def test_the_profiler_of_a_bound_local_condition_cannot_be_swapped():
    grid = OverlapGrid(200, 8, 12)
    c = local(random_seq(200), grid, max_val=0)
    assert c.profile is c.map
    with pytest.raises(AttributeError):
        c.scorer = LocalHomology(max_range=100, kmer=5)


def test_a_local_condition_has_no_score_to_read():
    c = local(random_seq(200), OverlapGrid(200, 8, 12), max_val=0)
    with pytest.raises(NotImplementedError, match="no score per overlap"):
        c.row_minima()


def test_a_local_condition_needs_the_shortest_edge_to_judge_an_overlap():
    c = local(random_seq(200), OverlapGrid(200, 8, 12), max_val=0)
    with pytest.raises(ValueError, match="needs min_edge_len"):
        c.feasible()


def test_an_unbound_local_condition_cannot_be_asked_for_ranges():
    c = Condition(LocalHomology(max_range=100, kmer=4), max_val=0)
    with pytest.raises(ValueError, match="bound to a profile"):
        c.applied_ranges(10)


def test_a_local_condition_admits_an_overlap_whose_range_holds_a_shortest_edge():
    # the positions in [20, 24) are pinned to [10, 30); everywhere else is wide open
    n, grid = 40, OverlapGrid(40, 4, 4)
    pinned = range(20, 24)
    profiler = ConstProfiler(max_range=n, rows={1: ([10 if x in pinned else 0 for x in range(n)],
                                                    [30 if x in pinned else n for x in range(n)])})
    c = local("A" * n, grid, profiler, max_val=0)
    penalties, got_lo, got_hi = c.applied_ranges(9)
    starts = np.arange(grid.shape[0])
    holds_pinned = (starts + 3 >= 20) & (starts <= 23)  # an overlap of 4 holding one of them
    # a pinned overlap keeps [10, 30), an open one the whole sequence; either way a 9 bp
    # edge has to fit before and after it, which fails towards both ends of its range
    passes = np.where(holds_pinned, (starts >= 15) & (starts <= 21),
                      (starts >= 5) & (starts <= 31))
    np.testing.assert_array_equal(np.isfinite(penalties[:, 0]), passes)
    assert passes.any() and (holds_pinned & passes).any() and (holds_pinned & ~passes).any()
    # the range of an overlap that passes is the intersection of its positions'; a
    # forbidden one claims none, so it reports the whole sequence
    np.testing.assert_array_equal(got_lo[:, 0], np.where(holds_pinned & passes, 10, 0))
    np.testing.assert_array_equal(got_hi[:, 0], np.where(holds_pinned & passes, 30, n))


def test_a_local_condition_outside_its_area_admits_everything_and_claims_no_range():
    n, grid = 60, OverlapGrid(60, 4, 4)
    profiler = ConstProfiler(max_range=n, rows={1: ([x for x in range(n)],
                                                    [x + 1 for x in range(n)])})
    c = local("A" * n, grid, profiler, max_val=0, start=20, end=50)
    penalties, lo, hi = c.applied_ranges(30)
    inside = grid.edge_mask(grid.min_len, 20, 50)
    # nothing passes such a narrow range, so only the overlaps outside the area are admitted
    np.testing.assert_array_equal(penalties == 0, ~inside)
    assert np.all(lo[~inside] == 0) and np.all(hi[~inside] == n)


def test_a_relaxed_local_condition_admits_with_its_own_penalty_and_range():
    n, grid = 60, OverlapGrid(60, 4, 4)
    tight = ([max(x - 2, 0) for x in range(n)], [min(x + 2, n) for x in range(n)])
    loose = ([max(x - 20, 0) for x in range(n)], [min(x + 20, n) for x in range(n)])
    c = local("A" * n, grid, ConstProfiler(max_range=n, rows={1: tight, 2: loose}), max_val=0)
    assert np.all(np.isinf(c.feasible(20)))          # the tight range holds no 20 bp edge
    c.add_relaxed(max_val=1, extra_penalty=0.5)
    penalties, lo, hi = c.applied_ranges(20)
    assert np.all((penalties == 0.5) | np.isinf(penalties))  # nothing passes the main ceiling
    admitted = penalties[:, 0] == 0.5
    starts = np.arange(grid.shape[0])
    np.testing.assert_array_equal(admitted, (starts >= 16) & (starts <= 40))
    # the range is the relaxed one, the only version that admitted the overlap: the
    # innermost position of the overlap, start + 3, bounds it at 20 either way
    np.testing.assert_array_equal(lo[admitted, 0], np.maximum(starts + 3 - 20, 0)[admitted])
    np.testing.assert_array_equal(hi[admitted, 0], np.minimum(starts + 20, n)[admitted])


def test_a_map_condition_reads_the_grid_one_way():
    """Its versions differ only in whether they admit an overlap, never in what admitting
    it gives the assembly, so the cheapest that admits it is better in every respect."""
    c = Condition(ConstScorer(fill=0.5), max_val=0.0)
    c.bind(c.scorer.build_map(random_seq(60), OverlapGrid(60, 4, 6)))
    c.add_relaxed(max_val=0.5, extra_penalty=1.0)
    readings, = c.applied()
    np.testing.assert_array_equal(readings.penalty, c.feasible())
    np.testing.assert_array_equal(readings.admitted, np.isfinite(c.feasible()))
    assert readings.reach is None and readings.profile is None


def test_a_relaxed_local_version_is_read_beside_the_main_one_where_it_widens_the_range():
    n, grid = 60, OverlapGrid(60, 4, 4)
    tight = ([max(x - 10, 0) for x in range(n)], [min(x + 10, n) for x in range(n)])
    loose = ([max(x - 20, 0) for x in range(n)], [min(x + 20, n) for x in range(n)])
    c = local("A" * n, grid, ConstProfiler(max_range=n, rows={1: tight, 2: loose}), max_val=0)
    c.add_relaxed(max_val=1, extra_penalty=0.5)

    main, relaxed = (r for r in c.applied(9) if r.reach is not None)
    assert (main.penalty, relaxed.penalty) == (0.0, 0.5)
    # both admit the same overlaps here, and the dearer one is kept only because its range
    # is wider: nothing else about it is better, and the main one is free
    assert np.array_equal(main.admitted, relaxed.admitted)
    _, main_lo, main_hi = main.as_grids(grid)
    _, relaxed_lo, relaxed_hi = relaxed.as_grids(grid)
    held = main.admitted
    assert np.all(relaxed_lo[held] <= main_lo[held]) and np.all(relaxed_hi[held] >= main_hi[held])
    assert np.any(relaxed_hi[held] > main_hi[held])

    # and the collapsed answer is still the cheaper, tighter one
    penalties, lo, hi = c.applied_ranges(9)
    np.testing.assert_array_equal(penalties[held], 0.0)
    np.testing.assert_array_equal(hi[held], main_hi[held])


def test_a_relaxed_local_version_is_dropped_where_it_buys_nothing():
    n, grid = 60, OverlapGrid(60, 4, 4)
    same = ([max(x - 10, 0) for x in range(n)], [min(x + 10, n) for x in range(n)])
    c = local("A" * n, grid, ConstProfiler(max_range=n, rows={1: same, 2: same}), max_val=0)
    c.add_relaxed(max_val=1, extra_penalty=0.5)
    # the looser ceiling finds the same boundaries, so it is dearer for nothing
    assert [r.penalty for r in c.applied(9) if r.reach is not None] == [0.0]


def test_a_relaxed_local_condition_takes_a_higher_ceiling_only():
    c = local("A" * 60, OverlapGrid(60, 4, 4),
              ConstProfiler(max_range=60, rows={1: ([0] * 60, [60] * 60)}), max_val=1)
    with pytest.raises(ValueError, match="has no min_val"):
        c.add_relaxed(min_val=0)
    with pytest.raises(ValueError, match="must set max_val"):
        c.add_relaxed(extra_penalty=1.0)
    with pytest.raises(ValueError, match="is lower than main"):
        c.add_relaxed(max_val=0)
    with pytest.raises(ValueError, match="whole number"):
        c.add_relaxed(max_val=2.5)
    assert c.relaxed == () and c.version == 0


def test_map_store_keeps_one_profile_per_profiler():
    grid = OverlapGrid(120, 8, 12)
    store = MapStore(random_seq(120), grid)
    profiler = LocalHomology(max_range=60, kmer=4)
    assert profiler not in store and len(store) == 0
    assert store.get(profiler) is store.get(LocalHomology(max_range=60, kmer=4))
    assert profiler in store and len(store) == 1
    store.get(ConstScorer(fill=0.0))
    assert len(store) == 2 and "1 maps, 1 profiles" in repr(store)
    seen = store.view(profiler, OverlapGrid(120, 9, 11))
    assert seen.grid == OverlapGrid(120, 9, 11) and seen.rows is store.get(profiler).rows


# ------------------------------------------------------------------- plotting a profile


def scattered(ax) -> dict:
    """The points of each scatter on ax, by its legend label."""
    drawn = {}
    for points in ax.collections:
        xy = np.asarray(points.get_offsets())
        drawn[points.get_label()] = (xy[:, 0], xy[:, 1])
    return drawn


def test_reach_is_the_slack_on_each_side_of_a_position():
    kmer, motif = 5, "ACGTT"
    # copies 25 bp apart, so the k-mer at 25 is bounded both ways
    seq = motif + "T" * 20 + motif + "T" * 20 + motif
    # a grid down to kmer-length overlaps, so the view below fits inside it
    p = LocalHomology(max_range=1000, kmer=kmer).build_profile(seq, OverlapGrid(len(seq), kmer, 12))
    back, forward = p.reach(0)
    lo, hi = p.positions(0)
    assert (lo[25], hi[25]) == (1, 50 + kmer - 1)
    assert (back[25], forward[25]) == (1 - 25, 50 + kmer - 1 - 25 - kmer)
    assert np.all(back <= 0) and np.all(forward >= 0)

    # a position's reach is the range of an overlap holding just that one k-mer, bounded
    # the same way, so the two definitions have to agree
    one = p.view(OverlapGrid(len(seq), kmer, kmer))
    cell_lo, cell_hi = one.cell_ranges(0)
    starts = np.arange(one.grid.shape[0])
    np.testing.assert_array_equal(cell_lo[:, 0] - starts, back[:len(starts)])
    np.testing.assert_array_equal(cell_hi[:, 0] - starts - kmer, forward[:len(starts)])


def test_reach_saturates_at_max_range_where_nothing_bounds_a_position():
    n, reach, kmer = 400, 50, 12
    seq = random_seq(n, seed=7)  # no 12-mer repeats by chance
    p = LocalHomology(max_range=reach, kmer=kmer).build_profile(seq, OverlapGrid(n, 10, 30))
    back, forward = p.reach(0)
    middle = slice(reach + kmer, n - kmer - reach)   # away from the sequence ends
    np.testing.assert_array_equal(back[middle], -reach)
    np.testing.assert_array_equal(forward[middle], reach)


def test_reach_rejects_a_range_outside_the_profiled_positions():
    p = LocalHomology(max_range=50, kmer=4).build_profile("A" * 60, OverlapGrid(60, 6, 8))
    assert p.n_positions == 60 - 4 + 1
    for a, b in [(0, p.n_positions + 1), (10, 10), (5, 3), (-1, 10)]:
        with pytest.raises(ValueError, match="must be non-empty and within"):
            p.reach(0, a, b)


def test_plot_reach_draws_forward_above_and_back_below_the_axis(plt):
    kmer = 5
    seq = "ACGTT" + "T" * 20 + "ACGTT" + "T" * 20 + "ACGTT"
    p = LocalHomology(max_range=40, kmer=kmer).build_profile(seq, OverlapGrid(len(seq), 8, 12))
    ax = p.plot_reach(0)
    back, forward = p.reach(0)
    x, y = scattered(ax)["max_val = 0"]
    # one point per position per side, the forward ones first
    assert list(x) == list(range(p.n_positions)) * 2
    np.testing.assert_array_equal(y, np.concatenate([forward, back]))
    assert ax.get_xlabel() == "position" and "LocalHomology" in ax.get_title()


def test_plot_reach_marks_the_max_range_the_profiler_looked(plt):
    p = LocalHomology(max_range=40, kmer=5).build_profile(random_seq(200), OverlapGrid(200, 8, 12))
    ax = p.plot_reach(0)
    drawn = sorted(line.get_ydata()[0] for line in ax.lines)
    assert drawn == [-40, 0, 40]
    assert "max_range = 40" in ax.get_legend_handles_labels()[1]


def test_plot_reach_adds_one_level_either_way_in_fainter_points(plt):
    kmer = 5
    gap = "T" * 20
    seq = "ACGTT" + gap + "ACGTT" + gap + "ACGTT" + gap + "ACGTT"   # four copies
    p = LocalHomology(max_range=1000, kmer=kmer).build_profile(seq, OverlapGrid(len(seq), 8, 12))

    ax = p.plot_reach(1)
    drawn = scattered(ax)
    assert set(drawn) == {"max_val = 1", "max_val = 0 (stricter)", "max_val = 2 (looser)"}
    assert ax.get_legend_handles_labels()[1][0] == "max_val = 1"   # the main level leads
    main, = [c for c in ax.collections if c.get_label() == "max_val = 1"]
    faint = [c for c in ax.collections if c.get_label() != "max_val = 1"]
    assert main.get_alpha() is None and all(c.get_alpha() == 0.5 for c in faint)
    # each level has a colour of its own, so the three clouds never read as one
    colours = {c.get_label(): tuple(c.get_facecolor()[0]) for c in ax.collections}
    assert len(set(colours.values())) == 3
    # a higher ceiling reaches at least as far, a lower one no further
    _, wider = p.reach(2)
    _, narrower = p.reach(0)
    assert np.all(wider >= p.reach(1)[1]) and np.all(narrower <= p.reach(1)[1])

    # max_val 0 has no level below it, and neighbours can be turned off
    assert set(scattered(p.plot_reach(0))) == {"max_val = 0", "max_val = 1 (looser)"}
    assert set(scattered(p.plot_reach(1, neighbours=False))) == {"max_val = 1"}


def test_plot_reach_leaves_out_a_neighbour_that_bounds_nothing_new(plt):
    seq = "ACGT" * 3 + "TTTTTTTT"     # a handful of repeated 4-mers and no deep ones
    p = LocalHomology(max_range=100, kmer=4).build_profile(seq, OverlapGrid(len(seq), 6, 8))
    # nothing is that deeply repeated, so neither neighbour differs from the main level
    assert np.array_equal(p.reach(7), p.reach(8)) and np.array_equal(p.reach(8), p.reach(9))
    assert set(scattered(p.plot_reach(8))) == {"max_val = 8"}


def test_local_condition_plot_rows_draws_its_reach_and_shades_its_area(plt):
    grid = OverlapGrid(200, 8, 12)
    c = local(random_seq(200), grid, LocalHomology(max_range=50, kmer=5), max_val=0,
              start=40, end=120, name="homology")
    ax = c.plot_rows()
    back, forward = c.profile.reach(0)
    _, y = scattered(ax)["max_val = 0"]
    np.testing.assert_array_equal(y, np.concatenate([forward, back]))
    labels = ax.get_legend_handles_labels()[1]
    assert "area [40, 120)" in labels
    # the area is laid out into the strip above the points, not left to "best" placement
    # in the middle of the plot, where the dips worth reading are
    assert ax.get_legend()._ncols == len(labels)
    assert ax.get_title() == f"homology: positions in [0, {c.profile.n_positions})"


def test_local_condition_plot_rows_clamps_a_range_past_the_last_position(plt):
    grid = OverlapGrid(200, 8, 12)          # 193 starts, but only 186 positions at kmer 15
    c = local(random_seq(200), grid, LocalHomology(max_range=50, kmer=15), max_val=0)
    ax = c.plot_rows(0, grid.shape[0])      # as Overlaps.plot_rows passes it
    x, _ = scattered(ax)["max_val = 0"]
    assert x.max() == c.profile.n_positions - 1 == 185


def test_plotting_an_unbound_local_condition_raises(plt):
    c = Condition(LocalHomology(max_range=100, kmer=4), max_val=0)
    with pytest.raises(ValueError, match="bound to a map before plotting"):
        c.plot_rows()
