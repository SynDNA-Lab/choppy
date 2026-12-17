import itertools
import warnings
from dataclasses import dataclass

import numpy as np
import pytest

from choppy.constraints import (
    AbstractScorer,
    BoundaryMotif,
    Condition,
    LinearPenalty,
    LocalHomology,
    MapStore,
    OverlapGrid,
)
from choppy.fragmentor import (Candidates, EDGE_PRICE, Fragmentor, GapError, NoAssemblyError,
                               Overlaps)


@dataclass(frozen=True, eq=False)
class ConstScorer(AbstractScorer):
    """Fills the map from a fixed array; compared by identity, as arrays cannot be hashed."""
    fill: object = None
    __eq__ = object.__eq__
    __hash__ = object.__hash__

    def _fill(self, seq, grid, values):
        if self.fill is not None:
            values[:] = self.fill
        return 0.0, 1.0


def const(fill=None, **thresholds) -> Condition:
    return Condition(ConstScorer(fill), **thresholds)


def motif(motif="GC", **thresholds) -> Condition:
    return Condition(BoundaryMotif(motif), **thresholds)


def random_seq(n: int, seed: int = 0) -> str:
    return "".join(np.random.default_rng(seed).choice(list("ACGT"), n))


# --------------------------------------------------------------------------- Overlaps


def test_overlaps_grid_and_shape():
    ov = Overlaps("A" * 30, min_len=4, max_len=7)
    assert ov.grid == OverlapGrid(30, 4, 7)
    assert ov.shape == (27, 4)


def test_overlaps_min_step_one_disables_thinning():
    assert Overlaps("A" * 30, 4, 7, min_step=1).min_step is None


def test_overlaps_min_step_can_be_changed_later():
    ov = Overlaps("A" * 30, 4, 7, min_step=3)
    ov.min_step = np.int64(5)
    assert ov.min_step == 5 and type(ov.min_step) is int
    ov.min_step = 1  # thins nothing, as at construction
    assert ov.min_step is None
    ov.min_step = None
    assert ov.min_step is None


@pytest.mark.parametrize(
    "bad,error", [(0, ValueError), (-2, ValueError), (2.5, TypeError), (True, TypeError), ("3", TypeError)]
)
def test_overlaps_refuses_a_bad_min_step_at_construction_and_later(bad, error):
    with pytest.raises(error, match="min_step"):
        Overlaps("A" * 30, 4, 7, min_step=bad)
    ov = Overlaps("A" * 30, 4, 7, min_step=3)
    with pytest.raises(error, match="min_step"):
        ov.min_step = bad
    assert ov.min_step == 3


def test_min_step_changes_make_the_candidates_stale():
    ov = Overlaps(random_seq(200, seed=3), 10, 15, min_step=2)
    ov.add_condition(motif("[GC]", max_val=1))  # every overlap passes
    dense = ov.generate_candidates(40).n_overlaps
    ov.min_step = 2  # no change
    assert not ov.candidates_stale
    ov.min_step = 6
    assert ov.candidates_stale
    assert ov.generate_candidates(40).n_overlaps < dense
    assert not ov.candidates_stale
    ov.min_step = 1  # no thinning at all, which used to crash _thin
    assert ov.candidates_stale
    assert ov.generate_candidates(40).n_overlaps == ov.grid.edge_mask(40).sum()


def test_overlaps_without_a_store_gets_its_own():
    ov = Overlaps("A" * 30, 4, 7)
    assert ov.maps.grid == ov.grid and len(ov.maps) == 0
    ov.add_condition(motif("A", max_val=0))
    assert len(ov.maps) == 1


def test_overlaps_reads_a_view_of_a_wider_store():
    seq = random_seq(60)
    store = MapStore(seq, OverlapGrid(60, 3, 12))
    ov = Overlaps(seq, 5, 8, maps=store)
    c = motif("[GC]", max_val=0)
    ov.add_condition(c)
    assert c.grid == ov.grid
    assert np.shares_memory(c.map.values, store.get(BoundaryMotif("[GC]")).values)
    np.testing.assert_array_equal(c.map.values, BoundaryMotif("[GC]").build_map(seq, ov.grid).values)


@pytest.mark.parametrize(
    "store,match",
    [
        (MapStore("A" * 30, OverlapGrid(30, 4, 6)), "not within"),
        (MapStore("C" * 30, OverlapGrid(30, 4, 7)), "different sequence"),
    ],
)
def test_overlaps_rejects_a_store_it_does_not_fit(store, match):
    with pytest.raises(ValueError, match=match):
        Overlaps("A" * 30, 4, 7, maps=store)


def test_overlaps_instances_do_not_share_lists():
    a, b = Overlaps("A" * 30, 4, 7), Overlaps("A" * 30, 4, 7)
    a.add_condition(const(max_val=0.5))
    assert b.constraints == [] and b.objectives == []


@pytest.mark.parametrize(
    "kwargs,is_objective,is_constraint",
    [
        ({"opt_val": 0.0}, True, False),
        ({"max_val": 0.5}, False, True),
        ({"min_val": 0.5}, False, True),
        ({"opt_val": 0.0, "max_val": 0.5}, True, True),
    ],
)
def test_add_condition_routing(kwargs, is_objective, is_constraint):
    ov = Overlaps("A" * 30, 4, 7)
    c = const(**kwargs)
    ov.add_condition(c)
    assert (c in ov.objectives) == is_objective
    assert (c in ov.constraints) == is_constraint
    assert c.grid == ov.grid
    assert c.map is not None and c.map.values.shape == ov.shape


def test_feasible_penalties_without_constraints_are_all_zero():
    ov = Overlaps("A" * 30, 4, 7)
    assert np.all(ov.feasible_penalties() == 0)


def test_feasible_penalties_forbid_what_any_constraint_forbids():
    ov = Overlaps("A" * 30, 4, 7)
    rng = np.random.default_rng(0)
    a = rng.random(ov.shape).astype(np.float16)
    b = rng.random(ov.shape).astype(np.float16)
    ov.add_condition(const(fill=a, max_val=0.6))
    ov.add_condition(const(fill=b, min_val=0.3))
    ov.add_condition(const(fill=np.ones(ov.shape), opt_val=0.0))  # objective only: 1 off everywhere
    inside = ov.grid.ends <= ov.grid.seq_len  # past the end every score is NaN
    expected = inside & (a <= 0.6) & (b >= 0.3)
    np.testing.assert_array_equal(ov.feasible_penalties(), np.where(expected, 1.0, np.inf))


def test_feasible_penalties_add_up_the_relaxed_ones():
    ov = Overlaps("A" * 30, 4, 7)
    a = np.full(ov.shape, 0.5, dtype=np.float16)
    first = const(fill=a, max_val=0.2)
    second = const(fill=a, max_val=0.3)
    third = const(fill=a, max_val=0.4)
    for c in (first, second, third):
        ov.add_condition(c)
    first.add_relaxed(max_val=0.6, extra_penalty=1.5)
    second.add_relaxed(max_val=0.6, extra_penalty=0.25)
    inside = ov.grid.ends <= ov.grid.seq_len
    assert np.all(np.isinf(ov.feasible_penalties()))     # third still forbids everything
    third.add_relaxed(max_val=0.5, extra_penalty=2.0)
    np.testing.assert_array_equal(ov.feasible_penalties(), np.where(inside, 3.75, np.inf))


# ------------------------------------------------------------------ thinning


def penalties_of(mask, penalty=0.0):
    """A penalty grid: penalty where mask is set, inf (forbidden) elsewhere."""
    return np.where(mask, penalty, np.inf)


def kept_overlaps(ov, penalties):
    s, e = ov.grid.overlap(*np.nonzero(np.isfinite(penalties)))
    return list(zip(s.tolist(), e.tolist()))


def manhattan(a, b):
    return abs(a[0] - b[0]) + abs(a[1] - b[1])


def test_thin_without_min_step_is_identity():
    ov = Overlaps("A" * 40, 5, 12)
    penalties = penalties_of(np.random.default_rng(1).random(ov.shape) < 0.5)
    np.testing.assert_array_equal(ov._thin(penalties.copy()), penalties)


@pytest.mark.parametrize("step", [2, 3, 5])
def test_thin_returns_subset_and_keeps_first(step):
    ov = Overlaps("A" * 40, 5, 12, min_step=step)
    mask = np.random.default_rng(step).random(ov.shape) < 0.6
    out = np.isfinite(ov._thin(penalties_of(mask)))
    assert not np.any(out & ~mask)
    first = tuple(np.argwhere(mask)[0])
    assert out[first]


def test_thin_suppresses_diagonal_neighbour():
    # (0, 7) and (1, 7): start moves by 1, end stays -> distance 1 < 2
    ov = Overlaps("A" * 40, 5, 12, min_step=2)
    mask = np.zeros(ov.shape, bool)
    mask[ov.grid.cell(0, 7)] = True
    mask[ov.grid.cell(1, 7)] = True
    assert kept_overlaps(ov, ov._thin(penalties_of(mask))) == [(0, 7)]


def test_thin_keeps_far_neighbour():
    # (0, 7) and (1, 8): distance 2 == min_step -> both kept
    ov = Overlaps("A" * 40, 5, 12, min_step=2)
    mask = np.zeros(ov.shape, bool)
    mask[ov.grid.cell(0, 7)] = True
    mask[ov.grid.cell(1, 8)] = True
    assert kept_overlaps(ov, ov._thin(penalties_of(mask))) == [(0, 7), (1, 8)]


def test_thin_does_not_wrap_negative_columns():
    ov = Overlaps("A" * 40, 5, 8, min_step=2)            # 4 length columns
    mask = np.zeros(ov.shape, bool)
    mask[ov.grid.cell(0, 5)] = True                      # row 0, col 0
    mask[ov.grid.cell(1, 9)] = True                      # row 1, last col: (1,9) vs (0,5) is 5 apart
    assert kept_overlaps(ov, ov._thin(penalties_of(mask))) == [(0, 5), (1, 9)]


def test_thin_suppresses_same_start_neighbour():
    ov = Overlaps("A" * 40, 5, 12, min_step=2)
    mask = np.zeros(ov.shape, bool)
    mask[ov.grid.cell(0, 7)] = True
    mask[ov.grid.cell(0, 8)] = True
    assert kept_overlaps(ov, ov._thin(penalties_of(mask))) == [(0, 7)]


@pytest.mark.parametrize("step", [2, 3, 4, 7])
def test_thin_result_respects_min_step(step):
    """Documented contract: kept overlaps are pairwise >= min_step apart (start + end)."""
    ov = Overlaps("A" * 40, 5, 12, min_step=step)
    mask = np.random.default_rng(step).random(ov.shape) < 0.6
    kept = kept_overlaps(ov, ov._thin(penalties_of(mask)))
    too_close = [(a, b) for a, b in itertools.combinations(kept, 2) if manhattan(a, b) < step]
    assert too_close == []
    # and nothing was dropped without a kept overlap close to it
    for cand in kept_overlaps(ov, penalties_of(mask)):
        assert cand in kept or any(manhattan(cand, k) < step for k in kept)


# --------------------------------------------------- thinning against the local ranges


def roomy(ov, **per_cell):
    """Room arrays for _thin: (back, forward) in steps, given per overlap."""
    back, forward = (np.zeros(ov.shape, dtype=np.int32) for _ in range(2))
    for overlap, (b, f) in per_cell.items():
        cell = ov.grid.cell(*(int(x) for x in overlap.split("_")))
        back[cell], forward[cell] = b, f
    return back, forward


def test_room_counts_whole_steps_of_a_span_capped_at_max_span():
    ov = Overlaps(planted(copy_at=900), 20, 30, min_step=10)
    ov.add_condition(local(max_range=400, kmer=8, max_val=0))
    _, lo, hi = ov._penalties_and_ranges(100)

    back, forward = ov._room(lo, hi, 250)
    np.testing.assert_array_equal(back, np.minimum(ov.grid.ends - lo, 250) // 10)
    np.testing.assert_array_equal(forward, np.minimum(hi - ov.grid.starts, 250) // 10)
    # the cap bites, so room to spare past it counts the same however much there is
    assert back.max() == 25 and np.mean(back == 25) > 0.5


def test_room_is_nothing_to_compare_without_a_local_condition():
    ov = Overlaps("ACGT" * 20, 5, 12, min_step=2)
    ov.add_condition(motif("[GC]", max_val=0))
    _, lo, hi = ov._penalties_and_ranges(10)
    assert ov._room(lo, hi, 40) is None


def test_thin_keeps_a_neighbour_that_reaches_further_the_other_way():
    # neither represents the other: one leaves more room behind it, the other ahead
    ov = Overlaps("A" * 40, 5, 12, min_step=2)
    mask = np.zeros(ov.shape, bool)
    mask[ov.grid.cell(0, 7)] = mask[ov.grid.cell(0, 8)] = True
    room = roomy(ov, **{"0_7": (10, 2), "0_8": (2, 10)})
    assert kept_overlaps(ov, ov._thin(penalties_of(mask), room)) == [(0, 7), (0, 8)]


def test_thin_drops_a_neighbour_with_no_more_room_either_way():
    ov = Overlaps("A" * 40, 5, 12, min_step=2)
    mask = np.zeros(ov.shape, bool)
    mask[ov.grid.cell(0, 7)] = mask[ov.grid.cell(0, 8)] = True
    room = roomy(ov, **{"0_7": (10, 10), "0_8": (2, 2)})
    assert kept_overlaps(ov, ov._thin(penalties_of(mask), room)) == [(0, 7)]


def test_thin_keeps_a_dearer_neighbour_that_leaves_more_room():
    """The point of thinning against the ranges: a junction that costs a penalty but
    leaves the assembly more room is not represented by a cheaper, tighter one."""
    ov = Overlaps("A" * 40, 5, 12, min_step=2)
    penalties = np.full(ov.shape, np.inf)
    penalties[ov.grid.cell(0, 7)] = 0.0        # cheap, and hemmed in
    penalties[ov.grid.cell(0, 8)] = 0.5        # dearer, with room to spare
    room = roomy(ov, **{"0_7": (2, 2), "0_8": (10, 10)})
    assert kept_overlaps(ov, ov._thin(penalties.copy(), room)) == [(0, 7), (0, 8)]
    # without the ranges to tell them apart, the cheaper one stands for both
    assert kept_overlaps(ov, ov._thin(penalties.copy())) == [(0, 7)]


def test_thin_lets_the_roomiest_overlap_of_a_neighbourhood_be_the_one_kept():
    ov = Overlaps("A" * 40, 5, 12, min_step=2)
    mask = np.zeros(ov.shape, bool)
    mask[ov.grid.cell(0, 7)] = mask[ov.grid.cell(0, 8)] = True
    # the second has more room both ways, so it is picked first and the first is dropped,
    # the other way round from the scan order a bare penalty tie would leave
    room = roomy(ov, **{"0_7": (2, 2), "0_8": (10, 10)})
    assert kept_overlaps(ov, ov._thin(penalties_of(mask), room)) == [(0, 8)]


# ------------------------------------------------------------------ candidates


def test_generate_candidates_respects_constraints_and_edges():
    seq = random_seq(200, seed=3)
    ov = Overlaps(seq, 10, 15)
    ov.add_condition(motif("[GC]", max_val=0))
    cands = ov.generate_candidates(min_edge_len=40)
    assert cands is ov.candidates
    assert list(cands) == sorted(cands)
    assert np.all(cands.extra_penalty == 0)
    pairs = list(cands)
    assert pairs[0] == (0, 0) and pairs[-1] == (len(seq), len(seq))
    assert cands.n_overlaps > 0, "expected some candidates with a single-base motif"
    for s, e in pairs[1:-1]:
        assert 10 <= e - s <= 15
        assert e >= 40 and len(seq) - s >= 40
        assert seq[s] in "GC" and seq[e - 1] in "GC"
    expected = np.isfinite(ov.feasible_penalties()) & ov.grid.edge_mask(40)
    assert cands.n_overlaps == expected.sum()


def test_generate_candidates_empty():
    ov = Overlaps("A" * 100, 10, 15)
    ov.add_condition(motif("GC", max_val=0))
    cands = ov.generate_candidates(min_edge_len=31)
    assert cands.n_overlaps == 0 and list(cands) == [(0, 0), (100, 100)]


def test_generate_candidates_thinned():
    seq = random_seq(200, seed=4)
    plain = Overlaps(seq, 10, 15).generate_candidates(40)
    thinned = Overlaps(seq, 10, 15, min_step=4).generate_candidates(40)
    assert set(thinned) < set(plain)


# --------------------------------------------------------------------------- Fragmentor

SEG = dict(min_segment_overlap_len=20, max_segment_overlap_len=30,
           min_segment_len=100, max_segment_len=200)
FRAG = dict(min_fragment_overlap_len=10, max_fragment_overlap_len=15,
            min_fragment_len=40, max_fragment_len=80)


def test_fragmentor_segment_only():
    f = Fragmentor("acgt" * 100, **SEG)
    assert f.seq == "ACGT" * 100
    assert f.seq_len == 400
    assert f.use_fragments is False
    assert f.fragment_overlaps is None
    assert f.segment_overlaps.grid == OverlapGrid(400, 20, 30)
    assert f.segment_overlaps.seq == f.seq
    assert f.grid == OverlapGrid(400, 20, 30)
    assert f.segment_overlaps.maps is f.maps


def test_fragmentor_grid_spans_both_levels():
    f = Fragmentor("ACGT" * 100, **SEG, **FRAG)
    assert f.grid == OverlapGrid(400, 10, 30)
    assert f.maps.grid == f.grid
    assert f.segment_overlaps.maps is f.maps and f.fragment_overlaps.maps is f.maps


def test_fragmentor_grid_follows_the_lowered_max_overlap():
    with pytest.warns(UserWarning, match="Lowering it to 29"):
        f = Fragmentor("ACGT" * 100, **{**SEG, "min_segment_len": 60})
    assert f.grid == OverlapGrid(400, 20, 29)


def test_fragmentor_levels_share_one_map_per_scorer():
    seq = random_seq(400, seed=7)
    f = Fragmentor(seq, **SEG, **FRAG)
    seg_c, frag_c = motif("[GC]", max_val=0), motif("[GC]", min_val=1)
    f.add_condition(seg_c)
    f.add_condition(frag_c, fragment=True)
    assert len(f.maps) == 1
    shared = f.maps.get(BoundaryMotif("[GC]")).values
    for c, overlaps in ((seg_c, f.segment_overlaps), (frag_c, f.fragment_overlaps)):
        # the two levels' columns are disjoint here, so each view shares only with the full map
        assert np.shares_memory(c.map.values, shared)
        own = BoundaryMotif("[GC]").build_map(seq, overlaps.grid)
        np.testing.assert_array_equal(c.map.values, own.values)
    f.add_condition(motif("GC", max_val=0))
    assert len(f.maps) == 2


def test_fragmentor_warns_when_most_shared_lengths_are_unused():
    # segment overlaps 40-42 and fragment overlaps 10-11: 5 lengths used out of 10-42
    seg = {**SEG, "min_segment_overlap_len": 40, "max_segment_overlap_len": 42}
    frag = {**FRAG, "max_fragment_overlap_len": 11}
    with pytest.warns(UserWarning, match="28 of those 33 lengths are used by neither level"):
        Fragmentor("ACGT" * 100, **seg, **frag)


def test_fragmentor_with_fragments():
    f = Fragmentor("ACGT" * 100, **SEG, **FRAG, min_step=3)
    assert f.use_fragments is True
    assert f.fragment_overlaps.grid == OverlapGrid(400, 10, 15)
    assert f.fragment_overlaps.min_step == 3
    assert f.segment_overlaps.min_step == 3


@pytest.mark.parametrize("missing", list(FRAG))
def test_fragmentor_partial_fragment_params(missing):
    partial = {k: v for k, v in FRAG.items() if k != missing}
    with pytest.raises(ValueError, match="all set or all None"):
        Fragmentor("ACGT" * 100, **SEG, **partial)


@pytest.mark.parametrize(
    "override,match",
    [
        ({"min_segment_overlap_len": 2.0}, "must be int"),
        ({"min_segment_overlap_len": True}, "must be int"),
        ({"min_segment_overlap_len": 0}, "must be positive"),
        ({"min_segment_overlap_len": 31}, r"min_segment_overlap_len \(31\) > max"),
        ({"min_segment_len": 61, "max_segment_len": 61}, "max_segment_len"),
        ({"max_segment_len": 99}, "max_segment_len"),
    ],
)
def test_fragmentor_segment_length_validation(override, match):
    with pytest.raises(ValueError, match=match):
        Fragmentor("ACGT" * 100, **{**SEG, **override})


def test_fragmentor_minimal_valid_lengths():
    Fragmentor("ACGT" * 100, **{**SEG, "min_segment_len": 61, "max_segment_len": 62})


@pytest.mark.parametrize(
    "override,match",
    [
        ({"min_fragment_overlap_len": -1}, "must be positive"),
        ({"max_fragment_len": 40}, "max_fragment_len"),
    ],
)
def test_fragmentor_fragment_length_validation(override, match):
    with pytest.raises(ValueError, match=match):
        Fragmentor("ACGT" * 100, **SEG, **{**FRAG, **override})


def test_fragmentor_add_condition_routing():
    f = Fragmentor("ACGT" * 100, **SEG, **FRAG)
    seg_c, frag_c = motif(max_val=0), motif(max_val=0)
    f.add_condition(seg_c)
    f.add_condition(frag_c, fragment=True)
    assert f.segment_overlaps.constraints == [seg_c]
    assert f.fragment_overlaps.constraints == [frag_c]
    assert seg_c.grid.min_len == 20 and frag_c.grid.min_len == 10


def test_fragmentor_same_condition_on_both_levels_is_rejected():
    f = Fragmentor("ACGT" * 100, **SEG, **FRAG)
    c = motif(max_val=0)
    f.add_condition(c)
    with pytest.raises(ValueError, match="already bound"):
        f.add_condition(c, fragment=True)


def test_fragmentor_fragment_condition_without_fragment_level():
    f = Fragmentor("ACGT" * 100, **SEG)
    with pytest.raises(ValueError, match="no fragment level"):
        f.add_condition(motif(max_val=0), fragment=True)


@pytest.mark.parametrize("n", [1, 16, 99])
def test_fragmentor_rejects_too_short_sequence(n):
    with pytest.raises(ValueError, match="shorter than min_segment_len"):
        Fragmentor("A" * n, **SEG)


def test_fragmentor_accepts_sequence_exactly_min_segment_len():
    f = Fragmentor("A" * SEG["min_segment_len"], **SEG)
    assert f.seq_len == SEG["min_segment_len"]


def test_fragmentor_rejects_non_acgt_sequence():
    with pytest.raises(ValueError, match="outside ACGT"):
        Fragmentor("ACGN" * 100, **SEG)


@pytest.mark.parametrize("step", [0, -3])
def test_fragmentor_rejects_non_positive_min_step(step):
    with pytest.raises(ValueError, match="min_step must be positive"):
        Fragmentor("ACGT" * 100, **SEG, min_step=step)


def test_fragmentor_min_step_one_disables_thinning():
    f = Fragmentor("ACGT" * 100, **SEG, min_step=1)
    assert f.segment_overlaps.min_step is None


def test_fragmentor_rejects_a_non_int_min_step():
    with pytest.raises(TypeError, match="min_step"):
        Fragmentor("ACGT" * 100, **SEG, min_step=2.5)


def test_fragmentor_levels_change_their_min_step_separately():
    f = Fragmentor("ACGT" * 100, **SEG, **FRAG, min_step=3)
    f.fragment_overlaps.min_step = 5
    assert (f.segment_overlaps.min_step, f.fragment_overlaps.min_step) == (3, 5)


@pytest.mark.parametrize(
    "override,match",
    [
        ({"min_fragment_len": 150, "max_fragment_len": 180},
         r"min_fragment_len \(150\) must be <= min_segment_len"),
    ],
)
def test_fragmentor_fragment_min_len_must_fit_inside_segment(override, match):
    with pytest.raises(ValueError, match=match):
        Fragmentor("ACGT" * 100, **SEG, **{**FRAG, **override})


# ------------------------------------------------- the smaller element's max is clamped


def overlap_bounds(overlaps):
    return overlaps.grid.min_len, overlaps.grid.max_len


@pytest.mark.parametrize(
    "min_segment_len,expected_max_overlap",
    [
        (60, 29),   # 2 * 30 == 60, so the longest overlap is 29
        (61, 30),   # exactly at the limit: nothing to lower
        (41, 20),   # lowered right down to min_segment_overlap_len
    ],
)
def test_segment_overlap_max_clamped_to_fit_segment(min_segment_len, expected_max_overlap):
    params = {**SEG, "min_segment_len": min_segment_len}
    if expected_max_overlap == SEG["max_segment_overlap_len"]:
        f = Fragmentor("ACGT" * 100, **params)
    else:
        with pytest.warns(UserWarning, match="Lowering it to"):
            f = Fragmentor("ACGT" * 100, **params)
    assert overlap_bounds(f.segment_overlaps) == (SEG["min_segment_overlap_len"], expected_max_overlap)
    assert min_segment_len > 2 * f.segment_overlaps.grid.max_len


def test_fragment_overlap_max_clamped_to_fit_fragment():
    with pytest.warns(UserWarning, match=r"max_fragment_overlap_len \(15\) is too long"):
        f = Fragmentor("ACGT" * 100, **SEG, **{**FRAG, "min_fragment_len": 30})
    assert overlap_bounds(f.fragment_overlaps) == (10, 14)
    assert overlap_bounds(f.segment_overlaps) == (20, 30)  # the other level is untouched


def test_max_fragment_len_clamped_to_max_segment_len():
    with pytest.warns(UserWarning, match=r"max_fragment_len \(250\) is longer than"):
        f = Fragmentor("ACGT" * 100, **SEG, **{**FRAG, "max_fragment_len": 250})
    assert f.max_fragment_len == SEG["max_segment_len"] == 200
    assert f.max_fragment_len > f.min_fragment_len  # the clamp cannot invert the range


def test_clamp_keeps_fragment_range_valid_at_the_extreme():
    """min_fragment_len == min_segment_len is the tightest the clamp can get squeezed."""
    tight = {**FRAG, "min_fragment_len": SEG["min_segment_len"], "max_fragment_len": 9999}
    with pytest.warns(UserWarning, match="Lowering it to"):
        f = Fragmentor("ACGT" * 100, **SEG, **tight)
    assert f.min_fragment_len == 100 and f.max_fragment_len == 200


@pytest.mark.parametrize(
    "params,match",
    [
        ({**SEG, "min_segment_len": 41, "min_segment_overlap_len": 21},
         r"min_segment_overlap_len \(21\) leaves no room"),
        ({**SEG, "min_segment_len": 31, "min_segment_overlap_len": 16},
         r"leaves no room in a min_segment_len \(31\) segment"),
    ],
)
def test_min_overlap_len_with_no_room_is_an_error(params, match):
    """Nothing can be lowered to rescue a minimal overlap that does not fit."""
    with pytest.raises(ValueError, match=match):
        Fragmentor("ACGT" * 100, **params)


def test_no_warning_for_consistent_lengths(recwarn):
    Fragmentor("ACGT" * 100, **SEG, **FRAG)
    assert [w for w in recwarn.list if issubclass(w.category, UserWarning)] == []


def test_fragmentor_validates_once_for_every_grid():
    """Fragmentor is the only validator, so its checks must leave both grids usable:
    max_len <= seq_len on each level, which is what the condition maps assume."""
    f = Fragmentor("ACGT" * 100, **SEG, **FRAG)
    for overlaps in (f.segment_overlaps, f.fragment_overlaps):
        assert overlaps.grid.max_len <= overlaps.grid.seq_len
        assert overlaps.grid.shape[0] > 0 and overlaps.grid.shape[1] > 0


# --------------------------------------------------------------------------- gap check


@dataclass(frozen=True)
class BlockRegion(AbstractScorer):
    """Scores 1 every overlap that touches [a, b), 0 the rest."""
    a: int
    b: int

    def _fill(self, seq, grid, values):
        values[:] = (grid.starts < self.b) & (grid.ends > self.a)
        return 0.0, 1.0


def block(a, b) -> Condition:
    """Rejects every overlap that touches [a, b)."""
    return Condition(BlockRegion(a, b), max_val=0.5)


@pytest.mark.parametrize("a", [300, 500])
def test_chop_reports_unbridgeable_gap(a):
    # SEG: the shortest crossing opens on a 20 bp overlap ending at a and closes on a
    # 20 bp one starting at a + 161, so it is 161 + 2 * 20 = 201 bp, one over 200
    f = Fragmentor(random_seq(1000), **SEG)
    f.add_condition(block(a, a + 161))
    with pytest.raises(GapError, match="add candidate overlaps manually") as info:
        f.chop()
    assert info.value.gaps == [(a - 20, a + 181)]
    assert f"[{a - 20}, {a + 181}): 201 bp" in str(info.value)
    assert isinstance(info.value, NoAssemblyError)


def test_chop_bridges_gap_just_under_the_limit():
    f = Fragmentor(random_seq(1000), **SEG)
    f.add_condition(block(500, 660))
    asm = f.chop()
    assert asm.segments[0][0] == 0 and asm.segments[-1][1] == 1000


def test_chop_reports_whole_sequence_without_candidates():
    f = Fragmentor(random_seq(1000), **SEG)
    f.add_condition(const(fill=1.0, max_val=0.5))
    with pytest.raises(GapError) as info:
        f.chop()
    assert info.value.gaps == [(0, 1000)]


def test_gap_lengths_include_the_edges():
    ov = Overlaps("A" * 100, 5, 8)
    ov.candidates = Candidates(100, [30], [36])
    assert ov.gap_lengths().tolist() == [36, 70]
    assert ov.get_gapped_regions(1) == [(0, 36), (30, 100)]
    assert ov.get_gapped_regions(50) == [(30, 100)]


def test_gap_lengths_with_unsorted_ends():
    # B starts before C but ends after it, so the split between A and B is crossed
    # most cheaply by A -> C (75 bp), not A -> B (90 bp)
    ov = Overlaps("A" * 1000, 15, 40)
    ov.candidates = Candidates(1000, [100, 150, 155], [130, 190, 175])
    assert ov.gap_lengths().tolist() == [130, 75, 25, 845]
    assert ov.get_gapped_regions(76) == [(0, 130), (155, 1000)]


def test_gap_check_allows_a_gap_of_exactly_max_len():
    # every crossing is exactly max_segment_len (200), which a segment may be
    f = Fragmentor("A" * 1000, **SEG)
    f.segment_overlaps.candidates = Candidates(1000, [80, 260, 440, 620, 800],
                                               [100, 280, 460, 640, 820])
    f.gap_check()
    f.segment_overlaps.candidates = Candidates(1000, [80, 260, 441, 620, 800],
                                               [100, 280, 461, 640, 820])
    with pytest.raises(GapError) as info:
        f.gap_check()
    assert info.value.gaps == [(260, 461)]


def test_gap_lengths_without_candidates():
    ov = Overlaps("A" * 100, 5, 8)
    ov.candidates = Candidates(100)
    assert ov.gap_lengths().tolist() == [100]
    assert ov.get_gapped_regions(1) == [(0, 100)]
    assert ov.get_gapped_regions(101) == []


def test_chop_short_sequence_needs_no_candidates():
    f = Fragmentor(random_seq(150), **SEG)
    f.add_condition(const(fill=1.0, max_val=0.5))
    assert f.chop().segments == [(0, 150)]


# --------------------------------------------------------------------------- Candidates


def test_candidates_sorted_by_start_then_end():
    c = Candidates(100, [5, 1, 5, 3], [9, 4, 7, 8], [0.5, 0.1, 0.2, 0.3])
    assert list(c) == [(0, 0), (1, 4), (3, 8), (5, 7), (5, 9), (100, 100)]
    # moved with their overlaps
    assert c.extra_penalty.tolist() == [0.0, 0.1, 0.3, 0.2, 0.5, 0.0]


def test_candidates_default_and_scalar_penalty():
    assert Candidates(100, [1, 2], [5, 6]).extra_penalty.tolist() == [0.0] * 4
    assert Candidates(100, [1, 2], [5, 6], 2.0).extra_penalty.tolist() == [0.0, 2.0, 2.0, 0.0]


def test_candidates_empty():
    c = Candidates(100)
    assert c.n_overlaps == 0 and list(c) == [(0, 0), (100, 100)]


def test_candidates_add_keeps_order():
    c = Candidates(100, [10, 30], [20, 40])
    c.add(25, 35, extra_penalty=1.0)
    c.add([0, 10, 90], [15, 18, 100])
    assert list(c) == [(0, 0), (0, 15), (10, 18), (10, 20), (25, 35), (30, 40), (90, 100),
                       (100, 100)]
    assert c.extra_penalty.tolist() == [0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0]


def test_candidates_add_skips_duplicates_by_default():
    c = Candidates(100, [10], [20], 1.0)
    c.add([10, 12], [20, 22], 5.0)
    assert list(c)[1:-1] == [(10, 20), (12, 22)]
    assert c.extra_penalty.tolist()[1:-1] == [1.0, 5.0]


def test_candidates_add_updates_duplicates():
    c = Candidates(100, [10], [20], 1.0)
    c.add([10, 12], [20, 22], 5.0, skip_duplicates=False)
    assert list(c)[1:-1] == [(10, 20), (12, 22)]
    assert c.extra_penalty.tolist()[1:-1] == [5.0, 5.0]


@pytest.mark.parametrize("skip,expected", [(True, 1.0), (False, 3.0)])
def test_candidates_duplicates_within_a_batch(skip, expected):
    c = Candidates(100)
    c.add([7, 7, 7], [9, 9, 9], [1.0, 2.0, 3.0], skip_duplicates=skip)
    assert list(c)[1:-1] == [(7, 9)]
    assert c.extra_penalty.tolist()[1:-1] == [expected]


def test_candidates_arrays_are_read_only():
    c = Candidates(100, [1], [5])
    for arr in (c.starts, c.ends, c.extra_penalty):
        with pytest.raises(ValueError):
            arr[0] = 0


@pytest.mark.parametrize(
    "args,match",
    [
        (([1, 2], [5]), "equal length"),
        (([5], [5]), "start < end"),
        (([-1], [5]), "start < end"),
        (([90], [101]), "end <= seq_len"),
        (([0], [0]), "start < end"),  # sentinels cannot be added
        (([1, 2], [5, 6], [1.0, 2.0, 3.0]), "extra_penalty"),
    ],
)
def test_candidates_rejects_bad_input(args, match):
    with pytest.raises(ValueError, match=match):
        Candidates(100, *args)


def test_candidates_remove():
    c = Candidates(100, [10, 20, 30], [16, 26, 36], [0.5, 1.0, 1.5])
    c.remove([20], [26])
    assert list(c) == [(0, 0), (10, 16), (30, 36), (100, 100)]
    assert c.extra_penalty.tolist() == [0.0, 0.5, 1.5, 0.0]
    assert not any(arr.flags.writeable for arr in (c.starts, c.ends, c.extra_penalty))


def test_candidates_remove_of_a_missing_one_raises_and_removes_nothing():
    c = Candidates(100, [10, 20], [16, 26])
    with pytest.raises(KeyError, match=r"\(20, 27\)"):
        c.remove([10, 20], [16, 27])
    assert list(c)[1:-1] == [(10, 16), (20, 26)]
    c.remove([10, 20], [16, 27], missing_ok=True)
    assert list(c)[1:-1] == [(20, 26)]


@pytest.mark.parametrize("pair", [(0, 0), (100, 100)])
def test_candidates_remove_cannot_take_the_sentinels(pair):
    c = Candidates(100, [10], [16])
    with pytest.raises(ValueError, match="start < end"):
        c.remove(*pair)
    assert len(c) == 3


def test_chop_keeps_existing_candidates():
    f = Fragmentor(random_seq(1000), **SEG)
    f.generate_candidates()
    f.segment_overlaps.candidates.add(500, 525, extra_penalty=1.0)
    f.chop()
    assert (500, 525) in set(f.segment_overlaps.candidates)


# --------------------------------------------------------------------------- names and bookkeeping


def test_constraints_and_objectives_follow_the_conditions():
    ov = Overlaps("A" * 30, 4, 7)
    both, only_opt = const(max_val=0.5, opt_val=0.0), const(opt_val=0.0)
    ov.add_condition(both)
    ov.add_condition(only_opt)
    assert ov.conditions == [both, only_opt]
    assert ov.constraints == [both]
    assert ov.objectives == [both, only_opt]


def test_get_condition_by_name():
    f = Fragmentor("ACGT" * 100, **SEG, **FRAG)
    gc, at = motif("GC", max_val=0, name="gc"), motif("AT", max_val=0, name="at")
    f.add_condition(gc)
    f.add_condition(at, fragment=True)
    assert f.get_condition("gc") is gc
    assert f.get_condition("at", fragment=True) is at
    with pytest.raises(KeyError, match=r"No condition named 'at'.*\['gc'\]"):
        f.get_condition("at")


def test_get_condition_without_fragment_level():
    with pytest.raises(ValueError, match="no fragment level"):
        Fragmentor("ACGT" * 100, **SEG).get_condition("gc", fragment=True)


def test_duplicate_name_on_a_level_is_rejected_before_binding():
    ov = Overlaps("A" * 30, 4, 7)
    ov.add_condition(motif("GC", max_val=0, name="x"))
    dup = motif("AT", max_val=0, name="x")
    with pytest.raises(ValueError, match="already a condition named 'x'"):
        ov.add_condition(dup)
    assert dup.map is None and len(ov.conditions) == 1


def test_same_name_on_both_levels_is_fine():
    f = Fragmentor("ACGT" * 100, **SEG, **FRAG)
    f.add_condition(motif(max_val=0, name="gc"))
    f.add_condition(motif(max_val=0, name="gc"), fragment=True)


def test_conditions_on_an_equal_scorer_share_the_map_and_all_apply():
    ov = Overlaps("A" * 60, 4, 7)
    fill = np.random.default_rng(2).random(ov.shape).astype(np.float16)
    scorer = ConstScorer(fill)
    first = Condition(scorer, max_val=0.3, start=0, end=40)
    second = Condition(scorer, max_val=0.6, start=30)
    ov.add_condition(first)
    ov.add_condition(second)
    assert first.map.values.base is second.map.values.base  # one map in the store
    assert len(ov.maps) == 1
    np.testing.assert_array_equal(ov.feasible_penalties(), first.feasible() + second.feasible())


def test_label_is_the_name_or_the_scorer_class():
    assert motif(max_val=0).label == "BoundaryMotif"
    assert motif(max_val=0, name="gc").label == "gc"


@pytest.fixture
def plt():
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    yield plt
    plt.close("all")


def plotted_overlaps():
    ov = Overlaps(random_seq(60), 5, 8)
    ov.add_condition(motif("GC", max_val=0, name="gc"))
    ov.add_condition(motif("AT", max_val=0))
    ov.add_condition(motif("CC", opt_val=0, name="cc"))  # objective only
    return ov


def test_overlaps_plot_rows_all_constraints_by_default(plt):
    axes = plotted_overlaps().plot_rows()
    assert [ax.get_title() for ax in axes] == ["[0] gc", "[1] BoundaryMotif"]


def test_overlaps_plot_rows_by_name_and_index(plt):
    axes = plotted_overlaps().plot_rows(["cc", 1])
    assert [ax.get_title() for ax in axes] == ["cc", "[1] BoundaryMotif"]


def test_overlaps_plot_rows_unknown_name(plt):
    with pytest.raises(KeyError, match="No condition named 'nope'"):
        plotted_overlaps().plot_rows("nope")


def test_fragmentor_plot_rows_by_name(plt):
    f = Fragmentor(random_seq(400), **SEG, **FRAG)
    f.add_condition(motif("GC", max_val=0, name="gc"), fragment=True)
    axes = f.plot_rows(fragment=True, indices="gc", a=0, b=50)
    assert [ax.get_title() for ax in axes] == ["gc"]


# --------------------------------------------------------------------------- updates and staleness


def test_candidates_stale_tracks_the_conditions():
    ov = Overlaps(random_seq(200, seed=3), 10, 15)
    c = motif("[GC]", max_val=0)
    ov.add_condition(c)
    assert ov.candidates_stale                 # none yet
    ov.generate_candidates(40)
    assert not ov.candidates_stale
    c.max_val = 0                              # no change
    assert not ov.candidates_stale
    c.max_val = 1
    assert ov.candidates_stale
    ov.generate_candidates(40)
    assert not ov.candidates_stale
    ov.add_condition(motif("AT", opt_val=0))   # a new condition, even an objective
    assert ov.candidates_stale


def test_directly_assigned_candidates_are_never_stale():
    ov = Overlaps("A" * 100, 5, 8)
    c = motif("A", max_val=0)
    ov.add_condition(c)
    ov.generate_candidates(20)
    ov.candidates = Candidates(100, [30], [36])
    c.max_val = 1
    assert not ov.candidates_stale


def test_update_changes_the_feasible_candidates():
    ov = Overlaps(random_seq(200, seed=3), 10, 15)
    c = motif("[GC]", max_val=0)
    ov.add_condition(c)
    strict = set(ov.generate_candidates(40))
    c.max_val = 1  # every overlap passes
    loose = set(ov.generate_candidates(40))
    assert strict < loose
    assert len(loose) - 2 == ov.grid.edge_mask(40).sum()


def test_area_limits_a_condition_on_the_level():
    ov = Overlaps("A" * 60, 4, 7)
    ov.add_condition(const(fill=np.ones(ov.shape), max_val=0.5, start=20, end=40))
    inside = (ov.grid.starts >= 20) & (ov.grid.ends <= 40)
    np.testing.assert_array_equal(ov.feasible_penalties(), np.where(inside, np.inf, 0.0))
    s, e = zip(*list(ov.generate_candidates(10))[1:-1])
    assert not any(20 <= a and b <= 40 for a, b in zip(s, e))


def test_area_changes_make_the_candidates_stale():
    ov = Overlaps("A" * 60, 4, 7)
    c = const(fill=np.ones(ov.shape), max_val=0.5, start=20, end=40)
    ov.add_condition(c)
    before = set(ov.generate_candidates(10))
    c.start = 30
    assert ov.candidates_stale
    after = set(ov.generate_candidates(10))
    assert before < after


def test_fragment_level_cuts_the_area_back_to_its_sequence():
    seq = random_seq(300)
    ov = Overlaps(seq, 10, 15)
    c = motif("GC", max_val=0, end=400)
    with pytest.warns(UserWarning, match="past the sequence end"):
        ov.add_condition(c)
    assert c.end == 300 and c in ov.conditions


def test_update_moves_a_condition_between_constraints_and_objectives():
    ov = Overlaps("A" * 30, 4, 7)
    c = motif("A", max_val=0)
    ov.add_condition(c)
    c.update(max_val=None, opt_val=0)
    assert ov.constraints == [] and ov.objectives == [c]


def test_chop_regenerates_after_an_update():
    f = Fragmentor(random_seq(1000), **SEG)
    c = block(500, 661)
    f.add_condition(c)
    with pytest.raises(GapError):
        f.chop()
    c.max_val = 1.0  # the blocked overlaps score 1, so now they pass
    asm = f.chop()
    assert asm.segments[0][0] == 0 and asm.segments[-1][1] == 1000


def test_gap_check_generates_missing_candidates():
    f = Fragmentor(random_seq(1000), **SEG)
    f.add_condition(block(500, 661))
    assert f.segment_overlaps.candidates is None
    with pytest.raises(GapError):
        f.gap_check()
    assert f.segment_overlaps.candidates is not None


# overlaps 20 bp long, every 170 bp: segments of 190 bp, the last one 150
MANUAL_STARTS = [170, 340, 510, 680, 850]
MANUAL_ENDS = [190, 360, 530, 700, 870]


def test_hand_added_candidates_before_generation_are_used():
    f = Fragmentor(random_seq(1000), **SEG)
    f.add_condition(const(fill=1.0, max_val=0.5))  # rejects every overlap
    f.add_candidates(MANUAL_STARTS, MANUAL_ENDS)
    asm = f.chop()
    assert asm.overlaps == list(zip(MANUAL_STARTS, MANUAL_ENDS))


def test_hand_added_candidates_survive_regeneration():
    f = Fragmentor(random_seq(1000), **SEG)
    c = const(fill=1.0, max_val=0.5)
    f.add_condition(c)
    f.generate_candidates()
    f.add_candidates(MANUAL_STARTS, MANUAL_ENDS, extra_penalty=0.25)
    c.max_val = 0.75  # still rejects everything, but the candidates are now stale
    asm = f.chop()
    assert asm.overlaps == list(zip(MANUAL_STARTS, MANUAL_ENDS))
    cands = f.segment_overlaps.candidates
    assert cands.n_overlaps == 5 and np.all(cands.extra_penalty[1:-1] == 0.25)


def test_hand_added_candidate_replaces_a_generated_one():
    ov = Overlaps(random_seq(200, seed=3), 10, 15)
    ov.add_condition(motif("[GC]", max_val=0))
    s, e = list(ov.generate_candidates(40))[1]
    n = ov.candidates.n_overlaps
    ov.add_candidates(s, e, extra_penalty=0.5)
    assert ov.candidates.n_overlaps == n and ov.candidates.extra_penalty[1] == 0.5
    ov.generate_candidates(40)
    assert ov.candidates.n_overlaps == n and ov.candidates.extra_penalty[1] == 0.5


def test_a_later_hand_added_candidate_replaces_an_earlier_one():
    ov = Overlaps("A" * 100, 5, 8)
    ov.add_condition(const(fill=1.0, max_val=0.5))  # rejects every overlap
    ov.add_candidates(30, 36, extra_penalty=0.1)
    ov.add_candidates(30, 36, extra_penalty=0.9)
    assert ov.manual.extra_penalty.tolist() == [0.0, 0.9, 0.0]
    assert ov.generate_candidates(20).extra_penalty.tolist() == [0.0, 0.9, 0.0]


def test_removed_hand_added_candidates_leave_manual_and_the_candidates_for_good():
    f = Fragmentor(random_seq(1000), **SEG)
    f.add_condition(const(fill=1.0, max_val=0.5))  # rejects every overlap
    f.add_candidates(MANUAL_STARTS, MANUAL_ENDS)
    f.generate_candidates()
    f.remove_candidates(MANUAL_STARTS[:2], MANUAL_ENDS[:2])
    ov, kept = f.segment_overlaps, list(zip(MANUAL_STARTS[2:], MANUAL_ENDS[2:]))
    assert list(ov.manual)[1:-1] == kept
    assert list(ov.candidates)[1:-1] == kept
    assert not ov.candidates_stale
    assert list(f.generate_candidates())[1:-1] == kept


def test_removing_a_hand_added_candidate_restores_the_generated_one_it_replaced():
    ov = Overlaps(random_seq(200, seed=3), 10, 15)
    ov.add_condition(motif("[GC]", max_val=0))
    generated = list(ov.generate_candidates(40))
    s, e = generated[1]
    ov.add_candidates(s, e, extra_penalty=0.5)
    ov.add_candidates(30, 36, extra_penalty=0.25)  # 6 bp: not a length the level generates
    ov.remove_candidates(s, e)
    assert list(ov.candidates) == sorted(generated + [(30, 36)])
    penalty = dict(zip(ov.candidates, ov.candidates.extra_penalty.tolist()))
    assert penalty[(s, e)] == 0.0 and penalty[(30, 36)] == 0.25
    assert list(ov.manual)[1:-1] == [(30, 36)]
    assert not ov.candidates_stale


def test_remove_candidates_refuses_what_was_not_added_by_hand_and_changes_nothing():
    ov = Overlaps(random_seq(200, seed=3), 10, 15)
    ov.add_condition(motif("[GC]", max_val=0))
    ov.generate_candidates(40)
    ov.add_candidates(30, 36)
    s, e = next(p for p in list(ov.candidates)[1:-1] if p != (30, 36))  # a generated one
    before = list(ov.candidates)
    with pytest.raises(KeyError, match="No candidate"):
        ov.remove_candidates([30, s], [36, e])
    assert list(ov.candidates) == before and list(ov.manual)[1:-1] == [(30, 36)]


def test_remove_candidates_before_any_generation_changes_only_manual():
    ov = Overlaps("A" * 100, 5, 8)
    ov.add_candidates([30, 50], [36, 56])
    ov.remove_candidates(30, 36)
    assert ov.candidates is None and list(ov.manual)[1:-1] == [(50, 56)]


def test_remove_candidates_from_directly_assigned_candidates():
    ov = Overlaps("A" * 100, 5, 8)
    ov.add_candidates([30, 50], [36, 56])
    ov.candidates = Candidates(100, [30, 70], [36, 76])  # taken as given: (50, 56) is not in it
    ov.remove_candidates([30, 50], [36, 56])
    assert list(ov.candidates)[1:-1] == [(70, 76)] and ov.manual.n_overlaps == 0


# ------------------------------------------------------------------ relaxed constraints


def test_thin_keeps_the_smaller_penalty_of_two_neighbours():
    # (0, 7) comes first in the grid, but (1, 7) passes outright and wins
    ov = Overlaps("A" * 40, 5, 12, min_step=2)
    penalties = np.full(ov.shape, np.inf)
    penalties[ov.grid.cell(0, 7)] = 1.0
    penalties[ov.grid.cell(1, 7)] = 0.0
    assert kept_overlaps(ov, ov._thin(penalties)) == [(1, 7)]


def test_generated_candidates_carry_the_relaxed_penalties():
    ov = Overlaps(random_seq(200, seed=4), 10, 15)
    fill = np.random.default_rng(4).random(ov.shape).astype(np.float16)
    c = const(fill=fill, max_val=0.3)
    ov.add_condition(c)
    c.add_relaxed(max_val=0.6, extra_penalty=2.0)
    assert ov.candidates_stale
    cands = ov.generate_candidates(40)
    penalty = c.feasible()
    for (s, e), p in zip(list(cands)[1:-1], cands.extra_penalty[1:-1]):
        assert p == penalty[ov.grid.cell(s, e)]
    assert set(cands.extra_penalty[1:-1].tolist()) == {0.0, 2.0}


def test_generated_candidates_carry_the_objective_penalties_rounded():
    ov = Overlaps(random_seq(200, seed=4), 10, 15)
    fill = np.random.default_rng(4).random(ov.shape).astype(np.float16)
    c = const(fill=fill, opt_val=0.0)
    ov.add_condition(c)
    cands = ov.generate_candidates(40)
    penalty = c.feasible()
    got = cands.extra_penalty[1:-1]
    for (s, e), p in zip(list(cands)[1:-1], got):
        assert p == np.round(penalty[ov.grid.cell(s, e)], 1)
    assert len(set(got.tolist())) > 2  # the objective spreads them over several values


def objective_on(ov, scores: dict) -> Condition:
    """An objective at 0 scoring the given overlaps as given; every other score is NaN, so
    every other overlap is forbidden."""
    fill = np.full(ov.shape, np.nan)
    for (s, e), v in scores.items():
        fill[ov.grid.cell(s, e)] = v
    c = const(fill=fill.astype(np.float16), opt_val=0.0)
    ov.add_condition(c)
    return c


def test_thinning_keeps_the_overlap_closer_to_the_optimum():
    # (0, 7) comes first in the grid, but (1, 7) is closer to the objective's optimum
    ov = Overlaps("A" * 40, 5, 12, min_step=2)
    objective_on(ov, {(0, 7): 0.5, (1, 7): 0.0})
    assert list(ov.generate_candidates(5))[1:-1] == [(1, 7)]


def test_thinning_takes_penalties_within_the_rounding_as_equal():
    # 0.04 rounds to 0, so the two tie and the first one in the grid is kept
    ov = Overlaps("A" * 40, 5, 12, min_step=2)
    objective_on(ov, {(0, 7): 0.04, (1, 7): 0.0})
    cands = ov.generate_candidates(5)
    assert list(cands)[1:-1] == [(0, 7)] and cands.extra_penalty[1] == 0.0


def test_chop_counts_a_fragment_as_the_edge_price():
    assert EDGE_PRICE == 1.0
    f = Fragmentor(random_seq(1000), **SEG)
    f.add_condition(const(fill=1.0, max_val=0.5))  # rejects every overlap
    f.add_candidates(MANUAL_STARTS, MANUAL_ENDS)
    asm = f.chop()
    # one segment per hand-added overlap plus the one closing the sequence, no penalties
    assert len(asm) == 6 and asm.cost == 6 * EDGE_PRICE


def test_add_relaxed_makes_the_candidates_stale():
    ov = Overlaps(random_seq(200, seed=4), 10, 15)
    c = motif("[GC]", max_val=0)
    ov.add_condition(c)
    ov.generate_candidates(40)
    assert not ov.candidates_stale
    c.add_relaxed(max_val=1, extra_penalty=1.0)
    assert ov.candidates_stale


@pytest.mark.parametrize("penalty,through_b", [(0.5, True), (1.5, False)])
def test_chop_weighs_penalties_against_extra_fragments(penalty, through_b):
    # 0 -> B -> end is 2 segments plus B's penalty; 0 -> A1 -> A2 -> end is 3 segments
    f = Fragmentor(random_seq(300, seed=2), min_segment_overlap_len=5,
                   max_segment_overlap_len=12, min_segment_len=40, max_segment_len=160)
    f.add_condition(const(fill=1.0, max_val=0.5))  # rejects every generated overlap
    f.add_candidates([90, 140, 190], [100, 150, 200], extra_penalty=[0.0, penalty, 0.0])
    asm = f.chop()
    assert asm.overlaps == ([(140, 150)] if through_b else [(90, 100), (190, 200)])
    assert asm.cost == (2 + penalty if through_b else 3)


def test_chop_bridges_a_gap_with_a_local_relaxation():
    f = Fragmentor(random_seq(1000), **SEG)
    c = block(300, 461)  # one bp too long to bridge, see test_chop_reports_unbridgeable_gap
    f.add_condition(c)
    with pytest.raises(GapError):
        f.chop()
    c.add_relaxed(max_val=1.0, extra_penalty=10.0, start=250, end=520)
    asm = f.chop()
    assert asm.segments[0][0] == 0 and asm.segments[-1][1] == 1000
    penalised = [(s, e) for s, e in asm.overlaps if s < 461 and e > 300]
    assert len(penalised) == 1  # it pays for the relaxation once, not more
    assert all(250 <= s and e <= 520 for s, e in penalised)


def test_remove_relaxed_makes_the_candidates_stale_and_reopens_the_gap():
    f = Fragmentor(random_seq(1000), **SEG)
    c = block(300, 461)
    f.add_condition(c)
    rid = c.add_relaxed(max_val=1.0, extra_penalty=10.0, start=250, end=520)
    f.chop()
    c.remove_relaxed(rid)
    assert f.segment_overlaps.candidates_stale
    with pytest.raises(GapError):
        f.chop()


# --------------------------------------------------------- local conditions and ranges


def planted(n=1200, at=600, length=40, copy_at=660, seed=0) -> str:
    """A random sequence with one stretch repeated, so its k-mers have a copy nearby."""
    seq = list(random_seq(n, seed=seed))
    seq[copy_at:copy_at + length] = seq[at:at + length]
    return "".join(seq)


def local(max_range=400, kmer=8, **thresholds) -> Condition:
    return Condition(LocalHomology(max_range=max_range, kmer=kmer), **thresholds)


def test_candidates_keep_the_whole_sequence_as_their_range_by_default():
    c = Candidates(100, [10, 20], [15, 28])
    np.testing.assert_array_equal(c.range_start, [0, 0, 0, 0])
    np.testing.assert_array_equal(c.range_end, [100, 100, 100, 100])


def test_candidates_keep_one_overlap_under_several_readings():
    c = Candidates(100, [20], [28], 0.0, 5, 40)
    c.add([20], [28], 0.5, 0, 100)                   # dearer, wider: a second offer
    assert list(c) == [(0, 0), (20, 28), (20, 28), (100, 100)]
    np.testing.assert_array_equal(c.extra_penalty, [0.0, 0.5, 0.0, 0.0])
    np.testing.assert_array_equal(c.range_start, [0, 0, 5, 0])   # readings sorted by range
    c.add([20], [28], 9.0, 5, 40)                    # the same reading again: ignored
    assert len(c) == 4 and 9.0 not in c.extra_penalty.tolist()


def test_a_hand_added_overlap_replaces_every_reading_of_it():
    ov = Overlaps("ACGT" * 50, 8, 10)
    ov.candidates = Candidates(200, [20, 20], [28, 28], [0.0, 0.5], [5, 0], [40, 200])
    ov.add_candidates([20], [28], extra_penalty=2.0)
    assert list(ov.candidates) == [(0, 0), (20, 28), (200, 200)]
    assert ov.candidates.extra_penalty[1] == 2.0
    np.testing.assert_array_equal(ov.candidates.range_start, [0, 0, 0])


def test_candidates_take_a_range_per_entry_or_one_for_all():
    c = Candidates(100, [10, 20], [15, 28], 0.0, [5, 12], [40, 60])
    np.testing.assert_array_equal(c.range_start, [0, 5, 12, 0])      # sentinels at the ends
    np.testing.assert_array_equal(c.range_end, [100, 40, 60, 100])
    c.add([30, 40], [35, 45], 0.0, 7, 80)
    np.testing.assert_array_equal(c.range_start, [0, 5, 12, 7, 7, 0])
    np.testing.assert_array_equal(c.range_end, [100, 40, 60, 80, 80, 100])


def test_candidates_reject_a_range_of_the_wrong_length():
    with pytest.raises(ValueError, match="range_start must be a scalar or have 2 values"):
        Candidates(100, [10, 20], [15, 28], 0.0, [1, 2, 3])


def test_candidate_ranges_stay_with_their_overlap_through_add_and_remove():
    c = Candidates(100, [50, 10, 30], [55, 15, 35], [0.5, 0.25, 0.75], [40, 1, 20], [70, 30, 50])
    # add sorts every field together, so each overlap keeps its own penalty and range
    assert list(zip(c.starts.tolist(), c.range_start.tolist(), c.range_end.tolist())) == [
        (0, 0, 100), (10, 1, 30), (30, 20, 50), (50, 40, 70), (100, 0, 100)]
    c.add(20, 25, 1.0, 15, 45)
    c.remove(30, 35)
    assert list(zip(c.starts.tolist(), c.range_start.tolist(), c.range_end.tolist())) == [
        (0, 0, 100), (10, 1, 30), (20, 15, 45), (50, 40, 70), (100, 0, 100)]
    np.testing.assert_array_equal(c.extra_penalty, [0.0, 0.25, 1.0, 0.5, 0.0])


def test_candidates_replacing_a_duplicate_replaces_its_range_too():
    c = Candidates(100, 10, 20, 0.5, 5, 60)
    c.add(10, 20, 0.25, 8, 70, skip_duplicates=True)
    assert (c.range_start[1], c.range_end[1], c.extra_penalty[1]) == (5, 60, 0.5)
    c.add(10, 20, 0.25, 8, 70, skip_duplicates=False)
    assert (c.range_start[1], c.range_end[1], c.extra_penalty[1]) == (8, 70, 0.25)


def test_candidates_are_read_only_so_a_range_cannot_be_written_behind_their_back():
    c = Candidates(100, 10, 20)
    with pytest.raises(ValueError):
        c.range_start[0] = 5


def test_generated_candidates_without_a_local_condition_leave_the_range_open():
    ov = Overlaps(random_seq(200), 5, 8)
    ov.add_condition(motif("GC", max_val=0))
    c = ov.generate_candidates(20)
    assert c.n_overlaps
    np.testing.assert_array_equal(c.range_start, np.zeros(len(c)))
    np.testing.assert_array_equal(c.range_end, np.full(len(c), 200))


def test_generated_candidates_carry_the_range_of_the_local_condition():
    seq = planted()
    ov = Overlaps(seq, 20, 30)
    condition = local(max_range=400, kmer=8, max_val=0)
    ov.add_condition(condition)
    c = ov.generate_candidates(100)

    _, lo, hi = condition.applied_ranges(100)
    for start, end, got_lo, got_hi in zip(c.starts[1:-1], c.ends[1:-1],
                                          c.range_start[1:-1], c.range_end[1:-1]):
        i, j = ov.grid.cell(start, end)
        assert (got_lo, got_hi) == (lo[i, j], hi[i, j])
        assert end - got_lo >= 100 and got_hi - start >= 100   # it holds a shortest fragment
        assert got_lo <= start < end <= got_hi                 # and the overlap itself
    assert np.any(c.range_start[1:-1] > 0)                     # the repeat really bounds some


def test_two_local_conditions_intersect_their_ranges():
    # the copy is 300 bp on: far enough that an overlap on it still holds a 100 bp
    # fragment either way, so the bound is kept rather than forbidding the overlap
    seq = planted(copy_at=900)
    ov = Overlaps(seq, 20, 30)
    # the same copy, seen by one profiler and past the other's horizon
    wide, narrow = local(max_range=400, kmer=8, max_val=0), local(max_range=120, kmer=8, max_val=0)
    ov.add_condition(wide)
    ov.add_condition(narrow)
    c = ov.generate_candidates(100)
    _, wide_lo, wide_hi = wide.applied_ranges(100)
    _, narrow_lo, narrow_hi = narrow.applied_ranges(100)
    for start, end, got_lo, got_hi in zip(c.starts[1:-1], c.ends[1:-1],
                                          c.range_start[1:-1], c.range_end[1:-1]):
        i, j = ov.grid.cell(start, end)
        assert got_lo == max(wide_lo[i, j], narrow_lo[i, j])
        assert got_hi == min(wide_hi[i, j], narrow_hi[i, j])
    # not vacuous: both sides are really bounded somewhere, and only the wider profiler
    # sees the copy, so the intersection is its range and not the narrow one's
    assert np.any(c.range_start[1:-1] > 0) and np.any(c.range_end[1:-1] < len(seq))
    bounded = (wide_hi < len(seq)) & ov.grid.edge_mask(100)
    assert bounded.any() and np.all(narrow_hi[bounded] == len(seq))


def test_generated_candidates_keep_a_dearer_reading_that_widens_the_range():
    """What a relaxed local version is for, besides bringing forbidden overlaps back: where
    the main ceiling admits an overlap too, the looser one still buys a wider range, and
    paying for it may be worth a segment to the assembly. Both offers are kept."""
    seq = planted(copy_at=900)           # one copy, so tolerating it leaves nothing in reach
    ov = Overlaps(seq, 20, 30, min_step=10)
    condition = local(max_range=400, kmer=8, max_val=0)
    ov.add_condition(condition)
    strict = ov.generate_candidates(100)
    assert strict.n_overlaps == ov.n_positions          # one reading each so far

    condition.add_relaxed(max_val=1, extra_penalty=0.5)
    both = ov.generate_candidates(100)
    assert both.n_overlaps > ov.n_positions, "no overlap was read twice"

    seen = {}
    for i, (start, end) in enumerate(both):
        seen.setdefault((start, end), []).append(i)
    twice = [sorted(v, key=lambda i: both.extra_penalty[i]) for v in seen.values() if len(v) > 1]
    assert twice
    for cheap, dear in twice:
        assert both.extra_penalty[cheap] < both.extra_penalty[dear]
        # the only reason to keep the dearer one: it leaves the assembly more room
        assert (both.range_start[dear] <= both.range_start[cheap]
                and both.range_end[dear] >= both.range_end[cheap])
        assert (both.range_start[dear] < both.range_start[cheap]
                or both.range_end[dear] > both.range_end[cheap])
    # and the cheap reading of such an overlap is the one the collapsed view reports
    cheap = twice[0][0]
    start, end = int(both.starts[cheap]), int(both.ends[cheap])
    penalties, lo, hi = ov._penalties_and_ranges(100)
    i, j = ov.grid.cell(start, end)
    assert (penalties[i, j], lo[i, j], hi[i, j]) == (
        both.extra_penalty[cheap], both.range_start[cheap], both.range_end[cheap])


def test_a_local_condition_forbids_only_the_overlaps_whose_range_is_too_tight():
    seq = planted(copy_at=660)           # a copy 60 bp on: no 100 bp fragment clears it
    free, bounded = Overlaps(seq, 20, 30), Overlaps(seq, 20, 30)
    bounded.add_condition(local(max_range=400, kmer=8, max_val=0))
    kept = set(bounded.generate_candidates(100))
    dropped = [p for p in free.generate_candidates(100) if p not in kept]
    assert dropped
    # the profile itself, not applied_ranges: a forbidden overlap claims no range there
    condition = bounded.constraints[0]
    lo, hi = condition.profile.cell_ranges(condition.max_val)
    for start, end in dropped:
        i, j = bounded.grid.cell(start, end)
        assert end - lo[i, j] < 100 or hi[i, j] - start < 100


def test_relaxing_a_local_condition_brings_candidates_back_with_its_range():
    seq = planted(copy_at=660)
    ov = Overlaps(seq, 20, 30)
    condition = local(max_range=400, kmer=8, max_val=0)
    ov.add_condition(condition)
    strict = set(ov.generate_candidates(100))
    condition.add_relaxed(max_val=1, extra_penalty=0.5)
    relaxed = ov.generate_candidates(100)
    regained = [p for p in relaxed if p not in strict]
    assert regained
    penalty = dict(zip(zip(relaxed.starts.tolist(), relaxed.ends.tolist()),
                       relaxed.extra_penalty.tolist()))
    assert all(penalty[p] == 0.5 for p in regained)
    ranges = dict(zip(zip(relaxed.starts.tolist(), relaxed.ends.tolist()),
                      zip(relaxed.range_start.tolist(), relaxed.range_end.tolist())))
    for start, end in regained:                 # the wider range of the version that admitted it
        assert end - ranges[(start, end)][0] >= 100 and ranges[(start, end)][1] - start >= 100


def test_a_local_condition_makes_the_candidates_stale():
    ov = Overlaps(planted(), 20, 30)
    condition = local(max_range=400, kmer=8, max_val=0)
    ov.add_condition(condition)
    ov.generate_candidates(100)
    assert not ov.candidates_stale
    condition.max_val = 1
    assert ov.candidates_stale


def test_feasible_penalties_needs_the_shortest_edge_for_a_local_condition():
    ov = Overlaps(planted(), 20, 30)
    ov.add_condition(local(max_range=400, kmer=8, max_val=0))
    with pytest.raises(ValueError, match="needs min_edge_len"):
        ov.feasible_penalties()
    assert np.isfinite(ov.feasible_penalties(100)).any()


def test_feasible_penalties_sum_local_and_map_constraints():
    ov = Overlaps(planted(), 20, 30)
    mapped, localised = motif("GC", max_val=0), local(max_range=400, kmer=8, max_val=0)
    ov.add_condition(mapped)
    ov.add_condition(localised)
    np.testing.assert_array_equal(ov.feasible_penalties(100),
                                  mapped.feasible() + localised.feasible(100))


def test_manual_candidates_keep_their_range_through_a_regeneration():
    ov = Overlaps(planted(), 20, 30)
    ov.add_condition(local(max_range=400, kmer=8, max_val=0))
    ov.generate_candidates(100)
    ov.add_candidates(100, 125, extra_penalty=0.5, range_start=50, range_end=400)
    for _ in range(2):
        c = ov.candidates
        at = list(c).index((100, 125))
        assert (c.range_start[at], c.range_end[at], c.extra_penalty[at]) == (50, 400, 0.5)
        ov.generate_candidates(100)   # the manual overlap is merged in again, range and all


def test_a_manual_candidate_without_a_range_is_left_unconstrained():
    ov = Overlaps(planted(), 20, 30)
    ov.add_condition(local(max_range=400, kmer=8, max_val=0))
    ov.generate_candidates(100)
    ov.add_candidates(600, 625)        # inside the planted repeat, which the condition forbids
    c = ov.candidates
    at = list(c).index((600, 625))
    assert (c.range_start[at], c.range_end[at]) == (0, len(ov.seq))


def test_both_levels_share_one_profile():
    f = Fragmentor(planted(), 20, 30, 200, 600, 20, 30, 100, 300)
    profiler = LocalHomology(max_range=600, kmer=8)
    f.add_condition(Condition(profiler, max_val=0), fragment=True)
    f.add_condition(Condition(profiler, max_val=0), fragment=False)
    assert len(f.maps) == 1
    fragment, segment = f.fragment_overlaps.constraints[0], f.segment_overlaps.constraints[0]
    assert fragment.profile is not segment.profile          # a view each
    assert fragment.profile.rows is segment.profile.rows     # over the same built levels
    fragment.profile.cell_ranges(0)
    assert segment.profile.levels == [1]


def test_add_condition_warns_when_the_profiler_looks_less_far_than_a_segment():
    f = Fragmentor(planted(), 20, 30, 200, 600, 20, 30, 100, 300)
    with pytest.warns(UserWarning, match="less than max_segment_len"):
        f.add_condition(local(max_range=300, kmer=8, max_val=0), fragment=True)
    with warnings.catch_warnings():
        warnings.simplefilter("error")                      # covering the segment is enough
        f.add_condition(local(max_range=600, kmer=9, max_val=0), fragment=True)


def test_a_local_condition_runs_through_the_whole_chop():
    f = Fragmentor(planted(n=2000, at=900, copy_at=960), 20, 30, 200, 600, 20, 30, 100, 300,
                   min_step=4)
    f.add_condition(local(max_range=600, kmer=8, max_val=0), fragment=True)
    assembly = f.chop()
    assert len(assembly) and assembly.segments[0][0] == 0
    assert assembly.segments[-1][1] == 2000
    c = f.fragment_overlaps.candidates
    assert np.any(c.range_start[1:-1] > 0) or np.any(c.range_end[1:-1] < 2000)


def test_plot_rows_draws_a_local_condition_beside_a_map_one(plt):
    ov = Overlaps(planted(), 20, 30)
    ov.add_condition(motif("GC", max_val=0, name="gc"))
    ov.add_condition(local(max_range=400, kmer=8, max_val=0, name="local"))
    axes = ov.plot_rows()
    assert [ax.get_ylabel() for ax in axes] == ["score", "back  <-  reach  ->  forward"]
    assert [ax.get_title() for ax in axes] == ["[0] gc", "[1] local"]
    # the x axis is shared, and both are in sequence coordinates
    assert axes[0].get_shared_x_axes().joined(axes[0], axes[1])
    local_only = ov.plot_rows("local")
    assert len(local_only) == 1 and local_only[0].get_title() == "local"


# --------------------------------------------------------------------------- chop: two levels

# segment overlaps every 170 bp and fragment overlaps every 55 bp, in a 1000 bp sequence
TWO_LEVEL = dict(min_segment_overlap_len=20, max_segment_overlap_len=30,
                 min_segment_len=300, max_segment_len=700,
                 min_fragment_overlap_len=10, max_fragment_overlap_len=15,
                 min_fragment_len=100, max_fragment_len=200)
SEG_STARTS, SEG_ENDS = list(range(170, 900, 170)), list(range(190, 920, 170))
FRAG_STARTS, FRAG_ENDS = list(range(55, 960, 55)), list(range(65, 970, 55))


def two_level(seq_len=1000, **kwargs) -> Fragmentor:
    """A Fragmentor whose only candidates are the hand-added ones on both levels."""
    f = Fragmentor(random_seq(seq_len), **{**TWO_LEVEL, **kwargs})
    for fragment in (False, True):
        f.add_condition(const(fill=1.0, max_val=0.5), fragment=fragment)  # rejects everything
    f.add_candidates(SEG_STARTS, SEG_ENDS)
    f.add_candidates(FRAG_STARTS, FRAG_ENDS, fragment=True)
    return f


def check_assembly(asm, f) -> None:
    """Every rule chop is supposed to have honoured, read back off the assembly."""
    seq_len = len(f.seq)
    min_edge, max_edge = f._edge_lengths
    assert asm.segments[0][0] == 0 and asm.segments[-1][1] == seq_len
    assert len(asm.overlaps) == len(asm.segments) - 1
    groups = asm.fragments_by_segment
    assert sum(len(g) for g in groups) == len(asm.fragments)
    assert sum(len(g) - 1 for g in groups) == len(asm.fragment_overlaps)
    for k, ((seg_start, seg_end), group) in enumerate(zip(asm.segments, groups)):
        assert f.min_segment_len <= seg_end - seg_start <= f.max_segment_len
        assert group[0][0] == seg_start and group[-1][1] == seg_end
        if k:  # consecutive segments share the junction between them
            assert asm.overlaps[k - 1] == (seg_start, asm.segments[k - 1][1])
        for i, (start, end) in enumerate(group):
            assert min_edge <= end - start <= max_edge
            owed = ((f.segment_offset_left if i == 0 else 0)
                    + (f.segment_offset_right if i == len(group) - 1 else 0)
                    + (f.seq_offset_left if start == 0 else 0)
                    + (f.seq_offset_right if end == seq_len else 0))
            assert end - start + owed <= max_edge
            if i:  # consecutive fragments share the junction between them
                assert (start, group[i - 1][1]) in asm.fragment_overlaps


def test_chop_cuts_segments_into_fragments():
    f = two_level()
    asm = f.chop()
    check_assembly(asm, f)
    assert len(asm.fragments) > len(asm.segments)
    assert set(asm.overlaps) <= set(zip(SEG_STARTS, SEG_ENDS))
    assert set(asm.fragment_overlaps) <= set(zip(FRAG_STARTS, FRAG_ENDS))
    assert asm.cost == len(asm.fragments) * EDGE_PRICE


def test_chop_without_fragments_cuts_each_segment_in_one_piece():
    f = Fragmentor(random_seq(1000), **SEG)
    f.add_condition(const(fill=1.0, max_val=0.5))
    f.add_candidates(MANUAL_STARTS, MANUAL_ENDS)
    asm = f.chop()
    check_assembly(asm, f)
    assert asm.fragments == asm.segments and asm.fragment_overlaps == []
    assert asm.fragments_by_segment == [[s] for s in asm.segments]


def test_a_segment_overlap_only_ever_joins_two_segments():
    # the fragment junctions are the fragment level's, never a segment overlap used inside
    asm = two_level().chop()
    assert not set(asm.fragment_overlaps) & set(zip(SEG_STARTS, SEG_ENDS))


def test_chop_keeps_a_segment_inside_the_range_of_every_overlap_it_holds():
    f = two_level()
    # each fragment overlap is only usable in the 700 bp around itself, so the segment
    # holding it -- not just the fragment -- has to fit in that stretch
    lo = {s: max(s - 350, 0) for s in FRAG_STARTS}
    hi = {e: min(e + 350, 1000) for e in FRAG_ENDS}
    f.add_candidates(FRAG_STARTS, FRAG_ENDS, range_start=list(lo.values()),
                     range_end=list(hi.values()), fragment=True)
    asm = f.chop()
    check_assembly(asm, f)
    assert asm.fragment_overlaps  # the ranges are met by using them, not by avoiding them
    for (seg_start, seg_end), group in zip(asm.segments, asm.fragments_by_segment):
        for (start, _), (_, end) in zip(group[1:], group):
            assert lo[start] <= seg_start and seg_end <= hi[end]


def test_chop_refuses_an_overlap_whose_range_is_narrower_than_a_segment():
    f = two_level()
    f.add_candidates(FRAG_STARTS, FRAG_ENDS, range_start=[s - 50 for s in FRAG_STARTS],
                     range_end=[e + 50 for e in FRAG_ENDS], fragment=True)
    # no segment fits in 100 bp + the overlap, so no fragment junction is usable at all,
    # and the segment overlaps alone are too far apart for a fragment to bridge
    with pytest.raises(NoAssemblyError):
        f.chop()


@pytest.mark.parametrize("offsets", [
    dict(segment_offset_left=40),
    dict(segment_offset_right=40),
    dict(seq_offset_left=30, seq_offset_right=30),
    dict(segment_offset_left=25, segment_offset_right=25, seq_offset_left=20,
         seq_offset_right=20),
])
def test_chop_reserves_the_offsets_inside_the_fragments(offsets):
    plain = two_level().chop()
    f = two_level(**offsets)
    asm = f.chop()
    check_assembly(asm, f)
    # the offsets only take room away, so they can never buy a cheaper assembly
    assert asm.cost >= plain.cost


def test_the_offsets_are_not_part_of_the_sequence():
    # they shorten the fragments that pay them, they do not shift any coordinate
    plain, offset = two_level().chop(), two_level(segment_offset_right=60).chop()
    assert plain.segments[0][0] == offset.segments[0][0] == 0
    assert plain.segments[-1][1] == offset.segments[-1][1] == 1000


def test_offsets_default_to_zero():
    f = Fragmentor(random_seq(300), **SEG)
    assert (f.segment_offset_left, f.segment_offset_right) == (0, 0)
    assert (f.seq_offset_left, f.seq_offset_right) == (0, 0)


@pytest.mark.parametrize("name", ["segment_offset_left", "segment_offset_right",
                                  "seq_offset_left", "seq_offset_right"])
def test_a_negative_offset_is_refused(name):
    with pytest.raises(ValueError, match="must be non-negative"):
        Fragmentor(random_seq(300), **SEG, **{name: -1})


@pytest.mark.parametrize("name", ["segment_offset_left", "seq_offset_right"])
def test_a_fractional_offset_is_refused(name):
    with pytest.raises(TypeError, match="must be a non-negative int"):
        Fragmentor(random_seq(300), **SEG, **{name: 1.5})


@pytest.mark.parametrize("offsets", [
    dict(segment_offset_left=60, seq_offset_left=50),
    dict(segment_offset_right=101),
])
def test_offsets_that_leave_no_room_for_an_edge_fragment_are_refused(offsets):
    # SEG has no fragment level, so the edge is a segment of 100-200 bp
    with pytest.raises(ValueError, match="leave no room in a segment"):
        Fragmentor(random_seq(300), **SEG, **offsets)


def test_the_offsets_are_measured_against_the_fragments_not_the_segments():
    # 180 bp of offset fits in a 300-700 bp segment but not in a 100-200 bp fragment
    with pytest.raises(ValueError, match="leave no room in a fragment"):
        two_level(segment_offset_left=90, seq_offset_left=90)


def test_merged_candidates_pool_both_levels_under_one_pair_of_sentinels():
    f = two_level()
    f.generate_candidates()
    f.generate_candidates(fragment=True)
    nodes = f._merged_candidates()
    assert np.all(np.diff(nodes.starts) >= 0)
    assert (nodes.starts[0], nodes.ends[0]) == (0, 0)
    assert (nodes.starts[-1], nodes.ends[-1]) == (1000, 1000)
    assert nodes.junction[0] and nodes.junction[-1]
    assert nodes.junction.sum() == len(SEG_STARTS) + 2
    assert len(nodes.starts) == len(SEG_STARTS) + len(FRAG_STARTS) + 2


def test_chop_reports_a_sequence_end_it_cannot_close_a_segment_on():
    # the last segment overlap leaves 180 bp to the end, too little for a final segment,
    # and skipping it would make that segment 800 bp, too much; the fragment overlaps
    # still carry the chain to the last of them, so there is no gap to point at
    f = Fragmentor(random_seq(1200), **TWO_LEVEL)
    for fragment in (False, True):
        f.add_condition(const(fill=1.0, max_val=0.5), fragment=fragment)
    f.add_candidates([400, 1000], [420, 1020])
    starts = list(range(55, 1160, 55))
    f.add_candidates(starts, [s + 10 for s in starts], fragment=True)
    with pytest.raises(NoAssemblyError, match="closes the final segment") as e:
        f.chop()
    assert "of 1200" in str(e.value) and "300-700 bp long" in str(e.value)
