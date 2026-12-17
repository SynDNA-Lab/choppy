from dataclasses import dataclass, field, InitVar
import copy
import itertools
from typing import NamedTuple
import warnings
import numpy as np
from choppy.constraints import Condition, MapStore, OverlapGrid, _cheapest, check_seq

# what one fragment (an edge of the path) costs in chop: the unit every penalty is counted in
EDGE_PRICE = 1.0
# the generated penalties are rounded to this many decimals before thinning, so overlaps
# that differ by less than that count as equally good and thinning keeps the ones by position
PENALTY_DECIMALS = 1


class NoAssemblyError(RuntimeError):
    """Raised when no chain of overlaps spans the sequence."""


class GapError(NoAssemblyError):
    """Raised when stretches of the sequence lack candidate overlaps for longer than any
    segment can bridge.

    gaps holds the offending regions as (start, end), sorted by start, so callers can act
    on them (add candidates there, relax the constraints, or add local rules).
    """

    def __init__(self, message: str, gaps: list[tuple[int, int]]):
        super().__init__(message)
        self.gaps = gaps


class Candidates:
    """Candidate overlaps as parallel arrays, one entry per reading of an overlap.

    Always sorted by start, then end. One (start, end) may appear more than once, once per
    reading the conditions left it with (see Overlaps._readings): a relaxed local version
    that buys a wider range for a penalty is a different offer to the assembly from the
    main one, not a better or a worse one, so both are kept and chop picks. No two entries
    are the same reading, though -- same (start, end) and same range. The arrays are
    read-only so the order and the alignment of the fields cannot be broken from outside;
    every change goes through add, which re-sorts all fields together, or remove, which
    drops entries from all of them at once.

    range_start and range_end are the stretch of the sequence the candidate stays usable
    in, as the local conditions left it (see LocalCondition): a fragment or segment using
    this overlap has to lie inside [range_start, range_end). The whole sequence, the
    default, constrains nothing, and that is what an overlap added by hand and every
    candidate of a level without a local condition gets. Nothing reads the range yet; chop
    still assembles on the lengths and the penalties alone.

    The first and last entries are always the zero-length sentinels (0, 0) and
    (seq_len, seq_len) marking the sequence edges, so the stretches before the first real
    overlap and after the last one are ordinary gaps, and there is at least one gap even
    without any real overlaps. add cannot create or replace them: real overlaps need
    0 <= start < end <= seq_len.
    """

    def __init__(self, seq_len: int, starts=(), ends=(), extra_penalty=0.0,
                 range_start=None, range_end=None):
        self.seq_len = seq_len
        self.starts = self._freeze(np.array([0, seq_len], dtype=np.int64))
        self.ends = self._freeze(np.array([0, seq_len], dtype=np.int64))
        self.extra_penalty = self._freeze(np.zeros(2, dtype=np.float64))
        self.range_start = self._freeze(np.zeros(2, dtype=np.int64))
        self.range_end = self._freeze(np.full(2, seq_len, dtype=np.int64))
        self.add(starts, ends, extra_penalty, range_start, range_end)

    @staticmethod
    def _freeze(arr: np.ndarray) -> np.ndarray:
        arr.flags.writeable = False
        return arr

    def _pairs(self, starts, ends) -> tuple[np.ndarray, np.ndarray]:
        """starts and ends as 1-D int64 arrays of equal length, checked to be real overlaps:
        0 <= start < end <= seq_len, which the sentinels are not."""
        new_starts = np.atleast_1d(np.asarray(starts, dtype=np.int64))
        new_ends = np.atleast_1d(np.asarray(ends, dtype=np.int64))
        if new_starts.ndim != 1 or new_starts.shape != new_ends.shape:
            raise ValueError(
                f"starts and ends must be 1-D and of equal length, got shapes "
                f"{new_starts.shape} and {new_ends.shape}"
            )
        if np.any(new_starts < 0) or np.any(new_ends <= new_starts) or np.any(new_ends > self.seq_len):
            raise ValueError(f"Every candidate needs 0 <= start < end <= seq_len ({self.seq_len})")
        return new_starts, new_ends

    def _column(self, value, name: str, shape: tuple, dtype) -> np.ndarray:
        """One value per candidate, from a scalar for all of them or one each."""
        try:
            return np.broadcast_to(np.asarray(value, dtype=dtype), shape)
        except ValueError:
            raise ValueError(
                f"{name} must be a scalar or have {shape[0]} values, "
                f"got shape {np.shape(value)}"
            ) from None

    def _keys(self, starts: np.ndarray, ends: np.ndarray) -> np.ndarray:
        """One int per (start, end), equal exactly where both are."""
        return starts * (self.seq_len + 1) + ends

    def add(self, starts, ends, extra_penalty=0.0, range_start=None, range_end=None,
            skip_duplicates: bool = True) -> None:
        """Add candidates, keeping the order by start, then end.

        starts and ends are ints or array-likes of equal length; extra_penalty,
        range_start and range_end are a scalar for all of them or one value each, and the
        ranges default to the whole sequence.

        With skip_duplicates, a candidate already present as the same reading -- same
        (start, end) and same range -- is ignored, so a second reading of an overlap is
        kept beside the first. Without it, the candidate replaces **every** reading at its
        (start, end), which is how a hand-added overlap overrides the generated ones.
        Repeats within the added batch follow the same rule in the order given.
        """
        new_starts, new_ends = self._pairs(starts, ends)
        new_penalty = self._column(extra_penalty, "extra_penalty", new_starts.shape, np.float64)
        new_lo = self._column(0 if range_start is None else range_start,
                              "range_start", new_starts.shape, np.int64)
        new_hi = self._column(self.seq_len if range_end is None else range_end,
                              "range_end", new_starts.shape, np.int64)

        starts = np.concatenate((self.starts, new_starts))
        ends = np.concatenate((self.ends, new_ends))
        penalty = np.concatenate((self.extra_penalty, new_penalty))
        range_lo = np.concatenate((self.range_start, new_lo))
        range_hi = np.concatenate((self.range_end, new_hi))

        # lexsort is stable, so among entries it cannot tell apart the stored ones come
        # first and then the new ones in the order given: the first of such a run is the
        # oldest and the last the newest. Which entries those are is what the two rules
        # differ in, so each sorts by the key it dedups on, both by (start, end) first.
        if skip_duplicates:
            order = np.lexsort((range_hi, range_lo, ends, starts))
        else:
            order = np.lexsort((ends, starts))
        starts, ends, penalty = starts[order], ends[order], penalty[order]
        range_lo, range_hi = range_lo[order], range_hi[order]

        same_overlap = (starts[1:] == starts[:-1]) & (ends[1:] == ends[:-1])
        keep = np.ones(len(starts), dtype=bool)
        if skip_duplicates:
            # first of each run of identical readings; a different range is a different one
            keep[1:] = ~(same_overlap & (range_lo[1:] == range_lo[:-1])
                         & (range_hi[1:] == range_hi[:-1]))
        else:
            keep[:-1] = ~same_overlap  # only the last reading of each overlap, so the newest

        self.starts = self._freeze(starts[keep])
        self.ends = self._freeze(ends[keep])
        self.extra_penalty = self._freeze(penalty[keep])
        self.range_start = self._freeze(range_lo[keep])
        self.range_end = self._freeze(range_hi[keep])

    def remove(self, starts, ends, missing_ok: bool = False) -> None:
        """Remove the candidates at (start, end), given as for add.

        One that is not present raises KeyError, and nothing is removed, unless missing_ok,
        which skips it. The sentinels cannot be removed: like add, remove takes only real
        overlaps, 0 <= start < end <= seq_len.
        """
        drop_starts, drop_ends = self._pairs(starts, ends)
        keys = self._keys(self.starts, self.ends)
        drop = self._keys(drop_starts, drop_ends)
        if not missing_ok:
            absent = ~np.isin(drop, keys)
            if absent.any():
                missing = list(zip(drop_starts[absent].tolist(), drop_ends[absent].tolist()))
                raise KeyError(f"No candidate at {missing}")
        keep = ~np.isin(keys, drop)
        self.starts = self._freeze(self.starts[keep])
        self.ends = self._freeze(self.ends[keep])
        self.extra_penalty = self._freeze(self.extra_penalty[keep])
        self.range_start = self._freeze(self.range_start[keep])
        self.range_end = self._freeze(self.range_end[keep])

    def __len__(self) -> int:
        """The number of entries, the two sentinels included."""
        return len(self.starts)

    @property
    def n_overlaps(self) -> int:
        """The number of real overlaps, without the sentinels."""
        return len(self) - 2

    def __iter__(self):
        """(start, end) pairs as plain ints, in order, the sentinels included."""
        return zip(self.starts.tolist(), self.ends.tolist())

    def __repr__(self) -> str:
        return f"Candidates({self.n_overlaps} overlaps)"


class _Generation(NamedTuple):
    """The last generation of a level's candidates (see Overlaps.generate_candidates)."""
    candidates: Candidates  # what it produced, with the overlaps added by hand merged in
    state: tuple            # what they depend on, as it was then (Overlaps._generation_state)
    own: Candidates         # what the generation itself produced, before that merge


@dataclass
class Overlaps:
    """Every potential overlap of a sequence, together with the conditions scored on it.

    The condition maps come from maps, a store that may be shared with other levels: its
    grid can be wider than this level's, and each condition reads a view of the shared
    map cut down to this level's grid. Without a store the level gets one of its own.

    Generated candidates remember the conditions and the min_step they were generated
    from, so the level can tell when they are out of date (see candidates_stale). Overlaps
    added by hand are kept apart in manual and merged back into every new generation,
    until remove_candidates takes them out again.

    min_step can be changed at any time; it is checked on assignment, and a step of 1,
    which thins nothing, is stored as None.
    """
    seq: str
    min_len: int # miminal overlap length
    max_len: int # maximal overlap length
    min_step: int | None = None # thinning parameter for overlaps (delta_start + delta_end >= min_step)

    conditions: list[Condition] = field(default_factory=list)
    candidates: Candidates | None = None  # None until generated
    maps: MapStore | None = field(default=None, repr=False)

    grid: OverlapGrid = field(init=False, repr=False)
    manual: Candidates = field(init=False, repr=False)  # the overlaps added by hand
    _generated: _Generation | None = field(default=None, init=False, repr=False)

    def __post_init__(self) -> None:
        self.grid = OverlapGrid(len(self.seq), self.min_len, self.max_len)
        self.manual = Candidates(len(self.seq))
        if self.maps is None:
            self.maps = MapStore(self.seq, self.grid)
        else:
            if self.maps.seq != self.seq:
                raise ValueError("The map store is for a different sequence")
            self.maps.grid.slices(self.grid)  # raises unless this level fits the store's grid

    def __setattr__(self, name: str, value) -> None:
        if name == "min_step":  # in __init__ too
            value = self._check_min_step(value)
        super().__setattr__(name, value)

    @staticmethod
    def _check_min_step(min_step) -> int | None:
        """min_step as stored: None, or an int of at least 2. A step of 1 thins nothing,
        so it is stored as None; a step below 1 is refused, as _thin cannot apply it."""
        if min_step is None:
            return None
        if isinstance(min_step, bool) or not isinstance(min_step, (int, np.integer)):
            raise TypeError(f"min_step must be a positive int or None, got {min_step!r}")
        if min_step <= 0:
            raise ValueError(f"min_step must be positive, got {min_step}")
        return None if min_step == 1 else int(min_step)

    @property
    def shape(self) -> tuple[int, int]:
        return self.grid.shape

    @property
    def constraints(self) -> list[Condition]:
        """The conditions with min_val and/or max_val, in the order added."""
        return [c for c in self.conditions if c.is_constraint]

    @property
    def objectives(self) -> list[Condition]:
        """The conditions with opt_val, in the order added."""
        return [c for c in self.conditions if c.is_objective]

    def add_condition(self, condition: Condition) -> None:
        """Bind condition to this level's view of its scorer's map and keep it.

        Its name, if set, must be unique here; that is checked before anything is bound, so
        a rejected condition is left untouched. Several conditions may share a scorer (and
        so its map), e.g. with different thresholds over different areas; all of them apply.
        """
        if condition.name is not None and any(c.name == condition.name for c in self.conditions):
            raise ValueError(f"There is already a condition named {condition.name!r} on this level")
        condition.bind(self.maps.view(condition.scorer, self.grid))
        self.conditions.append(condition)

    def get_condition(self, name: str) -> Condition:
        """The condition named name on this level."""
        for c in self.conditions:
            if c.name == name:
                return c
        names = [c.name for c in self.conditions if c.name is not None]
        raise KeyError(f"No condition named {name!r} on this level; named ones: {names}")

    def feasible_penalties(self, min_edge_len: int | None = None) -> np.ndarray:
        """Extra penalty of each overlap under all conditions: the sum of their
        feasible() penalties, so 0 where every constraint passes outright and every
        objective is at its optimum, the relaxed and objective penalties added up
        elsewhere, and inf where any constraint forbids it.

        min_edge_len is the shortest segment or fragment of the level. Only a local
        constraint needs it (see LocalCondition.feasible); without one it is ignored.
        """
        return self._penalties_and_ranges(min_edge_len)[0]

    def _readings(self, min_edge_len: int | None = None):
        """Every reading of the grid the conditions together allow, as (penalties, lo, hi).

        A condition answers with one reading or several (Condition.applied): several only
        where a relaxed local version buys a wider range for its price, which nothing but
        the assembly can weigh. A reading of the level is one reading from each condition,
        its penalties summed and its ranges intersected -- the stretch in which all of them
        keep the overlap usable, the whole sequence where none of them bounds it.

        Yields them one at a time, so only one is ever built, and always at least one. The
        conditions that read the grid one way and bound nothing -- every map condition --
        are summed once, up front.
        """
        single = np.zeros(self.shape, dtype=float)
        several = []
        for condition in self.conditions:  # every one is a constraint, an objective or both
            readings = condition.applied(min_edge_len)
            if len(readings) == 1 and readings[0].reach is None:
                single += readings[0].as_grids(self.grid)[0]
            else:
                several.append(readings)

        for combination in itertools.product(*several):
            penalties = single.copy()
            lo = np.zeros(self.shape, dtype=np.int64)
            hi = np.full(self.shape, self.grid.seq_len, dtype=np.int64)
            for reading in combination:
                own, own_lo, own_hi = reading.as_grids(self.grid)
                penalties += own
                np.maximum(lo, own_lo, out=lo)
                np.minimum(hi, own_hi, out=hi)
            yield penalties, lo, hi

    def _penalties_and_ranges(self, min_edge_len: int | None = None
                              ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The cheapest reading of every overlap: the penalties of feasible_penalties,
        plus the range that reading leaves it (see _readings).

        Where a dearer reading would leave a wider range, this is not the whole answer --
        generate_candidates keeps both and lets the assembly choose.
        """
        return _cheapest(self._readings(min_edge_len), self.grid)

    def _room(self, lo: np.ndarray, hi: np.ndarray, max_span: int | None
              ) -> tuple[np.ndarray, np.ndarray] | None:
        """How much room the range of every overlap leaves a piece on each side, in steps
        of min_step: back, how far a piece ending on the overlap may start before its end,
        and forward, how far one starting on it may end past its start.

        Both are capped at max_span, the longest piece a range has to accommodate (a
        segment, on either level, since that is the span a junction has to be unique
        within), because room past that is room the assembly cannot use, and counted in
        whole steps, so a difference under one step does not count as a difference. The
        cap is what makes an unbounded overlap compare equal to its unbounded neighbours
        instead of drifting with its own position.

        None when no local condition narrowed anything: there is then nothing to compare,
        every range being the whole sequence.
        """
        local = [c for c in self.conditions if c.is_local]
        if not local:
            return None
        if max_span is None:  # the widest horizon any of them looked over
            max_span = max(c.scorer.max_range for c in local)
        step = self.min_step or 1
        # int32: a count of steps over a span of at most max_span, so always small
        return (np.minimum(self.grid.ends - lo, max_span).astype(np.int32) // step,
                np.minimum(hi - self.grid.starts, max_span).astype(np.int32) // step)

    def _thin(self, penalties: np.ndarray, room: tuple[np.ndarray, np.ndarray] | None = None
              ) -> np.ndarray:
        """Thin the feasible overlaps (finite penalties) to avoid excessive candidates.

        Keeps no two overlaps closer than min_step (|delta start| + |delta end|), setting
        the dropped ones to inf -- unless the dropped one would offer the assembly
        something the kept one does not. The overlaps are taken greedily, smallest penalty
        first, then most room, then by start and end, and a kept overlap suppresses only
        the neighbours it dominates: those whose range leaves a piece no more room on
        either side (see _room). A neighbour that reaches further one way is not
        represented by the kept one, so it survives; the assembly, which prices room
        against penalty in segments, is left to choose between them.

        With room None -- no local condition, so every range is the whole sequence --
        every neighbour is dominated and the thinning is by penalty alone.

        The penalties include the objective ones, so thinning keeps the overlaps closest to
        the optimum; generate_candidates rounds them first (see PENALTY_DECIMALS). Works in
        place and returns penalties.
        """
        if self.min_step is None:
            return penalties

        # all (i, -i + j) with |i| + |j| < min_step, before and after the overlap
        offsets = []
        for i in range(-self.min_step + 1, self.min_step):
            reach = self.min_step - abs(i)
            for j in range(-reach + 1, reach):
                if i == 0 and j == 0:
                    continue  # don't mask the overlap itself
                offsets.append((i, -i + j))
        offsets = np.array(offsets)

        n_rows, n_cols = penalties.shape
        rows, cols = np.nonzero(~np.isinf(penalties))
        back, forward = (None, None) if room is None else room
        # cheapest first, then the most room (so the most permissive is the one kept), then
        # by start and end. lexsort reads its keys backwards, the last one first.
        spare = np.zeros(len(rows)) if room is None else -(back[rows, cols] + forward[rows, cols])
        order = np.lexsort((cols, rows, spare, penalties[rows, cols]))
        # suppression is no longer symmetric, so a survivor must not drop the overlap that
        # spared it: a kept overlap is never suppressed afterwards
        kept = np.zeros(penalties.shape, dtype=bool)

        for k in order:
            i, j = int(rows[k]), int(cols[k])
            if np.isinf(penalties[i, j]):  # dropped by an overlap kept before it
                continue
            kept[i, j] = True
            near_rows, near_cols = i + offsets[:, 0], j + offsets[:, 1]
            inside = ((near_rows >= 0) & (near_rows < n_rows)
                      & (near_cols >= 0) & (near_cols < n_cols))
            near_rows, near_cols = near_rows[inside], near_cols[inside]
            dominated = ~kept[near_rows, near_cols]
            if room is not None:
                dominated &= ((back[near_rows, near_cols] <= back[i, j])
                              & (forward[near_rows, near_cols] <= forward[i, j]))
            penalties[near_rows[dominated], near_cols[dominated]] = np.inf
        return penalties

    def generate_candidates(self, min_edge_len: int, max_span: int | None = None) -> Candidates:
        """Potential overlaps, sorted by start then end, between the two edge sentinels:
        the feasible ones, with the extra penalty of the relaxed constraints they pass and
        of the objectives (see feasible_penalties), and every overlap added by hand, with
        its own (it replaces a generated one at the same start and end).

        The generated penalties are rounded to PENALTY_DECIMALS before thinning, and the
        candidates carry them rounded. Each candidate also carries the range the local
        conditions leave it, the whole sequence when there are none (see Candidates and
        LocalCondition).

        Every reading of the grid is generated and thinned on its own (see _readings), so
        an overlap a dearer reading leaves more room appears once per reading that is
        worth having. Thinning within a reading rather than across all of them keeps a
        little more than it has to -- an overlap a neighbour in another reading already
        stands for -- which the assembly can live with, the other way round being the one
        it cannot.

        max_span is the longest piece those ranges have to hold, which thinning needs to
        tell an overlap with room to spare from one without (see _room); left None, the
        widest horizon the level's local conditions looked over stands in for it."""
        usable = self.grid.edge_mask(min_edge_len)
        found = []
        for penalties, lo, hi in self._readings(min_edge_len):
            penalties = np.round(penalties, PENALTY_DECIMALS)
            penalties[~usable] = np.inf
            self._thin(penalties, self._room(lo, hi, max_span))
            rows, cols = np.nonzero(~np.isinf(penalties))
            starts, ends = self.grid.overlap(rows, cols)
            found.append((starts, ends, penalties[rows, cols], lo[rows, cols], hi[rows, cols]))

        own = Candidates(len(self.seq), *(np.concatenate(field) for field in zip(*found)))
        candidates = self._with_manual(own)

        self.candidates = candidates
        self._generated = _Generation(candidates, self._generation_state(), own)
        return candidates

    def _with_manual(self, own: Candidates) -> Candidates:
        """own with the overlaps added by hand merged in, as a separate Candidates; they
        replace any reading of own at the same start and end. own is left as it is."""
        merged = copy.copy(own)  # the arrays are read-only and add replaces them, so sharing is safe
        m = self.manual
        if m.n_overlaps:
            merged.add(m.starts[1:-1], m.ends[1:-1], m.extra_penalty[1:-1],
                       m.range_start[1:-1], m.range_end[1:-1], skip_duplicates=False)
        return merged

    @property
    def n_positions(self) -> int:
        """How many distinct (start, end) the candidates hold, without the sentinels: fewer
        than n_overlaps where an overlap is there under more than one reading."""
        c = self._require_candidates()
        return len(np.unique(c._keys(c.starts[1:-1], c.ends[1:-1])))

    def _generation_state(self) -> tuple:
        """What the candidates depend on: min_step, and each condition with the version of
        its thresholds."""
        return self.min_step, tuple((c, c.version) for c in self.conditions)

    @property
    def candidates_stale(self) -> bool:
        """Whether the candidates have to be (re)generated before use.

        True when there are none yet, or when they were generated and what they depend on
        has changed since: a condition added, the thresholds of one updated, or min_step
        changed. Candidates assigned directly rather than generated are taken as given and
        never stale.
        """
        if self.candidates is None:
            return True
        if self._generated is None or self._generated.candidates is not self.candidates:
            return False
        return self._generated.state != self._generation_state()

    def add_candidates(self, starts, ends, extra_penalty=0.0,
                       range_start=None, range_end=None) -> None:
        """Add overlaps by hand, e.g. to bridge a gap the constraints leave.

        They are kept in manual and survive every regeneration of the candidates (until
        remove_candidates), and are added to the current candidates too, if there are any.
        A hand-added overlap replaces whatever is at the same start and end, an earlier
        hand-added one included, so its extra_penalty is the one that applies. Its range
        is the whole sequence unless one is given: a hand-added overlap is taken as the
        user's call, not the local conditions' (see Candidates).
        """
        self.manual.add(starts, ends, extra_penalty, range_start, range_end,
                        skip_duplicates=False)
        if self.candidates is not None:
            self.candidates.add(starts, ends, extra_penalty, range_start, range_end,
                                skip_duplicates=False)

    def remove_candidates(self, starts, ends) -> None:
        """Remove overlaps added by hand (see add_candidates), given as for add_candidates.

        They are dropped from manual, so later generations no longer bring them back, and
        from the current candidates. Where one had replaced a generated candidate at the
        same start and end, that one is back, with its own extra_penalty. Removing does not
        make the candidates stale. Raises KeyError, and changes nothing, if one of them was
        not added by hand.
        """
        self.manual.remove(starts, ends)
        if self.candidates is None:
            return
        generated = self._generated
        if generated is not None and generated.candidates is self.candidates:
            self.candidates = self._with_manual(generated.own)
            self._generated = generated._replace(candidates=self.candidates)
        else:  # assigned directly: taken as given, so only the removed overlaps go
            self.candidates.remove(starts, ends, missing_ok=True)

    def _require_candidates(self) -> Candidates:
        if self.candidates is None:
            raise ValueError("No candidates have been generated yet")
        return self.candidates

    def _gaps(self) -> tuple[np.ndarray, np.ndarray]:
        """The shortest segment across each split between consecutive candidates, as
        (opens, closes) arrays, one entry per split.

        A chain of overlaps runs forward through the candidates, so it crosses the split
        after candidate i with a segment opening on some candidate at or before i and
        closing on one after it. Starts are sorted, so the latest opening is start_i; ends
        are not, so the earliest closing is the minimum over all later ends, not end_{i+1}.
        The sentinels make the first and last splits run from and to the sequence edges.
        """
        c = self._require_candidates()
        closes = np.minimum.accumulate(c.ends[::-1])[::-1][1:]
        return c.starts[:-1], closes

    def gap_lengths(self) -> np.ndarray:
        """The length of the shortest segment across each split between candidates."""
        opens, closes = self._gaps()
        return closes - opens

    def plot_gap_lengths(self, min_gap_len: int = None, ax=None):
        """Histogram of the shortest segment lengths across the splits between candidates."""
        lengths = self.gap_lengths()
        if min_gap_len is not None:
            lengths = lengths[lengths >= min_gap_len]
        if ax is None:
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots()
        ax.hist(lengths, bins=range(1, lengths.max(initial=0) + 2), align="left", color="tab:blue")
        ax.set_xlabel("gap length")
        ax.set_ylabel("count")
        ax.set_title(f"gaps between {self.candidates.n_overlaps} candidate overlaps")
        return ax

    def plot_rows(self, indices: int | str | list[int | str] | None = None, a: int = 0, b: int = None):
        """Plot the rows of several constraints as a column of subplots sharing the x axis.

        indices selects constraints by their position in self.constraints (all by default)
        or conditions by name, mixed freely. The overlap start range [a, b) is the same for
        every subplot. Returns the axes array.

        A local constraint is drawn as its reach either way instead of a score, over the
        same sequence coordinates (see LocalCondition.plot_rows), so the x axis stays
        shared with the rest.
        """
        if indices is None:
            indices = range(len(self.constraints))
        elif isinstance(indices, (int, str)):
            indices = [indices]
        constraints = self.constraints
        selected = []  # (subplot title, condition)
        for i in indices:
            if isinstance(i, str):
                c = self.get_condition(i)
                selected.append((c.label, c))
            else:
                c = constraints[i]
                selected.append((f"[{i}] {c.label}", c))
        if not selected:
            raise ValueError("There are no constraints to plot")
        if b is None:
            b = self.shape[0]

        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(len(selected), 1, sharex=True, squeeze=False,
                                 figsize=(8, 2.5 * len(selected)))
        axes = axes[:, 0]
        for ax, (title, condition) in zip(axes, selected):
            condition.plot_rows(a, b, ax=ax)
            ax.set_title(title)
            ax.set_xlabel("")
        axes[-1].set_xlabel("overlap start")
        fig.suptitle(f"Overlaps starting in [{a}, {b})")
        fig.tight_layout()
        return axes

    def get_gapped_regions(self, min_gap_len: int) -> list[tuple[int, int]]:
        """The shortest segments across the splits between candidates that are at least
        min_gap_len long.

        Each region runs from the start of the overlap opening the segment to the end of
        the one closing it, both overlaps included, so its length compares directly with
        the segment lengths. Returns a list of (start, end) tuples, sorted by start; the
        regions of neighbouring splits may overlap.
        """
        opens, closes = self._gaps()
        keep = closes - opens >= min_gap_len
        return list(zip(opens[keep].tolist(), closes[keep].tolist()))


@dataclass
class Assembly:
    """One cut of the sequence: the segments, the fragments they are built from, and the
    overlaps joining both.

    Segments and fragments are (start, end) spans of the sequence. Consecutive pieces share
    the overlap between them, so a piece runs from the start of the overlap opening it to
    the end of the one closing it: segments[k][1] > segments[k + 1][0], and the fragments
    of a segment do the same inside it. The first piece starts at 0 and the last ends at
    seq_len.

    overlaps are the junctions between segments and fragment_overlaps the junctions inside
    them, in order; between them they are every overlap the assembly uses, so there is one
    fewer segment junction than segments and, per segment, one fewer fragment junction than
    fragments. Without a fragment level each segment is a single fragment: fragments
    mirrors segments and fragment_overlaps is empty.

    cost is what the search paid for it (see Fragmentor.chop).
    """
    segments: list[tuple[int, int]]
    overlaps: list[tuple[int, int]]
    fragments: list[tuple[int, int]]
    fragment_overlaps: list[tuple[int, int]]
    cost: float = 0.0

    def __len__(self) -> int:
        """The number of segments."""
        return len(self.segments)

    @property
    def fragments_by_segment(self) -> list[list[tuple[int, int]]]:
        """The fragments grouped by the segment they build, one list per segment.

        The fragments of a segment are the ones ending at or before its end; the next
        segment's first fragment reaches past it, because the two share only the junction
        overlap, which that fragment runs beyond.
        """
        groups, k = [], 0
        for _, end in self.segments:
            group = []
            while k < len(self.fragments) and self.fragments[k][1] <= end:
                group.append(self.fragments[k])
                k += 1
            groups.append(group)
        return groups


class _Nodes(NamedTuple):
    """The vertices of chop's search: both levels' candidate overlaps in one set of
    parallel arrays, sorted by start then end (see Fragmentor._merged_candidates).

    junction says whether the overlap may join two segments -- whether it came from the
    segment level. The rest are the fields of Candidates, as that level left them.
    """
    starts: np.ndarray
    ends: np.ndarray
    extra_penalty: np.ndarray
    range_start: np.ndarray
    range_end: np.ndarray
    junction: np.ndarray


def _add_state(states: dict, node_end: int, new_state: tuple[int, int], new_weight: float,
               pred_node: int, pred_state: tuple[int, int] | None,
               min_segment_len: int) -> bool:
    """Offer new_state to a vertex's states, keeping only the ones still worth having.

    The states of a vertex are a Pareto front, not one best entry: a dearer state that
    reaches further, or whose segment started later, can still be the only one that gets
    past what comes next. new_state is dropped when a state already there stands in for it,
    and otherwise stored, and the states it stands in for are dropped. Returns whether it
    was kept.

    A state (seg_start, reach) (see Fragmentor._search) stands in for another at an overlap
    ending at node_end when it is no dearer and at least as free in both:

    reach  it reaches at least as far, so every overlap the other can still take, it can
      take too.
    seg_start  its segment started no earlier, so it has at least as much room left before
      max_segment_len. A later start is harder to close, though, needing min_segment_len
      from further along -- unless the segment is already long enough to close here, and so
      at every vertex after this one, since those only end later.

    A later start also costs segment_offset_left where an earlier one pays nothing, on the
    fragment that opens a segment. That cannot bite: it is paid only when the segment opened
    on this very overlap, and then seg_start is the overlap's own start, so closing here
    would need the overlap itself to be min_segment_len long and the test above fails.

    The two tests are written out rather than factored into a predicate: this is the
    innermost thing the search does, millions of times over, and most calls end on the
    first comparison of the first state.
    """
    new_start, new_reach = new_state
    dominated = []
    for state, entry in states.items():
        weight = entry[0]
        seg_start, reach = state
        if (weight <= new_weight and reach >= new_reach and seg_start >= new_start
                and (seg_start == new_start or node_end - seg_start >= min_segment_len)):
            return False
        if (new_weight <= weight and new_reach >= reach and new_start >= seg_start
                and (new_start == seg_start or node_end - new_start >= min_segment_len)):
            dominated.append(state)
    for state in dominated:
        del states[state]
    states[new_state] = (new_weight, pred_node, pred_state)
    return True


@dataclass
class Fragmentor:
    seq: str
    min_segment_overlap_len: InitVar[int]
    max_segment_overlap_len: InitVar[int]
    min_segment_len: int
    max_segment_len: int
    min_fragment_overlap_len: InitVar[int | None] = None
    max_fragment_overlap_len: InitVar[int | None] = None
    min_fragment_len: int | None = None
    max_fragment_len: int | None = None
    # what both levels start with; each level's can be changed later on its own
    # (segment_overlaps.min_step, fragment_overlaps.min_step), and this one does not follow
    min_step: int | None = None

    # Room reserved inside the fragments at the two ends of a segment and at the two ends of
    # the sequence, for whatever is added there once the pieces are ordered (vector arms,
    # cut sites). It is not part of the sequence, so it does not move any coordinate: it is
    # length the fragment has to give up, counted against max_fragment_len only (see chop),
    # and the two add up in the fragment that ends the sequence as well as a segment.
    segment_offset_left: int = 0
    segment_offset_right: int = 0
    seq_offset_left: int = 0
    seq_offset_right: int = 0

    grid: OverlapGrid = field(init=False, repr=False)  # spans the overlap lengths of both levels
    maps: MapStore = field(init=False, repr=False)     # shared by both levels
    fragment_overlaps: Overlaps | None = field(init=False, repr=False)
    segment_overlaps: Overlaps = field(init=False, repr=False)

    def __post_init__(self, min_segment_overlap_len, max_segment_overlap_len,
                 min_fragment_overlap_len, max_fragment_overlap_len):
        self.seq = check_seq(self.seq.upper())
        self.seq_len = len(self.seq)

        Overlaps._check_min_step(self.min_step)  # early, before the lengths; the levels check it again

        max_segment_overlap_len = self._check_lengths(
            "segment",
            min_segment_overlap_len,
            max_segment_overlap_len,
            self.min_segment_len,
            self.max_segment_len,
        )

        fragment_params = (
            min_fragment_overlap_len,
            max_fragment_overlap_len,
            self.min_fragment_len,
            self.max_fragment_len,
        )
        n_set = sum(p is not None for p in fragment_params)
        if n_set not in (0, 4):
            raise ValueError("Fragment lengths must be either all set or all None")
        self.use_fragments = n_set == 4
        if self.use_fragments:
            max_fragment_overlap_len = self._check_lengths("fragment", *fragment_params)
            if self.min_fragment_len > self.min_segment_len:
                raise ValueError(
                    f"min_fragment_len ({self.min_fragment_len}) must be <= min_segment_len "
                    f"({self.min_segment_len}): a fragment is a piece of a segment"
                )
            if self.max_fragment_len > self.max_segment_len:
                warnings.warn(
                    f"max_fragment_len ({self.max_fragment_len}) is longer than "
                    f"max_segment_len ({self.max_segment_len}): a fragment is a piece of a "
                    f"segment. Lowering it to {self.max_segment_len}.",
                    stacklevel=3,
                )
                # still > min_fragment_len, which is <= min_segment_len < max_segment_len
                self.max_fragment_len = self.max_segment_len

        if self.seq_len < self.min_segment_len:
            raise ValueError(
                f"Sequence is {self.seq_len} bp, shorter than min_segment_len "
                f"({self.min_segment_len}): there is nothing to cut"
            )

        ranges = [(min_segment_overlap_len, max_segment_overlap_len)]
        if self.use_fragments:
            ranges.append((min_fragment_overlap_len, max_fragment_overlap_len))
        self.grid = OverlapGrid(self.seq_len, min(lo for lo, _ in ranges), max(hi for _, hi in ranges))
        self._warn_unused_lengths(ranges)
        self.maps = MapStore(self.seq, self.grid)

        self.fragment_overlaps = Overlaps(self.seq, min_fragment_overlap_len, max_fragment_overlap_len,
                                          self.min_step, maps=self.maps) if self.use_fragments else None
        self.segment_overlaps = Overlaps(self.seq, min_segment_overlap_len, max_segment_overlap_len,
                                         self.min_step, maps=self.maps)
        self._check_offsets()

    def _check_offsets(self) -> None:
        """Validate the four offsets: whole numbers of bases, and small enough to leave a
        fragment at each end of the sequence.

        Every assembly has a fragment that opens the sequence and one that closes it, and
        each of those pays its segment offset and its sequence offset at once. A shortest
        fragment that cannot pay them has no assembly to belong to, whatever the overlaps
        look like, so that is refused here rather than reported as a dead end later.
        """
        offsets = {
            "segment_offset_left": self.segment_offset_left,
            "segment_offset_right": self.segment_offset_right,
            "seq_offset_left": self.seq_offset_left,
            "seq_offset_right": self.seq_offset_right,
        }
        for name, value in offsets.items():
            if isinstance(value, bool) or not isinstance(value, (int, np.integer)):
                raise TypeError(f"{name} must be a non-negative int, got {value!r}")
            if value < 0:
                raise ValueError(f"{name} must be non-negative, got {value}")
            setattr(self, name, int(value))

        min_edge_len, max_edge_len = self._edge_lengths
        piece = "fragment" if self.use_fragments else "segment"
        for side, segment_offset, seq_offset in (
            ("left", self.segment_offset_left, self.seq_offset_left),
            ("right", self.segment_offset_right, self.seq_offset_right),
        ):
            needed = min_edge_len + segment_offset + seq_offset
            if needed > max_edge_len:
                raise ValueError(
                    f"segment_offset_{side} ({segment_offset}) and seq_offset_{side} "
                    f"({seq_offset}) leave no room in a {piece}: the one at the {side} end of "
                    f"the sequence pays both, so it needs {needed} bp of the "
                    f"max_{piece}_len ({max_edge_len}) before a single base of sequence"
                )

    def _warn_unused_lengths(self, ranges: list[tuple[int, int]]) -> None:
        """Warn when the shared grid is mostly overlap lengths no level uses.

        The two levels share one map per scorer over every length from the shortest
        minimum to the longest maximum. When their ranges are far apart, the lengths in
        between are scored and stored for nothing; past the point where they outnumber
        the used ones, two separate maps would have been smaller than the shared one.
        """
        used = len(set().union(*(range(lo, hi + 1) for lo, hi in ranges)))
        unused = self.grid.shape[1] - used
        if unused > used:
            warnings.warn(
                f"The segment and fragment overlap lengths {ranges} are far apart: the maps "
                f"shared by both levels span {self.grid.min_len}-{self.grid.max_len} bp, and "
                f"{unused} of those {self.grid.shape[1]} lengths are used by neither level",
                stacklevel=4,
            )

    @staticmethod
    def _check_lengths(name: str, min_overlap_len, max_overlap_len, min_len, max_len) -> int:
        """Validate one level's four lengths; return max_overlap_len, lowered if needed.

        min_len > 2 * max_overlap_len is the load-bearing one: besides being the geometric
        requirement, it is what lets OverlapGrid.edge_mask(min_len) stand in for a separate
        check that an overlap ends inside the sequence, so conditions never have to mask
        off the cells that run past the end.
        """
        values = {
            f"min_{name}_overlap_len": min_overlap_len,
            f"max_{name}_overlap_len": max_overlap_len,
            f"min_{name}_len": min_len,
            f"max_{name}_len": max_len,
        }
        for key, val in values.items():
            if val is None:
                raise ValueError(f"{key} must be set")
            if not isinstance(val, int) or isinstance(val, bool):
                raise ValueError(f"{key} must be int, got {type(val).__name__}")
            if val <= 0:
                raise ValueError(f"{key} must be positive, got {val}")
        if min_overlap_len > max_overlap_len:
            raise ValueError(
                f"min_{name}_overlap_len ({min_overlap_len}) > max_{name}_overlap_len ({max_overlap_len})"
            )
        if max_len <= min_len:
            raise ValueError(f"max_{name}_len ({max_len}) must be > min_{name}_len ({min_len})")
        if min_len <= 2 * max_overlap_len:
            longest = (min_len - 1) // 2  # the largest m with min_len > 2 * m
            if min_overlap_len > longest:
                raise ValueError(
                    f"min_{name}_overlap_len ({min_overlap_len}) leaves no room in a "
                    f"min_{name}_len ({min_len}) {name}: a {name} has to hold an overlap at "
                    f"each end without the two meeting, so no overlap may be longer than "
                    f"{longest}"
                )
            warnings.warn(
                f"max_{name}_overlap_len ({max_overlap_len}) is too long for "
                f"min_{name}_len ({min_len}): a {name} has to hold a maximal overlap at "
                f"each end without the two meeting. Lowering it to {longest}.",
                stacklevel=4,
            )
            return longest
        return max_overlap_len

    def _level(self, fragment: bool) -> Overlaps:
        """The fragment or the segment level."""
        if not fragment:
            return self.segment_overlaps
        if self.fragment_overlaps is None:
            raise ValueError("Fragment lengths were not set, so there is no fragment level")
        return self.fragment_overlaps

    def add_condition(self, condition: Condition, fragment: bool = False) -> None:
        """Add a condition to one level (see Overlaps.add_condition).

        A local condition on the fragment level is checked against the length it has to
        cover: its profiler looks max_range bp either way, and a fragment can sit anywhere
        in a segment, so a max_range below max_segment_len leaves part of the segment the
        fragment will be assembled in unexamined.
        """
        if (fragment and condition.is_local
                and condition.scorer.max_range < self.max_segment_len):
            warnings.warn(
                f"The local condition {condition.label!r} looks "
                f"{condition.scorer.max_range} bp around an overlap, less than "
                f"max_segment_len ({self.max_segment_len}). A fragment can sit anywhere "
                f"in a segment, so the rest of that segment is left unchecked; pass "
                f"max_range={self.max_segment_len} to cover it.",
                stacklevel=2,
            )
        self._level(fragment).add_condition(condition)

    def get_condition(self, name: str, fragment: bool = False) -> Condition:
        return self._level(fragment).get_condition(name)

    def _lengths(self, fragment: bool) -> tuple[int, int]:
        """min_len and max_len of the fragments or the segments."""
        self._level(fragment)  # raises if there is no fragment level
        if fragment:
            return self.min_fragment_len, self.max_fragment_len
        return self.min_segment_len, self.max_segment_len

    @property
    def _edge_lengths(self) -> tuple[int, int]:
        """min_len and max_len of one edge of the search, which is one fragment.

        Without a fragment level a segment is cut in one piece, so the segment lengths are
        the edge lengths and chop's two levels collapse into the one it had before.
        """
        return self._lengths(self.use_fragments)

    def generate_candidates(self, fragment: bool = False) -> Candidates:
        """Generate the level's candidates afresh, whether or not they are stale.

        Both levels are thinned against max_segment_len: a local rule asks whether a
        junction is unique in the piece it will be assembled in, and that piece is a
        segment on either level, so that is the span its range has to leave room in.
        """
        return self._level(fragment).generate_candidates(self._lengths(fragment)[0],
                                                          self.max_segment_len)

    def _current_candidates(self, fragment: bool) -> Candidates:
        """The level's candidates, regenerated first if they are stale."""
        level = self._level(fragment)
        if level.candidates_stale:
            self.generate_candidates(fragment)
        return level.candidates

    def plot_gap_lengths(self, fragment: bool = False, min_gap_len: int = None, ax=None):
        self._current_candidates(fragment)
        return self._level(fragment).plot_gap_lengths(min_gap_len, ax)

    def plot_rows(self, fragment: bool = False, indices: int | str | list[int | str] | None = None,
                  a: int = 0, b: int = None):
        return self._level(fragment).plot_rows(indices, a, b)

    def gap_check(self, fragment: bool = False, min_gap_len: int = None) -> None:
        """Raise GapError if some stretch between candidate overlaps is too long to bridge.

        A gap is the shortest segment that can cross a split between consecutive
        candidates: from the start of the overlap opening it to the end of the one closing
        it (see Overlaps.get_gapped_regions), with the sequence edges as zero-length
        overlaps. Every assembly crosses every split, so a gap longer than max_len rules
        out every assembly, whatever the rest of the chain looks like. (Fragments alike,
        with the fragment lengths.)

        Passing min_gap_len replaces that rule: every gap at least min_gap_len long is
        reported.

        Stale candidates (none yet, or conditions changed since) are regenerated first.
        """
        name = "fragment" if fragment else "segment"
        overlaps, max_len = self._level(fragment), self._lengths(fragment)[1]
        self._current_candidates(fragment)

        threshold = max_len + 1 if min_gap_len is None else min_gap_len
        gaps = overlaps.get_gapped_regions(threshold)

        if not gaps:
            return

        if min_gap_len is None:
            why = (f"longer than any {name} of at most {max_len} bp, so no assembly "
                   f"exists")
        else:
            why = f"at least {min_gap_len} bp long"
        lines = "\n".join(f"  [{a}, {b}): {b - a} bp" for a, b in gaps)
        raise GapError(
            f"{len(gaps)} region(s) of the sequence can only be crossed by a {name} "
            f"{why} (each region runs from the start of the candidate overlap before it "
            f"to the end of the one after it, or from/to the sequence edge):\n{lines}\n"
            f"To get past them, for each region either add candidate overlaps manually, "
            f"relax the existing constraints, or add relaxed local rules for the affected "
            f"region.",
            gaps,
        )

    def add_candidates(self, starts, ends, extra_penalty=0.0, range_start=None,
                       range_end=None, fragment: bool = False) -> None:
        """Add overlaps by hand; they survive regeneration (see Overlaps.add_candidates)."""
        self._level(fragment).add_candidates(starts, ends, extra_penalty,
                                             range_start, range_end)

    def remove_candidates(self, starts, ends, fragment: bool = False) -> None:
        """Remove overlaps added by hand (see Overlaps.remove_candidates)."""
        self._level(fragment).remove_candidates(starts, ends)

    def explore(self, fragment: bool = False, show: int | str | list[int | str] | None = None,
                a: int = 0, b: int | None = None, row_height: int = 280):
        """An interactive editor of the level's conditions and candidates: a notebook widget,
        which needs the `gui` extra (see choppy.explorer).

        Each shown condition gets a plot of its row minima, as plot_rows draws them, with
        its thresholds, the bounds of its relaxed versions over the starts they apply to,
        and the candidates with the gaps between them. Next to the plot are its thresholds,
        area and relaxed versions, all editable. Edits act on this Fragmentor directly;
        the candidates are regenerated only by the button, never by an edit.

        show picks the conditions shown at first, by position in the level's conditions
        (objectives included, unlike plot_rows) or by name, mixed freely; the first four by
        default, and the rest can be ticked in the list. [a, b) is the range of overlap
        starts in view at first (all by default); every start is plotted, so the view can
        be zoomed out from there. row_height is the height in pixels of each condition's
        plot and panel.
        """
        level = self._level(fragment)  # raises if there is no fragment level, extra or not
        from choppy.explorer import LevelExplorer
        return LevelExplorer(level, self._lengths(fragment), name="fragment" if fragment else "segment",
                             show=show, a=a, b=b, row_height=row_height,
                             max_span=self.max_segment_len)

    def _merged_candidates(self) -> _Nodes:
        """Both levels' candidates as the vertices of the search, sorted by start then end.

        The two levels are pooled because one chain of overlaps has to carry both: a
        segment junction closes a segment and opens the next, a fragment junction sits
        inside one, and the search picks between them position by position. Which level a
        vertex came from is all that is kept of the distinction, as junction.

        The sentinels are the segment level's pair, since they bound segments as well as
        fragments; the fragment level's copies of them are dropped. An overlap that is a
        candidate on both levels stays two vertices, one of each kind, with each level's
        own penalty and range.

        Stale candidates are regenerated first, on either level.
        """
        seg = self._current_candidates(fragment=False)
        columns = [seg.starts, seg.ends, seg.extra_penalty, seg.range_start, seg.range_end]
        junction = np.ones(len(seg), dtype=bool)
        if self.use_fragments:
            frag = self._current_candidates(fragment=True)
            inner = slice(1, -1)  # without the sentinels, which the segment level brings
            columns = [np.concatenate((own, theirs[inner])) for own, theirs in zip(
                columns, (frag.starts, frag.ends, frag.extra_penalty,
                          frag.range_start, frag.range_end))]
            junction = np.concatenate((junction, np.zeros(frag.n_overlaps, dtype=bool)))

        # (0, 0) is the smallest pair and (seq_len, seq_len) the largest, so the sentinels
        # stay first and last; among equal pairs the segment level's vertex comes first
        order = np.lexsort((columns[1], columns[0]))
        return _Nodes(*(column[order] for column in columns), junction[order])

    def _search(self, nodes: _Nodes) -> list[dict]:
        """The cheapest way to reach every state of every candidate overlap.

        One sweep forward over the vertices, which are sorted by start, with every edge
        running forward, so a vertex is settled before it is used. An edge from i to j is
        one fragment, [start_i, end_j): it has to be within the edge lengths (see
        _edge_lengths), and the two overlaps it holds must not meet (end_i <= start_j), or
        the fragment would be shorter than the pieces it is supposed to be joined by. It
        carries EDGE_PRICE plus the extra_penalty of overlap j.

        A vertex alone does not say where the segment it belongs to began, which is what
        decides whether a segment may be closed on it and how far it may still reach. So a
        vertex carries states, each (seg_start, reach):

          seg_start  the start of the overlap that opened the current segment,
          reach      how far that segment may extend: the lowest range_end of the overlaps
                     it holds so far.

        Reaching j from a state of i either closes the segment, which only a segment
        junction can do, or continues it, which only a fragment junction can do. Either way
        overlap j has to keep the whole segment usable -- range_start_j <= seg_start and
        end_j <= reach, the range being the stretch a piece using the overlap must lie in
        (see Candidates) -- and the segment may not grow past max_segment_len. Closing it
        also needs min_segment_len, and leaves the state (start_j, range_end_j), the new
        segment starting on the junction; continuing it keeps seg_start and narrows reach.

        The offsets are room the fragment gives up rather than sequence, so they are
        checked against the longest edge only: the fragment that closes a segment pays
        segment_offset_right, the one that opens it segment_offset_left, and the ones at
        the sequence edges pay the seq offsets on top (see Fragmentor).

        Returns one dict per vertex, mapping state to (weight, predecessor vertex,
        predecessor state); the one of the end sentinel is empty when no assembly spans the
        sequence.
        """
        # as Python lists: the sweep reads one cell at a time, and unboxing a numpy scalar
        # on every read costs several times what the comparison it feeds does
        starts, ends = nodes.starts.tolist(), nodes.ends.tolist()
        penalty, junction = nodes.extra_penalty.tolist(), nodes.junction.tolist()
        range_start, range_end = nodes.range_start.tolist(), nodes.range_end.tolist()
        min_edge_len, max_edge_len = self._edge_lengths
        min_segment_len, max_segment_len = self.min_segment_len, self.max_segment_len
        offset_left, offset_right = self.segment_offset_left, self.segment_offset_right

        n = len(starts)
        last = n - 1
        states: list[dict] = [{} for _ in range(n)]
        # the sequence opens a segment at 0, bounded by nothing until an overlap bounds it
        states[0][(0, self.seq_len)] = (0.0, -1, None)

        for i in range(n):
            here = states[i]
            if not here:
                continue
            opened, closed = starts[i], ends[i]
            # starts are sorted, so the window runs from the first overlap this one does not
            # run into to the last one within a fragment's reach
            begin = int(np.searchsorted(nodes.starts, closed, side="left"))
            stop = int(np.searchsorted(nodes.starts, opened + max_edge_len, side="right"))
            for j in range(max(i + 1, begin), stop):
                start_j, end_j = starts[j], ends[j]
                length = end_j - opened
                if length < min_edge_len or length > max_edge_len:
                    continue
                closes = junction[j]
                # what this fragment owes whatever its ends carry, before any sequence
                reserved = offset_right if closes else 0
                if i == 0:
                    reserved += self.seq_offset_left
                if j == last:
                    reserved += self.seq_offset_right
                lo_j, hi_j = range_start[j], range_end[j]
                price = EDGE_PRICE + penalty[j]

                for state, (weight, _, _) in here.items():
                    seg_start, reach = state
                    if lo_j > seg_start or end_j > reach:
                        continue  # overlap j does not keep this segment usable
                    seg_len = end_j - seg_start
                    if seg_len > max_segment_len:
                        continue
                    owed = reserved + (offset_left if seg_start == opened else 0)
                    if length + owed > max_edge_len:
                        continue
                    if closes:
                        if seg_len < min_segment_len:
                            continue
                        new_state = (start_j, hi_j)
                    else:
                        new_state = (seg_start, hi_j if hi_j < reach else reach)
                    _add_state(states[j], end_j, new_state, weight + price, i, state,
                               min_segment_len)
        return states

    @staticmethod
    def _best_path(states: list[dict]) -> list[tuple[int, tuple[int, int]]]:
        """The cheapest chain of (vertex, state) reaching the end sentinel, in order."""
        node = len(states) - 1
        state = min(states[node], key=lambda s: states[node][s][0])
        path = []
        while node != -1:
            path.append((node, state))
            _, node, state = states[node][state]
        return path[::-1]

    def _assemble(self, nodes: _Nodes, states: list[dict]) -> Assembly:
        """The cheapest path as an Assembly (see _search and _best_path).

        The segments are read off the junctions on the path: a segment overlap is reached
        only by closing a segment, and closing one opens the next, so the junctions are
        exactly the segment boundaries, the two sentinels included.
        """
        path = self._best_path(states)
        cost = states[path[-1][0]][path[-1][1]][0]
        nodes_on_path = [node for node, _ in path]
        starts, ends = nodes.starts, nodes.ends

        def span(opening: int, closing: int) -> tuple[int, int]:
            return int(starts[opening]), int(ends[closing])

        boundaries = [k for k, node in enumerate(nodes_on_path) if nodes.junction[node]]
        inner = sorted(set(range(1, len(path) - 1)) - set(boundaries))
        return Assembly(
            segments=[span(nodes_on_path[a], nodes_on_path[b])
                      for a, b in zip(boundaries, boundaries[1:])],
            overlaps=[span(nodes_on_path[k], nodes_on_path[k]) for k in boundaries[1:-1]],
            fragments=[span(a, b) for a, b in zip(nodes_on_path, nodes_on_path[1:])],
            fragment_overlaps=[span(nodes_on_path[k], nodes_on_path[k]) for k in inner],
            cost=float(cost),
        )

    def chop(self) -> Assembly:
        """Cut the sequence into segments, and each segment into fragments, at candidate
        overlaps, at the lowest cost.

        The cost is EDGE_PRICE (1) per fragment plus the extra_penalty of every overlap
        used, so with no penalties it is the fewest fragments, and a penalty of p is worth
        p extra fragments: an overlap that passes a constraint only relaxed, or lies off an
        objective's optimum, is used when avoiding it would cost more than that. Nothing
        prices a segment on its own yet, but the offsets do push towards fewer of them: the
        fragments at a segment's ends have to give up room for what is added there, so an
        extra segment can cost an extra fragment.

        The pieces are cut under every rule both levels carry: the fragment lengths, the
        segment lengths, the offsets, and the range each overlap leaves the segment it sits
        in (see _search). Without a fragment level every segment is cut in one piece and
        the fragment lengths are the segment lengths, so the same search serves both cases.

        Candidates that are missing or stale are (re)generated first, on both levels.
        """
        self.gap_check(fragment=False)
        if self.use_fragments:
            self.gap_check(fragment=True)

        nodes = self._merged_candidates()
        states = self._search(nodes)
        if not states[-1]:
            raise NoAssemblyError(self._why_stuck(nodes, states))
        return self._assemble(nodes, states)

    def _why_stuck(self, nodes: _Nodes, states: list[dict]) -> str:
        """Report where the chain of overlaps ran out."""
        n_candidates = len(nodes.starts) - 2
        if n_candidates == 0:
            return ("No candidate overlaps at all: every potential overlap was rejected by the "
                    "constraints. Loosen the thresholds or widen the overlap length range.")

        reached = np.flatnonzero(np.fromiter((bool(s) for s in states), dtype=bool, count=len(states)))
        frontier = int(nodes.ends[reached].max())
        min_edge_len, max_edge_len = self._edge_lengths
        piece = "fragment" if self.use_fragments else "segment"
        where = (f"{n_candidates} candidate overlaps, the chain reaches position {frontier} "
                 f"of {self.seq_len}")

        after = nodes.starts[1:-1][nodes.starts[1:-1] > frontier]
        if after.size:
            nearest = int(after.min())
            return (
                f"No assembly spans the sequence. {where} and stops there: the next usable "
                f"overlap starts at {nearest}, {nearest - frontier} bp further on, which no "
                f"{piece} of {min_edge_len}-{max_edge_len} bp can bridge."
            )
        closing_offset = self.segment_offset_right + self.seq_offset_right
        return (
            f"No assembly spans the sequence. {where}, past the last candidate overlap, but "
            f"no chain closes the final segment on the end of the sequence. That last "
            f"segment has to end on a segment overlap, be "
            f"{self.min_segment_len}-{self.max_segment_len} bp long, stay inside the range "
            f"of every overlap it holds, and close with a {piece} of "
            f"{min_edge_len}-{max_edge_len} bp that still gives up {closing_offset} bp of "
            f"offset. Add candidate segment overlaps near the end, widen the segment "
            f"lengths, or lower the right-hand offsets."
        )
