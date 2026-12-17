from dataclasses import dataclass, field
from typing import NamedTuple, Callable
from abc import ABC, abstractmethod
import inspect
import warnings
import numpy as np
from Bio import SeqIO
import re

from choppy.records import parse_sequence_files

ALPHABET = "ACGT"

def reverse_complement(seq: str) -> str:
    complement = str.maketrans("ACGT", "TGCA")
    return seq.translate(complement)[::-1]

def invalid_bases(seq: str) -> np.ndarray:
    """Positions of the characters of seq that are not A, C, G or T."""
    known = np.zeros(256, dtype=bool)
    for b in ALPHABET.encode(): known[b] = True
    return np.flatnonzero(~known[np.frombuffer(seq.encode(), np.uint8)])

def check_seq(seq: str, name: str = "Sequence") -> str:
    """Return seq unchanged, or raise if it holds anything but A, C, G and T.

    Ambiguity codes are not supported anywhere in choppy: `encode_kmers` has only two bits
    per base, so an unknown base would silently alias a real kmer. Callers that take a
    sequence from outside uppercase it first.
    """
    bad = invalid_bases(seq)
    if bad.size:
        found = sorted({seq[p] for p in bad})
        raise ValueError(
            f"{name} contains {bad.size} character(s) outside {ALPHABET}: {found}, "
            f"first at position {int(bad[0])}. Ambiguity codes are not supported."
        )
    return seq

def valid_kmers(seq: str, kmer: int) -> np.ndarray:
    """Mask of the kmers of seq, True where the kmer is made only of A, C, G and T."""
    bad = np.zeros(len(seq), dtype=np.int64)
    bad[invalid_bases(seq)] = 1
    cumulative = np.concatenate(([0], np.cumsum(bad)))
    return (cumulative[kmer:] - cumulative[:-kmer]) == 0

def encode_kmers(seq: str, kmer: int) -> np.ndarray:
    """Base-4 code of every kmer of seq.

    Only A, C, G and T are encoded; any other character makes the codes of the kmers
    covering it meaningless, so callers either reject such a sequence with `check_seq` or
    drop those kmers with `valid_kmers`.
    """
    lut = np.full(256, 255, np.uint8)
    for i, b in enumerate(b"ACGT"): lut[b] = i
    codes = lut[np.frombuffer(seq.encode(), np.uint8)]
    m = len(codes) - kmer + 1
    enc = np.zeros(m, dtype=np.uint64)
    for j in range(kmer):
        enc = (enc << np.uint64(2)) | codes[j:j + m]
    return enc

@dataclass(frozen=True)
class OverlapGrid:
    """Converts between overlap coordinates and condition map cells.

    Row i is the overlap start, column j the overlap length offset from min_len, so cell
    (i, j) is the overlap (i, i + min_len + j). min_len and max_len are overlap lengths,
    not segment or fragment lengths.

    `cell` and `overlap` take scalars or arrays. The whole grid at once is `starts` (a
    column), `lengths` (a row) and `ends` (the full grid the two broadcast to), so a rule
    over every overlap is written as one expression instead of rebuilt index arithmetic.
    """
    seq_len: int
    min_len: int
    max_len: int

    @property
    def shape(self) -> tuple[int, int]:
        return (self.seq_len - self.min_len + 1, self.max_len - self.min_len + 1)

    def check_cell(self, i, j) -> None:
        """Raise unless (i, j) is a cell of this grid. Takes scalars or arrays."""
        n_starts, n_lens = self.shape
        if np.any(np.less(i, 0)) or np.any(np.greater_equal(i, n_starts)) \
                or np.any(np.less(j, 0)) or np.any(np.greater_equal(j, n_lens)):
            raise ValueError(f"Cell ({i}, {j}) is out of bounds {self.shape}")

    def cell(self, start, end):
        """Convert an overlap (start, end) to a cell in the condition map."""
        length = np.subtract(end, start)
        if np.any(length < self.min_len) or np.any(length > self.max_len):
            raise ValueError(f"Overlap length {length} is out of bounds [{self.min_len}, {self.max_len}]")
        i = start
        j = length - self.min_len
        # the end is deliberately not bounded: the grid holds cells whose overlap runs past
        # the end of the sequence, and edge_mask is what drops them.
        self.check_cell(i, j)
        return i, j

    def overlap(self, i, j):
        """Convert a cell in the condition map to an overlap (start, end)."""
        self.check_cell(i, j)
        start = i
        end = start + self.min_len + j
        return start, end

    @property
    def starts(self) -> np.ndarray:
        """Overlap start of each row, shaped (n_starts, 1) to broadcast over the grid."""
        return np.arange(self.shape[0], dtype=np.int64)[:, None]

    @property
    def lengths(self) -> np.ndarray:
        """Overlap length of each column, shaped (1, n_lens) to broadcast over the grid."""
        return np.arange(self.min_len, self.max_len + 1, dtype=np.int64)[None, :]

    @property
    def ends(self) -> np.ndarray:
        """Overlap end of every cell, shaped (n_starts, n_lens)."""
        return self.starts + self.lengths

    def slices(self, sub: "OverlapGrid") -> tuple[slice, slice]:
        """The rows and columns of this grid that hold sub, a grid over the same sequence
        whose length range lies inside this one's.

        Cell (i, j) of sub is the overlap (i, i + sub.min_len + j), which is cell
        (i, j + sub.min_len - min_len) here; sub has fewer starts when its min_len is
        larger, and those are the first rows.
        """
        if sub.seq_len != self.seq_len:
            raise ValueError(f"{sub} is over a sequence of {sub.seq_len}, not {self.seq_len}")
        if sub.min_len < self.min_len or sub.max_len > self.max_len:
            raise ValueError(
                f"Overlap lengths [{sub.min_len}, {sub.max_len}] of {sub} are not within "
                f"[{self.min_len}, {self.max_len}]"
            )
        offset = sub.min_len - self.min_len
        return slice(0, sub.shape[0]), slice(offset, offset + sub.shape[1])

    def rows_inside(self, start: int | None = None, end: int | None = None) -> tuple[int, int] | None:
        """The overlap starts [first, last] with at least one overlap of this grid lying wholly
        inside [start, end), or None when no overlap fits there. None leaves that side open.

        The shortest overlap is the last to fit, so last is the start of the overlap of
        min_len that ends at end.
        """
        first = 0 if start is None else max(int(start), 0)
        hi = self.seq_len if end is None else int(end)
        last = min(hi - self.min_len, self.shape[0] - 1)
        return (first, last) if first <= last else None

    def edge_mask(self, min_edge_len: int, start: int | None = None, end: int | None = None) -> np.ndarray:
        """
        Cells whose overlap can be used: the ones that leave room for a segment/fragment of
        at least min_edge_len at both sequence edges.

        start and end narrow it further to the overlaps lying wholly inside [start, end)
        (start <= overlap start, overlap end <= end); None leaves that side open.
        """
        mask = (self.ends >= min_edge_len) & (self.starts <= self.seq_len - min_edge_len)
        if start is not None:
            mask &= self.starts >= start
        if end is not None:
            mask &= self.ends <= end
        return mask

@dataclass
class OverlapMap:
    """One scorer's scores over a grid.

    values holds the stored scores, float16 in [0, 1] with 0 the best end (see
    AbstractScorer.build_map), and NaN for cells that cannot be used. A stored score s
    stands for the real value offset + scale * s in the scorer's own units; scale is
    negative when higher real values are better, and offset carries any negative range.
    The real values are computed in float64, so they cannot overflow float16.
    """
    grid: OverlapGrid
    values: np.ndarray
    scale: float = 1.0
    offset: float = 0.0

    def _real(self, stored):
        return self.offset + self.scale * np.asarray(stored, dtype=np.float64)

    def get_cell(self, i: int, j: int) -> np.float64:
        self.grid.check_cell(i, j)
        return self._real(self.values[i, j])[()]

    def get_overlap(self, start: int, end: int) -> np.float64:
        i, j = self.grid.cell(start, end)
        return self._real(self.values[i, j])[()]

    def get_values(self) -> np.ndarray:
        return self._real(self.values)

    def view(self, grid: OverlapGrid) -> "OverlapMap":
        """This map seen through grid, a sub-grid of its own (see OverlapGrid.slices).

        The values are a numpy view, not a copy: the two maps share their memory.
        """
        rows, cols = self.grid.slices(grid)
        return OverlapMap(grid, self.values[rows, cols], self.scale, self.offset)

@dataclass(frozen=True)
class AbstractScorer(ABC):
    """Scores every overlap of a grid: the map-building half of a condition.

    A scorer holds only the parameters that shape its map, never thresholds, so it is
    frozen and hashed by those parameters: two equal scorers would build the same map.
    Subclasses must be frozen dataclasses too.
    """

    def build_map(self, seq: str, grid: OverlapGrid) -> OverlapMap:
        """Score every overlap of grid.

        Stored scores run from 0 to 1, and 0 is the best end whenever the scorer has one.
        A two-sided quantity, checked against a window, has no best end: there 0 is the
        low end and scale is positive. offset and scale, returned by _fill, turn the
        stored scores into real values (see OverlapMap).

        Cells that cannot be used are NaN: the ones whose overlap runs past the end of the
        sequence, whatever _fill wrote there, and any that _fill left unwritten. NaN fails
        every threshold comparison, so such cells are infeasible for any condition.
        """
        if len(seq) != grid.seq_len:
            raise ValueError(f"Sequence is {len(seq)} long but the grid is for {grid.seq_len}")
        values = np.full(grid.shape, np.nan, dtype=np.float16)
        offset, scale = self._fill(seq, grid, values)
        values[grid.ends > grid.seq_len] = np.nan
        return OverlapMap(grid, values, float(scale), float(offset))

    @abstractmethod
    def _fill(self, seq: str, grid: OverlapGrid, values: np.ndarray) -> tuple[float, float]:
        """Write the stored scores into values (shaped like grid, pre-filled with NaN) and
        return (offset, scale), which turn them into the scorer's own units:
        real = offset + scale * stored. A cell left unwritten stays NaN, unusable."""

@dataclass(frozen=True)
class AbstractProfiler(ABC):
    """Profiles every position of a sequence: the build half of a local condition.

    Where a scorer answers "how good is this overlap", a profiler answers "how far from
    here can the assembly reach before the rule breaks". Its answer is a pair of boundary
    positions per profiled position, read at a level: the strength of the violation that
    bounds the range. For LocalHomology a level is a number of copies of the k-mer.

    Levels are not declared up front. The profiler says which level answers a given
    threshold (level_of), and OverlapProfile builds that level's boundaries on demand and
    keeps them, so the levels in hand are exactly the ones some condition has asked for.
    Like a scorer, a profiler holds only the parameters that shape the profile, never
    thresholds, so it is frozen and hashed by them: two equal profilers would build the
    same profile. Subclasses must be frozen dataclasses too.
    """
    max_range: int

    def __post_init__(self) -> None:
        if isinstance(self.max_range, bool) or not isinstance(self.max_range, (int, np.integer)):
            raise TypeError(f"max_range must be an int, got {self.max_range!r}")
        if self.max_range <= 0:
            raise ValueError(f"max_range must be positive, got {self.max_range}")

    def build_profile(self, seq: str, grid: OverlapGrid) -> "OverlapProfile":
        """An empty profile of seq over grid.

        The one-off work every level reuses is done here, but no level is built until a
        condition reads one (see OverlapProfile.ensure).
        """
        if len(seq) != grid.seq_len:
            raise ValueError(f"Sequence is {len(seq)} long but the grid is for {grid.seq_len}")
        return OverlapProfile(self, grid, self._prepare(seq))

    def level_of(self, max_val: float) -> int:
        """The level whose boundaries answer the threshold max_val.

        A level is a count of copies here, so max_val = m is answered by level m + 1: the
        range ends where the (m + 1)-th copy takes the count past m. A profiler whose
        violation is continuous would instead snap max_val into its own grid of levels.
        """
        return int(max_val) + 1

    def n_positions(self, seq_len: int) -> int:
        """How many positions of a sequence of seq_len this profiler profiles."""
        return max(seq_len - self.unit + 1, 0)

    @property
    @abstractmethod
    def unit(self) -> int:
        """How far one profiled position reaches, so an overlap [start, end) holds the
        positions start .. end - unit."""

    @abstractmethod
    def _prepare(self, seq: str):
        """Whatever every level of this sequence reuses, computed once. It is handed back
        to _level_boundaries as it is; OverlapProfile only passes it along."""

    @abstractmethod
    def _level_boundaries(self, state, level: int) -> tuple[np.ndarray, np.ndarray]:
        """The range of each profiled position at level, as two int64 arrays of absolute
        positions: lo, the first position the range may hold, and hi, its exclusive end.

        A position with no violation at that level at all keeps the whole sequence,
        0 and seq_len, which bounds nothing when the ranges are intersected.  max_range
        is not applied here: it is measured from an overlap's own edges, so
        OverlapProfile.cell_reach applies it once the positions have been intersected.
        """


def _reach_dtype(cap: int) -> type:
    """The smallest dtype that holds a reach capped at cap.

    The per-cell reaches are the one thing a profile keeps per grid, so they are stored
    small: a cap of a few thousand bases (max_range is the span of a co-assembled piece)
    fits in two bytes, a quarter of the absolute positions they replace.
    """
    return np.uint16 if cap < 2 ** 16 else np.int32


def _reach_legend(ax):
    """Lay the legend of a reach plot out as one horizontal strip above the points.

    The points sit in two dense bands at +/- max_range with the dips between them, so
    matplotlib's "best" placement drops the legend in the middle, over the only part
    worth reading.  Extra y-margin makes the headroom the strip then sits in.
    """
    ax.margins(y=0.3)
    ax.legend(fontsize=8, framealpha=0.9, loc="upper center",
              ncol=len(ax.get_legend_handles_labels()[0]))


@dataclass
class OverlapProfile:
    """One profiler's ranges over a grid: the local counterpart of OverlapMap.

    rows holds the boundaries per level, {level: (lo, hi)}, each an int64 array of
    absolute positions with one entry per profiled position. They are built on demand by
    ensure and kept, so a profile holds exactly the levels its conditions have asked for.
    cell_reach turns a threshold into the reach of every cell of the grid, and cell_ranges
    into the absolute range.

    The rows do not depend on the overlap lengths, only on the sequence, so every view of
    this profile shares them (and the growth of them); only the per-cell reaches are built
    per grid.
    """
    profiler: AbstractProfiler
    grid: OverlapGrid
    state: object = field(repr=False)
    rows: dict[int, tuple[np.ndarray, np.ndarray]] = field(default_factory=dict, repr=False)
    reaches: dict[int, tuple[np.ndarray, np.ndarray]] = field(default_factory=dict, repr=False)

    @property
    def levels(self) -> list[int]:
        """The levels built so far, ascending."""
        return sorted(self.rows)

    def ensure(self, level: int) -> tuple[np.ndarray, np.ndarray]:
        """The boundaries at level, built now if they are not in hand yet, along with
        every level below it that is still missing.

        Distinct copies lie at distinct distances, so a level whose boundaries are
        everywhere the same as the one below it has found no further copy anywhere, and
        every deeper level is that same row: it is reused instead of built.
        """
        if level < 1:
            raise ValueError(f"A level must be at least 1, got {level}")
        if level not in self.rows:
            for n in range(max(self.rows, default=0) + 1, level + 1):
                below = self.rows.get(n - 1)
                row = self.profiler._level_boundaries(self.state, n)
                if below is not None and np.array_equal(row[0], below[0]) \
                        and np.array_equal(row[1], below[1]):
                    self.rows.update({deeper: below for deeper in range(n, level + 1)})
                    break
                self.rows[n] = row
        return self.rows[level]

    def positions(self, max_val: float) -> tuple[np.ndarray, np.ndarray]:
        """The range of every profiled position at the threshold max_val."""
        return self.ensure(self.profiler.level_of(max_val))

    def cell_reach(self, max_val: float) -> tuple[np.ndarray, np.ndarray]:
        """How far the range of every cell of the grid reaches at the threshold max_val,
        as (back, forward), both shaped like the grid.

        Each is measured from the overlap's far edge, so it is the longest piece that can
        end on the overlap (back) or start on it (forward), the overlap included:
        back = end - lo and forward = hi - start. An overlap is only as clean as its worst
        position, so its range is the intersection of the ranges of the positions it
        holds.

        Both are capped at the profiler's max_range, and a capped value means "nothing
        bounds this side as far as the profiler looked". Cached per level, so conditions
        on one threshold share the work; this compact form is what a profile keeps, and
        cell_ranges derives the positions from it.
        """
        level = self.profiler.level_of(max_val)
        reach = self.reaches.get(level)
        if reach is None:
            lo, hi = self._cell_ranges(*self.ensure(level))
            cap = self.profiler.max_range
            dtype = _reach_dtype(cap)
            reach = (np.minimum(self.grid.ends - lo, cap).astype(dtype),
                     np.minimum(hi - self.grid.starts, cap).astype(dtype))
            self.reaches[level] = reach
        return reach

    def to_range(self, back: np.ndarray, forward: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """The reaches of cell_reach as absolute positions (lo, hi), shaped like the grid.

        A side the profiler left at max_range is reported as the sequence edge, 0 or
        seq_len. Nothing bounds it within the horizon, and the horizon is the span of the
        piece the overlap has to sit in, so no border that piece could take lies outside
        the range: it constrains nothing, exactly as the whole sequence does. Saying so
        plainly, instead of handing back the horizon, keeps "unbounded" a single value
        rather than one that drifts with the overlap's own position and length.
        """
        cap = self.profiler.max_range
        lo = np.where(back >= cap, 0, self.grid.ends - back)
        hi = np.where(forward >= cap, self.grid.seq_len, self.grid.starts + forward)
        return lo, hi

    def cell_ranges(self, max_val: float) -> tuple[np.ndarray, np.ndarray]:
        """The range of every cell of the grid at the threshold max_val, as (lo, hi), both
        shaped like the grid (see cell_reach and to_range).

        Derived on each call, not cached: these are the wide arrays the reaches stand in
        for.
        """
        return self.to_range(*self.cell_reach(max_val))

    def _cell_ranges(self, lo: np.ndarray, hi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Intersect the per-position ranges over every cell: a running max of lo and min
        of hi along the length axis, as KmerHomology._fill accumulates its worst score.

        An overlap too short to hold one whole position has no evidence against it, so it
        keeps the whole sequence. Those are the first `unit - min_len` length columns.
        """
        grid, unit = self.grid, self.profiler.unit
        cell_lo = np.zeros(grid.shape, dtype=np.int64)
        cell_hi = np.full(grid.shape, grid.seq_len, dtype=np.int64)
        n_short = min(max(unit - grid.min_len, 0), grid.shape[1])
        if n_short == grid.shape[1] or lo.size == 0:  # no overlap here holds a whole position
            return cell_lo, cell_hi

        # the padding only reaches overlaps past the sequence end, which the edge mask
        # drops; it is neutral, so it bounds nothing
        pad = grid.max_len - grid.min_len
        padded_lo = np.concatenate([lo, np.zeros(pad, dtype=np.int64)])
        padded_hi = np.concatenate([hi, np.full(pad, grid.seq_len, dtype=np.int64)])
        width = grid.max_len - unit + 1
        worst_lo = np.maximum.accumulate(
            np.lib.stride_tricks.sliding_window_view(padded_lo, width), axis=1)
        worst_hi = np.minimum.accumulate(
            np.lib.stride_tricks.sliding_window_view(padded_hi, width), axis=1)
        # column j is the overlap of length min_len + j, whose last position starts at
        # offset min_len + j - unit; the short columns above are the negative ones.
        take = max(grid.min_len - unit, 0)
        cell_lo[:, n_short:] = worst_lo[:, take:]
        cell_hi[:, n_short:] = worst_hi[:, take:]
        return cell_lo, cell_hi

    @property
    def n_positions(self) -> int:
        """How many positions of the sequence are profiled."""
        return self.profiler.n_positions(self.grid.seq_len)

    def reach(self, max_val: float, a: int = 0, b: int | None = None) -> tuple[np.ndarray, np.ndarray]:
        """How far the range of each profiled position in [a, b) reaches, as (back, forward):
        the slack on each side of the position itself, in bases.

        back is <= 0 and forward >= 0, both measured from the position's own span (back
        from its start, forward from its end), and both bounded by max_range, exactly as
        cell_ranges bounds an overlap: this is the range of a window holding that one
        position and nothing else. So the two saturate together at max_range where nothing
        bounds the position, and the sequence ends cut them short near the edges.
        """
        lo, hi = self.positions(max_val)
        if b is None:
            b = self.n_positions
        if not 0 <= a < b <= self.n_positions:
            raise ValueError(f"Position range [{a}, {b}) must be non-empty and within "
                             f"[0, {self.n_positions})")
        positions = np.arange(a, b, dtype=np.int64)
        unit, reach = self.profiler.unit, self.profiler.max_range
        back = np.maximum(lo[a:b], positions - reach) - positions
        forward = np.minimum(hi[a:b], positions + unit + reach) - positions - unit
        return back, forward

    # ---- visualization -------------------------------------------------------------
    # matplotlib is an optional dependency (the `plot` extra), so it is imported only
    # when a plot is drawn.

    def plot_reach(self, max_val: float = 0, a: int = 0, b: int | None = None, ax=None,
                   neighbours: bool = True, label: str | None = None):
        """Plot how far each profiled position in [a, b) reaches at the threshold max_val,
        0 (tolerate nothing) by default: forward above the axis, back below it (see reach).

        The picture is two flat lines at +/- max_range, where nothing bounds a position,
        dipping towards 0 wherever a violation closes in -- and a dip towards 0 on both
        sides at once is a position no fragment can be built around.

        neighbours adds, in fainter points of their own colour, what one level either way
        would give: in green the wider reach of tolerating one more violation
        (max_val + 1), in red the narrower one of tolerating one less (max_val - 1, where
        there is one). A looser level always lies outside the main points and a stricter
        one inside, so the two read apart by position as well as by colour. A level
        identical to the main one, which is what a level past the last violation gives, is
        left out.

        Draws on ax if given, otherwise on a new figure, and returns the axes.
        """
        if ax is None:
            import matplotlib.pyplot as plt
            _, ax = plt.subplots(figsize=(8, 4))
        if b is None:
            b = self.n_positions
        positions = np.arange(a, b)

        def draw(back, forward, **style):
            """One level: every position twice, forward above the axis and back below."""
            ax.scatter(np.concatenate([positions] * 2), np.concatenate([forward, back]),
                       **style)

        # the main level first, so it heads the legend; zorder keeps it on top either way
        main = self.reach(max_val, a, b)
        draw(*main, s=8, zorder=3, color="tab:blue",
             label=f"max_val = {max_val:g}" if label is None else label)
        wider = {-1: ("stricter", "tab:red"), 1: ("looser", "tab:green")}
        for step in (-1, 1) if neighbours else ():
            other = max_val + step
            if other < 0:
                continue
            neighbour = self.reach(other, a, b)
            if np.array_equal(neighbour, main):
                continue  # this level bounds nothing the main one does not
            which, color = wider[step]
            draw(*neighbour, s=5, alpha=0.5, zorder=2, color=color,
                 label=f"max_val = {other:g} ({which})")

        reach = self.profiler.max_range
        for edge in (-reach, reach):
            ax.axhline(edge, color="0.45", linestyle="--", linewidth=1,
                       label=f"max_range = {reach}" if edge > 0 else None)
        ax.axhline(0, color="0.3", linewidth=1)
        ax.set_xlabel("position")
        ax.set_ylabel("back  <-  reach  ->  forward")
        ax.set_title(f"{type(self.profiler).__name__}: positions in [{a}, {b})")
        ax.grid(True, color="0.9")
        _reach_legend(ax)
        return ax

    def view(self, grid: OverlapGrid) -> "OverlapProfile":
        """This profile seen through grid, a sub-grid of its own (see OverlapGrid.slices).

        The rows are the same objects, not copies, so a level built through either profile
        is in hand for both; the per-cell reaches belong to the grid and are not shared.
        """
        self.grid.slices(grid)  # raises unless grid fits this one
        return OverlapProfile(self.profiler, grid, self.state, self.rows)

class Applied(NamedTuple):
    """One reading of the grid by a condition: where it admits an overlap, at what price,
    with what range (see Condition.applied).

    penalty is one value per cell, or one value for every cell admitted. admitted is the
    mask of the cells this reading allows at all; the penalty elsewhere is inf. reach is
    the (back, forward) the range leaves them, as the profile that built it keeps them and
    shared with it, with profile to turn that back into positions -- or None where the
    reading claims no bound, which is every map condition and a local one outside its area.
    """
    penalty: "float | np.ndarray"
    admitted: np.ndarray
    profile: "OverlapProfile | None" = None
    reach: "tuple[np.ndarray, np.ndarray] | None" = None

    def as_grids(self, grid: OverlapGrid) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """This reading as three grids, (penalties, lo, hi): the penalty with inf wherever
        it admits nothing, and the range in absolute positions, the whole sequence where
        it claims no bound."""
        penalties = np.where(self.admitted, self.penalty, np.inf)
        if self.reach is None:
            return (penalties, np.zeros(grid.shape, dtype=np.int64),
                    np.full(grid.shape, grid.seq_len, dtype=np.int64))
        lo, hi = self.profile.to_range(*self.reach)
        # outside its own mask a reading says nothing, so it bounds nothing there either
        return (penalties, np.where(self.admitted, lo, 0),
                np.where(self.admitted, hi, grid.seq_len))


def _cheapest(readings, grid: OverlapGrid) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The cheapest reading of every cell, as (penalties, lo, hi): the smallest penalty
    any of them gives it, with the range of the reading that gave it. Takes the readings as
    (penalties, lo, hi) triples, so a single condition's and a whole level's go through the
    same collapse.

    Ties go to the earlier reading, so a condition that puts its main version first keeps
    that one's answer wherever a relaxed version is no dearer.
    """
    best = None
    for penalties, lo, hi in readings:
        if best is None:
            best = (penalties, lo, hi)
            continue
        better = penalties < best[0]
        for kept, found in zip(best, (penalties, lo, hi)):
            kept[better] = found[better]
    if best is None:  # no reading admits anything anywhere
        return (np.full(grid.shape, np.inf), np.zeros(grid.shape, dtype=np.int64),
                np.full(grid.shape, grid.seq_len, dtype=np.int64))
    return best


class Relaxed(NamedTuple):
    """One relaxed version of a condition (see Condition.add_relaxed). A bound left None
    follows the main one; id is what Condition.remove_relaxed takes."""
    id: int
    min_val: float | None
    max_val: float | None
    extra_penalty: float
    start: int | None
    end: int | None


# the colours of the relaxed versions in plot_rows, cycled per condition
_RELAXED_COLORS = ("tab:pink", "tab:orange", "tab:olive")

THRESHOLDS = ("min_val", "max_val", "opt_val", "start", "end")
_UNSET = object()  # "not given" for Condition.update, where None means "remove"


def _same(a, b) -> bool:
    """Whether two threshold values are the same, None included."""
    if a is None or b is None:
        return a is b
    return a == b


Penalty = Callable[[np.ndarray, float], np.ndarray]
"""How much an objective charges for a score off its optimum: (scores, opt_val) -> one
penalty per score, finite, >= 0 and 0 at opt_val itself (see Condition)."""


@dataclass(frozen=True)
class LinearPenalty:
    """The default objective penalty: weight per unit of distance from opt_val, in the
    scorer's own units, the same either side of it.

    Penalties are counted in segments (see Fragmentor.chop), so with the default weight of
    1 an overlap whose score is one unit off the optimum costs as much as one more segment.
    """
    weight: float = 1.0

    def __post_init__(self) -> None:
        if not np.isfinite(self.weight) or self.weight < 0:
            raise ValueError(f"LinearPenalty weight must be finite and >= 0, got {self.weight}")

    def __call__(self, values: np.ndarray, opt_val: float) -> np.ndarray:
        return self.weight * np.abs(values - opt_val)


# scores around opt_val (added to it) that a new penalty is tried on, the fourth being opt_val
_PENALTY_PROBE = np.array([-10.0, -1.0, -0.1, 0.0, 0.1, 1.0, 10.0])


def _penalty_problem(got: np.ndarray, n: int) -> tuple[str, int | None] | None:
    """What is wrong with got as the penalties of n scores, and the first score it is wrong
    for when there is one; None when nothing is."""
    if got.shape != (n,):
        return f"returned shape {got.shape} for {n} scores, not one penalty per score", None
    for bad, what in ((np.isnan(got), "NaN"), (np.isinf(got), "inf"), (got < 0, "a negative value")):
        if bad.any():
            first = int(np.argmax(bad))
            return f"returned {what} ({got[first]})", first
    return None


@dataclass(eq=False)
class Condition:
    """A scorer with thresholds: a constraint (min_val and/or max_val), an objective
    (opt_val), or both.

    It compares by identity, unlike its scorer: two conditions on the same scorer are
    still separate conditions. The map is attached by the owning Overlaps. name is
    optional; when set it must be unique on the level, which can then look it up by it.

    start and end limit the condition to an area of the sequence: it applies only to the
    overlaps lying wholly inside [start, end), and admits every other overlap. None leaves
    that side open. An area reaching past the sequence is cut back to it with a warning
    (start below 0 at once, end past the sequence once the condition is bound and the
    length is known).

    An overlap straddling an area boundary is wholly inside neither side, so conditions
    that split the sequence into abutting areas (e.g. [0, 1000) and [1000, None)) leave the
    overlaps across the split unchecked. Let neighbouring areas overlap by at least the
    longest overlap to cover them.

    As an objective, a condition charges each overlap in its area for how far its score is
    from opt_val: penalty(scores, opt_val), LinearPenalty() by default. The charge is
    counted in segments, like a relaxed penalty, and adds to it (see feasible). penalty can
    be any function of that form, working on whole arrays; it is tried on a few scores
    around opt_val when the condition is made, and checked again on the real scores each
    time it is applied. It is fixed once the condition is made.

    The thresholds and the area can be changed after the condition is added, with update
    or by plain assignment (`c.max_val = 3`, `c.start = 100`). Every change that alters a
    value bumps version, which is how the owning level notices that its candidates are
    out of date. A change that would leave no threshold at all, or an empty area, is
    refused and leaves the condition as it was. The scorer cannot be swapped once the
    condition is bound: its map would no longer match it.
    """
    scorer: AbstractScorer | AbstractProfiler
    min_val: np.float16 | None = None
    max_val: np.float16 | None = None
    opt_val: np.float16 | None = None
    start: int | None = None
    end: int | None = None
    name: str | None = None
    penalty: Penalty = field(default_factory=LinearPenalty)
    # changed only through add_relaxed and remove_relaxed, which bump version; a tuple of
    # Relaxed, so it cannot be changed in place, and kept sorted by extra_penalty, largest first
    relaxed: tuple[Relaxed, ...] = field(default=(), init=False, repr=False)
    _next_relaxed_id: int = field(default=0, init=False, repr=False)
    map: OverlapMap | OverlapProfile | None = field(default=None, init=False, repr=False)
    version: int = field(default=0, init=False, repr=False)

    def __new__(cls, scorer=None, *args, **kwargs):
        """A Condition handed a profiler instead of a scorer is a LocalCondition.

        So a user writes Condition(...) either way, while the local behaviour lives in one
        subclass instead of in branches through every method here. scorer has a default
        because copy and pickle call __new__ with no arguments.
        """
        if cls is Condition and isinstance(scorer, AbstractProfiler):
            return object.__new__(LocalCondition)
        return object.__new__(cls)

    def __post_init__(self) -> None:
        self.start, self.end = self._fit_area(self.start, self.end, None)
        self._check_thresholds(self.min_val, self.max_val, self.opt_val, self.start, self.end)
        self._check_penalty(self.penalty, 0.0 if self.opt_val is None else float(self.opt_val))
        # __init__ leaves an init=False field with a plain default to the class attribute,
        # so version only reaches the instance here: its presence in __dict__ marks the
        # end of construction, after which threshold assignments go through update
        object.__setattr__(self, "version", 0)

    @staticmethod
    def _check_thresholds(min_val, max_val, opt_val, start, end) -> None:
        if min_val is None and max_val is None and opt_val is None:
            raise ValueError("Condition has no thresholds or objectives set: it is neither a constraint "
                             "nor an objective")
        Condition._check_bounds(min_val, max_val, "Condition")
        if opt_val is not None and np.isnan(opt_val):
            raise ValueError("Condition opt_val is NaN")
        if start is not None and end is not None and start >= end:
            raise ValueError(f"Condition start {start} must be less than end {end}")

    @staticmethod
    def _check_bounds(min_val, max_val, what: str) -> None:
        """Refuse a NaN bound, which would silently fail every comparison, and a floor
        above the ceiling, which nothing can satisfy."""
        for name, value in (("min_val", min_val), ("max_val", max_val)):
            if value is not None and np.isnan(value):
                raise ValueError(f"{what} {name} is NaN")
        if min_val is not None and max_val is not None and min_val > max_val:
            raise ValueError(f"{what} min_val {min_val} is above max_val {max_val}")

    @staticmethod
    def _check_penalty(penalty, opt_val: float) -> None:
        """Refuse a penalty that cannot be called as penalty(scores, opt_val), or that
        gives, for a few scores around opt_val, anything but one finite penalty >= 0 per
        score with 0 at opt_val itself. The real scores are checked again when it is
        applied (see _objective_penalties), since these few cannot stand for them all."""
        if not callable(penalty):
            raise TypeError(f"Condition penalty must be callable, got {penalty!r}")
        probe = opt_val + _PENALTY_PROBE
        try:
            signature = inspect.signature(penalty)
        except (TypeError, ValueError):  # some builtins have none to read; the call below still tests it
            signature = None
        if signature is not None:
            try:
                signature.bind(probe, opt_val)
            except TypeError as e:
                raise TypeError(f"Condition penalty must take (scores, opt_val): {e}") from None
        try:
            got = np.asarray(penalty(probe, opt_val), dtype=np.float64)
        except Exception as e:
            raise ValueError(f"Condition penalty failed on the scores {probe} around opt_val "
                             f"{opt_val}: {e!r}") from e
        problem = _penalty_problem(got, len(probe))
        if problem is not None:
            message, first = problem
            at = "" if first is None else f" for the score {probe[first]}"
            raise ValueError(f"Condition penalty {message}{at} (opt_val {opt_val}); it must give "
                             f"one finite penalty >= 0 per score")
        at_opt = got[int(np.flatnonzero(_PENALTY_PROBE == 0)[0])]
        if not np.isclose(at_opt, 0.0, rtol=0.0, atol=1e-9):
            raise ValueError(f"Condition penalty is {at_opt} at opt_val {opt_val} itself; it must be 0 there")

    @staticmethod
    def _fit_area(start, end, grid: OverlapGrid | None) -> tuple[int | None, int | None]:
        """start and end as plain ints, cut back to the sequence with a warning for each
        side that reaches past it.

        Without a grid the sequence length is not known yet, so only start is cut back;
        bind fits the area again once it is. start >= end is left to _check_thresholds.
        """
        for name, value in (("start", start), ("end", end)):
            if value is not None and (isinstance(value, bool)
                                      or not isinstance(value, (int, np.integer))):
                raise TypeError(f"Condition {name} must be an int or None, got {value!r}")
        start = None if start is None else int(start)
        end = None if end is None else int(end)
        if start is not None and start < 0:
            warnings.warn(f"Condition start {start} is before the sequence start; using 0",
                          stacklevel=4)
            start = 0
        if grid is None:
            return start, end
        if end is not None and end > grid.seq_len:
            warnings.warn(f"Condition end {end} is past the sequence end; using {grid.seq_len}",
                          stacklevel=4)
            end = grid.seq_len
        lo = 0 if start is None else start
        hi = grid.seq_len if end is None else end
        if lo >= hi:
            raise ValueError(f"Condition area [{start}, {end}) lies outside the sequence "
                             f"of {grid.seq_len}")
        if hi - lo < grid.min_len:
            warnings.warn(f"Condition area [{lo}, {hi}) is shorter than the shortest overlap "
                          f"({grid.min_len}), so the condition admits every overlap",
                          stacklevel=4)
        return start, end

    def __setattr__(self, name: str, value) -> None:
        if "version" not in self.__dict__:  # still inside __init__
            super().__setattr__(name, value)
        elif name in THRESHOLDS:
            self.update(**{name: value})
        elif name == "scorer" and self.map is not None:
            raise AttributeError("The scorer of a bound condition cannot be changed: add a new Condition")
        elif name == "relaxed":
            raise AttributeError("Relaxed conditions cannot be assigned: use add_relaxed / remove_relaxed")
        elif name == "penalty":
            raise AttributeError("The penalty of a condition is fixed once it is made: make a new "
                                 "Condition with the one you want")
        else:
            super().__setattr__(name, value)

    def update(self, min_val=_UNSET, max_val=_UNSET, opt_val=_UNSET, start=_UNSET, end=_UNSET) -> None:
        """Change any of the thresholds and area bounds at once; None removes one, an
        omitted one is kept.

        The new set is checked as a whole before anything is changed, so a condition can
        be turned from a constraint into an objective, or its area moved, in one call.
        version is bumped once, and only if some value actually changed.
        """
        given = {"min_val": min_val, "max_val": max_val, "opt_val": opt_val, "start": start, "end": end}
        new = {k: (getattr(self, k) if v is _UNSET else v) for k, v in given.items()}
        new["start"], new["end"] = self._fit_area(new["start"], new["end"], self.grid)
        self._check_thresholds(**new)
        changed = {k: v for k, v in new.items() if not _same(v, getattr(self, k))}
        if not changed:
            return
        for k, v in changed.items():
            object.__setattr__(self, k, v)
        object.__setattr__(self, "version", self.version + 1)

    @property
    def grid(self) -> OverlapGrid | None:
        return None if self.map is None else self.map.grid

    @property
    def label(self) -> str:
        """The name if there is one, otherwise the scorer's class name; used in plots."""
        return self.name if self.name is not None else type(self.scorer).__name__

    @property
    def lower(self) -> float:
        """min_val, or -inf when it is not set: a floor that can always be compared against.

        Read-only and computed on each access, so it always follows min_val."""
        return -np.inf if self.min_val is None else float(self.min_val)

    @property
    def upper(self) -> float:
        """max_val, or +inf when it is not set (see lower)."""
        return np.inf if self.max_val is None else float(self.max_val)

    @property
    def is_local(self) -> bool:
        """Whether this condition reads ranges off a profile rather than scores off a map
        (see LocalCondition)."""
        return False

    @property
    def is_constraint(self) -> bool:
        return self.min_val is not None or self.max_val is not None

    @property
    def is_objective(self) -> bool:
        return self.opt_val is not None

    def bind(self, overlap_map: OverlapMap | OverlapProfile) -> None:
        """Attach the map, or the profile, this condition reads from, normally by the
        owning Overlaps. A condition belongs to one level only, so it is bound once."""
        if self.map is not None:
            raise ValueError(
                f"Condition is already bound to a map on {self.map.grid}. "
                f"Use a separate Condition for the other level."
            )
        # the sequence length is known only now; fitting first leaves a condition whose
        # area is refused unbound. Not a change of the area, so version stays.
        start, end = self._fit_area(self.start, self.end, overlap_map.grid)
        object.__setattr__(self, "start", start)
        object.__setattr__(self, "end", end)
        self.map = overlap_map

    def feasible(self, min_edge_len: int | None = None) -> np.ndarray:
        """Penalty of each overlap under this condition: its constraint part plus its
        objective part, counted in segments.

        min_edge_len is ignored: a map condition judges an overlap by its own score, and
        the shortest segment or fragment is applied once by generate_candidates. It is in
        the signature so that feasible can be called the same way on any condition, local
        or not (see LocalCondition.feasible).

        As a constraint: 0 where the overlap passes, i.e. lies within [lower, upper], or
        lies outside the condition's area; otherwise the smallest extra_penalty among the
        relaxed versions it passes; inf where it passes none. An overlap passes only if it
        satisfies both bounds at once. A NaN score fails every comparison, so it is never
        admitted by the thresholds (only by lying outside the area). A condition with
        neither bound set is not a constraint and admits everything.

        As an objective: penalty(score, opt_val) added for each overlap inside the area,
        and nothing outside it. A NaN score inside the area marks an overlap that cannot
        be used (see AbstractScorer.build_map), so it gets inf, as a constraint gives it.
        """
        if self.map is None:
            raise ValueError("Condition must be bound to a map before feasible")
        values = self.map.get_values()
        outside = ~self.grid.edge_mask(self.grid.min_len, self.start, self.end)
        penalties = (self._constraint_penalties(values, outside) if self.is_constraint
                     else np.zeros(values.shape))
        if self.is_objective:
            penalties += self._objective_penalties(values, outside)
        return penalties

    def applied(self, min_edge_len: int | None = None) -> list[Applied]:
        """How this condition reads the grid, as one Applied reading or several.

        A map condition reads it one way. Its relaxed versions differ only in whether they
        admit an overlap, never in what admitting it gives the assembly, so the cheapest
        version that admits one is better than every other in every respect and feasible
        has already picked it -- there is nothing left to weigh.

        That is not so for a local condition, which answers with a range: a looser ceiling
        buys a wider one at a price, and only the assembly can say whether the price is
        worth paying, so it reads the grid once per version (see LocalCondition.applied).
        Every consumer takes the list and does not ask which kind it came from.
        """
        penalties = self.feasible(min_edge_len)
        return [Applied(penalties, ~np.isinf(penalties))]

    def _constraint_penalties(self, values: np.ndarray, outside: np.ndarray) -> np.ndarray:
        """The constraint part of feasible."""
        penalties = np.full(values.shape, np.inf)

        # sorted largest penalty first, so where several pass the smallest is written last
        for _, r_min, r_max, r_penalty, r_start, r_end in self.relaxed:
            # a relaxed bound left None follows the main one, as it is now
            r_lower = self.lower if r_min is None else r_min
            r_upper = self.upper if r_max is None else r_max
            r_inside = self.grid.edge_mask(self.grid.min_len, r_start, r_end)
            penalties[(values >= r_lower) & (values <= r_upper) & r_inside] = r_penalty

        penalties[((values >= self.lower) & (values <= self.upper)) | outside] = 0.0
        return penalties

    def _objective_penalties(self, values: np.ndarray, outside: np.ndarray) -> np.ndarray:
        """The objective part of feasible: penalty on the real scores inside the area,
        checked to be one finite penalty >= 0 each."""
        penalties = np.zeros(values.shape)
        unusable = np.isnan(values) & ~outside
        scored = ~outside & ~unusable
        penalties[unusable] = np.inf
        if not scored.any():
            return penalties

        opt_val = float(self.opt_val)
        got = np.asarray(self.penalty(values[scored], opt_val), dtype=np.float64)
        problem = _penalty_problem(got, int(scored.sum()))
        if problem is not None:
            message, first = problem
            at = ""
            if first is not None:
                i, j = (int(k[first]) for k in np.nonzero(scored))
                start, end = self.grid.overlap(i, j)
                at = f" at the overlap ({start}, {end}), score {values[i, j]}"
            raise ValueError(f"The penalty of {self.label!r} {message}{at} (opt_val {opt_val}); "
                             f"it must give one finite penalty >= 0 per score")
        penalties[scored] = got
        return penalties

    def add_relaxed(self, min_val: float | None = None, max_val: float | None = None, extra_penalty: float = 0.0, start: int | None = None, end: int | None = None) -> int:
        """Add a relaxed version of this condition, with looser thresholds, possibly over
        only part of its area. The relaxed version is checked only where the main one
        fails: an overlap it admits gets extra_penalty instead of being forbidden, and
        that penalty is added to the cost of any assembly using it (see Fragmentor.chop).
        Where several relaxed versions admit an overlap, the smallest penalty applies.

        The new thresholds are checked against the main ones: min_val cannot be higher,
        nor max_val lower. The area must lie within the main one: outside the main area
        everything is admitted already, so a relaxed version can only loosen the rule
        locally, e.g. across a gap that the main thresholds leave. A threshold left None
        follows the main one, including through later updates of it; those updates do
        not check the relaxed versions again. An area side left None takes the main one
        as it is now.

        Returns the id of the new version, for remove_relaxed. Ids are not reused.
        """
        if self.map is None:
            raise ValueError("Condition must be bound to a map before adding a relaxed one")
        if not self.is_constraint:
            raise ValueError("Only a constraint (min_val and/or max_val set) can be relaxed")
        start, end = self._fit_area(start, end, self.grid)
        self._check_bounds(self.lower if min_val is None else min_val,
                           self.upper if max_val is None else max_val, "Relaxed")
        if min_val is not None and min_val > self.lower:
            raise ValueError(f"Relaxed min_val {min_val} is higher than main {self.min_val}")
        if max_val is not None and max_val < self.upper:
            raise ValueError(f"Relaxed max_val {max_val} is lower than main {self.max_val}")
        if start is not None and self.start is not None and start < self.start:
            raise ValueError(f"Relaxed start {start} is before main {self.start}")
        if end is not None and self.end is not None and end > self.end:
            raise ValueError(f"Relaxed end {end} is after main {self.end}")
        if start is None:
            start = self.start
        if end is None:
            end = self.end
        if start is not None and end is not None and start >= end:
            raise ValueError(f"Relaxed start {start} must be less than end {end}")
        if not extra_penalty >= 0:  # also refuses NaN, which fails every comparison
            raise ValueError(f"Relaxed extra_penalty {extra_penalty} must be non-negative")
        rid = self._next_relaxed_id
        new = Relaxed(rid, min_val, max_val, float(extra_penalty), start, end)
        self._set_relaxed(self.relaxed + (new,))
        object.__setattr__(self, "_next_relaxed_id", rid + 1)
        return rid

    def remove_relaxed(self, rid: int | None = None) -> None:
        """Remove the relaxed version with id rid (as returned by add_relaxed), or all of
        them when rid is None. To change one, remove it and add the new version."""
        if rid is None:
            if self.relaxed:
                self._set_relaxed(())
            return
        kept = tuple(r for r in self.relaxed if r.id != rid)
        if len(kept) == len(self.relaxed):
            ids = [r.id for r in self.relaxed]
            raise KeyError(f"No relaxed version with id {rid!r}; current ids: {ids}")
        self._set_relaxed(kept)

    def _set_relaxed(self, relaxed: tuple) -> None:
        """Store relaxed sorted by extra_penalty, largest first, and bump version."""
        ordered = tuple(sorted(relaxed, key=lambda r: r.extra_penalty, reverse=True))
        object.__setattr__(self, "relaxed", ordered)
        object.__setattr__(self, "version", self.version + 1)

    # ---- visualization -------------------------------------------------------------
    # matplotlib is an optional dependency (the `plot` extra), so it is imported only
    # when a plot is drawn.

    def _plot_axes(self, ax):
        """The axes to draw on: ax itself, or a fresh figure's when ax is None."""
        if self.map is None:
            raise ValueError("Condition must be bound to a map before plotting")
        if ax is None:
            import matplotlib.pyplot as plt
            _, ax = plt.subplots(figsize=(8, 4))
        return ax

    def _plot_thresholds(self, ax) -> None:
        """Horizontal lines at min_val, max_val and opt_val, for those that are set."""
        styles = (
            ("min_val", self.min_val, dict(color="0.45", linestyle="--")),
            ("max_val", self.max_val, dict(color="0.45", linestyle="-.")),
            ("opt_val", self.opt_val, dict(color="tab:green", linestyle=":")),
        )
        for name, value, style in styles:
            if value is not None:
                ax.axhline(float(value), linewidth=1.5, label=f"{name} = {float(value):g}", **style)

    def area_rows(self) -> tuple[int, int] | None:
        """The overlap starts [first, last] with at least one overlap inside the area, or
        None when the condition covers the whole sequence or no overlap fits the area."""
        if self.start is None and self.end is None:
            return None
        return self.grid.rows_inside(self.start, self.end)

    def relaxed_rows(self, r: Relaxed) -> tuple[int, int] | None:
        """The overlap starts [first, last] where relaxed version r can change anything: its
        own area within the condition's, since outside that every overlap is admitted
        already. None when no overlap fits there."""
        starts = [v for v in (self.start, r.start) if v is not None]
        ends = [v for v in (self.end, r.end) if v is not None]
        return self.grid.rows_inside(max(starts, default=None), min(ends, default=None))

    def _plot_relaxed(self, ax, a: int, b: int) -> None:
        """The bounds of each relaxed version, over the overlap starts in [a, b) it applies
        to; a bound it leaves None follows the main threshold and is not drawn again."""
        for k, r in enumerate(sorted(self.relaxed, key=lambda r: r.id)):
            rows = self.relaxed_rows(r)
            bounds = [float(v) for v in (r.min_val, r.max_val) if v is not None]
            if rows is None or not bounds:
                continue
            lo, hi = max(rows[0], a), min(rows[1], b - 1)
            if lo > hi:
                continue
            color = _RELAXED_COLORS[k % len(_RELAXED_COLORS)]
            label = f"relaxed #{r.id} (+{r.extra_penalty:g})"
            for value in bounds:
                ax.plot([lo - 0.5, hi + 0.5], [value, value], color=color, linewidth=2,
                        zorder=2, label=label)
                ax.annotate(f"#{r.id}", (lo - 0.5, value), color=color, fontsize=8,
                            xytext=(2, 2), textcoords="offset points")
                label = None  # one legend entry per version, not per bound

    def _plot_area(self, ax, a: int, b: int) -> None:
        """Shade the overlap starts in [a, b) that the area applies to."""
        rows = self.area_rows()
        if rows is None:
            return
        lo, hi = max(rows[0], a), min(rows[1], b - 1)
        if lo <= hi:
            ax.axvspan(lo - 0.5, hi + 0.5, color="tab:orange", alpha=0.12, zorder=0,
                       label=f"area [{self.start}, {self.end})")

    def row_minima(self, a: int = 0, b: int | None = None) -> np.ndarray:
        """For each overlap start in [a, b), its minimal score across all overlap lengths, in
        the scorer's units: the points plot_rows draws.

        NaN cells (past the sequence end) are skipped; a start with no usable overlap at all
        comes out NaN.
        """
        if self.map is None:
            raise ValueError("Condition must be bound to a map before its rows can be read")
        n_starts = self.grid.shape[0]
        if b is None:
            b = n_starts
        if not 0 <= a < b <= n_starts:
            raise ValueError(f"Row range [{a}, {b}) must be non-empty and within [0, {n_starts})")

        ## TODO: think about it later. With an area set, rows near its end also take the min
        ## over long overlaps that run past end, which the condition does not check.
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", "All-NaN slice", RuntimeWarning)
            return np.nanmin(self.map._real(self.map.values[a:b]), axis=1)

    def plot_rows(self, a: int = 0, b: int = None, ax=None):
        """Plot, for each overlap start in [a, b), its minimal score across all overlap lengths
        (see row_minima); a start with no usable overlap is simply not drawn.

        Draws on ax if given, otherwise on a new figure, and returns the axes.
        """
        ax = self._plot_axes(ax)
        if b is None:
            b = self.grid.shape[0]
        best = self.row_minima(a, b)

        ax.scatter(np.arange(a, b), best, s=8, color="tab:blue", label="min score", zorder=3)
        self._plot_area(ax, a, b)
        self._plot_thresholds(ax)
        self._plot_relaxed(ax, a, b)
        ax.set_xlabel("overlap start")
        ax.set_ylabel("score")
        ax.set_title(f"{self.label}: overlaps starting in [{a}, {b})")
        ax.grid(True, color="0.9")
        ax.legend()
        return ax

@dataclass(eq=False)
class LocalCondition(Condition):
    """A profiler with a ceiling: the local counterpart of Condition, which builds one of
    these when it is handed a profiler instead of a scorer.

    max_val is how much of the profiled violation an overlap may carry: for LocalHomology,
    how many copies of its k-mers are tolerated, so 0 forbids any. There is no min_val and
    no opt_val. The profile answers "how far can this overlap reach", and a floor on that
    (a minimum required distance) has no use yet; an objective would need a score per
    overlap, which a profile does not have.

    Instead of a score, a local condition gives each overlap a range: the stretch of the
    sequence it stays usable in. An overlap is feasible when its range leaves room for a
    shortest segment or fragment on either side of it -- the one ending on the overlap and
    the one starting on it both have to fit -- which is why feasible needs that length
    here and ignores it on a map condition.

    The area and relaxed machinery is the inherited one and needs no new rules: a higher
    max_val tolerates more copies, so it widens the range, and add_relaxed already refuses
    a relaxed max_val below the main one.
    """

    def __post_init__(self) -> None:
        if not isinstance(self.scorer, AbstractProfiler):
            raise TypeError(
                f"A LocalCondition needs a profiler, got {type(self.scorer).__name__}. "
                f"Pass it to Condition instead, which takes a scorer."
            )
        super().__post_init__()

    @property
    def is_local(self) -> bool:
        return True

    @property
    def profile(self) -> OverlapProfile | None:
        """The bound profile: the same object as map, under the name that fits it."""
        return self.map

    @staticmethod
    def _check_level(value, what: str) -> None:
        """Refuse a ceiling that is not a count of violations, which is what a level is."""
        if np.isnan(value):
            raise ValueError(f"{what} is NaN")
        if value < 0 or value != int(value):
            raise ValueError(
                f"{what} is {value}: a local condition tolerates a whole number of "
                f"violations (0 forbids any), since that is what a level counts"
            )

    @staticmethod
    def _check_thresholds(min_val, max_val, opt_val, start, end) -> None:
        for name, value in (("min_val", min_val), ("opt_val", opt_val)):
            if value is not None:
                raise ValueError(
                    f"A local condition has no {name}: a profile gives the range an "
                    f"overlap keeps, not a score, so only max_val (how much it may carry) "
                    f"has a meaning"
                )
        if max_val is None:
            raise ValueError("A local condition needs max_val: with no ceiling it is not a constraint")
        LocalCondition._check_level(max_val, "Condition max_val")
        if start is not None and end is not None and start >= end:
            raise ValueError(f"Condition start {start} must be less than end {end}")

    def add_relaxed(self, min_val: float | None = None, max_val: float | None = None,
                    extra_penalty: float = 0.0, start: int | None = None,
                    end: int | None = None) -> int:
        """Add a relaxed version with a higher ceiling (see Condition.add_relaxed).

        max_val has to be given: left None it would follow the main one and admit exactly
        what the main one already admits. min_val is refused, as it is on the condition
        itself.
        """
        if min_val is not None:
            raise ValueError("A local condition has no min_val, so a relaxed version cannot set one")
        if max_val is None:
            raise ValueError(
                "A relaxed version of a local condition must set max_val: left None it "
                "would follow the main one and change nothing"
            )
        self._check_level(max_val, "Relaxed max_val")
        return super().add_relaxed(None, max_val, extra_penalty, start, end)

    @staticmethod
    def _fits(back: np.ndarray, forward: np.ndarray, min_edge_len: int) -> np.ndarray:
        """The cells whose reach leaves room for a segment or fragment of min_edge_len on
        either side of the overlap: the piece ending on it and the one starting on it both
        have to fit (see OverlapProfile.cell_reach, where both are measured)."""
        return (back >= min_edge_len) & (forward >= min_edge_len)

    def applied_ranges(self, min_edge_len: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The penalty of each overlap and the range it keeps, as (penalties, lo, hi) over
        the grid.

        The penalties are as Condition.feasible gives them: 0 where the overlap passes the
        main ceiling or lies outside the area, otherwise the smallest extra_penalty among
        the relaxed versions it passes, inf where it passes none.

        The range is the one of the version that admitted the overlap, not the main one:
        an overlap admitted only by a relaxed ceiling is usable over that version's wider
        range, and saying otherwise would hand the assembly a range the overlap does not
        have. An overlap outside the area, or forbidden, keeps the whole sequence, since
        this condition says nothing about it.

        This is the cheapest of the readings applied gives, which is all an overlap gets
        where a looser version only costs more. Where one buys a wider range as well, the
        two are not comparable and applied keeps both.
        """
        readings = self.applied(min_edge_len)
        return _cheapest((r.as_grids(self.grid) for r in readings), self.grid)

    def applied(self, min_edge_len: int | None = None) -> list[Applied]:
        """How this condition reads the grid, one reading per version (see
        Condition.applied for why a local condition has more than one).

        The main ceiling comes first, then the relaxed ones cheapest first, and then the
        cells outside the area, where the condition says nothing and so admits everything
        at no price and with no bound. A reading is dropped from a cell another reading
        dominates there: one no dearer whose range leaves a piece at least as much room
        either way, since then it is better in every respect the assembly can see. So a
        relaxed version survives exactly where it buys something -- a wider range -- for
        its price, and the assembly weighs the two (nothing else can: it prices room in
        segments, and this condition has no way to).

        The versions are compared in reach rather than in positions (see
        OverlapProfile.cell_reach), the form the profile keeps and they all share.
        """
        if self.map is None:
            raise ValueError("Condition must be bound to a profile before applied_ranges")
        if min_edge_len is None:
            raise ValueError(
                f"The local condition {self.label!r} needs min_edge_len: an overlap is "
                f"feasible only if its range holds a shortest segment or fragment on "
                f"either side of it"
            )
        cap = self.scorer.max_range
        if min_edge_len > cap:
            raise ValueError(
                f"The local condition {self.label!r} looks {cap} bp around an overlap, "
                f"less than min_edge_len ({min_edge_len}): it cannot see far enough to "
                f"admit any overlap at all. Raise its max_range to at least {min_edge_len}."
            )
        grid = self.grid
        # the main ceiling first, then the relaxed ones cheapest first: _set_relaxed keeps
        # them dearest first, and ties are then left with the version written first here
        versions = [(0.0, self.upper, self.start, self.end)]
        versions += [(r.extra_penalty, self.upper if r.max_val is None else r.max_val,
                      r.start, r.end) for r in reversed(self.relaxed)]

        readings = []
        for penalty, ceiling, start, end in versions:
            reach = self.map.cell_reach(ceiling)
            admitted = self._fits(*reach, min_edge_len) & grid.edge_mask(grid.min_len, start, end)
            if admitted.any():
                readings.append(Applied(penalty, admitted, self.map, reach))
        readings = self._undominated(readings)

        outside = ~grid.edge_mask(grid.min_len, self.start, self.end)
        if outside.any():  # the area's own edges, and the sequence's
            readings.append(Applied(0.0, outside))
        return readings

    @staticmethod
    def _undominated(readings: list[Applied]) -> list[Applied]:
        """The readings with every cell dropped that an earlier one dominates: one no
        dearer (they come cheapest first) whose range leaves a piece at least as much room
        on both sides. Readings left admitting nothing are dropped altogether."""
        kept = []
        for i, reading in enumerate(readings):
            admitted = reading.admitted
            back, forward = reading.reach
            for earlier in readings[:i]:
                e_back, e_forward = earlier.reach
                admitted = admitted & ~(earlier.admitted
                                        & (e_back >= back) & (e_forward >= forward))
            if admitted.any():
                kept.append(reading._replace(admitted=admitted))
        return kept

    def feasible(self, min_edge_len: int | None = None) -> np.ndarray:
        """Penalty of each overlap under this condition (see applied_ranges).

        min_edge_len is the shortest segment or fragment of the level, and is required:
        without it there is nothing to measure the range against.
        """
        return self.applied_ranges(min_edge_len)[0]

    def row_minima(self, a: int = 0, b: int | None = None) -> np.ndarray:
        raise NotImplementedError(
            f"The local condition {self.label!r} has no score per overlap, only a range, "
            f"so there are no row minima to read. Use applied_ranges for the ranges, or "
            f"profile.reach for how far each position reaches."
        )

    def plot_rows(self, a: int = 0, b: int = None, ax=None):
        """Plot how far each position reaches under this condition's ceiling, forward above
        the axis and back below it (see OverlapProfile.plot_reach), with the area shaded.

        The relaxed versions are not drawn: each has a ceiling of its own, so it would be
        another pair of point clouds over its own stretch. plot_reach already shows one
        level either way, which is the same picture for a relaxed version one step up.
        """
        ax = self._plot_axes(ax)
        # clamped, so a caller plotting several conditions over one range of starts (see
        # Overlaps.plot_rows) can pass the same b even where there are fewer positions
        b = self.profile.n_positions if b is None else min(b, self.profile.n_positions)
        self.profile.plot_reach(self.upper, a, b, ax=ax, label=f"max_val = {self.upper:g}")
        self._plot_area(ax, a, b)
        ax.set_title(f"{self.label}: positions in [{a}, {b})")
        _reach_legend(ax)  # the area adds an entry, so the strip is laid out again
        return ax

class MapStore:
    """One map per scorer, and one profile per profiler, over one grid, shared by every
    condition and level using it.

    A map is built the first time its scorer is asked for; equal scorers (same type and
    parameters) get the same map. The stored values are read-only, since a write through
    one condition would silently change every other condition reading the same map.

    A profile is kept the same way, keyed by its profiler, and the two share this store
    because a condition takes either and does not care which it got. Its rows are not
    frozen: unlike a map, a profile is built empty and grows as conditions ask for deeper
    levels (see OverlapProfile), and every reader shares that growth on purpose.
    """

    def __init__(self, seq: str, grid: OverlapGrid):
        if len(seq) != grid.seq_len:
            raise ValueError(f"Sequence is {len(seq)} long but the grid is for {grid.seq_len}")
        self.seq = seq
        self.grid = grid
        self._maps: dict[AbstractScorer, OverlapMap] = {}
        self._profiles: dict[AbstractProfiler, OverlapProfile] = {}

    def get(self, scorer: AbstractScorer | AbstractProfiler) -> OverlapMap | OverlapProfile:
        """The map of scorer, or the profile of a profiler, over the whole grid, built on
        first use."""
        if isinstance(scorer, AbstractProfiler):
            profile = self._profiles.get(scorer)
            if profile is None:
                profile = scorer.build_profile(self.seq, self.grid)
                self._profiles[scorer] = profile
            return profile
        overlap_map = self._maps.get(scorer)
        if overlap_map is None:
            overlap_map = scorer.build_map(self.seq, self.grid)
            overlap_map.values.flags.writeable = False
            self._maps[scorer] = overlap_map
        return overlap_map

    def view(self, scorer: AbstractScorer | AbstractProfiler,
             grid: OverlapGrid) -> OverlapMap | OverlapProfile:
        """The map, or profile, of scorer seen through grid, a sub-grid of the store's."""
        return self.get(scorer).view(grid)

    def __contains__(self, scorer: AbstractScorer | AbstractProfiler) -> bool:
        return scorer in self._maps or scorer in self._profiles

    def __len__(self) -> int:
        """How many maps and profiles are built, the two counted together."""
        return len(self._maps) + len(self._profiles)

    def __repr__(self) -> str:
        return (f"MapStore({len(self._maps)} maps, {len(self._profiles)} profiles "
                f"on {self.grid})")

## TODO: rewrite as a scorer (thresholds live on the Condition) and fill the whole map
# class PolyX(AbstractScorer):
#
#     def score(self, seq: str) -> np.float16:
#         return np.float16(len(seq) > self.max_len)
#
#     def _fill(self, seq, grid, values) -> tuple[float, float]:
#         values[0, 0] = self.score(seq)
#         return 0.0, 1.0

@dataclass
class BackgroundKmers:
    kmer: int
    keys: np.ndarray
    counts: np.ndarray

    def __post_init__(self):
        self._check_kmer(self.kmer)

    @staticmethod
    def _check_kmer(kmer: int) -> None:
        if kmer < 2 or kmer > 16:
            raise ValueError(f"kmer must be between 2 and 16, got {kmer}")


    @classmethod
    def from_fasta(cls, fasta: str, kmer: int) -> "BackgroundKmers":
        cls._check_kmer(kmer)
        sequences = [str(record.seq).upper() for record in SeqIO.parse(fasta, "fasta")]
        keys, counts = cls.encode_seqs(sequences, kmer)
        return cls(kmer=kmer, keys=keys, counts=counts)

    @classmethod
    def from_files(cls, paths, kmer: int) -> "BackgroundKmers":
        """Count the kmers of every record of one or more GenBank or FASTA files.

        from_fasta reads FASTA only, which a background often is not: it is usually a
        genome as FASTA together with the vector the pieces go into, kept as GenBank.
        """
        cls._check_kmer(kmer)
        records = parse_sequence_files(paths)
        if not records:
            raise ValueError(f"No sequence record in {paths!r}")
        return cls.from_seqs([str(record.seq) for record in records], kmer)

    @classmethod
    def load(cls, path: str) -> "BackgroundKmers":
        data = np.load(path, allow_pickle=True)
        cls._check_kmer(data["kmer"])
        return cls(kmer=data["kmer"], keys=data["keys"], counts=data["counts"])

    @classmethod
    def from_seqs(cls, sequences: list[str], kmer: int) -> "BackgroundKmers":
        cls._check_kmer(kmer)
        keys, counts = cls.encode_seqs(sequences, kmer)
        return cls(kmer=kmer, keys=keys, counts=counts)

    def save(self, path: str) -> None:
        np.savez_compressed(path, kmer=self.kmer, keys=self.keys, counts=self.counts)

    @staticmethod
    def encode_seqs(sequences: list[str] | str, kmer: int) -> np.ndarray:
        """Count every kmer of the sequences and of their reverse complements.

        Unlike the sequence being cut, a background may legitimately hold ambiguity codes
        and assembly gaps. They cannot be encoded, so the kmers covering them are dropped
        and reported; the rest of the background is still counted.
        """
        if isinstance(sequences, str):
            sequences = [sequences]
        sequences = [s.upper() for s in sequences]

        too_short = [len(s) for s in sequences if len(s) < kmer]
        if too_short:
            warnings.warn(
                f"{len(too_short)} background sequence(s) are shorter than kmer {kmer} "
                f"and hold no kmer at all; they are ignored",
                stacklevel=2,
            )
        sequences = [s for s in sequences if len(s) >= kmer]
        if not sequences:
            raise ValueError(f"No background sequence is as long as kmer {kmer}")

        all_codes = []
        n_dropped = 0
        for seq in sequences:
            for strand in (seq, reverse_complement(seq)):
                ok = valid_kmers(strand, kmer)
                all_codes.append(encode_kmers(strand, kmer)[ok])
            n_dropped += int((~valid_kmers(seq, kmer)).sum())

        if n_dropped:
            n_bases = sum(invalid_bases(s).size for s in sequences)
            warnings.warn(
                f"Background holds {n_bases} base(s) outside {ALPHABET}; the "
                f"{n_dropped} kmer(s) covering them are ignored (per strand)",
                stacklevel=2,
            )

        pooled = np.concatenate(all_codes)
        if pooled.size == 0:
            raise ValueError(f"No valid {kmer}-mer in the background: every kmer holds a base outside {ALPHABET}")
        keys, counts = np.unique(pooled, return_counts=True)
        return keys, counts

    def lookup(self, seq: str) -> np.ndarray:
        enc_seq = encode_kmers(seq, self.kmer)
        idx = np.searchsorted(self.keys, enc_seq)
        idx = np.minimum(idx, len(self.keys) - 1)
        found = self.keys[idx] == enc_seq
        counts = np.zeros(len(enc_seq), dtype=np.int32)
        counts[found] = self.counts[idx[found]]
        return counts

@dataclass(frozen=True)
class KmerHomology(AbstractScorer):
    kmer: int = 15

    @abstractmethod
    def _kmer_scores(self, seq: str) -> tuple[np.ndarray, float]: ...

    def _fill(self, seq: str, grid: OverlapGrid, values: np.ndarray) -> tuple[float, float]:
        """Worst kmer score over each overlap, as a running max along the length axis.

        An overlap shorter than kmer holds no complete kmer, so there is no evidence of
        homology against it and it keeps the best score, 0. Those are the first
        `kmer - min_len` length columns, which have no window to slide over.

        The kmer scores are computed even when no overlap is long enough to need them:
        the multiplier (the scale) comes with them, and it belongs to the scorer and the
        sequence, not to the grid, so a map and any view of a wider map must agree on it.
        Counts start at 0, so the offset is always 0.
        """
        n_cols = grid.shape[1]
        n_short = min(max(self.kmer - grid.min_len, 0), n_cols)
        values[:, :n_short] = 0.0
        scores, multiplier = self._kmer_scores(seq)
        if n_short == n_cols:  # kmer > max_len: no overlap is long enough to hold one
            return 0.0, multiplier

        # the padding only reaches overlaps past the sequence end, which build_map sets to NaN
        padded = np.concatenate([scores, np.full(grid.max_len - grid.min_len, 1.0, dtype=np.float16)])
        windows = np.lib.stride_tricks.sliding_window_view(padded, grid.max_len - self.kmer + 1)
        accumulated = np.maximum.accumulate(windows, axis=1)
        # column j is the overlap of length min_len + j, whose last kmer starts at
        # offset min_len + j - kmer; the short columns above are the negative ones.
        values[:, n_short:] = accumulated[:, max(grid.min_len - self.kmer, 0):]
        return 0.0, multiplier

@dataclass(frozen=True)
class BGHomology(KmerHomology):
    """Kmer homology against a background (e.g. the host genome), counts capped at cap.

    The loaded background is not part of equality or the hash: two scorers on the same
    background source, kmer and cap are equal. cap is lowered to the highest count in
    the background when that is smaller, so it takes its final value at construction.
    """
    cap: int = 2048
    bg_fasta: str | None = None
    bg_npz: str | None = None
    bg: BackgroundKmers | None = field(default=None, init=False, repr=False, compare=False)

    def __post_init__(self):
        if self.cap < 1 or self.cap > 2048:
            raise ValueError(f"cap must be between 1 and 2048, got {self.cap}")
        # frozen: the fields settled here are set through object.__setattr__, before
        # anything can have hashed the instance
        object.__setattr__(self, "bg", self._load_bg())
        if self.kmer != self.bg.kmer:
            raise ValueError(f"kmer mismatch: {self.kmer} != {self.bg.kmer}")
        max_counts = np.max(self.bg.counts)
        if max_counts < self.cap:
            object.__setattr__(self, "cap", int(max_counts))
        else:
            self.bg.counts = np.minimum(self.bg.counts, self.cap)

    def _load_bg(self) -> BackgroundKmers:
        """Load the background: from the FASTA if there is one, otherwise from the npz."""
        if self.bg_fasta is None and self.bg_npz is None:
            raise ValueError("No background provided: set either bg_fasta or bg_npz")
        if self.bg_fasta is not None:
            if self.bg_npz is not None:
                warnings.warn(
                    "both bg_fasta and bg_npz are set; bg_fasta takes priority and "
                    f"{self.bg_npz} is ignored",
                    stacklevel=4,
                )
            return BackgroundKmers.from_fasta(self.bg_fasta, self.kmer)
        return BackgroundKmers.load(self.bg_npz)

    def _kmer_scores(self, seq: str) -> tuple[np.ndarray, float]:
        return np.float16(self.bg.lookup(seq) / self.cap), float(self.cap)

@dataclass(frozen=True)
class SelfHomology(KmerHomology):

    def _kmer_scores(self, seq: str) -> tuple[np.ndarray, float]:
        # TODO: cap the repeats (as KmerHomology does with cap <= 2048). Fine for the short
        # sequences considered so far, but the multiplier is the largest repeat count, so
        # for long, repetitive sequences it can pass 2048, past which the float16 scores
        # (about 11 bits) can no longer tell neighbouring counts apart. The real values
        # are computed in float64, so they no longer overflow.
        repeats = BackgroundKmers.from_seqs([seq], self.kmer).lookup(seq) - 1
        multiplier = float(max(repeats.max(), 1))
        return np.float16(repeats / multiplier), multiplier

@dataclass(frozen=True)
class BoundaryMotif(AbstractScorer):
    """Overlaps that both open and close on a match of the motif score 0, the rest 1.

    The two ends are independent: the motif opening the overlap and the one closing it are
    separate occurrences. The motif is matched inside a lookahead so that overlapping
    occurrences are all found ("GG" starts at both 0 and 1 of "GGG"); note that only one
    match is taken per position, so a motif that can match several lengths at the same
    place ("[GC]{2,3}") contributes only its greedy end.
    """
    motif: str = "GC"

    def _fill(self, seq: str, grid: OverlapGrid, values: np.ndarray) -> tuple[float, float]:
        n_starts = grid.shape[0]
        # the lookahead keeps the match zero-width, so the scan does not skip past an
        # occurrence that starts inside the previous one; group 1 carries the real span.
        matches = list(re.finditer(f"(?=({self.motif}))", seq))
        starts = np.array([m.start(1) for m in matches], dtype=np.int64)
        ends = np.array([m.end(1) for m in matches], dtype=np.int64)

        opens = np.zeros(n_starts, dtype=bool)
        opens[starts[starts < n_starts]] = True

        closes = np.zeros(grid.seq_len + 1, dtype=bool)
        closes[ends] = True

        # clamped only to keep the index in range: the cells whose overlap ends past the
        # sequence get a meaningless score here, which build_map overwrites with NaN.
        shuts = closes[np.minimum(grid.ends, grid.seq_len)]

        bounded = opens[:, None] & shuts
        values[:] = (~bounded).astype(np.float16)
        return 0.0, 1.0

@dataclass(frozen=True)
class LocalHomology(AbstractProfiler):
    """How far an overlap reaches before one of its k-mers turns up again.

    The profiled positions are the k-mer starts. Level n of a position is its n-th nearest
    other copy on each side, so the range at level n holds no n copies of the k-mer and a
    condition tolerating m copies reads level m + 1. With include_reverse a copy on the
    other strand counts too, which is what matters for assembly: the piece would anneal
    either way.

    A range never holds a complete copy, and may hold up to kmer - 1 bases of one: with
    the nearest previous copy at p and the nearest next one at q, the range of that
    position is [p + 1, q + kmer - 1). An overlap keeps the intersection of its k-mers'
    ranges, and at most max_range either way, so a range reaching that far means "clean as
    far as this profiler looked".
    """
    kmer: int = 15
    include_reverse: bool = True

    def __post_init__(self) -> None:
        super().__post_init__()
        if isinstance(self.kmer, bool) or not isinstance(self.kmer, (int, np.integer)):
            raise TypeError(f"kmer must be an int, got {self.kmer!r}")
        if self.kmer < 2 or self.kmer > 16:  # as BackgroundKmers: 2 bits a base in a uint64
            raise ValueError(f"kmer must be between 2 and 16, got {self.kmer}")

    @property
    def unit(self) -> int:
        return self.kmer

    def _prepare(self, seq: str) -> tuple[int, np.ndarray, np.ndarray]:
        """The k-mers grouped by identity: the one sort every level reuses.

        The canonical code, the smaller of a k-mer's own code and its reverse
        complement's, is equal for two positions exactly when one carries the other's
        k-mer or its reverse complement. A palindromic k-mer equals its own reverse
        complement, so it is one entry of its group, not a copy of itself.

        The sort is stable, so within a group the positions stay ascending and the n-th
        previous copy of a position is simply n ranks earlier.
        """
        if len(seq) < self.kmer:  # not one whole k-mer: nothing to profile
            return len(seq), np.zeros(0, dtype=np.uint64), np.zeros(0, dtype=np.int64)
        codes = encode_kmers(seq, self.kmer)
        if self.include_reverse:
            # position i of the reversed rc codes is the code of rc(seq[i:i + kmer])
            codes = np.minimum(codes, encode_kmers(reverse_complement(seq), self.kmer)[::-1])
        order = np.argsort(codes, kind="stable")
        return len(seq), codes[order], order

    def _level_boundaries(self, state, level: int) -> tuple[np.ndarray, np.ndarray]:
        """The range of every k-mer start at level: out to its level-th nearest copy on
        each side, or the whole sequence where it has no level-th copy at all.

        The copies are found wherever they are; max_range bounds the reach of an overlap,
        not the search (see OverlapProfile.cell_reach), so a copy just beyond it still
        shows up here and is simply saturated away there.
        """
        seq_len, keys, order = state
        lo = np.zeros(len(order), dtype=np.int64)
        hi = np.full(len(order), seq_len, dtype=np.int64)
        if level < len(order):
            # ranks level apart in one group: the level-th previous and next copy
            same = keys[level:] == keys[:-level]
            earlier, later = order[:-level][same], order[level:][same]
            lo[later] = np.maximum(lo[later], earlier + 1)
            hi[earlier] = np.minimum(hi[earlier], later + self.kmer - 1)
        return lo, hi
