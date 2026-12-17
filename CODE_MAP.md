# Code map: `fragmentor.py`, `constraints.py` and `explorer.py`

A reference for the classes, methods and helpers in
[`choppy/fragmentor.py`](choppy/fragmentor.py), [`choppy/constraints.py`](choppy/constraints.py)
and [`choppy/explorer.py`](choppy/explorer.py), private (`_`-prefixed) members included,
followed by how the pieces connect.

---

## `choppy/constraints.py`

### Module-level helpers

| Function | What it does |
|---|---|
| `reverse_complement(seq)` | Returns the reverse complement of an ACGT string. |
| `invalid_bases(seq)` | Returns the positions of characters that aren't A, C, G or T. |
| `check_seq(seq, name)` | Raises if the sequence has non-ACGT characters, otherwise returns it unchanged. Used by `Fragmentor.__post_init__`. |
| `valid_kmers(seq, kmer)` | Mask of the k-mers made only of ACGT. Used by `BackgroundKmers.encode_seqs` to drop ambiguous k-mers. |
| `encode_kmers(seq, kmer)` | 2-bit base-4 code for each k-mer (as uint64). Used by `BackgroundKmers.encode_seqs` and `lookup`. |
| `_same(a, b)` | Compares two threshold values, treating `None` correctly. Used by `Condition.update`. |
| `THRESHOLDS`, `_UNSET` | The names of the threshold fields, and the "not given" sentinel for `Condition.update` (where `None` means "remove"). |

### `OverlapGrid` (frozen dataclass)

Converts between overlap coordinates and map cells. Cell `(i, j)` is the overlap
`(i, i + min_len + j)`. Fields: `seq_len`, `min_len`, `max_len`.

- `shape`: `(n_starts, n_lengths)`.
- `check_cell(i, j)`: raises if a cell is out of bounds.
- `cell(start, end)`: converts an overlap to a cell. The end isn't bounded, so cells
  that run past the end of the sequence still exist.
- `overlap(i, j)`: converts a cell back to `(start, end)`.
- `starts` / `lengths` / `ends`: broadcastable arrays covering the whole grid, so a rule
  can be written as one vectorised expression.
- `slices(sub)`: the row and column slices of this grid that hold a narrower sub-grid.
  This is what lets the two levels share maps.
- `edge_mask(min_edge_len, start, end)`: drops overlaps too close to either edge for a
  minimum-length segment or fragment to fit, and (with `start`/`end`) those not wholly
  inside an area.
- `rows_inside(start, end)`: the overlap starts `[first, last]` with at least one overlap
  wholly inside `[start, end)`, or `None`. Used by `Condition.area_rows` and the explorer.

### `OverlapMap` (dataclass)

One scorer's scores over a grid. Fields: `grid`, `values` (float16 in 0..1, 0 the best
end, NaN for unusable cells), `scale` and `offset` (real value = `offset + scale *
stored`, in the scorer's own units; `scale` is negative when higher is better).

- `get_cell(i, j)` / `get_overlap(start, end)`: one real value (float64).
- `get_values()`: the whole array of real values (float64, so it cannot overflow).
- `view(grid)`: a numpy **view** (no copy) of a sub-grid, built with
  `OverlapGrid.slices`.

### `AbstractScorer` (frozen ABC)

The half of a condition that builds the map. It holds only map parameters and is
hashable, so equal scorers share one map.

- `build_map(seq, grid)`: pre-fills the values with NaN, calls `_fill`, forces cells that
  run past the sequence end to NaN, and returns an `OverlapMap`. NaN fails every
  threshold, so those cells are infeasible for any condition.
- `_fill(seq, grid, values)` *(abstract)*: writes the stored scores (0 the best end, or
  the low end for two-sided quantities) and returns `(offset, scale)`.

### `AbstractProfiler` (frozen ABC)

The build half of a *local* condition: where a scorer gives a score per overlap, a
profiler gives a **range** per position — how far the assembly can reach before the rule
breaks. Holds only map-shaping parameters and is hashable, so equal profilers share one
profile. Field: `max_range`.

- `build_profile(seq, grid)`: an **empty** `OverlapProfile` carrying `_prepare(seq)`. No
  level is built until one is read.
- `level_of(max_val)`: the level that answers a threshold — `max_val + 1` here, since a
  level is a count of violations and the range ends where the next one takes the count
  past `max_val`. The one hook a continuous-scored profiler would override.
- `n_positions(seq_len)` / `unit` *(abstract property)*: how many positions are profiled
  and how far one reaches (`kmer`), which `OverlapProfile` needs to aggregate per cell.
- `_prepare(seq)` *(abstract)*: the one-off work every level reuses.
- `_level_boundaries(state, level)` *(abstract)*: `(lo, hi)` per position as absolute
  positions, the whole sequence where there is no violation at that level. `max_range` is
  **not** applied here — it is measured from an overlap's own edges.

### `OverlapProfile` (dataclass)

One profiler's ranges over a grid: the local counterpart of `OverlapMap`. Fields:
`profiler`, `grid`, `state`, `rows` (`{level: (lo, hi)}`), `reaches` (per-level cell cache).

- `levels`: the levels built so far. They are grown on demand, never declared, so a
  profile holds exactly the levels its conditions have asked for.
- `ensure(level)`: builds the missing rows. Each is one shifted comparison over the sort
  in `state`, so growth never re-does the expensive part. A level whose row equals the one
  below found no further violation anywhere, so every deeper level reuses that row.
- `positions(max_val)`: the range per profiled position.
- `cell_reach(max_val)`: `(back, forward)` per grid cell — the longest piece that can end
  on the overlap and the longest that can start on it, the overlap included, so
  `back = end - lo` and `forward = hi - start`. A cell's range is the intersection of the
  ranges of the positions its overlap holds (a running max of `lo` and min of `hi` along
  the length axis, as `KmerHomology._fill` accumulates its worst score); an overlap too
  short to hold a whole position keeps the whole sequence. Both reaches are capped at
  `max_range`, and **a capped value means "nothing bounds this side as far as the profiler
  looked"**. This is the form a profile keeps, cached per level and stored in the smallest
  dtype that holds the cap (`_reach_dtype`: `uint16` under 65536) — a quarter of the
  absolute positions it replaces.
- `to_range(back, forward)` / `cell_ranges(max_val)`: the same answer as absolute
  positions, derived on each call and **not** cached. A side left at `max_range` reports
  the sequence edge, `0` or `seq_len`: nothing bounds it within the horizon, the horizon is
  the span of the piece the overlap has to sit in, so no border that piece could take lies
  outside the range — it constrains nothing, exactly as the whole sequence does. That
  keeps "unbounded" a single value instead of one drifting with the overlap's own position
  and length.
- `n_positions`: how many positions are profiled (`seq_len - unit + 1`).
- `reach(max_val, a, b)`: `(back, forward)` per position — the slack on each side of the
  position's own span, *clipped* to `±max_range` rather than saturated, so it is the range
  of a window holding that one position. `back <= 0 <= forward`. It feeds `plot_reach`,
  where flattening at the horizon is what makes the curve readable; `cell_reach` is the one
  the assembly reads, and it saturates instead.
- `plot_reach(max_val, a, b, ax, neighbours, label)`: the two-sided picture — forward above
  the axis, back below it, flat at ±`max_range` where nothing bounds a position and dipping
  towards 0 where a violation closes in; a dip on **both** sides at once is a position no
  fragment can be built around. `neighbours` adds, fainter, what one level either way would
  give — green for the looser `max_val + 1`, red for the stricter `max_val - 1`, against the
  main level's blue — skipping a level that bounds nothing the main one does not. The legend
  goes in one strip above the points (`_reach_legend`), since the bands leave the middle of
  the plot, where the dips are, as the only place `loc="best"` would pick.
- `view(grid)`: the same `rows` object on a sub-grid, so a level built through either
  profile is in hand for both; `reaches` belongs to the grid and is not shared.

### `Applied` (NamedTuple) and `_cheapest`

`Applied(penalty, admitted, profile=None, reach=None)` — **one reading of the grid by a
condition**: where it admits an overlap (`admitted`, a mask), at what price (`penalty`, per
cell or one value for all of them), with what range (`reach`, the `(back, forward)` of
`OverlapProfile.cell_reach`, shared with the `profile` that built it, or `None` where the
reading claims no bound).

- `as_grids(grid)`: the reading as `(penalties, lo, hi)` — `inf` where it admits nothing,
  and the range in absolute positions (`profile.to_range`), the whole sequence where it
  claims no bound **and outside its own mask**, since a reading says nothing there.

`_cheapest(readings, grid)`: collapses `(penalties, lo, hi)` triples to the smallest
penalty per cell with *that* reading's range, ties to the earlier one. Used both for one
condition's readings (`LocalCondition.applied_ranges`) and for a whole level's
(`Overlaps._penalties_and_ranges`). All-`inf` when no reading admits anything.

### `Condition` (dataclass, `eq=False`)

A scorer plus thresholds. Fields: `scorer` (a scorer **or** a profiler), `min_val`,
`max_val`, `opt_val`, `start` / `end` (the area it applies to), `name`, `penalty` (the
objective's charge, `LinearPenalty()` by default; fixed once made), `relaxed` (a tuple
of `Relaxed`), `map` (set by `bind`; an `OverlapProfile` for a local condition),
`version`.

An objective's `penalty` is any `Penalty`: `(scores, opt_val) -> one penalty per score`,
on whole arrays, finite, `>= 0` and 0 at `opt_val`. `LinearPenalty(weight)` (frozen
dataclass) charges `weight * |score - opt_val|`; penalties are counted in segments.

- `__new__`: a `Condition` handed a profiler is built as a `LocalCondition`, so a user
  writes `Condition(...)` either way and the local behaviour lives in one subclass instead
  of in branches through every method here. `scorer` has a default because `copy` and
  `pickle` call `__new__` with no arguments.
- `is_local`: `False` here, `True` on `LocalCondition`.
- `__post_init__`: validates the thresholds and the penalty, then sets `version` on the
  instance. That marks the end of construction.
- `_check_penalty(penalty, opt_val)` *(static)*: refuses a penalty that is not callable,
  cannot take `(scores, opt_val)`, or gives, on a few probe scores around `opt_val`
  (`_PENALTY_PROBE`), anything but one finite penalty `>= 0` per score with 0 at `opt_val`
  (via `_penalty_problem`, shared with `_objective_penalties`).
- `_check_thresholds(...)` *(static)*: at least one threshold must be set; no NaN
  threshold, and `min_val <= max_val` (via `_check_bounds`, shared with `add_relaxed`).
- `__setattr__`: routes assignments to threshold fields through `update`, blocks
  swapping `scorer` once the condition is bound, and blocks assigning `penalty`.
- `update(min_val, max_val, opt_val, start, end)`: changes thresholds and the area
  atomically and bumps `version` only if a value actually changed. `Overlaps` uses
  `version` to detect stale candidates.
- `grid`: the bound map's grid.
- `label`: `name`, or the scorer's class name if there's no name.
- `lower` / `upper`: read-only views of `min_val` / `max_val` that give `-inf` / `+inf`
  when unset, so internal code compares without `None` checks.
- `is_constraint`: `min_val` or `max_val` is set.
- `is_objective`: `opt_val` is set.
- `bind(overlap_map)`: attaches the map, or the profile, once. Called by
  `Overlaps.add_condition`.
- `applied(min_edge_len=None)`: how the condition reads the grid, as a list of `Applied`.
  **One** reading here: a map condition's versions differ only in *whether* they admit an
  overlap, never in what admitting it gives the assembly, so the cheapest that admits it is
  better in every respect and `feasible` has already picked it. A local condition
  overrides this (one reading per version). Every consumer takes the list and never asks
  which kind it came from.
- `feasible(min_edge_len=None)`: penalty per overlap, the constraint part plus the
  objective part. `min_edge_len` is ignored here — it is in the signature so `feasible`
  can be called the same way on any condition, local or not.
  - `_constraint_penalties`: 0 where `lower <= value <= upper` or outside the area,
    otherwise the smallest `extra_penalty` of a relaxed version it passes (inside that
    version's area), `inf` if none. NaN fails every comparison. All 0 for a non-constraint.
  - `_objective_penalties`: `penalty(score, opt_val)` inside the area, 0 outside; a NaN
    score inside the area is `inf`. The output is checked on the real scores, and an error
    names the first bad overlap.
- `add_relaxed(min_val, max_val, extra_penalty, start, end)`: adds a looser version
  (floor no higher, ceiling no lower) with a non-negative penalty, over the main area or
  a part of it (a local relaxation). A bound left `None` follows the main one; an area
  side left `None` takes the main one. Bumps `version`; returns the
  version's id (a `Relaxed` named tuple in `relaxed`).
- `remove_relaxed(rid=None)`: removes the relaxed version with that id (all of them
  when `None`); `KeyError` for an unknown id. Bumps `version`. Editing = remove + add.
- `_plot_axes(ax)`: uses the given axes or creates new ones.
- `_plot_thresholds(ax)`: draws horizontal threshold lines.
- `area_rows()`: the overlap starts the area applies to (`OverlapGrid.rows_inside`), or
  `None` without an area. `_plot_area(ax, a, b)` shades them.
- `relaxed_rows(r)`: the overlap starts where relaxed version `r` can matter — its area
  within the condition's. Used by `_plot_relaxed` and by the explorer's `relaxed_rows`.
- `_plot_relaxed(ax, a, b)`: each relaxed version's own bounds (a bound it leaves `None`
  follows the main threshold and is not redrawn) as a horizontal segment over
  `relaxed_rows`, clipped to `[a, b)`, labelled `#id`, one legend entry per version and
  one colour each from `_RELAXED_COLORS`.
- `row_minima(a, b)`: the minimum score per overlap start, in the scorer's units (NaN for a
  start with no usable overlap). What `plot_rows` and the explorer draw.
- `plot_rows(a, b, ax)`: scatter of `row_minima`, with the thresholds, the area wash and
  the relaxed bounds.

### `LocalCondition(Condition)`

A profiler plus a ceiling, built by `Condition.__new__`. Only `max_val` — how many
violations an overlap may carry — and it must be a whole non-negative count; `min_val`
(a minimum required distance) and `opt_val` (which would need a score) are refused. Adds
no fields, so it inherits `Condition.__init__` and the whole area/relaxed machinery: a
higher `max_val` widens the range, so `add_relaxed`'s existing "no lower than main" rule
already means "looser".

- `profile`: the bound `OverlapProfile` — the same object as `map`, under the fitting name.
- `_check_thresholds` / `_check_level`: the rules above. A `staticmethod` override, picked
  up because both call sites go through `self`.
- `add_relaxed(...)`: requires `max_val` (left `None` it would follow the main one and
  change nothing) and refuses `min_val`.
- `_fits(back, forward, min_edge_len)` *(static)*: the cells whose reach leaves room for a
  segment or fragment of `min_edge_len` on **either** side — the fragment ending on the
  overlap and the one starting on it both have to fit.
- `applied(min_edge_len)`: **one reading per version** — the main ceiling first, then the
  relaxed ones cheapest first, then one for the cells outside the area, where the condition
  says nothing and so admits everything free and unbounded. Unlike a map condition's
  versions, these are not comparable: a looser ceiling answers at a deeper level, which
  buys a **wider range** for its price, and only the assembly can weigh room against
  penalty (it prices room in segments; a condition has no way to). Compared in `cell_reach`'s
  form, which every version shares. Raises when `min_edge_len > max_range`: the profiler
  cannot see far enough to admit any overlap at all.
  - `_undominated(readings)` *(static)*: drops from each reading the cells an earlier one
    dominates — no dearer (they come cheapest first) and leaving a piece at least as much
    room **both** ways. So a relaxed version survives exactly where it buys something.
- `applied_ranges(min_edge_len)`: `(penalties, lo, hi)` — the `_cheapest` of those readings.
  The penalties are as `Condition.feasible` gives them; the range is the one of the version
  that *admitted* the overlap, since an overlap admitted only by a relaxed ceiling is usable
  over that wider range. An overlap outside the area, **or forbidden**, claims no range and
  reports the whole sequence. Where a dearer version would leave a wider range this is not
  the whole answer — `applied` has both, and `generate_candidates` keeps both.
  Raises when `min_edge_len > max_range`: the profiler cannot see far enough to admit any
  overlap at all.
- `feasible(min_edge_len)`: the penalties of `applied_ranges`; `min_edge_len` is required.
- `row_minima`: raises — there is no score per overlap. `applied_ranges` gives the ranges
  and `profile.reach` how far each position reaches.
- `plot_rows(a, b, ax)`: `profile.plot_reach` at this condition's ceiling, with the area
  shaded, so a local condition drops into `Overlaps.plot_rows` beside the map ones (same
  sequence coordinates, so the shared x axis lines up). `b` is clamped to the last profiled
  position. The relaxed versions are not drawn: each has a ceiling of its own.

### `MapStore`

A cache of one map per scorer, and one profile per profiler, over one shared grid. The two
share a store because a condition takes either and does not care which it got.

- `__init__(seq, grid)`: stores the sequence and grid, with
  `_maps: dict[AbstractScorer, OverlapMap]` and
  `_profiles: dict[AbstractProfiler, OverlapProfile]`.
- `get(scorer)`: builds the map on first use with `scorer.build_map` and makes it
  read-only, or the profile with `profiler.build_profile`. Profile rows are **not** frozen:
  a profile is built empty and grows as conditions ask for deeper levels, and every reader
  shares that growth on purpose.
- `view(scorer, grid)`: `get(scorer).view(grid)`. Called by `Overlaps.add_condition`.
- `__contains__`, `__len__`, `__repr__`: the usual container methods, counting maps and
  profiles together.

### `BackgroundKmers` (dataclass)

K-mer count table for a background. Fields: `kmer`, `keys` (sorted codes), `counts`.

- `__post_init__` / `_check_kmer(kmer)`: requires 2 ≤ kmer ≤ 16.
- `from_fasta(fasta, kmer)` / `from_seqs(seqs, kmer)` / `load(path)` *(classmethods)*:
  constructors.
- `save(path)`: writes an `.npz` file.
- `encode_seqs(seqs, kmer)` *(static)*: counts the k-mers on both strands, dropping and
  warning about invalid ones.
- `lookup(seq)`: the background count for each k-mer of `seq`, found with
  `searchsorted`.

### `KmerHomology(AbstractScorer)` (frozen, abstract)

Base for k-mer-based scorers. Field: `kmer=15`.

- `_kmer_scores(seq)` *(abstract)*: per-k-mer scores in 0..1, plus the multiplier, which
  `_fill` returns as the scale (the offset is 0).
- `_fill(...)`: worst k-mer score in each overlap, computed as a running max over
  sliding windows. Overlaps shorter than `kmer` score 0.

### `BGHomology(KmerHomology)`

Homology against a background genome. Fields: `cap`, `bg_fasta`, `bg_npz`, `bg`
(excluded from equality and the hash).

- `__post_init__`: checks `cap`, loads the background, checks that `kmer` matches, and
  lowers `cap` to the highest count or clips the counts to `cap`.
- `_load_bg()`: loads from FASTA if given, otherwise from the npz.
- `_kmer_scores(seq)`: `lookup(seq) / cap`, with multiplier `cap`.

### `SelfHomology(KmerHomology)`

Repeats within the sequence itself.

- `_kmer_scores(seq)`: builds `BackgroundKmers.from_seqs([seq])`, subtracts 1 from each
  count (the k-mer itself), and normalises by the maximum.

### `BoundaryMotif(AbstractScorer)`

Overlap opens and closes on a motif. Field: `motif="GC"`.

- `_fill(...)`: regex with a lookahead, so overlapping matches are all found. A cell
  scores 0 if a match starts at the overlap start and one ends at the overlap end,
  otherwise 1.

### `LocalHomology(AbstractProfiler)`

How far an overlap reaches before one of its k-mers turns up again. Fields: `kmer=15`,
`include_reverse=True`, plus `max_range`. The profiled positions are the k-mer starts, and
level *n* is the *n*-th nearest copy on each side.

- `_prepare(seq)`: one stable `argsort` of the **canonical** k-mer codes (the smaller of a
  k-mer's own code and its reverse complement's, so two positions share a key exactly when
  one carries the other's k-mer or its reverse complement; a palindrome is one entry of its
  group, not a copy of itself). Every level reuses it.
- `_level_boundaries(state, n)`: compares that order with itself shifted by `n` — matching
  keys `n` ranks apart are the *n*-th previous and next copy. The range of a position is
  `[p + 1, q + kmer - 1)`, so it may hold up to `kmer - 1` bases of a copy but never a
  whole one. Copies are found wherever they are; `max_range` bounds the reach of an
  overlap, not the search, so a copy just beyond it still shows up here and is saturated
  away in `cell_reach`.

*(`PolyX` is commented out and marked TODO.)*

---

## `choppy/fragmentor.py`

### `NoAssemblyError(RuntimeError)`

Raised by `Fragmentor.chop` when no chain of overlaps spans the sequence.

### `GapError(NoAssemblyError)`

- `__init__(message, gaps)`: carries `gaps`, a list of `(start, end)` regions no
  segment can bridge. Raised by `Fragmentor.gap_check`.

### `Candidates`

Sorted parallel arrays of candidate overlaps: `starts`, `ends`, `extra_penalty`, and
`range_start` / `range_end`, all read-only. They always include the sentinels `(0, 0)` and
`(seq_len, seq_len)`.

One entry is one **reading** of an overlap, not one overlap: the same `(start, end)` may
appear several times, once per price a relaxed local condition can admit it at, each with
the range that price buys. No two entries are the same reading, though — `add` drops exact
repeats.

`range_start` / `range_end` are the stretch the candidate stays usable in, as the local
conditions left it: a fragment or segment using the overlap has to lie inside
`[range_start, range_end)`. The default, and what a hand-added overlap gets, is the whole
sequence, which constrains nothing — and so, since `OverlapProfile.to_range` saturates, is
what a generated candidate gets on a side no copy bounds within the horizon. A side is
binding exactly when `range_start > 0` or `range_end < seq_len`; the *width* is not the
test, since one bound side and one free side can still span almost the whole sequence.
**Nothing reads it yet** — `chop` still assembles on the lengths and the penalties alone.

- `__init__(seq_len, starts, ends, extra_penalty, range_start, range_end)`: sets up the
  sentinels, then calls `add`.
- `_freeze(arr)` *(static)*: makes an array read-only.
- `_pairs(starts, ends)`: checks and converts the input of `add` and `remove` (real
  overlaps only, so never a sentinel). `_keys(starts, ends)`: one int per pair.
  `_column(value, name, shape, dtype)`: one value per candidate, from a scalar or one each.
- `add(starts, ends, extra_penalty, range_start, range_end, skip_duplicates)`: validates,
  concatenates and lexsorts **every field together**, then drops repeats. The two modes
  differ in what counts as one:
  - `skip_duplicates=True` (the default, used when merging generations): a whole repeated
    *reading* — same overlap **and** same range. Sorting on `(range_hi, range_lo, end,
    start)` puts those next to each other, which adjacency alone would not, now that one
    overlap may hold several readings. The oldest survives.
  - `skip_duplicates=False` (`_with_manual`, where a manual overlap must win): the whole
    `(start, end)` group collapses to its newest entry.
- `remove(starts, ends, missing_ok)`: drops those pairs from every field; an absent one
  raises `KeyError` (nothing removed) unless `missing_ok`.
- `__len__`: count including the sentinels.
- `n_overlaps`: count of real entries (without the sentinels) — readings, so more than the
  number of distinct positions where one overlap has several.
- `__iter__`: `(start, end)` pairs as plain ints, repeats included.
- `__repr__`.

### `Overlaps` (dataclass)

One level (segment or fragment) and its conditions and candidates. Fields: `seq`,
`min_len`, `max_len`, `min_step`, `conditions`, `candidates`, `maps` (a `MapStore`),
`grid` (an `OverlapGrid`), `manual` (a `Candidates` of hand-added overlaps), and
`_generated`, a `_Generation` named tuple: the last generated `candidates`, the `state`
they were built from, and the generation's `own` candidates before the manual merge.

- `__post_init__`: builds its own `grid` and an empty `manual`. Uses the given `maps`
  (after checking that the sequence matches and the grid fits, via `grid.slices`) or
  creates its own `MapStore`.
- `__setattr__` / `_check_min_step(min_step)` *(static)*: every assignment of `min_step`,
  in `__init__` too, is checked: `None` or a positive int, `1` stored as `None` (nothing to
  thin). So `min_step` can be changed at any time.
- `shape`: the grid's shape.
- `constraints` / `objectives`: the conditions filtered by `is_constraint` /
  `is_objective`.
- `add_condition(condition)`: enforces a unique name (several conditions may share a scorer), then
  calls `condition.bind(maps.view(scorer, grid))`.
- `get_condition(name)`: looks up a condition by name.
- `feasible_penalties(min_edge_len=None)`: sum of `feasible()` over all conditions,
  constraints and objectives (`inf` = forbidden). `min_edge_len` is needed only by a local constraint, which raises
  without it.
- `_readings(min_edge_len)`: a generator of `(penalties, lo, hi)` grids, one per
  **combination** of the conditions' readings (`itertools.product` over
  `Condition.applied`). Within a combination the penalties are summed and the ranges
  **intersected** (`lo = max`, `hi = min`), as `Applied.as_grids` gives them. A condition
  that reads one way and bounds nothing — every map condition, and a local one whose
  relaxed versions buy nothing anywhere — is summed into the base penalty up front instead
  of multiplying the product, so the usual case is one reading and the loop runs once.
- `_penalties_and_ranges(min_edge_len)`: the `_cheapest` of those readings — the penalties
  of `feasible_penalties` plus, where several prices admit, the range of the cheapest.
  What `feasible_penalties` reads; `generate_candidates` keeps every reading instead.
- `_room(lo, hi, max_span)`: `(back, forward)` per cell — how far a piece ending on the
  overlap may start before its end and one starting on it may end past its start, **capped
  at `max_span`** (the longest piece a range has to hold: a segment, on either level) and
  counted in whole `min_step`s. The cap is what makes an unbounded overlap compare equal to
  its unbounded neighbours instead of drifting with its own position; the step is what
  keeps a one-base difference from counting. `None` when no condition is local, there being
  nothing to compare.
- `_thin(penalties, room=None)`: greedily — smallest penalty first, then most room, then by
  start and end — keeps a feasible cell and sets the neighbours **it dominates** within
  `min_step` (Manhattan distance in start/end, both directions) to `inf`: those whose
  `room` leaves a piece no more space on either side. A neighbour that reaches further one
  way is not represented by the kept one, so it survives, and the assembly chooses between
  them. With `room=None` every neighbour is dominated, which is thinning by penalty alone,
  so the pairwise `min_step` spacing holds only in that case. A kept cell is never
  suppressed afterwards (`kept`), since suppression is no longer symmetric. The penalties
  include the objectives', so it keeps the overlaps nearer the optimum.
- `generate_candidates(min_edge_len, max_span=None)`: for **each** reading of `_readings` —
  `inf` outside `grid.edge_mask`, rounded to `PENALTY_DECIMALS` (1), then `_thin` with that
  reading's `_room`, then `grid.overlap` — and the surviving cells of all of them
  concatenated into one `Candidates`, with the penalties as `extra_penalty` and the
  intersected ranges (the generation's own); then `_with_manual` merges in `manual` (manual
  overlaps win). Records `_generated`.
  Each reading is thinned **on its own**, not against the others: a cell dominated in the
  relaxed reading can still be kept in the main one, so a position may survive under one
  price and not another, and nearby positions may survive under different prices. That
  keeps a little more than a joint pass would, which the assembly tolerates; dropping an
  overlap that was the only cheap way through, it would not.
  `max_span` left `None` falls back to the widest `max_range` among the level's local
  conditions — `Fragmentor` passes `max_segment_len`, which is the right span on **both**
  levels, so a level used on its own can thin differently from one used through a
  `Fragmentor`.
- `_with_manual(own)`: a copy of `own` with `manual` merged in (arrays shared until `add`).
  A manual overlap replaces **every** reading of the same `(start, end)`.
- `n_positions`: how many distinct `(start, end)` the candidates hold, sentinels aside —
  below `candidates.n_overlaps` by the number of extra readings.
- `_generation_state()`: `min_step` and the `(condition, version)` pairs, used for staleness.
- `candidates_stale`: true if there are no candidates, or if they were generated and
  the conditions or `min_step` have changed since. Candidates assigned directly are never
  stale.
- `add_candidates(starts, ends, extra_penalty, range_start, range_end)`: adds to `manual`
  and to the current `candidates`. The range defaults to the whole sequence: a hand-added
  overlap is the user's call, not the local conditions'.
- `remove_candidates(starts, ends)`: drops hand-added overlaps from `manual` (`KeyError`
  for any other) and from the current candidates, which are rebuilt from the generation's
  own plus the remaining manual ones, so a generated candidate a manual one had replaced
  comes back. Directly assigned candidates just lose those entries.
- `_require_candidates()`: returns `candidates` or raises.
- `_gaps()`: `(opens, closes)` per split. Each open is `start_i`; each close is a
  suffix-minimum of the ends.
- `gap_lengths()`: `closes - opens`.
- `plot_gap_lengths(min_gap_len, ax)`: histogram of the gap lengths.
- `plot_rows(indices, a, b)`: stacked subplots, one `Condition.plot_rows` per selected
  condition, local ones included — they draw their reach rather than a score, over the same
  sequence coordinates, so the shared x axis still lines up.
- `get_gapped_regions(min_gap_len)`: the `(open, close)` regions with length ≥ the
  threshold.

### `Assembly` (dataclass)

The result. Fields: `segments`, `overlaps`. `__len__` gives the number of segments.

### `Fragmentor` (dataclass)

The top-level API that owns both levels. Init params: `seq`, the segment overlap and
segment lengths, optional fragment overlap and fragment lengths, and `min_step` (what both
levels start with; each level's `min_step` can be changed on its own afterwards).
Fields: `grid` (the union of both levels' overlap ranges), `maps` (a shared
`MapStore`), `segment_overlaps` and `fragment_overlaps` (both `Overlaps`),
`use_fragments`, `seq_len`.

- `__post_init__(...)`: runs `check_seq`, validates both levels with `_check_lengths`,
  checks how fragments relate to segments, and builds the shared `grid`/`maps`. Then
  calls `_warn_unused_lengths` and builds the two `Overlaps` sharing `maps`.
- `_warn_unused_lengths(ranges)`: warns when most of the shared grid's lengths are used
  by neither level.
- `_check_lengths(name, ...)` *(static)*: checks types and positivity, that min ≤ max,
  and that max_len > min_len. Enforces `min_len > 2 * max_overlap_len`, lowering
  `max_overlap_len` with a warning or raising.
- `_level(fragment)`: returns the segment or fragment `Overlaps`, raising if there's no
  fragment level.
- `add_condition(condition, fragment)` / `get_condition(name, fragment)`: delegate to
  `_level`. A local condition on the fragment level warns when its `max_range` is below
  `max_segment_len`: a fragment can sit anywhere in a segment, so the rest of that segment
  would go unexamined.
- `_lengths(fragment)`: `(min_len, max_len)` of the segments or fragments.
- `generate_candidates(fragment)`: `level.generate_candidates(min_len)`.
- `_current_candidates(fragment)`: regenerates first if `candidates_stale`.
- `plot_gap_lengths(...)` / `plot_rows(...)`: delegate to the level
  (`plot_gap_lengths` makes sure the candidates are current first).
- `gap_check(fragment, min_gap_len)`: uses `get_gapped_regions` with threshold
  `max_len + 1` (or `min_gap_len`) and raises `GapError` with the gaps.
- `add_candidates(starts, ends, extra_penalty, range_start, range_end, fragment)` /
  `remove_candidates(..., fragment)`: delegate to the level.
- `explore(fragment, show, a, b, row_height)`: the interactive explorer of the level, a
  `LevelExplorer` (imported lazily: it needs the `gui` extra).
- `chop()`: runs `gap_check` on both levels, then `_shortest_path` over the segment
  candidates. Raises `NoAssemblyError(_why_stuck(...))` if there's no path; otherwise
  `_walk_back` gives the `Assembly`.
- `_shortest_path(starts, ends, min_len, max_len, extra_penalty)` *(static)*: one
  forward DAG sweep; edge `i → j` weighs `EDGE_PRICE (1) + extra_penalty[j]`, so the cost is segments
  plus penalties of the overlaps used. Each vertex relaxes a window found by `searchsorted`, keeping
  only lengths within the bounds. Returns `(weights, back)`.
- `_walk_back(back)` *(static)*: rebuilds the path from the back-pointers.
- `_why_stuck(starts, ends, weights)`: explains how far the chain got and how big the
  gap after that is.

## `choppy/explorer.py`

The notebook explorer behind `Fragmentor.explore`: ipywidgets around one plotly
`FigureWidget`, editing the live objects. Needs the `gui` extra (ipywidgets, plotly,
anywidget); importing the module without it raises an `ImportError` naming the extra.

### Helpers

| Name | What it does |
|---|---|
| `parse_value(text, kind)` | A field's text as a value: `""`/`"none"` → `None`, else a float or a whole int; `ValueError` otherwise. |
| `format_value(value)` | The reverse, for showing stored values (`None` → `""`). |
| `coverage(starts, ends)` | The union of `[start, end)` intervals as runs (starts, ends, counts): a candidate lane's thick strokes. |
| `relaxed_rows(condition, r)` | The overlap starts where relaxed version `r` can matter; delegates to `Condition.relaxed_rows`. |
| `describe_relaxed(r)` | One line for a relaxed version: id, bounds it sets, penalty, area. |
| `_attempt(action)` | Runs an edit, catching what a refused one raises and recording warnings. |
| `_Geometry` | Pixel layout of the blocks: each condition gets `row_height` px (title strip, score panel, gap, lanes, tick space), so the fixed-height panels stay level with them. |
| `_axes(k)` / `_key` / `_legend(k)` / `_block_layout` | Axis and legend names of block `k`, and its layout (x axes matched to the first). `_block_layout` takes `ytitle`, `zeroline`, `xtitle` and `yrange`, which a local block sets differently. |

### `LevelExplorer`

`LevelExplorer(level, lengths, name, show, a, b, row_height, max_span)`. `lengths` is the
level's (min_len, max_len) of segments or fragments: `min_len` for `generate_candidates`,
`max_len` for the gaps. `max_span` is that call's span (`Fragmentor.explore` passes
`max_segment_len`), so Regenerate thins exactly as `chop` does. It displays as its `widget`
through `_repr_mimebundle_`.

- One figure, with a block per ticked condition. Each block has score traces
  (`_score_traces`: `row_minima`, WebGL, cached per condition), light traces (threshold
  lines and relaxed bounds over `relaxed_rows`, each with an `#id` label) and lane traces
  (`pass` / `relaxed` / `manual` runs, plus gap hover targets). The shapes are the area
  washes and the gap washes from `get_gapped_regions(max_len + 1)`; the annotations are the
  block titles and a stale / no-candidates note. Each trace carries `meta = {block, kind}`,
  so `_redraw_block` and `_redraw_candidates` replace only what changed. `_rebuild` keeps
  the current zoom.
- **A local condition's block** draws reach instead (`_reach_traces`, the plotly twin of
  `OverlapProfile.plot_reach`): forward above the zero line and back below it, at the
  condition's ceiling in `SCORE` with the levels either way in fainter `STRICTER` /
  `LOOSER`, a level that bounds nothing new left out. Its light traces are the two dashed
  `± max_range` edges rather than threshold lines, since a local `max_val` is a count of
  violations and not a height; its y axis is "reach (bp)", keeps its zero line and is scaled
  to `± max_range` with room above for the legend; and the shared x axis is renamed "position
  in the sequence", which is what both kinds of block measure along. The relaxed versions are
  not drawn, exactly as in `LocalCondition.plot_rows`. Since the picture is drawn *at* the
  ceiling, `_redraw_block` replaces a local block's score traces as well as its light ones.
- `_ConditionPanel`: one per shown condition, fixed at `row_height`. Its fields go through
  one `Condition.update` call (`_apply_thresholds`); its relaxed section lists the versions
  with remove buttons and has an add form (`_add_relaxed` / `_remove_relaxed`). On a local
  condition the `min_val` and `opt_val` fields (and the relaxed form's `min_val`) are
  disabled, the title is marked "local", and the relaxed note says why none is plotted.
- Toolbar: `checks` (scrolling checklist, `show_all` / `show_none`), `min_step`
  (`_on_min_step`), `regenerate` (`_on_regenerate`), the add-candidate fields and
  `add_candidate` (`_on_add_candidate`), the `manual` list with remove buttons
  (`_remove_manual`), and Refresh (`refresh()`: re-reads everything after outside changes).
- `_relaxed_colors(i, c)`: each relaxed version keeps the first free colour slot for as long
  as it exists; beyond the three slots, versions are muted. Colours are never cycled.
- `_read_candidates` / `_update_status`: split the candidates into the lanes (`pass`:
  generated, no penalty; `penalised`: generated, with one, split further into the
  `PENALTY_BINS` steps; `manual`), find the gaps, and write the status line (counts, the
  penalty colour key, gaps with coordinates, staleness).
- `_lane_traces`: one stroke per lane, and per penalty step in `penalised`, coloured on the
  violet ordinal ramp `PENALTY_RAMP` and drawn dearest first, so the colour at each
  position is the cheapest penalty available there. Stale lanes are all `MUTED`.

---

## Major relations

```
Fragmentor
 ├─ grid: OverlapGrid (union of both levels' ranges)
 ├─ maps: MapStore(seq, grid) ──────────────── shared ─────────────┐
 ├─ segment_overlaps: Overlaps(maps=maps)                          │
 └─ fragment_overlaps: Overlaps(maps=maps) | None                  │
        ├─ grid: OverlapGrid (own range; must fit maps.grid.slices)│
        ├─ conditions: [Condition] ── bind(maps.view(scorer, grid))┘
        │        ├─ scorer: AbstractScorer ── build_map → OverlapMap (cached in MapStore)
        │        │         ├─ BoundaryMotif
        │        │         └─ KmerHomology ─┬─ BGHomology ── BackgroundKmers (from fasta/npz)
        │        │                          └─ SelfHomology ── BackgroundKmers.from_seqs
        │        └─ [LocalCondition, built by Condition.__new__ from a profiler]
        │                 └─ profiler: AbstractProfiler ── build_profile → OverlapProfile
        │                            └─ LocalHomology        (cached in MapStore, grows by level)
        ├─ manual: Candidates (hand-added, merged into every generation; remove_candidates)
        └─ candidates: Candidates  ← generate_candidates (per reading of _readings: edge_mask → _thin ← _room)

Fragmentor.explore(fragment) ── LevelExplorer(level, lengths, max_span)
        ├─ reads: conditions (row_minima or profile.reach, thresholds, relaxed, area_rows),
        │         candidates,
        │         manual, candidates_stale, get_gapped_regions
        └─ edits: Condition.update / add_relaxed / remove_relaxed, Overlaps.min_step,
                  generate_candidates (button only), add_candidates / remove_candidates
```

### Key flows

- **Map sharing:** each scorer's map is built once over the widest grid in `MapStore`.
  Each level reads it through a zero-copy `OverlapMap.view`, cut down with
  `OverlapGrid.slices`. Equal scorers get the same map because scorers are frozen and
  hashed by their parameters.
- **Profile sharing and growth:** a profiler's profile is kept in the same `MapStore` and
  shared the same way, but it is built *empty*. Its per-position rows do not depend on the
  overlap lengths, so every view shares the same `rows` object; reading a threshold builds
  the level it needs (`level_of(max_val)` = `max_val + 1`) and keeps it, so the levels in
  hand are exactly the ones some condition has asked for, for both levels at once. Growth
  reuses the one sort in `state`, so a deeper level is two appended rows, not a rebuild.
- **Local constraints:** a `LocalCondition` has no score per overlap, only a range. An
  overlap passes when its range leaves room for a shortest segment or fragment on either
  side, so `feasible` needs that length, which `generate_candidates` already has;
  `feasible_penalties` passes it down and intersects the ranges, and each candidate carries
  the result in `range_start` / `range_end`. Nothing consumes the range yet.
- **Readings:** a relaxed local version is not simply dearer — it answers at a deeper level,
  so it buys a wider range. Neither version wins on its own terms, so `Condition.applied`
  hands both up as separate *readings*, `Overlaps._readings` crosses the conditions', and
  `generate_candidates` keeps each surviving reading as its own candidate entry: one
  `(start, end)`, two prices, two ranges, and the assembly picks. A map condition's versions
  are comparable (same range, one price each), so it reads one way.
- **Staleness:** `Condition.update` and threshold assignments bump `version`.
  `Overlaps._generation_state` (`min_step` plus the condition versions) is compared with the
  state saved at generation, and `Fragmentor._current_candidates` regenerates when they
  differ. Adding or removing hand-made candidates updates the current candidates in
  place and never makes them stale.
- **Explorer:** an edit in a panel changes the live condition and redraws its block. The
  candidates are not regenerated: they show as stale (faded lanes, a note) until Regenerate
  is pressed, or until `chop` / `gap_check` regenerate them.
- **Chop pipeline:** `chop` → `gap_check` (on both levels) → `_current_candidates` →
  `generate_candidates` → `_gaps` / `get_gapped_regions` → `_shortest_path` over the
  segment candidates → `_walk_back` → `Assembly`. Failures raise `GapError` or
  `NoAssemblyError`.
- **Fragments today:** the fragment level is generated and gap-checked, but `chop` only
  builds the path over the segment candidates, and it ignores the candidate ranges, so a
  local condition currently shapes which overlaps are candidates but not how they chain. `extra_penalty` (relaxed constraints,
  objectives and hand-added overlaps) is added to the path cost. Objectives act on
  overlaps only: there are no edge-level objectives yet (e.g. an optimal segment length).
