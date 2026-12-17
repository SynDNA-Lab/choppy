"""Choppy: cut a DNA sequence into pieces that assemble back together by homology.

Built for TAR cloning in S. cerevisiae, where the pieces are joined in vivo by homologous
recombination, so every junction has to be unique enough that the pieces can only go back
together one way.

A cut is made on two levels. A **segment** is what gets assembled and cloned in one go; a
**fragment** is one ordered piece of a segment. Both are cut at **overlaps**, the stretches
two neighbouring pieces share, and an overlap is a candidate only if it passes the
conditions put on it::

    import choppy as cp

    f = cp.Fragmentor(seq,
                      min_segment_overlap_len=80, max_segment_overlap_len=200,
                      min_segment_len=1500, max_segment_len=8000,
                      min_fragment_overlap_len=80, max_fragment_overlap_len=200,
                      min_fragment_len=500, max_fragment_len=3200,
                      min_step=10)
    bg = cp.BGHomology(kmer=15, bg_npz="yeast-k15.npz")
    f.add_condition(cp.Condition(bg, max_val=0.0, name="bg"))
    f.add_condition(cp.Condition(cp.BoundaryMotif("GC"), max_val=0.0, name="gc"))
    assembly = f.chop()

A `Condition` is a scorer (which builds one map of every potential overlap, shared between
the levels) plus thresholds on it. With `min_val`/`max_val` it is a constraint and rules
overlaps out; with `opt_val` it is an objective and prices them; `add_relaxed` buys a
forbidden one back for a penalty. `chop` then cuts at the lowest total cost.

The fragment lengths are optional, all four or none. Without them a segment is cut in one
piece and the same search runs on segments alone.

The notebook explorer, `Fragmentor.explore`, needs the `gui` extra; `choppy.LevelExplorer`
is imported on first use so that the rest of the package works without it.
"""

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
    SelfHomology,
    reverse_complement,
)
from choppy.fragmentor import (
    EDGE_PRICE,
    Assembly,
    Candidates,
    Fragmentor,
    GapError,
    NoAssemblyError,
    Overlaps,
)
from choppy.records import (
    parse_sequence_files,
    read_sequence,
    sequence_format,
    write_records,
)

__version__ = "0.1.0"

__all__ = [
    # cutting
    "Fragmentor",
    "Assembly",
    "Overlaps",
    "Candidates",
    "EDGE_PRICE",
    "NoAssemblyError",
    "GapError",
    # conditions
    "Condition",
    "LocalCondition",
    "LinearPenalty",
    # scorers and profilers
    "BGHomology",
    "SelfHomology",
    "BoundaryMotif",
    "LocalHomology",
    "KmerHomology",
    "AbstractScorer",
    "AbstractProfiler",
    "BackgroundKmers",
    # maps
    "OverlapGrid",
    "MapStore",
    # sequence files
    "parse_sequence_files",
    "read_sequence",
    "write_records",
    "sequence_format",
    # helpers
    "reverse_complement",
    # on demand, needs the `gui` extra
    "LevelExplorer",
]


def __getattr__(name: str):
    """Import the explorer only when it is asked for.

    choppy.explorer raises on import without the `gui` extra, which would make every
    `import choppy` fail with it; the error it raises says what to install, so it is worth
    letting through here rather than hiding.
    """
    if name == "LevelExplorer":
        from choppy.explorer import LevelExplorer

        return LevelExplorer
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(__all__)
