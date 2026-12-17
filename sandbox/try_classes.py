# %%
import numpy as np
from Bio import SeqIO

from choppy.constraints import (BackgroundKmers, BGHomology, BoundaryMotif,
                                Condition, LinearPenalty, LocalHomology,
                                OverlapGrid, SelfHomology)
from choppy.fragmentor import Fragmentor, GapError, NoAssemblyError
import matplotlib.pyplot as plt

# %%
all_sequences = list(SeqIO.parse("data/20240414-forSveta.fa", "fasta"))

seq_names = ["Maizel_COS-AT1G27430-GYF2", "Maizel_COS-SETH5",
             "Pereira_COS-SynDNA-f1", "Pereira_COS-SynDNA-f2",
             "PV252688r_p6utr", "PQ537341r_p6utr",
             "PQ488556r_p6utr", "PX021458r_p6utr",
             "MZ289137_rep", "OR500095r_naive"]

sequences = [rec for rec in all_sequences if rec.id in seq_names]

for rec in sequences:
    rec.seq = rec.seq.upper()

sequences_by_id = {rec.id: rec for rec in sequences}

seq = str(sequences_by_id["Pereira_COS-SynDNA-f2"].seq)
print(len(seq), "bp")

# %%
# Both levels at once: segments are what chop assembles, fragments the pieces a segment is
# built from. The fragment lengths are optional (all four or none); they are set here
# because the local condition further down lives on that level.
f = Fragmentor(seq,
               min_segment_overlap_len=50, max_segment_overlap_len=100,
               min_segment_len=300, max_segment_len=1000,
               min_fragment_overlap_len=30, max_fragment_overlap_len=60,
               min_fragment_len=150, max_fragment_len=400,
               min_step=10,
               # room the edge fragments give up for the arms and cut sites added later:
               # not sequence, so it only counts against max_fragment_len
               segment_offset_left=86, segment_offset_right=116,
               seq_offset_left=126, seq_offset_right=105)

# %%
# A Condition = a scorer (builds the map, shared between levels) + thresholds.
# Thresholds are in the scorer's own units (repeat counts, background counts, 0/1 for motifs).
f.add_condition(Condition(SelfHomology(kmer=15), max_val=0.0, name="self"))
f.add_condition(Condition(BGHomology(kmer=15, cap=1024, bg_npz="data/S_cerevisiae-small-k15.npz"),
                          max_val=1.5, name="bg"))
f.add_condition(Condition(BoundaryMotif(motif="GC"), max_val=0.0, name="gc"))
local_hom = Condition(LocalHomology(max_range=f.max_segment_len, kmer=12, include_reverse=True),
    max_val=0, name="local")
f.add_condition(local_hom, fragment=True)

print("conditions: ", [c.label for c in f.segment_overlaps.conditions])
print("constraints:", [c.label for c in f.segment_overlaps.constraints])
print("objectives: ", [c.label for c in f.segment_overlaps.objectives])
print("maps built: ", len(f.maps), "|", f.maps)

# %%
# A single condition, looked up by name (f.segment_overlaps.conditions lists them)
f.get_condition("bg").plot_rows()

# %%
# Several conditions stacked, sharing the x axis; names and indices can be mixed
f.plot_rows(a=0, b=1000)
f.plot_rows(indices=["self", 2], a=0, b=1000)

# %%
candidates = f.generate_candidates()
print(candidates, "->", candidates.n_overlaps, "real overlaps (plus the two sentinels)")
print("first few:", list(candidates)[:5])
f.plot_gap_lengths()

# %%
penalties, lo, hi = f.fragment_overlaps._penalties_and_ranges(f.min_segment_len)

plt.hist((hi - lo).ravel(), bins="auto")
plt.xlabel("hi - lo")
plt.ylabel("Count")
plt.title("Histogram of hi - lo")
plt.show()

# %%
# chop cuts both levels at once: segments at the segment overlaps, and each segment into
# fragments at the fragment ones, under the segment and fragment lengths, the offsets, and
# the range every overlap leaves the segment it sits in.
try:
    asm = f.chop()
    print(f"{len(asm)} segments, {len(asm.fragments)} fragments, cost {asm.cost}")
    for (a, b), group in zip(asm.segments, asm.fragments_by_segment):
        print(f"  [{a}, {b}) {b - a} bp -> {len(group)} fragments {[y - x for x, y in group]}")
    print("segment junctions: ", asm.overlaps)
    print("fragment junctions:", asm.fragment_overlaps)
except GapError as e:
    print("GapError:", e)
except NoAssemblyError as e:
    print("NoAssemblyError:", e)

