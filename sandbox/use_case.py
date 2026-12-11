# %%
import warnings

import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from choppy.constraints import (BackgroundKmers, BGHomology, BoundaryMotif,
                               Condition, LocalHomology, SelfHomology)
from choppy.fragmentor import Fragmentor, GapError, NoAssemblyError

# %%
all_sequences = {rec.id: rec for rec in SeqIO.parse("data/20240414-forSveta.fa", "fasta")}

record = all_sequences["Pereira_COS-SynDNA-f2"]
seq = str(record.seq).upper()
print(record.id, len(seq), "bp")
# %%
f = Fragmentor(
    seq,
    min_segment_overlap_len=60, max_segment_overlap_len=120,
    min_segment_len=1500, max_segment_len=3000,
    min_fragment_overlap_len=30, max_fragment_overlap_len=60,
    min_fragment_len=500, max_fragment_len=1000,
    min_step=10,
)
# %% [markdown]
bg_kmers = BackgroundKmers.load("data/S_cerevisiae-small-k15.npz")

print(f"{len(bg_kmers.keys):,} distinct 15-mers in the background")

# %%
f.add_condition(Condition(SelfHomology(kmer=15), max_val=0.0, name="self"))
f.add_condition(Condition(BGHomology(kmer=15, cap=1024, bg_npz="data/S_cerevisiae-small-k15.npz"),
                          max_val=0.0, name="bg"))
f.add_condition(Condition(BoundaryMotif(motif="[GC]{3}"), max_val=0.0, name="gc3"))

f.segment_overlaps.conditions

print("constraints:", [c.label for c in f.segment_overlaps.constraints])
print("objectives: ", [c.label for c in f.segment_overlaps.objectives])
print("maps built: ", len(f.maps))

# %%
f.get_condition("bg").plot_rows()

# %%
f.plot_rows(a=0, b=4000)   
f.plot_rows(indices=["self", "gc3"], a=14000, b=19000) 

# %%
candidates = f.generate_candidates()
print(candidates, "->", candidates.n_overlaps, "real overlaps (plus the two sentinels)")
print("first few:", [ov for ov in list(candidates)[:5]])

# %%
f.plot_gap_lengths()
gaps = f.segment_overlaps.gap_lengths()
print("gaps: median", int(np.median(gaps)), "max", int(gaps.max()),
      "| max_segment_len", f.max_segment_len)

# %%
try:
    asm = f.chop()
    print(len(asm), "segments")
except GapError as e:
    print("GapError:", e)
    stuck = e.gaps
    (a, b), = stuck
except NoAssemblyError as e:
    print("NoAssemblyError:", e)

f.plot_rows(indices=["self", "gc3"], a=a-1000, b=b+1000)
# %%
self_hom = f.get_condition("self")
rid = self_hom.add_relaxed(max_val=4.0, extra_penalty=1.0, start=a, end=b)
print("relaxed version", rid, ":", self_hom.relaxed[-1])
print("candidates now stale:", f.segment_overlaps.candidates_stale)

# The plots read the condition live: the relaxed ceiling is drawn over the starts it
# applies to, labelled with its id, beside the main threshold.
f.plot_rows(indices=["self"], a=a-1000, b=b+1000)
# %%
asm = f.chop()
print(len(asm), "segments")
for i, (s, e) in enumerate(asm.segments, 1):
    print(f"  segment {i}: [{s:6d}, {e:6d})  {e - s:5d} bp")
print("junction overlaps:", asm.overlaps)

# %%
# Which junctions used the relaxed rule? Look up their penalty in the candidate list.
c = f.segment_overlaps.candidates
for s, e in asm.overlaps:
    i = int(np.flatnonzero((c.starts == s) & (c.ends == e))[0])
    flag = "  <- relaxed" if c.extra_penalty[i] else ""
    print(f"  [{s:6d}, {e:6d})  {e - s:3d} bp  penalty {c.extra_penalty[i]:.1f}{flag}")


# %%
# manually adding candidates
self_hom.remove_relaxed(rid)          # back to the strict rule, and a gap
f.generate_candidates()
print("gaps again:", f.segment_overlaps.get_gapped_regions(f.max_segment_len + 1))

f.add_candidates([16000], [16080], extra_penalty=0.5)
print("manual:", list(f.segment_overlaps.manual))
asm_manual = f.chop()
print(len(asm_manual), "segments with the hand-placed junction")

# %%
f.remove_candidates([16000], [16080])
print("manual now:", f.segment_overlaps.manual.n_overlaps,
      "| gaps:", f.segment_overlaps.get_gapped_regions(f.max_segment_len + 1))

# %% [markdown]
# edit the thresholds

print("before:", self_hom)
self_hom.update(max_val=2.0)          # tolerate 15-mers occurring up to twice more
f.get_condition("bg").max_val = 1.0   # and a little host-genome similarity
print("after: ", self_hom, "| stale:", f.segment_overlaps.candidates_stale)

asm_loose = f.chop()
print(len(asm_loose), "segments with the loosened rules:", asm_loose.segments)
# %%
# reusing the SelfHomology map that is already built (no new map, see `len(f.maps)`).
f.add_condition(Condition(SelfHomology(kmer=15), max_val=0.0, start=17000, end=len(seq),
                          name="self (strict)"))
print("maps built:", len(f.maps))
print("area rows:", f.get_condition("self (strict)").area_rows())

asm_area = f.chop()
print(len(asm_area), "segments:", asm_area.segments)

f.plot_rows(indices=["self", "self (strict)"]) 
# %% [markdown]
# min_step: how finely to sample the candidates

for step in (1, 10, 50):
    f.segment_overlaps.min_step = step
    print(f"min_step={step:3d}: {f.generate_candidates().n_overlaps:6d} candidates")

f.segment_overlaps.min_step = 10

# %%
f.explore(show=["self", "gc3", "bg"], a=13000, b=20000)
# %% [markdown]
# Local conditions: a rule that gives an overlap a range instead of a score
#
# A fragment junction has to be unique inside the segment it is assembled in, not across
# the whole sequence. That is a local question -- not "how repetitive is this overlap" but
# "how far either way can a fragment reach before one of the overlap's k-mers turns up
# again" -- and the answer is a range, not a number. A profiler answers it, and Condition
# builds a LocalCondition when it is handed one instead of a scorer.

# %%
local_hom = Condition(
    LocalHomology(max_range=f.max_segment_len,  # a fragment sits anywhere in a segment
                  kmer=15, include_reverse=True),
    max_val=0,          # tolerate no copy of any of the overlap's 15-mers within the range
    name="local",
)
f.add_condition(local_hom, fragment=True)
print(type(local_hom).__name__, "| is_local:", local_hom.is_local)
print("the shared store now holds", f.maps)

# %%
# Levels are not declared up front: max_val = m is answered by level m + 1, and the
# profile builds that level the first time something asks for it and keeps it. The sort
# it grows from is done once, so a deeper level is two appended rows, not a rebuild.
print("levels built:", local_hom.profile.levels)                  # nothing yet

back, forward = local_hom.profile.reach(local_hom.max_val)        # reads level 1
room = forward - back + local_hom.scorer.kmer                     # each range's width
print(f"after reading max_val = 0: {local_hom.profile.levels}")
print(f"{int((room < f.max_fragment_len).sum())} positions have no room for a "
      f"{f.max_fragment_len} bp fragment; the worst has {int(room.min())} bp")

local_hom.max_val = 1         # tolerate one copy: the second one now bounds the range
local_hom.profile.reach(local_hom.max_val)
print(f"after reading max_val = 1: {local_hom.profile.levels}"
      f" | still one profile in the store: {len(f.maps)}")
local_hom.max_val = 0

# %%
# The profile is read per position: how far back and forward it reaches before a copy
# shows up. Flat at +/- max_range where nothing is in reach, dipping towards 0 where a
# copy closes in -- and a dip on both sides at once is a position no fragment fits around.
local_hom.plot_rows()                      # the whole sequence
local_hom.plot_rows(a=15000, b=16500)      # the most repetitive stretch, zoomed in

# Read the first plot against the GapError further up: the band of dips the profile finds
# is the same stretch the segment level could not cross, (14764, 18386), reached here from
# an independent direction -- local repeats rather than a whole-sequence score.

# The fainter points are one level either way: what tolerating one more or one fewer copy
# would give. Asking for them is what grows the profile by a level.
local_hom.profile.plot_reach(1, a=15000, b=16500)
print("levels after plotting max_val = 1 with its neighbours:", local_hom.profile.levels)

# %%
# An overlap is feasible when its range leaves room for a shortest fragment on either
# side: the fragment ending on it and the one starting on it both have to fit.
penalties = local_hom.feasible(f.min_fragment_len)
print(f"{int(np.isinf(penalties).sum()):,} of {penalties.size:,} potential fragment "
      f"overlaps are forbidden by the local rule")

cand = f.generate_candidates(fragment=True)
clip = local_hom.scorer.max_range
bounded = ((cand.range_start[1:-1] > np.maximum(cand.starts[1:-1] - clip, 0))
           | (cand.range_end[1:-1] < np.minimum(cand.ends[1:-1] + clip, len(seq))))
print(f"{cand.n_overlaps:,} fragment candidates, {int(bounded.sum()):,} of them bounded by "
      f"a real copy rather than just by max_range")

# Every candidate carries the range its local conditions left it: what a fragment using
# that junction has to fit inside. Nothing reads it yet -- chop still assembles on the
# lengths and the penalties alone -- so this is what the next step will build on.
i = int(np.argmin(cand.range_end - cand.range_start))
print(f"tightest: [{cand.starts[i]}, {cand.ends[i]}) is usable only within "
      f"[{cand.range_start[i]}, {cand.range_end[i]})")

# %%
# The area and the relaxed machinery are the inherited ones. A higher ceiling is the
# looser rule, so add_relaxed's "no lower than the main one" already means "looser", and
# a candidate admitted only by the relaxed version carries that version's wider range.
rid = local_hom.add_relaxed(max_val=2, extra_penalty=0.5, start=15000, end=16500)
relaxed = f.generate_candidates(fragment=True)
regained = set(relaxed) - set(cand)
print(f"relaxed version {rid} over [15000, 16500) brings back {len(regained)} junctions")
penalty_of = dict(zip(zip(relaxed.starts.tolist(), relaxed.ends.tolist()),
                      relaxed.extra_penalty.tolist()))
print("each carrying its extra penalty:", sorted({penalty_of[p] for p in regained}))
local_hom.remove_relaxed(rid)

# %%
# A local condition plots beside the map ones: it draws its reach rather than a score, in
# the same sequence coordinates, so the shared x axis still lines up.
f.add_condition(Condition(BoundaryMotif(motif="[GC]{2}"), max_val=0.0, name="gc2"),
                fragment=True)
f.plot_rows(fragment=True, a=15000, b=16500)

# The explorer draws the same thing interactively: the local block carries the reach, its
# zero line and its +/- max_range edges, with the neighbouring ceilings in their own
# colours. Edit max_val in its panel and the cloud is redrawn at the new ceiling; min_val
# and opt_val are greyed out, since a profile has no score to compare them against.
f.explore(fragment=True, show=["local", "gc2"], a=15000, b=16500)
