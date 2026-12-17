import importlib.util

import numpy as np
import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

import choppy
from choppy.constraints import BackgroundKmers
from choppy.records import (
    parse_sequence_files,
    read_sequence,
    sequence_format,
    write_records,
)


def record(seq: str, name: str = "r") -> SeqRecord:
    return SeqRecord(Seq(seq), id=name, name=name, description="")


def fasta(tmp_path, name: str, *seqs: str):
    path = tmp_path / name
    write_records([record(s, f"{name}_{i}") for i, s in enumerate(seqs)], path)
    return path


def genbank(tmp_path, name: str, *seqs: str):
    path = tmp_path / name
    write_records([record(s, f"s{i}") for i, s in enumerate(seqs)], path)
    return path


# --------------------------------------------------------------------------- sequence_format


@pytest.mark.parametrize("name,fmt", [
    ("x.gb", "genbank"), ("x.gbk", "genbank"), ("x.genbank", "genbank"),
    ("x.fa", "fasta"), ("x.fasta", "fasta"), ("x.fna", "fasta"), ("x.fas", "fasta"),
])
def test_sequence_format_from_the_extension(name, fmt):
    assert sequence_format(name) == fmt


def test_sequence_format_ignores_the_case_of_the_extension():
    assert sequence_format("X.FASTA") == "fasta" and sequence_format("X.GB") == "genbank"


@pytest.mark.parametrize("name", ["x.txt", "x", "x.fa.gz"])
def test_an_unknown_extension_is_refused(name):
    with pytest.raises(ValueError, match="Cannot tell the format"):
        sequence_format(name)


# --------------------------------------------------------------------------- reading


def test_parse_sequence_files_takes_one_path_or_several(tmp_path):
    a = fasta(tmp_path, "a.fa", "ACGT", "GGCC")
    b = genbank(tmp_path, "b.gb", "TTTT")
    assert len(parse_sequence_files(a)) == 2
    assert [str(r.seq) for r in parse_sequence_files([a, b])] == ["ACGT", "GGCC", "TTTT"]


def test_parse_sequence_files_mixes_the_two_formats_in_the_order_given(tmp_path):
    a = fasta(tmp_path, "a.fa", "AAAA")
    b = genbank(tmp_path, "b.gb", "CCCC")
    assert [str(r.seq) for r in parse_sequence_files([b, a])] == ["CCCC", "AAAA"]


def test_parse_sequence_files_accepts_a_path_object(tmp_path):
    assert len(parse_sequence_files(fasta(tmp_path, "a.fa", "ACGT"))) == 1


def test_read_sequence_returns_the_only_record(tmp_path):
    assert str(read_sequence(genbank(tmp_path, "one.gb", "ACGTACGT")).seq) == "ACGTACGT"


def test_read_sequence_refuses_a_file_with_several_records(tmp_path):
    path = fasta(tmp_path, "two.fa", "ACGT", "TGCA")
    with pytest.raises(ValueError, match="holds 2 records"):
        read_sequence(path)


def test_read_sequence_refuses_an_empty_file(tmp_path):
    (tmp_path / "none.fa").write_text("")
    with pytest.raises(ValueError, match="holds 0 records"):
        read_sequence(tmp_path / "none.fa")


# --------------------------------------------------------------------------- writing


def test_write_records_fills_in_the_molecule_type_genbank_needs(tmp_path):
    path = tmp_path / "x.gb"
    write_records(record("ACGTACGTAA"), path)          # no annotations of its own
    assert read_sequence(path).annotations["molecule_type"] == "DNA"


def test_write_records_keeps_a_molecule_type_the_record_already_carries(tmp_path):
    rec = record("ACGTACGTAA")
    rec.annotations["molecule_type"] = "RNA"
    write_records(rec, tmp_path / "x.gb")
    assert read_sequence(tmp_path / "x.gb").annotations["molecule_type"] == "RNA"


def test_write_records_takes_one_record_or_a_list(tmp_path):
    write_records(record("ACGT"), tmp_path / "one.fa")
    write_records([record("ACGT", "a"), record("TGCA", "b")], tmp_path / "two.fa")
    assert len(parse_sequence_files(tmp_path / "one.fa")) == 1
    assert len(parse_sequence_files(tmp_path / "two.fa")) == 2


def test_write_records_creates_the_folder(tmp_path):
    path = tmp_path / "Intermediates" / "deeper" / "x.fa"
    write_records(record("ACGT"), path)
    assert path.exists()


def test_write_records_round_trips_features_through_genbank(tmp_path):
    rec = record("ACGT" * 20, "annotated")
    rec.features.append(SeqFeature(FeatureLocation(4, 40), type="segment",
                                   qualifiers={"label": ["Segment_1"]}))
    write_records(rec, tmp_path / "x.gb")
    back = read_sequence(tmp_path / "x.gb")
    assert [(f.type, int(f.location.start), int(f.location.end)) for f in back.features] \
        == [("segment", 4, 40)]


def test_write_records_refuses_an_extension_it_cannot_read_back(tmp_path):
    with pytest.raises(ValueError, match="Cannot tell the format"):
        write_records(record("ACGT"), tmp_path / "x.embl")


# --------------------------------------------------------------------------- background files


def test_background_from_files_pools_fasta_and_genbank(tmp_path):
    a = fasta(tmp_path, "a.fa", "ACGTACGTAC")
    b = genbank(tmp_path, "b.gb", "TTTTGGGGCC")
    both = BackgroundKmers.from_files([a, b], kmer=4)
    only_a = BackgroundKmers.from_files(a, kmer=4)
    assert len(both.keys) > len(only_a.keys)
    # the same kmers as counting the two sequences by hand
    by_hand = BackgroundKmers.from_seqs(["ACGTACGTAC", "TTTTGGGGCC"], kmer=4)
    assert np.array_equal(both.keys, by_hand.keys)
    assert np.array_equal(both.counts, by_hand.counts)


def test_background_from_files_checks_the_kmer_before_reading(tmp_path):
    with pytest.raises(ValueError, match="kmer must be between"):
        BackgroundKmers.from_files(tmp_path / "missing.fa", kmer=99)


def test_background_from_files_refuses_a_file_with_no_record(tmp_path):
    (tmp_path / "empty.fa").write_text("")
    with pytest.raises(ValueError, match="No sequence record"):
        BackgroundKmers.from_files(tmp_path / "empty.fa", kmer=4)


# --------------------------------------------------------------------------- the package


def test_every_exported_name_resolves():
    lazy = {"LevelExplorer"}  # needs the gui extra, see test_the_explorer_is_imported_on_demand
    assert [n for n in choppy.__all__ if n not in lazy and not hasattr(choppy, n)] == []


def test_the_package_exports_what_a_cut_needs():
    assert choppy.Fragmentor is not None and choppy.Condition is not None
    for name in ("BGHomology", "SelfHomology", "BoundaryMotif", "LocalHomology"):
        assert name in choppy.__all__
    assert choppy.__version__


def test_dir_lists_the_exports():
    assert dir(choppy) == sorted(choppy.__all__)


def test_an_unknown_attribute_still_raises():
    with pytest.raises(AttributeError, match="no attribute 'nope'"):
        choppy.nope


def test_the_explorer_is_imported_on_demand():
    # it is not pulled in by `import choppy`, so the package works without the gui extra
    has_gui = all(importlib.util.find_spec(m) is not None
                  for m in ("anywidget", "ipywidgets", "plotly"))
    if has_gui:
        assert choppy.LevelExplorer.__name__ == "LevelExplorer"
    else:
        with pytest.raises(ImportError, match="gui"):
            choppy.LevelExplorer
