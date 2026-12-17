"""Reading and writing sequence files: the way in and out of choppy.

choppy itself works on a plain ACGT string and plain (start, end) coordinates, so nothing
in constraints.py or fragmentor.py needs a Biopython record. These helpers are the
boundary: files in, records out, and back again.

They replace parse_sequence_files of the 0.x homology_finder, with the FASTA extensions it
was missing (every notebook using it had to patch them back in) and a read_sequence for
the files that hold exactly one record, which 0.x spelled parse_sequence_files(path)[0].
"""

from pathlib import Path

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

GENBANK_SUFFIXES = (".gb", ".gbk", ".genbank")
FASTA_SUFFIXES = (".fa", ".fas", ".fna", ".ffn", ".faa", ".fasta")


def sequence_format(path: str | Path) -> str:
    """"genbank" or "fasta", from the file's extension.

    The format is taken from the extension and not sniffed from the contents: a file whose
    name says one thing and whose contents say another is a mistake worth reporting, not
    one worth working around.
    """
    suffix = Path(path).suffix.lower()
    if suffix in GENBANK_SUFFIXES:
        return "genbank"
    if suffix in FASTA_SUFFIXES:
        return "fasta"
    raise ValueError(
        f"Cannot tell the format of {path!r} from its extension {suffix or '(none)'}: "
        f"expected one of {', '.join(GENBANK_SUFFIXES + FASTA_SUFFIXES)}"
    )


def parse_sequence_files(paths: str | Path | list[str | Path]) -> list[SeqRecord]:
    """Every record of one or more GenBank or FASTA files, in the order the files are given.

    One path or a list of them; the formats may be mixed, which is the usual case for a
    background (a genome as FASTA beside the vector it will be cloned into as GenBank).
    """
    if isinstance(paths, (str, Path)):
        paths = [paths]
    records = []
    for path in paths:
        records.extend(SeqIO.parse(str(path), sequence_format(path)))
    return records


def read_sequence(path: str | Path) -> SeqRecord:
    """The one record of a file that holds exactly one.

    Raises if the file holds none or several, rather than silently taking the first, which
    is what indexing the list does and what the notebooks kept having to comment on.
    """
    records = parse_sequence_files(path)
    if len(records) != 1:
        raise ValueError(
            f"{path!r} holds {len(records)} records, expected exactly one; use "
            f"parse_sequence_files to read a file with several"
        )
    return records[0]


def write_records(records: SeqRecord | list[SeqRecord], path: str | Path,
                  molecule_type: str = "DNA") -> None:
    """Write one record or several to a GenBank or FASTA file, the format from the extension.

    GenBank needs a molecule type on every record and Biopython will not guess one, so it
    is filled in here where a record does not carry it; FASTA ignores it. The parent folder
    is created if it is not there, since these files are usually written in batches into a
    folder of their own.
    """
    if isinstance(records, SeqRecord):
        records = [records]
    fmt = sequence_format(path)
    if fmt == "genbank":
        for record in records:
            record.annotations.setdefault("molecule_type", molecule_type)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        SeqIO.write(records, handle, fmt)
