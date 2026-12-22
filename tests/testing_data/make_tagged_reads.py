"""Make synthetic tagged (dual-indexed) reads for the CSV adapter-mode test.

CSV adapter mode (``trimming.adapter_source: csv``) is for individually indexed
samples: each specimen is amplified with primers that carry a short tag on their
5' end, the PCR products are pooled into one library, and the tags say which
specimen each read came from. The sample sheet (``SampleIndexSheet.csv``) lists
each specimen's tagged forward and reverse primers.

The bundled reads come from a bulk sample with no tags, so this script makes a
tagged pool from them: the first ``N_PAIRS`` read pairs are written twice, once
with specimen A's tags and once with specimen B's (the forward tag before R1, the
reverse tag before R2). Both specimens therefore have exactly the same reads, and
a correct run gives them identical columns in the ESV table.

The tests call ``write_tagged_pool``. To rewrite the sample sheet:

    python tests/testing_data/make_tagged_reads.py --sheet > tests/testing_data/SampleIndexSheet.csv
"""

from __future__ import annotations

import gzip
import sys
from itertools import islice
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE_SAMPLE = "COI-1-2-BR5-F230R_S14"
POOL = "Pool1"
N_PAIRS = 100

# 6-base tags; A and B differ at every position, so cutadapt can't confuse them.
TAGS = {
    "SpecimenA": ("ACTAGT", "TGCATC"),  # (forward, reverse)
    "SpecimenB": ("GATCGA", "CAGTAC"),
}

# The primer pairs in tests/adapters_anchored.fasta that this sample was amplified
# with; the reverse primers are the reverse complements of the adapters' 3' parts.
PRIMERS = {
    "BR5": ("CCNGAYATRGCNTTYCCNCG", "GTRATNGCNCCNGCNARNACNGG"),
    "F230R": ("GGTCAACAAATCATAAAGATATTGG", "CTTATRTTRTTTATNCGNGGRAANGC"),
}


def sample_sheet() -> str:
    rows = ["SampleID,Amplicon,Forward,Reverse"]
    for specimen, (tag_f, tag_r) in TAGS.items():
        for amplicon, (fwd, rev) in PRIMERS.items():
            rows.append(f"{specimen},{amplicon},{tag_f}{fwd},{tag_r}{rev}")
    return "\n".join(rows) + "\n"


def _records(path: Path, n: int):
    with gzip.open(path, "rt") as handle:
        lines = iter(handle)
        for _ in range(n):
            record = list(islice(lines, 4))
            if len(record) < 4:
                return
            yield record


def write_tagged_pool(out_dir: Path, n_pairs: int = N_PAIRS) -> None:
    """Write {POOL}_L001_R1_001.fastq.gz and _R2_ into out_dir (deterministic)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    for read, tag_index in (("1", 0), ("2", 1)):
        source = HERE / f"{SOURCE_SAMPLE}_L001_R{read}_001.fastq.gz"
        target = out_dir / f"{POOL}_L001_R{read}_001.fastq.gz"
        with target.open("wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as out:
            for specimen, tags in TAGS.items():
                tag = tags[tag_index]
                for header, seq, plus, qual in _records(source, n_pairs):
                    name = header.split(" ", 1)
                    name[0] = f"{name[0]}:{specimen}"
                    out.write(" ".join(name).encode())
                    out.write((tag + seq).encode())
                    out.write(plus.encode())
                    out.write(("I" * len(tag) + qual).encode())


if __name__ == "__main__":
    if sys.argv[1:] == ["--sheet"]:
        sys.stdout.write(sample_sheet())
    elif len(sys.argv) == 2:
        write_tagged_pool(Path(sys.argv[1]))
    else:
        sys.exit("usage: make_tagged_reads.py --sheet | make_tagged_reads.py OUT_DIR")
