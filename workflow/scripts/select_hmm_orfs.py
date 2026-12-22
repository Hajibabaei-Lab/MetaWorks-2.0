#!/usr/bin/env python3
"""Keep the ORFs whose HMM score passes the IQR outlier test (#28).

Reads ``hmmscan --tblout`` output and the nucleotide ORF FASTA, and writes the
FASTA records of the ESVs whose full-sequence bit score lies within
``[Q1 - 1.5 * IQR, Q3 + 1.5 * IQR]`` of all scores. ESVs without an HMM hit
are dropped. The test is two-sided, as in MetaWorks v1.13 (``filter_rdp.plx``),
so unusually high scores are removed as well as low ones.

``results.csv``, ``taxonomy.csv`` and ``ESV.table`` are all built from this one
file, so they contain the same ESVs.
"""

import argparse
import sys
from typing import Dict, Iterator, Set, Tuple

import numpy as np


def read_hmm_scores(path: str) -> Dict[str, float]:
    """Map query name (column 3) to full-sequence score (column 6) of a tblout file."""
    scores: Dict[str, float] = {}
    with open(path, "r") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 6:
                continue
            try:
                scores[parts[2]] = float(parts[5])
            except ValueError:
                continue
    return scores


def iqr_bounds(scores) -> Tuple[float, float]:
    p25 = np.percentile(scores, 25)
    p75 = np.percentile(scores, 75)
    iqr = p75 - p25
    return p25 - 1.5 * iqr, p75 + 1.5 * iqr


def passed_ids(scores: Dict[str, float]) -> Set[str]:
    """IDs whose score lies inside the IQR bounds (bounds included)."""
    if not scores:
        return set()
    low, high = iqr_bounds(list(scores.values()))
    return {id_val for id_val, score in scores.items() if low <= score <= high}


def fasta_records(path: str) -> Iterator[Tuple[str, str, list]]:
    """Yield (id, header line, sequence lines) for each record."""
    header = None
    seq_lines: list = []
    with open(path, "r") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    yield header[1:].split()[0] if header[1:].strip() else "", header, seq_lines
                header, seq_lines = line, []
            elif header is not None:
                seq_lines.append(line)
    if header is not None:
        yield header[1:].split()[0] if header[1:].strip() else "", header, seq_lines


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Write the ORFs whose HMM score passes the IQR outlier test."
    )
    parser.add_argument("hmm_file", help="hmmscan --tblout output")
    parser.add_argument("orfs_file", help="Nucleotide ORF FASTA (one ORF per ESV)")
    args = parser.parse_args(argv)

    scores = read_hmm_scores(args.hmm_file)
    if not scores:
        sys.exit(
            f"ERROR: {args.hmm_file} has no HMM hits, so no ESV passes pseudogene "
            "filtering. Check pseudogene_filtering.hmm_profile, genetic_code and "
            "strand for this marker."
        )

    keep = passed_ids(scores)
    low, high = iqr_bounds(list(scores.values()))
    written = 0
    out = sys.stdout
    for id_val, header, seq_lines in fasta_records(args.orfs_file):
        if id_val in keep:
            out.write(header + "\n")
            for seq_line in seq_lines:
                out.write(seq_line + "\n")
            written += 1

    print(
        f"HMM scores: {len(scores)} ESVs, bounds [{low:.2f}, {high:.2f}]; "
        f"{len(keep)} within bounds; {written} ORFs written.",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
