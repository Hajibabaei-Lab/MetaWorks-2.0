#!/usr/bin/env python3
import argparse
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sample_names import sample_label  # noqa: E402


def _open_input(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


def _header_rest(header):
    """Sanitize the amplicon name that cutadapt prefixes as '{name};'.

    vsearch reads the sample column up to the first ';', so the amplicon name
    is part of it and must be sanitized like the sample name (#25). The rest of
    the header only has '-' replaced, as before.
    """
    prefix, sep, tail = header.partition(";")
    if not sep:
        return header.replace("-", "_")
    return sample_label(prefix) + sep + tail.replace("-", "_")


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=(
            "Prepare per-sample reads for pooled denoising: prepend the sample "
            "name to every FASTA header and write gzipped output to stdout."
        )
    )
    parser.add_argument("input", help="Input FASTA file (.fasta or .fasta.gz)")
    parser.add_argument(
        "--sample-name",
        required=True,
        help=(
            "Sample name prepended to each header as '{label}_{original}', where "
            "label is the name with characters other than letters, digits and '_' "
            "replaced by '_'."
        ),
    )
    args = parser.parse_args(argv)

    label = sample_label(args.sample_name)
    out = sys.stdout.buffer
    try:
        inf = _open_input(args.input)
    except OSError as e:
        sys.exit(f"Cannot open infile: {e}")
    with inf, gzip.GzipFile(fileobj=out, mode="wb", mtime=0) as gz:
        for line in inf:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                line = f">{label}_{_header_rest(line[1:])}"
            gz.write((line + "\n").encode())


if __name__ == "__main__":
    main()
