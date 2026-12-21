#!/usr/bin/env python3
"""Sample labels written into read headers (#25).

``vsearch --otutabout`` takes the sample name from the start of each read
label, up to the first character that isn't a letter, digit or underscore.
A sample name containing any other character (``.``, ``+``, a space, ...) is
therefore cut short, and samples that differ only after that point are summed
into one column with no warning.

MetaWorks writes a sanitized label instead of the raw sample name, and stops
before running when two samples would get the same label.
"""

import csv
import re
from typing import Dict, Iterable, List

_UNSAFE = re.compile(r"[^A-Za-z0-9_]")


def sample_label(name: str) -> str:
    """Return ``name`` with every character vsearch would stop at replaced by ``_``."""
    return _UNSAFE.sub("_", str(name))


def label_collisions(names: Iterable[str]) -> Dict[str, List[str]]:
    """Map each label shared by more than one sample to the original names."""
    groups: Dict[str, List[str]] = {}
    for name in names:
        groups.setdefault(sample_label(name), []).append(str(name))
    return {label: originals for label, originals in groups.items() if len(originals) > 1}


def check_sample_labels(names: Iterable[str]) -> None:
    """Raise ValueError if two samples would end up in the same table column."""
    collisions = label_collisions(names)
    if not collisions:
        return
    details = "\n".join(
        f"  {label}: {', '.join(repr(o) for o in originals)}"
        for label, originals in sorted(collisions.items())
    )
    raise ValueError(
        "These samples would be merged into one column of the ESV/OTU table:\n"
        f"{details}\n"
        "Sample names are written into read labels with every character other "
        "than letters, digits and '_' replaced by '_', because vsearch cuts "
        "sample names at the first such character (#25). Rename the samples "
        "(the FASTQ files, or the 'sample' column of samples.csv) so that they "
        "stay distinct, and make sure no sample is listed twice."
    )


def write_sample_name_map(path: str, names: Iterable[str]) -> None:
    """Write a TSV mapping each original sample name to its label."""
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "label"])
        for name in names:
            writer.writerow([name, sample_label(name)])
