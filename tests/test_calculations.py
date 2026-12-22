"""Calculations that no end-to-end configuration covers (docs/TESTING.md).

Expected values are worked out by hand from the inputs.
"""

from __future__ import annotations

import shutil
from typing import Dict

import pytest

from conftest import render_config, run_snakemake
from workflow.scripts.map_global_esvs_to_results import main as map_global_esvs
from workflow.scripts.map_global_otus_to_results import main as map_global_otus
from workflow.scripts.select_hmm_orfs import iqr_bounds, passed_ids

# vsearch --uc: an H (hit) line maps Zotu1 to global sha1abc; an N (no hit) line for Zotu2.
UC = "H\t0\t100\t100.0\t+\t0\t0\t=\tZotu1\tsha1abc\nN\t0\t100\t*\t*\t*\t*\t*\tZotu2\t*\n"
# results.csv as the ESV and OTU workflows write it: the first column is GlobalESV in both.
RESULTS = "GlobalESV,SampleName,ESVsize,ESVseq\nZotu1,s1,100,ACGT\nZotu2,s1,30,GGCC\n"


@pytest.mark.parametrize("mapper,column", [
    (map_global_esvs, "GlobalESV"),
    pytest.param(map_global_otus, "GlobalOTU", marks=pytest.mark.xfail(strict=True, reason=(
        "#35: global OTU output keeps the trial IDs under 'GlobalESV' next to 'GlobalOTU'"
    ))),
])
def test_global_ids_are_added_to_results(tmp_path, capsys, mapper, column):
    """Each results.csv row gets the global ID its ESV/OTU hit, or NoGlobalMatch; the
    trial's own IDs are labelled TrialESV."""
    (tmp_path / "global.uc").write_text(UC)
    (tmp_path / "results.csv").write_text(RESULTS)
    mapper([str(tmp_path / "global.uc"), str(tmp_path / "results.csv")])
    assert capsys.readouterr().out.splitlines() == [
        f"TrialESV,SampleName,ESVsize,ESVseq,{column}",
        "Zotu1,s1,100,ACGT,sha1abc",
        "Zotu2,s1,30,GGCC,NoGlobalMatch",
    ]


def test_hmm_outlier_test_is_two_sided():
    """HMM pseudogene filtering drops scores outside Q1 - 1.5 IQR .. Q3 + 1.5 IQR, on
    both sides, as v1.13 filter_rdp.plx does (#28)."""
    scores = {f"Zotu{i}": s for i, s in enumerate([100, 101, 102, 103, 104, 105, 106, 107], 1)}
    scores["Zotu9"] = 10.0  # far below: pseudogene-like
    scores["Zotu10"] = 300.0  # far above: dropped too
    assert passed_ids(scores) == {f"Zotu{i}" for i in range(1, 9)}


def test_hmm_scores_on_the_bounds_are_kept():
    # Q1 = 0, Q3 = 4 (numpy linear interpolation), IQR = 4: bounds are exactly -6 and 10.
    scores = {"a": -6.0, "b": 0.0, "c": 0.0, "d": 4.0, "e": 4.0, "f": 10.0}
    assert iqr_bounds(list(scores.values())) == (-6.0, 10.0)
    assert passed_ids(scores) == set(scores)


# ORF selection test input. In frame 0 the 12-nt unit reads CTA GTT AGC TAT (no stop in
# genetic code 5); every other frame, on both strands, has a stop at least every 27 nt, so
# no ORF reaches min_orf_length (30) there. The only ORFs are the stop-to-stop segments built
# in: 99 nt (unit x 8 + TAA), then 183 nt (unit x 15 + TAA), then 24 nt (too short).
# ORFfinder 0.4.3 reports exactly these two ORFs, on the strand that carries them.
ORF_UNIT = "CTAGTTAGCTAT"
ORF_STRAND = ORF_UNIT * 8 + "TAA" + ORF_UNIT * 15 + "TAA" + ORF_UNIT * 2
LONGEST_ORF_NT = ORF_UNIT * 15 + "TAA"
# ORFfinder writes the first codon of an ORF as M and drops the stop: M + (VSYL)... in code 5.
LONGEST_ORF_AA = "M" + ("LVSY" * 15)[1:]


def reverse_complement(seq: str) -> str:
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


def read_fasta(path) -> Dict[str, str]:
    records: Dict[str, str] = {}
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
            records[name] = ""
        else:
            records[name] += line.strip()
    return records


@pytest.mark.dryrun
@pytest.mark.skipif(shutil.which("ORFfinder") is None, reason="ORFfinder is not installed")
def test_each_esv_keeps_its_longest_orf(workdir):
    """With strand: both, HMM pseudogene filtering keeps each ESV's longest ORF, on
    either strand, under its full ID even when the ID contains '_' (#27).

    The bundled test data can't show this bug in the final outputs (the affected ESVs
    are all removed by the HMM filter), so it is checked here on built sequences.
    """
    config = render_config(
        workdir, "coi", "esv",
        {"modules": {"pseudogene_filtering": True},
         "pseudogene_filtering": {"method": "hmm", "strand": "both", "genetic_code": 5,
                                  "orf_start_codon": 2, "min_orf_length": 30,
                                  "ignore_nested_orfs": True}},
    )
    results = workdir / "results"
    results.mkdir()
    (results / "chimera.denoised.nonchimeras.taxon").write_text(
        f">esv_plus_1\n{ORF_STRAND}\n>esv_minus_1\n{reverse_complement(ORF_STRAND)}\n"
    )
    targets = ["results/orfs.fasta.nt.filtered.hmm", "results/orfs.fasta.aa.filtered.hmm"]
    result = run_snakemake(
        workdir, config, targets=targets,
        extra=["--allowed-rules", "get_orfs_nt_hmm", "get_orfs_aa_hmm", "consolidate_orfs"],
    )
    assert result.returncode == 0, (result.stdout + result.stderr)[-3000:]

    # Each ESV holds the 183-nt ORF, on the plus strand for one and the minus strand for the other.
    assert read_fasta(workdir / targets[0]) == {"esv_plus_1": LONGEST_ORF_NT, "esv_minus_1": LONGEST_ORF_NT}
    assert read_fasta(workdir / targets[1]) == {"esv_plus_1": LONGEST_ORF_AA, "esv_minus_1": LONGEST_ORF_AA}
