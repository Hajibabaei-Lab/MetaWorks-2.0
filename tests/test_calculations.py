"""Calculations that no end-to-end configuration covers (docs/TESTING.md).

Expected values are worked out by hand from the inputs.
"""

from __future__ import annotations

import csv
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
@pytest.mark.parametrize("method", ["orf", "hmm"])
@pytest.mark.parametrize("strand,kept", [
    ("plus", ["esv_plus_1"]),
    ("minus", ["esv_minus_1"]),
    ("both", ["esv_plus_1", "esv_minus_1"]),
])
def test_longest_orf_is_selected_on_each_strand(workdir, method, strand, kept):
    """Pseudogene filtering keeps each ESV's longest ORF on the plus, minus or both strands,
    under its full ID even when the ID contains '_' (#27)."""
    config = render_config(
        workdir, "coi", "esv",
        {"modules": {"pseudogene_filtering": True},
         "pseudogene_filtering": {"method": method, "strand": strand, "genetic_code": 5,
                                  "orf_start_codon": 2, "min_orf_length": 30,
                                  "ignore_nested_orfs": True}},
    )
    results = workdir / "results"
    results.mkdir()
    (results / "chimera.denoised.nonchimeras.taxon").write_text(
        f">esv_plus_1\n{ORF_STRAND}\n>esv_minus_1\n{reverse_complement(ORF_STRAND)}\n"
    )
    if method == "orf":
        targets, rules = ["results/longest.orfs.fasta"], ["get_orfs_nt", "get_longest_orfs"]
    else:
        targets = ["results/orfs.fasta.nt.filtered.hmm", "results/orfs.fasta.aa.filtered.hmm"]
        rules = ["get_orfs_nt_hmm", "get_orfs_aa_hmm", "consolidate_orfs"]
    result = run_snakemake(workdir, config, targets=targets, extra=["--allowed-rules", *rules])
    assert result.returncode == 0, (result.stdout + result.stderr)[-3000:]

    assert read_fasta(workdir / targets[0]) == {esv: LONGEST_ORF_NT for esv in kept}
    if method == "hmm":
        assert read_fasta(workdir / targets[1]) == {esv: LONGEST_ORF_AA for esv in kept}


# ESV.table as vsearch writes it, and taxonomy_seq.tsv (ID, sequence, lineage) for results.csv.
ABUNDANCE_TABLE = "#OTU ID\tS1\tS2\nZotu1\t1\t3\nZotu2\t2\t0\nZotu3\t3\t2\n"
TAXONOMY_SEQ = "".join(f"Zotu{i}\tACGT\tRoot\trootrank\t1.0\n" for i in (1, 2, 3))


@pytest.mark.dryrun
@pytest.mark.parametrize("min_abundance,expected", [
    # Default 3, as in MetaWorks v1: 1 and 2 reads are left out, 3 is kept; 0 never appears.
    (None, {("Zotu1", "S2", "3"), ("Zotu3", "S1", "3")}),
    (1, {("Zotu1", "S1", "1"), ("Zotu1", "S2", "3"), ("Zotu2", "S1", "2"),
         ("Zotu3", "S1", "3"), ("Zotu3", "S2", "2")}),
])
def test_results_keep_entries_with_min_abundance_reads(workdir, min_abundance, expected):
    """results.csv lists a sample x ESV entry only with at least output.min_abundance reads (#24)."""
    overrides = {} if min_abundance is None else {"output": {"min_abundance": min_abundance}}
    config = render_config(workdir, "coi", "esv", overrides)
    results = workdir / "results"
    results.mkdir()
    (results / "ESV.table.tmp").write_text(ABUNDANCE_TABLE)
    (results / "taxonomy_seq.tsv").write_text(TAXONOMY_SEQ)
    result = run_snakemake(
        workdir, config, targets=["results/results.csv"],
        extra=["--allowed-rules", "generate_results_basic"],
    )
    assert result.returncode == 0, (result.stdout + result.stderr)[-3000:]
    with (results / "results.csv").open() as handle:
        rows = [row for row in csv.reader(handle) if row][1:]
    assert {tuple(row[:3]) for row in rows} == expected
