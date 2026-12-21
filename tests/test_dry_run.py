"""Snakemake dry runs: each kind of run can be planned, with the right rules.

A dry run only shows that Snakemake can plan a run, not that it works; whether
results are reproducible and correct is tested in test_e2e.py. One case per
workflow, input mode, classifier/pseudogene path and preset with its own rules
(docs/TESTING.md). Configs are rendered as the runner does (defaults -> preset
-> overrides).
"""

from __future__ import annotations

import re
from typing import Dict, Iterable

import pytest

from conftest import render_config, run_snakemake

pytestmark = pytest.mark.dryrun

_JOB_STATS_ROW = re.compile(r"^(?P<rule>[A-Za-z_]\w*)\s+(?P<count>\d+)\s*$")


def scheduled_rules(output: str) -> Dict[str, int]:
    """Parse the 'Job stats' table printed by a dry run."""
    rules: Dict[str, int] = {}
    in_table = False
    for line in output.splitlines():
        if line.startswith("Job stats:"):
            in_table = True
            continue
        if not in_table:
            continue
        if line.strip().startswith("total"):
            break
        match = _JOB_STATS_ROW.match(line.strip())
        if match:
            rules[match.group("rule")] = int(match.group("count"))
    return rules


def assert_plans(workdir, config, expect: Iterable[str] = (), forbid: Iterable[str] = ()) -> None:
    result = run_snakemake(workdir, config, extra=["--dry-run"])
    output = result.stdout + result.stderr
    assert result.returncode == 0, f"snakemake --dry-run failed:\n{output[-4000:]}"
    rules = scheduled_rules(output)
    assert rules, f"no 'Job stats' table in dry-run output:\n{output[-4000:]}"
    missing = [rule for rule in expect if rule not in rules]
    assert not missing, f"rules not scheduled: {missing}; scheduled: {sorted(rules)}"
    unexpected = [rule for rule in forbid if rule in rules]
    assert not unexpected, f"rules scheduled that should not be: {unexpected}"


# id -> (preset, workflow, overrides, expected rules, forbidden rules)
CASES: Dict[str, tuple] = {
    # Input modes (COI, pooled, no pseudogene filtering)
    "paired-file": ("coi", "esv", {"trimming": {"adapter_source": "file"}}, ["trim_linked_adapters"], ["otu_clustering"]),
    "paired-csv": ("coi", "esv", {"trimming": {"adapter_source": "csv"}}, ["trim_per_sample_adapters"], []),
    "single-F": ("coi", "esv", {"trimming": {"read_mode": "single", "process_as": "F", "primer": "ACGTACGTAC"}},
                 ["trim_single_primer"], ["pair_reads"]),
    "single-R": ("coi", "esv", {"trimming": {"read_mode": "single", "process_as": "R", "primer": "ACGTACGTAC"}},
                 ["reverse_complement", "trim_single_primer"], ["pair_reads"]),
    # Workflows: OTU runs cluster (#9); unpooled OTU runs build their own read set (#11)
    "otu-pooled": ("coi", "otu", {}, ["otu_clustering", "create_OTU_table"], []),
    "otu-unpooled": ("coi", "otu", {"denoising": {"pool_samples": False}},
                     ["otu_clustering", "create_OTU_table", "concatenate_reads_for_otu_table"], []),
    # Classifier and pseudogene paths not run end to end
    "rdp-orf": ("coi", "esv", {"modules": {"pseudogene_filtering": True}, "pseudogene_filtering": {"method": "orf"}},
                ["get_longest_orfs"], []),
    "sintax-hmm": ("coi", "esv", {"modules": {"classification_engine": "sintax", "pseudogene_filtering": True},
                                  "classification": {"engine": "sintax"}, "pseudogene_filtering": {"method": "hmm"}},
                   ["hmmscan"], []),
    # Presets with their own rules
    "its": ("its", "esv", {}, ["itsx_extract", "filter_itsx_taxonomy", "filter_itsx_esv_table"],
            ["copy_unfiltered_taxonomy", "copy_unfiltered_esv_table"]),  # #10
    "16s-builtin-classifier": ("16s", "esv", {}, ["taxonomic_assignment"], []),
    "rbcl-pseudogene": ("rbcl", "esv", {"modules": {"pseudogene_filtering": True},
                                        "pseudogene_filtering": {"taxon1": "-e Bacillariophyta"}},
                        ["subset_taxonomy_by_taxon1", "get_longest_orfs"], []),  # #12
}


@pytest.mark.parametrize("case", list(CASES))
def test_run_can_be_planned(workdir, case):
    preset, workflow, overrides, expect, forbid = CASES[case]
    config = render_config(workdir, preset, workflow, overrides)
    assert_plans(workdir, config, expect=expect, forbid=forbid)
