"""Inputs and settings that can't give correct results must stop the run with a
clear message. One test per guard (docs/TESTING.md, rule 5)."""

from __future__ import annotations

import subprocess
import sys

import pytest

from conftest import REPO_ROOT, render_config, run_snakemake, write_fastq_gz
from lib.config.config_manager import ConfigManager
from lib.config.loader import ConfigError

# preset -> reason. Remove the entry in the pull request that fixes the bug.
KNOWN_INVALID_PRESETS = {
    "coi_vertebrate": "#34: taxon2: null is rejected by the config schema, so load_config() fails",
}
PRESETS = [
    pytest.param(p, marks=[pytest.mark.xfail(reason=KNOWN_INVALID_PRESETS[p], strict=True)])
    if p in KNOWN_INVALID_PRESETS else p
    for p in sorted(p.stem for p in (REPO_ROOT / "config" / "presets").glob("*.yaml"))
]


@pytest.mark.parametrize("profile", PRESETS)
def test_every_preset_is_valid(profile):
    """A preset that renders an invalid config gives no results, or wrong ones (#12)."""
    resolved = ConfigManager.load_from_dict(profile=profile, workflow="esv", repo_root=str(REPO_ROOT))
    assert resolved.validate() == []


def test_otu_workflow_with_conflicting_clustering_is_rejected():
    """An OTU run with clustering switched off would give ESV results (#9)."""
    with pytest.raises(ConfigError, match="modules.clustering .* in the overrides"):
        ConfigManager.load_from_dict(
            profile="coi", workflow="otu",
            user_overrides={"modules": {"clustering": False}}, repo_root=str(REPO_ROOT),
        )


def test_itsx_with_otu_is_rejected_by_config():
    """ITSx extraction with OTU clustering gives empty results (#17)."""
    with pytest.raises(ConfigError, match="#17"):
        ConfigManager.load_from_dict(profile="its", workflow="otu", repo_root=str(REPO_ROOT))


@pytest.mark.dryrun
def test_itsx_with_otu_is_rejected_by_snakefile(workdir):
    """Direct Snakemake runs bypass ConfigManager, so the Snakefile checks it too (#17)."""
    config = render_config(workdir, "its", "esv")
    config["modules"]["clustering"] = True
    result = run_snakemake(workdir, config, extra=["--dry-run"])
    assert result.returncode != 0, "Snakefile accepted ITSx with OTU clustering"
    assert "#17" in result.stdout + result.stderr


def test_pseudogene_filtering_needs_protein_coding_marker():
    """ORF/HMM pseudogene filtering on an rRNA marker removes everything (#12)."""
    with pytest.raises(ConfigError, match="protein-coding marker"):
        ConfigManager.load_from_dict(
            profile="16s", workflow="esv",
            user_overrides={"modules": {"pseudogene_filtering": True}}, repo_root=str(REPO_ROOT),
        )


@pytest.mark.dryrun
def test_sample_names_that_would_merge_are_rejected(workdir):
    """Site1.A and Site1_A get the same label and would be summed into one column (#25)."""
    for sample in ("Site1.A", "Site1_A"):
        for read in (1, 2):
            write_fastq_gz(workdir / "fastq" / f"{sample}_L001_R{read}_001.fastq.gz")
    result = run_snakemake(workdir, render_config(workdir, "coi", "esv"), extra=["--dry-run"])
    output = result.stdout + result.stderr
    assert result.returncode != 0, "Snakefile accepted sample names that collide"
    assert "#25" in output and "'Site1.A', 'Site1_A'" in output, output[-2000:]


@pytest.mark.dryrun
def test_empty_taxon_subset_fails(workdir):
    """When taxon1 matches no classified sequence, the run stops instead of giving empty results (#12)."""
    config = render_config(
        workdir, "coi", "esv",
        {"modules": {"pseudogene_filtering": True},
         "pseudogene_filtering": {"method": "orf", "grep_type": 1, "taxon1": "-e Arthropoda"}},
    )
    results = workdir / "results"
    results.mkdir()
    (results / "rdp.out.tmp").write_text(
        "Zotu1\t\tRoot\trootrank\t1.0\tPlantae\tkingdom\t1.0\n"
        "Zotu2\t\tRoot\trootrank\t1.0\tFungi\tkingdom\t1.0\n"
    )
    result = run_snakemake(
        workdir, config, targets=["results/taxon.zotus"],
        extra=["--allowed-rules", "subset_taxonomy_by_taxon1"],
    )
    output = result.stdout + result.stderr
    assert result.returncode != 0, f"empty taxon subset did not fail:\n{output[-3000:]}"
    assert "pseudogene taxon filter matched no classified sequences" in output, output[-3000:]
    assert not (results / "taxon.zotus").exists()


def test_no_hmm_hits_fails(tmp_path):
    """With no HMM hits there is nothing to filter on; the run stops instead of crashing (#28)."""
    hmm = tmp_path / "hmm.txt"
    hmm.write_text("# no hits\n")
    orfs = tmp_path / "orfs.fasta"
    orfs.write_text(">Zotu1\nACGT\n")
    result = subprocess.run(
        [sys.executable, "workflow/scripts/select_hmm_orfs.py", str(hmm), str(orfs)],
        capture_output=True, text=True, cwd=REPO_ROOT,
    )
    assert result.returncode != 0
    assert "no HMM hits" in result.stderr


@pytest.mark.dryrun
def test_hmmscan_without_orfs_fails(workdir):
    """When no sequence has an ORF, hmmscan stops with a clear message (#28)."""
    config = render_config(
        workdir, "coi", "esv",
        {"modules": {"pseudogene_filtering": True}, "pseudogene_filtering": {"method": "hmm"}},
    )
    results = workdir / "results"
    results.mkdir()
    (results / "orfs.fasta.aa.filtered.hmm").write_text("")
    result = run_snakemake(
        workdir, config, targets=["results/hmm.txt"], extra=["--allowed-rules", "hmmscan"],
    )
    output = result.stdout + result.stderr
    assert result.returncode != 0, f"hmmscan on no ORFs did not fail:\n{output[-3000:]}"
    assert "no ORFs were found" in output, output[-3000:]
    assert not (results / "hmm.txt").exists()


@pytest.mark.dryrun
def test_invalid_sintax_seed_is_rejected(workdir):
    """A seed that isn't a whole number >= 0 stops the run (#22)."""
    config = render_config(
        workdir, "coi", "esv",
        {"modules": {"classification_engine": "sintax"},
         "classification": {"engine": "sintax", "sintax": {"randseed": -1}}},
    )
    result = run_snakemake(workdir, config, extra=["--dry-run"])
    assert result.returncode != 0, "randseed -1 was accepted"
    assert "classification.sintax.randseed must be a whole number >= 0" in result.stdout + result.stderr


@pytest.mark.dryrun
def test_invalid_min_abundance_is_rejected(workdir):
    """A results.csv read threshold below 1 stops the run (#24)."""
    config = render_config(workdir, "coi", "esv")
    config["output"]["min_abundance"] = 0  # set after rendering: the config schema rejects it too
    result = run_snakemake(workdir, config, extra=["--dry-run"])
    assert result.returncode != 0, "min_abundance 0 was accepted"
    assert "output.min_abundance must be a whole number >= 1" in result.stdout + result.stderr


def test_unusable_adapter_csv_fails(tmp_path):
    """An adapter CSV without a needed column stops the run instead of trimming with no adapters (#26)."""
    csv_file = tmp_path / "adapters.csv"
    csv_file.write_text("SampleID,Forward,Reverse\nS1,ACGT,ACGT\n")
    out = tmp_path / "adapters.fasta"
    result = subprocess.run(
        [sys.executable, "workflow/scripts/formatAdapters_anchored.py", str(csv_file), "-o", str(out)],
        capture_output=True, text=True, cwd=REPO_ROOT,
    )
    assert result.returncode != 0
    assert "missing column(s) Amplicon" in result.stderr
    assert not out.exists()

