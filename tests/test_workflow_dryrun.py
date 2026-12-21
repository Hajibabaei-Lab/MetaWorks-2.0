"""Snakemake dry-run matrix (issue #8).

Renders configs the same way the API does (defaults -> preset -> overrides) and
runs ``snakemake --dry-run`` for presets, workflows, input modes and module
combinations. Each case checks that the DAG builds and that the expected rules
are scheduled.

Known failures are marked ``xfail(strict=True)`` with the bug they track, so a
fix makes the test XPASS and fails until the marker is removed.
"""

from __future__ import annotations

import gzip
import importlib.util
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, Iterable, Optional

import pytest
import yaml

from lib.config.config_manager import ConfigManager
from lib.config.loader import ConfigError, merge_configs

REPO_ROOT = Path(__file__).resolve().parent.parent
PRESETS = sorted(p.stem for p in (REPO_ROOT / "config" / "presets").glob("*.yaml"))
ITSX_PRESETS = {
    p.stem
    for p in (REPO_ROOT / "config" / "presets").glob("*.yaml")
    if (yaml.safe_load(p.read_text()) or {}).get("modules", {}).get("itsx_extraction")
}
SAMPLES = ("SampleA", "SampleB")

pytestmark = [
    pytest.mark.dryrun,
    pytest.mark.skipif(
        importlib.util.find_spec("snakemake") is None,
        reason="snakemake is not installed",
    ),
]


# ---------------------------------------------------------------------------
# Known failures (remove the entry when the bug is fixed)
# ---------------------------------------------------------------------------

# Add an entry (case id -> "reason - #issue") when a known bug breaks a case.
KNOWN_FAILURES: Dict[str, str] = {}


def _case(case_id: str, *values: Any):
    reason = KNOWN_FAILURES.get(case_id)
    marks = [pytest.mark.xfail(reason=reason, strict=True)] if reason else []
    return pytest.param(*values, id=case_id, marks=marks)


# ---------------------------------------------------------------------------
# Fixtures and helpers
# ---------------------------------------------------------------------------


def _write_fastq_gz(path: Path) -> None:
    with gzip.open(path, "wt") as handle:
        handle.write("@read1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n")


@pytest.fixture
def workdir(tmp_path: Path) -> Path:
    """A run directory laid out like the API's staged run dir."""
    fastq_dir = tmp_path / "fastq"
    fastq_dir.mkdir()
    for sample in SAMPLES:
        for read in (1, 2):
            _write_fastq_gz(fastq_dir / f"{sample}_L001_R{read}_001.fastq.gz")

    (tmp_path / "adapters.fasta").write_text(
        (REPO_ROOT / "tests" / "adapters_anchored.fasta").read_text()
    )
    (tmp_path / "adapters.csv").write_text(
        "SampleID,Amplicon,Forward,Reverse\n"
        + "".join(f"{s},COI,ACGTACGTAC,TTGGCCAATT\n" for s in SAMPLES)
    )
    (tmp_path / "classifier.properties").write_text("dummy\n")
    (tmp_path / "sintax_db.fasta").write_text(">ref1;tax=k:Animalia\nACGT\n")

    # The API runs Snakemake with --directory <run_dir> and stages these paths.
    for name in ("config", "workflow"):
        (tmp_path / name).symlink_to(REPO_ROOT / name, target_is_directory=True)
    return tmp_path


def render_config(
    workdir: Path,
    profile: str,
    workflow: str,
    overrides: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Render a config like ConfigRenderer, with paths pointed at the workdir."""
    base_overrides: Dict[str, Any] = {
        "pipeline": {"output_dir": "results"},
        "input": {"sample_source": "folder", "fastq_dir": str(workdir / "fastq")},
        "trimming": {
            "adapters": str(workdir / "adapters.fasta"),
            "adapter_csv": str(workdir / "adapters.csv"),
        },
        "classification": {"sintax": {"db_fasta": str(workdir / "sintax_db.fasta")}},
    }
    merged_overrides = merge_configs(base_overrides, overrides or {})
    resolved = ConfigManager.load_from_dict(
        profile=profile,
        workflow=workflow,
        user_overrides=merged_overrides,
        repo_root=str(REPO_ROOT),
    )
    config = resolved.export_for_workflow()

    # Presets that need a custom RDP classifier leave classifier_path empty or
    # point at runtime/classifiers/; give them a file that exists.
    rdp = config.setdefault("classification", {}).setdefault("rdp", {})
    if rdp.get("use_custom_classifier", True):
        rdp["classifier_path"] = str(workdir / "classifier.properties")
    return config


def dry_run(workdir: Path, config: Dict[str, Any]) -> subprocess.CompletedProcess:
    config_path = workdir / "run_config.yaml"
    config_path.write_text(yaml.safe_dump(config, sort_keys=False))
    command = [
        sys.executable,
        "-m",
        "snakemake",
        "--snakefile",
        str(REPO_ROOT / "workflow" / "Snakefile"),
        "--configfile",
        str(config_path),
        "--directory",
        str(workdir),
        "--cores",
        "1",
        "--dry-run",
    ]
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(REPO_ROOT), env.get("PYTHONPATH")]))
    return subprocess.run(command, capture_output=True, text=True, env=env, timeout=300)


_JOB_STATS_ROW = re.compile(r"^(?P<rule>[A-Za-z_][\w]*)\s+(?P<count>\d+)\s*$")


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
        match = _JOB_STATS_ROW.match(line.strip())
        if match and match.group("rule") != "total":
            rules[match.group("rule")] = int(match.group("count"))
        elif line.strip().startswith("total"):
            break
    return rules


def assert_dry_run_ok(
    result: subprocess.CompletedProcess,
    expect_rules: Iterable[str] = (),
    forbid_rules: Iterable[str] = (),
) -> Dict[str, int]:
    output = result.stdout + result.stderr
    assert result.returncode == 0, f"snakemake --dry-run failed:\n{output[-4000:]}"
    rules = scheduled_rules(output)
    assert rules, f"no 'Job stats' table found in dry-run output:\n{output[-4000:]}"
    missing = [rule for rule in expect_rules if rule not in rules]
    assert not missing, f"expected rules not scheduled: {missing}; scheduled: {sorted(rules)}"
    unexpected = [rule for rule in forbid_rules if rule in rules]
    assert not unexpected, f"rules scheduled that should not be: {unexpected}"
    return rules


# ---------------------------------------------------------------------------
# 1. Every preset x ESV/OTU, with the preset's own module settings
# ---------------------------------------------------------------------------

PRESET_CASES = [
    _case(f"{preset}-{workflow}", preset, workflow)
    for preset in PRESETS
    for workflow in ("esv", "otu")
]


@pytest.mark.parametrize("profile,workflow", PRESET_CASES)
def test_preset_workflow_builds(workdir, profile, workflow):
    if workflow == "otu" and profile in ITSX_PRESETS:
        # ITSx + OTU clustering would produce empty results, so it is rejected (#17).
        with pytest.raises(ConfigError, match="#17"):
            render_config(workdir, profile, workflow)
        return
    config = render_config(workdir, profile, workflow)
    expect = ["otu_clustering"] if workflow == "otu" else []
    forbid = [] if workflow == "otu" else ["otu_clustering"]
    if config.get("modules", {}).get("itsx_extraction"):
        # ITSx runs must produce the ITSx-filtered tables, not the unfiltered copies (#10).
        expect += ["itsx_extract", "filter_itsx_taxonomy", "filter_itsx_esv_table"]
        forbid += ["copy_unfiltered_taxonomy", "copy_unfiltered_esv_table"]
    assert_dry_run_ok(dry_run(workdir, config), expect_rules=expect, forbid_rules=forbid)


# ---------------------------------------------------------------------------
# 2. Input modes x pooling x clustering (COI, no pseudogene filtering)
# ---------------------------------------------------------------------------

INPUT_MODES: Dict[str, Dict[str, Any]] = {
    "paired-file": {"trimming": {"read_mode": "paired", "adapter_source": "file"}},
    "paired-csv": {"trimming": {"read_mode": "paired", "adapter_source": "csv"}},
    "single-F": {"trimming": {"read_mode": "single", "process_as": "F", "primer": "ACGTACGTAC"}},
    "single-R": {"trimming": {"read_mode": "single", "process_as": "R", "primer": "ACGTACGTAC"}},
}

INPUT_CASES = [
    _case(f"{mode}-{'pooled' if pooled else 'unpooled'}-{'otu' if clustering else 'esv'}",
          mode, pooled, clustering)
    for mode in INPUT_MODES
    for pooled in (True, False)
    for clustering in (False, True)
]


@pytest.mark.parametrize("mode,pooled,clustering", INPUT_CASES)
def test_input_modes_build(workdir, mode, pooled, clustering):
    overrides = merge_configs(
        INPUT_MODES[mode],
        {
            "modules": {"clustering": clustering, "pseudogene_filtering": False},
            "denoising": {"pool_samples": pooled},
        },
    )
    config = render_config(workdir, "coi", "otu" if clustering else "esv", overrides)
    expect = ["otu_clustering", "create_OTU_table"] if clustering else []
    if clustering and not pooled:
        # Per-sample denoising doesn't pool reads, so the OTU table needs its own concatenation (#11).
        expect.append("concatenate_reads_for_otu_table")
    assert_dry_run_ok(dry_run(workdir, config), expect_rules=expect)


# ---------------------------------------------------------------------------
# 3. Classification engine x pseudogene method (COI)
# ---------------------------------------------------------------------------

ENGINE_PSEUDOGENE_CASES = [
    _case(f"{engine}-{method or 'no-pseudogene'}", engine, method)
    for engine in ("rdp", "sintax")
    for method in (None, "orf", "hmm")
]


@pytest.mark.parametrize("engine,method", ENGINE_PSEUDOGENE_CASES)
def test_engine_and_pseudogene_build(workdir, engine, method):
    overrides: Dict[str, Any] = {
        "modules": {
            "classification_engine": engine,
            "pseudogene_filtering": method is not None,
        },
        "classification": {"engine": engine},
    }
    if method:
        overrides["pseudogene_filtering"] = {"method": method}
    config = render_config(workdir, "coi", "esv", overrides)
    expect = ["hmmscan"] if method == "hmm" else []
    assert_dry_run_ok(dry_run(workdir, config), expect_rules=expect)


def test_snakefile_rejects_itsx_with_clustering(workdir):
    """Direct Snakemake runs bypass ConfigManager, so the Snakefile must reject it too (#17)."""
    config = render_config(workdir, "its", "esv")
    config["modules"]["clustering"] = True
    result = dry_run(workdir, config)
    output = result.stdout + result.stderr
    assert result.returncode != 0, "Snakefile accepted ITSx with OTU clustering"
    assert "#17" in output, output[-2000:]


@pytest.mark.parametrize("workflow", ["esv", "otu"])
def test_sample_name_map_written_with_tables(workdir, workflow):
    config = render_config(workdir, "coi", workflow)
    assert_dry_run_ok(dry_run(workdir, config), expect_rules=["write_sample_name_map"])


def test_sample_names_that_would_merge_are_rejected(workdir):
    """Site1.A and Site1_A get the same read label and would share a table column (#25)."""
    for sample in ("Site1.A", "Site1_A"):
        for read in (1, 2):
            _write_fastq_gz(workdir / "fastq" / f"{sample}_L001_R{read}_001.fastq.gz")
    result = dry_run(workdir, render_config(workdir, "coi", "esv"))
    output = result.stdout + result.stderr
    assert result.returncode != 0, "Snakefile accepted sample names that collide"
    assert "#25" in output and "'Site1.A', 'Site1_A'" in output, output[-2000:]


@pytest.mark.parametrize("profile", ["rbcl", "rbcl_diatom", "rbcl_landplant"])
def test_rbcl_presets_build_with_pseudogene_filtering_enabled(workdir, profile):
    config = render_config(
        workdir, profile, "esv",
        {"modules": {"pseudogene_filtering": True},
         "pseudogene_filtering": {"taxon1": "-e Bacillariophyta"}},
    )
    assert_dry_run_ok(
        dry_run(workdir, config),
        expect_rules=["subset_taxonomy_by_taxon1", "get_orfs_nt", "get_longest_orfs"],
    )


def _run_taxon_subset(workdir, rdp_rows):
    """Run only the taxon-subset rule on a hand-written rdp.out.tmp (taxon1 = -e Arthropoda)."""
    config = render_config(
        workdir, "coi", "esv",
        {"modules": {"pseudogene_filtering": True},
         "pseudogene_filtering": {"method": "orf", "grep_type": 1, "taxon1": "-e Arthropoda"}},
    )
    results = workdir / "results"
    results.mkdir()
    (results / "rdp.out.tmp").write_text("".join(rdp_rows))
    config_path = workdir / "run_config.yaml"
    config_path.write_text(yaml.safe_dump(config, sort_keys=False))
    # The target goes first: --allowed-rules takes several values and would swallow it.
    command = [
        sys.executable, "-m", "snakemake", "results/taxon.zotus",
        "--snakefile", str(REPO_ROOT / "workflow" / "Snakefile"),
        "--configfile", str(config_path),
        "--directory", str(workdir),
        "--cores", "1",
        "--allowed-rules", "subset_taxonomy_by_taxon1",
    ]
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(REPO_ROOT), env.get("PYTHONPATH")]))
    result = subprocess.run(command, capture_output=True, text=True, env=env, timeout=300)
    return result, results


def test_empty_taxon_subset_fails_with_clear_message(workdir):
    """When taxon1 matches nothing, the subset rule must fail loudly, not continue (#12)."""
    result, results = _run_taxon_subset(workdir, [
        "Zotu1\t\tRoot\trootrank\t1.0\tPlantae\tkingdom\t1.0\n",
        "Zotu2\t\tRoot\trootrank\t1.0\tFungi\tkingdom\t1.0\n",
    ])
    output = result.stdout + result.stderr
    assert result.returncode != 0, f"empty taxon subset did not fail:\n{output[-3000:]}"
    assert "pseudogene taxon filter matched no classified sequences" in output, output[-3000:]
    assert not (results / "taxon.zotus").exists()
    log = results / "logs" / "pseudogene" / "taxon_subset.log"
    assert log.is_file() and "matched no classified sequences" in log.read_text()


def test_matching_taxon_subset_still_succeeds(workdir):
    result, results = _run_taxon_subset(workdir, [
        "Zotu1\t\tRoot\trootrank\t1.0\tAnimalia\tkingdom\t1.0\tArthropoda\tphylum\t0.99\n",
        "Zotu2\t\tRoot\trootrank\t1.0\tFungi\tkingdom\t1.0\n",
    ])
    assert result.returncode == 0, (result.stdout + result.stderr)[-3000:]
    assert (results / "taxon.zotus").read_text().split() == ["Zotu1"]
