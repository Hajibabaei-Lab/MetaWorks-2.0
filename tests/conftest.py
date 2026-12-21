"""Shared helpers for the MetaWorks tests. See docs/TESTING.md for the rules."""

from __future__ import annotations

import gzip
import importlib.util
import os
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, Iterable, Optional

import pytest
import yaml

from lib.config.config_manager import ConfigManager
from lib.config.loader import merge_configs

REPO_ROOT = Path(__file__).resolve().parent.parent
TEST_DATA = REPO_ROOT / "tests" / "testing_data"
SAMPLES = ("SampleA", "SampleB")


def pytest_configure(config):
    config.addinivalue_line(
        "markers", "dryrun: Snakemake dry runs (needs snakemake; deselect with -m 'not dryrun')"
    )
    config.addinivalue_line(
        "markers", "e2e: full pipeline runs on tests/testing_data (opt in with METAWORKS_RUN_E2E=1)"
    )


def pytest_collection_modifyitems(config, items):
    """Snakemake tests run in CI (MetaWorks conda env); locally they skip if it's missing."""
    if importlib.util.find_spec("snakemake") is not None:
        return
    skip = pytest.mark.skip(reason="snakemake is not installed")
    for item in items:
        if "dryrun" in item.keywords or "e2e" in item.keywords:
            item.add_marker(skip)


def snakemake_env() -> Dict[str, str]:
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(REPO_ROOT), env.get("PYTHONPATH")]))
    return env


def write_config(workdir: Path, config: Dict[str, Any]) -> Path:
    path = workdir / "run_config.yaml"
    path.write_text(yaml.safe_dump(config, sort_keys=False))
    return path


def snakemake_command(
    workdir: Path,
    config: Dict[str, Any],
    targets: Iterable[str] = (),
    cores: int = 1,
    extra: Iterable[str] = (),
) -> list:
    """The command the runner uses: the run directory has config/ and workflow/ linked in."""
    config_path = write_config(workdir, config)
    # Targets go first: --allowed-rules in `extra` takes several values and would swallow them.
    return [
        sys.executable, "-m", "snakemake", *targets,
        "--snakefile", str(REPO_ROOT / "workflow" / "Snakefile"),
        "--configfile", str(config_path),
        "--directory", str(workdir),
        "--cores", str(cores),
        *extra,
    ]


def run_snakemake(workdir: Path, config: Dict[str, Any], **kwargs) -> subprocess.CompletedProcess:
    return subprocess.run(
        snakemake_command(workdir, config, **kwargs),
        capture_output=True, text=True, env=snakemake_env(), timeout=600,
    )


def link_workflow(workdir: Path) -> None:
    for name in ("config", "workflow"):
        (workdir / name).symlink_to(REPO_ROOT / name, target_is_directory=True)


def write_fastq_gz(path: Path) -> None:
    with gzip.open(path, "wt") as handle:
        handle.write("@read1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n")


@pytest.fixture
def workdir(tmp_path: Path) -> Path:
    """A run directory with tiny placeholder inputs, for dry runs and single rules."""
    fastq_dir = tmp_path / "fastq"
    fastq_dir.mkdir()
    for sample in SAMPLES:
        for read in (1, 2):
            write_fastq_gz(fastq_dir / f"{sample}_L001_R{read}_001.fastq.gz")
    (tmp_path / "adapters.fasta").write_text(
        (REPO_ROOT / "tests" / "adapters_anchored.fasta").read_text()
    )
    (tmp_path / "adapters.csv").write_text(
        "SampleID,Amplicon,Forward,Reverse\n"
        + "".join(f"{s},COI,ACGTACGTAC,TTGGCCAATT\n" for s in SAMPLES)
    )
    (tmp_path / "classifier.properties").write_text("dummy\n")
    (tmp_path / "sintax_db.fasta").write_text(">ref1;tax=k:Animalia\nACGT\n")
    link_workflow(tmp_path)
    return tmp_path


def render_config(
    workdir: Path,
    profile: str,
    workflow: str,
    overrides: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Render a config as the runner does (defaults -> preset -> overrides), pointed at workdir."""
    base_overrides: Dict[str, Any] = {
        "pipeline": {"output_dir": "results"},
        "input": {"sample_source": "folder", "fastq_dir": str(workdir / "fastq")},
        "trimming": {
            "adapters": str(workdir / "adapters.fasta"),
            "adapter_csv": str(workdir / "adapters.csv"),
        },
        "classification": {"sintax": {"db_fasta": str(workdir / "sintax_db.fasta")}},
    }
    resolved = ConfigManager.load_from_dict(
        profile=profile,
        workflow=workflow,
        user_overrides=merge_configs(base_overrides, overrides or {}),
        repo_root=str(REPO_ROOT),
    )
    config = resolved.export_for_workflow()
    # Presets that need a custom RDP classifier leave classifier_path empty; give them a file.
    rdp = config.setdefault("classification", {}).setdefault("rdp", {})
    if rdp.get("use_custom_classifier", True):
        rdp["classifier_path"] = str(workdir / "classifier.properties")
    return config
