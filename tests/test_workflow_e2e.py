"""End-to-end pipeline run on the bundled COI test data (issue #8).

Runs the full ESV workflow (pairing -> trimming -> denoising -> RDP
classification -> results) on ``tests/testing_data`` and compares the final
tables against the expected outputs in ``tests/expected/e2e_coi_esv/``.

Classification uses RDP's built-in ``fungallsu`` model, as in
``tests/testing_data/user_config.yaml``, so no external classifier download is
needed. The taxonomy is therefore not biologically meaningful for COI; this
test checks that the pipeline's output doesn't change unexpectedly.

Needs SeqPrep, cutadapt, vsearch and rdp_classifier on PATH (the MetaWorks conda
environment). Opt in with ``METAWORKS_RUN_E2E=1``.

When a change is *meant* to alter results, regenerate the expected files with
``METAWORKS_RUN_E2E=1 METAWORKS_UPDATE_EXPECTED=1 pytest tests/test_workflow_e2e.py``
and explain the difference in the PR and CHANGELOG.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent
EXPECTED_DIR = REPO_ROOT / "tests" / "expected" / "e2e_coi_esv"
COMPARED_OUTPUTS = ("ESV.table", "taxonomy.csv", "results.csv")
REQUIRED_TOOLS = ("SeqPrep", "cutadapt", "vsearch", "rdp_classifier")

pytestmark = [
    pytest.mark.e2e,
    pytest.mark.skipif(
        os.environ.get("METAWORKS_RUN_E2E") != "1",
        reason="set METAWORKS_RUN_E2E=1 to run the end-to-end pipeline test",
    ),
]


@pytest.fixture(scope="module")
def pipeline_outputs(tmp_path_factory) -> Path:
    missing = [tool for tool in REQUIRED_TOOLS if shutil.which(tool) is None]
    if missing:
        pytest.fail(f"end-to-end test needs these tools on PATH: {missing}")

    workdir = tmp_path_factory.mktemp("e2e_coi_esv")
    for name in ("config", "workflow"):
        (workdir / name).symlink_to(REPO_ROOT / name, target_is_directory=True)

    config = yaml.safe_load((REPO_ROOT / "tests" / "testing_data" / "user_config.yaml").read_text())
    config["pipeline"]["output_dir"] = "results"
    config["input"]["fastq_dir"] = str(REPO_ROOT / "tests" / "testing_data")
    config["trimming"]["adapters"] = str(REPO_ROOT / "tests" / "adapters_anchored.fasta")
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
        "2",
    ]
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(REPO_ROOT), env.get("PYTHONPATH")]))
    result = subprocess.run(
        command, cwd=REPO_ROOT, capture_output=True, text=True, env=env, timeout=1800
    )
    assert result.returncode == 0, (
        "pipeline run failed:\n" + (result.stdout + result.stderr)[-6000:]
    )
    return workdir / "results"


def _read_rows(path: Path) -> list[str]:
    lines = path.read_text().splitlines()
    header, rows = lines[:1], lines[1:]
    return header + sorted(rows)


@pytest.mark.parametrize("name", COMPARED_OUTPUTS)
def test_output_matches_expected(pipeline_outputs: Path, name: str):
    actual = pipeline_outputs / name
    expected = EXPECTED_DIR / name
    assert actual.is_file(), f"pipeline did not produce {name}"

    if os.environ.get("METAWORKS_UPDATE_EXPECTED") == "1":
        EXPECTED_DIR.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(actual, expected)
        pytest.skip(f"updated expected {name}")

    assert expected.is_file(), (
        f"no expected file {expected}; generate it with METAWORKS_UPDATE_EXPECTED=1"
    )
    actual_rows = _read_rows(actual)
    expected_rows = _read_rows(expected)
    assert actual_rows[0] == expected_rows[0], f"{name}: header changed"
    # Multiset difference, so duplicated rows are also caught.
    missing = sorted((Counter(expected_rows[1:]) - Counter(actual_rows[1:])).elements())
    extra = sorted((Counter(actual_rows[1:]) - Counter(expected_rows[1:])).elements())
    assert not missing and not extra, (
        f"{name} differs from the expected output: "
        f"{len(missing)} expected rows missing, {len(extra)} unexpected rows.\n"
        f"First missing: {missing[:3]}\nFirst unexpected: {extra[:3]}"
    )
