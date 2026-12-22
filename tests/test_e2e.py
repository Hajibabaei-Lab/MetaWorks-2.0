"""End-to-end pipeline runs on the bundled COI test data.

Each configuration runs the full pipeline **twice**, at the same time, with
different core counts (2 and 4), and checks three things:

1. **Reproducible:** both runs give byte-identical output files.
2. **Correct:** the outputs agree with each other (see ``check_invariants``).
   These rules hold for any correct run, whatever the data.
3. **Unchanged:** the outputs match the snapshot in ``tests/expected/<config>/``.
   A snapshot only detects change; when a change is meant to alter results,
   regenerate it with ``METAWORKS_UPDATE_EXPECTED=1`` and explain the difference
   in the pull request and the CHANGELOG (see docs/TESTING.md).

Classification uses RDP's built-in ``fungallsu`` model (or a synthetic SINTAX
database), so the taxonomy is not biologically meaningful for COI. The tests
check that the pipeline is reproducible and internally consistent, not the
taxonomy itself.

Needs the MetaWorks conda environment (SeqPrep, cutadapt, vsearch, hmmscan,
ORFfinder, rdp_classifier). Opt in with ``METAWORKS_RUN_E2E=1`` (``make test-e2e``).
"""

from __future__ import annotations

import copy
import csv
import gzip
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, Tuple

import pytest
import yaml

from conftest import REPO_ROOT, TEST_DATA, link_workflow, snakemake_command, snakemake_env

sys.path.insert(0, str(TEST_DATA))
import make_tagged_reads  # noqa: E402

EXPECTED_ROOT = REPO_ROOT / "tests" / "expected"
TEST_SAMPLE = "COI-1-2-BR5-F230R_S14"
DEFAULT_MIN_ABUNDANCE = 3  # output.min_abundance: results.csv keeps sample/ESV pairs with >= 3 reads (#24)
CORES = (2, 4)

pytestmark = [
    pytest.mark.e2e,
    pytest.mark.skipif(
        os.environ.get("METAWORKS_RUN_E2E") != "1",
        reason="set METAWORKS_RUN_E2E=1 to run the end-to-end pipeline tests",
    ),
]

BASE_CONFIG = yaml.safe_load((TEST_DATA / "user_config.yaml").read_text())
BASE_CONFIG["pipeline"]["output_dir"] = "results"
BASE_CONFIG["trimming"]["adapters"] = str(REPO_ROOT / "tests" / "adapters_anchored.fasta")

HMM_FILTERING = {
    "method": "hmm",
    "grep_type": 1,
    "taxon1": "-e rootrank",  # every classified ESV: fungallsu never assigns Arthropoda
    "taxon2": None,
    "hmm_profile": "config/hmm/bold.hmm",
    "genetic_code": 5,
    "orf_start_codon": 2,
    "min_orf_length": 30,
    "ignore_nested_orfs": True,
    "strand": "plus",
}

# name -> (sample names, config overrides). Each sample gets the bundled reads.
CONFIGS: Dict[str, Tuple[Tuple[str, ...], Dict[str, Any]]] = {
    # Two samples with the same reads and names that differ only in '.A'/'.B':
    # they must get two separate, identical columns (#25).
    "coi_esv": (("Site1.A", "Site1.B"), {}),
    "coi_esv_hmm": (
        (TEST_SAMPLE,),
        {
            "modules": {"pseudogene_filtering": True},
            "pseudogene_filtering": HMM_FILTERING,
            "output": {"include_intermediate": True},
        },
    ),
    "coi_otu": ((TEST_SAMPLE,), {"modules": {"clustering": True}}),
    "coi_esv_sintax": (
        (TEST_SAMPLE,),
        {
            "modules": {"classification_engine": "sintax"},
            "classification": {
                "engine": "sintax",
                "sintax": {"db_fasta": str(TEST_DATA / "sintax_test_db.fasta")},
            },
        },
    ),
    # Individually indexed specimens: one pool whose reads carry specimen tags
    # (tests/testing_data/make_tagged_reads.py). Both specimens got the same reads.
    "coi_esv_csv": (
        (make_tagged_reads.POOL,),
        {
            "trimming": {"adapter_source": "csv", "adapter_csv": str(TEST_DATA / "SampleIndexSheet.csv")},
            # About 50 reads per specimen: keep ESVs seen at least twice, not 8 times.
            "denoising": {"min_cluster_size": 2},
            # The only configuration with 1- and 2-read entries: results.csv must keep
            # the 2-read ones and leave out the 1-read ones (#24).
            "output": {"min_abundance": 2},
        },
    ),
}

# Configurations whose reads are generated instead of linked to the bundled ones.
GENERATED_READS = {"coi_esv_csv": make_tagged_reads.write_tagged_pool}

# (config, check) -> reason. Remove the entry in the pull request that fixes the bug.
KNOWN_FAILURES: Dict[Tuple[str, str], str] = {}


def merge(base: Dict[str, Any], override: Dict[str, Any]) -> Dict[str, Any]:
    out = copy.deepcopy(base)
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = merge(out[key], value)
        else:
            out[key] = value
    return out


def is_otu(config: Dict[str, Any]) -> bool:
    return bool(config["modules"].get("clustering"))


def table_name(config: Dict[str, Any]) -> str:
    return "OTU.table" if is_otu(config) else "ESV.table"


def compared_files(config: Dict[str, Any]) -> Tuple[str, ...]:
    return (table_name(config), "taxonomy.csv", "results.csv")


@pytest.fixture(scope="module")
def pipeline_runs(tmp_path_factory):
    """Run a configuration twice at the same time (cached); return (config, [(result, results dir)])."""
    cache: Dict[str, Any] = {}

    def run(name: str):
        if name in cache:
            return cache[name]
        samples, overrides = CONFIGS[name]
        config = merge(BASE_CONFIG, overrides)
        processes = []
        for cores in CORES:
            workdir = tmp_path_factory.mktemp(f"{name}_cores{cores}")
            link_workflow(workdir)
            fastq = workdir / "fastq"
            fastq.mkdir()
            if name in GENERATED_READS:
                GENERATED_READS[name](fastq)
            else:
                for sample in samples:
                    for read in (1, 2):
                        (fastq / f"{sample}_L001_R{read}_001.fastq.gz").symlink_to(
                            TEST_DATA / f"{TEST_SAMPLE}_L001_R{read}_001.fastq.gz"
                        )
            run_config = merge(config, {"input": {"fastq_dir": str(fastq)}})
            command = snakemake_command(workdir, run_config, cores=cores)
            log = (workdir / "snakemake.log").open("w")
            processes.append((subprocess.Popen(
                command, stdout=log, stderr=subprocess.STDOUT, text=True, env=snakemake_env(),
            ), log, workdir))
        runs = []
        for process, log, workdir in processes:
            returncode = process.wait(timeout=3600)
            log.close()
            runs.append((returncode, (workdir / "snakemake.log").read_text(), workdir / "results"))
        cache[name] = (config, runs)
        return cache[name]

    return run


def assert_runs_finished(runs) -> None:
    for returncode, log, _ in runs:
        assert returncode == 0, "pipeline run failed:\n" + log[-6000:]


def _case(name: str, check: str):
    reason = KNOWN_FAILURES.get((name, check))
    marks = [pytest.mark.xfail(reason=reason, strict=True)] if reason else []
    return pytest.param(name, id=name, marks=marks)


def _cases(check: str):
    return [_case(name, check) for name in CONFIGS]


# ---------------------------------------------------------------------------
# 1. Reproducible
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("name", _cases("reproducible"))
def test_reproducible(pipeline_runs, name):
    """Two runs of the same input and settings give byte-identical outputs."""
    config, runs = pipeline_runs(name)
    assert_runs_finished(runs)
    (_, _, first), (_, _, second) = runs
    for filename in compared_files(config) + ("sample_name_map.tsv",):
        assert (first / filename).read_bytes() == (second / filename).read_bytes(), (
            f"{filename} differs between a {CORES[0]}-core and a {CORES[1]}-core run"
        )


# ---------------------------------------------------------------------------
# 2. Correct: the outputs agree with each other
# ---------------------------------------------------------------------------


def read_table(path: Path) -> Dict[str, Dict[str, int]]:
    """ESV/OTU table -> {id: {column: count}}."""
    with path.open() as handle:
        rows = [row for row in csv.reader(handle, delimiter="\t") if row]
    header = rows[0][1:]
    return {row[0]: dict(zip(header, map(int, row[1:]))) for row in rows[1:]}


def read_fasta(path: Path) -> Dict[str, str]:
    seqs: Dict[str, str] = {}
    name = None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split(";")[0]
            seqs[name] = ""
        elif name:
            seqs[name] += line.strip().upper()
    return seqs


def reported(log: Path, label: str) -> int:
    """The number that follows a label in a tool's report, e.g. 'Pairs Merged:\t143202'."""
    match = re.search(re.escape(label) + r"\s*([\d,]+)", log.read_text())
    assert match, f"{log.name} has no '{label}' line"
    return int(match.group(1).replace(",", ""))


def check_invariants(config: Dict[str, Any], results: Path, samples: Tuple[str, ...]) -> None:
    table = read_table(results / table_name(config))
    assert table, "the table is empty"
    columns = next(iter(table.values())).keys()

    # Every input sample has its own column(s), named as in sample_name_map.tsv (#25).
    with (results / "sample_name_map.tsv").open() as handle:
        labels = {row["sample"]: row["label"] for row in csv.DictReader(handle, delimiter="\t")}
    assert set(labels) == set(samples)
    for sample, label in labels.items():
        assert any(c.startswith(label + "_") for c in columns), f"no column for {sample} ({label})"
    for column in columns:
        assert any(column.startswith(label + "_") for label in labels.values()), (
            f"column {column} belongs to no sample"
        )

    # taxonomy.csv has exactly the table's ESVs/OTUs.
    with (results / "taxonomy.csv").open() as handle:
        taxonomy_ids = [row[0] for row in csv.reader(handle) if row][1:]
    assert sorted(taxonomy_ids) == sorted(table), "taxonomy.csv and the table have different IDs"

    # results.csv has one row per ESV/OTU and column with at least output.min_abundance reads,
    # with the table's count, and a sequence that is part of that ESV/OTU's sequence.
    sequences = read_fasta(results / ("centroids.fasta" if is_otu(config) else "cat.denoised.nonchimeras"))
    with (results / "results.csv").open() as handle:
        rows = [row for row in csv.reader(handle) if row][1:]
    seen = set()
    for row in rows:
        esv, column, size, seq = row[0], row[1], int(row[2]), row[3].upper()
        assert (esv, column) not in seen, f"results.csv lists {esv} in {column} twice"
        seen.add((esv, column))
        assert esv in table and column in table[esv], f"results.csv row {esv}/{column} is not in the table"
        assert size == table[esv][column], f"{esv}/{column}: results.csv has {size} reads, table {table[esv][column]}"
        assert seq and seq in sequences[esv], f"{esv}: results.csv sequence is not part of its sequence"
    min_abundance = config.get("output", {}).get("min_abundance", DEFAULT_MIN_ABUNDANCE)
    expected = {(esv, c) for esv, counts in table.items() for c, n in counts.items() if n >= min_abundance}
    missing = sorted(expected - seen)
    assert not missing, f"{len(missing)} table entries with >= {min_abundance} reads missing from results.csv, e.g. {missing[:3]}"
    assert seen <= expected, "results.csv has entries with fewer reads than the minimum"

    # With include_intermediate, a filtered run also keeps the unfiltered outputs (#41):
    # every denoised ESV, of which the filtered ones are a part with the same counts.
    if config["output"].get("include_intermediate"):
        unfiltered = read_table(results / table_name(config).replace(".table", ".unfiltered.table"))
        assert set(unfiltered) == set(sequences), "the unfiltered table doesn't hold every ESV"
        assert len(table) < len(unfiltered), "the filter removed nothing, so this checks nothing"
        assert all(unfiltered[esv] == counts for esv, counts in table.items())
        with (results / "taxonomy.csv").open() as handle, (results / "taxonomy.unfiltered.csv").open() as full:
            taxonomy, all_taxonomy = ([row for row in csv.reader(f) if row] for f in (handle, full))
        assert sorted(row[0] for row in all_taxonomy[1:]) == sorted(unfiltered)
        assert taxonomy[0] == all_taxonomy[0]
        assert all(row in all_taxonomy for row in taxonomy[1:])

    # Each trimming log holds cutadapt's report (#36): the reads it processed are the
    # pairs SeqPrep merged, and the reads it wrote are the ones in the trimmed file.
    for sample in samples:
        merged = reported(results / "logs" / "pairing" / f"{sample}.log", "Pairs Merged:")
        trimming_log = results / "logs" / "trimming" / f"{sample}.log"
        with gzip.open(results / "trimmed" / f"{sample}.fasta.gz", "rt") as handle:
            trimmed = sum(line.startswith(">") for line in handle)
        assert reported(trimming_log, "Total reads processed:") == merged
        assert reported(trimming_log, "Reads written (passing filters):") == trimmed

    # Samples that got the same reads must have the same counts.
    if len(samples) > 1:
        per_sample = {
            label: {(esv, c[len(label) + 1:]): n for esv, counts in table.items()
                    for c, n in counts.items() if c.startswith(label + "_")}
            for label in labels.values()
        }
        first, *others = per_sample.values()
        for other in others:
            assert other == first, "samples with identical reads have different counts"

    # Tagged specimens in one pool: every column is one specimen's, and specimens
    # that got the same reads have the same counts, so no read went to the wrong one.
    if config["trimming"].get("adapter_source") == "csv":
        specimens = sorted(make_tagged_reads.TAGS)
        per_specimen = {s: {} for s in specimens}
        for esv, counts in table.items():
            for column, n in counts.items():
                owners = [s for s in specimens if f"_{s}_" in column]
                assert len(owners) == 1, f"column {column} belongs to no single specimen"
                per_specimen[owners[0]][(esv, column.replace(owners[0], "*"))] = n
        first, *others = per_specimen.values()
        assert sum(first.values()) > 0, "no reads were assigned to the specimens"
        for other in others:
            assert other == first, "specimens with identical reads have different counts"


@pytest.mark.parametrize("name", _cases("correct"))
def test_outputs_agree(pipeline_runs, name):
    config, runs = pipeline_runs(name)
    assert_runs_finished(runs)
    check_invariants(config, runs[0][2], CONFIGS[name][0])


# ---------------------------------------------------------------------------
# 3. Unchanged: matches the snapshot
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("name", _cases("unchanged"))
def test_matches_snapshot(pipeline_runs, name):
    config, runs = pipeline_runs(name)
    assert_runs_finished(runs)
    results = runs[0][2]
    expected_dir = EXPECTED_ROOT / name
    if os.environ.get("METAWORKS_UPDATE_EXPECTED") == "1":
        expected_dir.mkdir(parents=True, exist_ok=True)
        for filename in compared_files(config):
            shutil.copyfile(results / filename, expected_dir / filename)
        pytest.skip(f"updated tests/expected/{name}")
    for filename in compared_files(config):
        expected = expected_dir / filename
        assert expected.is_file(), f"no snapshot {expected}; create it with METAWORKS_UPDATE_EXPECTED=1"
        assert (results / filename).read_bytes() == expected.read_bytes(), (
            f"{name}/{filename} differs from the snapshot; if the change is intended, "
            "regenerate it with METAWORKS_UPDATE_EXPECTED=1 and explain it in the CHANGELOG"
        )
