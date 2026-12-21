# Testing rules

MetaWorks tests exist to show two things:

1. **A run can be reproduced:** the same input and settings give the same output.
2. **The results are correct:** the tables and files users get are right.

A test that shows neither doesn't belong in the suite. These rules apply to every
new or changed test. [TEST_SUITE_REVIEW.md](TEST_SUITE_REVIEW.md) explains how
the suite was rebuilt around them in December 2026.

## Where tests go

| File | What it shows |
|---|---|
| `tests/test_e2e.py` | Full runs on `tests/testing_data`, one per configuration, each run twice (2 and 4 cores). Checks: the runs are byte-identical; the outputs agree with each other (same IDs, same counts, sequences, sample columns); they match the snapshot in `tests/expected/<configuration>/`. Most results bugs belong here. |
| `tests/test_guards.py` | Settings and inputs that must stop a run with a clear message. |
| `tests/test_dry_run.py` | Each kind of run (workflow, input mode, classifier/pseudogene path, preset with its own rules) can be planned, with the right rules. One case per kind. |
| `tests/test_calculations.py` | Calculations that no end-to-end configuration covers. |

Known bugs are strict expected failures that name their issue: `KNOWN_FAILURES`
in `test_e2e.py`, `KNOWN_INVALID_PRESETS` in `test_guards.py`.

## Rules

### 1. Test outputs, not code structure

Assert on what users get: the contents of `results.csv`, `ESV.table`,
`taxonomy.csv` and other output files, or the error message a run stops with.
Don't test that a script has a `main()`, that argparse rejects missing arguments,
that an object is immutable, or that old code is gone.

### 2. Every results bug gets one regression test that fails without the fix

When you fix a bug that changes or blocks results, it must be covered by **one**
test that runs the real pipeline, rule or tool and checks the output:

- If an end-to-end configuration shows the bug (see "Where tests go"), that's the
  test: its `KNOWN_FAILURES` entry is removed in the fix. Add a configuration or an
  output check if none shows it.
- Otherwise add one test that runs the real Snakemake rule (or tool) on a small
  input.

- Check that it **fails without the fix**, for example by reverting the fix or
  setting the old default, and say so in the pull request.
- Name the issue in the test's docstring, e.g. `"""... (#26)."""`.
- Prefer one rule-level test over several script-level tests of the same
  behaviour.

### 3. Anything random or threaded is tested for reproducibility

If a step uses randomness (bootstraps, subsampling, tie-breaking) or its output
can depend on thread scheduling, it must use a fixed seed or a deterministic
order by default, and have a test that runs it **twice** and requires
**byte-identical** output. Don't sort the output before comparing.

### 4. Expected values come from somewhere other than the code under test

Work out expected values by hand, from an independent tool or from MetaWorks v1,
and say where they come from in a comment. Don't copy the current output into the
test as "expected"; that only proves the code does what it already did.

Snapshot files (`tests/expected/`) are change detectors, not proof of
correctness. A pull request that changes them must explain each difference, and
add a **Results changes** entry to `CHANGELOG.md`.

### 5. Wrong or empty results must fail loudly, and that is tested

If an input or setting can't give correct results (empty taxon subset, colliding
sample names, an unusable adapter CSV), the run must stop with a message that
says what is wrong. Test that it stops and that the message appears: one test per
guard, not one per variation of bad input.

### 6. Small, fast and self-contained

- Build inputs inside the test, or use the bundled `tests/testing_data`. A
  generated fixture that has to be committed (like `sintax_test_db.fasta`) comes
  with the script that makes it. Don't depend on files outside
  the repository, network downloads or large databases.
- Keep each test under about 30 seconds. Full pipeline runs belong in the
  end-to-end tests, which CI runs in their own job.

### 7. Tests that need tools run in CI

Tests that need `vsearch`, `hmmscan`, `cutadapt` and so on run in CI, which uses
the MetaWorks conda environment. They may skip locally when a tool is missing,
but never in CI. A known bug is marked `xfail(strict=True)` with its issue number,
never skipped or deleted.

### 8. Check results changes on real data, and report them

For a change that alters or could alter results, also run the full pipeline on
`tests/testing_data` before and after the change, and report in the commit
message or pull request which outputs changed and by how much (e.g. "ESV.table
went from 269 to 187 ESVs; the kept rows are unchanged").

## Don't add

- `test_has_main_function`, `test_missing_args_exits` and similar.
- Dry-run cases for every new option or preset. A dry run only shows that
  Snakemake can plan a run, not that the run works.
- Tests of the web UI schema or API routes (being retired, #33).
- A second test of a behaviour that another test already covers.

## Checklist for a pull request

- [ ] Each results bug fixed has one regression test, and it fails without the fix.
- [ ] Random or threaded steps have a twice-run, byte-identical test.
- [ ] Expected values are worked out independently; their source is noted.
- [ ] Changed snapshots are explained, with a CHANGELOG **Results changes** entry.
- [ ] Results changes were checked on `tests/testing_data`, before vs after.
- [ ] No tests from the "Don't add" list.
