# Test-suite review

Review of the existing tests, 2026-12-21, against the rules in
[TESTING.md](TESTING.md). The suite was rebuilt from it the same day; see
"Outcome" at the end. Counts are for `main` plus the three local fix branches
(`fix/28-hmm-filter-consistency`, `fix/22-sintax-randseed`, `fix/26-csv-adapters`).

**Goal (from the maintainer):** tests should be practical. They exist to show that
(1) a run can be **reproduced** and (2) its **results are correct**. Anything else
has to earn its place.

## What we have

285 collected tests (main + #26 branch), about 2,550 lines.

| File | Cases | What it checks | Reproducible? | Correct results? |
|---|---|---|---|---|
| `test_workflow_e2e.py` | 3 | Full ESV run on `tests/testing_data`; `ESV.table`, `taxonomy.csv`, `results.csv` compared with saved copies | partly (one run vs a snapshot) | partly (see below) |
| `test_workflow_dryrun.py` | 60 | Every preset × ESV/OTU, input modes, engines × pseudogene methods can *plan* a run; plus a few real-tool rule tests | – | only the real-tool tests |
| `test_pipeline_scripts.py` | 73 | Scripts one by one: 19 "has `main()`", 21 "fails without arguments", the rest small input → output checks | – | some |
| `test_config_pipeline.py` | 95 | Config merging, module toggles, frozen objects, ITSx/OTU/pseudogene guards, API render route | – | only the guards |
| `test_config_schema.py` | 47 | The JSON form schema for the web UI and its API endpoint | – | – |
| `test_api_surface.py` | 4 | API route prefixes, legacy UI flag | – | – |

CI (`.github/workflows/ci.yml`) runs everything except e2e in the `backend` job,
and e2e in its own job, on every push and PR to `main`/`development`.

The e2e test passes on `fix/26-csv-adapters` (3 passed, 64 s). Everything else
passes as well (279 passed, e2e skipped without `METAWORKS_RUN_E2E=1`).

## Findings

### 1. Only one test looks at results, and it covers one configuration

The e2e test is the only one that checks pipeline output, and it runs one setup:
COI, ESV, paired reads, adapters from a FASTA file, **RDP with the built-in
`fungallsu` model**, **pseudogene filtering off**.

- Classification with `fungallsu` on COI is not meaningful, so the snapshot says
  nothing about whether taxonomy is right, only that it didn't change.
- Nothing checks results for: HMM or ORF pseudogene filtering (#28, #31, #27),
  SINTAX (#22), OTU clustering, CSV adapters (#26), unpooled denoising, global
  ESV/OTU, single reads, ITSx. Several of this round's bugs sit exactly there.
- A snapshot locks in whatever the code produced when it was saved, bugs
  included. It catches *change*, not *wrongness*.

### 2. Reproducibility is never tested directly

The e2e test runs once and compares with a saved file. It doesn't run twice, so a
source of randomness that happens to match the snapshot (or a thread-dependent
order) goes unnoticed. #22 (SINTAX gave different calls on identical runs) is the
example: no test could have caught it.

### 3. The snapshot comparison sorts rows

`_read_rows` sorts rows before comparing. That's fine for content, but a change in
row order (which users see, and which can come from thread scheduling) passes
silently. For a reproducibility check, the files should be byte-identical.

### 4. About 40 script tests check nothing about results

19 `test_has_main_function` and 21 `test_missing_args_exits` (plus
`test_accepts_four_positional_args`) only check that a script imports and that
argparse rejects no arguments. A broken script that still parses arguments passes.

### 5. A large part of the suite tests the web UI/API, which is being retired

`test_config_schema.py` (47), `test_api_surface.py` (4) and
`TestApiRoutesWithResolvedConfig` (2) test the form schema and API routes. The
web UI and API are planned for retirement (#33). Some refactor guards
(`TestSystemConfigRemoved`, `TestResolvedConfigFrozen`) check that old code is
gone or that objects are immutable, not results.

### 6. The dry-run matrix is useful, but it isn't a results test

The 60 dry-run cases found #9, #10, #11, #12 and #17: configurations that could
not run, or ran the wrong workflow (an OTU run that produced ESV results, #9). A
dry run only checks that Snakemake can plan the run; it never runs a tool. It
can't catch problems like the empty adapter file (#26) or the `printf` bug, which
were in rules that the dry run "passed". 28 of the 60 cases are presets × ESV/OTU,
and most presets share the same rules.

### 7. The tests that do check correctness are the bug-regression tests

Those that run real tools (or the real rule) on small inputs with a known answer
are the most practical part of the suite:

- `test_vsearch_keeps_samples_apart` (#25)
- `test_empty_taxon_subset_fails_with_clear_message` / `test_matching_taxon_subset_still_succeeds` (#12)
- `test_hmm_outputs_contain_the_same_esvs`, `TestSelectHmmOrfs` (#28, on its branch)
- `test_sintax_results_repeat_with_default_seed` (#22, on its branch)
- `test_csv_adapter_rules_write_adapters` (#26, on its branch)
- the config guards that stop runs giving wrong results: OTU workflow enables
  clustering (#9), ITSx with OTU rejected (#17), pseudogene filtering only for
  protein-coding markers, colliding sample names rejected (#25)

### 8. Smaller issues

- The real-tool rule tests live in `test_workflow_dryrun.py`, which is named and
  documented as the dry-run matrix. Each one copies the same
  "write config, run Snakemake on one target with `--allowed-rules`" code.
- Tests that need tools (`vsearch`, `hmmscan`) skip silently when the tool isn't
  on PATH. In CI that's fine (conda env), locally it can hide that they didn't run.
- `tests/expected/e2e_coi_esv/` has no note of which version or commit produced
  it, or why it last changed.

## Proposal

Organise the suite around the two questions, and drop what answers neither.

### A. Results (the core)

1. **Reproducibility:** run the e2e pipeline twice and require byte-identical
   outputs (no sorting). Run it with more than one thread so thread-order
   problems show up.
2. **Correctness by invariants**, on the e2e outputs. These hold for any correct
   run, so they don't depend on a snapshot:
   - `results.csv`, `taxonomy.csv` and `ESV.table` contain the same ESV IDs
     (the #28 class of bug).
   - Read counts in `results.csv` equal the counts in `ESV.table` for the same
     ESV and sample.
   - Every ESV sequence in `results.csv` occurs in `cat.denoised.nonchimeras`.
   - Every sample in the input has its own column(s), named as in
     `sample_name_map.tsv` (the #25 class of bug).
   - Total reads in `ESV.table` don't exceed the trimmed reads per sample.
3. **More e2e configurations,** each small enough for CI, each with both checks
   above and a snapshot:
   - COI with **HMM pseudogene filtering** (covers #28, later #31/#27).
   - **OTU** workflow.
   - **SINTAX**, with a small SINTAX database built for the test.
   - **CSV adapters** (#26).
   A real COI classifier would make the taxonomy meaningful. It needs a
   classifier small enough to bundle or cache in CI; to decide.
4. **Snapshots** stay, as a change detector, with a short `README` in
   `tests/expected/` saying which commit produced them and why they last changed.
   A results-changing PR must update them and the CHANGELOG together (as now).

### B. One regression test per fixed results bug

Keep the real-tool tests listed in finding 7, moved to their own file (e.g.
`tests/test_regressions.py`) with one shared helper to run a single rule. Each
names its issue.

### C. Configuration guards (small)

Keep the checks that stop a run from giving wrong results or no results (finding
7). Keep a **reduced dry-run matrix**: one case per workflow × input mode ×
engine, instead of every preset, plus the presets that have their own rules
(ITSx, rbcL). This keeps the "can it run at all" net that found #9–#17 at a
fraction of the cases. *(To decide: keep the full preset matrix, reduce it, or
drop it.)*

### D. Remove

- The 19 `has_main_function` and 21 `missing_args_exits` tests.
- Script unit tests whose behaviour is covered by A or B. Keep the ones that pin
  down a calculation that's hard to see end to end (e.g. the IQR bounds in
  `TestSelectHmmOrfs`).
- Refactor guards (`TestSystemConfigRemoved`, `TestResolvedConfigFrozen`).
- `test_config_schema.py`, `test_api_surface.py` and the API route tests: when the
  web UI/API is retired (#33), or now if they're not worth maintaining until then.

### Rough effect

From about 285 cases to about 60–80, with more coverage of results: four or five
e2e configurations checked for reproducibility and invariants instead of one
snapshot.

## Open questions for the lab

1. Keep the dry-run matrix in full, reduced (proposal C), or drop it?
2. Remove the web UI/API tests now, or when #33 retires that code?
3. Is a small real COI classifier (RDP or SINTAX) worth bundling or caching in CI,
   so the e2e taxonomy is meaningful?
4. CI time budget for the e2e configurations (each COI run is about 1–2 min).

## Suggested order

1. Land the open fix branches (#28, #22, #26) as they are.
2. Add A.1 and A.2 to the existing e2e test (reproducibility + invariants). This
   is the biggest gain for the least work.
3. Move the regression tests (B) and remove D's first two items.
4. Add e2e configurations (A.3) one at a time, starting with HMM pseudogene
   filtering.
5. Decide C and the UI/API tests with the lab.

## Outcome (2026-12-21)

Decisions: reduce the dry-run matrix; remove the web UI/API tests now; run five
end-to-end configurations; keep RDP `fungallsu` (no bundled COI classifier yet).

| Before | After |
|---|---|
| `test_workflow_e2e.py`: 1 configuration, 1 run, sorted snapshot | `test_e2e.py`: 5 configurations (COI ESV with two samples, HMM pseudogene, OTU, SINTAX, CSV adapters), each run twice at 2 and 4 cores; byte-identical runs, output consistency, byte snapshot |
| `test_workflow_dryrun.py`: 60 cases + real-rule tests | `test_dry_run.py`: 11 cases; guards moved to `test_guards.py` |
| `test_config_pipeline.py`: 95 | guards in `test_guards.py` (21 cases incl. every preset) |
| `test_pipeline_scripts.py`: 73 | `test_calculations.py`: global ID mapping (2 cases) |
| `test_config_schema.py`, `test_api_surface.py`: 51 | removed |

Known bugs the new tests show (strict expected failures):

- `coi_esv_hmm`: outputs disagree (#28).
- `coi_esv_sintax`: not reproducible, so no snapshot yet (#22).
- `coi_esv_csv`: CSV mode can't finish (#26).
- **New:** preset `coi_vertebrate` sets `taxon2: null`, which the config schema
  rejects, so `load_config(profile="coi_vertebrate")` fails (since at least
  v2.1.0). #34.
- **New:** the global OTU mapping keeps the trial's OTU IDs under a `GlobalESV`
  column next to `GlobalOTU`, because OTU `results.csv` starts with `GlobalESV`
  and the mapper only renames a `GlobalOTU` column. #35.

- **New:** every cutadapt trimming log is empty, because cutadapt writes its
  report to stdout and the rules only send stderr to the log. #36 (no test yet).

The end-to-end runs also showed that, apart from SINTAX, outputs are
byte-identical between 2- and 4-core runs.

Still not covered end to end: ORF pseudogene filtering, single-read mode,
unpooled denoising, ITSx, global ESV/OTU, the stats module. Each has a dry-run
case (except global ESV/OTU and stats).

