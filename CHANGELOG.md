# Changelog

This changelog starts with the v2.0.0 release. Earlier MetaWorks v1 releases were
tracked through Git history, GitHub releases, and the original v1 Zenodo archive.

## Unreleased

### Results changes

- Pseudogene filtering now measures minus-strand ORFs correctly (#27). ORFfinder
  reports them with start > stop, so their length came out negative. This
  changed which ORF was scored by the HMM (`method: hmm`) and which ORF length
  was tested for outliers (`method: orf`). The bug dates back to MetaWorks v1
  (checked in v1.13, `parse_orfs3.plx` / `parse_orfs4.plx`, whose ORFfinder
  `strand` setting had the same choices). The default `strand: plus` is not
  affected.
  - `strand: minus` kept each ESV's **shortest** ORF; it now keeps the longest.
    **Runs from v1 and v2.0.0–v2.2.0 with `strand: minus` should be rerun.**
  - `strand: both` kept a plus-strand ORF whenever ORFfinder reported one,
    because any positive length beat the negative minus-strand lengths. Only
    ESVs with no reported plus-strand ORF got a minus-strand ORF, and then the
    shortest; those runs should be rerun. (With `ignore_nested_orfs: true`,
    ORFfinder drops a plus-strand ORF that lies within a minus-strand ORF, so
    this happens even when the ESV has a plus-strand ORF: 2 of 269 ESVs on
    `tests/testing_data`.) It now keeps the longest ORF on either strand. On equal lengths the orf method keeps the
    plus-strand ORF and the hmm method the minus-strand ORF (ORFfinder lists
    plus-strand ORFs first; the methods keep the first and the last listed). On
    `tests/testing_data` with `strand: both`, 17 of 269 ESVs now get a
    minus-strand ORF (3 longer, 14 equal); the HMM-passed set (187 ESVs) and the
    orf-method set (213 ESVs) are unchanged. For amplicons read in primer
    orientation, a minus-strand ORF is not the gene's reading frame:
    use `strand: plus`.
- Sequence IDs containing `_` are no longer cut at the first `_` by pseudogene
  filtering (#27), which could merge ORFs from different ESVs (e.g. `esv_1` and
  `esv_2` both became `esv`). This also dates back to v1. ESV and OTU IDs that
  MetaWorks writes (`Zotu1`, `Otu1`) contain no `_`, so standard runs are not
  affected.
- Checked on `tests/testing_data` (COI, HMM filtering, `strand: plus`): the selected
  ORFs (269 ESVs), the HMM-passed set (187 ESVs) and all outputs are unchanged.

### Fixed

- The `coi_vertebrate` preset can be loaded with `load_config()` /
  `ConfigManager.load()` (#34). It sets `pseudogene_filtering.taxon2: null` (no
  second taxon filter), which the config schema rejected. `taxon2` now accepts
  `null`. Pipeline runs with this preset already worked and their results are
  unchanged.
- Global OTU output (`global_results.csv`) labels the trial's own IDs `TrialESV`,
  as the global ESV output does (#35). The first column kept the name
  `GlobalESV`, so the trial IDs were labelled as global IDs next to the new
  `GlobalOTU` column. Only the header changes; **scripts that read the global
  OTU output by column name need `TrialESV` instead of `GlobalESV`.**
- Trimming logs (`logs/trimming/{sample}.log`) contain cutadapt's report: reads
  processed, reads with adapters, reads written and per-adapter counts (#36). They
  were empty, because cutadapt writes the report to stdout and only stderr was
  logged. Results are unchanged.

### Added

- `output.min_abundance` (default `3`) sets how many reads a sample × ESV/OTU
  entry needs to appear in `results.csv` (#24). The filter was always there but
  hidden in a script default: `results.csv` leaves out entries with 1 or 2 reads,
  as MetaWorks v1 did, while `ESV.table`/`OTU.table` and `taxonomy.csv` keep every
  ESV and count. So `results.csv` can list fewer ESVs and reads than the table
  (on the bundled specimen-tag test run, 1 of 36 ESVs). Set `min_abundance: 1` to
  list every entry with reads. Documented in `docs/MODULE_PARAMETERS.md`. Results
  with the default are unchanged.
- `output.include_intermediate: true` keeps the table and taxonomy from before
  pseudogene or ITSx filtering: `ESV.unfiltered.table` (`OTU.unfiltered.table` in
  OTU runs) and `taxonomy.unfiltered.csv` (#41). The setting existed but did
  nothing, so seeing which ESVs a filter removed needed a second run. The default is
  still `false`, and the filtered outputs are the same either way.

### Removed

- `classification.min_confidence` and `classification.sintax.cutoff` (#23). They
  were described as a confidence threshold but never changed results: no RDP rule
  read `min_confidence`, and for SINTAX it only set vsearch's `--sintax_cutoff`,
  which fills a column of SINTAX's raw output that MetaWorks doesn't read (columns
  1–3, which MetaWorks uses, are identical at cutoffs 0.0 and 0.8 on the bundled
  test data). `results.csv` and `taxonomy.csv` keep reporting every rank with its
  confidence, as in v1; apply cutoffs to those columns. A config that still sets
  either key runs as before and prints a warning. Results are unchanged.

## v2.2.0

Results-correctness release. It fixes four problems that changed or blocked
results (#25, #28, #22, #26), and rebuilds the test suite so that every release is checked for
reproducible runs and consistent outputs.

**Action needed:**

- ESV and OTU runs from v2.0.0–v2.1.0 whose **sample names contain characters
  other than letters, digits, `_` and `-`** (or differ only by `-` versus `_`)
  had samples summed together and should be rerun (#25).
- `ESV.table` and `taxonomy.csv` from **HMM pseudogene-filtered** v2.0.0–v2.1.0
  runs include ESVs that `results.csv` removed (#28). Rerun, or filter them to the
  ESVs in `results.csv`.
- **SINTAX** results from v2.0.0–v2.1.0 can't be reproduced exactly (#22).

### Results changes

- Sample names containing characters other than letters, digits, `_` and `-`
  (e.g. `.`, `+`, spaces) no longer lose part of the name in the ESV/OTU table
  (#25). vsearch cut sample names at the first such character, so samples such as
  `Site1.A` and `Site1.B` were **summed into one column (`Site1`) without a
  warning**. **ESV and OTU runs from v2.0.0–v2.1.0 whose sample names contain such
  characters should be rerun.** So should runs with two sample names that differ
  only by `-` versus `_` (e.g. `Site1-A` and `Site1_A`), which were also summed.
  Other runs whose sample names only use letters, digits, `_` and `-` are not
  affected; their results are unchanged.
- With HMM pseudogene filtering (`pseudogene_filtering.method: hmm`, the default
  for COI), `ESV.table` and `taxonomy.csv` now contain the same ESVs as
  `results.csv` (#28). They used to keep every ESV with an ORF, including ESVs
  whose HMM score failed the outlier test or that had no HMM hit, which
  `results.csv` removed. `results.csv` is unchanged. **Analyses of `ESV.table` or
  `taxonomy.csv` from HMM-filtered v2.0.0–v2.1.0 runs included those ESVs.**
- SINTAX classification now gives the same result every time for the same input
  and settings (#22). vsearch was run without a random seed, so SINTAX's bootstrap
  confidences, and sometimes the genus or species call, **changed between identical
  runs** (two identical runs on the bundled test data against a BOLD COI SINTAX
  database gave different calls at the cutoff for 15 of 269 ESVs). SINTAX now uses
  `classification.sintax.randseed` (default `1`) and runs on one thread, because
  vsearch only repeats a seeded result single-threaded. This makes SINTAX about 3×
  slower than with 4 threads. **SINTAX results differ from v2.0.0–v2.1.0 runs**,
  which can't be reproduced exactly. RDP runs are not affected.

### Fixed

- HMM pseudogene filtering no longer crashes when there is nothing to score (#28).
  If no ORFs are found, or `hmmscan` reports no hits, the run stops with a message
  naming the settings to check, instead of failing inside `hmmscan` or
  `numpy.percentile`.
- `trimming.adapter_source: csv` works (#26). The adapter file built from the CSV
  was written to the working directory, so cutadapt's adapter file in the output
  folder was empty; and the per-sample adapter step wrote its sample list as a
  literal `%s`, so it failed with `MissingOutputException`. CSV-mode runs could
  not finish in v2.0.0–v2.1.0, so no results are affected. The run now also stops
  with a clear message if the CSV is empty or is missing a column or a value.
- Sample names are written into read labels with every character other than
  letters, digits and `_` replaced by `_`, and the amplicon name from the adapter
  file is cleaned the same way (#25). A run now stops before starting, with a
  message naming the samples, if two samples would get the same label (for example
  `Site1.A` and `Site1_A`, or a sample listed twice in `samples.csv`).

### Added

- `logs/pseudogene/select_hmm_orfs.log` records the HMM score bounds and how many
  ESVs passed (#28).
- `classification.sintax.randseed` (default `1`). With `0`, SINTAX uses a random
  seed and several threads, as before: faster, but not reproducible (#22). The
  thread count then comes from `set-threads: taxonomic_assignment` in
  `workflow/profiles/default/config.yaml` (4); `classification.sintax.threads` has
  no effect, as in earlier versions. The vsearch command line, with the seed and
  thread count, is written to `logs/classification.log`. See "SINTAX random seed
  and threads" in `docs/MODULE_PARAMETERS.md`.
- `sample_name_map.tsv` in the output folder lists each sample's original name
  and the label used in the ESV/OTU table columns (#25).

### Changed

- The test suite is rebuilt around reproducible runs and correct results (#37;
  rules in `docs/TESTING.md`). Five end-to-end configurations (COI ESV, HMM
  pseudogene filtering, OTU, SINTAX, CSV adapters with tagged specimens) each run
  twice, at 2 and 4 cores, and are checked for byte-identical outputs, consistent
  outputs, and unchanged snapshots. CI installs ORFfinder for them. The web UI/API
  schema tests were removed (#33).
- `workflow/scripts/filter_rdp.py` is replaced by `select_hmm_orfs.py`, which
  writes the HMM-passed ORFs (`orfs.fasta.nt.hmm_passed`) used for all three
  outputs (#28).

### Known Issues

- #31: the HMM outlier test pools all amplicons of a run. ORF bit scores grow
  with length, so in multi-amplicon COI runs (e.g. BR5 + F230R) most ESVs of the
  longer amplicon are removed from `results.csv` (and, since #28, from
  `ESV.table` and `taxonomy.csv`). MetaWorks v1.13 behaves the same. Not fixed in
  this release; until it is, run each amplicon separately when using HMM
  filtering.
- #34: `load_config(profile="coi_vertebrate")` fails validation because the preset
  sets `taxon2: null`. Runs through the web UI/API are not affected.
- #35: the global OTU output labels the trial's OTU IDs `GlobalESV`.
- #36: cutadapt's trimming report isn't written to `logs/trimming/{sample}.log`
  (the logs are empty).
- #41: `output.include_intermediate` has no effect, so the unfiltered ESV table
  isn't kept when pseudogene filtering or ITSx is on.

## v2.1.0

Bug-fix release. It fixes every problem found by the workflow dry-run matrix added
in v2.0.2, and rejects configurations that used to run but give wrong or empty
results.

**Action needed:** OTU runs submitted through the web UI or API with v2.0.0–v2.0.2
contain ESV results (#9) and should be rerun.

### Fixed

- Choosing the OTU workflow now enables OTU clustering (#9). Before this fix, the
  workflow choice only set `pipeline.name`, so OTU runs submitted through the web
  UI or API produced ESV results unless `modules.clustering: true` was also set.
  **OTU runs submitted that way with v2.0.0–v2.0.2 contain ESV results and should
  be rerun.** Runs that set `modules.clustering: true` themselves, and direct
  Snakemake runs, are not affected.
- ITS presets (`its`, `its_plants`) build again (#10). With ITSx on and pseudogene
  filtering off, two rules produced `taxonomy.csv` and `ESV.table` and Snakemake
  stopped with `AmbiguousRuleException`. The unfiltered pass-through rules are now
  defined only when neither ITSx nor pseudogene filtering is active, so ITS runs
  write the ITSx-filtered `ESV.table` and `taxonomy.csv`.
- OTU clustering works with per-sample denoising (`denoising.pool_samples: false`)
  (#11). The OTU table step needed the pooled reads file (`cat.fasta.gz`), which
  only pooled denoising produced, so these runs stopped with
  `MissingInputException`. The file is now built from the per-sample reads in that
  mode, so the OTU table is made the same way in both modes.
- The `16s` preset runs (#12). It named a built-in RDP classifier that doesn't
  exist (`rdp_train_16s`); it now uses RDP's built-in `16srrna` model, which is
  also accepted as `classification.rdp.builtin_classifier`.
- rbcL presets (`rbcl`, `rbcl_diatom`, `rbcl_landplant`) no longer return empty
  results (#12). They enabled pseudogene filtering but inherited
  `taxon1: "-e Arthropoda"`, which matches no rbcL sequence. Pseudogene filtering
  is now off in these presets until `taxon1` is set for the classifier's taxonomy.
- When the pseudogene taxon filter (`taxon1`/`taxon2`) matches no classified
  sequence, the run now stops with a clear error instead of continuing with empty
  results (#12).

### Changed

- `modules.clustering` now follows the workflow: true for `otu`, false for `esv`.
  Setting it to the opposite of the chosen workflow in a preset or in overrides is
  rejected with an error instead of being silently applied.
- An unknown workflow name is rejected instead of silently running ESV.
- ITSx extraction combined with OTU clustering is now rejected with an error
  (#17). It used to run but produce empty `taxonomy.csv`, `ESV.table` and
  `results.csv`, because ITSx output uses ESV (`Zotu`) IDs while OTU
  classification and tables use `Otu` IDs. Use the ESV workflow for ITS markers.
  The check applies to the web UI/API and to direct Snakemake runs.
- Pseudogene filtering is rejected for markers that aren't protein-coding (#12). It
  applies only to `COI` and the rbcL markers. The `12s` and `16s` presets no longer
  include pseudogene settings, since 12S and 16S are rRNA genes.

## v2.0.2

Maintenance release adding workflow-level tests and bundling the test data in the
backend container. Pipeline behaviour and results are unchanged from v2.0.1.

### Added

- Snakemake dry-run matrix (`tests/test_workflow_dryrun.py`, #8): checks that the
  workflow builds and schedules the expected rules for every preset with ESV and
  OTU, every input mode with pooled and unpooled denoising, and RDP/SINTAX with each
  pseudogene filtering method. Runs in CI with the backend tests.
- End-to-end test (`tests/test_workflow_e2e.py`, #8): runs the full ESV pipeline on
  `tests/testing_data` and compares `ESV.table`, `taxonomy.csv` and `results.csv`
  with expected outputs. Runs as a separate CI job; locally with `make test-e2e`.
- The backend container image now includes the test data
  (`/MetaWorks/tests/testing_data`) and `tests/adapters_anchored.fasta`, as the
  README describes. Test code and expected outputs are not included.
- `tests/testing_data/README.md` documenting the test data and its source
  (BioProject PRJNA1201794).

### Known Issues

Found by the new dry-run matrix; fixes are planned for v2.1.0:

- #9: Choosing the OTU workflow in the web UI or API does not enable clustering, so
  those runs produce ESV results. Workaround: add
  `{"modules": {"clustering": true}}` to the config overrides.
- #10: ITS presets (`its`, `its_plants`) fail to build (`AmbiguousRuleException`).
- #11: OTU runs with `denoising.pool_samples: false` fail (`MissingInputException`).
- #12: The `16s` preset fails (`builtin_classifier: rdp_train_16s` is rejected).

## v2.0.1

Patch release fixing pseudogene taxon filtering.

### Fixed

- Removed shell quotes around `{params.taxon1}` / `{params.taxon2}` in the
  `subset_taxonomy_by_taxon1` and `subset_taxonomy_by_taxon1_and_taxon2`
  pseudogene rules so grep patterns match the RDP taxonomy output correctly.

## v2.0.0

MetaWorks v2.0.0 is a major migration from the v1.13.0 command-line pipeline to a
modular, API-backed, web-operable platform for ESV and OTU metabarcoding workflows.

### Added

- Added a single modular Snakemake entry point at `workflow/Snakefile` with
  dynamically loaded rule modules for trimming, denoising, clustering, ITSx
  extraction, classification, pseudogene filtering, statistics, results
  consolidation, and global ESV/OTU aggregation.
- Added a module registry with dependency validation, topological include ordering,
  activation modes, terminal target resolution, and module metadata.
- Added a three-layer configuration system that merges defaults, marker presets,
  and user overrides into a validated frozen configuration object.
- Added schema generation for frontend-driven configuration forms.
- Added marker presets under `config/presets/` for supported marker workflows.
- Added a FastAPI backend with endpoints for health checks, settings, profiles,
  configuration schema/rendering, run lifecycle operations, logs, artifacts,
  adapters, and classifiers.
- Added a Vue 3, TypeScript, Vite, Element Plus, and TanStack Query frontend for
  submitting runs, monitoring runs, configuring pipeline settings, and managing
  runtime assets.
- Added JSON-backed run state management with file locking and process monitoring.
- Added Docker Compose deployment with separate backend and frontend services,
  plus development-oriented compose support.
- Added release automation for backend and frontend container images published to
  GitHub Container Registry.
- Added SINTAX classifier support alongside RDP.
- Added a parallel RDP classifier wrapper (`workflow/scripts/parallel_rdp.py`) that splits input FASTA files into chunks and runs concurrent `rdp_classifier` processes using a thread pool, reducing classification wall-clock time on multi-core systems.
- Added 166 automated tests covering API surface, configuration behavior, schema
  generation, and pipeline scripts.

### Changed

- Replaced six monolithic v1 Snakemake workflows with a composable rule-module
  architecture.
- Migrated Perl helper scripts to Python and consolidated duplicated abundance
  merging logic into a single implementation.
- Replaced flat, manually edited workflow YAMLs with validated module-oriented
  configuration.
- Standardized script command-line interfaces with `argparse`.
- Reworked output routing so ESV, OTU, ITSx, pseudogene, and global workflows are
  selected by module configuration instead of parse-time branching.
- Expanded runtime support from Conda-only execution to Conda, Docker, and
  Apptainer/Singularity-oriented operation.
- Moved web-submitted run outputs, staged assets, logs, and state into runtime
  directories managed by the backend.
- Marked trimming and denoising intermediates as temporary so Snakemake removes
  them once consumed, reducing peak disk usage during runs; per-sample trimmed
  FASTA files (`trimmed/{sample}.fasta.gz`) remain durable artifacts. Because
  intermediates are deleted, reruns after late-stage failures re-execute
  trimming from raw reads.

### Fixed

- Fixed nullable optional configuration schema metadata so the Configure page can
  load backend schema responses that include `null` values.
- Fixed append-mode output bugs that could duplicate partial results on reruns.
- Fixed marker coverage gaps by centralizing marker definitions used by taxonomy
  and abundance scripts.
- Added shell strict-mode handling across rule modules while preserving valid
  empty-result filtering behavior.
- Fixed FASTA header normalization so sequence contents are not modified.
- Fixed configuration routing issues affecting report type, output directory
  defaults, and marker-aware result headers.
- Fixed multiple script logic issues affecting HMM pseudogene filtering, minimum
  abundance thresholds, sample ordering, and global OTU result mapping.

### Known Issues

- `lib/exceptions.py` still defines a custom `RuntimeError` class that shadows the
  Python built-in name. This is deferred because current pipeline code does not
  trigger the conflicting import path.
