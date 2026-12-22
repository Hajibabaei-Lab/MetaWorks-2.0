# MetaWorks Module Parameters

This document provides a detailed reference for every configurable module parameter in MetaWorks 2.0. For an overview of the configuration system, profile selection, and pipeline data flow, see the [Configuration Guide](CONFIGURATION_GUIDE.md).

---

## Table of Contents

1. [Input Data](#input-data)
2. [Module Toggles](#module-toggles)
3. [Pipeline Settings](#pipeline-settings)
4. [Module Parameters](#module-parameters)
5. [Complete Example](#complete-example)
6. [Common Use Cases](#common-use-cases)

---

## Input Data

Tell MetaWorks where your data is:

```yaml
input:
  sample_source: "folder"
  samples_csv: "samples.csv"
  fastq_dir: "data/reads"
```

| Option | When to Use | Description |
|--------|--------------|-------------|
| `folder` | Most cases | Auto-detects all FASTQ files in directory |
| `csv` | Special cases | Use `samples.csv` to specify exactly which files |

**Sample names in tables.** In the ESV/OTU table columns, every character in a
sample name other than letters, digits and `_` becomes `_` (e.g. `Site1.A` →
`Site1_A`), because vsearch cuts sample names at the first such character. Each
run writes `sample_name_map.tsv` listing the original name and its label. A run
stops before starting if two samples would get the same label (e.g. `Site1.A`
and `Site1_A`); rename one of them.

---

## Module Toggles

Enable or disable pipeline modules using the 10 toggles from `config/defaults.yaml`:

```yaml
modules:
  trimming: true
  denoising: true
  clustering: false
  itsx_extraction: false
  classification: true
  classification_engine: "rdp"
  pseudogene_filtering: false
  stats: true
  global_esv: false
  global_otu: false
```

Module data flow:
1. Trimming → Denoising → Classification → Results
2. Optional paths: Clustering (OTU mode), ITSx extraction, Pseudogene filtering
3. Post-results: Global ESV, Global OTU (cross-trial analyses)

---

## Pipeline Settings

```yaml
pipeline:
  parallel_jobs: 4
  output_dir: "COI_results"
```

- `parallel_jobs`: Number of samples processed in parallel (depends on your resources, 1-32 recommended).
- `output_dir`: Optional override for the output directory. Defaults to `{WORKFLOW}_results` (e.g., `ESV_results` or `OTU_results`) if not specified.

---

## Module Parameters

### Trimming

```yaml
trimming:
  read_mode: "paired"
  adapter_source: "file"
  adapters: "tests/adapters_anchored.fasta"
  adapter_csv: ""
  primer: ""
  process_as: "F"
  min_length: 150
  quality_cutoff: "20,20"
  error_rate: 0.1
  min_adapter_overlap: 3
  max_n_bases: 3
  enable_rc: true
```

For read-pairing parameters (quality score, overlap, mismatch, match), configure under `preprocessing:` — see below.

**Adapters from a CSV** (`adapter_source: "csv"`, paired reads only). `adapter_csv`
is a CSV with the columns `SampleID`, `Amplicon`, `Forward` and `Reverse` (as in
`tests/testing_data/SampleIndexSheet.csv`). Each row becomes an anchored linked
adapter `^Forward...reverse-complement(Reverse)$` named `{SampleID}_{Amplicon}`,
with inosine (`I`) replaced by `N`. Every sample's reads are trimmed with all rows,
so dual-indexed samples are separated by the row that matches. The run stops with
an error if the CSV is empty, has no rows, or is missing a column or a value. The
adapter files are written to the output folder (`adapters.fasta` and
`{sample}_adapters.fasta`).

### Preprocessing (read-pairing)

```yaml
preprocessing:
  quality_score: 13
  min_overlap: 25
  max_mismatch: 0.02
  min_match: 0.90
```

This is **not** a module toggle — it is a parameter section for read-pairing quality filtering, consumed by the trimming module's adapter_trimming rule.

| Parameter | Range | Effect |
|-----------|-------|--------|
| `quality_score` | 0-40 | Phred score cutoff for read merging |
| `min_overlap` | 10-100 bp | Minimum read overlap for pairing |
| `max_mismatch` | 0.0-0.5 | Maximum fraction mismatches in overlap |
| `min_match` | 0.0-1.0 | Minimum fraction matching in overlap |

**When to adjust:**
- Lower quality data → decrease `quality_score`
- Shorter amplicons → decrease `min_overlap`

### Denoising

```yaml
denoising:
  pool_samples: true       # Pool all samples (better for rare ESVs)
  min_cluster_size: 8      # Minimum reads per ESV cluster
  threads: 4               # Number of threads
```

| Strategy | When to Use | Pros | Cons |
|----------|--------------|-------|-------|
| `pool_samples: true` | <100 samples, similar libraries | Better rare ESV detection | Slower |
| `pool_samples: false` | >100 samples, diverse libraries | Faster | May miss rare ESVs |

### ITSx Extraction

```yaml
itsx_extraction:
  its_part: "ITS2"
  threads: 4
```

Enable with `modules.itsx_extraction: true`. When active, denoised sequences pass through ITSx to extract the specified ITS region before classification.

### Clustering

```yaml
clustering:
  cluster_id: 0.97
  threads: 4
```

Enable with `modules.clustering: true`. Produces OTU clusters instead of ESVs.

### Classification

```yaml
modules:
  classification: true
  classification_engine: "rdp"

classification:
  rdp:
    memory_gb: 20
    use_custom_classifier: true
    classifier_path: null
    builtin_classifier: "fungallsu"
  sintax:
    db_fasta: null
    randseed: 1
    threads: 4
```

**Confidence values.** `results.csv` and `taxonomy.csv` report every rank with its
confidence: the RDP bootstrap value or the SINTAX confidence. MetaWorks applies no
cutoff, as in v1; apply cutoffs to those columns downstream (for COI, see the
recommended cutoffs for your classifier and query length).
`classification.min_confidence` and `classification.sintax.cutoff` were removed
(#23): neither ever changed the results. A config that still sets them runs, with a
warning.

Note the correct nested paths: `classification.rdp.use_custom_classifier` (not `classification.use_custom_classifier`).

With `use_custom_classifier: false`, `builtin_classifier` selects one of RDP classifier 2.14's built-in models: `16srrna`, `fungallsu`, `fungalits_unite` or `fungalits_warcup`.

**Pseudogene filtering** (`modules.pseudogene_filtering`) only applies to protein-coding markers: `COI`, `rbcL_eukaryota`, `rbcL_landPlant` and `rbcL_diatom`. Enabling it for any other marker is rejected. If `taxon1`/`taxon2` match no classified sequence, the run stops with an error instead of producing empty results.

**Engine selection** (one per run, set via `modules.classification_engine`):
- `"rdp"` — RDP Classifier (default)
- `"sintax"` — VSEARCH SINTAX with output converted to RDP-like table

| Option | When to Use |
|--------|-------------|
| `use_custom_classifier: true` | COI, 12S, rbcL, custom markers |
| `use_custom_classifier: false` | 16S, ITS fungi (built-in classifiers) |

#### Parallel RDP Classification

When using the RDP engine, MetaWorks runs taxonomic assignment through `workflow/scripts/parallel_rdp.py`, a wrapper that parallelises the RDP classifier across multiple JVM processes:

1. The input FASTA is split into *N* chunks (where *N* = the thread count from the active Snakemake profile).
2. Each chunk is dispatched to a separate `rdp_classifier` JVM process via a `ThreadPoolExecutor`.
3. After all chunks finish, results are concatenated into a single `rdp.out.tmp` file.

Two parameters control resource usage:

| Parameter    | Where Set                                      | Default | Effect                    |
|--------------|------------------------------------------------|---------|---------------------------|
| `memory_gb`  | `classification.rdp.memory_gb`                 | 20      | `-Xmx` per JVM            |
| `threads`    | Snakemake profile `set-threads`                | 4       | Number of concurrent JVMs |

**Total JVM memory = `threads x memory_gb`.** With defaults this is 4 x 20 GB = 80 GB.

Memory requirements scale with reference dataset size — larger reference databases need more RAM per JVM. If total memory is constrained on your system, reduce `threads` rather than lowering `memory_gb` below what the reference requires, because an undersized JVM heap can cause classification failures or very slow performance.

Example — reducing to 2 threads on a machine with 48 GB available:

```yaml
# In config/presets/coi.yaml or user overrides
classification:
  rdp:
    memory_gb: 20    # keep 20 GB per JVM for the COI reference
```

Then run Snakemake with `--threads 2` or override via a Snakemake profile:

```yaml
# In workflow/profiles/local/profile.yaml
set-threads:
  taxonomic_assignment: 2
```

#### SINTAX random seed and threads

SINTAX bootstraps random subsets of k-mers, so its calls and confidences depend on
the random seed. vsearch only repeats a result for the same seed when it runs on
one thread, so `classification.sintax.randseed` decides both:

| `randseed` | Seed | Threads | Same input gives the same result? |
|---|---|---|---|
| `1` (default) or any other positive number | fixed | always 1 | yes |
| `0` | random | the `taxonomic_assignment` thread count (see below) | no: calls can change between runs |

`randseed: 0` is faster (on the full BOLD COI database, 269 ESVs took 109 s on 4
threads vs 337 s on one), but its results can't be reproduced. A fixed seed
reproduces results for the same input, settings, database and vsearch version.

**Thread count with `randseed: 0`.** vsearch gets Snakemake's thread count for the
`taxonomic_assignment` rule. The workflow profile that Snakemake always loads,
`workflow/profiles/default/config.yaml`, sets it to `4` under `set-threads`, and
this overrides `classification.sintax.threads`, so **changing
`classification.sintax.threads` currently has no effect**. To use a different
number, change `taxonomic_assignment` under `set-threads` in that profile, or pass
`--set-threads taxonomic_assignment=N` when running Snakemake directly. The thread
count is also capped at Snakemake's `--cores`. With a fixed seed, these settings
are ignored and vsearch runs on one thread.

The vsearch command line, with the seed and thread count used, is recorded in
`logs/classification.log`.

### Pseudogene Filtering

```yaml
pseudogene_filtering:
  method: "hmm"                  # "hmm" or "orf"
  grep_type: 1                   # 1=simple, 2=compound
  taxon1: "-e Arthropoda"        # First grep pattern
  taxon2: "-v Chordata"          # Second grep pattern (compound only; null if unused)
  hmm_profile: "config/hmm/bold.hmm"
  genetic_code: 5                # Genetic code (2 or 5 for COI)
  orf_start_codon: 2
  min_orf_length: 30
  ignore_nested_orfs: true
  strand: "plus"
```

Pseudogene filtering always runs after classification. When `modules.pseudogene_filtering: false`, it passes data through unchanged. When enabled, it applies HMM or ORF filtering to remove putative pseudogenes. Available only for the protein-coding markers COI and rbcL (see above).

| Method | Description | Best For |
|--------|-------------|-----------|
| `hmm` | HMM profile scoring | COI arthropoda, well-curated HMMs |
| `orf` | ORF length filtering | Any protein-coding gene |

**HMM method.** Sequences that pass the taxon filter (`taxon1`/`taxon2`) are
translated, the longest ORF per ESV is scored against `hmm_profile` with
`hmmscan`, and an ESV is kept if its full-sequence bit score lies within
`[Q1 − 1.5·IQR, Q3 + 1.5·IQR]` of all scores (quartiles from
`numpy.percentile`). The test is two-sided, as in MetaWorks v1.13, so unusually
high scores are removed as well as low ones. ESVs without an HMM hit are
removed. `results.csv`, `taxonomy.csv` and `ESV.table` all contain the same ESVs;
`logs/pseudogene/select_hmm_orfs.log` records the bounds and counts. The run
stops with an error if no ORFs are found or `hmmscan` reports no hits.
Currently the test pools all amplicons of a run, which removes most of a longer
amplicon in multi-amplicon runs (#31).

| Genetic Code | Use For |
|-------------|---------|
| `2` | Vertebrate mitochondrial |
| `5` | Invertebrate mitochondrial |

### Output

```yaml
output:
  report_type: 1                 # 1=combined CSV, 2=separate files
  min_abundance: 3                # Reads needed for a sample x ESV entry in results.csv
  include_intermediate: false     # Also keep the unfiltered table and taxonomy
  compress_output: true           # Gzip output files
  html_report: false              # Generate HTML report (not yet implemented)
```

| Type | When to Use | Output |
|------|--------------|--------|
| `1` (combined) | <100 samples | Single CSV with all results |
| `2` (separate) | 100+ samples | Separate ESV.table, taxonomy.csv, sequences.fasta |

**`min_abundance`** (whole number, at least 1; default `3`). `results.csv` has one
row per sample and ESV (or OTU) with at least this many reads in that sample. With
the default, entries with 1 or 2 reads are left out, and an ESV with fewer than 3
reads in every sample doesn't appear in `results.csv` at all. `ESV.table`
(`OTU.table`) and `taxonomy.csv` are not filtered: they keep every ESV and count, so
`results.csv` can list fewer ESVs and reads than the table. The default matches
MetaWorks v1 (`add_abundance_to_rdp_out.plx`). Set `min_abundance: 1` to list every
entry with reads.

**`include_intermediate`** (default `false`). With pseudogene filtering or ITSx on,
`ESV.table` and `taxonomy.csv` only hold the ESVs that passed the filter. Set
`include_intermediate: true` to also keep the versions from before the filter:

| File | Contents |
|------|----------|
| `ESV.unfiltered.table` (`OTU.unfiltered.table` in OTU runs) | Read counts of every ESV (OTU), whether or not it passed the filter |
| `taxonomy.unfiltered.csv` | The taxonomy of every classified ESV (OTU). With ITSx, ESVs without an ITS region aren't classified, so they are only in the table |

The filtered files are the same either way. Without pseudogene filtering or ITSx, the
setting adds nothing, because `ESV.table`/`OTU.table` and `taxonomy.csv` are already
unfiltered. Other intermediate files (trimmed reads before compression, per-sample
tables) are still deleted; run Snakemake with `--notemp` to keep them.

---

## Complete Example

```yaml
# MetaWorks User Configuration

input:
  sample_source: "folder"
  fastq_dir: "data/reads"

modules:
  trimming: true
  denoising: true
  clustering: false
  itsx_extraction: false
  classification: true
  classification_engine: "rdp"
  pseudogene_filtering: true
  stats: true
  global_esv: false
  global_otu: false

preprocessing:
  quality_score: 13
  min_overlap: 25

trimming:
  adapters: "adapters/COI.fasta"
  min_length: 150
  quality_cutoff: "20,20"

denoising:
  pool_samples: true
  min_cluster_size: 8

classification:
  marker: "COI"
  rdp:
    use_custom_classifier: true
    classifier_path: "runtime/classifiers/COI.properties"

pseudogene_filtering:
  method: "hmm"
  taxon1: "-e Arthropoda"
  taxon2: "-v Chordata"
  hmm_profile: "config/hmm/bold.hmm"
  genetic_code: 5

output:
  report_type: 1
  min_abundance: 3
  include_intermediate: false
  compress_output: true
```

---

## Common Use Cases

### Case 1: COI Invertebrates

```yaml
input:
  fastq_dir: "data/reads"

modules:
  pseudogene_filtering: true

classification:
  marker: "COI"
  rdp:
    use_custom_classifier: true
    classifier_path: "runtime/classifiers/COI.properties"

pseudogene_filtering:
  method: "hmm"
  taxon1: "-e Arthropoda"
  taxon2: "-v Chordata"
  hmm_profile: "config/hmm/bold.hmm"
  genetic_code: 5
```

Or simply use the `coi` profile and override just the input directory.

### Case 2: COI Vertebrates

```yaml
input:
  fastq_dir: "data/reads"

classification:
  marker: "COI"
  rdp:
    use_custom_classifier: true
    classifier_path: "runtime/classifiers/COI_vertebrates.properties"

pseudogene_filtering:
  method: "hmm"
  taxon1: "-e Chordata"
  genetic_code: 2
```

Or use the `coi_vertebrate` profile.

### Case 3: ITS Fungi with ITSx

```yaml
input:
  fastq_dir: "data/reads"

modules:
  itsx_extraction: true
  classification_engine: "rdp"

itsx_extraction:
  its_part: "ITS2"

classification:
  rdp:
    use_custom_classifier: false
    builtin_classifier: "fungalits_unite"
```

Or use the `its` profile (which may already include ITSx settings).

### Case 4: Large Dataset (100+ Samples)

```yaml
input:
  fastq_dir: "data/large_dataset"

pipeline:
  parallel_jobs: 8

denoising:
  pool_samples: false

output:
  report_type: 2
```

### Case 5: Low Quality Data

```yaml
preprocessing:
  quality_score: 10

trimming:
  quality_cutoff: "15,15"
  min_length: 100

denoising:
  min_cluster_size: 4
```
