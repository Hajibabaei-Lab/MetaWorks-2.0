# MetaWorks test data

A small COI metabarcoding dataset for checking that MetaWorks runs end to end.
It is bundled with the repository and with the backend container image
(`/MetaWorks/tests/testing_data`).

## Files

| File | Description |
|---|---|
| `COI-1-2-BR5-F230R_S14_L001_R1_001.fastq.gz` | Illumina MiSeq forward reads (168,962 reads) |
| `COI-1-2-BR5-F230R_S14_L001_R2_001.fastq.gz` | Illumina MiSeq reverse reads |
| `SampleIndexSheet.csv` | Example sample sheet for CSV adapter mode |
| `user_config.yaml` | Self-contained smoke-test configuration |
| `sintax_test_db.fasta` | Synthetic SINTAX database for the SINTAX end-to-end test (see below) |
| `make_sintax_test_db.py` | Script that made `sintax_test_db.fasta` |

The anchored adapter/primer file used with this data is `tests/adapters_anchored.fasta`
(BR5, MLJG and F230R COI primer pairs).

## Source

The reads are a reduced subset of COI sequencing data from the
Biomonitoring 2.0 Refined study. The complete raw data are deposited in the
NCBI Sequence Read Archive under BioProject
[PRJNA1201794](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1201794).

If you use these data, cite the study:

> Riley, A. C., Wright, M., Porter, T. M., Maitland, V. C., Baird, D. J., & Hajibabaei, M. (2025).
> Biomonitoring 2.0 Refined: observing local change through metaphylogeography using a
> community-based eDNA metabarcoding monitoring network. *BMC Biology*, 23, 187.
> https://doi.org/10.1186/s12915-025-02284-x

## Usage

From the repository root:

```bash
snakemake --snakefile workflow/Snakefile --configfile tests/testing_data/user_config.yaml --cores 2
```

In the web UI or API, set the input directory to `/MetaWorks/tests/testing_data`
(inside the container) and, if needed, the adapter override:

```json
{"trimming": {"adapters": "/MetaWorks/tests/adapters_anchored.fasta"}}
```

The smoke-test configuration uses RDP's built-in `fungallsu` classifier so no
classifier download is needed. Its taxonomic assignments are not meaningful for
COI; use a COI classifier for real analyses.

`tests/test_e2e.py` runs several configurations on these reads; their expected
outputs are in `tests/expected/<configuration>/`.

`sintax_test_db.fasta` is a **synthetic** SINTAX database for the SINTAX
end-to-end test, made with `make_sintax_test_db.py` from the ESVs of a COI run
of these reads. Its taxonomy is made up and built to make SINTAX's bootstrap
uncertain, so that a run without a fixed seed gives different results (#22).
