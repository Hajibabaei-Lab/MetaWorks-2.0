# Snapshots for `tests/test_e2e.py`

One folder per end-to-end configuration, holding its table (`ESV.table` or
`OTU.table`), `taxonomy.csv` and `results.csv`. A snapshot shows that output has
not changed; it does not show that the output is correct (that is what the
reproducibility and consistency checks in `test_e2e.py` are for).

When a change is meant to alter results, regenerate the snapshots with
`METAWORKS_UPDATE_EXPECTED=1 make test-e2e`, explain each difference in the pull
request and in `CHANGELOG.md` (**Results changes**), and add a line below.

| Date | Change | Configurations |
|---|---|---|
| 2026-12-21 | Created from `main` at `42ae0a0` (v2.1.0 + #25). `coi_esv_hmm` still has the #28 bug; `coi_esv_sintax` (#22) and `coi_esv_csv` (#26) have no snapshot until their fixes. | `coi_esv`, `coi_esv_hmm`, `coi_otu` |
| 2026-12-21 | #28: HMM pseudogene filtering builds all outputs from one passed-ORF set. 82 ESVs (the HMM-score outliers) leave `ESV.table` and `taxonomy.csv`; `results.csv` is unchanged. | `coi_esv_hmm` |
| 2026-12-21 | #22: SINTAX uses a fixed seed (`randseed: 1`) on one thread, so its output can be snapshotted. | `coi_esv_sintax` (new) |
| 2026-12-21 | #26: CSV adapter mode works, so it has a snapshot. Its reads are a generated pool of two tagged specimens (`tests/testing_data/make_tagged_reads.py`). | `coi_esv_csv` (new) |
| 2026-12-22 | #24: `coi_esv_csv` sets `output.min_abundance: 2`, so `results.csv` gains the two 2-read entries (Zotu2 in each specimen); 1-read entries stay out. The pipeline default (3) is unchanged. | `coi_esv_csv` |
