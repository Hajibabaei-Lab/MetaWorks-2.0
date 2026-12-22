# VSEARCH SINTAX classification backend
#
# Produces MetaWorks' RDP-like `rdp.out.tmp` so downstream modules (pseudogene, results)
# continue to work unchanged.
# Uses shared helpers from rules/common.smk.
# CLASSIFICATION_CONFIG is set by the parent classifier.smk.

SINTAX_CONFIG = CLASSIFICATION_CONFIG.get("sintax", {}) if isinstance(CLASSIFICATION_CONFIG.get("sintax", {}), dict) else {}

db_fasta = SINTAX_CONFIG.get("db_fasta")
if not db_fasta:
    raise ValueError(
        "modules.classification_engine is 'sintax' but classification.sintax.db_fasta is not set"
    )

cutoff = SINTAX_CONFIG.get("cutoff")
if cutoff is None:
    cutoff = CLASSIFICATION_CONFIG.get("min_confidence", 0.8)

# SINTAX bootstraps random k-mer subsets, so results depend on the random seed.
# vsearch only repeats results for a fixed seed on one thread (#22), so a non-zero
# seed runs vsearch single-threaded; randseed: 0 uses a random seed and the job's
# threads. The thread count is set in params because the default workflow profile's
# set-threads (taxonomic_assignment: 4, shared with RDP) overrides the rule's `threads`.
randseed = SINTAX_CONFIG.get("randseed", 1)
if isinstance(randseed, bool) or not isinstance(randseed, int) or randseed < 0:
    raise ValueError(
        f"classification.sintax.randseed must be a whole number >= 0, got {randseed!r} "
        "(0 = random seed, results not reproducible)"
    )
threads = int(SINTAX_CONFIG.get("threads", 4))
strand = SINTAX_CONFIG.get("strand", "both")


rule taxonomic_assignment:
    input:
        get_sequences_input(config)
    output:
        raw = temp(config["pipeline"]["output_dir"] + "/sintax.out.tmp"),
        rdp = config["pipeline"]["output_dir"] + "/rdp.out.tmp"
    threads: 1 if randseed else threads
    log:
        config["pipeline"]["output_dir"] + "/logs/classification.log"
    params:
        db = db_fasta,
        cutoff = cutoff,
        randseed = randseed,
        vsearch_threads = lambda wc, threads: 1 if randseed else threads,
        strand = strand,
        marker = lambda wc: CLASSIFICATION_CONFIG.get("marker", "COI"),
    shell:
        r"""
        set -euo pipefail
        vsearch \
            --sintax {input} \
            --db {params.db} \
            --tabbedout {output.raw} \
            --sintax_cutoff {params.cutoff} \
            --strand {params.strand} \
            --randseed {params.randseed} \
            --threads {params.vsearch_threads} \
            --log {log}

        python3 workflow/scripts/sintax_to_rdp_out.py \
            --input {output.raw} \
            --marker {params.marker} \
            --output {output.rdp}
        """
