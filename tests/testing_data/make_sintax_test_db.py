"""Make the synthetic SINTAX database used by the SINTAX end-to-end test.

The database is not biologically meaningful. It is built so that SINTAX's
bootstrap is uncertain: each of the first 60 ESVs found in the bundled test data
gets two references, each with about 4% of positions mutated, labelled as two
different genera of the same family. SINTAX then splits its bootstrap votes
between the two genera, so a run without a fixed seed gives different
confidences, and often different calls, each time (#22).

Usage (from the repository root, on the ESVs of a COI run of tests/testing_data):

    python tests/testing_data/make_sintax_test_db.py results/cat.denoised.nonchimeras \
        > tests/testing_data/sintax_test_db.fasta
"""

import random
import sys

N_ESVS = 60
MUTATION_RATE = 0.04
SEED = 22


def read_fasta(path):
    name, seq = None, []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split(";")[0], []
            elif line:
                seq.append(line)
    if name:
        yield name, "".join(seq)


def mutate(rng, seq):
    bases = list(seq.upper())
    for i in rng.sample(range(len(bases)), round(len(bases) * MUTATION_RATE)):
        bases[i] = rng.choice([b for b in "ACGT" if b != bases[i]])
    return "".join(bases)


def main(path):
    rng = random.Random(SEED)
    for i, (name, seq) in enumerate(read_fasta(path)):
        if i == N_ESVS:
            break
        family = f"Fam{i + 1}"
        for genus in ("A", "B"):
            print(
                f">ref{i + 1}{genus};tax=d:Animalia,p:Arthropoda,c:Insecta,o:Ord{i % 5 + 1},"
                f"f:{family},g:{family}{genus},s:{family}{genus}_sp"
            )
            print(mutate(rng, seq))


if __name__ == "__main__":
    main(sys.argv[1])
