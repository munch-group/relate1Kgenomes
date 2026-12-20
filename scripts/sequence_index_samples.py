"""
Relate poplabels and the related samples from 1000 Genomes sequence indexes.

usage: python sequence_index_samples.py UNRELATED_INDEX RELATED_INDEX POPLABELS RELATED

The indexes have one line per sequencing run, with the sample in column 10
and its population in column 11; lines starting with # are comments.
POPLABELS gets every sample of both (header 'sample population group sex';
group is the population, sex NA: the relate module writes ploidy there
itself). RELATED gets the samples of RELATED_INDEX, one per line.
"""

import sys


def samples(path):
    pops = {}
    with open(path) as f:
        for n, line in enumerate(f, 1):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 11:
                sys.exit(f"{path}:{n}: expected at least 11 tab-separated columns")
            sample, pop = fields[9].strip(), fields[10].strip()
            if pops.setdefault(sample, pop) != pop:
                sys.exit(f"{path}:{n}: {sample} is in both {pops[sample]} and {pop}")
            pops[sample] = pop
    if not pops:
        sys.exit(f"{path}: no samples")
    return pops


def main(unrelated, related, poplabels, related_out):
    a, b = samples(unrelated), samples(related)
    both = {**a, **b}
    with open(poplabels, "w") as f:
        print("sample population group sex", file=f)
        for sample, pop in both.items():
            print(sample, pop, pop, "NA", file=f)
    with open(related_out, "w") as f:
        for sample in b:
            print(sample, file=f)


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(*sys.argv[1:])
