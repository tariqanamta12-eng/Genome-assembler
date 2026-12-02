#!/usr/bin/env python3
"""Check assembled contigs against the true genome.

Usage: python3 python/check_contigs.py contigs.fasta data/genome.fa [--circular]

A contig counts as correct if it appears in the genome exactly, on either
strand. Add --circular for circular genomes such as phiX174.
"""
import sys

COMP = str.maketrans("ACGT", "TGCA")


def read_fasta(path):
    records, name, parts = [], None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(parts).upper()))
                name, parts = line[1:].split()[0], []
            elif line:
                parts.append(line)
    if name is not None:
        records.append((name, "".join(parts).upper()))
    return records


def revcomp(s):
    return s.translate(COMP)[::-1]


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    contigs = read_fasta(sys.argv[1])
    genome = "".join(seq for _, seq in read_fasta(sys.argv[2]))
    search = genome + genome if "--circular" in sys.argv else genome

    covered = bytearray(len(genome))
    exact, total_len, exact_len = 0, 0, 0
    for name, seq in contigs:
        total_len += len(seq)
        for strand in (seq, revcomp(seq)):
            pos = search.find(strand)
            if pos != -1:
                exact += 1
                exact_len += len(seq)
                for i in range(pos, pos + len(seq)):
                    covered[i % len(genome)] = 1
                break
        else:
            print(f"  {name}: NOT found exactly in the genome (length {len(seq)})")

    print(f"Contigs               : {len(contigs)}")
    print(f"Exact matches         : {exact} / {len(contigs)}")
    print(f"Total contig length   : {total_len} bp")
    print(f"Genome length         : {len(genome)} bp")
    print(f"Genome covered        : {100 * sum(covered) / len(genome):.1f} %")


main()