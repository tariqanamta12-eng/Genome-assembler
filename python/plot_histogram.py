#!/usr/bin/env python3
"""Plot kmer_histogram.tsv (written by the assembler) as a PNG.

Usage: python3 python/plot_histogram.py [kmer_histogram.tsv] [kmer_histogram.png]
"""
import sys

import matplotlib
matplotlib.use("Agg")  # draw to a file, no screen needed
import matplotlib.pyplot as plt

tsv = sys.argv[1] if len(sys.argv) > 1 else "kmer_histogram.tsv"
png = sys.argv[2] if len(sys.argv) > 2 else "kmer_histogram.png"

counts, numbers = [], []
with open(tsv) as f:
    next(f)  # skip header line
    for line in f:
        c, n = line.split()
        counts.append(int(c))
        numbers.append(int(n))

plt.figure(figsize=(8, 4))
plt.bar(counts, numbers)
plt.yscale("log")
plt.xlabel("Times a k-mer was seen")
plt.ylabel("Number of distinct k-mers (log scale)")
plt.title("K-mer coverage histogram")
plt.tight_layout()
plt.savefig(png, dpi=150)
print("Saved", png)