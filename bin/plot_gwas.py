#!/usr/bin/env python3
"""Manhattan and QQ plots from a PLINK 2 --glm result file."""
import argparse
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SIGNIFICANCE = 5e-8


def chrom_key(chrom):
    name = chrom[3:] if chrom.lower().startswith("chr") else chrom
    return (0, int(name), "") if name.isdigit() else (1, 0, name)


def read_results(path):
    """Return (chromosome, position, p) for every tested variant."""
    with open(path) as fh:
        header = fh.readline().lstrip("#").split()
        chrom, pos, pval = (header.index(c) for c in ("CHROM", "POS", "P"))
        test = header.index("TEST") if "TEST" in header else None
        rows = []
        for line in fh:
            f = line.split()
            # Covariate rows share the file; keep the variant's own effect
            if test is not None and f[test] != "ADD":
                continue
            if f[pval] == "NA" or float(f[pval]) <= 0:
                continue
            rows.append((f[chrom], int(f[pos]), float(f[pval])))
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results")
    p.add_argument("-o", "--outdir", default=".")
    p.add_argument("-p", "--prefix", default="gwas")
    args = p.parse_args()

    rows = sorted(read_results(args.results), key=lambda r: (chrom_key(r[0]), r[1]))
    if not rows:
        raise SystemExit(f"ERROR: no variant in {args.results} has a p-value")

    fig, ax = plt.subplots(figsize=(12, 5))
    offset, ticks, labels = 0, [], []
    for i, chrom in enumerate(sorted({r[0] for r in rows}, key=chrom_key)):
        sub = [r for r in rows if r[0] == chrom]
        xs = [offset + r[1] for r in sub]
        ax.scatter(xs, [-math.log10(r[2]) for r in sub], s=6,
                   color=("#1a6e1a", "#888888")[i % 2])
        ticks.append((xs[0] + xs[-1]) / 2)
        labels.append(chrom)
        offset = xs[-1]
    ax.axhline(-math.log10(SIGNIFICANCE), color="#cc0000", lw=0.8)
    ax.set_xticks(ticks, labels)
    ax.set_xlabel("Chromosome")
    ax.set_ylabel("-log10(p)")
    fig.savefig(os.path.join(args.outdir, f"{args.prefix}_manhattan.png"), dpi=150)
    plt.close(fig)

    observed = sorted((-math.log10(r[2]) for r in rows), reverse=True)
    expected = [-math.log10((i + 0.5) / len(observed)) for i in range(len(observed))]
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.scatter(expected, observed, s=6, color="#1a6e1a")
    ax.plot([0, expected[0]], [0, expected[0]], color="#cc0000", lw=0.8)
    ax.set_xlabel("Expected -log10(p)")
    ax.set_ylabel("Observed -log10(p)")
    fig.savefig(os.path.join(args.outdir, f"{args.prefix}_qq.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
