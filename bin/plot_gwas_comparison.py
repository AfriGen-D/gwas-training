#!/usr/bin/env python3
"""Stacked Manhattan plots: typed only, all imputed, R2-filtered imputed."""
import argparse
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def chrom_key(chrom):
    name = chrom[3:] if chrom.lower().startswith("chr") else chrom
    return (0, int(name), "") if name.isdigit() else (1, 0, name)


def read_results(path):
    with open(path) as fh:
        header = fh.readline().lstrip("#").split()
        chrom, pos, pval = (header.index(c) for c in ("CHROM", "POS", "P"))
        test = header.index("TEST") if "TEST" in header else None
        rows = []
        for line in fh:
            f = line.split()
            if test is not None and f[test] != "ADD":
                continue
            if f[pval] == "NA" or float(f[pval]) <= 0:
                continue
            rows.append((f[chrom], int(f[pos]), float(f[pval])))
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--typed", required=True)
    p.add_argument("--raw", required=True)
    p.add_argument("--qc", required=True)
    p.add_argument("--sig-level", type=float, default=5e-8)
    p.add_argument("-o", "--output", default="gwas_comparison.png")
    args = p.parse_args()

    sets = [("Typed variants only", read_results(args.typed)),
            ("All imputed variants", read_results(args.raw)),
            ("Imputed, R2 filtered", read_results(args.qc))]

    # One shared x axis so the same position lines up in all three panels
    last = {}
    for _, rows in sets:
        for chrom, pos, _p in rows:
            last[chrom] = max(pos, last.get(chrom, 0))
    offsets, total = {}, 0
    for chrom in sorted(last, key=chrom_key):
        offsets[chrom] = total
        total += last[chrom]

    fig, axes = plt.subplots(3, 1, figsize=(12, 10), sharex=True, sharey=True)
    for ax, (title, rows) in zip(axes, sets):
        ax.scatter([offsets[c] + pos for c, pos, _p in rows],
                   [-math.log10(pv) for _c, _pos, pv in rows], s=6, color="#1a6e1a")
        ax.axhline(-math.log10(args.sig_level), color="#cc0000", lw=0.8)
        ax.set_title(f"{title} ({len(rows)} tested)")
        ax.set_ylabel("-log10(p)")
    axes[-1].set_xticks([offsets[c] + last[c] / 2 for c in offsets], list(offsets))
    axes[-1].set_xlabel("Chromosome")
    fig.tight_layout()
    fig.savefig(args.output, dpi=150)


if __name__ == "__main__":
    main()
