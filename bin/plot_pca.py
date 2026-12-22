#!/usr/bin/env python3
"""PC1 vs PC2 scatter and scree plot from PLINK 2 --pca output."""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("eigenvec")
    p.add_argument("eigenval")
    p.add_argument("-o", "--outdir", default=".")
    p.add_argument("-p", "--prefix", default="pca")
    args = p.parse_args()

    with open(args.eigenvec) as fh:
        header = fh.readline().lstrip("#").split()
        rows = [line.split() for line in fh if line.strip()]
    with open(args.eigenval) as fh:
        values = [float(line) for line in fh if line.strip()]
    pc1, pc2 = header.index("PC1"), header.index("PC2")

    fig, ax = plt.subplots(figsize=(7, 6))
    ax.scatter([float(r[pc1]) for r in rows], [float(r[pc2]) for r in rows], s=12)
    ax.set_xlabel("PC1")
    ax.set_ylabel("PC2")
    ax.set_title(f"Principal components ({len(rows)} samples)")
    fig.savefig(os.path.join(args.outdir, f"{args.prefix}_scatter.png"), dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(range(1, len(values) + 1), values, marker="o")
    ax.set_xlabel("Principal component")
    ax.set_ylabel("Eigenvalue")
    ax.set_title("Scree plot")
    fig.savefig(os.path.join(args.outdir, f"{args.prefix}_scree.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
