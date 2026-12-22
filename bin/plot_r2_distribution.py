#!/usr/bin/env python3
"""Histogram of imputation R2 values, one value per line."""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("r2_file")
    p.add_argument("-o", "--output", default="r2_distribution.png")
    p.add_argument("-t", "--threshold", type=float, default=0.3)
    args = p.parse_args()

    with open(args.r2_file) as fh:
        # bcftools writes "." for variants without an R2
        values = [float(v) for v in (line.strip() for line in fh) if v not in ("", ".")]
    if not values:
        raise SystemExit(f"ERROR: no R2 values in {args.r2_file}; is INFO/R2 present?")

    kept = sum(v > args.threshold for v in values)
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.hist(values, bins=50, range=(0, 1), color="#1a6e1a")
    ax.axvline(args.threshold, color="#cc0000", lw=1)
    ax.set_xlabel("Imputation R2")
    ax.set_ylabel("Variants")
    ax.set_title(f"{kept} of {len(values)} variants above R2 {args.threshold}")
    fig.savefig(args.output, dpi=150)


if __name__ == "__main__":
    main()
