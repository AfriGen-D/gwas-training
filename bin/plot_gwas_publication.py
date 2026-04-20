#!/usr/bin/env python3
"""Publication-quality Manhattan + QQ + lambda using gwaslab.

Companion to plot_gwas.py (custom matplotlib). This script uses the
gwaslab package to produce:
  - manhattan_plot.png      Cumulative-position Manhattan with chromosome
                            alternating colors and significant-variant
                            annotation
  - qq_plot.png             Observed vs expected -log10(p) with the
                            genomic inflation factor (lambda) overlaid
  - publication_combined.png  Side-by-side panel for figures
  - lambda.txt              Numeric lambda value (for downstream parsing)

Input: a single GWAS summary-stat file. Format auto-detected via gwaslab
       (PLINK2 .glm.firth / .glm.linear / .glm.logistic, REGENIE, BOLT,
       SAIGE, fastGWA, GWAS-VCF). Override with --format if detection
       picks the wrong one.
"""

import argparse
import sys


def main():
    p = argparse.ArgumentParser()
    p.add_argument("gwas_results",
                   help="GWAS summary-stat file (PLINK2/REGENIE/etc.)")
    p.add_argument("-o", "--outdir", default=".",
                   help="Output directory (default: current dir)")
    p.add_argument("-f", "--format", default="plink2",
                   help="Sumstats format: plink2 / regenie / saige / "
                        "bolt_lmm / fastgwa / gwas_vcf (default: plink2)")
    p.add_argument("--sig", type=float, default=5e-8,
                   help="Genome-wide significance threshold (default: 5e-8)")
    p.add_argument("--anno", default="True", choices=["True", "False"],
                   help="Annotate significant peaks (default: True)")
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("--title", default="GWAS")
    args = p.parse_args()

    # Import lazily so the rest of the pipeline doesn't pay the gwaslab
    # startup cost (~3-5s) when this module isn't being invoked.
    try:
        import gwaslab as gl
    except ImportError:
        sys.exit("ERROR: gwaslab is required. Install with: pip install gwaslab")

    import os
    os.makedirs(args.outdir, exist_ok=True)

    print(f"Loading sumstats from {args.gwas_results} (format={args.format}) ...")
    sumstats = gl.Sumstats(args.gwas_results, fmt=args.format)
    print(f"Loaded {len(sumstats.data):,} variants")

    anno_flag = (args.anno == "True")

    # 1. Manhattan plot
    print("Generating Manhattan plot ...")
    sumstats.plot_mqq(
        mode="m",
        title=f"{args.title} - Manhattan",
        anno=anno_flag,
        sig_level=args.sig,
        save=os.path.join(args.outdir, "manhattan_plot.png"),
        save_args={"dpi": args.dpi},   # gwaslab adds bbox_inches="tight" itself
    )

    # 2. QQ plot (lambda is computed and shown automatically by gwaslab)
    print("Generating QQ plot ...")
    sumstats.plot_mqq(
        mode="qq",
        title=f"{args.title} - QQ",
        save=os.path.join(args.outdir, "qq_plot.png"),
        save_args={"dpi": args.dpi},   # gwaslab adds bbox_inches="tight" itself
    )

    # 3. Combined publication figure
    print("Generating combined figure ...")
    sumstats.plot_mqq(
        mode="mqq",
        title=f"{args.title} - Manhattan + QQ",
        anno=anno_flag,
        sig_level=args.sig,
        save=os.path.join(args.outdir, "publication_combined.png"),
        save_args={"dpi": args.dpi},   # gwaslab adds bbox_inches="tight" itself
    )

    # 4. Lambda (genomic inflation factor) -- gwaslab computes it; persist
    # to a small file so downstream consumers can parse it without re-loading.
    lambda_val = None
    try:
        lambda_val = sumstats.get_lambda()
    except Exception:
        # Older gwaslab versions don't have get_lambda(); fall back to manual
        from scipy.stats import chi2
        import numpy as np
        chisq = chi2.ppf(1 - sumstats.data["P"].astype(float), df=1)
        lambda_val = float(np.median(chisq) / chi2.ppf(0.5, df=1))

    interpretation = (
        "perfect (no inflation)" if lambda_val < 1.02 else
        "acceptable" if lambda_val < 1.05 else
        "minor inflation -- investigate" if lambda_val < 1.10 else
        "significant inflation -- check population stratification / relatedness"
    )
    with open(os.path.join(args.outdir, "lambda.txt"), "w") as fh:
        fh.write(f"Lambda (genomic inflation factor): {lambda_val:.4f}\n")
        fh.write(f"Interpretation: {interpretation}\n")
        fh.write(f"Variants analysed: {len(sumstats.data):,}\n")

    print(f"\nLambda = {lambda_val:.4f} ({interpretation})")
    print("Done.")


if __name__ == "__main__":
    main()
