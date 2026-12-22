#!/usr/bin/env python3
"""Write a small, entirely simulated data set for running the pipeline.

No real people or genotypes: every value comes from a seeded random generator.
One variant on chromosome 1 is given a real effect, so it should stand out.
"""
import gzip
import random
import sys
from pathlib import Path

SAMPLES = 200
VARIANTS = 400
CAUSAL = 100


def main(outdir):
    rng = random.Random(1)
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    ids = [f"SIM{i:03d}" for i in range(1, SAMPLES + 1)]
    causal_dosage = []

    for chrom in (1, 2):
        with gzip.open(out / f"chr{chrom}.vcf.gz", "wt") as vcf:
            vcf.write("##fileformat=VCFv4.2\n"
                      f"##contig=<ID={chrom}>\n"
                      '##INFO=<ID=R2,Number=1,Type=Float,Description="Imputation R2">\n'
                      '##INFO=<ID=TYPED,Number=0,Type=Flag,Description="Genotyped">\n'
                      '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                      '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">\n'
                      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                      + "\t".join(ids) + "\n")
            for v in range(VARIANTS):
                freq = rng.uniform(0.15, 0.5)
                geno = [(rng.random() < freq) + (rng.random() < freq) for _ in ids]
                if chrom == 1 and v == CAUSAL:
                    causal_dosage = geno
                typed = v % 2 == 0
                info = f"R2={1.0 if typed else rng.random():.3f}" + (";TYPED" if typed else "")
                calls = "\t".join(f"{('0|0', '0|1', '1|1')[g]}:{g}" for g in geno)
                vcf.write(f"{chrom}\t{(v + 1) * 1000}\trs{chrom}_{v}\tA\tG\t.\tPASS\t"
                          f"{info}\tGT:DS\t{calls}\n")

    with open(out / "phenotype.txt", "w") as pheno, open(out / "covariate.txt", "w") as covar:
        pheno.write("FID\tIID\tB1\tQT\n")
        covar.write("FID\tIID\tAGE\tSEX\n")
        for sample, dose in zip(ids, causal_dosage):
            score = 1.2 * (dose - 0.7) + rng.gauss(0, 1)
            pheno.write(f"{sample}\t{sample}\t{2 if score > 0 else 1}\t{score:.3f}\n")
            covar.write(f"{sample}\t{sample}\t{rng.randint(20, 70)}\t{rng.randint(1, 2)}\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "test-data")
