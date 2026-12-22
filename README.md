# GWAS Training

Genome-Wide Association Study (GWAS) Nextflow pipeline using PLINK2.
Used by the [AfriGen-D FedImpute](https://fedimpute.afrigen-d.org) platform
as an optional post-imputation analysis workflow.

## What it does

- Converts VCF → PLINK binary (BED/BIM/FAM)
- Quality control: MAF, missingness (sample + variant), HWE
- Population stratification check: PCA + plots
- Phenotype + covariate matching against FAM sample IDs
- Association analysis (PLINK2 `--glm firth`)
- Optional R² comparison between typed vs imputed variants

## Running

You need [Nextflow](https://www.nextflow.io/) (tested with 25.04.8) and Docker or
Singularity. All tools run in containers.

```bash
nextflow run main.nf -profile docker \
    --genotype my_data.vcf.gz \
    --phenotype phenotype.txt \
    --covariate covariates.txt \
    --outdir results
```

### Try it on simulated data

No real genotypes are needed. This writes 200 simulated people, with one variant
on chromosome 1 that affects the trait, then runs the whole pipeline:

```bash
python3 tests/make_test_data.py test-data
```

```bash
nextflow run main.nf -profile docker --genotype "$PWD/test-data/chr1.vcf.gz" --phenotype "$PWD/test-data/phenotype.txt" --outdir results
```

### Input files

The phenotype file is a text table separated by tabs or spaces. The first line
names the columns, and the sample IDs must match the VCF:

```text
FID     IID     B1
SIM001  SIM001  1
SIM002  SIM002  2
```

For case/control traits use `1` for control and `2` for case. The covariate file
has the same first two columns, followed by one column per covariate.

PCA needs at least 50 samples; with fewer, PLINK 2 stops with an error.

### Comparing typed and imputed variants

This second entry point takes an imputed VCF with `INFO/R2`, `INFO/TYPED` and
`FORMAT/DS`, and compares association results across three variant sets:

```bash
nextflow run main.nf -entry imputation_comparison -profile docker --imputed_vcf imputed.vcf.gz --phenotype phenotype.txt --outdir results
```

All parameters and their defaults are in `nextflow.config`.

## Structured errors

On failure the pipeline writes `fedimpute_error.json` under the output
directory's `logs/` subdirectory, in the format documented in the
[FedImpute error schema](https://github.com/mamanambiya/federated-imputation-system/blob/microservices-migration/docs/PIPELINE_ERROR_SCHEMA.md).
Codes emitted:

- `PHENOTYPE_MISMATCH` — phenotype file sample IDs don't match the VCF
- `PIPELINE_COMPILATION_ERROR` — Groovy / Nextflow compilation failure
- `PIPELINE_FAILED` — generic fallback for any other uncaught crash

FedImpute parses this file and surfaces remediation hints in the UI.

## Dockstore

This workflow is registered on Dockstore under the AfriGen-D organisation:
<https://dockstore.org/organizations/afrigend>.

## License

MIT — see `LICENSE`.
