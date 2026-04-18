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

```bash
nextflow run main.nf -profile docker \
    --genotype /path/to/chr*.vcf.gz \
    --phenotype /path/to/phenotype.txt \
    --covariate /path/to/covariates.txt \
    --outdir results
```

Parameter reference lives in `main.nf` under the `params` block and the
`log.info` banner at the top of the `workflow` definition.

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
