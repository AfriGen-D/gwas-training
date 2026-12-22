#!/usr/bin/env nextflow

import groovy.json.JsonOutput

/*
 * GWAS workflow using PLINK2
 */

// Emit a structured error descriptor to ${params.outdir}/logs/fedimpute_error.json
// (see FedImpute's docs/PIPELINE_ERROR_SCHEMA.md). Best-effort; any IO
// failure is logged but does not throw. Writes to both the run-local logs
// dir and the published outputDir so the WES outputs endpoint serves a
// fresh copy on retries (instead of a stale one from a prior attempt).
def writeStructuredErrorPayload(Map err) {
    try {
        def payload = [version: "1"] + err
        def json = JsonOutput.prettyPrint(JsonOutput.toJson(payload))
        def targets = []
        if (params.outdir) targets << file("${params.outdir}/logs")
        targets << file("logs")  // run-local fallback
        targets.unique { it.toString() }.each { dir ->
            try {
                dir.mkdirs()
                file("${dir}/fedimpute_error.json").text = json
            } catch (Exception ignored) { /* best-effort */ }
        }
    } catch (Exception e) {
        log.warn "Failed to write fedimpute_error.json: ${e.message}"
    }
}

workflow {
    // Print workflow parameters
    log.info """

        How to run this workflow:
        ------------------------
        run nextflow run main.nf -profile docker -resume

        GWAS Workflow
        =============
        genotype: ${params.genotype}
        principal components as covariates: ${params.pcs_as_covariates}
        phenotype: ${params.phenotype}
        covariates: ${params.covariate ?: 'None'}
        output directory: ${params.outdir}

        QC Parameters:
        -------------
        MAF threshold: ${params.maf}
        Missingness threshold: ${params.mind}
        Genotype missingness threshold: ${params.geno}
        HWE threshold: ${params.hwe}

        Analysis Parameters:
        ------------------
        Covariate columns: ${params.covariate_cols ?: 'all'}
        Phenotype column: ${params.phenotype_col}
        Threads: ${params.threads}
    """

    // Validate required inputs upfront so the user gets a clear error
    // instead of an opaque "tail: cannot open ..." 4 stages later.
    if (!params.genotype) {
        exit 1, "ERROR: --genotype is required (path to a .vcf.gz file)"
    }
    if (!params.phenotype) {
        exit 1, "ERROR: --phenotype is required (path to a phenotype file). Upload one via the FedImpute 'Phenotype file' field."
    }
    if (!file(params.phenotype).exists()) {
        exit 1, "ERROR: phenotype file not found: ${params.phenotype}\n" +
                "       Expected an absolute path to an uploaded file. " +
                "Tab-separated, header 'FID IID <phenotype_col>', " +
                "phenotype values 0/1 for case/control or numeric for quantitative."
    }
    if (params.covariate && !file(params.covariate).exists()) {
        exit 1, "ERROR: covariate file not found: ${params.covariate}"
    }

    // Define input channels. Pass files as file objects so Nextflow STAGES them
    // into each process's work dir. The phenotype is a value channel so it can
    // be read by every task, not only the first one.
    // A glob such as chr*.vcf.gz is joined into one file first, so that QC, PCA
    // and association run once over every chromosome
    vcfs = files(params.genotype, checkIfExists: true)
        .sort { it.name.replaceAll(/\d+/) { digits -> digits.padLeft(6, '0') } }
    genotype_ch  = vcfs.size() > 1 ? MERGE_VCFS(Channel.value(vcfs)) : Channel.value(vcfs[0])
    match_script_ch = Channel.value(file("${projectDir}/bin/match_samples.awk", checkIfExists: true))
    phenotype_ch = Channel.value(file(params.phenotype, checkIfExists: true))

    // Convert VCF to PLINK format
    vcf_to_bed_ch = VCF_TO_PLINK(genotype_ch)

    // Quality control steps
    qc_ch = PLINK_QC(vcf_to_bed_ch, params.maf, params.mind, params.geno)
    hwe_ch = PLINK_HWE(qc_ch, params.hwe)

    // Run PCA analysis
    pca_out = PCA_ANALYSIS(hwe_ch)

    // Generate PCA plots
    pca_plot_script_ch = Channel.value(file("${projectDir}/bin/plot_pca.py", checkIfExists: true))
    PLOT_PCA(pca_out.eigenvec, pca_out.eigenval, pca_plot_script_ch)

    // Create updated phenotype file with matching sample IDs
    phenotype_updated_ch = UPDATE_PHENOTYPE(hwe_ch, phenotype_ch, match_script_ch)

    // Covariates: the user's file plus the first principal components, which
    // correct for population structure
    if (params.covariate || params.pcs_as_covariates > 0) {
        covariate_ch = params.covariate ? Channel.value(file(params.covariate, checkIfExists: true)) : Channel.value([])
        covariate_updated_ch = UPDATE_COVARIATE(hwe_ch, covariate_ch, pca_out.eigenvec, match_script_ch)
        gwas_out = PLINK2_GWAS(hwe_ch, phenotype_updated_ch, covariate_updated_ch)
        gwas_results_ch = gwas_out.results
    } else {
        gwas_out = PLINK2_GWAS_NO_COVAR(hwe_ch, phenotype_updated_ch)
        gwas_results_ch = gwas_out.results
    }

    // Generate Manhattan and QQ plots
    plot_script_ch = Channel.value(file("${projectDir}/bin/plot_gwas.py", checkIfExists: true))
    PLOT_GWAS(gwas_results_ch, plot_script_ch)

    // Publication-quality plots (gwaslab) -- runs alongside the basic
    // matplotlib plots above so users get both. Disable by setting
    // params.publication_plots = false.
    if (params.publication_plots != false) {
        pub_script_ch = Channel.value(file("${projectDir}/bin/plot_gwas_publication.py", checkIfExists: true))
        PLOT_GWAS_PUBLICATION(gwas_results_ch, pub_script_ch)
    }
}

// Process definitions
process MERGE_VCFS {
    input:
    path vcfs

    output:
    path "merged.vcf.gz"

    script:
    """
    bcftools concat ${vcfs} -Oz -o merged.vcf.gz
    """
}

process VCF_TO_PLINK {
    input:
    path vcf   // path (not val) -- Nextflow stages the file into work dir

    output:
    tuple path("plink_converted.bed"), path("plink_converted.bim"), path("plink_converted.fam")

    script:
    """
    plink2 \\
        --vcf $vcf \\
        --max-alleles 2 \\
        --set-missing-var-ids '@:#:\\$r:\\$a' \\
        --new-id-max-allele-len 100 \\
        --make-bed \\
        --out plink_converted
    """
}

process PLINK_QC {
    input:
    tuple path(bed), path(bim), path(fam)
    val maf
    val mind
    val geno
    
    output:
    tuple path("qc_step1.bed"), path("qc_step1.bim"), path("qc_step1.fam")
    
    script:
    """
    plink2 \\
        --bed $bed \\
        --bim $bim \\
        --fam $fam \\
        --maf $maf \\
        --mind $mind \\
        --geno $geno \\
        --make-bed \\
        --out qc_step1
    """
}

process PLINK_HWE {
    input:
    tuple path(bed), path(bim), path(fam)
    val hwe

    output:
    tuple path("qc_step2.bed"), path("qc_step2.bim"), path("qc_step2.fam")

    script:
    """
    plink2 \\
        --bed $bed \\
        --bim $bim \\
        --fam $fam \\
        --hwe $hwe \\
        --make-bed \\
        --out qc_step2
    """
}

process PCA_ANALYSIS {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple path(bed), path(bim), path(fam)

    output:
    path "pca_results.eigenvec", emit: eigenvec
    path "pca_results.eigenval", emit: eigenval

    script:
    """
    # LD pruning first (recommended for PCA)
    plink2 \\
        --bed $bed \\
        --bim $bim \\
        --fam $fam \\
        --indep-pairwise 50 5 0.2 \\
        --out pca_pruned

    # Run PCA on pruned variants
    plink2 \\
        --bed $bed \\
        --bim $bim \\
        --fam $fam \\
        --extract pca_pruned.prune.in \\
        --pca ${params.pca_n_components} \\
        --out pca_results
    """
}

process PLOT_PCA {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path eigenvec
    path eigenval
    path plot_script

    output:
    path "pca_scatter.png"
    path "pca_scree.png"

    script:
    """
    python3 $plot_script $eigenvec $eigenval -o . -p pca
    """
}

process UPDATE_PHENOTYPE {
    input:
    tuple path(bed), path(bim), path(fam)
    path phenotype_file
    path match_script

    output:
    path "phenotype_updated.txt"

    script:
    """
    awk -f $match_script -v table=$phenotype_file -v cols='${params.phenotype_col}' -v pheno=1 $fam > phenotype_updated.txt
    """
}

process UPDATE_COVARIATE {
    input:
    tuple path(bed), path(bim), path(fam)
    path covariate_file   // empty when only principal components are used
    path eigenvec
    path match_script

    output:
    path "covariate_updated.txt"

    script:
    def table = covariate_file ? "-v table=${covariate_file} -v cols='${params.covariate_cols ?: ''}'" : ''
    """
    awk -f $match_script $table -v pcfile=$eigenvec -v npcs=${params.pcs_as_covariates} $fam > covariate_updated.txt
    """
}

process PLINK2_GWAS {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple path(bed), path(bim), path(fam)
    path phenotype
    path covariate

    output:
    path "gwas_results.${params.phenotype_col}.glm.{firth,linear}", emit: results
    path "gwas_results.log"

    script:
    """
    # Run GWAS analysis with covariates
    plink2 \\
        --bed $bed \\
        --bim $bim \\
        --fam $fam \\
        --pheno $phenotype \\
        --pheno-name ${params.phenotype_col} \\
        --covar $covariate \\
        --covar-variance-standardize \\
        --glm hide-covar firth \\
        --threads ${params.threads} \\
        --out gwas_results
    """
}

process PLINK2_GWAS_NO_COVAR {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple path(bed), path(bim), path(fam)
    path phenotype

    output:
    path "gwas_results.${params.phenotype_col}.glm.{firth,linear}", emit: results
    path "gwas_results.log"

    script:
    """
    # Run GWAS analysis without covariates
    plink2 \\
        --bed $bed \\
        --bim $bim \\
        --fam $fam \\
        --pheno $phenotype \\
        --pheno-name ${params.phenotype_col} \\
        --glm firth allow-no-covars \\
        --threads ${params.threads} \\
        --out gwas_results
    """
}

process PLOT_GWAS {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path gwas_results
    path plot_script

    output:
    path "gwas_manhattan.png"
    path "gwas_qq.png"

    script:
    """
    python3 $plot_script $gwas_results -o . -p gwas
    """
}

process PLOT_GWAS_PUBLICATION {
    // Publication-quality Manhattan + QQ + lambda using the gwaslab package.
    // Format auto-detected from the sumstats file extension; PLINK2 .glm.firth
    // is the default for this pipeline.

    label 'plotting'
    publishDir "${params.outdir}", mode: 'copy', pattern: "manhattan_plot.png"
    publishDir "${params.outdir}", mode: 'copy', pattern: "qq_plot.png"
    publishDir "${params.outdir}", mode: 'copy', pattern: "publication_combined.png"
    publishDir "${params.outdir}", mode: 'copy', pattern: "lambda.txt"

    input:
    path gwas_results
    path plot_script

    output:
    path "manhattan_plot.png",        emit: manhattan
    path "qq_plot.png",               emit: qq
    path "publication_combined.png",  emit: combined, optional: true
    path "lambda.txt",                emit: lambda_report

    script:
    def fmt = params.gwaslab_format ?: 'plink2'
    def sig = params.sig_threshold ?: '5e-8'
    """
    python3 $plot_script $gwas_results \\
        --outdir . \\
        --format ${fmt} \\
        --sig ${sig} \\
        --title '${params.project ?: "GWAS"}' \\
        --dpi 300
    """
}

// Named workflow for imputation comparison
workflow imputation_comparison {
    // Print workflow parameters
    log.info """

        Imputation Comparison Workflow
        ===============================
        imputed VCF: ${params.imputed_vcf}
        phenotype: ${params.phenotype}
        output directory: ${params.outdir}

        Comparison Parameters:
        ---------------------
        R² threshold: ${params.r2_threshold}
        Significance level: ${params.sig_level}
    """

    // Input channels
    phenotype_ch = Channel.value(file(params.phenotype, checkIfExists: true))

    // Create separate channels for each process that needs the VCF
    vcf_for_r2 = Channel.fromPath(params.imputed_vcf)
    vcf_for_typed = Channel.fromPath(params.imputed_vcf)
    vcf_for_qc = Channel.fromPath(params.imputed_vcf)
    vcf_for_raw = Channel.fromPath(params.imputed_vcf)

    // Plot R2 distribution from imputed VCF (two-step: extract then plot)
    r2_values = EXTRACT_R2_VALUES(vcf_for_r2)
    r2_script_ch = Channel.value(file("${projectDir}/bin/plot_r2_distribution.py", checkIfExists: true))
    PLOT_R2_DISTRIBUTION(r2_values, r2_script_ch)

    // Extract TYPED variants (original genotyped)
    typed_vcf = EXTRACT_TYPED(vcf_for_typed)

    // Filter by R² threshold
    qc_vcf = FILTER_R2(vcf_for_qc)

    // Convert all 3 VCFs to PLINK format
    typed_bed = VCF_TO_PLINK_TYPED(typed_vcf.vcf.map { vcf, tbi -> vcf })
    raw_bed = VCF_TO_PLINK_RAW(vcf_for_raw)
    qc_bed = VCF_TO_PLINK_QC(qc_vcf.vcf.map { vcf, tbi -> vcf })

    // QC only for typed variants (raw and QC'd skip PLINK QC - R2 is the QC)
    typed_qc = PLINK_QC_TYPED(typed_bed, params.maf, params.mind, params.geno)
    typed_hwe = PLINK_HWE_TYPED(typed_qc, params.hwe)

    // Update phenotypes for each
    match_script_ch = Channel.value(file("${projectDir}/bin/match_samples.awk", checkIfExists: true))
    typed_pheno = UPDATE_PHENOTYPE_TYPED(typed_hwe, phenotype_ch, match_script_ch)
    raw_pheno = UPDATE_PHENOTYPE_RAW(raw_bed, phenotype_ch, match_script_ch)
    qc_pheno = UPDATE_PHENOTYPE_QC(qc_bed, phenotype_ch, match_script_ch)

    // Run GWAS on each
    typed_gwas = PLINK2_GWAS_TYPED(typed_hwe, typed_pheno)
    raw_gwas = PLINK2_GWAS_RAW(raw_bed, raw_pheno)
    qc_gwas = PLINK2_GWAS_QC(qc_bed, qc_pheno)

    // Generate comparison plot
    comparison_script_ch = Channel.value(file("${projectDir}/bin/plot_gwas_comparison.py", checkIfExists: true))
    PLOT_COMPARISON(typed_gwas.results, raw_gwas.results, qc_gwas.results, comparison_script_ch)
}

// Imputation comparison processes
process EXTRACT_R2_VALUES {
    input:
    path vcf_file

    output:
    path "r2_values.txt"

    script:
    """
    bcftools query -f '%INFO/R2\\n' $vcf_file > r2_values.txt
    """
}

process PLOT_R2_DISTRIBUTION {
    publishDir "${params.outdir}/comparison", mode: 'copy'

    input:
    path r2_file
    path plot_script

    output:
    path "r2_distribution.png"

    script:
    """
    python3 $plot_script $r2_file -o r2_distribution.png -t ${params.r2_threshold}
    """
}

process EXTRACT_TYPED {
    publishDir "${params.outdir}/comparison", mode: 'copy'

    input:
    path imputed_vcf

    output:
    tuple path("typed_variants.vcf.gz"), path("typed_variants.vcf.gz.tbi"), emit: vcf

    script:
    """
    bcftools view -i 'TYPED=1' $imputed_vcf -Oz -o typed_variants.vcf.gz
    bcftools index -t typed_variants.vcf.gz
    """
}

process FILTER_R2 {
    publishDir "${params.outdir}/comparison", mode: 'copy'

    input:
    path imputed_vcf

    output:
    tuple path("imputed_r2_filtered.vcf.gz"), path("imputed_r2_filtered.vcf.gz.tbi"), emit: vcf

    script:
    """
    bcftools view -i 'R2>${params.r2_threshold}' $imputed_vcf -Oz -o imputed_r2_filtered.vcf.gz
    bcftools index -t imputed_r2_filtered.vcf.gz
    """
}

process PLOT_COMPARISON {
    publishDir "${params.outdir}/comparison", mode: 'copy'

    input:
    path typed_gwas
    path raw_gwas
    path qc_gwas
    path plot_script

    output:
    path "gwas_comparison.png"

    script:
    """
    python3 $plot_script \\
        --typed $typed_gwas \\
        --raw $raw_gwas \\
        --qc $qc_gwas \\
        --sig-level ${params.sig_level} \\
        -o gwas_comparison.png
    """
}

// Aliased processes for imputation comparison workflow
// VCF to PLINK conversions
process VCF_TO_PLINK_TYPED {
    publishDir "${params.outdir}/comparison/typed", mode: 'copy'

    input:
    path vcf

    output:
    tuple path("typed.bed"), path("typed.bim"), path("typed.fam")

    script:
    """
    plink2 --vcf $vcf --make-bed --out typed
    """
}

process VCF_TO_PLINK_RAW {
    publishDir "${params.outdir}/comparison/raw", mode: 'copy'

    input:
    path vcf

    output:
    tuple path("raw.bed"), path("raw.bim"), path("raw.fam")

    script:
    """
    plink2 --vcf $vcf dosage=DS --make-bed --out raw
    """
}

process VCF_TO_PLINK_QC {
    publishDir "${params.outdir}/comparison/qc", mode: 'copy'

    input:
    path vcf

    output:
    tuple path("qc.bed"), path("qc.bim"), path("qc.fam")

    script:
    """
    plink2 --vcf $vcf dosage=DS --make-bed --out qc
    """
}

// QC processes for each dataset
process PLINK_QC_TYPED {
    input:
    tuple path(bed), path(bim), path(fam)
    val maf
    val mind
    val geno

    output:
    tuple path("typed_qc.bed"), path("typed_qc.bim"), path("typed_qc.fam")

    script:
    """
    plink2 --bed $bed --bim $bim --fam $fam --maf $maf --mind $mind --geno $geno --make-bed --out typed_qc
    """
}

process PLINK_QC_RAW {
    input:
    tuple path(bed), path(bim), path(fam)
    val maf
    val mind
    val geno

    output:
    tuple path("raw_qc.bed"), path("raw_qc.bim"), path("raw_qc.fam")

    script:
    // Skip --mind for imputed data as dosage conversion causes high missingness
    """
    plink2 --bed $bed --bim $bim --fam $fam --maf $maf --geno $geno --make-bed --out raw_qc
    """
}

process PLINK_QC_FILTERED {
    input:
    tuple path(bed), path(bim), path(fam)
    val maf
    val mind
    val geno

    output:
    tuple path("filtered_qc.bed"), path("filtered_qc.bim"), path("filtered_qc.fam")

    script:
    // Skip --mind for imputed data as dosage conversion causes high missingness
    """
    plink2 --bed $bed --bim $bim --fam $fam --maf $maf --geno $geno --make-bed --out filtered_qc
    """
}

// HWE processes
process PLINK_HWE_TYPED {
    input:
    tuple path(bed), path(bim), path(fam)
    val hwe

    output:
    tuple path("typed_hwe.bed"), path("typed_hwe.bim"), path("typed_hwe.fam")

    script:
    """
    plink2 --bed $bed --bim $bim --fam $fam --hwe $hwe --make-bed --out typed_hwe
    """
}

process PLINK_HWE_RAW {
    input:
    tuple path(bed), path(bim), path(fam)
    val hwe

    output:
    tuple path("raw_hwe.bed"), path("raw_hwe.bim"), path("raw_hwe.fam")

    script:
    """
    plink2 --bed $bed --bim $bim --fam $fam --hwe $hwe --make-bed --out raw_hwe
    """
}

process PLINK_HWE_FILTERED {
    input:
    tuple path(bed), path(bim), path(fam)
    val hwe

    output:
    tuple path("filtered_hwe.bed"), path("filtered_hwe.bim"), path("filtered_hwe.fam")

    script:
    """
    plink2 --bed $bed --bim $bim --fam $fam --hwe $hwe --make-bed --out filtered_hwe
    """
}

// Update phenotype processes
process UPDATE_PHENOTYPE_TYPED {
    input:
    tuple path(bed), path(bim), path(fam)
    path phenotype_file
    path match_script

    output:
    path "typed_phenotype.txt"

    script:
    """
    awk -f $match_script -v table=$phenotype_file -v cols='${params.phenotype_col}' -v pheno=1 $fam > typed_phenotype.txt
    """
}

process UPDATE_PHENOTYPE_RAW {
    input:
    tuple path(bed), path(bim), path(fam)
    path phenotype_file
    path match_script

    output:
    path "raw_phenotype.txt"

    script:
    """
    awk -f $match_script -v table=$phenotype_file -v cols='${params.phenotype_col}' -v pheno=1 $fam > raw_phenotype.txt
    """
}

process UPDATE_PHENOTYPE_QC {
    input:
    tuple path(bed), path(bim), path(fam)
    path phenotype_file
    path match_script

    output:
    path "qc_phenotype.txt"

    script:
    """
    awk -f $match_script -v table=$phenotype_file -v cols='${params.phenotype_col}' -v pheno=1 $fam > qc_phenotype.txt
    """
}

// GWAS processes
process PLINK2_GWAS_TYPED {
    publishDir "${params.outdir}/comparison", mode: 'copy'

    input:
    tuple path(bed), path(bim), path(fam)
    path phenotype

    output:
    path "typed_gwas.${params.phenotype_col}.glm.{firth,linear}", emit: results
    path "typed_gwas.log"

    script:
    """
    plink2 --bed $bed --bim $bim --fam $fam \\
        --pheno $phenotype --pheno-name ${params.phenotype_col} \\
        --glm firth allow-no-covars --threads ${params.threads} --out typed_gwas
    """
}

process PLINK2_GWAS_RAW {
    publishDir "${params.outdir}/comparison", mode: 'copy'

    input:
    tuple path(bed), path(bim), path(fam)
    path phenotype

    output:
    path "raw_gwas.${params.phenotype_col}.glm.{firth,linear}", emit: results
    path "raw_gwas.log"

    script:
    """
    plink2 --bed $bed --bim $bim --fam $fam \\
        --pheno $phenotype --pheno-name ${params.phenotype_col} \\
        --glm firth allow-no-covars --threads ${params.threads} --out raw_gwas
    """
}

process PLINK2_GWAS_QC {
    publishDir "${params.outdir}/comparison", mode: 'copy'

    input:
    tuple path(bed), path(bim), path(fam)
    path phenotype

    output:
    path "qc_gwas.${params.phenotype_col}.glm.{firth,linear}", emit: results
    path "qc_gwas.log"

    script:
    """
    plink2 --bed $bed --bim $bim --fam $fam \\
        --pheno $phenotype --pheno-name ${params.phenotype_col} \\
        --glm firth allow-no-covars --threads ${params.threads} --out qc_gwas
    """
}

// Safety net: on any uncaught pipeline failure, emit a structured error so
// the FedImpute UI can show something actionable instead of a raw stack
// trace. Does not clobber a more specific code if one was already written.
workflow.onError {
    try {
        def candidates = []
        if (params.outdir) candidates << file("${params.outdir}/logs/fedimpute_error.json")
        candidates << file("logs/fedimpute_error.json")
        if (candidates.any { it.exists() && it.text?.trim() }) return

        def cause = (workflow.errorMessage ?: workflow.errorReport ?: 'unknown').toString()
        def lowered = cause.toLowerCase()

        def code, summary, rem
        if (lowered.contains('phenotype') && (lowered.contains('no sample ids') || lowered.contains('matched'))) {
            code = 'PHENOTYPE_MISMATCH'
            summary = 'Phenotype file does not share sample IDs with your VCF.'
            rem = [
                kind: 'retry',
                hint: 'Upload phenotype and covariate files whose IID column matches the sample IDs in your VCF.',
            ]
        } else if (lowered.contains('compilation') || lowered.contains('token recognition')) {
            code = 'PIPELINE_COMPILATION_ERROR'
            summary = 'Pipeline failed to compile.'
            rem = [
                kind: 'contact_support',
                hint: 'This is a service-side bug, not a user problem. Report it with the job ID.',
            ]
        } else {
            code = 'PIPELINE_FAILED'
            summary = 'Pipeline crashed before producing results.'
            rem = [
                kind: 'retry',
                hint: 'Click Retry. If the failure persists, open the Logs tab and file an issue with the job ID.',
            ]
        }

        writeStructuredErrorPayload([
            code: code,
            severity: 'pipeline_error',
            summary: summary,
            detail: "Nextflow reported:\n${cause}".toString(),
            remediation: rem,
        ])
    } catch (Exception e) {
        log.warn "workflow.onError handler failed: ${e.message}"
    }
}