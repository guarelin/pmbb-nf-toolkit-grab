/*
 * WtCoxG: weighted Cox regression for ascertained time-to-event GWAS, sparse GRM, external allele frequencies.
 * Every process has one resource label and a stub block (toolkit contract).
 */

include { merge_to_ssf } from '../common/main.nf'

process wtcoxg_chr {
    label 'process_medium'
    tag "${chr}"
    publishDir "${params.outdir}/${params.cohort_name}/WtCoxG_Results/", mode: params.publish_dir_mode, pattern: "*.{txt,log}"
    input:
        tuple val(chr), path(geno), path(ref_af)   // geno = [bed, bim, fam]; ref_af = that chromosome's (or the shared) file
        path(pheno)
        path(sparse_grm)
    output:
        tuple val(chr), path("${params.cohort_name}.chr${chr}.grab.txt"), path("${params.cohort_name}.chr${chr}.n.txt"), path("*.bim", includeInputs: true), emit: result
        path "${params.cohort_name}.chr${chr}.log", emit: log
    script:
        def prefix = geno.find { it.name.endsWith('.bed') }.name.replaceAll(/\.bed$/, '')
        def covs = (params.covariates instanceof List ? params.covariates : [params.covariates]).findAll { it }.join(',')
        """
        grab_wtcoxg_chr.R --pheno ${pheno} --id ${params.id_col} --time ${params.time_col} --event ${params.event_col} \\
            --covariates '${covs}' --geno ${prefix} --sparse-grm ${sparse_grm} --ref-af ${ref_af} \\
            --ref-prevalence ${params.ref_prevalence} --cutoff ${params.wtcoxg_cutoff} \\
            --out ${params.cohort_name}.chr${chr} > ${params.cohort_name}.chr${chr}.log 2>&1
        """
    stub:
        """
        printf 'Marker\\tAltFreq\\tWtCoxG.ext\\n' > ${params.cohort_name}.chr${chr}.grab.txt
        echo 0 > ${params.cohort_name}.chr${chr}.n.txt
        touch ${params.cohort_name}.chr${chr}.log
        """
}

workflow WTCOXG {
    take:
        pheno        // value channel: phenotype file
        geno_units   // queue channel: [chr, [bed, bim, fam], ref_af file]
        sparse_grm   // value channel: sparse GRM file
    main:
        wtcoxg_chr(geno_units, pheno, sparse_grm)
        collected = wtcoxg_chr.out.result.toList()
        merge_to_ssf('wtcoxg', collected, collected.map { l -> l.collect { [it[1], it[2], it[3]] }.flatten() })
    emit:
        sumstats = merge_to_ssf.out.sumstats
        tophits  = merge_to_ssf.out.tophits
}
