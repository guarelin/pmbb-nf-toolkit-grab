/*
 * SPAGRM: null model without random effects (here a Cox model -> martingale residuals), relatedness handled in the
 * marker test through the sparse GRM and pairwise IBD probabilities, saddlepoint approximation for p-values.
 * Every process has one resource label and a stub block (toolkit contract).
 */

include { merge_to_ssf } from '../common/main.nf'

process cox_residuals {
    label 'process_low'
    publishDir "${params.outdir}/${params.cohort_name}/SPAGRM_Results/", mode: params.publish_dir_mode, pattern: '*.log'
    input:
        path(pheno)
    output:
        path "${params.cohort_name}.resid.txt", emit: resid
        path "${params.cohort_name}.resid.log", emit: log
    script:
        def covs = (params.covariates instanceof List ? params.covariates : [params.covariates]).findAll { it }.join(',')
        """
        grab_cox_residuals.R --pheno ${pheno} --id ${params.id_col} --time ${params.time_col} --event ${params.event_col} \\
            --covariates '${covs}' --out ${params.cohort_name}.resid.txt > ${params.cohort_name}.resid.log 2>&1
        """
    stub:
        """
        printf 'SubjID\\tResid\\n' > ${params.cohort_name}.resid.txt; touch ${params.cohort_name}.resid.log
        """
}

process spagrm_null {
    label 'process_medium'
    publishDir "${params.outdir}/${params.cohort_name}/SPAGRM_Results/", mode: params.publish_dir_mode, pattern: '*.log'
    input:
        path(resid)
        path(sparse_grm)
        path(pairwise_ibd)
    output:
        path "${params.cohort_name}.spagrm_null.rds", emit: obj
        path "${params.cohort_name}.spagrm_null.log", emit: log
    script:
        """
        grab_spagrm_null.R --resid ${resid} --sparse-grm ${sparse_grm} --pairwise-ibd ${pairwise_ibd} \\
            --out ${params.cohort_name}.spagrm_null.rds > ${params.cohort_name}.spagrm_null.log 2>&1
        """
    stub:
        """
        touch ${params.cohort_name}.spagrm_null.rds ${params.cohort_name}.spagrm_null.log
        """
}

process spagrm_chr {
    label 'process_medium'
    tag "${chr}"
    publishDir "${params.outdir}/${params.cohort_name}/SPAGRM_Results/", mode: params.publish_dir_mode, pattern: "*.{txt,log}"
    input:
        tuple val(chr), path(geno)          // [bed, bim, fam]
        path(obj)
        path(resid)
    output:
        tuple val(chr), path("${params.cohort_name}.chr${chr}.grab.txt"), path("${params.cohort_name}.chr${chr}.n.txt"), path("*.bim", includeInputs: true), emit: result
        path "${params.cohort_name}.chr${chr}.log", emit: log
    script:
        def prefix = geno.find { it.name.endsWith('.bed') }.name.replaceAll(/\.bed$/, '')
        """
        grab_marker.R --obj ${obj} --geno ${prefix} --resid ${resid} --out ${params.cohort_name}.chr${chr} \\
            > ${params.cohort_name}.chr${chr}.log 2>&1
        """
    stub:
        """
        printf 'Marker\\tAltFreq\\tPvalue\\n' > ${params.cohort_name}.chr${chr}.grab.txt
        echo 0 > ${params.cohort_name}.chr${chr}.n.txt
        touch ${params.cohort_name}.chr${chr}.log
        """
}

workflow SPAGRM {
    take:
        pheno         // value channel: phenotype file
        geno_units    // queue channel: [chr, [bed, bim, fam]]
        sparse_grm    // value channel: sparse GRM file
        pairwise_ibd  // value channel: pairwise IBD file
    main:
        cox_residuals(pheno)
        spagrm_null(cox_residuals.out.resid, sparse_grm, pairwise_ibd)
        spagrm_chr(geno_units, spagrm_null.out.obj, cox_residuals.out.resid)
        collected = spagrm_chr.out.result.toList()
        merge_to_ssf('spagrm', collected, collected.map { l -> l.collect { [it[1], it[2], it[3]] }.flatten() })
    emit:
        sumstats = merge_to_ssf.out.sumstats
        tophits  = merge_to_ssf.out.tophits
}
