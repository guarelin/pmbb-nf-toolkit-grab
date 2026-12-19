/*
 * WtCoxG processes. Every process has one resource label and a stub block (toolkit contract).
 */

process stage_grab_example {
    label 'process_single'
    output:
        path 'example_pheno.txt', emit: pheno
        path 'example_geno1.{bed,bim,fam}', emit: geno
        path 'example_sparseGRM.txt', emit: sparse_grm
        path 'example_refaf.txt', emit: ref_af
    script:
        """
        grab_stage_example.R
        """
    stub:
        """
        touch example_pheno.txt example_geno1.bed example_geno1.bim example_geno1.fam example_sparseGRM.txt example_refaf.txt
        """
}

process make_sparse_grm {
    label 'process_high'
    publishDir "${params.outdir}/Sparse_GRM/", mode: params.publish_dir_mode
    input:
        path(plink)          // [bed, bim, fam]
    output:
        path 'SparseGRM.txt', emit: grm
        path 'sparse_grm.log', emit: log
    script:
        def prefix = plink.find { it.name.endsWith('.bed') }.name.replaceAll(/\.bed$/, '')
        """
        grab_sparse_grm.R --plink ${prefix} --n-parts ${params.grm_n_parts} --min-maf ${params.grm_min_maf} \\
            --max-missing ${params.grm_max_missing} --cutoff ${params.grm_relatedness_cutoff} \\
            --threads ${task.cpus} --out SparseGRM.txt > sparse_grm.log 2>&1
        """
    stub:
        """
        printf 'ID1 ID2 Value\\n' > SparseGRM.txt; touch sparse_grm.log
        """
}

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

process merge_to_ssf {
    label 'process_low'
    publishDir "${params.outdir}/${params.cohort_name}/Sumstats/", mode: params.publish_dir_mode
    input:
        val(units)            // list of [chr, grab.txt, n.txt, bim]
        path(files)           // the same files, staged
    output:
        path "${params.cohort_name}.wtcoxg.sumstats.tsv.gz", emit: sumstats
        path "${params.cohort_name}.wtcoxg.tophits.tsv", emit: tophits
        path "${params.cohort_name}.merge.log", emit: log
    script:
        def res  = units.collect { it[1].name }.join(',')
        def ns   = units.collect { it[2].name }.join(',')
        def bims = units.collect { it[3].name }.join(',')
        """
        grab_to_ssf.R --results ${res} --bims ${bims} --ns ${ns} --p-cutoff ${params.p_cutoff_summarize} \\
            --out ${params.cohort_name} > ${params.cohort_name}.merge.log 2>&1
        """
    stub:
        """
        printf 'chromosome\\tbase_pair_location\\teffect_allele\\tother_allele\\tbeta\\tstandard_error\\teffect_allele_frequency\\tp_value\\tvariant_id\\tn\\n' \\
            | gzip > ${params.cohort_name}.wtcoxg.sumstats.tsv.gz
        touch ${params.cohort_name}.wtcoxg.tophits.tsv ${params.cohort_name}.merge.log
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
        merge_to_ssf(collected, collected.map { l -> l.collect { [it[1], it[2], it[3]] }.flatten() })
    emit:
        sumstats = merge_to_ssf.out.sumstats
        tophits  = merge_to_ssf.out.tophits
}
