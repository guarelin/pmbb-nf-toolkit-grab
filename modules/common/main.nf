/*
 * Processes shared by the GRAB methods. Every process has one resource label and a stub block (toolkit contract).
 */

process stage_grab_example {
    label 'process_single'
    output:
        path 'example_pheno.txt', emit: pheno
        path 'example_geno1.{bed,bim,fam}', emit: geno
        path 'example_sparseGRM.txt', emit: sparse_grm
        path 'example_refaf.txt', emit: ref_af
        path 'example_pairwiseIBD.txt', emit: pairwise_ibd
    script:
        """
        grab_stage_example.R
        """
    stub:
        """
        touch example_pheno.txt example_geno1.bed example_geno1.bim example_geno1.fam example_sparseGRM.txt \\
              example_refaf.txt example_pairwiseIBD.txt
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

process make_pairwise_ibd {
    label 'process_medium'
    publishDir "${params.outdir}/Sparse_GRM/", mode: params.publish_dir_mode
    input:
        path(plink)          // [bed, bim, fam]
        path(sparse_grm)
    output:
        path 'PairwiseIBD.txt', emit: ibd
        path 'pairwise_ibd.log', emit: log
    script:
        def prefix = plink.find { it.name.endsWith('.bed') }.name.replaceAll(/\.bed$/, '')
        """
        grab_pairwise_ibd.R --plink ${prefix} --sparse-grm ${sparse_grm} --min-maf ${params.grm_min_maf} \\
            --out PairwiseIBD.txt > pairwise_ibd.log 2>&1
        """
    stub:
        """
        printf 'ID1 ID2 pa pb pc\\n' > PairwiseIBD.txt; touch pairwise_ibd.log
        """
}

process merge_to_ssf {
    label 'process_low'
    publishDir "${params.outdir}/${params.cohort_name}/Sumstats/", mode: params.publish_dir_mode
    input:
        val(method)           // wtcoxg | spagrm: output file names
        val(units)            // list of [chr, grab.txt, n.txt, bim]
        path(files)           // the same files, staged
    output:
        path "${params.cohort_name}.${method}.sumstats.tsv.gz", emit: sumstats
        path "${params.cohort_name}.${method}.tophits.tsv", emit: tophits
        path "${params.cohort_name}.${method}.merge.log", emit: log
    script:
        def res  = units.collect { it[1].name }.join(',')
        def ns   = units.collect { it[2].name }.join(',')
        def bims = units.collect { it[3].name }.join(',')
        """
        grab_to_ssf.R --method ${method} --results ${res} --bims ${bims} --ns ${ns} \\
            --p-cutoff ${params.p_cutoff_summarize} --out ${params.cohort_name} > ${params.cohort_name}.${method}.merge.log 2>&1
        """
    stub:
        """
        printf 'chromosome\\tbase_pair_location\\teffect_allele\\tother_allele\\tbeta\\tstandard_error\\teffect_allele_frequency\\tp_value\\tvariant_id\\tn\\n' \\
            | gzip > ${params.cohort_name}.${method}.sumstats.tsv.gz
        touch ${params.cohort_name}.${method}.tophits.tsv ${params.cohort_name}.${method}.merge.log
        """
}
