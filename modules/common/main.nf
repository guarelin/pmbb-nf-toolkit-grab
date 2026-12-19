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

/*
 * GRM marker set from the chromosome-separated genotype files, when no genome-wide PLINK set is given: QC and LD
 * pruning per chromosome (PLINK 1.9), then a merge of the pruned markers only (as saige-family's step1_from_step2).
 */
process qc_prune_for_grm {
    label 'process_low'
    tag "${chr}"
    input:
        tuple val(chr), path(geno)          // [bed, bim, fam]
    output:
        path "grm_part.${chr}.{bed,bim,fam}", optional: true, emit: plink
        path "grm_part.${chr}.log", emit: log
    script:
        def prefix = geno.find { it.name.endsWith('.bed') }.name.replaceAll(/\.bed$/, '')
        """
        set -uo pipefail
        plink --bfile ${prefix} --allow-no-sex --autosome --snps-only just-acgt \\
            --maf ${params.grm_min_maf} --geno ${params.grm_max_missing} --hwe ${params.grm_hwe} \\
            --indep-pairwise ${params.grm_prune} --out prune > /dev/null
        rc=\$?
        if [ \$rc -ne 0 ] && grep -qi 'no variants remaining' prune.log; then
            echo "chr=${chr} markers_kept=0" > grm_part.${chr}.log; exit 0
        elif [ \$rc -ne 0 ]; then cat prune.log >&2; exit \$rc; fi
        n=\$(wc -l < prune.prune.in)
        [ "\$n" -gt 0 ] && plink --bfile ${prefix} --allow-no-sex --extract prune.prune.in --make-bed --out grm_part.${chr} > /dev/null
        echo "chr=${chr} markers_kept=\$n" > grm_part.${chr}.log
        """
    stub:
        """
        touch grm_part.${chr}.bed grm_part.${chr}.bim grm_part.${chr}.fam
        echo "chr=${chr} markers_kept=0 (stub)" > grm_part.${chr}.log
        """
}

process merge_grm_parts {
    label 'process_medium'
    publishDir "${params.outdir}/Sparse_GRM/", mode: params.publish_dir_mode, pattern: '*.{bim,txt}'
    input:
        path(parts)
    output:
        path 'grm_markers.{bed,bim,fam}', emit: plink
        path 'grm_markers.summary.txt', emit: summary
    script:
        """
        set -euo pipefail
        ls grm_part.*.bed | sed 's/\\.bed\$//' | sort -V > parts.txt
        first=\$(head -n 1 parts.txt)
        if [ "\$(wc -l < parts.txt)" -eq 1 ]; then
            for e in bed bim fam; do cp "\$first.\$e" "grm_markers.\$e"; done
        else
            tail -n +2 parts.txt > merge_list.txt
            plink --bfile "\$first" --merge-list merge_list.txt --allow-no-sex --make-bed --out grm_markers > /dev/null
        fi
        echo "GRM markers: \$(wc -l < grm_markers.bim); samples: \$(wc -l < grm_markers.fam)" | tee grm_markers.summary.txt
        """
    stub:
        """
        touch grm_markers.bed grm_markers.bim grm_markers.fam; echo stub > grm_markers.summary.txt
        """
}

/*
 * Relatedness inputs for every method. Sparse GRM: --sparse_grm (GRAB format), or built on the fly with GRAB/GCTA from
 * a marker set. Marker set: --grm_plink_prefix, or built from the genotype files. Pairwise IBD (SPAGRM only):
 * --pairwise_ibd, or computed from the marker set.
 */
workflow GRM_SETUP {
    take:
        geno_units    // [chr, [bed, bim, fam]]: used only if a marker set has to be built
        need_ibd      // boolean
    main:
        def need_markers = !params.sparse_grm || (need_ibd && !params.pairwise_ibd)
        grm_plink = Channel.empty()
        if (need_markers) {
            if (params.grm_plink_prefix) {
                grm_plink = Channel.value(['.bed', '.bim', '.fam'].collect { ext -> file("${params.grm_plink_prefix}${ext}") })
            } else {
                qc_prune_for_grm(geno_units)
                merge_grm_parts(qc_prune_for_grm.out.plink.flatten().collect())
                grm_plink = merge_grm_parts.out.plink
            }
        }
        if (params.sparse_grm) {
            sparse_grm = Channel.value(file(params.sparse_grm))
        } else {
            make_sparse_grm(grm_plink)
            sparse_grm = make_sparse_grm.out.grm
        }
        pairwise_ibd = Channel.empty()
        if (need_ibd) {
            if (params.pairwise_ibd) {
                pairwise_ibd = Channel.value(file(params.pairwise_ibd))
            } else {
                make_pairwise_ibd(grm_plink, sparse_grm)
                pairwise_ibd = make_pairwise_ibd.out.ibd
            }
        }
    emit:
        sparse_grm
        pairwise_ibd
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
