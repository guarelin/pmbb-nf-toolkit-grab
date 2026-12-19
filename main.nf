#!/usr/bin/env nextflow
/*
 * pmbb-nf-toolkit-grab
 *
 * GRAB-family association tests. --analysis picks the method:
 *   wtcoxg   WtCoxG: weighted Cox regression for time-to-event GWAS with case ascertainment, a sparse GRM for
 *            relatedness and (optionally) external allele frequencies (Li, Ma, Xu et al., Nat Comput Sci 2025)
 * (planned: spagrm, spacox)
 */

nextflow.enable.dsl = 2

include { validateParameters } from 'plugin/nf-schema'
include { stage_grab_example; make_sparse_grm; make_pairwise_ibd } from './modules/common/main.nf'
include { WTCOXG } from './modules/wtcoxg/main.nf'
include { SPAGRM } from './modules/spagrm/main.nf'

def isSet(v) {
    !(v == null || v == '' || ((v instanceof Collection || v instanceof Map) && v.isEmpty()))
}

def checkRequired() {
    def wtcoxg = params.analysis == 'wtcoxg'
    def missing = []
    if (!params.use_grab_example) {
        missing += ['data_csv', 'time_col', 'event_col', 'geno_prefix'].findAll { !isSet(params[it]) }
        if (wtcoxg && !isSet(params.ref_af_file)) missing << 'ref_af_file'
        if (!isSet(params.sparse_grm) && !isSet(params.grm_plink_prefix)) {
            missing << 'sparse_grm (or grm_plink_prefix to build one)'
        }
        if (!wtcoxg && !isSet(params.pairwise_ibd) && !isSet(params.grm_plink_prefix)) {
            missing << 'pairwise_ibd (or grm_plink_prefix to compute it)'
        }
    }
    if (wtcoxg && !isSet(params.ref_prevalence)) missing << 'ref_prevalence'
    if (missing) error "--analysis ${params.analysis} needs: ${missing.collect { '--' + it }.join(', ')}"
    if (wtcoxg && !(params.ref_prevalence > 0 && params.ref_prevalence < 0.5)) {
        error "--ref_prevalence must be in (0, 0.5) for WtCoxG (population prevalence of the event). Got ${params.ref_prevalence}."
    }
}

workflow {
    validateParameters()
    checkRequired()
    def wtcoxg = params.analysis == 'wtcoxg'

    if (params.use_grab_example) {
        // -profile test: GRAB's bundled simulated data, staged from inside the image
        stage_grab_example()
        pheno        = stage_grab_example.out.pheno        // a process with no inputs emits value channels
        sparse_grm   = stage_grab_example.out.sparse_grm
        pairwise_ibd = stage_grab_example.out.pairwise_ibd
        if (wtcoxg) {
            geno_units = stage_grab_example.out.geno.combine(stage_grab_example.out.ref_af)
                .map { files -> def l = files as List; new Tuple('1', l[0..2], l[3]) }
        } else {
            geno_units = stage_grab_example.out.geno.map { files -> new Tuple('1', files as List) }
        }
    } else {
        pheno = Channel.value(file(params.data_csv))
        // <geno_prefix><chr>.{bed,bim,fam}; for WtCoxG plus ref_af_file, which may contain {chr}
        geno_units = Channel.fromList(params.chromosome_list.collect { it.toString() }).map { chr ->
            def geno = ['.bed', '.bim', '.fam'].collect { ext -> file("${params.geno_prefix}${chr}${ext}") }
            wtcoxg ? new Tuple(chr, geno, file(params.ref_af_file.toString().replace('{chr}', chr))) : new Tuple(chr, geno)
        }
        grm_plink = isSet(params.grm_plink_prefix) ? ['.bed', '.bim', '.fam'].collect { ext -> file("${params.grm_plink_prefix}${ext}") } : null
        if (isSet(params.sparse_grm)) {
            sparse_grm = Channel.value(file(params.sparse_grm))
        } else {
            make_sparse_grm(grm_plink)
            sparse_grm = make_sparse_grm.out.grm
        }
        if (!wtcoxg) {
            if (isSet(params.pairwise_ibd)) {
                pairwise_ibd = Channel.value(file(params.pairwise_ibd))
            } else {
                make_pairwise_ibd(grm_plink, sparse_grm)
                pairwise_ibd = make_pairwise_ibd.out.ibd
            }
        }
    }

    switch (params.analysis) {
        case 'wtcoxg': WTCOXG(pheno, geno_units, sparse_grm); break
        case 'spagrm': SPAGRM(pheno, geno_units, sparse_grm, pairwise_ibd); break
        default: error "Unknown --analysis '${params.analysis}' (available: wtcoxg, spagrm)"
    }
}

// manifest.json per the I/O standard v0 (pmbb-geno-pheno-toolkit standards/v0/manifest.schema.json)
def writeRunManifest() {
    def outdir = file(params.outdir)
    def formatOf = { String rel ->
        if (rel.endsWith('.sumstats.tsv.gz')) return 'gwas-ssf'
        def name = rel.tokenize('/').last().toLowerCase()
        def ext = name.endsWith('.gz') ? name.tokenize('.')[-2] : name.tokenize('.').last()
        ['tsv', 'csv', 'png', 'html', 'txt', 'json'].contains(ext) ? (ext == 'txt' ? 'other' : ext) : 'other'
    }
    def skip = ['manifest.json', 'pipeline_report.html', 'pipeline_timeline.html'] as Set
    def outputs = []
    outdir.eachFileRecurse(groovy.io.FileType.FILES) { f ->
        def rel = outdir.relativize(f).toString()
        if (!skip.contains(rel)) outputs << [path: rel, format: formatOf(rel)]
    }
    outputs.sort { it.path }
    def manifest = [
        pipeline   : workflow.manifest.name,
        version    : workflow.manifest.version,
        io_standard: 'v0',
        started    : workflow.start.toString(),
        params     : new TreeMap(params.findAll { k, v -> !(k instanceof String && k.contains('-')) }),
        outputs    : outputs,
    ]
    outdir.resolve('manifest.json').text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(manifest)) + '\n'
}

workflow.onComplete {
    if (workflow.success && !workflow.stubRun) writeRunManifest()
}
