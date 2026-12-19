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
include { stage_grab_example; GRM_SETUP } from './modules/common/main.nf'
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
        // relatedness inputs are optional: without them GRM_SETUP builds them from the genotype files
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
        pheno      = stage_grab_example.out.pheno        // a process with no inputs emits value channels
        plain_geno = stage_grab_example.out.geno.map { files -> new Tuple('1', files as List) }
        if (wtcoxg) {
            geno_units = stage_grab_example.out.geno.combine(stage_grab_example.out.ref_af)
                .map { files -> def l = files as List; new Tuple('1', l[0..2], l[3]) }
        } else {
            geno_units = plain_geno
        }
        if (params.example_build_grm) {
            // test the GRM build path (marker QC/pruning + GRAB/GCTA sparse GRM + pairwise IBD) on the example
            GRM_SETUP(plain_geno, !wtcoxg)
            sparse_grm   = GRM_SETUP.out.sparse_grm
            pairwise_ibd = GRM_SETUP.out.pairwise_ibd
        } else {
            sparse_grm   = stage_grab_example.out.sparse_grm
            pairwise_ibd = stage_grab_example.out.pairwise_ibd
        }
    } else {
        pheno = Channel.value(file(params.data_csv))
        // <geno_prefix><chr>.{bed,bim,fam}; for WtCoxG plus ref_af_file, which may contain {chr}
        plain_geno = Channel.fromList(params.chromosome_list.collect { it.toString() }).map { chr ->
            new Tuple(chr, ['.bed', '.bim', '.fam'].collect { ext -> file("${params.geno_prefix}${chr}${ext}") })
        }
        if (wtcoxg) {
            geno_units = plain_geno.map { chr, geno -> new Tuple(chr, geno, file(params.ref_af_file.toString().replace('{chr}', chr))) }
        } else {
            geno_units = plain_geno
        }
        GRM_SETUP(plain_geno, !wtcoxg)
        sparse_grm   = GRM_SETUP.out.sparse_grm
        pairwise_ibd = GRM_SETUP.out.pairwise_ibd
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
