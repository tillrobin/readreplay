#!/usr/bin/env nextflow
/*
 * readreplay pipeline
 *   --mode clean  : KneadData-compatible trimming + host removal per sample, writes masks (default)
 *   --mode derive : masks from existing cleaned reads (e.g. KneadData output), then verified
 * Samplesheet (CSV with header):
 *   clean : sample,fastq_1,fastq_2                    (several rows per sample = several lanes)
 *   derive: sample,fastq_1,fastq_2,clean_1,clean_2    (one row per sample; lanes in fastq_* joined by ';')
 */
nextflow.enable.dsl = 2

include { READREPLAY_CLEAN  } from './modules/readreplay_clean'
include { READREPLAY_DERIVE } from './modules/readreplay_derive'
include { READREPLAY_VERIFY } from './modules/readreplay_verify'
include { SUMMARY           } from './modules/summary'

def laneFiles(String s) {
    // one or more files separated by ';' (several lanes of one sample)
    s.tokenize(';').collect { String x -> file(x, checkIfExists: true) }
}

def helpMessage() {
    log.info """
    readreplay pipeline ${workflow.manifest.version}

    nextflow run tillrobin/readreplay -profile <docker|singularity|apptainer|conda> \\
        --input samplesheet.csv --host_index /path/to/index_prefix --outdir results

    --input        samplesheet (CSV), see README
    --outdir       output directory [${params.outdir}]
    --mode         clean | derive [${params.mode}]
    --host_index   bowtie2 index prefix of the host genome (mode clean)
    --sequencer_source   NexteraPE | TruSeq2 | TruSeq3 | none [${params.sequencer_source}]
    --trimmomatic_options   replace the KneadData default trimming steps
    --bowtie2_options       [${params.bowtie2_options}]
    --dehosted     record the 'dehosted' read set (host removed, untrimmed); false saves the extra alignment work [${params.dehosted}]
    --verify       re-check every mask against the raw reads after writing [${params.verify}]
    """.stripIndent()
}

workflow {
    workflow.onComplete = {
        log.info(workflow.success ? "readreplay: done, results in ${params.outdir}" : "readreplay: failed, see the messages above")
    }
    if (params.help) { helpMessage(); exit(0) }
    if (!params.input) { helpMessage(); error "--input is required" }
    if (!(params.mode in ['clean', 'derive'])) error "--mode must be 'clean' or 'derive'"


    def rows = channel.fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { r ->
            if (!r.sample || !r.fastq_1 || !r.fastq_2) error "samplesheet row without sample, fastq_1 or fastq_2: ${r}"
            if (!(r.sample ==~ /[A-Za-z0-9._-]+/)) error "sample names may contain only letters, digits, '.', '_' and '-': ${r.sample}"
            r
        }

    def masks
    def stats
    if (params.mode == 'clean') {
        if (!params.host_index) error "--host_index is required in mode clean"
        def idx = files("${params.host_index}*")
        if (!idx) error "no bowtie2 index files found for prefix ${params.host_index}"
        def samples = rows
            .map { r -> [ r.sample, file(r.fastq_1, checkIfExists: true), file(r.fastq_2, checkIfExists: true) ] }
            .groupTuple()                                             // lanes in samplesheet order (no sorting)
            .map { s, r1, r2 -> [ [id: s], r1, r2 ] }
        READREPLAY_CLEAN(samples, idx, file(params.host_index).name)
        masks = READREPLAY_CLEAN.out.mask
        stats = READREPLAY_CLEAN.out.stats
    } else {
        def samples = rows.map { r ->
            if (!r.clean_1 || !r.clean_2) error "mode derive needs clean_1 and clean_2 for ${r.sample}"
            [ [id: r.sample], laneFiles(r.fastq_1), laneFiles(r.fastq_2), file(r.clean_1, checkIfExists: true), file(r.clean_2, checkIfExists: true) ]
        }
        READREPLAY_DERIVE(samples)
        masks = READREPLAY_DERIVE.out.mask
        stats = READREPLAY_DERIVE.out.stats
    }

    def verified
    // --verify false may arrive as the string 'false' (newer Nextflow versions)
    if (!(params.verify.toString().toLowerCase() in ['false', '0', 'no', 'off'])) {
        def raw = rows.map { r -> [ r.sample, r.fastq_1.tokenize(';'), r.fastq_2.tokenize(';') ] }
            .groupTuple()
            .map { s, a, b -> [ s, a.flatten().collect { x -> file(x) }, b.flatten().collect { x -> file(x) } ] }
        READREPLAY_VERIFY(masks.map { m, f -> [ m.id, m, f ] }.join(raw).map { _id, m, f, r1, r2 -> [ m, f, r1, r2 ] })
        verified = READREPLAY_VERIFY.out.stats.map { _m, f -> f }.collect()
    } else {
        verified = channel.value([])
    }
    SUMMARY(stats.map { _m, f -> f }.collect(), verified)
}
