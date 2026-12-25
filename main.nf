#!/usr/bin/env nextflow
/*
 * readreplay pipeline
 *   --mode clean  : cleaning per sample, writes masks (default)
 *                   Illumina paired or single-end: KneadData-compatible trimming + bowtie2 host removal
 *                   Nanopore / PacBio HiFi: readreplay-clean --ont / --hifi (chopper for ont, minimap2 as Hostile)
 *   --mode derive : masks from existing cleaned reads (e.g. KneadData, Hostile, chopper output), then verified
 * Samplesheet (CSV with header):
 *   clean : sample,fastq_1,fastq_2[,platform]       (several rows per sample = several lanes or chunks)
 *   derive: sample,fastq_1,fastq_2,clean_1,clean_2[,platform]  (one row per sample; several raw files in fastq_*
 *           joined by ';')
 *   fastq_2 (and clean_2) empty = single reads. platform: illumina (default), ont or hifi; ont and hifi need an
 *   empty fastq_2. A FASTQ column may also name a folder (e.g. Nanopore fastq_pass/barcode01), read as its FASTQ
 *   files in natural order.
 */
nextflow.enable.dsl = 2

include { READREPLAY_CLEAN               } from './modules/readreplay_clean'
include { READREPLAY_CLEAN_LONG; MINIMAP2_INDEX } from './modules/readreplay_clean_long'
include { READREPLAY_DERIVE              } from './modules/readreplay_derive'
include { READREPLAY_VERIFY              } from './modules/readreplay_verify'
include { SUMMARY                        } from './modules/summary'

def platforms() { ['illumina', 'ont', 'hifi'] }
def preset(String p) { [ont: 'map-ont', hifi: 'map-hifi'][p] }

def isOff(v) { v.toString().toLowerCase() in ['false', '0', 'no', 'off'] }   // --x false may arrive as a string

def laneFiles(String s) {
    // one or more files (or a folder) separated by ';'
    s ? s.tokenize(';').collect { String x -> file(x, checkIfExists: true) } : []
}

def contentMd5(f) {
    def md = java.security.MessageDigest.getInstance('MD5')
    f.withInputStream { s -> s.eachByte(1 << 20) { buf, n -> md.update(buf, 0, n) } }
    md.digest().encodeHex().toString()
}

def helpMessage() {
    log.info """
    readreplay pipeline ${workflow.manifest.version}

    nextflow run tillrobin/readreplay -profile <docker|singularity|apptainer|conda> \\
        --input samplesheet.csv --host_index /path/to/index_prefix --outdir results

    --input        samplesheet (CSV), see README
    --outdir       output directory [${params.outdir}]
    --mode         clean | derive [${params.mode}]
    Illumina (platform illumina, paired or single-end):
    --host_index   bowtie2 index prefix of the host genome
    --sequencer_source   NexteraPE | TruSeq2 | TruSeq3 | none [${params.sequencer_source}]
    --trimmomatic_options   replace the KneadData default trimming steps
    --bowtie2_options       [${params.bowtie2_options}]
    Long reads (platform ont or hifi):
    --host_fasta   host genome (FASTA); the minimap2 index for each preset is built once and kept in
                   --host_mmi_dir [<outdir>/host_index]
    --host_mmi_ont / --host_mmi_hifi   ready minimap2 indexes instead (minimap2 -x map-ont|map-hifi -d)
    --long_min_length / --long_min_quality   read filter (chopper; default: ont 1000 / 10, hifi none)
    --minimap2_options   further minimap2 options
    All reads:
    --dehosted     record the 'dehosted' read set (host removed, untrimmed or unfiltered) [${params.dehosted}]
    --verify       re-check every mask against the raw reads after writing [${params.verify}]
    --name_style   mode derive: token | kneaddata, as readreplay derive --name-style [${params.name_style}]
    --container    container image [${params.container}]
    """.stripIndent()
}

// read and check the samplesheet before anything runs
def readSheet(String path, String mode) {
    def rows = file(path, checkIfExists: true).splitCsv(header: true, strip: true)
    if (!rows) error "samplesheet ${path} has no rows"
    def out = rows.withIndex().collect { r, i ->
        def n = i + 2
        if (!r.sample || !r.fastq_1) error "samplesheet line ${n}: sample and fastq_1 are required"
        if (!(r.sample ==~ /[A-Za-z0-9][A-Za-z0-9._-]*/)) error "samplesheet line ${n}: sample names must start with a letter or digit and may contain only letters, digits, '.', '_' and '-': ${r.sample}"
        def p = (r.platform ?: 'illumina').toLowerCase()
        if (!(p in platforms())) error "samplesheet line ${n}: platform must be illumina, ont or hifi (got '${r.platform}')"
        if (p != 'illumina' && r.fastq_2) error "samplesheet line ${n}: ${p} reads are single reads; leave fastq_2 empty"
        if (mode == 'derive') {
            if (!r.clean_1) error "samplesheet line ${n}: mode derive needs clean_1"
            if (!!r.fastq_2 != !!r.clean_2) error "samplesheet line ${n}: give clean_2 exactly when fastq_2 is given"
        }
        [sample: r.sample, fastq_1: r.fastq_1, fastq_2: r.fastq_2 ?: '', clean_1: r.clean_1 ?: '', clean_2: r.clean_2 ?: '',
         platform: p, single: !r.fastq_2]
    }
    // all rows of a sample: same platform and layout
    out.groupBy { row -> row.sample }.each { s, rs ->
        if (rs*.platform.unique().size() > 1 || rs*.single.unique().size() > 1)
            error "sample ${s}: all its rows need the same platform and the same layout (paired or single)"
        if (mode == 'derive' && rs.size() > 1) error "sample ${s}: mode derive takes one row per sample (join raw files with ';')"
    }
    out
}

workflow {
    workflow.onComplete = {
        log.info(workflow.success ? "readreplay: done, results in ${params.outdir}" : "readreplay: failed, see the messages above")
    }
    if (params.help) { helpMessage(); exit(0) }
    if (!params.input) { helpMessage(); error "--input is required" }
    if (!(params.mode in ['clean', 'derive'])) error "--mode must be 'clean' or 'derive'"

    def sheet = readSheet(params.input.toString(), params.mode)
    // per sample, rows in samplesheet order (lanes or chunks in that order, no sorting)
    def bySample = sheet.groupBy { row -> row.sample }.collect { s, rs ->
        [ [id: s, platform: rs[0].platform, single: rs[0].single],
          rs.collectMany { row -> laneFiles(row.fastq_1) }, rs.collectMany { row -> laneFiles(row.fastq_2) },
          rs.collectMany { row -> laneFiles(row.clean_1) }, rs.collectMany { row -> laneFiles(row.clean_2) } ]
    }

    def masks
    def stats
    if (params.mode == 'clean') {
        def short_ = bySample.findAll { s -> s[0].platform == 'illumina' }
        def long_  = bySample.findAll { s -> s[0].platform != 'illumina' }
        def m = channel.empty()
        def st = channel.empty()
        if (short_) {
            if (!params.host_index) error "--host_index (bowtie2 index prefix) is required for Illumina samples"
            // only the index itself: a FASTA or minimap2 index with the same prefix is not staged
            def iname = file(params.host_index).name
            def idx = files("${params.host_index}.*").findAll { f ->
                f.name.startsWith("${iname}.") && f.name.substring(iname.length() + 1) ==~ /([1-4]|rev\.[12])\.bt2l?/ }
            if (!idx.any { f -> f.name.substring(iname.length() + 1) ==~ /1\.bt2l?/ })
                error "no bowtie2 index found for prefix ${params.host_index} (expected ${iname}.1.bt2 or .1.bt2l)"
            READREPLAY_CLEAN(channel.fromList(short_.collect { s -> [ s[0], s[1], s[2] ] }), idx, file(params.host_index).name)
            m = m.mix(READREPLAY_CLEAN.out.mask)
            st = st.mix(READREPLAY_CLEAN.out.stats)
        }
        if (long_) {
            def need = long_.collect { s -> s[0].platform }.unique()
            def given = [ont: params.host_mmi_ont, hifi: params.host_mmi_hifi]
            def build = need.findAll { p -> !given[p] }
            if (build && !params.host_fasta) error "long reads (${build.join(', ')}) need --host_fasta or --host_mmi_${build[0]}"
            def mmi = channel.fromList(need.findAll { p -> given[p] }.collect { p -> [ p, file(given[p], checkIfExists: true) ] })
            if (build) {
                def fa = file(params.host_fasta, checkIfExists: true)
                // the stored index is reused by later runs, so its name says which genome it was built from:
                // name and MD5 of the content (two files of equal name, size and time are still told apart)
                def key = "${fa.baseName}.${contentMd5(fa).take(16)}"
                MINIMAP2_INDEX(channel.fromList(build.collect { p -> [ preset(p), key, fa ] }))
                mmi = mmi.mix(MINIMAP2_INDEX.out.mmi.map { pre, f -> [ pre == 'map-ont' ? 'ont' : 'hifi', f ] })
            }
            def ls = channel.fromList(long_.collect { s -> [ s[0].platform, s[0], s[1] ] })
                .combine(mmi, by: 0)
                .map { _p, meta, reads, f -> [ meta, reads, f ] }
            READREPLAY_CLEAN_LONG(ls)
            m = m.mix(READREPLAY_CLEAN_LONG.out.mask)
            st = st.mix(READREPLAY_CLEAN_LONG.out.stats)
        }
        masks = m
        stats = st
    } else {
        READREPLAY_DERIVE(channel.fromList(bySample.collect { s -> [ s[0], s[1], s[2], s[3], s[4] ] }))
        masks = READREPLAY_DERIVE.out.mask
        stats = READREPLAY_DERIVE.out.stats
    }

    def verified
    if (!isOff(params.verify)) {
        def raw = channel.fromList(bySample.collect { s -> [ s[0].id, s[1], s[2] ] })
        READREPLAY_VERIFY(masks.map { m, f -> [ m.id, m, f ] }.join(raw).map { _id, m, f, r1, r2 -> [ m, f, r1, r2 ] })
        verified = READREPLAY_VERIFY.out.stats.map { _m, f -> f }.collect()
    } else {
        verified = channel.value([])
    }
    SUMMARY(stats.map { _m, f -> f }.collect(), verified)
}
