process READREPLAY_CLEAN_LONG {
    // long reads (Nanopore, PacBio HiFi): readreplay-clean --ont / --hifi with a minimap2 index of the host
    tag "${meta.id}"
    label 'process_high'
    publishDir "${params.outdir}/masks", mode: params.publish_dir_mode, pattern: '*.rrm'
    publishDir "${params.outdir}/logs", mode: params.publish_dir_mode, pattern: '*.{log,json}'

    input:
    tuple val(meta), path(reads, stageAs: 'raw1/?/*'), path(mmi)

    output:
    tuple val(meta), path("${meta.id}.rrm"), emit: mask
    tuple val(meta), path("${meta.id}.clean.json"), emit: stats
    path "${meta.id}.*.log", emit: logs

    script:
    def rs = (reads instanceof List ? reads : [reads]).join(';')
    def ext = (params.dehosted.toString().toLowerCase() in ['false', '0', 'no', 'off']) ? '--no-dehosted' : ''
    def minlen = params.long_min_length != null ? "--min-length ${params.long_min_length}" : ''
    def minq = params.long_min_quality != null ? "--min-quality ${params.long_min_quality}" : ''
    def mm2 = params.minimap2_options ? "--minimap2-options '${params.minimap2_options}'" : ''
    """
    readreplay-clean --${meta.platform} -U '${rs}' -x '${mmi}' -o '${meta.id}.rrm' -t ${task.cpus} \\
        ${minlen} ${minq} ${mm2} ${ext} --tmpdir . --stats '${meta.id}.clean.json'
    """

    stub:
    """
    touch ${meta.id}.rrm ${meta.id}.minimap2.log
    echo '{"command": "from-sam", "pairs_raw": 0, "pairs_kept": 0}' > ${meta.id}.clean.json
    """
}

process MINIMAP2_INDEX {
    // host index for long reads, built once per genome (name and MD5 of its content) and preset (map-ont, map-hifi) from --host_fasta
    tag "${preset}"
    label 'process_medium'
    storeDir params.host_mmi_dir ?: "${params.outdir}/host_index"

    input:
    tuple val(preset), val(genome), path(fasta)

    output:
    tuple val(preset), path("${genome}.${preset}.mmi"), emit: mmi

    script:
    """
    minimap2 -t ${task.cpus} -x ${preset} -d index.tmp '${fasta}'
    mv index.tmp '${genome}.${preset}.mmi'
    """

    stub:
    """
    touch '${genome}.${preset}.mmi'
    """
}
