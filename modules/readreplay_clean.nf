process READREPLAY_CLEAN {
    tag "${meta.id}"
    label 'process_high'
    publishDir "${params.outdir}/masks", mode: params.publish_dir_mode, pattern: '*.rrm'
    publishDir "${params.outdir}/logs", mode: params.publish_dir_mode, pattern: '*.{log,json}'

    input:
    tuple val(meta), path(r1, stageAs: 'raw1/?/*'), path(r2, stageAs: 'raw2/?/*')
    path index_files
    val index_name

    output:
    tuple val(meta), path("${meta.id}.rrm"), emit: mask
    tuple val(meta), path("${meta.id}.clean.json"), emit: stats
    path "${meta.id}.*.log", emit: logs

    script:
    def r1s = (r1 instanceof List ? r1 : [r1]).join(';')
    def r2l = (r2 instanceof List ? r2 : [r2])
    def inputs = r2l ? "-1 '${r1s}' -2 '${r2l.join(';')}'" : "-U '${r1s}'"     // no R2: single-end
    def trim = params.trimmomatic_options ? "--trimmomatic-options '${params.trimmomatic_options}'" : ''
    // --dehosted false may arrive as the string 'false' (newer Nextflow versions)
    def ext = (params.dehosted.toString().toLowerCase() in ['false', '0', 'no', 'off']) ? '--no-dehosted' : ''
    """
    readreplay-clean ${inputs} -x '${index_name}' -o '${meta.id}.rrm' -t ${task.cpus} \\
        --sequencer-source ${params.sequencer_source} ${trim} ${ext} \\
        --bowtie2-options '${params.bowtie2_options}' --tmpdir . --stats '${meta.id}.clean.json'
    """

    stub:
    """
    touch ${meta.id}.rrm ${meta.id}.trimmomatic.log ${meta.id}.bowtie2.log
    echo '{"command": "from-sam", "pairs_raw": 0, "pairs_kept": 0}' > ${meta.id}.clean.json
    """
}
