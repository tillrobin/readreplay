process READREPLAY_DERIVE {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/masks", mode: params.publish_dir_mode, pattern: '*.rrm'
    publishDir "${params.outdir}/logs", mode: params.publish_dir_mode, pattern: '*.json'

    input:
    tuple val(meta), path(r1, stageAs: 'raw1/*'), path(r2, stageAs: 'raw2/*'), path(c1, stageAs: 'clean1/*'), path(c2, stageAs: 'clean2/*')

    output:
    tuple val(meta), path("${meta.id}.rrm"), emit: mask
    tuple val(meta), path("${meta.id}.derive.json"), emit: stats

    script:
    def r1s = (r1 instanceof List ? r1 : [r1]).join(';')
    def r2s = (r2 instanceof List ? r2 : [r2]).join(';')
    """
    readreplay derive -o '${meta.id}.rrm' --name-style ${params.name_style} --stats '${meta.id}.derive.json' \\
        '${r1s}' '${r2s}' '${c1}' '${c2}'
    """

    stub:
    """
    touch ${meta.id}.rrm
    echo '{"command": "derive"}' > ${meta.id}.derive.json
    """
}
