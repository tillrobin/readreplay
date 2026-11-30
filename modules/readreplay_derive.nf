process READREPLAY_DERIVE {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/masks", mode: params.publish_dir_mode, pattern: '*.rrm'
    publishDir "${params.outdir}/logs", mode: params.publish_dir_mode, pattern: '*.json'

    input:
    tuple val(meta), path(r1, stageAs: 'raw/r1_*'), path(r2, stageAs: 'raw/r2_*'), path(c1, stageAs: 'clean/c1_*'), path(c2, stageAs: 'clean/c2_*')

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
