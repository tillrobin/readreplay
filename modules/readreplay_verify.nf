process READREPLAY_VERIFY {
    tag "${meta.id}"
    label 'process_low'
    publishDir "${params.outdir}/logs", mode: params.publish_dir_mode, pattern: '*.json'

    input:
    tuple val(meta), path(mask), path(r1, stageAs: 'raw/r1_*'), path(r2, stageAs: 'raw/r2_*')

    output:
    tuple val(meta), path("${meta.id}.verify.json"), emit: stats

    script:
    def r1s = (r1 instanceof List ? r1 : [r1]).join(';')
    def r2s = (r2 instanceof List ? r2 : [r2]).join(';')
    """
    readreplay verify --stats '${meta.id}.verify.json' '${mask}' '${r1s}' '${r2s}'
    """

    stub:
    """
    echo '{"command": "verify"}' > ${meta.id}.verify.json
    """
}
