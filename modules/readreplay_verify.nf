process READREPLAY_VERIFY {
    tag "${meta.id}"
    label 'process_low'
    publishDir "${params.outdir}/logs", mode: params.publish_dir_mode, pattern: '*.json'

    input:
    tuple val(meta), path(mask), path(r1, stageAs: 'raw1/?/*'), path(r2, stageAs: 'raw2/?/*')

    output:
    tuple val(meta), path("${meta.id}.verify.json"), emit: stats

    script:
    def r1s = (r1 instanceof List ? r1 : [r1]).join(';')
    def r2l = (r2 instanceof List ? r2 : [r2])
    def r2s = r2l ? "'${r2l.join(';')}'" : ''     // single reads: one input
    """
    readreplay verify --stats '${meta.id}.verify.json' '${mask}' '${r1s}' ${r2s}
    """

    stub:
    """
    echo '{"command": "verify"}' > ${meta.id}.verify.json
    """
}
