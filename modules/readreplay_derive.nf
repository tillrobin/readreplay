process READREPLAY_DERIVE {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/masks", mode: params.publish_dir_mode, pattern: '*.rrm'
    publishDir "${params.outdir}/logs", mode: params.publish_dir_mode, pattern: '*.json'

    input:
    tuple val(meta), path(r1, stageAs: 'raw1/?/*'), path(r2, stageAs: 'raw2/?/*'), path(c1, stageAs: 'clean1/?/*'), path(c2, stageAs: 'clean2/?/*')

    output:
    tuple val(meta), path("${meta.id}.rrm"), emit: mask
    tuple val(meta), path("${meta.id}.derive.json"), emit: stats

    script:
    def r1s = (r1 instanceof List ? r1 : [r1]).join(';')
    def r2l = (r2 instanceof List ? r2 : [r2])
    def c1s = (c1 instanceof List ? c1 : [c1]).join(';')
    def c2l = (c2 instanceof List ? c2 : [c2])
    def args = r2l ? "'${r1s}' '${r2l.join(';')}' '${c1s}' '${c2l.join(';')}'" : "'${r1s}' '${c1s}'"   // single reads: RAW CLEAN
    """
    readreplay derive -o '${meta.id}.rrm' --name-style ${params.name_style} --stats '${meta.id}.derive.json' ${args}
    """

    stub:
    """
    touch ${meta.id}.rrm
    echo '{"command": "derive"}' > ${meta.id}.derive.json
    """
}
