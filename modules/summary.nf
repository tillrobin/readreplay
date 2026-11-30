process SUMMARY {
    label 'process_single'
    publishDir "${params.outdir}", mode: params.publish_dir_mode

    input:
    path stats
    path verified

    output:
    path 'readreplay_summary.tsv'

    script:
    """
    #!/usr/bin/env python3
    import glob, json
    rows = []
    for f in sorted(glob.glob('*.clean.json') + glob.glob('*.derive.json')):
        sample = f.rsplit('.', 2)[0]
        d = json.load(open(f))
        v = {}
        try:
            v = json.load(open(sample + '.verify.json'))
        except FileNotFoundError:
            pass
        rows.append([sample, d.get('pairs_raw', ''), d.get('pairs_after_trimming', ''), d.get('pairs_kept', ''),
                     d.get('mask_bytes', ''), v.get('checksum', 'not run'), v.get('md5', 'not run')])
    with open('readreplay_summary.tsv', 'w') as o:
        o.write('sample\\tpairs_raw\\tpairs_after_trimming\\tpairs_kept\\tmask_bytes\\tverify_checksum\\tverify_md5\\n')
        for r in rows:
            o.write('\\t'.join(map(str, r)) + '\\n')
    """
}
