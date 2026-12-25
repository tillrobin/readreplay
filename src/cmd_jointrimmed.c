/* join-trimmed: one stream for one host alignment, so that the dehosted set needs no second pass.
 *
 * Reads the raw pairs and the trimmer's paired output (same order, a subset of the raw pairs) and
 * writes them interleaved, in raw order: each pair that survived trimming as the trimmer wrote it,
 * named name#0/1, name#0/2 (as KneadData names reads, so the aligner treats these reads exactly as
 * in a KneadData run), and each pair the trimmer removed at full length, named name#Q/1, name#Q/2.
 * from-sam takes the alignment of this stream and records both the clean and the dehosted set. */
#include "rr.h"

#include <getopt.h>
#include <stdlib.h>
#include <string.h>

int cmd_join_trimmed(int argc, char **argv) {
    static struct option lo[] = {
        { "output", required_argument, 0, 'o' }, { "stats", required_argument, 0, 's' },
        { "quiet", no_argument, 0, 'q' },        { "single", no_argument, 0, 'U' },
        { "help", no_argument, 0, 'h' },         { 0, 0, 0, 0 } };
    const char *usage =
        "usage: readreplay join-trimmed [-o OUT] [--stats FILE] [-q] RAW1 RAW2 TRIM1 TRIM2\n"
        "       readreplay join-trimmed --single [-o OUT] [--stats FILE] [-q] RAW TRIM\n"
        "  interleaves the trimmed pairs and, at full length and named name#Q/1, name#Q/2, the raw pairs\n"
        "  the trimmer removed, in raw order (OUT default stdout; used by readreplay-clean). With --single: the\n"
        "  same for single reads, trimmed or filtered (name#Q/1).";
    const char *out = NULL, *stats = NULL;
    int quiet = 0, single = 0, c;
    while ((c = getopt_long(argc, argv, "o:qh", lo, NULL)) != -1) {
        switch (c) {
            case 'o': out = optarg; break;
            case 's': stats = optarg; break;
            case 'q': quiet = 1; break;
            case 'U': single = 1; break;
            case 'h': puts(usage); return 0;
            default: die("%s", usage);
        }
    }
    const int nm = single ? 1 : 2;
    if (argc - optind != 2 * nm) die("%s", usage);
    const char *raw1 = argv[optind], *raw2 = single ? NULL : argv[optind + 1];
    const char *t1 = argv[optind + nm], *t2 = single ? NULL : argv[optind + 3];
    if (!single && (!strcmp(raw1, raw2) || !strcmp(t1, t2))) die("R1 and R2 are the same file");
    if (!strcmp(raw1, t1)) die("raw and trimmed input are the same file");

    if (!out) out = "-";                              /* reads on stdout */
    for (int k = optind; k < argc; k++) {
        guard_input_spec(argv[k]);
        refuse_input_as_output(out, argv[k]);
        refuse_input_as_output(stats, argv[k]);
    }
    check_output(out, 1);
    check_output(stats, 0);
    refuse_same_output((const char *[]){ out, stats }, 2);
    writer_t W;
    writer_open(&W, out ? out : "-", NULL, NULL, NAMES_KNEADDATA, 1);
    pairs_t R, T;
    pairs_open(&R, raw1, raw2, 0);
    pairs_open(&T, t1, t2, 0);
    const block_t *rb[2], *tb[2];
    const rec_t *rr[2], *tr[2];
    int have_t = pairs_next(&T, &tb[0], &tr[0], &tb[1], &tr[1]);
    uint64_t n_trim = 0, n_removed = 0;
    while (pairs_next(&R, &rb[0], &rr[0], &rb[1], &rr[1])) {
        size_t rk = name_core_len(rb[0]->d + rr[0]->h, rr[0]->tl);
        if (rk >= 2 && rb[0]->d[rr[0]->h + rk - 2] == '#' && rb[0]->d[rr[0]->h + rk - 1] == 'Q')
            die("raw read %.*s ends in #Q, which readreplay uses as a marker", (int)rr[0]->tl, rb[0]->d + rr[0]->h);
        if (have_t) {
            size_t tk = name_core_len(tb[0]->d + tr[0]->h, tr[0]->tl);
            if (tk == rk && !memcmp(tb[0]->d + tr[0]->h, rb[0]->d + rr[0]->h, rk)) {
                W.names = NAMES_KNEADDATA;
                writer_pair(&W, tb[0], tr[0], 0, tr[0]->sl, tb[1], tr[1], 0, tr[1] ? tr[1]->sl : 0);
                n_trim++;
                have_t = pairs_next(&T, &tb[0], &tr[0], &tb[1], &tr[1]);
                continue;
            }
        }
        W.names = NAMES_SCREEN;
        writer_pair(&W, rb[0], rr[0], 0, rr[0]->sl, rb[1], rr[1], 0, rr[1] ? rr[1]->sl : 0);
        n_removed++;
    }
    if (have_t)
        die("trimmed read %.*s is not among the raw reads, or out of order (wrong files?)", (int)tr[0]->tl, tb[0]->d + tr[0]->h);
    pairs_close(&R);
    pairs_close(&T);
    writer_close(&W);
    FILE *f = stats ? fopen(stats, "w") : quiet ? NULL : stderr;
    if (stats && !f) die("cannot write %s", stats);
    if (f) {
        fprintf(f, "{\"command\": \"join-trimmed\", \"pairs_raw\": %llu, \"pairs_trimmed\": %llu, \"pairs_removed_by_trimming\": %llu}\n",
                (unsigned long long)R.n, (unsigned long long)n_trim, (unsigned long long)n_removed);
        if (f != stderr && fclose(f)) die("cannot write %s", stats);
    }
    return 0;
}
