/* apply: rebuild cleaned read pairs from raw reads and a mask; verify: the same without output,
 * plus MD5 comparison of the raw files. */
#include "rr.h"

#include <getopt.h>
#include <stdlib.h>
#include <string.h>

typedef struct { int mate, index; unsigned long long size; char md5[33]; } rawent_t;

static int parse_rawfiles(const char *tsv, rawent_t **out) {
    int n = 0;
    rawent_t *v = NULL;
    const char *p = strchr(tsv, '\n');                 /* skip header */
    while (p && *++p) {
        rawent_t e;
        memset(&e, 0, sizeof e);
        char md5[64] = { 0 };
        if (sscanf(p, "%d\t%d\t%llu\t%63[^\t]\t", &e.mate, &e.index, &e.size, md5) != 4)
            die("mask: malformed rawfiles section");
        if (strlen(md5) == 32) memcpy(e.md5, md5, 33);
        v = xrealloc(v, (size_t)(n + 1) * sizeof *v);
        v[n++] = e;
        p = strchr(p, '\n');
    }
    *out = v;
    return n;
}

static void split_spec(const char *spec, char ***files, int *n) {
    char *s = xstrdup(spec), *save = NULL;
    *n = 0;
    *files = NULL;
    for (char *f = strtok_r(s, ";", &save); f; f = strtok_r(NULL, ";", &save)) {
        if (!*f) continue;
        *files = xrealloc(*files, (size_t)(*n + 1) * sizeof(char *));
        (*files)[(*n)++] = xstrdup(f);
    }
    free(s);
}

#include <sys/stat.h>
/* Compare file count and sizes with the record in the mask (cheap; catches swapped or wrong files). */
void size_check(const mask_t *M, const char *spec1, const char *spec2) {
    if (!M->rawfiles) return;
    rawent_t *v;
    int nv = parse_rawfiles(M->rawfiles, &v);
    const char *spec[2] = { spec1, spec2 };
    for (int m = 0; m < 2; m++) {
        if (!single_open_check(spec[m])) { free(v); return; }   /* pipes etc.: sizes unknown */
    }
    for (int m = 0; m < 2; m++) {
        char **files;
        int nf;
        split_spec(spec[m], &files, &nf);
        int expect = 0;
        for (int j = 0; j < nv; j++) if (v[j].mate == m + 1) expect++;
        if (expect != nf)
            die("mask records %d file(s) for R%d but %d were given (use --no-size-check to override)", expect, m + 1, nf);
        for (int i = 0; i < nf; i++) {
            struct stat st;
            stat(files[i], &st);
            for (int j = 0; j < nv; j++) {
                if (v[j].mate != m + 1 || v[j].index != i + 1) continue;
                if ((unsigned long long)st.st_size != v[j].size) {
                    int other = 0;
                    for (int k = 0; k < nv; k++)
                        if (v[k].mate != m + 1 && v[k].size == (unsigned long long)st.st_size) other = 1;
                    die("R%d file %s has %llu bytes, mask expects %llu%s (use --no-size-check to override)", m + 1,
                        files[i], (unsigned long long)st.st_size, v[j].size,
                        other ? "; its size matches the other mate - are R1 and R2 swapped?" : "");
                }
            }
            free(files[i]);
        }
        free(files);
    }
    free(v);
}

static void md5_check(const mask_t *M, pairs_t *P) {
    if (!M->rawfiles) die("mask has no record of the raw files; cannot check MD5");
    rawent_t *v;
    int nv = parse_rawfiles(M->rawfiles, &v), checked = 0;
    for (int m = 0; m < 2; m++) {
        for (int i = 0; i < P->r[m].nfiles; i++) {
            for (int j = 0; j < nv; j++) {
                if (v[j].mate != m + 1 || v[j].index != i + 1) continue;
                if (!v[j].md5[0]) continue;
                if (strcmp(v[j].md5, P->r[m].files[i].md5))
                    die("MD5 of %s is %s, mask expects %s", P->r[m].files[i].path, P->r[m].files[i].md5, v[j].md5);
                checked++;
            }
        }
    }
    if (!checked) die("mask stores no MD5 values (written with --no-md5)");
    free(v);
}

/* Read sets that a mask can rebuild (see docs/format.md, "Read sets"). */
enum { SET_CLEAN = 0, SET_TRIMMED = 1, SET_DEHOSTED = 2, SET_QCFAILED = 3, NSETS = 4 };
static const char *SET_NAME[NSETS] = { "clean", "trimmed", "dehosted", "qc-failed" };

static int parse_set(const char *s) {
    for (int i = 0; i < NSETS; i++) if (!strcmp(s, SET_NAME[i])) return i;
    die("--reads must be clean, dehosted, trimmed or qc-failed (got '%s')", s);
}

/* Which mask sections a set needs; dies with a clear message if they are missing. */
static void require_set(const mask_t *M, int set, const char *mpath) {
    if (set == SET_TRIMMED && !(M->qc && M->sum_trimmed.present))
        die("%s cannot rebuild the 'trimmed' set: it was made without --extended "
            "(it records only the pairs that passed both trimming and host removal)", mpath);
    if (set == SET_QCFAILED && !M->qc)
        die("%s cannot list the pairs removed by trimming: it was made without --extended", mpath);
    if (set == SET_DEHOSTED && !(M->host && M->sum_dehosted.present))
        die(M->qc ? "%s cannot rebuild the 'dehosted' set yet: the pairs removed by trimming were not screened "
                    "for host reads (run 'readreplay add-host', or readreplay-clean --extended)"
                  : "%s cannot rebuild the 'dehosted' set: it was made without --extended", mpath);
}

static int run(int argc, char **argv, int verify) {
    static struct option lo[] = {
        { "names", required_argument, 0, 'N' },  { "no-trim", no_argument, 0, 'T' },
        { "no-size-check", no_argument, 0, 'S' }, { "md5", no_argument, 0, 'M' },
        { "stats", required_argument, 0, 's' },  { "quiet", no_argument, 0, 'q' },
        { "reads", required_argument, 0, 'R' },  { "help", no_argument, 0, 'h' }, { 0, 0, 0, 0 } };
    const char *o0 = NULL, *o1 = NULL, *o2 = NULL, *stats = NULL;
    int names = NAMES_KNEADDATA, trim = 1, sizechk = 1, want_md5 = verify, quiet = 0, set = SET_CLEAN, c;
    const char *usage = verify
        ? "usage: readreplay verify [--no-size-check] [--stats FILE] [-q] MASK R1 R2\n"
          "  checks every read set the mask records (clean, and trimmed/dehosted if present) in one pass."
        : "usage: readreplay apply [-o OUT | -1 OUT1 -2 OUT2] [--reads SET] [--names kneaddata|plain|core]\n"
          "                        [--no-trim] [--md5] [--no-size-check] [--stats FILE] [-q] MASK R1 R2\n"
          "  --reads SET  clean     trimmed and host removed (default)\n"
          "               dehosted  host removed, not trimmed: every raw pair not classed as host, at full length\n"
          "               trimmed   trimmed, host not removed: every pair that survived trimming (contains host reads)\n"
          "               qc-failed pairs removed by the trimmer, at full length (used for host screening)\n"
          "               trimmed, dehosted and qc-failed need a mask made with --extended.\n"
          "  --no-trim    the clean pairs at full length (no checksum check); for all non-host pairs use --reads dehosted\n"
          "  MASK '-' passes all pairs unchanged (renaming/interleaving only).";
    while ((c = getopt_long(argc, argv, verify ? "qh" : "o:1:2:qh", lo, NULL)) != -1) {
        switch (c) {
            case 'o': o0 = optarg; break;
            case '1': o1 = optarg; break;
            case '2': o2 = optarg; break;
            case 'N': names = parse_names(optarg); break;
            case 'T': trim = 0; break;
            case 'S': sizechk = 0; break;
            case 'M': want_md5 = 1; break;
            case 's': stats = optarg; break;
            case 'q': quiet = 1; break;
            case 'R':
                if (verify) die("%s", usage);
                set = parse_set(optarg);
                break;
            case 'h': puts(usage); return 0;
            default: die("%s", usage);
        }
    }
    if (argc - optind != 3) die("%s", usage);
    if (o0 && o1) die("-o and -1/-2 are mutually exclusive");
    if (!!o1 != !!o2) die("-1 and -2 must be given together");
    if (!trim && set != SET_CLEAN) die("--no-trim only applies to --reads clean (dehosted and qc-failed are untrimmed already)");
    const char *mpath = argv[optind], *spec1 = argv[optind + 1], *spec2 = argv[optind + 2];
    if (!strcmp(spec1, spec2)) die("R1 and R2 are the same file");

    int all = !strcmp(mpath, "-");
    mask_t M;
    memset(&M, 0, sizeof M);
    if (all) {
        if (verify) die("verify needs a mask");
        if (set != SET_CLEAN) die("--reads needs a mask");
        trim = 0;
        want_md5 = 0;
    } else {
        mask_read(mpath, &M);
        require_set(&M, set, mpath);
        if (sizechk) size_check(&M, spec1, spec2);
    }
    if (set == SET_TRIMMED && !verify && !quiet)
        note("note: the 'trimmed' set still contains the reads classed as host");

    /* sets whose checksums are computed: the one written (apply) or all recorded (verify) */
    int want[NSETS] = { 0, 0, 0, 0 };
    if (!all) {
        if (verify) {
            want[SET_CLEAN] = 1;
            want[SET_TRIMMED] = M.sum_trimmed.present;
            want[SET_DEHOSTED] = M.sum_dehosted.present;
        } else {
            want[set] = 1;
        }
    }
    rrsum_t acc[NSETS];
    memset(acc, 0, sizeof acc);

    writer_t W;
    writer_open(&W, o0, o1, o2, names, !verify);
    pairs_t P;
    pairs_open(&P, spec1, spec2, want_md5);
    const block_t *b1, *b2;
    const rec_t *r1, *r2;
    uint64_t k = 0, x = 0, nout = 0, bases_in = 0, bases[2] = { 0, 0 };
    while (pairs_next(&P, &b1, &r1, &b2, &r2)) {
        uint64_t i = P.n - 1;
        bases_in += r1->sl + r2->sl;
        if (all) {
            writer_pair(&W, b1, r1, 0, r1->sl, b2, r2, 0, r2->sl);
            bases[0] += r1->sl;
            bases[1] += r2->sl;
            nout++;
            continue;
        }
        if (i >= M.n_raw) die("raw input has more pairs than the mask records (%llu); wrong files?", (unsigned long long)M.n_raw);
        const block_t *bb[2] = { b1, b2 };
        const rec_t *rr[2] = { r1, r2 };
        int kept = bit_get(M.keep, i), qc = M.qc ? bit_get(M.qc, i) : kept, host = M.host ? bit_get(M.host, i) : 0;
        /* trimmed coordinates of this pair, if it survived trimming */
        uint32_t to[2] = { 0, 0 }, tl[2] = { r1->sl, r2->sl };
        if (qc) {
            for (int m = 0; m < 2; m++) {
                uint64_t a, z;
                if (kept) {
                    a = M.t5[m] ? M.t5[m][k] : 0;
                    z = M.t3[m] ? M.t3[m][k] : 0;
                } else {
                    a = M.xt5[m] ? M.xt5[m][x] : 0;
                    z = M.xt3[m] ? M.xt3[m][x] : 0;
                }
                if (a + z > tl[m])
                    die("trim lengths exceed the R%d read length at pair %llu; raw files do not match the mask",
                        m + 1, (unsigned long long)i + 1);
                to[m] = (uint32_t)a;
                tl[m] -= (uint32_t)(a + z);
            }
        }
        uint32_t fo[2] = { 0, 0 }, fl[2] = { r1->sl, r2->sl };   /* full length */
        int member[NSETS] = { kept, qc, !host, !qc };
        for (int t = 0; t < NSETS; t++) {
            if (!want[t] || !member[t]) continue;
            int full = t == SET_DEHOSTED || t == SET_QCFAILED || (t == SET_CLEAN && !trim);
            const uint32_t *o = full ? fo : to, *l = full ? fl : tl;
            for (int m = 0; m < 2; m++) rrsum_add(&acc[t], m, bb[m]->d + rr[m]->s + o[m], bb[m]->d + rr[m]->q + o[m], l[m]);
            acc[t].pairs++;
        }
        if (!verify && member[set]) {
            int full = set == SET_DEHOSTED || set == SET_QCFAILED || (set == SET_CLEAN && !trim);
            const uint32_t *o = full ? fo : to, *l = full ? fl : tl;
            writer_pair(&W, b1, r1, o[0], l[0], b2, r2, o[1], l[1]);
            bases[0] += l[0];
            bases[1] += l[1];
            nout++;
        }
        if (kept) k++;
        else if (qc) x++;
    }
    pairs_close(&P);
    writer_close(&W);

    const char *checksum = "not checked";
    if (!all) {
        if (P.n != M.n_raw)
            die("raw input has %llu pairs, the mask records %llu; wrong or truncated files?",
                (unsigned long long)P.n, (unsigned long long)M.n_raw);
        if (k != M.n_kept || x != M.n_xtra) die("internal: kept %llu, mask says %llu", (unsigned long long)k, (unsigned long long)M.n_kept);
        rrsum_t ref[NSETS];
        memset(ref, 0, sizeof ref);
        ref[SET_CLEAN] = (rrsum_t){ 1, M.n_kept, { M.bases[0], M.bases[1] }, { M.dseq[0], M.dseq[1] }, { M.dqual[0], M.dqual[1] } };
        ref[SET_TRIMMED] = M.sum_trimmed;
        ref[SET_DEHOSTED] = M.sum_dehosted;
        int checked = 0;
        for (int t = 0; t < NSETS; t++) {
            if (!want[t] || !ref[t].present || (t == SET_CLEAN && !trim)) continue;
            const rrsum_t *a = &acc[t], *r = &ref[t];
            if (a->pairs != r->pairs || a->bases[0] != r->bases[0] || a->bases[1] != r->bases[1] || a->dseq[0] != r->dseq[0] ||
                a->dseq[1] != r->dseq[1] || a->dqual[0] != r->dqual[0] || a->dqual[1] != r->dqual[1])
                die("output checksum of the '%s' set does not match the mask: the raw files differ from those the mask "
                    "was made from%s", SET_NAME[t], verify ? "" : " (output is invalid)");
            checked++;
        }
        if (want[SET_QCFAILED] && acc[SET_QCFAILED].pairs != M.n_raw - M.n_qc) die("internal: qc-failed count");
        if (checked) checksum = "ok";
        if (want_md5) md5_check(&M, &P);
    }
    FILE *sf = NULL;
    if (stats) {
        sf = fopen(stats, "w");
        if (!sf) die("cannot write %s", stats);
    } else if (!quiet) {
        sf = stderr;
    }
    if (sf) {
        if (verify) {
            fprintf(sf, "{\"command\": \"verify\", \"pairs_raw\": %llu, \"bases_raw\": %llu, \"sets_checked\": [",
                    (unsigned long long)P.n, (unsigned long long)bases_in);
            int first = 1;
            for (int t = 0; t < NSETS; t++) {
                if (!want[t]) continue;
                fprintf(sf, "%s\"%s\"", first ? "" : ", ", SET_NAME[t]);
                first = 0;
            }
            fprintf(sf, "], \"pairs_out\": %llu, \"bases_out\": %llu, \"checksum\": \"%s\", \"md5\": \"%s\"}\n",
                    (unsigned long long)acc[SET_CLEAN].pairs,
                    (unsigned long long)(acc[SET_CLEAN].bases[0] + acc[SET_CLEAN].bases[1]), checksum,
                    want_md5 ? "ok" : "not checked");
        } else {
            fprintf(sf, "{\"command\": \"apply\", \"reads\": \"%s\", \"pairs_raw\": %llu, \"pairs_out\": %llu, \"bases_raw\": %llu, "
                        "\"bases_out\": %llu, \"trimmed\": %s, \"checksum\": \"%s\", \"md5\": \"%s\"}\n",
                    all ? "all" : SET_NAME[set], (unsigned long long)P.n, (unsigned long long)nout,
                    (unsigned long long)bases_in, (unsigned long long)(bases[0] + bases[1]),
                    !all && trim && (set == SET_CLEAN || set == SET_TRIMMED) ? "true" : "false", checksum,
                    want_md5 ? "ok" : "not checked");
        }
        if (sf != stderr && fclose(sf)) die("cannot write %s", stats);
    }
    if (verify && !quiet) note("OK");
    mask_free(&M);
    return 0;
}

int cmd_apply(int argc, char **argv) { return run(argc, argv, 0); }
int cmd_verify(int argc, char **argv) { return run(argc, argv, 1); }
