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

/* names of the raw files the mask records for one mate, in their recorded order */
static char **rawfile_names(const char *tsv, int mate, int *n) {
    char **v = NULL;
    *n = 0;
    const char *p = strchr(tsv, '\n');                 /* skip header */
    while (p && *++p) {
        const char *e = strchr(p, '\n');
        size_t l = e ? (size_t)(e - p) : strlen(p);
        int m = 0, idx = 0, tabs = 0;
        const char *name = p;
        for (size_t i = 0; i < l; i++)
            if (p[i] == '\t' && ++tabs == 4) { name = p + i + 1; break; }
        if (tabs != 4 || sscanf(p, "%d\t%d\t", &m, &idx) != 2) die("mask: malformed rawfiles section");
        if (m == mate) {
            if (idx != *n + 1) die("mask: rawfiles section out of order");
            v = xrealloc(v, (size_t)(*n + 1) * sizeof *v);
            size_t nl = (size_t)(p + l - name);
            v[*n] = xmalloc(nl + 1);
            memcpy(v[*n], name, nl);
            v[*n][nl] = 0;
            (*n)++;
        }
        p = e;
    }
    return v;
}

/* a folder given for a mate stands for the raw files the mask records, in their order */
static char *expand_with_mask(const mask_t *M, const char *spec, int mate) {
    int n = 0;
    static char *const none[1] = { NULL };
    char **v = M->rawfiles ? rawfile_names(M->rawfiles, mate, &n) : NULL;
    char *r = spec_expand(spec, v ? (char *const *)v : M->rawfiles ? none : NULL, n);
    if (!M->rawfiles && spec_has_folder(spec)) {
        free(r);
        die("mask has no record of the raw files; give the files instead of the folder %s", spec);
    }
    for (int i = 0; i < n; i++) free(v[i]);
    free(v);
    return r;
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

#include <errno.h>
#include <sys/stat.h>
/* Compare file count and sizes with the record in the mask (cheap; catches swapped or wrong files). */
void size_check(const mask_t *M, const char *spec1, const char *spec2) {
    if (!M->rawfiles) return;
    rawent_t *v;
    int nv = parse_rawfiles(M->rawfiles, &v);
    const char *spec[2] = { spec1, spec2 };
    int nm = spec2 ? 2 : 1;
    for (int m = 0; m < nm; m++) {
        if (!single_open_check(spec[m])) { free(v); return; }   /* pipes etc.: sizes unknown */
    }
    for (int m = 0; m < nm; m++) {
        char **files;
        int nf;
        split_spec(spec[m], &files, &nf);
        int expect = 0;
        for (int j = 0; j < nv; j++) if (v[j].mate == m + 1) expect++;
        if (expect != nf) {
            if (nm == 1) die("mask records %d file(s) but %d were given (use --no-size-check to override)", expect, nf);
            die("mask records %d file(s) for R%d but %d were given (use --no-size-check to override)", expect, m + 1, nf);
        }
        for (int i = 0; i < nf; i++) {
            struct stat st;
            if (stat(files[i], &st)) die("cannot read %s: %s", files[i], strerror(errno));
            for (int j = 0; j < nv; j++) {
                if (v[j].mate != m + 1 || v[j].index != i + 1) continue;
                if ((unsigned long long)st.st_size != v[j].size) {
                    int other = 0;
                    for (int k = 0; k < nv; k++)
                        if (v[k].mate != m + 1 && v[k].size == (unsigned long long)st.st_size) other = 1;
                    if (nm == 1)
                        die("file %s has %llu bytes, mask expects %llu (use --no-size-check to override)", files[i],
                            (unsigned long long)st.st_size, v[j].size);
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
    int nv = parse_rawfiles(M->rawfiles, &v), checked = 0, total = 0;
    for (int m = 0; m < P->nm; m++) {       /* every recorded file, no more and no fewer (also with --no-size-check) */
        int expect = 0;
        for (int j = 0; j < nv; j++) expect += v[j].mate == m + 1;
        if (expect != P->r[m].nfiles)
            die("mask records %d raw file(s)%s but %d were given: the MD5 check needs exactly the recorded files", expect,
                P->nm == 2 ? (m ? " for R2" : " for R1") : "", P->r[m].nfiles);
    }
    for (int m = 0; m < P->nm; m++) {
        for (int i = 0; i < P->r[m].nfiles; i++) {
            int found = 0;
            total++;
            for (int j = 0; j < nv; j++) {
                if (v[j].mate != m + 1 || v[j].index != i + 1) continue;
                if (found++) die("mask: raw file %d of mate %d is recorded twice", i + 1, m + 1);
                if (!v[j].md5[0]) continue;
                if (strcmp(v[j].md5, P->r[m].files[i].md5))
                    die("MD5 of %s is %s, mask expects %s", P->r[m].files[i].path, P->r[m].files[i].md5, v[j].md5);
                checked++;
            }
            if (!found) die("mask: no record of raw file %d of mate %d", i + 1, m + 1);
        }
    }
    if (!checked)
        die("mask stores no MD5 values (written with --no-md5)%s", M->has_sum_raw ? "" :
            " and no checksum of the raw reads (written before 0.3.0): the raw files cannot be checked completely. "
            "Make a new mask, or replay without this check with --unchecked-raw");
    if (checked != total)                  /* every file or none: a partial record must not count as a full check */
        die("mask stores the MD5 of only %d of %d raw files: the MD5 check is not complete", checked, total);
    free(v);
}

/* Read sets that a mask can rebuild (see docs/format.md, "Read sets"). */
enum { SET_CLEAN = 0, SET_DEHOSTED = 1, NSETS = 2 };
static const char *SET_NAME[NSETS] = { "clean", "dehosted" };

static int parse_set(const char *s) {
    for (int i = 0; i < NSETS; i++) if (!strcmp(s, SET_NAME[i])) return i;
    die("--reads must be clean or dehosted (got '%s')", s);
}

static void require_set(const mask_t *M, int set, const char *mpath) {
    if (set == SET_DEHOSTED && !(M->host && M->sum_dehosted.present))
        die("%s cannot rebuild the 'dehosted' set: it does not record which removed pairs are host "
            "(made with readreplay < 0.2, with --no-dehosted, or with derive)", mpath);
}

static int run(int argc, char **argv, int verify) {
    static struct option lo[] = {
        { "names", required_argument, 0, 'N' },  { "no-trim", no_argument, 0, 'T' },
        { "no-size-check", no_argument, 0, 'S' }, { "md5", no_argument, 0, 'M' },
        { "unchecked-raw", no_argument, 0, 'U' },
        { "stats", required_argument, 0, 's' },  { "quiet", no_argument, 0, 'q' },
        { "reads", required_argument, 0, 'R' },  { "help", no_argument, 0, 'h' }, { 0, 0, 0, 0 } };
    const char *o0 = NULL, *o1 = NULL, *o2 = NULL, *stats = NULL;
    int names = NAMES_KNEADDATA, trim = 1, sizechk = 1, want_md5 = verify, quiet = 0, set = SET_CLEAN, unchecked = 0, c;
    const char *usage = verify
        ? "usage: readreplay verify [--no-size-check] [--stats FILE] [-q] MASK R1 R2   (single-end: MASK READS)\n"
          "  checks the clean set and, if recorded, the dehosted set in one pass, and the MD5 of the raw files.\n"
          "  R1, R2, READS: a file, files joined by ';', or folders: the files the mask records, in that order\n"
          "  --no-size-check   do not compare the raw file sizes with the mask first (checksums still are)\n"
          "  --stats FILE      write the JSON summary to FILE (default: stderr); -q: no summary on stderr"
        : "usage: readreplay apply [-o OUT | -1 OUT1 -2 OUT2] [--reads clean|dehosted] [--no-trim]\n"
          "                        [--names kneaddata|plain|core|raw] [--md5] [--no-size-check] [--stats FILE] [-q] MASK R1 R2\n"
          "       readreplay apply [-o OUT] [options] MASK READS   (single-end mask; MASK '-' passes reads unchanged)\n"
          "  --reads clean     trimmed and host removed (default)\n"
          "  --reads dehosted  host removed, not trimmed: every raw pair not classed as host, at full length,\n"
          "                    including pairs the trimmer removed (masks from readreplay-clean 0.2 or later)\n"
          "  --no-trim         the clean pairs at full length (without the pairs the trimmer removed)\n"
          "  --names           read names: kneaddata name#0/1 (default), plain name/1, core name,\n"
          "                    raw = the raw header line unchanged, comments included (e.g. ONT runid=...)\n"
          "  -o, -1, -2        output files or named pipes (default: stdout, pairs interleaved)\n"
          "  --md5             also check the MD5 of the raw files (slower; 'verify' always does)\n"
          "  --no-size-check   do not compare the raw file sizes with the mask first (checksums still are)\n"
          "  --md5             also check the MD5 of the raw files (always done for masks written before 0.3.0,\n"
          "                    which have no checksum of the raw reads; --unchecked-raw skips it for those)\n"
          "  --stats FILE      write the JSON summary to FILE (default: stderr); -q: no summary on stderr\n"
          "  R1, R2, READS     a file, files joined by ';', or folders: the files the mask records, in that order\n"
          "  MASK '-' passes all pairs or reads unchanged (renaming/interleaving only).";
    while ((c = getopt_long(argc, argv, verify ? "qh" : "o:1:2:qh", lo, NULL)) != -1) {
        switch (c) {
            case 'o': o0 = optarg; break;
            case '1': o1 = optarg; break;
            case '2': o2 = optarg; break;
            case 'N': names = parse_names(optarg); break;
            case 'T': trim = 0; break;
            case 'S': sizechk = 0; break;
            case 'M': want_md5 = 1; break;
            case 'U': unchecked = 1; break;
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
    int nargs = argc - optind;
    if (nargs != 2 && nargs != 3) die("%s", usage);
    if (o0 && o1) die("-o and -1/-2 are mutually exclusive");
    if (!!o1 != !!o2) die("-1 and -2 must be given together");
    if (!trim && set != SET_CLEAN) die("--no-trim only applies to --reads clean (the dehosted set is untrimmed already)");
    const char *mpath = argv[optind], *spec1 = argv[optind + 1], *spec2 = nargs == 3 ? argv[optind + 2] : NULL;
    if (spec2 && !strcmp(spec1, spec2)) die("R1 and R2 are the same file");
    if (!spec2 && o1) die("-1/-2 write pairs; single-end reads are written with -o (default stdout)");

    int all = !strcmp(mpath, "-");
    char *xspec[2] = { NULL, NULL };
    mask_t M;
    memset(&M, 0, sizeof M);
    if (all) {
        if (verify) die("verify needs a mask");
        if (set != SET_CLEAN) die("--reads needs a mask");
        trim = 0;
        want_md5 = 0;
    } else {
        mask_read(mpath, &M);
        if (M.single && spec2) die("%s is a single-end mask: give one raw input (MASK READS), not R1 and R2", mpath);
        if (!M.single && !spec2) die("%s is a paired-end mask: give R1 and R2", mpath);
        require_set(&M, set, mpath);
        xspec[0] = expand_with_mask(&M, spec1, 1);
        spec1 = xspec[0];
        if (spec2) {
            xspec[1] = expand_with_mask(&M, spec2, 2);
            spec2 = xspec[1];
        }
        if (sizechk) size_check(&M, spec1, spec2);
    }

    /* checksums computed: the clean set always (trimmed coordinates, also with --no-trim, as a check
     * that the raw files match), the dehosted set when written or verified */
    int want_dh = !all && (verify ? M.sum_dehosted.present : set == SET_DEHOSTED);
    rrsum_t acc_clean = { 0 }, acc_dh = { 0 };
    rawacc_t acc_raw = { 0 };
    const int want_raw = !all && M.has_sum_raw;
    /* A mask from before 0.3.0 has no checksum of the raw reads: its other checksums do not see changed read
     * names or read boundaries. The MD5 of the raw files stands in for it, unless the user gives that up. */
    if (!all && !M.has_sum_raw && !want_md5) {
        if (!unchecked) want_md5 = 1;
        else if (!quiet)
            note("this mask has no checksum of the raw reads (written before 0.3.0) and --unchecked-raw was given: "
                 "read names and read lengths are not checked");
    }

    const char *outs[4] = { stats, verify || o1 || o0 ? o0 : "-", o1, o2 };      /* no -o, -1, -2: reads on stdout */
    guard_input_spec(spec1);
    guard_input_spec(spec2);
    if (!all) guard_input_file(mpath);
    for (int i = 0; i < 4; i++) check_output(outs[i], i > 0);
    if (o1 && !strcmp(o1, "-") && !strcmp(o2, "-")) die("-1 and -2 cannot both be stdout; use -o for interleaved pairs");
    refuse_same_output(outs, 4);
    for (int i = 0; i < 4; i++) {
        refuse_input_as_output(outs[i], spec1);
        refuse_input_as_output(outs[i], spec2);
        if (!all) refuse_file_as_output(outs[i], mpath);
    }
    pairs_t P;                                        /* raw files first: a wrong name must not empty an earlier output */
    pairs_open(&P, spec1, spec2, want_md5);
    writer_t W;
    writer_open(&W, o0, o1, o2, names, !verify);
    const block_t *b1, *b2;
    const rec_t *r1, *r2;
    uint64_t k = 0, j = 0, nout = 0, bases_in = 0, bases[2] = { 0, 0 };
    const int nm = P.nm;
    while (pairs_next(&P, &b1, &r1, &b2, &r2)) {
        uint64_t i = P.n - 1;
        bases_in += r1->sl + (r2 ? r2->sl : 0);
        if (all) {
            writer_pair(&W, b1, r1, 0, r1->sl, b2, r2, 0, r2 ? r2->sl : 0);
            bases[0] += r1->sl;
            bases[1] += r2 ? r2->sl : 0;
            nout++;
            continue;
        }
        if (i >= M.n_raw) die("raw input has more %s than the mask records (%llu); wrong files?", nm == 1 ? "reads" : "pairs", (unsigned long long)M.n_raw);
        const block_t *bb[2] = { b1, b2 };
        const rec_t *rr[2] = { r1, r2 };
        if (want_raw)
            for (int m = 0; m < nm; m++) rawacc_add(&acc_raw, m, bb[m], rr[m]);
        int kept = bit_get(M.keep, i), is_host = 0;
        if (!kept) {
            if (M.host) is_host = bit_get(M.host, j);
            j++;
        }
        uint32_t to[2] = { 0, 0 }, tl[2] = { r1->sl, r2 ? r2->sl : 0 };   /* trimmed coordinates of a kept pair */
        if (kept) {
            for (int m = 0; m < nm; m++) {
                uint64_t a = M.t5[m] ? M.t5[m][k] : 0, z = M.t3[m] ? M.t3[m][k] : 0;
                if (a + z > tl[m]) {
                    if (nm == 1) die("trim lengths exceed the read length at read %llu; raw files do not match the mask", (unsigned long long)i + 1);
                    die("trim lengths exceed the R%d read length at pair %llu; raw files do not match the mask",
                        m + 1, (unsigned long long)i + 1);
                }
                to[m] = (uint32_t)a;
                tl[m] -= (uint32_t)(a + z);
                rrsum_add(&acc_clean, m, bb[m]->d + rr[m]->s + to[m], bb[m]->d + rr[m]->q + to[m], tl[m]);
            }
            acc_clean.pairs++;
            k++;
        }
        if (want_dh && !is_host) {
            for (int m = 0; m < nm; m++) rrsum_add(&acc_dh, m, bb[m]->d + rr[m]->s, bb[m]->d + rr[m]->q, rr[m]->sl);
            acc_dh.pairs++;
        }
        if (verify) continue;
        int member = set == SET_CLEAN ? kept : !is_host;
        if (!member) continue;
        int full = set != SET_CLEAN || !trim;
        uint32_t o[2] = { full ? 0 : to[0], full ? 0 : to[1] }, l[2] = { full ? r1->sl : tl[0], full ? (r2 ? r2->sl : 0) : tl[1] };
        writer_pair(&W, b1, r1, o[0], l[0], b2, r2, o[1], l[1]);
        bases[0] += l[0];
        bases[1] += l[1];
        nout++;
    }
    pairs_close(&P);
    writer_close(&W);

    const char *checksum = "not checked";
    if (!all) {
        if (P.n != M.n_raw)
            die("raw input has %llu %s, the mask records %llu; wrong or truncated files?", (unsigned long long)P.n,
                nm == 1 ? "reads" : "pairs", (unsigned long long)M.n_raw);
        if (k != M.n_kept || j != M.n_raw - M.n_kept) die("internal: kept %llu, mask says %llu", (unsigned long long)k, (unsigned long long)M.n_kept);
        if (acc_clean.bases[0] != M.bases[0] || acc_clean.bases[1] != M.bases[1] || acc_clean.dseq[0] != M.dseq[0] ||
            acc_clean.dseq[1] != M.dseq[1] || acc_clean.dqual[0] != M.dqual[0] || acc_clean.dqual[1] != M.dqual[1])
            die("output checksum does not match the mask: the raw files differ from those the mask was made from%s",
                verify ? "" : " (output is invalid)");
        if (want_dh) {
            const rrsum_t *a = &acc_dh, *r = &M.sum_dehosted;
            if (a->pairs != r->pairs || a->bases[0] != r->bases[0] || a->bases[1] != r->bases[1] || a->dseq[0] != r->dseq[0] ||
                a->dseq[1] != r->dseq[1] || a->dqual[0] != r->dqual[0] || a->dqual[1] != r->dqual[1])
                die("checksum of the 'dehosted' set does not match the mask: the raw files differ from those the mask "
                    "was made from%s", verify ? "" : " (output is invalid)");
        }
        if (want_raw) {
            rawacc_finish(&acc_raw);
            for (int m = 0; m < nm; m++) {
                if (acc_raw.reads[m] != M.raw_reads[m])
                    die("the raw reads differ from those the mask was made from (names, lengths, bases or qualities%s)%s",
                        nm == 2 ? (m ? " of R2" : " of R1") : "", verify ? "" : " (output is invalid)");
                if ((verify || names == NAMES_RAW) && acc_raw.heads[m] != M.raw_heads[m])
                    die("the header lines of the raw reads differ from those the mask was made from (text after the read name%s)%s",
                        nm == 2 ? (m ? " of R2" : " of R1") : "", verify ? "" : " (output is invalid)");
            }
        }
        checksum = "ok";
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
        if (verify)
            fprintf(sf, "{\"command\": \"verify\", \"layout\": \"%s\", \"pairs_raw\": %llu, \"bases_raw\": %llu, \"sets_checked\": [\"clean\"%s], "
                        "\"pairs_out\": %llu, \"bases_out\": %llu, \"checksum\": \"%s\", \"raw_reads\": \"%s\", \"md5\": \"%s\"}\n",
                    nm == 1 ? "single" : "paired", (unsigned long long)P.n, (unsigned long long)bases_in, want_dh ? ", \"dehosted\"" : "",
                    (unsigned long long)acc_clean.pairs, (unsigned long long)(acc_clean.bases[0] + acc_clean.bases[1]),
                    checksum, want_raw ? "ok" : "not recorded", want_md5 ? "ok" : "not checked");
        else
            fprintf(sf, "{\"command\": \"apply\", \"layout\": \"%s\", \"reads\": \"%s\", \"pairs_raw\": %llu, \"pairs_out\": %llu, \"bases_raw\": %llu, "
                        "\"bases_out\": %llu, \"trimmed\": %s, \"checksum\": \"%s\", \"raw_reads\": \"%s\", \"md5\": \"%s\"}\n",
                    nm == 1 ? "single" : "paired", all ? "all" : SET_NAME[set], (unsigned long long)P.n, (unsigned long long)nout,
                    (unsigned long long)bases_in, (unsigned long long)(bases[0] + bases[1]),
                    !all && trim && set == SET_CLEAN ? "true" : "false", checksum, all ? "not checked" : want_raw ? "ok" : "not recorded",
                    want_md5 ? "ok" : "not checked");
        if (sf != stderr && fclose(sf)) die("cannot write %s", stats);
    }
    if (verify && !quiet) note("OK");
    mask_free(&M);
    free(xspec[0]);
    free(xspec[1]);
    return 0;
}

int cmd_apply(int argc, char **argv) { return run(argc, argv, 0); }
int cmd_verify(int argc, char **argv) { return run(argc, argv, 1); }
