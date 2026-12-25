/* from-sam: build a mask directly from the host-alignment SAM of the trimmed reads.
 *
 * Expected input (what readreplay-clean produces): trimmed pairs interleaved into one
 * single-end stream (R1, R2, R1, R2, ...), aligned with `bowtie2 -U - --reorder`, so the
 * SAM lists every trimmed read once, in input order. A pair is kept when neither mate
 * aligned (KneadData "strict" decontamination). Pairs absent from the SAM were removed by
 * the trimmer. Optionally the kept pairs are written at the same time, so a downstream
 * profiler can run without any intermediate files. */
#include "rr.h"

#include <errno.h>
#include <getopt.h>
#include <stdlib.h>
#include <string.h>

/* returns 0 at EOF; splits line in place */
int sam_next(FILE *f, char **line, size_t *cap, samrec_t *s, uint64_t *lineno) {
    for (;;) {
        ssize_t n = getline(line, cap, f);
        if (n < 0) {
            if (ferror(f)) die("read error on SAM input: %s", strerror(errno));
            return 0;
        }
        (*lineno)++;
        if (n && (*line)[n - 1] == '\n') (*line)[--n] = 0;
        if (n && (*line)[n - 1] == '\r') (*line)[--n] = 0;
        if (!n || (*line)[0] == '@') continue;
        char *fld[11];
        char *p = *line;
        for (int i = 0; i < 11; i++) {
            fld[i] = p;
            char *t = strchr(p, '\t');
            if (!t) {
                if (i < 10) die("SAM line %llu has fewer than 11 fields", (unsigned long long)*lineno);
                p = NULL;
                break;
            }
            *t = 0;
            p = t + 1;
        }
        s->name = fld[0];
        char *end;
        unsigned long fl = strtoul(fld[1], &end, 10);
        if (*end || fl > 0xffff) die("SAM line %llu: invalid FLAG", (unsigned long long)*lineno);
        /* supplementary records (minimap2: further pieces of a long read) carry no new read; the
         * read's primary record, which every read has exactly once, decides */
        if (fl & 0x800) continue;
        s->flag = (unsigned)fl;
        s->seq = fld[9];
        s->qual = fld[10];
        s->len = strlen(s->seq);
        /* a read without bases: minimap2 writes an empty SEQ and QUAL '*' */
        if (!s->len && !strcmp(s->qual, "*")) s->qual = s->seq;
        /* QUAL '*' means "no qualities", except for a single base of quality 9, whose QUAL is also '*'; the
         * comparison with the raw read decides */
        if (!strcmp(s->qual, "*") && (s->len != 1 || s->seq[0] == '*')) die("SAM line %llu has no base qualities (QUAL '*')", (unsigned long long)*lineno);
        if (strlen(s->qual) != s->len) die("SAM line %llu: SEQ and QUAL lengths differ", (unsigned long long)*lineno);
        if (s->flag & 0x100)
            die("SAM contains secondary alignments (line %llu); run bowtie2 without -k/-a, minimap2 with --secondary=no",
                (unsigned long long)*lineno);
        if (s->flag & 0x1)
            die("SAM line %llu is a paired-end alignment; align the interleaved reads as single-end (-U)",
                (unsigned long long)*lineno);
        s->core = name_core_len(s->name, strlen(s->name));
        if (s->flag & 0x10) {
            /* aligned to the reverse strand: SAM stores the reverse complement; restore the read */
            static unsigned char comp[256];
            if (!comp['A']) {
                for (int i = 0; i < 256; i++) comp[i] = (unsigned char)i;
                const char *a = "ACGTNacgtnRYKMBVDHrykmbvdh", *b = "TGCANtgcanYRMKVBHDyrmkvbhd";
                for (int i = 0; a[i]; i++) comp[(unsigned char)a[i]] = (unsigned char)b[i];
            }
            for (size_t i = 0, j = s->len ? s->len - 1 : 0; s->len && i <= j; i++, j--) {
                unsigned char x = comp[(unsigned char)s->seq[i]], y = comp[(unsigned char)s->seq[j]];
                s->seq[i] = (char)y;
                s->seq[j] = (char)x;
                char q = s->qual[i];
                s->qual[i] = s->qual[j];
                s->qual[j] = q;
                if (j == 0) break;
            }
        }
        return 1;
    }
}

int sam_next_pair(FILE *f, char *line[2], size_t cap[2], samrec_t s[2], uint64_t *lineno) {
    if (!sam_next(f, &line[0], &cap[0], &s[0], lineno)) return 0;
    if (!sam_next(f, &line[1], &cap[1], &s[1], lineno)) die("SAM ends after an unpaired record (%s)", s[0].name);
    if (s[0].core != s[1].core || memcmp(s[0].name, s[1].name, s[0].core))
        die("SAM records are not in interleaved pair order at line %llu (%s / %s); was bowtie2 run with --reorder?",
            (unsigned long long)*lineno, s[0].name, s[1].name);
    for (int m = 0; m < 2; m++) {
        size_t nl = strlen(s[m].name);
        if (s[m].core < nl && s[m].name[nl - 1] != (m ? '2' : '1'))
            die("SAM line %llu: expected mate %d but found %s", (unsigned long long)*lineno - 1 + (uint64_t)m, m + 1, s[m].name);
    }
    return 1;
}

/* bases as in the raw read; minimap2 writes U (direct RNA reads) as T */
static int same_seq(const char *raw, const char *sam, size_t n) {
    if (!memcmp(raw, sam, n)) return 1;
    for (size_t i = 0; i < n; i++)
        if (raw[i] != sam[i] && !(raw[i] == 'U' && sam[i] == 'T') && !(raw[i] == 'u' && sam[i] == 't')) return 0;
    return 1;
}

/* added to the message when a read does not match */
static const char *u_hint(const block_t *b, const rec_t *r) {
    return memchr(b->d + r->s, 'U', r->sl) ? "; it contains U (RNA), which bowtie2 turns into N: use raw reads with T instead" : "";
}

static long find_exact(const block_t *b, const rec_t *r, const char *seq, const char *qual, size_t len) {
    if (len > r->sl || (!len && r->sl)) return -1;      /* SEQ missing for a read that has bases */
    const char *S = b->d + r->s, *Q = b->d + r->q;
    for (size_t o = 0; o + len <= r->sl; o++)
        if (!memcmp(Q + o, qual, len) && same_seq(S + o, seq, len)) return (long)o;
    return -1;
}

int cmd_from_sam(int argc, char **argv) {
    static struct option lo[] = {
        { "output", required_argument, 0, 'o' }, { "emit", required_argument, 0, 'e' },
        { "names", required_argument, 0, 'N' },  { "meta", required_argument, 0, 'm' },
        { "no-md5", no_argument, 0, 'M' },       { "stats", required_argument, 0, 's' },
        { "quiet", no_argument, 0, 'q' },        { "no-dehosted", no_argument, 0, 'X' },
        { "single", no_argument, 0, 'U' },       { "help", no_argument, 0, 'h' }, { 0, 0, 0, 0 } };
    const char *usage =
        "usage: readreplay from-sam -o MASK [--emit OUT | -1 OUT1 -2 OUT2] [--names STYLE]\n"
        "                           [--meta JSON] [--no-md5] [--no-dehosted] [--stats FILE] [-q] RAW1 RAW2 [SAM]\n"
        "       readreplay from-sam --single -o MASK [--emit OUT] [options] RAW [SAM]   (single-end reads)\n"
        "  SAM (default stdin): single-end alignment, made with --reorder, of the interleaved trimmed pairs,\n"
        "  as written by 'readreplay join-trimmed': pairs the trimmer removed follow at full length, named\n"
        "  name#Q/1, name#Q/2. When every raw pair is in the SAM, the mask also records the 'dehosted' set\n"
        "  (host removed, untrimmed); --no-dehosted leaves it out. With --single the SAM holds one record per\n"
        "  read (bowtie2, or minimap2 -a --secondary=no; its supplementary records are skipped).\n"
        "  --names: read names of the emitted reads, as in 'readreplay apply'.";
    const char *out = NULL, *emit = NULL, *e1 = NULL, *e2 = NULL, *meta = NULL, *stats = NULL;
    int names = NAMES_KNEADDATA, want_md5 = 1, quiet = 0, dh = 1, single = 0, c;
    while ((c = getopt_long(argc, argv, "o:1:2:qh", lo, NULL)) != -1) {
        switch (c) {
            case 'o': out = optarg; break;
            case 'e': emit = optarg; break;
            case '1': e1 = optarg; break;
            case '2': e2 = optarg; break;
            case 'N': names = parse_names(optarg); break;
            case 'm': meta = optarg; break;
            case 'M': want_md5 = 0; break;
            case 's': stats = optarg; break;
            case 'q': quiet = 1; break;
            case 'X': dh = 0; break;
            case 'U': single = 1; break;
            case 'h': puts(usage); return 0;
            default: die("%s", usage);
        }
    }
    int nargs = argc - optind;
    const int nm = single ? 1 : 2;
    if (nargs != nm && nargs != nm + 1) die("%s", usage);
    if (!out) die("%s", usage);
    if (emit && e1) die("--emit and -1/-2 are mutually exclusive");
    if (!!e1 != !!e2) die("-1 and -2 must be given together");
    if (single && e1) die("-1/-2 write pairs; with --single use --emit");
    const char *samp = nargs == nm + 1 ? argv[optind + nm] : "-";
    FILE *sf_in = strcmp(samp, "-") ? fopen(samp, "r") : stdin;
    if (!sf_in) die("cannot open %s: %s", samp, strerror(errno));
    setvbuf(sf_in, NULL, _IOFBF, 4u << 20);
    if (emit && !strcmp(emit, "-") && sf_in == stdin) { /* fine: SAM on stdin, reads on stdout */ }
    char *metatxt = build_meta("from-sam", argc, argv, meta);

    const char *outs[5] = { out, stats, emit, e1, e2 };
    for (int k = optind; k < argc; k++) guard_input_spec(argv[k]);
    guard_input_file(meta);
    if (strcmp(samp, "-")) guard_input_file(samp);
    else guard_stdin();
    for (int i = 0; i < 5; i++) {
        for (int k = optind; k < argc; k++) refuse_input_as_output(outs[i], argv[k]);
        refuse_file_as_output(outs[i], meta);
        if (strcmp(samp, "-")) refuse_file_as_output(outs[i], samp);
        else refuse_stdin_as_output(outs[i]);
        check_output(outs[i], i >= 2);
    }
    if (e1 && !strcmp(e1, "-") && !strcmp(e2, "-")) die("-1 and -2 cannot both be stdout; use --emit for interleaved pairs");
    refuse_same_output(outs, 5);
    check_mask_output(out);
    writer_t W;
    writer_open(&W, emit, e1, e2, names, emit || e1);
    mbuild_t B;
    mb_init(&B);
    B.single = single;
    if (dh) mb_dehosted(&B);
    pairs_t P;
    pairs_open(&P, argv[optind], single ? NULL : argv[optind + 1], want_md5);

    char *line[2] = { NULL, NULL };
    size_t cap[2] = { 0, 0 };
    uint64_t lineno = 0, sam_pairs = 0, host_pairs = 0, scr_pairs = 0, scr_host = 0;
    samrec_t s[2];
    const block_t *bb[2] = { NULL, NULL };
    const rec_t *rr[2] = { NULL, NULL };
    for (;;) {
        if (single ? !sam_next(sf_in, &line[0], &cap[0], &s[0], &lineno) : !sam_next_pair(sf_in, line, cap, s, &lineno)) break;
        /* name#Q: a pair the trimmer removed, aligned at full length (join-trimmed) */
        int scr = s[0].core >= 2 && s[0].name[s[0].core - 2] == '#' && s[0].name[s[0].core - 1] == 'Q';
        if (scr)
            for (int m = 0; m < nm; m++) s[m].core -= 2;
        /* advance through raw pairs; those skipped were removed by the trimmer */
        for (;;) {
            if (!pairs_next(&P, &bb[0], &rr[0], &bb[1], &rr[1]))
                die("read %s from the SAM was not found in the raw input (order differs, or wrong raw files)", s[0].name);
            mb_raw(&B, bb[0], rr[0], bb[1], rr[1]);
            size_t kl = name_core_len(bb[0]->d + rr[0]->h, rr[0]->tl);
            if (kl == s[0].core && !memcmp(bb[0]->d + rr[0]->h, s[0].name, kl)) break;
            mb_drop(&B);
        }
        if (scr) {
            for (int m = 0; m < nm; m++)
                if (s[m].len != rr[m]->sl || !same_seq(bb[m]->d + rr[m]->s, s[m].seq, s[m].len) ||
                    memcmp(s[m].qual, bb[m]->d + rr[m]->q, s[m].len))
                    die("R%d read %s in the SAM is marked as removed by trimming (#Q) but is not the full-length raw read%s",
                        m + 1, s[m].name, u_hint(bb[m], rr[m]));
            int is_host = !((s[0].flag & 4) && (single || (s[1].flag & 4)));
            scr_pairs++;
            if (is_host) scr_host++;
            if (!dh) {
                mb_drop(&B);
                continue;
            }
            mb_screened(&B, is_host);
            if (!is_host) {
                for (int m = 0; m < nm; m++) rrsum_add(&B.sum_dehosted, m, bb[m]->d + rr[m]->s, bb[m]->d + rr[m]->q, rr[m]->sl);
                B.sum_dehosted.pairs++;
            }
            continue;
        }
        sam_pairs++;
        int keep = (s[0].flag & 4) && (single || (s[1].flag & 4));
        if (!keep) {
            host_pairs++;
            mb_host(&B);
            continue;
        }
        uint32_t off[2] = { 0, 0 }, len[2] = { 0, 0 };
        for (int m = 0; m < nm; m++) {
            long o = find_exact(bb[m], rr[m], s[m].seq, s[m].qual, s[m].len);
            if (o < 0)
                die("R%d read %s in the SAM is not an unmodified substring of the raw read "
                    "(quality encoding changed, or wrong raw files?)%s", m + 1, s[m].name, u_hint(bb[m], rr[m]));
            off[m] = (uint32_t)o;
            len[m] = (uint32_t)s[m].len;
        }
        mb_keep(&B, bb[0], rr[0], off[0], len[0], bb[1], rr[1], off[1], len[1]);
        if (dh) {   /* kept pairs belong to the dehosted set too, at full length */
            for (int m = 0; m < nm; m++) rrsum_add(&B.sum_dehosted, m, bb[m]->d + rr[m]->s, bb[m]->d + rr[m]->q, rr[m]->sl);
            B.sum_dehosted.pairs++;
        }
        writer_pair(&W, bb[0], rr[0], off[0], len[0], bb[1], rr[1], off[1], len[1]);
    }
    while (pairs_next(&P, &bb[0], &rr[0], &bb[1], &rr[1])) {
        mb_raw(&B, bb[0], rr[0], bb[1], rr[1]);
        mb_drop(&B);
    }
    pairs_close(&P);
    writer_close(&W);
    if (sf_in != stdin) fclose(sf_in);
    free(line[0]);
    free(line[1]);

    int dh_written = dh && !B.n_missing;
    if (B.n_raw && !sam_pairs)             /* legitimate only if the trimmer removed every read */
        note("warning: the SAM holds no record although there are %llu raw %s: the mask keeps nothing",
             (unsigned long long)B.n_raw, single ? "reads" : "pairs");
    if (dh && B.n_missing && !quiet)
        note("note: %llu raw pairs are not in the SAM (run without join-trimmed?); the dehosted set is not recorded",
             (unsigned long long)B.n_missing);
    if (dh_written && (B.n_host != host_pairs + scr_host || B.n_raw != sam_pairs + scr_pairs))
        die("internal: dehosted counts differ from the SAM");
    char *raw = rawfiles_tsv(&P, want_md5);
    uint64_t bytes = mb_write(&B, out, raw, metatxt);
    FILE *sf = stats ? fopen(stats, "w") : quiet ? NULL : stderr;
    if (stats && !sf) die("cannot write %s", stats);
    if (sf) {
        fprintf(sf, "{\"command\": \"from-sam\", \"layout\": \"%s\", \"pairs_raw\": %llu, \"pairs_after_trimming\": %llu, "
                    "\"pairs_host\": %llu, \"pairs_kept\": %llu, \"trimmed_r1\": %llu, \"trimmed_r2\": %llu, "
                    "\"five_prime_trimming\": %s, \"bases_kept\": %llu, \"pairs_screened_untrimmed\": %llu, \"pairs_screened_host\": %llu, \"dehosted\": %s, \"mask_bytes\": %llu}\n",
                single ? "single" : "paired", (unsigned long long)B.n_raw, (unsigned long long)sam_pairs, (unsigned long long)host_pairs,
                (unsigned long long)B.n_kept, (unsigned long long)B.n_trimmed[0], (unsigned long long)B.n_trimmed[1],
                B.any5[0] || B.any5[1] ? "true" : "false",
                (unsigned long long)(B.bases[0] + B.bases[1]), (unsigned long long)scr_pairs, (unsigned long long)scr_host,
                dh_written ? "true" : "false", (unsigned long long)bytes);
        if (sf != stderr && fclose(sf)) die("cannot write %s", stats);
    }
    mb_free(&B);
    free(raw);
    free(metatxt);
    return 0;
}
