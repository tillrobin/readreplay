/* derive: build a mask from raw read pairs and an existing set of cleaned read pairs
 * (e.g. KneadData *_paired_1/2.fastq), which may be in any order. */
#include "rr.h"

#include <getopt.h>
#include <stdlib.h>
#include <string.h>

enum { STYLE_TOKEN = 0, STYLE_KNEADDATA = 1 };

typedef struct {
    const char *spec;
    int mate;
    htab_t t;
    uint64_t n, bases;
} loader_t;

static void *load_clean(void *arg) {
    loader_t *L = arg;
    reader_t R;
    reader_start(&R, L->spec, L->mate, 0);
    ht_init(&L->t, 1u << 20);
    block_t *b;
    while ((b = reader_next(&R))) {
        for (int i = 0; i < b->n; i++) {
            const rec_t *r = &b->r[i];
            size_t kl = name_core_len(b->d + r->h, r->tl);
            key128_t k = hash128(b->d + r->h, kl);
            if (r->sl >= (1u << 31)) die("read too long in %s", L->spec);
            uint32_t crc = rr_crc(rr_crc(0, b->d + r->s, r->sl), b->d + r->q, r->sl);
            if (!ht_insert(&L->t, k, r->sl, crc))
                die("duplicate read name in %s: %.*s", L->spec, (int)(kl < 200 ? kl : 200), b->d + r->h);
            L->n++;
            L->bases += r->sl;
        }
        reader_release(&R, b);
    }
    reader_join(&R);
    return NULL;
}

/* key of a raw read under the chosen naming convention */
static key128_t raw_key(const block_t *b, const rec_t *r, int style, buf_t *tmp) {
    const char *h = b->d + r->h;
    if (style == STYLE_TOKEN) return hash128(h, name_core_len(h, r->tl));
    /* KneadData reformatting: spaces become '.', then the #0/1 or /1 suffix is the pair tag */
    tmp->n = 0;
    buf_put(tmp, h, r->hl);
    for (size_t i = 0; i < tmp->n; i++) if (tmp->d[i] == ' ') tmp->d[i] = '.';
    size_t tl = tmp->n;
    for (size_t i = 0; i < tmp->n; i++) if (tmp->d[i] == '\t') { tl = i; break; }
    return hash128(tmp->d, name_core_len((const char *)tmp->d, tl));
}

/* offset o with raw[o, o+len) == cleaned read (checked via CRC of sequence + quality); -1 if none */
static long find_offset(const block_t *b, const rec_t *r, uint32_t len, uint32_t crc) {
    if (len > r->sl) return -1;
    for (uint32_t o = 0; o + len <= r->sl; o++) {
        uint32_t c = rr_crc(rr_crc(0, b->d + r->s + o, len), b->d + r->q + o, len);
        if (c == crc) return (long)o;
    }
    return -1;
}

int cmd_derive(int argc, char **argv) {
    static struct option lo[] = {
        { "output", required_argument, 0, 'o' }, { "name-style", required_argument, 0, 'n' },
        { "meta", required_argument, 0, 'm' },   { "no-md5", no_argument, 0, 'M' },
        { "stats", required_argument, 0, 's' },  { "quiet", no_argument, 0, 'q' },
        { "help", no_argument, 0, 'h' },         { 0, 0, 0, 0 } };
    const char *usage =
        "usage: readreplay derive -o MASK [--name-style token|kneaddata] [--meta JSON] [--no-md5]\n"
        "                         [--stats FILE] [-q] RAW1 RAW2 CLEAN1 CLEAN2\n"
        "       readreplay derive -o MASK [options] RAW CLEAN   (single-end)\n"
        "  CLEAN1/CLEAN2: cleaned pairs in any order; reads may be trimmed at either end.\n"
        "  --name-style kneaddata: raw headers contained spaces that KneadData turned into '.'";
    const char *out = NULL, *meta = NULL, *stats = NULL;
    int style = STYLE_TOKEN, want_md5 = 1, quiet = 0, c;
    while ((c = getopt_long(argc, argv, "o:qh", lo, NULL)) != -1) {
        switch (c) {
            case 'o': out = optarg; break;
            case 'n':
                if (!strcmp(optarg, "token")) style = STYLE_TOKEN;
                else if (!strcmp(optarg, "kneaddata")) style = STYLE_KNEADDATA;
                else die("--name-style must be token or kneaddata");
                break;
            case 'm': meta = optarg; break;
            case 'M': want_md5 = 0; break;
            case 's': stats = optarg; break;
            case 'q': quiet = 1; break;
            case 'h': puts(usage); return 0;
            default: die("%s", usage);
        }
    }
    int nargs = argc - optind;
    if ((nargs != 4 && nargs != 2) || !out) die("%s", usage);
    const int nm = nargs / 2;
    const char *raw1 = argv[optind], *raw2 = nm == 2 ? argv[optind + 1] : NULL;
    char *metatxt = build_meta(style == STYLE_TOKEN ? "derive" : "derive (kneaddata names)", argc, argv, meta);

    loader_t L[2] = { { argv[optind + nm], 1, { 0 }, 0, 0 }, { nm == 2 ? argv[optind + 3] : NULL, 2, { 0 }, 0, 0 } };
    pthread_t th[2];
    for (int m = 0; m < nm; m++)
        if (pthread_create(&th[m], NULL, load_clean, &L[m])) die("cannot start thread");
    for (int m = 0; m < nm; m++) pthread_join(th[m], NULL);
    if (nm == 2 && L[0].n != L[1].n)
        die("cleaned files differ in read count (%llu vs %llu)", (unsigned long long)L[0].n, (unsigned long long)L[1].n);

    mbuild_t B;
    mb_init(&B);
    B.single = nm == 1;
    pairs_t P;
    pairs_open(&P, raw1, raw2, want_md5);
    const block_t *bb[2];
    const rec_t *rr[2];
    buf_t tmp = { 0 };
    while (pairs_next(&P, &bb[0], &rr[0], &bb[1], &rr[1])) {
        hent_t *e[2] = { NULL, NULL };
        for (int m = 0; m < nm; m++) e[m] = ht_find(&L[m].t, raw_key(bb[m], rr[m], style, &tmp));
        if (!e[0] && !e[1]) { mb_drop(&B); continue; }
        if (nm == 2 && (!e[0] || !e[1]))
            die("raw pair %llu (%.*s) appears in only one of the cleaned files", (unsigned long long)P.n,
                (int)(rr[0]->tl < 200 ? rr[0]->tl : 200), bb[0]->d + rr[0]->h);
        uint32_t off[2] = { 0, 0 }, len[2] = { 0, 0 };
        for (int m = 0; m < nm; m++) {
            if (e[m]->len >> 31) die("raw input contains the read name %.*s twice", (int)(rr[m]->tl < 200 ? rr[m]->tl : 200), bb[m]->d + rr[m]->h);
            len[m] = e[m]->len;
            long o = find_offset(bb[m], rr[m], len[m], e[m]->crc);
            if (o < 0)
                die("cleaned R%d read %.*s is not an unmodified substring of its raw read "
                    "(different raw files, or reads altered beyond trimming)", m + 1,
                    (int)(rr[m]->tl < 200 ? rr[m]->tl : 200), bb[m]->d + rr[m]->h);
            off[m] = (uint32_t)o;
            e[m]->len |= 1u << 31;
        }
        mb_keep(&B, bb[0], rr[0], off[0], len[0], bb[1], rr[1], off[1], len[1]);
    }
    pairs_close(&P);
    buf_free(&tmp);
    if (B.n_kept != L[0].n) {
        uint64_t miss = L[0].n - B.n_kept;
        die("%llu cleaned %s were not found in the raw input; reads are matched by name, so the cleaning tool "
            "must keep the original read names (no renaming)%s", (unsigned long long)miss, nm == 1 ? "reads" : "pairs",
            style == STYLE_TOKEN ? "; if the raw headers contain spaces and the cleaned names contain '.', try --name-style kneaddata" : "");
    }
    char *raw = rawfiles_tsv(&P, want_md5);
    uint64_t bytes = mb_write(&B, out, raw, metatxt);

    FILE *sf = stats ? fopen(stats, "w") : quiet ? NULL : stderr;
    if (stats && !sf) die("cannot write %s", stats);
    if (sf) {
        fprintf(sf, "{\"command\": \"derive\", \"layout\": \"%s\", \"pairs_raw\": %llu, \"pairs_kept\": %llu, \"trimmed_r1\": %llu, "
                    "\"trimmed_r2\": %llu, \"five_prime_trimming\": %s, \"mask_bytes\": %llu}\n",
                nm == 1 ? "single" : "paired", (unsigned long long)B.n_raw, (unsigned long long)B.n_kept, (unsigned long long)B.n_trimmed[0],
                (unsigned long long)B.n_trimmed[1], B.any5[0] || B.any5[1] ? "true" : "false",
                (unsigned long long)bytes);
        if (sf != stderr && fclose(sf)) die("cannot write %s", stats);
    }
    mb_free(&B);
    for (int m = 0; m < nm; m++) ht_free(&L[m].t);
    free(raw);
    free(metatxt);
    return 0;
}
