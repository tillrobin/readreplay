/* derive: build a mask from raw read pairs and an existing set of cleaned read pairs
 * (e.g. KneadData *_paired_1/2.fastq), which may be in any order. */
#include "rr.h"

#include <getopt.h>
#include <stdlib.h>
#include <string.h>

enum { STYLE_TOKEN = 0, STYLE_KNEADDATA = 1 };

/* What is remembered of a cleaned read: its length (bit 31: found in the raw input), the CRC-32 of
 * its sequence followed by its quality values, and its anchor (see below; 0 if shorter than that). */
typedef struct { uint32_t len, crc, anchor; } cval_t;
#define FOUND (1u << 31)

/* The cleaned reads of both mates. R1 and R2 nearly always list the same names in the same order, so
 * one key set serves both, and read i of R2 has the name of read i of R1. From the first R2 read for
 * which this does not hold, R2 has a key set of its own (own2): files in different orders, or names
 * that differ between the mates. */
typedef struct {
    keyset_t t[2];
    int own2;
    cval_t *v[2];
    uint64_t n[2], cap[2];
} clean_t;

/* Anchor: polynomial hash (mod 2^64) of the first RR_ANCHOR_K positions of a cleaned read, each taken
 * as one number, base + 256 x quality value (qualities too, so homopolymer reads do not match at every
 * offset). A raw read is scanned with the same hash rolled along it, so the full CRC is computed only
 * where the first positions agree: linear in the read length instead of (5' trim x read length), which
 * matters for long reads. The anchor is only a prefilter; a match is still decided by the CRC, and the
 * scan runs from offset 0 upwards, so the offset found is the same as with a plain scan. */
#define RR_ANCHOR_K 32
#define RR_ANCHOR_P 0x9E3779B97F4A7C15ull
static uint64_t anchor_pw[RR_ANCHOR_K];             /* RR_ANCHOR_P^(K-1-i) mod 2^64 */
static void anchor_init(void) {
    uint64_t p = 1;
    for (int i = RR_ANCHOR_K - 1; i >= 0; i--, p *= RR_ANCHOR_P) anchor_pw[i] = p;
}
static inline uint64_t anchor_sym(const char *s, const char *q, size_t i) {
    return (uint64_t)((unsigned)(unsigned char)s[i] | (unsigned)(unsigned char)q[i] << 8);
}
/* a sum of products rather than Horner's rule: the same value, but the multiplications can overlap */
static inline uint64_t anchor_hash(const char *s, const char *q) {
    uint64_t h = 0;
    for (size_t i = 0; i < RR_ANCHOR_K; i++) h += anchor_sym(s, q, i) * anchor_pw[i];
    return h;
}
static inline uint32_t anchor_of(uint64_t h) { return (uint32_t)(h >> 32); }

/* Reads the cleaned files of mates lo to hi - 1 side by side. Names are looked up in batches: the memory
 * each lookup needs is requested ahead, as nearly every one would otherwise wait for main memory. */
#define LOAD_BATCH 128
typedef struct { clean_t *C; char *const *spec; int lo, hi; } loader_t;
static void *load_mates(void *arg) {
    const loader_t *L = arg;
    clean_t *C = L->C;
    char *const *spec = L->spec;
    const int lo = L->lo, hi = L->hi;
    reader_t R[2];
    block_t *b[2] = { NULL, NULL };
    int i[2] = { 0, 0 };
    key128_t key[2][LOAD_BATCH];
    for (int m = lo; m < hi; m++) reader_start(&R[m], spec[m], m + 1, 0);
    for (int m = lo; m < hi; m++) b[m] = reader_next(&R[m]);
    while (b[0] || b[1]) {
        int n = LOAD_BATCH;
        for (int m = lo; m < hi; m++)
            if (b[m] && b[m]->n - i[m] < n) n = b[m]->n - i[m];
        for (int m = lo; m < hi; m++) {
            if (!b[m]) continue;                     /* one file is longer: counted, reported by the caller */
            const rec_t *r = &b[m]->r[i[m]], *r0 = m && b[0] ? &b[0]->r[i[0]] : NULL;
            for (int j = 0; j < n; j++) {
                const char *h = b[m]->d + r[j].h;
                const size_t kl = name_core_len(h, r[j].tl);
                if (r0 && name_core_len(b[0]->d + r0[j].h, r0[j].tl) == kl && !memcmp(b[0]->d + r0[j].h, h, kl)) {
                    key[1][j] = key[0][j];
                    if (!C->own2) continue;
                } else {
                    key[m][j] = hash128(h, kl);
                }
                if (!m || C->own2) ks_prefetch(&C->t[m], key[m][j]);
            }
        }
        for (int m = lo; m < hi; m++) {
            if (!b[m]) continue;
            if (C->n[m] + (uint64_t)n > C->cap[m]) {
                C->cap[m] = C->cap[m] < 4096 ? 4096 : C->cap[m] + C->cap[m] / 2;
                C->v[m] = xrealloc(C->v[m], (size_t)C->cap[m] * sizeof(cval_t));
            }
            for (int j = 0; j < n; j++) {
                const rec_t *r = &b[m]->r[i[m] + j];
                const char *s = b[m]->d + r->s, *q = b[m]->d + r->q;
                if (m && !C->own2 && !(C->n[1] < C->t[0].n && key_eq(&C->t[0].k[C->n[1]], key[1][j]))) {
                    ks_copy(&C->t[1], &C->t[0], C->n[1]);
                    C->own2 = 1;
                }
                if ((!m || C->own2) && !ks_add(&C->t[m], key[m][j])) {
                    const size_t kl = name_core_len(b[m]->d + r->h, r->tl);
                    die("duplicate read name in %s: %.*s", spec[m], (int)(kl < 200 ? kl : 200), b[m]->d + r->h);
                }
                if (r->sl >= FOUND) die("read too long in %s", spec[m]);
                C->v[m][C->n[m]++] = (cval_t){ r->sl, rr_crc(rr_crc(0, s, r->sl), q, r->sl),
                                               r->sl >= RR_ANCHOR_K ? anchor_of(anchor_hash(s, q)) : 0 };
            }
        }
        for (int m = lo; m < hi; m++) {
            if (!b[m] || (i[m] += n) < b[m]->n) continue;
            reader_release(&R[m], b[m]);
            b[m] = reader_next(&R[m]);
            i[m] = 0;
        }
    }
    for (int m = lo; m < hi; m++) reader_join(&R[m]);
    return NULL;
}

static void load_clean(clean_t *C, char *const *spec, int nm) {
    memset(C, 0, sizeof *C);
    ks_init(&C->t[0]);
    loader_t L[2] = { { C, spec, 0, nm }, { C, spec, 1, 2 } };
    int files = 1;
    for (int m = 0; m < nm; m++) {
        char *x = spec_expand(spec[m], NULL, 0);
        files &= single_open_check(x);
        free(x);
    }
    if (nm == 1 || files) {
        load_mates(&L[0]);
        return;
    }
    /* pipes: their producer may write all of R1 before R2, so each mate is read on its own */
    ks_init(&C->t[1]);
    C->own2 = 1;
    L[0].hi = 1;
    pthread_t th;
    if (pthread_create(&th, NULL, load_mates, &L[1])) die("cannot start thread");
    load_mates(&L[0]);
    pthread_join(th, NULL);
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

static inline int crc_at(const block_t *b, const rec_t *r, uint32_t o, uint32_t len, uint32_t crc) {
    return rr_crc(rr_crc(0, b->d + r->s + o, len), b->d + r->q + o, len) == crc;
}
/* first offset o with raw[o, o+len) == cleaned read (checked via CRC of sequence + quality); -1 if none */
static long find_offset(const block_t *b, const rec_t *r, uint32_t len, uint32_t crc, uint32_t anchor) {
    if (len > r->sl) return -1;
    if (len < RR_ANCHOR_K) {                         /* short cleaned read: plain scan */
        for (uint32_t o = 0; o + len <= r->sl; o++)
            if (crc_at(b, r, o, len, crc)) return (long)o;
        return -1;
    }
    const uint64_t pk = anchor_pw[0];
    const char *s = b->d + r->s, *q = b->d + r->q;
    uint64_t h = anchor_hash(s, q);
    for (uint32_t o = 0;; o++) {
        if (anchor_of(h) == anchor && crc_at(b, r, o, len, crc)) return (long)o;
        if (o + len >= r->sl) return -1;              /* next offset would run past the raw read */
        h = (h - anchor_sym(s, q, o) * pk) * RR_ANCHOR_P + anchor_sym(s, q, (size_t)o + RR_ANCHOR_K);
    }
}

/* Keys of the raw reads of one mate, computed for a whole block when its first read comes, so that the
 * memory a lookup needs can be requested some reads ahead. */
#define LOOK_AHEAD 12
typedef struct { key128_t *k; int cap; } keyring_t;
static key128_t next_key(keyring_t *K, const block_t *b, const rec_t *r, int style, const keyset_t *t, buf_t *tmp) {
    const int i = (int)(r - b->r);
    if (i == 0) {
        if (b->n > K->cap) {
            K->cap = b->n;
            K->k = xrealloc(K->k, (size_t)K->cap * sizeof *K->k);
        }
        for (int j = 0; j < b->n; j++) {
            K->k[j] = raw_key(b, &b->r[j], style, tmp);
            if (j < LOOK_AHEAD) ks_prefetch(t, K->k[j]);
        }
    }
    if (i + LOOK_AHEAD < b->n) ks_prefetch(t, K->k[i + LOOK_AHEAD]);
    return K->k[i];
}

/* number of the cleaned read with this key or -1; *next = the read after the last one found, tried
 * first, because cleaned reads are mostly in raw order */
static inline int64_t find_clean(const keyset_t *t, key128_t k, uint64_t *next) {
    int64_t p = *next < t->n && key_eq(&t->k[*next], k) ? (int64_t)*next : ks_find(t, k);
    if (p >= 0) *next = (uint64_t)p + 1;
    return p;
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
        "  CLEAN1/CLEAN2, CLEAN: cleaned reads in any order; reads may be trimmed at either end, not split.\n"
        "  Each input: a file, files joined by ';', or a folder (its FASTQ files in natural order,\n"
        "  run_2 before run_10). Long reads (e.g. Nanopore, PacBio) work as single-end reads.\n"
        "  --name-style kneaddata: raw headers contained spaces that KneadData turned into '.'\n"
        "  --meta JSON: a file with a JSON object to record in the mask (e.g. how the reads were cleaned)\n"
        "  --no-md5: do not record the MD5 of the raw files\n"
        "  --stats FILE: write the JSON summary to FILE (default: stderr); -q: no summary on stderr";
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
    for (int k = optind; k < argc; k++) {
        guard_input_spec(argv[k]);
        refuse_input_as_output(out, argv[k]);
        refuse_input_as_output(stats, argv[k]);
    }
    guard_input_file(meta);
    refuse_file_as_output(out, meta);
    refuse_file_as_output(stats, meta);
    check_output(out, 0);
    check_output(stats, 0);
    refuse_same_output((const char *[]){ out, stats }, 2);
    check_mask_output(out);
    const int nm = nargs / 2;
    const char *raw1 = argv[optind], *raw2 = nm == 2 ? argv[optind + 1] : NULL;
    char *metatxt = build_meta(style == STYLE_TOKEN ? "derive" : "derive (kneaddata names)", argc, argv, meta);

    anchor_init();
    clean_t C;
    load_clean(&C, argv + optind + nm, nm);
    if (nm == 2 && C.n[0] != C.n[1])
        die("cleaned files differ in read count (%llu vs %llu)", (unsigned long long)C.n[0], (unsigned long long)C.n[1]);

    mbuild_t B;
    mb_init(&B);
    B.single = nm == 1;
    pairs_t P;
    pairs_open(&P, raw1, raw2, want_md5);
    const block_t *bb[2];
    const rec_t *rr[2];
    buf_t tmp = { 0 };
    keyring_t K[2] = { { NULL, 0 }, { NULL, 0 } };
    uint64_t next[2] = { 0, 0 };
    while (pairs_next(&P, &bb[0], &rr[0], &bb[1], &rr[1])) {
        mb_raw(&B, bb[0], rr[0], bb[1], rr[1]);
        cval_t *e[2] = { NULL, NULL };
        key128_t k1 = { 0, 0 };
        int64_t p1 = -1;
        for (int m = 0; m < nm; m++) {
            const keyset_t *t = &C.t[m && C.own2];
            /* mates share the name (checked by pairs_next), but the KneadData form includes the comment */
            key128_t k = m && style == STYLE_TOKEN ? k1 : next_key(&K[m], bb[m], rr[m], style, t, &tmp);
            int64_t p = m && !C.own2 && k.a == k1.a && k.b == k1.b ? p1 : find_clean(t, k, &next[m]);
            if (p >= 0) e[m] = &C.v[m][p];
            if (!m) { k1 = k; p1 = p; }
        }
        if (!e[0] && !e[1]) { mb_drop(&B); continue; }
        if (nm == 2 && (!e[0] || !e[1]))
            die("raw pair %llu (%.*s) appears in only one of the cleaned files", (unsigned long long)P.n,
                (int)(rr[0]->tl < 200 ? rr[0]->tl : 200), bb[0]->d + rr[0]->h);
        uint32_t off[2] = { 0, 0 }, len[2] = { 0, 0 };
        for (int m = 0; m < nm; m++) {
            if (e[m]->len & FOUND) die("raw input contains the read name %.*s twice", (int)(rr[m]->tl < 200 ? rr[m]->tl : 200), bb[m]->d + rr[m]->h);
            len[m] = e[m]->len;
            long o = find_offset(bb[m], rr[m], len[m], e[m]->crc, e[m]->anchor);
            if (o < 0)
                die("cleaned R%d read %.*s is not an unmodified substring of its raw read "
                    "(different raw files, or reads altered beyond trimming)", m + 1,
                    (int)(rr[m]->tl < 200 ? rr[m]->tl : 200), bb[m]->d + rr[m]->h);
            off[m] = (uint32_t)o;
            e[m]->len |= FOUND;
        }
        mb_keep(&B, bb[0], rr[0], off[0], len[0], bb[1], rr[1], off[1], len[1]);
    }
    pairs_close(&P);
    buf_free(&tmp);
    for (int m = 0; m < nm; m++) free(K[m].k);
    if (B.n_kept != C.n[0]) {
        uint64_t miss = C.n[0] - B.n_kept;
        die("%llu cleaned %s were not found in the raw input; reads are matched by name, so the cleaning tool "
            "must keep the original read names (no renaming)%s", (unsigned long long)miss, nm == 1 ? "reads" : "pairs",
            style == STYLE_TOKEN ? "; if the raw headers contain spaces and the cleaned names contain '.', try --name-style kneaddata" : "");
    }
    for (int m = 0; m < 2; m++) {                     /* not needed any more: room for the compression */
        ks_free(&C.t[m]);
        free(C.v[m]);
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
    free(raw);
    free(metatxt);
    return 0;
}
