/* readreplay - rebuild cleaned sequencing reads from raw reads plus a compact edit record.
 * Shared declarations. */
#ifndef RR_H
#define RR_H

#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <pthread.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

#define RR_VERSION "0.2.0"
#define RR_FORMAT_VERSION 1u

/* ---------------- util.c ---------------- */
extern const char *rr_cmd;                   /* current subcommand, used in messages */
void die(const char *fmt, ...) __attribute__((noreturn, format(printf, 1, 2)));
void rr_remove_on_error(const char *path);
void note(const char *fmt, ...) __attribute__((format(printf, 1, 2)));
void *xmalloc(size_t n);
void *xcalloc(size_t n, size_t s);
void *xrealloc(void *p, size_t n);
char *xstrdup(const char *s);
char *read_text_file(const char *path, size_t max_bytes);
void iso_time_now(char out[32]);
const char *base_name(const char *path);
void json_str(FILE *f, const char *s);       /* writes a JSON string literal */

typedef struct { uint8_t *d; size_t n, cap; } buf_t;
void buf_put(buf_t *b, const void *p, size_t n);
void buf_byte(buf_t *b, uint8_t c);
void buf_free(buf_t *b);

/* ---------------- md5.c ---------------- */
typedef struct { uint32_t a, b, c, d; uint64_t len; uint8_t buf[64]; } md5_t;
void md5_init(md5_t *m);
void md5_update(md5_t *m, const void *p, size_t n);
void md5_hex(md5_t *m, char out[33]);

/* ---------------- hash.c ---------------- */
typedef struct { uint64_t a, b; } key128_t;
key128_t hash128(const void *p, size_t n);

typedef struct { key128_t k; uint32_t len, crc; } hent_t;   /* len bit 31 = used flag */
typedef struct { hent_t *e; uint64_t cap, n; } htab_t;
void ht_init(htab_t *t, uint64_t expect);
int ht_insert(htab_t *t, key128_t k, uint32_t len, uint32_t crc); /* 0 = duplicate */
hent_t *ht_find(htab_t *t, key128_t k);
void ht_free(htab_t *t);

/* ---------------- fastq.c ---------------- */
/* Offsets into block data. h: name (after '@'); hl: full header length without CR;
 * tl: length of the first token; s/sl: sequence; q: quality (length sl). */
typedef struct { uint32_t h, hl, tl, s, sl, q; } rec_t;
typedef struct block { char *d; size_t len, cap; rec_t *r; int n, rcap; } block_t;

#define RR_QN 6
typedef struct {
    block_t *slot[RR_QN]; int head, cnt;
    pthread_mutex_t mu; pthread_cond_t nf, ne;
} queue_t;

typedef struct { char *path; uint64_t size; char md5[33]; } srcfile_t;

typedef struct {
    int mate, nfiles, want_md5;
    srcfile_t *files;
    queue_t full, empty;
    uint64_t nrec;
    pthread_t th;
    int started;
} reader_t;

/* spec: one file or several joined with ';' (read in this order, as one stream) */
void reader_start(reader_t *R, const char *spec, int mate, int want_md5);
block_t *reader_next(reader_t *R);          /* NULL at end of input */
void reader_release(reader_t *R, block_t *b);
void reader_join(reader_t *R);

/* Lockstep iteration over read pairs with name check. */
typedef struct {
    reader_t r[2];
    block_t *b[2];
    int i[2];
    uint64_t n;
} pairs_t;
void pairs_open(pairs_t *P, const char *spec1, const char *spec2, int want_md5);
/* returns 0 at end; dies if mates disagree in names or number */
int pairs_next(pairs_t *P, const block_t **b1, const rec_t **r1, const block_t **b2, const rec_t **r2);
void pairs_close(pairs_t *P);

/* name core: first token without a trailing #0/1, #0/2, /1 or /2 */
size_t name_core_len(const char *h, size_t tl);
int single_open_check(const char *spec);    /* 1 if spec names regular files only */

/* ---------------- SAM records (cmd_fromsam.c) ---------------- */
typedef struct { char *name; size_t core; unsigned flag; char *seq, *qual; size_t len; } samrec_t;
/* next primary single-end record; 0 at EOF; splits *line in place; dies on malformed input */
int sam_next(FILE *f, char **line, size_t *cap, samrec_t *s, uint64_t *lineno);
/* next interleaved pair (R1, R2) with name checks; 0 at EOF */
int sam_next_pair(FILE *f, char *line[2], size_t cap[2], samrec_t s[2], uint64_t *lineno);

/* ---------------- out.c ---------------- */
typedef struct { FILE *f; char *b; size_t n, cap, unit; int fifo, named_fifo; uint64_t written; const char *path; } out_t;
enum { NAMES_KNEADDATA = 0, NAMES_PLAIN = 1, NAMES_CORE = 2 };
typedef struct {
    out_t o1, o2; int split, active, names;
    FILE *f1, *f2;
} writer_t;
/* path1 == NULL: interleaved to path0 ("-" = stdout); otherwise split outputs. active=0: discard */
void writer_open(writer_t *W, const char *path0, const char *path1, const char *path2, int names, int active);
void writer_pair(writer_t *W, const block_t *b1, const rec_t *r1, uint32_t o1, uint32_t l1,
                 const block_t *b2, const rec_t *r2, uint32_t o2, uint32_t l2);
void writer_close(writer_t *W);
int parse_names(const char *s);

/* ---------------- mask.c ---------------- */
enum {
    SEC_KEEP = 1, SEC_TRIM3_R1 = 2, SEC_TRIM3_R2 = 3, SEC_TRIM5_R1 = 4, SEC_TRIM5_R2 = 5,
    SEC_RAWFILES = 16, SEC_META = 17,
    /* optional extensions (bit 15 set: readers that do not know them skip them) */
    SEC_QC = 0x8001, SEC_HOST = 0x8002,
    SEC_XTRIM3_R1 = 0x8003, SEC_XTRIM3_R2 = 0x8004, SEC_XTRIM5_R1 = 0x8005, SEC_XTRIM5_R2 = 0x8006,
    SEC_SUM_TRIMMED = 0x8010, SEC_SUM_DEHOSTED = 0x8011
};
/* index into mask_t.stored: ids 0..31 and 0x8000..0x801f */
static inline int sec_slot(uint32_t id) { return id < 32 ? (int)id : (id >= 0x8000u && id < 0x8020u) ? 32 + (int)(id - 0x8000u) : -1; }

/* Size and checksums of one read set (see docs/format.md). */
typedef struct { int present; uint64_t pairs, bases[2]; uint32_t dseq[2], dqual[2]; } rrsum_t;
#define RRSUM_BYTES 40u
static inline void rrsum_add(rrsum_t *S, int m, const char *seq, const char *qual, uint32_t len);

/* A section as stored in the file (compressed), kept so that a mask can be rewritten verbatim. */
typedef struct { uint32_t id, crc; uint64_t raw_len, z_len; const uint8_t *z; } secref_t;

typedef struct {
    uint64_t n_raw, n_kept, bases[2];
    uint32_t dseq[2], dqual[2];
    uint8_t *keep; size_t keep_len;          /* bitfield, LSB first */
    uint32_t *t3[2], *t5[2];                 /* per kept pair; NULL = all zero */
    char *rawfiles, *meta;                   /* NUL-terminated text or NULL */
    /* extensions; NULL / 0 if absent */
    uint8_t *qc, *host;                      /* bit fields over all raw pairs */
    uint64_t n_qc, n_host, n_xtra;           /* n_xtra = pairs with qc 1 and keep 0 */
    uint32_t *xt3[2], *xt5[2];               /* per qc-but-not-kept pair; NULL = all zero */
    rrsum_t sum_trimmed, sum_dehosted;
    uint64_t file_size;
    uint64_t stored[64];                     /* stored size per section slot (sec_slot), for info */
    uint8_t *file;                           /* whole file; secs[] point into it */
    secref_t secs[64]; int nsecs;
} mask_t;
static inline int bit_get(const uint8_t *b, uint64_t i) { return b[i >> 3] >> (i & 7) & 1; }

void mask_read(const char *path, mask_t *M);
void mask_free(mask_t *M);

/* Incremental builder used by derive and from-sam. */
typedef struct { buf_t b; uint8_t cur; uint64_t n; } bits_t;
typedef struct {
    uint64_t n_raw, n_kept, bases[2];
    uint32_t dseq[2], dqual[2];
    buf_t keep, t3[2], t5[2];
    uint8_t cur;
    int any5[2], any3[2];
    uint64_t n_trimmed[2];
    /* extended mode */
    int ext;
    bits_t qc;
    buf_t xt3[2], xt5[2];
    int anyx3[2], anyx5[2];
    uint64_t n_qc, n_xtra;
    rrsum_t sum_trimmed;
} mbuild_t;
void mb_init(mbuild_t *B);
void mb_drop(mbuild_t *B);
void mb_keep(mbuild_t *B, const block_t *b1, const rec_t *r1, uint32_t o1, uint32_t l1,
             const block_t *b2, const rec_t *r2, uint32_t o2, uint32_t l2);
/* finalises bit field and writes the file atomically (path.tmp + rename) */
uint64_t mb_write(mbuild_t *B, const char *path, const char *rawfiles, const char *meta);
void mb_free(mbuild_t *B);
/* extended builder (from-sam --extended): also record which pairs survived trimming, the trims
 * of pairs removed as host, and the checksums of the "trimmed" read set */
void mb_extended(mbuild_t *B);
void mb_host(mbuild_t *B, const block_t *b1, const rec_t *r1, uint32_t o1, uint32_t l1,
             const block_t *b2, const rec_t *r2, uint32_t o2, uint32_t l2);

/* Rewrite a mask with all its sections, replacing or adding the given ones (raw, uncompressed). */
typedef struct { uint32_t id; const uint8_t *raw; size_t len; } newsec_t;
uint64_t mask_rewrite(const mask_t *M, const char *path, const newsec_t *add, int nadd);
void rrsum_encode(const rrsum_t *S, uint8_t out[RRSUM_BYTES]);
/* apply.c: compare raw file count and sizes with the mask record */
void size_check(const mask_t *M, const char *spec1, const char *spec2);

char *rawfiles_tsv(pairs_t *P, int with_md5);
char *build_meta(const char *method, int argc, char **argv, const char *user_meta_path);

/* digest update shared by builder and apply */
static inline uint32_t rr_crc(uint32_t c, const void *p, size_t n);

/* ---------------- commands ---------------- */
int cmd_apply(int argc, char **argv);
int cmd_verify(int argc, char **argv);
int cmd_derive(int argc, char **argv);
int cmd_from_sam(int argc, char **argv);
int cmd_info(int argc, char **argv);
int cmd_add_host(int argc, char **argv);

#include <zlib.h>
static inline uint32_t rr_crc(uint32_t c, const void *p, size_t n) {
    while (n > (1u << 30)) { c = (uint32_t)crc32(c, p, 1u << 30); p = (const char *)p + (1u << 30); n -= 1u << 30; }
    return (uint32_t)crc32(c, p, (uInt)n);
}
static inline void rrsum_add(rrsum_t *S, int m, const char *seq, const char *qual, uint32_t len) {
    S->dseq[m] = rr_crc(S->dseq[m], seq, len);
    S->dqual[m] = rr_crc(S->dqual[m], qual, len);
    S->bases[m] += len;
}

#endif
