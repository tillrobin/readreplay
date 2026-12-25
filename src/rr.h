/* readreplay - rebuild cleaned sequencing reads from raw reads plus a compact edit record.
 * Shared declarations. */
#ifndef RR_H
#define RR_H

#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <pthread.h>
#include <sys/types.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

#define RR_VERSION "0.3.0"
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
char *spec_expand(const char *spec, char *const *names, int nnames);
int spec_has_folder(const char *spec);
int utf8_len(const unsigned char *p);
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

/* Set of name keys (96 of the 128 hash bits each), numbered 0, 1, ... in the order they were added. */
typedef struct { uint32_t w[3]; } key96_t;
typedef struct { key96_t *k; uint64_t n, cap; uint32_t *slot; int pbits; } keyset_t;
void ks_init(keyset_t *t);
void ks_copy(keyset_t *t, const keyset_t *from, uint64_t n);   /* new set with the first n keys of from */
int ks_add(keyset_t *t, key128_t k);                           /* 0 = already present */
int64_t ks_find(const keyset_t *t, key128_t k);                /* number of the key or -1 */
void ks_free(keyset_t *t);
static inline int key_eq(const key96_t *x, key128_t k) {
    return x->w[0] == (uint32_t)k.a && x->w[1] == (uint32_t)(k.a >> 32) && x->w[2] == (uint32_t)k.b;
}
static inline void ks_prefetch(const keyset_t *t, key128_t k) {
    __builtin_prefetch(&t->slot[k.a & (((uint64_t)1 << t->pbits) - 1)]);
}

/* ---------------- fastq.c ---------------- */
/* Offsets into block data. h: name (after '@'); hl: full header length without CR;
 * tl: length of the first token; s/sl: sequence; q: quality (length sl). */
typedef struct { uint32_t h, hl, tl, s, sl, q; } rec_t;
typedef struct block { char *d; size_t len, cap; rec_t *r; int n, rcap; } block_t;

/* Blocks of about RR_BLOCK_KB of decompressed data, RR_QN of them per input. Their product is how far
 * an input is read ahead (48 MB, as in all versions); producers that write R1 and R2 in turns through
 * named pipes may rely on it, so change the two together. Free blocks are reused first-in first-out on
 * purpose: the block released last is still in the cache of the consumer's core, and decompressing into
 * it makes the reader wait for each cache line (measured: 10 to 30 % more wall time on a server CPU). */
#ifndef RR_BLOCK_KB
#define RR_BLOCK_KB 1024
#endif
#ifndef RR_QN
#define RR_QN 48
#endif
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

/* Lockstep iteration over read pairs with name check; with spec2 == NULL over single-end reads
 * (nm = 1; pairs_next then returns b2 = r2 = NULL). */
typedef struct {
    reader_t r[2];
    block_t *b[2];
    int i[2];
    int nm;                                  /* mates per record: 2 = paired, 1 = single-end */
    uint64_t n;
} pairs_t;
void pairs_open(pairs_t *P, const char *spec1, const char *spec2, int want_md5);
/* returns 0 at end; dies if mates disagree in names or number */
int pairs_next(pairs_t *P, const block_t **b1, const rec_t **r1, const block_t **b2, const rec_t **r2);
void pairs_close(pairs_t *P);

/* name core: first token without a trailing #0/1, #0/2, /1 or /2 */
size_t name_core_len(const char *h, size_t tl);
const char *rr_inflate_impl(void);           /* library that decompresses the reads: "zlib" or "ISA-L" */
int is_fastq_name(const char *name);         /* .fastq, .fq, .fastq.gz, .fq.gz; not hidden */
int single_open_check(const char *spec);    /* 1 if spec names regular files only */

/* ---------------- SAM records (cmd_fromsam.c) ---------------- */
typedef struct { char *name; size_t core; unsigned flag; char *seq, *qual; size_t len; } samrec_t;
/* next primary single-end record; 0 at EOF; splits *line in place; dies on malformed input */
int sam_next(FILE *f, char **line, size_t *cap, samrec_t *s, uint64_t *lineno);
/* next interleaved pair (R1, R2) with name checks; 0 at EOF */
int sam_next_pair(FILE *f, char *line[2], size_t cap[2], samrec_t s[2], uint64_t *lineno);

/* ---------------- out.c ---------------- */
typedef struct { FILE *f; char *b; size_t n, cap, unit; int fifo, named_fifo, wfd; uint64_t written; const char *path; } out_t;
enum { NAMES_KNEADDATA = 0, NAMES_PLAIN = 1, NAMES_CORE = 2,
       NAMES_SCREEN = 3,      /* internal: see below */
       NAMES_RAW = 4 };       /* the raw header line unchanged, comments included (long reads) */   /* internal: name#Q/1, marks untrimmed pairs the trimmer removed (join-trimmed) */
typedef struct {
    out_t o1, o2; int split, active, names;
    FILE *f1, *f2;
} writer_t;
/* path1 == NULL: interleaved to path0 ("-" = stdout); otherwise split outputs. active=0: discard.
 * writer_pair with b2 == NULL writes one single-end record (to path0). */
void writer_open(writer_t *W, const char *path0, const char *path1, const char *path2, int names, int active);
void writer_pair(writer_t *W, const block_t *b1, const rec_t *r1, uint32_t o1, uint32_t l1,
                 const block_t *b2, const rec_t *r2, uint32_t o2, uint32_t l2);
void writer_close(writer_t *W);
int parse_names(const char *s);

/* ---------------- mask.c ---------------- */
enum {
    SEC_KEEP = 1, SEC_TRIM3_R1 = 2, SEC_TRIM3_R2 = 3, SEC_TRIM5_R1 = 4, SEC_TRIM5_R2 = 5,
    SEC_LAYOUT = 6,            /* required when present: 1 byte, 1 = single-end (absent = paired) */
    SEC_RAWFILES = 16, SEC_META = 17,
    /* optional extensions (bit 15 set: readers that do not know them skip them) */
    SEC_HOST = 0x8001,         /* one bit per pair that is not kept: 1 = host */
    SEC_SUM_DEHOSTED = 0x8010,
    SEC_SUM_RAW = 0x8011       /* checksums of all raw reads: names, lengths, bases, qualities */
};
/* index into mask_t.stored: ids 0..31 and 0x8000..0x801f */
static inline int sec_slot(uint32_t id) { return id < 32 ? (int)id : (id >= 0x8000u && id < 0x8020u) ? 32 + (int)(id - 0x8000u) : -1; }

/* Size and checksums of one read set (see docs/format.md). */
typedef struct { int present; uint64_t pairs, bases[2]; uint32_t dseq[2], dqual[2]; } rrsum_t;
#define RRSUM_BYTES 40u
static inline void rrsum_add(rrsum_t *S, int m, const char *seq, const char *qual, uint32_t len);

/* Checksums of all raw reads, per mate (see docs/format.md, section sum_raw):
 * reads = CRC-32 of "first word of the header\nbases\nqualities\n" of every read; heads = CRC-32 of "whole header\n".
 * Unlike the checksums of the read sets they tell where a read ends and what it is called. */
#define RAWSUM_BYTES 16u
typedef struct { uint32_t reads[2], heads[2]; uint8_t *buf[4]; size_t n[4]; } rawacc_t;
void rawacc_add(rawacc_t *A, int m, const block_t *b, const rec_t *r);
void rawacc_finish(rawacc_t *A);

/* A section as stored in the file (compressed), kept so that a mask can be rewritten verbatim. */
typedef struct { uint32_t id, crc; uint64_t raw_len, z_len; const uint8_t *z; } secref_t;

typedef struct {
    uint64_t n_raw, n_kept, bases[2];
    uint32_t dseq[2], dqual[2];
    int single;                              /* single-end mask (layout section); all *[1] fields are 0 */
    uint8_t *keep; size_t keep_len;          /* bitfield, LSB first */
    uint32_t *t3[2], *t5[2];                 /* per kept pair; NULL = all zero */
    char *rawfiles, *meta;                   /* NUL-terminated text or NULL */
    /* extensions; NULL / 0 if absent. The host bit field runs over the pairs that are not kept, in raw order */
    uint8_t *host;
    uint64_t n_host;
    rrsum_t sum_dehosted;
    int has_sum_raw;                         /* sum_raw section present (masks written by 0.3.0 or later) */
    uint32_t raw_reads[2], raw_heads[2];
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
    int single;                              /* single-end: mb_keep gets b2 == NULL */
    buf_t keep, t3[2], t5[2];
    uint8_t cur;
    int any5[2], any3[2];
    uint64_t n_trimmed[2];
    /* dehosted mode */
    int dh;
    bits_t host;                             /* over the pairs that are not kept */
    uint64_t n_host, n_missing;              /* n_missing > 0: dehosted set not recorded */
    rrsum_t sum_dehosted;
    rawacc_t raw;                            /* every raw read, added by mb_raw */
    uint64_t n_rawsum;
} mbuild_t;
void mb_init(mbuild_t *B);
void mb_drop(mbuild_t *B);
/* every raw pair, in order, exactly once (before mb_keep, mb_drop, ...): checksums of the raw reads */
void mb_raw(mbuild_t *B, const block_t *b1, const rec_t *r1, const block_t *b2, const rec_t *r2);
void mb_keep(mbuild_t *B, const block_t *b1, const rec_t *r1, uint32_t o1, uint32_t l1,
             const block_t *b2, const rec_t *r2, uint32_t o2, uint32_t l2);
/* finalises bit field and writes the file atomically (path.tmp + rename) */
uint64_t mb_write(mbuild_t *B, const char *path, const char *rawfiles, const char *meta);
void mb_free(mbuild_t *B);
/* dehosted mode (from-sam, default): for every pair that is not kept, record whether it is host.
 * mb_host: survived trimming, aligned to the host. mb_screened: removed by the trimmer, aligned at
 * full length; host or not. mb_drop: pair absent from the SAM, so the dehosted set cannot be
 * recorded. The caller adds each pair of the dehosted set (full length) to B->sum_dehosted. */
void mb_dehosted(mbuild_t *B);
void mb_host(mbuild_t *B);
void mb_screened(mbuild_t *B, int is_host);

void rrsum_encode(const rrsum_t *S, uint8_t out[RRSUM_BYTES]);
/* apply.c: compare raw file count and sizes with the mask record (spec2 NULL for single-end) */
void size_check(const mask_t *M, const char *spec1, const char *spec2);
/* util.c: these die if out is one of the files in spec (or would be a new FASTQ file in a folder in it), if two
 * of n outputs are the same file, or if path exists but is no regular file */
void refuse_input_as_output(const char *out, const char *spec);
void refuse_same_output(const char *const *out, int n);
void refuse_file_as_output(const char *out, const char *file);
void check_output(const char *out, int dash_is_stdout);
void refuse_stdin_as_output(const char *out);
void guard_input_file(const char *file);
void guard_input_spec(const char *spec);
void guard_stdin(void);
int json_object_valid(const char *s);
mode_t rr_umask(void);
void check_mask_output(const char *path);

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
int cmd_join_trimmed(int argc, char **argv);

/* CRC-32 as zlib's crc32(), hardware accelerated where possible (crc.c) */
uint32_t rr_crc32(uint32_t crc, const void *data, size_t n);
uint32_t rr_crc32_table(uint32_t crc, const void *data, size_t n);
const char *rr_crc32_impl(void);
int cmd_selftest(int argc, char **argv);
static inline uint32_t rr_crc(uint32_t c, const void *p, size_t n) { return rr_crc32(c, p, n); }
static inline void rrsum_add(rrsum_t *S, int m, const char *seq, const char *qual, uint32_t len) {
    S->dseq[m] = rr_crc(S->dseq[m], seq, len);
    S->dqual[m] = rr_crc(S->dqual[m], qual, len);
    S->bases[m] += len;
}

#endif
