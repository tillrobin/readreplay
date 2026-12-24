/* Edit-record ("mask") file: reading, writing and the incremental builder.
 * Layout: see docs/format.md. All integers little-endian. */
#include "rr.h"

#include <errno.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

static const uint8_t MAGIC[8] = { 0x89, 'R', 'R', 'M', '\r', '\n', 0x1a, '\n' };
#define HDR_FIXED 72u
#define SEC_ENTRY 24u
#define MAX_SECTIONS 64u

static void put_u32(buf_t *b, uint32_t v) {
    uint8_t x[4] = { (uint8_t)v, (uint8_t)(v >> 8), (uint8_t)(v >> 16), (uint8_t)(v >> 24) };
    buf_put(b, x, 4);
}
static void put_u64(buf_t *b, uint64_t v) {
    put_u32(b, (uint32_t)v);
    put_u32(b, (uint32_t)(v >> 32));
}
static uint32_t get_u32(const uint8_t *p) {
    return (uint32_t)p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}
static uint64_t get_u64(const uint8_t *p) { return (uint64_t)get_u32(p) | (uint64_t)get_u32(p + 4) << 32; }

/* ---------------- trim value coding: byte < 255 = value; 255 = escape + uint32 ---------------- */
static inline void enc_trim(buf_t *b, uint32_t v) {
    if (v < 255) {
        buf_byte(b, (uint8_t)v);
    } else {
        buf_byte(b, 255);
        put_u32(b, v);
    }
}

static uint32_t *dec_trims(const uint8_t *s, size_t sl, uint64_t n, const char *what) {
    if (n > sl) die("mask section %s is too short", what);   /* at least one byte per value; bounds the allocation */
    uint32_t *t = xmalloc((size_t)(n ? n : 1) * sizeof(uint32_t));
    size_t p = 0;
    for (uint64_t i = 0; i < n; i++) {
        if (p >= sl) die("mask section %s is too short", what);
        uint8_t c = s[p++];
        if (c == 255) {
            if (p + 4 > sl) die("mask section %s is too short", what);
            t[i] = get_u32(s + p);
            p += 4;
        } else {
            t[i] = c;
        }
    }
    if (p != sl) die("mask section %s has trailing bytes", what);
    return t;
}

/* ---------------- builder ---------------- */
void mb_init(mbuild_t *B) { memset(B, 0, sizeof *B); }

#define RAWACC_CAP (64u << 10)
static inline void rawacc_put(rawacc_t *A, int slot, uint32_t *crc, const char *p, size_t n) {
    if (!A->buf[slot]) A->buf[slot] = xmalloc(RAWACC_CAP);
    if (A->n[slot] + n + 1 > RAWACC_CAP) {
        *crc = rr_crc32(*crc, A->buf[slot], A->n[slot]);
        A->n[slot] = 0;
        if (n + 1 > RAWACC_CAP) {                 /* a long read: directly */
            *crc = rr_crc32(*crc, p, n);
            *crc = rr_crc32(*crc, "\n", 1);
            return;
        }
    }
    memcpy(A->buf[slot] + A->n[slot], p, n);
    A->buf[slot][A->n[slot] + n] = '\n';
    A->n[slot] += n + 1;
}
void rawacc_add(rawacc_t *A, int m, const block_t *b, const rec_t *r) {
    rawacc_put(A, m, &A->reads[m], b->d + r->h, r->tl);
    rawacc_put(A, m, &A->reads[m], b->d + r->s, r->sl);
    rawacc_put(A, m, &A->reads[m], b->d + r->q, r->sl);
    rawacc_put(A, 2 + m, &A->heads[m], b->d + r->h, r->hl);
}
void rawacc_finish(rawacc_t *A) {
    for (int m = 0; m < 2; m++) {
        if (A->buf[m]) A->reads[m] = rr_crc32(A->reads[m], A->buf[m], A->n[m]);
        if (A->buf[2 + m]) A->heads[m] = rr_crc32(A->heads[m], A->buf[2 + m], A->n[2 + m]);
    }
    for (int i = 0; i < 4; i++) {
        free(A->buf[i]);
        A->buf[i] = NULL;
        A->n[i] = 0;
    }
}
void mb_raw(mbuild_t *B, const block_t *b1, const rec_t *r1, const block_t *b2, const rec_t *r2) {
    rawacc_add(&B->raw, 0, b1, r1);
    if (b2) rawacc_add(&B->raw, 1, b2, r2);
    B->n_rawsum++;
}
void mb_dehosted(mbuild_t *B) {
    if (B->n_raw) die("internal: dehosted mode must be set before the first pair");
    B->dh = 1;
    B->sum_dehosted.present = 1;
}

static inline void bits_push(bits_t *T, int v) {
    if (v) T->cur |= (uint8_t)(1u << (T->n & 7));
    T->n++;
    if ((T->n & 7) == 0) {
        buf_byte(&T->b, T->cur);
        T->cur = 0;
    }
}
static void bits_finish(bits_t *T) {
    if (T->n & 7) {
        buf_byte(&T->b, T->cur);
        T->cur = 0;
    }
    if (T->b.n != (T->n + 7) / 8) die("internal: bit field length");
}

static inline void mb_bit(mbuild_t *B, int keep) {
    if (keep) B->cur |= (uint8_t)(1u << (B->n_raw & 7));
    B->n_raw++;
    if ((B->n_raw & 7) == 0) {
        buf_byte(&B->keep, B->cur);
        B->cur = 0;
    }
}

/* pair not kept and absent from the SAM: its host status is unknown, so the dehosted set cannot
 * be recorded for this mask */
void mb_drop(mbuild_t *B) {
    if (B->dh) {
        bits_push(&B->host, 0);
        B->n_missing++;
    }
    mb_bit(B, 0);
}

/* pair survived trimming but was removed as host */
void mb_host(mbuild_t *B) {
    if (B->dh) {
        bits_push(&B->host, 1);
        B->n_host++;
    }
    mb_bit(B, 0);
}

/* pair removed by the trimmer and aligned to the host at full length */
void mb_screened(mbuild_t *B, int is_host) {
    if (!B->dh) die("internal: screened pair outside dehosted mode");
    bits_push(&B->host, is_host);
    if (is_host) B->n_host++;
    mb_bit(B, 0);
}

/* A section that would hold zeros only is not written, so nothing is stored before the first other
 * value; the zeros of the n reads before it are filled in then. */
static inline void push_trim(buf_t *b, int *any, uint64_t n, uint32_t v) {
    if (!*any) {
        if (!v) return;
        *any = 1;
        for (uint64_t i = 0; i < n; i++) buf_byte(b, 0);
    }
    enc_trim(b, v);
}

void mb_keep(mbuild_t *B, const block_t *b1, const rec_t *r1, uint32_t o1, uint32_t l1,
             const block_t *b2, const rec_t *r2, uint32_t o2, uint32_t l2) {
    const block_t *b[2] = { b1, b2 };
    const rec_t *r[2] = { r1, r2 };
    uint32_t o[2] = { o1, o2 }, l[2] = { l1, l2 };
    if (!!b2 == B->single) die("internal: %s record for a %s mask", b2 ? "paired" : "single-end", B->single ? "single-end" : "paired");
    for (int m = 0; m < (b2 ? 2 : 1); m++) {
        if ((uint64_t)o[m] + l[m] > r[m]->sl) die("internal: trimmed read exceeds raw read");
        uint32_t t3 = r[m]->sl - o[m] - l[m];
        push_trim(&B->t5[m], &B->any5[m], B->n_kept, o[m]);
        push_trim(&B->t3[m], &B->any3[m], B->n_kept, t3);
        if (o[m] || t3) B->n_trimmed[m]++;
        B->dseq[m] = rr_crc(B->dseq[m], b[m]->d + r[m]->s + o[m], l[m]);
        B->dqual[m] = rr_crc(B->dqual[m], b[m]->d + r[m]->q + o[m], l[m]);
        B->bases[m] += l[m];
    }
    B->n_kept++;
    mb_bit(B, 1);
}

/* One zlib stream of raw with the given level and strategy; returns its length, 0 if it does not fit. */
static size_t deflate_as(uint8_t *out, size_t cap, const uint8_t *raw, size_t raw_len, int level, int strategy) {
    z_stream z;
    memset(&z, 0, sizeof z);
    if (deflateInit2(&z, level, Z_DEFLATED, 15, 8, strategy) != Z_OK) die("compression failed");
    size_t in = 0, n = 0;
    int r = Z_OK;
    while (r == Z_OK) {                                  /* avail_in/avail_out are 32 bit: feed in pieces */
        const size_t ci = raw_len - in < (1u << 30) ? raw_len - in : (1u << 30);
        const size_t co = cap - n < (1u << 30) ? cap - n : (1u << 30);
        z.next_in = (Bytef *)(raw + in);
        z.avail_in = (uInt)ci;
        z.next_out = out + n;
        z.avail_out = (uInt)co;
        r = deflate(&z, in + ci == raw_len ? Z_FINISH : Z_NO_FLUSH);
        in += ci - z.avail_in;
        n += co - z.avail_out;
        if (r == Z_BUF_ERROR || (r == Z_OK && n == cap)) { n = 0; break; }
    }
    if (r != Z_OK && r != Z_STREAM_END && r != Z_BUF_ERROR) die("compression failed");
    deflateEnd(&z);
    return n;
}

/* Sections are bit fields and small numbers with little repetition beyond runs. On masks of 28 public
 * runs, the smaller of zlib's run-length and Huffman-only strategies came out 6 % smaller in total
 * than level 9 with the default strategy (never more than about 2 % larger for one mask) and took
 * about 40 times less time, which matters for large samples (level 9 needed up to 40 s per mask).
 * Small sections, which include the text sections, also try level 9. Every variant is an ordinary
 * zlib stream, so all versions of readreplay read the result.
 * The few cases in which level 9 stays ahead (3 to 10 % of the reads trimmed) have no cheap remedy: on
 * synthetic sections levels 1 to 6, default or filtered, were 7 to 50 % larger than level 9 there, and
 * level 9 itself takes 1 to 4 s per 4 million reads and section. */
#define SMALL_SECTION (256u << 10)
static void add_section(buf_t *table, buf_t *data, uint32_t id, const uint8_t *raw, size_t raw_len, uint32_t *nsec) {
    static const struct { int level, strategy, small_only; } var[] = {
        { 6, Z_RLE, 0 }, { 6, Z_HUFFMAN_ONLY, 0 }, { 9, Z_DEFAULT_STRATEGY, 1 } };
    const uint8_t *src = raw_len ? raw : (const uint8_t *)"";
    const size_t bound = (size_t)compressBound((uLong)raw_len) + 64;
    uint8_t *best = NULL, *z = xmalloc(bound);
    size_t best_len = 0;
    for (size_t v = 0; v < sizeof var / sizeof var[0]; v++) {
        if (var[v].small_only && raw_len > SMALL_SECTION) continue;
        const size_t zl = deflate_as(z, bound, src, raw_len, var[v].level, var[v].strategy);
        if (zl && (!best || zl < best_len)) {
            uint8_t *t = best ? best : xmalloc(bound);
            best = z;
            best_len = zl;
            z = t;
        }
    }
    if (!best) die("compression failed");
    put_u32(table, id);
    put_u32(table, rr_crc32(0, best, best_len));
    put_u64(table, (uint64_t)raw_len);
    put_u64(table, (uint64_t)best_len);
    buf_put(data, best, best_len);
    free(best);
    free(z);
    if (*nsec >= MAX_SECTIONS) die("internal: too many sections");
    (*nsec)++;
}

void rrsum_encode(const rrsum_t *S, uint8_t out[RRSUM_BYTES]) {
    buf_t b = { 0 };
    put_u64(&b, S->pairs);
    put_u64(&b, S->bases[0]);
    put_u64(&b, S->bases[1]);
    put_u32(&b, S->dseq[0]);
    put_u32(&b, S->dqual[0]);
    put_u32(&b, S->dseq[1]);
    put_u32(&b, S->dqual[1]);
    if (b.n != RRSUM_BYTES) die("internal: sum size");
    memcpy(out, b.d, RRSUM_BYTES);
    buf_free(&b);
}
static void rrsum_decode(const uint8_t *p, rrsum_t *S) {
    S->present = 1;
    S->pairs = get_u64(p);
    S->bases[0] = get_u64(p + 8);
    S->bases[1] = get_u64(p + 16);
    S->dseq[0] = get_u32(p + 24);
    S->dqual[0] = get_u32(p + 28);
    S->dseq[1] = get_u32(p + 32);
    S->dqual[1] = get_u32(p + 36);
}

/* header + table + data, written atomically (path.tmpPID + fsync + rename) */
static uint64_t write_file(const char *path, uint64_t n_raw, uint64_t n_kept, const uint64_t bases[2],
                           const uint32_t dseq[2], const uint32_t dqual[2], buf_t *table, buf_t *data, uint32_t nsec);

uint64_t mb_write(mbuild_t *B, const char *path, const char *rawfiles, const char *meta) {
    if (B->n_raw & 7) {
        buf_byte(&B->keep, B->cur);
        B->cur = 0;
    }
    if (B->keep.n != (B->n_raw + 7) / 8) die("internal: bit field length");
    buf_t table = { 0 }, data = { 0 };
    uint32_t nsec = 0;
    add_section(&table, &data, SEC_KEEP, B->keep.d, B->keep.n, &nsec);
    if (B->single) {
        /* a required section: readers that do not know it (readreplay < 0.3) refuse the mask
         * (readreplay 0.2 and older) instead of reading single-end records as pairs */
        uint8_t lay = 1;
        add_section(&table, &data, SEC_LAYOUT, &lay, 1, &nsec);
        if (B->any3[1] || B->any5[1] || B->bases[1] || B->dseq[1] || B->dqual[1]) die("internal: R2 data in a single-end mask");
    }
    if (B->any3[0]) add_section(&table, &data, SEC_TRIM3_R1, B->t3[0].d, B->t3[0].n, &nsec);
    if (B->any3[1]) add_section(&table, &data, SEC_TRIM3_R2, B->t3[1].d, B->t3[1].n, &nsec);
    if (B->any5[0]) add_section(&table, &data, SEC_TRIM5_R1, B->t5[0].d, B->t5[0].n, &nsec);
    if (B->any5[1]) add_section(&table, &data, SEC_TRIM5_R2, B->t5[1].d, B->t5[1].n, &nsec);
    if (rawfiles) add_section(&table, &data, SEC_RAWFILES, (const uint8_t *)rawfiles, strlen(rawfiles), &nsec);
    if (meta) add_section(&table, &data, SEC_META, (const uint8_t *)meta, strlen(meta), &nsec);
    if (B->dh && !B->n_missing) {
        bits_finish(&B->host);
        if (B->host.n != B->n_raw - B->n_kept || B->sum_dehosted.pairs != B->n_raw - B->n_host)
            die("internal: dehosted counts");
        add_section(&table, &data, SEC_HOST, B->host.b.d, B->host.b.n, &nsec);
        uint8_t sb[RRSUM_BYTES];
        rrsum_encode(&B->sum_dehosted, sb);
        add_section(&table, &data, SEC_SUM_DEHOSTED, sb, RRSUM_BYTES, &nsec);
    }
    if (B->n_rawsum != B->n_raw) die("internal: raw checksum covers %llu of %llu reads", (unsigned long long)B->n_rawsum, (unsigned long long)B->n_raw);
    rawacc_finish(&B->raw);
    uint8_t rb[RAWSUM_BYTES];
    for (int m = 0; m < 2; m++) {
        for (int k = 0; k < 4; k++) {
            rb[8 * m + k] = (uint8_t)(B->raw.reads[m] >> (8 * k));
            rb[8 * m + 4 + k] = (uint8_t)(B->raw.heads[m] >> (8 * k));
        }
    }
    add_section(&table, &data, SEC_SUM_RAW, rb, RAWSUM_BYTES, &nsec);
    uint64_t total = write_file(path, B->n_raw, B->n_kept, B->bases, B->dseq, B->dqual, &table, &data, nsec);
    buf_free(&table);
    buf_free(&data);
    return total;
}

static uint64_t write_file(const char *path, uint64_t n_raw, uint64_t n_kept, const uint64_t bases[2],
                           const uint32_t dseq[2], const uint32_t dqual[2], buf_t *table, buf_t *data, uint32_t nsec) {
    buf_t hdr = { 0 };
    buf_put(&hdr, MAGIC, 8);
    put_u32(&hdr, RR_FORMAT_VERSION);
    put_u32(&hdr, nsec);
    put_u64(&hdr, n_raw);
    put_u64(&hdr, n_kept);
    put_u64(&hdr, bases[0]);
    put_u64(&hdr, bases[1]);
    put_u32(&hdr, dseq[0]);
    put_u32(&hdr, dqual[0]);
    put_u32(&hdr, dseq[1]);
    put_u32(&hdr, dqual[1]);
    put_u32(&hdr, 0);            /* flags */
    put_u32(&hdr, 0);            /* reserved */
    if (hdr.n != HDR_FIXED) die("internal: header size");
    buf_put(&hdr, table->d, table->n);
    put_u32(&hdr, rr_crc32(0, hdr.d, hdr.n));

    size_t pl = strlen(path);
    /* a new file of our own next to the mask (never an existing one), renamed when complete */
    char *tmp = xmalloc(pl + 16);
    snprintf(tmp, pl + 16, "%s.tmpXXXXXX", path);
    const int tfd = mkstemp(tmp);
    FILE *f = tfd < 0 ? NULL : fdopen(tfd, "wb");
    if (!f) die("cannot create a temporary file next to %s: %s", path, strerror(errno));
    fchmod(tfd, 0666 & ~rr_umask());
    if (fwrite(hdr.d, 1, hdr.n, f) != hdr.n || (data->n && fwrite(data->d, 1, data->n, f) != data->n) || fflush(f) ||
        fsync(fileno(f)) || fclose(f)) {
        unlink(tmp);
        die("cannot write %s: %s", tmp, strerror(errno));
    }
    if (rename(tmp, path)) {
        unlink(tmp);
        die("cannot rename %s to %s: %s", tmp, path, strerror(errno));
    }
    uint64_t total = hdr.n + data->n;
    free(tmp);
    buf_free(&hdr);
    return total;
}

void mb_free(mbuild_t *B) {
    buf_free(&B->keep);
    buf_free(&B->host.b);
    for (int m = 0; m < 2; m++) {
        buf_free(&B->t3[m]);
        buf_free(&B->t5[m]);
    }
}

/* ---------------- reading ---------------- */
static const char *sec_name(uint32_t id) {
    switch (id) {
        case SEC_KEEP: return "keep";
        case SEC_TRIM3_R1: return "trim3_r1";
        case SEC_TRIM3_R2: return "trim3_r2";
        case SEC_TRIM5_R1: return "trim5_r1";
        case SEC_TRIM5_R2: return "trim5_r2";
        case SEC_LAYOUT: return "layout";
        case SEC_RAWFILES: return "rawfiles";
        case SEC_META: return "meta";
        case SEC_HOST: return "host";
        case SEC_SUM_DEHOSTED: return "sum_dehosted";
        case SEC_SUM_RAW: return "sum_raw";
        default: return "unknown";
    }
}

void mask_read(const char *path, mask_t *M) {
    memset(M, 0, sizeof *M);
    FILE *f = fopen(path, "rb");
    if (!f) die("cannot open mask %s: %s", path, strerror(errno));
    struct stat st;
    if (fstat(fileno(f), &st) || !S_ISREG(st.st_mode)) die("mask %s is not a regular file", path);
    size_t fl = (size_t)st.st_size;
    if (fl < HDR_FIXED + 4) die("%s is too short to be a readreplay mask", path);
    uint8_t *d = xmalloc(fl);
    if (fread(d, 1, fl, f) != fl) die("cannot read %s", path);
    fclose(f);
    M->file_size = fl;
    if (memcmp(d, MAGIC, 8)) die("%s is not a readreplay mask (bad magic)", path);
    uint32_t ver = get_u32(d + 8), nsec = get_u32(d + 12);
    if (ver != RR_FORMAT_VERSION) die("%s has format version %u; this readreplay reads version %u", path, ver, RR_FORMAT_VERSION);
    if (nsec == 0 || nsec > MAX_SECTIONS) die("%s: implausible section count %u", path, nsec);
    size_t hl = HDR_FIXED + (size_t)nsec * SEC_ENTRY;
    if (fl < hl + 4) die("%s: truncated header", path);
    if (rr_crc32(0, d, hl) != get_u32(d + hl)) die("%s: header checksum mismatch (file damaged)", path);
    M->n_raw = get_u64(d + 16);
    M->n_kept = get_u64(d + 24);
    M->bases[0] = get_u64(d + 32);
    M->bases[1] = get_u64(d + 40);
    M->dseq[0] = get_u32(d + 48);
    M->dqual[0] = get_u32(d + 52);
    M->dseq[1] = get_u32(d + 56);
    M->dqual[1] = get_u32(d + 60);
    if (M->n_raw > (uint64_t)1 << 43) die("%s: implausible number of raw pairs", path);   /* keep section <= 2^40 bytes */
    if (M->n_kept > M->n_raw) die("%s: more kept than raw pairs", path);

    size_t pos = hl + 4;
    int have_keep = 0;
    for (uint32_t i = 0; i < nsec; i++) {
        const uint8_t *e = d + HDR_FIXED + (size_t)i * SEC_ENTRY;
        uint32_t id = get_u32(e), crc = get_u32(e + 4);
        uint64_t raw_len = get_u64(e + 8), zl = get_u64(e + 16);
        if (zl > fl - pos) die("%s: section %u exceeds file size", path, id);
        if (rr_crc32(0, d + pos, zl) != crc) die("%s: checksum mismatch in section %s", path, sec_name(id));
        for (int j = 0; j < M->nsecs; j++)
            if (M->secs[j].id == id) die("%s: duplicate section %s (%u)", path, sec_name(id), id);
        M->secs[M->nsecs++] = (secref_t){ id, crc, raw_len, zl, d + pos };
        if (sec_slot(id) >= 0) M->stored[sec_slot(id)] = zl;
        int known = id == SEC_KEEP || (id >= SEC_TRIM3_R1 && id <= SEC_TRIM5_R2) || id == SEC_LAYOUT || id == SEC_RAWFILES || id == SEC_META ||
                    id == SEC_HOST || id == SEC_SUM_DEHOSTED || id == SEC_SUM_RAW;
        if (!known) {
            if (id & 0x8000u) { pos += zl; continue; }   /* optional section from a newer writer */
            die("%s: unknown required section %u (written by a newer readreplay?)", path, id);
        }
        if (raw_len > (uint64_t)1 << 40) die("%s: implausible section size", path);
        uint8_t *raw = xmalloc((size_t)raw_len + 1);
        uLongf ol = (uLongf)raw_len;
        if (uncompress(raw, &ol, d + pos, (uLong)zl) != Z_OK || ol != raw_len)
            die("%s: cannot decompress section %s", path, sec_name(id));
        raw[raw_len] = 0;
        switch (id) {
            case SEC_KEEP:
                if (raw_len != (M->n_raw + 7) / 8) die("%s: keep bit field has the wrong length", path);
                M->keep = raw;
                M->keep_len = (size_t)raw_len;
                have_keep = 1;
                raw = NULL;
                break;
            case SEC_TRIM3_R1: case SEC_TRIM3_R2: case SEC_TRIM5_R1: case SEC_TRIM5_R2: {
                uint32_t **slot = id == SEC_TRIM3_R1 ? &M->t3[0] : id == SEC_TRIM3_R2 ? &M->t3[1]
                                : id == SEC_TRIM5_R1 ? &M->t5[0] : &M->t5[1];
                if (*slot) die("%s: duplicate section %s", path, sec_name(id));
                *slot = dec_trims(raw, (size_t)raw_len, M->n_kept, sec_name(id));
                break;
            }
            case SEC_LAYOUT:
                if (raw_len != 1 || raw[0] != 1) die("%s: unknown read layout in the layout section", path);
                M->single = 1;
                break;
            case SEC_RAWFILES:
                if (strlen((char *)raw) != raw_len) die("%s: rawfiles section contains NUL", path);
                M->rawfiles = (char *)raw;
                raw = NULL;
                break;
            case SEC_META:
                if (strlen((char *)raw) != raw_len) die("%s: meta section contains NUL", path);
                M->meta = (char *)raw;
                raw = NULL;
                break;
            case SEC_HOST:
                if (raw_len != (M->n_raw - M->n_kept + 7) / 8) die("%s: %s bit field has the wrong length", path, sec_name(id));
                M->host = raw;
                raw = NULL;
                break;
            case SEC_SUM_DEHOSTED:
                if (raw_len != RRSUM_BYTES) die("%s: section %s has the wrong length", path, sec_name(id));
                rrsum_decode(raw, &M->sum_dehosted);
                break;
            case SEC_SUM_RAW:
                if (raw_len != RAWSUM_BYTES) die("%s: section %s has the wrong length", path, sec_name(id));
                for (int m = 0; m < 2; m++) {
                    M->raw_reads[m] = get_u32(raw + 8 * m);
                    M->raw_heads[m] = get_u32(raw + 8 * m + 4);
                }
                M->has_sum_raw = 1;
                break;
        }
        free(raw);
        pos += zl;
    }
    if (pos != fl) die("%s: %zu unexpected bytes at the end", path, fl - pos);
    if (!have_keep) die("%s: keep section missing", path);
    if (M->single && (M->t3[1] || M->t5[1] || M->bases[1] || M->dseq[1] || M->dqual[1] ||
                      (M->sum_dehosted.present && (M->sum_dehosted.bases[1] || M->sum_dehosted.dseq[1] || M->sum_dehosted.dqual[1]))))
        die("%s: single-end mask with R2 data", path);
    if (M->single && M->has_sum_raw && (M->raw_reads[1] || M->raw_heads[1])) die("%s: single-end mask with R2 data", path);
    uint64_t c = 0;
    for (size_t i = 0; i < M->keep_len; i++) c += (uint64_t)__builtin_popcount(M->keep[i]);
    if (M->n_raw & 7) {
        uint8_t last = M->keep[M->keep_len - 1];
        if (last >> (M->n_raw & 7)) die("%s: bits set beyond the last raw pair", path);
    }
    if (c != M->n_kept) die("%s: %llu kept bits but header says %llu", path, (unsigned long long)c, (unsigned long long)M->n_kept);

    /* extensions: bit fields over the pairs that are not kept */
    uint64_t nk = M->n_raw - M->n_kept;
    size_t nb = (size_t)((nk + 7) / 8);
    uint8_t lastmask = (nk & 7) ? (uint8_t)((1u << (nk & 7)) - 1) : 0xff;
    if (M->host) {
        for (size_t i = 0; i < nb; i++) M->n_host += (uint64_t)__builtin_popcount(M->host[i]);
        if (nb && (M->host[nb - 1] & ~lastmask)) die("%s: bits set beyond the last pair that is not kept", path);
    }
    if (!!M->host != M->sum_dehosted.present) die("%s: host and sum_dehosted sections must come together", path);
    if (M->sum_dehosted.present && M->sum_dehosted.pairs != M->n_raw - M->n_host)
        die("%s: sum_dehosted does not match the host section", path);
    M->file = d;
}

void mask_free(mask_t *M) {
    free(M->keep);
    free(M->host);
    free(M->file);
    for (int m = 0; m < 2; m++) {
        free(M->t3[m]);
        free(M->t5[m]);
    }
    free(M->rawfiles);
    free(M->meta);
    memset(M, 0, sizeof *M);
}

/* ---------------- provenance text ---------------- */
char *rawfiles_tsv(pairs_t *P, int with_md5) {
    buf_t b = { 0 };
    const char *hdr = "mate\tindex\tsize\tmd5\tname\n";
    buf_put(&b, hdr, strlen(hdr));
    char line[4096];
    for (int m = 0; m < P->nm; m++) {
        reader_t *R = &P->r[m];
        for (int i = 0; i < R->nfiles; i++) {
            const char *nm = base_name(R->files[i].path);
            for (const char *c = nm; *c; c++)
                if (*c == '\t' || *c == '\n') die("file name with tab or newline: %s", R->files[i].path);
            int k = snprintf(line, sizeof line, "%d\t%d\t%llu\t%s\t%s\n", m + 1, i + 1,
                             (unsigned long long)R->files[i].size,
                             with_md5 && R->files[i].md5[0] ? R->files[i].md5 : "-", nm);
            if (k < 0 || (size_t)k >= sizeof line) die("file name too long: %s", R->files[i].path);
            buf_put(&b, line, (size_t)k);
        }
    }
    buf_byte(&b, 0);
    return (char *)b.d;
}

char *build_meta(const char *method, int argc, char **argv, const char *user_meta_path) {
    (void)argc;
    (void)argv;
    char *user = NULL;
    if (user_meta_path) {
        user = read_text_file(user_meta_path, 1u << 20);
        char *a = user;
        while (*a == ' ' || *a == '\n' || *a == '\t' || *a == '\r') a++;
        size_t l = strlen(a);
        while (l && (a[l - 1] == ' ' || a[l - 1] == '\n' || a[l - 1] == '\t' || a[l - 1] == '\r')) l--;
        memmove(user, a, l);
        user[l] = 0;
        if (!l || !json_object_valid(user)) die("--meta file %s must contain one JSON object", user_meta_path);
    }
    char ts[32];
    iso_time_now(ts);
    char *out = NULL;
    size_t ol = 0;
    FILE *f = open_memstream(&out, &ol);
    if (!f) die("out of memory");
    fprintf(f, "{\"tool\": \"readreplay\", \"tool_version\": ");
    json_str(f, RR_VERSION);
    fprintf(f, ", \"format_version\": %u, \"method\": ", RR_FORMAT_VERSION);
    json_str(f, method);
    fprintf(f, ", \"created\": ");
    json_str(f, ts);
    fprintf(f, ", \"provenance\": %s}", user ? user : "null");
    fclose(f);
    free(user);
    return out;
}
