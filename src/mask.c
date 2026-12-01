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

static inline void mb_bit(mbuild_t *B, int keep) {
    if (keep) B->cur |= (uint8_t)(1u << (B->n_raw & 7));
    B->n_raw++;
    if ((B->n_raw & 7) == 0) {
        buf_byte(&B->keep, B->cur);
        B->cur = 0;
    }
}

void mb_drop(mbuild_t *B) { mb_bit(B, 0); }

void mb_keep(mbuild_t *B, const block_t *b1, const rec_t *r1, uint32_t o1, uint32_t l1,
             const block_t *b2, const rec_t *r2, uint32_t o2, uint32_t l2) {
    const block_t *b[2] = { b1, b2 };
    const rec_t *r[2] = { r1, r2 };
    uint32_t o[2] = { o1, o2 }, l[2] = { l1, l2 };
    for (int m = 0; m < 2; m++) {
        if ((uint64_t)o[m] + l[m] > r[m]->sl) die("internal: trimmed read exceeds raw read");
        uint32_t t3 = r[m]->sl - o[m] - l[m];
        enc_trim(&B->t5[m], o[m]);
        enc_trim(&B->t3[m], t3);
        if (o[m]) B->any5[m] = 1;
        if (t3) B->any3[m] = 1;
        if (o[m] || t3) B->n_trimmed[m]++;
        B->dseq[m] = rr_crc(B->dseq[m], b[m]->d + r[m]->s + o[m], l[m]);
        B->dqual[m] = rr_crc(B->dqual[m], b[m]->d + r[m]->q + o[m], l[m]);
        B->bases[m] += l[m];
    }
    B->n_kept++;
    mb_bit(B, 1);
}

static void add_section(buf_t *table, buf_t *data, uint32_t id, const uint8_t *raw, size_t raw_len, uint32_t *nsec) {
    uLong bound = compressBound((uLong)raw_len);
    uint8_t *z = xmalloc(bound);
    uLongf zl = bound;
    if (compress2(z, &zl, raw_len ? raw : (const uint8_t *)"", (uLong)raw_len, 9) != Z_OK) die("compression failed");
    put_u32(table, id);
    put_u32(table, (uint32_t)crc32(0, z, (uInt)zl));
    put_u64(table, (uint64_t)raw_len);
    put_u64(table, (uint64_t)zl);
    buf_put(data, z, zl);
    free(z);
    (*nsec)++;
}

uint64_t mb_write(mbuild_t *B, const char *path, const char *rawfiles, const char *meta) {
    if (B->n_raw & 7) {
        buf_byte(&B->keep, B->cur);
        B->cur = 0;
    }
    if (B->keep.n != (B->n_raw + 7) / 8) die("internal: bit field length");
    buf_t table = { 0 }, data = { 0 }, hdr = { 0 };
    uint32_t nsec = 0;
    add_section(&table, &data, SEC_KEEP, B->keep.d, B->keep.n, &nsec);
    if (B->any3[0]) add_section(&table, &data, SEC_TRIM3_R1, B->t3[0].d, B->t3[0].n, &nsec);
    if (B->any3[1]) add_section(&table, &data, SEC_TRIM3_R2, B->t3[1].d, B->t3[1].n, &nsec);
    if (B->any5[0]) add_section(&table, &data, SEC_TRIM5_R1, B->t5[0].d, B->t5[0].n, &nsec);
    if (B->any5[1]) add_section(&table, &data, SEC_TRIM5_R2, B->t5[1].d, B->t5[1].n, &nsec);
    if (rawfiles) add_section(&table, &data, SEC_RAWFILES, (const uint8_t *)rawfiles, strlen(rawfiles), &nsec);
    if (meta) add_section(&table, &data, SEC_META, (const uint8_t *)meta, strlen(meta), &nsec);

    buf_put(&hdr, MAGIC, 8);
    put_u32(&hdr, RR_FORMAT_VERSION);
    put_u32(&hdr, nsec);
    put_u64(&hdr, B->n_raw);
    put_u64(&hdr, B->n_kept);
    put_u64(&hdr, B->bases[0]);
    put_u64(&hdr, B->bases[1]);
    put_u32(&hdr, B->dseq[0]);
    put_u32(&hdr, B->dqual[0]);
    put_u32(&hdr, B->dseq[1]);
    put_u32(&hdr, B->dqual[1]);
    put_u32(&hdr, 0);            /* flags */
    put_u32(&hdr, 0);            /* reserved */
    if (hdr.n != HDR_FIXED) die("internal: header size");
    buf_put(&hdr, table.d, table.n);
    put_u32(&hdr, (uint32_t)crc32(0, hdr.d, (uInt)hdr.n));

    size_t pl = strlen(path);
    char *tmp = xmalloc(pl + 16);
    snprintf(tmp, pl + 16, "%s.tmp%ld", path, (long)getpid());
    FILE *f = fopen(tmp, "wb");
    if (!f) die("cannot create %s: %s", tmp, strerror(errno));
    if (fwrite(hdr.d, 1, hdr.n, f) != hdr.n || (data.n && fwrite(data.d, 1, data.n, f) != data.n) || fflush(f) ||
        fsync(fileno(f)) || fclose(f)) {
        unlink(tmp);
        die("cannot write %s: %s", tmp, strerror(errno));
    }
    if (rename(tmp, path)) {
        unlink(tmp);
        die("cannot rename %s to %s: %s", tmp, path, strerror(errno));
    }
    uint64_t total = hdr.n + data.n;
    free(tmp);
    buf_free(&table);
    buf_free(&data);
    buf_free(&hdr);
    return total;
}

void mb_free(mbuild_t *B) {
    buf_free(&B->keep);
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
        case SEC_RAWFILES: return "rawfiles";
        case SEC_META: return "meta";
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
    if ((uint32_t)crc32(0, d, (uInt)hl) != get_u32(d + hl)) die("%s: header checksum mismatch (file damaged)", path);
    M->n_raw = get_u64(d + 16);
    M->n_kept = get_u64(d + 24);
    M->bases[0] = get_u64(d + 32);
    M->bases[1] = get_u64(d + 40);
    M->dseq[0] = get_u32(d + 48);
    M->dqual[0] = get_u32(d + 52);
    M->dseq[1] = get_u32(d + 56);
    M->dqual[1] = get_u32(d + 60);
    if (M->n_kept > M->n_raw) die("%s: more kept than raw pairs", path);

    size_t pos = hl + 4;
    int have_keep = 0;
    for (uint32_t i = 0; i < nsec; i++) {
        const uint8_t *e = d + HDR_FIXED + (size_t)i * SEC_ENTRY;
        uint32_t id = get_u32(e), crc = get_u32(e + 4);
        uint64_t raw_len = get_u64(e + 8), zl = get_u64(e + 16);
        if (zl > fl - pos) die("%s: section %u exceeds file size", path, id);
        if ((uint32_t)crc32(0, d + pos, (uInt)zl) != crc) die("%s: checksum mismatch in section %s", path, sec_name(id));
        if (id < 32) M->stored[id] = zl;
        int known = id == SEC_KEEP || (id >= SEC_TRIM3_R1 && id <= SEC_TRIM5_R2) || id == SEC_RAWFILES || id == SEC_META;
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
        }
        free(raw);
        pos += zl;
    }
    if (pos != fl) die("%s: %zu unexpected bytes at the end", path, fl - pos);
    if (!have_keep) die("%s: keep section missing", path);
    uint64_t c = 0;
    for (size_t i = 0; i < M->keep_len; i++) c += (uint64_t)__builtin_popcount(M->keep[i]);
    if (M->n_raw & 7) {
        uint8_t last = M->keep[M->keep_len - 1];
        if (last >> (M->n_raw & 7)) die("%s: bits set beyond the last raw pair", path);
    }
    if (c != M->n_kept) die("%s: %llu kept bits but header says %llu", path, (unsigned long long)c, (unsigned long long)M->n_kept);
    free(d);
}

void mask_free(mask_t *M) {
    free(M->keep);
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
    for (int m = 0; m < 2; m++) {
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
        if (!l || a[0] != '{' || a[l - 1] != '}') die("--meta file %s must contain a JSON object", user_meta_path);
        memmove(user, a, l);
        user[l] = 0;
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
