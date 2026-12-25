/* Threaded FASTQ reader: one thread per mate decompresses (gzip, multi-member/BGZF, or plain),
 * and parses complete records into blocks; if wanted, another computes the MD5 of the file bytes. */
#include "rr.h"

#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>
#ifdef RR_ISAL
#include <isa-l/igzip_lib.h>     /* optional, faster decompression: make ISAL=DIR */
#else
#include <zlib.h>
#endif

#define BLOCK_CAP ((size_t)RR_BLOCK_KB << 10)   /* new decompressed bytes per block (rr.h) */
#define IN_CAP (1u << 20)                       /* compressed read size */
#ifdef RR_ISAL
#define IN_KEEP 8u  /* consumed bytes kept in front of the unread ones: from version 2.32.1 on, ISA-L hands back what
                     * it has read ahead at the end of a member (up to 8 bytes, perhaps of the previous block) */
#else
#define IN_KEEP 0u
#endif

_Static_assert(RR_BLOCK_KB >= 1 && RR_BLOCK_KB <= 1024 * 1024, "RR_BLOCK_KB out of range");
_Static_assert(RR_QN >= 2 && RR_QN <= 65536, "RR_QN out of range");

/* ---------------- queues ---------------- */
static void q_init(queue_t *q) {
    memset(q, 0, sizeof *q);
    pthread_mutex_init(&q->mu, 0);
    pthread_cond_init(&q->nf, 0);
    pthread_cond_init(&q->ne, 0);
}
static void q_put(queue_t *q, block_t *b) {
    pthread_mutex_lock(&q->mu);
    while (q->cnt == RR_QN) pthread_cond_wait(&q->nf, &q->mu);
    q->slot[(q->head + q->cnt) % RR_QN] = b;
    q->cnt++;
    pthread_cond_signal(&q->ne);
    pthread_mutex_unlock(&q->mu);
}
static block_t *q_get(queue_t *q) {
    pthread_mutex_lock(&q->mu);
    while (q->cnt == 0) pthread_cond_wait(&q->ne, &q->mu);
    block_t *b = q->slot[q->head];
    q->head = (q->head + 1) % RR_QN;
    q->cnt--;
    pthread_cond_signal(&q->nf);
    pthread_mutex_unlock(&q->mu);
    return b;
}

/* ---------------- MD5 of the file bytes ---------------- */
/* Runs in a thread of its own, so that the reader, which sets the pace, only decompresses. The bytes
 * stay in the reader's input buffer: md5x_wait() must be called before that buffer is changed. */
typedef struct {
    pthread_t th;
    pthread_mutex_t mu;
    pthread_cond_t cv;        /* only ever one side waits: the thread for data, or the reader for idle */
    const uint8_t *p;         /* bytes being hashed; NULL = idle */
    size_t n;
    int stop;
    md5_t md5;
} md5x_t;

static void *md5x_main(void *arg) {
    md5x_t *x = arg;
    pthread_mutex_lock(&x->mu);
    for (;;) {
        while (!x->p && !x->stop) pthread_cond_wait(&x->cv, &x->mu);
        if (!x->p) break;
        pthread_mutex_unlock(&x->mu);
        md5_update(&x->md5, x->p, x->n);
        pthread_mutex_lock(&x->mu);
        x->p = NULL;
        pthread_cond_signal(&x->cv);
    }
    pthread_mutex_unlock(&x->mu);
    return NULL;
}
static void md5x_start(md5x_t *x) {
    memset(x, 0, sizeof *x);
    md5_init(&x->md5);
    pthread_mutex_init(&x->mu, 0);
    pthread_cond_init(&x->cv, 0);
    if (pthread_create(&x->th, NULL, md5x_main, x)) die("cannot start MD5 thread");
}
static void md5x_wait(md5x_t *x) {
    pthread_mutex_lock(&x->mu);
    while (x->p) pthread_cond_wait(&x->cv, &x->mu);
    pthread_mutex_unlock(&x->mu);
}
static void md5x_put(md5x_t *x, const uint8_t *p, size_t n) {     /* after md5x_wait */
    pthread_mutex_lock(&x->mu);
    x->p = p;
    x->n = n;
    pthread_cond_signal(&x->cv);
    pthread_mutex_unlock(&x->mu);
}
static void md5x_finish(md5x_t *x, char hex[33]) {
    md5x_wait(x);
    pthread_mutex_lock(&x->mu);
    x->stop = 1;
    pthread_cond_signal(&x->cv);
    pthread_mutex_unlock(&x->mu);
    pthread_join(x->th, NULL);
    pthread_mutex_destroy(&x->mu);
    pthread_cond_destroy(&x->cv);
    md5_hex(&x->md5, hex);
}

/* ---------------- byte source with decompression ---------------- */
typedef struct {
    int fd;
    srcfile_t *sf;
    md5x_t md5;
    int want_md5;
    uint8_t *in;
    size_t in_len, in_pos;
    int eof_in;
    int mode;                 /* 0 undecided, 1 plain, 2 gzip */
    int done;
    uint32_t gz_crc, gz_len;  /* CRC-32 and length of the member so far */
#ifdef RR_ISAL
    struct inflate_state *z;
    int idle;                 /* calls in a row without progress */
#else
    z_stream z;
    int z_init;
    int own_check;            /* CRC-32 and length are checked here instead of inside zlib (same check, faster CRC) */
    uint8_t tail[8];          /* the last 8 compressed bytes consumed: at the end of a member, its trailer */
#endif
} src_t;

/* make at least k unread bytes available if the file has them; returns available count */
static size_t need(src_t *s, size_t k) {
    while (s->in_len - s->in_pos < k && !s->eof_in) {
        if (s->want_md5) md5x_wait(&s->md5);
        if (s->in_pos > IN_KEEP) {
            const size_t gone = s->in_pos - IN_KEEP;
            memmove(s->in, s->in + gone, s->in_len - gone);
            s->in_len -= gone;
            s->in_pos = IN_KEEP;
        }
        ssize_t r;
        do r = read(s->fd, s->in + s->in_len, IN_CAP - (s->in_len - s->in_pos)); while (r < 0 && errno == EINTR);
        if (r < 0) die("read error in %s: %s", s->sf->path, strerror(errno));
        if (r == 0) { s->eof_in = 1; break; }
        if (s->want_md5) md5x_put(&s->md5, s->in + s->in_len, (size_t)r);
        s->sf->size += (uint64_t)r;
        s->in_len += (size_t)r;
    }
    return s->in_len - s->in_pos;
}

static inline uint32_t le32(const uint8_t *t) {
    return (uint32_t)t[0] | (uint32_t)t[1] << 8 | (uint32_t)t[2] << 16 | (uint32_t)t[3] << 24;
}
static void check_crc(const src_t *s, const uint8_t *t) {
    if (le32(t) != s->gz_crc) die("corrupt gzip data in %s (incorrect data check)", s->sf->path);
}
static void check_len(const src_t *s, const uint8_t *t) {
    if (le32(t) != s->gz_len) die("corrupt gzip data in %s (incorrect length check)", s->sf->path);
}

/* Two implementations of the same three functions:
 *   gz_start  at the start of a gzip member (the two magic bytes are there)
 *   gz_more   decompresses up to room bytes to 'to', sets *made; returns 1 at the end of the member, CRC-32
 *             and length checked; dies if the data are damaged or end too early
 *   gz_free */
#ifdef RR_ISAL
/* ISA-L only decodes the deflate data; the gzip header and trailer are read here, with zlib's checks,
 * their order and their messages. */
static uint8_t gz_byte(src_t *s) {
    if (!need(s, 1)) die("truncated gzip stream in %s", s->sf->path);
    return s->in[s->in_pos++];
}
static uint8_t gz_hbyte(src_t *s, uint32_t *hcrc) {
    const uint8_t c = gz_byte(s);
    *hcrc = rr_crc32(*hcrc, &c, 1);
    return c;
}
static void gz_start(src_t *s) {
    uint32_t hc = 0;
    gz_hbyte(s, &hc);
    gz_hbyte(s, &hc);
    const int method = gz_hbyte(s, &hc), flags = gz_hbyte(s, &hc);
    if (method != 8) die("corrupt gzip data in %s (unknown compression method)", s->sf->path);
    if (flags & 0xe0) die("corrupt gzip data in %s (unknown header flags set)", s->sf->path);
    for (int i = 0; i < 6; i++) gz_hbyte(s, &hc);                  /* time, extra flags, system */
    if (flags & 4) {                                              /* extra field */
        unsigned n = gz_hbyte(s, &hc);
        n |= (unsigned)gz_hbyte(s, &hc) << 8;
        while (n--) gz_hbyte(s, &hc);
    }
    if (flags & 8) while (gz_hbyte(s, &hc)) { }                    /* file name */
    if (flags & 16) while (gz_hbyte(s, &hc)) { }                   /* comment */
    if (flags & 2) {                                              /* CRC of the header */
        unsigned v = gz_byte(s);
        v |= (unsigned)gz_byte(s) << 8;
        if (v != (hc & 0xffff)) die("corrupt gzip data in %s (header crc mismatch)", s->sf->path);
    }
    if (!s->z) s->z = xmalloc(sizeof *s->z);
    isal_inflate_init(s->z);
    s->z->crc_flag = ISAL_DEFLATE;
    s->gz_crc = s->gz_len = 0;
    s->idle = 0;
}
static int gz_more(src_t *s, uint8_t *to, size_t room, size_t *made) {
    struct inflate_state *z = s->z;
    const size_t avail = need(s, 1);          /* may be 0: ISA-L can still hold data it has not delivered */
    if (room > (1u << 30)) room = 1u << 30;
    z->next_in = s->in + s->in_pos;
    z->avail_in = (uint32_t)avail;
    z->next_out = to;
    z->avail_out = (uint32_t)room;
    const int r = isal_inflate(z);
    *made = room - z->avail_out;
    if (z->avail_in > s->in_pos + avail) die("corrupt gzip data in %s (invalid deflate data)", s->sf->path);
    const int moved = z->avail_in != avail;
    s->in_pos += avail - z->avail_in;         /* backwards if ISA-L hands back bytes of an earlier call */
    if (r < 0 || r == ISAL_NEED_DICT) die("corrupt gzip data in %s (invalid deflate data)", s->sf->path);
    s->gz_crc = rr_crc32(s->gz_crc, to, *made);
    s->gz_len += (uint32_t)*made;
    if (z->block_state != ISAL_BLOCK_FINISH) {
        s->idle = *made || moved ? 0 : s->idle + 1;
        if (s->idle > 8) {
            if (avail) die("internal: no progress in decompressing %s", s->sf->path);
            die("truncated gzip stream in %s", s->sf->path);
        }
        return 0;
    }
    /* the trailer: first the whole bytes that ISA-L has read ahead (none from 2.32.1 on), then from the input */
    if (z->tmp_in_size || z->read_in_length < 0 || z->read_in_length > 64) die("internal: decompressor state at the end of a member");
    uint8_t t[8];
    int n = z->read_in_length / 8;
    const uint64_t v = n ? z->read_in >> (z->read_in_length % 8) : 0;
    for (int i = 0; i < n; i++) t[i] = (uint8_t)(v >> (8 * i));
    while (n < 4) t[n++] = gz_byte(s);
    check_crc(s, t);
    while (n < 8) t[n++] = gz_byte(s);
    check_len(s, t + 4);
    return 1;
}
static void gz_free(src_t *s) { free(s->z); }
const char *rr_inflate_impl(void) { return "ISA-L"; }
#else
/* zlib leaves CRC-32 and length to us, except where the header has a CRC of its own (flag FHCRC, very
 * rare), which only zlib checks, or where zlib is too old for inflateValidate */
static void gz_start(src_t *s) {
    if (s->z_init) inflateReset(&s->z);
    else if (inflateInit2(&s->z, 15 + 16) != Z_OK) die("zlib initialisation failed");
    s->z_init = 1;
    s->own_check = 0;
    s->gz_crc = s->gz_len = 0;
#if defined(ZLIB_VERNUM) && ZLIB_VERNUM >= 0x1290
    const int fhcrc = need(s, 4) >= 4 && (s->in[s->in_pos + 3] & 2);
    if (inflateValidate(&s->z, fhcrc) != Z_OK) die("zlib initialisation failed");
    s->own_check = !fhcrc;
#endif
}
static int gz_more(src_t *s, uint8_t *to, size_t room, size_t *made) {
    const size_t avail = need(s, 1);
    if (!avail) die("truncated gzip stream in %s", s->sf->path);
    const uint8_t *in = s->in + s->in_pos;
    if (room > (1u << 30)) room = 1u << 30;
    s->z.next_in = (Bytef *)in;
    s->z.avail_in = (uInt)avail;
    s->z.next_out = to;
    s->z.avail_out = (uInt)room;
    const int r = inflate(&s->z, Z_NO_FLUSH);
    *made = room - s->z.avail_out;
    const size_t used = avail - s->z.avail_in;
    s->in_pos += used;
    if (s->own_check) {
        s->gz_crc = rr_crc32(s->gz_crc, to, *made);
        s->gz_len += (uint32_t)*made;
        if (used >= 8) memcpy(s->tail, in + used - 8, 8);
        else if (used) {
            memmove(s->tail, s->tail + used, 8 - used);
            memcpy(s->tail + 8 - used, in, used);
        }
    }
    if (r == Z_STREAM_END) {
        if (s->own_check) {
            check_crc(s, s->tail);
            check_len(s, s->tail + 4);
        }
        return 1;
    }
    if (r != Z_OK && r != Z_BUF_ERROR)        /* Z_BUF_ERROR: needs more input, or the file is truncated */
        die("corrupt gzip data in %s (%s)", s->sf->path, s->z.msg ? s->z.msg : "zlib error");
    return 0;
}
static void gz_free(src_t *s) { if (s->z_init) inflateEnd(&s->z); }
const char *rr_inflate_impl(void) { return "zlib"; }
#endif

static void src_open(src_t *s, srcfile_t *sf, int want_md5) {
    memset(s, 0, sizeof *s);
    s->sf = sf;
    s->want_md5 = want_md5;
    s->fd = open(sf->path, O_RDONLY);
    if (s->fd < 0) die("cannot open %s: %s", sf->path, strerror(errno));
    s->in = xmalloc(IN_CAP + IN_KEEP);
    if (want_md5) md5x_start(&s->md5);
    size_t a = need(s, 2);
    if (a >= 2 && s->in[s->in_pos] == 0x1f && s->in[s->in_pos + 1] == 0x8b) {
        s->mode = 2;
        gz_start(s);
    } else {
        s->mode = 1;
    }
}

static int all_zero_rest(src_t *s) {
    for (;;) {
        for (size_t i = s->in_pos; i < s->in_len; i++) if (s->in[i]) return 0;
        s->in_pos = s->in_len;
        if (need(s, 1) == 0) return 1;
    }
}

/* decompress up to cap bytes into dst; 0 = end of this file */
static size_t src_read(src_t *s, char *dst, size_t cap) {
    if (s->done) return 0;
    if (s->mode == 1) {
        size_t a = need(s, 1);
        if (!a) { s->done = 1; return 0; }
        size_t n = a < cap ? a : cap;
        memcpy(dst, s->in + s->in_pos, n);
        s->in_pos += n;
        return n;
    }
    size_t out = 0;
    while (out < cap && !s->done) {
        size_t made;
        const int end = gz_more(s, (uint8_t *)dst + out, cap - out, &made);
        out += made;
        if (!end) continue;
        const size_t a = need(s, 2);
        if (a >= 2 && s->in[s->in_pos] == 0x1f && s->in[s->in_pos + 1] == 0x8b) gz_start(s);   /* next member */
        else if (all_zero_rest(s)) s->done = 1;                   /* end of the file, or padding */
        else die("unexpected data after gzip stream in %s", s->sf->path);
    }
    return out;
}

static void src_close(src_t *s) {
    if (s->mode == 1 || s->mode == 2) {
        /* drain so the MD5 and size cover the whole file even if trailing bytes were not needed */
        while (need(s, IN_CAP)) s->in_pos = s->in_len;
    }
    gz_free(s);
    if (s->want_md5) md5x_finish(&s->md5, s->sf->md5);
    else s->sf->md5[0] = 0;
    close(s->fd);
    free(s->in);
}

/* ---------------- FASTQ parsing ---------------- */
static inline long line_at(const char *d, size_t p, size_t len) {
    const char *e = memchr(d + p, '\n', len - p);
    return e ? (long)(e - (d + p)) : -1;
}

/* parse complete records; returns offset after the last complete one */
static size_t parse(block_t *b, const char *where) {
    size_t p = 0;
    b->n = 0;
    for (;;) {
        size_t p0 = p;
        long l1, l2, l3, l4;
        if (p0 >= b->len || (l1 = line_at(b->d, p0, b->len)) < 0) return p0;
        size_t ps = p0 + l1 + 1;
        if (ps >= b->len || (l2 = line_at(b->d, ps, b->len)) < 0) return p0;
        size_t pp = ps + l2 + 1;
        if (pp + 1 < b->len && b->d[pp + 1] == '\n' && b->d[pp] != '\n') l3 = 1;     /* a bare '+' */
        else if (pp >= b->len || (l3 = line_at(b->d, pp, b->len)) < 0) return p0;
        size_t pq = pp + l3 + 1;
        if (pq >= b->len || (l4 = line_at(b->d, pq, b->len)) < 0) return p0;
        if (b->d[p0] != '@' || b->d[pp] != '+') die("invalid FASTQ record in %s", where);
        long hl = l1 - 1, sl = l2, ql = l4;
        if (hl > 0 && b->d[p0 + l1 - 1] == '\r') hl--;
        if (sl && b->d[ps + sl - 1] == '\r') sl--;
        if (ql && b->d[pq + ql - 1] == '\r') ql--;
        if (sl != ql) die("sequence and quality lengths differ in %s", where);
        if (b->n == b->rcap) {
            b->rcap = b->rcap ? 2 * b->rcap : 4096;
            b->r = xrealloc(b->r, (size_t)b->rcap * sizeof(rec_t));
        }
        const size_t h = p0 + 1;
        size_t tl = hl > 0 ? (size_t)hl : 0;                     /* first token: up to a blank or tab */
        const char *e = memchr(b->d + h, ' ', tl);
        if (e) tl = (size_t)(e - (b->d + h));
        if ((e = memchr(b->d + h, '\t', tl))) tl = (size_t)(e - (b->d + h));
        rec_t *r = &b->r[b->n++];
        r->h = (uint32_t)h;
        r->hl = (uint32_t)hl;
        r->tl = (uint32_t)tl;
        r->s = (uint32_t)ps;
        r->sl = (uint32_t)sl;
        r->q = (uint32_t)pq;
        p = pq + l4 + 1;
    }
}

static void *reader_main(void *arg) {
    reader_t *R = arg;
    char *carry = NULL;
    size_t ncarry = 0;
    for (int fi = 0; fi < R->nfiles; fi++) {
        src_t S;
        src_open(&S, &R->files[fi], R->want_md5);
        const char *fname = R->files[fi].path;
        for (;;) {
            block_t *b = q_get(&R->empty);
            b->len = 0;
            size_t target = ncarry + BLOCK_CAP;
            if (b->cap < target + 1) {
                b->cap = target + target / 16 + 1;     /* some room for a longer carry next time */
                free(b->d);                            /* the old content is not needed */
                b->d = xmalloc(b->cap);
            }
            if (b->cap > (size_t)UINT32_MAX) die("FASTQ record too large in %s", fname);
            if (ncarry) {
                memcpy(b->d, carry, ncarry);
                b->len = ncarry;
                ncarry = 0;
            }
            int eof = 0;
            while (b->len < target) {
                size_t k = src_read(&S, b->d + b->len, target - b->len);
                if (k == 0) { eof = 1; break; }
                b->len += k;
            }
            if (eof && b->len && b->d[b->len - 1] != '\n') b->d[b->len++] = '\n';
            size_t used = parse(b, fname);
            if (used < b->len) {
                if (eof) {
                    for (size_t i = used; i < b->len; i++)
                        if (b->d[i] != '\n' && b->d[i] != '\r' && b->d[i] != ' ' && b->d[i] != '\t')
                            die("incomplete FASTQ record at the end of %s", fname);
                } else {
                    ncarry = b->len - used;
                    carry = xrealloc(carry, ncarry);
                    memcpy(carry, b->d + used, ncarry);
                }
            }
            R->nrec += (uint64_t)b->n;
            if (b->n) q_put(&R->full, b);
            else q_put(&R->empty, b);
            if (eof) break;
        }
        src_close(&S);
    }
    free(carry);
    q_put(&R->full, NULL);
    return NULL;
}

/* ---------------- folders as input ---------------- */
int is_fastq_name(const char *n) {
    static const char *ext[] = { ".fastq", ".fq", ".fastq.gz", ".fq.gz" };
    size_t l = strlen(n);
    if (n[0] == '.') return 0;                                   /* hidden files */
    for (int i = 0; i < 4; i++) {
        size_t e = strlen(ext[i]);
        if (l > e && !strcmp(n + l - e, ext[i])) return 1;
    }
    return 0;
}
static int cmp_natural(const void *a, const void *b) { return strverscmp(*(char *const *)a, *(char *const *)b); }
static int is_dir(const char *p) {
    struct stat st;
    return !stat(p, &st) && S_ISDIR(st.st_mode);
}
static void list_put(buf_t *o, const char *dir, const char *name) {
    size_t dl = strlen(dir);
    while (dl > 1 && dir[dl - 1] == '/') dl--;
    if (strchr(name, ';')) die("file name with ';' cannot be used in a list of files: %s", name);
    if (o->n) buf_byte(o, ';');
    buf_put(o, dir, dl);
    buf_byte(o, '/');
    buf_put(o, name, strlen(name));
}

static int in_dir(const char *dir, const char *name) {
    size_t pl = strlen(dir) + strlen(name) + 2;
    char *p = xmalloc(pl);
    snprintf(p, pl, "%s/%s", dir, name);
    const int there = !access(p, F_OK);
    free(p);
    return there;
}
/* Counts (up to 2) the ways to give entries e.. the recorded names i..: a file takes one name, a folder one
 * or more different names that are in it. Each (e, i) is worked out once: memo holds ways + 1 (0 = not yet),
 * pick the number of names entry e takes on the first way, has whether name i is in folder e (+ 1). */
typedef struct {
    char **ent;
    char *const *names;
    int ne, nn;
    uint8_t *isdir, *memo, *has;
    int *pick, *lim;          /* lim[i]: first index after i whose name already occurs in names[i..] before it */
} assign_t;
static int assign_has(assign_t *A, int e, int i) {
    uint8_t *h = &A->has[(size_t)e * (size_t)A->nn + (size_t)i];
    if (!*h) *h = (uint8_t)(1 + in_dir(A->ent[e], A->names[i]));
    return *h - 1;
}
static int assign_ways(assign_t *A, int e, int i) {
    if (e == A->ne) return i == A->nn;
    const size_t at = (size_t)e * (size_t)(A->nn + 1) + (size_t)i;
    if (A->memo[at]) return A->memo[at] - 1;
    int w = 0, pick = 0;
    if (!A->isdir[e]) {
        if (i < A->nn && (w = assign_ways(A, e + 1, i + 1))) pick = 1;
    } else {
        for (int k = 1; i + k <= A->nn - (A->ne - e - 1) && w < 2; k++) {
            if (i + k - 1 >= A->lim[i] || !assign_has(A, e, i + k - 1)) break;
            const int sub = assign_ways(A, e + 1, i + k);
            if (sub && !pick) pick = k;
            w += sub;
        }
        if (w > 2) w = 2;
    }
    A->pick[at] = pick;
    A->memo[at] = (uint8_t)(w + 1);
    return w;
}

/* A ';' list of files in which each folder is replaced by the FASTQ files in it (.fastq, .fq, with or
 * without .gz; not subfolders) in natural order, so run_2 comes before run_10. With names (the raw
 * files a mask records for this mate, in order), folders stand for exactly those files: files added
 * to a folder later do not matter, and the order is the recorded one. Returns a new string; a list without folders comes back unchanged. */
char *spec_expand(const char *spec, char *const *names, int nnames) {
    buf_t o = { 0 };
    char *s = xstrdup(spec), *save = NULL;
    int nent = 0, ndir = 0;
    for (char *f = strtok_r(s, ";", &save); f; f = strtok_r(NULL, ";", &save)) {
        if (!*f) continue;
        nent++;
        if (is_dir(f)) ndir++;
    }
    free(s);
    if (ndir && names) {
        if (!nnames) die("the mask records no raw files for this input; give the files instead of the folder %s", spec);
        for (int i = 0; i < nnames; i++) {
            if (!*names[i] || strchr(names[i], '/')) die("mask records an unusable raw file name: '%s'", names[i]);
            for (int j = 0; nent == 1 && j < i; j++)
                if (!strcmp(names[i], names[j]))
                    die("the mask records two raw files named %s (from different folders); give those folders, in the same order, or the files", names[i]);
        }
        if (nent != 1) {
            /* several folders (or folders and files), in the order given: a file stands for the next recorded
             * file, a folder for the recorded files that follow and are in it. The mask does not record where
             * one folder ended, so this must be possible in exactly one way. */
            assign_t A = { .names = names, .nn = nnames };
            A.ent = xmalloc((size_t)nent * sizeof *A.ent);
            s = xstrdup(spec);
            save = NULL;
            for (char *f = strtok_r(s, ";", &save); f; f = strtok_r(NULL, ";", &save))
                if (*f) A.ent[A.ne++] = f;
            const size_t cells = (size_t)A.ne * (size_t)(nnames + 1);
            A.isdir = xcalloc((size_t)A.ne, 1);
            A.memo = xcalloc(cells, 1);
            A.has = xcalloc(cells, 1);
            A.pick = xcalloc(cells, sizeof *A.pick);
            for (int e = 0; e < A.ne; e++) A.isdir[e] = (uint8_t)is_dir(A.ent[e]);
            A.lim = xmalloc((size_t)(nnames + 1) * sizeof *A.lim);
            A.lim[nnames] = nnames;
            for (int i = nnames - 1; i >= 0; i--) {
                int j = i + 1;
                while (j < A.lim[i + 1] && strcmp(names[i], names[j])) j++;
                A.lim[i] = j;
            }
            const int found = assign_ways(&A, 0, 0);
            if (!found) die("the folders and files given do not hold the raw files the mask records, in its order (%d file(s), first %s)", nnames, names[0]);
            if (found > 1) die("the raw files the mask records fit the folders given in more than one way (a file was added?); give the files instead of the folders");
            for (int e = 0, i = 0; e < A.ne; e++) {
                const int k = A.pick[(size_t)e * (size_t)(nnames + 1) + (size_t)i];
                if (!A.isdir[e]) {
                    if (o.n) buf_byte(&o, ';');
                    buf_put(&o, A.ent[e], strlen(A.ent[e]));
                } else {
                    for (int j = 0; j < k; j++) list_put(&o, A.ent[e], names[i + j]);
                }
                i += k;
            }
            free(s);
            free(A.ent);
            free(A.isdir);
            free(A.memo);
            free(A.has);
            free(A.pick);
            free(A.lim);
            buf_byte(&o, 0);
            return (char *)o.d;
        }
        char *d = xstrdup(spec);
        char *t = d + strlen(d);
        while (t > d && t[-1] == ';') *--t = 0;                  /* tolerate a trailing ';' */
        for (int i = 0; i < nnames; i++) list_put(&o, d, names[i]);
        free(d);
        buf_byte(&o, 0);
        return (char *)o.d;
    }
    s = xstrdup(spec);
    save = NULL;
    for (char *f = strtok_r(s, ";", &save); f; f = strtok_r(NULL, ";", &save)) {
        if (!*f) continue;
        if (!is_dir(f)) {
            if (o.n) buf_byte(&o, ';');
            buf_put(&o, f, strlen(f));
            continue;
        }
        DIR *dp = opendir(f);
        if (!dp) die("cannot open folder %s: %s", f, strerror(errno));
        char **v = NULL;
        int n = 0;
        struct dirent *de;
        while ((de = readdir(dp))) {
            if (!is_fastq_name(de->d_name)) continue;
            size_t pl = strlen(f) + strlen(de->d_name) + 2;
            char *p = xmalloc(pl);
            snprintf(p, pl, "%s/%s", f, de->d_name);
            struct stat st;
            int reg = !stat(p, &st) && S_ISREG(st.st_mode);
            free(p);
            if (!reg) continue;
            v = xrealloc(v, (size_t)(n + 1) * sizeof *v);
            v[n++] = xstrdup(de->d_name);
        }
        closedir(dp);
        if (!n) die("no FASTQ files (.fastq, .fq, .fastq.gz, .fq.gz) in folder %s", f);
        qsort(v, (size_t)n, sizeof *v, cmp_natural);
        for (int i = 0; i < n; i++) {
            list_put(&o, f, v[i]);
            free(v[i]);
        }
        free(v);
    }
    free(s);
    buf_byte(&o, 0);
    return (char *)o.d;
}

int spec_has_folder(const char *spec) {
    char *s = xstrdup(spec), *save = NULL;
    int n = 0;
    for (char *f = strtok_r(s, ";", &save); f; f = strtok_r(NULL, ";", &save)) n += *f && is_dir(f);
    free(s);
    return n > 0;
}

void reader_start(reader_t *R, const char *spec_in, int mate, int want_md5) {
    memset(R, 0, sizeof *R);
    R->mate = mate;
    R->want_md5 = want_md5;
    char *s = spec_expand(spec_in, NULL, 0), *save = NULL;
    for (char *f = strtok_r(s, ";", &save); f; f = strtok_r(NULL, ";", &save)) {
        if (!*f) continue;
        R->files = xrealloc(R->files, (size_t)(R->nfiles + 1) * sizeof(srcfile_t));
        memset(&R->files[R->nfiles], 0, sizeof(srcfile_t));
        R->files[R->nfiles].path = xstrdup(f);
        R->nfiles++;
    }
    free(s);
    if (!R->nfiles) die("no input file given for mate %d", mate);
    for (int i = 0; i < R->nfiles; i++)
        if (access(R->files[i].path, R_OK)) die("cannot read %s: %s", R->files[i].path, strerror(errno));
    q_init(&R->full);
    q_init(&R->empty);
    for (int i = 0; i < RR_QN; i++) q_put(&R->empty, xcalloc(1, sizeof(block_t)));
    if (pthread_create(&R->th, NULL, reader_main, R)) die("cannot start reader thread");
    R->started = 1;
}

block_t *reader_next(reader_t *R) { return q_get(&R->full); }
void reader_release(reader_t *R, block_t *b) { q_put(&R->empty, b); }
void reader_join(reader_t *R) {
    if (!R->started) return;
    pthread_join(R->th, NULL);
    R->started = 0;
    /* free the blocks that came back; one the caller still holds stays valid */
    while (R->empty.cnt) {
        block_t *b = q_get(&R->empty);
        free(b->d);
        free(b->r);
        free(b);
    }
}

/* ---------------- names and pairs ---------------- */
/* length of a read name without its mate suffix: #0/1, #0/2, /1 or /2 */
size_t name_core_len(const char *h, size_t tl) {
    if (tl > 2 && h[tl - 2] == '/' && (h[tl - 1] == '1' || h[tl - 1] == '2'))
        return tl > 4 && h[tl - 4] == '#' && h[tl - 3] == '0' ? tl - 4 : tl - 2;
    return tl;
}

void pairs_open(pairs_t *P, const char *spec1, const char *spec2, int want_md5) {
    memset(P, 0, sizeof *P);
    P->nm = spec2 ? 2 : 1;
    /* start both readers before waiting for data: with named pipes the producer may open its
     * outputs one after the other and write only once all are open */
    reader_start(&P->r[0], spec1, 1, want_md5);
    if (spec2) reader_start(&P->r[1], spec2, 2, want_md5);
    P->b[0] = reader_next(&P->r[0]);
    if (spec2) P->b[1] = reader_next(&P->r[1]);
}

int pairs_next(pairs_t *P, const block_t **b1, const rec_t **r1, const block_t **b2, const rec_t **r2) {
    if (P->nm == 1) {
        if (P->b[0] && P->i[0] == P->b[0]->n) {
            reader_release(&P->r[0], P->b[0]);
            P->b[0] = reader_next(&P->r[0]);
            P->i[0] = 0;
        }
        if (!P->b[0]) return 0;
        *b1 = P->b[0];
        *r1 = &P->b[0]->r[P->i[0]++];
        *b2 = NULL;
        *r2 = NULL;
        P->n++;
        return 1;
    }
    for (int m = 0; m < 2; m++) {
        if (P->b[m] && P->i[m] == P->b[m]->n) {
            reader_release(&P->r[m], P->b[m]);
            P->b[m] = reader_next(&P->r[m]);
            P->i[m] = 0;
        }
    }
    if (!P->b[0] && !P->b[1]) return 0;
    if (!P->b[0] || !P->b[1])
        die("R1 and R2 contain different numbers of reads (after %llu pairs)", (unsigned long long)P->n);
    const block_t *a = P->b[0], *c = P->b[1];
    const rec_t *x = &a->r[P->i[0]++], *y = &c->r[P->i[1]++];
    size_t k1 = name_core_len(a->d + x->h, x->tl), k2 = name_core_len(c->d + y->h, y->tl);
    if (k1 != k2 || memcmp(a->d + x->h, c->d + y->h, k1))
        die("read names of R1 and R2 differ at pair %llu (%.*s vs %.*s)", (unsigned long long)P->n + 1,
            (int)(k1 < 200 ? k1 : 200), a->d + x->h, (int)(k2 < 200 ? k2 : 200), c->d + y->h);
    *b1 = a; *r1 = x; *b2 = c; *r2 = y;
    P->n++;
    return 1;
}

void pairs_close(pairs_t *P) {
    for (int m = 0; m < P->nm; m++) {
        if (P->b[m]) die("internal: pairs_close before end of input");
        reader_join(&P->r[m]);
    }
}

int single_open_check(const char *spec) {
    char *s = xstrdup(spec), *save = NULL;
    int ok = 1;
    for (char *f = strtok_r(s, ";", &save); f; f = strtok_r(NULL, ";", &save)) {
        struct stat st;
        if (stat(f, &st) || !S_ISREG(st.st_mode)) ok = 0;
    }
    free(s);
    return ok;
}
