/* Threaded FASTQ reader: one thread per mate decompresses (gzip, multi-member/BGZF, or plain),
 * computes the MD5 of the file bytes as read, and parses complete records into blocks. */
#include "rr.h"

#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

#define BLOCK_CAP (1u << 20)     /* new decompressed bytes per block */
#define IN_CAP (1u << 20)        /* compressed read size */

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

/* newest entry first: for the pool of free blocks, so the block used last is used again */
static block_t *q_get_newest(queue_t *q) {
    pthread_mutex_lock(&q->mu);
    while (q->cnt == 0) pthread_cond_wait(&q->ne, &q->mu);
    block_t *b = q->slot[(q->head + q->cnt - 1) % RR_QN];
    q->cnt--;
    pthread_cond_signal(&q->nf);
    pthread_mutex_unlock(&q->mu);
    return b;
}

/* ---------------- byte source with decompression ---------------- */
typedef struct {
    int fd;
    srcfile_t *sf;
    md5_t md5;
    int want_md5;
    uint8_t *in;
    size_t in_len, in_pos;
    int eof_in;
    int mode;                 /* 0 undecided, 1 plain, 2 gzip */
    int done;
    z_stream z;
    int z_init;
    /* gzip CRC-32 and length are checked here instead of inside zlib (same check, faster CRC) */
    int own_check;
    uint32_t gz_crc, gz_len;
    uint8_t tail[8];          /* the last 8 compressed bytes consumed: at the end of a member, its trailer */
} src_t;

/* make at least k unread bytes available if the file has them; returns available count */
static size_t need(src_t *s, size_t k) {
    while (s->in_len - s->in_pos < k && !s->eof_in) {
        if (s->in_pos) {
            memmove(s->in, s->in + s->in_pos, s->in_len - s->in_pos);
            s->in_len -= s->in_pos;
            s->in_pos = 0;
        }
        ssize_t r;
        do r = read(s->fd, s->in + s->in_len, IN_CAP - s->in_len); while (r < 0 && errno == EINTR);
        if (r < 0) die("read error in %s: %s", s->sf->path, strerror(errno));
        if (r == 0) { s->eof_in = 1; break; }
        if (s->want_md5) md5_update(&s->md5, s->in + s->in_len, (size_t)r);
        s->sf->size += (uint64_t)r;
        s->in_len += (size_t)r;
    }
    return s->in_len - s->in_pos;
}

static void src_open(src_t *s, srcfile_t *sf, int want_md5) {
    memset(s, 0, sizeof *s);
    s->sf = sf;
    s->want_md5 = want_md5;
    s->fd = open(sf->path, O_RDONLY);
    if (s->fd < 0) die("cannot open %s: %s", sf->path, strerror(errno));
    s->in = xmalloc(IN_CAP);
    if (want_md5) md5_init(&s->md5);
    size_t a = need(s, 2);
    if (a >= 2 && s->in[s->in_pos] == 0x1f && s->in[s->in_pos + 1] == 0x8b) {
        s->mode = 2;
        if (inflateInit2(&s->z, 15 + 16) != Z_OK) die("zlib initialisation failed");
        s->z_init = 1;
#if defined(ZLIB_VERNUM) && ZLIB_VERNUM >= 0x1290
        s->own_check = inflateValidate(&s->z, 0) == Z_OK;      /* else zlib keeps checking itself */
#endif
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
        if (s->in_len == s->in_pos && need(s, 1) == 0) die("truncated gzip stream in %s", s->sf->path);
        s->z.next_in = s->in + s->in_pos;
        s->z.avail_in = (uInt)(s->in_len - s->in_pos);
        s->z.next_out = (Bytef *)dst + out;
        s->z.avail_out = (uInt)(cap - out);
        const uint8_t *in0 = s->in + s->in_pos;
        int r = inflate(&s->z, Z_NO_FLUSH);
        const size_t made = (cap - s->z.avail_out) - out, used = (s->in_len - s->z.avail_in) - s->in_pos;
        if (s->own_check) {
            if (made) {
                s->gz_crc = rr_crc32(s->gz_crc, dst + out, made);
                s->gz_len += (uint32_t)made;
            }
            if (used >= 8) memcpy(s->tail, in0 + used - 8, 8);
            else if (used) {
                memmove(s->tail, s->tail + used, 8 - used);
                memcpy(s->tail + 8 - used, in0, used);
            }
        }
        out += made;
        s->in_pos += used;
        if (r == Z_STREAM_END) {
            if (s->own_check) {
                const uint8_t *t = s->tail;
                const uint32_t crc = (uint32_t)t[0] | (uint32_t)t[1] << 8 | (uint32_t)t[2] << 16 | (uint32_t)t[3] << 24;
                const uint32_t len = (uint32_t)t[4] | (uint32_t)t[5] << 8 | (uint32_t)t[6] << 16 | (uint32_t)t[7] << 24;
                if (crc != s->gz_crc) die("corrupt gzip data in %s (incorrect data check)", s->sf->path);
                if (len != s->gz_len) die("corrupt gzip data in %s (incorrect length check)", s->sf->path);
                s->gz_crc = 0;
                s->gz_len = 0;
            }
            size_t a = need(s, 2);
            if (a == 0) { s->done = 1; break; }
            if (a >= 2 && s->in[s->in_pos] == 0x1f && s->in[s->in_pos + 1] == 0x8b) {
                inflateReset(&s->z);
                continue;
            }
            if (all_zero_rest(s)) { s->done = 1; break; }
            die("unexpected data after gzip stream in %s", s->sf->path);
        }
        if (r == Z_BUF_ERROR) continue;   /* needs more input; loop refills or reports truncation */
        if (r != Z_OK) die("corrupt gzip data in %s (%s)", s->sf->path, s->z.msg ? s->z.msg : "zlib error");
    }
    return out;
}

static void src_close(src_t *s) {
    if (s->mode == 1 || s->mode == 2) {
        /* drain so the MD5 and size cover the whole file even if trailing bytes were not needed */
        while (need(s, IN_CAP)) s->in_pos = s->in_len;
    }
    if (s->z_init) inflateEnd(&s->z);
    if (s->want_md5) md5_hex(&s->md5, s->sf->md5);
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
        if (pp >= b->len || (l3 = line_at(b->d, pp, b->len)) < 0) return p0;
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
        size_t h = p0 + 1, te = h;
        while (te < h + (size_t)hl && b->d[te] != ' ' && b->d[te] != '\t') te++;
        rec_t *r = &b->r[b->n++];
        r->h = (uint32_t)h;
        r->hl = (uint32_t)hl;
        r->tl = (uint32_t)(te - h);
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
            block_t *b = q_get_newest(&R->empty);
            b->len = 0;
            size_t target = ncarry + BLOCK_CAP;
            if (b->cap < target + 1) {
                b->cap = target + 1;
                b->d = xrealloc(b->d, b->cap);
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
static int is_fastq_name(const char *n) {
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
            for (int j = 0; j < i; j++)
                if (!strcmp(names[i], names[j]))
                    die("the mask records two raw files named %s (from different folders); give the files instead of the folder", names[i]);
        }
        if (nent != 1) {
            /* several folders (or folders and files): go through the entries in the order given; a file
             * stands for the next recorded file, a folder for the recorded files that follow and are in it */
            int i = 0;
            s = xstrdup(spec);
            save = NULL;
            for (char *f = strtok_r(s, ";", &save); f; f = strtok_r(NULL, ";", &save)) {
                if (!*f) continue;
                if (!is_dir(f)) {
                    if (o.n) buf_byte(&o, ';');
                    buf_put(&o, f, strlen(f));
                    i++;
                    continue;
                }
                const int i0 = i;
                for (; i < nnames; i++) {
                    size_t pl = strlen(f) + strlen(names[i]) + 2;
                    char *p = xmalloc(pl);
                    snprintf(p, pl, "%s/%s", f, names[i]);
                    const int there = !access(p, F_OK);
                    free(p);
                    if (!there) break;
                    list_put(&o, f, names[i]);
                }
                if (i == i0 && i < nnames) die("folder %s does not contain the next raw file the mask records (%s)", f, names[i]);
                if (i == i0) die("folder %s: no recorded raw file is left for it", f);
            }
            free(s);
            if (i < nnames) die("raw file %s recorded in the mask is not in the folders and files given", names[i]);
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
    if (R->started) pthread_join(R->th, NULL);
    R->started = 0;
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
