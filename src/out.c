/* FASTQ output, interleaved or split. Split outputs may be named pipes: both are flushed
 * together in small units so readers that consume R1 and R2 in lockstep cannot deadlock. */
#include "rr.h"

#include <errno.h>
#include <fcntl.h>
#include <poll.h>
#include <stdlib.h>
#include <string.h>
#include <sys/ioctl.h>
#include <sys/stat.h>
#include <unistd.h>

static void o_init(out_t *o, FILE *f) {
    memset(o, 0, sizeof *o);
    o->f = f;
    o->cap = 4u << 20;
    o->b = xmalloc(o->cap);
    o->unit = o->cap / 2;
    struct stat st;
    int fd = fileno(f);
    if (!fstat(fd, &st) && S_ISFIFO(st.st_mode)) {
        o->fifo = 1;
        setvbuf(f, NULL, _IONBF, 0);
#ifdef F_SETPIPE_SZ
        long ps = fcntl(fd, F_SETPIPE_SZ, 1 << 20);
        if (ps <= 0) ps = fcntl(fd, F_GETPIPE_SZ);
        o->unit = ps > 0 ? (size_t)ps / 4 : 16384;
#else
        o->unit = 16384;
#endif
    }
}

static void o_flush(out_t *o) {
    if (o->n && fwrite(o->b, 1, o->n, o->f) != o->n) die("write error: %s", strerror(errno));
    o->written += o->n;
    o->n = 0;
}

static inline void o_put(out_t *o, const char *s, size_t l) {
    if (o->n + l > o->cap) {
        o_flush(o);
        if (l > o->cap) {
            if (fwrite(s, 1, l, o->f) != l) die("write error: %s", strerror(errno));
            o->written += l;
            return;
        }
    }
    memcpy(o->b + o->n, s, l);
    o->n += l;
}

/* Named pipes are opened O_RDWR (Linux): open() does not block, so the order in which the
 * consumer opens its ends does not matter. Because we then also hold a read end, closing must
 * wait for the consumer (see fifo_close), or data still in the pipe would be discarded. */
static FILE *wopen(const char *p, int *named_fifo) {
    *named_fifo = 0;
    if (!strcmp(p, "-")) return stdout;
    struct stat st;
    FILE *f;
    if (!stat(p, &st) && S_ISFIFO(st.st_mode)) {
        int fd = open(p, O_RDWR);
        f = fd < 0 ? NULL : fdopen(fd, "wb");
        *named_fifo = 1;
    } else {
        f = fopen(p, "wb");
        if (f && !fstat(fileno(f), &st) && S_ISREG(st.st_mode)) rr_remove_on_error(p);
    }
    if (!f) die("cannot open output %s: %s", p, strerror(errno));
    return f;
}

int parse_names(const char *s) {
    if (!strcmp(s, "kneaddata")) return NAMES_KNEADDATA;
    if (!strcmp(s, "plain")) return NAMES_PLAIN;
    if (!strcmp(s, "core")) return NAMES_CORE;
    if (!strcmp(s, "raw")) return NAMES_RAW;
    die("--names must be kneaddata, plain, core or raw (got '%s')", s);
}

void writer_open(writer_t *W, const char *path0, const char *path1, const char *path2, int names, int active) {
    memset(W, 0, sizeof *W);
    W->names = names;
    W->active = active;
    if (!active) return;
    if (path1) {
        if (!path2) die("-1 and -2 must be given together");
        int n1, n2;
        W->split = 1;
        W->f1 = wopen(path1, &n1);
        W->f2 = wopen(path2, &n2);
        o_init(&W->o1, W->f1);
        o_init(&W->o2, W->f2);
        W->o1.named_fifo = n1; W->o1.path = path1;
        W->o2.named_fifo = n2; W->o2.path = path2;
    } else {
        int n0;
        W->f1 = wopen(path0 ? path0 : "-", &n0);
        o_init(&W->o1, W->f1);
        W->o1.named_fifo = n0; W->o1.path = path0;
    }
}

static inline void put_rec(out_t *o, const block_t *b, const rec_t *r, uint32_t off, uint32_t len, int mate, int names) {
    o_put(o, "@", 1);
    if (names == NAMES_RAW) {
        o_put(o, b->d + r->h, r->hl);
        o_put(o, "\n", 1);
        goto body;
    }
    size_t kl = name_core_len(b->d + r->h, r->tl);
    o_put(o, b->d + r->h, kl);
    if (names == NAMES_KNEADDATA) o_put(o, mate == 1 ? "#0/1\n" : "#0/2\n", 5);
    else if (names == NAMES_PLAIN) o_put(o, mate == 1 ? "/1\n" : "/2\n", 3);
    else if (names == NAMES_SCREEN) o_put(o, mate == 1 ? "#Q/1\n" : "#Q/2\n", 5);
    else o_put(o, "\n", 1);
body:
    o_put(o, b->d + r->s + off, len);
    o_put(o, "\n+\n", 3);
    o_put(o, b->d + r->q + off, len);
    o_put(o, "\n", 1);
}

void writer_pair(writer_t *W, const block_t *b1, const rec_t *r1, uint32_t o1, uint32_t l1,
                 const block_t *b2, const rec_t *r2, uint32_t o2, uint32_t l2) {
    if (!W->active) return;
    if (!b2) {   /* single-end record */
        if (W->split) die("internal: single-end record for split output");
        put_rec(&W->o1, b1, r1, o1, l1, 1, W->names);
        return;
    }
    if (W->split) {
        put_rec(&W->o1, b1, r1, o1, l1, 1, W->names);
        put_rec(&W->o2, b2, r2, o2, l2, 2, W->names);
        if (W->o1.n >= W->o1.unit || W->o2.n >= W->o2.unit) {
            o_flush(&W->o1);
            o_flush(&W->o2);
        }
    } else {
        put_rec(&W->o1, b1, r1, o1, l1, 1, W->names);
        put_rec(&W->o1, b2, r2, o2, l2, 2, W->names);
    }
}

/* A named pipe we opened O_RDWR: wait until the consumer has read everything we wrote (data
 * left in the pipe would be lost when our descriptor, also a read end, is closed), close, and
 * if nothing was written make sure a consumer that has not opened its end yet still sees EOF. */
static int fifo_unread(out_t *o) {
    int left;
    return ioctl(fileno(o->f), FIONREAD, &left) == 0 && left > 0;
}

/* One step of closing a named pipe; returns 1 when it is closed. o->wfd: -1 = data may still be unread,
 * otherwise the write end kept while waiting for a reader (only if nothing was written).
 * Nothing written: a consumer that opens the pipe only later must still see its end. So keep a write end
 * (opened while we still hold the read end: never blocks), give up the read end, and wait until a reader
 * has the pipe open; that reader sees the end when the write end is closed. */
static int fifo_close_step(out_t *o) {
    if (o->wfd < 0) {
        if (fifo_unread(o)) return 0;
        int wfd = -1;
        if (o->written == 0 && o->path) wfd = open(o->path, O_WRONLY | O_NONBLOCK);
        if (fclose(o->f)) die("write error on close: %s", strerror(errno));
        if (wfd < 0) return 1;
        o->wfd = wfd;
    }
    struct pollfd p = { .fd = o->wfd, .events = POLLOUT };
    if (poll(&p, 1, 0) >= 0 && (p.revents & POLLERR)) return 0;      /* POLLERR: no reader yet */
    close(o->wfd);
    return 1;
}

void writer_close(writer_t *W) {
    if (!W->active) return;
    o_flush(&W->o1);
    if (W->split) o_flush(&W->o2);
    /* Close each pipe as soon as it has been read, and wait for both at once: a consumer may need the end
     * of one before it reads (or even opens) the other, in either order. */
    int p1 = W->o1.named_fifo, p2 = W->split && W->o2.named_fifo;
    W->o1.wfd = W->o2.wfd = -1;
    /* One mate on stdout, the other in a named pipe: a consumer such as 'cat - PIPE' opens the pipe only after
     * stdout has ended, so stdout is closed before waiting for the pipe's reader. */
    if ((p1 || p2) && (W->f1 == stdout || (W->split && W->f2 == stdout))) {
        if (fflush(stdout) || fclose(stdout)) die("write error on stdout: %s", strerror(errno));
        if (W->f1 == stdout) W->f1 = NULL;
        else W->f2 = NULL;
    }
    while (p1 || p2) {
        if (p1 && fifo_close_step(&W->o1)) {
            W->f1 = NULL;
            p1 = 0;
        }
        if (p2 && fifo_close_step(&W->o2)) {
            W->f2 = NULL;
            p2 = 0;
        }
        if (p1 || p2) usleep(10000);
    }
    if (!W->f1) {
        /* closed above */
    } else if (W->f1 == stdout) {
        if (fflush(stdout)) die("write error on stdout: %s", strerror(errno));
    } else if (fclose(W->f1)) {
        die("write error on close: %s", strerror(errno));
    }
    if (W->split && W->f2) {
        if (W->f2 == stdout) {
            if (fflush(stdout)) die("write error on stdout");
        } else if (fclose(W->f2)) {
            die("write error on close: %s", strerror(errno));
        }
    }
    free(W->o1.b);
    free(W->o2.b);
}
