#include "rr.h"

#include <errno.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

const char *rr_cmd = "readreplay";

/* Regular output files created by this run; removed when the run fails, so that a failed
 * apply or emit never leaves complete-looking but wrong or partial reads behind. */
#define RR_MAX_OUT 8
static char *rr_out[RR_MAX_OUT];
static int rr_nout;

static int rr_mute_stderr;

void rr_remove_on_error(const char *path) {
    if (rr_nout < RR_MAX_OUT) rr_out[rr_nout++] = strdup(path);
}

void die(const char *fmt, ...) {
    /* several threads can fail at once: only the first reports, cleans up and ends the program */
    static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
    pthread_mutex_lock(&mu);
    va_list a;
    va_start(a, fmt);
    FILE *err = stderr;
    if (rr_mute_stderr) err = fopen("/dev/tty", "w");       /* stderr is an input file: never write to it */
    if (err) {
        fprintf(err, "readreplay %s: error: ", rr_cmd);
        vfprintf(err, fmt, a);
        fputc('\n', err);
    }
    va_end(a);
    int emptied = 0;
    for (int i = 0; i < rr_nout; i++) {
        /* a link (also /dev/stdout) is kept and the file behind it emptied: removing the link would leave
         * the incomplete reads in that file */
        struct stat l;
        if (!rr_out[i] || lstat(rr_out[i], &l)) continue;
        if (S_ISLNK(l.st_mode)) {
            struct stat t;
            if (!stat(rr_out[i], &t) && S_ISREG(t.st_mode) && !truncate(rr_out[i], 0)) {
                if (err) fprintf(err, "readreplay %s: emptied incomplete output %s\n", rr_cmd, rr_out[i]);
                emptied = 1;
            }
        } else if (S_ISREG(l.st_mode) && !unlink(rr_out[i])) {
            if (err) fprintf(err, "readreplay %s: removed incomplete output %s\n", rr_cmd, rr_out[i]);
        }
    }
    if (emptied) {            /* exit() would flush buffered reads into the emptied file */
        if (err) fflush(err);
        _exit(1);
    }
    exit(1);
}

mode_t rr_umask(void) {
    const mode_t m = umask(0);
    umask(m);
    return m;
}

void note(const char *fmt, ...) {
    va_list a;
    va_start(a, fmt);
    fprintf(stderr, "readreplay %s: ", rr_cmd);
    vfprintf(stderr, fmt, a);
    fputc('\n', stderr);
    va_end(a);
}

void *xmalloc(size_t n) {
    void *p = malloc(n ? n : 1);
    if (!p) die("out of memory (%zu bytes)", n);
    return p;
}
void *xcalloc(size_t n, size_t s) {
    void *p = calloc(n ? n : 1, s ? s : 1);
    if (!p) die("out of memory (%zu x %zu bytes)", n, s);
    return p;
}
void *xrealloc(void *p, size_t n) {
    p = realloc(p, n ? n : 1);
    if (!p) die("out of memory (%zu bytes)", n);
    return p;
}
char *xstrdup(const char *s) {
    char *p = strdup(s);
    if (!p) die("out of memory");
    return p;
}

char *read_text_file(const char *path, size_t max_bytes) {
    FILE *f = fopen(path, "rb");
    if (!f) die("cannot open %s: %s", path, strerror(errno));
    char *t = xmalloc(max_bytes + 1);
    size_t n = fread(t, 1, max_bytes + 1, f);
    if (ferror(f)) die("cannot read %s", path);
    fclose(f);
    if (n > max_bytes) die("%s is larger than %zu bytes", path, max_bytes);
    t[n] = 0;
    if (strlen(t) != n) die("%s contains NUL bytes", path);
    return t;
}

void iso_time_now(char out[32]) {
    time_t t = time(NULL);
    struct tm tm;
    gmtime_r(&t, &tm);
    strftime(out, 32, "%Y-%m-%dT%H:%M:%SZ", &tm);
}

const char *base_name(const char *path) {
    const char *s = strrchr(path, '/');
    return s ? s + 1 : path;
}

/* length of the valid UTF-8 sequence at p (1 to 4), 0 if it is not one (RFC 3629: no overlong forms, no surrogates) */
int utf8_len(const unsigned char *p) {
    if (p[0] < 0x80) return 1;
    if (p[0] >= 0xc2 && p[0] <= 0xdf) return (p[1] & 0xc0) == 0x80 ? 2 : 0;
    if (p[0] >= 0xe0 && p[0] <= 0xef) {
        if ((p[1] & 0xc0) != 0x80 || (p[2] & 0xc0) != 0x80) return 0;
        if ((p[0] == 0xe0 && p[1] < 0xa0) || (p[0] == 0xed && p[1] > 0x9f)) return 0;
        return 3;
    }
    if (p[0] >= 0xf0 && p[0] <= 0xf4) {
        if ((p[1] & 0xc0) != 0x80 || (p[2] & 0xc0) != 0x80 || (p[3] & 0xc0) != 0x80) return 0;
        if ((p[0] == 0xf0 && p[1] < 0x90) || (p[0] == 0xf4 && p[1] > 0x8f)) return 0;
        return 4;
    }
    return 0;
}

/* a JSON string literal; bytes that are not UTF-8 (file names can hold any byte) become U+FFFD */
void json_str(FILE *f, const char *s) {
    fputc('"', f);
    for (const unsigned char *p = (const unsigned char *)s; *p; p++) {
        if (*p >= 0x80) {
            const int n = utf8_len(p);
            if (!n) {
                fputs("\\ufffd", f);
                continue;
            }
            fwrite(p, 1, (size_t)n, f);
            p += n - 1;
            continue;
        }
        switch (*p) {
            case '"': fputs("\\\"", f); break;
            case '\\': fputs("\\\\", f); break;
            case '\n': fputs("\\n", f); break;
            case '\r': fputs("\\r", f); break;
            case '\t': fputs("\\t", f); break;
            default:
                if (*p < 0x20) fprintf(f, "\\u%04x", *p);
                else fputc(*p, f);
        }
    }
    fputc('"', f);
}

void buf_put(buf_t *b, const void *p, size_t n) {
    if (b->n + n > b->cap) {
        size_t c = b->cap ? b->cap : 4096;
        while (c < b->n + n) c *= 2;
        b->d = xrealloc(b->d, c);
        b->cap = c;
    }
    memcpy(b->d + b->n, p, n);
    b->n += n;
}
void buf_byte(buf_t *b, uint8_t c) {
    if (b->n == b->cap) {
        b->cap = b->cap ? 2 * b->cap : 4096;
        b->d = xrealloc(b->d, b->cap);
    }
    b->d[b->n++] = c;
}
void buf_free(buf_t *b) {
    free(b->d);
    memset(b, 0, sizeof *b);
}

/* 1 if path is directly in the folder dir (path itself need not exist) */
static int in_folder(const char *path, const char *dir) {
    struct stat a, b;
    char *d = xstrdup(path), *s = strrchr(d, '/');
    if (s) s[s == d] = 0;                                    /* "/x" is in "/" */
    const int r = !stat(s ? d : ".", &a) && !stat(dir, &b) && S_ISDIR(b.st_mode) && a.st_dev == b.st_dev && a.st_ino == b.st_ino;
    free(d);
    return r;
}

/* An output that is one of the inputs (files or folders, also through a link) would be emptied when opened and deleted
 * when the run then fails; a new FASTQ file in an input folder would itself be read as input. */
void refuse_input_as_output(const char *out, const char *spec) {
    struct stat so, si;
    if (!out || !spec) return;
    if (!strcmp(out, "-")) {                       /* standard output, which may be redirected into a file */
        if (fstat(STDOUT_FILENO, &so)) return;
    } else if (stat(out, &so)) {
        if (!is_fastq_name(base_name(out))) return;
        char *s = xstrdup(spec), *save = NULL;
        for (char *f = strtok_r(s, ";", &save); f; f = strtok_r(NULL, ";", &save))
            if (in_folder(out, f)) die("output %s would be in the input folder %s and be read as input; write it elsewhere", out, f);
        free(s);
        return;
    }
    if (!S_ISREG(so.st_mode)) return;
    char *list = spec_expand(spec, NULL, 0), *save = NULL;
    for (char *f = strtok_r(list, ";", &save); f; f = strtok_r(NULL, ";", &save))
        if (strcmp(f, "-") && !stat(f, &si) && si.st_dev == so.st_dev && si.st_ino == so.st_ino)
            die("%s is one of the input files", strcmp(out, "-") ? out : "standard output");
    free(list);
}

/* The same for a single input file whose name is taken as it is (a mask, a --meta file): no ';' list. */
void refuse_file_as_output(const char *out, const char *file) {
    struct stat so, si;
    if (!out || !file || !strcmp(file, "-")) return;
    if (strcmp(out, "-") ? stat(out, &so) : fstat(STDOUT_FILENO, &so)) return;
    if (!S_ISREG(so.st_mode)) return;
    if (!stat(file, &si) && si.st_dev == so.st_dev && si.st_ino == so.st_ino)
        die("%s is one of the input files", strcmp(out, "-") ? out : "standard output");
}

/* Standard output and standard error can be redirected into an input file without emptying it (>>raw, 1<>raw,
 * 2>>raw): whatever is written there would change that input. Checked for every input, whether or not this run
 * writes to standard output. If it is standard error, the message must not go there either. */
static void guard_stat(const struct stat *si, const char *what) {
    struct stat st;
    if (!S_ISREG(si->st_mode)) return;
    if (!fstat(STDERR_FILENO, &st) && S_ISREG(st.st_mode) && st.st_dev == si->st_dev && st.st_ino == si->st_ino) {
        rr_mute_stderr = 1;
        die("the messages (standard error) are redirected into the input %s", what);
    }
    if (!fstat(STDOUT_FILENO, &st) && S_ISREG(st.st_mode) && st.st_dev == si->st_dev && st.st_ino == si->st_ino)
        die("standard output is redirected into the input %s", what);
}
void guard_input_file(const char *file) {
    struct stat si;
    if (file && strcmp(file, "-") && !stat(file, &si)) guard_stat(&si, file);
}
void guard_stdin(void) {
    struct stat si;
    if (!fstat(STDIN_FILENO, &si)) guard_stat(&si, "read from standard input");
}
void guard_input_spec(const char *spec) {
    if (!spec) return;
    char *list = spec_expand(spec, NULL, 0), *save = NULL;
    for (char *f = strtok_r(list, ";", &save); f; f = strtok_r(NULL, ";", &save)) {
        if (!strcmp(f, "-")) guard_stdin();
        else guard_input_file(f);
    }
    free(list);
}

/* An output path that would not be the file it seems to be: a link to a file that does not exist yet (another
 * output may be that file), a folder, or '-' where it does not stand for stdout. NULL = not given. */
/* a file that is read from standard input (< aln.sam) must not be an output either */
void refuse_stdin_as_output(const char *out) {
    struct stat so, si;
    if (!out || !strcmp(out, "-") || fstat(STDIN_FILENO, &si) || !S_ISREG(si.st_mode)) return;
    if (!stat(out, &so) && si.st_dev == so.st_dev && si.st_ino == so.st_ino) die("output %s is the file read from standard input", out);
}
void check_output(const char *out, int dash_is_stdout) {
    struct stat l, s;
    if (!out) return;
    if (!strcmp(out, "-")) {
        if (dash_is_stdout) return;
        die("'-' is not a file name here; give a file");
    }
    const int there = !stat(out, &s);
    if (!there && !lstat(out, &l) && S_ISLNK(l.st_mode)) die("output %s is a link to a file that does not exist; give the file itself", out);
    if (there && S_ISDIR(s.st_mode)) die("output %s is a folder; give a file", out);
    /* a file with a second name (hard link): a failed run could not take the reads back out of the other name */
    if (there && S_ISREG(s.st_mode) && s.st_nlink > 1)
        die("output %s has %lu names (hard links); give a file of its own", out, (unsigned long)s.st_nlink);
}

/* 1 if s is exactly one JSON object (RFC 8259) in valid UTF-8 */
static const char *js_ws(const char *p) { while (*p == ' ' || *p == '\n' || *p == '\t' || *p == '\r') p++; return p; }
static const char *js_value(const char *p, int depth);
static const char *js_string(const char *p) {
    if (*p != '"') return NULL;
    for (p++; *p != '"'; p++) {
        if ((unsigned char)*p < 0x20) return NULL;
        if ((unsigned char)*p >= 0x80) {
            const int n = utf8_len((const unsigned char *)p);
            if (!n) return NULL;
            p += n - 1;
            continue;
        }
        if (*p == '\\') {
            p++;
            if (*p == 'u') {
                for (int i = 1; i <= 4; i++)
                    if (!((p[i] >= '0' && p[i] <= '9') || ((p[i] | 32) >= 'a' && (p[i] | 32) <= 'f'))) return NULL;
                p += 4;
            } else if (!*p || !strchr("\"\\/bfnrt", *p)) return NULL;
        }
    }
    return p + 1;
}
static const char *js_number(const char *p) {
    if (*p == '-') p++;
    if (*p == '0') p++;
    else if (*p >= '1' && *p <= '9') while (*p >= '0' && *p <= '9') p++;
    else return NULL;
    if (*p == '.') { p++; if (*p < '0' || *p > '9') return NULL; while (*p >= '0' && *p <= '9') p++; }
    if (*p == 'e' || *p == 'E') {
        p++;
        if (*p == '+' || *p == '-') p++;
        if (*p < '0' || *p > '9') return NULL;
        while (*p >= '0' && *p <= '9') p++;
    }
    return p;
}
static const char *js_value(const char *p, int depth) {
    if (depth > 64) return NULL;
    p = js_ws(p);
    if (*p == '{' || *p == '[') {
        const char open = *p, close = open == '{' ? '}' : ']';
        p = js_ws(p + 1);
        if (*p == close) return p + 1;
        for (;;) {
            if (open == '{') {
                if (!(p = js_string(js_ws(p)))) return NULL;
                p = js_ws(p);
                if (*p++ != ':') return NULL;
            }
            if (!(p = js_value(p, depth + 1))) return NULL;
            p = js_ws(p);
            if (*p == close) return p + 1;
            if (*p++ != ',') return NULL;
        }
    }
    if (*p == '"') return js_string(p);
    if (!strncmp(p, "true", 4)) return p + 4;
    if (!strncmp(p, "false", 5)) return p + 5;
    if (!strncmp(p, "null", 4)) return p + 4;
    return js_number(p);
}
int json_object_valid(const char *s) {
    const char *p = js_ws(s);
    if (*p != '{' || !(p = js_value(p, 0))) return 0;
    return !*js_ws(p);
}

/* Two outputs in one file would destroy each other. Outputs that exist and are no regular files (/dev/null,
 * pipes) and stdout are not checked; NULL = not given. */
void refuse_same_output(const char *const *out, int n) {
    for (int i = 0; i < n; i++) {
        struct stat o, e;                          /* an output in the file that takes the messages (2>FILE) */
        if (out[i] && !(strcmp(out[i], "-") ? stat(out[i], &o) : fstat(STDOUT_FILENO, &o)) && S_ISREG(o.st_mode) &&
            !fstat(STDERR_FILENO, &e) && S_ISREG(e.st_mode) && o.st_dev == e.st_dev && o.st_ino == e.st_ino)
            die("%s is the file that the messages (standard error) go to", strcmp(out[i], "-") ? out[i] : "standard output");
    }
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < i; j++) {
            struct stat a, b;
            if (!out[i] || !out[j]) continue;
            /* "-" is standard output, which can be a file or pipe that is also given by name (> out.fq,
             * /dev/fd/1). Only character devices (/dev/null, a terminal) may take two outputs. */
            const int ea = strcmp(out[i], "-") ? !stat(out[i], &a) : !fstat(STDOUT_FILENO, &a);
            const int eb = strcmp(out[j], "-") ? !stat(out[j], &b) : !fstat(STDOUT_FILENO, &b);
            int same = 0;
            if (ea && eb) {
                same = !S_ISCHR(a.st_mode) && a.st_dev == b.st_dev && a.st_ino == b.st_ino;
            } else if (!ea && !eb && strcmp(out[i], "-") && !strcmp(base_name(out[i]), base_name(out[j]))) {
                char *d = xstrdup(out[j]), *s = strrchr(d, '/');
                if (s) s[s == d] = 0;
                same = in_folder(out[i], s ? d : ".");
                free(d);
            }
            if (same) die("two outputs are the same file: %s", out[i]);
        }
    }
}

/* The mask is written next to its final name and renamed: that would replace a device or a pipe by a file
 * (as root even /dev/null), and fail for a folder only after the whole run. */
void check_mask_output(const char *path) {
    struct stat st;
    if (!stat(path, &st) && !S_ISREG(st.st_mode)) die("cannot write the mask to %s: not a regular file", path);
}
