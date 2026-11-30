/* MD5 (RFC 1321), compact implementation for file provenance checks. */
#include "rr.h"

#include <string.h>

#define F(x, y, z) ((z) ^ ((x) & ((y) ^ (z))))
#define G(x, y, z) ((y) ^ ((z) & ((x) ^ (y))))
#define H(x, y, z) ((x) ^ (y) ^ (z))
#define I(x, y, z) ((y) ^ ((x) | ~(z)))
#define STEP(f, a, b, c, d, x, t, s) \
    (a) += f((b), (c), (d)) + (x) + (t); \
    (a) = (((a) << (s)) | (((a) & 0xffffffff) >> (32 - (s)))); \
    (a) += (b);

static const uint8_t *body(md5_t *m, const uint8_t *p, size_t n) {
    uint32_t a, b, c, d, sa, sb, sc, sd, X[16];
    a = m->a; b = m->b; c = m->c; d = m->d;
    do {
        for (int i = 0; i < 16; i++)
            X[i] = (uint32_t)p[4 * i] | (uint32_t)p[4 * i + 1] << 8 | (uint32_t)p[4 * i + 2] << 16 | (uint32_t)p[4 * i + 3] << 24;
        sa = a; sb = b; sc = c; sd = d;
        STEP(F, a, b, c, d, X[0], 0xd76aa478, 7)  STEP(F, d, a, b, c, X[1], 0xe8c7b756, 12)
        STEP(F, c, d, a, b, X[2], 0x242070db, 17) STEP(F, b, c, d, a, X[3], 0xc1bdceee, 22)
        STEP(F, a, b, c, d, X[4], 0xf57c0faf, 7)  STEP(F, d, a, b, c, X[5], 0x4787c62a, 12)
        STEP(F, c, d, a, b, X[6], 0xa8304613, 17) STEP(F, b, c, d, a, X[7], 0xfd469501, 22)
        STEP(F, a, b, c, d, X[8], 0x698098d8, 7)  STEP(F, d, a, b, c, X[9], 0x8b44f7af, 12)
        STEP(F, c, d, a, b, X[10], 0xffff5bb1, 17) STEP(F, b, c, d, a, X[11], 0x895cd7be, 22)
        STEP(F, a, b, c, d, X[12], 0x6b901122, 7) STEP(F, d, a, b, c, X[13], 0xfd987193, 12)
        STEP(F, c, d, a, b, X[14], 0xa679438e, 17) STEP(F, b, c, d, a, X[15], 0x49b40821, 22)
        STEP(G, a, b, c, d, X[1], 0xf61e2562, 5)  STEP(G, d, a, b, c, X[6], 0xc040b340, 9)
        STEP(G, c, d, a, b, X[11], 0x265e5a51, 14) STEP(G, b, c, d, a, X[0], 0xe9b6c7aa, 20)
        STEP(G, a, b, c, d, X[5], 0xd62f105d, 5)  STEP(G, d, a, b, c, X[10], 0x02441453, 9)
        STEP(G, c, d, a, b, X[15], 0xd8a1e681, 14) STEP(G, b, c, d, a, X[4], 0xe7d3fbc8, 20)
        STEP(G, a, b, c, d, X[9], 0x21e1cde6, 5)  STEP(G, d, a, b, c, X[14], 0xc33707d6, 9)
        STEP(G, c, d, a, b, X[3], 0xf4d50d87, 14) STEP(G, b, c, d, a, X[8], 0x455a14ed, 20)
        STEP(G, a, b, c, d, X[13], 0xa9e3e905, 5) STEP(G, d, a, b, c, X[2], 0xfcefa3f8, 9)
        STEP(G, c, d, a, b, X[7], 0x676f02d9, 14) STEP(G, b, c, d, a, X[12], 0x8d2a4c8a, 20)
        STEP(H, a, b, c, d, X[5], 0xfffa3942, 4)  STEP(H, d, a, b, c, X[8], 0x8771f681, 11)
        STEP(H, c, d, a, b, X[11], 0x6d9d6122, 16) STEP(H, b, c, d, a, X[14], 0xfde5380c, 23)
        STEP(H, a, b, c, d, X[1], 0xa4beea44, 4)  STEP(H, d, a, b, c, X[4], 0x4bdecfa9, 11)
        STEP(H, c, d, a, b, X[7], 0xf6bb4b60, 16) STEP(H, b, c, d, a, X[10], 0xbebfbc70, 23)
        STEP(H, a, b, c, d, X[13], 0x289b7ec6, 4) STEP(H, d, a, b, c, X[0], 0xeaa127fa, 11)
        STEP(H, c, d, a, b, X[3], 0xd4ef3085, 16) STEP(H, b, c, d, a, X[6], 0x04881d05, 23)
        STEP(H, a, b, c, d, X[9], 0xd9d4d039, 4)  STEP(H, d, a, b, c, X[12], 0xe6db99e5, 11)
        STEP(H, c, d, a, b, X[15], 0x1fa27cf8, 16) STEP(H, b, c, d, a, X[2], 0xc4ac5665, 23)
        STEP(I, a, b, c, d, X[0], 0xf4292244, 6)  STEP(I, d, a, b, c, X[7], 0x432aff97, 10)
        STEP(I, c, d, a, b, X[14], 0xab9423a7, 15) STEP(I, b, c, d, a, X[5], 0xfc93a039, 21)
        STEP(I, a, b, c, d, X[12], 0x655b59c3, 6) STEP(I, d, a, b, c, X[3], 0x8f0ccc92, 10)
        STEP(I, c, d, a, b, X[10], 0xffeff47d, 15) STEP(I, b, c, d, a, X[1], 0x85845dd1, 21)
        STEP(I, a, b, c, d, X[8], 0x6fa87e4f, 6)  STEP(I, d, a, b, c, X[15], 0xfe2ce6e0, 10)
        STEP(I, c, d, a, b, X[6], 0xa3014314, 15) STEP(I, b, c, d, a, X[13], 0x4e0811a1, 21)
        STEP(I, a, b, c, d, X[4], 0xf7537e82, 6)  STEP(I, d, a, b, c, X[11], 0xbd3af235, 10)
        STEP(I, c, d, a, b, X[2], 0x2ad7d2bb, 15) STEP(I, b, c, d, a, X[9], 0xeb86d391, 21)
        a += sa; b += sb; c += sc; d += sd;
        p += 64;
    } while (n -= 64);
    m->a = a; m->b = b; m->c = c; m->d = d;
    return p;
}

void md5_init(md5_t *m) {
    m->a = 0x67452301; m->b = 0xefcdab89; m->c = 0x98badcfe; m->d = 0x10325476;
    m->len = 0;
}

void md5_update(md5_t *m, const void *data, size_t n) {
    const uint8_t *p = data;
    size_t used = m->len & 63;
    m->len += n;
    if (used) {
        size_t avail = 64 - used;
        if (n < avail) { memcpy(m->buf + used, p, n); return; }
        memcpy(m->buf + used, p, avail);
        p += avail; n -= avail;
        body(m, m->buf, 64);
    }
    if (n >= 64) {
        p = body(m, p, n & ~(size_t)63);
        n &= 63;
    }
    memcpy(m->buf, p, n);
}

void md5_hex(md5_t *m, char out[33]) {
    size_t used = m->len & 63;
    uint64_t bits = m->len << 3;
    m->buf[used++] = 0x80;
    if (used > 56) {
        memset(m->buf + used, 0, 64 - used);
        body(m, m->buf, 64);
        used = 0;
    }
    memset(m->buf + used, 0, 56 - used);
    for (int i = 0; i < 8; i++) m->buf[56 + i] = (uint8_t)(bits >> (8 * i));
    body(m, m->buf, 64);
    uint32_t v[4] = { m->a, m->b, m->c, m->d };
    static const char hx[] = "0123456789abcdef";
    for (int i = 0; i < 16; i++) {
        uint8_t byte = (uint8_t)(v[i / 4] >> (8 * (i % 4)));
        out[2 * i] = hx[byte >> 4];
        out[2 * i + 1] = hx[byte & 15];
    }
    out[32] = 0;
}
