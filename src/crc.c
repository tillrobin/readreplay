/* CRC-32 (IEEE 802.3, the one zlib and gzip use) with hardware support where the CPU has it.
 *
 * zlib's own crc32() is the largest cost besides decompression when reads are rebuilt, so this
 * file provides the same function faster: carry-less multiplication (PCLMULQDQ) on x86-64, the
 * CRC32 instructions on ARMv8 when compiled for them, and slicing-by-8 tables everywhere else.
 * All variants return exactly the value zlib's crc32() returns. The accelerated variant is
 * compared with the table variant once at start; if they ever disagree (which would be a compiler
 * or CPU problem), the table variant is used, so a wrong checksum cannot come from here. */
#include "rr.h"

#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint32_t T[8][256];
static pthread_once_t once = PTHREAD_ONCE_INIT;
static int use_hw = 0;       /* set once in crc_init */

static inline uint32_t le32(const unsigned char *p) {
    return (uint32_t)p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}

/* c is the running register (already inverted), as in all helpers below */
static uint32_t crc_table(uint32_t c, const unsigned char *p, size_t n) {
    while (n >= 8) {
        const uint32_t a = le32(p) ^ c, b = le32(p + 4);
        c = T[7][a & 0xff] ^ T[6][(a >> 8) & 0xff] ^ T[5][(a >> 16) & 0xff] ^ T[4][a >> 24] ^
            T[3][b & 0xff] ^ T[2][(b >> 8) & 0xff] ^ T[1][(b >> 16) & 0xff] ^ T[0][b >> 24];
        p += 8;
        n -= 8;
    }
    while (n--) c = T[0][(c ^ *p++) & 0xff] ^ (c >> 8);
    return c;
}

#if defined(__x86_64__) && defined(__GNUC__) && !defined(RR_CRC_NO_HW)
#define RR_CRC_HW 1
#include <immintrin.h>
/* Folding with PCLMULQDQ after V. Gopal et al., "Fast CRC Computation for Generic Polynomials
 * Using PCLMULQDQ Instruction" (Intel, 2009); constants for the reflected IEEE polynomial.
 * n must be a multiple of 16 and at least 64. */
__attribute__((target("pclmul,sse4.1")))
static uint32_t crc_hw(uint32_t c, const unsigned char *p, size_t n) {
    const __m128i k1k2 = _mm_set_epi64x(0x01c6e41596, 0x0154442bd4);
    const __m128i k3k4 = _mm_set_epi64x(0x00ccaa009e, 0x01751997d0);
    const __m128i k5 = _mm_set_epi64x(0, 0x0163cd6124);
    const __m128i poly = _mm_set_epi64x(0x01f7011641, 0x01db710641);
    const __m128i lo32 = _mm_setr_epi32(~0, 0, ~0, 0);
    __m128i x1 = _mm_loadu_si128((const __m128i *)(p + 0)), x2 = _mm_loadu_si128((const __m128i *)(p + 16));
    __m128i x3 = _mm_loadu_si128((const __m128i *)(p + 32)), x4 = _mm_loadu_si128((const __m128i *)(p + 48));
    __m128i x0, x5, x6, x7, x8;
    x1 = _mm_xor_si128(x1, _mm_cvtsi32_si128((int)c));
    p += 64;
    n -= 64;
    while (n >= 64) {                                   /* four 128-bit lanes in parallel */
        x5 = _mm_clmulepi64_si128(x1, k1k2, 0x00);
        x6 = _mm_clmulepi64_si128(x2, k1k2, 0x00);
        x7 = _mm_clmulepi64_si128(x3, k1k2, 0x00);
        x8 = _mm_clmulepi64_si128(x4, k1k2, 0x00);
        x1 = _mm_clmulepi64_si128(x1, k1k2, 0x11);
        x2 = _mm_clmulepi64_si128(x2, k1k2, 0x11);
        x3 = _mm_clmulepi64_si128(x3, k1k2, 0x11);
        x4 = _mm_clmulepi64_si128(x4, k1k2, 0x11);
        x1 = _mm_xor_si128(_mm_xor_si128(x1, x5), _mm_loadu_si128((const __m128i *)(p + 0)));
        x2 = _mm_xor_si128(_mm_xor_si128(x2, x6), _mm_loadu_si128((const __m128i *)(p + 16)));
        x3 = _mm_xor_si128(_mm_xor_si128(x3, x7), _mm_loadu_si128((const __m128i *)(p + 32)));
        x4 = _mm_xor_si128(_mm_xor_si128(x4, x8), _mm_loadu_si128((const __m128i *)(p + 48)));
        p += 64;
        n -= 64;
    }
    x5 = _mm_clmulepi64_si128(x1, k3k4, 0x00);          /* fold the four lanes into one */
    x1 = _mm_clmulepi64_si128(x1, k3k4, 0x11);
    x1 = _mm_xor_si128(_mm_xor_si128(x1, x2), x5);
    x5 = _mm_clmulepi64_si128(x1, k3k4, 0x00);
    x1 = _mm_clmulepi64_si128(x1, k3k4, 0x11);
    x1 = _mm_xor_si128(_mm_xor_si128(x1, x3), x5);
    x5 = _mm_clmulepi64_si128(x1, k3k4, 0x00);
    x1 = _mm_clmulepi64_si128(x1, k3k4, 0x11);
    x1 = _mm_xor_si128(_mm_xor_si128(x1, x4), x5);
    while (n >= 16) {                                   /* remaining 16-byte blocks */
        x2 = _mm_loadu_si128((const __m128i *)p);
        x5 = _mm_clmulepi64_si128(x1, k3k4, 0x00);
        x1 = _mm_clmulepi64_si128(x1, k3k4, 0x11);
        x1 = _mm_xor_si128(_mm_xor_si128(x1, x2), x5);
        p += 16;
        n -= 16;
    }
    x2 = _mm_clmulepi64_si128(x1, k3k4, 0x10);          /* 128 -> 64 bits */
    x1 = _mm_xor_si128(_mm_srli_si128(x1, 8), x2);
    x2 = _mm_srli_si128(x1, 4);
    x1 = _mm_and_si128(x1, lo32);
    x1 = _mm_clmulepi64_si128(x1, k5, 0x00);
    x1 = _mm_xor_si128(x1, x2);
    x0 = poly;                                          /* Barrett reduction to 32 bits */
    x2 = _mm_and_si128(x1, lo32);
    x2 = _mm_clmulepi64_si128(x2, x0, 0x10);
    x2 = _mm_and_si128(x2, lo32);
    x2 = _mm_clmulepi64_si128(x2, x0, 0x00);
    x1 = _mm_xor_si128(x1, x2);
    return (uint32_t)_mm_extract_epi32(x1, 1);
}
#define RR_CRC_HW_NAME "pclmul"
#define RR_CRC_HW_MIN 64
#define RR_CRC_HW_STEP 16
static int hw_available(void) { return __builtin_cpu_supports("pclmul") && __builtin_cpu_supports("sse4.1"); }

#elif defined(__aarch64__) && defined(__ARM_FEATURE_CRC32) && defined(__BYTE_ORDER__) && \
    __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__ && !defined(RR_CRC_NO_HW)
#define RR_CRC_HW 1
#include <arm_acle.h>
/* compiled for a CPU with the CRC32 extension (e.g. -march=armv8-a+crc or armv8.1-a and later) */
static uint32_t crc_hw(uint32_t c, const unsigned char *p, size_t n) {
    for (; n >= 8; p += 8, n -= 8) {
        uint64_t v;
        memcpy(&v, p, 8);
        c = __crc32d(c, v);
    }
    return c;
}
#define RR_CRC_HW_NAME "armv8-crc"
#define RR_CRC_HW_MIN 8
#define RR_CRC_HW_STEP 8
static int hw_available(void) { return 1; }
#endif

static void crc_init(void) {
    use_hw = 0;
    for (uint32_t i = 0; i < 256; i++) {
        uint32_t c = i;
        for (int k = 0; k < 8; k++) c = (c >> 1) ^ (0xEDB88320u & (0u - (c & 1)));
        T[0][i] = c;
    }
    for (uint32_t i = 0; i < 256; i++)
        for (int k = 1; k < 8; k++) T[k][i] = T[0][T[k - 1][i] & 0xff] ^ (T[k - 1][i] >> 8);
    if (~crc_table(~0u, (const unsigned char *)"123456789", 9) != 0xCBF43926u) die("internal: CRC-32 self-test failed");
#ifdef RR_CRC_HW
    if (hw_available()) {
        unsigned char buf[512];
        uint32_t s = 0x2545F491u;
        for (size_t i = 0; i < sizeof buf; i++) {
            s ^= s << 13; s ^= s >> 17; s ^= s << 5;
            buf[i] = (unsigned char)(s >> 11);
        }
        int ok = 1;
        for (size_t off = 0; off < 5 && ok; off++)
            for (size_t n = RR_CRC_HW_MIN; off + n <= sizeof buf && ok; n += RR_CRC_HW_STEP)
                if (crc_hw(0x12345678u + (uint32_t)n, buf + off, n) != crc_table(0x12345678u + (uint32_t)n, buf + off, n)) ok = 0;
        use_hw = ok;
    }
#endif
}

uint32_t rr_crc32(uint32_t crc, const void *data, size_t n) {
    pthread_once(&once, crc_init);
    const unsigned char *p = data;
    uint32_t c = ~crc;
#ifdef RR_CRC_HW
    if (use_hw && n >= RR_CRC_HW_MIN) {
        const size_t k = n - n % RR_CRC_HW_STEP;
        c = crc_hw(c, p, k);
        p += k;
        n -= k;
    }
#endif
    return ~crc_table(c, p, n);
}

/* "pclmul", "armv8-crc" or "table": which variant this run uses (shown by 'readreplay selftest') */
const char *rr_crc32_impl(void) {
    pthread_once(&once, crc_init);
#ifdef RR_CRC_HW
    if (use_hw) return RR_CRC_HW_NAME;
#endif
    return "table";
}

/* for the test suite: the table variant alone */
uint32_t rr_crc32_table(uint32_t crc, const void *data, size_t n) {
    pthread_once(&once, crc_init);
    return ~crc_table(~crc, data, n);
}

#include <zlib.h>
/* selftest: compare rr_crc32 (both variants) with zlib's crc32 on many buffers; exit 0 if all agree */
int cmd_selftest(int argc, char **argv) {
    const char *usage = "usage: readreplay selftest\n  compares the built-in CRC-32 with zlib's on 20,000 buffers; exit code 0 if all agree";
    if (argc > 1) {
        if (argc == 2 && (!strcmp(argv[1], "-h") || !strcmp(argv[1], "--help"))) { puts(usage); return 0; }
        die("%s", usage);
    }
    enum { N = 1 << 16 };
    unsigned char *buf = xmalloc(N);
    uint64_t s = 0x9E3779B97F4A7C15ull;
    for (size_t i = 0; i < N; i++) {
        s ^= s << 13; s ^= s >> 7; s ^= s << 17;
        buf[i] = (unsigned char)(s >> 24);
    }
    unsigned long n_checked = 0;
    for (int round = 0; round < 20000; round++) {
        s ^= s << 13; s ^= s >> 7; s ^= s << 17;
        size_t len = round < 600 ? (size_t)round : (size_t)(s % 5000), off = (size_t)((s >> 20) % (N - 5000));
        uint32_t start = round % 3 ? (uint32_t)(s >> 32) : 0;
        if (round == 19999) { off = 0; len = N; }
        uint32_t want = (uint32_t)crc32(start, buf + off, (uInt)len);
        if (rr_crc32(start, buf + off, len) != want || rr_crc32_table(start, buf + off, len) != want) {
            fprintf(stderr, "selftest: CRC-32 mismatch (length %zu, variant %s)\n", len, rr_crc32_impl());
            return 1;
        }
        /* split in two calls: the running value must carry over */
        size_t cut = len ? (size_t)((s >> 40) % (len + 1)) : 0;
        if (rr_crc32(rr_crc32(start, buf + off, cut), buf + off + cut, len - cut) != want) {
            fprintf(stderr, "selftest: CRC-32 mismatch when split (length %zu)\n", len);
            return 1;
        }
        n_checked++;
    }
    free(buf);
    printf("selftest ok: crc32 variant %s, %lu buffers equal to zlib %s; reads decompressed by %s\n", rr_crc32_impl(),
           n_checked, zlibVersion(), rr_inflate_impl());
    return 0;
}
