/* 128-bit name hashing (MurmurHash3 x64_128, public domain, A. Appleby) and a set of such keys.
 * 96 of the 128 bits are kept, which makes accidental collisions between read names negligible
 * (about n^2 / 2^97); a collision would be reported as a duplicate name. */
#include "rr.h"

#include <stdlib.h>
#include <string.h>

static inline uint64_t rotl64(uint64_t x, int r) { return (x << r) | (x >> (64 - r)); }
static inline uint64_t fmix64(uint64_t k) {
    k ^= k >> 33; k *= 0xff51afd7ed558ccdULL;
    k ^= k >> 33; k *= 0xc4ceb9fe1a85ec53ULL;
    k ^= k >> 33;
    return k;
}

key128_t hash128(const void *key, size_t len) {
    const uint8_t *data = key;
    const size_t nblocks = len / 16;
    uint64_t h1 = 0x9368e53c2f6af274ULL, h2 = 0x586dcd208f7cd3fdULL;   /* fixed seed */
    const uint64_t c1 = 0x87c37b91114253d5ULL, c2 = 0x4cf5ad432745937fULL;
    for (size_t i = 0; i < nblocks; i++) {
        uint64_t k1, k2;
        memcpy(&k1, data + 16 * i, 8);
        memcpy(&k2, data + 16 * i + 8, 8);
        k1 *= c1; k1 = rotl64(k1, 31); k1 *= c2; h1 ^= k1;
        h1 = rotl64(h1, 27); h1 += h2; h1 = h1 * 5 + 0x52dce729;
        k2 *= c2; k2 = rotl64(k2, 33); k2 *= c1; h2 ^= k2;
        h2 = rotl64(h2, 31); h2 += h1; h2 = h2 * 5 + 0x38495ab5;
    }
    const uint8_t *tail = data + nblocks * 16;
    uint64_t k1 = 0, k2 = 0;
    switch (len & 15) {
        case 15: k2 ^= (uint64_t)tail[14] << 48; /* fall through */
        case 14: k2 ^= (uint64_t)tail[13] << 40; /* fall through */
        case 13: k2 ^= (uint64_t)tail[12] << 32; /* fall through */
        case 12: k2 ^= (uint64_t)tail[11] << 24; /* fall through */
        case 11: k2 ^= (uint64_t)tail[10] << 16; /* fall through */
        case 10: k2 ^= (uint64_t)tail[9] << 8;   /* fall through */
        case 9:  k2 ^= (uint64_t)tail[8];
                 k2 *= c2; k2 = rotl64(k2, 33); k2 *= c1; h2 ^= k2; /* fall through */
        case 8:  k1 ^= (uint64_t)tail[7] << 56;  /* fall through */
        case 7:  k1 ^= (uint64_t)tail[6] << 48;  /* fall through */
        case 6:  k1 ^= (uint64_t)tail[5] << 40;  /* fall through */
        case 5:  k1 ^= (uint64_t)tail[4] << 32;  /* fall through */
        case 4:  k1 ^= (uint64_t)tail[3] << 24;  /* fall through */
        case 3:  k1 ^= (uint64_t)tail[2] << 16;  /* fall through */
        case 2:  k1 ^= (uint64_t)tail[1] << 8;   /* fall through */
        case 1:  k1 ^= (uint64_t)tail[0];
                 k1 *= c1; k1 = rotl64(k1, 31); k1 *= c2; h1 ^= k1;
    }
    h1 ^= len; h2 ^= len;
    h1 += h2; h2 += h1;
    h1 = fmix64(h1); h2 = fmix64(h2);
    h1 += h2; h2 += h1;
    return (key128_t){ h1, h2 };
}

/* ---------------- set of name keys ---------------- */
/* The keys lie in an array in the order they were added; "slot" is an open-addressing index into it
 * with 4 bytes per slot, at most 3/4 full. A slot is 0 (empty) or position + 1 in the low "pbits"
 * bits and, above them, further hash bits, so that a slot of another key is nearly always recognised
 * without looking at the array. Whether a key is present is decided by comparing all 96 bits.
 * Growing needs no second copy: the index is dropped and built again from the array, and the array
 * grows with realloc, which moves large blocks by remapping them. */
#define KS_MIN_BITS 10
#define KS_MAX_BITS 32

static inline uint32_t ks_tag(const keyset_t *t, uint64_t a) { return (uint32_t)((a >> 32) << t->pbits); }
static inline uint32_t ks_pmask(const keyset_t *t) { return (uint32_t)(((uint64_t)1 << t->pbits) - 1); }
static inline uint64_t ks_a(const key96_t *k) { return (uint64_t)k->w[1] << 32 | k->w[0]; }

static void ks_index(keyset_t *t, int pbits) {          /* (re)build the index with 2^pbits slots */
    free(t->slot);
    t->pbits = pbits;
    t->slot = xcalloc((size_t)1 << pbits, sizeof *t->slot);
    const uint64_t m = ((uint64_t)1 << pbits) - 1;
    for (uint64_t i = 0; i < t->n; i++) {
        if (i + 16 < t->n) __builtin_prefetch(&t->slot[ks_a(&t->k[i + 16]) & m], 1);
        const uint64_t a = ks_a(&t->k[i]);
        uint64_t j = a & m;
        while (t->slot[j]) j = (j + 1) & m;
        t->slot[j] = ks_tag(t, a) | (uint32_t)(i + 1);
    }
}

void ks_init(keyset_t *t) {
    memset(t, 0, sizeof *t);
    ks_index(t, KS_MIN_BITS);
}

void ks_copy(keyset_t *t, const keyset_t *from, uint64_t n) {
    if (n > from->n) die("internal: key set copy");
    memset(t, 0, sizeof *t);
    t->n = n;
    t->cap = n;
    t->k = xmalloc((size_t)n * sizeof *t->k);
    if (n) memcpy(t->k, from->k, (size_t)n * sizeof *t->k);
    ks_index(t, from->pbits);
}

/* position of the key, or -1 with *at = the empty slot where it belongs */
static inline int64_t ks_lookup(const keyset_t *t, key128_t k, uint64_t *at) {
    const uint64_t m = ((uint64_t)1 << t->pbits) - 1;
    const uint32_t tag = ks_tag(t, k.a), pm = ks_pmask(t);
    uint64_t j = k.a & m;
    for (uint32_t s; (s = t->slot[j]); j = (j + 1) & m)
        if (!((s ^ tag) & ~pm) && key_eq(&t->k[(s & pm) - 1], k)) return (int64_t)(s & pm) - 1;
    *at = j;
    return -1;
}

int ks_add(keyset_t *t, key128_t k) {
    if (t->n + 1 > ((uint64_t)3 << t->pbits) / 4) {
        if (t->pbits == KS_MAX_BITS) die("too many reads for one name table (%llu)", (unsigned long long)t->n);
        ks_index(t, t->pbits + 1);
    }
    uint64_t j = 0;
    if (ks_lookup(t, k, &j) >= 0) return 0;
    if (t->n == t->cap) {
        t->cap = t->cap < 4096 ? 4096 : t->cap + t->cap / 2;
        t->k = xrealloc(t->k, (size_t)t->cap * sizeof *t->k);
    }
    t->k[t->n] = (key96_t){ { (uint32_t)k.a, (uint32_t)(k.a >> 32), (uint32_t)k.b } };
    t->n++;
    t->slot[j] = ks_tag(t, k.a) | (uint32_t)t->n;
    return 1;
}

int64_t ks_find(const keyset_t *t, key128_t k) {
    uint64_t j = 0;
    return ks_lookup(t, k, &j);
}

void ks_free(keyset_t *t) {
    free(t->k);
    free(t->slot);
    memset(t, 0, sizeof *t);
}
