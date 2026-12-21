/* 128-bit name hashing (MurmurHash3 x64_128, public domain, A. Appleby) and an
 * open-addressing table keyed by it. 128-bit keys make accidental collisions between
 * read names negligible (about n^2 / 2^129). */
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
    key128_t k = { h1, h2 };
    if (!k.a && !k.b) k.b = 1;                /* (0,0) marks an empty slot */
    return k;
}

void ht_init(htab_t *t, uint64_t expect) {
    uint64_t c = 1024;
    while (c < expect + expect / 2) c <<= 1;
    t->cap = c;
    t->n = 0;
    t->e = xcalloc(c, sizeof(hent_t));
}

static void ht_grow(htab_t *t) {
    htab_t nt;
    nt.cap = t->cap * 2;
    nt.n = 0;
    nt.e = xcalloc(nt.cap, sizeof(hent_t));
    for (uint64_t i = 0; i < t->cap; i++) {
        hent_t *e = &t->e[i];
        if (!e->ka && !e->kb) continue;
        uint64_t j = e->ka & (nt.cap - 1);
        while (nt.e[j].ka || nt.e[j].kb) j = (j + 1) & (nt.cap - 1);
        nt.e[j] = *e;
        nt.n++;
    }
    free(t->e);
    *t = nt;
}

int ht_insert(htab_t *t, key128_t k, uint32_t len, uint32_t crc, uint32_t anchor) {
    if ((t->n + 1) * 10 > t->cap * 7) ht_grow(t);
    const uint32_t kb = (uint32_t)k.b;
    if (!k.a && !kb) k.a = 1;                          /* the all-zero key marks empty slots */
    uint64_t j = k.a & (t->cap - 1);
    while (t->e[j].ka || t->e[j].kb) {
        if (t->e[j].ka == k.a && t->e[j].kb == kb) return 0;
        j = (j + 1) & (t->cap - 1);
    }
    t->e[j].ka = k.a;
    t->e[j].kb = kb;
    t->e[j].len = len;
    t->e[j].crc = crc;
    t->e[j].anchor = anchor;
    t->n++;
    return 1;
}

hent_t *ht_find(htab_t *t, key128_t k) {
    const uint32_t kb = (uint32_t)k.b;
    if (!k.a && !kb) k.a = 1;
    uint64_t j = k.a & (t->cap - 1);
    while (t->e[j].ka || t->e[j].kb) {
        if (t->e[j].ka == k.a && t->e[j].kb == kb) return &t->e[j];
        j = (j + 1) & (t->cap - 1);
    }
    return NULL;
}

void ht_free(htab_t *t) {
    free(t->e);
    memset(t, 0, sizeof *t);
}
