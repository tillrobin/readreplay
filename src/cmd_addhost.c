/* add-host: complete an extended mask with the host status of the pairs that the trimmer removed.
 *
 * Pairs that do not survive trimming are never aligned in a KneadData-style run, so a mask made
 * with from-sam --extended does not know whether they are host. readreplay-clean --extended
 * writes them at full length (apply --reads qc-failed), aligns them with the same bowtie2
 * options and passes the SAM here. A pair is host when either mate aligned (the same "strict"
 * rule as for the trimmed pairs). With that, the "dehosted" read set (every raw pair not classed
 * as host, untrimmed) can be rebuilt and checked. The other sections are copied unchanged. */
#include "rr.h"

#include <errno.h>
#include <getopt.h>
#include <stdlib.h>
#include <string.h>

int cmd_add_host(int argc, char **argv) {
    static struct option lo[] = {
        { "output", required_argument, 0, 'o' }, { "no-size-check", no_argument, 0, 'S' },
        { "stats", required_argument, 0, 's' },  { "quiet", no_argument, 0, 'q' },
        { "help", no_argument, 0, 'h' },         { 0, 0, 0, 0 } };
    const char *usage =
        "usage: readreplay add-host -o OUT [--no-size-check] [--stats FILE] [-q] MASK R1 R2 [SAM]\n"
        "  MASK: made with from-sam --extended. SAM (default stdin): single-end alignment, with --reorder, of\n"
        "  the interleaved output of 'readreplay apply --reads qc-failed MASK R1 R2'. OUT may equal MASK\n"
        "  (it is replaced atomically).";
    const char *out = NULL, *stats = NULL;
    int sizechk = 1, quiet = 0, c;
    while ((c = getopt_long(argc, argv, "o:qh", lo, NULL)) != -1) {
        switch (c) {
            case 'o': out = optarg; break;
            case 'S': sizechk = 0; break;
            case 's': stats = optarg; break;
            case 'q': quiet = 1; break;
            case 'h': puts(usage); return 0;
            default: die("%s", usage);
        }
    }
    int nargs = argc - optind;
    if ((nargs != 3 && nargs != 4) || !out) die("%s", usage);
    const char *mpath = argv[optind], *spec1 = argv[optind + 1], *spec2 = argv[optind + 2];
    const char *samp = nargs == 4 ? argv[optind + 3] : "-";
    if (!strcmp(spec1, spec2)) die("R1 and R2 are the same file");

    mask_t M;
    mask_read(mpath, &M);
    if (!M.qc || !M.sum_trimmed.present)
        die("%s was made without --extended: it does not record which pairs the trimmer removed", mpath);
    if (M.host) die("%s already has a host section", mpath);
    if (sizechk) size_check(&M, spec1, spec2);
    uint64_t n_fail = M.n_raw - M.n_qc;

    FILE *sf_in = NULL;
    if (n_fail) {
        sf_in = strcmp(samp, "-") ? fopen(samp, "r") : stdin;
        if (!sf_in) die("cannot open %s: %s", samp, strerror(errno));
        setvbuf(sf_in, NULL, _IOFBF, 4u << 20);
    }

    size_t nb = (size_t)((M.n_raw + 7) / 8);
    uint8_t *host = xcalloc(nb ? nb : 1, 1);
    rrsum_t clean = { 0 }, trimmed = { 0 }, dehosted = { 1, 0, { 0, 0 }, { 0, 0 }, { 0, 0 } };
    char *line[2] = { NULL, NULL };
    size_t cap[2] = { 0, 0 };
    samrec_t s[2];
    uint64_t lineno = 0, k = 0, x = 0, fail_host = 0, sam_pairs = 0;

    pairs_t P;
    pairs_open(&P, spec1, spec2, 0);
    const block_t *bb[2];
    const rec_t *rr[2];
    while (pairs_next(&P, &bb[0], &rr[0], &bb[1], &rr[1])) {
        uint64_t i = P.n - 1;
        if (i >= M.n_raw) die("raw input has more pairs than the mask records (%llu); wrong files?", (unsigned long long)M.n_raw);
        int kept = bit_get(M.keep, i), qc = bit_get(M.qc, i), is_host;
        if (qc) {
            /* survived trimming: host status is already known; recompute the trimmed checksums as a
             * check that these are the raw files the mask was made from */
            is_host = !kept;
            for (int m = 0; m < 2; m++) {
                uint64_t a, z;
                if (kept) {
                    a = M.t5[m] ? M.t5[m][k] : 0;
                    z = M.t3[m] ? M.t3[m][k] : 0;
                } else {
                    a = M.xt5[m] ? M.xt5[m][x] : 0;
                    z = M.xt3[m] ? M.xt3[m][x] : 0;
                }
                if (a + z > rr[m]->sl)
                    die("trim lengths exceed the R%d read length at pair %llu; raw files do not match the mask",
                        m + 1, (unsigned long long)i + 1);
                uint32_t o = (uint32_t)a, l = rr[m]->sl - (uint32_t)(a + z);
                const char *S = bb[m]->d + rr[m]->s + o, *Q = bb[m]->d + rr[m]->q + o;
                rrsum_add(&trimmed, m, S, Q, l);
                if (kept) rrsum_add(&clean, m, S, Q, l);
            }
            trimmed.pairs++;
            if (kept) {
                clean.pairs++;
                k++;
            } else {
                x++;
            }
        } else {
            /* removed by the trimmer: the next SAM pair must be this raw pair at full length */
            if (!sam_next_pair(sf_in, line, cap, s, &lineno))
                die("SAM ends early: %llu pairs expected, found %llu (was it made from 'apply --reads qc-failed' of this mask?)",
                    (unsigned long long)n_fail, (unsigned long long)sam_pairs);
            sam_pairs++;
            size_t kl = name_core_len(bb[0]->d + rr[0]->h, rr[0]->tl);
            if (kl != s[0].core || memcmp(bb[0]->d + rr[0]->h, s[0].name, kl))
                die("SAM pair %s does not match raw pair %llu; the SAM must list the qc-failed pairs of this mask in order",
                    s[0].name, (unsigned long long)i + 1);
            for (int m = 0; m < 2; m++)
                if (s[m].len != rr[m]->sl || memcmp(s[m].seq, bb[m]->d + rr[m]->s, s[m].len) ||
                    memcmp(s[m].qual, bb[m]->d + rr[m]->q, s[m].len))
                    die("R%d read %s in the SAM is not the full-length raw read (trimmed, or wrong raw files?)", m + 1, s[m].name);
            is_host = !((s[0].flag & 4) && (s[1].flag & 4));
            if (is_host) fail_host++;
        }
        if (is_host) {
            host[i >> 3] |= (uint8_t)(1u << (i & 7));
        } else {
            for (int m = 0; m < 2; m++) rrsum_add(&dehosted, m, bb[m]->d + rr[m]->s, bb[m]->d + rr[m]->q, rr[m]->sl);
            dehosted.pairs++;
        }
    }
    pairs_close(&P);
    if (P.n != M.n_raw)
        die("raw input has %llu pairs, the mask records %llu; wrong or truncated files?", (unsigned long long)P.n,
            (unsigned long long)M.n_raw);
    if (sf_in) {
        if (sam_next(sf_in, &line[0], &cap[0], &s[0], &lineno))
            die("SAM has more records than the %llu qc-failed pairs of the mask (%s)", (unsigned long long)n_fail, s[0].name);
        if (sf_in != stdin) fclose(sf_in);
    }
    free(line[0]);
    free(line[1]);
    if (k != M.n_kept || x != M.n_xtra || sam_pairs != n_fail) die("internal: pair counts");
    if (clean.bases[0] != M.bases[0] || clean.bases[1] != M.bases[1] || clean.dseq[0] != M.dseq[0] ||
        clean.dseq[1] != M.dseq[1] || clean.dqual[0] != M.dqual[0] || clean.dqual[1] != M.dqual[1])
        die("checksum of the clean set does not match the mask: the raw files differ from those the mask was made from");
    const rrsum_t *T = &M.sum_trimmed;
    if (trimmed.pairs != T->pairs || trimmed.bases[0] != T->bases[0] || trimmed.bases[1] != T->bases[1] ||
        trimmed.dseq[0] != T->dseq[0] || trimmed.dseq[1] != T->dseq[1] || trimmed.dqual[0] != T->dqual[0] ||
        trimmed.dqual[1] != T->dqual[1])
        die("checksum of the trimmed set does not match the mask: the raw files differ from those the mask was made from");
    uint64_t n_host = M.n_xtra + fail_host;
    if (dehosted.pairs != M.n_raw - n_host) die("internal: dehosted count");

    uint8_t sb[RRSUM_BYTES];
    rrsum_encode(&dehosted, sb);
    newsec_t add[2] = { { SEC_HOST, host, nb }, { SEC_SUM_DEHOSTED, sb, RRSUM_BYTES } };
    uint64_t bytes = mask_rewrite(&M, out, add, 2);

    FILE *f = stats ? fopen(stats, "w") : quiet ? NULL : stderr;
    if (stats && !f) die("cannot write %s", stats);
    if (f) {
        fprintf(f, "{\"command\": \"add-host\", \"pairs_raw\": %llu, \"pairs_qc_failed\": %llu, \"pairs_qc_failed_host\": %llu, "
                   "\"pairs_host_total\": %llu, \"pairs_dehosted\": %llu, \"mask_bytes\": %llu}\n",
                (unsigned long long)M.n_raw, (unsigned long long)n_fail, (unsigned long long)fail_host,
                (unsigned long long)n_host, (unsigned long long)dehosted.pairs, (unsigned long long)bytes);
        if (f != stderr && fclose(f)) die("cannot write %s", stats);
    }
    free(host);
    mask_free(&M);
    return 0;
}
