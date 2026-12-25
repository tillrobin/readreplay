/* info: print the contents of a mask as JSON. */
#include "rr.h"

#include <getopt.h>
#include <stdlib.h>
#include <string.h>

static void print_rawfiles(FILE *f, const char *tsv) {
    fputc('[', f);
    const char *p = strchr(tsv, '\n');
    int first = 1;
    while (p && *++p) {
        int mate, idx;
        unsigned long long size;
        char md5[64] = { 0 }, name[4096] = { 0 };
        if (sscanf(p, "%d\t%d\t%llu\t%63[^\t]\t%4095[^\n]", &mate, &idx, &size, md5, name) != 5)
            die("malformed rawfiles section");
        fprintf(f, "%s{\"mate\": %d, \"index\": %d, \"size\": %llu, \"md5\": ", first ? "" : ", ", mate, idx, size);
        json_str(f, strcmp(md5, "-") ? md5 : "");
        fputs(", \"name\": ", f);
        json_str(f, name);
        fputc('}', f);
        first = 0;
        p = strchr(p, '\n');
    }
    fputc(']', f);
}

int cmd_info(int argc, char **argv) {
    const char *usage = "usage: readreplay info [--trim-histogram] MASK\n"
                        "  prints the contents of a mask as JSON: counts, sizes, raw files, provenance.\n"
                        "  --trim-histogram: also how many kept reads lost how many bases at each end";
    static struct option lo[] = { { "trim-histogram", no_argument, 0, 't' }, { "help", no_argument, 0, 'h' }, { 0, 0, 0, 0 } };
    int hist = 0, c;
    while ((c = getopt_long(argc, argv, "h", lo, NULL)) != -1) {
        if (c == 't') hist = 1;
        else if (c == 'h') { puts(usage); return 0; }
        else die("%s", usage);
    }
    if (argc - optind != 1) die("%s", usage);
    mask_t M;
    guard_input_file(argv[optind]);
    mask_read(argv[optind], &M);
    FILE *f = stdout;
    fprintf(f, "{\"file\": ");
    json_str(f, argv[optind]);
    fprintf(f, ", \"file_bytes\": %llu, \"format_version\": %u, \"layout\": \"%s\", \"pairs_raw\": %llu, \"pairs_kept\": %llu, "
               "\"fraction_kept\": %.6f, \"bases_kept_r1\": %llu, \"bases_kept_r2\": %llu, "
               "\"checksum\": \"%08x%08x%08x%08x\", \"bytes_per_raw_pair\": %.4f",
            (unsigned long long)M.file_size, RR_FORMAT_VERSION, M.single ? "single" : "paired", (unsigned long long)M.n_raw,
            (unsigned long long)M.n_kept, M.n_raw ? (double)M.n_kept / (double)M.n_raw : 0.0,
            (unsigned long long)M.bases[0], (unsigned long long)M.bases[1], M.dseq[0], M.dqual[0], M.dseq[1],
            M.dqual[1], M.n_raw ? (double)M.file_size / (double)M.n_raw : 0.0);
    fprintf(f, ", \"section_bytes\": {\"keep\": %llu, \"trim3_r1\": %llu, \"trim3_r2\": %llu, \"trim5_r1\": %llu, "
               "\"trim5_r2\": %llu, \"rawfiles\": %llu, \"meta\": %llu}",
            (unsigned long long)M.stored[SEC_KEEP], (unsigned long long)M.stored[SEC_TRIM3_R1],
            (unsigned long long)M.stored[SEC_TRIM3_R2], (unsigned long long)M.stored[SEC_TRIM5_R1],
            (unsigned long long)M.stored[SEC_TRIM5_R2], (unsigned long long)M.stored[SEC_RAWFILES],
            (unsigned long long)M.stored[SEC_META]);
    /* read sets this mask can rebuild */
    fprintf(f, ", \"read_sets\": [\"clean\"%s]", M.sum_dehosted.present ? ", \"dehosted\"" : "");
    fprintf(f, ", \"raw_read_checksum\": %s", M.has_sum_raw ? "true" : "false");
    if (M.host)
        fprintf(f, ", \"dehosted\": {\"pairs_host\": %llu, \"pairs_dehosted\": %llu, \"section_bytes\": {\"host\": %llu, "
                   "\"sum_dehosted\": %llu}}",
                (unsigned long long)M.n_host, (unsigned long long)(M.n_raw - M.n_host),
                (unsigned long long)M.stored[sec_slot(SEC_HOST)], (unsigned long long)M.stored[sec_slot(SEC_SUM_DEHOSTED)]);
    for (int m = 0; m < (M.single ? 1 : 2); m++) {
        uint64_t n3 = 0, n5 = 0;
        for (uint64_t i = 0; i < M.n_kept; i++) {
            if (M.t3[m] && M.t3[m][i]) n3++;
            if (M.t5[m] && M.t5[m][i]) n5++;
        }
        fprintf(f, ", \"r%d_trimmed_3prime\": %llu, \"r%d_trimmed_5prime\": %llu", m + 1, (unsigned long long)n3,
                m + 1, (unsigned long long)n5);
    }
    if (hist) {
        for (int m = 0; m < (M.single ? 1 : 2); m++) {
            uint64_t h[257] = { 0 };
            for (uint64_t i = 0; i < M.n_kept; i++) {
                uint32_t t = (M.t3[m] ? M.t3[m][i] : 0) + (M.t5[m] ? M.t5[m][i] : 0);
                h[t < 256 ? t : 256]++;
            }
            fprintf(f, ", \"r%d_trim_histogram\": {", m + 1);
            int first = 1;
            for (int t = 0; t <= 256; t++) {
                if (!h[t]) continue;
                fprintf(f, "%s\"%s%d\": %llu", first ? "" : ", ", t == 256 ? ">=" : "", t, (unsigned long long)h[t]);
                first = 0;
            }
            fputc('}', f);
        }
    }
    fputs(", \"raw_files\": ", f);
    if (M.rawfiles) print_rawfiles(f, M.rawfiles);
    else fputs("null", f);
    if (M.meta && !json_object_valid(M.meta)) {       /* written by other software: keep the report valid JSON */
        fputs(", \"meta\": null, \"meta_invalid\": ", f);
        json_str(f, M.meta);
        fputs("}\n", f);
    } else {
        fprintf(f, ", \"meta\": %s}\n", M.meta ? M.meta : "null");
    }
    mask_free(&M);
    if (fflush(stdout)) die("write error");
    return 0;
}
