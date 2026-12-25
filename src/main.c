/* readreplay - keep raw reads, store only how they were cleaned, and replay the cleaned reads on demand. */
#include "rr.h"

#include <signal.h>
#include <string.h>

static const char *HELP =
    "readreplay " RR_VERSION " - rebuild cleaned reads from raw reads plus a compact mask\n"
    "\n"
    "usage: readreplay <command> [options]\n"
    "\n"
    "commands:\n"
    "  apply         write the cleaned reads (or, with --reads dehosted, the untrimmed non-host reads) from mask and raw reads\n"
    "  verify        check that raw reads and mask reproduce the recorded output (and MD5 of raw files)\n"
    "  from-sam      make a mask from the host-alignment SAM of trimmed reads (used by readreplay-clean)\n"
    "  derive        make a mask from raw reads and existing cleaned reads (e.g. KneadData or Hostile output)\n"
    "  join-trimmed  write trimmed reads and, untrimmed, the reads the trimmer removed as one stream (used by readreplay-clean)\n"
    "  selftest      check the built-in CRC-32 against zlib; shows the decompression library in use\n"
    "  info          show what a mask contains (JSON)\n"
    "  version       print the version\n"
    "\n"
    "Run 'readreplay <command> --help' for the options of a command.\n"
    "To clean raw reads and make their mask in one go, use readreplay-clean (readreplay-clean --help).\n";

int main(int argc, char **argv) {
    signal(SIGPIPE, SIG_DFL);
    if (argc < 2 || !strcmp(argv[1], "-h") || !strcmp(argv[1], "--help") || !strcmp(argv[1], "help")) {
        fputs(HELP, argc < 2 ? stderr : stdout);
        return argc < 2 ? 1 : 0;
    }
    const char *c = argv[1];
    rr_cmd = c;
    if (!strcmp(c, "version") || !strcmp(c, "--version")) {
        printf("readreplay %s (mask format %u)\n", RR_VERSION, RR_FORMAT_VERSION);
        return 0;
    }
    argv++;
    argc--;
    if (!strcmp(c, "apply")) return cmd_apply(argc, argv);
    if (!strcmp(c, "verify")) return cmd_verify(argc, argv);
    if (!strcmp(c, "from-sam")) return cmd_from_sam(argc, argv);
    if (!strcmp(c, "derive")) return cmd_derive(argc, argv);
    if (!strcmp(c, "info")) return cmd_info(argc, argv);
    if (!strcmp(c, "join-trimmed")) return cmd_join_trimmed(argc, argv);
    if (!strcmp(c, "selftest")) return cmd_selftest(argc, argv);
    rr_cmd = "readreplay";
    die("unknown command '%s' (see readreplay --help)", c);
}
