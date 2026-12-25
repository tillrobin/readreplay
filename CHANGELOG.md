# Changelog

## 0.2.1 (2026-12-24)

- **Fixed, data loss: an output that is one of the input files is refused before it is opened**, also
  through a link. Before, `apply -o`/`-1`/`-2` onto a raw file, `derive -o` and `readreplay-clean
  -o`/`--emit` onto a raw file, and `apply -o` onto the mask emptied, replaced or deleted that input
  file. All versions up to 0.2.0 are affected; runs with separate output files are not.
- Fixed: `apply -1 PIPE1 -2 PIPE2` hung at the end when the reading program (e.g. bowtie2 `-1`/`-2`)
  needs the end of one pipe before it reads the rest of the other. Each pipe is now closed as soon as
  it is read.
- Fixed: a command writing into a named pipe could hang at the end if no read was written (e.g. no
  read survived), in about 1 run of 50.
- Fixed, data loss in further cases: `-1` and `-2` that are one file through a link to a file that
  does not exist yet (both mates were written into one file, exit 0) and other outputs in one file are
  refused; the temporary mask is a new file of its own (a raw file named `MASK.tmp<number>` was
  replaced); `--stats -` and `--stats FOLDER` are refused; a mask whose name contains `;` is no longer
  overwritten by `apply -o`; `readreplay-bench` writes only into a new or empty folder.
- Fixed, data loss with unusual command lines: `from-sam` with the SAM on standard input
  (`< aln.sam`) replaced or emptied that file when it was also given as `-o`, `--emit` or `--stats`;
  `apply -1 - -2 out.fq > out.fq`, `-1` and `-2` into one named pipe or both as `/dev/fd/1` gave
  overwritten or mixed mates with exit code 0. Both are refused.
- Fixed: a failed `apply` removed an output that was a link and left the invalid reads in the file
  behind it; the link is kept and the file emptied. `apply` opens the raw files before the output,
  so a wrong file name no longer empties the output of an earlier run.
- Fixed, data loss with unusual redirections: standard output or the messages redirected into an
  input without emptying it (`1<>raw`, `>>raw`, `2>>raw`, `<aln >>aln`) changed that input with exit
  code 0. Every command now refuses a regular file on standard output or standard error that is one
  of its inputs. An output in the file that takes the messages (`-o out 2>out`) is refused as well,
  and `apply -o -` no longer mistakes a file named `-` for standard output.
- Fixed: `apply -1 - -2 PIPE` (or the reverse) hung when the reader took standard output to its end
  before opening the pipe.
- Fixed: a crafted mask with false counts could read or write outside memory; it is refused.
- `examples/demo.sh`: readreplay in two minutes on synthetic reads (first run, replay, host-free
  set, refusal of a changed raw file); runs in CI and is part of the release archive.
- README: gravlax and Cerberus under related work.
- KneadData 0.12.4: the test suite now also runs KneadData on raw Casava 1.8 headers; the
  output equals `readreplay-clean`, read names included (KneadData 0.12.0 could not pair such
  headers; fixed in 0.12.1). CI uses KneadData 0.12.4. README: compatibility section updated.

## 0.2.0 (2026-12-18)

- New: host-free reads before trimming from the same mask. `readreplay apply --reads dehosted`
  writes every raw pair not classed as host, at full length, for archive submission or a
  different trimming. Recorded by default; `readreplay-clean --no-dehosted` (Nextflow:
  `--dehosted false`) leaves it out.
- The pairs the trimmer removes are aligned untrimmed in the same bowtie2 run as the trimmed
  pairs (new internal command `readreplay join-trimmed`), so pairs with host reads among them are
  found without a second pass. The trimmed pairs keep KneadData's names, so the cleaned reads stay
  identical to KneadData. Measured on three public runs: +5 %, +12 % and +19 % first-run time
  (in proportion to the pairs removed by trimming, 5 to 19 %); masks +0.3 to 4.3 %.
- Mask format: optional extension sections 0x8001 (one host bit per pair that is not kept) and
  0x8010 (checksums of the dehosted set). The format version stays 1: readreplay 0.1.x skips the
  new sections and reads such masks as ordinary masks.
- `apply --no-trim` now checks the raw files against the clean checksums as well.
- `readreplay verify` checks the dehosted set too, where a mask records it.
- Fix: `from-sam` now restores reads that the aligner reports on the reverse strand (SAM stores
  them reverse-complemented). Earlier versions only read unaligned reads, so they were not affected.
- Tests: the dehosted set is compared with the true origin of every synthetic read pair.
- Release archive: `bin/` with `readreplay` (statically linked), `readreplay-clean` and
  `readreplay-bench`, plus a `.sha256` file; the release job checks that the binary is static and
  runs the test suite. The README installs it into a conda environment with the dependencies from
  Bioconda.
- README: new logo, overview panel and workflow figure; shorter text.
- `CITATION.cff` and `.zenodo.json`: citation metadata (author with ORCID and affiliation); each
  release is archived on Zenodo with a DOI.

## 0.1.3 (2026-12-03)

- Fix: when `apply` or `from-sam --emit` wrote to named pipes and the whole output fitted into
  the pipe buffer (inputs below about 1 MB per mate), the data could be lost if the reader opened
  its end only after readreplay had finished; `readreplay-clean` then hung on small samples.
  readreplay now waits for the reader before closing a named pipe.
- New `readreplay-bench`: measures the first run, reading back stored cleaned reads versus
  `readreplay apply`, optionally your own analysis fed either way and KneadData, on your own
  server and samples, and reports sizes and the break-even point for storing cleaned reads.
- README: benchmark section starts with the cost in practice: on an otherwise idle node,
  MetaPhlAn 4.2.2 took the same time (within 4 %) whether it read stored gzipped cleaned reads
  itself, through a pipe, or from `readreplay apply`, with identical profiles; storage versus
  CPU prices follow, per-run figures come last as details.

## 0.1.2 (2026-12-01)

- `apply` and `from-sam --emit`: when a run fails, output files it created are removed, so a
  failed run never leaves complete-looking but wrong or partial reads behind.
- Nextflow pipeline:
  - now compiles with the strict syntax of Nextflow 25.10 and later (checked with `nextflow lint`);
  - lanes are grouped in samplesheet order without the `sort: false` argument, which recent
    Nextflow versions reject;
  - masks record the original raw file names.
- `derive` explains that cleaned reads are matched by name when pairs are not found (e.g. after
  renaming by the cleaning tool).
- Tested: masks derived from Hostile 2.0.2 and Deacon 0.20.0 output replay their output exactly
  (README section "Masks from other host-removal tools"); README section "Related work".
- `make static` builds a statically linked binary.
- The container image is built by a GitHub workflow; release archives contain the static binary.

## 0.1.1 (2026-11-30)

- `readreplay-clean` supervises its five streaming steps: if one fails, the others are stopped
  and the run ends with an error instead of waiting.
- Tests for failure cases and for `--emit -`.

## 0.1.0 (2026-11-30)

- First version: mask format 1, `apply`, `verify`, `derive`, `from-sam`, `info`,
  KneadData-compatible first run (`readreplay-clean`), Nextflow pipeline.
