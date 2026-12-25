# Changelog

## 0.3.0 (2026-12-30)

New: single-end reads, Nanopore and PacBio HiFi reads; faster `apply`, `verify` and `derive`.

Upgrading: existing masks stay valid and commands for read pairs do not change. The mask format
version stays 1. Masks of read pairs can still be read by 0.2.x; masks of single-end and long reads
are refused by 0.2.x and older.

### Single-end reads

- `readreplay-clean -U READS` runs KneadData's single-end mode (Trimmomatic SE with KneadData's
  single-end adapter settings, bowtie2 `-U`), including the dehosted set.
- `apply`, `verify` and `derive` take one raw input for single-end masks; `from-sam` and
  `join-trimmed` take `--single`.
- Mask format: new required section `layout`, written for single-end masks only.
- Tests: output identical to KneadData 0.12.0 and 0.12.4 (`--unpaired`), ground truth for the
  dehosted set.

### Long reads (Nanopore, PacBio HiFi)

- `readreplay-clean --ont` and `--hifi` with `-U READS` (file, list or folder) and a minimap2 index
  of the host.
  - `--ont`: chopper (minimum length 1000, minimum mean quality 10, one thread so the read order is
    kept), then host removal as Hostile 2 does it for long reads: `minimap2 -a --secondary=no` with a
    `map-ont` index; a read is removed when its primary alignment is mapped.
  - `--hifi`: no read filter, minimap2 `-x map-hifi`, same criterion.
  - Defaults from a literature check (nf-core/mag and nf-core/taxprofiler: minimum length 1000;
    Hostile; Hall & Coin 2024).
  - Options `--min-length`, `--min-quality`, `--minimap2-options`, `--chopper`. Emitted reads keep
    the raw header line by default (`--names raw`).
  - The reads chopper removes are aligned in the same minimap2 run, so the dehosted set is recorded
    as for short reads; `--no-dehosted` saves this. Read counts are checked against the logs of
    chopper and minimap2.
- `from-sam` skips supplementary records (minimap2) and refuses secondary ones.
- Folders as input: a raw or cleaned input may be a folder, read as its FASTQ files (`.fastq`, `.fq`,
  with or without `.gz`) in natural order (`chunk_2` before `chunk_10`). For `apply` and `verify` a
  folder stands for the files the mask records, in their order; files added later are ignored,
  missing ones are reported. Several folders, or folders and files, can be joined by `;`.
- `apply --names raw`: the raw header line unchanged, comments included (e.g. ONT `runid=`).
- Real data: on five Nanopore runs and one PacBio HiFi run of mouse gut (public), cleaned and
  host-free reads identical to chopper + Hostile 2.0.2 (Nanopore) and minimap2 + samtools (HiFi);
  masks of 4 to 262 KB.
- Tests: `--ont` identical to Hostile 2.0.2 on the chopper output and to chopper | minimap2 |
  unmapped reads, `--hifi` to minimap2 `-x map-hifi` | unmapped reads; dehosted set identical to the
  unmapped raw reads; `derive` and `apply` on 300 synthetic long reads in 12 files (up to 300 kb,
  homopolymers, end trims of up to 2,500 bases); failure cases.

### Nextflow pipeline

- Single-end and long reads: samplesheet column `platform` (`illumina` default, `ont`, `hifi`), empty
  `fastq_2` = single reads, `fastq_1` may be a folder. `--mode derive` and the
  verification handle single reads.
- Long reads run `readreplay-clean --ont/--hifi`; the minimap2 host index is built once per preset
  from `--host_fasta`, or given as `--host_mmi_ont`/`--host_mmi_hifi`.
- The samplesheet is checked before anything runs (platform, `fastq_2` for long reads, one platform
  and layout per sample, host index present).
- The container recipe adds minimap2 2.31 and chopper 0.15.0.
- `nextflow lint` clean; tested with paired, single-end, Nanopore (folder) and HiFi samples in one
  run, and in mode derive.

### Speed

- `derive` finds the position of each cleaned read in its raw read with a rolling hash of its first
  32 bases and quality values, and checks the CRC only there. Before, the CRC was recomputed at every
  offset (time = 5' trim x read length). With standard zlib, 2,000 synthetic Nanopore-like reads took
  14.3 s, now 0.7 s; same masks.
- CRC-32 with hardware support where the processor has it; the CRC-32 of gzip input is checked with it
  instead of inside zlib. New command `readreplay selftest` compares it with zlib.
- Faster and smaller compression of the mask sections (still ordinary zlib streams): on masks of 28
  public runs 5.7 % smaller in total (single masks 12 % smaller to 2 % larger) in 10 instead of 440 s.
- `derive` needs less than half the memory: compact name table shared by R1 and R2, lookups
  prefetched. Masks and error checks are unchanged.
- Reading: 1 MB blocks, reused in order and allocated once; block size and read-ahead can be set at
  compile time (`RR_BLOCK_KB`, `RR_QN`). The MD5 of the raw files runs in a thread of its own.
- Faster decompression with Intel ISA-L in the release binary and the container. A build from source
  uses zlib by default; `make ISAL=DIR` takes ISA-L (static or shared; 2.31.1 and 2.32.1 are tested),
  `make ZLIB=DIR` another zlib (e.g. zlib-ng in compatibility mode).
- Effect on real data (public runs; EPYC 7702P, exclusive node, local SSD, static builds, mean of 3;
  "before" is the state without these changes; output identical, masks readable by 0.2.0):

  | Run | Step | Before | Now, zlib | Now, ISA-L | Peak memory |
  |---|---|---|---|---|---|
  | SRR3992975 (18 M pairs) | `apply` | 19.8 s | 17.1 s | 8.2 s | 379 -> 253 MB |
  | | `apply --reads dehosted` | 28.0 s | 17.0 s | 8.2 s | 379 -> 253 MB |
  | | `verify` | 25.9 s | 17.2 s | 8.4 s | 379 -> 253 MB |
  | | `derive` | 73.2 s | 24.0 s | 15.1 s | 2059 -> 813 MB |
  | ERR2589086 (3.1 M pairs) | `apply` | 5.6 s | 4.8 s | 2.2 s | unchanged |
  | | `derive` | 9.6 s | 6.1 s | 3.5 s | 412 -> 217 MB |
  | SRR40218810 (Nanopore) | `apply` | 6.0 s | 5.5 s | 2.9 s | unchanged |

  Measured before the checksum of all raw reads (below) was added. With it `apply` takes 2 to 5 %
  longer: 17.5 s (zlib) and 8.5 s (ISA-L) for SRR3992975.

### Fixes, tests and documentation

- **Found by the second outside review of this version:**
  - Standard output or the messages redirected into an input without emptying it (`1<>raw`, `>>raw`,
    `2>>raw`, `<aln >>aln`) changed that input, with exit code 0. Every command now refuses a regular
    file on standard output or standard error that is one of its inputs (also in 0.2.x).
  - `readreplay-clean --emit LINK` could replace another file when the link's target ended in a line
    break, and `readreplay-bench -o` likewise. File names with a line break are refused.
  - **Masks without the checksum of the raw reads (written before 0.3.0): `apply` now always checks
    the MD5 of the raw files**, as `verify` does. Before, raw files with the same bases but other
    read boundaries or names were accepted. Such a mask without recorded MD5 is refused unless
    `--unchecked-raw` is given. A mask that records the MD5 of only some raw files no longer counts
    as checked.
  - An output in the file that takes the messages (`-o out 2>out`), `--stats` in the file that an
    unnamed standard output goes to, and, in `readreplay-clean`, an output in the file that standard
    output goes to are refused. `apply -o -` no longer mistakes a file named `-` for standard output.
  - An output file with a second name (hard link) is refused: a failed run could not take the reads
    back out of the other name.
  - `apply -1 - -2 PIPE` (or the reverse) hung when the reader took standard output to its end
    before opening the pipe.
  - `readreplay-clean` returned an error when the reader of its messages had gone after the mask
    was already in place (`2>&1 | head`).
  - `--meta` must be valid UTF-8; `info` writes valid JSON also for file names that are not UTF-8.
  - `from-sam` warns when the SAM holds no record although there are raw reads.
  - Test suite: the count of one block of cases could fail without failing the suite.
- **Outputs, once more** (found by an outside review; the first three also in 0.2.x):
  - `from-sam` with the SAM on standard input (`< aln.sam`) accepted that file as `-o`, `--emit` or
    `--stats` and replaced or emptied it. Refused now.
  - `apply -1 - -2 out.fq > out.fq`, `-1` and `-2` into one named pipe, or both as `/dev/fd/1`,
    gave overwritten or mixed mates with exit code 0. Standard output and pipes are now compared
    like files; only character devices such as `/dev/null` may take two outputs.
  - A failed `apply` removed an output that was a link and left the invalid reads in the file behind
    it (as root it could remove `/dev/stdout`). The link is now kept and the file emptied.
  - `apply` opens the raw files before the output, so a wrong file name no longer empties the output
    of an earlier run. `readreplay-clean --emit LINK` replaces the file behind the link only after
    all checks.
- Folders with thousands of equally named files are matched to the recorded files quickly (two
  folders with 2,000 files each: 12 s before, 0.1 s now).
- With ISA-L, some damaged gzip files reported `internal: decompressor position`; now `corrupt gzip
  data`. In rare cases ISA-L accepts a damaged file whose data are intact and which zlib refuses.
- README: output can differ from KneadData in a few borderline reads when headers end in `/1`, `/2`
  (and, with KneadData 0.12.0, when they contain a space), because bowtie2 seeds its random choices
  with the read name. All benchmark times are from 0.3.0 now.
- The container image is published only after its smoke test.
- Nextflow: a sample name must start with a letter or digit. A name with a leading dot gave hidden
  files that the summary table left out. `readreplay-clean` checks `-o` before it makes the log
  folder.
- **Checksum of the raw reads.** The checksums of 0.2.x cover the bases and qualities of the reads
  written, not where a read ends or what it is called: raw files with the same bases in other reads,
  or other read names, were accepted by `apply` (not by `verify` or `--md5`), and `--no-trim` did
  not check the bases outside the kept part. New masks carry a checksum of all raw reads (names,
  lengths, bases, qualities; optional section `sum_raw`, skipped by 0.2.x), which `apply` and
  `verify` always check. For older masks `apply` says that this check is missing.
- Inputs are safe in more cases (all also in 0.2.x): two outputs that are one file through a link to
  a file that does not exist yet are refused (both mates were written into one file, exit 0); the
  temporary mask is a new file of its own (a raw file named `MASK.tmp<number>` was replaced);
  `--stats -` and `--stats FOLDER` are refused; a mask whose name contains `;` is no longer overwritten
  by `apply -o`; `readreplay-bench` writes only into a new or empty folder.
- `readreplay-clean` stages the mask, emitted reads and `--stats` in private folders and gives the mask
  its name last: a failing `--stats` no longer leaves a new mask or replaces an earlier one, and the
  clean-up removes only what the run created. An output that is a link to a missing file is refused.
- `readreplay-clean -o -` is refused (a raw file named `-` was replaced by the mask), and `--stats`
  onto a named pipe or device is refused instead of replacing it by a file.
- Folders: if the recorded raw files fit the folders given in more than one way (a file of a recorded
  name was added to another folder), `apply` and `verify` stop instead of taking the first way.
- `verify --no-size-check` still needs every recorded file for the MD5 check.
- Two empty named pipes (`-1`, `-2`) end whichever the consumer reads first.
- `--meta` must hold one JSON object (checked); `info` stays valid JSON for masks of other software.
- Nextflow: the stored minimap2 index is named after the MD5 of the host FASTA, not its size and time.
- Tests compare KneadData output with readreplay as whole records, not as sorted lines.
- `apply`, `from-sam` and the other commands writing into a named pipe: if no read was written (e.g.
  no read survived), the command could hang at the end, in about 1 run of 50, also inside
  `readreplay-clean`. Also in 0.2.x.
- Several folders with files of the same name (e.g. two Nanopore runs of one sample): `readreplay-clean`
  and `derive` wrote a mask, but `apply` and `verify` then refused the folders. They now take them in
  the order given.
- Nextflow: only the bowtie2 index files are staged, not a FASTA or minimap2 index with the same
  prefix; a missing index is reported before any job starts.
- If several threads fail at once, one error message is printed instead of mixed ones.
- `readreplay-clean`: an output onto the adapter file found in the Trimmomatic installation is refused;
  an option without its value gives a clear message. `readreplay-bench` refuses a price of 0 and folders.
- CI now installs minimap2 and chopper, so the long-read tests run there.
- Outputs that would overwrite each other (e.g. `-o` and `--stats`, `-1` and `-2`), the `--meta` file, the
  host index, the adapter file or a log are refused before anything is written; so is a mask onto a pipe,
  device or folder, and a new FASTQ output inside a folder that is being read.
- `readreplay-clean`: files given with `--emit`, `--emit1`, `--emit2` get their names only after all checks,
  so a failed run leaves none behind and keeps those of an earlier run (pipes, stdout and links are
  written directly).
- Raw reads with U (direct RNA) work in `from-sam` and `readreplay-clean --ont`.
- `--chopper` without `--ont` or `--hifi` is an error.
- `apply -1 PIPE1 -2 PIPE2`: hung at the end when the reading program (e.g. bowtie2 `-1`/`-2`) needs the
  end of one pipe before it reads the rest of the other. Each pipe is now closed as soon as it is read.
- `readreplay-clean` gives the mask its final name only after all checks: an interrupted run could leave
  a wrong mask, and a failed rerun deleted an earlier good one.
- `from-sam`: empty reads and single bases of quality 9 no longer stop a long-read run.
- Nextflow: lanes of one sample may have equal file names in different folders.
- Real single-end data (public; two Ion Torrent runs, and R1 of one human and one mouse Illumina run):
  cleaned reads identical to KneadData 0.12.0 `--unpaired`. For the host-free set, note that bowtie2
  seeds its random generator with the read name: with other names, a few borderline reads change
  sides (up to 0.04 % in our runs).
- Tests: damaged gzip input, named pipes written in turns, `derive` with shuffled, duplicated, missing
  and altered reads, several folders, Nextflow stub runs.
- `docs/format.md`: the coding of the trim values, missing until now, is described; the rule for
  optional sections is stated exactly (bit 15 of the id).
- README: single-end and long reads; mask sizes and replay cost of the 24 public runs measured again
  with 0.3.0 (zlib and ISA-L). The example that fed HUMAnN from two named pipes could hang and was
  replaced.
- Help texts cover single-end and long reads and explain all options.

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
