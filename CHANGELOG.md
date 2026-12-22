# Changelog

## Unreleased

- Nextflow pipeline (local development): single-end and long reads. Samplesheet column `platform`
  (`illumina` default, `ont`, `hifi`), empty `fastq_2` = single reads, `fastq_1` may be a folder.
  Long reads run `readreplay-clean --ont/--hifi`; the minimap2 host index is built once per preset
  from `--host_fasta` (or given as `--host_mmi_ont`/`--host_mmi_hifi`). `--mode derive` and
  `verify` handle single reads. The samplesheet is checked before anything runs (platform,
  fastq_2 for long reads, one platform and layout per sample, host index present). Container
  recipe adds minimap2 2.31 and chopper 0.15.0. `nextflow lint` clean; tested with paired,
  single-end, ONT (folder) and HiFi samples in one run, and in mode derive.
- Long-read first run (local development, not released): `readreplay-clean --ont` and `--hifi`
  with `-U READS` (file, list or folder) and a minimap2 index of the host.
  - `--ont`: chopper (min. length 1000, min. mean quality 10, one thread so the read order is
    kept), then host removal as Hostile 2 does it for long reads: `minimap2 -a --secondary=no`
    with a `map-ont` index; a read is removed when its primary alignment is mapped. `--hifi`: no
    read filter, minimap2 `-x map-hifi`. Defaults from a literature check (nf-core/mag and
    nf-core/taxprofiler: min. length 1000; Hostile; Hall & Coin 2024).
  - Options `--min-length`, `--min-quality`, `--minimap2-options`, `--chopper`; long-read output
    names default to `raw`. The reads chopper removes are aligned in the same minimap2 run, so
    the dehosted set is recorded as for short reads. Sanity checks against chopper's and
    minimap2's read counts.
  - `from-sam` skips supplementary records (minimap2), refuses secondary ones.
  - Tests: output identical to Hostile 2.0.2 on the chopper output and to chopper | minimap2 |
    unmapped reads; dehosted set identical to the unmapped raw reads; `--hifi` identical to
    minimap2 -x map-hifi | unmapped reads; failure cases (110 tests pass).
- Long reads (local development, not released), as single-end masks without a format change:
  - `derive` finds the position of each cleaned read in its raw read with a rolling hash of its
    first 32 bases and quality values, and checks the CRC only there. Before, the CRC was
    recomputed at every offset (time = 5' trim x read length); with standard zlib, 2,000 synthetic
    Nanopore-like reads took 14.3 s, now 0.7 s; same masks, short reads as fast as before, hash
    table entries still 24 bytes (name key 96 instead of 128 bits).
  - Folders as input: every raw or cleaned input may be a folder, read as its FASTQ files
    (`.fastq`, `.fq`, with or without `.gz`) in natural order (`chunk_2` before `chunk_10`). For
    `apply` and `verify` a folder stands for the files the mask records, in their order; files
    added later are ignored, missing ones are reported. Folder plus files for one input is refused.
  - `apply --names raw`: the raw header line unchanged, comments included (e.g. ONT `runid=`).
  - Tests: 300 synthetic long reads in 12 chunks (up to 300 kb, homopolymers, end trims of up to
    2,500 bases), derive + apply from a folder equal to the cleaned reads; failure cases.
- Single-end reads (local development, not released): `readreplay-clean -U READS` runs KneadData's
  single-end mode (Trimmomatic SE with KneadData's single-end adapter settings, bowtie2 `-U`),
  including the dehosted set; `apply`, `verify` and `derive` take one raw input for single-end
  masks, and `from-sam` and `join-trimmed` take `--single`. New required mask section `layout`;
  older readreplay versions refuse single-end masks, masks of read pairs are unchanged. Tests:
  output identical to KneadData 0.12.0 and 0.12.4 (`--unpaired`), ground truth for the dehosted set.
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
