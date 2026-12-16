# Changelog

## 0.2.0 (unreleased)

- New: two more read sets per mask. `readreplay-clean --extended` records what is needed to
  rebuild `dehosted` (host removed, not trimmed) and `trimmed` (trimmed, host not removed) read
  pairs in addition to the cleaned ones; `readreplay apply --reads dehosted|trimmed` writes them.
  Pairs that fail trimming are aligned to the host at full length in a second, short bowtie2
  pass, so the `dehosted` set contains no unchecked pairs.
- New `readreplay add-host` (the second pass) and `from-sam --extended`.
- Mask format: optional extension sections (ids 0x8001 to 0x8011) for these sets, each set with
  its own checksums. The format version stays 1: readreplay 0.1.x skips the new sections and
  reads extended masks as ordinary masks. Ordinary masks are unchanged.
- `readreplay verify` checks every read set a mask records, in one pass.
- Fix: `from-sam` now restores reads that the aligner reports on the reverse strand (SAM stores
  them reverse-complemented). Ordinary runs were not affected, since they only use unaligned reads.
- Nextflow: parameter `--extended` (mode clean).
- Tests: the `trimmed` set is compared with a standalone Trimmomatic run, the `dehosted` set
  with the true origin of every synthetic read pair.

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
