# Changelog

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
