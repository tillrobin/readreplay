# readreplay

**Keep raw reads, not cleaned copies.** readreplay records *how* paired-end reads were cleaned
(which pairs survived trimming and host removal, and how many bases were cut from each end) in a
small mask file. Whenever a tool needs the cleaned reads, readreplay rebuilds them from the raw
reads and the mask and streams them straight into the tool, checking the result against a
checksum.

```
raw R1/R2 (archived)  +  sample.rrm (KB to MB)  ──readreplay apply──▶  cleaned pairs ──▶ MetaPhlAn, HUMAnN, mOTUs, assemblers …
```

Why: in shotgun metagenomics the cleaned copy of every library is usually stored next to the raw
data, which roughly doubles storage, although it can be derived again. Running the cleaning
step again for every analysis is costly, but *replaying* a recorded result is about as fast as
decompressing a FASTQ file.

- **Small.** About 0.1 to 1 byte per raw read pair, a few hundred times smaller than gzipped cleaned
  reads (see [Benchmarks](#benchmarks)).
- **Exact.** The replayed reads are byte-identical to the original cleaning output. Every replay
  is checked against checksums stored in the mask; wrong, swapped or altered raw files are
  rejected.
- **KneadData-compatible.** `readreplay-clean` performs the same trimming and host removal as
  KneadData 0.12 (Trimmomatic, bowtie2, strict pair removal) without writing intermediate files.
  Masks can also be made from existing KneadData output.
- **Streaming.** No temporary FASTQ files: named pipes and stdout throughout.
- **Self-describing.** The mask stores size and MD5 of the raw files, the trimming steps, the
  host index and tool versions.

Developed at the Department of Microbial Immune Regulation, Helmholtz Centre for Infection
Research (HZI), Braunschweig, Germany (see [Author and contact](#author-and-contact)).

## Installation

Requirements: a C compiler and zlib. For `readreplay-clean`: bowtie2, Trimmomatic (Java) and bash.

```bash
git clone https://github.com/tillrobin/readreplay.git
cd readreplay
make            # builds ./readreplay (make static: a statically linked binary)
make test       # synthetic data; uses bowtie2/Trimmomatic/KneadData if installed
make install PREFIX=$HOME/.local
```

A container recipe is in [`containers/`](containers/); the Nextflow pipeline uses it.

## Quick start

### 1. First run: clean and record

```bash
readreplay-clean -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
    -x host_index -o sample.rrm -t 8
```

This runs Trimmomatic and bowtie2 with KneadData's defaults and writes only `sample.rrm`, plus
the Trimmomatic and bowtie2 logs. To profile in the same pass, emit the cleaned pairs at the same
time:

```bash
readreplay-clean -1 R1.fastq.gz -2 R2.fastq.gz -x host_index -o sample.rrm -t 8 --emit - \
  | metaphlan --input_type fastq --nproc 8 -o sample_profile.tsv
```

Several lanes per sample: `-1 'L001_R1.fastq.gz;L002_R1.fastq.gz' -2 'L001_R2.fastq.gz;L002_R2.fastq.gz'`.

### 2. Later analyses: replay

```bash
# interleaved to stdout
readreplay apply sample.rrm R1.fastq.gz R2.fastq.gz | metaphlan --input_type fastq ...

# two files or named pipes, for tools that want R1 and R2 separately
mkfifo r1 r2
readreplay apply -1 r1 -2 r2 sample.rrm R1.fastq.gz R2.fastq.gz &
humann --input <(cat r1 r2) ...
```

`apply` exits non-zero if the replayed reads do not match the mask's checksums. A pipeline that
checks exit codes (`set -o pipefail`, Nextflow, Snakemake) therefore cannot silently use wrong
reads.

### 3. Existing KneadData output → mask

```bash
readreplay derive -o sample.rrm R1.fastq.gz R2.fastq.gz \
    sample_kneaddata_paired_1.fastq sample_kneaddata_paired_2.fastq
readreplay verify sample.rrm R1.fastq.gz R2.fastq.gz   # checksums + MD5 of the raw files
```

The cleaned files may be in any order, and reads may have been trimmed at either end. After
`verify` succeeds, the cleaned FASTQ files are no longer needed.

### Inspect a mask

```bash
readreplay info sample.rrm      # JSON: counts, sizes, raw files, provenance
```

## Commands

| Command | Purpose |
|---|---|
| `readreplay-clean` | KneadData-compatible trimming and host removal, writes a mask, optionally emits reads |
| `readreplay apply` | rebuild cleaned pairs from mask and raw reads (interleaved, or `-1/-2`) |
| `readreplay verify` | `apply` without output, plus MD5 check of the raw files |
| `readreplay derive` | mask from raw reads and existing cleaned reads |
| `readreplay from-sam` | mask from a bowtie2 SAM of trimmed reads (used by `readreplay-clean`) |
| `readreplay info` | describe a mask |

Run any command with `--help` for its options. Read names of the output can be KneadData style
(`name#0/1`, default), `plain` (`name/1`) or `core` (`name`) via `--names`.

## Nextflow pipeline

```bash
nextflow run tillrobin/readreplay -profile docker \
    --input samplesheet.csv --host_index /path/to/host_index --outdir results
```

`samplesheet.csv`: `sample,fastq_1,fastq_2`; several lanes per sample as several rows with the
same `sample`. Masks go to `results/masks/`, logs and statistics to `results/logs/`, and an
overview to `results/readreplay_summary.tsv`. Every mask is verified against the raw reads after
it has been written (`--verify false` to skip). With `--mode derive` and the extra columns
`clean_1,clean_2`, masks are made from existing cleaned reads instead.

The container image (`ghcr.io/tillrobin/readreplay`) contains readreplay, bowtie2 and Trimmomatic.
To build it yourself: `docker build -f containers/Dockerfile -t ghcr.io/tillrobin/readreplay:0.1.2 .`
With `-profile conda`, bowtie2 and Trimmomatic come from Bioconda and readreplay must be installed
and in `PATH` (`make install`).

## Compatibility with KneadData

`readreplay-clean` reproduces KneadData 0.12 with `--bypass-trf`. The paired output is
byte-identical apart from order, which is checked in the test suite:

- Trimmomatic `PE -phred33` with `MINLEN:60 ILLUMINACLIP:NexteraPE-PE.fa:2:30:10:8:TRUE
  SLIDINGWINDOW:4:20 MINLEN:<50 % of the first read length>` (`--sequencer-source` as in KneadData).
- bowtie2 `--very-sensitive-local --phred33`, all mates aligned as single-end reads; a pair is
  removed if either mate aligns ("strict" mode).

Deliberate differences:

- readreplay writes pairs in raw-read order; KneadData's paired files are in a different order.
- Read headers with Casava 1.8 comments as written by bcl2fastq (`@name 1:N:0:ACGT` and
  `@name 2:N:0:ACGT`): KneadData 0.12 replaces the space with `.`, after which R1 and R2 names no
  longer match and **all reads end up as orphans** (empty paired output). The 24 ENA downloads
  in the benchmark were not affected; the problem concerns FASTQ files straight from the
  sequencer.
  readreplay pairs reads by the first token of the name, like most tools.
- Unpaired survivors (orphans) are not recorded. Tandem-repeat removal (TRF) is not supported.

## Masks from other host-removal tools

`readreplay derive` works with the output of any tool that keeps or drops whole read pairs and,
at most, trims bases at either end, provided that the original read names are kept. The test
suite checks this for two dedicated host-removal tools (on synthetic data):

| Tool | Tested version | Replay equals tool output | Note |
|---|---|---|---|
| [Hostile](https://github.com/bede/hostile) | 2.0.2 | yes | not with `--rename` |
| [Deacon](https://github.com/bede/deacon) | 0.20.0 | yes | not with `--rename` |

Options that replace read names with numbers (`--rename` in both tools) make the cleaned reads
impossible to match to the raw reads; `derive` then stops with an error and writes no mask.
Tools that change bases, such as masking reads with `N` or correcting bases in overlapping mates,
cannot be represented by a mask either.

## How it works

1. Raw pairs are renamed in a stream (`name#0/1`, `name#0/2`) and piped into Trimmomatic.
2. Trimmed pairs are interleaved and aligned with `bowtie2 -U - --reorder`, so the SAM output
   comes back in input order.
3. `readreplay from-sam` walks the raw reads and the SAM in parallel. For each pair it records
   whether it was kept and where each cleaned read sits within its raw read. Every cleaned read
   is compared with the raw read byte by byte.
4. The mask stores a bit per raw pair plus the trimmed lengths, compressed with zlib, and
   checksums of the expected output. Format: [`docs/format.md`](docs/format.md).

## Benchmarks

Public paired-end runs as served by ENA (MD5-checked), human stool and mouse gut, none of them
host-filtered before upload except where noted. For every run, KneadData 0.12.0
(`--bypass-trf`) and `readreplay-clean` were run with the same Trimmomatic 0.39 and bowtie2 2.5.1
settings against T2T-CHM13 + HLA (human) or GRCm39 (mouse).

| Data set | Runs | Pairs kept | Identical to KneadData | Mask, bytes per raw pair | gzip cleaned reads / mask |
|---|---|---|---|---|---|
| Human stool, NovaSeq 2x151 (PRJEB39223) | 5 | 96 % | yes | 0.27 | 453x |
| Human stool, HiSeq 4000 2x150 (PRJNA328899) | 5 | 87 % | yes | 0.78 | 134x |
| Human stool, high host DNA, HiSeq 2500 2x251 (PRJEB26357) | 3 | 39 % | yes | 0.69 | 135x |
| Human stool, host-depleted before upload (PRJNA339914) | 3 | 96 % | yes | 0.28 | 483x |
| Mouse gut, NovaSeq 2x150 (PRJEB31298) | 2 | 75 % | yes | 0.31 | 319x |
| Mouse gut, HiSeq 2x150 (PRJNA549182) | 2 | 87 % | yes | 0.39 | 306x |
| Mouse gut, NextSeq 2x151 (PRJEB30924) | 2 | 65 % | yes | 0.85 | 116x |
| Mouse gut, high host DNA (PRJEB39465) | 2 | 52 % | yes | 0.62 | 116x |

Medians per data set. "Identical" means the same reads, sequences and qualities in each mate
(compared after sorting, because KneadData changes the order). Masks derived from the KneadData
output with `readreplay derive` were identical to those written by `readreplay-clean`.

- **First run:** `readreplay-clean` was 3.0 times faster than KneadData in wall-clock time
  (median of 24 runs, range 1.1 to 5.0; KneadData's input preparation not included) at similar CPU
  time (median ratio 1.04, range 0.66 to 1.66), and wrote no intermediate files.
- **Replay:** `readreplay apply` needed 19–47 CPU seconds per 10 million raw pairs, about 1.6 times
  as long as decompressing stored gzipped cleaned reads, which then no longer need to be kept.

## Related work

To our knowledge no other tool stores cleaning as a compact, verifiable mask over the raw reads,
but several parts of the idea exist elsewhere:

- **Sequence Read Archive.** SRA runs can carry per-read clip positions and filter flags next to
  the raw reads, and the SRA Toolkit applies them on export (`fastq-dump --clip --read-filter pass`).
  This is tied to the SRA format and does not cover host removal done afterwards.
- **Picard `MarkIlluminaAdapters` and `SamToFastq`.** Adapter positions are written as a tag
  (`XT`) on reads kept in an unmapped BAM, and `SamToFastq --CLIPPING_ATTRIBUTE XT
  --CLIPPING_ACTION X` trims at that position when the FASTQ is written
  ([GATK documentation](https://gatk.broadinstitute.org/hc/en-us/articles/360036734151-SamToFastq-Picard)).
  One 3' position per read, no filter and no checksum.
- **Bit vectors for read subsets.** COMMET represents a filtered or subsampled read set as one bit
  per read of the original set ([Maillet et al., 2014](https://doi.org/10.1109/BIBM.2014.6999135)),
  the same idea as the keep bitfield in a readreplay mask.
- **Lists of read names**, applied with e.g. `seqkit grep`, are the usual stop-gap: one full name
  per read instead of one bit, no trimming and no check that the raw files are the right ones.
- **Compression.** Genozip co-compresses a BAM with the FASTQ files it came from
  ([Lan et al., 2023](https://doi.org/10.1101/2023.07.07.548069)), and reference-based FASTQ
  compressors store reads as differences to a genome. Both reduce redundancy but do not describe a
  cleaning step.
- **Host-removal tools** such as [Hostile](https://doi.org/10.1093/bioinformatics/btad728),
  [Deacon](https://doi.org/10.1101/2025.06.09.658732) and NCBI's
  [sra-human-scrubber](https://github.com/ncbi/sra-human-scrubber) write cleaned FASTQ files.
  They are complementary: their output can be turned into a mask with `readreplay derive`
  (see above).

## Author and contact

readreplay is developed by Till Robin Lesker ([@tillrobin](https://github.com/tillrobin)),
Department of Microbial Immune Regulation, Helmholtz Centre for Infection Research (HZI),
Braunschweig, Germany. Questions, bug reports and suggestions: please open an issue.

## Citation

If you use readreplay, please cite this repository (a `CITATION.cff` will follow with the first
release) and the tools it runs: Trimmomatic (Bolger et al., 2014), bowtie2 (Langmead & Salzberg,
2012) and, for the compatible mode, KneadData (bioBakery).

## Licence

MIT, see [LICENSE](LICENSE).
