# readreplay

**Keep raw reads, not cleaned copies.** readreplay records *how* paired-end reads were cleaned
(which pairs survived trimming and host removal, and how many bases were cut from each end) in a
small mask file, and rebuilds the cleaned reads from the raw reads whenever a tool needs them,
checked against checksums.

- **248 times less storage:** for 24 public human and mouse runs, the masks take 0.17 GB instead
  of 41.2 GB of gzipped cleaned reads.
- **No slowdown:** a MetaPhlAn run fed by `readreplay apply` took as long as one reading the
  stored cleaned reads: 161 s instead of 160 s in the least favourable run, within 4 % in all
  runs tested.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/overview_dark.svg">
  <img alt="Overview: once per sample, readreplay-clean turns the raw reads into a small mask; for every analysis, readreplay apply rebuilds the cleaned reads from the raw reads and the mask and streams them into the analysis" src="docs/figures/overview_light.svg">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/headline_dark.svg">
  <img alt="Left: storage of 24 public runs, 41.2 GB of gzipped cleaned reads versus 0.17 GB of masks. Right: MetaPhlAn run time in the least favourable run, 160 s with stored cleaned reads versus 161 s with readreplay apply" src="docs/figures/headline_light.svg">
</picture>

Why: in shotgun metagenomics the cleaned copy of every library is usually stored next to the raw
data, which roughly doubles storage, although it can be derived again. Running the cleaning
step again for every analysis is costly; *replaying* a recorded result is not (see
[Benchmarks](#benchmarks) for the measurements and a cost comparison).

- **Small.** About 0.2 to 1 byte per raw read pair (median 0.4 in 24 public runs), 100 to 660 times
  smaller than gzipped cleaned reads (see [Benchmarks](#benchmarks)).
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

### 4. Other read sets: host removed but untrimmed, or trimmed with host

A standard mask rebuilds one set of reads: trimmed and host removed. With `--extended`, the
first run also records what is needed for two more:

| `--reads` | Trimmed | Host removed | Contains | Typical use |
|---|---|---|---|---|
| `clean` (default) | yes | yes | pairs that passed trimming and host removal | profiling (MetaPhlAn, HUMAnN) |
| `dehosted` | no | yes | every raw pair not classed as host, at full length | archive submission (ENA/SRA) without human reads, assembly with your own trimming |
| `trimmed` | yes | no | every pair that passed trimming, host reads included | host read analyses, host removal against another reference |

```bash
readreplay-clean -1 R1.fastq.gz -2 R2.fastq.gz -x host_index -o sample.rrm -t 8 --extended

readreplay apply --reads dehosted -1 sample_dehosted_R1.fastq -2 sample_dehosted_R2.fastq \
    sample.rrm R1.fastq.gz R2.fastq.gz
readreplay apply --reads trimmed sample.rrm R1.fastq.gz R2.fastq.gz | ...
```

In a KneadData-style run, pairs that fail trimming are never aligned to the host. For the
`dehosted` set they must be, because they would otherwise be passed on unchecked. With
`--extended`, `readreplay-clean` therefore aligns these pairs at full length in a second, short
bowtie2 pass with the same options and index. As for the trimmed reads, a pair counts as host if
either mate aligns. Each set has its own checksums in the mask, and `readreplay verify` checks
all recorded sets in one pass.

`--extended` makes the mask larger: it stores which pairs passed trimming, which pairs are
host, and the trims of the host pairs. The clean set and its checksums are unchanged, and
readreplay 0.1.x reads extended masks as ordinary masks. Masks made with `derive` cannot
offer the extra sets, because the stored cleaned reads do not show which pairs were removed by
trimming and which as host. `--no-trim` still gives the clean pairs at full length, which
differs from `dehosted`: it leaves out the pairs that failed trimming.

### Inspect a mask

```bash
readreplay info sample.rrm      # JSON: counts, sizes, raw files, provenance
```

## Commands

| Command | Purpose |
|---|---|
| `readreplay-clean` | KneadData-compatible trimming and host removal, writes a mask, optionally emits reads |
| `readreplay apply` | rebuild cleaned pairs from mask and raw reads (interleaved, or `-1/-2`); `--reads` selects another recorded set |
| `readreplay verify` | `apply` without output for every recorded set, plus MD5 check of the raw files |
| `readreplay derive` | mask from raw reads and existing cleaned reads |
| `readreplay from-sam` | mask from a bowtie2 SAM of trimmed reads (used by `readreplay-clean`) |
| `readreplay add-host` | adds the host status of the pairs removed by trimming to an extended mask (used by `readreplay-clean --extended`) |
| `readreplay info` | describe a mask |
| `readreplay-bench` | measure readreplay on your own server and samples (see below) |

Run any command with `--help` for its options. Read names of the output can be KneadData style
(`name#0/1`, default), `plain` (`name/1`) or `core` (`name`) via `--names`.

## Benchmark on your own server and samples

`readreplay-bench` runs the whole comparison for one sample of yours: the first run, reading the
cleaned reads back from a stored gzipped file versus `readreplay apply`, optionally your own
analysis fed both ways and KneadData on the same input. It reports sizes, times and the number of
analyses per month above which keeping the cleaned reads would be cheaper than replaying them.

```bash
readreplay-bench -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -x /db/host_index -o bench_sample -t 16 \
    --analysis 'metaphlan --input_type fastq --nproc 16 --output_file {out}' \
    --kneaddata --storage-price 0.023 --cpu-price 0.0446
```

- `--analysis` takes any command that reads FASTQ from standard input; `{out}` is replaced by an
  output file per run. The outputs of both modes are compared (lines starting with `#` ignored).
- `--reps` sets the number of repeats (default 3, alternating between the two modes).
- Prices are per GB-month of storage and per vCPU-hour; the defaults are AWS list prices
  (see [Benchmarks](#benchmarks)). Use your provider's or your institute's prices.
- Results: `bench_sample/summary.txt` (readable), `results.tsv` and `timings.tsv`
  (wall-clock and CPU seconds per step). The cleaned reads written for the comparison are
  deleted at the end unless `--keep` is given.

Run it with the threads, storage and analysis you would use in production, and on a quiet node:
other jobs on the same machine change the timings.

## Nextflow pipeline

```bash
nextflow run tillrobin/readreplay -profile docker \
    --input samplesheet.csv --host_index /path/to/host_index --outdir results
```

`samplesheet.csv`: `sample,fastq_1,fastq_2`; several lanes per sample as several rows with the
same `sample`. Masks go to `results/masks/`, logs and statistics to `results/logs/`, and an
overview to `results/readreplay_summary.tsv`. Every mask is verified against the raw reads after
it has been written (`--verify false` to skip). With `--mode derive` and the extra columns
`clean_1,clean_2`, masks are made from existing cleaned reads instead. `--extended` records the
additional read sets `dehosted` and `trimmed` (mode clean only; see Quick start, step 4).

The container image (`ghcr.io/tillrobin/readreplay`) contains readreplay, bowtie2 and Trimmomatic.
To build it yourself: `docker build -f containers/Dockerfile -t ghcr.io/tillrobin/readreplay:0.2.0 .`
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
settings against T2T-CHM13 + HLA (human) or GRCm39 (mouse), each with 16 threads on the same
compute node. Per-run values: [`docs/benchmarks/public_runs.tsv`](docs/benchmarks/public_runs.tsv);
figures: [`docs/figures/make_figures.py`](docs/figures/make_figures.py).

### In practice: replaying does not slow an analysis down

The most unfavourable run of the evaluation is ERR2589083 (PRJEB26357, high host DNA): only 14 %
of the raw pairs survive cleaning, so the stored cleaned reads are small, while `readreplay apply`
still has to read all 2.0 million raw pairs. MetaPhlAn 4.2.2 (database vJan25, 16 threads) was
given the same cleaned reads in three ways:

- **stored:** MetaPhlAn opens the stored gzipped files itself (`metaphlan c1.fq.gz,c2.fq.gz`);
- **pipe:** the stored files are decompressed by a separate process (`pigz -dc … | metaphlan`);
- **replay:** `readreplay apply mask raw_R1 raw_R2 | metaphlan`.

The three PRJEB26357 runs and one typical PRJEB39223 run were measured on an otherwise idle node
(exclusive allocation), with the database, raw reads, masks and stored files on the node's local
SSD and read into the page cache before every run; three repeats per input, in rotating order.
Wall-clock / CPU time, means of three runs:

| Run | Pairs kept | stored | pipe | replay | Profiles |
|---|---|---|---|---|---|
| ERR2589083 (PRJEB26357) | 0.29 of 2.03 M (14 %) | 160 s / 521 s | 160 s / 520 s | 161 s / 518 s | identical |
| ERR2589082 (PRJEB26357) | 0.98 of 2.54 M (39 %) | 190 s / 1042 s | 192 s / 1053 s | 187 s / 1033 s | identical |
| ERR2589086 (PRJEB26357) | 2.39 of 3.11 M (77 %) | 257 s / 2150 s | 258 s / 2160 s | 253 s / 2103 s | identical |
| ERR4330026 (PRJEB39223) | 26.6 of 27.6 M (96 %) | 1030 s / 15226 s | 1035 s / 15347 s | 987 s / 14549 s | identical |

Repeats of the same input differed by 1.5 to 6 %, and the three ways differ by no more than that
(at most 4 %). Replaying the reads costs nothing measurable even in the least favourable run:
`apply` streams in parallel with the analysis and supplies reads faster than MetaPhlAn consumes
them. MetaPhlAn passes every read through one Python process (`read_fastx.py`), which also
decompresses a stored gzipped file itself; on an idle node this made no measurable difference
either. Per-run values: [`docs/benchmarks/metaphlan_overhead.tsv`](docs/benchmarks/metaphlan_overhead.tsv).

Measure on an otherwise idle machine: two earlier series of the same comparison on shared cluster
nodes gave differences of up to 20 % in either direction, and repeats that differed by up to
70 %. [`readreplay-bench`](#benchmark-on-your-own-server-and-samples) repeats each measurement
(`--reps`) so that such noise becomes visible.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/metaphlan_overhead_dark.svg">
  <img alt="Change of MetaPhlAn run time when the cleaned reads are decompressed by a separate process or replayed by readreplay apply, relative to MetaPhlAn reading the stored gzipped files itself, for four public runs" src="docs/figures/metaphlan_overhead_light.svg">
</picture>

*Change of the MetaPhlAn run time relative to MetaPhlAn reading the stored gzipped files itself;
negative values mean faster. Means of three runs on an idle node; runs ordered by the share of
pairs kept.*

### Cost: when would keeping the cleaned reads pay off?

Keeping cleaned reads saves the replay at each analysis but costs storage every month. With AWS
list prices (us-east-1, on-demand, checked December 2026: [S3 Standard](https://aws.amazon.com/s3/pricing/)
USD 0.023 per GB-month; [EC2 c7i.4xlarge](https://aws.amazon.com/ec2/pricing/on-demand/), 16 vCPU,
USD 0.714 per hour, i.e. USD 0.045 per vCPU-hour), the break-even point per sample is

```
analyses per month = (GB of gzipped cleaned reads x 0.023) / (extra CPU seconds per replay / 3600 x 0.045)
```

where the extra CPU time is `readreplay apply` minus decompressing the stored file (figure
"Replay cost" below; this ignores that the difference disappeared within the MetaPhlAn run above, so
it favours storing).

- **Worst case, ERR2589083:** 71 MB of gzipped cleaned reads cost USD 0.0016 per month; a replay
  costs 6.3 extra CPU seconds, USD 0.00008. Storing pays off only if this sample is analysed
  **more than 21 times a month** (about 250 times a year).
- **All 24 runs:** median 210 analyses per month, range 21 to 666.
- **S3 Standard-Infrequent Access** is cheaper to store (USD 0.0125 per GB-month) but charges
  USD 0.01 per GB retrieved; reading the stored file once then costs more than replaying it, so
  storing never pays off there.
- **Storage itself:** for the 24 runs, the gzipped cleaned reads take 41.2 GB on top of 56.0 GB of
  raw reads (+74 %); the masks take 0.17 GB. Each TB of cleaned reads not kept saves about
  USD 280 a year in S3 Standard.

Prices differ between regions, providers and institutional storage; the formula and the per-run
values in [`docs/benchmarks/public_runs.tsv`](docs/benchmarks/public_runs.tsv) allow the
calculation with other prices.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/break_even_dark.svg">
  <img alt="For each of 24 public runs, the number of analyses per month above which storing the gzipped cleaned reads is cheaper than replaying them" src="docs/figures/break_even_light.svg">
</picture>

*Number of analyses per month above which storing the gzipped cleaned reads in S3 Standard
would be cheaper than replaying them, per run (logarithmic axis).*

### Details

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

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/evaluation_dark.svg">
  <img alt="Bar charts for 24 public runs: share of read pairs kept, mask size in bytes per raw pair, and size of the gzipped cleaned reads relative to the mask" src="docs/figures/evaluation_light.svg">
</picture>

*Per run: share of read pairs kept after trimming and host removal, mask size, and how much larger
the gzipped cleaned reads are than the mask. Dashed lines: median of all 24 runs.*

#### Run time of the first run, paired by run

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/runtime_paired_dark.svg">
  <img alt="Paired comparison of wall-clock and CPU time of KneadData and readreplay-clean for each of 24 public runs" src="docs/figures/runtime_paired_light.svg">
</picture>

*Each line joins KneadData (square) and `readreplay-clean` (circle) for the same run; logarithmic
axes. Right of each panel: wall-clock speed-up (KneadData / readreplay) and CPU-time ratio
(readreplay / KneadData). The time KneadData needs to prepare its input is not included.*

- **First run:** `readreplay-clean` was 3.1 times faster than KneadData in wall-clock time
  (median of 24 runs, range 1.1 to 5.0) at similar CPU time (median ratio 1.04, range 0.66 to
  1.67), and wrote no intermediate files.
- **Replay:** `readreplay apply` needed 19–46 CPU seconds per 10 million raw pairs, a median of
  1.6 times as long as decompressing stored gzipped cleaned reads, which then no longer need to be
  kept. The ratio is highest when few pairs survive (PRJEB26357), because `apply` always reads
  all raw reads.

#### Replay cost, paired by run

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/replay_cost_dark.svg">
  <img alt="Paired comparison of CPU time per 10 million raw pairs: reading stored gzipped cleaned reads versus readreplay apply, for 24 public runs" src="docs/figures/replay_cost_light.svg">
</picture>

*CPU time per 10 million raw read pairs to obtain the cleaned reads: reading stored gzipped cleaned
reads (square) or rebuilding them with `readreplay apply` from the raw reads and the mask
(circle).*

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
