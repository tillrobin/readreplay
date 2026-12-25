<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/logo/readreplay_logo_dark.svg">
    <img alt="readreplay" src="docs/logo/readreplay_logo_light.svg" height="76">
  </picture>
</h1>

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25375289.svg)](https://doi.org/10.5281/zenodo.25375289)
[![Release](https://img.shields.io/github/v/release/tillrobin/readreplay)](https://github.com/tillrobin/readreplay/releases/latest)
[![Licence: MIT](https://img.shields.io/badge/licence-MIT-blue)](LICENSE)

**Keep raw reads, not cleaned copies.** readreplay records how sequencing reads were cleaned
(trimming and host removal) in a small file, the *mask*. It rebuilds the cleaned reads from the raw
reads whenever a tool needs them, and checks them against checksums. It works with Illumina read
pairs, Illumina single-end reads, Nanopore reads and PacBio HiFi reads.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/flow_dark.svg">
  <img alt="Original reads, kept as they are, go through readreplay, which rebuilds the cleaned reads from a tiny mask, into any bioinformatics software such as MetaPhlAn, HUMAnN or an assembler" src="docs/figures/flow_light.svg">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/headline_dark.svg">
  <img alt="Left: storage of 24 public runs, 40.7 GB of gzipped cleaned reads versus 0.16 GB of masks. Right: MetaPhlAn run time in the least favourable run, 151 s with stored cleaned reads versus 152 s with readreplay apply" src="docs/figures/headline_light.svg">
</picture>

- **260 times less storage:** 0.16 GB of masks instead of 40.7 GB of gzipped cleaned reads for
  24 public human and mouse runs (read pairs).
- **No slowdown of the analysis:** MetaPhlAn fed by `readreplay apply` ran as fast as from the
  stored cleaned reads: 152 s instead of 151 s in the least favourable of four runs, within 3 % in all.
- **A fast first run:** the first cleaning was a median 2.5 times faster than KneadData in 24 runs;
  three runs with much host DNA took 3 to 21 % longer.
- **Reads without host, untrimmed,** from the same mask (every pair that the recorded workflow did
  not class as host), for your own trimming or as a step towards archive submission ([step 4](#4-host-removed-but-not-trimmed)).

Shotgun metagenomics usually keeps a cleaned copy of every library next to the raw data: 73 % more
storage in these 24 runs. Running the cleaning again for every analysis is costly; *replaying* a
recorded result is not.

- **Exact.** Every replayed read equals the cleaned read, base for base and quality for quality; the
  order is that of the raw reads. Each replay is checked against checksums in the mask, so wrong,
  swapped or altered raw files are rejected.
- **KneadData-compatible.** For Illumina reads, `readreplay-clean` performs the same trimming and
  host removal as KneadData 0.12; masks can also be made from existing KneadData, Hostile or
  Deacon output.
- **Long reads.** Host reads are removed with minimap2, as Hostile does it; Nanopore reads are first
  filtered by length and quality with chopper ([step 6](#6-long-reads-nanopore-and-pacbio-hifi)).
- **Streaming and self-describing.** No temporary FASTQ files. The mask stores size and MD5 of
  the raw files, the trimming or filter settings, the host index and the tool versions.

Developed at the Department of Microbial Immune Regulation, Helmholtz Centre for Infection
Research (HZI), Braunschweig, Germany (see [Author and contact](#author-and-contact)).

## Workflow

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/overview_dark.svg">
  <img alt="Workflow: once per sample, readreplay-clean turns the raw reads (Illumina, Nanopore or HiFi) into a small mask, or readreplay derive makes the mask from reads cleaned before (KneadData, Hostile, Deacon) and the raw reads; for every analysis, readreplay apply rebuilds from the raw reads and the mask either the cleaned reads (trimmed, host removed; default) or, with --reads dehosted, the host-free reads (untrimmed, host removed)" src="docs/figures/overview_light.svg">
</picture>

- **Once per sample,** `readreplay-clean` trims the raw reads and removes host reads, as KneadData
  does (long reads: as chopper and Hostile do), and writes only the mask
  ([step 1](#1-first-run-clean-and-record)).
- **Or from existing output:** reads cleaned earlier by KneadData, Hostile or Deacon are turned
  into a mask by `readreplay derive`. After `readreplay verify`, the cleaned files are no longer
  needed ([step 3](#3-existing-kneaddata-output--mask)).
- **For every analysis,** `readreplay apply` rebuilds the cleaned reads from the raw reads and the
  mask and streams them into the analysis ([step 2](#2-later-analyses-replay)). With
  `--reads dehosted` it gives the host-free reads before trimming instead
  ([step 4](#4-host-removed-but-not-trimmed)).

## Installation

**Ready-made binary** (Linux x86_64, statically linked, no compiler needed). The tools it runs come
from Bioconda: bowtie2 and Trimmomatic for Illumina reads, minimap2 and chopper for long reads.

```bash
conda create -n readreplay -c conda-forge -c bioconda bowtie2 trimmomatic minimap2 chopper pigz python
conda activate readreplay
v=v0.3.0
curl -L --remote-name-all https://github.com/tillrobin/readreplay/releases/download/$v/readreplay-$v-linux-x86_64.tar.gz{,.sha256}
sha256sum -c readreplay-$v-linux-x86_64.tar.gz.sha256
tar xzf readreplay-$v-linux-x86_64.tar.gz
cp readreplay-$v-linux-x86_64/bin/* "$CONDA_PREFIX/bin/"
readreplay version
```

The archive holds `readreplay`, `readreplay-clean` and `readreplay-bench`. Without conda, install
the tools in another way and copy the three files to a folder in your `PATH`. Replaying needs only
`readreplay` itself.

**From source** (needs a C compiler and zlib, and the same tools as above):

```bash
git clone https://github.com/tillrobin/readreplay.git
cd readreplay
make            # builds ./readreplay (make static: a statically linked binary)
make test       # on synthetic data; tests of tools that are not installed are skipped
make install PREFIX=$CONDA_PREFIX     # or $HOME/.local without conda
```

Decompression is the largest cost of `apply`. The release binary and the container use Intel's ISA-L
for it; a build from source uses zlib unless told otherwise: `make static ISAL=DIR` takes ISA-L
installed in `DIR` (`containers/build-isal.sh DIR` builds a checked release of it), and
`make static ZLIB=DIR` another zlib such as zlib-ng. The reads are the same with
each, and both check the CRC-32 and length of every gzip member. In rare cases ISA-L accepts a
damaged file whose data are still intact and which zlib refuses (1 of about 5,400 single-bit flips
in a test). `readreplay selftest` shows which library is in use.

**Container:** `ghcr.io/tillrobin/readreplay` holds readreplay and all tools it runs (recipe in
[`containers/`](containers/)); the [Nextflow pipeline](#nextflow-pipeline) uses it.

**Try it in two minutes.** With the tools installed, the demo makes 20,000 synthetic read pairs,
runs the first cleaning, replays the cleaned reads, writes the host-free set and shows that a
changed raw file is refused (about 15 s on two threads):

```bash
bash examples/demo.sh      # from a clone or the unpacked release archive; works in ./readreplay-demo
```

## Quick start

`readreplay-clean` makes the mask, `readreplay apply` rebuilds the cleaned reads. Only the input
differs between read types:

| Reads | `readreplay-clean` | Host index `-x` | `readreplay apply` | See |
|---|---|---|---|---|
| Illumina, pairs | `-1 R1 -2 R2` | bowtie2 | `MASK R1 R2` | [step 1](#1-first-run-clean-and-record) |
| Illumina, single-end | `-U READS` | bowtie2 | `MASK READS` | [step 5](#5-single-end-reads) |
| Nanopore | `--ont -U READS` | minimap2, `map-ont` | `--names raw MASK READS` | [step 6](#6-long-reads-nanopore-and-pacbio-hifi) |
| PacBio HiFi | `--hifi -U READS` | minimap2, `map-hifi` | `--names raw MASK READS` | [step 6](#6-long-reads-nanopore-and-pacbio-hifi) |

Raw reads are FASTQ files, gzipped or not. Steps 1 to 4 show read pairs.

### 1. First run: clean and record

```bash
bowtie2-build host.fa host_index      # once per host genome (or use a ready-made index)

readreplay-clean -1 R1.fastq.gz -2 R2.fastq.gz \
    -x host_index -o sample.rrm -t 8
```

`host.fa` is the genome of the host, for example human T2T-CHM13 (the benchmarks below add the HLA
sequences, as Hostile's human index does) or mouse GRCm39 from NCBI or Ensembl. A bowtie2 index you
already use for KneadData works as it is.

This runs Trimmomatic and bowtie2 with KneadData's defaults and writes only `sample.rrm` and the
two tools' logs. To profile in the same pass, emit the cleaned pairs as well:

```bash
set -o pipefail      # so that a failed readreplay-clean makes the whole line fail
readreplay-clean -1 R1.fastq.gz -2 R2.fastq.gz -x host_index -o sample.rrm -t 8 --emit - \
  | metaphlan --input_type fastq --nproc 8 -o sample_profile.tsv
```

If any part of the line fails, discard the profile: the tool behind the pipe may have received only
part of the reads. `pipefail` makes the line report the failure; it does not stop a script by itself
(`set -e` does). When `readreplay-clean` itself fails, it writes no mask. When only the tool behind
the pipe fails, the mask may be complete and valid: check it with `readreplay verify`.

**Keep the raw files.** A mask is worthless without the raw reads it was made from: back them up,
and do not rename reads or recompress the files carelessly (`verify` compares sizes and MD5).

Several lanes per sample: `-1 'L001_R1.fastq.gz;L002_R1.fastq.gz' -2 'L001_R2.fastq.gz;L002_R2.fastq.gz'`.

### 2. Later analyses: replay

```bash
set -o pipefail
# straight into a tool that reads from standard input (pairs interleaved)
readreplay apply sample.rrm R1.fastq.gz R2.fastq.gz | metaphlan --input_type fastq ...
readreplay apply sample.rrm R1.fastq.gz R2.fastq.gz | bowtie2 -x genome --interleaved - ...

# as files, for tools that need them (R1 and R2 separately, or input read more than once);
# delete them after the analysis
readreplay apply -o cleaned.fastq sample.rrm R1.fastq.gz R2.fastq.gz
readreplay apply -1 cleaned_R1.fastq -2 cleaned_R2.fastq sample.rrm R1.fastq.gz R2.fastq.gz
```

`apply` checks every raw read (name, length, bases, qualities) and the replayed reads against
checksums in the mask and exits non-zero if they differ. A pipeline that checks exit codes
(`set -o pipefail`, Nextflow, Snakemake) then stops, but a tool fed through a pipe has already
received reads by then: treat its result as valid only once `apply` has ended with 0. Masks written
before 0.3.0 lack the checksum of the raw reads; for them `readreplay verify` or `apply --md5` gives
the full check.

### 3. Existing KneadData output → mask

```bash
readreplay derive -o sample.rrm R1.fastq.gz R2.fastq.gz \
    sample_kneaddata_paired_1.fastq sample_kneaddata_paired_2.fastq
readreplay verify sample.rrm R1.fastq.gz R2.fastq.gz   # checksums + MD5 of the raw files
```

The cleaned files may be in any order, and reads may have been trimmed at either end. Delete them
only after `verify` has ended with exit code 0. `verify` checks the mask against the raw files; it
does not open the cleaned files again. `derive` itself fails if a cleaned read is not found in the
raw reads; if you want a second, independent comparison before deleting, replay with `apply` and
compare the reads with the cleaned files (after sorting; names as described under `--names`). Output of KneadData 0.12.0 from headers with a space
(Casava, ENA) needs `derive --name-style kneaddata`. Other tools:
see [Masks from other host-removal tools](#masks-from-other-host-removal-tools).

### 4. Host removed, but not trimmed

Submission to ENA or SRA, or a different trimming before an assembly, needs reads that are free of
host reads but untrimmed. Trimming again is cheap; removing the host again is not. So the mask also
records which removed pairs are host, and `apply` can write every other raw pair at full length:

```bash
readreplay apply --reads dehosted -1 sample_dehosted_R1.fastq -2 sample_dehosted_R2.fastq \
    sample.rrm R1.fastq.gz R2.fastq.gz
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/dehosted_storage_dark.svg">
  <img alt="Host-free, untrimmed reads of 3 public runs: 7.4 GB as gzipped files versus 0.24 MB added to the masks" src="docs/figures/dehosted_storage_light.svg" width="50%">
</picture>

Pairs that fail trimming are never aligned to the host in a KneadData-style run, yet they can hold
host reads: 7,572, 21,453 and 45,093 of them did in the three runs below. `readreplay-clean`
therefore aligns them untrimmed in the same bowtie2 run as the trimmed pairs; a pair counts as host
if either mate aligns. The cleaned reads stay exactly as before.

"Host-free" means here: not classed as host by this workflow. A kept pair was classed from its
trimmed reads and is written at full length. The set is no independent screen for human DNA and no
clearance to submit data from human samples; follow the rules of your study and of the archive.

The extra alignment time grows with the share of pairs that fail trimming:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/dehosted_time_dark.svg">
  <img alt="First-run time without and with the host-free read set: ERR4330034 415 s versus 436 s (+5 %), SRR3992975 273 s versus 324 s (+19 %), SRR10078202 199 s versus 223 s (+12 %)" src="docs/figures/dehosted_time_light.svg">
</picture>

The masks grow by 0.26 %, 0.53 % and 4.3 % (mouse, more host reads). If you will never need the
host-free reads, switch the record off:

```bash
readreplay-clean ... --no-dehosted          # Nextflow: --dehosted false
```

`readreplay apply --no-trim` then still gives the cleaned pairs at full length, without the pairs
that failed trimming. Masks from readreplay 0.1, from `derive` or made with `--no-dehosted` offer
the cleaned reads only. Times and sizes were measured with readreplay 0.2.0 (16 threads, exclusive
node, two runs each):
[`dehosted_overhead.tsv`](docs/benchmarks/dehosted_overhead.tsv),
[`dehosted_checks.tsv`](docs/benchmarks/dehosted_checks.tsv),
[`dehosted_gz_sizes.tsv`](docs/benchmarks/dehosted_gz_sizes.tsv).

### 5. Single-end reads

Give the reads as `-U` to `readreplay-clean`, and one raw input instead of two to all other commands:

```bash
readreplay-clean -U sample.fastq.gz -x host_index -o sample.rrm -t 8
readreplay apply -o cleaned.fastq sample.rrm sample.fastq.gz
readreplay verify sample.rrm sample.fastq.gz
readreplay derive -o derived.rrm sample.fastq.gz cleaned.fastq   # or: mask from existing cleaned reads
```

Settings and output are those of `kneaddata --unpaired` (checked in the test suite).
`--reads dehosted` works as for pairs.

### 6. Long reads: Nanopore and PacBio HiFi

Build the minimap2 index of the host once, with the preset of your platform. `-U` takes one file,
several files joined by `;`, or a folder such as `fastq_pass/barcode01`:

```bash
minimap2 -x map-ont  -d host.map-ont.mmi  host.fa      # Nanopore
minimap2 -x map-hifi -d host.map-hifi.mmi host.fa      # PacBio HiFi

readreplay-clean --ont  -U fastq_pass/barcode01 -x host.map-ont.mmi -o barcode01.rrm -t 8
readreplay-clean --hifi -U sample.hifi_reads.fastq.gz -x host.map-hifi.mmi -o sample.rrm -t 8

readreplay apply --names raw -o cleaned.fastq barcode01.rrm fastq_pass/barcode01
```

- **Read filter.** `--ont` runs `chopper -l 1000 -q 10` (minimum length and mean quality); `--hifi`
  has no read filter. `--min-length` and `--min-quality` change this, 0 switches a limit off. Reads
  are kept or removed whole, never trimmed.
- **Host removal** as in Hostile: `minimap2 -a --secondary=no`, and a read is removed if its primary
  alignment is mapped. `--hifi` adds `-x map-hifi`; `--minimap2-options` passes further options.
- **Folders** (also for Illumina reads, R1 and R2 in separate folders) are read in natural order
  (`run_2` before `run_10`). `apply` and `verify` use only the files the mask records.
- **Names.** `--names raw` keeps the whole header line, including Nanopore's `runid=`. Without it,
  `apply` writes KneadData-style names for long reads too.
- **`--no-dehosted`** saves time when many reads fail the filter: otherwise those are aligned as
  well, for the host-free set.

On five Nanopore runs and one PacBio HiFi run of mouse gut (public data), the cleaned and the
host-free reads were identical to chopper + Hostile 2.0.2 (Nanopore) and minimap2 + samtools (HiFi).
The masks took 4 to 262 KB. Gzipped cleaned Nanopore reads were 85 to about 40,000 times larger
than the mask, depending on how many reads are kept.

**Limits.** A mask holds one piece per raw read, so reads split during cleaning cannot be recorded;
`derive` then stops with an error. Input is FASTQ, not BAM, so methylation tags of a BAM are not
kept. Masks of single-end and long reads need readreplay 0.3.0 or later; older versions refuse them.

### Inspect a mask

```bash
readreplay info sample.rrm      # JSON: counts, sizes, raw files, provenance
```

## Commands

| Command | Purpose |
|---|---|
| `readreplay-clean` | trimming and host removal, KneadData-compatible or for long reads; writes a mask, optionally emits reads |
| `readreplay apply` | rebuild the cleaned reads (pairs interleaved, or `-1/-2`); `--reads dehosted` for host-free untrimmed reads |
| `readreplay verify` | `apply` without output, for every recorded read set, plus MD5 check of the raw files |
| `readreplay derive` | mask from raw reads and existing cleaned reads |
| `readreplay info` | describe a mask (JSON) |
| `readreplay selftest` | check the build: checksum code, decompression library |
| `readreplay-bench` | measure readreplay on your own server and samples (paired-end) |
| `readreplay from-sam`, `join-trimmed` | internal steps of `readreplay-clean` |

Run any command with `--help` for its options. Read names in the output: KneadData style
(`name#0/1`, default), `plain` (`name/1`), `core` (`name`) or `raw` (the raw header line), via
`--names`.

## Nextflow pipeline

```bash
nextflow run tillrobin/readreplay -profile docker \
    --input samplesheet.csv --host_index /path/to/host_index --outdir results
```

`samplesheet.csv`: `sample,fastq_1,fastq_2`, one row per lane; `--host_index` is the bowtie2 index
prefix. Masks go to `results/masks/`, logs to `results/logs/`, an overview to
`results/readreplay_summary.tsv`. Every mask is verified after writing (`--verify false` to skip).
`--mode derive` with the columns `clean_1,clean_2` makes masks from existing cleaned reads;
`--dehosted false` leaves out the host-free record. `--help` lists all parameters.

Single-end and long reads in the same samplesheet: leave `fastq_2` empty for single reads, and add
a column `platform` (`illumina`, the default, `ont` or `hifi`). `fastq_1` may also be a folder, such
as `fastq_pass/barcode01`. Long reads need the host genome as `--host_fasta` (the minimap2 index for
each preset is built once) or ready indexes as `--host_mmi_ont`/`--host_mmi_hifi`:

```csv
sample,fastq_1,fastq_2,platform
mouse1,mouse1_R1.fastq.gz,mouse1_R2.fastq.gz,
mouse2,mouse2_single.fastq.gz,,
mouse3,run1/fastq_pass/barcode03,,ont
mouse4,mouse4.hifi_reads.fastq.gz,,hifi
```

The default container image, `ghcr.io/tillrobin/readreplay:0.3.0`, contains readreplay and all tools it
runs. To use an image of your own, build it with
`docker build -f containers/Dockerfile -t readreplay:0.3.0 .` and add `--container readreplay:0.3.0`.
With `-profile conda`, the tools come from Bioconda and readreplay itself must be in `PATH` (see
[Installation](#installation)).

## Compatibility with KneadData

`readreplay-clean` reproduces KneadData 0.12 with `--bypass-trf`. With KneadData 0.12.4, the
current Bioconda version, the paired output is byte-identical apart from order, read names
included, for Casava 1.8, ENA-style and plain headers (checked in the test suite).

Two header styles are exceptions. bowtie2 draws its random choices from the read name, and
readreplay always aligns `name#0/1` and `name#0/2`. KneadData aligns another name when the headers
already end in `/1` and `/2` (all versions), and, in 0.12.0 only, when they contain a space (it
becomes `.`; 0.12.1 and later keep the first word, as readreplay does). A few reads at the limit of
being aligned to the host can then be classed differently. With headers cut to the first word, as
for the benchmarks below, KneadData 0.12.0 gave the identical reads, sequences and qualities in all
24 runs. Settings:

- Trimmomatic `PE -phred33` with `MINLEN:60 ILLUMINACLIP:NexteraPE-PE.fa:2:30:10:8:TRUE
  SLIDINGWINDOW:4:20 MINLEN:<50 % of the first read length>` (`--sequencer-source` as in KneadData).
- bowtie2 `--very-sensitive-local --phred33`, all mates aligned as single-end reads; a pair is
  removed if either mate aligns ("strict" mode).

Deliberate differences:

- Pairs are written in raw-read order.
- Reads are paired by the first word of the name. KneadData 0.12.0 turned the space in Casava 1.8
  headers (`@name 1:N:0:ACGT`, as written by bcl2fastq) into `.`, so R1 and R2 no longer matched
  and **all reads ended up as orphans**; KneadData 0.12.1 and later pair them correctly, as
  readreplay always has.
- Unpaired survivors (orphans) are not recorded; tandem-repeat removal (TRF) is not supported.

Use the same Trimmomatic version wherever two first runs have to agree exactly: 0.42 cut 8 of 840,000
reads at another position than 0.39 in our test. Finished masks are not affected, because they store
the cuts. Trimmomatic 0.42 needs Java 25.

## Masks from other host-removal tools

`readreplay derive` works with any tool that keeps or drops whole reads or read pairs and at most
trims bases at either end, as long as the original read names are kept. The test suite checks two
host-removal tools on synthetic data:

| Tool | Tested version | Replay equals tool output | Note |
|---|---|---|---|
| [Hostile](https://github.com/bede/hostile) | 2.0.2 | yes | not with `--rename` |
| [Deacon](https://github.com/bede/deacon) | 0.20.0 | yes | not with `--rename` |

With renamed reads (`--rename`), `derive` stops with an error and writes no mask. Tools that
change bases (masking with `N`, correcting overlapping mates) cannot be represented by a mask. Long
reads work too, e.g. those cleaned by chopper and Hostile with minimap2:
`readreplay derive -o barcode01.rrm fastq_pass/barcode01 cleaned.fastq.gz`.

## How it works

1. Raw pairs are renamed in a stream (`name#0/1`, `name#0/2`) and piped into Trimmomatic.
2. The trimmed pairs, and untrimmed the pairs the trimmer removed (`name#Q/1`), are interleaved and
   aligned with `bowtie2 -U - --reorder`, so the SAM output comes back in raw order.
3. `readreplay from-sam` walks the raw reads and the SAM in parallel, compares every cleaned read
   with its raw read byte by byte, and records whether each pair was kept, host or neither, and
   where each cleaned read sits within its raw read.
4. The mask holds a bit per raw pair, the trimmed lengths and a host bit per removed pair,
   compressed with zlib, plus checksums of both read sets. Format: [`docs/format.md`](docs/format.md).

Single-end reads take the same path as one stream. For long reads, chopper replaces Trimmomatic and
minimap2 replaces bowtie2; chopper runs on one thread, which keeps the raw order.

## Benchmarks

Public paired-end runs as served by ENA (MD5-checked), human stool and mouse gut, not host-filtered
before upload except where noted. KneadData 0.12.0 (`--bypass-trf`) and `readreplay-clean` ran with
the same Trimmomatic 0.39 and bowtie2 2.5.1 settings against T2T-CHM13 + HLA (human) or GRCm39
(mouse), each with 16 threads on the same node.

All times were measured with readreplay 0.3.0 and its defaults (host-free set recorded) on
an exclusive node (AMD EPYC 7702P, local SSD; mean of 2 repeats for the first run, of 3 otherwise).
For KneadData the headers were cut to the first word beforehand; that step is not timed. "Reading the
stored files" there means `pigz -p 1 -dc` of the gzipped cleaned R1 and R2. Per-run values:
[`docs/benchmarks/public_runs.tsv`](docs/benchmarks/public_runs.tsv); figures:
[`docs/figures/make_figures.py`](docs/figures/make_figures.py).

### Replaying does not slow an analysis down

In the least favourable run, ERR2589083 (high host DNA), only 14 % of the raw pairs survive
cleaning: the stored cleaned reads are small, while `readreplay apply` still reads all 2.0 million
raw pairs. MetaPhlAn 4.2.2 (vJan25, 16 threads) was given the same cleaned reads three ways:
**stored** (MetaPhlAn opens the gzipped files), **pipe** (`pigz -dc … | metaphlan`) and **replay**
(`readreplay apply … | metaphlan`). Exclusive node, all files on local SSD and in the page cache,
three repeats in rotating order; wall-clock / CPU time:

| Run | Pairs kept | stored | pipe | replay | Profiles |
|---|---|---|---|---|---|
| ERR2589083 (PRJEB26357) | 0.29 of 2.03 M (14 %) | 151 s / 488 s | 152 s / 490 s | 152 s / 487 s | identical |
| ERR2589082 (PRJEB26357) | 0.98 of 2.54 M (39 %) | 178 s / 935 s | 178 s / 939 s | 177 s / 923 s | identical |
| ERR2589086 (PRJEB26357) | 2.39 of 3.11 M (77 %) | 237 s / 1933 s | 236 s / 1945 s | 235 s / 1886 s | identical |
| ERR4330026 (PRJEB39223) | 26.6 of 27.6 M (96 %) | 921 s / 13466 s | 927 s / 13655 s | 894 s / 13079 s | identical |

Compared with the stored files, the wall-clock time changed by -2.9 to +0.9 % with replay (pipe:
-0.2 to +0.6 %); repeats of one way differed by 0.4 to 2.4 %. `apply` streams in parallel and
supplies reads faster than MetaPhlAn consumes them ([`metaphlan_overhead.tsv`](docs/benchmarks/metaphlan_overhead.tsv)). On shared nodes the same
comparison varied by up to 20 % between ways and 70 % between repeats, so measure on an idle
machine.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/metaphlan_overhead_dark.svg">
  <img alt="Change of MetaPhlAn run time when the cleaned reads are decompressed by a separate process or replayed by readreplay apply, relative to MetaPhlAn reading the stored gzipped files itself, for four public runs" src="docs/figures/metaphlan_overhead_light.svg">
</picture>

*MetaPhlAn run time relative to reading the stored gzipped files; negative means faster. Means of
three runs; runs ordered by the share of pairs kept.*

### Cost: when would keeping the cleaned reads pay off?

Keeping cleaned reads costs storage every month. It saves money only if reading the stored files
takes less CPU time than replaying them, and only if that happens often enough. With AWS list
prices (us-east-1, on-demand, December 2026: [S3 Standard](https://aws.amazon.com/s3/pricing/) USD 0.023
per GB-month; [EC2 c7i.4xlarge](https://aws.amazon.com/ec2/pricing/on-demand/), USD 0.0446
per vCPU-hour), the break-even point per sample is

```
analyses per month = (GB of gzipped cleaned reads x 0.023) / (extra CPU seconds per replay / 3600 x 0.0446)
```

with the extra CPU time of `readreplay apply` over reading the stored files (figure "Replay cost"
below). Without extra CPU time, storing never pays off:

| 24 runs | `apply` with ISA-L (release binary, container) | `apply` with zlib (default from source) |
|---|---|---|
| CPU time relative to reading the stored files, median (range) | 0.70 (0.55 to 3.55) | 1.24 (1.00 to 7.27) |
| Storing never pays off | 21 runs | no run |
| Break-even of the other runs, analyses per month | 54, 357 and 402 | 22 upwards (median 494) |

- **Worst case, ERR2589083** (14 % of the pairs kept): 71 MB of cleaned reads cost USD 0.0016 per
  month. A replay takes 2.5 extra CPU seconds with ISA-L (USD 0.00003) and 6.0 with zlib (USD
  0.00007). Storing pays off only above **54 analyses a month** (zlib: 22).
- **Same library on both sides?** pigz decompresses with zlib. A reader with ISA-L would read the stored
  files faster too, so the zlib column is the like-for-like comparison.
- **S3 Standard-Infrequent Access** charges USD 0.01 per GB retrieved; reading the stored file once
  then costs more than replaying it.
- **Storage:** the gzipped cleaned reads add 40.7 GB to 56.0 GB of raw reads (+73 %); each TB not
  kept saves about USD 280 a year in S3 Standard.

Other prices: use the formula with the per-run values in
[`public_runs.tsv`](docs/benchmarks/public_runs.tsv), or measure with `readreplay-bench` (below).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/break_even_dark.svg">
  <img alt="For each of 24 public runs, the number of analyses per month above which storing the gzipped cleaned reads is cheaper than replaying them, with ISA-L and with zlib; with ISA-L storing never pays off in 21 runs" src="docs/figures/break_even_light.svg">
</picture>

*Analyses per month above which storing the gzipped cleaned reads in S3 Standard would be cheaper
than replaying them, per run (logarithmic axis). "Never": a replay takes no more CPU time than reading
the stored files.*

### Details

| Data set | Runs | Pairs kept | Identical to KneadData | Mask, bytes per raw pair | gzip cleaned reads / mask |
|---|---|---|---|---|---|
| Human stool, NovaSeq 2x151 (PRJEB39223) | 5 | 96 % | yes | 0.27 | 453x |
| Human stool, HiSeq 4000 2x150 (PRJNA328899) | 5 | 87 % | yes | 0.71 | 143x |
| Human stool, high host DNA, HiSeq 2500 2x251 (PRJEB26357) | 3 | 39 % | yes | 0.66 | 142x |
| Human stool, host-depleted before upload (PRJNA339914) | 3 | 96 % | yes | 0.29 | 473x |
| Mouse gut, NovaSeq 2x150 (PRJEB31298) | 2 | 75 % | yes | 0.31 | 310x |
| Mouse gut, HiSeq 2x150 (PRJNA549182) | 2 | 87 % | yes | 0.38 | 312x |
| Mouse gut, NextSeq 2x151 (PRJEB30924) | 2 | 65 % | yes | 0.75 | 132x |
| Mouse gut, high host DNA (PRJEB39465) | 2 | 52 % | yes | 0.57 | 127x |

Medians per data set. "Identical": same reads, sequences and qualities in each mate, compared after
sorting. Masks derived from the KneadData output (`derive`) record the same kept pairs and trimming as those
of `readreplay-clean`. The mask sizes in this table and in the storage figures are those of the
`derive` masks, which hold the clean set only; the host-free record of `readreplay-clean` adds
0.26 to 4.3 % (step 4).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/evaluation_dark.svg">
  <img alt="Bar charts for 24 public runs: share of read pairs kept, mask size in bytes per raw pair, and size of the gzipped cleaned reads relative to the mask" src="docs/figures/evaluation_light.svg">
</picture>

*Per run: pairs kept, mask size, and how much larger the gzipped cleaned reads are than the mask.
Dashed lines: median of all 24 runs.*

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/runtime_paired_dark.svg">
  <img alt="Paired comparison of wall-clock and CPU time of KneadData and readreplay-clean for each of 24 public runs" src="docs/figures/runtime_paired_light.svg">
</picture>

*First run: KneadData (square) and `readreplay-clean` (circle) for the same run, logarithmic axes.
Both with 16 threads on an exclusive node, mean of two runs, readreplay 0.3.0 with its defaults.
`readreplay-clean` was 2.5 times faster
in wall-clock time (median; range 0.8 to 2.8) and used somewhat more CPU time (median ratio 1.12,
range 0.99 to 1.67); it wrote no intermediate files. Where at least 80 % of the pairs survive it was
2.0 to 2.8 times faster. With much host DNA the gain shrinks, and in three runs with 14 to 41 % of
the pairs kept it took 3 to 21 % longer, because it also aligns the untrimmed reads for the host-free
set (`--no-dehosted` skips that). KneadData's input preparation is not included.*

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/replay_cost_dark.svg">
  <img alt="Paired comparison of CPU time per 10 million raw pairs: reading stored gzipped cleaned reads versus readreplay apply with ISA-L and with zlib, for 24 public runs" src="docs/figures/replay_cost_light.svg">
</picture>

*Replay cost: CPU time per 10 million raw pairs to obtain the cleaned reads, from stored gzipped files
(square: 5 to 25 s) or with `readreplay apply` (filled circle, ISA-L: 10 to 18 s; open circle, zlib: 18
to 35 s). Relative to the stored files, `apply` costs most where few pairs survive (PRJEB26357),
because it reads all raw reads.*

In wall-clock time, `apply` was a median 3.8 times (ISA-L) or 1.9 times (zlib) as fast as reading the
stored files. That is not like for like: `apply` reads both mates in parallel, whereas R1 and R2 were
decompressed one after the other.

## Benchmark on your own server and samples

`readreplay-bench` runs the comparison for one of your paired-end samples: the first run, reading
stored cleaned reads versus `readreplay apply`, optionally your own analysis fed both ways and
KneadData. It reports sizes, times and the break-even number of analyses per month.

```bash
readreplay-bench -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -x /db/host_index -o bench_sample -t 16 \
    --analysis 'metaphlan --input_type fastq --nproc 16 --output_file {out}' \
    --kneaddata --storage-price 0.023 --cpu-price 0.0446
```

- `--analysis`: any command reading FASTQ from stdin; `{out}` becomes one output file per run, and
  the outputs of both ways are compared (lines starting with `#` ignored).
- `--reps`: repeats, alternating between the two ways (default 3).
- Prices per GB-month and per vCPU-hour; defaults are the AWS prices above.
- Results: `summary.txt`, `results.tsv` and `timings.tsv` in the output folder. The cleaned reads
  written for the comparison are deleted unless `--keep` is given.

Use the threads, storage and analysis of your production runs, on a quiet node.

## Related work

To our knowledge no other tool stores cleaning as a compact, verifiable mask over the raw reads,
but parts of the idea exist:

- **Sequence Read Archive.** SRA runs can carry per-read clip positions and filter flags, applied on
  export (`fastq-dump --clip --read-filter pass`); tied to the SRA format, without later host removal.
- **Picard `MarkIlluminaAdapters` and `SamToFastq`.** Adapter positions as a tag (`XT`) in an
  unmapped BAM, trimmed on export with `SamToFastq --CLIPPING_ATTRIBUTE XT --CLIPPING_ACTION X`
  ([GATK documentation](https://gatk.broadinstitute.org/hc/en-us/articles/360036734151-SamToFastq-Picard));
  one 3' position per read, no filter and no checksum.
- **Bit vectors for read subsets.** COMMET stores a filtered read set as one bit per read
  ([Maillet et al., 2014](https://doi.org/10.1109/BIBM.2014.6999135)), like the keep bits of a mask.
- **Lists of read names** (e.g. with `seqkit grep`): one name per read instead of one bit, no
  trimming, no check of the raw files.
- **Compression.** Genozip co-compresses a BAM with its FASTQ files
  ([Lan et al., 2023](https://doi.org/10.1101/2023.07.07.548069)); reference-based compressors
  store reads as differences to a genome. Neither describes a cleaning step.
- **Edited reads as a difference to the raw file.** [Fq_delta](https://github.com/averaart/fq_delta)
  ([Veraart et al., 2014](https://doi.org/10.14806/ej.20.0.698)) stores an edited FASTQ file as a
  character-wise delta to the original, one delta per file, checked by the MD5 of the edited file.
  It does no cleaning itself and knows neither read pairs nor a second read set.
- **Store once, replay later** in another setting: [gravlax](https://github.com/COMBINE-lab/gravlax)
  keeps compact alignment evidence for single-cell RNA-seq and replays annotations and queries
  without realignment.
- **Several outputs from one host-removal run:** [Cerberus](https://github.com/iowa69/cerberus)
  writes FASTQ files for assembly, profiling and public release at once; readreplay records both of
  its read sets in one mask instead of as files.
- **Host-removal tools** such as [Hostile](https://doi.org/10.1093/bioinformatics/btad728),
  [Deacon](https://doi.org/10.1101/2025.06.09.658732) and NCBI's
  [sra-human-scrubber](https://github.com/ncbi/sra-human-scrubber) write cleaned FASTQ files; their
  output can be turned into a mask with `readreplay derive`.

## Author and contact

readreplay is developed by Till Robin Lesker ([@tillrobin](https://github.com/tillrobin)),
Department of Microbial Immune Regulation, Helmholtz Centre for Infection Research (HZI),
Braunschweig, Germany. Questions, bug reports and suggestions: please open an issue.

## Citation

If you use readreplay, please cite the version you used. Each release is archived on Zenodo:
[10.5281/zenodo.25375289](https://doi.org/10.5281/zenodo.25375289) always resolves to the latest
version and lists the DOI of each one. "Cite this repository" on the GitHub page gives the reference
([`CITATION.cff`](CITATION.cff)). Please also cite the tools it runs: for Illumina reads Trimmomatic
([Bolger et al., 2014](https://doi.org/10.1093/bioinformatics/btu170)), bowtie2
([Langmead & Salzberg, 2012](https://doi.org/10.1038/nmeth.1923)) and KneadData (bioBakery), whose
method `readreplay-clean` follows; for long reads minimap2
([Li, 2018](https://doi.org/10.1093/bioinformatics/bty191)) and chopper
([De Coster & Rademakers, 2023](https://doi.org/10.1093/bioinformatics/btad311)).

## Licence

MIT, see [LICENSE](LICENSE). The logo typeface Space Grotesk is under the SIL Open Font License
(`docs/figures/fonts/`).
