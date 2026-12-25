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
  24 public human and mouse runs.
- **No slowdown of the analysis:** MetaPhlAn fed by `readreplay apply` ran within 3 % of the time
  it needs with stored cleaned reads.
- **A fast first run:** a median 2.5 times faster than KneadData; three runs with much host DNA
  took 3 to 21 % longer.
- **Two read sets from one mask:** the cleaned reads, and the untrimmed reads without host
  ([step 4](#4-host-removed-but-not-trimmed)).

Shotgun metagenomics usually keeps a cleaned copy of every library next to the raw data: 73 % more
storage in these runs. Running the cleaning again for every analysis is costly; *replaying* a
recorded result is not.

- **Exact and checked.** Every replayed read equals the cleaned read, base for base and quality for
  quality, in the order of the raw reads. Checksums in the mask reject wrong, swapped or altered
  raw files.
- **KneadData-compatible.** For Illumina reads, `readreplay-clean` trims and removes host reads as
  KneadData 0.12 does; for long reads, as chopper and Hostile do. Masks can also be made from
  existing KneadData, Hostile or Deacon output.
- **Streaming and self-describing.** No temporary FASTQ files. The mask stores size and MD5 of the
  raw files, the settings, the host index and the tool versions.

Developed at the Department of Microbial Immune Regulation, Helmholtz Centre for Infection
Research (HZI), Braunschweig, Germany (see [Author and contact](#author-and-contact)).

## Workflow

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/overview_dark.svg">
  <img alt="Workflow: once per sample, readreplay-clean turns the raw reads (Illumina, Nanopore or HiFi) into a small mask, or readreplay derive makes the mask from reads cleaned before (KneadData, Hostile, Deacon) and the raw reads; for every analysis, readreplay apply rebuilds from the raw reads and the mask either the cleaned reads (trimmed, host removed; default) or, with --reads dehosted, the host-free reads (untrimmed, host removed)" src="docs/figures/overview_light.svg">
</picture>

Once per sample, `readreplay-clean` writes the mask, or `readreplay derive` makes it from reads
cleaned earlier. For every analysis, `readreplay apply` rebuilds the reads from the raw files and
the mask and streams them into the tool.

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
for it. A build from source uses zlib unless you give `make static ISAL=DIR`
(`containers/build-isal.sh DIR` builds ISA-L) or `ZLIB=DIR` for another zlib. The reads are the same
with each; in rare cases ISA-L accepts a damaged gzip file whose data are intact and which zlib
refuses. `readreplay selftest` shows which library is in use.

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

If any part of the line fails, discard the profile. When `readreplay-clean` itself fails, it writes
no mask; when only the tool behind the pipe fails, the mask may still be complete (check it with
`readreplay verify`).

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

`apply` checks every raw read and the replayed reads against checksums in the mask and exits
non-zero if they differ. A tool fed through a pipe has already received reads by then, so use its
result only once `apply` has ended with 0. For masks written before 0.3.0, `apply` checks the MD5
of the raw files as well.

### 3. Existing KneadData output → mask

```bash
readreplay derive -o sample.rrm R1.fastq.gz R2.fastq.gz \
    sample_kneaddata_paired_1.fastq sample_kneaddata_paired_2.fastq
readreplay verify sample.rrm R1.fastq.gz R2.fastq.gz   # checksums + MD5 of the raw files
```

The cleaned files may be in any order, and reads may have been trimmed at either end. `derive`
fails if a cleaned read is not found in the raw reads. Delete the cleaned files only after `verify`
has ended with exit code 0 (it checks the mask against the raw files, not against the cleaned
files). Output of KneadData 0.12.0 from headers with a space needs `derive --name-style kneaddata`.
Other tools: see [Masks from other host-removal tools](#masks-from-other-host-removal-tools).

### 4. Host removed, but not trimmed

Submission to ENA or SRA, or a different trimming before an assembly, needs reads without host
that are not trimmed. The mask therefore also records which removed pairs are host, and `apply` can
write every other raw pair at full length:

```bash
readreplay apply --reads dehosted -1 sample_dehosted_R1.fastq -2 sample_dehosted_R2.fastq \
    sample.rrm R1.fastq.gz R2.fastq.gz
```

- **Pairs that fail trimming are aligned to the host as well,** untrimmed, in the same bowtie2
  run. KneadData never aligns them, although they can hold host reads. The cleaned reads stay
  exactly as before.
- **"Host-free" means: not classed as host by this workflow.** It is no independent screen for
  human DNA and no clearance to submit data from human samples.
- **Cost:** 5 to 19 % more first-run time and 0.3 to 4.3 % larger masks in three runs
  ([details](docs/benchmarks.md#host-free-read-set)). `readreplay-clean --no-dehosted` (Nextflow:
  `--dehosted false`) switches the record off; `apply --no-trim` then still gives the cleaned pairs
  at full length.
- Masks from readreplay 0.1, from `derive` or made with `--no-dehosted` offer the cleaned reads only.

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

24 public paired-end runs from ENA (human stool and mouse gut, 0.5 to 32 million pairs) were cleaned
with KneadData 0.12.0 and with `readreplay-clean` 0.3.0, using the same Trimmomatic and bowtie2
settings and 16 threads on an exclusive node.

| Question | Result |
|---|---|
| Same reads as KneadData? | Yes, in all 24 runs |
| Storage | 0.16 GB of masks against 40.7 GB of gzipped cleaned reads; median 0.41 bytes per raw pair |
| First run | Median 2.5 times faster than KneadData (range 0.8 to 2.8) at 1.12 times the CPU time. Three runs with 14 to 41 % of the pairs kept took 3 to 21 % longer |
| Analysis fed by `apply` | MetaPhlAn 4.2.2 in four runs: -2.9 to +0.9 % wall-clock time against stored cleaned reads, identical profiles |
| CPU time of a replay | Against reading the stored gzipped files: median 0.70 times with ISA-L (release binary, container), 1.24 times with zlib |
| Does storing the cleaned reads ever pay off? | At AWS list prices and with ISA-L: never in 21 of 24 runs, otherwise only above 54 analyses per sample and month |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/benchmark_summary_dark.svg">
  <img alt="Three bar charts. First run of 24 public runs in total: KneadData 2.6 h, readreplay-clean 1.3 h, 1.9 times faster. MetaPhlAn on four runs in total: 24.8 min from stored cleaned reads, 24.3 min from readreplay apply. Cost per month for 24 runs with 10 analyses each: USD 1.01 when the cleaned reads are kept, USD 0.05 when masks are kept and replayed, 19 times cheaper" src="docs/figures/benchmark_summary_light.svg">
</picture>

*Left: time of the first cleaning, all 24 runs together (1.9 times faster in total; the median per
run is 2.5 times). Middle: MetaPhlAn fed from stored cleaned reads or by `readreplay apply`. Right:
storage plus CPU time per month at AWS list prices, with ISA-L; keeping the cleaned reads costs
storage every month, replaying costs seconds of CPU time per analysis.*

Why the numbers come out this way:

- **First run: faster because the steps run at the same time, not because less is computed.**
  `readreplay-clean` pipes the raw reads through Trimmomatic into one bowtie2 run and writes no
  intermediate FASTQ files; KneadData runs its steps one after the other on files. The CPU time is
  about the same (1.12 times), the wall-clock time is not. Where most pairs are removed it is
  slower, because the pairs that fail trimming are aligned as well, for the host-free set
  (`--no-dehosted` skips that).
- **Analysis: no slowdown because the analysis is the slow part, not the reads.** `apply`
  decompresses both mates in parallel and delivers reads faster than MetaPhlAn takes them. The
  tool waits for its own alignment, whether the reads come from a file or from `apply`.
- **Cost: storage is paid every month, a replay only when it runs.** Kept cleaned reads cost
  storage for every sample, analysed or not. A replay costs a few CPU seconds per analysis, and
  with ISA-L usually fewer than decompressing the stored files, because ISA-L is about twice as
  fast as zlib. Only where few pairs survive does `apply` need more CPU time (it always reads all
  raw reads), and even there storing pays off only above 54 analyses per sample and month.
- **Size: a mask stores no sequence.** It holds one bit per raw pair, the trimmed lengths and a
  host bit per removed pair. The reads stay in the raw files.

Methods, per-run tables and the other figures (mask sizes, MetaPhlAn, replay cost, break-even,
host-free set): [`docs/benchmarks.md`](docs/benchmarks.md).

**Your own server and samples.** `readreplay-bench` runs the same comparison for one of your
paired-end samples and reports sizes, times and the break-even number of analyses per month
([options](docs/benchmarks.md#benchmark-on-your-own-server-and-samples)):

```bash
readreplay-bench -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -x /db/host_index -o bench_sample -t 16
```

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
(`docs/figures/fonts/`). The release binary and the container also contain ISA-L (BSD 3-Clause),
zlib (zlib licence) and, statically linked, the GNU C library (LGPL); their licence texts are in
the folder `licenses/` of the release archive and in `/usr/local/share/licenses/readreplay` of the
image.
