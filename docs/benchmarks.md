# Benchmarks

Full methods, tables and figures behind the summary in the [README](../README.md#benchmarks).

| Section | Shows |
|---|---|
| [Replaying does not slow an analysis down](#replaying-does-not-slow-an-analysis-down) | MetaPhlAn from stored reads, a pipe and `apply`, four runs |
| [Cost](#cost-when-would-keeping-the-cleaned-reads-pay-off) | prices, formula and break-even per run |
| [First run, mask size and replay cost](#first-run-mask-size-and-replay-cost) | per data set and per run, against KneadData |
| [Host-free read set](#host-free-read-set) | extra time and mask size |
| [Benchmark on your own server and samples](#benchmark-on-your-own-server-and-samples) | `readreplay-bench` |

Public paired-end runs as served by ENA (MD5-checked), human stool and mouse gut, not host-filtered
before upload except where noted. KneadData 0.12.0 (`--bypass-trf`) and `readreplay-clean` ran with
the same Trimmomatic 0.39 and bowtie2 2.5.1 settings against T2T-CHM13 + HLA (human) or GRCm39
(mouse), each with 16 threads on the same node.

All times were measured with readreplay 0.3.0 and its defaults (host-free set recorded) on
an exclusive node (AMD EPYC 7702P, local SSD; mean of 2 repeats for the first run, of 3 otherwise).
For KneadData the headers were cut to the first word beforehand; that step is not timed. "Reading the
stored files" there means `pigz -p 1 -dc` of the gzipped cleaned R1 and R2. Per-run values:
[`benchmarks/public_runs.tsv`](benchmarks/public_runs.tsv); figures:
[`figures/make_figures.py`](figures/make_figures.py).

## Replaying does not slow an analysis down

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
supplies reads faster than MetaPhlAn consumes them ([`metaphlan_overhead.tsv`](benchmarks/metaphlan_overhead.tsv)). On shared nodes the same
comparison varied by up to 20 % between ways and 70 % between repeats, so measure on an idle
machine.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/metaphlan_overhead_dark.svg">
  <img alt="Change of MetaPhlAn run time when the cleaned reads are decompressed by a separate process or replayed by readreplay apply, relative to MetaPhlAn reading the stored gzipped files itself, for four public runs" src="figures/metaphlan_overhead_light.svg">
</picture>

*MetaPhlAn run time relative to reading the stored gzipped files; negative means faster. Means of
three runs; runs ordered by the share of pairs kept.*

## Cost: when would keeping the cleaned reads pay off?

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
[`public_runs.tsv`](benchmarks/public_runs.tsv), or measure with `readreplay-bench` (below).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/break_even_dark.svg">
  <img alt="For each of 24 public runs, the number of analyses per month above which storing the gzipped cleaned reads is cheaper than replaying them, with ISA-L and with zlib; with ISA-L storing never pays off in 21 runs" src="figures/break_even_light.svg">
</picture>

*Analyses per month above which storing the gzipped cleaned reads in S3 Standard would be cheaper
than replaying them, per run (logarithmic axis). "Never": a replay takes no more CPU time than reading
the stored files.*

## First run, mask size and replay cost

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
0.26 to 4.3 % (README, step 4).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/evaluation_dark.svg">
  <img alt="Bar charts for 24 public runs: share of read pairs kept, mask size in bytes per raw pair, and size of the gzipped cleaned reads relative to the mask" src="figures/evaluation_light.svg">
</picture>

*Per run: pairs kept, mask size, and how much larger the gzipped cleaned reads are than the mask.
Dashed lines: median of all 24 runs.*

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/runtime_paired_dark.svg">
  <img alt="Paired comparison of wall-clock and CPU time of KneadData and readreplay-clean for each of 24 public runs" src="figures/runtime_paired_light.svg">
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
  <source media="(prefers-color-scheme: dark)" srcset="figures/replay_cost_dark.svg">
  <img alt="Paired comparison of CPU time per 10 million raw pairs: reading stored gzipped cleaned reads versus readreplay apply with ISA-L and with zlib, for 24 public runs" src="figures/replay_cost_light.svg">
</picture>

*Replay cost: CPU time per 10 million raw pairs to obtain the cleaned reads, from stored gzipped files
(square: 5 to 25 s) or with `readreplay apply` (filled circle, ISA-L: 10 to 18 s; open circle, zlib: 18
to 35 s). Relative to the stored files, `apply` costs most where few pairs survive (PRJEB26357),
because it reads all raw reads.*

In wall-clock time, `apply` was a median 3.8 times (ISA-L) or 1.9 times (zlib) as fast as reading the
stored files. That is not like for like: `apply` reads both mates in parallel, whereas R1 and R2 were
decompressed one after the other.

## Host-free read set

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/dehosted_storage_dark.svg">
  <img alt="Host-free, untrimmed reads of 3 public runs: 7.4 GB as gzipped files versus 0.24 MB added to the masks" src="figures/dehosted_storage_light.svg" width="50%">
</picture>

Pairs that fail trimming are never aligned to the host in a KneadData-style run, yet they can hold
host reads: 7,572, 21,453 and 45,093 of them did in the three runs below. `readreplay-clean` aligns
them untrimmed in the same bowtie2 run as the trimmed pairs. The extra alignment time grows with the share of pairs that fail trimming:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/dehosted_time_dark.svg">
  <img alt="First-run time without and with the host-free read set: ERR4330034 415 s versus 436 s (+5 %), SRR3992975 273 s versus 324 s (+19 %), SRR10078202 199 s versus 223 s (+12 %)" src="figures/dehosted_time_light.svg">
</picture>

The masks grow by 0.26 %, 0.53 % and 4.3 % (mouse, more host reads). Times and sizes were measured
with readreplay 0.2.0 (16 threads, exclusive node, two runs each):
[`dehosted_overhead.tsv`](benchmarks/dehosted_overhead.tsv),
[`dehosted_checks.tsv`](benchmarks/dehosted_checks.tsv),
[`dehosted_gz_sizes.tsv`](benchmarks/dehosted_gz_sizes.tsv).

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

