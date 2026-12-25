# readreplay mask format, version 1

A mask (file extension `.rrm` by convention) records how a set of raw reads was turned into cleaned
reads: which were kept, and how many bases were removed from each end of each kept read. Given the
raw FASTQ files, the mask is enough to rebuild the cleaned reads exactly. The text below describes
read pairs; single-end and long reads use the same format, see *Single-end masks*.

All integers are little-endian. Each section is stored as one zlib stream (RFC 1950). Writers may
use any compression level and strategy; readers must accept any.

## Layout

| Offset | Size | Field |
|---|---|---|
| 0 | 8 | magic `89 52 52 4D 0D 0A 1A 0A` (`\x89RRM\r\n\x1a\n`) |
| 8 | 4 | format version (`1`) |
| 12 | 4 | number of sections *n* (1 to 64) |
| 16 | 8 | raw pairs |
| 24 | 8 | kept pairs |
| 32 | 8 | bases kept, R1 |
| 40 | 8 | bases kept, R2 |
| 48 | 4 | CRC-32 of the kept R1 sequences |
| 52 | 4 | CRC-32 of the kept R1 qualities |
| 56 | 4 | CRC-32 of the kept R2 sequences |
| 60 | 4 | CRC-32 of the kept R2 qualities |
| 64 | 4 | flags (reserved: written as 0, not checked by readers) |
| 68 | 4 | reserved (likewise) |
| 72 | 24 × *n* | section table |
| 72 + 24*n* | 4 | CRC-32 of bytes 0 to 72 + 24*n* − 1 |
| … | | section data, in table order, back to back |

The file ends exactly after the last section. The magic follows the PNG convention, so transfers
that alter line endings or strip the eighth bit are detected.

### Section table entry

| Size | Field |
|---|---|
| 4 | section id |
| 4 | CRC-32 of the stored (compressed) bytes |
| 8 | uncompressed length |
| 8 | stored length |

### Sections

Each id occurs at most once; the order of the sections is free.

| Id | Name | Content (uncompressed) | Required |
|---|---|---|---|
| 1 | keep | bit field, one bit per raw pair in input order; bit *i* is `byte[i >> 3] >> (i & 7) & 1`; 1 = pair kept. Length ⌈raw pairs / 8⌉; unused high bits of the last byte are 0 | yes |
| 2 | trim3_r1 | bases removed from the 3' end of each kept R1, in raw order, coded as below | no (absent = all 0) |
| 3 | trim3_r2 | same for R2 | no |
| 4 | trim5_r1 | bases removed from the 5' end of each kept R1 | no |
| 5 | trim5_r2 | same for R2 | no |
| 6 | layout | 1 byte, value `1` = single-end reads; any other value is an error (readreplay 0.3 and later) | no (absent = read pairs) |
| 16 | rawfiles | tab-separated text: header `mate index size md5 name`, then one line per raw input file: `mate` 1 or 2, `index` from 1 in reading order, `size` in bytes of the file as stored, `md5` of the same bytes (`-` if not recorded), `name` without folder | no |
| 17 | meta | UTF-8 JSON object: `tool`, `tool_version`, `format_version`, `method`, `created` and `provenance`, an object supplied by the caller (trimming or filtering, host index, versions) or `null` | no |

**Trim values.** The trim sections hold one value per kept read. A value below 255 is one byte. A
value of 255 or more is the byte 255 followed by the value as a 32-bit integer (5 bytes in all).

**Unknown ids.** Ids with bit 15 set (`id & 0x8000`) are optional extensions: readers that do not
know them skip their content, after checking its CRC-32. Any other unknown id is an error.

### Extension sections (readreplay 0.2 and later)

Written by `from-sam` when every raw pair is in the alignment (as `readreplay-clean` arranges,
unless `--no-dehosted` is given), they let a mask rebuild the dehosted read set (see *Read sets*
below). A reader that does not know them still rebuilds the clean set.

| Id | Name | Content (uncompressed) |
|---|---|---|
| 0x8001 | host | bit field with one bit per pair that is **not** kept, in raw order (bit *j* is `byte[j >> 3] >> (j & 7) & 1`); 1 = the pair was classed as host, either after trimming or, for pairs the trimmer removed, at full length. Length ⌈(raw pairs − kept pairs) / 8⌉; unused high bits are 0 |
| 0x8010 | sum_dehosted | 40 bytes: number of pairs (u64), bases R1 (u64), bases R2 (u64), CRC-32 of the R1 sequences, R1 qualities, R2 sequences, R2 qualities (u32 each) of the dehosted set |
| 0x8011 | sum_raw | 16 bytes: for R1, then R2 (0 for single-end masks): CRC-32 of the reads and CRC-32 of the header lines of all raw reads (u32 each), see *Checksums*. Written since 0.3.0 |

The sections `host` and `sum_dehosted` come together. Readers check the length of `host`, that its unused bits are 0,
and that the pair count in `sum_dehosted` equals raw pairs minus host pairs.

## Single-end masks

A mask with the `layout` section (value 1) describes single-end reads: "pair" then means one read,
all R2 fields of the header (bases, CRCs) are 0, the R2 trim sections are absent, `rawfiles`
lists mate 1 only, and the R2 fields of `sum_dehosted` are 0. Because bit 15 of the
`layout` id is not set, readers that do not know it (readreplay 0.2 and older) refuse such a mask
instead of misreading it. Masks of read pairs do not contain the section and are unchanged.

Long reads are stored as single-end reads. A mask holds one piece per raw read, so reads that a
cleaning tool split cannot be recorded.

## Rebuilding a pair

For raw pair *i* with bit *i* set, let *k* be the number of kept pairs before it. For each mate
with raw sequence `S` and quality `Q` of length *L*:

```
a = trim5[k], z = trim3[k]      (0 if the section is absent; a + z <= L)
cleaned sequence = S[a : L - z],  cleaned quality = Q[a : L - z]
```

## Read sets

| Set | Pairs | Bases of each mate | Checksums |
|---|---|---|---|
| clean | keep = 1 | `S[a : L − z]` | header |
| dehosted | keep = 1, or keep = 0 and host = 0 | `S` (full length) | `sum_dehosted` |

Within a set, pairs keep their raw order. The checksums of a set are computed as for the clean set
(see *Checksums*). `apply --no-trim` writes the clean pairs at full length and checks the raw
files against the clean checksums.

## Checksums

The header CRCs are computed over the concatenation of all kept, trimmed sequences of one mate in
raw order, and separately over their qualities (CRC-32 as in zlib, initial value 0). Read names are
not included, so the output naming style does not matter. `readreplay apply` recomputes them and
fails if they differ. That catches wrong, swapped, truncated or altered raw files, and a damaged
mask, even when the raw file sizes happen to match.

These CRCs run over the bases and qualities alone: they do not tell where one read ends, what it
is called, or which bases lie outside the kept part. The section `sum_raw` (masks written by 0.3.0
or later) closes that gap with two CRCs per mate over all raw reads, in raw order:

- reads: for every read the first word of its header line (without `@`), a line feed, the bases, a
  line feed, the qualities, a line feed;
- header lines: for every read the whole header line (without `@` and line end), a line feed.

`apply` and `verify` always compare the first with the raw reads they are given. The second is
compared by `verify` and by `apply --names raw`, the only output that contains the rest of the
header. For masks without `sum_raw`, `apply` therefore always checks the MD5 of the raw files as well
(as `verify` does). If such a mask records no MD5 either, `apply` refuses it unless `--unchecked-raw`
is given. An MD5 check needs the MD5 of every raw file; a record of only some of them is an error.

## Raw pair order and names

Raw pairs are counted in the order in which R1 and R2 are read, with several files per mate
concatenated in the order given; a folder stands for its FASTQ files in natural order (`run_2`
before `run_10`), and `rawfiles` records the files, not the folder. Mates must share the first
token of the read name, apart from a trailing `/1`, `/2`, `#0/1` or `#0/2`.
