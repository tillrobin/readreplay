# readreplay mask format, version 1

A mask (file extension `.rrm` by convention) records how a set of raw read pairs was turned into
cleaned read pairs: which pairs were kept, and how many bases were removed from each end of each
kept read. Given the raw FASTQ files, the mask is enough to rebuild the cleaned reads exactly.

All integers are little-endian. "zlib" means a zlib stream (RFC 1950) as produced by `compress2`.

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
| 64 | 4 | flags (0; reserved) |
| 68 | 4 | reserved (0) |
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

| Id | Name | Content (uncompressed) | Required |
|---|---|---|---|
| 1 | keep | bit field, one bit per raw pair in input order; bit *i* is `byte[i >> 3] >> (i & 7) & 1`; 1 = pair kept. Length ⌈raw pairs / 8⌉; unused high bits of the last byte are 0 | yes |
| 2 | trim3_r1 | bases removed from the 3' end of each kept R1, in order | no (absent = all 0) |
| 3 | trim3_r2 | same for R2 | no |
| 4 | trim5_r1 | bases removed from the 5' end of each kept R1 | no |
| 5 | trim5_r2 | same for R2 | no |
| 16 | rawfiles | tab-separated text: header `mate index size md5 name`, then one line per raw input file (`md5` is `-` if not recorded, `name` is the base name only) | no |
| 17 | meta | UTF-8 JSON object: tool, version, method, creation time and a `provenance` object supplied by the caller (trimming steps, host index, versions) | no |

Ids with bit 15 set (`0x8000` and above) are optional extensions: readers that do not know them
skip them. Any other unknown id is an error.

### Extension sections (readreplay 0.2 and later)

Written by `from-sam --extended` and `add-host`, they let a mask rebuild two more read sets (see
*Read sets* below). All are optional; a reader that does not know them still rebuilds the clean set.

| Id | Name | Content (uncompressed) |
|---|---|---|
| 0x8001 | qc | bit field over all raw pairs as for `keep`; 1 = the pair survived trimming. Every kept pair has its qc bit set |
| 0x8002 | host | bit field over all raw pairs; 1 = the pair was classed as host. Requires `qc`. For pairs with qc = 1, host = not keep; for pairs with qc = 0, it is the result of aligning the untrimmed pair |
| 0x8003 | xtrim3_r1 | bases removed from the 3' end of R1, for each pair with qc = 1 and keep = 0 (host pairs that survived trimming), in raw order; same coding as the trim sections (absent = all 0) |
| 0x8004 | xtrim3_r2 | same for R2 |
| 0x8005 | xtrim5_r1 | 5' end of R1, same pairs |
| 0x8006 | xtrim5_r2 | 5' end of R2, same pairs |
| 0x8010 | sum_trimmed | 40 bytes: number of pairs (u64), bases R1 (u64), bases R2 (u64), CRC-32 of the R1 sequences, R1 qualities, R2 sequences, R2 qualities (u32 each) of the `trimmed` set |
| 0x8011 | sum_dehosted | same layout for the `dehosted` set; requires `host` |

Readers check that every kept pair has qc = 1, that no kept pair is marked as host, that host
equals "not kept" among the pairs that survived trimming, and that the pair counts in the sum
sections match the bit fields.

## Read sets

| Set | Pairs | Bases of each mate | Checksums |
|---|---|---|---|
| clean | keep = 1 | `S[a : L − z]` with the trim sections | header |
| trimmed | qc = 1 | kept pairs as for clean; other pairs `S[a : L − z]` with the xtrim sections | `sum_trimmed` |
| dehosted | host = 0 | `S` (full length) | `sum_dehosted` |
| qc-failed | qc = 0 | `S` (full length) | none (count only) |

Within a set, pairs keep their raw order. The checksums of a set are computed as for the clean set
(see *Checksums*).

### Trim values

Each value is one byte if it is below 255. Otherwise the byte 255 is followed by the value as a
32-bit unsigned integer. A trim stream holds exactly one value per kept pair.

## Rebuilding a pair

For raw pair *i* with bit *i* set, let *k* be the number of kept pairs before it. For each mate
with raw sequence `S` and quality `Q` of length *L*:

```
a = trim5[k], z = trim3[k]      (0 if the section is absent; a + z <= L)
cleaned sequence = S[a : L - z],  cleaned quality = Q[a : L - z]
```

## Checksums

The header CRCs are computed over the concatenation of all kept, trimmed sequences of one mate in
raw order, and separately over their qualities (CRC-32 as in zlib, initial value 0). Read names are
not included, so the output naming style does not matter. `readreplay apply` recomputes them and
fails if they differ. That catches wrong, swapped, truncated or altered raw files, and a damaged
mask, even when the raw file sizes happen to match.

## Raw pair order and names

Raw pairs are counted in the order in which R1 and R2 are read, with several files per mate
concatenated in the order given. Mates must share the first token of the read name, apart from a
trailing `/1`, `/2`, `#0/1` or `#0/2`.
