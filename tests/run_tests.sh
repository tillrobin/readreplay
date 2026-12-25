#!/usr/bin/env bash
# readreplay test suite: synthetic data, round trips, KneadData equivalence (if installed)
# and failure cases. Usage: bash tests/run_tests.sh [workdir]
set -uo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/.." && pwd)
export PATH="$ROOT:$ROOT/scripts:$PATH"
W=${1:-$(mktemp -d)}
mkdir -p "$W"
cd "$W" || exit 1
PASS=0 FAIL=0 SKIP=0
ok()   { echo "PASS  $*"; PASS=$((PASS + 1)); }
bad()  { echo "FAIL  $*"; FAIL=$((FAIL + 1)); }
skip() { echo "SKIP  $*"; SKIP=$((SKIP + 1)); }
expect_ok()   { local d=$1; shift; if "$@" > "$W/last.out" 2> "$W/last.err"; then ok "$d"; else bad "$d"; sed 's/^/      /' "$W/last.err" | tail -5; fi; }
expect_fail() { # description, pattern expected in stderr, command...
    local d=$1 pat=$2; shift 2
    if "$@" > "$W/last.out" 2> "$W/last.err"; then bad "$d (succeeded but should fail)";
    elif grep -qiE "$pat" "$W/last.err"; then ok "$d";
    else bad "$d (unexpected message)"; sed 's/^/      /' "$W/last.err" | tail -3; fi
}
recsum() { paste - - - - < "$1" | LC_ALL=C sort | md5sum; }    # whole records (name, bases, qualities) in any order
same() { if cmp -s "$2" "$3"; then ok "$1"; else bad "$1 ($2 vs $3 differ)"; fi; }

command -v readreplay >/dev/null || { echo "build readreplay first (make)"; exit 1; }
HAVE_PIPE=1
for t in bowtie2 bowtie2-build java; do command -v "$t" >/dev/null || HAVE_PIPE=0; done
if [ -z "${TRIMMOMATIC_JAR:-}" ] && ! command -v trimmomatic >/dev/null; then
    for j in /usr/share/java/trimmomatic.jar "${CONDA_PREFIX:-/nonexistent}"/share/trimmomatic*/trimmomatic.jar; do
        [ -r "$j" ] && export TRIMMOMATIC_JAR=$j && break
    done
    [ -n "${TRIMMOMATIC_JAR:-}" ] || HAVE_PIPE=0
fi

echo "== data in $W"
python3 "$HERE/make_synthetic.py" "$W" --pairs 6000 --lanes 2 --seed 7 || { echo "data generation failed"; exit 1; }
R1="sample_L001_R1.fastq.gz;sample_L002_R1.fastq.gz"
R2="sample_L001_R2.fastq.gz;sample_L002_R2.fastq.gz"

# ---------- pass-through and input formats ----------
expect_ok "apply - (pass-through, two lanes)" readreplay apply -q -o all.fq - "$R1" "$R2"

# ---------- checksums and gzip input ----------
expect_ok "selftest: CRC-32 (accelerated and table) == zlib" readreplay selftest
expect_ok "selftest --help" readreplay selftest --help
grep -q '^usage' last.out && ! grep -q 'selftest ok' last.out && ok "...shows the help, not the test" || bad "selftest --help ran the test"
expect_fail "selftest refuses arguments" "usage" readreplay selftest x
python3 - <<'PYEOF'
import gzip, struct, zlib
d = open("sample_L001_R1.fastq.gz", "rb").read()
raw = gzip.decompress(d)
def w(name, b): open(name, "wb").write(bytes(b))
b = bytearray(d); b[-8] ^= 1; w("gz_badcrc.fq.gz", b)            # CRC-32 in the trailer
b = bytearray(d); b[-1] ^= 1; w("gz_badlen.fq.gz", b)            # length in the trailer
w("gz_short.fq.gz", d[:-5])                                      # trailer cut off
parts = [raw[i:i + 50000] for i in range(0, len(raw), 50000)]    # many members, as BGZF, plus zero padding
members = [gzip.compress(p, 1) for p in parts]
w("gz_multi.fq.gz", b"".join(members) + bytes(1000))
b = bytearray(b"".join(members)); b[len(members[0]) - 8] ^= 1; w("gz_multi_badcrc.fq.gz", b)
co = zlib.compressobj(6, zlib.DEFLATED, -15); body = co.compress(raw) + co.flush()
h = bytes([0x1f, 0x8b, 8, 0x02 | 0x04 | 0x08 | 0x10, 0, 0, 0, 0, 0, 3]) + struct.pack("<H", 6) + b"ABCDEF" + b"name.fq\0" + b"a comment\0"
h += struct.pack("<H", zlib.crc32(h) & 0xffff)                   # header with extra field, name, comment, header CRC
w("gz_header.fq.gz", h + body + struct.pack("<II", zlib.crc32(raw), len(raw) & 0xffffffff))
b = bytearray(h + body + struct.pack("<II", zlib.crc32(raw), len(raw) & 0xffffffff)); b[len(h) - 1] ^= 1; w("gz_badhcrc.fq.gz", b)
b = bytearray(d); b[2] = 7; w("gz_badmethod.fq.gz", b)
b = bytearray(d); b[3] |= 0x80; w("gz_badflags.fq.gz", b)
b = bytearray(members[0]); b[10] |= 6; w("gz_badblock.fq.gz", b)  # reserved block type
w("gz_junk.fq.gz", d + b"junk")
w("gz_onlyheader.fq.gz", d[:7])
PYEOF
readreplay apply -q --names raw -o gz_ref.fq - sample_L001_R1.fastq.gz
for g in gz_multi gz_header; do
    readreplay apply -q --names raw -o $g.fq - $g.fq.gz 2> /dev/null && cmp -s $g.fq gz_ref.fq \
        && ok "gzip input: ${g#gz_} (members, padding, header fields) reads the same" || bad "gzip input: ${g#gz_}"
done
# members that end exactly where the reader fills its blocks (1 MB of input and of output); j = bytes of the
# last member's trailer in the first block of input
python3 - <<'PYEOF' || bad "test data: gzip members at block limits"
import struct, zlib
def member(data, pad=0):                                          # pad: size of an extra header field
    co = zlib.compressobj(9, zlib.DEFLATED, -15); body = co.compress(data) + co.flush()
    h = bytes([0x1f, 0x8b, 8, 4 if pad else 0, 0, 0, 0, 0, 0, 3]) + (struct.pack("<H", pad - 2) + bytes(pad - 2) if pad else b"")
    return h + body, struct.pack("<II", zlib.crc32(data), len(data))
M = 1 << 20
def rec(i, n, x=b""): return b"@e%d%s\n" % (i, x) + b"A" * n + b"\n+\n" + b"I" * n + b"\n"
a, i = b"", 0
while len(a) < M - 1000: a += rec(i, 150); i += 1
last = next(r for n in range(200, 700) for r in (rec(i, n), rec(i, n, b"x")) if len(a) + len(r) == M + 100)
tail = b"".join(rec(k, 100) for k in range(i + 1, i + 200))
open("gz_edge.fq", "wb").write(a + last + tail)
front = b"".join(b"".join(member(a[k * len(a) // 20:(k + 1) * len(a) // 20], 50000)) for k in range(20))
for j in range(9):
    f = front
    while M - j - len(f) > 60000: f += b"".join(member(b"", 30000))
    f += member(last, M - j - len(f) - len(member(last)[0]))[0]
    assert len(f) == M - j
    open(f"gz_edge{j}.fq.gz", "wb").write(f + member(last)[1] + b"".join(member(tail)))
PYEOF
edge=ok
for j in 0 1 2 3 4 5 6 7 8; do readreplay apply -q --names raw - gz_edge$j.fq.gz 2>> edge.err | cmp -s - gz_edge.fq || edge="$edge $j"; done
[ "$edge" = ok ] && ok "gzip input: members that end at the reader's block limits" || { bad "gzip input: members at block limits ($edge)"; head -3 edge.err; }
expect_fail "gzip input: wrong CRC-32 in the trailer is detected" "incorrect data check" readreplay apply -q -o /dev/null - gz_badcrc.fq.gz
expect_fail "gzip input: wrong length in the trailer is detected" "incorrect length check" readreplay apply -q -o /dev/null - gz_badlen.fq.gz
expect_fail "gzip input: wrong CRC-32 of a member in the middle is detected" "incorrect data check" readreplay apply -q -o /dev/null - gz_multi_badcrc.fq.gz
expect_fail "gzip input: truncated file is detected" "truncated" readreplay apply -q -o /dev/null - gz_short.fq.gz
expect_fail "gzip input: wrong CRC of the header is detected" "header crc mismatch" readreplay apply -q -o /dev/null - gz_badhcrc.fq.gz
expect_fail "gzip input: unknown compression method" "unknown compression method" readreplay apply -q -o /dev/null - gz_badmethod.fq.gz
expect_fail "gzip input: unknown header flags" "unknown header flags" readreplay apply -q -o /dev/null - gz_badflags.fq.gz
expect_fail "gzip input: damaged compressed data" "corrupt gzip data" readreplay apply -q -o /dev/null - gz_badblock.fq.gz
expect_fail "gzip input: junk after the last member" "unexpected data after gzip" readreplay apply -q -o /dev/null - gz_junk.fq.gz
expect_fail "gzip input: file ends in the header" "truncated" readreplay apply -q -o /dev/null - gz_onlyheader.fq.gz
# a consumer that needs the end of R1 before it reads the rest of R2 (as bowtie2 -1/-2 on two pipes)
mkdir -p inorder; mkfifo inorder/p1 inorder/p2
for m in 1 2; do gzip -cd sample_L001_R$m.fastq.gz | head -n 400 | gzip > inorder/r$m.gz; done
( cat inorder/p1 > inorder/a1; cat inorder/p2 > inorder/a2 ) & rd=$!
if timeout 20 readreplay apply -q --names raw -1 inorder/p1 -2 inorder/p2 - inorder/r1.gz inorder/r2.gz; then
    wait $rd; { gzip -cd inorder/r1.gz | cmp -s - inorder/a1 && gzip -cd inorder/r2.gz | cmp -s - inorder/a2; } \
        && ok "two named pipes: each is closed as soon as it has been read" || bad "two named pipes read one after the other: content"
else kill $rd 2> /dev/null; bad "two named pipes read one after the other: hangs"; fi

# one producer that writes 40 MB to R1, then 40 MB to R2, and so on: works only because each input is read ahead
mkfifo ahead1 ahead2
timeout 60 readreplay apply -q --stats ahead.json -o /dev/null - ahead1 ahead2 & ahead_pid=$!
timeout 60 python3 - <<'PYEOF'
f = [open("ahead1", "wb"), open("ahead2", "wb")]
s = b"\n" + b"ACGTA" * 30 + b"\n+\n" + b"IIIII" * 30 + b"\n"
n, per = 0, 40_000_000 // 320
for turn in range(2):
    for m in (0, 1):
        f[m].write(b"".join(b"@r%d/%d" % (n + i, m + 1) + s for i in range(per)))
        f[m].flush()
    n += per
PYEOF
wait "$ahead_pid" && grep -q '"pairs_raw": 250000' ahead.json && ok "named pipes written in turns of 40 MB per mate do not deadlock" \
    || bad "named pipes written in turns of 40 MB per mate"
n=$(($(wc -l < all.fq) / 8)); [ "$n" -eq 6000 ] && ok "pass-through keeps 6000 pairs" || bad "pass-through pairs $n"
zcat sample_L001_R1.fastq.gz sample_L002_R1.fastq.gz > plain_R1.fq
zcat sample_L001_R2.fastq.gz sample_L002_R2.fastq.gz | sed 's/$/\r/' > crlf_R2.fq
cat sample_L001_R1.fastq.gz sample_L002_R1.fastq.gz > multi_R1.fq.gz       # two gzip members
expect_ok "plain + CRLF + multi-member gzip inputs" readreplay apply -q -o all2.fq - multi_R1.fq.gz crlf_R2.fq
# nothing to write into a named pipe that the consumer has already opened: must end, every time
mkfifo inorder/e; : > inorder/empty.fq; hang=0
for _ in $(seq 1 40); do
    timeout 10 cat inorder/e > /dev/null & rd=$!
    timeout 5 readreplay apply -q -o inorder/e - inorder/empty.fq || hang=$((hang + 1))
    wait $rd
done
[ "$hang" -eq 0 ] && ok "no reads into a named pipe: ends (40 runs)" || bad "no reads into a named pipe: $hang of 40 runs hung or failed"
( sleep 0.5; timeout 10 cat inorder/e > inorder/late ) & rd=$!
timeout 5 readreplay apply -q -o inorder/e - inorder/empty.fq && wait $rd && [ ! -s inorder/late ] \
    && ok "no reads into a named pipe opened later: the consumer sees the end" || bad "no reads into a named pipe opened later"
# two folders with a file of the same name (two runs of one sample)
mkdir -p same/d1 same/d2 same/d3
printf '@r1\nACGT\n+\nIIII\n' > same/d1/chunk_0.fastq; printf '@r2\nTGCA\n+\nIIII\n' > same/d2/chunk_0.fastq
printf '@r3\nGGCA\n+\nIIII\n' > same/d2/chunk_1.fastq
cat same/d1/chunk_0.fastq same/d2/chunk_0.fastq same/d2/chunk_1.fastq > same/clean.fq
expect_ok "derive from two folders with equal file names" readreplay derive -q -o same/m.rrm "same/d1;same/d2" same/clean.fq
expect_ok "verify takes the same two folders" readreplay verify -q same/m.rrm "same/d1;same/d2"
readreplay apply -q --names raw -o same/out.fq same/m.rrm "same/d1;same/d2"; same "apply from two folders with equal file names" same/out.fq same/clean.fq
expect_fail "folders in another order are refused" "bytes|checksum|differ|record" readreplay verify -q same/m.rrm "same/d2;same/d1"
expect_fail "one folder for files of two folders is refused" "two raw files named" readreplay verify -q same/m.rrm same/d1
expect_ok "a list of files may end in ';'" readreplay apply -q -o /dev/null - "plain_R1.fq;" "crlf_R2.fq;"
# ---------- outputs that are not what they seem, and inputs that must survive (second review) ----------
mkdir -p rv && ( cd rv
printf '@a/1\nAC\n+\nIJ\n' > one; printf '@a/2\nGT\n+\nKL\n' > two; printf '@a\nAC\n+\nIJ\n' > raw.fq
readreplay derive -q -o pair one two one two; readreplay derive -q -o m raw.fq raw.fq
ln -s same.fq link.fq
expect_fail "an output that is a link to a missing file is refused (would be the same file as -2)" "link to a file that does not exist" readreplay apply -q -1 link.fq -2 same.fq pair one two
[ ! -e same.fq ] && ok "nothing was written for the refused pair of outputs" || bad "refused outputs: a file was written"
ln raw.fq ./-; cp raw.fq raw.keep
expect_fail "--stats - is refused (no file named '-' is written)" "not a file name" readreplay verify -q --stats - m raw.fq
same "raw file linked as '-' is unchanged" raw.fq raw.keep; rm -f ./-
readreplay derive -q -o 'mask;one.rrm' raw.fq raw.fq; cp 'mask;one.rrm' mask.keep
expect_fail "a mask with ';' in its name is not overwritten by apply -o" "one of the input files" readreplay apply -q -o 'mask;one.rrm' 'mask;one.rrm' raw.fq
same "that mask is unchanged" 'mask;one.rrm' mask.keep
mkdir sd; expect_fail "--stats onto a folder is refused" "is a folder" readreplay verify -q --stats sd m raw.fq
bash -c 'p=t.rrm.tmp$$; cp raw.fq "$p"; echo "$p" > name; exec readreplay derive -q -o t.rrm "$p" raw.fq' && same "a raw file named like the old temporary mask survives derive" "$(cat name)" raw.keep \
    || bad "derive with a raw file named MASK.tmpPID"
ls t.rrm.tmp?????? > /dev/null 2>&1 && bad "temporary mask left behind" || ok "no temporary mask left behind"
: | gzip -n > empty.gz; readreplay derive -q -o two.rrm 'raw.fq;empty.gz' raw.fq
expect_fail "verify --no-size-check still needs every recorded file" "exactly the recorded files" readreplay verify -q --no-size-check two.rrm raw.fq
expect_ok "verify with every recorded file" readreplay verify -q two.rrm 'raw.fq;empty.gz'
printf '{not-json}\n' > bad.json; printf '{"a": [1, -2.5e3, "x\\n", {"b": null}], "c": true}\n' > good.json
expect_fail "--meta that is no JSON object is refused" "one JSON object" readreplay derive -q -o j.rrm --meta bad.json raw.fq raw.fq
readreplay derive -q -o j.rrm --meta good.json raw.fq raw.fq && readreplay info j.rrm | python3 -c 'import json,sys; d=json.load(sys.stdin); assert d["meta"]["provenance"]["c"] is True' \
    && ok "--meta JSON object is kept and info stays valid JSON" || bad "--meta JSON object"
# raw files with the same bases but other read boundaries, names or untrimmed bases
printf '@a\nAC\n+\nIJ\n@b\nGT\n+\nKL\n' > b_raw; printf '@a\nA\n+\nI\n@b\nCGT\n+\nJKL\n' > b_other
readreplay derive -q -o b.rrm b_raw b_raw
expect_fail "same bases in reads of other lengths are refused" "raw reads differ" readreplay apply -q -o b_out b.rrm b_other
[ ! -e b_out ] && ok "...and the output is removed" || bad "output of a refused replay left"
mkdir -p bd; printf '@a\nACGT\n+\nIIII\n@b\nGGCC\n+\nFFFF\n' > bd/R1.fq; printf '@a\nTTTT\n+\nIIII\n@b\nAAAA\n+\nFFFF\n' > bd/R2.fq
printf '@a\nACG\n+\nIII\n@b\nTGGCC\n+\nIFFFF\n' > bd/alt.fq
printf 'a#0/1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\na#0/2\t4\t*\t0\t0\t*\t*\t0\t0\tTTTT\tIIII\nb#0/1\t4\t*\t0\t0\t*\t*\t0\t0\tGGCC\tFFFF\nb#0/2\t4\t*\t0\t0\t*\t*\t0\t0\tAAAA\tFFFF\n' > bd/aln.sam
readreplay from-sam -q -o bd/m.rrm bd/R1.fq bd/R2.fq < bd/aln.sam
expect_ok "a from-sam mask with the dehosted set replays it" readreplay apply -q --reads dehosted -o /dev/null bd/m.rrm bd/R1.fq bd/R2.fq
expect_fail "...and refuses the same bases in reads of other lengths for the dehosted set" "raw reads differ" readreplay apply -q --reads dehosted -o /dev/null bd/m.rrm bd/alt.fq bd/R2.fq
sed 's/@a/@z/' b_raw > b_ren
expect_fail "another read name is refused" "raw reads differ" readreplay apply -q -o /dev/null b.rrm b_ren
printf '@r\nACGT\n+\nIIII\n' > nt_orig; printf '@r\nCG\n+\nII\n' > nt_cut; sed 's/ACGT/TCGA/' nt_orig > nt_changed
readreplay derive -q -o nt.rrm nt_orig nt_cut
expect_fail "--no-trim: changed bases outside the kept part are refused" "raw reads differ" readreplay apply -q --no-trim -o /dev/null nt.rrm nt_changed
printf '@a x\nAC\n+\nIJ\n@b y\nGT\n+\nKL\n' > b_com; readreplay derive -q -o bc.rrm b_com b_com
printf '@a u\nAC\n+\nIJ\n@b v\nGT\n+\nKL\n' > b_com2
expect_ok "another text after the read name does not matter for the usual names" readreplay apply -q -o /dev/null bc.rrm b_com2
expect_fail "...but is refused with --names raw, which writes it" "header lines" readreplay apply -q --names raw -o /dev/null bc.rrm b_com2
expect_fail "...and by verify" "header lines|MD5" readreplay verify -q bc.rrm b_com2
readreplay info b.rrm | grep -q '"raw_read_checksum": true' && ok "info reports the checksum of the raw reads" || bad "info: raw_read_checksum"
# a file added to one folder must not silently stand for another folder's file
mkdir A B; printf '@a\nAC\n+\nIJ\n' > A/a.fq; printf '@b\nGT\n+\nKL\n' > B/b.fq; printf '@c\nTT\n+\nII\n' > B/c.fq
cat A/a.fq B/b.fq B/c.fq > all; readreplay derive -q -o ab.rrm 'A;B' all
: > A/zzz.fq; expect_ok "an unrelated file added to a folder does not matter" readreplay verify -q ab.rrm 'A;B'
sed 's/@b/@x/' B/b.fq > A/b.fq
expect_fail "a recorded name added to an earlier folder: refused, not guessed" "more than one way" readreplay apply -q -o /dev/null ab.rrm 'A;B'
expect_ok "the files themselves still work" readreplay verify -q ab.rrm 'A/a.fq;B/b.fq;B/c.fq'
# many folders with the same file names: resolved at once, not by trying every split
for d in $(seq 10 29); do mkdir -p many/d$d; for j in 0 1 2 3 4; do printf '@r_%s_%s\nACGT\n+\nIIII\n' "$d" "$j" > many/d$d/c$j.fq; done; done
cat many/d*/c*.fq > many/all.fq; spec=$(printf 'many/d%s;' $(seq 10 29))
readreplay derive -q -o many.rrm "$spec" many/all.fq
timeout 20 readreplay verify -q many.rrm "$spec" && ok "20 folders with 5 equally named files each are resolved quickly" || bad "20 folders with equal file names: failed or took more than 20 s"
# two folders with thousands of equally named files
mkdir -p big/d1; for i in $(seq 3000); do printf '@r%s\nACGT\n+\nIIII\n' "$i" > big/d1/f$i.fq; done
mkdir -p big/d2; for i in $(seq 3000); do sed 's/^@r/@s/' big/d1/f$i.fq > big/d2/f$i.fq; done
readreplay derive -q -o big.rrm 'big/d1;big/d2' 'big/d1;big/d2'
timeout 15 readreplay verify -q big.rrm 'big/d1;big/d2' && ok "2 folders with 3000 equally named files each are resolved quickly" || bad "2 folders with 3000 equal file names: failed or took more than 15 s"
rm many/d29/c4.fq
timeout 20 readreplay verify -q many.rrm "$spec" 2> many.err; [ $? -eq 1 ] && grep -q "do not hold" many.err && ok "...and a missing file is reported quickly" || bad "20 folders, one file missing"
# two empty named pipes, read in either order
: > e1; : > e2; mkfifo p1 p2; hang=0
for order in 'p1 p2' 'p2 p1'; do
    # shellcheck disable=SC2086
    timeout 10 cat $order > /dev/null & rd=$!
    timeout 5 readreplay apply -q -1 p1 -2 p2 - e1 e2 || hang=$((hang + 1)); wait $rd
done
[ "$hang" -eq 0 ] && ok "two empty named pipes end, whichever is read first" || bad "two empty named pipes: $hang of 2 orders hung"
) > rv.log 2>&1; grep -E '^(PASS|FAIL|      )' rv.log
# counted in one pass; a missing or empty log is a failure, not "nothing failed"
if [ -s rv.log ]; then
    read -r RVP RVF < <(awk '/^PASS/ { p++ } /^FAIL/ { f++ } END { print p + 0, f + 0 }' rv.log)
    PASS=$((PASS + RVP)); FAIL=$((FAIL + RVF))
    [ "$((RVP + RVF))" -gt 0 ] || bad "the block of review cases reported nothing"
else
    bad "the block of review cases wrote no log"
fi
same "mixed input formats give identical stream" all.fq all2.fq

# ---------- derive: order of the cleaned reads, trims, duplicates, bad input (no external tools needed) ----------
python3 - dv <<'PYEOF' || bad "derive test data"
import gzip, os, random, sys
out = sys.argv[1]; rng = random.Random(5); os.makedirs(out, exist_ok=True)
def recs(mate):
    r = []
    for lane in (1, 2):
        L = gzip.open(f"sample_L00{lane}_R{mate}.fastq.gz", "rt").read().split("\n")
        r += [(L[i][1:], L[i + 1], L[i + 3]) for i in range(0, len(L) - 3, 4)]
    return r
raw = list(zip(recs(1), recs(2)))
def cut(r, m, five, three):
    n, s, q = r
    a = rng.randint(1, 60) if rng.random() < five else 0
    b = rng.randint(1, 60) if rng.random() < three else 0
    if rng.random() < 0.02: b = len(s) - a - rng.randint(0, 40)       # shorter than the search anchor, or empty
    return [n.split()[0], f"/{m}", s[a:len(s) - b], q[a:len(q) - b]]
def clean(five, three, keep=0.8): return [[cut(r[0], 1, five, three), cut(r[1], 2, five, three)] for r in raw if rng.random() < keep]
def write(name, recs, m):
    with open(f"{out}/{name}_{m + 1}.fq", "w") as f:
        for r in recs: f.write(f"@{r[m][0]}{r[m][1]}\n{r[m][2]}\n+\n{r[m][3]}\n")
def both(name, a, b=None):
    write(name, a, 0); write(name, b or a, 1)
c = clean(0.3, 0.4); s = rng.sample(c, len(c)); n = len(c)
both("c", c); both("same", s); both("r2shuf", c, s); both("swap", c[n // 2:] + c[:n // 2])
both("late", c, c[:-2] + [c[-1], c[-2]]); both("notrim", clean(-1, -1, 2)); both("t5", clean(1, -1))
both("dup", c + [c[5]]); both("dup2", c, c[:-1] + [c[5]]); both("miss2", c[:9] + c[10:], c[:19] + c[20:])
kd = [[[(r[m][0] + f" {m + 1}:N:0:ACGTACGT+TTGCAGCA").replace(" ", "."), f"#0/{m + 1}"] + r[m][2:] for m in (0, 1)] for r in c]
both("kd", kd)
x = [[list(m) for m in r] for r in c]; k = next(i for i in range(40, n) if len(x[i][1][3]) > 5)
x[k][1][3] = x[k][1][3][:-1] + "~"; both("alt", x)
i = next(i for i, r in enumerate(raw) if r[0][0].split()[0] == c[5][0][0])
for m in (0, 1):                                                      # raw input with a kept pair twice / without a kept pair
    for name, rr in (("rawdup", raw + [raw[i]]), ("rawmiss", raw[:i] + raw[i + 1:])):
        with open(f"{out}/{name}_{m + 1}.fq", "w") as f:
            for r in rr: f.write(f"@{r[m][0]}\n{r[m][1]}\n+\n{r[m][2]}\n")
PYEOF
dv() { # description, cleaned set, reference set, derive options...: the derived mask rebuilds the reference reads
    local d=$1 c=$2 ref=$3; shift 3
    if readreplay derive -q "$@" -o "dv/$c.rrm" "$R1" "$R2" "dv/${c}_1.fq" "dv/${c}_2.fq" 2> dv/err \
       && readreplay apply -q --names core -1 dv/a1.fq -2 dv/a2.fq "dv/$c.rrm" "$R1" "$R2" 2>> dv/err \
       && cmp -s dv/a1.fq <(sed '1~4s,/[12]$,,' "dv/${ref}_1.fq") && cmp -s dv/a2.fq <(sed '1~4s,/[12]$,,' "dv/${ref}_2.fq"); then ok "derive: $d"
    else bad "derive: $d ($(tail -1 dv/err))"; fi
}
dv "cleaned reads in raw order (both ends trimmed, empty and very short reads)" c c
dv "shuffled, R1 and R2 in the same order" same c
dv "R1 in raw order, R2 shuffled" r2shuf c
dv "second half before the first" swap c
dv "R2 order differs in the last two reads only" late c
dv "all pairs kept, none trimmed" notrim notrim
dv "5' trims only" t5 t5
dv "KneadData names made of the whole header" kd c --name-style kneaddata
expect_ok "derive: single-end from R2" readreplay derive -q -o dv/se.rrm "$R2" dv/same_2.fq
readreplay apply -q --names core -o dv/se.fq dv/se.rrm "$R2" && cmp -s dv/se.fq <(sed '1~4s,/[12]$,,' dv/c_2.fq) \
    && ok "derive: single-end mask rebuilds the reads" || bad "derive: single-end mask"
mkfifo dv/p1 dv/p2
( cat dv/c_1.fq > dv/p1; cat dv/c_2.fq > dv/p2 ) & cp=$!
if timeout 60 readreplay derive -q -o dv/pipe.rrm "$R1" "$R2" dv/p1 dv/p2 && [ "$(readreplay info dv/pipe.rrm | grep -o '"checksum": "[0-9a-f]*"')" = "$(readreplay info dv/c.rrm | grep -o '"checksum": "[0-9a-f]*"')" ]; then
    ok "derive: cleaned reads from named pipes, R1 written before R2"
else bad "derive: named pipes"; fi
kill $cp 2> /dev/null; wait $cp 2> /dev/null
expect_fail "derive: a name twice in the cleaned files is refused" "duplicate read name in dv/dup_[12].fq" readreplay derive -q -o x.rrm "$R1" "$R2" dv/dup_1.fq dv/dup_2.fq
expect_fail "derive: a name twice in cleaned R2 only is refused" "duplicate read name in dv/dup2_2.fq" readreplay derive -q -o x.rrm "$R1" "$R2" dv/dup2_1.fq dv/dup2_2.fq
expect_fail "derive: a pair with one mate missing from the cleaned files is refused" "only one of the cleaned files" readreplay derive -q -o x.rrm "$R1" "$R2" dv/miss2_1.fq dv/miss2_2.fq
expect_fail "derive: an altered quality value is refused" "R2 read .* not an unmodified substring" readreplay derive -q -o x.rrm "$R1" "$R2" dv/alt_1.fq dv/alt_2.fq
expect_fail "derive: a kept pair twice in the raw input is refused" "raw input contains the read name .* twice" readreplay derive -q -o x.rrm dv/rawdup_1.fq dv/rawdup_2.fq dv/c_1.fq dv/c_2.fq
expect_fail "derive: a cleaned pair absent from the raw input is refused" "1 cleaned pairs were not found" readreplay derive -q -o x.rrm dv/rawmiss_1.fq dv/rawmiss_2.fq dv/c_1.fq dv/c_2.fq
expect_fail "derive: whole-header names need --name-style kneaddata" "try --name-style kneaddata" readreplay derive -q -o x.rrm "$R1" "$R2" dv/kd_1.fq dv/kd_2.fq

if [ "$HAVE_PIPE" -eq 1 ]; then
    bowtie2-build -q host.fa host > /dev/null 2>&1 || bad "bowtie2-build"
    # ---------- first run ----------
    expect_ok "readreplay-clean (KneadData defaults)" readreplay-clean -1 "$R1" -2 "$R2" -x host -o s.rrm -t 2 \
        --emit1 e1.fq --emit2 e2.fq --stats s.json
    expect_ok "apply reproduces emitted reads" readreplay apply -q -1 a1.fq -2 a2.fq s.rrm "$R1" "$R2"
    mkdir -p ill1 ill2; cp sample_L00[12]_R1.fastq.gz ill1/; cp sample_L00[12]_R2.fastq.gz ill2/
    expect_ok "folders with Illumina lanes: readreplay-clean -1 DIR -2 DIR" readreplay-clean -1 ill1 -2 ill2 -x host -o ill.rrm -t 2 --emit1 ill_1.fq --emit2 ill_2.fq
    readreplay apply -q -1 ill_a1.fq -2 ill_a2.fq s.rrm "$R1" "$R2"
    same "folders with Illumina lanes == list of files" ill_1.fq ill_a1.fq
    same "apply R1 == first-run R1" a1.fq e1.fq
    same "apply R2 == first-run R2" a2.fq e2.fq
    readreplay apply -q s.rrm "$R1" "$R2" > inter.fq
    paste -d '\n' <(paste - - - - < e1.fq) <(paste - - - - < e2.fq) | tr '\t' '\n' > inter_ref.fq
    same "interleaved output == pairs of split output" inter.fq inter_ref.fq
    expect_ok "verify (checksum + MD5)" readreplay verify -q s.rrm "$R1" "$R2"
    expect_ok "info is valid JSON" bash -c "readreplay info --trim-histogram s.rrm | python3 -m json.tool > /dev/null"
    # ---------- derive from stored cleaned reads (shuffled order) ----------
    paste - - - - < e1.fq | shuf --random-source=<(yes) | tr '\t' '\n' > shuf1.fq
    paste - - - - < e2.fq | shuf --random-source=<(yes 2) | tr '\t' '\n' > shuf2.fq
    expect_ok "derive from shuffled cleaned reads" readreplay derive -q -o d.rrm "$R1" "$R2" shuf1.fq shuf2.fq
    a=$(readreplay info s.rrm | python3 -c 'import json,sys; d=json.load(sys.stdin); print(d["checksum"], d["pairs_kept"])')
    b=$(readreplay info d.rrm | python3 -c 'import json,sys; d=json.load(sys.stdin); print(d["checksum"], d["pairs_kept"])')
    [ "$a" = "$b" ] && ok "derived mask == first-run mask (checksum, pairs)" || bad "derived mask differs ($a / $b)"
    # ---------- 5' trimming ----------
    expect_ok "readreplay-clean with HEADCROP (5' trimming)" readreplay-clean -1 "$R1" -2 "$R2" -x host -o h.rrm -t 2 \
        --trimmomatic-options "HEADCROP:7 SLIDINGWINDOW:4:20 MINLEN:50" --emit h.fq --stats h.json
    grep -q '"five_prime_trimming": true' h.json && ok "5' trims recorded" || bad "5' trims not recorded"
    readreplay apply -q h.rrm "$R1" "$R2" > h_apply.fq
    same "apply with 5' trims == first run" h_apply.fq h.fq
    awk 'NR%8>=1 && NR%8<=4' h.fq > h1.fq; awk 'NR%8==0 || NR%8>=5' h.fq > h2.fq
    expect_ok "derive with 5' trims" readreplay derive -q -o hd.rrm "$R1" "$R2" h1.fq h2.fq
    readreplay apply -q hd.rrm "$R1" "$R2" > hd_apply.fq
    same "derive with 5' trims round trip" hd_apply.fq h.fq
    # ---------- read set "dehosted" (host removed, untrimmed; recorded by default in one bowtie2 run) ----------
    norm() { awk 'NR%4==1{n=$1; sub(/^@/,"",n); sub(/\/[12]$/,"",n); sub(/#0$/,"",n)} NR%4==2{q=$0} NR%4==0{print n"\t"q"\t"$0}' "$1"; }
    expect_ok "readreplay-clean --no-dehosted" readreplay-clean -1 "$R1" -2 "$R2" -x host -o n.rrm -t 2 --no-dehosted \
        --emit1 ne1.fq --emit2 ne2.fq --stats n.json
    same "the dehosted screening does not change the clean reads (R1)" ne1.fq e1.fq
    same "the dehosted screening does not change the clean reads (R2)" ne2.fq e2.fq
    IFS=';' read -r -a L1 <<< "$R1"; IFS=';' read -r -a L2 <<< "$R2"
    zcat "${L1[@]}" > x_raw1.fq; zcat "${L2[@]}" > x_raw2.fq
    readreplay apply -q --reads dehosted -1 xd1.fq -2 xd2.fq s.rrm "$R1" "$R2"
    norm xd1.fq | cut -f1 | sort > xd_names
    awk '$2=="microbe"{print $1}' truth.tsv | sort > x_microbe
    cmp -s xd_names x_microbe && ok "--reads dehosted keeps exactly the non-host pairs (ground truth)" \
        || bad "--reads dehosted: $(comm -3 xd_names x_microbe | wc -l) pairs differ from the ground truth"
    if cmp -s <(norm xd1.fq) <(norm x_raw1.fq | awk -F'\t' 'NR==FNR{k[$1]=1; next} ($1 in k)' xd_names -) \
       && cmp -s <(norm xd2.fq) <(norm x_raw2.fq | awk -F'\t' 'NR==FNR{k[$1]=1; next} ($1 in k)' xd_names -); then
        ok "--reads dehosted reads are the raw reads at full length"
    else bad "--reads dehosted reads differ from the raw reads"; fi
    grep -q '"pairs_screened_host": [1-9]' s.json && ok "host reads among the pairs removed by trimming were found" \
        || bad "no host reads found among the pairs removed by trimming"
    nb=$(awk '/reads; of these:/{print $1; exit}' s.bowtie2.log)
    [ "$nb" = 12000 ] && ok "one bowtie2 run aligned all 6000 raw pairs" || bad "bowtie2 aligned $nb reads, expected 12000"
    expect_ok "verify checks clean and dehosted" bash -c "readreplay verify --stats xv.json s.rrm '$R1' '$R2' && grep -q '\"clean\", \"dehosted\"' xv.json"
    a=$(readreplay info n.rrm | python3 -c 'import json,sys; print(json.load(sys.stdin)["file_bytes"])')
    b=$(readreplay info s.rrm | python3 -c 'import json,sys; print(json.load(sys.stdin)["file_bytes"])')
    echo "      mask bytes: --no-dehosted $a, default $b"
    expect_fail "--reads dehosted needs the host record" "does not record" readreplay apply -q --reads dehosted -o /dev/null n.rrm "$R1" "$R2"
    expect_fail "--no-trim with --reads dehosted is refused" "no-trim" readreplay apply -q --no-trim --reads dehosted -o /dev/null s.rrm "$R1" "$R2"
    # a base changed in a read that only the dehosted set contains (removed by trimming, not host)
    readreplay apply -q --names plain -1 xk1.fq -2 xk2.fq s.rrm "$R1" "$R2"
    norm xk1.fq | cut -f1 | sort > xk_names
    victim=$(comm -23 x_microbe xk_names | head -1)
    awk -v v="@$victim" 'f{ $0 = (substr($0,1,1)=="A" ? "C" : "A") substr($0,2); f=0 } index($0, v" ")==1 {f=1} {print}' x_raw1.fq > x_mod1.fq
    expect_fail "a change in a pair removed by trimming is refused too (checksum of the raw reads)" "raw reads differ" readreplay apply -q --no-size-check -o /dev/null s.rrm x_mod1.fq x_raw2.fq
    expect_fail "...and verify detects it" "dehosted|raw reads differ" readreplay verify -q --no-size-check s.rrm x_mod1.fq x_raw2.fq
    # --no-trim checks the raw files too (through the clean checksum)
    kvictim=$(head -1 xk_names)
    awk -v v="@$kvictim" 'f{ $0 = (substr($0,1,1)=="A" ? "C" : "A") substr($0,2); f=0 } index($0, v" ")==1 {f=1} {print}' x_raw1.fq > x_modk1.fq
    expect_fail "--no-trim detects a changed base in a kept read" "checksum" readreplay apply -q --no-trim --no-size-check -o /dev/null s.rrm x_modk1.fq x_raw2.fq
    readreplay apply -q --no-trim --stats xnt.json -o /dev/null s.rrm "$R1" "$R2"
    grep -q '"checksum": "ok"' xnt.json && ok "--no-trim reports checksum ok" || bad "--no-trim does not check the checksum"
    # the steps by hand: Trimmomatic, join-trimmed, bowtie2, from-sam
    TOPTS=$(python3 -c 'import json,sys; print(json.load(sys.stdin)["meta"]["provenance"]["trimming"]["steps"])' < <(readreplay info s.rrm))
    read -r -a TA <<< "$TOPTS"
    TJ=${TRIMMOMATIC_JAR:-}
    trimmo() { if [ -n "$TJ" ]; then java -jar "$TJ" "$@"; else trimmomatic "$@"; fi; }
    readreplay apply -q --names kneaddata -1 x_kn1.fq -2 x_kn2.fq - "$R1" "$R2"
    trimmo PE -threads 2 -phred33 x_kn1.fq x_kn2.fq xt1.fq /dev/null xt2.fq /dev/null "${TA[@]}" > /dev/null 2>&1
    expect_ok "join-trimmed" bash -c "readreplay join-trimmed -q -o x_join.fq '$R1' '$R2' xt1.fq xt2.fq"
    bowtie2 -p 2 --reorder --no-hd --very-sensitive-local -x host -U x_join.fq 2> /dev/null > x_join.sam
    expect_ok "from-sam on the joined alignment" readreplay from-sam -q -o xs.rrm "$R1" "$R2" x_join.sam
    readreplay apply -q --reads dehosted -1 xs_d1.fq -2 xs_d2.fq xs.rrm "$R1" "$R2"
    same "steps by hand == readreplay-clean (dehosted R1)" xs_d1.fq xd1.fq
    # alignment of the trimmed pairs only: clean set recorded, dehosted set left out with a note
    readreplay apply -q --names kneaddata -o x_tonly.fq - xt1.fq xt2.fq
    bowtie2 -p 2 --reorder --no-hd --very-sensitive-local -x host -U x_tonly.fq 2> /dev/null > x_tonly.sam
    expect_ok "from-sam without the removed pairs notes that dehosted is not recorded" \
        bash -c "readreplay from-sam -o xt.rrm '$R1' '$R2' x_tonly.sam 2>&1 | grep -q 'dehosted set is not recorded'"
    readreplay info xt.rrm | grep -q '"read_sets": \["clean"\]' && ok "...and the mask offers the clean set only" || bad "mask from a partial SAM offers dehosted"
    # failure cases
    paste - - - - < xt1.fq | shuf --random-source=<(yes) | tr '\t' '\n' > xt1_shuf.fq
    paste - - - - < xt2.fq | shuf --random-source=<(yes) | tr '\t' '\n' > xt2_shuf.fq
    expect_fail "join-trimmed rejects trimmed reads out of order" "out of order|not among" readreplay join-trimmed -q -o /dev/null "$R1" "$R2" xt1_shuf.fq xt2_shuf.fq
    awk -F'\t' 'BEGIN{OFS="\t"} !done && $1 ~ /#Q\/1$/ {$10=substr($10,2); $11=substr($11,2); done=1} {print}' x_join.sam > x_bad.sam
    expect_fail "from-sam rejects a #Q read that is not full length" "full-length" readreplay from-sam -q -o x_bad.rrm "$R1" "$R2" x_bad.sam
    if [ -x "${RR_OLD:-}" ]; then
        "$RR_OLD" apply -q -1 xo1.fq -2 xo2.fq s.rrm "$R1" "$R2" && cmp -s xo1.fq a1.fq && cmp -s xo2.fq a2.fq \
            && ok "an older readreplay ($("$RR_OLD" version | awk '{print $2}')) reads the new masks: same clean reads" \
            || bad "older readreplay cannot read the new masks"
    else skip "RR_OLD not set: compatibility with an older readreplay"; fi
    # ---------- KneadData equivalence ----------
    if command -v kneaddata >/dev/null; then
        IFS=';' read -r -a K1 <<< "$R1"; IFS=';' read -r -a K2 <<< "$R2"
        zcat "${K1[@]}" | awk 'NR%4==1{sub(/[ \t].*$/,"")}{print}' > kin_1.fq
        zcat "${K2[@]}" | awk 'NR%4==1{sub(/[ \t].*$/,"")}{print}' > kin_2.fq
        tdir=${TRIMMOMATIC_JAR:+$(dirname "$TRIMMOMATIC_JAR")}
        if kneaddata --input1 kin_1.fq --input2 kin_2.fq --reference-db host --output kd --output-prefix kd \
             --threads 2 --bypass-trf ${tdir:+--trimmomatic "$tdir"} > kd.log 2>&1; then
            for m in 1 2; do
                [ "$(recsum "kd/kd_paired_$m.fastq")" = "$(recsum "e$m.fq")" ] \
                    && ok "KneadData 0.12 paired_$m == readreplay (sorted md5)" || bad "KneadData paired_$m differs"
            done
        else
            bad "KneadData run failed (see $W/kd.log)"
        fi
        # raw Casava 1.8 headers (with a space): KneadData 0.12.0 turns the space into '.', so R1 and
        # R2 no longer pair up (all reads end as orphans); fixed in KneadData 0.12.1
        kv=$(kneaddata --version 2>&1 | awk '{print $NF}' | tail -1)
        if [ "$kv" != "v0.12.0" ]; then
            zcat "${K1[@]}" > kraw_1.fq; zcat "${K2[@]}" > kraw_2.fq
            if kneaddata --input1 kraw_1.fq --input2 kraw_2.fq --reference-db host --output kdr --output-prefix kdr \
                 --threads 2 --bypass-trf ${tdir:+--trimmomatic "$tdir"} > kdr.log 2>&1; then
                for m in 1 2; do
                    [ -s "kdr/kdr_paired_$m.fastq" ] && [ "$(recsum "kdr/kdr_paired_$m.fastq")" = "$(recsum "e$m.fq")" ] \
                        && ok "KneadData $kv on raw Casava headers: paired_$m == readreplay, names included" \
                        || bad "KneadData $kv on raw Casava headers: paired_$m differs"
                done
            else
                bad "KneadData run on raw headers failed (see $W/kdr.log)"
            fi
        else
            skip "KneadData 0.12.0 cannot pair raw Casava 1.8 headers (fixed in 0.12.1): raw-header test"
        fi
    else
        skip "KneadData not installed: equivalence test"
    fi
    # ---------- single-end reads ----------
    expect_ok "readreplay-clean -U (single-end)" readreplay-clean -U "$R1" -x host -o se.rrm -t 2 --emit se_e.fq --stats se.json
    readreplay info se.rrm > se_info.json
    grep -q '"layout": "single"' se_info.json && grep -q '"read_sets": \["clean", "dehosted"\]' se_info.json \
        && ok "single-end mask: layout single, clean and dehosted sets" || bad "single-end mask info"
    expect_ok "single-end apply" readreplay apply -q -o se_a.fq se.rrm "$R1"
    same "single-end apply == first-run output" se_a.fq se_e.fq
    expect_ok "single-end verify (checksums + MD5)" readreplay verify -q se.rrm "$R1"
    expect_ok "single-end apply --reads dehosted" readreplay apply -q --reads dehosted --names core -o se_dh.fq se.rrm "$R1"
    awk 'NR%4==1{print substr($1,2)}' se_dh.fq | sort > se_dh_names
    cmp -s se_dh_names x_microbe && ok "single-end dehosted set == the non-host reads (ground truth)" \
        || bad "single-end dehosted: $(comm -3 se_dh_names x_microbe | wc -l) reads differ from the ground truth"
    readreplay apply -q --names core -o se_raw.fq - "$R1"
    python3 - se_dh.fq se_raw.fq <<'PYEOF' && ok "single-end dehosted reads are the untrimmed raw reads" || bad "single-end dehosted reads are not full length"
import sys
def recs(p):
    L = open(p).read().split("\n")
    return {L[i][1:].split()[0]: (L[i + 1], L[i + 3]) for i in range(0, len(L) - 3, 4)}
d, r = recs(sys.argv[1]), recs(sys.argv[2])
sys.exit(0 if d and all(r[k] == v for k, v in d.items()) else 1)
PYEOF
    expect_ok "single-end derive from the cleaned reads" readreplay derive -q -o se_d.rrm "$R1" se_e.fq
    [ "$(readreplay info se_d.rrm | grep -o '"checksum": "[0-9a-f]*"')" = "$(grep -o '"checksum": "[0-9a-f]*"' se_info.json)" ] \
        && ok "single-end derive: same checksum as the first run" || bad "single-end derive checksum differs"
    expect_ok "readreplay-clean -U --no-dehosted" readreplay-clean -U "$R1" -x host -o se_nodh.rrm -t 2 --no-dehosted
    readreplay info se_nodh.rrm | grep -q '"read_sets": \["clean"\]' && \
        [ "$(readreplay info se_nodh.rrm | grep -o '"checksum": "[0-9a-f]*"')" = "$(grep -o '"checksum": "[0-9a-f]*"' se_info.json)" ] \
        && ok "single-end --no-dehosted: clean set only, same checksum" || bad "single-end --no-dehosted"
    expect_fail "single-end mask with R1 and R2 is refused" "single-end mask" readreplay apply -q -o x.fq se.rrm "$R1" "$R2"
    expect_fail "paired mask with one input is refused" "paired-end mask" readreplay apply -q -o x.fq s.rrm "$R1"
    expect_fail "single-end mask on the wrong reads (R2) is refused" "checksum|bytes|files" readreplay apply -q -o x.fq se.rrm "$R2"
    expect_fail "-1/-2 with a single-end mask is refused" "single-end" readreplay apply -q -1 x1.fq -2 x2.fq se.rrm "$R1"
    if [ -x "${RR_OLD:-}" ]; then
        expect_fail "an older readreplay refuses single-end masks (unknown required section)" "unknown required section" \
            "$RR_OLD" apply -q -o x.fq se.rrm "$R1" "$R2"
    fi
    if command -v kneaddata >/dev/null; then
        kv=$(kneaddata --version 2>&1 | awk '{print $NF}' | tail -1)
        # headers without spaces work with every KneadData 0.12; raw Casava headers only from 0.12.1 on
        for inp in kin_1.fq kraw_1.fq; do
            [ "$inp" = kraw_1.fq ] && { [ "$kv" = v0.12.0 ] && continue; [ -s kraw_1.fq ] || zcat "${K1[@]}" > kraw_1.fq; }
            o=kdse_${inp%.fq}
            if kneaddata --unpaired "$inp" --reference-db host --output "$o" --output-prefix "$o" \
                 --threads 2 --bypass-trf ${tdir:+--trimmomatic "$tdir"} > "$o.log" 2>&1; then
                [ "$(recsum "$o/$o.fastq")" = "$(recsum se_e.fq)" ] \
                    && ok "KneadData $kv single-end ($inp) == readreplay -U, names included (sorted md5)" \
                    || bad "KneadData $kv single-end ($inp) differs"
            else
                bad "KneadData single-end run failed (see $W/$o.log)"
            fi
        done
    fi
    # ---------- folders as input of readreplay-clean (default trimming needs the first read length) ----------
    mkdir -p dir1 dir2; IFS=';' read -r -a L1 <<< "$R1"; IFS=';' read -r -a L2 <<< "$R2"
    cp "${L1[@]}" dir1/; cp "${L2[@]}" dir2/
    expect_ok "readreplay-clean with folders for R1 and R2" readreplay-clean -1 dir1 -2 dir2 -x host -o dirs.rrm -t 2
    [ "$(readreplay info dirs.rrm | grep -o '"checksum": "[0-9a-f]*"')" = "$(readreplay info s.rrm | grep -o '"checksum": "[0-9a-f]*"')" ] \
        && ok "folders: same checksum as the list of files" || bad "folders: checksum differs from the list of files"
    # ---------- masks from other host-removal tools (derive) ----------
    IFS=';' read -r -a L1 <<< "$R1"; IFS=';' read -r -a L2 <<< "$R2"
    zcat "${L1[@]}" > o_raw_1.fq; zcat "${L2[@]}" > o_raw_2.fq
    seqqual() { zcat -f "$1" | awk 'NR%4==2{s=$0} NR%4==0{print s"\t"$0}' | sort | md5sum; }
    other_tool() { # name, cleaned R1, cleaned R2
        if readreplay derive -q -o "o_$1.rrm" "$R1" "$R2" "$2" "$3" 2> "o_$1.err"; then
            readreplay apply -q -1 "o_$1_a1.fq" -2 "o_$1_a2.fq" "o_$1.rrm" "$R1" "$R2"
            if [ "$(seqqual "$2")" = "$(seqqual "o_$1_a1.fq")" ] && [ "$(seqqual "$3")" = "$(seqqual "o_$1_a2.fq")" ]; then
                ok "$1: derive + apply == tool output (sorted sequence+quality)"
            else bad "$1: replay differs from tool output"; fi
        else bad "$1: derive failed ($(tail -1 "o_$1.err"))"; fi
    }
    if command -v hostile >/dev/null && command -v samtools >/dev/null; then
        if hostile clean --fastq1 o_raw_1.fq --fastq2 o_raw_2.fq --index host --aligner bowtie2 --airplane \
             -o o_hostile --force > o_hostile.json 2> o_hostile.log; then
            other_tool hostile o_hostile/o_raw_1.clean_1.fastq.gz o_hostile/o_raw_2.clean_2.fastq.gz
            hostile clean --fastq1 o_raw_1.fq --fastq2 o_raw_2.fq --index host --aligner bowtie2 --airplane \
                -o o_hostile_rn --rename --force > /dev/null 2>&1
            expect_fail "hostile --rename: derive refuses renamed reads" "renaming" \
                readreplay derive -q -o x.rrm "$R1" "$R2" o_hostile_rn/o_raw_1.clean_1.fastq.gz o_hostile_rn/o_raw_2.clean_2.fastq.gz
        else bad "hostile run failed (see $W/o_hostile.log)"; fi
    else
        skip "Hostile/samtools not installed: derive from Hostile output"
    fi
    if command -v deacon >/dev/null; then
        if deacon index build host.fa > o_host.idx 2> o_deacon.log \
             && deacon filter -q -d o_host.idx o_raw_1.fq o_raw_2.fq -o o_deacon_1.fq -O o_deacon_2.fq 2>> o_deacon.log; then
            other_tool deacon o_deacon_1.fq o_deacon_2.fq
        else bad "deacon run failed (see $W/o_deacon.log)"; fi
    else
        skip "Deacon not installed: derive from Deacon output"
    fi
    # ---------- failure cases ----------
    expect_fail "swapped R1/R2 are rejected" "swapped|differ|checksum|size" readreplay apply -q -o /dev/null s.rrm "$R2" "$R1"
    expect_fail "swapped R1/R2 without size check fail on checksum" "checksum|exceed|differ" \
        readreplay apply -q --no-size-check -o /dev/null s.rrm "$R2" "$R1"
    rm -f fail_1.fq fail_2.fq
    readreplay apply -q --no-size-check -1 fail_1.fq -2 fail_2.fq s.rrm "$R2" "$R1" 2> /dev/null
    if [ $? -ne 0 ] && [ ! -e fail_1.fq ] && [ ! -e fail_2.fq ]; then ok "failed apply leaves no output files"
    else bad "failed apply leaves no output files"; fi
    zcat sample_L001_R1.fastq.gz | head -n 4000 | gzip -1 > short_R1.fq.gz
    zcat sample_L001_R2.fastq.gz | head -n 4000 | gzip -1 > short_R2.fq.gz
    expect_fail "truncated raw input is rejected" "pairs|records|file" \
        readreplay apply -q --no-size-check -o /dev/null s.rrm short_R1.fq.gz short_R2.fq.gz
    expect_fail "mask of another sample is rejected" "records|bytes|pairs" readreplay apply -q -o /dev/null s.rrm short_R1.fq.gz short_R2.fq.gz
    cp s.rrm corrupt.rrm; printf '\x55' | dd of=corrupt.rrm bs=1 seek=200 conv=notrunc 2> /dev/null
    expect_fail "corrupted mask is rejected" "checksum|damaged|decompress" readreplay info corrupt.rrm
    head -c 100 s.rrm > trunc.rrm
    expect_fail "truncated mask is rejected" "truncated|exceeds|short" readreplay info trunc.rrm
    zcat sample_L001_R1.fastq.gz > mod_R1.fq
    sed -i '2s/^./N/; 2s/^NN/AN/' mod_R1.fq
    zcat sample_L001_R2.fastq.gz > mod_R2.fq
    expect_fail "altered base in raw read is detected" "checksum|substring|exceed" \
        readreplay apply -q --no-size-check -o /dev/null d.rrm "mod_R1.fq;sample_L002_R1.fastq.gz" "mod_R2.fq;sample_L002_R2.fastq.gz"
    readreplay apply -q --names kneaddata - e1.fq e2.fq > /dev/null
    awk 'NR%4==1{sub(/#0\/1$/, "")} {print}' e1.fq | sed '1s/^@/@X/' > badname1.fq
    expect_fail "R1/R2 name mismatch is rejected" "names" readreplay apply -q -o /dev/null - badname1.fq e2.fq
    head -n 400 shuf1.fq > part1.fq
    expect_fail "cleaned R1/R2 with different counts are rejected" "differ" readreplay derive -q -o x.rrm "$R1" "$R2" part1.fq shuf2.fq
    expect_fail "failing Trimmomatic stops the run instead of hanging" "failed: trimmomatic" \
        timeout 120 readreplay-clean -1 "$R1" -2 "$R2" -x host -o z.rrm -t 2 --trimmomatic-options "NOSUCHSTEP:1 MINLEN:50"
    [ ! -e z.rrm ] && ok "no mask left behind after a failure" || bad "mask left behind after a failure"
    # a run that fails in the last checks leaves neither a mask nor emitted reads, and keeps those of an earlier run
    printf '#!/bin/bash\n[ "$1" = -version ] && { echo 0; exit 0; }\njava -Xmx500m -jar "%s" "$@" 2>&1 | sed "s/^Input Read Pairs: /&9/"\n' \
        "${TRIMMOMATIC_JAR:-}" > badtrim; chmod +x badtrim
    if [ -n "${TRIMMOMATIC_JAR:-}" ]; then
        echo earlier > bt_2.fq
        expect_fail "a run that fails in the last checks" "Trimmomatic read 9" readreplay-clean -1 "$R1" -2 "$R2" -x host -o bt.rrm -t 2 \
            --trimmomatic ./badtrim --adapters "$(find "$(dirname "$TRIMMOMATIC_JAR")/adapters" /usr/share/trimmomatic -name NexteraPE-PE.fa 2> /dev/null | head -1)" \
            --emit1 bt_1.fq --emit2 bt_2.fq
        [ "$(find . -maxdepth 1 \( -name 'bt.rrm*' -o -name 'bt_*' \))" = ./bt_2.fq ] && [ "$(cat bt_2.fq)" = earlier ] \
            && ok "...leaves no mask and no emitted reads, and an earlier file as it was" || bad "failed run left: $(ls bt.rrm* bt_*)"
        mkdir -p btl; echo earlier > btl/target.fq; ln -s target.fq btl/link.fq
        expect_fail "the same with --emit through a link" "Trimmomatic read 9" readreplay-clean -1 "$R1" -2 "$R2" -x host -o btl/bt.rrm -t 2 \
            --trimmomatic ./badtrim --adapters "$(find "$(dirname "$TRIMMOMATIC_JAR")/adapters" /usr/share/trimmomatic -name NexteraPE-PE.fa 2> /dev/null | head -1)" \
            --emit btl/link.fq
        [ "$(cat btl/target.fq)" = earlier ] && [ -L btl/link.fq ] && [ -z "$(ls -A btl | grep -v -e '^target.fq$' -e '^link.fq$' -e '\.log$')" ] \
            && ok "...the file behind the link is as it was" || bad "failed run through a link left: $(ls -A btl)"
    fi
    ln -sf lk_target.fq lk.fq
    expect_fail "--emit to a link whose file does not exist is refused" "link to a file that does not exist" readreplay-clean -1 "$R1" -2 "$R2" -x host -o lk.rrm -t 2 --emit lk.fq
    : > lk_target.fq
    readreplay-clean -1 "$R1" -2 "$R2" -x host -o lk.rrm -t 2 --emit lk.fq 2> /dev/null
    [ -L lk.fq ] && [ -s lk_target.fq ] && ok "--emit to a link writes the file it points to" || bad "--emit replaced a link"
    MSG="two outputs are the same file"
    expect_fail "readreplay-clean: mask and --stats in one file are refused" "$MSG" readreplay-clean -1 "$R1" -2 "$R2" -x host -o co.rrm --stats ./co.rrm
    expect_fail "readreplay-clean: --emit1 and --emit2 in one file are refused" "$MSG" readreplay-clean -1 "$R1" -2 "$R2" -x host -o co.rrm --emit1 co.fq --emit2 co.fq
    expect_fail "readreplay-clean: --stats onto a log is refused" "$MSG" readreplay-clean -1 "$R1" -2 "$R2" -x host -o co.rrm --stats co.bowtie2.log
    expect_fail "readreplay-clean: a folder as mask is refused" "not a regular file" readreplay-clean -1 "$R1" -2 "$R2" -x host -o .
    cp host.1.bt2 host.1.keep; cp star_ad.fa star_ad.keep 2> /dev/null || { echo '>a' > star_ad.fa; echo ACGTACGT >> star_ad.fa; cp star_ad.fa star_ad.keep; }
    expect_fail "readreplay-clean: --stats onto the index is refused" "one of the input files" readreplay-clean -1 "$R1" -2 "$R2" -x host -o co.rrm --stats host.1.bt2
    expect_fail "readreplay-clean: -o onto the adapter file is refused" "one of the input files" readreplay-clean -1 "$R1" -2 "$R2" -x host -o star_ad.fa --adapters star_ad.fa
    cmp -s host.1.bt2 host.1.keep && cmp -s star_ad.fa star_ad.keep && ok "...and both are untouched" || bad "index or adapter file changed"
    expect_fail "readreplay-clean: --emit into the input folder is refused" "in the input folder" readreplay-clean -1 ill1 -2 ill2 -x host -o co.rrm --emit ill1/clean.fastq
    expect_fail "--chopper without --ont/--hifi is refused" "need --ont or --hifi" readreplay-clean -U "${L1[0]:-$R1}" -x host -o co.rrm --chopper chopper
    readreplay-clean -1 "$R1" -2 "$R2" -x host -o so.rrm -t 2 --emit - 2> /dev/null > so.fq
    same "--emit - (stdout) == interleaved apply" so.fq inter.fq
    mkdir -p statdir; cp so.rrm so.keep 2> /dev/null || true
    cp "${R1%%;*}" ./-; cp ./- dash.keep
    expect_fail "readreplay-clean -o - is refused" "needs a file name" readreplay-clean -1 ./- -2 "${R2%%;*}" -x host -o - -t 2
    cmp -s ./- dash.keep && ok "raw file named '-' is unchanged" || bad "raw file named '-' was changed"; rm -f ./-
    expect_fail "readreplay-clean -o - with a new --log-dir is refused" "needs a file name" readreplay-clean -1 "$R1" -2 "$R2" -x host -o - -t 2 --log-dir newlogs
    [ ! -e newlogs ] && ok "no log folder is made for a refused call" || bad "a refused call left a log folder"
    # paths with a line break, redirections into inputs or outputs, an output with a second name
    mkdir -p wl; cp "${R1%%;*}" wl/raw1.fq.gz; : > "wl/raw1.fq.gz"$'\n'; ln -s "raw1.fq.gz"$'\n' wl/link
    expect_fail "readreplay-clean --emit through a link whose target ends in a line break is refused" "behind the link" readreplay-clean -1 "$R1" -2 "$R2" -x host -o wl/z.rrm -t 2 --emit wl/link
    cmp -s wl/raw1.fq.gz "${R1%%;*}" && ok "...and the file with the similar name is unchanged" || bad "a file was replaced through a link with a line break"
    expect_fail "readreplay-clean -o with a line break in the name is refused" "line break" readreplay-clean -1 "$R1" -2 "$R2" -x host -o "wl/m.rrm"$'\n' -t 2
    wso() { readreplay-clean -1 "$R1" -2 "$R2" -x host -o wl/y.rrm -t 2 --emit - --stats wl/f.fq > wl/f.fq; }
    expect_fail "readreplay-clean: --stats in the file that standard output goes to is refused" "standard output goes to" wso
    cp "${R1%%;*}" wl/in.fq.gz
    wsi() { readreplay-clean -1 wl/in.fq.gz -2 "${R2%%;*}" -x host -o wl/y.rrm -t 2 --emit - >> wl/in.fq.gz; }
    expect_fail "readreplay-clean: standard output appended to a raw file is refused" "redirected into the input" wsi
    cmp -s wl/in.fq.gz "${R1%%;*}" && ok "...and the raw file is unchanged" || bad "the raw file was changed"
    echo previous > wl/prev.fq; ln wl/prev.fq wl/hl.fq
    expect_fail "readreplay-clean --emit onto a file with a second name is refused" "hard links" readreplay-clean -1 "$R1" -2 "$R2" -x host -o wl/y.rrm -t 2 --emit wl/hl.fq
    # the reader of the messages goes away after the mask is in place: still a success
    late() { readreplay-clean -1 "$R1" -2 "$R2" -x host -o wl/late.rrm -t 2 2>&1 > /dev/null | { while IFS= read -r l; do [ ! -e wl/late.rrm ] || break; done; }
             return "${PIPESTATUS[0]}"; }
    late && readreplay verify -q wl/late.rrm "$R1" "$R2" \
        && ok "readreplay-clean succeeds when the reader of its messages has gone" || bad "readreplay-clean failed after the mask was written (messages closed)"
    mkfifo st.pipe; expect_fail "readreplay-clean --stats onto a named pipe is refused" "not a regular file" readreplay-clean -1 "$R1" -2 "$R2" -x host -o st.rrm -t 2 --stats st.pipe
    [ -p st.pipe ] && ok "the named pipe is still a pipe" || bad "the named pipe was replaced"
    expect_fail "readreplay-clean --stats onto a folder is refused" "is a folder|not a regular file" readreplay-clean -1 "$R1" -2 "$R2" -x host -o st.rrm -t 2 --stats statdir
    expect_fail "readreplay-clean --stats in a missing folder fails before the run" "does not exist" readreplay-clean -1 "$R1" -2 "$R2" -x host -o st.rrm -t 2 --stats nodir/s.json
    [ ! -e st.rrm ] && ok "no mask after a refused --stats" || bad "mask written although --stats was refused"
    ls -d .readreplay-clean.* > /dev/null 2>&1 && bad "staging folder left behind" || ok "no staging folder left behind"
    expect_fail "an option without its value gives a clear message" "needs a value" readreplay-clean -1 "$R1" -2
    expect_fail "bowtie2 options that break the contract are refused" "must not" \
        readreplay-clean -1 "$R1" -2 "$R2" -x host -o y.rrm --bowtie2-options "--very-sensitive-local -k 5"
    # small input (less than one pipe buffer per mate): readers that open their pipes late
    IFS=';' read -r -a L1 <<< "$R1"; IFS=';' read -r -a L2 <<< "$R2"
    if timeout 120 readreplay-clean -1 "${L1[0]}" -2 "${L2[0]}" -x host -o small.rrm -t 2 2> small.err; then
        ok "readreplay-clean on a small single-lane input finishes"
    else bad "readreplay-clean on a small single-lane input (see $W/small.err)"; fi
    readreplay apply -q -1 small_ref1.fq -2 small_ref2.fq small.rrm "${L1[0]}" "${L2[0]}"
    rm -f late1 late2; mkfifo late1 late2
    ( timeout 60 readreplay apply -q -1 late1 -2 late2 small.rrm "${L1[0]}" "${L2[0]}" ) & ap=$!
    sleep 1; timeout 60 cat late1 > late_1.fq & c1=$!; sleep 0.5; timeout 60 cat late2 > late_2.fq; wait $c1; wait $ap; rc=$?
    if [ "$rc" -eq 0 ] && cmp -s late_1.fq small_ref1.fq && cmp -s late_2.fq small_ref2.fq; then
        ok "named pipes opened late by the reader lose no data"
    else bad "named pipes opened late: data lost or apply failed (rc=$rc)"; fi
    rm -f late1 late2
    if command -v readreplay-bench >/dev/null; then
        if readreplay-bench -1 "$R1" -2 "$R2" -x host -o bench -t 2 --reps 1 \
             --analysis "awk 'NR % 4 == 2' | sort | md5sum > {out}" > bench.out 2> bench.err \
             && grep -q "same output: yes" bench.out && [ -s bench/results.tsv ]; then
            ok "readreplay-bench runs and the analysis output is the same for both inputs"
        else bad "readreplay-bench (see $W/bench.err)"; fi
    fi
else
    skip "bowtie2/Trimmomatic not available: pipeline tests"
fi
# ---------- long reads (single-end; folder input; derive with large end trims) ----------
python3 - lr <<'PYEOF' || bad "long-read test data"
import random, sys, os, gzip
out = sys.argv[1]; rng = random.Random(11)
os.makedirs(out + "/raw", exist_ok=True); os.makedirs(out + "/empty", exist_ok=True)
Q = "".join(chr(33 + q) for q in range(2, 41))
clean = []
for c in range(12):                                   # chunks named like ONT output: _0 ... _11
    with gzip.open(f"{out}/raw/chunk_{c}.fastq.gz", "wt", compresslevel=1) as f:
        for i in range(c * 25, (c + 1) * 25):
            L = rng.randint(800, 20000) if i != 101 else 300000
            if i % 40 == 3: L = rng.randint(5, 30)
            s = "A" * L if i % 30 == 7 else "".join(rng.choice("ACGT") for _ in range(L))
            q = "".join(rng.choice(Q) for _ in range(L))
            name = "%08x-%04x-4%03x" % (rng.getrandbits(32), rng.getrandbits(16), rng.getrandbits(12))
            f.write(f"@{name} runid=r1 read={i} ch={rng.randint(1, 512)}\n{s}\n+\n{q}\n")
            if rng.random() < 0.15: continue
            h = rng.choice([0, rng.randint(1, 120), rng.randint(300, 2500)])
            t = rng.choice([0, rng.randint(1, 120), rng.randint(300, 2500)])
            if h + t < L: clean.append((name, s[h:L - t], q[h:L - t]))
rng.shuffle(clean)
with open(f"{out}/clean.fq", "w") as f:               # names and comments as e.g. chopper keeps them
    for n, s, q in clean: f.write(f"@{n} runid=r1\n{s}\n+\n{q}\n")
with open(f"{out}/truth.tsv", "w") as f:
    for n, s, q in sorted(clean): f.write(f"{n}\t{s}\t{q}\n")
PYEOF
LRL=$(for k in $(seq 0 11); do printf 'lr/raw/chunk_%s.fastq.gz;' "$k"; done)
expect_ok "long reads: derive from a folder of chunks" readreplay derive -q -o lr.rrm lr/raw lr/clean.fq
expect_ok "long reads: derive from the list of chunks" readreplay derive -q -o lr_l.rrm "$LRL" lr/clean.fq
[ "$(readreplay info lr.rrm | grep -o '"checksum": "[0-9a-f]*"')" = "$(readreplay info lr_l.rrm | grep -o '"checksum": "[0-9a-f]*"')" ] \
    && readreplay info lr.rrm | grep -q '"name": "chunk_10.fastq.gz"' \
    && [ "$(readreplay info lr.rrm | grep -o 'chunk_[0-9]*' | paste -sd' ')" = "$(seq 0 11 | sed 's/^/chunk_/' | paste -sd' ')" ] \
    && ok "long reads: folder = list in natural order (chunk_2 before chunk_10)" || bad "long reads: folder order"
expect_ok "long reads: apply from the folder" readreplay apply -q --names core -o lr_a.fq lr.rrm lr/raw
paste - - - - < lr_a.fq | awk -F'\t' '{print substr($1,2)"\t"$2"\t"$4}' | sort > lr_a.tsv
same "long reads: apply == the cleaned reads (sequence, quality; 300 kb read, homopolymers, trims > 255)" lr_a.tsv lr/truth.tsv
expect_ok "long reads: apply --names raw" readreplay apply -q --names raw -o lr_r.fq lr.rrm lr/raw
head -1 lr_r.fq | grep -qE '^@[0-9a-f-]+ runid=r1 read=[0-9]+ ch=[0-9]+$' \
    && ok "long reads: --names raw keeps the raw header with its comments" || bad "long reads: --names raw header"
expect_ok "long reads: verify from the folder" readreplay verify -q lr.rrm lr/raw
cp lr/raw/chunk_3.fastq.gz lr/raw/chunk_99.fastq.gz
expect_ok "long reads: a file added to the folder later is ignored by apply" readreplay apply -q -o lr_x.fq lr.rrm lr/raw
rm -f lr/raw/chunk_99.fastq.gz
mv lr/raw/chunk_7.fastq.gz lr/chunk_7.moved
expect_fail "long reads: a recorded file missing from the folder is reported" "chunk_7" readreplay apply -q -o lr_x.fq lr.rrm lr/raw
mv lr/chunk_7.moved lr/raw/chunk_7.fastq.gz
# several folders, folders and files mixed: resolved with the names the mask records
mkdir -p mf/a mf/b mf/c
i=0; for f in lr/raw/chunk_*.fastq.gz; do i=$((i + 1)); case $((i % 3)) in 0) cp "$f" mf/a/ ;; 1) cp "$f" mf/b/ ;; *) cp "$f" mf/c/ ;; esac; done
expect_ok "several folders: derive" readreplay derive -q -o mf.rrm "mf/b;mf/a;mf/c" lr/clean.fq
expect_ok "several folders: verify" readreplay verify -q mf.rrm "mf/b;mf/a;mf/c"
cp mf/a/$(ls mf/a | head -n 1) mf/b/zz_later.fastq.gz
expect_ok "several folders: a file added later is ignored" readreplay verify -q mf.rrm "mf/b;mf/a;mf/c"
MFA=$(ls -v mf/a | sed 's|^|mf/a/|' | paste -sd ';')
expect_ok "folders and files mixed: verify" readreplay verify -q mf.rrm "mf/b;$MFA;mf/c"
expect_fail "several folders in another order are refused" "do not hold the raw files" readreplay verify -q mf.rrm "mf/a;mf/b;mf/c"
expect_fail "several folders: a folder too few is reported" "do not hold the raw files" readreplay verify -q mf.rrm "mf/b;mf/a"
expect_fail "a folder without FASTQ files is refused" "no FASTQ files" readreplay derive -q -o x.rrm lr/empty lr/clean.fq

# ---------- long reads: first run (readreplay-clean --ont / --hifi: chopper, minimap2 as Hostile) ----------
if command -v minimap2 >/dev/null && command -v chopper >/dev/null && command -v samtools >/dev/null; then
    python3 - lrc <<'PYEOF' || bad "long-read first-run test data"
import random, sys, os, gzip
out = sys.argv[1]; rng = random.Random(23)
G = {k: "".join(rng.choices("ACGT", k=L)) for k, L in (("host", 800000), ("m1", 200000), ("m2", 200000))}
with open(out + ".host.fa", "w") as f: f.write(">host\n" + G["host"] + "\n")
comp = str.maketrans("ACGT", "TGCA")
for mode, err, n in (("ont", 0.06, 300), ("hifi", 0.003, 150)):
    os.makedirs(f"{out}/{mode}", exist_ok=True)
    truth = open(f"{out}/{mode}.truth", "w")
    for c in range(4):
        with gzip.open(f"{out}/{mode}/run_{c}.fastq.gz", "wt", compresslevel=1) as f:
            for i in range(c * n // 4, (c + 1) * n // 4):
                src = rng.choice(["host", "m1", "m2"])
                L = rng.randint(400, 9000) if i % 7 else rng.randint(60, 900)
                p = rng.randint(0, len(G[src]) - L); s = G[src][p:p + L]
                if rng.random() < 0.5: s = s.translate(comp)[::-1]
                o = []
                for b in s:
                    r = rng.random()
                    if r < err / 2: o.append(rng.choice("ACGT"))
                    elif r < err * 0.75: continue
                    elif r < err: o += [b, rng.choice("ACGT")]
                    else: o.append(b)
                s = "".join(o) or "A"
                qm = 9 if i % 9 == 4 else (24 if mode == "ont" else 40)
                q = "".join(chr(33 + rng.randint(qm - 7, qm)) for _ in s)
                name = "%08x-%04x" % (rng.getrandbits(32), rng.getrandbits(16))
                f.write(f"@{name} runid=r1 read={i}\n{s}\n+\n{q}\n")
                truth.write(f"{name}\t{src}\n")
PYEOF
    minimap2 -x map-ont -d lrc.ont.mmi lrc.host.fa 2> /dev/null; minimap2 -x map-hifi -d lrc.hifi.mmi lrc.host.fa 2> /dev/null
    expect_ok "readreplay-clean --ont (folder input)" readreplay-clean --ont -U lrc/ont -x lrc.ont.mmi -o lrc_o.rrm -t 2 \
        --emit lrc_o_e.fq --stats lrc_o.json
    fqset() { awk 'NR%4==1{n=$1; sub(/^@/,"",n)} NR%4==2{s=$0} NR%4==0{print n"\t"s"\t"$0}' "$1" | sort; }
    zcat lrc/ont/run_0.fastq.gz lrc/ont/run_1.fastq.gz lrc/ont/run_2.fastq.gz lrc/ont/run_3.fastq.gz > lrc_o_raw.fq
    chopper -t 1 -l 1000 -q 10 < lrc_o_raw.fq 2> /dev/null | minimap2 -a --secondary=no -t 2 lrc.ont.mmi - 2> /dev/null \
        | samtools view -f 4 - | samtools fastq - 2> /dev/null > lrc_o_ref.fq
    [ -s lrc_o_ref.fq ] && [ "$(fqset lrc_o_ref.fq | md5sum)" = "$(fqset lrc_o_e.fq | md5sum)" ] \
        && ok "--ont == chopper -l 1000 -q 10 | minimap2 -a --secondary=no | unmapped reads (as Hostile)" \
        || bad "--ont differs from chopper + minimap2 + unmapped reads"
    grep -q '"pairs_screened_host": [1-9]' lrc_o.json && ok "--ont: host reads found among the reads chopper removed" \
        || bad "--ont: no host reads among the reads chopper removed"
    expect_ok "--ont: apply from the folder" readreplay apply -q --names raw -o lrc_o_a.fq lrc_o.rrm lrc/ont
    same "--ont: apply == emitted reads (raw headers)" lrc_o_a.fq lrc_o_e.fq
    expect_ok "--ont: verify" readreplay verify -q lrc_o.rrm lrc/ont
    readreplay apply -q --reads dehosted --names raw -o lrc_o_dh.fq lrc_o.rrm lrc/ont
    minimap2 -a --secondary=no -t 2 lrc.ont.mmi lrc_o_raw.fq 2> /dev/null | samtools view -f 4 - | samtools fastq - 2> /dev/null > lrc_o_dref.fq
    [ "$(fqset lrc_o_dref.fq | md5sum)" = "$(fqset lrc_o_dh.fq | md5sum)" ] \
        && ok "--ont: dehosted set == unmapped raw reads, chopper's removals included" || bad "--ont: dehosted set differs"
    awk 'NR%4==1{n=$1; sub(/^@/,"",n); print n}' lrc_o_e.fq | sort > lrc_o_names
    awk '$2=="host"{print $1}' lrc/ont.truth | sort | comm -12 - lrc_o_names | wc -l | grep -qx 0 \
        && ok "--ont: no host read left in the clean set (ground truth)" || bad "--ont: host reads left in the clean set"
    if command -v hostile >/dev/null; then
        chopper -t 1 -l 1000 -q 10 < lrc_o_raw.fq 2> /dev/null > lrc_o_chop.fq
        mkdir -p lrc_hidx && cp lrc.host.fa lrc_hidx/host.fa
        if hostile clean --fastq1 lrc_o_chop.fq --aligner minimap2 --index lrc_hidx/host.fa --airplane -o lrc_hostile \
             --force > /dev/null 2> lrc_hostile.log; then
            [ "$(zcat lrc_hostile/lrc_o_chop.clean.fastq.gz | fqset /dev/stdin | md5sum)" = "$(fqset lrc_o_e.fq | md5sum)" ] \
                && ok "--ont == Hostile $(hostile --version 2>&1 | tail -1) on the chopper output (names, sequence, quality)" \
                || bad "--ont differs from Hostile"
        else bad "hostile long-read run failed (see $W/lrc_hostile.log)"; fi
    else
        skip "Hostile not installed: --ont against Hostile itself"
    fi
    expect_ok "readreplay-clean --ont --no-dehosted" readreplay-clean --ont --no-dehosted -U lrc/ont -x lrc.ont.mmi -o lrc_on.rrm -t 2
    readreplay apply -q --names raw -o lrc_on_a.fq lrc_on.rrm lrc/ont
    same "--ont --no-dehosted: same clean reads" lrc_on_a.fq lrc_o_e.fq
    # interrupted run: the steps downstream of the stopped one see the end of their input and may finish normally
    printf '#!/bin/bash\n[ "$1" = --version ] && { echo "chopper 0"; exit 0; }\nexec sleep 30\n' > slowchop; chmod +x slowchop
    rm -f lrc_int.rrm
    readreplay-clean --ont --chopper ./slowchop -U lrc/ont -x lrc.ont.mmi -o lrc_int.rrm --emit lrc_int.fq -t 2 2> lrc_int.err & ip=$!
    sleep 3; kill -TERM "$ip"; wait "$ip"; rc=$?; sleep 0.5
    [ "$rc" -ne 0 ] && [ -z "$(ls lrc_int.rrm* lrc_int.fq* 2> /dev/null)" ] && ok "an interrupted run leaves no mask and no emitted reads" \
        || bad "interrupted run (rc=$rc) left: $(ls lrc_int.rrm* lrc_int.fq* 2> /dev/null)"
    printf '#!/bin/bash\n[ "$1" = --version ] && { echo "chopper 0"; exit 0; }\nchopper "$@" 2> >(sed "s/^Kept /&9/" >&2)\n' > badchop; chmod +x badchop
    expect_fail "--ont: a run that fails in the last checks" "chopper kept 9" readreplay-clean --ont --chopper ./badchop -U lrc/ont -x lrc.ont.mmi \
        -o lrc_bad.rrm --emit lrc_bad.fq -t 2
    [ -z "$(ls lrc_bad.rrm* lrc_bad.fq* 2> /dev/null)" ] && ok "...leaves no mask and no emitted reads" || bad "failed run left: $(ls lrc_bad.*)"
    expect_ok "readreplay-clean --hifi" readreplay-clean --hifi -U lrc/hifi -x lrc.hifi.mmi -o lrc_h.rrm -t 2 --emit lrc_h_e.fq
    zcat lrc/hifi/run_0.fastq.gz lrc/hifi/run_1.fastq.gz lrc/hifi/run_2.fastq.gz lrc/hifi/run_3.fastq.gz \
        | minimap2 -a --secondary=no -x map-hifi -t 2 lrc.hifi.mmi - 2> /dev/null | samtools view -f 4 - | samtools fastq - 2> /dev/null > lrc_h_ref.fq
    [ -s lrc_h_ref.fq ] && [ "$(fqset lrc_h_ref.fq | md5sum)" = "$(fqset lrc_h_e.fq | md5sum)" ] \
        && ok "--hifi == minimap2 -x map-hifi | unmapped reads (no read filter)" || bad "--hifi differs from minimap2 + unmapped reads"
    [ ! -e lrc_h.chopper.log ] && ok "--hifi: no log of the chopper that did not run" || bad "--hifi: empty chopper log"
    readreplay info lrc_h.rrm | grep -q '"filtering": null' && ok "--hifi: mask records no read filter" || bad "--hifi: filter recorded"
    expect_fail "--ont needs -U" "needs the reads as -U" readreplay-clean --ont -1 lrc/ont -2 lrc/hifi -x lrc.ont.mmi -o x.rrm
    expect_fail "--ont refuses short-read options" "not for long reads" readreplay-clean --ont -U lrc/ont -x lrc.ont.mmi -o x.rrm --bowtie2-options "--fast"
    expect_fail "--min-length without --ont/--hifi is refused" "need --ont or --hifi" readreplay-clean -U lrc/ont -x lrc.ont.mmi -o x.rrm --min-length 5
    expect_fail "--min-length with a leading zero is refused (not a JSON number)" "whole number" \
        readreplay-clean --ont -U lrc/ont -x lrc.ont.mmi -o x.rrm --min-length 0500
    expect_fail "minimap2 options that break the contract are refused" "must not contain" \
        readreplay-clean --ont -U lrc/ont -x lrc.ont.mmi -o x.rrm --minimap2-options "-x sr"
    expect_fail "from-sam: secondary alignments are refused" "secondary" \
        bash -c "printf 'x\t256\th\t1\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n' | readreplay from-sam --single -q -o x.rrm lrc/ont"
else
    skip "minimap2/chopper/samtools not installed: readreplay-clean --ont/--hifi"
fi

# ---------- masks with false counts (checksums intact) must be refused, not read out of bounds ----------
python3 - <<'PYEOF'
import struct, zlib
def mask(path, n_raw, n_kept, secs):
    table = data = b""
    for i, raw in secs:
        z = zlib.compress(raw)
        table += struct.pack("<IIQQ", i, zlib.crc32(z), len(raw), len(z)); data += z
    h = b"\x89RRM\r\n\x1a\n" + struct.pack("<II4Q6I", 1, len(secs), n_raw, n_kept, 0, 0, 0, 0, 0, 0, 0, 0) + table
    open(path, "wb").write(h + struct.pack("<I", zlib.crc32(h)) + data)
mask("cnt_kept.rrm", 2**42, 2**42, [(2, b"\1" * 4096), (1, b"\0")])     # trims for far more pairs than the section holds
mask("cnt_raw.rrm", 2**64 - 1, 0, [(1, b"")])                            # (pairs + 7) / 8 wraps to 0
mask("cnt_wrap.rrm", 2**62, 2**62, [(2, b"\1" * 4096), (1, b"\0")])     # pairs * 4 wraps to 0
PYEOF
expect_fail "mask: more kept pairs than trim values is refused" "too short" readreplay info cnt_kept.rrm
expect_fail "mask: implausible number of raw pairs is refused (length wraps)" "implausible number" readreplay info cnt_raw.rrm
expect_fail "mask: implausible number of raw pairs is refused (allocation wraps)" "implausible number" readreplay info cnt_wrap.rrm

# ---------- SAM records of reads without bases and of single bases with quality 9 ('*') ----------
printf '@r1\nACGT\n+\nIIII\n@r2\n\n+\n\n@r3\nA\n+\n*\n' > star.fq
samline() { printf '%s\t4\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\n' "$1" "$2" "$3"; }
{ samline 'r1#0/1' ACGT IIII; samline 'r2#Q/1' '' '*'; samline 'r3#Q/1' A '*'; } > star.sam      # as minimap2 writes them
expect_ok "from-sam: empty read and one-base read with QUAL '*'" readreplay from-sam --single -q -o star.rrm star.fq star.sam
expect_ok "...and the mask verifies (clean and dehosted)" readreplay verify -q star.rrm star.fq
{ samline 'r1#0/1' '*' '*'; } > star_x.sam
expect_fail "from-sam: a record without SEQ and QUAL is still refused" "no base qualities" readreplay from-sam --single -q -o x.rrm star.fq star_x.sam
{ samline 'r1#0/1' '' '*'; } > star_y.sam
expect_fail "from-sam: an empty SEQ for a read that has bases is refused" "not an unmodified substring" readreplay from-sam --single -q -o x.rrm star.fq star_y.sam

# ---------- from-sam: RNA reads with U ----------
printf '@u1\nACGU\n+\nIIIF\n@u2\nUUAC\n+\nFIII\n@u3\nUGCA\n+\nIIII\n' > rna.fq       # minimap2 writes U as T
{ samline 'u1#0/1' ACGT IIIF; samline 'u2#Q/1' TTAC FIII; printf 'u3#Q/1\t16\tc\t1\t9\t4M\t*\t0\t0\tTGCA\tIIII\n'; } > rna.sam
expect_ok "from-sam: raw reads with U, T in the SAM" readreplay from-sam --single -q --names raw --emit rna.em -o rna.rrm rna.fq rna.sam
expect_ok "...and the mask verifies (clean and dehosted)" readreplay verify -q rna.rrm rna.fq
[ "$(sed -n 2p rna.em)" = ACGU ] && ok "...and the reads keep their U" || bad "U changed in the cleaned reads"
{ samline 'u1#0/1' ACGA IIIF; } > rna_x.sam
expect_fail "from-sam: another difference in a read with U is still refused" "not an unmodified substring" readreplay from-sam --single -q -o x.rrm rna.fq rna_x.sam
{ samline 'u1#0/1' ACGN IIIF; } > rna_n.sam
expect_fail "from-sam: U written as N (bowtie2) is refused and the reason named" "contains U" readreplay from-sam --single -q -o x.rrm rna.fq rna_n.sam

# ---------- an output that is one of the raw files must be refused before it is opened ----------
cp star.fq own.fq; ln -sf own.fq own_link.fq
expect_fail "apply -o onto its raw input is refused" "one of the input files" readreplay apply -q --no-size-check -o own.fq star.rrm own.fq
expect_fail "...also through a link and with mask '-'" "one of the input files" readreplay apply -q -o own_link.fq - own.fq
expect_fail "from-sam --emit onto its raw input is refused" "one of the input files" readreplay from-sam --single -q --emit own.fq -o x.rrm own.fq star.sam
same "...and the raw file is untouched" own.fq star.fq

# ---------- Nextflow samplesheet and host index (stub run; needs nextflow) ----------
if command -v nextflow >/dev/null; then
    mkdir -p nf/a nf/b
    printf '@r1\nACGT\n+\nIIII\n' | tee nf/a/x_0.fastq > nf/b/y_0.fastq
    printf '>h\nACGTACGT\n' > nf/genomeA.fa; printf '>h\nACGTACGTACGT\n' > nf/genomeB.fa
    printf 'sample,fastq_1,fastq_2,platform\nlr,%s,,ont\n' "$W/nf/a" > nf/one.csv
    printf 'sample,fastq_1,fastq_2,platform\nlr,%s,,ont\nlr,%s,,ont\n' "$W/nf/a" "$W/nf/b" > nf/two.csv
    printf 'process { withLabel: process_high { cpus = 1; memory = 500.MB }\n withLabel: process_medium { cpus = 1; memory = 500.MB }\n withLabel: process_low { cpus = 1; memory = 500.MB } }\n' > nf/local.config
    nfrun() { ( cd nf && nextflow run "$ROOT/main.nf" -c local.config -stub-run --outdir res "$@" ); }
    expect_ok "Nextflow stub: long reads, host genome A" nfrun --input one.csv --host_fasta "$W/nf/genomeA.fa"
    expect_ok "Nextflow stub: same outdir, host genome B" nfrun --input one.csv --host_fasta "$W/nf/genomeB.fa"
    [ "$(find nf/res/host_index -name 'genome[AB].*.map-ont.mmi' | wc -l)" -eq 2 ] \
        && ok "Nextflow: another host genome gets its own stored index" || bad "Nextflow: stored host index reused for another genome"
    expect_ok "Nextflow stub: two folders for one sample" nfrun --input two.csv --host_fasta "$W/nf/genomeA.fa"
    mkdir -p nf/l1 nf/l2; for m in 1 2; do cp sample_L001_R$m.fastq.gz nf/l1/s_R$m.fastq.gz; cp sample_L002_R$m.fastq.gz nf/l2/s_R$m.fastq.gz; done
    printf 'sample,fastq_1,fastq_2\ns,%s,%s\ns,%s,%s\n' "$W/nf/l1/s_R1.fastq.gz" "$W/nf/l1/s_R2.fastq.gz" "$W/nf/l2/s_R1.fastq.gz" "$W/nf/l2/s_R2.fastq.gz" > nf/same.csv
    expect_ok "Nextflow stub: two lanes with the same file names" nfrun --input same.csv --host_index "$W/host"
    nfrun_err() { nfrun "$@" >&2; }    # Nextflow reports errors on standard output
    printf 'sample,fastq_1,fastq_2,platform\n.lr,%s,,ont\n' "$W/nf/a" > nf/dot.csv
    expect_fail "Nextflow: a sample name that starts with a dot is refused" "must start with a letter or digit" nfrun_err --input dot.csv --host_fasta "$W/nf/genomeA.fa"
else
    skip "nextflow not installed: samplesheet and host index tests"
fi

# ---------- an output that is one of the input files must be refused before it is opened ----------
mkdir -p own; cp sample_L001_R1.fastq.gz own/r1.gz; cp sample_L001_R2.fastq.gz own/r2.gz; ln -sf r1.gz own/link.gz
readreplay apply -q -1 own/c1.fq -2 own/c2.fq - own/r1.gz own/r2.gz
readreplay derive -q -o own/s.rrm own/r1.gz own/r2.gz own/c1.fq own/c2.fq; cp own/s.rrm own/keep.rrm
MSG="is one of the input files"
expect_fail "apply -o onto a raw file is refused" "$MSG" readreplay apply -q -o own/r1.gz own/s.rrm own/r1.gz own/r2.gz
expect_fail "apply -2 onto a raw file through a link is refused" "$MSG" readreplay apply -q -1 own/x.fq -2 own/link.gz own/s.rrm own/r1.gz own/r2.gz
expect_fail "apply -o onto the second file of a list is refused" "$MSG" readreplay apply -q -o own/r1.gz - "sample_L002_R1.fastq.gz;own/r1.gz" "sample_L002_R2.fastq.gz;own/r2.gz"
expect_fail "apply -o onto the mask is refused" "$MSG" readreplay apply -q -o own/s.rrm own/s.rrm own/r1.gz own/r2.gz
expect_fail "derive -o onto a raw file is refused" "$MSG" readreplay derive -q -o own/r2.gz own/r1.gz own/r2.gz own/c1.fq own/c2.fq
expect_fail "from-sam -o onto a raw file is refused" "$MSG" readreplay from-sam -q -o own/r1.gz own/r1.gz own/r2.gz /dev/null
expect_fail "from-sam --emit onto a raw file is refused" "$MSG" readreplay from-sam -q -o own/x.rrm --emit own/r1.gz own/r1.gz own/r2.gz /dev/null
if [ -e host.1.bt2 ]; then
    expect_fail "readreplay-clean -o onto a raw file is refused" "$MSG" readreplay-clean -1 own/r1.gz -2 own/r2.gz -x host -o own/r1.gz
    expect_fail "readreplay-clean --emit onto a raw file is refused" "$MSG" readreplay-clean -1 own/r1.gz -2 own/r2.gz -x host -o own/x.rrm --emit own/link.gz
fi
mkdir -p own/dir; ln own/r1.gz own/dir/a.fastq.gz
expect_fail "derive -o onto a file in the raw folder is refused" "$MSG" readreplay derive -q -o own/r1.gz own/dir own/c1.fq
if [ -e host.1.bt2 ]; then
    expect_fail "readreplay-clean -o onto a file in the raw folder is refused" "$MSG" readreplay-clean -U own/dir -x host -o own/r1.gz
fi
same "...and raw R1 is untouched" own/r1.gz sample_L001_R1.fastq.gz
same "...and raw R2 is untouched" own/r2.gz sample_L001_R2.fastq.gz
same "...and the mask is untouched" own/s.rrm own/keep.rrm

# ---------- outputs that would destroy each other, an input or a device ----------
MSG="two outputs are the same file"
mkdir -p col; ln -sf . col/here
expect_fail "apply: -o and --stats in one file are refused" "$MSG" readreplay apply -q -o col/a.fq --stats col/a.fq - star.fq
expect_fail "apply: -1 and -2 in one file are refused, also as different paths" "$MSG" readreplay apply -q -1 col/a.fq -2 col/here/a.fq - "$R1" "$R2"
expect_fail "apply: -1 and -2 both on stdout are refused" "cannot both be stdout" readreplay apply -q -1 - -2 - - "$R1" "$R2"
expect_fail "derive: mask and --stats in one file are refused" "$MSG" readreplay derive -q -o col/a.rrm --stats col/a.rrm star.fq star.fq
expect_fail "from-sam: mask and --emit in one file are refused" "$MSG" readreplay from-sam --single -q -o col/a.rrm --emit col/a.rrm star.fq star.sam
expect_fail "join-trimmed: -o and --stats in one file are refused" "$MSG" readreplay join-trimmed --single -q -o col/a.fq --stats col/a.fq star.fq own.fq
[ "$(ls col)" = here ] && ok "...before anything is written" || bad "refused outputs were created: $(ls col)"
expect_ok "...but both mates may go to /dev/null" readreplay apply -q -1 /dev/null -2 /dev/null - "$R1" "$R2"
echo '{"a": 1}' > col/meta.json; cp col/meta.json col/meta.keep
expect_fail "derive: a mask onto its --meta file is refused" "one of the input files" readreplay derive -q -o col/meta.json --meta col/meta.json star.fq star.fq
same "...and the --meta file is untouched" col/meta.json col/meta.keep
mkfifo col/pipe
expect_fail "derive: a mask instead of a pipe or device is refused" "not a regular file" readreplay derive -q -o col/pipe star.fq star.fq
expect_fail "derive: a folder as mask is refused" "is a folder" readreplay derive -q -o col star.fq star.fq
[ -p col/pipe ] && ok "...and the pipe is still one" || bad "the pipe was replaced"
# standard output and pipes that are also given by name; SAM on standard input; outputs behind links
mkdir -p col2; printf '@a\nACGT\n+\nIIII\n@b\nGGCC\n+\nFFFF\n' > col2/R1.fq; printf '@a\nTTTT\n+\nIIII\n@b\nAAAA\n+\nFFFF\n' > col2/R2.fq
printf 'a#0/1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\na#0/2\t4\t*\t0\t0\t*\t*\t0\t0\tTTTT\tIIII\n' > col2/aln.sam; cp col2/aln.sam col2/aln.keep
readreplay derive -q -o col2/m.rrm col2/R1.fq col2/R2.fq col2/R1.fq col2/R2.fq
sameout() { readreplay apply -q -1 - -2 col2/out.fq col2/m.rrm col2/R1.fq col2/R2.fq > col2/out.fq; }
expect_fail "apply: -1 on stdout and -2 in the file stdout goes to are refused" "$MSG" sameout
mkfifo col2/pipe
expect_fail "apply: -1 and -2 into one named pipe are refused" "$MSG" timeout 20 readreplay apply -q -1 col2/pipe -2 col2/pipe col2/m.rrm col2/R1.fq col2/R2.fq
fd1() { readreplay apply -q -1 /dev/fd/1 -2 /dev/fd/1 col2/m.rrm col2/R1.fq col2/R2.fq | cat > /dev/null; return "${PIPESTATUS[0]}"; }
expect_fail "apply: -1 and -2 both as /dev/fd/1 are refused" "$MSG" fd1
for o in "-o col2/x.rrm --emit col2/aln.sam" "-o col2/aln.sam" "-o col2/x.rrm --stats col2/aln.sam"; do
    samin() { readreplay from-sam -q $o col2/R1.fq col2/R2.fq < col2/aln.sam; }
    expect_fail "from-sam: the SAM on standard input is refused as output (${o##* --}${o%%col2*})" "read from standard input" samin
done
same "...and the SAM is untouched" col2/aln.sam col2/aln.keep
sed 's/GGCC/GGCA/' col2/R1.fq > col2/W1.fq; echo previous > col2/t.fq; ln -s t.fq col2/l.fq
expect_fail "apply through a link with changed raw reads fails" "emptied incomplete output" readreplay apply -q -o col2/l.fq col2/m.rrm col2/W1.fq col2/R2.fq
[ -L col2/l.fq ] && [ ! -s col2/t.fq ] && ok "...the link stays and the file behind it holds no invalid reads" || bad "invalid reads were left behind the link"
tostdout() { readreplay apply -q -o /dev/stdout col2/m.rrm col2/W1.fq col2/R2.fq > col2/so.fq; }
expect_fail "apply -o /dev/stdout with changed raw reads fails" "does not match" tostdout
[ ! -s col2/so.fq ] && [ -e /dev/stdout ] && ok "...the file holds no invalid reads and /dev/stdout is still there" || bad "invalid reads left in the file, or /dev/stdout removed"
# standard output and the messages redirected into an input without emptying it (1<>, >>, 2>>)
cp col2/R1.fq col2/in1.fq
keeps() { cmp -s col2/in1.fq col2/R1.fq && ok "...and the raw file is unchanged" || bad "the raw file was changed"; }
so1() { readreplay apply -q col2/m.rrm col2/in1.fq col2/R2.fq 1<> col2/in1.fq; }
expect_fail "apply: standard output redirected into a raw file (1<>) is refused" "redirected into the input" so1; keeps
so2() { readreplay apply -q col2/m.rrm col2/in1.fq col2/R2.fq >> col2/in1.fq; }
expect_fail "apply: standard output appended to a raw file is refused" "redirected into the input" so2; keeps
readreplay verify col2/m.rrm col2/in1.fq col2/R2.fq 2>> col2/in1.fq && bad "verify with the messages appended to a raw file was not refused" || ok "verify: messages appended to a raw file are refused"; keeps
cp col2/m.rrm col2/m2.rrm
so3() { readreplay info col2/m2.rrm >> col2/m2.rrm; }
expect_fail "info: standard output appended to the mask is refused" "redirected into the input" so3
same "...and the mask is unchanged" col2/m.rrm col2/m2.rrm
so4() { readreplay from-sam -q -o col2/x.rrm --emit - col2/R1.fq col2/R2.fq < col2/aln.sam >> col2/aln.sam; }
expect_fail "from-sam: reads appended to the SAM on standard input are refused" "redirected into the input" so4
same "...and the SAM is unchanged" col2/aln.sam col2/aln.keep
# an output in the file that takes the messages; reads on standard output without -o
readreplay apply -o col2/res.fq col2/m.rrm col2/R1.fq col2/R2.fq 2> col2/res.fq && bad "apply -o FILE 2>FILE was not refused" || ok "apply: an output that also takes the messages is refused"
cp col2/R1.fq col2/T1.fq
jt() { readreplay join-trimmed --single --stats col2/jt.out col2/R1.fq col2/T1.fq > col2/jt.out; }
expect_fail "join-trimmed: --stats in the file that standard output goes to is refused" "$MSG" jt
# a file named '-' is not standard output
ln col2/m.rrm ./-
dash() { readreplay apply -q -o - col2/m.rrm col2/R1.fq col2/R2.fq > col2/dash.fq; }
expect_ok "apply -o - with a file named '-' beside it writes to standard output" dash; rm -f ./-
[ "$(wc -l < col2/dash.fq)" -eq 16 ] && ok "...all reads arrive" || bad "apply -o - gave $(wc -l < col2/dash.fq) lines"
# an output with a second name (hard link)
echo previous > col2/prev.fq; ln col2/prev.fq col2/hl.fq
expect_fail "apply onto a file with a second name (hard link) is refused" "hard links" readreplay apply -q -o col2/hl.fq col2/m.rrm col2/R1.fq col2/R2.fq
[ "$(cat col2/prev.fq)" = previous ] && ok "...and the file is as it was" || bad "the hard-linked file was changed"
# one mate on standard output, the other in a named pipe, read one after the other
mkfifo col2/p2
( readreplay apply -q -1 - -2 col2/p2 col2/m.rrm col2/R1.fq col2/R2.fq | timeout 20 cat - col2/p2 > col2/seq.fq ) && [ "$(wc -l < col2/seq.fq)" -eq 16 ] \
    && ok "apply -1 - -2 PIPE: a reader that takes stdout first and the pipe afterwards gets both mates" || bad "apply -1 - -2 PIPE read one after the other: hang or reads missing"
( readreplay apply -q -1 col2/p2 -2 - col2/m.rrm col2/R1.fq col2/R2.fq | timeout 20 cat - col2/p2 > col2/seq.fq ) && [ "$(wc -l < col2/seq.fq)" -eq 16 ] \
    && ok "...and with the mates the other way round" || bad "apply -1 PIPE -2 - read one after the other: hang or reads missing"
# --meta must be UTF-8; file names that are not UTF-8 still give valid JSON
printf '{"x":"\377"}\n' > col2/meta8
expect_fail "derive --meta with a byte that is not UTF-8 is refused" "JSON object" readreplay derive -q -o col2/m8.rrm --meta col2/meta8 col2/R1.fq col2/R2.fq col2/R1.fq col2/R2.fq
if command -v python3 > /dev/null; then
    cp col2/R1.fq "col2/n$(printf '\377')1.fq"
    readreplay derive -q -o col2/m8.rrm "col2/n$(printf '\377')1.fq" col2/R2.fq col2/R1.fq col2/R2.fq && readreplay info col2/m8.rrm > col2/m8.json \
        && python3 -c 'import json,sys; json.load(open(sys.argv[1], encoding="utf-8"))' col2/m8.json \
        && ok "info: a file name that is not UTF-8 still gives valid JSON" || bad "info with a file name that is not UTF-8: no valid JSON"
    # masks written by other software or before 0.3.0 (format 1, built here by hand)
    printf '@a/1\nAC\n+\nIJ\n@b/1\nGT\n+\nKL\n' > col2/o1.fq; printf '@a/1\nA\n+\nI\n@b/1\nCGT\n+\nJKL\n' > col2/oalt.fq; printf '@a/2\nTT\n+\nII\n@b/2\nGG\n+\nJJ\n' > col2/o2.fq
    : > col2/ea; : > col2/eb
    ( cd col2 && python3 - <<'PY'
from pathlib import Path
import struct as s, zlib as z, hashlib
def mask(name, head, secs):
    h = b'\x89RRM\r\n\x1a\n' + head; data = b''
    for i, b in secs:
        c = z.compress(b); h += s.pack('<IIQQ', i, z.crc32(c), len(b), len(c)); data += c
    Path(name).write_bytes(h + s.pack('<I', z.crc32(h)) + data)
rows = 'mate\tindex\tsize\tmd5\tname\n'; bare = rows
for i in (1, 2):
    d = Path(f'o{i}.fq').read_bytes()
    rows += f'{i}\t1\t{len(d)}\t{hashlib.md5(d).hexdigest()}\to{i}.fq\n'; bare += f'{i}\t1\t{len(d)}\t-\to{i}.fq\n'
head = s.pack('<II4Q6I', 1, 2, 2, 2, 4, 4, *[z.crc32(x) for x in (b'ACGT', b'IJKL', b'TTGG', b'IIJJ')], 0, 0)
mask('old.rrm', head, [(1, b'\x03'), (16, rows.encode())])            # as 0.2.x wrote it: no checksum of the raw reads
mask('oldbare.rrm', head, [(1, b'\x03'), (16, bare.encode())])        # the same without MD5
md = hashlib.md5(b'').hexdigest()
part = f'mate\tindex\tsize\tmd5\tname\n1\t1\t0\t{md}\tea\n1\t2\t0\t-\teb\n'.encode()
mask('partial.rrm', s.pack('<II', 1, 4) + bytes(56), [(1, b''), (6, b'\x01'), (16, part), (0x8011, bytes(16))])
PY
    )
    expect_ok "a mask without checksum of the raw reads replays the right files" readreplay apply -q -o /dev/null col2/old.rrm col2/o1.fq col2/o2.fq
    expect_fail "...and refuses raw files with the same bases but other read boundaries (MD5 stands in)" "MD5 of" readreplay apply -q -o /dev/null col2/old.rrm col2/oalt.fq col2/o2.fq
    expect_fail "...without recorded MD5 it is refused" "unchecked-raw" readreplay apply -q -o /dev/null col2/oldbare.rrm col2/o1.fq col2/o2.fq
    expect_ok "...unless --unchecked-raw is given" readreplay apply -q --unchecked-raw -o /dev/null col2/oldbare.rrm col2/o1.fq col2/o2.fq
    expect_fail "verify: a mask with the MD5 of only some raw files is not reported as checked" "only 1 of 2" readreplay verify -q col2/partial.rrm 'col2/ea;col2/eb'
else
    skip "python3 not installed: hand-built masks (older format, partial MD5 record), JSON check"
fi
echo keep > col2/old.fq
expect_fail "apply with a wrong raw file name fails" "cannot read" readreplay apply -q -o col2/old.fq col2/m.rrm col2/nope.fq col2/R2.fq
[ "$(cat col2/old.fq)" = keep ] && ok "...and an output of an earlier run is untouched" || bad "an earlier output was emptied by a wrong file name"
mkdir -p col/raw; cp star.fq col/raw/a.fastq
expect_fail "apply: a new FASTQ file in the input folder is refused (it would be read as input)" "in the input folder" readreplay apply -q -o col/raw/new.fastq - col/raw
expect_fail "from-sam: --emit into the input folder is refused" "in the input folder" readreplay from-sam --single -q -o col/b.rrm --emit col/raw/new.fastq col/raw star.sam
[ "$(ls col/raw)" = a.fastq ] && ok "...and nothing is written there" || bad "files written to the input folder: $(ls col/raw)"
readreplay derive -q -o col/raw.rrm col/raw star.fq
expect_ok "...with a mask it is allowed: the mask names the raw files" readreplay apply -q -o col/raw/new.fastq col/raw.rrm col/raw

echo "== $PASS passed, $FAIL failed, $SKIP skipped"
[ "$FAIL" -eq 0 ]
