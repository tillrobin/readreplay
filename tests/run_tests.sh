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
n=$(($(wc -l < all.fq) / 8)); [ "$n" -eq 6000 ] && ok "pass-through keeps 6000 pairs" || bad "pass-through pairs $n"
zcat sample_L001_R1.fastq.gz sample_L002_R1.fastq.gz > plain_R1.fq
zcat sample_L001_R2.fastq.gz sample_L002_R2.fastq.gz | sed 's/$/\r/' > crlf_R2.fq
cat sample_L001_R1.fastq.gz sample_L002_R1.fastq.gz > multi_R1.fq.gz       # two gzip members
expect_ok "plain + CRLF + multi-member gzip inputs" readreplay apply -q -o all2.fq - multi_R1.fq.gz crlf_R2.fq
same "mixed input formats give identical stream" all.fq all2.fq

if [ "$HAVE_PIPE" -eq 1 ]; then
    bowtie2-build -q host.fa host > /dev/null 2>&1 || bad "bowtie2-build"
    # ---------- first run ----------
    expect_ok "readreplay-clean (KneadData defaults)" readreplay-clean -1 "$R1" -2 "$R2" -x host -o s.rrm -t 2 \
        --emit1 e1.fq --emit2 e2.fq --stats s.json
    expect_ok "apply reproduces emitted reads" readreplay apply -q -1 a1.fq -2 a2.fq s.rrm "$R1" "$R2"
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
    # ---------- KneadData equivalence ----------
    if command -v kneaddata >/dev/null; then
        IFS=';' read -r -a K1 <<< "$R1"; IFS=';' read -r -a K2 <<< "$R2"
        zcat "${K1[@]}" | awk 'NR%4==1{sub(/[ \t].*$/,"")}{print}' > kin_1.fq
        zcat "${K2[@]}" | awk 'NR%4==1{sub(/[ \t].*$/,"")}{print}' > kin_2.fq
        tdir=${TRIMMOMATIC_JAR:+$(dirname "$TRIMMOMATIC_JAR")}
        if kneaddata --input1 kin_1.fq --input2 kin_2.fq --reference-db host --output kd --output-prefix kd \
             --threads 2 --bypass-trf ${tdir:+--trimmomatic "$tdir"} > kd.log 2>&1; then
            for m in 1 2; do
                [ "$(sort "kd/kd_paired_$m.fastq" | md5sum)" = "$(sort "e$m.fq" | md5sum)" ] \
                    && ok "KneadData 0.12 paired_$m == readreplay (sorted md5)" || bad "KneadData paired_$m differs"
            done
        else
            bad "KneadData run failed (see $W/kd.log)"
        fi
    else
        skip "KneadData not installed: equivalence test"
    fi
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
    readreplay-clean -1 "$R1" -2 "$R2" -x host -o so.rrm -t 2 --emit - 2> /dev/null > so.fq
    same "--emit - (stdout) == interleaved apply" so.fq inter.fq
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
echo "== $PASS passed, $FAIL failed, $SKIP skipped"
[ "$FAIL" -eq 0 ]
