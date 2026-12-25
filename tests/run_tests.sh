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
# a consumer that needs the end of R1 before it reads the rest of R2 (as bowtie2 -1/-2 on two pipes)
mkdir -p inorder; mkfifo inorder/p1 inorder/p2
for m in 1 2; do gzip -cd sample_L001_R$m.fastq.gz | head -n 400 | gzip > inorder/r$m.gz; done
readreplay apply -q -1 inorder/b1 -2 inorder/b2 - inorder/r1.gz inorder/r2.gz
( timeout 25 cat inorder/p1 > inorder/a1; timeout 25 cat inorder/p2 > inorder/a2 ) & rd=$!
if timeout 20 readreplay apply -q -1 inorder/p1 -2 inorder/p2 - inorder/r1.gz inorder/r2.gz; then
    wait $rd; { [ -s inorder/b1 ] && cmp -s inorder/b1 inorder/a1 && cmp -s inorder/b2 inorder/a2; } \
        && ok "two named pipes: each is closed as soon as it has been read" || bad "two named pipes read one after the other: content"
else kill $rd 2> /dev/null; bad "two named pipes read one after the other: hangs"; fi
# nothing to write into a named pipe that the consumer has already opened: must end, every time
mkfifo inorder/e; : > inorder/empty1.fq; : > inorder/empty2.fq; hang=0
for _ in $(seq 1 40); do
    timeout 10 cat inorder/e > /dev/null & rd=$!
    timeout 5 readreplay apply -q -o inorder/e - inorder/empty1.fq inorder/empty2.fq || hang=$((hang + 1))
    wait $rd
done
[ "$hang" -eq 0 ] && ok "no reads into a named pipe: ends (40 runs)" || bad "no reads into a named pipe: $hang of 40 runs hung or failed"
# ---------- outputs that are not what they seem, and inputs that must survive ----------
mkdir -p rv && ( cd rv
printf '@a/1\nAC\n+\nIJ\n' > one; printf '@a/2\nGT\n+\nKL\n' > two
readreplay derive -q -o pair one two one two
ln -s same.fq link.fq
expect_fail "an output that is a link to a missing file is refused (would be the same file as -2)" "link to a file that does not exist" readreplay apply -q -1 link.fq -2 same.fq pair one two
[ ! -e same.fq ] && ok "nothing was written for the refused pair of outputs" || bad "refused outputs: a file was written"
expect_fail "-1 and -2 in one new file are refused" "same file" readreplay apply -q -1 x.fq -2 ./x.fq pair one two
ln one ./-; cp one one.keep
expect_fail "--stats - is refused (no file named '-' is written)" "not a file name" readreplay verify -q --stats - pair one two
same "raw file linked as '-' is unchanged" one one.keep; rm -f ./-
readreplay derive -q -o 'mask;one.rrm' one two one two; cp 'mask;one.rrm' mask.keep
expect_fail "a mask with ';' in its name is not overwritten by apply -o" "one of the input files" readreplay apply -q -o 'mask;one.rrm' 'mask;one.rrm' one two
same "that mask is unchanged" 'mask;one.rrm' mask.keep
mkdir sd; expect_fail "--stats onto a folder is refused" "is a folder" readreplay verify -q --stats sd pair one two
bash -c 'p=t.rrm.tmp$$; cp one "$p"; echo "$p" > name; exec readreplay derive -q -o t.rrm "$p" two one two' && same "a raw file named like the old temporary mask survives derive" "$(cat name)" one.keep \
    || bad "derive with a raw file named MASK.tmpPID"
ls t.rrm.tmp?????? > /dev/null 2>&1 && bad "temporary mask left behind" || ok "no temporary mask left behind"
) > rv.log 2>&1; grep -E '^(PASS|FAIL|      )' rv.log
PASS=$((PASS + $(grep -c '^PASS' rv.log))); FAIL=$((FAIL + $(grep -c '^FAIL' rv.log)))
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
    expect_ok "a change in a pair removed by trimming does not affect the clean set" readreplay apply -q --no-size-check -o /dev/null s.rrm x_mod1.fq x_raw2.fq
    expect_fail "...but verify detects it through the dehosted checksum" "dehosted" readreplay verify -q --no-size-check s.rrm x_mod1.fq x_raw2.fq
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
    expect_fail "from-sam rejects a #Q read that is not full length" "full-length" readreplay from-sam -q -o /dev/null "$R1" "$R2" x_bad.sam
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
                [ "$(sort "kd/kd_paired_$m.fastq" | md5sum)" = "$(sort "e$m.fq" | md5sum)" ] \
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
                    [ -s "kdr/kdr_paired_$m.fastq" ] && [ "$(sort "kdr/kdr_paired_$m.fastq" | md5sum)" = "$(sort "e$m.fq" | md5sum)" ] \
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
same "...and raw R1 is untouched" own/r1.gz sample_L001_R1.fastq.gz
same "...and raw R2 is untouched" own/r2.gz sample_L001_R2.fastq.gz
same "...and the mask is untouched" own/s.rrm own/keep.rrm

# standard output and pipes that are also given by name; SAM on standard input; outputs behind links
MSG="two outputs are the same file"
mkdir -p col2; printf '@a\nACGT\n+\nIIII\n@b\nGGCC\n+\nFFFF\n' > col2/R1.fq; printf '@a\nTTTT\n+\nIIII\n@b\nAAAA\n+\nFFFF\n' > col2/R2.fq
printf 'a#0/1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\na#0/2\t4\t*\t0\t0\t*\t*\t0\t0\tTTTT\tIIII\n' > col2/aln.sam; cp col2/aln.sam col2/aln.keep
readreplay derive -q -o col2/m.rrm col2/R1.fq col2/R2.fq col2/R1.fq col2/R2.fq
sameout() { readreplay apply -q -1 - -2 col2/out.fq col2/m.rrm col2/R1.fq col2/R2.fq > col2/out.fq; }
expect_fail "apply: -1 on stdout and -2 in the file stdout goes to are refused" "$MSG" sameout
mkfifo col2/pipe
expect_fail "apply: -1 and -2 into one named pipe are refused" "$MSG" timeout 20 readreplay apply -q -1 col2/pipe -2 col2/pipe col2/m.rrm col2/R1.fq col2/R2.fq
fd1() { readreplay apply -q -1 /dev/fd/1 -2 /dev/fd/1 col2/m.rrm col2/R1.fq col2/R2.fq | cat > /dev/null; return "${PIPESTATUS[0]}"; }
expect_fail "apply: -1 and -2 both as /dev/fd/1 are refused" "$MSG" fd1
expect_ok "...but both mates may go to /dev/null" readreplay apply -q -1 /dev/null -2 /dev/null col2/m.rrm col2/R1.fq col2/R2.fq
for o in "-o col2/x.rrm --emit col2/aln.sam" "-o col2/aln.sam" "-o col2/x.rrm --stats col2/aln.sam"; do
    samin() { readreplay from-sam -q $o col2/R1.fq col2/R2.fq < col2/aln.sam; }
    expect_fail "from-sam: the SAM on standard input is refused as output ($o)" "read from standard input" samin
done
same "...and the SAM is untouched" col2/aln.sam col2/aln.keep
sed 's/GGCC/GGCA/' col2/R1.fq > col2/W1.fq; echo previous > col2/t.fq; ln -s t.fq col2/l.fq
expect_fail "apply through a link with changed raw reads fails" "emptied incomplete output" readreplay apply -q -o col2/l.fq col2/m.rrm col2/W1.fq col2/R2.fq
[ -L col2/l.fq ] && [ ! -s col2/t.fq ] && ok "...the link stays and the file behind it holds no invalid reads" || bad "invalid reads were left behind the link"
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
# an output in the file that takes the messages; a file named '-' is not standard output
readreplay apply -o col2/res.fq col2/m.rrm col2/R1.fq col2/R2.fq 2> col2/res.fq && bad "apply -o FILE 2>FILE was not refused" || ok "apply: an output that also takes the messages is refused"
ln col2/m.rrm ./-
dash() { readreplay apply -q -o - col2/m.rrm col2/R1.fq col2/R2.fq > col2/dash.fq; }
expect_ok "apply -o - with a file named '-' beside it writes to standard output" dash; rm -f ./-
[ "$(wc -l < col2/dash.fq)" -eq 16 ] && ok "...all reads arrive" || bad "apply -o - gave $(wc -l < col2/dash.fq) lines"
# one mate on standard output, the other in a named pipe, read one after the other
mkfifo col2/p2
( readreplay apply -q -1 - -2 col2/p2 col2/m.rrm col2/R1.fq col2/R2.fq | timeout 20 cat - col2/p2 > col2/seq.fq ) && [ "$(wc -l < col2/seq.fq)" -eq 16 ] \
    && ok "apply -1 - -2 PIPE: a reader that takes stdout first and the pipe afterwards gets both mates" || bad "apply -1 - -2 PIPE read one after the other: hang or reads missing"
( readreplay apply -q -1 col2/p2 -2 - col2/m.rrm col2/R1.fq col2/R2.fq | timeout 20 cat - col2/p2 > col2/seq.fq ) && [ "$(wc -l < col2/seq.fq)" -eq 16 ] \
    && ok "...and with the mates the other way round" || bad "apply -1 PIPE -2 - read one after the other: hang or reads missing"
echo keep > col2/old.fq
expect_fail "apply with a wrong raw file name fails" "cannot read|cannot open" readreplay apply -q -o col2/old.fq col2/m.rrm col2/nope.fq col2/R2.fq
[ "$(cat col2/old.fq)" = keep ] && ok "...and an output of an earlier run is untouched" || bad "an earlier output was emptied by a wrong file name"

echo "== $PASS passed, $FAIL failed, $SKIP skipped"
[ "$FAIL" -eq 0 ]
