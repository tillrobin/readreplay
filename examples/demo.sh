#!/usr/bin/env bash
# readreplay in two minutes: synthetic Illumina read pairs, first run, replay and checks.
# (Single-end, Nanopore and HiFi reads work the same way, see Quick start in the README.)
#
# usage: bash examples/demo.sh [WORKDIR]      (default: ./readreplay-demo)
#
# Needs readreplay, readreplay-clean, bowtie2(-build), Trimmomatic and python3 in PATH,
# e.g. the conda environment from the README. Runs in well under a minute on 2 threads.
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
GEN="$HERE/../tests/make_synthetic.py"
W=${1:-readreplay-demo}
T=${DEMO_THREADS:-2}

die() { echo "demo: $*" >&2; exit 1; }
step() { printf '\n== %s\n' "$*"; }
size() { stat -c %s "$1" 2>/dev/null || stat -f %z "$1"; }   # GNU or BSD stat
human() { awk -v b="$1" 'BEGIN { split("B KB MB GB", u); i = 1; while (b >= 1000 && i < 4) { b /= 1000; i++ } printf (i == 1 ? "%d %s" : "%.1f %s"), b, u[i] }'; }

# --- checks before doing anything -----------------------------------------------------
for c in readreplay readreplay-clean bowtie2 bowtie2-build python3 gzip cmp; do
    command -v "$c" >/dev/null || die "'$c' not found in PATH (see Installation in the README)"
done
if ! command -v trimmomatic >/dev/null && [ ! -r "${TRIMMOMATIC_JAR:-/nonexistent}" ]; then
    die "Trimmomatic not found: install it (conda: trimmomatic) or set TRIMMOMATIC_JAR"
fi
[ -r "$GEN" ] || die "test data generator not found: $GEN"
[ -e "$W" ] && die "'$W' already exists; remove it or give another directory"
mkdir -p "$W"
cd "$W"
echo "readreplay demo in $(pwd) ($(readreplay version))"

# --- 1. data ---------------------------------------------------------------------------
step "1. Synthetic raw reads: 20,000 pairs (15 % host, adapters, low-quality tails)"
python3 "$GEN" data --pairs 20000 --seed 7 >/dev/null
bowtie2-build -q --threads "$T" data/host.fa data/host >/dev/null
R1=data/sample_L001_R1.fastq.gz
R2=data/sample_L001_R2.fastq.gz
[ -s "$R1" ] && [ -s "$R2" ] || die "generator wrote no reads"

# --- 2. first run ----------------------------------------------------------------------
step "2. First run: trim and remove host like KneadData, keep only the mask"
# --emit writes the cleaned reads as well, only so that the demo can compare them below
readreplay-clean -1 "$R1" -2 "$R2" -x data/host -o sample.rrm -t "$T" \
    --emit cleaned.fq --stats clean.json --log-dir logs
[ -s sample.rrm ] || die "no mask written"
gzip -c cleaned.fq > cleaned.fq.gz

raw=$(( $(size "$R1") + $(size "$R2") ))
cln=$(size cleaned.fq.gz)
msk=$(size sample.rrm)
printf '   raw reads (gzip)       %10s\n' "$(human "$raw")"
printf '   cleaned reads (gzip)   %10s   <- what is usually kept next to the raw reads\n' "$(human "$cln")"
printf '   mask                   %10s   <- what readreplay keeps instead (%d times smaller)\n' \
    "$(human "$msk")" "$(( cln / msk ))"
echo "   (24 public runs: 108 to 682 times; these synthetic reads need more trimming than real ones)"

# --- 3. replay -------------------------------------------------------------------------
step "3. Later analysis: rebuild the cleaned reads from raw reads + mask"
readreplay apply -q sample.rrm "$R1" "$R2" > replayed.fq
if cmp -s cleaned.fq replayed.fq; then
    echo "   replayed reads are byte-identical to the first run's output ($(( $(wc -l < replayed.fq) / 8 )) pairs)"
else
    die "replayed reads differ from the first run's output"
fi
echo "   in a pipeline: readreplay apply sample.rrm R1 R2 | metaphlan --input_type fastq ..."

# --- 4. host-free reads ----------------------------------------------------------------
step "4. Host removed but untrimmed, from the same mask (e.g. for ENA/SRA submission)"
readreplay apply -q --reads dehosted -1 dehosted_R1.fq -2 dehosted_R2.fq sample.rrm "$R1" "$R2"
n_dh=$(( $(wc -l < dehosted_R1.fq) / 4 ))
n_mic=$(awk -F'\t' '$2 == "microbe"' data/truth.tsv | wc -l)
echo "   $n_dh host-free pairs at full length; the generator made $n_mic microbial pairs"

# --- 5. safety -------------------------------------------------------------------------
step "5. Wrong raw files are refused"
python3 - "$R1" altered_R1.fastq.gz <<'EOF'
import gzip, sys
with gzip.open(sys.argv[1], "rt") as f:
    lines = f.readlines()
s = lines[1].rstrip("\n")
lines[1] = ("T" if s[0] != "T" else "G") + s[1:] + "\n"   # change one base of the first read
with gzip.open(sys.argv[2], "wt") as f:
    f.writelines(lines)
EOF
if readreplay apply -q --no-size-check sample.rrm altered_R1.fastq.gz "$R2" > /dev/null 2> altered.err; then
    die "a changed raw file was not detected"
fi
echo "   one changed base in R1 -> apply stops with an error:"
sed 's/^/     /' altered.err | head -3
readreplay verify -q sample.rrm "$R1" "$R2" || die "verify failed on the real raw files"
echo "   readreplay verify on the real raw files: ok (checksums of both read sets and MD5 of the raw files)"

# --- 6. what the mask records ----------------------------------------------------------
step "6. The mask describes itself: readreplay info sample.rrm (excerpt)"
readreplay info sample.rrm | python3 -c '
import json, sys
d = json.load(sys.stdin)
keep = ["pairs_raw", "pairs_kept", "read_sets"]
print("   " + ", ".join(f"{k}: {d[k]}" for k in keep if k in d))
'
printf '\nDone. Files are in %s; delete the folder when you no longer need it.\n' "$(pwd)"
