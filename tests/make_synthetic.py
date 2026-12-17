#!/usr/bin/env python3
"""Synthetic paired-end test data for readreplay.

Writes a small "host" genome, three "microbial" genomes and read pairs with realistic
problems: Nextera adapter read-through for short inserts, low-quality 3' tails,
sequencing errors, N bases and Illumina 1.8+ style headers with comments.

usage: make_synthetic.py OUTDIR [--pairs N] [--seed S] [--lanes K] [--read-length L]
"""
import argparse
import gzip
import os
import random

NEXTERA = "CTGTCTCTTATACACATCTCCGAGCCCACGAGAC"   # read-through adapter (R1 side)
NEXTERA2 = "CTGTCTCTTATACACATCTGACGCTGCCGACGA"  # read-through adapter (R2 side)
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def rand_seq(rng, n, gc=0.5):
    w = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
    return "".join(rng.choices("ACGT", weights=w, k=n))


def mutate(rng, s, rate):
    out = list(s)
    for i in range(len(out)):
        r = rng.random()
        if r < rate:
            out[i] = rng.choice([b for b in "ACGT" if b != out[i]])
        elif r < rate + 0.0005:
            out[i] = "N"
    return "".join(out)


def quals(rng, n):
    q = [rng.choice("FFFFFFFFFFFFFF:,") for _ in range(n)]
    if rng.random() < 0.25:                       # degrading tail -> SLIDINGWINDOW trims
        start = rng.randint(n // 3, n - 1)
        for i in range(start, n):
            q[i] = rng.choice("#####,:")
    return "".join(q)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--pairs", type=int, default=20000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--lanes", type=int, default=1)
    ap.add_argument("--read-length", type=int, default=150)
    ap.add_argument("--host-fraction", type=float, default=0.15)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    os.makedirs(a.outdir, exist_ok=True)
    host = rand_seq(rng, 40000, 0.41)
    microbes = [rand_seq(rng, 60000, gc) for gc in (0.35, 0.5, 0.65)]
    with open(os.path.join(a.outdir, "host.fa"), "w") as f:
        f.write(">host_chr1\n")
        for i in range(0, len(host), 80):
            f.write(host[i:i + 80] + "\n")
    L = a.read_length
    lanes1 = [gzip.open(os.path.join(a.outdir, f"sample_L00{k + 1}_R1.fastq.gz"), "wt", compresslevel=1) for k in range(a.lanes)]
    lanes2 = [gzip.open(os.path.join(a.outdir, f"sample_L00{k + 1}_R2.fastq.gz"), "wt", compresslevel=1) for k in range(a.lanes)]
    per_lane = (a.pairs + a.lanes - 1) // a.lanes
    truth = open(os.path.join(a.outdir, "truth.tsv"), "w")   # read name core -> origin (host/microbe)
    for i in range(a.pairs):
        is_host = rng.random() < a.host_fraction
        src = host if is_host else rng.choice(microbes)
        ins = max(30, int(rng.gauss(320, 110)))
        ins = min(ins, len(src) - 1)
        p = rng.randint(0, len(src) - ins)
        frag = src[p:p + ins]
        if rng.random() < 0.5:
            frag = rc(frag)
        r1 = frag[:L]
        r2 = rc(frag)[:L]
        if len(r1) < L:
            r1 = (r1 + NEXTERA + rand_seq(rng, L))[:L]
            r2 = (r2 + NEXTERA2 + rand_seq(rng, L))[:L]
        r1, r2 = mutate(rng, r1, 0.004), mutate(rng, r2, 0.006)
        lane = i // per_lane
        x, y = rng.randint(1000, 30000), rng.randint(1000, 30000)
        name = f"SIM01:7:FC0001:{lane + 1}:{1101 + i // 5000}:{1000 + i}:{y}"
        truth.write(f"{name}\t{'host' if is_host else 'microbe'}\n")
        lanes1[lane].write(f"@{name} 1:N:0:ACGTACGT+TTGCAGCA\n{r1}\n+\n{quals(rng, L)}\n")
        lanes2[lane].write(f"@{name} 2:N:0:ACGTACGT+TTGCAGCA\n{r2}\n+\n{quals(rng, L)}\n")
    for f in lanes1 + lanes2 + [truth]:
        f.close()


if __name__ == "__main__":
    main()
