#!/usr/bin/env python3
"""Benchmark figures for the README, drawn from docs/benchmarks/public_runs.tsv.

    python3 docs/figures/make_figures.py

Writes a light and a dark version of each figure (SVG) next to this script.
Colours: blue = readreplay, orange = the conventional alternative (KneadData, or reading
stored gzipped cleaned reads). Marker shape repeats the distinction for colour-blind readers.
"""
import csv
import math
import os
import statistics
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
TSV = os.path.join(HERE, "..", "benchmarks", "public_runs.tsv")
MPA_TSV = os.path.join(HERE, "..", "benchmarks", "metaphlan_overhead.tsv")

# Prices for the cost comparison (AWS us-east-1, on-demand, checked December 2026):
#   S3 Standard storage USD 0.023 per GB-month; EC2 c7i.4xlarge (16 vCPU) USD 0.714 per hour.
S3_GB_MONTH = 0.023
VCPU_HOUR = 0.714 / 16

THEMES = {
    "light": dict(page="#ffffff", text="#191919", text2="#666666", grid="#e5e5e5", axis="#bdbdbd",
                  rr="#257de0", alt="#f47230", bar="#257de0"),
    "dark": dict(page="#0d1117", text="#efefef", text2="#9c9c9c", grid="#30363d", axis="#545d68",
                 rr="#338ced", alt="#e76624", bar="#338ced"),
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "svg.fonttype": "path",
    "svg.hashsalt": "readreplay",
    "axes.linewidth": 0.8,
})


def load():
    with open(TSV, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != 24:
        sys.exit(f"expected 24 runs, found {len(rows)}")
    num = ["raw_pairs", "kept_pairs", "mask_bytes_per_raw_pair", "gzip_cleaned_to_mask",
           "raw_gzip_bytes", "cleaned_gzip_bytes", "mask_bytes",
           "kneaddata_wall_s", "readreplay_wall_s", "kneaddata_cpu_s", "readreplay_cpu_s",
           "gzip_read_cpu_s_per_10M_pairs", "apply_cpu_s_per_10M_pairs"]
    for r in rows:
        for k in num:
            r[k] = float(r[k])
            if not r[k] > 0:
                sys.exit(f"{r['run']}: {k} must be > 0")
        if r["identical_to_kneaddata"] != "yes":
            sys.exit(f"{r['run']}: not identical to KneadData")
    if len({r["run"] for r in rows}) != len(rows):
        sys.exit("duplicate runs")
    return rows


def layout(rows):
    """y position per run, top to bottom, with a header row per data set."""
    ys, headers, y = [], [], 0.0
    last = None
    for r in rows:
        if r["project"] != last:
            if last is not None:
                y += 0.6
            headers.append((y, f"{r['data_set']} ({r['project']})"))
            y += 1.0
            last = r["project"]
        ys.append(y)
        y += 1.0
    return ys, headers, y


def style_axis(ax, th, ymax, log=False):
    ax.set_ylim(ymax - 0.3, -0.7)
    ax.yaxis.set_major_locator(NullLocator())
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(th["axis"])
    ax.tick_params(axis="x", colors=th["text2"], labelsize=8, length=3, color=th["axis"])
    ax.grid(axis="x", color=th["grid"], linewidth=0.6)
    ax.set_axisbelow(True)
    ax.set_facecolor("none")
    if log:
        ax.set_xscale("log")
        ax.xaxis.set_minor_locator(NullLocator())


def run_labels(ax, rows, ys, headers, th):
    for y, r in zip(ys, rows):
        ax.text(-0.02, y, r["run"], transform=ax.get_yaxis_transform(), ha="right", va="center",
                fontsize=8, color=th["text2"])
    fig = ax.figure
    for y, h in headers:
        # left-aligned at the figure edge; the header row has no data, so it may run into the plot
        x0 = fig.transFigure.inverted().transform(ax.transData.transform((ax.get_xlim()[0], y)))
        fig.text(0.012, x0[1], h, ha="left", va="center", fontsize=8.5, color=th["text"],
                 fontweight="bold", bbox=dict(facecolor=th["page"], edgecolor="none", pad=1.5))


def secs(v, _):
    if v >= 3600:
        return f"{v / 3600:g} h"
    if v >= 60:
        return f"{v / 60:g} min"
    return f"{v:g} s"


def dumbbell(ax, rows, ys, a_key, b_key, th):
    for y, r in zip(ys, rows):
        a, b = r[a_key], r[b_key]
        ax.plot([a, b], [y, y], color=th["axis"], linewidth=2, solid_capstyle="round", zorder=1)
        ax.scatter([a], [y], s=34, marker="s", color=th["alt"], zorder=3, linewidths=0)
        ax.scatter([b], [y], s=40, marker="o", color=th["rr"], zorder=3, linewidths=0)


def legend(fig, th, alt_label, rr_label, x=0.30, y=0.985):
    h = [Line2D([], [], marker="s", linestyle="", color=th["alt"], markersize=6, label=alt_label),
         Line2D([], [], marker="o", linestyle="", color=th["rr"], markersize=6.5, label=rr_label)]
    leg = fig.legend(handles=h, loc="upper left", bbox_to_anchor=(x, y), ncol=2, frameon=False,
                     fontsize=9, handletextpad=0.3, columnspacing=1.6)
    for t in leg.get_texts():
        t.set_color(th["text"])


def fig_runtime(rows, th, out):
    ys, headers, ymax = layout(rows)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.6, 7.4), sharey=True,
                                 gridspec_kw=dict(wspace=0.22))
    fig.subplots_adjust(left=0.17, right=0.93, top=0.90, bottom=0.07)
    fig.patch.set_alpha(0)
    dumbbell(a1, rows, ys, "kneaddata_wall_s", "readreplay_wall_s", th)
    dumbbell(a2, rows, ys, "kneaddata_cpu_s", "readreplay_cpu_s", th)
    for ax, title in ((a1, "Wall-clock time"), (a2, "CPU time")):
        style_axis(ax, th, ymax, log=True)
        ax.xaxis.set_major_formatter(FuncFormatter(secs))
        ax.set_title(title, loc="left", fontsize=9.5, color=th["text"], fontweight="bold", pad=6)
    a1.xaxis.set_major_locator(FixedLocator([10, 30, 60, 300, 1200]))
    a1.set_xlim(8, 2000)
    a2.xaxis.set_major_locator(FixedLocator([120, 600, 1800, 3600, 7200]))
    a2.set_xlim(100, 10000)
    run_labels(a1, rows, ys, headers, th)
    # speed-up per run, right of the wall-clock panel
    for y, r in zip(ys, rows):
        f = r["kneaddata_wall_s"] / r["readreplay_wall_s"]
        a1.text(1.02, y, f"{f:.1f}x", transform=a1.get_yaxis_transform(), ha="left", va="center",
                fontsize=7.5, color=th["text2"])
    for y, r in zip(ys, rows):
        f = r["readreplay_cpu_s"] / r["kneaddata_cpu_s"]
        a2.text(1.02, y, f"{f:.2f}", transform=a2.get_yaxis_transform(), ha="left", va="center",
                fontsize=7.5, color=th["text2"])
    a1.text(1.02, -0.75, "faster", transform=a1.get_yaxis_transform(), ha="left", va="bottom",
            fontsize=7.5, color=th["text2"])
    a2.text(1.02, -0.75, "ratio", transform=a2.get_yaxis_transform(), ha="left", va="bottom",
            fontsize=7.5, color=th["text2"])
    legend(fig, th, "KneadData 0.12.0", "readreplay-clean", x=0.17)
    fig.savefig(out, transparent=True, metadata={"Date": None})
    plt.close(fig)


def fig_evaluation(rows, th, out):
    ys, headers, ymax = layout(rows)
    fig, axes = plt.subplots(1, 3, figsize=(9.6, 7.0), sharey=True, gridspec_kw=dict(wspace=0.16))
    fig.subplots_adjust(left=0.17, right=0.97, top=0.91, bottom=0.07)
    fig.patch.set_alpha(0)
    vals = [
        ([100 * r["kept_pairs"] / r["raw_pairs"] for r in rows], "Pairs kept (%)", False, (0, 100)),
        ([r["mask_bytes_per_raw_pair"] for r in rows], "Mask size (bytes per raw pair)", False, (0, 1.3)),
        ([r["gzip_cleaned_to_mask"] for r in rows], "Gzipped cleaned reads / mask", False, (0, 700)),
    ]
    for ax, (v, title, log, lim) in zip(axes, vals):
        ax.barh(ys, v, height=0.62, color=th["bar"], linewidth=0)
        style_axis(ax, th, ymax, log=log)
        ax.set_xlim(*lim)
        ax.set_title(title, loc="left", fontsize=9.5, color=th["text"], fontweight="bold", pad=18)
        med = statistics.median(v)
        ax.axvline(med, color=th["text2"], linewidth=1, linestyle=(0, (3, 2)), zorder=4)
        lab = f"{med:.2f}" if med < 10 else f"{med:.0f}"
        ax.text(med, -0.75, f" median {lab}", ha="left", va="bottom", fontsize=7.5, color=th["text2"])
    axes[2].xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}x"))
    run_labels(axes[0], rows, ys, headers, th)
    fig.savefig(out, transparent=True, metadata={"Date": None})
    plt.close(fig)


def fig_replay(rows, th, out):
    ys, headers, ymax = layout(rows)
    fig, ax = plt.subplots(figsize=(7.2, 7.0))
    fig.subplots_adjust(left=0.22, right=0.96, top=0.90, bottom=0.07)
    fig.patch.set_alpha(0)
    dumbbell(ax, rows, ys, "gzip_read_cpu_s_per_10M_pairs", "apply_cpu_s_per_10M_pairs", th)
    style_axis(ax, th, ymax)
    ax.set_xlim(0, 50)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g} s"))
    ax.set_title("CPU time per 10 million raw pairs", loc="left", fontsize=9.5, color=th["text"],
                 fontweight="bold", pad=6)
    run_labels(ax, rows, ys, headers, th)
    h = [Line2D([], [], marker="s", linestyle="", color=th["alt"], markersize=6, label="read stored gzipped cleaned reads"),
         Line2D([], [], marker="o", linestyle="", color=th["rr"], markersize=6.5, label="readreplay apply (raw reads + mask)")]
    leg = fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.02, 0.985), ncol=2, frameon=False,
                     fontsize=9, handletextpad=0.3, columnspacing=1.6)
    for t in leg.get_texts():
        t.set_color(th["text"])
    fig.savefig(out, transparent=True, metadata={"Date": None})
    plt.close(fig)


def break_even(r):
    """Reads per month above which keeping the gzipped cleaned reads in S3 Standard is cheaper
    than replaying them: monthly storage cost / extra CPU cost of one replay."""
    extra_cpu_s = (r["apply_cpu_s_per_10M_pairs"] - r["gzip_read_cpu_s_per_10M_pairs"]) * r["raw_pairs"] / 1e7
    if extra_cpu_s <= 0:
        sys.exit(f"{r['run']}: replay not more expensive than reading gzip; check the timings")
    storage = r["cleaned_gzip_bytes"] / 1e9 * S3_GB_MONTH
    return storage / (extra_cpu_s / 3600 * VCPU_HOUR), storage, extra_cpu_s


def fig_break_even(rows, th, out):
    ys, headers, ymax = layout(rows)
    fig, ax = plt.subplots(figsize=(7.6, 7.0))
    fig.subplots_adjust(left=0.22, right=0.95, top=0.91, bottom=0.07)
    fig.patch.set_alpha(0)
    v = [break_even(r)[0] for r in rows]
    # dots on a log axis (a bar length has no meaning on a log scale)
    ax.hlines(ys, 5, v, color=th["axis"], linewidth=1.5, zorder=1)
    ax.scatter(v, ys, s=40, marker="o", color=th["rr"], linewidths=0, zorder=3)
    style_axis(ax, th, ymax, log=True)
    ax.set_xlim(5, 3000)
    ax.xaxis.set_major_locator(FixedLocator([10, 30, 100, 300, 1000, 3000]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
    ax.set_title("Analyses per month before storing cleaned reads pays off", loc="left", fontsize=9.5,
                 color=th["text"], fontweight="bold", pad=18)
    lo = min(range(len(v)), key=lambda i: v[i])
    ax.text(v[lo], ys[lo], f"   {v[lo]:.0f}", ha="left", va="center", fontsize=8, color=th["text"])
    med = statistics.median(v)
    ax.axvline(med, color=th["text2"], linewidth=1, linestyle=(0, (3, 2)), zorder=4)
    ax.text(med, -0.75, f" median {med:.0f}", ha="left", va="bottom", fontsize=7.5, color=th["text2"])
    run_labels(ax, rows, ys, headers, th)
    fig.savefig(out, transparent=True, metadata={"Date": None})
    plt.close(fig)


MPA_MODES = ("stored", "pipe", "replay")


def load_mpa():
    """MetaPhlAn timings per run and mode: stored = MetaPhlAn opens the gzipped files itself,
    pipe = the gzipped files decompressed by a separate process into MetaPhlAn's stdin,
    replay = readreplay apply into MetaPhlAn's stdin. Means over repeats."""
    if not os.path.exists(MPA_TSV):
        return None
    with open(MPA_TSV, newline="") as f:
        m = list(csv.DictReader(f, delimiter="\t"))
    agg = {}
    for r in m:
        if r["mode"] not in MPA_MODES:
            sys.exit(f"unknown MetaPhlAn mode {r['mode']}")
        a = agg.setdefault(r["run"], {"project": r["project"], "run": r["run"], "kept_pairs": int(r["kept_pairs"]),
                                      "raw_pairs": int(r["raw_pairs"]), "times": {}})
        a["times"].setdefault(r["mode"], []).append((float(r["wall_s"]), float(r["cpu_s"])))
    res = []
    for a in agg.values():
        n = {k: len(v) for k, v in a["times"].items()}
        if "stored" not in n or "replay" not in n or len(set(n.values())) != 1:
            sys.exit(f"{a['run']}: unpaired MetaPhlAn measurements {n}")
        for mode, v in a["times"].items():
            a[mode + "_wall"] = statistics.mean(x[0] for x in v)
            a[mode + "_cpu"] = statistics.mean(x[1] for x in v)
        a["modes"] = [k for k in MPA_MODES if k in a["times"]]
        a["reps"] = n["stored"]
        res.append(a)
    return res


def fig_metaphlan(mrows, th, out):
    """Change of MetaPhlAn run time versus MetaPhlAn opening the stored gzipped files itself."""
    n = len(mrows)
    modes = [k for k in ("pipe", "replay") if all(k in r["modes"] for r in mrows)]
    colour = {"pipe": th["alt"], "replay": th["rr"]}
    label = {"pipe": "stored gzip, decompressed separately | metaphlan", "replay": "readreplay apply | metaphlan"}
    h = 0.62 * n + 1.5
    fig, axes = plt.subplots(1, 2, figsize=(9.6, h), sharey=True, gridspec_kw=dict(wspace=0.12))
    fig.subplots_adjust(left=0.27, right=0.97, top=1 - 0.85 / h, bottom=0.45 / h)
    fig.patch.set_alpha(0)
    ys = list(range(n))

    def ch(r, mode, k):
        return 100 * (r[f"{mode}_{k}"] - r[f"stored_{k}"]) / r[f"stored_{k}"]

    allv = [ch(r, md, k) for r in mrows for md in modes for k in ("wall", "cpu")]
    lim = (min(min(allv), -5) * 1.3, max(max(allv), 5) * 1.3)
    bh = 0.7 / len(modes)
    for ax, key, title in ((axes[0], "wall", "Wall-clock time"), (axes[1], "cpu", "CPU time")):
        for mi, mode in enumerate(modes):
            off = (mi - (len(modes) - 1) / 2) * bh
            v = [ch(r, mode, key) for r in mrows]
            ax.barh([y + off for y in ys], v, height=bh * 0.9, color=colour[mode], linewidth=0)
            for y, x in zip(ys, v):
                ax.text(x, y + off, (" 0.0 % " if abs(x) < 0.05 else f" {x:+.1f} % ".replace("-", "−")), ha="right" if x < 0 else "left",
                        va="center", fontsize=7.5, color=th["text"])
        ax.axvline(0, color=th["axis"], linewidth=1)
        style_axis(ax, th, n)
        ax.set_ylim(n - 0.4, -0.6)
        ax.set_xlim(*lim)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:+.0f} %".replace("-", "−") if x else "0"))
        ax.set_title(title, loc="left", fontsize=9.5, color=th["text"], fontweight="bold", pad=6)
    for y, r in zip(ys, mrows):
        axes[0].text(-0.03, y, f"{r['run']} ({r['project']})\n{r['kept_pairs'] / 1e6:.2f} M of {r['raw_pairs'] / 1e6:.2f} M pairs kept",
                     transform=axes[0].get_yaxis_transform(), ha="right", va="center", fontsize=8, color=th["text2"])
    fig.text(0.27, 1 - 0.08 / h, "MetaPhlAn run time, change versus MetaPhlAn reading the stored gzipped files itself",
             ha="left", va="top", fontsize=9.5, color=th["text"])
    hd = [matplotlib.patches.Patch(color=colour[k], label=label[k]) for k in modes]
    leg = fig.legend(handles=hd, loc="upper left", bbox_to_anchor=(0.265, 1 - 0.3 / h), ncol=len(modes), frameon=False,
                     fontsize=8.5, handlelength=1.2, columnspacing=1.6)
    for t in leg.get_texts():
        t.set_color(th["text"])
    fig.savefig(out, transparent=True, metadata={"Date": None})
    plt.close(fig)


def fig_headline(rows, mrows, th, out):
    """Two plain bar charts for the top of the README: storage of the 24 public runs
    (gzipped cleaned reads vs masks) and MetaPhlAn run time in the least favourable run
    (stored gzipped cleaned reads vs readreplay apply)."""
    cl = sum(r["cleaned_gzip_bytes"] for r in rows) / 1e9
    mk = sum(r["mask_bytes"] for r in rows) / 1e9
    worst = min(mrows, key=lambda r: r["kept_pairs"] / r["raw_pairs"])
    st, rp = worst["stored_wall"], worst["replay_wall"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.6, 3.9), gridspec_kw=dict(wspace=0.45))
    fig.subplots_adjust(left=0.07, right=0.97, top=0.80, bottom=0.17)
    fig.patch.set_alpha(0)
    labels = ["Cleaned reads\n(gzip)", "readreplay\nmask"]
    for ax, vals, unit, title, sub in (
        (a1, (cl, mk), "GB", "Storage", f"{len(rows)} public runs, human and mouse"),
        (a2, (st, rp), "s", "MetaPhlAn run time",
         f"least favourable run ({100 * worst['kept_pairs'] / worst['raw_pairs']:.0f} % of pairs kept)"),
    ):
        ax.bar([0, 1], vals, width=0.55, color=[th["alt"], th["rr"]], linewidth=0)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(labels if ax is a1 else ["Stored cleaned\nreads (gzip)", "readreplay\napply"],
                           fontsize=11, color=th["text"])
        ax.set_xlim(-0.6, 1.6)
        ax.set_ylim(0, max(vals) * 1.42)
        ax.yaxis.set_visible(False)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.spines["bottom"].set_color(th["axis"])
        ax.tick_params(axis="x", length=0, pad=6)
        ax.set_facecolor("none")
        for x, v in zip((0, 1), vals):
            txt = (f"{v:.1f} {unit}" if v >= 1 else f"{v:.2f} {unit}") if unit == "GB" else f"{v:.0f} {unit}"
            ax.text(x, v + max(vals) * 0.03, txt, ha="center", va="bottom", fontsize=12, color=th["text"],
                    fontweight="bold")
        ax.set_title(title, loc="left", fontsize=13, color=th["text"], fontweight="bold", pad=22)
        ax.text(0, 1.02, sub, transform=ax.transAxes, ha="left", va="bottom", fontsize=9.5, color=th["text2"])
    # arrow and factor: storage
    a1.annotate("", xy=(1, cl * 0.17), xytext=(0.30, cl * 0.70),
                arrowprops=dict(arrowstyle="-|>", color=th["text"], lw=1.6, connectionstyle="arc3,rad=-0.25"))
    a1.text(0.80, cl * 0.70, f"{cl / mk:.0f}x\nsmaller", ha="left", va="center", fontsize=13,
            color=th["text"], fontweight="bold")
    # arrow and change: run time
    ch = 100 * (rp - st) / st
    top = max(st, rp)
    a2.annotate("", xy=(1, top * 1.20), xytext=(0, top * 1.20),
                arrowprops=dict(arrowstyle="-|>", color=th["text"], lw=1.6))
    a2.text(0.5, top * 1.25, f"same run time ({ch:+.0f} %)".replace("-", "−"), ha="center",
            va="bottom", fontsize=12, color=th["text"], fontweight="bold")
    fig.savefig(out, transparent=True, metadata={"Date": None})
    plt.close(fig)


def fig_overview(th, out):
    """Simple two-row overview of the workflow, drawn large enough to read on GitHub."""
    from matplotlib.patches import FancyBboxPatch
    fig = plt.figure(figsize=(9.6, 3.9))
    fig.patch.set_alpha(0)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 98)
    ax.set_ylim(0, 39)
    ax.axis("off")

    def box(x, y, w, h, title, sub, colour):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.6",
                                    facecolor=th["page"], edgecolor=colour, linewidth=2))
        ax.text(x + w / 2, y + h * 0.63, title, ha="center", va="center", fontsize=12.5, color=th["text"],
                fontweight="bold")
        ax.text(x + w / 2, y + h * 0.28, sub, ha="center", va="center", fontsize=10, color=th["text2"])

    def arrow(x0, y0, x1, y1):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                    arrowprops=dict(arrowstyle="-|>", color=th["text2"], lw=1.8, shrinkA=0, shrinkB=0))

    w, h = 24, 10
    xs = (9, 41, 72)
    yt, yb = 24, 4
    ax.text(1, yt + h / 2, "Once per\nsample", ha="left", va="center", fontsize=10.5, color=th["text2"])
    ax.text(1, yb + h / 2, "Every\nanalysis", ha="left", va="center", fontsize=10.5, color=th["text2"])
    box(xs[0], yt, w, h, "Raw reads", "R1 + R2 .fastq.gz, kept", th["axis"])
    box(xs[1], yt, w, h, "readreplay-clean", "trim + remove host", th["rr"])
    box(xs[2], yt, w, h, "Mask (.rrm)", "~0.4 byte per read pair", th["rr"])
    box(xs[0], yb, w, h, "Raw reads + mask", "same files as above", th["axis"])
    box(xs[1], yb, w, h, "readreplay apply", "checksum-checked replay", th["rr"])
    box(xs[2], yb, w, h, "Your analysis", "MetaPhlAn, HUMAnN, ...", th["axis"])
    for y in (yt, yb):
        arrow(xs[0] + w, y + h / 2, xs[1], y + h / 2)
        arrow(xs[1] + w, y + h / 2, xs[2], y + h / 2)
    # mask feeds the replay row
    ax.annotate("", xy=(xs[0] + w * 0.80, yb + h + 0.4), xytext=(xs[2] + w / 2, yt - 0.4),
                arrowprops=dict(arrowstyle="-|>", color=th["text2"], lw=1.4, linestyle=(0, (4, 3)),
                                connectionstyle="arc3,rad=-0.12", shrinkA=2, shrinkB=2))
    ax.text(48, 19, "cleaned reads are not stored", ha="center", va="center", fontsize=10,
            color=th["text2"], style="italic")
    fig.savefig(out, transparent=True, metadata={"Date": None})
    plt.close(fig)


def main():
    rows = load()
    wall = [r["kneaddata_wall_s"] / r["readreplay_wall_s"] for r in rows]
    cpu = [r["readreplay_cpu_s"] / r["kneaddata_cpu_s"] for r in rows]
    print(f"wall-clock speed-up: median {statistics.median(wall):.2f} (range {min(wall):.2f}-{max(wall):.2f})")
    print(f"CPU ratio readreplay/KneadData: median {statistics.median(cpu):.2f} (range {min(cpu):.2f}-{max(cpu):.2f})")
    be = sorted((break_even(r)[0], r["run"], r["project"]) for r in rows)
    print(f"break-even analyses per month: min {be[0][0]:.0f} ({be[0][1]}, {be[0][2]}), median {statistics.median(b[0] for b in be):.0f}, max {be[-1][0]:.0f}")
    raw = sum(r["raw_gzip_bytes"] for r in rows); cl = sum(r["cleaned_gzip_bytes"] for r in rows)
    mk = sum(r["mask_bytes"] for r in rows)
    print(f"gzip raw {raw / 1e9:.1f} GB, gzip cleaned {cl / 1e9:.1f} GB ({100 * cl / raw:.0f} % of raw), masks {mk / 1e6:.1f} MB")
    mrows = load_mpa()
    if mrows:
        mrows.sort(key=lambda r: r["kept_pairs"] / r["raw_pairs"])   # least favourable first
        for r in mrows:
            print(f"MetaPhlAn {r['run']} ({r['reps']} reps): " + "; ".join(
                f"{m} {r[m + '_wall']:.0f} s wall, {r[m + '_cpu']:.0f} s CPU" for m in r["modes"]))
    for name, th in THEMES.items():
        fig_overview(th, os.path.join(HERE, f"overview_{name}.svg"))
        if mrows:
            fig_headline(rows, mrows, th, os.path.join(HERE, f"headline_{name}.svg"))
        fig_break_even(rows, th, os.path.join(HERE, f"break_even_{name}.svg"))
        if mrows:
            fig_metaphlan(mrows, th, os.path.join(HERE, f"metaphlan_overhead_{name}.svg"))
        fig_runtime(rows, th, os.path.join(HERE, f"runtime_paired_{name}.svg"))
        fig_evaluation(rows, th, os.path.join(HERE, f"evaluation_{name}.svg"))
        fig_replay(rows, th, os.path.join(HERE, f"replay_cost_{name}.svg"))
    print("written:", ", ".join(sorted(f for f in os.listdir(HERE) if f.endswith(".svg"))))


if __name__ == "__main__":
    main()
