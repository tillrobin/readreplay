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
DH_TSV = os.path.join(HERE, "..", "benchmarks", "dehosted_overhead.tsv")
LOGO_FONT = os.path.join(HERE, "fonts", "SpaceGrotesk-Bold.ttf")   # SIL Open Font License, see fonts/
LOGO_DIR = os.path.join(HERE, "..", "logo")
LOGO_BITS = (1, 1, 0, 1, 1, 1, 0, 1, 1, 1, 1, 0)                   # the mask: one bit per read pair
DH_CHECKS = os.path.join(HERE, "..", "benchmarks", "dehosted_checks.tsv")
DH_GZ = os.path.join(HERE, "..", "benchmarks", "dehosted_gz_sizes.tsv")

# Prices for the cost comparison (AWS us-east-1, on-demand, checked December 2026):
#   S3 Standard storage USD 0.023 per GB-month; EC2 c7i.4xlarge (16 vCPU) USD 0.714 per hour.
S3_GB_MONTH = 0.023
VCPU_HOUR = 0.714 / 16

THEMES = {
    "light": dict(page="#ffffff", text="#191919", text2="#666666", grid="#e5e5e5", axis="#bdbdbd",
                  rr="#257de0", alt="#f47230", bar="#257de0",
                  tint_raw="#eceff3", tint_rr="#dcebfb", tint_sw="#fde6d9", tint_bit="#bcd8f6"),
    "dark": dict(page="#0d1117", text="#efefef", text2="#9c9c9c", grid="#30363d", axis="#545d68",
                 rr="#338ced", alt="#e76624", bar="#338ced",
                 tint_raw="#1f262e", tint_rr="#14304f", tint_sw="#3b2417", tint_bit="#2b4a6b"),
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
           "gzip_read_cpu_s_per_10M_pairs", "apply_cpu_s_per_10M_pairs", "apply_isal_cpu_s_per_10M_pairs"]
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
    for y, r in zip(ys, rows):
        g, z, i = (r[k + "_cpu_s_per_10M_pairs"] for k in ("gzip_read", "apply", "apply_isal"))
        ax.plot([min(g, z, i), max(g, z, i)], [y, y], color=th["axis"], linewidth=2, solid_capstyle="round", zorder=1)
        ax.scatter([g], [y], s=34, marker="s", color=th["alt"], zorder=3, linewidths=0)
        ax.scatter([z], [y], s=34, marker="o", facecolor=th["page"], edgecolor=th["rr"], zorder=4, linewidths=1.5)
        ax.scatter([i], [y], s=40, marker="o", color=th["rr"], zorder=4, linewidths=0)
    style_axis(ax, th, ymax)
    ax.set_xlim(0, 40)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g} s"))
    ax.set_title("CPU time per 10 million raw pairs", loc="left", fontsize=9.5, color=th["text"],
                 fontweight="bold", pad=6)
    run_labels(ax, rows, ys, headers, th)
    h = [Line2D([], [], marker="s", linestyle="", color=th["alt"], markersize=6, label="read stored gzipped cleaned reads")]
    h += apply_handles(th)
    leg = fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.02, 0.985), ncol=3, frameon=False,
                     fontsize=9, handletextpad=0.3, columnspacing=1.6)
    for t in leg.get_texts():
        t.set_color(th["text"])
    fig.savefig(out, transparent=True, metadata={"Date": None})
    plt.close(fig)


def apply_handles(th):
    """Legend entries of the two builds of readreplay apply."""
    return [Line2D([], [], marker="o", linestyle="", color=th["rr"], markersize=6.5, label="readreplay apply, ISA-L"),
            Line2D([], [], marker="o", linestyle="", markerfacecolor=th["page"], markeredgecolor=th["rr"],
                   markeredgewidth=1.5, markersize=6, label="readreplay apply, zlib")]


def break_even(r, apply="apply"):
    """Analyses per month above which keeping the gzipped cleaned reads in S3 Standard is cheaper
    than replaying them: monthly storage cost / extra CPU cost of one replay. Infinite (storing never
    pays off) if the replay needs no more CPU time than reading the stored files.
    apply: "apply" (zlib) or "apply_isal"."""
    extra_cpu_s = (r[apply + "_cpu_s_per_10M_pairs"] - r["gzip_read_cpu_s_per_10M_pairs"]) * r["raw_pairs"] / 1e7
    if extra_cpu_s <= 0:
        return math.inf
    return r["cleaned_gzip_bytes"] / 1e9 * S3_GB_MONTH / (extra_cpu_s / 3600 * VCPU_HOUR)


def fig_break_even(rows, th, out):
    ys, headers, ymax = layout(rows)
    fig, ax = plt.subplots(figsize=(7.6, 7.0))
    fig.subplots_adjust(left=0.22, right=0.95, top=0.89, bottom=0.07)
    fig.patch.set_alpha(0)
    never, edge = 300000, 100000            # runs without a break-even point stand in a column of their own
    zl = [min(break_even(r), never) for r in rows]
    il = [min(break_even(r, "apply_isal"), never) for r in rows]
    if max(x for x in zl + il if x < never) >= edge:
        sys.exit("break-even figure: a value runs into the 'never' column; widen the axis")
    # dots on a log axis (a bar length has no meaning on a log scale)
    ax.axvspan(edge, 900000, color=th["tint_rr"], linewidth=0, zorder=0)
    ax.hlines(ys, zl, il, color=th["axis"], linewidth=2, zorder=1)
    ax.scatter(il, ys, s=40, marker="o", color=th["rr"], linewidths=0, zorder=3)
    ax.scatter(zl, ys, s=[64 if z == i else 34 for z, i in zip(zl, il)], marker="o",
               facecolor=["none" if z == i else th["page"] for z, i in zip(zl, il)], edgecolor=th["rr"], linewidths=1.5, zorder=4)
    style_axis(ax, th, ymax, log=True)
    ax.set_xlim(5, 900000)
    ax.xaxis.set_major_locator(FixedLocator([10, 100, 1000, 10000, never]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: "never" if x == never else f"{x:,.0f}".replace(",", "\u2009")))
    ax.set_title("Analyses per month before storing cleaned reads pays off", loc="left", fontsize=9.5,
                 color=th["text"], fontweight="bold", pad=6)
    for v, dy in ((zl, 0), (il, 0)):
        lo = min(range(len(v)), key=lambda i: v[i])
        ax.text(v[lo], ys[lo] + dy, f"{v[lo]:.0f}   " if v is zl else f"   {v[lo]:.0f}", ha="right" if v is zl else "left",
                va="center", fontsize=8, color=th["text"], zorder=5)
    leg = fig.legend(handles=apply_handles(th), loc="upper left", bbox_to_anchor=(0.21, 0.985), ncol=2, frameon=False,
                     fontsize=9, handletextpad=0.3, columnspacing=1.6)
    for t in leg.get_texts():
        t.set_color(th["text"])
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


def fig_summary(rows, mrows, th, out, analyses=10):
    """Three plain bar charts for the benchmark section of the README: first-run time of the 24
    public runs (KneadData vs readreplay-clean), MetaPhlAn run time of the four measured runs
    (stored cleaned reads vs readreplay apply), and the monthly cost of the 24 runs when the
    cleaned reads are stored or replayed (storage plus CPU time, `analyses` per sample and month)."""
    kd = sum(r["kneaddata_wall_s"] for r in rows) / 3600
    rr = sum(r["readreplay_wall_s"] for r in rows) / 3600
    st = sum(r["stored_wall"] for r in mrows) / 60
    rp = sum(r["replay_wall"] for r in mrows) / 60
    n10 = lambda r: r["raw_pairs"] / 1e7                                              # noqa: E731
    cpu_read = sum(r["gzip_read_cpu_s_per_10M_pairs"] * n10(r) for r in rows)
    cpu_apply = sum(r["apply_isal_cpu_s_per_10M_pairs"] * n10(r) for r in rows)
    keep = sum(r["cleaned_gzip_bytes"] for r in rows) / 1e9 * S3_GB_MONTH + analyses * cpu_read / 3600 * VCPU_HOUR
    replay = sum(r["mask_bytes"] for r in rows) / 1e9 * S3_GB_MONTH + analyses * cpu_apply / 3600 * VCPU_HOUR
    fig, axes = plt.subplots(1, 3, figsize=(12.4, 3.9), gridspec_kw=dict(wspace=0.38))
    fig.subplots_adjust(left=0.04, right=0.985, top=0.80, bottom=0.17)
    fig.patch.set_alpha(0)
    panels = (
        ((kd, rr), ("KneadData", "readreplay-\nclean"), lambda v: f"{v:.1f} h", "First run",
         f"{len(rows)} public runs in total, 16 threads", f"{kd / rr:.1f}x faster"),
        ((st, rp), ("Stored cleaned\nreads (gzip)", "readreplay\napply"), lambda v: f"{v:.1f} min", "Analysis (MetaPhlAn)",
         f"{len(mrows)} runs in total", f"same run time ({100 * (rp - st) / st:+.0f} %)".replace("-", "\u2212")),
        ((keep, replay), ("Keep cleaned\nreads", "Keep masks,\nreplay"), lambda v: f"USD {v:.2f}", "Cost per month",
         f"{len(rows)} runs, {analyses} analyses each, storage + CPU", f"{keep / replay:.0f}x cheaper"),
    )
    for ax, (vals, labels, fmt, title, sub, msg) in zip(axes, panels):
        ax.bar([0, 1], vals, width=0.55, color=[th["alt"], th["rr"]], linewidth=0)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(labels, fontsize=11, color=th["text"])
        ax.set_xlim(-0.6, 1.6)
        ax.set_ylim(0, max(vals) * 1.42)
        ax.yaxis.set_visible(False)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        ax.spines["bottom"].set_color(th["axis"])
        ax.tick_params(axis="x", length=0, pad=6)
        ax.set_facecolor("none")
        for x, v in zip((0, 1), vals):
            ax.text(x, v + max(vals) * 0.03, fmt(v), ha="center", va="bottom", fontsize=12, color=th["text"],
                    fontweight="bold")
        ax.set_title(title, loc="left", fontsize=13, color=th["text"], fontweight="bold", pad=22)
        ax.text(0, 1.02, sub, transform=ax.transAxes, ha="left", va="bottom", fontsize=9.5, color=th["text2"])
        top = max(vals)
        if abs(vals[0] - vals[1]) < 0.1 * top:                    # about equal: a level arrow above both bars
            ax.annotate("", xy=(1, top * 1.20), xytext=(0, top * 1.20),
                        arrowprops=dict(arrowstyle="-|>", color=th["text"], lw=1.6))
            ax.text(0.5, top * 1.25, msg, ha="center", va="bottom", fontsize=12, color=th["text"], fontweight="bold")
        elif vals[1] > 0.3 * top:                                 # a moderate drop: the factor above the second bar
            ax.text(1, vals[1] + top * 0.17, msg, ha="center", va="bottom", fontsize=13, color=th["text"],
                    fontweight="bold")
        else:                                                     # a large drop: arrow from the first bar down to the second
            ax.annotate("", xy=(1, vals[1] + top * 0.16), xytext=(0.30, top * 0.72),
                        arrowprops=dict(arrowstyle="-|>", color=th["text"], lw=1.6, connectionstyle="arc3,rad=-0.25"))
            ax.text(0.82, top * 0.74, msg.replace(" ", "\n"), ha="left", va="center", fontsize=13, color=th["text"],
                    fontweight="bold")
    fig.savefig(out, transparent=True, metadata={"Date": None})
    plt.close(fig)


def draw_logo(ax, x, y, height, th, draw=True):
    """The readreplay logo: wordmark 'read' + 'replay' (blue) in Space Grotesk Bold, drawn as outlines,
    over a row of mask bits. (x, y) = lower left corner of the bits row; height = cap height of the
    wordmark in data units. Returns the logo's width."""
    from matplotlib.font_manager import FontProperties
    from matplotlib.patches import FancyBboxPatch, PathPatch
    from matplotlib.textpath import TextPath, TextToPath
    from matplotlib.transforms import Affine2D
    if not os.path.exists(LOGO_FONT):
        sys.exit(f"logo font missing: {LOGO_FONT}")
    fp = FontProperties(fname=LOGO_FONT)
    cap = TextPath((0, 0), "d", size=1, prop=fp).get_extents().height   # ascender height of 'd' at size 1
    k = height / cap
    # where 'replay' starts: the 'r' after 'read' sits where it would in the whole word
    adv_read = TextPath((0, 0), "readr", size=1, prop=fp).get_extents().x1 - TextPath((0, 0), "r", size=1, prop=fp).get_extents().x1
    track = 0.0
    bits_h = height * 0.30
    gap = height * 0.24
    base = y + bits_h + gap + height * 0.20                                 # leave room for descenders (p, y)
    width = 0.0
    for word, colour, dx in (("read", th["text"], 0.0), ("replay", th["rr"], adv_read + track)):
        tp = TextPath((0, 0), word, size=1, prop=fp)
        tr = Affine2D().scale(k).translate(x + dx * k, base)
        if draw:
            ax.add_patch(PathPatch(tr.transform_path(tp), facecolor=colour, edgecolor="none"))
        width = max(width, (dx + tp.get_extents().x1) * k)
    if not draw:
        return width
    n = len(LOGO_BITS)
    cell_gap = bits_h * 0.32
    cell = (width * 0.86 - (n - 1) * cell_gap) / n
    for i, b in enumerate(LOGO_BITS):
        cx = x + i * (cell + cell_gap)
        ax.add_patch(FancyBboxPatch((cx, y), cell, bits_h, boxstyle=f"round,pad=0,rounding_size={cell * 0.2}",
                                    facecolor=th["rr"] if b else "none", edgecolor=th["rr"] if b else th["tint_bit"],
                                    linewidth=1.2))
    return width


def draw_title(ax, text, cx, base, height, colour):
    """Text in the logo's typeface (Space Grotesk Bold, as outlines), centred on cx, baseline at base;
    height = height of a 'd' in data units, as for the logo."""
    from matplotlib.font_manager import FontProperties
    from matplotlib.patches import PathPatch
    from matplotlib.textpath import TextPath
    from matplotlib.transforms import Affine2D
    fp = FontProperties(fname=LOGO_FONT)
    k = height / TextPath((0, 0), "d", size=1, prop=fp).get_extents().height
    tp = TextPath((0, 0), text, size=1, prop=fp)
    e = tp.get_extents()
    tr = Affine2D().scale(k).translate(cx - (e.x0 + e.width / 2) * k, base)
    ax.add_patch(PathPatch(tr.transform_path(tp), facecolor=colour, edgecolor="none"))


def fig_logo(th, out_logo, out_icon):
    """Logo files for the README and elsewhere (outlines, no font needed to view)."""
    lw = draw_logo(None, 0, 0, 6.6, th, draw=False)
    W = lw + 2.0                                     # 10 data units per inch, 1 unit margin each side
    fig = plt.figure(figsize=(W / 10, 1.35))
    fig.patch.set_alpha(0)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, 13.5)
    ax.set_aspect("equal")
    ax.axis("off")
    draw_logo(ax, 1.0, 1.4, 6.6, th)
    fig.savefig(out_logo, transparent=True, metadata={"Date": None})
    plt.close(fig)
    from matplotlib.patches import FancyBboxPatch
    fig = plt.figure(figsize=(1, 1))
    fig.patch.set_alpha(0)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 32)
    ax.set_ylim(0, 32)
    ax.axis("off")
    ax.add_patch(FancyBboxPatch((0, 0), 32, 32, boxstyle="round,pad=0,rounding_size=7", facecolor="#191919",
                                edgecolor="none"))
    for i, b in enumerate((1, 1, 0, 1, 0, 1, 1, 1, 1)):
        ax.add_patch(FancyBboxPatch((5 + (i % 3) * 8, 21 - (i // 3) * 8), 6, 6, boxstyle="round,pad=0,rounding_size=1.5",
                                    facecolor="#338ced" if b else "#3a4350", edgecolor="none"))
    fig.savefig(out_icon, transparent=True, metadata={"Date": None})
    plt.close(fig)


def fig_flow(th, out):
    """The simplest view: original reads -> readreplay -> any bioinformatics software,
    drawn as three large arrows on light colour."""
    from matplotlib.patches import Polygon
    fig = plt.figure(figsize=(9.6, 2.0))
    fig.patch.set_alpha(0)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 96)
    ax.set_ylim(0, 20)
    ax.axis("off")
    left, right = 0.8, 95.2                 # keep the outlines inside the canvas
    tip, gap, y0, y1 = 4.0, 1.0, 2.5, 17.5
    w = (right - left - 2 * gap - tip) / 3
    # all three arrows alike: page colour inside, a coloured outline; titles in the logo's typeface
    steps = [("Original\nreads", "raw .fastq.gz,\nkept as they are", th["page"], th["text2"]),
             (None, "rebuilds the cleaned reads\nfrom a tiny mask, checked", th["page"], th["rr"]),
             ("Bioinformatics\nsoftware", "MetaPhlAn, HUMAnN,\nassembly …", th["page"], th["alt"])]
    ym = (y0 + y1) / 2
    for i, (title, sub, fill, edge) in enumerate(steps):
        x = left + i * (w + gap)
        notch = 0 if i == 0 else tip     # each arrow but the first takes the tip of the one before
        pts = [(x, y0), (x + w, y0), (x + w + tip, ym), (x + w, y1), (x, y1), (x + notch, ym)]
        ax.add_patch(Polygon(pts, closed=True, facecolor=fill, edgecolor=edge, linewidth=2.2, joinstyle="round"))
        cx = x + (notch + w + tip * 0.55) / 2
        if title is None:                # the logo, at its own proportions
            lw = draw_logo(ax, 0, 0, 2.6, th, draw=False)
            draw_logo(ax, cx - lw / 2, ym + 0.5, 2.6, th)
        else:                            # two lines, as tall as the wordmark and its row of bits together
            for j, line in enumerate(title.split("\n")):
                draw_title(ax, line, cx, ym + 3.1 - j * 2.75, 1.9, th["text"])
        ax.text(cx, ym - 3.4, sub, ha="center", va="center", fontsize=10, color=th["text2"], linespacing=1.25)
    fig.savefig(out, transparent=True, metadata={"Date": None})
    plt.close(fig)


def fig_overview(th, out):
    """Overview of the workflow, drawn large enough to read on GitHub: one first run per sample,
    then either read set replayed from the same mask."""
    from matplotlib.patches import FancyBboxPatch
    fig = plt.figure(figsize=(9.6, 6.1))
    fig.patch.set_alpha(0)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 98)
    ax.set_ylim(0, 61)
    ax.axis("off")

    def box(x, y, w, h, title, sub, colour, fs=12.5):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.6",
                                    facecolor=th["page"], edgecolor=colour, linewidth=2))
        ax.text(x + w / 2, y + h * 0.66, title, ha="center", va="center", fontsize=fs, color=th["text"],
                fontweight="bold")
        ax.text(x + w / 2, y + h * 0.28, sub, ha="center", va="center", fontsize=9.5, color=th["text2"])

    def arrow(x0, y0, x1, y1, label=None):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                    arrowprops=dict(arrowstyle="-|>", color=th["text2"], lw=1.8, shrinkA=0, shrinkB=0))
        if label:
            ax.text((x0 + x1) / 2, (y0 + y1) / 2 + 1.6, label, ha="center", va="bottom", fontsize=8.5,
                    color=th["text2"], family="DejaVu Sans Mono")

    w, h = 23, 10
    xs = (9, 39, 72)
    yt = 35
    ax.text(1, yt + h / 2, "Once per\nsample", ha="left", va="center", fontsize=10.5, color=th["text2"])
    # alternative first step: a mask from reads that were cleaned before (KneadData, Hostile, Deacon)
    yr = 48.5
    ax.text(1, yr + h / 2, "or from\nexisting\noutput", ha="left", va="center", fontsize=10.5, color=th["text2"])
    box(xs[0], yr, w, h, "Cleaned reads", "KneadData, Hostile, Deacon", th["axis"])
    box(xs[1], yr, w, h, "readreplay derive", "compares with the raw reads", th["rr"])
    arrow(xs[0] + w, yr + h / 2, xs[1], yr + h / 2)
    ax.annotate("", xy=(xs[2] + 4, yt + h), xytext=(xs[1] + w, yr + h * 0.35),
                arrowprops=dict(arrowstyle="-|>", color=th["text2"], lw=1.8, shrinkA=0, shrinkB=0))
    ax.text(xs[2] + 2.5, yr + h * 0.62, "cleaned set only; after verify,\nthe cleaned files are\nno longer needed",
            ha="left", va="center", fontsize=9, color=th["text2"], style="italic")
    box(xs[0], yt, w, h, "Raw reads", "Illumina, Nanopore, HiFi", th["axis"])
    box(xs[1], yt, w, h, "readreplay-clean", "trim or filter, remove host", th["rr"])
    box(xs[2], yt, w + 2, h, "Mask (.rrm)", "~0.4 byte per Illumina pair", th["rr"])
    arrow(xs[0] + w, yt + h / 2, xs[1], yt + h / 2)
    arrow(xs[1] + w, yt + h / 2, xs[2], yt + h / 2)
    # every analysis: one replay, two read sets
    yb, yc, yd = 11, 18.5, 1.5          # replay box; clean output; dehosted output
    ax.text(1, yb + h / 2, "Every\nanalysis", ha="left", va="center", fontsize=10.5, color=th["text2"])
    box(xs[0], yb, w, h, "Raw reads + mask", "same files as above", th["axis"])
    box(xs[1], yb, w, h, "readreplay apply", "checksum-checked replay", th["rr"])
    arrow(xs[0] + w, yb + h / 2, xs[1], yb + h / 2)
    box(xs[2], yc, w + 2, h, "Cleaned reads", "trimmed, host removed\n→ MetaPhlAn, HUMAnN", th["rr"], fs=11.5)
    box(xs[2], yd, w + 2, h, "Host-free reads", "untrimmed, host removed\n→ own trimming, ENA upload", th["alt"],
        fs=11.5)
    arrow(xs[1] + w, yb + h * 0.62, xs[2], yc + h / 2)
    arrow(xs[1] + w, yb + h * 0.38, xs[2], yd + h / 2)
    ax.text(xs[2] + w + 1.2, yc + h + 0.6, "default", ha="right", va="bottom", fontsize=9, color=th["text2"])
    ax.text(xs[2] + 0.8, yd + h + 0.6, "apply --reads dehosted", ha="left", va="bottom", fontsize=9,
            color=th["text2"], family="DejaVu Sans Mono")
    # mask feeds the replay row
    ax.annotate("", xy=(xs[0] + w * 0.80, yb + h + 0.4), xytext=(xs[2] + w / 2, yt - 0.4),
                arrowprops=dict(arrowstyle="-|>", color=th["text2"], lw=1.4, linestyle=(0, (4, 3)),
                                connectionstyle="arc3,rad=-0.10", shrinkA=2, shrinkB=2))
    ax.text(36, 28.6, "only raw reads and mask are stored", ha="center", va="center", fontsize=10,
            color=th["text2"], style="italic")
    fig.savefig(out, transparent=True, metadata={"Date": None})
    plt.close(fig)


def load_dehosted():
    """Per-run means of the dehosted benchmark (first run with and without the dehosted record),
    joined with the checks and, if present, the gzip sizes of the replayed host-free reads."""
    if not os.path.exists(DH_TSV):
        return []
    with open(DH_TSV, newline="") as f:
        t = list(csv.DictReader(f, delimiter="\t"))
    with open(DH_CHECKS, newline="") as f:
        checks = {r["run"]: r for r in csv.DictReader(f, delimiter="\t")}
    gz = {}
    if os.path.exists(DH_GZ):
        with open(DH_GZ, newline="") as f:
            gz = {r["run"]: r for r in csv.DictReader(f, delimiter="\t")}
    out = []
    for run in dict.fromkeys(r["run"] for r in t):
        c = checks.get(run)
        if c is None or c["clean_checksum_equal_kneaddata_mask"] != "yes" or c["verify_rc"] != "0":
            sys.exit(f"{run}: dehosted benchmark checks not passed")
        d = dict(run=run, host_index=c["host_index"], raw_pairs=int(c["pairs_raw"]),
                 removed=int(c["pairs_removed_by_trimming"]), dehosted_pairs=int(c["pairs_dehosted"]),
                 mask_dh=int(c["mask_dehosted_bytes"]), mask_nodh=int(c["mask_no_dehosted_bytes"]))
        for mode in ("dehosted", "no_dehosted"):
            v = [r for r in t if r["run"] == run and r["mode"] == mode]
            if len(v) < 2:
                sys.exit(f"{run}: fewer than 2 repeats for {mode}")
            d[mode + "_wall"] = statistics.mean(float(r["wall_s"]) for r in v)
            d[mode + "_cpu"] = statistics.mean(float(r["cpu_s"]) for r in v)
            d[mode + "_wall_range"] = (min(float(r["wall_s"]) for r in v), max(float(r["wall_s"]) for r in v))
        if run in gz:
            g = gz[run]
            if int(g["pairs"]) != d["dehosted_pairs"]:
                sys.exit(f"{run}: gzip size table does not match the dehosted pair count")
            d["dehosted_gz"] = int(g["gz_bytes"])
        out.append(d)
    return out


def run_label(d):
    org = "mouse" if d["host_index"] == "mouse" else "human"
    return f"{d['run']}\n{org}, {100 * d['removed'] / d['raw_pairs']:.0f} % removed\nby trimming"


def fig_dehosted_time(drows, th, out):
    """First-run time with and without the dehosted record, per run (mean of the repeats)."""
    fig, ax = plt.subplots(figsize=(9.6, 3.9))
    fig.subplots_adjust(left=0.07, right=0.97, top=0.80, bottom=0.25)
    fig.patch.set_alpha(0)
    ax.set_facecolor("none")
    n = len(drows)
    xs = list(range(n))
    bw = 0.34
    top = max(d["dehosted_wall"] for d in drows)
    for i, d in enumerate(drows):
        a, b = d["no_dehosted_wall"], d["dehosted_wall"]
        ax.bar(i - bw / 2 - 0.01, a, width=bw, color=th["axis"], linewidth=0)
        ax.bar(i + bw / 2 + 0.01, b, width=bw, color=th["rr"], linewidth=0)
        for x, v in ((i - bw / 2 - 0.01, a), (i + bw / 2 + 0.01, b)):
            ax.text(x, v + top * 0.02, f"{v:.0f} s", ha="center", va="bottom", fontsize=10, color=th["text"])
        ax.text(i, top * 1.17, f"+{100 * (b - a) / a:.0f} %", ha="center", va="bottom", fontsize=13,
                color=th["text"], fontweight="bold")
    ax.set_xticks(xs)
    ax.set_xticklabels([run_label(d) for d in drows], fontsize=9.5, color=th["text"])
    ax.set_xlim(-0.6, n - 0.4)
    ax.set_ylim(0, top * 1.38)
    ax.yaxis.set_visible(False)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(th["axis"])
    ax.tick_params(axis="x", length=0, pad=6)
    ax.set_title("First run: extra time for the host-free read set", loc="left", fontsize=13, color=th["text"],
                 fontweight="bold", pad=24)
    ax.text(0, 1.03, "readreplay-clean, 16 threads, exclusive node, mean of 2 runs each", transform=ax.transAxes,
            ha="left", va="bottom", fontsize=9.5, color=th["text2"])
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=th["axis"], label="--no-dehosted"), Patch(color=th["rr"], label="default")],
               loc="upper right", bbox_to_anchor=(0.97, 0.985), ncol=2, frameon=False, fontsize=10,
               labelcolor=th["text"], handlelength=1.2)
    fig.savefig(out, transparent=True, metadata={"Date": None})
    plt.close(fig)


def fig_dehosted_storage(drows, th, out):
    """Plain bar chart: host-free untrimmed reads kept as gzip files vs what the mask adds for them."""
    rows = [d for d in drows if "dehosted_gz" in d]
    if len(rows) != len(drows):
        return False
    gz = sum(d["dehosted_gz"] for d in rows) / 1e9
    add = sum(d["mask_dh"] - d["mask_nodh"] for d in rows) / 1e9
    fig, ax = plt.subplots(figsize=(4.8, 3.9))
    fig.subplots_adjust(left=0.08, right=0.97, top=0.80, bottom=0.17)
    fig.patch.set_alpha(0)
    ax.set_facecolor("none")
    vals = (gz, add)
    ax.bar([0, 1], vals, width=0.55, color=[th["alt"], th["rr"]], linewidth=0)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Host-free reads\n(gzip)", "Added to\nthe mask"], fontsize=11, color=th["text"])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(0, gz * 1.42)
    ax.yaxis.set_visible(False)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(th["axis"])
    ax.tick_params(axis="x", length=0, pad=6)
    ax.text(0, gz + gz * 0.03, f"{gz:.1f} GB", ha="center", va="bottom", fontsize=12, color=th["text"],
            fontweight="bold")
    ax.text(1, gz * 0.03, f"{add * 1e3:.2f} MB", ha="center", va="bottom", fontsize=12, color=th["text"],
            fontweight="bold")
    ax.annotate("", xy=(1, gz * 0.17), xytext=(0.30, gz * 0.70),
                arrowprops=dict(arrowstyle="-|>", color=th["text"], lw=1.6, connectionstyle="arc3,rad=-0.25"))
    f = gz / add
    fr = round(f, -3) if f >= 10000 else round(f, -1)
    ax.text(0.72, gz * 0.70, f"≈{fr:,.0f}x\nsmaller".replace(",", "\u2009"), ha="left", va="center", fontsize=13,
            color=th["text"], fontweight="bold")
    ax.set_title("Host-free, untrimmed reads", loc="left", fontsize=13, color=th["text"], fontweight="bold", pad=22)
    ax.text(0, 1.02, f"{len(rows)} public runs, human and mouse", transform=ax.transAxes, ha="left", va="bottom",
            fontsize=9.5, color=th["text2"])
    fig.savefig(out, transparent=True, metadata={"Date": None})
    plt.close(fig)
    return True


def main():
    rows = load()
    wall = [r["kneaddata_wall_s"] / r["readreplay_wall_s"] for r in rows]
    cpu = [r["readreplay_cpu_s"] / r["kneaddata_cpu_s"] for r in rows]
    print(f"wall-clock speed-up: median {statistics.median(wall):.2f} (range {min(wall):.2f}-{max(wall):.2f})")
    print(f"CPU ratio readreplay/KneadData: median {statistics.median(cpu):.2f} (range {min(cpu):.2f}-{max(cpu):.2f})")
    for lab, key in (("zlib", "apply"), ("ISA-L", "apply_isal")):
        be = sorted((break_even(r, key), r["run"]) for r in rows)
        print(f"break-even analyses per month, {lab}: min {be[0][0]:.0f} ({be[0][1]}), median {statistics.median(b[0] for b in be):.0f}, "
              f"storing never pays off in {sum(b[0] == math.inf for b in be)} of {len(be)} runs")
    raw = sum(r["raw_gzip_bytes"] for r in rows); cl = sum(r["cleaned_gzip_bytes"] for r in rows)
    mk = sum(r["mask_bytes"] for r in rows)
    print(f"gzip raw {raw / 1e9:.1f} GB, gzip cleaned {cl / 1e9:.1f} GB ({100 * cl / raw:.0f} % of raw), masks {mk / 1e6:.1f} MB")
    mrows = load_mpa()
    if mrows:
        mrows.sort(key=lambda r: r["kept_pairs"] / r["raw_pairs"])   # least favourable first
        for r in mrows:
            print(f"MetaPhlAn {r['run']} ({r['reps']} reps): " + "; ".join(
                f"{m} {r[m + '_wall']:.0f} s wall, {r[m + '_cpu']:.0f} s CPU" for m in r["modes"]))
    drows = load_dehosted()
    for d in drows:
        a, b = d["no_dehosted_wall"], d["dehosted_wall"]
        ca, cb = d["no_dehosted_cpu"], d["dehosted_cpu"]
        msg = (f"dehosted {d['run']}: {100 * d['removed'] / d['raw_pairs']:.1f} % removed by trimming; wall {a:.1f} -> {b:.1f} s "
               f"(+{100 * (b - a) / a:.1f} %), CPU +{100 * (cb - ca) / ca:.1f} %; mask +{100 * (d['mask_dh'] - d['mask_nodh']) / d['mask_nodh']:.2f} %")
        if "dehosted_gz" in d:
            msg += f"; host-free gzip {d['dehosted_gz'] / 1e9:.2f} GB vs +{(d['mask_dh'] - d['mask_nodh']) / 1e3:.1f} kB"
        print(msg)
    for name, th in THEMES.items():
        fig_flow(th, os.path.join(HERE, f"flow_{name}.svg"))
        fig_logo(th, os.path.join(LOGO_DIR, f"readreplay_logo_{name}.svg"), os.path.join(LOGO_DIR, "readreplay_icon.svg"))
        fig_overview(th, os.path.join(HERE, f"overview_{name}.svg"))
        if drows:
            fig_dehosted_time(drows, th, os.path.join(HERE, f"dehosted_time_{name}.svg"))
            fig_dehosted_storage(drows, th, os.path.join(HERE, f"dehosted_storage_{name}.svg"))
        if mrows:
            fig_headline(rows, mrows, th, os.path.join(HERE, f"headline_{name}.svg"))
            fig_summary(rows, mrows, th, os.path.join(HERE, f"benchmark_summary_{name}.svg"))
        fig_break_even(rows, th, os.path.join(HERE, f"break_even_{name}.svg"))
        if mrows:
            fig_metaphlan(mrows, th, os.path.join(HERE, f"metaphlan_overhead_{name}.svg"))
        fig_runtime(rows, th, os.path.join(HERE, f"runtime_paired_{name}.svg"))
        fig_evaluation(rows, th, os.path.join(HERE, f"evaluation_{name}.svg"))
        fig_replay(rows, th, os.path.join(HERE, f"replay_cost_{name}.svg"))
    print("written:", ", ".join(sorted(f for f in os.listdir(HERE) if f.endswith(".svg"))))


if __name__ == "__main__":
    main()
