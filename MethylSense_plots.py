#!/usr/bin/env python3
"""Publication figures for MethylSense.

Drawn with matplotlib from the tables the R scripts already write.
--plot-style and --palette match MethylSense_theme.R, so the Python figures
and the ggplot figures use the same frame and the same group colours.
Hypermethylation is red. Hypomethylation is blue. A methylation percentage
runs from blue at 0% through white at 50% to red at 100%.
matplotlib, numpy, pandas and scipy are the only requirements.
"""

from __future__ import annotations

import argparse
import os
import re
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_methylsense")

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.font_manager import FontProperties, fontManager
from matplotlib.patches import Ellipse, Polygon, Rectangle
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.interpolate import PchipInterpolator
from scipy.stats import gaussian_kde, kruskal, mannwhitneyu, t as student_t

C_BG = "#FAFAF8"
C_PANEL = "#FFFFFF"
C_INK = "#161618"
C_MUTED = "#5A5D64"
C_RULE = "#222428"
C_HYPER = "#C84B31"
C_HYPO = "#2E6F9E"
C_NEUTRAL = "#B7B7B2"
C_HYPER_LIGHT = "#F9E5DF"
C_HYPO_LIGHT = "#DFECF6"
C_BAND = "#EFE6F5"
C_TITLE = "#161618"

GROUP_COLS = {
    "control": "#2A7B4C",
    "healthy": "#2A7B4C",
    "suspected": "#1B7F8E",
    "infected": "#6D288C",
    "case": "#6D288C",
    "aspergillosis": "#6D288C",
}
GROUP_FILLS = {
    "control": "#D7EFE0",
    "healthy": "#D7EFE0",
    "suspected": "#D3ECEF",
    "infected": "#E7D5F0",
    "case": "#E7D5F0",
    "aspergillosis": "#E7D5F0",
}
EXTENDED = ["#2A7B4C", "#1B7F8E", "#6D288C", "#B4532A", "#3D5A80", "#8C4A6F"]
EXTENDED_FILL = ["#D7EFE0", "#D3ECEF", "#E7D5F0", "#F6E3D4", "#D9E3F0", "#F0DCE6"]

# Same hexes as METHYLSENSE_PALETTES in MethylSense_theme.R.
PALETTES = {
    "journal": ["#4C78A8", "#9C6A9E", "#59A5A5", "#D4A72C", "#7A8A99", "#8E6C8A", "#6B8E85", "#B07AA1"],
    "okabe-ito": ["#0072B2", "#CC79A7", "#009E73", "#E69F00", "#56B4E9", "#D55E00", "#F0E442", "#000000"],
    "nord": ["#5E81AC", "#B48EAD", "#8FBCBB", "#D08770", "#81A1C1", "#A3BE8C", "#EBCB8B", "#88C0D0"],
    "viridis": ["#440154", "#46337E", "#365C8D", "#277F8E", "#1FA187", "#4AC16D", "#9FDA3A", "#FDE725"],
    "scarus_quoyi": ["#D53288", "#FA4D60", "#CA8E3D", "#66AE36", "#00AD6C", "#0093B4", "#246CD4", "#3F459B"],
    "balistoides_conspicillum": ["#CE9E01", "#FFE917", "#E4E400", "#A9BC17", "#87A75E", "#69A4A9", "#297CA8", "#06101B"],
    "acanthurus_leucosternon": ["#071140", "#161D86", "#063DBE", "#0066E6", "#4392FF", "#8CBEFF", "#D0E3D7", "#FBFB53"],
    "centropyge_loricula": ["#8F1D1E", "#BF002A", "#F75524", "#FFB710", "#DEB864", "#6A679E", "#002386", "#000000"],
    "rhinecanthus_aculeatus": ["#FFBF0F", "#FFD800", "#F1E25B", "#B5D9AA", "#6ABCE1", "#1E8FEB", "#005CBD", "#223052"],
    "pomacanthus_imperator": ["#04093A", "#2B1D78", "#002BC8", "#0044FF", "#A386E0", "#F3E664", "#F5FF00", "#B8980F"],
    "hypsypops_rubicundus": ["#0C59FE", "#00C2FF", "#73E4DE", "#E7D85B", "#FFB100", "#FE7F00", "#F44B1F", "#FC0F00"],
    "trimma_lantana": ["#4AB2B8", "#CFC062", "#F2B62B", "#F69A1C", "#F77022", "#F23324", "#CD0021", "#791214"],
    "ostorhinchus_angustatus": ["#FBFCEB", "#EFF993", "#F1E196", "#EBB7B1", "#C17F90", "#7D4B3F", "#422803", "#291E15"],
}
PALETTE_ALIASES = {
    "okabe": "okabe-ito",
    "okabeito": "okabe-ito",
    "viridis-discrete": "viridis",
    "journal-blue-plum-teal": "journal",
    "default": "methylsense",
    "scarus": "scarus_quoyi",
    "trigger": "balistoides_conspicillum",
    "surgeon": "acanthurus_leucosternon",
    "flame": "centropyge_loricula",
    "picasso": "rhinecanthus_aculeatus",
    "emperor": "pomacanthus_imperator",
    "garibaldi": "hypsypops_rubicundus",
    "trimma": "trimma_lantana",
    "cardinalfish": "ostorhinchus_angustatus",
}

STYLES = {
    "paper": {"page": "#FAFAF8", "panel": "#FFFFFF", "ink": "#161618", "muted": "#5A5D64", "rule": "#222428", "title": "#161618", "grid": "none", "spines": "box", "spine_lw": 0.85, "ticks": True, "legend": "bottom"},
    "nature": {"page": "#FFFFFF", "panel": "#FFFFFF", "ink": "#111111", "muted": "#333333", "rule": "#111111", "title": "#111111", "grid": "none", "spines": "lb", "spine_lw": 0.6, "ticks": True, "legend": "bottom"},
    "clean": {"page": "#FFFFFF", "panel": "#FFFFFF", "ink": "#263238", "muted": "#5B6573", "rule": "#263238", "title": "#263238", "grid": "y", "grid_color": "#D7DCE1", "spines": "none", "spine_lw": 0.4, "ticks": True, "legend": "bottom"},
    "prism": {"page": "#FFFFFF", "panel": "#FFFFFF", "ink": "#000000", "muted": "#444444", "rule": "#000000", "title": "#000000", "grid": "none", "spines": "lb", "spine_lw": 1.15, "ticks": True, "tick_length": 5.0, "legend": "bottom"},
    "bmj": {"page": "#FFFFFF", "panel": "#F3F5F7", "ink": "#222222", "muted": "#4D4D4D", "rule": "#222222", "title": "#006AB3", "grid": "y", "grid_color": "#FFFFFF", "spines": "none", "spine_lw": 0.4, "ticks": False, "legend": "bottom"},
    "minimal": {"page": "#FFFFFF", "panel": "#FFFFFF", "ink": "#222222", "muted": "#666666", "rule": "#777777", "title": "#222222", "grid": "none", "spines": "none", "spine_lw": 0.35, "ticks": False, "legend": "none"},
}
LOOK = dict(STYLES["nature"])
ASSIGNED = {}
ACTIVE_PALETTE = "methylsense"

def _fp(path, family, size):
    if path is not None and Path(path).exists():
        return FontProperties(fname=str(path), size=size)
    return FontProperties(family=family, size=size)


def fonts():
    dejavu = Path(mpl.__file__).resolve().parent / "mpl-data" / "fonts" / "ttf" / "DejaVuSans.ttf"
    bold = dejavu.with_name("DejaVuSans-Bold.ttf")
    italic = dejavu.with_name("DejaVuSans-Oblique.ttf")
    mpl.rcParams.update({
        "figure.facecolor": C_BG,
        "savefig.facecolor": C_BG,
        "axes.facecolor": C_PANEL,
        "font.family": "sans-serif",
        "axes.edgecolor": C_RULE,
        "axes.linewidth": 0.85,
        "text.color": C_INK,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "axes.grid": False,
    })
    return {
        "title": _fp(bold, "DejaVu Sans", 15.5),
        "panel": _fp(bold, "DejaVu Sans", 10.0),
        "sans": _fp(dejavu, "DejaVu Sans", 8.6),
        "sans_b": _fp(bold, "DejaVu Sans", 8.6),
        "italic": _fp(italic, "DejaVu Sans", 8.0),
        "mono": _fp(dejavu, "DejaVu Sans", 7.6),
        "mono_b": _fp(bold, "DejaVu Sans", 8.2),
        "tick": _fp(dejavu, "DejaVu Sans", 8.0),
        "tiny": _fp(dejavu, "DejaVu Sans", 7.2),
    }


def _norm_style(style):
    key = str(style or "nature").strip().lower().replace("_", "-")
    aliases = {
        "readme": "paper",
        "publication": "paper",
        "nature-style": "nature",
        "clean-journal": "clean",
        "graphpad": "prism",
        "graphpad-prism-like": "prism",
        "prism-like": "prism",
        "bmj-style": "bmj",
        "minimal-style": "minimal",
    }
    key = aliases.get(key, key)
    return key if key in STYLES else "nature"


def _norm_palette(name):
    raw = str(name or "methylsense").strip()
    key = raw.lower().replace("_", "-").replace(" ", "-")
    key_us = raw.lower().replace("-", "_").replace(" ", "_")
    if key in PALETTE_ALIASES:
        return PALETTE_ALIASES[key]
    if key_us in PALETTE_ALIASES:
        return PALETTE_ALIASES[key_us]
    if key in ("methylsense",) or key_us == "methylsense":
        return "methylsense"
    if key_us in PALETTES:
        return key_us
    if key in PALETTES:
        return key
    return "methylsense"


def _lighten(hex_color, amount=0.72):
    text = str(hex_color).lstrip("#")
    if len(text) >= 8:
        text = text[:6]
    red, green, blue = int(text[0:2], 16), int(text[2:4], 16), int(text[4:6], 16)

    def mix(channel):
        return int(round(channel * (1 - amount) + 255 * amount))

    return "#{:02X}{:02X}{:02X}".format(mix(red), mix(green), mix(blue))


def apply_look(style="nature", palette="methylsense", groups="", group_colors=""):
    """Use the same frame and group colours as the ggplot figures."""
    global C_BG, C_PANEL, C_INK, C_MUTED, C_RULE, C_TITLE, LOOK, ASSIGNED, ACTIVE_PALETTE
    LOOK = dict(STYLES[_norm_style(style)])
    C_BG = LOOK["page"]
    C_PANEL = LOOK["panel"]
    C_INK = LOOK["ink"]
    C_MUTED = LOOK["muted"]
    C_RULE = LOOK["rule"]
    C_TITLE = LOOK["title"]
    ACTIVE_PALETTE = _norm_palette(palette)
    ASSIGNED = {}
    names = [part.strip() for part in str(groups or "").split(",") if part.strip()]
    colours = [part.strip() for part in str(group_colors or "").split(",") if part.strip()]
    if names and len(colours) >= len(names):
        for name, colour in zip(names, colours):
            ASSIGNED[name] = colour
            ASSIGNED[name.lower()] = colour


def methylation_cmap():
    """0% hypomethylation is blue, 50% is white, 100% hypermethylation is red."""
    cmap = mpl.colors.LinearSegmentedColormap.from_list("meth", [C_HYPO, "#FFFFFF", C_HYPER])
    cmap.set_bad("#E4E1DA")
    return cmap


def group_color(name, index=0):
    key = str(name).strip()
    if key in ASSIGNED:
        return ASSIGNED[key]
    if key.lower() in ASSIGNED:
        return ASSIGNED[key.lower()]
    if ACTIVE_PALETTE == "methylsense":
        low = key.lower()
        for token, col in GROUP_COLS.items():
            if token in low:
                ASSIGNED[key] = col
                return col
        col = EXTENDED[index % len(EXTENDED)]
    else:
        colours = PALETTES[ACTIVE_PALETTE]
        col = colours[index % len(colours)]
    ASSIGNED[key] = col
    return col


def group_fill(name, index=0):
    if ACTIVE_PALETTE == "methylsense":
        key = str(name).strip().lower()
        for token, col in GROUP_FILLS.items():
            if token in key:
                return col
        return EXTENDED_FILL[index % len(EXTENDED_FILL)]
    return _lighten(group_color(name, index))


def ordered_groups(names):
    rank = {"control": 0, "healthy": 0, "suspect": 1, "infect": 2, "asper": 2, "case": 2}

    def key(name):
        low = str(name).lower()
        for token, r in rank.items():
            if token in low:
                return (r, low)
        return (5, low)

    return sorted(dict.fromkeys(names), key=key)


def style_ax(ax, fnt, box=True):
    ax.set_facecolor(LOOK["panel"])
    ax.grid(False)
    grid = LOOK.get("grid", "none")
    grid_color = LOOK.get("grid_color", "#D7DCE1")
    if grid in ("y", "both"):
        ax.yaxis.grid(True, color=grid_color, linewidth=0.7)
        ax.set_axisbelow(True)
    if grid == "both":
        ax.xaxis.grid(True, color=grid_color, linewidth=0.7)
    mode = LOOK.get("spines", "box")
    if mode == "none":
        for spine in ax.spines.values():
            spine.set_visible(False)
    elif mode == "lb" or not box:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        for name in ("left", "bottom"):
            ax.spines[name].set_visible(True)
            ax.spines[name].set_color(LOOK["rule"])
            ax.spines[name].set_linewidth(LOOK["spine_lw"])
    else:
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color(LOOK["rule"])
            spine.set_linewidth(LOOK["spine_lw"])
    length = 0 if not LOOK.get("ticks", True) else LOOK.get("tick_length", 3.2)
    ax.tick_params(colors=LOOK["ink"], width=0.75, length=length, pad=3.5)
    for lab in ax.get_xticklabels() + ax.get_yticklabels():
        lab.set_fontproperties(fnt["tick"])
        lab.set_color(LOOK["ink"])


def save_fig(fig, path, dpi):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=dpi, bbox_inches="tight", pad_inches=0.20, facecolor=fig.get_facecolor())
    plt.close(fig)
    return path


def title(fig, fnt, text, x=0.055, y=0.975):
    fig.text(x, y, text, fontproperties=fnt["title"], ha="left", va="top", color=C_TITLE)


def legend(fig, handles, anchor=(0.5, 0.90), ncol=4, size=8.4, y=None):
    if not handles or LOOK.get("legend") == "none":
        return
    # y is the top of the legend in figure coordinates. The default sits just
    # under the axes. Callers that need it closer pass a larger y.
    fig.legend(
        handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.02 if y is None else y),
        bbox_transform=fig.transFigure, ncol=max(1, min(ncol, len(handles))),
        frameon=False, prop=_fp(None, "DejaVu Sans", size),
        handlelength=1.8, columnspacing=1.15,
    )


def kde_curve(values, grid):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if len(values) < 2 or np.allclose(values, values[0]):
        return np.zeros_like(grid)
    return gaussian_kde(values, bw_method=0.45)(grid)


def read_table(path):
    path = Path(path)
    if path.suffix.lower() == ".tsv":
        return pd.read_csv(path, sep="\t")
    return pd.read_csv(path)


def prob_table(df):
    df = df.copy()
    df.columns = [c[5:] if c.startswith("prob_") else c for c in df.columns]
    skip = {"sample_id", "actual", "predicted", "fold_num", "cv_repeat", "dataset"}
    groups = [c for c in df.columns if c not in skip and pd.api.types.is_numeric_dtype(df[c])]
    return df, ordered_groups(groups)


def metrics(actual, predicted, groups):
    actual = np.asarray(actual).astype(str)
    predicted = np.asarray(predicted).astype(str)
    acc = float(np.mean(actual == predicted)) if len(actual) else np.nan
    se, sp = [], []
    for g in groups:
        yt = actual == g
        yp = predicted == g
        tp = np.sum(yt & yp)
        fn = np.sum(yt & ~yp)
        tn = np.sum(~yt & ~yp)
        fp = np.sum(~yt & yp)
        se.append(tp / (tp + fn) if tp + fn else np.nan)
        sp.append(tn / (tn + fp) if tn + fp else np.nan)
    return acc, float(np.nanmean(se)), float(np.nanmean(sp))


def _fmt_pct(point):
    shown = 100.0 * float(point)
    nearest = round(shown)
    if abs(shown - nearest) < 0.05:
        return f"{int(nearest)}%"
    return f"{shown:.1f}%"


def _fmt_ci(point, lo, hi):
    low, high = round(100 * lo), round(100 * hi)
    text = _fmt_pct(point)
    if low == high:
        return text
    return f"{text} ({low}–{high})"


def metric_intervals(df, groups):
    """Pooled accuracy, sensitivity and specificity, with a 95% interval.

    The point is every call counted once, which is the count printed on the plot.
    When the folds differ, the interval is a t interval of the fold means.
    A single test set, or folds that all agree, uses a bootstrap of the calls.
    """
    actual = df["actual"].astype(str).to_numpy()
    predicted = df["predicted"].astype(str).to_numpy()
    pooled = np.asarray(metrics(actual, predicted, groups), dtype=float)
    keys = [c for c in ("cv_repeat", "fold_num") if c in df.columns]
    if keys and df.groupby(keys).ngroups > 1:
        rows = [metrics(sub["actual"], sub["predicted"], groups) for _, sub in df.groupby(keys)]
        arr = np.asarray(rows, dtype=float)
        n_folds = arr.shape[0]
        mean = arr.mean(0)
        spread = arr.std(0, ddof=1) if n_folds > 1 else np.zeros(3)
        if n_folds >= 2 and np.any(spread > 1e-8):
            half = float(student_t.ppf(0.975, n_folds - 1)) * spread / np.sqrt(n_folds)
            return pooled, np.clip(mean - half, 0, 1), np.clip(mean + half, 0, 1)
    n = len(actual)
    if n < 2:
        return pooled, pooled.copy(), pooled.copy()
    rng = np.random.default_rng(15)
    draws = np.empty((2000, 3), dtype=float)
    for i in range(2000):
        idx = rng.integers(0, n, n)
        draws[i] = metrics(actual[idx], predicted[idx], groups)
    return pooled, np.nanpercentile(draws, 2.5, axis=0), np.nanpercentile(draws, 97.5, axis=0)


def metric_label(df, groups):
    point, lo, hi = metric_intervals(df, groups)
    return (
        f"Acc {_fmt_ci(point[0], lo[0], hi[0])}\n"
        f"Se {_fmt_ci(point[1], lo[1], hi[1])}   Sp {_fmt_ci(point[2], lo[2], hi[2])}"
    )


def roc_points(labels, scores):
    labels = np.asarray(labels, dtype=float)
    scores = np.asarray(scores, dtype=float)
    keep = np.isfinite(scores)
    labels, scores = labels[keep], scores[keep]
    n_pos = labels.sum()
    n_neg = len(labels) - n_pos
    if n_pos == 0 or n_neg == 0:
        return np.array([0.0, 1.0]), np.array([0.0, 1.0]), np.nan
    order = np.argsort(-scores, kind="mergesort")
    y = labels[order]
    ordered_scores = scores[order]
    fpr_steps = [0.0]
    tpr_steps = [0.0]
    tp = 0.0
    fp = 0.0
    i = 0
    while i < len(y):
        j = i + 1
        while j < len(y) and ordered_scores[j] == ordered_scores[i]:
            j += 1
        tp += y[i:j].sum()
        fp += (1.0 - y[i:j]).sum()
        tpr_steps.append(tp / n_pos)
        fpr_steps.append(fp / n_neg)
        i = j
    tpr = np.asarray(tpr_steps, dtype=float)
    fpr = np.asarray(fpr_steps, dtype=float)
    return fpr, tpr, float(np.trapz(tpr, fpr))


def parse_gtf(gtf_path, chrom, start, end):
    genes, regs = {}, []
    if not gtf_path or not Path(gtf_path).exists():
        return [], []
    chrom = str(chrom).replace("chr", "")
    with open(gtf_path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[0].replace("chr", "") != chrom:
                continue
            s, e = int(parts[3]), int(parts[4])
            if e < start or s > end:
                continue
            name = re.search(r'gene_name "([^"]+)"', parts[8])
            bio = re.search(r'gene_biotype "([^"]+)"', parts[8])
            gid = re.search(r'gene_id "([^"]+)"', parts[8])
            gname = name.group(1) if name else (gid.group(1) if gid else parts[2])
            if parts[2] in ("CpG_island", "enhancer", "promoter", "CTCF_binding_site"):
                regs.append({"type": parts[2], "name": gname, "start": s, "end": e})
            elif parts[2] in ("gene", "transcript", "exon", "CDS"):
                g = genes.setdefault(gname, {
                    "name": gname, "strand": parts[6], "biotype": bio.group(1) if bio else "",
                    "start": s, "end": e, "exons": [], "cds": [],
                })
                g["start"] = min(g["start"], s)
                g["end"] = max(g["end"], e)
                if parts[2] == "exon":
                    g["exons"].append((s, e))
                elif parts[2] == "CDS":
                    g["cds"].append((s, e))
    return list(genes.values()), regs


def load_cpg_matrix(sheet, bed_dir, chrom, start, end, groups):
    meta = pd.read_csv(sheet)
    id_col = "ID" if "ID" in meta.columns else meta.columns[0]
    group_col = "Infection" if "Infection" in meta.columns else "treatMethylkit"
    file_col = "bedFileOrg" if "bedFileOrg" in meta.columns else None
    if file_col is None:
        return None
    meta = meta[meta[group_col].isin(groups)].copy()
    meta["Group"] = pd.Categorical(meta[group_col], categories=groups, ordered=True)
    meta = meta.sort_values(["Group", id_col])
    wanted = str(chrom).replace("chr", "")
    positions, rows = set(), []
    for _, sample in meta.iterrows():
        vals = {}
        bed = Path(bed_dir) / str(sample[file_col])
        if not bed.exists():
            rows.append(vals)
            continue
        with open(bed) as handle:
            for line in handle:
                bits = line.split("\t")
                if len(bits) < 13 or bits[0].replace("chr", "") != wanted:
                    continue
                pos = int(bits[1])
                if start <= pos <= end:
                    covered = float(bits[11]) + float(bits[12])
                    if covered > 0:
                        vals[pos] = 100.0 * float(bits[11]) / covered
                        positions.add(pos)
        rows.append(vals)
    positions = np.array(sorted(positions))
    mat = np.full((len(rows), len(positions)), np.nan)
    for i, vals in enumerate(rows):
        for j, pos in enumerate(positions):
            if pos in vals:
                mat[i, j] = vals[pos]
    return meta.reset_index(drop=True), positions, mat


def plot_cpg_locus(cpg_tsv, out, dmr_number, gtf, sheet, bed_dir, dpi, fnt):
    cpg = read_table(cpg_tsv)
    sub = cpg[cpg["dmr_number"] == int(dmr_number)].sort_values("start")
    if sub.empty:
        return None
    chrom = str(sub["chr"].iloc[0])
    reg_start, reg_end = int(sub["dmr_start"].iloc[0]), int(sub["dmr_end"].iloc[0])
    n = len(sub)
    pos = sub["start"].to_numpy()
    sig = sub["pvalue"].to_numpy() < 0.001
    groups = ordered_groups([c[len("meth_mean_"):] for c in sub.columns if c.startswith("meth_mean_")])
    loaded = load_cpg_matrix(sheet, bed_dir, chrom, reg_start, reg_end, groups) if sheet and bed_dir else None
    genes, regs = parse_gtf(gtf, chrom, reg_start, reg_end)
    genes = sorted(genes, key=lambda g: (0 if g["biotype"] == "protein_coding" else 1, g["name"]))

    fig = plt.figure(figsize=(10.4, 9.6 if loaded is not None else 7.0), dpi=dpi, facecolor=C_BG)
    title(fig, fnt, f"CpG methylation at chr{chrom}:{reg_start:,}–{reg_end:,}", y=0.986)
    handles = [
        mpl.lines.Line2D([0], [0], color=group_color(g, i), lw=2.8, marker="o", ms=8.5,
                         markeredgecolor="white", label=g)
        for i, g in enumerate(groups)
    ]

    left, right = 0.145, 0.885
    width = right - left
    if loaded is not None:
        ax_gene = fig.add_axes([left, 0.770, width, 0.145])
        ax_fan = fig.add_axes([left, 0.718, width, 0.045])
        ax_heat = fig.add_axes([left, 0.520, width, 0.185])
        ax_mean = fig.add_axes([left, 0.315, width, 0.185])
        ax_diff = fig.add_axes([left, 0.175, width, 0.122])
    else:
        ax_gene = fig.add_axes([left, 0.660, width, 0.210])
        ax_fan = fig.add_axes([left, 0.598, width, 0.050])
        ax_heat = None
        ax_mean = fig.add_axes([left, 0.330, width, 0.225])
        ax_diff = fig.add_axes([left, 0.175, width, 0.135])

    span = reg_end - reg_start
    n_rows = max(len(genes), 1)
    ax_gene.set_xlim(reg_start, reg_end)
    ax_gene.set_ylim(-0.45, n_rows + 1.35)
    ax_gene.set_facecolor(C_PANEL)
    if sig.any():
        ax_gene.axvspan(pos[sig].min() - 140, pos[sig].max() + 140, color=C_BAND, alpha=0.7, zorder=0)
    y_reg = n_rows + 0.45
    reg_style = {"CpG_island": ("#3D7D4E", "#DDF0E2"), "enhancer": ("#B8741E", "#FCECD3")}
    for reg in regs:
        edge, face = reg_style.get(reg["type"], ("#666666", "#EEEEEE"))
        rs, re_ = max(reg["start"], reg_start), min(reg["end"], reg_end)
        ax_gene.add_patch(Rectangle((rs, y_reg - 0.22), re_ - rs, 0.44, facecolor=face, edgecolor=edge, lw=1.0, zorder=3))
        ax_gene.text((rs + re_) / 2, y_reg, reg["name"], fontproperties=fnt["sans_b"], fontsize=7.2, color=edge, ha="center", va="center", zorder=4)
    palette = [(" #2C5F8A".strip(), "#4C86B8"), ("#B87A14", "#E6AC3E"), ("#9E3A64", "#C96A92")]
    for i, gene in enumerate(genes):
        y = n_rows - 0.55 - i * 0.95
        edge, face = palette[i % len(palette)]
        gs, ge = max(gene["start"], reg_start), min(gene["end"], reg_end)
        ax_gene.plot([gs, ge], [y, y], color=edge, lw=1.2, zorder=2)
        step = span / 14.0
        for xpos in np.arange(gs + step * 0.5, ge - step * 0.2, step):
            if any(es - 30 <= xpos <= ee + 30 for es, ee in gene["exons"]):
                continue
            ax_gene.text(xpos, y, "›" if gene["strand"] == "+" else "‹", color=edge, fontsize=8, ha="center", va="center", zorder=3)
        for es, ee in gene["exons"]:
            a, b = max(es, reg_start), min(ee, reg_end)
            if b > a:
                ax_gene.add_patch(Rectangle((a, y - 0.13), b - a, 0.26, facecolor=face, edgecolor=edge, lw=0.7, alpha=0.9, zorder=3))
        for cs, ce in gene["cds"]:
            a, b = max(cs, reg_start), min(ce, reg_end)
            if b > a:
                ax_gene.add_patch(Rectangle((a, y - 0.22), b - a, 0.44, facecolor=face, edgecolor=edge, lw=0.85, zorder=4))
        ax_gene.text(reg_start - span * 0.012, y, gene["name"], fontproperties=fnt["italic"], fontsize=7.6, color=edge, ha="right", va="center", clip_on=False)
    for p, hot in zip(pos, sig):
        ax_gene.plot([p, p], [-0.45, -0.12], color=GROUP_COLS["infected"] if hot else "#7A7E85", lw=1.25 if hot else 0.8, zorder=5)
    ticks = np.linspace(reg_start, reg_end, 6)
    ax_gene.set_xticks(ticks)
    ax_gene.set_xticklabels([f"{t / 1e3:,.1f} kb" for t in ticks], fontproperties=fnt["tick"])
    ax_gene.xaxis.tick_top()
    ax_gene.set_yticks([])
    ax_gene.tick_params(length=3.0, width=0.7, pad=2)
    for spine in ax_gene.spines.values():
        spine.set_color(C_RULE)
        spine.set_linewidth(0.85)
    if regs:
        ax_gene.text(reg_start - span * 0.012, y_reg, "Features", fontproperties=fnt["tiny"], color=C_MUTED, ha="right", va="center", clip_on=False)

    ax_fan.set_xlim(0, 1)
    ax_fan.set_ylim(0, 1)
    ax_fan.axis("off")
    ax_fan.set_facecolor(C_BG)
    top = (pos - reg_start) / span
    bot = (np.arange(n) + 0.5) / n
    if sig.any():
        i0, i1 = np.where(sig)[0][[0, -1]]
        poly = Polygon([
            [(pos[i0] - 140 - reg_start) / span, 1], [(pos[i1] + 140 - reg_start) / span, 1],
            [(i1 + 1) / n, 0], [i0 / n, 0],
        ], closed=True, facecolor=C_BAND, edgecolor="none", alpha=0.75, zorder=1)
        ax_fan.add_patch(poly)
    curve = np.linspace(0, 1, 28)
    ease = 0.5 * (1 - np.cos(np.pi * curve))
    for j, hot in enumerate(sig):
        xs = top[j] * (1 - ease) + bot[j] * ease
        ax_fan.plot(xs, 1 - curve, color=GROUP_COLS["infected"] if hot else "#9A9EA6", lw=1.15 if hot else 0.75, alpha=0.9 if hot else 0.6)

    x = np.arange(n) + 0.5
    if ax_heat is not None:
        meta, positions, mat = loaded
        positions = np.asarray(pd.to_numeric(np.asarray(positions).ravel(), errors="coerce"), dtype=float)
        aligned = np.full((mat.shape[0], n), np.nan)
        for j, genomic in enumerate(pos):
            genomic = pd.to_numeric(genomic, errors="coerce")
            if not np.isfinite(genomic) or positions.size == 0:
                continue
            # The CpG report stores 1-based starts. bedMethyl coordinates are 0-based.
            delta = np.abs(positions - float(genomic))
            nearest = int(np.argmin(delta))
            if delta[nearest] <= 1.0:
                aligned[:, j] = mat[:, nearest]
        mat = aligned
        cmap = methylation_cmap()
        image = ax_heat.imshow(np.ma.masked_invalid(mat), aspect="auto", cmap=cmap, vmin=0, vmax=100, extent=[0, n, len(meta), 0], interpolation="nearest", zorder=2)
        for boundary in range(1, n):
            ax_heat.axvline(boundary, color="white", lw=0.7, zorder=3)
        cursor = 0
        for g in groups:
            count = int((meta["Group"] == g).sum())
            if cursor:
                ax_heat.axhline(cursor, color=C_INK, lw=0.9, zorder=4)
            ax_heat.add_patch(Rectangle((-0.18, cursor + 0.2), 0.12, max(count - 0.4, 0.2), facecolor=group_color(g), edgecolor="none", clip_on=False))
            ax_heat.text(-0.28, cursor + count / 2, f"{g}\nn={count}", fontproperties=fnt["sans_b"], fontsize=7.2, color=group_color(g), ha="right", va="center", clip_on=False)
            cursor += count
        ax_heat.set_xlim(0, n)
        ax_heat.set_xticks([])
        ax_heat.set_yticks([])
        for spine in ax_heat.spines.values():
            spine.set_color(C_RULE)
            spine.set_linewidth(0.85)
        cax = fig.add_axes([right + 0.006, 0.540, 0.014, 0.15])
        bar = fig.colorbar(image, cax=cax)
        bar.outline.set_linewidth(0.6)
        bar.set_ticks([0, 50, 100])
        bar.ax.tick_params(labelsize=6.5, length=2)
        for lab in bar.ax.get_yticklabels():
            lab.set_fontproperties(fnt["tiny"])
        bar.set_label("Methylation (%)", fontproperties=fnt["tiny"], color=C_MUTED)

    style_ax(ax_mean, fnt)
    style_ax(ax_diff, fnt)
    fine = np.linspace(0.5, n - 0.5, 240)
    if sig.any():
        i0, i1 = np.where(sig)[0][[0, -1]]
        ax_mean.axvspan(i0, i1 + 1, color=C_BAND, alpha=0.55, zorder=0)
        ax_diff.axvspan(i0, i1 + 1, color=C_BAND, alpha=0.55, zorder=0)
    for i, g in enumerate(groups):
        mean = sub[f"meth_mean_{g}"].to_numpy(dtype=float)
        sem = sub[f"meth_sd_{g}"].to_numpy(dtype=float) / np.sqrt(sub[f"n_samples_{g}"].to_numpy(dtype=float))
        col = group_color(g, i)
        ax_mean.fill_between(fine, np.clip(PchipInterpolator(x, mean - sem)(fine), 0, 100), np.clip(PchipInterpolator(x, mean + sem)(fine), 0, 100), color=col, alpha=0.16, lw=0)
        ax_mean.plot(fine, PchipInterpolator(x, mean)(fine), color=col, lw=1.8)
        ax_mean.scatter(x, mean, s=26, color=col, edgecolor="white", linewidth=0.7, zorder=4)
    ax_mean.set_xlim(0, n)
    mean_hi = float(np.nanmax(sub[[f"meth_mean_{g}" for g in groups]].to_numpy()) + np.nanmax(sub[[f"meth_sd_{g}" for g in groups]].to_numpy()) / 2)
    ax_mean.set_ylim(-1, max(42, mean_hi + 4))
    ax_mean.set_ylabel("Methylation (%)", fontproperties=fnt["sans_b"])
    ax_mean.set_xticks(x)
    ax_mean.set_xticklabels([])

    diff = sub["effect_size"].to_numpy(dtype=float)
    ax_diff.axhline(0, color=C_MUTED, lw=0.8, ls=(0, (3, 2)))
    ax_diff.set_xlim(0, n)
    low, high = float(np.nanmin(diff)), float(np.nanmax(diff))
    pad = max(6.5, 0.22 * (high - low + 1))
    ax_diff.set_ylim(min(-6, low - pad), max(6, high + pad * 0.75))
    for xpos, delta, pval, auc in zip(x, diff, sub["pvalue"], sub["single_cpg_auc"]):
        col = C_HYPER if delta >= 0 else C_HYPO
        ax_diff.plot([xpos, xpos], [0, delta], color=col, lw=2.0, solid_capstyle="round", zorder=3)
        ax_diff.scatter([xpos], [delta], s=32, color=col, edgecolor="white", linewidth=0.6, zorder=4)
        stars = "***" if pval < 0.001 else ("**" if pval < 0.01 else ("*" if pval < 0.05 else ""))
        if stars:
            ax_diff.text(xpos, delta - 1.6 if delta < 0 else delta + 1.2, stars, fontproperties=fnt["sans_b"], fontsize=7, color=col, ha="center", va="top" if delta < 0 else "bottom")
    ax_diff.set_ylabel("Difference (%)", fontproperties=fnt["sans_b"])
    ax_diff.set_xticks(x)
    ax_diff.set_xticklabels([f"CpG {i + 1}" for i in range(n)], fontproperties=fnt["tick"])
    if LOOK.get("legend") != "none":
        ax_diff.legend(
            handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.26),
            ncol=max(1, min(len(groups), len(handles))), frameon=False,
            prop=_fp(None, "DejaVu Sans", 13.5),
            handlelength=2.0, columnspacing=1.4, borderaxespad=0.0,
        )
    path = Path(out)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=dpi, bbox_inches="tight", pad_inches=0.10, facecolor=fig.get_facecolor())
    plt.close(fig)
    return path


def plot_confusion(frames, out, dpi, fnt, figure_title="Confusion matrices"):
    """One row of jittered confusion grids, with accuracy, sensitivity and specificity intervals."""
    groups = ordered_groups(pd.concat([df["actual"] for df in frames.values()]).astype(str).unique())
    n_g = len(groups)
    n_panels = len(frames)
    fig, axes = plt.subplots(
        1, n_panels, figsize=(4.05 * n_panels, 4.55), dpi=dpi, facecolor=C_BG,
    )
    if n_panels == 1:
        axes = [axes]
    fig.subplots_adjust(left=0.07, right=0.98, top=0.80, bottom=0.16, wspace=0.28)
    title(fig, fnt, figure_title, x=0.07, y=0.99)
    rng = np.random.default_rng(7)
    off = "#F4F7FA"
    on = "#D9E8F4"
    for ax, (name, df) in zip(axes, frames.items()):
        actual = df["actual"].astype(str).to_numpy()
        predicted = df["predicted"].astype(str).to_numpy()
        idx = {g: i for i, g in enumerate(groups)}
        ax.set_facecolor(C_BG)
        ax.set_xlim(-0.55, n_g - 0.45)
        ax.set_ylim(-0.55, n_g - 0.45)
        for ai in range(n_g):
            for pi in range(n_g):
                ax.add_patch(Rectangle(
                    (ai - 0.46, pi - 0.46), 0.92, 0.92,
                    facecolor=on if ai == pi else off, edgecolor="white", lw=1.4, zorder=0,
                ))
        ax.plot(
            [-0.5, n_g - 0.5], [-0.5, n_g - 0.5],
            ls=(0, (4, 2.5)), color="#9AA3AD", lw=1.05, zorder=1,
        )
        xs, ys, cols = [], [], []
        for a, p in zip(actual, predicted):
            if a not in idx or p not in idx:
                continue
            xs.append(idx[a] + float(rng.uniform(-0.20, 0.20)))
            ys.append(idx[p] + float(rng.uniform(-0.20, 0.20)))
            cols.append(group_color(a))
        ax.scatter(xs, ys, s=28, c=cols, edgecolor="white", linewidth=0.45, zorder=3, alpha=0.92)
        for ai, ag in enumerate(groups):
            for pi, pg in enumerate(groups):
                count = int(np.sum((actual == ag) & (predicted == pg)))
                on_diag = ai == pi
                ax.text(
                    ai + 0.30, pi + 0.30, str(count),
                    ha="center", va="center", zorder=4,
                    color="#006AB3" if on_diag else C_INK,
                    fontproperties=fnt["sans_b"], fontsize=11 if on_diag else 9,
                )
        point, lo, hi = metric_intervals(df, groups)
        ax.text(0.5, 1.095, name, transform=ax.transAxes, ha="center", va="bottom",
                fontproperties=fnt["sans_b"], fontsize=10, color=C_TITLE, clip_on=False)
        ax.text(0.5, 1.042, f"Acc {_fmt_ci(point[0], lo[0], hi[0])}", transform=ax.transAxes,
                ha="center", va="bottom", fontproperties=fnt["sans"], fontsize=8.0, color=C_INK, clip_on=False)
        ax.text(
            0.5, 1.002,
            f"Se {_fmt_ci(point[1], lo[1], hi[1])}    Sp {_fmt_ci(point[2], lo[2], hi[2])}",
            transform=ax.transAxes, ha="center", va="bottom",
            fontproperties=fnt["sans"], fontsize=8.0, color=C_INK, clip_on=False,
        )
        ax.set_xticks(range(n_g))
        ax.set_yticks(range(n_g))
        ax.set_xticklabels(groups, fontproperties=fnt["tick"], rotation=28, ha="right")
        ax.set_yticklabels(groups, fontproperties=fnt["tick"])
        ax.set_xlabel("Actual group", fontproperties=fnt["sans_b"], labelpad=6)
        ax.set_ylabel("Predicted group" if ax is axes[0] else "", fontproperties=fnt["sans_b"])
        ax.tick_params(length=0, pad=4)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_aspect("equal", adjustable="box")
    handles = [
        mpl.lines.Line2D([0], [0], marker="o", color="none", markerfacecolor=group_color(g, i),
                         markeredgecolor="white", markersize=8, label=g)
        for i, g in enumerate(groups)
    ]
    legend(fig, handles, ncol=len(groups), size=10.5, y=0.045)
    return save_fig(fig, out, dpi)


def plot_roc(frames, out, dpi, fnt):
    groups = None
    prepared = []
    for name, df in frames.items():
        table, found = prob_table(df)
        groups = found if groups is None else groups
        prepared.append((name, table))
    panels = list(groups) + ["All classes"]
    fig, axes = plt.subplots(1, len(panels), figsize=(3.0 * len(panels), 3.95), dpi=dpi, facecolor=C_BG)
    fig.subplots_adjust(left=0.055, right=0.985, top=0.80, bottom=0.18, wspace=0.22)
    title(fig, fnt, "ROC curves", x=0.055, y=0.965)
    styles = {
        "Test set": (0, ()),
        "Monte Carlo CV": (0, (4, 1.8)),
        "Nested CV": (0, (1.2, 1.2)),
    }
    for ax, panel in zip(axes, panels):
        style_ax(ax, fnt)
        ax.plot([0, 1], [0, 1], color="#C8C8C4", lw=0.8, zorder=1)
        ax.set_xlim(-0.02, 1.02)
        ax.set_ylim(-0.02, 1.02)
        ax.set_xlabel("False positive rate", fontproperties=fnt["sans"])
        ax.set_ylabel("True positive rate" if ax is axes[0] else "", fontproperties=fnt["sans"])
        ax.set_title(panel, fontproperties=fnt["sans_b"], fontsize=9, color=C_INK, pad=6)
        notes = []
        for name, table in prepared:
            if panel == "All classes":
                labels = np.concatenate([(table["actual"].astype(str) == g).to_numpy(dtype=float) for g in groups])
                scores = np.concatenate([table[g].to_numpy(dtype=float) for g in groups])
                col = C_INK
            else:
                labels = (table["actual"].astype(str) == panel).to_numpy(dtype=float)
                scores = table[panel].to_numpy(dtype=float)
                col = group_color(panel)
            fpr, tpr, auc = roc_points(labels, scores)
            ax.plot(fpr, tpr, color=col, lw=1.7, linestyle=styles.get(name, "-"), zorder=3)
            short = {"Test set": "Test", "Monte Carlo CV": "MC-CV", "Nested CV": "Nested"}
            notes.append(f"{short.get(name, name)}  {auc:.2f}" if np.isfinite(auc) else f"{short.get(name, name)}  –")
        ax.text(0.98, 0.05, "\n".join(notes), transform=ax.transAxes, ha="right", va="bottom", fontproperties=fnt["tiny"], color=C_MUTED, linespacing=1.35)
    handles = [
        mpl.lines.Line2D([0], [0], color=C_INK, lw=1.7, linestyle=styles[name], label=name)
        for name in frames
    ]
    legend(fig, handles, anchor=(0.5, 0.065), ncol=len(frames))
    return save_fig(fig, out, dpi)


def plot_probabilities(predictions, out, dpi, fnt):
    table, groups = prob_table(predictions)
    table["actual"] = table["actual"].astype(str)
    table = table.sort_values(["actual", "sample_id"] if "sample_id" in table.columns else ["actual"])
    fig_h = max(3.6, 0.36 * len(table) + 1.55)
    fig, ax = plt.subplots(figsize=(7.6, fig_h), dpi=dpi, facecolor=C_BG)
    fig.subplots_adjust(left=0.18, right=0.97, top=0.80, bottom=0.14)
    title(fig, fnt, "Prediction probabilities", y=0.965)
    handles = [mpl.patches.Patch(facecolor=group_color(g, i), edgecolor="none", label=g) for i, g in enumerate(groups)]
    legend(fig, handles, anchor=(0.58, 0.895), ncol=len(groups))
    left = np.zeros(len(table))
    y = np.arange(len(table))[::-1]
    for i, g in enumerate(groups):
        vals = table[g].to_numpy(dtype=float)
        ax.barh(y, vals, left=left, color=group_color(g, i), height=0.72, edgecolor="white", linewidth=0.4)
        left += vals
    labels = table["sample_id"].astype(str) if "sample_id" in table.columns else [str(i + 1) for i in range(len(table))]
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontproperties=fnt["tick"])
    ax.set_xlim(0, 1)
    ax.set_xlabel("Probability", fontproperties=fnt["sans_b"])
    style_ax(ax, fnt, box=False)
    return save_fig(fig, out, dpi)


def _nan_pair_distance(values):
    """Pairwise distance that skips missing methylation in each pair."""
    n = values.shape[0]
    if n < 2:
        return np.zeros(0)
    dist = np.empty(n * (n - 1) // 2, dtype=float)
    k = 0
    for i in range(n):
        for j in range(i + 1, n):
            ok = np.isfinite(values[i]) & np.isfinite(values[j])
            if not np.any(ok):
                dist[k] = np.nan
            else:
                diff = values[i, ok] - values[j, ok]
                dist[k] = np.sqrt(np.sum(diff * diff) / ok.sum())
            k += 1
    finite = dist[np.isfinite(dist)]
    fill = float(np.median(finite)) if finite.size else 1.0
    return np.where(np.isfinite(dist), dist, fill)


def plot_heatmap(matrix, details, out, dpi, fnt):
    dmr_cols = [c for c in matrix.columns if str(c).startswith("DMR_")]
    groups = ordered_groups(matrix["Group"].astype(str))
    matrix = matrix.copy()
    matrix["Group"] = pd.Categorical(matrix["Group"].astype(str), categories=groups, ordered=True)
    values_full = matrix[dmr_cols].to_numpy(dtype=float)
    keep = np.isfinite(values_full).any(axis=0)
    cluster_values = values_full[:, keep] if keep.any() else values_full
    try:
        order = leaves_list(linkage(_nan_pair_distance(cluster_values), method="average"))
    except Exception:
        order = np.arange(len(matrix))
    values = values_full[order]
    groups_ord = matrix["Group"].to_numpy()[order]
    ids = matrix["Sample_ID"].astype(str).to_numpy()[order] if "Sample_ID" in matrix.columns else np.array([str(i) for i in order])
    fig_h = max(5.0, 0.26 * len(matrix) + 1.6)
    fig, ax = plt.subplots(figsize=(7.4, fig_h), dpi=dpi, facecolor=C_BG)
    fig.subplots_adjust(left=0.26, right=0.85, top=0.90, bottom=0.11)
    title(fig, fnt, "Marker methylation", y=0.975)
    cmap = methylation_cmap()
    image = ax.imshow(np.ma.masked_invalid(values), aspect="auto", cmap=cmap, vmin=0, vmax=100, interpolation="nearest")
    ax.set_xticks(range(len(dmr_cols)))
    ax.set_xticklabels(dmr_cols, fontproperties=fnt["tick"])
    ax.set_yticks(range(len(ids)))
    ax.set_yticklabels(ids, fontproperties=fnt["tiny"])
    style_ax(ax, fnt)
    ax.tick_params(axis="y", pad=15, length=0)
    ax.tick_params(axis="x", pad=12, length=0)
    for i, g in enumerate(groups_ord):
        ax.add_patch(Rectangle((-0.68, i - 0.45), 0.14, 0.9, facecolor=group_color(g), edgecolor="none", clip_on=False))
    if details is not None and "meth_difference_actual" in details.columns:
        lookup = dict(zip(details["DMR_ID"].astype(str), details["meth_difference_actual"]))
        for i, dmr in enumerate(dmr_cols):
            delta = lookup.get(dmr, 0)
            ax.add_patch(Rectangle((i - 0.48, len(ids) - 0.35), 0.96, 0.48, facecolor=C_HYPER if delta >= 0 else C_HYPO, edgecolor="none", clip_on=False))
    cax = fig.add_axes([0.88, 0.22, 0.025, 0.52])
    bar = fig.colorbar(image, cax=cax)
    bar.outline.set_linewidth(0.6)
    bar.set_ticks([0, 50, 100])
    for lab in bar.ax.get_yticklabels():
        lab.set_fontproperties(fnt["tiny"])
    bar.set_label("Methylation (%)", fontproperties=fnt["tiny"], color=C_MUTED)
    return save_fig(fig, out, dpi)


def plot_effects(details, out, dpi, fnt):
    details = details.sort_values("DMR_rank") if "DMR_rank" in details.columns else details
    delta = details["meth_difference_actual"].to_numpy(dtype=float)
    labels = [
        f"{row.DMR_ID}   chr{row.scaffold}:{int(row.start):,}"
        for row in details.itertuples()
    ]
    fig, ax = plt.subplots(figsize=(7.4, max(3.4, 0.48 * len(details) + 1.25)), dpi=dpi, facecolor=C_BG)
    fig.subplots_adjust(left=0.30, right=0.94, top=0.88, bottom=0.13)
    title(fig, fnt, "Marker effect sizes", y=0.97)
    y = np.arange(len(details))[::-1]
    ax.axvline(0, color=C_MUTED, lw=0.8, ls=(0, (3, 2)))
    for yi, val in zip(y, delta):
        col = C_HYPER if val >= 0 else C_HYPO
        ax.plot([0, val], [yi, yi], color=col, lw=2.2, solid_capstyle="round", zorder=2)
        ax.scatter([val], [yi], s=42, color=col, edgecolor="white", linewidth=0.7, zorder=3)
        ax.text(val + (0.45 if val >= 0 else -0.45), yi, f"{val:+.1f}%", fontproperties=fnt["mono"], fontsize=7.2, color=col, va="center", ha="left" if val >= 0 else "right")
    d_min, d_max = float(np.nanmin(delta)), float(np.nanmax(delta))
    d_span = max(d_max - d_min, 8.0)
    ax.set_xlim(min(0.0, d_min) - 0.20 * d_span, max(0.0, d_max) + 0.18 * d_span)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontproperties=fnt["tick"])
    ax.set_xlabel("Methylation difference (%)", fontproperties=fnt["sans_b"])
    style_ax(ax, fnt, box=False)
    return save_fig(fig, out, dpi)


def plot_raincloud(matrix, out, dpi, fnt, marker=None):
    dmr_cols = [c for c in matrix.columns if str(c).startswith("DMR_")]
    if not dmr_cols:
        return None
    marker = marker or dmr_cols[0]
    if marker not in matrix.columns:
        marker = dmr_cols[0]
    groups = ordered_groups(matrix["Group"].astype(str))
    fig, ax = plt.subplots(figsize=(6.0, 5.0), dpi=dpi, facecolor=C_BG)
    fig.subplots_adjust(left=0.15, right=0.97, top=0.86, bottom=0.11)
    title(fig, fnt, f"Raincloud · {marker}", y=0.97)
    rng = np.random.default_rng(7)
    series = []
    y_hi = -np.inf
    y_lo = np.inf
    kde_hi = -np.inf
    kde_lo = np.inf
    for i, g in enumerate(groups):
        vals = matrix.loc[matrix["Group"].astype(str) == g, marker].to_numpy(dtype=float)
        series.append(vals)
        col, fill = group_color(g, i), group_fill(g, i)
        span = max(np.ptp(vals) * 0.45, 3.5)
        grid = np.linspace(vals.min() - span, vals.max() + span, 180)
        dens = kde_curve(vals, grid)
        if dens.max() > 0:
            dens = 0.34 * dens / dens.max()
            keep = dens >= 0.008
            ax.fill_betweenx(grid[keep], i + 0.06, i + 0.06 + dens[keep], color=col, alpha=0.28, lw=0, zorder=2)
            ax.plot(i + 0.06 + dens[keep], grid[keep], color=col, lw=1.25, zorder=3)
            if keep.any():
                kde_lo = min(kde_lo, float(grid[keep].min()))
                kde_hi = max(kde_hi, float(grid[keep].max()))
        q1, med, q3 = np.percentile(vals, [25, 50, 75])
        bx = i - 0.04
        ax.plot([bx, bx], [vals.min(), vals.max()], color=C_INK, lw=0.95, zorder=3)
        ax.add_patch(Rectangle((bx - 0.055, q1), 0.11, max(q3 - q1, 0.2), facecolor=fill, edgecolor=C_INK, lw=0.95, zorder=4))
        ax.plot([bx - 0.055, bx + 0.055], [med, med], color=C_INK, lw=1.7, zorder=5)
        ax.scatter(i - 0.22 + rng.uniform(-0.07, 0.07, len(vals)), vals, s=30, color=col, edgecolor="white", linewidth=0.55, zorder=4, alpha=0.9)
        y_hi = max(y_hi, float(np.nanmax(vals)))
        y_lo = min(y_lo, float(np.nanmin(vals)))
    if len(series) >= 2:
        kw_p = float(kruskal(*series).pvalue)
        ax.text(1.0, 1.02, f"KW p = {kw_p:.1e}", transform=ax.transAxes, ha="right", va="bottom", fontproperties=fnt["tiny"], color=C_MUTED)
        span = max(y_hi - y_lo, 8)
        brackets = []
        if len(series) >= 2:
            brackets.append((0, 1, y_hi + 0.06 * span, _stars(series[0], series[1])))
        if len(series) >= 3:
            brackets.append((0, 2, y_hi + 0.16 * span, _stars(series[0], series[2])))
        used = []
        for x1, x2, yb, txt in brackets:
            if not txt or txt == "ns":
                continue
            ax.plot([x1, x1, x2, x2], [yb - 0.035 * span, yb, yb, yb - 0.035 * span], color=C_INK, lw=0.9)
            ax.text(0.5 * (x1 + x2), yb + 0.01 * span, txt, fontproperties=fnt["sans_b"], ha="center", va="bottom", color=C_INK)
            used.append(yb)
        top_need = max(max(used) + 0.09 * span if used else y_hi + 0.08 * span, kde_hi + 0.04 * span)
        bot_need = min(y_lo - 0.08 * span, kde_lo - 0.03 * span)
        ax.set_ylim(bot_need, top_need)
    ax.set_xlim(-0.48, len(groups) - 0.42)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(groups, fontproperties=fnt["sans_b"])
    ax.set_ylabel(f"{marker} methylation (%)", fontproperties=fnt["sans_b"])
    style_ax(ax, fnt)
    return save_fig(fig, out, dpi)


def _stars(a, b):
    p = mannwhitneyu(a, b, alternative="two-sided").pvalue
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def _bh(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adj = np.empty(n)
    running = 1.0
    for i in range(n - 1, -1, -1):
        running = min(running, ranked[i] * n / (i + 1))
        adj[i] = running
    out = np.empty(n)
    out[order] = np.clip(adj, 0, 1)
    return out


def plot_group_markers(matrix, details, out, dpi, fnt):
    """Mean methylation across every marker in the classifier, one violin per group."""
    dmr_cols = [c for c in matrix.columns if str(c).startswith("DMR_")]
    if not dmr_cols:
        return None
    if details is not None and "DMR_ID" in details.columns:
        ordered = [c for c in details["DMR_ID"].astype(str) if c in dmr_cols]
        if ordered:
            dmr_cols = ordered
    groups = ordered_groups(matrix["Group"].astype(str))
    sample_mean = matrix[dmr_cols].mean(axis=1)
    fig, ax = plt.subplots(figsize=(7.2, 5.5), dpi=dpi, facecolor=C_BG)
    fig.subplots_adjust(left=0.14, right=0.97, top=0.84, bottom=0.16)
    title(fig, fnt, "Mean methylation across the classifier markers", x=0.14, y=0.97)
    rng = np.random.default_rng(11)
    series = []
    y_hi = -np.inf
    y_lo = np.inf
    kde_lo = np.inf
    kde_hi = -np.inf
    for i, g in enumerate(groups):
        vals = sample_mean.loc[matrix["Group"].astype(str) == g].to_numpy(dtype=float)
        vals = vals[np.isfinite(vals)]
        series.append(vals)
        if vals.size == 0:
            continue
        col, fill = group_color(g, i), group_fill(g, i)
        span = max(float(np.ptp(vals)), 4.0)
        grid = np.linspace(float(vals.min()) - 0.35 * span, float(vals.max()) + 0.35 * span, 180)
        dens = kde_curve(vals, grid)
        if dens.max() > 0:
            shown = dens >= 0.04 * dens.max()
            dens = np.where(shown, 0.36 * dens / dens.max(), 0.0)
            ax.fill_betweenx(grid, i - dens, i + dens, facecolor=fill, edgecolor=col, lw=1.15, alpha=0.95, zorder=2)
            if shown.any():
                kde_lo = min(kde_lo, float(grid[shown].min()))
                kde_hi = max(kde_hi, float(grid[shown].max()))
        jitter = rng.uniform(-0.07, 0.07, len(vals))
        ax.scatter(i + jitter, vals, s=36, color=col, edgecolor="white", linewidth=0.5, zorder=3, alpha=0.95)
        mean = float(np.mean(vals))
        sem = float(np.std(vals, ddof=1) / np.sqrt(len(vals))) if len(vals) > 1 else 0.0
        ax.plot([i, i], [mean - 1.96 * sem, mean + 1.96 * sem], color=col, lw=1.45, zorder=4, solid_capstyle="round")
        ax.scatter([i], [mean], s=58, marker="D", color=col, edgecolor="white", linewidth=0.7, zorder=5)
        y_hi = max(y_hi, float(np.max(vals)))
        y_lo = min(y_lo, float(np.min(vals)))
    pairs = []
    kw_note = None
    if len(series) >= 2 and all(len(s) > 0 for s in series):
        kw_p = float(kruskal(*series).pvalue)
        kw_note = f"Kruskal–Wallis P = {kw_p:.3g}"
        raw = []
        which = []
        for a in range(len(series)):
            for b in range(a + 1, len(series)):
                raw.append(float(mannwhitneyu(series[a], series[b], alternative="two-sided").pvalue))
                which.append((a, b))
        fdr = _bh(raw)
        span = max(y_hi - y_lo, 8.0)
        level = 0
        for (a, b), q in zip(which, fdr):
            if q >= 0.05:
                continue
            yb = y_hi + (0.12 + 0.16 * level) * span
            ax.plot([a, a, b, b], [yb - 0.035 * span, yb, yb, yb - 0.035 * span], color=C_INK, lw=0.9)
            ax.text(
                (a + b) / 2, yb + 0.012 * span, f"FDR = {q:.3f}",
                fontproperties=fnt["sans"], fontsize=8.0, ha="center", va="bottom", color=C_INK,
            )
            level += 1
            pairs.append(yb)
    head = max(pairs) if pairs else y_hi
    if np.isfinite(kde_hi):
        head = max(head, kde_hi)
        y_lo = min(y_lo, kde_lo)
    pad = max(head - y_lo, 8.0)
    ax.set_ylim(y_lo - 0.14 * pad, head + 0.18 * pad)
    ax.set_xlim(-0.62, len(groups) - 0.38)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(
        [f"{g}\n(n = {len(series[i])})" for i, g in enumerate(groups)],
        fontproperties=fnt["sans"], fontsize=9,
    )
    ax.set_ylabel("Mean classifier-DMR methylation (%)", fontproperties=fnt["sans_b"])
    if kw_note:
        ax.text(
            1.0, 1.04, kw_note, transform=ax.transAxes, ha="right", va="bottom",
            fontproperties=fnt["sans"], fontsize=9, color=C_MUTED, clip_on=False,
        )
    ax.tick_params(length=0, pad=4)
    style_ax(ax, fnt)
    return save_fig(fig, out, dpi)


def plot_ridges(matrix, details, out, dpi, fnt):
    dmr_cols = [c for c in matrix.columns if str(c).startswith("DMR_")]
    groups = ordered_groups(matrix["Group"].astype(str))
    lookup = {}
    if details is not None and "meth_difference_actual" in details.columns:
        lookup = dict(zip(details["DMR_ID"].astype(str), details["meth_difference_actual"]))
    fig, axes = plt.subplots(1, len(groups), figsize=(9.4, 4.4), dpi=dpi, facecolor=C_BG, sharey=True)
    fig.subplots_adjust(left=0.12, right=0.90, top=0.83, bottom=0.14, wspace=0.05)
    title(fig, fnt, "Methylation by group", y=0.97)
    vals_all = matrix[dmr_cols].to_numpy(dtype=float)
    x_lo = max(0.0, float(np.nanpercentile(vals_all, 1)) - 3)
    x_hi = min(100.0, float(np.nanpercentile(vals_all, 99)) + 3)
    grid = np.linspace(x_lo, x_hi, 200)
    for ax, g in zip(axes, groups):
        style_ax(ax, fnt)
        ax.set_xlim(x_lo, x_hi)
        ax.set_ylim(-0.02, len(dmr_cols) - 0.02)
        for r, dmr in enumerate(dmr_cols[::-1]):
            vals = matrix.loc[matrix["Group"].astype(str) == g, dmr].to_numpy(dtype=float)
            dens = kde_curve(vals, grid)
            if dens.max() > 0:
                dens = 0.92 * dens / dens.max()
            ax.fill_between(grid, r, r + dens, color=group_color(g), alpha=0.55, lw=0)
            ax.plot(grid, r + dens, color=group_color(g), lw=1.05)
            ax.plot([np.nanmean(vals), np.nanmean(vals)], [r, r + 0.92], color=C_INK, lw=0.8, ls=(0, (1, 1.4)))
            ax.axhline(r, color="#DDDDD8", lw=0.6)
        ax.set_title(g, fontproperties=fnt["sans_b"], fontsize=9, color=group_color(g), pad=4)
        ax.set_xlabel("Methylation (%)" if ax is axes[len(axes) // 2] else "", fontproperties=fnt["sans"])
    axes[0].set_yticks(np.arange(len(dmr_cols)) + 0.40)
    axes[0].set_yticklabels(dmr_cols[::-1], fontproperties=fnt["mono_b"])
    for ax in axes[1:]:
        ax.tick_params(labelleft=False)
    for r, dmr in enumerate(dmr_cols[::-1]):
        if dmr in lookup:
            delta = lookup[dmr]
            axes[-1].text(x_hi + 0.02 * (x_hi - x_lo), r + 0.40, f"{delta:+.1f}%", fontproperties=fnt["mono"], fontsize=7.2,
                          color=C_HYPER if delta >= 0 else C_HYPO, ha="left", va="center", clip_on=False)
    return save_fig(fig, out, dpi)


def _ellipse(ax, x, y, n_std, **kwargs):
    if len(x) < 3:
        return
    cov = np.cov(x, y)
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    angle = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    width, height = 2 * n_std * np.sqrt(np.maximum(vals, 0))
    ax.add_patch(Ellipse((np.mean(x), np.mean(y)), width, height, angle=angle, **kwargs))


def plot_embedding(x, y, groups, xlabel, ylabel, out, dpi, fnt, figure_title):
    groups = np.asarray(groups).astype(str)
    names = ordered_groups(groups)
    fig = plt.figure(figsize=(6.6, 6.3), dpi=dpi, facecolor=C_BG)
    title(fig, fnt, figure_title, x=0.10, y=0.975)
    ax = fig.add_axes([0.11, 0.11, 0.64, 0.70])
    top = fig.add_axes([0.11, 0.82, 0.64, 0.075], sharex=ax)
    side = fig.add_axes([0.765, 0.11, 0.145, 0.70], sharey=ax)
    style_ax(ax, fnt)
    pad_x = 0.16 * np.ptp(x) + 0.25
    pad_y = 0.16 * np.ptp(y) + 0.25
    ax.set_xlim(np.min(x) - pad_x, np.max(x) + pad_x)
    ax.set_ylim(np.min(y) - pad_y, np.max(y) + pad_y)
    gx = np.linspace(*ax.get_xlim(), 200)
    gy = np.linspace(*ax.get_ylim(), 200)
    for spine in list(top.spines.values()) + list(side.spines.values()):
        spine.set_visible(False)
    top.set_facecolor(C_BG)
    side.set_facecolor(C_BG)
    top.tick_params(labelbottom=False, bottom=False, left=False, labelleft=False)
    side.tick_params(labelleft=False, left=False, bottom=False, labelbottom=False)
    handles = []
    for i, name in enumerate(names):
        mask = groups == name
        col = group_color(name, i)
        _ellipse(ax, x[mask], y[mask], 2.0, facecolor="none", edgecolor=col, ls=(0, (3, 2)), lw=1.0, alpha=0.8, zorder=2)
        ax.scatter(x[mask], y[mask], s=46, color=col, edgecolor="white", linewidth=0.7, zorder=4)
        ax.scatter([x[mask].mean()], [y[mask].mean()], marker="D", s=42, color=col, edgecolor=C_INK, linewidth=0.6, zorder=5)
        dx = kde_curve(x[mask], gx)
        dy = kde_curve(y[mask], gy)
        if dx.max() > 0:
            top.fill_between(gx, 0, dx, color=col, alpha=0.25, lw=0)
            top.plot(gx, dx, color=col, lw=1.3)
        if dy.max() > 0:
            side.fill_betweenx(gy, 0, dy, color=col, alpha=0.25, lw=0)
            side.plot(dy, gy, color=col, lw=1.3)
        handles.append(mpl.lines.Line2D([0], [0], marker="o", color="none", markerfacecolor=col, markeredgecolor="white", markersize=7, label=name))
    ax.set_xlabel(xlabel, fontproperties=fnt["sans_b"])
    ax.set_ylabel(ylabel, fontproperties=fnt["sans_b"])
    legend(fig, handles, ncol=max(1, len(names)))
    return save_fig(fig, out, dpi)


def plot_pca(matrix, out, dpi, fnt):
    dmr_cols = [c for c in matrix.columns if str(c).startswith("DMR_")]
    values = matrix[dmr_cols].to_numpy(dtype=float)
    z = (values - values.mean(0)) / values.std(0, ddof=1)
    _u, s, _vt = np.linalg.svd(z, full_matrices=False)
    scores = _u * s
    var = 100 * (s ** 2) / np.sum(s ** 2)
    return plot_embedding(
        scores[:, 0], scores[:, 1], matrix["Group"],
        f"PC1 ({var[0]:.1f}%)", f"PC2 ({var[1]:.1f}%)",
        out, dpi, fnt, "PCA of the marker panel",
    )


def plot_umap(coords, out, dpi, fnt):
    return plot_embedding(
        coords["UMAP1"].to_numpy(dtype=float), coords["UMAP2"].to_numpy(dtype=float), coords["Group"],
        "UMAP 1", "UMAP 2", out, dpi, fnt, "UMAP of the marker panel",
    )


def plot_manhattan(dmrs, out, dpi, fnt, figure_title, position_col="start", value_col="qvalue"):
    df = dmrs.copy()
    chroms = sorted(df["scaffold"].astype(str).unique(), key=lambda c: (not c.isdigit(), int(c) if c.isdigit() else c))
    fig, ax = plt.subplots(figsize=(10.0, 3.9), dpi=dpi, facecolor=C_BG)
    fig.subplots_adjust(left=0.07, right=0.98, top=0.88, bottom=0.15)
    title(fig, fnt, figure_title, y=0.97)
    offset, ticks, labels = 0, [], []
    colours = ["#2A7B4C", "#1B7F8E"]
    for i, chrom in enumerate(chroms):
        part = df[df["scaffold"].astype(str) == chrom]
        xpos = offset + part[position_col].to_numpy(dtype=float)
        ypos = -np.log10(np.clip(part[value_col].to_numpy(dtype=float), 1e-300, 1))
        ax.scatter(xpos, ypos, s=8, color=colours[i % 2], alpha=0.75, linewidths=0, zorder=2)
        ticks.append(offset + part[position_col].median())
        labels.append(chrom)
        offset += part[position_col].max() + (part[position_col].max() - part[position_col].min()) * 0.08 + 1
    ax.axhline(-np.log10(0.05), color=C_HYPER, lw=0.8, ls=(0, (3, 2)))
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels, fontproperties=fnt["tick"])
    ax.set_xlabel("Chromosome", fontproperties=fnt["sans_b"])
    ax.set_ylabel("-log10 p-value" if value_col == "pvalue" else "-log10 FDR", fontproperties=fnt["sans_b"])
    style_ax(ax, fnt, box=False)
    return save_fig(fig, out, dpi)


def plot_cpg_manhattan(cpg, out, dpi, fnt):
    df = cpg.copy()
    df["scaffold"] = df["chr"].astype(str)
    return plot_manhattan(df, out, dpi, fnt, "CpG methylation differences", position_col="start", value_col="pvalue")


def plot_volcano(dmrs, out, dpi, fnt, q_cut=0.05, hyper_cut=5.0, hypo_cut=-5.0, effect_filter=True):
    df = dmrs.copy()
    effect = df["meth_difference"].to_numpy(dtype=float)
    if "direction" in df.columns and np.nanmin(effect) >= 0:
        hypo = df["direction"].astype(str).str.contains("hypo", case=False)
        effect = np.where(hypo, -np.abs(effect), np.abs(effect))
    y = -np.log10(np.clip(df["qvalue"].to_numpy(dtype=float), 1e-300, 1))
    if effect_filter:
        sig = (df["qvalue"] < q_cut) & ((effect >= hyper_cut) | (effect <= hypo_cut))
    else:
        sig = df["qvalue"] < q_cut
    sig = np.asarray(sig, dtype=bool)
    fig, ax = plt.subplots(figsize=(6.5, 4.8), dpi=dpi, facecolor=C_BG)
    fig.subplots_adjust(left=0.12, right=0.97, top=0.88, bottom=0.13)
    title(fig, fnt, "Methylation difference and significance", y=0.97)
    ax.scatter(effect[~sig], y[~sig], s=10, color=C_NEUTRAL, linewidths=0, alpha=0.8, zorder=2)
    hyper = sig & (effect >= 0)
    hypo = sig & (effect < 0)
    ax.scatter(effect[hyper], y[hyper], s=18, color=C_HYPER, linewidths=0, zorder=3)
    ax.scatter(effect[hypo], y[hypo], s=18, color=C_HYPO, linewidths=0, zorder=3)
    ax.axhline(-np.log10(q_cut), color=C_INK, lw=0.7, ls=(0, (3, 2)))
    if effect_filter:
        ax.axvline(hyper_cut, color=C_INK, lw=0.7, ls=(0, (3, 2)))
        ax.axvline(hypo_cut, color=C_INK, lw=0.7, ls=(0, (3, 2)))
    if "rank_by_qvalue" in df.columns:
        keep = np.where(sig.to_numpy() if hasattr(sig, "to_numpy") else sig)[0]
        order = keep[np.argsort(y[keep])[::-1][:4]]
        for idx in order:
            if y[idx] < 6:
                continue
            ax.text(effect[idx], y[idx] + 0.6, f"DMR {int(df['rank_by_qvalue'].iloc[idx])}", fontproperties=fnt["tiny"], color=C_INK, ha="left")
    ax.set_ylim(0, max(float(np.nanmax(y)) * 1.08, 4))
    xpad = max(1.5, 0.06 * (float(np.nanmax(effect)) - float(np.nanmin(effect)) + 1))
    ax.set_xlim(float(np.nanmin(effect)) - xpad, float(np.nanmax(effect)) + xpad)
    ax.set_xlabel("Methylation difference (%)", fontproperties=fnt["sans_b"])
    ax.set_ylabel("-log10 FDR", fontproperties=fnt["sans_b"])
    style_ax(ax, fnt, box=False)
    handles = [
        mpl.lines.Line2D([0], [0], marker="o", color="none", markerfacecolor=C_NEUTRAL, markersize=5, label="Other"),
        mpl.lines.Line2D([0], [0], marker="o", color="none", markerfacecolor=C_HYPER, markersize=6, label="Hypermethylated"),
        mpl.lines.Line2D([0], [0], marker="o", color="none", markerfacecolor=C_HYPO, markersize=6, label="Hypomethylated"),
    ]
    legend(fig, handles, ncol=3)
    return save_fig(fig, out, dpi)


def plot_stability_bars(stability, out, dpi, fnt):
    df = stability.sort_values("selection_frequency")
    fig, ax = plt.subplots(figsize=(6.6, max(3.1, 0.38 * len(df) + 1.2)), dpi=dpi, facecolor=C_BG)
    fig.subplots_adjust(left=0.16, right=0.96, top=0.88, bottom=0.13)
    title(fig, fnt, "Bootstrap selection frequency", y=0.97)
    y = np.arange(len(df))
    colours = [group_color("Infected", 2) if flag else C_NEUTRAL for flag in df["stable"].astype(bool)]
    ax.barh(y, df["selection_frequency"], color=colours, height=0.62)
    if "selection_frequency" in df.columns and len(df):
        ax.axvline(0.70, color=C_HYPER, lw=0.8, ls=(0, (3, 2)))
    ax.set_yticks(y)
    ax.set_yticklabels(df["marker"].astype(str), fontproperties=fnt["tick"])
    ax.set_xlim(0, 1.02)
    ax.set_xlabel("Selection frequency", fontproperties=fnt["sans_b"])
    style_ax(ax, fnt, box=False)
    return save_fig(fig, out, dpi)


def plot_stability_scatter(stability, out, dpi, fnt):
    df = stability.sort_values("mean_effect_size").copy()
    fig, ax = plt.subplots(figsize=(6.2, 4.1), dpi=dpi, facecolor=C_BG)
    fig.subplots_adjust(left=0.14, right=0.96, top=0.86, bottom=0.15)
    title(fig, fnt, "Effect size and bootstrap stability", y=0.97)
    x = df["mean_effect_size"].to_numpy(dtype=float)
    y = df["selection_frequency"].to_numpy(dtype=float)
    x_span = max(float(np.nanmax(x) - np.nanmin(x)), 5.0)
    y_lo = min(0.66, float(np.nanmin(y)) - 0.05)
    ax.axhline(0.70, color=C_HYPER, lw=0.8, ls=(0, (3, 2)))
    if np.nanmin(x) <= 5:
        ax.axvline(5, color=C_HYPO, lw=0.8, ls=(0, (3, 2)))
    if np.nanmin(x) < 0:
        ax.axvline(-5, color=C_HYPO, lw=0.8, ls=(0, (3, 2)))
    placed = []
    for row in df.itertuples():
        col = GROUP_COLS["infected"] if bool(row.stable) else "#8E8E8A"
        ax.scatter([row.mean_effect_size], [row.selection_frequency], s=48, color=col, edgecolor="white", linewidth=0.6, zorder=3)
        near = any(abs(row.mean_effect_size - px) < 0.14 * x_span and abs(row.selection_frequency - py) < 0.04 for px, py in placed)
        dy = -0.028 if near else 0.018
        va = "top" if near else "bottom"
        ax.text(row.mean_effect_size, row.selection_frequency + dy, str(row.marker), fontproperties=fnt["tiny"], color=C_INK, ha="center", va=va)
        placed.append((row.mean_effect_size, row.selection_frequency))
    ax.set_ylim(y_lo, 1.06)
    x_lo = max(0.0, float(np.nanmin(x)) - 0.15 * x_span) if float(np.nanmin(x)) >= 0 else float(np.nanmin(x)) - 0.15 * x_span
    ax.set_xlim(x_lo, float(np.nanmax(x)) + 0.15 * x_span)
    ax.set_xlabel("Mean effect size (%)", fontproperties=fnt["sans_b"])
    ax.set_ylabel("Selection frequency", fontproperties=fnt["sans_b"])
    style_ax(ax, fnt, box=False)
    return save_fig(fig, out, dpi)


def plot_lmm(summary, out, dpi, fnt):
    df = summary.copy()
    tested = df["n_markers_tested"].to_numpy(dtype=float)
    fdr = df["n_significant_adjusted"].to_numpy(dtype=float)
    raw = np.maximum(df["n_significant_raw"].to_numpy(dtype=float) - fdr, 0)
    none = np.maximum(tested - raw - fdr, 0)
    order = np.argsort(fdr + raw)
    labels = df["covariate"].astype(str).to_numpy()[order]
    fig, ax = plt.subplots(figsize=(7.2, max(3.6, 0.44 * len(df) + 1.5)), dpi=dpi, facecolor=C_BG)
    fig.subplots_adjust(left=0.30, right=0.96, top=0.86, bottom=0.22)
    title(fig, fnt, "Technical variables and the markers", y=0.97)
    y = np.arange(len(df))
    ax.barh(y, none[order], color="#C8C8C2", height=0.62, label="Not significant")
    ax.barh(y, raw[order], left=none[order], color=GROUP_COLS["suspected"], height=0.62, label="Raw p < 0.05")
    ax.barh(y, fdr[order], left=none[order] + raw[order], color=GROUP_COLS["infected"], height=0.62, label="FDR < 0.05")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontproperties=fnt["tick"])
    ax.set_xlabel("Markers", fontproperties=fnt["sans_b"])
    style_ax(ax, fnt, box=False)
    ax.legend(frameon=False, prop=fnt["sans"], loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=3)
    return save_fig(fig, out, dpi)


def plot_tree(matrix, out, dpi, fnt):
    from sklearn.tree import DecisionTreeClassifier

    dmr_cols = [c for c in matrix.columns if str(c).startswith("DMR_")]
    groups = ordered_groups(matrix["Group"].astype(str))
    y = pd.Categorical(matrix["Group"].astype(str), categories=groups).codes
    clf = DecisionTreeClassifier(max_depth=3, min_samples_leaf=2, random_state=1)
    clf.fit(matrix[dmr_cols].to_numpy(dtype=float), y)
    tree = clf.tree_
    fig, ax = plt.subplots(figsize=(10.2, 5.4), dpi=dpi, facecolor=C_BG)
    fig.subplots_adjust(left=0.02, right=0.98, top=0.88, bottom=0.05)
    title(fig, fnt, "Example classification tree", y=0.97)
    ax.set_xlim(-1.55, 1.55)
    ax.set_ylim(-0.32, 3.18)
    ax.axis("off")

    def draw(node, x, y0, dx, depth):
        if tree.feature[node] < 0 or depth == 3:
            counts = tree.value[node][0]
            winner = groups[int(np.argmax(counts))]
            ax.add_patch(Rectangle((x - 0.13, y0 - 0.18), 0.26, 0.36, facecolor=group_fill(winner), edgecolor=group_color(winner), lw=1.0, zorder=3))
            ax.text(x, y0, f"{winner}\n{int(tree.n_node_samples[node])}", ha="center", va="center", fontproperties=fnt["sans_b"], fontsize=7.4, color=group_color(winner), zorder=4)
            return
        name = dmr_cols[tree.feature[node]]
        thr = tree.threshold[node]
        ax.add_patch(Rectangle((x - 0.12, y0 - 0.16), 0.24, 0.34, facecolor=C_PANEL, edgecolor=C_RULE, lw=0.9, zorder=3))
        ax.text(x, y0, f"{name}\n≤ {thr:.1f}", ha="center", va="center", fontproperties=fnt["mono"], fontsize=6.8, zorder=4)
        child_y = y0 - 0.95
        for child, sign, step in ((tree.children_left[node], -1, dx), (tree.children_right[node], 1, dx)):
            nx = x + sign * step
            ax.plot([x, nx], [y0 - 0.16, child_y + 0.18], color=C_RULE, lw=0.8, zorder=1)
            draw(child, nx, child_y, step / 2, depth + 1)

    draw(0, 0, 2.85, 0.72, 0)
    return save_fig(fig, out, dpi)


def _short_group(name):
    low = str(name).lower()
    if "control" in low or "healthy" in low:
        return "Ctrl"
    if "suspect" in low:
        return "Susp."
    if "infect" in low or "asper" in low or "case" in low:
        return "Inf."
    return str(name)[:6]


def infer_model_label(matrix, model_dir=None):
    n = sum(1 for c in matrix.columns if str(c).startswith("DMR_"))
    method = "Model"
    size = "markers"
    if model_dir is not None:
        path = Path(model_dir)
        method = path.parent.name
        method = method.upper() if len(method) <= 6 else method.replace("_", " ")
        win = path.parent.parent.name
        match = re.search(r"(\d+)\s*(kb|bp)", win, flags=re.I)
        if match:
            size = f"{match.group(1)} {match.group(2).lower()}"
    return f"Classifier profile: {method} ({n} markers of {size})"


def _cv_panel_title(name, df):
    """Plain name for the cross-validation panel, including how many folds were used."""
    full = {
        "Nested CV": "Nested cross-validation",
        "Monte Carlo CV": "Monte Carlo cross-validation",
        "Test set": "Held-out test set",
    }.get(name, name)
    if df is None:
        return full
    n_folds = int(df["fold_num"].nunique()) if "fold_num" in df.columns else 0
    n_reps = int(df["cv_repeat"].nunique()) if "cv_repeat" in df.columns else 0
    if n_folds and n_reps > 1:
        return f"{full}, {n_reps} repeats of {n_folds} folds"
    if n_folds:
        word = "fold" if n_folds == 1 else "folds"
        return f"{full}, {n_folds} {word}"
    if n_reps > 1:
        return f"{full}, {n_reps} repeats"
    return full


def plot_signature(matrix, details, frames, out, dpi, fnt, model_dir=None, focus="nested"):
    """Three-panel model dashboard. focus is nested or monte, and that CV supplies the stats."""
    groups = ordered_groups(matrix["Group"].astype(str))
    details = details.copy()
    details["hyper"] = details["meth_difference_actual"] >= 0
    details = details.sort_values(["hyper", "DMR_rank"], ascending=[False, True]).reset_index(drop=True)
    cols = details["DMR_ID"].astype(str).tolist()
    n_dmrs = len(cols)
    hyper_n = int(details["hyper"].sum())
    focus_name = "Monte Carlo CV" if focus == "monte" else "Nested CV"
    chosen = frames.get(focus_name)
    if chosen is None:
        for fallback in ("Nested CV", "Monte Carlo CV", "Test set"):
            if frames.get(fallback) is not None:
                focus_name = fallback
                chosen = frames[fallback]
                break

    fig = plt.figure(figsize=(10.8, 8.2), dpi=dpi, facecolor=C_BG)
    fig.text(0.5, 0.988, infer_model_label(matrix, model_dir), fontproperties=fnt["title"], ha="center", va="top", color=C_TITLE)
    handles = [mpl.lines.Line2D([0], [0], color=group_color(g), lw=2.3, label=g) for g in groups]
    handles += [
        mpl.patches.Patch(facecolor=C_HYPER_LIGHT, edgecolor=C_HYPER, lw=0.7, label="Hypermethylated"),
        mpl.patches.Patch(facecolor=C_HYPO_LIGHT, edgecolor=C_HYPO, lw=0.7, label="Hypomethylated"),
    ]
    legend(fig, handles, ncol=min(5, len(handles)), size=9.6, y=0.062)

    ax_a = fig.add_axes([0.078, 0.585, 0.855, 0.325])
    ax_b = fig.add_axes([0.078, 0.158, 0.450, 0.300])
    ax_c = fig.add_axes([0.630, 0.158, 0.305, 0.300])

    # ---- Top: marker signature with hyper / hypo bands and tile strip ----
    style_ax(ax_a, fnt)
    x = np.arange(n_dmrs)
    ax_a.set_xlim(-0.5, n_dmrs - 0.5)
    y_vals = matrix[cols].to_numpy(dtype=float)
    y_hi = float(np.nanpercentile(y_vals, 99))
    y_max = max(y_hi + 5.0, 45.0)
    ax_a.set_ylim(0, y_max)
    if hyper_n:
        ax_a.axvspan(-0.5, hyper_n - 0.5, color=C_HYPER_LIGHT, alpha=0.55, zorder=0)
        ax_a.text((hyper_n - 1) / 2.0, y_max * 0.955, f"Hypermethylated ({hyper_n})", fontproperties=fnt["tiny"], color=C_HYPER, ha="center", va="top")
    if hyper_n < n_dmrs:
        ax_a.axvspan(hyper_n - 0.5, n_dmrs - 0.5, color=C_HYPO_LIGHT, alpha=0.55, zorder=0)
        ax_a.text(hyper_n + (n_dmrs - hyper_n - 1) / 2.0, y_max * 0.955, f"Hypomethylated ({n_dmrs - hyper_n})", fontproperties=fnt["tiny"], color=C_HYPO, ha="center", va="top")
    if 0 < hyper_n < n_dmrs:
        ax_a.axvline(hyper_n - 0.5, color=C_MUTED, lw=0.75, alpha=0.65, zorder=1)
    for g in groups:
        block = matrix.loc[matrix["Group"].astype(str) == g, cols].to_numpy(dtype=float)
        for row in block:
            ax_a.plot(x, row, color=group_color(g), lw=0.55, alpha=0.14, zorder=2)
    for g in groups:
        block = matrix.loc[matrix["Group"].astype(str) == g, cols].to_numpy(dtype=float)
        mean = block.mean(0)
        sem = block.std(0, ddof=1) / np.sqrt(len(block))
        col = group_color(g)
        ax_a.fill_between(x, mean - sem, mean + sem, color=col, alpha=0.22, lw=0, zorder=3)
        ax_a.plot(x, mean, color=col, lw=2.1, zorder=4)
        ax_a.scatter(x, mean, s=30, color=col, edgecolor="white", linewidth=0.7, zorder=5)
    for i, row in details.iterrows():
        bar = C_HYPER if bool(row["hyper"]) else C_HYPO
        ax_a.add_patch(Rectangle((i - 0.48, -0.055 * y_max), 0.96, 0.030 * y_max, facecolor=bar, edgecolor="none", clip_on=False, zorder=5))
    labels = [
        f"{r.DMR_ID}\nchr{r.scaffold}:{r.start / 1e6:.1f} Mb (Δ{r.meth_difference_actual:+.1f}%)"
        for r in details.itertuples()
    ]
    ax_a.set_xticks(x)
    ax_a.set_xticklabels(labels, fontproperties=fnt["tiny"])
    ax_a.tick_params(axis="x", pad=20)
    ax_a.set_ylabel("Methylation (%)", fontproperties=fnt["sans_b"])
    if chosen is not None:
        found = ordered_groups(chosen["actual"].astype(str).unique())
        point, lo, hi = metric_intervals(chosen, found)
        head = (
            f"{focus_name}   Acc {_fmt_ci(point[0], lo[0], hi[0])}"
            f"   Se {_fmt_ci(point[1], lo[1], hi[1])}"
            f"   Sp {_fmt_ci(point[2], lo[2], hi[2])}"
        )
        stat_font = fnt["sans"]
        ax_a.text(1.0, 1.045, head, transform=ax_a.transAxes, fontproperties=stat_font, fontsize=8.4, ha="right", va="bottom", color=C_INK)
        counts = ", ".join(f"{g} {int((matrix['Group'].astype(str) == g).sum())}" for g in groups)
        ax_a.text(1.0, 1.006, f"n: {counts}", transform=ax_a.transAxes, fontproperties=stat_font, fontsize=8.4, ha="right", va="bottom", color=C_MUTED)

    # ---- Bottom left: overlaid density ridges per marker ----
    style_ax(ax_b, fnt)
    x_lo = max(0.0, float(np.nanpercentile(y_vals, 1)) - 4)
    x_hi = min(100.0, float(np.nanpercentile(y_vals, 99)) + 4)
    ax_b.set_xlim(x_lo, x_hi)
    ax_b.set_ylim(-0.05, n_dmrs - 0.02)
    grid = np.linspace(x_lo, x_hi, 240)
    for row_i, dmr_id in enumerate(cols[::-1]):
        base = float(row_i)
        ax_b.axhline(base, color="#D8D8D4", lw=0.65, zorder=1)
        for g in groups:
            vals = matrix.loc[matrix["Group"].astype(str) == g, dmr_id].to_numpy(dtype=float)
            dens = kde_curve(vals, grid)
            if dens.max() > 0:
                dens = 0.88 * dens / dens.max()
            ax_b.fill_between(grid, base, base + dens, color=group_color(g), alpha=0.28, lw=0, zorder=2)
            ax_b.plot(grid, base + dens, color=group_color(g), lw=1.25, zorder=3)
            med = float(np.nanmedian(vals))
            ax_b.plot([med, med], [base, base + 0.16], color=group_color(g), lw=1.6, zorder=4)
    ax_b.set_yticks(np.arange(n_dmrs) + 0.28)
    ax_b.set_yticklabels(cols[::-1], fontproperties=fnt["sans_b"])
    ax_b.set_xlabel("Methylation (%)", fontproperties=fnt["sans_b"])
    ax_b.text(0.0, 1.025, "Methylation at each marker", transform=ax_b.transAxes, fontproperties=fnt["panel"], ha="left", va="bottom")

    # ---- Bottom right: jittered calls from the same CV as the headline ----
    style_ax(ax_c, fnt)
    if chosen is not None:
        rng = np.random.default_rng(42)
        idx_map = {g: i for i, g in enumerate(groups)}
        found = [g for g in groups if g in set(chosen["actual"].astype(str)) | set(chosen["predicted"].astype(str))]
        if not found:
            found = groups
        x_act = np.array([idx_map.get(a, 0) for a in chosen["actual"].astype(str)], dtype=float)
        y_prd = np.array([idx_map.get(p, 0) for p in chosen["predicted"].astype(str)], dtype=float)
        xj = x_act + rng.uniform(-0.20, 0.20, size=len(x_act))
        yj = y_prd + rng.uniform(-0.20, 0.20, size=len(y_prd))
        pt_cols = [group_color(a) for a in chosen["actual"].astype(str)]
        n_cls = max(len(found) - 1, 1)
        ax_c.plot([-0.45, n_cls + 0.45], [-0.45, n_cls + 0.45], ls="--", color=C_HYPER, lw=1.05, alpha=0.8, zorder=1)
        ax_c.scatter(xj, yj, c=pt_cols, s=22, alpha=0.78, edgecolor="white", lw=0.4, zorder=3)
        for ai, ag in enumerate(groups):
            for pi, pg in enumerate(groups):
                cnt = int(((chosen["actual"].astype(str) == ag) & (chosen["predicted"].astype(str) == pg)).sum())
                if cnt > 0:
                    ax_c.text(
                        ai + 0.32, pi - 0.32, str(cnt),
                        fontproperties=fnt["sans_b"] if ai == pi else fnt["sans"],
                        color=C_INK if ai == pi else C_MUTED,
                        ha="right", va="bottom", zorder=4,
                    )
        ax_c.set_xlim(-0.5, len(groups) - 0.5)
        ax_c.set_ylim(-0.5, len(groups) - 0.5)
        ax_c.set_xticks(range(len(groups)))
        ax_c.set_yticks(range(len(groups)))
        ax_c.set_xticklabels([_short_group(g) for g in groups], fontproperties=fnt["tick"])
        ax_c.set_yticklabels([_short_group(g) for g in groups], fontproperties=fnt["tick"])
        n_correct = int((chosen["actual"].astype(str) == chosen["predicted"].astype(str)).sum())
        n_total = len(chosen)
        acc = n_correct / max(n_total, 1)
        ax_c.text(0.03, 0.96, f"{focus_name}  {n_correct}/{n_total} ({_fmt_pct(acc)})", transform=ax_c.transAxes, fontproperties=fnt["tiny"], color=C_MUTED, ha="left", va="top")
    ax_c.set_xlabel("Actual group", fontproperties=fnt["sans_b"])
    ax_c.set_ylabel("Predicted group", fontproperties=fnt["sans_b"])
    ax_c.text(0.0, 1.025, _cv_panel_title(focus_name, chosen), transform=ax_c.transAxes, fontproperties=fnt["panel"], ha="left", va="bottom")
    return save_fig(fig, out, dpi)


def build_gallery(args):
    apply_look(getattr(args, "plot_style", "nature"), getattr(args, "palette", "methylsense"), getattr(args, "groups", ""), getattr(args, "group_colors", ""))
    fnt = fonts()
    out = Path(args.out)
    run = Path(args.run)
    model = Path(args.model)
    reviewer = Path(args.reviewer)
    region_dir = _first_dir(model, (
        "windows_in_this_model/tables",
        "results/marker_window_coordinates",
        "results/markers",
        "marker_results",
        "regions",
        "markers",
    ))
    held_dir = _first_dir(model, (
        "predictions/tables",
        "results/predictions_for_animals_kept_out_of_training",
        "results/animals_kept_out_of_training",
        "results/test",
        "test_results",
        "held_out",
        "test_set",
    ))
    cv_dir = _first_dir(model, (
        "repeated_splits/tables",
        "results/repeated_cross_validation",
        "results/cross_validation",
        "cv_results",
        "cross_validation",
    ))
    matrix = read_table(region_dir / "methylation_heatmap_5markers_DATA.csv")
    details = read_table(region_dir / "dmr_details_with_coordinates.csv")
    test = read_table(held_dir / "predictions.csv")
    monte = read_table(cv_dir / "cv_predictions_lda_5markers.csv")
    nested = read_table(cv_dir / "nested_cv_predictions_lda_5markers.csv")
    frames = {"Test set": test, "Monte Carlo CV": monte, "Nested CV": nested}
    dmr_hits = sorted(run.rglob("ALL_DMRs_complete_dataset_*.csv"))
    dmrs = read_table(dmr_hits[0])
    dmrs = dmrs.rename(columns={"scaffold": "scaffold"})
    cpg = run / "methylation_at_each_cpg" / "cpg_level_dmr_report.tsv"
    if not cpg.exists():
        cpg = run / "cpg_report" / "cpg_level_dmr_report.tsv"
    if not cpg.exists():
        cpg = run / "cpg_level_report" / "cpg_level_dmr_report.tsv"
    made = []
    made.append(plot_confusion(frames, out / "confusion_matrix.png", args.dpi, fnt))
    made.append(plot_roc(frames, out / "roc_curves.png", args.dpi, fnt))
    made.append(plot_probabilities(test, out / "prediction_probabilities_barplot.png", args.dpi, fnt))
    made.append(plot_umap(read_table(args.umap), out / "umap_methylation.png", args.dpi, fnt))
    made.append(plot_effects(details, out / "dmr_barplot.png", args.dpi, fnt))
    made.append(plot_raincloud(matrix, out / "group_methylation_summary.png", args.dpi, fnt))
    made.append(plot_group_markers(matrix, details, out / "group_methylation_markers.png", args.dpi, fnt))
    made.append(plot_heatmap(matrix, details, out / "methylation_heatmap.png", args.dpi, fnt))
    made.append(plot_ridges(matrix, details, out / "ridge_methylation.png", args.dpi, fnt))
    made.append(plot_signature(matrix, details, frames, out / "model_signature.png", args.dpi, fnt, model_dir=model, focus="nested"))
    if frames.get("Monte Carlo CV") is not None:
        made.append(plot_signature(matrix, details, frames, out / "model_signature_monte_carlo.png", args.dpi, fnt, model_dir=model, focus="monte"))
    stability = read_table(reviewer / "marker_stability" / "bootstrap_selection_frequencies.csv")
    made.append(plot_stability_bars(stability, out / "bootstrap_selection_frequencies.png", args.dpi, fnt))
    made.append(plot_stability_scatter(stability, out / "marker_stability.png", args.dpi, fnt))
    made.append(plot_lmm(read_table(reviewer / "preanalytic_qc" / "lmm_analysis_summary.csv"), out / "lmm_associations_summary.png", args.dpi, fnt))
    made.append(plot_manhattan(dmrs, out / "manhattan_plot.png", args.dpi, fnt, "Differentially methylated regions"))
    made.append(plot_cpg_manhattan(read_table(cpg), out / "cpg_manhattan_plot.png", args.dpi, fnt))
    q_cut, hyper, hypo, effect_on = run_cutoffs(run)
    made.append(plot_volcano(dmrs, out / "volcano_plot.png", args.dpi, fnt, q_cut, hyper, hypo, effect_on))
    made.append(plot_cpg_locus(cpg, out / "dmr_cpg_profile.png", 2, args.gtf, args.sheet, args.bed_dir, args.dpi, fnt))
    for path in made:
        print(path)


def _first(parent, pattern):
    hits = sorted(Path(parent).glob(pattern))
    return hits[0] if hits else None


def _child(parent, names):
    parent = Path(parent)
    for name in names:
        path = parent / name
        if path.is_dir():
            return path
    return parent / names[0]


def _named_dir(model, parent, names, old_names):
    model = Path(model)
    if isinstance(names, str):
        names = (names,)
    for name in names:
        path = model / parent / name
        if path.is_dir():
            return path
    return _child(model, old_names)


def _first_dir(model, relatives):
    model = Path(model)
    for rel in relatives:
        path = model / rel
        if path.is_dir():
            return path
    return model / relatives[0]


def _results_dir(model, names, old_names):
    return _named_dir(model, "results", names, old_names)


def _plots_dir(model, names, old_names):
    return _named_dir(model, "plots", names, old_names)


def run_cutoffs(run):
    q_cut, hyper, hypo, enabled = 0.05, 5.0, -5.0, True
    run = Path(run)
    for candidate in (run / "report" / "analysis_settings.txt", run / "analysis_settings.txt"):
        if not candidate.exists():
            continue
        for line in candidate.read_text(errors="replace").splitlines():
            if "Q-value threshold:" in line:
                q_cut = float(line.rsplit(":", 1)[-1].strip())
            elif "Hypermethylation threshold:" in line:
                hyper = float(line.rsplit(":", 1)[-1].replace("%", "").strip())
            elif "Hypomethylation threshold:" in line:
                hypo = float(line.rsplit(":", 1)[-1].replace("%", "").strip())
            elif "Methylation difference filter:" in line and "DISABLED" in line:
                enabled = False
        break
    return q_cut, hyper, hypo, enabled


def _chromosome_key(name):
    text = re.sub(r"(?i)^chr", "", str(name))
    match = re.match(r"(\d+)", text)
    if match:
        return (0, int(match.group(1)), text)
    return (1, 0, text)


def plot_load_overview(folder, dpi, fnt):
    """Redraw the seven load-data overview figures in the selected style."""
    folder = Path(folder)
    sample_files = sorted(folder.glob("*_sample_summary.csv"))
    if not sample_files:
        print("No overview tables in", folder)
        return
    sample_path = sample_files[0]
    prefix = sample_path.name.replace("_sample_summary.csv", "")
    plot_dir = folder / f"{prefix}_plots"
    plot_dir.mkdir(parents=True, exist_ok=True)
    samples = read_table(sample_path)
    samples["group"] = samples["group"].astype(str)
    groups = ordered_groups(samples["group"])
    colours = {group: group_color(group, index) for index, group in enumerate(groups)}
    handles = [mpl.patches.Patch(facecolor=colours[group], edgecolor="none", label=str(group)) for group in groups]

    def raincloud(ycol, ylab, heading, filename):
        fig, ax = plt.subplots(figsize=(6.8, 5.8), dpi=dpi, facecolor=C_BG)
        fig.subplots_adjust(left=0.16, right=0.97, top=0.84, bottom=0.16)
        title(fig, fnt, heading, y=0.97)
        rng = np.random.default_rng(3)
        series = []
        y_hi = -np.inf
        y_lo = np.inf
        kde_lo = np.inf
        kde_hi = -np.inf
        for i, group in enumerate(groups):
            vals = samples.loc[samples["group"] == group, ycol].to_numpy(dtype=float)
            vals = vals[np.isfinite(vals)]
            series.append(vals)
            if vals.size == 0:
                continue
            col, fill = colours[group], group_fill(group, i)
            span = max(float(np.ptp(vals)), 1.0)
            grid = np.linspace(float(vals.min()) - 0.35 * span, float(vals.max()) + 0.35 * span, 180)
            dens = kde_curve(vals, grid)
            if dens.max() > 0:
                shown = dens >= 0.05 * dens.max()
                dens = np.where(shown, 0.34 * dens / dens.max(), 0.0)
                ax.fill_betweenx(grid, i - dens, i + dens, facecolor=fill, edgecolor=col, lw=1.15, zorder=2)
                if shown.any():
                    kde_lo = min(kde_lo, float(grid[shown].min()))
                    kde_hi = max(kde_hi, float(grid[shown].max()))
            jitter = rng.uniform(-0.06, 0.06, len(vals))
            ax.scatter(i + jitter, vals, s=38, color=col, edgecolor="white", linewidth=0.5, zorder=3)
            mean = float(np.mean(vals))
            sem = float(np.std(vals, ddof=1) / np.sqrt(len(vals))) if len(vals) > 1 else 0.0
            ax.plot([i, i], [mean - 1.96 * sem, mean + 1.96 * sem], color=col, lw=1.4, zorder=4, solid_capstyle="round")
            ax.scatter([i], [mean], s=54, marker="D", color=col, edgecolor="white", linewidth=0.7, zorder=5)
            y_hi = max(y_hi, float(np.max(vals)))
            y_lo = min(y_lo, float(np.min(vals)))
        pairs = []
        kw_note = None
        if len(series) >= 2 and all(len(s) > 0 for s in series):
            kw_p = float(kruskal(*series).pvalue)
            kw_note = f"Kruskal–Wallis P = {kw_p:.3g}"
            raw = []
            which = []
            for a in range(len(series)):
                for b in range(a + 1, len(series)):
                    raw.append(float(mannwhitneyu(series[a], series[b], alternative="two-sided").pvalue))
                    which.append((a, b))
            fdr = _bh(raw)
            span = max(y_hi - y_lo, 1.0)
            level = 0
            for (a, b), q in zip(which, fdr):
                if q >= 0.05:
                    continue
                yb = y_hi + (0.16 + 0.22 * level) * span
                ax.plot([a, a, b, b], [yb - 0.04 * span, yb, yb, yb - 0.04 * span], color=C_INK, lw=0.9)
                ax.text(
                    (a + b) / 2, yb + 0.015 * span, f"FDR = {q:.3f}",
                    fontproperties=fnt["sans"], fontsize=8.0, ha="center", va="bottom", color=C_INK,
                )
                level += 1
                pairs.append(yb + 0.08 * span)
        head = max(pairs) if pairs else y_hi
        if np.isfinite(kde_hi):
            head = max(head, kde_hi)
            y_lo = min(y_lo, kde_lo)
        pad = max(head - y_lo, 1.0)
        ax.set_ylim(y_lo - 0.12 * pad, head + 0.18 * pad)
        ax.set_xlim(-0.65, max(len(groups) - 0.35, 0.65))
        ax.set_xticks(range(len(groups)))
        ax.set_xticklabels(
            [f"{group}\n(n = {len(series[i])})" for i, group in enumerate(groups)],
            fontproperties=fnt["sans"],
        )
        ax.set_ylabel(ylab, fontproperties=fnt["sans_b"])
        if kw_note:
            ax.text(
                1.0, 1.04, kw_note, transform=ax.transAxes, ha="right", va="bottom",
                fontproperties=fnt["sans"], fontsize=9, color=C_MUTED, clip_on=False,
            )
        style_ax(ax, fnt)
        ax.tick_params(length=0)
        save_fig(fig, plot_dir / filename, dpi)

    raincloud("mean_meth_pct", "Methylation (%)", "Mean methylation per sample", "mean_methylation.png")
    raincloud("median_coverage", "Median coverage", "Median coverage per sample", "median_coverage.png")
    raincloud("n_sites", "CpG sites", "CpG sites kept per sample", "sites_loaded.png")

    fig, ax = plt.subplots(figsize=(7.2, 5.6), dpi=dpi, facecolor=C_BG)
    fig.subplots_adjust(left=0.14, right=0.88, top=0.86, bottom=0.16)
    title(fig, fnt, "Coverage and methylation")
    x_cov = samples["median_coverage"].to_numpy(dtype=float)
    y_meth = samples["mean_meth_pct"].to_numpy(dtype=float)
    ok = np.isfinite(x_cov) & np.isfinite(y_meth)
    _counts, _xe, _ye, image = ax.hist2d(x_cov[ok], y_meth[ok], bins=5, cmap="Blues")
    colourbar = fig.colorbar(image, ax=ax, pad=0.02, fraction=0.046)
    colourbar.set_label("Samples", fontproperties=fnt["sans"])
    colourbar.ax.yaxis.label.set_size(9)
    for tick in colourbar.ax.get_yticklabels():
        tick.set_fontproperties(fnt["tick"])
    ax.set_xlabel("Median coverage", fontproperties=fnt["sans_b"])
    ax.set_ylabel("Mean methylation (%)", fontproperties=fnt["sans_b"])
    style_ax(ax, fnt)
    save_fig(fig, plot_dir / "coverage_vs_methylation.png", dpi)

    chr_path = folder / f"{prefix}_chromosome_summary.csv"
    if chr_path.exists():
        chrom = read_table(chr_path)
        chrom["chr"] = chrom["chr"].astype(str)
        chrom["group"] = chrom["group"].astype(str)
        totals = chrom.groupby("chr", as_index=False)["n_sites"].sum().sort_values("n_sites", ascending=False)
        keep = totals["chr"].tolist()
        if len(keep) > 40:
            keep = keep[:12]
        keep = sorted(keep, key=_chromosome_key)
        per = chrom[chrom["chr"].isin(keep)].copy()

        def chromosome_ridges(column, xlab, heading, filename):
            fig, ax = plt.subplots(figsize=(7.8, 0.72 * len(keep) + 1.8), dpi=dpi, facecolor=C_BG)
            fig.subplots_adjust(left=0.14, right=0.96, top=0.88, bottom=0.14)
            title(fig, fnt, heading)
            values = per[column].to_numpy(dtype=float)
            values = values[np.isfinite(values)]
            x_lo = float(np.nanpercentile(values, 2))
            x_hi = float(np.nanpercentile(values, 98))
            span = max(x_hi - x_lo, 1.0)
            x_lo -= 0.28 * span
            x_hi += 0.18 * span
            grid = np.linspace(x_lo, x_hi, 200)
            ax.set_xlim(x_lo, x_hi)
            ax.set_ylim(-0.2, len(keep) - 0.02)
            for row, chrom_name in enumerate(reversed(keep)):
                base = float(row)
                ax.axhline(base, color="#E2E2DE", lw=0.6, zorder=1)
                for group in groups:
                    vals = per.loc[(per["chr"] == chrom_name) & (per["group"] == group), column].to_numpy(dtype=float)
                    vals = vals[np.isfinite(vals)]
                    if vals.size == 0:
                        continue
                    dens = kde_curve(vals, grid)
                    col = colours[group]
                    if dens.max() > 0:
                        dens = 0.82 * dens / dens.max()
                        ax.fill_between(grid, base, base + dens, color=col, alpha=0.28, lw=0, zorder=2)
                        ax.plot(grid, base + dens, color=col, lw=1.25, zorder=3)
                    med = float(np.nanmedian(vals))
                    ax.plot([med, med], [base, base + 0.16], color=col, lw=1.5, zorder=4)
            ax.set_yticks(np.arange(len(keep)) + 0.32)
            ax.set_yticklabels(list(reversed(keep)), fontproperties=fnt["tick"])
            ax.set_xlabel(xlab, fontproperties=fnt["sans_b"])
            ax.set_ylabel("Chromosome", fontproperties=fnt["sans_b"])
            style_ax(ax, fnt)
            legend(fig, handles, ncol=min(4, len(groups)))
            save_fig(fig, plot_dir / filename, dpi)

        chromosome_ridges("mean_meth_pct", "Methylation (%)", "Methylation by chromosome", "chromosome_methylation.png")
        chromosome_ridges("median_coverage", "Median coverage", "Coverage by chromosome", "chromosome_coverage.png")

    hist_path = folder / f"{prefix}_methylation_hist.csv"
    if hist_path.exists():
        hist = read_table(hist_path)
        hist["group"] = hist["group"].astype(str)
        fig, ax = plt.subplots(figsize=(7.8, 5.3), dpi=dpi, facecolor=C_BG)
        fig.subplots_adjust(left=0.14, right=0.97, top=0.86, bottom=0.16)
        title(fig, fnt, "Methylation across CpG sites")

        def _smooth_counts(values, sigma=2.4):
            values = np.asarray(values, dtype=float)
            radius = int(3 * sigma)
            x = np.arange(-radius, radius + 1)
            kernel = np.exp(-0.5 * (x / sigma) ** 2)
            kernel /= kernel.sum()
            return np.convolve(values, kernel, mode="same")

        if "sample" in hist.columns:
            for group in groups:
                part = hist[hist["group"] == group]
                curves = []
                for _, sub in part.groupby("sample"):
                    sub = sub.sort_values("methylation_pct")
                    ys = _smooth_counts(sub["n_sites"].to_numpy(dtype=float))
                    curves.append(ys)
                    ax.plot(sub["methylation_pct"], ys, color=colours[group], lw=0.7, alpha=0.18, zorder=2)
                if curves:
                    mean = np.mean(np.vstack(curves), axis=0)
                    xs = np.arange(len(mean))
                    ax.fill_between(xs, 0, mean, color=colours[group], alpha=0.16, lw=0, zorder=1)
                    ax.plot(xs, mean, color=colours[group], lw=1.8, zorder=3)
        else:
            agg = hist.groupby(["group", "methylation_pct"], as_index=False)["n_sites"].sum()
            for group in groups:
                part = agg[agg["group"] == group].sort_values("methylation_pct")
                ax.fill_between(part["methylation_pct"], 0, part["n_sites"], color=colours[group], alpha=0.2, lw=0)
                ax.plot(part["methylation_pct"], part["n_sites"], color=colours[group], lw=1.7)
        ax.set_xlabel("Methylation (%)", fontproperties=fnt["sans_b"])
        ax.set_ylabel("CpG sites", fontproperties=fnt["sans_b"])
        style_ax(ax, fnt, box=False)
        legend(fig, handles, ncol=min(4, len(groups)))
        save_fig(fig, plot_dir / "methylation_histogram.png", dpi)
    print("Refreshed overview", plot_dir)


def refresh_outputs(args):
    """Redraw the PNG files a finished run already knows about."""
    apply_look(
        getattr(args, "plot_style", "nature"),
        getattr(args, "palette", "methylsense"),
        getattr(args, "groups", ""),
        getattr(args, "group_colors", ""),
    )
    fnt = fonts()
    run = Path(args.run)
    dpi = args.dpi
    if args.only == "overview":
        plot_load_overview(run, dpi, fnt)
        return
    if args.only != "reviewer":
        dmr_files = sorted(set(run.rglob("ALL_DMRs_complete_dataset_*.csv")))
        if args.only == "all":
            for one_dmr in dmr_files:
                dmrs = read_table(one_dmr)
                if one_dmr.parent.name in ("tables", "results"):
                    dest_dir = one_dmr.parent.parent / "plots"
                else:
                    dest_dir = one_dmr.parent
                dest_dir.mkdir(parents=True, exist_ok=True)
                plot_manhattan(dmrs, dest_dir / "all_dmrs_manhattan.png", dpi, fnt, "Differentially methylated regions")
    if args.only == "all":
        cpg = run / "methylation_at_each_cpg" / "cpg_level_dmr_report.tsv"
        if not cpg.exists():
            cpg = run / "cpg_report" / "cpg_level_dmr_report.tsv"
        if not cpg.exists():
            cpg = run / "cpg_level_report" / "cpg_level_dmr_report.tsv"
        if cpg.exists():
            plot_cpg_manhattan(read_table(cpg), cpg.parent / "cpg_manhattan_plot.png", dpi, fnt)
            if args.sheet and args.bed_dir:
                table = read_table(cpg)
                for number in list(sorted(table["dmr_number"].unique()))[: args.cpg_top]:
                    folder = cpg.parent / "dmr_cpg_plots"
                    existing = sorted(folder.glob(f"DMR_{int(number):03d}_*_cpg_profile.png"))
                    dest = existing[0] if existing else folder / f"DMR_{int(number):03d}_cpg_profile.png"
                    plot_cpg_locus(cpg, dest, int(number), args.gtf, args.sheet, args.bed_dir, dpi, fnt)
        seen = set()
        marker_dirs = []
        for pattern in (
            "*/*/*/windows_in_this_model/tables",
            "*/*/*/results/marker_window_coordinates",
            "*/*/*/results/markers",
            "*/*/*/marker_results",
            "*/*/*/regions",
            "*/*/*/markers",
        ):
            for markers in sorted(run.glob(pattern)):
                if markers in seen or not (markers / "dmr_details_with_coordinates.csv").exists():
                    continue
                seen.add(markers)
                marker_dirs.append(markers)
        for markers in marker_dirs:
            if markers.parent.name == "windows_in_this_model":
                model = markers.parent.parent
                plot_home = model / "windows_in_this_model" / "plots"
            elif markers.parent.name == "results":
                model = markers.parent.parent
                if markers.name == "marker_window_coordinates":
                    plot_home = model / "plots" / "marker_window_methylation"
                else:
                    plot_home = model / "plots" / markers.name
            else:
                model = markers.parent
                plot_home = markers
            plot_home.mkdir(parents=True, exist_ok=True)
            matrix_file = _first(markers, "methylation_heatmap_*_DATA.csv")
            detail_file = markers / "dmr_details_with_coordinates.csv"
            if matrix_file is None or not detail_file.exists():
                continue
            matrix = read_table(matrix_file)
            details = read_table(detail_file)
            n_markers = model.name.replace("markers_", "")
            plot_effects(details, plot_home / f"dmr_barplot_{n_markers}markers.png", dpi, fnt)
            plot_raincloud(matrix, plot_home / f"group_methylation_summary_{n_markers}markers.png", dpi, fnt)
            plot_group_markers(matrix, details, plot_home / f"group_methylation_markers_{n_markers}markers.png", dpi, fnt)
            plot_heatmap(matrix, details, plot_home / f"methylation_heatmap_{n_markers}markers.png", dpi, fnt)
            held = _first_dir(model, (
                "predictions/tables",
                "results/predictions_for_animals_kept_out_of_training",
                "results/animals_kept_out_of_training",
                "results/test",
                "test_results",
                "held_out",
                "test_set",
            ))
            held_plots = _first_dir(model, (
                "predictions/plots",
                "plots/predictions_for_animals_kept_out_of_training",
                "plots/animals_kept_out_of_training",
                "plots/test",
                "test_results",
                "held_out",
                "test_set",
            ))
            if markers.parent.name in ("windows_in_this_model", "results"):
                held_plots.mkdir(parents=True, exist_ok=True)
            cv_dir = _first_dir(model, (
                "repeated_splits/tables",
                "results/repeated_cross_validation",
                "results/cross_validation",
                "cv_results",
                "cross_validation",
            ))
            frames = {}
            test_file = held / "predictions.csv"
            cv_file = _first(cv_dir, "cv_predictions_*.csv")
            nested_file = _first(cv_dir, "nested_cv_predictions_*.csv")
            if test_file.exists():
                frames["Test set"] = read_table(test_file)
            if cv_file is not None:
                frames["Monte Carlo CV"] = read_table(cv_file)
            if nested_file is not None:
                frames["Nested CV"] = read_table(nested_file)
            if frames:
                try:
                    plot_confusion(frames, held_plots / "confusion_matrix_panels.png", dpi, fnt)
                    plot_roc(frames, held_plots / "roc_curves_multiclass.png", dpi, fnt)
                except Exception as exc:
                    print("Skipped curves for", model.name, exc)
                if "Test set" in frames:
                    plot_probabilities(frames["Test set"], held_plots / "prediction_probabilities_barplot.png", dpi, fnt)
                plot_signature(matrix, details, frames, plot_home / "model_signature.png", dpi, fnt, model_dir=model, focus="nested")
                if frames.get("Monte Carlo CV") is not None:
                    plot_signature(matrix, details, frames, plot_home / "model_signature_monte_carlo.png", dpi, fnt, model_dir=model, focus="monte")
                plot_ridges(matrix, details, plot_home / "ridge_methylation.png", dpi, fnt)
            print("Refreshed", model)
    if args.reviewer:
        reviewer = Path(args.reviewer)
        stability = reviewer / "marker_stability" / "bootstrap_selection_frequencies.csv"
        if stability.exists():
            table = read_table(stability)
            plot_stability_bars(table, reviewer / "marker_stability" / "bootstrap_selection_frequencies.png", dpi, fnt)
            plot_stability_scatter(table, reviewer / "marker_stability" / "effect_size_vs_stability.png", dpi, fnt)
        lmm = reviewer / "preanalytic_qc" / "lmm_analysis_summary.csv"
        if lmm.exists():
            plot_lmm(read_table(lmm), reviewer / "preanalytic_qc" / "lmm_associations_summary.png", dpi, fnt)
        figures = reviewer / "figures"
        if figures.exists():
            for src in (
                reviewer / "marker_stability" / "bootstrap_selection_frequencies.png",
                reviewer / "marker_stability" / "effect_size_vs_stability.png",
                reviewer / "preanalytic_qc" / "lmm_associations_summary.png",
            ):
                if src.exists():
                    (figures / src.name).write_bytes(src.read_bytes())
        batch = reviewer / "batch_effects"
        umap_csv = batch / "umap_coordinates.csv"
        if umap_csv.exists():
            plot_umap(read_table(umap_csv), batch / "umap_METHYLATION_ONLY.png", dpi, fnt)
        pca_csv = batch / "pca_coordinates.csv"
        if pca_csv.exists():
            scores = read_table(pca_csv)
            xlab = "PC1"
            ylab = "PC2"
            if "var_pc1" in scores.columns:
                xlab = f"PC1 ({float(scores['var_pc1'].iloc[0]):.1f}%)"
                ylab = f"PC2 ({float(scores['var_pc2'].iloc[0]):.1f}%)"
            plot_embedding(
                scores["PC1"].to_numpy(dtype=float),
                scores["PC2"].to_numpy(dtype=float),
                scores["Group"],
                xlab, ylab,
                batch / "pca_METHYLATION_ONLY.png",
                dpi, fnt, "PCA of the marker panel",
            )
        print("Refreshed", reviewer)


def main():
    parser = argparse.ArgumentParser(description="MethylSense publication figures")
    sub = parser.add_subparsers(dest="cmd", required=True)
    gallery = sub.add_parser("gallery")
    gallery.add_argument("--run", required=True)
    gallery.add_argument("--model", required=True)
    gallery.add_argument("--reviewer", required=True)
    gallery.add_argument("--sheet", required=True)
    gallery.add_argument("--bed-dir", required=True)
    gallery.add_argument("--gtf", required=True)
    gallery.add_argument("--umap", required=True)
    gallery.add_argument("--out", required=True)
    gallery.add_argument("--dpi", type=int, default=220)
    gallery.add_argument("--plot-style", default="nature")
    gallery.add_argument("--palette", default="methylsense")
    gallery.add_argument("--groups", default="")
    gallery.add_argument("--group-colors", default="")
    refresh = sub.add_parser("refresh")
    refresh.add_argument("--run", required=True)
    refresh.add_argument("--sheet", default="")
    refresh.add_argument("--bed-dir", default="")
    refresh.add_argument("--gtf", default="")
    refresh.add_argument("--overview", default="")
    refresh.add_argument("--reviewer", default="")
    refresh.add_argument("--only", default="all", choices=["all", "overview", "reviewer"])
    refresh.add_argument("--dpi", type=int, default=300)
    refresh.add_argument("--cpg-top", type=int, default=20)
    refresh.add_argument("--plot-style", default="nature")
    refresh.add_argument("--palette", default="methylsense")
    refresh.add_argument("--groups", default="")
    refresh.add_argument("--group-colors", default="")
    args = parser.parse_args()
    if args.cmd == "gallery":
        build_gallery(args)
    elif args.cmd == "refresh":
        refresh_outputs(args)


if __name__ == "__main__":
    main()
