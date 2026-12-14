"""Publication figure summarising the STAPLE osteosarcoma Xenium report.

One patient, six Xenium sections: four collected before radiotherapy (T0 x2, T1, T2)
and two after (T3 x2). Panels follow the main findings of the STAPLE report
(llms-full.txt):

  a  Spatial cell-type maps of all six sections                 (<sample>/staple.h5ad)
  b  Cell-type composition per section, incl. unassigned cells   (<sample>/staple.h5ad)
  c  Tumor neighbourhood (ALR vs self-neighbours), pre vs post   (reports/neighbors_by_radiotherapy.csv)
  d  Genes with higher spatial autocorrelation (Moran's I) post  (reports/Moran_I_by_radiotherapy.csv)
  e  Ligand-receptor interaction scores with Tumor, pre vs post  (reports/squidpy_ligrec_by_radiotherapy.csv)
  f  Number of DE genes (post vs pre) per cell type              (reports/deseq2_by_radiotherapy_*.csv)
  g  DE genes shared across cell types (log2FC heatmap)          (reports/deseq2_by_radiotherapy_*.csv)

All inputs are read from the directory containing this script (or --data_dir).

Usage
  ~/envs/scverse/bin/python make_figure.py [--data_dir .] [--out figure_staple_osteosarc.pdf]
"""
import argparse
import glob
import os
import re

import anndata as ad
import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

matplotlib.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "Arial", "font.size": 6,
    "axes.titlesize": 6.5, "axes.labelsize": 6,
    "xtick.labelsize": 5.5, "ytick.labelsize": 5.5, "legend.fontsize": 5.5,
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2, "ytick.major.size": 2,
    "axes.spines.top": False, "axes.spines.right": False,
})

SAMPLES = ["T0-0078011", "T0-0078018", "T1-0102917", "T2-0102913", "T3-0103076", "T3-0103350"]
POST = {"T3-0103076", "T3-0103350"}
PRE_COL, POST_COL = "#4C72B0", "#C44E52"
UNASSIGNED = "NA"
UNASSIGNED_COL = "#D9D9D9"

# Cell types grouped by lineage; colours are shades within each lineage.
CELL_TYPES = [
    ("Tumor", "#B2182B"),
    ("Endothelial cells", "#8C510A"),
    ("Osteoclasts", "#DFC27D"),
    ("Macrophages", "#E66101"),
    ("Macrophages perivascular", "#FDB863"),
    ("Monocytes classical", "#F4A6C6"),
    ("Monocytes non classical", "#C51B7D"),
    ("Neutrophils", "#7B3294"),
    ("cDCs", "#C2A5CF"),
    ("pDCs", "#9970AB"),
    ("T Cells CD8", "#2166AC"),
    ("T Cells CD4", "#67A9CF"),
    ("NK cells", "#1B9E77"),
    ("B cells", "#66C2A5"),
    ("Mito", "#636363"),
    ("Ribo", "#A6A6A6"),
]
COLORS = dict(CELL_TYPES)
COLORS[UNASSIGNED] = UNASSIGNED_COL
ORDER = [c for c, _ in CELL_TYPES]


def sample_label(s):
    tp, sid = s.split("-")
    return f"{tp} {sid}"


def is_post(s):
    return s in POST


def panel_label(ax, letter, title=None, x=-0.12, y=1.06):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=9, fontweight="bold",
            va="bottom", ha="left")
    if title:
        ax.text(x + 0.06, y + 0.005, title, transform=ax.transAxes, fontsize=6.5,
                va="bottom", ha="left")


def stars(p):
    return "***" if p <= 0.001 else "**" if p <= 0.01 else "*" if p <= 0.05 else ""


# ----------------------------------------------------------------------------- loading
def load_samples(data_dir):
    out = {}
    for s in SAMPLES:
        a = ad.read_h5ad(os.path.join(data_dir, s, "staple.h5ad"), backed="r")
        ct = a.obs["cell_type"].astype(str).replace({"nan": UNASSIGNED}).values
        out[s] = pd.DataFrame({"x": a.obsm["spatial"][:, 0], "y": a.obsm["spatial"][:, 1],
                               "cell_type": ct})
        a.file.close()
    return out


def load_deseq(reports):
    res = {}
    for f in sorted(glob.glob(os.path.join(reports, "deseq2_by_radiotherapy_*.csv"))):
        ct = re.sub(r"^deseq2_by_radiotherapy_|\.csv$", "", os.path.basename(f))
        d = pd.read_csv(f, index_col=0)
        res[ct] = d[d["padj"] <= 0.05]
    return res


def pre_post_values(row):
    pre = [row[s] for s in SAMPLES if not is_post(s)]
    post = [row[s] for s in SAMPLES if is_post(s)]
    return np.array(pre, float), np.array(post, float)


# ----------------------------------------------------------------------------- panels
def panel_spatial(ax, df, title, scalebar_um=1000):
    na = df[df.cell_type == UNASSIGNED]
    asg = df[df.cell_type != UNASSIGNED]
    s = 0.25 if len(df) < 60000 else 0.04
    ax.scatter(na.x, na.y, s=s, c=UNASSIGNED_COL, lw=0, rasterized=True)
    ax.scatter(asg.x, asg.y, s=s, c=asg.cell_type.map(COLORS).values, lw=0, rasterized=True)
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.axis("off")
    ax.set_title(title, pad=2, color=POST_COL if "post" in title else PRE_COL)
    x0, x1 = df.x.min(), df.x.max()
    y1 = df.y.max()
    span = x1 - x0
    bar = scalebar_um if span > 2.5 * scalebar_um else scalebar_um / 2
    ax.plot([x1 - bar, x1], [y1 + 0.04 * span] * 2, color="k", lw=1.2, solid_capstyle="butt")
    ax.text(x1 - bar / 2, y1 + 0.07 * span, f"{bar / 1000:g} mm", ha="center", va="top",
            fontsize=5)


def panel_composition(ax, data):
    comp = pd.DataFrame({s: data[s].cell_type.value_counts() for s in SAMPLES}).fillna(0)
    frac = comp / comp.sum()
    bottom = np.zeros(len(SAMPLES))
    x = np.arange(len(SAMPLES))
    for ct in ORDER + [UNASSIGNED]:
        if ct not in frac.index:
            continue
        v = frac.loc[ct, SAMPLES].values
        ax.bar(x, v, bottom=bottom, color=COLORS[ct], width=0.8, lw=0)
        bottom += v
    ax.set_xticks(x)
    ax.set_xticklabels([sample_label(s) for s in SAMPLES], rotation=45, ha="right")
    for t, s in zip(ax.get_xticklabels(), SAMPLES):
        t.set_color(POST_COL if is_post(s) else PRE_COL)
    ax.set_ylabel("Fraction of cells")
    ax.set_ylim(0, 1.0)
    ax.set_xlim(-0.6, len(SAMPLES) - 0.4)
    for xi, s in zip(x, SAMPLES):
        ax.text(xi, 1.01, f"{int(comp[s].sum() / 1000)}k", ha="center", va="bottom", fontsize=4.8)
    ax.axvline(3.5, color="k", lw=0.5, ls=":")
    return comp


def strip_pre_post(ax, labels, pre_list, post_list, pvals_adj, ylabel, horizontal=False,
                   annotate_p=True):
    """Pre (n=4) vs post (n=2) per feature: dots per sample + group means."""
    rng = np.random.default_rng(0)
    for i, (pre, post) in enumerate(zip(pre_list, post_list)):
        for vals, off, col in ((pre, -0.17, PRE_COL), (post, 0.17, POST_COL)):
            pos = i + off + rng.uniform(-0.05, 0.05, len(vals))
            if horizontal:
                ax.scatter(vals, pos, s=7, color=col, lw=0, alpha=0.9, zorder=3)
                ax.plot([vals.mean()] * 2, [i + off - 0.13, i + off + 0.13], color=col, lw=1)
            else:
                ax.scatter(pos, vals, s=7, color=col, lw=0, alpha=0.9, zorder=3)
                ax.plot([i + off - 0.13, i + off + 0.13], [vals.mean()] * 2, color=col, lw=1)
    n = len(labels)
    if horizontal:
        ax.set_yticks(range(n))
        ax.set_yticklabels(labels)
        ax.set_ylim(n - 0.5, -0.5)
        ax.set_xlabel(ylabel)
    else:
        ax.set_xticks(range(n))
        ax.set_xticklabels(labels, rotation=55, ha="right")
        ax.set_xlim(-0.6, n - 0.4)
        ax.set_ylabel(ylabel)
    if annotate_p:
        for i, p in enumerate(pvals_adj):
            txt = stars(p) if p <= 0.05 else f"{p:.2f}"
            if horizontal:
                ax.text(1.01, i, txt, transform=ax.get_yaxis_transform(), va="center",
                        ha="left", fontsize=4.8)
            else:
                ax.text(i, 1.0, txt, transform=ax.get_xaxis_transform(), ha="center",
                        va="bottom", fontsize=4.8 if p > 0.05 else 6)


def panel_neighbors(ax, reports, n=10):
    d = pd.read_csv(os.path.join(reports, "neighbors_by_radiotherapy.csv"))
    d = d[d.cell_type == "Tumor"].copy()
    d["neighbor"] = d["neighbor"].fillna("Unassigned")
    d = d.sort_values("pval").head(n)
    pre, post = zip(*[pre_post_values(r) for _, r in d.iterrows()])
    strip_pre_post(ax, list(d.neighbor), pre, post, d.pval_adj.values,
                   "Tumor neighbour share (ALR vs. Tumor)", horizontal=True)
    return d


def panel_moran(ax, reports):
    d = pd.read_csv(os.path.join(reports, "Moran_I_by_radiotherapy.csv"), index_col=0)
    d.index = d.index.str.rstrip("*")
    d = d[d.pval_adj <= 0.05].sort_values("pval")
    pre, post = zip(*[pre_post_values(r) for _, r in d.iterrows()])
    strip_pre_post(ax, list(d.index), pre, post, d.pval_adj.values, "Moran's I")
    ax.set_ylim(bottom=0)
    return d


def panel_ligrec(ax, reports, n=10):
    d = pd.read_csv(os.path.join(reports, "squidpy_ligrec_by_radiotherapy.csv"), index_col=0)
    d.index = d.index.str.rstrip("*")
    d = d.dropna(subset=SAMPLES)
    # symmetric entries (L-R-A-B and R-L-B-A) carry identical scores; keep one
    d = d.loc[~d[SAMPLES].round(10).duplicated()].sort_values("pval").head(n)

    def fmt(name):
        lig, rec, src, tgt = name.split("-", 3) if name.count("-") == 3 else (name, "", "", "")
        return f"{lig}→{rec} · {src}→{tgt}"

    pre, post = zip(*[pre_post_values(r) for _, r in d.iterrows()])
    strip_pre_post(ax, [fmt(i) for i in d.index], pre, post, d.pval_adj.values,
                   "Interaction score (mean expression)", horizontal=True)
    return d


def panel_de_counts(ax, de):
    rows = []
    for ct, d in de.items():
        rows.append((ct, int((d.log2FoldChange > 0).sum()), int((d.log2FoldChange < 0).sum())))
    c = pd.DataFrame(rows, columns=["cell_type", "up", "down"])
    c["tot"] = c.up + c.down
    c = c.sort_values("tot", ascending=True)
    y = np.arange(len(c))
    ax.barh(y, c.up, color=POST_COL, height=0.7, lw=0, label="Higher post")
    ax.barh(y, -c.down, color=PRE_COL, height=0.7, lw=0, label="Higher pre")
    ax.set_yticks(y)
    ax.set_yticklabels(c.cell_type)
    ax.axvline(0, color="k", lw=0.5)
    lim = max(c.up.max(), c.down.max()) * 1.15
    ax.set_xlim(-lim, lim)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{abs(int(v))}"))
    ax.set_xlabel("DE genes (padj ≤ 0.05)")
    ax.legend(frameon=False, loc="lower right", handlelength=0.8, borderaxespad=0)
    return c


def panel_de_heatmap(ax, cax, de, min_types=4, max_genes=32):
    lfc = pd.DataFrame({ct: d.log2FoldChange for ct, d in de.items()})
    n_sig = lfc.notna().sum(axis=1)
    genes = n_sig[n_sig >= min_types].index
    lfc = lfc.loc[genes]
    order = lfc.notna().sum(axis=1).sort_values(ascending=False).index[:max_genes]
    lfc = lfc.loc[order]
    # rows: up genes first, then down; within by number of cell types
    sign = np.sign(lfc.mean(axis=1))
    lfc = lfc.assign(_s=-sign, _n=-lfc.notna().sum(axis=1)).sort_values(["_s", "_n"]) \
        .drop(columns=["_s", "_n"])
    cts = [c for c in ORDER if c in lfc.columns]
    lfc = lfc[cts].T  # cell types x genes
    lfc = lfc[lfc.notna().any(axis=1)]
    m = np.ma.masked_invalid(lfc.values)
    vmax = 6
    cmap = matplotlib.colormaps["RdBu_r"].copy()
    cmap.set_bad("#F2F2F2")
    im = ax.imshow(np.clip(m, -vmax, vmax), cmap=cmap, norm=TwoSlopeNorm(0, -vmax, vmax),
                   aspect="auto", interpolation="nearest")
    ax.set_xticks(range(lfc.shape[1]))
    ax.set_xticklabels(lfc.columns, rotation=90, fontsize=5)
    ax.set_yticks(range(lfc.shape[0]))
    ax.set_yticklabels(lfc.index)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks(np.arange(-0.5, lfc.shape[1]), minor=True)
    ax.set_yticks(np.arange(-0.5, lfc.shape[0]), minor=True)
    ax.grid(which="minor", color="white", lw=0.5)
    ax.tick_params(which="minor", length=0)
    cb = plt.colorbar(im, cax=cax, orientation="vertical")
    cb.set_label("log2FC (post vs. pre)", fontsize=5.5)
    cb.ax.tick_params(labelsize=5, width=0.4, length=1.5)
    cb.outline.set_linewidth(0.4)
    return lfc


# ----------------------------------------------------------------------------- figure
def fig_label(fig, x, y, letter, title=None):
    fig.text(x, y, letter, fontsize=9, fontweight="bold", va="baseline", ha="left")
    if title:
        fig.text(x + 0.022, y, title, fontsize=6.5, va="baseline", ha="left")


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data_dir", default=here)
    p.add_argument("--out", default=os.path.join(here, "figure_staple_osteosarc.pdf"))
    p.add_argument("--dpi", type=int, default=600)
    args = p.parse_args()
    reports = os.path.join(args.data_dir, "reports")

    data = load_samples(args.data_dir)
    de = load_deseq(reports)

    fig = plt.figure(figsize=(7.2, 9.6))  # 183 mm double-column width
    pre_post_handles = [
        Line2D([], [], marker="o", ls="", ms=3, mew=0, color=PRE_COL, label="pre-RT (n=4)"),
        Line2D([], [], marker="o", ls="", ms=3, mew=0, color=POST_COL, label="post-RT (n=2)")]

    # a: spatial maps + legend (axes tops aligned)
    fig_label(fig, 0.01, 0.978, "a", "STAPLE cell-type maps of six Xenium sections (one patient)")
    w, gap, x0 = 0.122, 0.012, 0.02
    for i, s in enumerate(SAMPLES):
        ax = fig.add_axes([x0 + i * (w + gap), 0.775, w, 0.175])
        ax.set_anchor("N")
        panel_spatial(ax, data[s], "")
        fig.text(x0 + i * (w + gap) + w / 2, 0.955,
                 f"{sample_label(s)} · {'post' if is_post(s) else 'pre'}-RT",
                 ha="center", va="bottom", fontsize=6,
                 color=POST_COL if is_post(s) else PRE_COL)
    handles = [Line2D([], [], marker="o", ls="", ms=3.5, mew=0, color=COLORS[c], label=c)
               for c in ORDER] + [Line2D([], [], marker="o", ls="", ms=3.5, mew=0,
                                         color=UNASSIGNED_COL, label="Unassigned")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.822, 0.955), frameon=False,
               handletextpad=0.1, labelspacing=0.22, borderaxespad=0, fontsize=5.2)

    # b: composition
    ax = fig.add_axes([0.065, 0.585, 0.28, 0.15])
    comp = panel_composition(ax, data)
    fig_label(fig, 0.01, 0.75, "b", "Cell-type composition")

    # c: tumor neighbourhood
    ax = fig.add_axes([0.54, 0.555, 0.39, 0.18])
    nb = panel_neighbors(ax, reports)
    fig_label(fig, 0.40, 0.75, "c", "Tumor neighbourhood, post vs. pre (t-test; BH-adjusted p)")
    ax.legend(handles=pre_post_handles, frameon=False, ncol=2, loc="lower left",
              bbox_to_anchor=(0.0, 1.0), handletextpad=0.1, borderaxespad=0.1, columnspacing=1)

    # d: Moran's I
    ax = fig.add_axes([0.065, 0.36, 0.36, 0.135])
    mo = panel_moran(ax, reports)
    fig_label(fig, 0.01, 0.515, "d",
              f"Spatial autocorrelation (Moran's I): {len(mo)} genes with padj ≤ 0.05")
    ax.legend(handles=pre_post_handles, frameon=False, loc="upper left", handletextpad=0.1,
              borderaxespad=0.2)

    # e: ligand-receptor
    ax = fig.add_axes([0.70, 0.36, 0.235, 0.135])
    lr = panel_ligrec(ax, reports)
    fig_label(fig, 0.46, 0.515, "e", "Ligand–receptor scores with Tumor (top 10 by p)")

    # f: DE counts
    ax = fig.add_axes([0.13, 0.07, 0.17, 0.165])
    cnt = panel_de_counts(ax, de)
    fig_label(fig, 0.01, 0.255, "f", "Pseudobulk DESeq2, post vs. pre")

    # g: shared DE genes
    ax = fig.add_axes([0.445, 0.085, 0.49, 0.15])
    hm = panel_de_heatmap(ax, fig.add_axes([0.945, 0.12, 0.01, 0.1]), de)
    fig_label(fig, 0.33, 0.255, "g", "DE genes shared by ≥ 4 cell types (log2FC; grey: not significant)")

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    fig.savefig(args.out, dpi=args.dpi)
    fig.savefig(os.path.splitext(args.out)[0] + ".png", dpi=300)
    print("wrote", args.out)

    # numbers quoted in the legend
    frac_na = comp.loc[UNASSIGNED] / comp.sum()
    print("\nUnassigned fraction per sample:\n", frac_na.round(3).to_string())
    print("\nTumor neighbourhood (top):\n", nb[["neighbor", "statistic", "pval", "pval_adj"]]
          .round(4).to_string(index=False))
    print("\nMoran's I significant:", len(mo), "| all higher post:",
          bool((mo[[s for s in SAMPLES if is_post(s)]].min(axis=1) >
                mo[[s for s in SAMPLES if not is_post(s)]].max(axis=1)).all()))
    print("\nLigand-receptor (top):\n", lr[["statistic", "pval_adj"]].round(4).to_string())
    print("\nDE counts:\n", cnt.to_string(index=False))
    print("\nShared DE genes:", list(hm.columns))


if __name__ == "__main__":
    main()
