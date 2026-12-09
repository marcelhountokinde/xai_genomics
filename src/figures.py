"""
figures.py -- the figures of the paper, drawn from the result files (no model is run).

    python src/figures.py                 # reads results/, writes figures/*.pdf
    python src/figures.py --png           # also writes a PNG next to each PDF (for a quick look)

Fig. 1  letter probes by layer (best checkpoint): codon position and amino acid, both arms, with the floors.
Fig. 2  the same probes over training (natural arm): checkpoint x layer, value printed in each cell.
Fig. 3  species geometry vs divergence (Mantel rho) by layer, both arms, against the best baseline of each arm.
Fig. 4  honeybee: rank of drosophila among the training species, by layer, against composition baselines.
Fig. 5  chimeras: position on the route between the parents vs share of the second parent, layers 0, 5 and 8.
Fig. 6  stage B: accuracy drop vs number of erased dimensions, frame vs random directions (corrected control).

Width: 7.2 in (one full page width). Text sizes: 9 pt (titles, axis labels), 8 pt (legends, notes), 7 pt (ticks).
Colours: natural arm blue, harmonised arm orange (validated pair; the arms also differ by marker and are named in
a legend or on the axis, so colour is never the only cue); references in grey.
The context of each figure (n, what is held fixed, the min-max bands) goes in the caption, not in the figure.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
ARM = {"natural": dict(color="#257de0", marker="o", label="natural arm"),
       "harmonised": dict(color="#f47230", marker="s", label="harmonised arm")}
GREY, INK, INK2 = "#8a8a8a", "#191919", "#666666"
WIDTH = 7.2
CKPTS = ["ckpt_step0", "ckpt_step250", "ckpt_step500", "ckpt_step1000", "ckpt_step2000", "ckpt_step4000",
         "ckpt_step8000", "ckpt_step16000", "best"]
CKPT_LABEL = ["0", "250", "500", "1k", "2k", "4k", "8k", "16k", "best"]
BASELINE_NAME = {"gc": "GC content", "gc3": "GC3", "codon_usage": "codon usage", "kmer1": "nucleotides",
                 "kmer2": "nucleotide pairs", "kmer3": "nucleotide triplets", "kmer4": "nucleotide 4-mers",
                 "aa_composition": "amino-acid composition", "dipeptide": "dipeptides"}

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "figure.titlesize": 9,
    "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.edgecolor": "#bdbdbd", "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#ececec",
    "grid.linewidth": 0.6, "lines.linewidth": 2, "lines.markersize": 4.5, "legend.frameon": False,
    "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
})
NOTE = 8  # legend and annotation size


def headline(fig, text: str, top: float):
    """Sentence title of the whole figure, left-aligned, with room left above the panel titles."""
    fig.subplots_adjust(top=top)
    fig.suptitle(text, x=0.01, y=0.995, ha="left", va="top", color=INK)


def save(fig, out: Path, name: str, png: bool):
    fig.savefig(out / f"{name}.pdf")
    if png:
        fig.savefig(out / f"{name}.png")
    plt.close(fig)
    print(f"{name} written")


# ---------------------------------------------------------------- Fig. 1
def fig_probes(res: Path, out: Path, png: bool):
    s = pd.read_csv(res / "analysis" / "probes_summary.csv")
    floors = pd.read_csv(res / "analysis" / "probe_floors.csv")
    s = s[(s.ckpt == "best") & (s.arm == s.input) & (s.test_set == "train_species")]
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.9), sharey=True)
    for ax, (task, title) in zip(axes, [("codon_pos", "Codon position"), ("amino_acid", "Amino acid")]):
        for arm, st in ARM.items():
            d = s[(s.task == task) & (s.arm == arm)].sort_values("layer")
            ax.fill_between(d.layer, d["min"], d["max"], color=st["color"], alpha=0.15, linewidth=0)
            ax.plot(d.layer, d["mean"], color=st["color"], marker=st["marker"], label=st["label"])
        f = floors[(floors.task == task) & (floors.test_set == "train_species")].set_index("rule").acc
        ax.axhline(f["most_frequent_for_this_letter"], color=GREY, ls="--", lw=1)
        ax.annotate("floor: letter alone", (8, f["most_frequent_for_this_letter"]), xytext=(0, 3),
                    textcoords="offset points", ha="right", fontsize=NOTE, color=INK2)
        ax.set_title(title, loc="left", color=INK)
        ax.set_xlabel("layer (0 = embedding)")
        ax.set_xticks(range(9))
        ax.margins(x=0.04)
    axes[0].set_ylabel("linear probe accuracy\n(unseen gene families)")
    axes[0].set_ylim(0, 1.04)
    axes[1].legend(loc="upper left")
    headline(fig, "The model builds the reading frame first, then the amino acid", top=0.84)
    save(fig, out, "fig1_probes_by_layer", png)


# ---------------------------------------------------------------- Fig. 2
def fig_kinetics(res: Path, out: Path, png: bool):
    s = pd.read_csv(res / "analysis" / "probes_summary.csv")
    s = s[(s.arm == "natural") & (s.input == "natural") & (s.test_set == "train_species")]
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.4), sharey=True)
    for ax, (task, title) in zip(axes, [("codon_pos", "Codon position"), ("amino_acid", "Amino acid")]):
        m = s[s.task == task].pivot_table(index="ckpt", columns="layer", values="mean").reindex(CKPTS)
        v = m.to_numpy() * 100
        im = ax.imshow(v, aspect="auto", cmap="Blues", vmin=0, vmax=100, origin="lower")
        for (yi, xi), val in np.ndenumerate(v):
            ax.text(xi, yi, f"{val:.0f}", ha="center", va="center", fontsize=7,
                    color="white" if val > 60 else INK)
        ax.set_xticks(range(9))
        ax.set_yticks(range(len(CKPTS)), CKPT_LABEL)
        ax.set_xlabel("layer")
        ax.set_title(title, loc="left", color=INK)
        ax.grid(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_visible(False)
    axes[0].set_ylabel("training step")
    headline(fig, "The reading frame emerges before the amino acid during training (natural arm)", top=0.86)
    cb = fig.colorbar(im, ax=axes, fraction=0.03, pad=0.02)
    cb.set_label("linear probe accuracy (%)", color=INK)
    cb.outline.set_visible(False)
    save(fig, out, "fig2_probes_over_training", png)


# ---------------------------------------------------------------- Fig. 3
def fig_geometry(res: Path, out: Path, png: bool):
    g = pd.read_csv(res / "analysis" / "geometry.csv")
    b = pd.read_csv(res / "analysis" / "baselines.csv")
    g = g[(g.ckpt == "best") & (g.arm == g.input) & (g.famset == "complete") & (g.metric == "zscore_cosine")]
    b = b[(b.famset == "complete") & (b.metric == "zscore_cosine")]
    groups = [("all15", "All 15 species"), ("animals", "8 animals"), ("plants", "5 plants")]
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 2.9), sharey=True)
    for ax, (grp, title) in zip(axes, groups):
        for arm, st in ARM.items():
            d = g[(g.group == grp) & (g.arm == arm)].groupby("layer").rho.agg(["mean", "min", "max"])
            ax.fill_between(d.index, d["min"], d["max"], color=st["color"], alpha=0.15, linewidth=0)
            ax.plot(d.index, d["mean"], color=st["color"], marker=st["marker"], label=st["label"])
            best = b[(b.group == grp) & (b.input == arm)].sort_values("rho").iloc[-1]
            ax.axhline(best.rho, color=st["color"], ls="--", lw=1, alpha=0.9)
            print(f"  fig3 {grp} {arm}: best baseline {BASELINE_NAME.get(best.baseline, best.baseline)} "
                  f"rho {best.rho:.3f}")  # the caption names them
        ax.annotate("best baseline", (0, b[b.group == grp].rho.max()), xytext=(-2, 3),
                    textcoords="offset points", fontsize=NOTE, color=INK2)
        ax.set_title(title, loc="left", color=INK)
        ax.set_xlabel("layer")
        ax.set_xticks(range(9))
        ax.margins(x=0.04)
    axes[0].set_ylabel("Mantel ρ with\ndivergence time")
    axes[0].set_ylim(0, 1.06)
    axes[2].legend(loc="lower right")
    headline(fig, "Species geometry never goes beyond the best composition baseline (dashed, one per arm)",
             top=0.84)
    save(fig, out, "fig3_geometry_vs_tree", png)


# ---------------------------------------------------------------- Fig. 4
def fig_honeybee(res: Path, out: Path, png: bool):
    h = pd.read_csv(res / "analysis" / "heldout.csv")
    h = h[(h.ckpt == "best") & (h.arm == "natural") & (h.input == "natural") & (h.famset == "complete")]
    d = h.groupby("layer").honeybee_rank_drosophila.agg(["mean", "min", "max"])
    fig, ax = plt.subplots(figsize=(4.6, 2.9))
    st = ARM["natural"]
    ax.fill_between(d.index, d["min"], d["max"], color=st["color"], alpha=0.15, linewidth=0)
    ax.plot(d.index, d["mean"], color=st["color"], marker=st["marker"])
    p = res / "analysis" / "posthoc_heldout_baselines.csv"
    if p.exists():
        bl = pd.read_csv(p)
        bl = bl[(bl.input == "natural") & (bl.famset == "complete")].set_index("baseline").honeybee_rank_drosophila
        # label each baseline where the curve leaves room: left for the low ranks, right under the line for GC3
        # offsets are in screen points (up = positive) although the rank axis is inverted
        for name, text, x, ha, dy, va in [("dipeptide", "dipeptides", 0, "left", 2, "bottom"),
                                          ("aa_composition", "amino acids", 0, "left", 2, "bottom"),
                                          ("gc3", "GC3 and all letter baselines", 8, "right", -2, "top")]:
            ax.axhline(bl[name], color=GREY, ls="--", lw=1)
            ax.annotate(text, (x, bl[name]), xytext=(0, dy), textcoords="offset points", ha=ha, va=va,
                        fontsize=NOTE, color=INK2)
    ax.set_ylim(12.3, 0.2)
    ax.set_yticks([1, 3, 5, 7, 9, 11])
    ax.set_xticks(range(9))
    ax.margins(x=0.04)
    ax.set_xlabel("layer (natural arm)")
    ax.set_ylabel("rank of drosophila\n(1 = nearest of 11)")
    ax.set_title("Held-out honeybee lands near drosophila in the middle layers", loc="left", color=INK)
    save(fig, out, "fig4_honeybee", png)


# ---------------------------------------------------------------- Fig. 5
def fig_chimeras(res: Path, out: Path, png: bool):
    p = pd.read_csv(res / "chimeras" / "points.csv")
    p = p[(p.ckpt == "best") & (p.arm == "natural")]
    pairs = [("human_x_arabidopsis", "human × arabidopsis\n(animal × plant)"),
             ("ciona_x_nematostella", "ciona × nematostella\n(control)")]
    layers = [0, 5, 8]
    fig, axes = plt.subplots(2, 3, figsize=(WIDTH, 4.6), sharex=True, sharey=True)
    for i, (pair, ptitle) in enumerate(pairs):
        for j, layer in enumerate(layers):
            ax = axes[i, j]
            d = p[(p.pair == pair) & (p.layer == layer)]
            for _, g in d.groupby(["seed", "orientation"]):
                g = g.sort_values("share")
                ax.plot(g.share, g.t, color=GREY, lw=0.8, alpha=0.6)
            mean = d.groupby("share").t.mean()
            ax.plot(mean.index, mean.values, color=ARM["natural"]["color"], marker="o")
            ax.plot([0, 1], [0, 1], color=INK2, ls=":", lw=1)
            ax.set_title(f"layer {layer}" if i == 0 else "", loc="left", color=INK)
            if j == 0:
                ax.set_ylabel(f"{ptitle}\nposition on the route")
            if i == 1:
                ax.set_xlabel("share of the second parent")
    handles = [Line2D([], [], color=ARM["natural"]["color"], marker="o", label="mean"),
               Line2D([], [], color=GREY, lw=0.8, label="each seed and orientation"),
               Line2D([], [], color=INK2, ls=":", lw=1, label="straight route")]
    headline(fig, "Chimeras glide between their parents: no switch at any layer (natural arm)", top=0.9)
    fig.subplots_adjust(bottom=0.17)
    fig.legend(handles=handles, loc="lower center", ncol=3, handlelength=1.6, bbox_to_anchor=(0.5, 0.0))
    save(fig, out, "fig5_chimeras", png)


# ---------------------------------------------------------------- Fig. 6
def fig_causal(res: Path, out: Path, png: bool):
    m = pd.read_csv(res / "causal_b" / "mlm.csv")
    m = m[(m.species == "train") & (m.target.isin(["codon_pos", "none"]))]
    pos = ["acc_pos1", "acc_pos2", "acc_pos3"]
    intact = m[m.condition == "intact"].set_index("model")[pos]
    rows = []
    for (model, arm, cond, dose), g in m[m.condition != "intact"].groupby(["model", "arm", "condition", "dose"]):
        drops = (intact.loc[model].to_numpy()[None, :] - g[pos].to_numpy()) * 100
        rows.append(dict(model=model, arm=arm, condition=cond, dose=dose, **{
            f"{p}_{k}": f(drops[:, i]) for i, p in enumerate(pos) for k, f in [("mean", np.mean), ("max", np.max)]}))
    r = pd.DataFrame(rows)
    fig, axes = plt.subplots(2, 3, figsize=(WIDTH, 4.6), sharex=True, sharey="row")
    for i, arm in enumerate(["natural", "harmonised"]):
        for j, p in enumerate(pos):
            ax = axes[i, j]
            t = r[(r.arm == arm) & (r.condition == "targeted")].groupby("dose")[f"{p}_mean"].agg(["mean", "min", "max"])
            rd = r[(r.arm == arm) & (r.condition == "random")].groupby("dose")
            ax.fill_between(t.index, t["min"], t["max"], color=ARM[arm]["color"], alpha=0.15, linewidth=0)
            ax.plot(t.index, t["mean"], color=ARM[arm]["color"], marker=ARM[arm]["marker"])
            ax.plot(rd[f"{p}_max"].mean().index, rd[f"{p}_max"].mean().values, color=GREY, ls="--", lw=1.2)
            ax.plot(rd[f"{p}_mean"].mean().index, rd[f"{p}_mean"].mean().values, color=GREY, lw=1.2)
            ax.set_xscale("log", base=2)
            ax.set_xticks([8, 16, 32, 64, 128], ["8", "16", "32", "64", "128"])
            ax.minorticks_off()
            ax.set_title(f"codon position {j + 1}" if i == 0 else "", loc="left", color=INK)
            if j == 0:
                ax.set_ylabel(f"{ARM[arm]['label']}\naccuracy drop (% points)")
            if i == 1:
                ax.set_xlabel("erased dimensions at layer 5")
    handles = [Line2D([], [], color=ARM["natural"]["color"], marker="o", label="frame directions, natural arm"),
               Line2D([], [], color=ARM["harmonised"]["color"], marker="s", label="frame directions, harmonised arm"),
               Line2D([], [], color=GREY, ls="--", lw=1.2, label="random directions, worst of 20"),
               Line2D([], [], color=GREY, lw=1.2, label="random directions, mean of 20")]
    axes[1, 2].legend(handles=handles, loc="upper left", handlelength=1.6, fontsize=7)
    headline(fig, "Erasing the reading frame hurts more than erasing random directions", top=0.9)
    save(fig, out, "fig6_causal_frame", png)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--results", default=str(ROOT / "results"))
    ap.add_argument("--out", default=str(ROOT / "figures"))
    ap.add_argument("--png", action="store_true", help="also write a PNG of each figure")
    args = ap.parse_args()
    res, out = Path(args.results), Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    for f in [fig_probes, fig_kinetics, fig_geometry, fig_honeybee, fig_chimeras, fig_causal]:
        f(res, out, args.png)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
