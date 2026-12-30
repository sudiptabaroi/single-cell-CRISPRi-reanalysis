#!/usr/bin/env python3
"""
12b_pathway_figures.py -- the pathway enrichment figure, one per screen.

    python scripts/12b_pathway_figures.py                  # both screens
    python scripts/12b_pathway_figures.py --screen RQC
    python scripts/12b_pathway_figures.py --selftest       # layout only, no data

Reads results/tables/pathways_<screen>.csv, written by 12_pathways.R, and
nothing else. Writes results/figures/pathways_<SCREEN>.png.

WHY THE FIGURE IS SPLIT IN TWO PANELS

In RQC, 20 of the 25 strongest hits are ribosomal proteins or translation
factors, so "Translation" and its neighbours come out enriched for most
targets -- 17 of 29 in the first run. That is close to tautological for a
ribosome-quality-control screen: it describes the screen, not any one target,
and in a single matrix those rows crowd out everything that actually separates
one knockdown from another. So a set significant for more than half the
targets goes to panel b and is labelled as such, and panel a shows only sets
that distinguish targets.

Panel a cannot show 1,119 sets legibly, so it shows the strongest by |NES| and
the stage title says it is a subset. The alternative -- all of them at 3 pt --
is not a figure, it is a texture.
"""
from __future__ import annotations

import argparse, os, sys, textwrap
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Patch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs

SCREENS = ["GWAS", "RQC"]
ALPHA = 0.05            # the BH level 12_pathways.R used
TOP_DISTINCT = 24       # rows in panel a: strongest distinguishing sets
TOP_SHARED = 12         # rows in panel b
LABEL_IN = 2.00         # inches allowed for the row labels, measured not guessed

_ap = argparse.ArgumentParser(description="Draw the pathway enrichment figures.")
_ap.add_argument("--selftest", action="store_true", help="synthetic data, layout only")
_ap.add_argument("--screen", choices=SCREENS, help="draw only this screen")
ARGS = _ap.parse_args()
SELFTEST = ARGS.selftest


def find_root():
    d = os.path.abspath(os.getcwd())
    while not os.path.isdir(os.path.join(d, "results")):
        p = os.path.dirname(d)
        if p == d:
            sys.exit("cannot find project root (no results/ directory)")
        d = p
    return d


if SELFTEST:
    FIGS, TAB = "/tmp/selftest_figures", None
else:
    ROOT = find_root()
    TAB = os.path.join(ROOT, "results", "tables")
    FIGS = os.path.join(ROOT, "results", "figures")
os.makedirs(FIGS, exist_ok=True)
PROBLEMS = []


def small():
    return plt.rcParams["legend.fontsize"]


def save(fig, name):
    res = fs.check(fig, os.path.join(FIGS, name))
    if any(v for k, v in res.items() if k != "width_in") or res["width_in"] > 7.3:
        PROBLEMS.append(name)
    plt.close(fig)


def as_bool(s):
    if s.dtype == bool:
        return s.values
    return s.astype(str).str.strip().str.upper().isin(["TRUE", "T", "1"]).values


def fit_labels(fig, names, budget_in=LABEL_IN, size=None):
    """Truncate row labels to a measured width, not a character count.

    A character count is the wrong unit: "Srp dependent cotranslational protein
    targeting to membrane" and "DNA replication" are the same number of
    characters apart at every font size but not the same number of inches, and
    an over-long label widens the tight bounding box past WIDTH_FULL, which
    scales every piece of type in the figure below MIN_PT -- reported by
    check() as small text in places nowhere near the label that caused it.
    """
    size = size or (fs.MIN_PT + 0.2)
    r = fig.canvas.get_renderer()
    probe = fig.text(0, 0, "", fontsize=size)
    room = budget_in * fig.dpi

    def width(s):
        probe.set_text(s)
        return probe.get_window_extent(r).width

    out = []
    for n in names:
        n = str(n)
        if width(n) <= room:
            out.append(n); continue
        lo, hi = 1, len(n)
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if width(n[:mid].rstrip() + "\u2026") <= room:
                lo = mid
            else:
                hi = mid - 1
        out.append(n[:lo].rstrip() + "\u2026")
    probe.remove()
    return out


def read_pathways(screen):
    if SELFTEST:
        return synthetic(screen)
    f = os.path.join(TAB, f"pathways_{screen}.csv")
    if not os.path.exists(f):
        sys.exit(f"missing {f}\n  run: Rscript scripts/12_pathways.R {screen}")
    d = pd.read_csv(f, low_memory=False)
    d["shared"] = as_bool(d["shared"])
    return d


def synthetic(screen):
    """Values of the right shape, for --selftest only. All invented."""
    rng = np.random.default_rng(4)
    n_t = 42 if screen == "GWAS" else 29
    targets = [f"TARGET{i+1}" for i in range(n_t)]
    sets = ([(f"SHARED_SET_{i+1} with a fairly long descriptive name", True)
             for i in range(14)]
            + [(f"DISTINGUISHING_SET_{i+1} with a long descriptive name", False)
               for i in range(60)])
    rows = []
    for t in targets:
        for name, sh in sets:
            nes = rng.normal(0, 1.4)
            padj = rng.uniform(0, 0.02) if (sh and rng.random() < 0.6) or \
                rng.random() < 0.05 else rng.uniform(0.2, 1)
            rows.append((t, name, "GO:BP" if sh else "REACTOME", int(rng.integers(15, 500)),
                         nes, padj, sh, n_t))
    return pd.DataFrame(rows, columns=["target", "set_name", "source", "size",
                                       "NES", "padj", "shared", "n_targets_tested"])


def matrix(d, names, targets):
    """sets x targets of signed NES, NaN where not significant."""
    M = np.full((len(names), len(targets)), np.nan)
    ri = {n: i for i, n in enumerate(names)}
    ci = {t: i for i, t in enumerate(targets)}
    sig = d[d.padj < ALPHA]
    for r in sig.itertuples():
        if r.set_name in ri and r.target in ci:
            M[ri[r.set_name], ci[r.target]] = r.NES
    return M


def pick(d, shared, n):
    """The n sets with the largest |NES| among significant cells."""
    s = d[(d.padj < ALPHA) & (d.shared == shared)]
    if s.empty:
        return []
    rank = s.assign(a=s.NES.abs()).groupby("set_name").a.max().sort_values(ascending=False)
    return list(rank.head(n).index)


def draw(ax, M, rows, targets, cmap, norm, labels):
    im = ax.imshow(M, cmap=cmap, norm=norm, aspect="auto", interpolation="nearest")
    ax.set_xticks(range(len(targets)))
    ax.set_xticklabels(targets, rotation=90, fontsize=fs.MIN_PT + 0.2)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(labels, fontsize=fs.MIN_PT + 0.2)
    ax.tick_params(length=2)
    ax.spines[:].set_visible(False)
    return im


def fig_pathways(screen):
    d = read_pathways(screen)
    n_t = int(d.n_targets_tested.iloc[0])
    sig = d[d.padj < ALPHA]
    distinct = pick(d, False, TOP_DISTINCT)
    shared = pick(d, True, TOP_SHARED)
    targets = sorted(d.target.unique())
    n_sig_sets = sig.set_name.nunique()
    n_shared_sets = sig[sig.shared].set_name.nunique()
    print(f"  {screen}: {len(sig):,} significant target-set pairs over "
          f"{n_sig_sets} sets ({n_shared_sets} shared by > half the targets); "
          f"NES {sig.NES.min():+.2f} to {sig.NES.max():+.2f}")

    Ma = matrix(d, distinct, targets)
    Mb = matrix(d, shared, targets)
    lim = np.nanmax(np.abs(np.concatenate([Ma.ravel(), Mb.ravel()])))
    lim = float(np.ceil(lim * 10) / 10)

    # Diverging, centred on zero, and deliberately not red/green.
    cmap = LinearSegmentedColormap.from_list(
        "nes", plt.get_cmap("RdBu_r")(np.linspace(0, 1, 256)))
    cmap = cmap.with_extremes(bad="#f4f4f4")
    norm = TwoSlopeNorm(vmin=-lim, vcenter=0.0, vmax=lim)

    nb = max(len(shared), 1)
    h = 1.9 + 0.185 * (len(distinct) + nb) + 0.10 * max(len(t) for t in targets)
    fig, axes = plt.subplots(
        2, 1, figsize=(fs.WIDTH_FULL, h), layout="constrained",
        gridspec_kw={"height_ratios": [max(len(distinct), 1), nb]})
    ax_a, ax_b = axes

    lab_a = fit_labels(fig, distinct)
    lab_b = fit_labels(fig, shared)
    im = draw(ax_a, Ma, distinct, targets, cmap, norm, lab_a)
    ax_a.set_xticklabels([])
    ax_a.tick_params(axis="x", length=0)
    # Panel titles start at the AXES left edge, which the row labels push two
    # inches in, so anything long runs off the canvas and widens the saved
    # figure. The explanation lives in the caption below instead.
    fs.panel(ax_a, "a", f"sets that separate one target from another "
                        f"(top {len(distinct)})")

    draw(ax_b, Mb, shared, targets, cmap, norm, lab_b)
    fs.panel(ax_b, "b", f"sets shared by more than half the {n_t} targets")
    ax_b.set_xlabel(textwrap.fill(
        "Knocked-down TARGET (the perturbed gene), not the genes in the set. "
        "Panel a is the strongest %d of the %d sets significant for half the "
        "targets or fewer; panel b's sets come out for most targets, so they "
        "describe the screen rather than any one knockdown."
        % (len(distinct), n_sig_sets - n_shared_sets), 64))

    cb = fig.colorbar(im, ax=axes, location="bottom", shrink=0.55, pad=0.012,
                      aspect=34)
    # Wrapped narrow on purpose: the colorbar is centred on the heatmap, which
    # the row labels have pushed right, so a wide label overhangs the canvas.
    cb.set_label(textwrap.fill(
        "Normalised enrichment score (NES): + the set's genes are pushed UP "
        "by the knockdown, \u2212 pushed DOWN. Same scale in both panels and "
        "in the other screen's figure.", 58))
    fig.legend(handles=[Patch(fc="#f4f4f4", label=f"blank = not significant "
                                                  f"(BH > {ALPHA}) for that target")],
               loc="outside lower center")
    fs.stage_title(fig, screen, "biological programmes moved by each knockdown "
                   "(GSEA on the full ranked gene list, GO:BP and Reactome)",
                   "after pairwise QC",
                   f"{n_t} targets, {len(sig):,} significant target-set pairs "
                   f"at BH {ALPHA}")
    save(fig, f"pathways_{screen}.png")


def main():
    fs.apply_style()
    if SELFTEST:
        print(f"SELFTEST: synthetic data, layout check only. Figures go to {FIGS}.")
    for s in ([ARGS.screen] if ARGS.screen else SCREENS):
        print(s)
        fig_pathways(s)
    if PROBLEMS:
        sys.exit("\nlayout problems in: " + ", ".join(PROBLEMS))
    print(f"\ndone - figures in {FIGS}")


if __name__ == "__main__":
    main()
