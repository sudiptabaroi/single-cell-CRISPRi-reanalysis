#!/usr/bin/env python3
"""
10_diagnostic_figures.py -- guide-burden and QC figures for both screens.

    python scripts/10_diagnostic_figures.py
    python scripts/10_diagnostic_figures.py --selftest   # layout only, no data

Reads the raw 10x matrices under data/GSE273677/<library>/ and the QC tables
written by 08b_qc_breakdown.R. Writes three PNGs into results/figures/.
Modifies nothing.

These figures describe the data BEFORE SCEPTRE's QC, which is the point: they
are what justifies the MOI call and the QC settings, so they have to show the
cells as sequenced. Every panel says so on its face.

--selftest fills the data structures with synthetic values of the right shape
and draws the figures into /tmp. It checks that the layout holds -- no
overlapping text, nothing too small, nothing off the canvas -- without the
several-minute read of 283 million matrix entries. Use it after editing a
figure; use the real run to get real numbers.

Figures produced
  results/figures/guide_burden.png        is one guide dominant per cell, and
                                          does a stricter UMI cutoff change it
  results/figures/guide_load_per_cell.png how many guides per cell, how stable
                                          that is, how evenly the library spread
  results/figures/qc_filters.png          what each QC filter removed, and what
                                          filtering GWAS harder would cost
"""
import gzip, os, sys
import numpy as np, pandas as pd
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs

SELFTEST = "--selftest" in sys.argv

# ---------------------------------------------------------------- settings
LIBS = {"GWAS": [f"GWAS-rep{i}" for i in range(1, 8)],
        "RQC":  [f"RQC-rep{i}"  for i in range(1, 3)]}
CUT    = 6      # UMIs for a guide to count as present; panel b of fig 1 is
                # the evidence that this choice does not drive the result
THRESH = [1, 2, 3, 4, CUT, 8, 10, 15, 20]   # CUT is in the list on purpose:
                # the figure reports its value AT the cutoff actually used,
                # so it agrees with the cost curve in the QC figure
COL = fs.SCREEN


def find_root():
    d = os.path.abspath(os.getcwd())
    while not os.path.isdir(os.path.join(d, "data", "GSE273677")):
        p = os.path.dirname(d)
        if p == d:
            sys.exit("cannot find project root (no data/GSE273677)")
        d = p
    return d


if SELFTEST:
    ROOT = "/tmp"
    FIGS = "/tmp/selftest_figures"
else:
    ROOT = find_root()
    FIGS = os.path.join(ROOT, "results", "figures")
os.makedirs(FIGS, exist_ok=True)


# ============================================================ data: real
def read_guides(lib):
    """(guide index, cell index, UMI count, n cells, n guides) for one library"""
    d = os.path.join(ROOT, "data", "GSE273677", lib)
    types = []
    with gzip.open(os.path.join(d, "features.tsv.gz"), "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            types.append(f[2] if len(f) >= 3 else "")
    gr = np.where(np.array(types) == "CRISPR Guide Capture")[0] + 1   # mtx is 1-based
    lo, hi = gr.min(), gr.max()
    assert np.array_equal(gr, np.arange(lo, hi + 1)), "guide rows not contiguous"
    mtx = os.path.join(d, "matrix.mtx.gz")
    with gzip.open(mtx, "rt") as fh:
        while True:
            ln = fh.readline()
            if not ln.startswith("%"):
                break
        _, ncell, _ = (int(x) for x in ln.split())
    R, C, V = [], [], []
    for ch in pd.read_csv(mtx, sep=r"\s+", skiprows=3, header=None, dtype=np.int32,
                          chunksize=10_000_000, engine="c", compression="gzip"):
        m = (ch[0].values >= lo) & (ch[0].values <= hi)
        if m.any():
            R.append(ch[0].values[m] - lo)
            C.append(ch[1].values[m] - 1)
            V.append(ch[2].values[m])
    return (np.concatenate(R), np.concatenate(C), np.concatenate(V), ncell, len(gr))


def load_real():
    print("reading guide counts (a few minutes: ~283M matrix entries) ...")
    data = {}
    for screen, libs in LIBS.items():
        R, C, V, off, ng = [], [], [], 0, None
        for lib in libs:
            r, c, v, nc, ng = read_guides(lib)
            R.append(r); C.append(c + off); V.append(v); off += nc
            print(f"   {lib}: {nc:,} cells")
        data[screen] = (np.concatenate(R), np.concatenate(C), np.concatenate(V), off, ng)
        print(f"  {screen}: {off:,} cells, {ng} guides")
    return data


# ======================================================= data: synthetic
def load_synthetic():
    """Values of the right shape and roughly the right distribution.

    Only for --selftest. The numbers are invented; they exist so the layout
    can be checked. Nothing drawn from them is ever saved into results/.
    """
    rng = np.random.default_rng(0)
    spec = {"GWAS": (41_642, 225, 2.61), "RQC": (20_385, 100, 1.26)}
    data = {}
    for s, (ncell, ngd, mean_g) in spec.items():
        k = np.maximum(rng.poisson(mean_g, ncell), 0)
        k[0] = 29 if s == "GWAS" else 24          # the real maxima
        C = np.repeat(np.arange(ncell), k)
        # one guide deliberately present in no cell: the real GWAS library
        # has one, and panel c annotates it, so the layout check must see it
        R = rng.integers(1, ngd, C.size)
        if s == "GWAS":
            V = rng.integers(CUT, 60, C.size)      # several comparable guides
        else:                                      # one guide dominates
            V = np.where(rng.random(C.size) < 0.8, rng.integers(60, 200, C.size),
                         rng.integers(CUT, 12, C.size))
        data[s] = (R, C, V, ncell, ngd)
    return data


def synthetic_qc():
    """The real breakdown, as 08b_qc_breakdown.R wrote it. Shapes the layout."""
    rows = []
    for s, items, before, after in [
        ("GWAS", [("N response UMIs", 832), ("N nonzero responses", 827),
                  ("Percent mito", 1438), ("User-specified", 0),
                  ("Any filter", 2127)], 41642, 39515),
        ("RQC",  [("N response UMIs", 407), ("N nonzero responses", 408),
                  ("Percent mito", 340), ("Zero or 2+ gRNAs", 8715),
                  ("User-specified", 0), ("Any filter", 8802)], 20385, 11583)]:
        for f, n in items:
            rows.append(dict(filter=f, cells_removed=n, percent=100 * n / before,
                             screen=s, cells_before=before, cells_after=after,
                             sceptre_kept=after, selfcheck_ok=True,
                             sceptre_reported=n, matches_sceptre=True))
    return pd.DataFrame(rows)


def load_qc():
    """The QC breakdown written by 08b_qc_breakdown.R.

    Refuses a table whose self-check failed. A breakdown that does not
    reproduce SCEPTRE's own survivor count is a wrong number that looks
    right, which is worse than no figure.
    """
    if SELFTEST:
        return synthetic_qc()
    frames = []
    for s in LIBS:
        f = os.path.join(ROOT, "results", "tables", f"qc_breakdown_{s}.csv")
        if not os.path.exists(f):
            sys.exit(f"missing {f}\n  run: Rscript scripts/08b_qc_breakdown.R {s}")
        d = pd.read_csv(f)
        ok = d.get("selfcheck_ok")
        if ok is not None and not bool(
                str(ok.iloc[0]).strip().upper() in ("TRUE", "T", "1")):
            sys.exit(f"{f}: the self-check FAILED. These percentages do not "
                     f"reproduce SCEPTRE's own QC.\n"
                     f"  Resolve that before drawing the figure.")
        frames.append(d)
    return pd.concat(frames, ignore_index=True)


# ============================================================== figure 1
def fig_burden(data, out):
    share, singles = {}, {}
    for s, (R, C, V, nc, ng) in data.items():
        tot = np.bincount(C, weights=V, minlength=nc)
        mx = np.zeros(nc)
        np.maximum.at(mx, C, V)
        ok = tot > 0
        share[s] = mx[ok] / tot[ok]
        singles[s] = [100 * (np.bincount(C[V >= t], minlength=nc) == 1).mean()
                      for t in THRESH]
    med = {s: float(np.median(share[s])) for s in share}
    at_cut = {s: singles[s][THRESH.index(CUT)] for s in singles}
    print("  median top-guide share: " +
          ", ".join(f"{s} {100*med[s]:.1f}%" for s in med))
    print(f"  cells with exactly one guide at cutoff {CUT}: " +
          ", ".join(f"{s} {at_cut[s]:.1f}%" for s in at_cut))

    fig, ax = plt.subplots(1, 2, figsize=(fs.WIDTH_FULL, 3.5), layout="constrained")

    # -- a: does one guide dominate?
    a = ax[0]
    # Direct labels on the curves rather than a legend box: a legend placed
    # anywhere inside this panel sits on one of the two curves.
    # Short names beside each curve's median marker; the counts and medians
    # go in the overall title. A long label anywhere inside this panel has a
    # curve running through it -- both curves cross the whole width.
    for s, off in (("GWAS", (-34, 4)), ("RQC", (-40, 4))):
        x = np.sort(share[s])
        y = 100 * np.arange(1, len(x) + 1) / len(x)
        a.plot(100 * x, y, color=COL[s], lw=1.8)
        a.plot([100 * med[s]], [50], "o", ms=5, color=COL[s], zorder=4)
        a.annotate(s, (100 * med[s], 50), textcoords="offset points",
                   xytext=off, fontsize=plt.rcParams["legend.fontsize"],
                   color=COL[s])
    # Only to the right of the legend: a line drawn across the whole panel
    # would pass behind the legend text, which is what it did before.
    a.plot([57, 104], [50, 50], ls=":", lw=0.9, color=fs.FAINT, zorder=1)
    a.set(xlim=(0, 104), ylim=(0, 108),
          xlabel="largest guide's share of that cell's guide UMIs (%)",
          ylabel="cells at or below that share (%)")
    fs.panel(a, "a", "Several comparable guides in GWAS")
    fs.note(a, "middle = several similar guides\nfar right = one clear guide",
            (0.03, 0.99))
    a.annotate("median", (66, 48), va="top", color=fs.GREY,      # below the dotted
               fontsize=plt.rcParams["legend.fontsize"])         # line, off both curves

    # -- b: does a stricter cutoff help?
    b = ax[1]
    for s in LIBS:
        b.plot(THRESH, singles[s], color=COL[s], lw=1.8, marker="o", ms=3.6)
        b.plot([CUT], [at_cut[s]], "o", ms=7, mfc="white", mec=COL[s], mew=1.6,
               zorder=5)
        b.annotate(f"{s} {at_cut[s]:.0f}% at cutoff {CUT}",      # right of the line
                   (CUT, at_cut[s]), textcoords="offset points",
                   xytext=(6, 11 if s == "RQC" else -18), fontsize=plt.rcParams["legend.fontsize"],
                   color=COL[s])
    b.axvline(CUT, ls="--", lw=0.9, color=fs.FAINT, zorder=1)
    b.set_xscale("log")
    b.set_xticks(THRESH)
    b.set_xticklabels([str(t) for t in THRESH])
    b.minorticks_off()
    b.set(xlim=(0.85, 27), ylim=(0, 70),
          xlabel=fs.log_label("minimum UMIs to count a guide as present"),
          ylabel="cells holding exactly one guide (%)")
    fs.panel(b, "b", f"No - the answer settles by {CUT} UMIs")
    fs.note(b, "flat = no longer\ndepends on the cutoff", (0.03, 0.99))

    fs.stage_title(fig, None, "how the guide signal splits within a cell",
                   "all cells as sequenced, before any QC",
                   f"GWAS {data['GWAS'][3]:,} cells, median top-guide share "
                   f"{100*med['GWAS']:.0f}%; RQC {data['RQC'][3]:,} cells, "
                   f"{100*med['RQC']:.0f}%")
    fs.check(fig, out)
    plt.close(fig)
    return share, singles


# ============================================================== figure 2
def fig_load(data, out):
    per_cell, per_guide, inv = {}, {}, {}
    for s, (R, C, V, nc, ng) in data.items():
        k = V >= CUT
        per_cell[s] = np.bincount(C[k], minlength=nc)
        per_guide[s] = np.bincount(R[k], minlength=ng)
        inv[s] = [(c, np.bincount(C[V >= c], minlength=nc).mean())
                  for c in range(1, 26)]
        print(f"  {s}: mean {per_cell[s].mean():.2f} guides/cell, "
              f">=10 guides in {int((per_cell[s] >= 10).sum())} cells, "
              f"guides found in no cell: {int((per_guide[s] == 0).sum())}")

    fig, ax = plt.subplots(1, 3, figsize=(fs.WIDTH_FULL, 3.4), layout="constrained")

    # -- a: how many guides per cell
    a = ax[0]
    MX = 30
    for s in LIBS:
        h = np.bincount(np.clip(per_cell[s], 0, MX), minlength=MX + 1).astype(float)
        # Markers only. These are counts in separate bins, not a series, and in
        # the sparse tail a line would join unrelated points. A bin holding no
        # cells cannot be drawn on a log axis, so it shows as a gap.
        nz = np.flatnonzero(h > 0)
        a.plot(nz, h[nz], ls="none", marker="o", ms=3.2, mew=0, color=COL[s])
        # Direct label on the descending limb. This panel is too narrow to
        # hold a legend box without covering the curves.
        peak = int(np.argmax(h))
        tail = [i for i in range(peak + 1, len(h)) if 0 < h[i] < (150 if s == "GWAS" else 40)]
        at = tail[0] if tail else min(peak + 3, len(h) - 1)
        a.annotate(s, (at, max(h[at], 1)), textcoords="offset points",
                   xytext=(9, 5) if s == "GWAS" else (-25, -14),
                   fontsize=plt.rcParams["legend.fontsize"], color=COL[s])
    a.set_yscale("log")
    a.set(xlim=(-2.5, 31), ylim=(0.7, 5e4), xlabel="guides in a cell",
          ylabel=fs.log_label("cells", short=True))
    fs.panel(a, "a", "Guide load per cell")
    fs.note(a, "a gap = no cell\nhad exactly\nthat many", (0.56, 0.90))

    # -- b: is the count an artefact of the cutoff?
    b = ax[1]
    for s in LIBS:
        x, y = zip(*inv[s])
        b.plot(x, y, color=COL[s], lw=1.6, marker="o", ms=2.6)
        b.annotate(s, (x[-1], y[-1]), textcoords="offset points",
                   xytext=(-26, 8 if s == "GWAS" else -11),
                   fontsize=plt.rcParams["legend.fontsize"], color=COL[s])
    b.axvline(CUT, ls="--", lw=0.9, color=fs.FAINT, zorder=1)
    b.annotate(f"cutoff {CUT}", (CUT, 9.6), textcoords="offset points",
               xytext=(4, 0), fontsize=plt.rcParams["legend.fontsize"],
               color=fs.GREY)
    b.set(xlim=(0, 26), ylim=(0, 11.4), xlabel="UMI cutoff",
          ylabel="mean guides per cell")
    fs.panel(b, "b", "The extra guides are real")
    fs.note(b, "plateau = not ambient\ncontamination", (0.26, 0.70))

    # -- c: is the library evenly represented?
    c = ax[2]
    for s in LIBS:
        pg = np.sort(per_guide[s])
        c.plot(100 * np.arange(1, len(pg) + 1) / len(pg), pg, color=COL[s], lw=1.6)
        c.axhline(pg.mean(), color=COL[s], ls=":", lw=0.9)
        # GWAS above its curve, RQC below its curve and its mean line
        at = 0.68 if s == "GWAS" else 0.75
        y = pg[int(at * len(pg))]
        c.annotate(s, (100 * at, y if s == "GWAS" else min(y, pg.mean())),
                   textcoords="offset points", xytext=(-4, 7) if s == "GWAS" else (0, -7),
                   ha="right" if s == "GWAS" else "center",
                   va="bottom" if s == "GWAS" else "top",
                   fontsize=plt.rcParams["legend.fontsize"], color=COL[s])
    none = int((per_guide["GWAS"] == 0).sum())
    c.set(ylim=(0, 1280), xlabel="guide rank (%)",
          ylabel="cells carrying that guide")
    fs.panel(c, "c", "Cells per guide")
    fs.note(c, (f"{none} GWAS guide{'s' if none != 1 else ''} in 0 cells\n" if none else "")
            + "dotted = mean", (0.03, 0.99))

    fs.stage_title(fig, None, "how many guides a cell carries and how evenly "
                              "the library is spread",
                   "all cells as sequenced, before any QC",
                   f"guides counted at >= {CUT} UMIs; mean per cell "
                   f"GWAS {per_cell['GWAS'].mean():.2f}, "
                   f"RQC {per_cell['RQC'].mean():.2f}")
    fs.check(fig, out)
    plt.close(fig)
    return per_cell


# ============================================================== figure 3
def fig_qc(qc, per_cell_gwas, out):
    # Two rows: the filter names take so much width that a third panel beside
    # a and b is squeezed until its labels collide with b's.
    fig, axd = plt.subplot_mosaic([["a", "b"], ["c", "c"]], layout="constrained",
                                  figsize=(fs.WIDTH_FULL, 5.4), height_ratios=[1.35, 1])
    ax = [axd["a"], axd["b"], axd["c"]]
    eq = {"N nonzero responses": "= nFeature_RNA", "N response UMIs": "= nCount_RNA",
          "Percent mito": "= percent.mt"}

    for a, s, letter in zip(ax[:2], ("GWAS", "RQC"), "ab"):
        d = qc[qc.screen == s].copy()
        tot = d[d["filter"] == "Any filter"]
        parts = d[d["filter"] != "Any filter"].sort_values("percent", ascending=False)
        items = list(zip(tot["filter"], tot["percent"])) + \
                list(zip(parts["filter"], parts["percent"]))
        y = np.arange(len(items))[::-1]
        a.barh(y, [v for _, v in items], height=0.62, zorder=3,
               color=[fs.SCREEN[s] if f == "Any filter" else fs.FAINT
                      for f, _ in items])
        a.set_yticks(y)
        a.set_yticklabels([f + ("\n" + eq[f] if f in eq else "") for f, _ in items],
                          fontsize=plt.rcParams["ytick.labelsize"])
        a.set_xlim(0, max(v for _, v in items) * 1.60)
        for yy, (_, v) in zip(y, items):
            a.annotate(fs.pct(v), (v, yy), textcoords="offset points",
                       xytext=(4, 0), va="center",
                       fontsize=plt.rcParams["legend.fontsize"], color=fs.GREY)
        before = int(d["cells_before"].iloc[0]); after = int(d["cells_after"].iloc[0])
        parts_sum = parts["percent"].sum()
        union = float(tot["percent"].iloc[0])
        fs.panel(a, letter, f"{s}: {union:.1f}% of cells removed")
        a.set_xlabel("cells removed (%)" +
                     ("\n(wider scale than a)" if letter == "b" else ""))
        print(f"  {s}: rows add to {parts_sum:.2f}%, union {union:.2f}%")

    # -- c: what a harder guide filter would cost
    pc = per_cell_gwas
    caps = list(range(1, 11))
    keep = [100 * ((pc >= 1) & (pc <= n)).mean() for n in caps]
    c = ax[2]
    c.plot(caps, keep, color=fs.SCREEN["GWAS"], lw=1.8, marker="o", ms=3.4, zorder=3)
    c.annotate(f"{keep[0]:.1f}%", (caps[0], keep[0]), textcoords="offset points",
               xytext=(9, -5), fontsize=plt.rcParams["legend.fontsize"],
               color=fs.SCREEN["GWAS"])
    c.set(ylim=(0, 104), xticks=caps,
          xlabel="N, if only cells with 1 to N guides were kept",
          ylabel="GWAS cells kept (%)")
    fs.panel(c, "c", "Why GWAS was not filtered harder")
    fs.note(c, f"NOT APPLIED. Keeping only cells with one guide\n"
               f"would have left {keep[0]:.1f}% of GWAS cells", (0.36, 0.42))

    counts = "; ".join(
        f"{s} {int(qc[qc.screen == s]['cells_before'].iloc[0]):,} to "
        f"{int(qc[qc.screen == s]['cells_after'].iloc[0]):,} cells"
        for s in ("GWAS", "RQC"))
    fs.stage_title(fig, None, "what SCEPTRE's cell QC removed",
                   "recomputed from the saved objects. The top bar in a and b is "
                   "the UNION of the rows below, not their sum: a cell failing two "
                   "filters is removed once", counts)
    fs.check(fig, out)
    plt.close(fig)


# =================================================================== main
def main():
    fs.apply_style()
    data = load_synthetic() if SELFTEST else load_real()
    qc = load_qc()
    if SELFTEST:
        print("SELFTEST: synthetic data, layout check only. "
              "Figures go to /tmp/selftest_figures.")
    fig_burden(data, os.path.join(FIGS, "guide_burden.png"))
    per_cell = fig_load(data, os.path.join(FIGS, "guide_load_per_cell.png"))
    fig_qc(qc, per_cell["GWAS"], os.path.join(FIGS, "qc_filters.png"))
    print(f"\ndone - three figures in {FIGS}")


if __name__ == "__main__":
    main()
