#!/usr/bin/env python3
"""
11_result_figures.py -- figures built from the SCEPTRE results.

    python scripts/11_result_figures.py
    python scripts/11_result_figures.py --selftest        # layout only, no data
    python scripts/11_result_figures.py --only controls --screen RQC

Companion to 10_diagnostic_figures.py, which covers guide burden and QC. Run
08_verify.R and 09_signatures.R for both screens first. Writes PNGs into
results/figures/, plus two tables into results/ (named below).

Every number drawn is computed here from a file and printed. Where 08_verify.R
reports the same quantity in results/VERIFY_<screen>.txt, the two are compared
and the script STOPS if they differ: no figure is better than a wrong one.

--selftest draws every figure from synthetic values into
/tmp/selftest_figures, to check layout in seconds. It writes nothing into
results/.

Figures produced (<S> is GWAS or RQC)
  calibration_qq_<S>.png     are negative-control p-values uniform?
  controls_<S>.png           positive vs negative controls
  discovery_<S>.png          discovery QQ plot and volcano
  specificity_<S>.png        ceiling effect on similarity, and its correction
                             (also writes results/signature_specificity_<S>.csv)
  signature_heatmap_<S>.png  target x target signature correlation
  screen_genes_bone_vs_islet.png  beta-cell vs osteoblast detection, both screens
                             (also writes results/t2d_rqc_bone_islet_expression.csv)

Needs numpy, pandas, matplotlib, scipy; h5py for the last figure only.
"""
import argparse, glob, gzip, os, re, sys, textwrap
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs

FIGURES = ["calibration", "controls", "discovery", "specificity", "heatmap", "bone"]
_ap = argparse.ArgumentParser(description="Draw the result figures.")
_ap.add_argument("--selftest", action="store_true", help="synthetic data, layout only")
_ap.add_argument("--only", choices=FIGURES, action="append", help="draw only this figure")
_ap.add_argument("--screen", choices=["GWAS", "RQC"], help="draw only this screen")
ARGS = _ap.parse_args()
SELFTEST = ARGS.selftest

# ---------------------------------------------------------------- settings
SCREENS  = ["GWAS", "RQC"]
CUT_EXPR = 5.0       # a gene counts as detected at >= this percent of cells
ALPHA    = 0.1       # BH level used in 07_discovery.R (sceptre's default)
LFC_CUT  = -1.0      # knockdown criterion, as in 07_discovery.R / 08_verify.R
P_CUT    = 0.05
P_LIMIT  = 1e-250    # sceptre 0.99.1 sets any smaller p to exactly this value
                     # (shared_low_level_functions.cpp). It is a numerical
                     # limit, NOT 1/(number of resamples): below p = 0.02 the
                     # p-value comes from a fitted skew-normal curve.


def find_root():
    d = os.path.abspath(os.getcwd())
    while not os.path.isdir(os.path.join(d, "results")):
        p = os.path.dirname(d)
        if p == d:
            sys.exit("cannot find project root (no results/ directory)")
        d = p
    return d


if SELFTEST:
    FIGS, RES, DATA = "/tmp/selftest_figures", None, None
else:
    ROOT = find_root()
    RES  = os.path.join(ROOT, "results")
    DATA = os.path.join(ROOT, "data")
    FIGS = os.path.join(RES, "figures")
os.makedirs(FIGS, exist_ok=True)
PROBLEMS = []        # figures whose layout check found something


# ================================================================= helpers
def as_bool(s):
    """Parse an R-written TRUE/FALSE column safely.

    read_csv may deliver such a column as real booleans, as text, or as a
    mixed object column when some rows are NA. On text or objects,
    .astype(bool) makes EVERY non-empty value True - including the string
    "FALSE" and every NaN - which silently inflates counts. Hence the
    explicit comparison below.
    """
    if s.dtype == bool:
        return s.values
    return s.astype(str).str.strip().str.upper().isin(["TRUE", "T", "1"]).values


def nlp(p):
    """-log10(p), safe at zero"""
    return -np.log10(np.clip(p, 1e-300, 1))


def small():
    return plt.rcParams["legend.fontsize"]


def save(fig, name):
    res = fs.check(fig, os.path.join(FIGS, name))
    if any(v for k, v in res.items() if k != "width_in") or res["width_in"] > 7.3:
        PROBLEMS.append(name)
    plt.close(fig)


def label(ax, text, xy, off, ring=0, ha=None, **kw):
    """Name a point, with a leader line so it cannot be read as another's.
    `ring` (a marker size) outlines the point, for points in a cluster."""
    if ring:
        ax.scatter(*xy, s=ring, facecolors="none", edgecolors=fs.INK, linewidths=1.1,
                   zorder=5)
    ax.annotate(text, xy, textcoords="offset points", xytext=off, fontsize=small(),
                color=fs.INK, va="center", ha=ha or ("left" if off[0] >= 0 else "right"),
                arrowprops=dict(arrowstyle="-", lw=0.7, color=fs.GREY,
                                shrinkA=1, shrinkB=2), zorder=6, **kw)


_verify = {}
def verify(screen):
    """The numbers 08_verify.R recorded, parsed from VERIFY_<screen>.txt."""
    if screen not in _verify:
        f = os.path.join(RES, f"VERIFY_{screen}.txt")
        if not os.path.exists(f):
            sys.exit(f"missing {f}\n  run: Rscript scripts/08_verify.R {screen}")
        t = open(f, encoding="utf-8").read()
        def g(pat, cast=float):
            m = re.search(pat, t)
            if not m:
                sys.exit(f"{f}: cannot find /{pat}/ - has 08_verify.R changed?")
            return cast(m.group(1))
        num = r"([-+0-9.eE]+)"
        _verify[screen] = {
            "median p": g(r"median p\s*:\s*" + num),
            "fraction p < 0.05": g(r"fraction p < 0\.05\s*:\s*" + num),
            "false positives": g(r"called significant: (\d+) of", int),
            "KS D": g(r"KS vs uniform\s*: D = ([0-9.]+)"),
            "KS p": g(r"KS vs uniform\s*: D = [0-9.]+, p = " + num),
            "knockdowns": g(r"with clear knockdown .*?: (\d+) of", int),
            "median log2FC": g(r"median log2FC: " + num),
            "pairs passing QC": g(r"passed pairwise QC : (\d+)", int),
            "significant pairs": g(r"significant at BH 0\.1 : (\d+)", int),
            "hits": {a: int(b) for a, b in
                     re.findall(r"^\s{5}(\S+)\s+(\d+)\s*$", t, re.M)},
        }
    return _verify[screen]


def agree(screen, key, value, tol=0.0):
    """Stop if a number derived here differs from the one 08_verify.R wrote."""
    if SELFTEST:
        return
    ref = verify(screen)[key]
    ok = value == ref if isinstance(ref, dict) else abs(value - ref) <= tol
    if not ok:
        sys.exit(f"{screen}: {key} is {value} here but {ref} in "
                 f"VERIFY_{screen}.txt. Resolve that before drawing the figure.")
    print(f"    ok  {key} agrees with VERIFY_{screen}.txt")


def read_result(kind, screen, cols=None):
    """One results/<kind>_<screen>.csv, keeping pairs that passed pairwise QC."""
    if SELFTEST:
        return SYN[kind, screen].copy()
    f = os.path.join(RES, f"{kind}_{screen}.csv")
    if not os.path.exists(f):
        src = "09_signatures.R" if kind.startswith("signature") else "08_verify.R"
        sys.exit(f"missing {f}\n  run: Rscript scripts/{src} {screen}")
    d = pd.read_csv(f, low_memory=False, usecols=cols)
    if "pass_qc" in d.columns:
        d = d[as_bool(d["pass_qc"])].reset_index(drop=True)
    return d


_disc = {}
def discovery(screen):
    if screen not in _disc:
        d = read_result("discovery_all", screen,
                        ["grna_target", "pass_qc", "p_value", "log_2_fold_change",
                         "significant", "response_symbol"])
        d["sig"] = as_bool(d["significant"])
        _disc[screen] = d
    return _disc[screen]


# ======================================================== synthetic data
def make_synthetic():
    """Values of the right shape, for --selftest only. All invented.

    Includes the awkward real cases: p-values at sceptre's 1e-250 limit in one
    screen and not the other, exactly one false positive in GWAS and none in
    RQC, a specificity near zero, long target names, and a pile of undetected
    genes at the origin of the expression figure.
    """
    rng = np.random.default_rng(0)
    names = {"GWAS": "MADD SND1 SGSM2 PELO MPHOSPH9 ABCC8 KCNJ11 GRB14 IRF2BP1 WFS1 "
                     "CAMK2B ANKH POC5 MLX COBLL1 MINDY1 CEP68 PNPLA3 SLC30A8 GIPR "
                     "SCTR PIM3 PLCB3 G6PC2 ZHX3 KIF9 KCNK16 ZZEF1 ANKRD36C ARAP1 CPA1 "
                     "PTPRT PCSK1 THADA C17orf58 CALCOCO2 KLHL42 SLC16A11 TPCN2 GPSM1 "
                     "SFI1 PAX4".split(),
             "RQC": "RACK1 ABCE1 HSPA9 RPL26 XRN1 GIGYF2 ASCC3 EDF1 LTN1 ASCC1 ABCF2 "
                    "GTPBP2 GCN1 HSP90B1 MAP3K20 PTRH1 RCHY1 HBS1L TCF25 KLHDC10 PELO "
                    "ZNF598 ZZEF1 N4BP2 NEMF TRIP4 EIF2AK4 HSPA4 ASCC2".split()}
    out = {}
    for s, tg in names.items():
        p = rng.uniform(1e-4, 1, 5000)
        if s == "GWAS":
            p[0] = 4e-7
        out["calibration", s] = pd.DataFrame(dict(p_value=p, significant=p < 2e-5))
        top = 250 if s == "GWAS" else 119
        q = 10.0 ** -np.linspace(4, top, len(tg))
        out["power_check", s] = pd.DataFrame(dict(
            grna_target=tg, p_value=np.maximum(q, P_LIMIT),
            log_2_fold_change=rng.normal(-2.2, 0.3, len(tg))))
        n, k = 60_000, 900
        p = np.concatenate([10 ** -(3 + rng.exponential(top / 9, k)),
                            rng.uniform(1.1e-3, 1, n - k)])
        p[:2] = 10.0 ** -(top - 3.0), 10.0 ** -(0.75 * top if s == "GWAS" else top - 8)
        lfc = rng.normal(0, 0.15, n) + np.where(p < 1e-3, rng.choice([-.5, .5], n), 0)
        lfc[:2] = (0.53, -1.53) if s == "GWAS" else (-1.19, -2.22)
        lfc[2:4] = (-2.8, 2.3) if s == "GWAS" else (-3.2, 3.9)      # the real range
        # hit counts and similarities near the real ones for the labelled targets
        big = dict(MADD=.45, SGSM2=.06, ABCC8=.04, KCNJ11=.033, ZZEF1=.012,
                   RACK1=.33, ABCE1=.26, EDF1=.03)
        w = np.array([big.get(t, 0.01) for t in tg]); w /= w.sum()
        lift = {frozenset(q): v for q, v in ((("MADD", "SGSM2"), .30),
                (("ABCC8", "KCNJ11"), .28), (("ABCE1", "RACK1"), .42))}
        out["discovery_all", s] = pd.DataFrame(dict(
            grna_target=rng.choice(tg, n, p=w), p_value=p, log_2_fold_change=lfc,
            significant=p < 1e-3, response_symbol="LNGGEN1"))
        rows = [(a, b, lift.get(frozenset((a, b)), rng.normal(0.08, 0.04)), 15_000)
                for i, a in enumerate(sorted(tg)) for b in sorted(tg)[i + 1:]]
        out["signature_correlations", s] = pd.DataFrame(
            rows, columns=["a", "b", "rho", "n_genes"])
    ex = []
    for s, n, k in (("GWAS", 61, 7), ("RQC", 40, 1)):
        g = list(dict.fromkeys(["IGF2BP2", "PPARG"] * (s == "GWAS") + names[s]))
        g = (g + [f"GENE{i}" for i in range(99)])[:n]
        named = dict(PPARG=(0, 42), IGF2BP2=(2, 91), MACF1=(97, 94), ANKH=(80, 61),
                     ZZEF1=(74, 46), PELO=(34, 64), ASCC2=(50, 52), EDF1=(93, 96),
                     RACK1=(97, 99))
        # random points stay clear of the labelled ones, as they do in the data
        q = rng.uniform(16, 99, (4000, 2))
        far = [np.hypot((q[:, 0] - x) / 32, (q[:, 1] - y) / 22) > 1
               for x, y in named.values()]
        b, o = q[np.all(far, axis=0)][:n].T.copy()
        b[-k:], o[-k:] = rng.uniform(0, 3, k), rng.uniform(0, 3, k)
        for t, xy in named.items():
            if t in g[:-k]:
                b[g.index(t)], o[g.index(t)] = xy
        ex.append(pd.DataFrame(dict(gene=g, screen=s, beta_pct=b, bone_pct=o)))
    return out, pd.concat(ex, ignore_index=True)


# ================================================ calibration QQ (negatives)
def fig_calibration(screen):
    """Are the negative-control p-values uniform?

    Each point is one negative-control pair: a non-targeting guide, treated as
    if it were a target, tested against a randomly drawn gene. Nothing was
    perturbed, so the points should follow the diagonal. The band is pointwise
    (each order statistic's own Beta distribution). Sorted p-values are
    strongly correlated, so an excursion comes as a RUN of points.
    """
    from scipy.stats import beta, kstest
    d = read_result("calibration", screen)
    nsig = int(as_bool(d["significant"]).sum())
    p = np.sort(d.p_value.dropna().values); n = len(p)
    med, frac = float(np.median(p)), float((p < P_CUT).mean())
    ks = kstest(p, "uniform", method="asymp")
    print(f"  {screen}: {n:,} null pairs, median p {med:.4f}, fraction < 0.05 "
          f"{frac:.4f}, significant {nsig}, KS D {ks.statistic:.4f} p {ks.pvalue:.3f}")
    agree(screen, "median p", med, 6e-5)
    agree(screen, "fraction p < 0.05", frac, 6e-5)
    agree(screen, "false positives", nsig)
    agree(screen, "KS D", ks.statistic, 6e-5)
    agree(screen, "KS p", ks.pvalue, 6e-4)

    k = np.arange(1, n + 1)
    e, o = nlp(k / (n + 1)), nlp(p)
    lo, hi = nlp(beta.ppf(0.975, k, n - k + 1)), nlp(beta.ppf(0.025, k, n - k + 1))
    tail = (o > hi) & (e > 2)
    obs, exp = int((p < 1e-3).sum()), n * 1e-3
    print(f"    points above the band beyond x = 2: {int(tail.sum())}; "
          f"p < 0.001: {obs} observed, {exp:.0f} expected")

    fig, (ax, side) = plt.subplots(1, 2, figsize=(fs.WIDTH_FULL, 4.3),
                                   layout="constrained", width_ratios=[1.35, 1])
    ax.fill_between(e, lo, hi, color=fs.BAND, lw=0, zorder=1)
    ax.plot([0, e.max()], [0, e.max()], color=fs.NULL_LIN, lw=1.2, zorder=3)
    ax.scatter(e, o, s=7, c=fs.POS_CTRL, edgecolors="none", zorder=4)
    for i in range(nsig):
        ax.scatter(e[i], o[i], s=60, facecolors="none", edgecolors=fs.INK, lw=1, zorder=5)
    if nsig:
        label(ax, f"the {nsig} pair called\nsignificant at BH {ALPHA}",
              (e[0], o[0]), (-22, -4))
    # one vertical range for both screens, so the two figures can be compared
    top = max(nlp(read_result("calibration", s).p_value.min()) for s in SCREENS)
    ax.set(xlabel="expected $-\\log_{10}$(p) if nothing is real",
           ylabel="observed $-\\log_{10}$(p)\n(same range in the GWAS and RQC figures)",
           ylim=(-0.05 * top, 1.08 * top))
    ax.set_title("Null p-values follow the line, with a mild\nexcess in the far tail"
                 if tail.sum() >= 5 else
                 "Null p-values follow the line\nall the way into the tail", loc="left")

    side.axis("off"); side.set(xticks=[], yticks=[])
    side.legend(handles=[
        Line2D([], [], marker="o", ls="", ms=4, color=fs.POS_CTRL,
               label="one negative-control pair"),
        Line2D([], [], color=fs.NULL_LIN, lw=1.2, label="null expectation"),
        Patch(color=fs.BAND, label="95% band, point by point")],
        loc="upper left", bbox_to_anchor=(0, 1.0), borderaxespad=0)
    txt = (f"How a pair is made\n"
           f"a non-targeting guide against a\nrandomly drawn gene: nothing was\n"
           f"knocked down, so points should\nlie on the line\n\n"
           f"Whole distribution\n"
           f"median p  {med:.3f}  (expected 0.5)\n"
           f"fraction p < 0.05  {frac:.3f}  (expected 0.05)\n"
           f"KS test vs uniform  p = {ks.pvalue:.3f}\n\n"
           f"Tail\n"
           f"p < 0.001  {obs} pairs  (expected {exp:.0f})\n"
           f"significant at BH {ALPHA}  {nsig} of {n:,}")
    fs.note(side, txt, (0, 0.76), linespacing=1.35)
    fs.stage_title(fig, screen, "negative-control p-values against a uniform null",
                   "after cell and pairwise QC", f"{n:,} pairs")
    save(fig, f"calibration_qq_{screen}.png")


# ================================================ positive vs negative controls
def density_jitter(y, width, rng):
    """Horizontal jitter as wide as the local density, so a blob shows shape."""
    h, b = np.histogram(y, bins=60, density=True)
    h = np.convolve(h, np.ones(3) / 3, mode="same")
    w = np.interp(y, (b[1:] + b[:-1]) / 2, h / h.max())
    return rng.uniform(-1, 1, len(y)) * np.maximum(w, 0.02) * width


def fig_controls(screen):
    """Positive controls: each target against ITS OWN gene; the answer is yes.
    Negative controls: non-targeting guides against random genes; it is no."""
    pos, neg = read_result("power_check", screen), read_result("calibration", screen)
    pp, pn = pos.p_value.values, neg.p_value.dropna().values
    kd = int(((pos.log_2_fold_change < LFC_CUT) & (pos.p_value < P_CUT)).sum())
    med = float(pos.log_2_fold_change.median())
    nsig = int(as_bool(neg["significant"]).sum())
    at_limit = int((pp <= P_LIMIT).sum())
    # The p-value a null pair had to beat: BH's line at the last rejected rank,
    # or at rank 1 when nothing was rejected.
    cut = ALPHA * max(nsig, 1) / len(pn)
    print(f"  {screen}: knockdown in {kd} of {len(pos)}, median log2FC {med:.2f}; "
          f"smallest p {pp.min():.1e}, {at_limit} at the {P_LIMIT:g} limit; "
          f"nulls called {nsig} of {len(pn):,}, BH cutoff p = {cut:.1e}")
    agree(screen, "knockdowns", kd)
    agree(screen, "median log2FC", round(med, 2), 1e-9)
    agree(screen, "false positives", nsig)

    rng = np.random.default_rng(0)
    fig, (a, b) = plt.subplots(1, 2, figsize=(fs.WIDTH_FULL, 4.3), layout="constrained")
    a.scatter(rng.uniform(-0.2, 0.2, len(pp)), nlp(pp), s=22, c=fs.POS_CTRL,
              edgecolors="white", linewidths=0.4, zorder=3)
    a.scatter(1 + density_jitter(nlp(pn), 0.3, rng), nlp(pn), s=4, c=fs.NEG_CTRL,
              edgecolors="none", zorder=3)
    a.set(xlim=(-0.5, 1.5), ylim=(-0.03 * nlp(pp).max(), nlp(pp).max() * 1.2),
          ylabel="$-\\log_{10}$(p)   (higher = stronger evidence)")
    a.set_xticks([0, 1])
    a.set_xticklabels([f"positive control\ntarget vs\nits own gene\nn = {len(pp)}",
                       f"negative control\nnon-targeting guide\nvs random gene\n"
                       f"n = {len(pn):,}"])
    if at_limit:
        a.axhline(nlp(P_LIMIT), ls=":", lw=0.9, color=fs.FAINT, zorder=1)
        fs.note(a, f"dotted: SCEPTRE's numerical limit,\np = 1e-250 ({at_limit} targets "
                   f"sit on it)", (0.02, 0.99))
    else:
        fs.note(a, f"smallest p = {fs.sci_p(pp.min())}; no target\nreaches SCEPTRE's "
                   f"1e-250 limit", (0.02, 0.99))
    fs.note(a, f"median log$_2$ fold\nchange {med:.2f}".replace("-", "\u2212"),
            (0.55, 0.62))
    fs.panel(a, "a", (f"All {kd} targets lower their own gene" if kd == len(pp) else
                      f"{kd} of {len(pp)} targets lower their own gene"))

    y = nlp(pn); hit = pn <= cut
    b.scatter(density_jitter(y, 0.4, rng)[~hit], y[~hit], s=4, c=fs.NEG_CTRL,
              edgecolors="none", zorder=3)
    b.scatter(np.zeros(hit.sum()), y[hit], s=36, c=fs.NEG_CTRL, edgecolors=fs.INK,
              linewidths=1, zorder=4)
    for yy in y[hit]:
        label(b, "the one false positive" if nsig == 1 else "false positive",
              (0, yy), (12, 0))
    b.axhline(nlp(cut), ls="--", lw=1, color=fs.INK, zorder=2)
    b.annotate(f"BH {ALPHA} cutoff, p = {fs.sci_p(cut)}", (0.58, nlp(cut)),
               textcoords="offset points", xytext=(0, 4), ha="right", fontsize=small(),
               color=fs.INK)
    b.set(xlim=(-0.6, 0.6), ylim=(-0.2, 7), xticks=[],
          xlabel="negative controls only\n(width of the cloud = how many pairs)",
          ylabel="$-\\log_{10}$(p)   (zoomed in: 0 to 7)")
    fs.panel(b, "b", f"{nsig} of {len(pn):,} null pairs "
             f"{'is' if nsig == 1 else 'are'} significant")
    fs.stage_title(fig, screen, "evidence where the answer is known",
                   "after guide filtering and pairwise QC",
                   f"{len(pp)} positive, {len(pn):,} negative control pairs")
    save(fig, f"controls_{screen}.png")


# ================================================ discovery QQ and volcano
def fig_discovery(screen):
    """What the real perturbations found. Here, unlike in the calibration QQ
    plot, rising above the diagonal is the signal."""
    d = discovery(screen)
    p, lfc, sig = d.p_value.values, d.log_2_fold_change.values, d.sig.values
    n, k = len(p), int(sig.sum())
    cut = p[sig].max()
    assert cut < p[~sig].min(), "significance is not a single p cutoff"
    print(f"  {screen}: {n:,} pairs, {k:,} significant ({100*k/n:.3f}%); every pair "
          f"with p <= {cut:.6f} is significant and no other; smallest |log2FC| "
          f"among them {np.abs(lfc[sig]).min():.4f}")
    agree(screen, "pairs passing QC", n)
    agree(screen, "significant pairs", k)

    fig, (a, b) = plt.subplots(1, 2, figsize=(fs.WIDTH_FULL, 4.2), layout="constrained",
                               sharey=True)
    o = np.sort(p); e = nlp(np.arange(1, n + 1) / (n + 1)); o = nlp(o)
    top = o.max()
    # Opaque points: with transparency the isolated tail points, which are the
    # strongest hits, came out as the faintest marks on the figure.
    a.scatter(e[k:], o[k:], s=6, c=fs.NOT_SIG, edgecolors="none", zorder=3)
    a.scatter(e[:k], o[:k], s=9, c=fs.SIG, edgecolors="none", zorder=4)
    a.plot([0, e.max()], [0, e.max()], color=fs.NULL_LIN, lw=1.4, zorder=5)
    a.set(xlabel="expected $-\\log_{10}$(p) if nothing were real",
          ylabel="observed $-\\log_{10}$(p)\n(range differs between GWAS and RQC)",
          ylim=(-0.03 * top, 1.22 * top))
    fs.panel(a, "a", "Far more small p-values than chance")
    fs.note(a, "rising ABOVE the red line\nis the signal here", (0.04, 0.99))

    b.axvline(0, color=fs.FAINT, lw=0.9, zorder=1)
    b.scatter(lfc[~sig], nlp(p[~sig]), s=6, c=fs.NOT_SIG, edgecolors="none", zorder=3)
    b.scatter(lfc[sig], nlp(p[sig]), s=9, c=fs.SIG, edgecolors="none", zorder=4)
    b.axhline(nlp(cut), color=fs.INK, lw=0.8, ls="--", zorder=5)
    m = np.abs(lfc).max() * 1.08
    b.set(xlim=(-m, m), xlabel="log$_2$ fold change (left = gene goes down)\n"
          "gap at 0 = change too small to detect")
    b.tick_params(labelleft=True)
    up = int((lfc[sig] > 0).sum())
    fs.panel(b, "b", f"{up:,} hits go up, {k - up:,} go down")
    # placed so that neither label crosses the line at 0
    offs = {"GWAS": ((12, 0), (0, 20)), "RQC": ((0, 20), (0, -22))}[screen]
    for i, off in zip(np.argsort(p)[:2], offs):
        label(b, f"{d.grna_target[i]}\n\u2192 {d.response_symbol[i]}",
              (lfc[i], nlp(p[i])), off, ha=None if off[0] else "center")
    fig.legend(handles=[
        Line2D([], [], marker="o", ls="", ms=5, color=fs.SIG,
               label=f"significant at BH {ALPHA} ({k:,})"),
        Line2D([], [], marker="o", ls="", ms=5, color=fs.NOT_SIG,
               label=f"not significant ({n - k:,})"),
        Line2D([], [], color=fs.NULL_LIN, lw=1.4, label="if nothing were real"),
        Line2D([], [], color=fs.INK, lw=0.8, ls="--",
               label=f"BH cutoff for this screen, p = {cut:.4f}")],
        loc="outside lower center", ncols=2, title_fontsize=small(),
        title="labels in b: gene knocked down \u2192 gene whose expression changed")
    fs.stage_title(fig, screen, "real perturbations, target-gene pairs that passed "
                   "pairwise QC", "own-gene pairs excluded", f"{n:,} pairs")
    save(fig, f"discovery_{screen}.png")


# ================================================ signature results
def specificity(screen):
    """Per-target ceiling table and per-pair specificity."""
    cs = read_result("signature_correlations", screen)
    hits = discovery(screen).loc[lambda d: d.sig, "grna_target"].value_counts().to_dict()
    agree(screen, "hits", hits)
    tg = sorted(set(cs.a) | set(cs.b))
    r = {t: cs.rho[(cs.a == t) | (cs.b == t)] for t in tg}
    T = pd.DataFrame(dict(hits=[hits.get(t, 0) for t in tg],
                          max_rho=[r[t].max() for t in tg]), index=tg)
    T = T[T.hits > 0]
    cs["z_a"] = [(v - r[x].mean()) / r[x].std() for x, v in zip(cs.a, cs.rho)]
    cs["z_b"] = [(v - r[x].mean()) / r[x].std() for x, v in zip(cs.b, cs.rho)]
    cs["spec"] = cs[["z_a", "z_b"]].min(axis=1)
    cs = cs.sort_values("spec", ascending=False).reset_index(drop=True)
    cs["spec_rank"] = cs.index + 1
    return T, cs


def is_pair(r, x, y):
    return {r.a, r.b} == {x, y}


def fig_specificity(screen):
    from scipy.stats import spearmanr
    T, cs = specificity(screen)
    if not SELFTEST:
        cs.to_csv(os.path.join(RES, f"signature_specificity_{screen}.csv"), index=False)
    top5 = T.hits.sort_values(ascending=False).head(5)
    rc, pc = spearmanr(np.log10(T.hits), T.max_rho)
    print(f"  {screen}: top targets " + ", ".join(f"{t} {h}" for t, h in top5.items()) +
          f" ({100*top5.iloc[0]/T.hits.sum():.0f}% of hits from {top5.index[0]}); "
          f"ceiling Spearman {rc:+.3f}, p {pc:.1e}")

    # shown: the three most specific pairs, named pairs that exist in this
    # screen, and the least specific one for contrast
    named = [("LTN1", "ZZEF1"), ("EDF1", "ZZEF1"), ("HBS1L", "PELO"), ("ABCC8", "KCNJ11")]
    keep = [i for i, r in cs.iterrows() if i < 3 or i == len(cs) - 1
            or any(is_pair(r, *q) for q in named)]
    ch = cs.loc[keep]
    for r in ch.itertuples():
        print(f"    {r.a}-{r.b}: {r.spec:+.2f}, rank {r.spec_rank} of {len(cs)}")

    fig, (a, b) = plt.subplots(1, 2, figsize=(fs.WIDTH_FULL, 4.3), layout="constrained",
                               width_ratios=[0.88, 1])
    col = fs.SCREEN[screen]
    a.scatter(T.hits, T.max_rho, s=30, c=col, edgecolors="white", linewidths=0.5, zorder=3)
    offs = {"GWAS": {"MADD": (3, -18), "SGSM2": (-14, 8), "ABCC8": (14, -7),
                     "KCNJ11": (-22, -5), "ZZEF1": (34, -14)},
            "RQC":  {"RACK1": (3, -18), "ABCE1": (-16, 6), "EDF1": (0, 28),
                     "ZZEF1": (-8, 32)}}[screen]
    for t, off in offs.items():
        if t in T.index:
            label(a, t, (T.hits[t], T.max_rho[t]), off, ring=30)
    a.set_xscale("log")
    a.set_xlim(T.hits.min() / 2.8, T.hits.max() * 4)
    span = T.max_rho.max() - T.max_rho.min()
    a.set_ylim(T.max_rho.min() - 0.08 * span, T.max_rho.max() + 0.24 * span)
    a.set(xlabel=fs.log_label("significant hits for each target"),
          ylabel="each target's highest correlation\nwith any other target")
    fs.panel(a, "a", "The problem: targets with few\nhits score lower")
    fs.note(a, f"Spearman {rc:+.2f}, p = {fs.sci_p(pc)}", (0.03, 0.99))

    val = ch.spec.tolist(); y = np.arange(len(val))[::-1]
    lo, hi = min(val + [0]) - 0.4, max(val + [0]) + 1.5
    link = [is_pair(r, "EDF1", "ZZEF1") for r in ch.itertuples()]
    b.barh(y, fs.visible_stub(val, hi - lo, 0.012), height=0.62, zorder=3,
           color=[fs.NEG_CTRL if l else fs.GREY if v < 0 else col
                  for l, v in zip(link, val)])
    b.axvline(0, color=fs.INK, lw=0.9, zorder=4)
    b.set_xlim(lo, hi)
    b.set_yticks(y)
    b.set_yticklabels([f"{r.a}-{r.b}\nrank {r.spec_rank} of {len(cs)}"
                       for r in ch.itertuples()])
    fs.bar_labels(b, y, val)
    b.set_xlabel("specificity (lower of the partners' z-scores)\n"
                 "0 = ordinary for both; higher = more alike")
    best = ch.iloc[0]
    if any(link) and abs(ch.spec[link].iloc[0]) < 0.5:
        t = "ZZEF1-EDF1 is ordinary for both genes"
    else:
        t = f"{best.a}-{best.b} is the most specific pair"
    fs.panel(b, "b", f"Corrected for each target's ceiling:\n{t}")
    h = [Patch(color=col, label="more alike than usual"),
         Patch(color=fs.GREY, label="less alike than usual")]
    if any(link):
        h.append(Patch(color=fs.NEG_CTRL, label="ZZEF1-EDF1, linked by the source paper"))
    fig.legend(handles=h, loc="outside lower right", ncols=3)
    fs.stage_title(fig, screen, "how alike the knockdown signatures are, before (a) and "
                   "after (b) removing each target's own ceiling", "after pairwise QC",
                   f"{len(T)} targets, {len(cs)} pairs")
    save(fig, f"specificity_{screen}.png")


def fig_heatmap(screen):
    from scipy.cluster.hierarchy import linkage, leaves_list
    from scipy.spatial.distance import squareform
    every = {s: read_result("signature_correlations", s) for s in SCREENS}
    cs = every[screen]
    # One colour scale for both screens, spanning what the data actually cover.
    vmin = np.floor(100 * min(d.rho.min() for d in every.values())) / 100
    vmax = np.ceil(100 * max(d.rho.max() for d in every.values())) / 100
    tg = sorted(set(cs.a) | set(cs.b)); n = len(tg); ix = {t: i for i, t in enumerate(tg)}
    C = np.full((n, n), np.nan)
    for x, y, r in zip(cs.a, cs.b, cs.rho):
        C[ix[x], ix[y]] = C[ix[y], ix[x]] = r
    D = 1 - np.nan_to_num(C, nan=0.0); np.fill_diagonal(D, 0)
    order = leaves_list(linkage(squareform(D, checks=False), method="average"))
    lab = [tg[i] for i in order]; M = C[np.ix_(order, order)]
    print(f"  {screen}: {len(cs)} pairs, rho {cs.rho.min():.3f} to {cs.rho.max():.3f}, "
          f"shared scale {vmin:.2f} to {vmax:.2f}, genes per pair "
          f"{cs.n_genes.min():,} to {cs.n_genes.max():,}")

    # Diverging map cut to the data's range: white stays at exactly 0 and equal
    # steps in rho stay equal steps in colour.
    full = plt.get_cmap("RdBu_r"); m = max(abs(vmin), vmax)
    cmap = LinearSegmentedColormap.from_list(
        "cut", full(0.5 + 0.5 * np.linspace(vmin, vmax, 256) / m))
    cmap.set_bad("#8a8a8a")
    fig, ax = plt.subplots(figsize=(fs.WIDTH_FULL, 8.0), layout="constrained")
    im = ax.imshow(M, cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest")
    ax.set_xticks(range(n)); ax.set_xticklabels(lab, rotation=90, fontsize=fs.MIN_PT + .2)
    ax.set_yticks(range(n)); ax.set_yticklabels(lab, fontsize=fs.MIN_PT + .2)
    ax.tick_params(length=2)
    ax.spines[:].set_visible(False)
    top = cs.sort_values("rho", ascending=False).head(2)
    boxes = [(r.a, r.b, "-") for r in top.itertuples()]
    if {"ZZEF1", "EDF1"} <= set(lab):
        boxes.append(("ZZEF1", "EDF1", (0, (1.6, 1))))
    for x, y, ls in boxes:
        i, j = lab.index(x), lab.index(y)
        for px, py in ((i, j), (j, i)):
            for c, lw, st in (("white", 4.2, "-"), (fs.INK, 2.0, ls)):
                ax.add_patch(Rectangle((px - .5, py - .5), 1, 1, fill=False, ec=c,
                                       lw=lw, ls=st, zorder=5))
    names = [f"{r.a}-{r.b}" for r in top.itertuples()]
    ax.set_title(f"{names[0]} and {names[1]} are the most alike", loc="left")
    ax.set_xlabel("rows and columns are the same knocked-down TARGETS, not measured "
                  "genes, so the matrix is\nsymmetric; ordered by hierarchical "
                  "clustering (neighbours are similar), not alphabetically")
    cb = fig.colorbar(im, ax=ax, location="bottom", shrink=0.7, pad=0.02, aspect=32)
    cb.set_ticks([t for t in (0, 0.1, 0.2, 0.3) if vmin <= t <= vmax])
    cb.ax.xaxis.set_major_formatter("{x:.1f}")
    cb.set_label(f"Spearman correlation of two signatures. Same colour scale in the GWAS "
                 f"and RQC figures;\n{screen} spans {cs.rho.min():.2f} to "
                 f"{cs.rho.max():.2f}".replace("-0", "\u22120"))
    h = [Patch(fc="white", ec=fs.INK, lw=1.8, label="two highest correlations"),
         Patch(fc="#8a8a8a", label="target with itself, not computed")]
    if len(boxes) == 3:
        h.insert(1, Patch(fc="white", ec=fs.INK, lw=1.8, ls=(0, (1.6, 1)),
                          label="ZZEF1-EDF1, did not stand out"))
    fig.legend(handles=h, loc="outside lower center", ncols=3)
    fs.stage_title(fig, screen, "similarity of knockdown signatures (a signature is one "
                   "target's log2 fold changes across all tested genes)",
                   "after pairwise QC", f"{n} targets, {len(cs)} pairs")
    save(fig, f"signature_heatmap_{screen}.png")


# ================================================ beta cells vs osteoblasts
def read_features(lib):
    with gzip.open(os.path.join(DATA, "GSE273677", lib, "features.tsv.gz"), "rt") as fh:
        return [line.rstrip("\n").split("\t") for line in fh]


def targets_of(lib):
    """perturbation target names, guide suffix stripped, non-targeting dropped"""
    out = set()
    for f in read_features(lib):
        if len(f) >= 3 and f[2] == "CRISPR Guide Capture":
            m = re.match(r"^(.*)-(\d+)$", f[1])
            if m and "non-targeting" not in m.group(1).lower():
                out.add(m.group(1))
    return sorted(out)


def load_expression():
    """Detection rate of every screened gene in both cell types."""
    if SELFTEST:
        return SYN_EXPR.copy(), 8000
    import h5py
    h5 = glob.glob(os.path.join(DATA, "GSE261283", "*.h5seurat"))
    mtx = os.path.join(DATA, "GSE273677", "GWAS-rep1", "matrix.mtx.gz")
    if not h5 or not os.path.exists(mtx):
        sys.exit("missing GSE261283 .h5seurat or GWAS-rep1 matrix: run 01_download.py")
    feats = read_features("GWAS-rep1")
    ids, sym2ens = [f[0] for f in feats], {}
    for f in feats:
        if len(f) >= 3 and f[2] == "Gene Expression":
            sym2ens.setdefault(f[1], f[0])

    with gzip.open(mtx, "rt") as fh:
        ln = fh.readline()
        while ln.startswith("%"):
            ln = fh.readline()
        nr, nc, _ = (int(x) for x in ln.split())
    cnt = np.zeros(nr + 1, dtype=np.int64)
    for c in pd.read_csv(mtx, sep=r"\s+", skiprows=3, header=None, usecols=[0],
                         dtype=np.int32, chunksize=8_000_000, engine="c",
                         compression="gzip"):
        cnt += np.bincount(c[0].values, minlength=nr + 1)
    beta = pd.DataFrame(dict(ens=ids, pct=100 * cnt[1:] / nc))
    beta = beta.drop_duplicates("ens").set_index("ens").pct

    # The depositor's own per-gene detection counts. They were computed before
    # the depositor's cell filter (the largest exceeds the number of cells in
    # the file), so the true denominator is unknown. The largest count bounds
    # it from below, which makes these percentages upper bounds.
    with h5py.File(h5[0], "r") as f:
        bf = [x.decode() if isinstance(x, bytes) else str(x)
              for x in f["/assays/RNA/features"][:]]
        ng = f["/assays/RNA/meta.features/n_cells_by_counts"][:].astype(np.int64)
        kept = f["/cell.names"].shape[0]
    bone = pd.DataFrame(dict(ens=bf, pct=100 * ng / ng.max()))
    bone = bone.drop_duplicates("ens").set_index("ens").pct
    print(f"  beta cells: {nc:,} (GWAS-rep1); osteoblasts: at least {ng.max():,} "
          f"before the depositor's filter, {kept:,} after")
    rows = [dict(gene=g, screen=s, ens=sym2ens.get(g),
                 beta_pct=float(beta.get(sym2ens.get(g), np.nan)),
                 bone_pct=float(bone.get(sym2ens.get(g), np.nan)))
            for s in SCREENS for g in targets_of(f"{s}-rep1")]
    d = pd.DataFrame(rows)
    if d[["beta_pct", "bone_pct"]].isna().any().any():
        sys.exit("some screened genes have no expression value:\n" +
                 d[d.isna().any(axis=1)].to_string())
    return d, nc


def fig_bone():
    d, nc = load_expression()
    x, y = d.beta_pct >= CUT_EXPR, d.bone_pct >= CUT_EXPR
    d["class"] = np.select([x & y, x & ~y, ~x & y],
                           ["both", "islet only", "bone only"], "neither")
    if not SELFTEST:
        d.to_csv(os.path.join(RES, "t2d_rqc_bone_islet_expression.csv"), index=False)
    n = {s: d[d.screen == s]["class"].value_counts().to_dict() for s in SCREENS}
    print(f"  {n}")
    style = {"both": ("#1b5e9c", "o", "both"),
             "islet only": ("#d4762a", "s", "\u03b2 cells only"),
             "bone only": ("#b02a4a", "D", "osteoblasts only"),
             "neither": ("#5f5f5f", "^", "neither")}
    offs = {"GWAS": {"PPARG": (16, -12), "IGF2BP2": (16, -14), "MACF1": (-20, 10),
                     "ANKH": (15, -8), "ZZEF1": (12, -16), "PELO": (8, 14),
                     "ASCC2": (-14, -14)},
            "RQC": {"ZZEF1": (14, -14), "PELO": (8, 14), "ASCC2": (-28, 4),
                    "EDF1": (-32, 0), "RACK1": (-24, 13)}}
    fig, axes = plt.subplots(1, 2, figsize=(fs.WIDTH_FULL, 4.5), layout="constrained",
                             sharey=True)
    for ax, s, letter in zip(axes, SCREENS, "ab"):
        g = d[d.screen == s]
        for c, (colr, mk, _) in style.items():
            q = g[g["class"] == c]
            hollow = c == "neither"      # hollow, so a pile shows its members
            ax.scatter(q.beta_pct, q.bone_pct, s=30, marker=mk,
                       facecolors="none" if hollow else colr,
                       edgecolors=colr if hollow else "white",
                       linewidths=0.9 if hollow else 0.5, zorder=3)
        ax.axvline(CUT_EXPR, ls="--", lw=0.8, color=fs.FAINT, zorder=1)
        ax.axhline(CUT_EXPR, ls="--", lw=0.8, color=fs.FAINT, zorder=1)
        ax.annotate(f"{CUT_EXPR:.0f}% cutoff", (114, CUT_EXPR), xytext=(0, 5),
                    textcoords="offset points", ha="right", fontsize=small(),
                    color=fs.GREY)
        for t, off in offs[s].items():
            r = g[g.gene == t]
            if len(r):
                label(ax, t, (r.beta_pct.iloc[0], r.bone_pct.iloc[0]), off, ring=30)
        none = sorted(g.gene[g["class"] == "neither"])
        fs.note(ax, textwrap.fill(f"neither ({len(none)}): " + ", ".join(none), 34),
                (0.10, 1.0))
        ax.set(xlim=(-6, 114), ylim=(-6, 128), xticks=range(0, 101, 25),
               yticks=range(0, 101, 25),
               xlabel=f"\u03b2 cells detecting the gene (%)\nEndoC-\u03b2H1, GWAS-rep1, "
                      f"{nc:,} cells")
        fs.panel(ax, letter, f"{s}: {n[s].get('both', 0)} of {len(g)} detected in both")
    axes[0].set_ylabel("osteoblasts detecting the gene (%)\nhFOB 1.19, GSE261283")
    axes[1].tick_params(labelleft=True)
    fig.legend(handles=[Line2D([], [], ls="", marker=mk, ms=5.5, color=c,
                               mfc="none" if k == "neither" else c,
                               label=f"{name}: GWAS {n['GWAS'].get(k, 0)}, "
                                     f"RQC {n['RQC'].get(k, 0)}")
                        for k, (c, mk, name) in style.items()],
               loc="outside lower center", ncols=2,
               title=f"detected in at least {CUT_EXPR:.0f}% of cells in",
               title_fontsize=small())
    fs.stage_title(fig, None, "where the screened genes are expressed",
                   "every gene targeted, before any guide filtering",
                   " and ".join(f"{s} {int((d.screen == s).sum())}" for s in SCREENS) +
                   " genes")
    save(fig, "screen_genes_bone_vs_islet.png")


# =================================================================== main
def main():
    global SYN, SYN_EXPR
    fs.apply_style()
    if SELFTEST:
        SYN, SYN_EXPR = make_synthetic()
        print(f"SELFTEST: synthetic data, layout check only. Figures go to {FIGS}.")
    per_screen = {"calibration": fig_calibration, "controls": fig_controls,
                  "discovery": fig_discovery, "specificity": fig_specificity,
                  "heatmap": fig_heatmap}
    for name in ARGS.only or FIGURES:
        print(name)
        if name == "bone":
            fig_bone()
        else:
            for s in ([ARGS.screen] if ARGS.screen else SCREENS):
                per_screen[name](s)
    if PROBLEMS:
        sys.exit("\nlayout problems in: " + ", ".join(PROBLEMS))
    print(f"\ndone - figures in {FIGS}")


if __name__ == "__main__":
    main()
