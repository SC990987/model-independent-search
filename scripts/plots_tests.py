"""Figures for the calibration, injection, comparison, truth, null and closure tests (from the JSON files the tests write).
  python scripts/plots_tests.py STORE inj pbh truth null peaks score score_demo closure dimuon grouping nullweight"""
import sys, os, json, glob, numpy as np; sys.path.insert(0, "."); STORE = sys.argv[1]
from scipy import stats
from mis.style import *; from mis.defs import *
J = lambda n: json.load(open(f".cache/tests_{n}.json"))
def inj():
    f, ax = plt.subplots(1, 2, figsize=(7.4, 3.1), sharey=True)
    for a, n, t in zip(ax, ("region", "peak"), ("Region scan", "Peak on smooth fit")):
        for k, (tot, c, l) in enumerate(((3e3, C[0], "3,000 events"), (1e5, C[1], "100,000 events"))):
            r = [x for x in J("injection_" + n) if x["tot"] == tot]; x = np.array([q["asimov"] for q in r]) + (k - .5) * .12; a.errorbar(x, [q["median"] for q in r], [q["rms"] for q in r], fmt="o", ms=5, color=c, mec="white", mew=.8, lw=1.2, label=l)
        a.plot([0, 9], [0, 9], color=INK2, lw=1.3, ls=(0, (5, 3)), label="recovered = expected"); a.set_title(t); a.set_xlabel(r"expected local significance [$\sigma$]"); a.set_xlim(1.5, 9); a.set_ylim(1.5, 10.5)
    ax[0].set_ylabel(r"recovered, median $\pm$ spread [$\sigma$]"); ax[0].legend(loc="upper left"); save(f, "injection")
def pbh():
    r = J("injection_bh0") + J("injection_bh6"); f, ax = plt.subplots(1, 2, figsize=(6.6, 2.9)); ax[0].plot([q["pbh_lnp"] for q in r], [q["mine_lnp"] for q in r], "o", ms=6, color=C[0], mec="white"); ax[0].plot([0, 110], [0, 110], color=INK2, lw=1.2, ls=(0, (5, 3))); ax[0].set_xlabel(r"pyBumpHunter  $-\ln p$"); ax[0].set_ylabel(r"this code  $-\ln p$"); ax[0].set_title("Local p-value")
    ax[1].plot([q["pbh_global"] for q in r], [q["mine_global"] for q in r], "o", ms=6, color=C[0], mec="white"); ax[1].plot([0, 1], [0, 1], color=INK2, lw=1.2, ls=(0, (5, 3))); ax[1].set_xlabel("pyBumpHunter  global p"); ax[1].set_ylabel("this code  global p"); ax[1].set_title("Global p-value"); f.tight_layout(); save(f, "pybumphunter")
def truth():
    R = J("truth"); T = [t for t in R["table"] if t["reconstructed"] >= 100]; T.sort(key=lambda t: t["eff_of_reconstructed"]); y = np.arange(len(T)); f, ax = plt.subplots(1, 2, figsize=(7.4, 5.6), sharey=True)
    ax[0].barh(y, [t["eff_of_reconstructed"] for t in T], height=.6, color=C[0]); ax[1].barh(y, [t["purity_expected"] or 0 for t in T], height=.6, color=C[1]); ax[0].set_yticks(y, [t["label"] for t in T]); ax[0].set_title("Efficiency: decays with all products\nreconstructed that get the right label"); ax[1].set_title("Purity: labels that are right, all processes\nweighted to 59.7 fb$^{-1}$")
    for a, k in zip(ax, ("eff_of_reconstructed", "purity_expected")):
        a.set_xlim(0, 1.12); a.grid(axis="y", visible=False)
        for i, t in enumerate(T): v = t[k] or 0; a.text(v + .015, i, f"{v:.2f}" if v >= .005 else f"{v:.1g}", va="center", fontsize=7, color=INK)
    tag(ax[1]); f.tight_layout(); save(f, "truth")
def _p(a): return np.array([x["p_global"] for x in a if x["scanned"]])
def null():
    """Global p-values of the region scan when nothing is there: the method of version 2 on all samples, and the complete floor in the world
    of samples whose events stand for at most 10 real ones (in the half that serves as background)."""
    f, ax = plt.subplots(1, 2, figsize=(7.4, 3.0), sharey=True); b = np.linspace(0, 1, 21)
    for a, m, t in zip(ax, ("nullt_0", "nullxft_0_X10"), ("Method of version 2, all samples", "Complete floor, samples up to 10 real/simulated")):
        for l, c, n in (("raw_excl syst", C[0], "ungrouped classes"), ("grouped_excl syst", C[1], "grouped classes")):
            p = _p(J(f"scan_{m}")[l]); h = np.histogram(p, b)[0] / max(len(p), 1) * 20; a.stairs(h, b, color=c, lw=1.8, label=f"{n} ({len(p)})")
        a.axhline(1, color=INK2, lw=1.3, ls=(0, (5, 3))); a.set_title(t, fontsize=8.5); a.set_xlabel("global p-value of a histogram"); a.legend(loc="upper center")
    ax[0].text(.98, 1.06, "chance: 1", ha="right", fontsize=7.5, color=INK2, transform=ax[0].get_yaxis_transform()); ax[0].set_ylabel("histograms / expected by chance"); ax[0].set_xlim(0, 1); tag(ax[1]); save(f, "null")
def peaks():
    s = [a for a in J("scan_peaks_0")["peaks"] if a["scanned"]]; p = np.array([a["p_global"] for a in s]); f, ax = plt.subplots(figsize=(4.6, 2.9)); b = np.linspace(0, 1, 21); ax.stairs(np.histogram(p, b)[0], b, color=C[0], fill=True, alpha=.25); ax.stairs(np.histogram(p, b)[0], b, color=C[0]); ax.axhline(len(p) / 20, color=INK2, lw=1.3, ls=(0, (5, 3)))
    ax.text(.99, len(p) / 20 * 1.05, f"chance: {len(p)/20:.0f}", ha="right", fontsize=7.5, color=INK2); ax.set_xlabel("global p-value of a spectrum (peak finder)"); ax.set_ylabel("spectra"); ax.set_xlim(0, 1); ax.set_title(f"{len(p)} triggered mass spectra"); tag(ax); save(f, "peaks_null")
def shapes():
    sh = json.load(open("config/shapes_2018.json")); T = np.array(sh["lnm_templates"]); print(T.shape, sh["report"].keys())
def score():
    R = J("truth"); f, ax = plt.subplots(figsize=(4.8, 3.2)); x = np.arange(0, 10, .5)
    for h, c in (("Z(mm)", C[0]), ("t(had)", C[1]), ("H(bb)", C[2]), ("Z(tautau)", C[3])):
        d = R["purity_vs_score"][h]; g, w = np.array(d["right"]), np.array(d["wrong"]); t = g + w; k = t > 0; ax.plot(x[k], g[k] / t[k], color=c, label=h)
    ax.set_yscale("log"); ax.set_xlabel("minimum score required"); ax.set_ylabel("fraction of labels that are right"); ax.set_title("Purity against the minimum score", pad=8); ax.legend(); tag(ax); save(f, "purity_score")
def score_demo():
    """S(m), B(m) and the score for two muons of 45 GeV, and for a jet pair of 50 GeV each."""
    from mis import grouping as G; sh = json.load(open("config/shapes_2018.json")); F, cdf, T, ks, ds = G.tables(sh); M = json.load(open("config/year_2018.json"))["pdg"]
    f, ax = plt.subplots(2, 2, figsize=(7.4, 4.4), sharex="col", height_ratios=(1.5, 1))
    for j, (q, h, s, p, r, t) in enumerate(((G.Q_MM, "Z(mm)", None, 45., (60, 120), r"$\mu^+\mu^-$, both $p_T=45$ GeV"), (G.Q_JJ, "W(qq)", None, 50., (30, 160), r"two jets, both $p_T=50$ GeV"))):
        L = sh["report"]["line_shapes"][h]; m0, g = M["Z" if h[0] == "Z" else "W"]; sg = L["median_sigma_GeV"] * L["scale"] / 1.0 if h != "Z(mm)" else L["median_sigma_GeV"]; x = np.linspace(*r, 400); S = np.exp([G.lnvoigt(v, m0, g, sg) for v in x]); B = np.exp([G.lnchance(F, cdf, q, v, .1, .1, p, p, 0.) for v in x])
        a, b = ax[:, j]; a.plot(x, S, color=C[0], label=f"S: real {h[0]}, with resolution"); a.plot(x, B, color=C[1], label="B: unrelated objects"); a.set_title(t); a.legend(loc="upper right"); a.set_ylim(0, S.max() * 1.35); z = np.log(S / B); b.plot(x, z, color=INK); b.axhline(0, color=INK2, lw=1.2, ls=(0, (5, 3))); b.fill_between(x, 0, z, where=z > 0, color=C[2], alpha=.25, lw=0); b.set_xlabel("pair mass [GeV]"); b.set_ylim(-4, z.max() + .8); print(h, "max score", z.max(), "score>0 for", x[z > 0][[0, -1]])
    ax[0, 0].set_ylabel("probability per GeV"); ax[1, 0].set_ylabel(r"score $\ln S/B$"); f.tight_layout(); save(f, "score_demo")
def closure():
    """The histograms in which removed processes are found (or not): pseudo-data, background, and the flagged region. World of the samples
    whose events stand for at most 10 real ones in the background half (the removed process itself is kept), complete floor."""
    from mis.store import Store; S = Store(STORE); c = base; hv = tuple(sorted({S.proc[S.s2p[j]] for j in range(len(S.samples)) if 2 * S.wevent[j] > 10}))
    P = [("Jpsi", ["JpsiPrompt"], (0, comp("Jpsi(mm)"), "grouped"), "M", r"J/$\psi$ removed: 1 J/$\psi(\mu\mu)$ + anything", (2.8, 3.4)), ("Ztautau", ["DY_M50_tautau"], (c(mm=1, tp=1), 0, "raw"), "M", r"Z$\to\tau\tau$ removed: $\mu^-\tau^+$ + anything", (20, 300)),
         ("WZ", ["WZ"], (c(mm=1), comp("Z(mm)"), "grouped"), "M", r"WZ removed: Z($\mu\mu$) + $\mu^-$ + anything", (95, 800)), ("H4l", ["ggH_ZZ", "VBF_ZZ"], (0, comp("H(ZZ)"), "grouped"), "M", r"H$\to$ZZ removed: 1 H(ZZ) + anything", (110, 140))]
    R = J("scan_closurexft_0_X10"); f, ax = plt.subplots(2, 2, figsize=(7.6, 5.6)); print()
    for a, (n, dr, (b, cc, lay), var, t, (lo, hi)) in zip(ax.flat, P):
        i = S.find(b, cc, lay); r = [x for x in R[n]["exclusive"] + R[n]["target"] if x["i"] == i and x["var"] == var]; dd = tuple(p for p in hv if p not in dr)
        A = S.hist(i, var, half=0, trig=1, drop=dd); B = S.hist(i, var, half=1, trig=1, drop=tuple(dr) + dd); e = S.edges(*A[:2], A[2].shape[1]); eb = S.edges(*B[:2], B[2].shape[1]); lam = np.maximum(A[2].sum(0), 0); N = np.random.default_rng([1, i, {"ST": 0, "M": 1, "MET": 2}[var]]).poisson(lam); y = np.maximum(B[2].sum(0), 0); s = np.sqrt(2 * B[3].sum(0))
        a.stairs(y, eb, fill=True, color=C[0], alpha=.35, label="background simulation, process removed"); a.stairs(y + s, eb, baseline=np.maximum(y - s, 1e-9), fill=True, color="none", hatch="////", edgecolor=INK2, lw=0, alpha=.5); x = np.sqrt(e[1:] * e[:-1]); k = N > 0; a.errorbar(x[k], N[k], np.sqrt(N[k]), fmt="o", ms=3, color=INK, lw=.8, label="pseudo-data"); a.set_yscale("log"); a.set_xlim(lo, hi); a.set_title(t, fontsize=8.5); a.set_xlabel("mass [GeV]" if var == "M" else "$S_T$ [GeV]")
        v = np.concatenate([N[(x > lo) & (x < hi)], [1]]); a.set_ylim(max(.3, np.min(v[v > 0]) * .3), v.max() * 40)
        if hi / lo > 3: a.set_xscale("log"); a.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda q, p: f"{q:g}")); a.set_xticks([q for q in (25, 50, 100, 200, 400, 800) if lo <= q <= hi]); a.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        if r and r[0]["scanned"] and r[0]["lo"] >= 0: a.axvspan(r[0]["x0"], r[0]["x1"], color=C[1], alpha=.18, lw=0, label="region found"); print(n, var, {q: r[0].get(q) for q in ("x0", "x1", "n", "b", "sb", "p_global", "p_global_is_limit", "removed_in_region", "p_local")})
        else: print(n, "not scannable", r[:1])
    ax[0, 0].set_ylabel("events per bin"); ax[1, 0].set_ylabel("events per bin"); h, l = ax[0, 1].get_legend_handles_labels(); f.legend(h, l, ncol=3, loc="lower center", bbox_to_anchor=(.5, 1.0)); f.tight_layout(); tag(ax[1, 1]); save(f, "closure")
def dimuon():
    """Peak finder on the triggered dimuon spectrum: pseudo-data with the smooth fit, and significance against mass."""
    from mis import scan as X; from mis.store import Store; S = X._S = Store(STORE); f, ax = plt.subplots(2, 1, figsize=(7.2, 4.4), sharex=True, height_ratios=(1.4, 1)); i = S.find(base(mm=1, mp=1), 0, "raw")
    r = X.peak_job((i, "M", dict(trig=1, full=True, ntoy=2))); h = S.hist(i, "M", trig=1, by="sample"); e = S.edges(h[0], h[1], h[2].shape[1]); W, V = np.maximum(h[2][h[2].sum(1) > 0], 0), h[3][h[2].sum(1) > 0]; N, fr, lost = X.thinned(W, V, np.random.default_rng([1, i])); x = np.sqrt(e[1:] * e[:-1]); k = N > 0; m, z = r["profile"]
    ax[0].stairs(N, e, color=C[0], label=f"pseudo-data, {59.7e3*fr:.2f} pb$^{{-1}}$"); ax[0].set_yscale("log"); ax[0].set_ylabel("events per 1% bin"); ax[0].legend(loc="upper right"); ax[0].set_title("Leading $\\mu^-\\mu^+$ mass, peak finder without simulated background"); ax[1].plot(m, z, color=INK, lw=1.1); ax[1].axhline(5, color=INK2, lw=1.3, ls=(0, (5, 3))); ax[1].text(.45, 6.5, "5$\\sigma$", fontsize=7.5, color=INK2); ax[1].set_ylabel("local significance [$\\sigma$]"); ax[1].set_xlabel("mass [GeV]"); ax[1].set_yscale("symlog", linthresh=5); ax[1].set_yticks([0, 2, 5, 10, 50], ["0", "2", "5", "10", "50"]); ax[1].set_xscale("log"); ax[1].set_xlim(.4, 300); ax[1].xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda q, p: f"{q:g}"))
    big = [(float(m[j]), round(float(z[j]), 1)) for j in range(1, len(m) - 1) if z[j] > 4 and z[j] >= z[max(0, j - 8):j + 9].max()]; print("maxima above 4 sigma:", big, "N", N.sum(), "f", fr, "lost", lost); tag(ax[1]); save(f, "peak_mumu")
def grouping():
    """ttbar alone: e+e- mass of all pairs and of pairs labelled Z(ee); jet-pair mass, where a real W exists."""
    from mis.store import Store; S = Store(STORE); o = [p for p in S.proc if p != "TT"]; f, ax = plt.subplots(1, 2, figsize=(7.6, 3.0))
    for a, raw, lab, (lo, hi), t, l in ((ax[0], [1, 1] + [0] * 13, "Z(ee)", (40, 160), "$e^-e^+$ in $t\\bar{t}$: no real Z", "labelled Z(ee)"), (ax[1], [0] * 7 + [2] + [0] * 7, "W(qq)", (30, 200), "two jets in $t\\bar{t}$: real W exists", "labelled W(qq)")):
        for (b, c, lay), col, n in (((pack(raw), 0, "raw"), C[0], "all pairs (ungrouped)"), ((0, comp(lab), "grouped"), C[1], l)):
            h = S.hist(S.find(b, c, lay), "M", drop=o); e = S.edges(h[0], h[1], h[2].shape[1]); y = h[2].sum(0); k = 3 if h[1] == 1 else 1; q = len(y) // k * k; y = y[:q].reshape(-1, k).sum(1); e = e[: q + 1: k]; a.stairs(y / np.diff(np.log(e)) / 1e3, e, color=col, label=n)
        a.set_xlim(lo, hi); a.set_ylim(0, None); a.set_ylim(0, a.get_ylim()[1] * 1.25); a.set_title(t); a.set_xlabel("mass [GeV]"); a.legend(loc="upper right")
    ax[0].axvline(91.2, color=INK2, lw=1.2, ls=(0, (5, 3))); ax[1].axvline(80.4, color=INK2, lw=1.2, ls=(0, (5, 3))); ax[0].set_ylabel("thousand events per unit of ln m"); f.tight_layout(); tag(ax[1]); save(f, "grouping_tt")
def nullweight():
    D = J("null_by_weight"); f, ax = plt.subplots(figsize=(6.4, 3.1)); lab = ["below 10", "10\u2013100", "100\u20131,000", "above 1,000"]
    for k, (m, c, l) in enumerate((("nullt", C[0], "baseline"), ("nullst", C[1], "with zero-event uncertainty"))):
        n = np.zeros(4); g = np.zeros(4)
        for lay in ("raw_excl", "grouped_excl"):
            for r in D[f"{m} {lay} stat"]: j = 0 if r["hi"] <= 10 else 1 if r["hi"] == 100 else 2 if r["hi"] == 1000 else 3; n[j] += r["n"]; g[j] += r["n"] * r["f05"]
        y = g / n; x = np.arange(4) + (k - .5) * .34; ax.bar(x, y, width=.3, color=c, label=l)
        for a, b in zip(x, y): ax.text(a, b + .01, f"{100*b:.0f}%", ha="center", fontsize=8)
        print(m, [(int(a), round(b, 3)) for a, b in zip(n, y)])
    ax.axhline(.05, color=INK2, lw=1.4, ls=(0, (5, 3))); ax.annotate("chance: 5%", (1, .05), xycoords=("axes fraction", "data"), xytext=(4, 0), textcoords="offset points", va="center", fontsize=8, color=INK2); ax.set_xticks(range(4), lab); ax.grid(axis="x", visible=False); ax.set_xlabel("real events that the heaviest simulated event in the histogram stands for"); ax.set_ylabel("histograms with global p < 0.05"); ax.yaxis.set_major_formatter(mpl.ticker.PercentFormatter(1, decimals=0)); ax.set_ylim(0, .68); ax.legend(loc="upper left"); tag(ax); save(f, "null_weight")
if __name__ == "__main__":
    for n in sys.argv[2:]: globals()[n]()
