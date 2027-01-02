"""What the uncertainty of the single factors F adds to the region scan (mis/fakeunc.py, mis/scan.py: fake_shifts).   python scripts/factor_impact.py STORE
Background = all of the simulation with QCD from the collision data sideband, triggered events. Numbers are expectations: the search classes of collision data are not in the store.
Writes docs/tab/factors.tex (six common classes and ranges of S_T), docs/fig/factors.pdf (the same uncertainties as a function of S_T) and .cache/factor_impact.json (all classes that the prediction covers)."""
import sys, json, numpy as np; sys.path.insert(0, ".")
from mis.store import Store, LAYER
from mis.scan import fake_shifts
S = Store(sys.argv[1]); I = S.index; nb = S.proc.index("NONPROMPT")
def spectrum(i):
    """S_T bins: edges, background, QCD part, its flat uncertainty, shift of every factor."""
    h = S.hist(i, "ST", trig=1, model="data")
    if h is None: return None
    b0, st, W, V = h; on = np.array([p not in DATA for p in S.proc]); B = W[on].sum(0); return S.edges(b0, st, W.shape[1]), B, W[nb], S.unc_of(i, "data")[nb] * np.abs(W[nb]), fake_shifts(S, i, "ST", b0, st, B, small=0.0)
from mis.fakes import FROM_DATA
gr = {n["process"]: n["group"] for n in S.norms}; DATA = {p for p in S.proc if gr[p] in FROM_DATA and p != "NONPROMPT"}
ROWS = [("1 mu+ + 1 j", "raw_excl", r"$\mu^+$ + jet", (50, 100)), ("1 mu+ + 1 j", "raw_excl", r"$\mu^+$ + jet", (150, 250)), ("1 mu+ + 1 j", "raw_excl", r"$\mu^+$ + jet", (250, 400)), ("1 mu+ + 1 b", "raw_excl", r"$\mu^+$ + b jet", (150, 250)), ("1 W+(mu) + 1 b", "grouped_excl", r"$W^+(\mu\nu)$ + b jet", (150, 250)),
        ("1 W+(mu) + 1 b", "grouped_excl", r"$W^+(\mu\nu)$ + b jet", (250, 400)), ("1 e+ + 1 j", "raw_excl", r"$e^+$ + jet", (150, 250)), ("1 e+ + 1 b", "raw_excl", r"$e^+$ + b jet", (150, 250)), ("1 tau+ + 3 j", "raw_excl", r"$\tau^+$ + 3 jets", (1000, 1600))]
def find(l, lay): c = [int(i) for i in np.nonzero((I["layer"] == LAYER[lay]) & (I["y"] > 1e3))[0] if S.label(i) == l]; return max(c, key=lambda i: I["y"][i]) if c else None
at = {k: find(*k) for k in {r[:2] for r in ROWS}}; F = {k: spectrum(i) for k, i in at.items() if i is not None}; out = [r"\begin{tabular}{lrrrrr}\toprule && QCD part of & \multicolumn{3}{c}{uncertainty of the background from the QCD part}\\ Class & $S_T$ [GeV] & the background & method (flat) & factors & together\\\midrule"]; J = dict(rows=[])
for l, lay, tex, (a, b) in ROWS:
    if (l, lay) not in F: print("not found:", l, lay); continue
    e, B, q, flat, H = F[l, lay]; c = np.sqrt(e[1:] * e[:-1]); m = (c >= a) & (c < b); t = B[m].sum(); x, y = flat[m].sum() / t, np.sqrt((H[:, m].sum(1) ** 2).sum()) / t; out.append(f"{tex} & {a}--{b} & {100 * q[m].sum() / t:.0f}\\% & {100 * x:.1f}\\% & {100 * y:.1f}\\% & {100 * np.hypot(x, y):.1f}\\%\\\\"); J["rows"].append([l, a, b, float(q[m].sum() / t), float(x), float(y)]); print(out[-1])
open("docs/tab/factors.tex", "w").write("\n".join(out) + "\n\\bottomrule\\end{tabular}\n")
# all covered classes with at least 300 expected events (what the scan can look at, roughly): uncertainty of the total yield
R = []
for i in np.nonzero((I["layer"] >= 2) & (I["y"] > 300))[0]:
    if not S.covered(int(i)): continue
    f = spectrum(int(i))
    if f is None or f[1].sum() < 300: continue
    _, B, q, flat, H = f; t = B.sum(); R.append((int(I["layer"][i]), float(t), float(q.sum() / t), float(flat.sum() / t), float(np.sqrt((H.sum(1) ** 2).sum()) / t)))
A = np.array(R); J["classes"] = len(A); J["factors_larger_than_flat"] = int((A[:, 4] > A[:, 3]).sum()); J["median_flat"], J["median_factors"] = map(float, np.median(A[:, 3:5], 0)); J["total_up_by_more_than_half"] = int((np.hypot(A[:, 3], A[:, 4]) > 1.5 * A[:, 3]).sum()); J["percentiles_factors"] = np.percentile(A[:, 4], [50, 84, 97.5]).tolist()
json.dump(J, open(".cache/factor_impact.json", "w"), indent=1); print({k: v for k, v in J.items() if k != "rows"})
from mis.style import *
f, ax = plt.subplots(1, 3, figsize=(7.4, 2.7), sharey=True)
for a, (k, t) in zip(ax, ((("1 mu+ + 1 j", "raw_excl"), r"$\mu^+$ + jet"), (("1 mu+ + 1 b", "raw_excl"), r"$\mu^+$ + b jet"), (("1 e+ + 1 b", "raw_excl"), r"$e^+$ + b jet"))):
    if k not in F: continue
    e, B, q, flat, H = F[k]; n = len(B) // 2 * 2; g = lambda v: v[..., :n].reshape(*v.shape[:-1], -1, 2).sum(-1); E, b = e[:n + 1:2], g(B); ok = b > 100
    for v, c, lab, ls in ((g(flat), C[0], "method (flat)", "-"), (np.sqrt((g(H) ** 2).sum(0)), C[1], "factors, new", "--")): a.stairs(np.where(ok, 100 * v / np.where(ok, b, 1), np.nan), E, color=c, lw=2, ls=ls, label=lab, baseline=None)
    a.set_xscale("log"); a.set_xlim(40, 1000); a.set_xticks([50, 100, 200, 500, 1000], ["50", "100", "200", "500", "1000"]); a.minorticks_off(); a.set_title(t, fontsize=9); a.set_xlabel(r"$S_T$ [GeV]")
ax[0].set_ylabel("uncertainty of the background [%]"); ax[0].set_ylim(0); h, l = ax[0].get_legend_handles_labels(); f.legend(h, l, loc="lower center", ncol=2, fontsize=8, frameon=False); f.tight_layout(rect=(0, .07, 1, 1)); save(f, "factors")
