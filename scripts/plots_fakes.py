"""Figure for the study guide: misidentification factors measured in collision data (config/fakes_2018.json) and in simulated QCD (.cache/fakes_sim.json, from fake_fit.py closure)."""
import sys, json, numpy as np; sys.path.insert(0, ".")
from mis.style import *
D = json.load(open("config/fakes_2018.json")); S = json.load(open(".cache/fakes_sim.json"))
P = [[("mu", "Muons, trigger fired by a jet"), ("el", "Electrons, trigger fired by a jet"), ("tau", "Taus, trigger fired by a jet")], [("mu_trig", "Muons that fired the trigger"), ("el_trig", "Electrons that fired the trigger"), ("tau_trig", "Taus that fired the trigger")]]
f, ax = plt.subplots(2, 3, figsize=(7.4, 5.0))
for row, ps in zip(ax, P):
    for a, (k, t) in zip(row, ps):
        d, s = D[k], S[k]; pt = np.array(d["pt"], float); pt[-1] = pt[-2] * 1.6
        for j, (c, n) in enumerate(((C[0], "central"), (C[1], "forward"))):
            F, u = np.array(d["F"][j]), np.array(d["unc"][j]); g = [0] + [i for i in range(1, len(F)) if F[i] != F[i - 1]] + [len(F)]      # bins merged in the fit are one point
            for i0, i1 in zip(g[:-1], g[1:]):
                x = np.sqrt(pt[i0] * pt[i1]) * (0.985 if j == 0 else 1.015); a.errorbar(x, F[i0], [[min(F[i0] * u[i0], F[i0] * .97)], [F[i0] * u[i0]]], [[x - pt[i0]], [pt[i1] - x]], fmt="o", ms=5, color=c, mec="white", mew=.7, lw=1.2, label=f"data, {n}" if i0 == 0 else None, zorder=3)
            x = np.sqrt(pt[1:] * pt[:-1]) * (0.94 if j == 0 else 1.06); y, e = np.array(s["F"][j]), np.array(s["err"][j]); ok = y > 0; a.errorbar(x[ok], y[ok], [np.minimum(e, y * .97)[ok], e[ok]], fmt="D", ms=4, color=c, mfc="white", mew=1, lw=.8, alpha=.8, label=f"simulated QCD, {n}", zorder=2)
        a.set_xscale("log"); a.set_yscale("log"); a.set_title(t, fontsize=8); tk = [q for q in (3, 5, 10, 20, 50, 100) if pt[0] <= q <= pt[-1]]; a.set_xticks(tk, [str(q) for q in tk]); a.minorticks_off(); a.set_xlim(pt[0] * .93, pt[-1] * 1.05)
        lim = ((0.02, 0.5) if k == "tau" else (0.02, 1.2) if k == "tau_trig" else (0.02, 40) if k[:2] == "el" else (0.15, 6)); a.set_ylim(*lim); ty = [q for q in (0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20) if lim[0] <= q <= lim[1]]; ty = ty[::2] if len(ty) > 7 else ty; a.set_yticks(ty, [f"{q:g}" for q in ty])
    row[0].set_ylabel("F = pass / just fail")
for a in ax[1]: a.set_xlabel(r"transverse momentum [GeV]")
h, l = ax[0, 0].get_legend_handles_labels(); f.legend(h, l, loc="lower center", ncol=4, fontsize=8, frameon=False); f.tight_layout(rect=(0, .05, 1, 1)); save(f, "fakes")
