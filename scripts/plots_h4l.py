"""Four-lepton mass near the Higgs with the complete Drell-Yan sample: the label H(ZZ) and the three plain four-lepton final states.
  python scripts/plots_h4l.py STORE      (the store that contains every file of DYJetsToLL_M-50)"""
import sys, numpy as np; sys.path.insert(0, ".")
from mis.style import *; from mis.store import Store; from mis.defs import *
S = Store(sys.argv[1]); f, ax = plt.subplots(1, 2, figsize=(7.6, 3.2))
def draw(a, i, lo, hi, reb, title):
    b0, st, W, V = S.hist(i, "M", trig=1); e = S.edges(b0, st, W.shape[1]); k = np.nonzero((e[:-1] >= lo * .999) & (e[1:] <= hi * 1.001))[0]; k = k[: len(k) // reb * reb]
    W, V = W[:, k].reshape(len(W), -1, reb).sum(2), V[:, k].reshape(len(V), -1, reb).sum(2); e = np.append(e[k[0]:k[-1] + 1:reb], e[k[-1] + 1]); bot = np.zeros(W.shape[1]); gs = grouped(S, W); gs.sort(key=lambda g: (g[0] == "Higgs", g[1].sum()))
    for name, y, col in gs:
        y = np.maximum(y, 0)
        if y.sum() <= 0.002 * W.sum(): continue
        a.stairs(bot + y, e, baseline=bot.copy(), fill=True, color=col, label=name, lw=0); a.stairs(bot + y, e, baseline=None, color="white", lw=.6); bot += y
    bk = W[[j for j, p in enumerate(S.proc) if p not in ("ggH_ZZ", "VBF_ZZ")]].sum(0); err = np.sqrt(V.sum(0)); a.stairs(bk + err, e, baseline=np.maximum(bk - err, 0), fill=True, color="none", hatch="////", edgecolor=INK2, lw=0, alpha=.6, label="uncertainty of the simulation")
    a.set_xlim(e[0], e[-1]); a.set_ylim(0, (bot + err).max() * 1.45); a.set_xlabel("four-lepton mass [GeV]"); a.set_title(title); a.axvline(125, color=INK2, lw=1.0, ls=(0, (5, 3)))
draw(ax[0], S.find(0, comp("H(ZZ)"), "grouped"), 105, 140, 1, "Label H(ZZ) + anything")
i = S.find(base(em=1, ep=1, mm=1, mp=1), 0, "raw"); draw(ax[1], i, 80, 200, 5, r"$e^-e^+\mu^-\mu^+$ + anything, no label")
ax[0].set_ylabel("events per bin at 59.7 fb$^{-1}$"); h, l = ax[0].get_legend_handles_labels(); h2, l2 = ax[1].get_legend_handles_labels(); d = dict(zip(l + l2, h + h2)); f.legend(d.values(), d.keys(), ncol=4, loc="lower center", bbox_to_anchor=(.5, 1.0), fontsize=7.5); f.tight_layout(); tag(ax[1]); save(f, "mass_h4l")
