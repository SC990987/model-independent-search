"""Mass spectra of selected inclusive combinations, stacked by physics process."""
import sys, numpy as np; sys.path.insert(0, ".")
from mis.style import *; from mis.store import Store; from mis.defs import *
S = Store(sys.argv[1]); trig = 1
m = base
def rebin(a, k): n = a.shape[-1] // k * k; return a[..., :n].reshape(*a.shape[:-1], -1, k).sum(-1)
def draw(ax, i, var, lo, hi, reb=1, marks=(), layer="raw", ylab=True, leg=2, head=30):
    h = S.hist(i, var, trig=trig)
    if h is None: return
    b0, st, W, V = h; e = S.edges(b0, st, W.shape[1]); k = (e[:-1] >= lo * .999) & (e[1:] <= hi * 1.001); j = np.nonzero(k)[0]; j = j[: len(j) // reb * reb]; W, V = rebin(W[:, j], reb), rebin(V[:, j], reb); e = np.append(e[j[0]:j[-1] + 1:reb], e[j[-1] + 1]); base = np.zeros(W.shape[1]); wd = np.diff(np.log(e))
    gs = [g for g in grouped(S, W)]; gs.sort(key=lambda g: g[1].sum()); tot = W.sum(0)
    for name, y, col in gs:
        y = np.maximum(y, 0)
        if y.sum() <= 0.002 * tot.sum(): continue
        ax.stairs(base + y, e, baseline=np.maximum(base, 1e-9), fill=True, color=col, label=name, lw=0); base += y
    err = np.sqrt(V.sum(0)); ax.stairs(tot + err, e, baseline=np.maximum(tot - err, 1e-9), fill=True, color="none", hatch="////", edgecolor=INK2, lw=0, alpha=.5)
    pos = tot[tot > 0]; ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(e[0], e[-1]); ax.set_ylim(max(pos.min() * .3, pos.max() * 1e-6), pos.max() * head); ax.set_xlabel("mass [GeV]"); ax.set_ylabel(f"events per bin at 59.7 fb$^{{-1}}$" if ylab else "")
    for x, t in marks: ax.annotate(t, (x, tot[min(np.searchsorted(e, x), len(e) - 1) - 1] * 1.6), ha="center", fontsize=7.5, color=INK, xytext=(0, 9), textcoords="offset points", arrowprops=dict(arrowstyle="-", color=INK2, lw=.6))
    ax.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, p: f"{v:g}"))
    if leg: ax.legend(loc="upper right", ncol=leg, fontsize=7)
f, ax = plt.subplots(1, 2, figsize=(8.2, 3.4))
for a, k, t, mk, r in ((ax[0], dict(mm=1, mp=1), "both isolated", [(9.46, r"$\Upsilon$"), (91.2, "Z")], (1, 400)), (ax[1], dict(smm=1, smp=1), "both soft (not isolated)", [(3.097, r"J/$\psi$"), (9.46, r"$\Upsilon$")], (.4, 14))):
    draw(a, S.find(m(**k)), "M", *r, 2, mk, ylab=a is ax[0], leg=0, head=30); a.set_title(r"$\mu^-\mu^+$, " + t)
hs = [mpl.patches.Patch(color=c, label=n) for n, _, c in GROUPS]; f.legend(handles=hs, ncol=4, loc="lower center", bbox_to_anchor=(.5, 1.0), fontsize=7.5); tag(ax[1]); save(f, "mass_mumu")
f, ax = plt.subplots(1, 2, figsize=(7.6, 3.1)); draw(ax[0], S.find(m(em=1, ep=1)), "M", 1, 400, 4, [(91.2, "Z")], head=2e4); ax[0].set_title("$e^-e^+$"); draw(ax[1], S.find(m(g=2)), "M", 40, 400, 4, ylab=False, head=300); ax[1].set_xticks([50, 100, 200, 400]); ax[1].minorticks_off(); ax[1].set_title(r"$\gamma\gamma$"); tag(ax[1]); save(f, "mass_ee_gg")
f, ax = plt.subplots(1, 3, figsize=(8.6, 2.9))
for a, k, t in zip(ax, (dict(em=2, ep=2), dict(em=1, ep=1, mm=1, mp=1), dict(mm=2, mp=2)), ("$2e^-2e^+$", r"$e^-e^+\mu^-\mu^+$", r"$2\mu^-2\mu^+$")):
    i = S.find(m(**k))
    if i is not None: draw(a, i, "M", 70, 400, 5, ylab=a is ax[0], leg=0); a.set_title(t); a.set_xticks([100, 200, 400]); a.minorticks_off()
hs = [mpl.patches.Patch(color=c, label=n) for n, _, c in GROUPS]; f.legend(handles=hs, ncol=4, loc="lower center", bbox_to_anchor=(.5, 1.0), fontsize=7.5); tag(ax[2]); save(f, "mass_4l")
