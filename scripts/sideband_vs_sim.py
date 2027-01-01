"""Prediction of QCD with a misidentified lepton or tau from the collision data sideband, next to simulated QCD and photon+jets, per exclusive class of triggered events.
  python scripts/sideband_vs_sim.py STORE     prints the largest classes, writes .cache/sideband_vs_sim.json
Only the prediction is used (events that fail the identification, mis/fakes.py); the events of the search classes in collision data are not in the store."""
import sys, json, numpy as np; sys.path.insert(0, ".")
from mis.store import Store, LAYER
from mis.defs import *
S = Store(sys.argv[1]); I = S.index; NPR = S.proc.index("NONPROMPT"); qcd = sorted({S.s2p[j] for j in np.nonzero(S.from_data)[0]} - {NPR}); out = []
q = [int(i) for i in np.nonzero((I["layer"] == LAYER["raw_excl"]) & (I["n"] >= 0))[0] if S.covered(int(i))]
for i in q:
    h = S.hist(i, "ST", trig=1, model="sim"); d = S.hist(i, "ST", trig=1, model="data"); z = lambda h, p: (float(h[2][p].sum()), float(h[3][p].sum())) if h is not None else (0.0, 0.0)
    s, vs = z(h, qcd); n, vn = z(d, NPR); o = float(d[2].sum() - d[2][NPR].sum()) if d is not None else 0.0; u = S.unc_of(i, "data")[NPR]
    out.append(dict(i=i, label=S.label(i), sim=s, esim=vs ** 0.5, data=n, edata=vn ** 0.5, unc=u, other=o))
json.dump(out, open(".cache/sideband_vs_sim.json", "w"))
A = [a for a in out if a["data"] > 0]; print(len(q), "classes described by the prediction (isolated lepton or tau, no possible pair);", len(A), "with a positive prediction;", sum(a["data"] < 0 for a in out), "negative,", sum(a["data"] < -2 * a["edata"] for a in out), "of them by more than 2 sigma")
print(f"{'class':34s} {'prediction from data':>26s} {'simulated QCD':>24s} {'all other simulation':>20s}  ratio")
for a in sorted(out, key=lambda a: -a["data"])[:30]: print(f"{a['label'][:34]:34s} {a['data']:12.4g} +- {a['edata']:9.2g}   {a['sim']:10.4g} +- {a['esim']:8.2g} {a['other']:14.4g}   {a['data'] / a['sim'] if a['sim'] else float('nan'):.2f}")
