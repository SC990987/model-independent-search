"""ttbar alone: peak finder on the mass of each single compound label, and on the same objects before grouping.  A peak in the first but not the second is made by the grouping.
This is why the search does not run the peak finder on single labels (mis/scan.py label_alone); here it is forced, to show the effect."""
import sys, json, numpy as np; sys.path.insert(0, ".")
from mis import scan as X; from mis.store import Store; from mis.defs import *
O = sys.argv[1]; S = X._S = Store(O); I = S.index; others = [p for p in S.proc if p != "TT"]; c = base
RAW = {"Jpsi(mm)": c(mm=1, mp=1), "Ups(mm)": c(mm=1, mp=1), "Z(mm)": c(mm=1, mp=1), "H(mm)": c(mm=1, mp=1), "Z(ee)": c(em=1, ep=1), "Jpsi(ee)": c(em=1, ep=1), "H(gamgam)": c(g=2), "Z(bb)": c(b=2), "H(bb)": c(b=2), "Z(qq)": c(j=2), "W(qq)": c(j=2), "t(had)": c(j=2, b=1), "Z(tautau)": c(tm=1, tp=1), "H(tautau)": c(tm=1, tp=1)}
jobs = []; name = {}
for h in RAW:
    i = S.find(0, comp(h), "grouped"); r = S.find(RAW[h], 0, "raw")
    if i is not None: jobs.append((i, "M", dict(ntoy=300, drop=others, label_alone=True))); name[i] = h
    if r is not None and r not in name: jobs.append((r, "M", dict(ntoy=300, drop=others))); name[r] = "ungrouped " + label(RAW[h])
R = X.run(O, jobs, X.peak_job, 3); json.dump([dict(r, name=name[r["i"]]) for r in R], open(".cache/tests_labels_tt.json", "w"))
for r in sorted(R, key=lambda r: name[r["i"]]): print(f"{name[r['i']]:26s} " + (f"m={r['mass']:.4g} GeV Z={r['Z_local']:.1f} global p{'<' if r['p_global_is_limit'] else '='}{r['p_global']:.2g}, N={r['N']}, {r['kind']}, signal {r['signal']:.0f}+-{r['signal_err']:.0f}, chi2/ndf={r['chi2ndf']:.2f}" if r["scanned"] else f"not scanned, N={r['N']}"))
