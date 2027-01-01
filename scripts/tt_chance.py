"""Mass spectra, at real rates, of opposite-charge isolated pairs that are no tau pair: the chance shapes of the Z/H -> tau tau labels.
   python scripts/tt_chance.py DIR        (DIR: job outputs of any complete small pass; writes .cache/calib/tt_chance.npy)
Taken from the ungrouped histograms "1 lepton + 1 tau", "1 tau- + 1 tau+", "1 e + 1 mu" (leading object of each type) of every process
except Drell-Yan (M > 50 GeV) to tau tau and gluon-fusion H -> tau tau; tau pairs in other samples (dibosons, low-mass Drell-Yan, ttZ) are
a small part of the rest and stay in. These histograms do not depend on the labels, so there is no circularity.
Why not the event-mixing shapes used for the other labels: at real rates the unrelated pairs are mostly low-mass QCD pairs (below 50 GeV);
a shape made from a few samples peaked near 80 GeV and gave low-mass QCD pairs high scores (docs/audit.md)."""
import sys, json, glob, numpy as np; sys.path.insert(0, ".")
from mis.defs import *; from mis.combos import LMIN, DL
X = json.load(open("config/xsec_2018.json")); CH = [[base(tm=1, tp=1)], [base(mm=1, tp=1), base(mp=1, tm=1), base(em=1, tp=1), base(ep=1, tm=1)], [base(em=1, mp=1), base(ep=1, mm=1)]]
real = lambda p: p in ("DY_M50_tautau", "ggH_tt")          # process names as written by the jobs (config/samples_<year>.json plus the Drell-Yan part)
H = np.zeros((3, 2, 1200)); N = np.zeros((3, 2, 1200)); used = {0: set(), 1: set()}
for f in sorted(glob.glob(sys.argv[1] + "/*.npz")):
    z = np.load(f); m = json.loads(str(z["meta"])); x = X[m["sample"]]["xsec_pb"]
    if not x or not m["sumgenw"]: continue
    K = z["K"]; V = z["V"]; s = K[:, 2].astype(np.int64); sel = ((s >> 11) & 3 == 1) & ((s >> 15) & 3 == 0) & (K[:, 1] == 0); r = int(real(m["process"])); used[r].add(m["process"])
    for c, masks in enumerate(CH):
        q = sel & np.isin(K[:, 0], np.array(masks, np.uint64)); np.add.at(H[c, r], s[q] & 0x7FF, V[q, 0] * x / m["sumgenw"]); np.add.at(N[c, r], s[q] & 0x7FF, V[q, 2])
np.save(".cache/calib/tt_chance.npy", dict(pb=H, n=N, lnm=LMIN + DL * (np.arange(1200) + 0.5), channels=["hh", "lh", "em"], real=sorted(used[1]), source=sys.argv[1]), allow_pickle=True)
for c, n in enumerate(("tau tau", "lepton tau", "e mu")): print(f"{n:11s} chance {H[c, 0].sum():9.1f} pb ({int(N[c, 0].sum())} simulated pairs), tau pairs {H[c, 1].sum():7.1f} pb")
print("counted as real tau pairs:", sorted(used[1]))
