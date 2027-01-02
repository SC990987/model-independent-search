"""Are the Z+jets samples joined correctly?  ./env.sh python tests/test_stitch.py [CONFIG_DIR]   (default: config)
Input: config/dy_cells_2018.json (scripts/dy_cells.py): generator-level sums of weights of all files, in cells of LHE_Vpt (first cell: exactly zero) x number of partons.
The weights come from mis/overlap.py: share itself, called on one event per cell and sample. Four checks, limits fixed before the first run:
  1  no more than one event in a million of a sample falls outside the range that the configuration gives this sample (11 of 319 million do: LHE_Vpt is stored as exactly
     50.0 or 100.0, the upper edge of their range; their share is 0);
  2  where the configuration says that a sample covers a cell, the sample has events there, if the inclusive sample has 0.01% of its events there (this is what was wrong
     until 2027-01-01: the 0-50 GeV sample has no event at exactly zero);
  3  the shares of the samples add up to 1 in every cell;
  4  the joined yield agrees with the inclusive sample alone in every cell known to 1% or better, and in the sums over partons and over pT, within 4.2% (the uncertainty
     that the scan gives to this process) plus two statistical standard deviations.
The joined yield contains the inclusive sample, so check 4 also prints the same comparison for every other sample on its own.
Since 2027-01-01 (evening) the cross section of every joined sample IS the inclusive one times the inclusive sample's fraction of weights in its range (scripts/make_xsec.py), because check 4 failed
above 250 GeV (5 to 8% too few). The total of each sample in its own range therefore agrees by construction. What check 4 still tests: how each sample divides over partons (or over
pT for the samples binned in partons), and the shares. It no longer tests the GenXSecAnalyzer values of these samples."""
import sys, os, json, numpy as np, awkward as ak
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(ROOT); sys.path.insert(0, ROOT)
from mis import overlap
D = sys.argv[1] if len(sys.argv) > 1 else "config"; LIMIT = 0.042
C = json.load(open(f"{D}/year_2018.json")); X = json.load(open(f"{D}/xsec_2018.json")); G = json.load(open("config/dy_cells_2018.json")); E = np.array(G["edges"]); T = C["stitch"]["DY_M50"]; S = T["samples"]; inc = T["inclusive"]
mid = np.concatenate([[0.0], np.sqrt(np.maximum(E[1:-1], 1e-3) * E[2:])]); nc = len(E) - 1; V, J = [a.ravel() for a in np.meshgrid(mid, np.arange(3), indexing="ij")]
ev = ak.Array(dict(LHE=ak.zip(dict(Vpt=V, NpNLO=J)))); bad = []; A = {}; U = {}; SH = {}; N = {}
for n in S:
    q = G["samples"][n]; w = np.array(q["signed"], float); N[n] = np.array(q["count"], float); tot = w.sum(); A[n] = X[n]["xsec_pb"] * w / tot; U[n] = X[n]["xsec_pb"] * np.sqrt(N[n]) / tot; SH[n] = overlap.share(ev, "DY_M50", n, C).reshape(nc, 3)
    d = S[n]; c = np.ones((nc, 3), bool)
    if "pt" in d: c &= ((V >= d["pt"][0]) & (V < d["pt"][1])).reshape(nc, 3)
    if "np" in d: c &= (J == d["np"]).reshape(nc, 3)
    SH[n] = np.where(c, SH[n], 0.0); out = N[n][~c].sum()
    if out > 1e-6 * N[n].sum(): bad.append(f"check 1: {n}: {out:.0f} of {N[n].sum():.0f} events outside its range")
    S[n]["_c"] = c
ni = N[inc]; need = ni > 1e-4 * ni.sum()
for n in S:
    for i, j in zip(*np.nonzero(need & S[n]["_c"] & (N[n] == 0))): bad.append(f"check 2: {n}: no event with {E[i]:g} <= LHE_Vpt < {E[i+1]:g}, {j} partons, where the inclusive sample has {100*ni[i, j]/ni.sum():.1f}% of its events ({A[inc][i, j]:.0f} pb)")
tot = sum(SH.values()); print(f"check 3: sum of the shares between {tot.min():.12f} and {tot.max():.12f}")
if abs(tot - 1).max() > 1e-9: bad.append("check 3: the shares do not add up to 1")
Y = sum(SH[n] * A[n] for n in S); VY = sum((SH[n] * U[n]) ** 2 for n in S); AI, UI = A[inc], U[inc]
def cmp(label, y, vy, a, ua, always=False):
    """Ratio to the inclusive sample; the shared events are counted as independent, which makes the statistical error a little too large."""
    if a <= 0 or (ua > 0.01 * a and not always): return
    s = np.sqrt(vy + ua ** 2) / a; r = y / a; f = abs(r - 1) > LIMIT + 2 * s; print(f"  {label:44s} joined {y:10.3f} pb, inclusive {a:10.3f} pb, ratio {r:.4f} +- {s:.4f}{'  <-- FAILS' if f else ''}")
    if f: bad.append(f"check 4: {label}: joined / inclusive = {r:.3f} +- {s:.3f}")
lab = ["pT(Z) = 0"] + [f"pT(Z) {a if a > 1e-3 else 0:g}-{b:g} GeV" for a, b in zip(E[1:-1], E[2:])]
print("check 4: joined samples against the inclusive sample")
for i in range(nc):
    for j in range(3): cmp(f"{lab[i]}, {j} partons", Y[i, j], VY[i, j], AI[i, j], UI[i, j])
for i in range(nc): cmp(f"{lab[i]}, all", Y[i].sum(), VY[i].sum(), AI[i].sum(), np.sqrt((UI[i] ** 2).sum()), True)
for j in range(3): cmp(f"{j} partons, all pT(Z)", Y[:, j].sum(), VY[:, j].sum(), AI[:, j].sum(), np.sqrt((UI[:, j] ** 2).sum()), True)
cmp("everything", Y.sum(), VY.sum(), AI.sum(), np.sqrt((UI ** 2).sum()), True)
print("each sample alone against the inclusive sample, in its own range (statistical errors only; not tested):")
for n in S:
    c = S[n]["_c"]
    if n != inc: a = AI[c].sum(); r = A[n][c].sum() / a; print(f"  {n[11:42]:32s} {A[n][c].sum():10.4f} pb, inclusive {a:10.4f} pb, ratio {r:.4f} +- {np.sqrt((U[n][c]**2).sum() / A[n][c].sum()**2 + (UI[c]**2).sum() / a**2) * r:.4f}")
json.dump(dict(config=D, bad=bad, joined=Y.tolist(), inclusive=AI.tolist()), open(".cache/tests_stitch.json" if D == "config" else ".cache/tests_stitch_other.json", "w"))
print("\n".join(bad)); print("FAIL" if bad else "PASS"); sys.exit(bool(bad))
