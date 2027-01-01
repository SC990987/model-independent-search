"""Mass shape of real tau pairs as a function of the transverse momenta of the two visible objects.

Why: the score of a compound is ln S(m) - ln B(m). B is the mass density of unrelated objects WITH THESE pT VALUES. For narrow resonances
S does not depend on the pT, but the visible mass of a tau pair does (neutrinos): with an S that ignores pT, a pair with an unusual
combination of mass and pT (rare for real decays and for coincidences alike) got a high score, and the purity of Z -> tau tau fell with the
score (docs/audit.md, finding 5). Here S becomes S(m | pT1 x pT2), measured with truth-matched pairs.

  python scripts/tt_cond.py collect SAMPLE FIRSTFILE NFILES OUT.npz [tautau]   truth-matched tau pairs of some files (rows: label, channel, m, pT1 pT2)
  python scripts/tt_cond.py build                                              templates from .cache/calib/ttcond/*.npz into config/shapes_2018.json
The key written is "tt_cond": density in ln m for label (Z, H) x channel (two hadronic, lepton + hadronic, e mu) x bin of ln sqrt(pT1 pT2).
Run after scripts/calibrate.py (which keeps the key) and before scripts/min_score.py."""
import sys, json, glob, numpy as np; sys.path.insert(0, ".")
from mis.defs import *; from mis.grouping import MLO, MHI, NM, PPLO, PPHI, NPP
if sys.argv[1] == "collect":
    from mis import objects, calib, processor, reader, overlap; from mis.config import load
    name, f0, nf, out = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]; sel = sys.argv[6] if len(sys.argv) > 6 else ""; C = load(); S = reader.samples()[name]; rows = []; nev = 0; drop = np.zeros(objects.ND)
    for f in S["files"][f0:f0 + nf]:
        for k in range(3):                                # a file that cannot be read is tried three times, then left out (and reported)
            fr, fn = [], 0
            try:
                for url, a, b, ev in reader.chunks(f, 0, None):
                    ev = ev[overlap.keep(ev, S["process"], name) & overlap.part(ev, sel)]; fn += len(ev)
                    if not len(ev): continue
                    M = objects.prepare(ev, C); off, typ, X, iso = objects.build(*M, drop); r, _ = calib.collect(off, typ, X, iso, M[8], processor.flat_gen(ev), C["objects"]["met_w"]); fr += [q for q in r if q[0] in (H_ZTT, H_HTT) and q[3] >= 10]
                rows += fr; nev += fn; print("file done", f[-45:], fn, len(fr), flush=True); break
            except Exception as e: print("FAILED FILE", f[-45:], "try", k, str(e)[:150].replace(chr(10), " "), flush=True)
    R = np.array(rows).reshape(-1, 4); np.savez_compressed(out, rows=R, nev=nev, sample=name); print(name[:40], f0, nf, nev, "events;", len(R), "tau pairs; per channel", [int((R[:, 3] == c).sum()) for c in (10, 11, 12)])
else:
    from scipy.ndimage import gaussian_filter
    R = np.concatenate([np.load(f)["rows"] for f in sorted(glob.glob(".cache/calib/ttcond/*.npz"))]); me = np.linspace(MLO, MHI, NM + 1); pe = np.linspace(PPLO, PPHI, NPP + 1); D = np.zeros((2, 3, NPP, NM)); rep = {}
    for k, h in enumerate((H_ZTT, H_HTT)):
        for c in range(3):
            r = R[(R[:, 0] == h) & (R[:, 3] == 10 + c)]; lp = np.clip(0.5 * np.log(np.maximum(r[:, 2], 1e-6)), PPLO + 1e-9, PPHI - 1e-9); H = np.histogram2d(lp, np.log(np.maximum(r[:, 1], 1.0)), [pe, me])[0]; n = H.sum(1)
            U = gaussian_filter(H.sum(0), 1.5); U = U / U.sum()                      # shape without the pT dependence
            G = gaussian_filter(H, (0.7, 1.5), mode="nearest"); G = G / np.maximum(G.sum(1, keepdims=True), 1e-300)
            w = (n / (n + 200.0))[:, None]                                            # bins with few pairs lean on the shape without pT dependence
            T = w * G + (1 - w) * U[None]; T = T + 1e-4; D[k, c] = T / T.sum(1, keepdims=True) / (me[1] - me[0])
            rep[f"{'ZH'[k]} channel {('two hadronic', 'lepton + hadronic', 'e mu')[c]}"] = dict(pairs=int(len(r)), pairs_per_pt_bin=[int(x) for x in n], median_mass_per_pt_bin=[round(float(np.exp(me[np.searchsorted(np.cumsum(T[j]) / T[j].sum(), 0.5)])), 1) for j in range(NPP)])
    p = "config/shapes_2018.json"; sh = json.load(open(p)); sh["tt_cond"] = dict(_source="scripts/tt_cond.py: truth-matched tau pairs of " + ", ".join(sorted({str(np.load(f)["sample"]) for f in glob.glob(".cache/calib/ttcond/*.npz")})), ln_sqrt_pt1pt2_lo=PPLO, ln_sqrt_pt1pt2_hi=PPHI, bins=NPP, sqrt_pt1pt2_edges_GeV=[round(float(x), 2) for x in np.exp(pe)], report=rep, density=D.tolist())
    json.dump(sh, open(p, "w")); [print(k, v) for k, v in rep.items()]
