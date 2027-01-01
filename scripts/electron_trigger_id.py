"""Shower-shape and matching cuts that make the failing electrons of the sideband at least as tight as the identification inside the control triggers
(CaloIdM_TrackIdM). Without them the trigger removes failing electrons in the control region but not where the factor is applied.
No published values were found (arXiv:2011.03652 was checked: it prints none), so the cuts are MEASURED in simulated QCD:
  electron_trigger_id.py run SAMPLE FILE NEVENTS OUT.npz | electron_trigger_id.py fit
Rule, fixed before looking: efficiency of Ele8_CaloIdM_TrackIdM_PFJet30 for failing electrons (10-50 GeV, a jet above 40 GeV at a distance > 1, the only lepton)
against each variable, the other two inside their central 80%; the cut is the edge of the first bin beyond the median where the efficiency is below half of
its plateau (plateau: the bins between the 10% and 50% quantiles)."""
import sys, glob, json, numpy as np; sys.path.insert(0, ".")
V = {"sieie": {0: np.arange(0.006, 0.0201, 0.0005), 1: np.arange(0.016, 0.0601, 0.002)}, "hoe": {0: np.arange(0, 0.31, 0.01), 1: np.arange(0, 0.31, 0.01)}, "eInvMinusPInv": {0: np.arange(-0.15, 0.151, 0.01), 1: np.arange(-0.15, 0.151, 0.01)}}
if sys.argv[1] == "run":
    import awkward as ak
    from mis import reader, objects; from mis.config import load
    C = load(); out = []
    for u, a, b, ev in reader.chunks(sys.argv[3], 0, int(sys.argv[4]), 50000):
        f = {}; M = objects.prepare(ev, C, fails=f); off, m = M[1]; e = np.repeat(np.arange(len(ev)), np.diff(off)); ok = (m[:, 6] > 0) & (m[:, 7] > 0); s = f["el"] & (m[:, 0] > 10) & (m[:, 0] < 50); n = np.bincount(e[f["el"] | ok], minlength=len(ev)); s &= n[e] == 1
        J = M[7]; j0 = J[0]; q = np.nonzero(s)[0]; g = np.zeros(len(q), bool); cnt = np.diff(j0)[e[q]]
        for d in range(int(cnt.max()) if len(cnt) else 0): i = np.nonzero(d < cnt)[0]; j = j0[e[q[i]]] + d; g[i] |= (J[1][j, 6] > 0) & (J[1][j, 0] > 40) & (np.hypot(J[1][j, 1] - m[q[i], 1], (J[1][j, 2] - m[q[i], 2] + np.pi) % (2 * np.pi) - np.pi) > 1)
        q = q[g]; x = [ak.to_numpy(ak.flatten(ev.Electron[k])).astype(float)[q] for k in V]; sc = np.abs(ak.to_numpy(ak.flatten(ev.Electron.eta + ev.Electron.deltaEtaSC)).astype(float)[q]); t = ak.to_numpy(ev.HLT["Ele8_CaloIdM_TrackIdM_PFJet30"])[e[q]]
        out.append(np.stack(x + [sc > 1.479, t], 1).astype(float))
    np.savez(sys.argv[5], R=np.concatenate(out))
else:
    R = np.concatenate([np.load(f)["R"] for f in glob.glob(".cache/eltrig/*.npz")]); names = list(V); print(len(R), "failing electrons, trigger efficiency", R[:, 4].mean().round(3)); res = {}
    for r in (0, 1):
        X = R[R[:, 3] == r]; Q = np.quantile(X[:, :3], [0.1, 0.5, 0.9], axis=0)
        for i, k in enumerate(names):
            m = np.ones(len(X), bool)
            for o in range(3):
                if o != i: m &= (X[:, o] >= Q[0, o]) & (X[:, o] <= Q[2, o])
            for side in ((1, -1) if k == "eInvMinusPInv" else (1,)):
                x = X[m, i] * side; B = np.sort(V[k][r] * side); a = np.histogram(x, B)[0]; h = np.histogram(x[X[m, 4] > 0], B)[0]; q = np.quantile(x, [0.1, 0.5]); c = (B[:-1] + B[1:]) / 2; w = (c > q[0]) & (c < q[1]); w = w if w.any() else np.arange(len(c)) == np.clip(np.digitize(q[1], B) - 1, 0, len(c) - 1); pl = h[w].sum() / max(a[w].sum(), 1); cut = None          # more than half of the electrons in one bin: that bin is the plateau
                for j in np.nonzero(c > q[1])[0]:
                    if a[j] >= 20 and h[j] / a[j] < 0.5 * pl: cut = round(float(B[j]) * side, 4); break
                print(("barrel" if r == 0 else "endcap"), k, "high side" if side > 0 else "low side", f"plateau {pl:.2f}, cut {cut};  efficiency beyond the median:", " ".join(f"{B[j]*side:.4g}:{h[j]/a[j]:.2f}({a[j]})" for j in np.nonzero(c > q[1])[0][:14] if a[j] > 0)); res[f"{k}_{'EB' if r == 0 else 'EE'}_{'max' if side > 0 else 'min'}"] = cut
    json.dump(res, open(".cache/eltrig/cuts.json", "w")); print(res)
