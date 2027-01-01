"""Double-counting removal, checked at generator level: the cross section that the photon rule REMOVES from the sample without a photon
must equal the cross section it KEEPS in the photon sample, in every bin of photon pT and of the distance to the nearest lepton (or parton).
A bin filled in the first and empty in the second is a hole: events of that kind are in neither sample.
  python tests/test_overlap.py SAMPLE [events]      writes .cache/audit/overlap_<SAMPLE>.json   (one sample per call, run several at once)
  python tests/test_overlap.py --table              prints the comparison from the files written"""
import sys, json, glob, os, numpy as np; sys.path.insert(0, ".")
DIR = os.environ.get("OVERLAP_DIR", ".cache/audit"); os.makedirs(DIR, exist_ok=True)
PT = [10, 15, 20, 25, 30, 40, 60, 100, 1e9]; DR = [0, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0, 2.0, 99]
PAIRS = [("DY_M50", "ZG+ZG_lowMLL"), ("WJets", "WG"), ("TT", "TTG"), ("QCD_HT", "GJets"), ("ZNuNu", "ZNuNuG")]
if sys.argv[1] != "--table":
    import awkward as ak
    from mis import reader, overlap
    name = sys.argv[1]; n = int(sys.argv[2]) if len(sys.argv) > 2 else 200000; S = reader.samples()[name]; X = json.load(open("config/xsec_2018.json")).get(name, {"xsec_pb": float(os.environ.get("XSEC", 0))})
    H = np.zeros((2, len(PT) - 1, len(DR) - 1)); HP = np.zeros((2, len(PT) - 1, len(DR) - 1)); SOFT = np.zeros((2, 2, 3)); sw = 0.0; nev = 0; kept = 0.0; w = None
    for f in S["files"][:3]:
        if nev >= n: break
        for url, a, b, ev in reader.chunks(f, 0, n - nev, 100000):
            g = ev.GenPart; w = np.sign(ak.to_numpy(ev.genWeight)).astype(float); sw += w.sum(); nev += len(ev); fl = g.statusFlags
            keep = overlap.keep(ev, S["process"], name); kept += w[keep].sum()
            ph = g[(g.pdgId == 22) & (g.status == 1) & ((fl & 1) == 1) & (g.pt > 10) & (abs(g.eta) < 2.5)]
            lep = g[((abs(g.pdgId) == 11) | (abs(g.pdgId) == 13) | (abs(g.pdgId) == 15)) & ((fl & 1) == 1) & ((fl >> 8 & 1) == 1)]
            par = g[((abs(g.pdgId) <= 5) | (g.pdgId == 21)) & (g.status == 23)]
            # audit split: is the softest final charged lepton of the hard process below 15 GeV (the photon samples need 15 at matrix-element level)?
            # and where does the leading photon come from: 0 a lepton or W/Z, 1 a top or bottom quark, 2 anything else (light quark, gluon, proton)
            fin = g[((fl & 1) == 1) & ((fl >> 8 & 1) == 1) & ((fl >> 13 & 1) == 1) & ((abs(g.pdgId) == 11) | (abs(g.pdgId) == 13) | (abs(g.pdgId) == 15))]
            soft = ak.to_numpy(ak.fill_none(ak.min(fin.pt, axis=1), 1e9) < 15); ph15 = ph[ph.pt > 15]; i15 = ak.argmax(ph15.pt, axis=1, keepdims=True); mo = ph15.genPartIdxMother[i15]
            mid = ak.to_numpy(ak.fill_none(ak.firsts(abs(g.pdgId[ak.where(mo >= 0, mo, 0)])), 0)); org = np.where(np.isin(mid, [11, 13, 15, 23, 24]), 0, np.where(np.isin(mid, [5, 6]), 1, 2)); h15 = ak.to_numpy(ak.num(ph15.pt) > 0)
            for kk in (0, 1): np.add.at(SOFT[kk], (soft[h15 & (keep == (kk == 0))].astype(int), org[h15 & (keep == (kk == 0))]), w[h15 & (keep == (kk == 0))])
            for k, oth in enumerate((lep, par)):
                p = ak.cartesian([ph, oth], nested=True); d = np.hypot(p["0"].eta - p["1"].eta, overlap._dphi(p["0"].phi, p["1"].phi)); dmin = ak.fill_none(ak.min(d, axis=2), 98.0)
                # leading photon of the event by pT, with its distance
                i = ak.argmax(ph.pt, axis=1, keepdims=True); pt = ak.to_numpy(ak.fill_none(ak.firsts(ph.pt[i]), -1.0)); dm = ak.to_numpy(ak.fill_none(ak.firsts(dmin[i]), 98.0)); has = pt > 0
                for sel, T in ((has & keep, H if k == 0 else HP),):
                    T[0] += np.histogram2d(pt[has & keep], dm[has & keep], [PT, DR], weights=w[has & keep])[0]; T[1] += np.histogram2d(pt[has & ~keep], dm[has & ~keep], [PT, DR], weights=w[has & ~keep])[0]
    s = (X["xsec_pb"] or 0) / sw; json.dump(dict(sample=name, process=S["process"], events=nev, kept_fraction=float(kept / sw), pb_per_event=float(s), soft=(SOFT * s).tolist(), lep=(H * s).tolist(), parton=(HP * s).tolist()), open(f"{DIR}/overlap_{name}.json", "w")); print(name, nev, "kept", round(kept / sw, 4))
else:
    R = {}
    for f in glob.glob(f"{DIR}/overlap_*.json"):
        d = json.load(open(f)); r = R.setdefault(d["process"], dict(lep=np.zeros((2, len(PT) - 1, len(DR) - 1)), parton=np.zeros((2, len(PT) - 1, len(DR) - 1)), soft=np.zeros((2, 2, 3)), w=[])); r["soft"] += np.array(d["soft"]); r["lep"] += np.array(d["lep"]); r["parton"] += np.array(d["parton"]); r["w"].append(d["pb_per_event"])
    for a, b in PAIRS:
        if "+" in b and all(x in R for x in b.split("+")): R[b] = {k: sum(np.array(R[x][k]) for x in b.split("+")) if k != "w" else sum((R[x][k] for x in b.split("+")), []) for k in ("lep", "parton", "soft", "w")}
        if a not in R or b not in R: continue
        k = "parton" if a == "QCD_HT" else "lep"; rem = R[a][k][1]; kp = R[b][k][0]; print(f"\n== {a} (removed, pb; one event = {max(R[a]['w']):.3g} pb)  against  {b} (kept, pb; one event = {max(R[b]['w']):.3g} pb); rows: leading prompt photon pT, columns: distance to nearest {'parton' if k == 'parton' else 'prompt lepton'}")
        print("pT \\ dR   " + "".join(f"{DR[j]:>7g}-{DR[j+1]:<7g}" for j in range(len(DR) - 1)))
        for i in range(len(PT) - 1): print(f"{PT[i]:>4g}-{PT[i+1]:<5g}" + "".join(f"{rem[i, j]:>7.3g}/{kp[i, j]:<7.3g}" for j in range(len(DR) - 1)))
        print(f"total removed from {a}: {rem.sum():.4g} pb; kept in {b}: {kp.sum():.4g} pb; removed from {b} (photon sample events without a hard photon): {R[b][k][1].sum():.4g} pb + events with no photon above 10 GeV")
        O = ("lepton or W/Z", "top or b quark", "other (light quark, gluon)")
        for so in (0, 1):
            for o in range(3): print(f"  photon > 15 GeV from {O[o]:27s} softest lepton {'below' if so else 'above'} 15 GeV: removed from {a} {R[a]['soft'][1, so, o]:9.4g} pb   kept in {b} {R[b]['soft'][0, so, o]:9.4g} pb")
