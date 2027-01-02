"""config/dy_cells_2018.json: generator-level content of the Z+jets samples that are joined (config "stitch", mis/overlap.py: share), from ALL their files.
  ./env.sh python scripts/dy_cells.py [PROCESSES]      (default 6; three branches per file over xrootd; files already read are kept in .cache/dy_cells)
For every sample: sum of the signs of the generator weights, and number of events, in cells of LHE_Vpt (first cell: exactly zero) x LHE_NpNLO.
Used by scripts/make_xsec.py (cross section of the 0-50 GeV sample) and tests/test_stitch.py (do the samples agree with each other, cell by cell?)."""
import sys, os, json, hashlib, multiprocessing as mp, numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(ROOT)
EDGES = [0.0, 1e-6, 2, 5, 10, 20, 30, 40, 50, 100, 250, 400, 650, 1e9]; CACHE = ".cache/dy_cells"; SITES = ("root://cmseos.fnal.gov/", "root://cmsxrootd.fnal.gov/", "root://cms-xrd-global.cern.ch/", "root://xrootd-cms.infn.it/")
def one(a):
    import uproot
    n, f = a; c = f"{CACHE}/{hashlib.md5(f.encode()).hexdigest()}.json"
    if os.path.exists(c): return n, f, json.load(open(c))
    err = ""
    for r in SITES:
        try:
            x = uproot.open(r + f, timeout=90)["Events"].arrays(["LHE_Vpt", "LHE_NpNLO", "genWeight"], library="np"); w = np.sign(x["genWeight"]).astype(int); v = x["LHE_Vpt"].astype(float); j = x["LHE_NpNLO"].astype(int); g = np.abs(x["genWeight"])
            assert len(w) and (v >= 0).all() and ((j >= 0) & (j <= 2)).all() and np.isfinite(v).all(); i = np.digitize(v, EDGES) - 1; H = np.zeros((len(EDGES) - 1, 3), int); N = np.zeros_like(H); np.add.at(H, (i, j), w); np.add.at(N, (i, j), 1)
            d = dict(events=len(w), signed=H.tolist(), count=N.tolist(), vmin=float(v[v > 0].min()), gmin=float(g.min()), gmax=float(g.max())); json.dump(d, open(c + ".tmp", "w")); os.replace(c + ".tmp", c); return n, f, d
        except Exception as e: err += f" {r}: {type(e).__name__} {str(e)[:80]};"
    return n, f, err
if __name__ == "__main__":
    os.makedirs(CACHE, exist_ok=True); S = json.load(open("config/samples_2018.json"))["samples"]; T = json.load(open("config/year_2018.json"))["stitch"]["DY_M50"]["samples"]
    J = [(n, f) for n in T for f in S[n]["files"]]; R = {n: dict(events=0, signed=0, count=0, files=0, vmin=1e9, gmin=1e99, gmax=0.0) for n in T}; bad = []
    with mp.get_context("spawn").Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 6) as P:
        for k, (n, f, d) in enumerate(P.imap_unordered(one, J)):
            if k % 50 == 0: print(k, "of", len(J), flush=True)
            if isinstance(d, str): bad.append((n, f, d)); continue
            r = R[n]; r["events"] += d["events"]; r["files"] += 1; r["signed"] = r["signed"] + np.array(d["signed"]); r["count"] = r["count"] + np.array(d["count"]); r["vmin"] = min(r["vmin"], d["vmin"]); r["gmin"] = min(r["gmin"], d["gmin"]); r["gmax"] = max(r["gmax"], d["gmax"])
    for b in bad: print("NOT READ", *b)
    for n, r in R.items():
        ok = r["events"] == S[n]["nevents"] and r["gmax"] - r["gmin"] < 1e-5 * r["gmax"]; print(f"{n[11:42]:32s} {r['files']} files, {r['events']} events (DAS {S[n]['nevents']}), smallest nonzero LHE_Vpt {r['vmin']:.3g}, one size of weight: {r['gmax'] - r['gmin'] < 1e-5 * r['gmax']} {'' if ok else '  <-- INCOMPLETE OR UNEXPECTED'}")
        r["signed"] = np.asarray(r["signed"]).tolist(); r["count"] = np.asarray(r["count"]).tolist()
    if bad: sys.exit(f"{len(bad)} files not read; run again. Nothing written.")
    json.dump(dict(_source="scripts/dy_cells.py: all files of each sample; signed: sum of the signs of genWeight; rows: LHE_Vpt ranges between `edges` (the first row is LHE_Vpt = 0 exactly); columns: LHE_NpNLO 0, 1, 2", edges=EDGES, samples=R), open("config/dy_cells_2018.json", "w"), indent=None)
