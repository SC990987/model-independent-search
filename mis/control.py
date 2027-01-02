"""Candidates in the QCD control regions of docs/control_regions.md:  python -m mis.control --sample NAME --files i:j --out out.npz [--data] [--max-events N]
Works on collision data (certified sections, control triggers only) and on simulation (for the subtraction of W and Z, and for the closure test).
Writes one row per candidate; nothing else of an event is kept. Rates and their uncertainties: scripts/fake_fit.py."""
import argparse, json, os, sys, time, numpy as np, awkward as ak
from . import objects, overlap, reader
from .config import load
from .processor import Classifier
from .run import READERR, ROOT
from .defs import *
# region: (kind, primary data set, [(path, pT from, pT to)], needs a jet from the trigger)
LEP = {"A": ("mu", "DoubleMuon", [("Mu8", 10, 20), ("Mu17", 20, 1e9)]), "B": ("el", "EGamma", [("Ele8_CaloIdM_TrackIdM_PFJet30", 10, 20), ("Ele17_CaloIdM_TrackIdM_PFJet30", 20, 25), ("Ele23_CaloIdM_TrackIdM_PFJet30", 25, 1e9)]),
       "C": ("mu", "DoubleMuon", [("Mu8_TrkIsoVVL", 10, 20), ("Mu17_TrkIsoVVL", 20, 26)]), "Ci": ("mu", "SingleMuon", [("IsoMu24", 26, 1e9)]),
       "D": ("el", "EGamma", [("Ele12_CaloIdL_TrackIdL_IsoVL_PFJet30", 15, 25), ("Ele23_CaloIdL_TrackIdL_IsoVL_PFJet30", 25, 43)]), "Di": ("el", "EGamma", [("Ele32_WPTight_Gsf", 43, 1e9)])}
JETS = [("PFJet80", 80), ("PFJet140", 140), ("PFJet200", 200), ("PFJet260", 260), ("PFJet320", 320), ("PFJet400", 400), ("PFJet450", 450), ("PFJet500", 500)]; TAUTAU = "DoubleMediumChargedIsoPFTauHPS35_Trk1_eta2p1_Reg"
REG = {r: i for i, r in enumerate(("A", "B", "C", "Ci", "D", "Di", "E", "F", "Xmu", "Xel", "Xtau", "Gm", "Ge"))}      # X: simulation only, all candidates that are not real, no trigger and no cuts (closure test)
COLS = ["region", "path", "passes", "pt", "abseta", "mt", "met", "jet_pt", "real", "w", "half", "cone"]        # cone: pT used for the factor (objects.prepare); jet_pt: away jet (A-D), leading jet (E), the other tau (F)
KEEP_MT = 20.0; KEEP_MET = 20.0

def candidates(ev, C, sim, w, regions):
    """Rows for the events ev (already filtered)."""
    fails = {}; M = objects.prepare(ev, C, sim=sim, fails=fails); n = len(ev); hlt = {p: ak.to_numpy(ev.HLT[p]) for p in set(ev.HLT.fields) & PATHS}; out = []; no = np.zeros(n, bool)
    J, F = M[7], M[6]; je = np.repeat(np.arange(n), np.diff(J[0])); jok = (J[1][:, 6] > 0); met = M[8][:, 0]; mphi = M[8][:, 1]; half = (ak.to_numpy(ev.event) >> 1) & 1
    K = {}
    for kind, a in (("mu", 0), ("el", 1), ("tau", 4)):
        off, m = M[a]; ok = (m[:, 6] > 0) & (m[:, 7] > 0) if kind != "tau" else m[:, 6] > 0; use = ok | fails[kind]; e = np.repeat(np.arange(n), np.diff(off)); flav = ak.to_numpy(ak.flatten(ev[{"mu": "Muon", "el": "Electron", "tau": "Tau"}[kind]].genPartFlav)).astype(int) if sim else np.zeros(len(m), int)
        q = np.nonzero(use)[0]; cn = np.where(ok, m[:, 0], fails["cone"][{"mu": 0, "el": 1, "tau": 2}[kind]]); K[kind] = dict(e=e[q], cone=cn[q], m=m[q], ok=ok[q], real=np.isin(flav[q], (1, 15, 22) if kind != "tau" else (1, 2, 3, 4, 5)))
    # electrons or taus on top of a muon (or electron) are not counted twice
    def clean(a, b, r):
        """Candidates of a that have no candidate of b closer than r."""
        A, B = K[a], K[b]; bad = np.zeros(len(A["e"]), bool); s = np.searchsorted(B["e"], A["e"]); t = np.searchsorted(B["e"], A["e"], side="right")
        for d in range(int((t - s).max()) if len(s) else 0): i = np.nonzero(s + d < t)[0]; j = s[i] + d; bad[i] |= np.hypot(A["m"][i, 1] - B["m"][j, 1], (A["m"][i, 2] - B["m"][j, 2] + np.pi) % (2 * np.pi) - np.pi) < r
        for k in A: A[k] = A[k][~bad]
    clean("el", "mu", 0.4); clean("tau", "mu", 0.4); clean("tau", "el", 0.4)
    def others(e, m):
        """Number of jets, and pT of the leading one, at a distance > 0.4 from the candidate (a failing lepton sits inside a jet of its own, a passing one does not)."""
        j0 = J[0]; c_ = np.zeros(len(e)); b = np.zeros(len(e)); cnt = np.diff(j0)[e]
        for d in range(int(cnt.max()) if len(cnt) else 0): i = np.nonzero(d < cnt)[0]; j = j0[e[i]] + d; g = jok[j] & (np.hypot(J[1][j, 1] - m[i, 1], (J[1][j, 2] - m[i, 2] + np.pi) % (2 * np.pi) - np.pi) > 0.4); c_[i] += g; b[i] = np.maximum(b[i], np.where(g, J[1][j, 0], 0.0))
        return c_, b
    if "Xmu" in regions:
        for kind in ("mu", "el", "tau"): k = K[kind]; s = ~k["real"]; m = k["m"][s]; e = k["e"][s]; nj, lead = others(e, m); out.append(np.stack([np.full(len(e), REG["X" + kind]), nj, k["ok"][s], m[:, 0], np.abs(m[:, 1]), np.sqrt(np.maximum(2 * m[:, 0] * met[e] * (1 - np.cos(m[:, 2] - mphi[e])), 0)), met[e], lead, k["real"][s], w[e], half[e], k["cone"][s]], 1).astype(np.float32))
    nl = np.bincount(K["mu"]["e"], minlength=n) + np.bincount(K["el"]["e"], minlength=n); veto = (nl > 0)
    def row(reg, path, ok, m, mt, e, jp, real, cn): out.append(np.stack([np.full(len(e), REG[reg]), path, ok, m[:, 0], np.abs(m[:, 1]), mt, met[e], jp, real, w[e], half[e], cn], 1).astype(np.float32))
    def away(e, m, dr):
        """Largest jet pT at a distance > dr from the object, per candidate."""
        j0 = J[0]; b = np.zeros(len(e)); cnt = np.diff(j0)[e]
        for d in range(int(cnt.max()) if len(cnt) else 0): i = np.nonzero(d < cnt)[0]; j = j0[e[i]] + d; g = jok[j] & (np.hypot(J[1][j, 1] - m[i, 1], (J[1][j, 2] - m[i, 2] + np.pi) % (2 * np.pi) - np.pi) > dr); b[i] = np.maximum(b[i], np.where(g, J[1][j, 0], 0.0))
        return b
    for r in regions:
        if r not in LEP: continue
        kind, _, paths = LEP[r]; k = K[kind]; s = nl[k["e"]] == 1
        if not s.any(): continue
        e, m, ok, real, cn = k["e"][s], k["m"][s], k["ok"][s], k["real"][s], k["cone"][s]; mt = np.sqrt(np.maximum(2 * m[:, 0] * met[e] * (1 - np.cos(m[:, 2] - mphi[e])), 0)); jp = away(e, m, 1.0)
        for i, (p, lo, hi) in enumerate(paths):
            if p not in hlt: continue
            t = hlt[p][e] & (m[:, 0] >= lo) & (m[:, 0] < hi) & (jp > 20) & (((mt < KEEP_MT) & (met[e] < KEEP_MET)) | (ok & (mt > 70) & (mt < 120) & (met[e] > 30) & (jp > 30) & (r not in ("Ci", "Di"))))
            row(r, np.full(t.sum(), i), ok[t], m[t], mt[t], e[t], jp[t], real[t], cn[t])
    k = K["tau"]
    if "E" in regions or "Gm" in regions:
        lead = np.zeros(n); le = np.zeros(n); lp = np.zeros(n); o = np.lexsort((-J[1][:, 0] * jok, je)); u, f = np.unique(je[o], return_index=True); f = o[f]; g = jok[f]; lead[u[g]] = J[1][f[g], 0]; le[u[g]] = J[1][f[g], 1]; lp[u[g]] = J[1][f[g], 2]
        path = np.full(n, -1)
        for i, (p, th) in enumerate(JETS):
            if p in hlt: path = np.where(lead > 1.2 * th, np.where(hlt[p], i, -1), path)          # the highest path whose plateau is reached must have fired
        far = lambda e, m: np.hypot(m[:, 1] - le[e], (m[:, 2] - lp[e] + np.pi) % (2 * np.pi) - np.pi) > 1.0
        for r, kind in (("Gm", "mu"), ("Ge", "el")):               # leptons in jet-triggered events: no lepton trigger, down to the lowest momenta
            q = K[kind]; e, m = q["e"], q["m"]
            if r not in regions or not len(e): continue
            mt = np.sqrt(np.maximum(2 * m[:, 0] * met[e] * (1 - np.cos(m[:, 2] - mphi[e])), 0)); s = (path[e] >= 0) & (nl[e] == 1) & (met[e] < 60) & (mt < KEEP_MT) & far(e, m); row(r, path[e][s], q["ok"][s], m[s], mt[s], e[s], lead[e][s], q["real"][s], q["cone"][s])
        e, m = k["e"], k["m"]; s = (path[e] >= 0) & ~veto[e] & (met[e] < 60) & (np.hypot(m[:, 1] - le[e], (m[:, 2] - lp[e] + np.pi) % (2 * np.pi) - np.pi) > 1.0); row("E", path[e][s], k["ok"][s], m[s], np.zeros(s.sum()), e[s], lead[e][s], k["real"][s], k["cone"][s])
    if "F" in regions and TAUTAU in hlt and len(k["e"]):
        nt = np.bincount(k["e"], minlength=n); s = (nt[k["e"]] == 2) & hlt[TAUTAU][k["e"]] & ~veto[k["e"]]; i = np.nonzero(s)[0]
        if len(i): a, b = i[0::2], i[1::2]; x = np.concatenate([a, b]); y = np.concatenate([b, a]); g = (k["m"][x, 0] > 50) & (k["m"][y, 0] > 50) & ~k["ok"][y]; x, y = x[g], y[g]; row("F", np.zeros(len(x)), k["ok"][x], k["m"][x], np.zeros(len(x)), k["e"][x], k["m"][y, 0], k["real"][x], k["cone"][x])
    return np.concatenate(out) if out else np.zeros((0, len(COLS)), np.float32)

PATHS = {p for _, _, P in LEP.values() for p, _, _ in P} | {p for p, _ in JETS} | {TAUTAU}
OF = {"DoubleMuon": ["A", "C"], "SingleMuon": ["Ci"], "EGamma": ["B", "D", "Di"], "JetHT": ["E", "Gm", "Ge"], "Tau": ["F"]}
NEED = {r: [p for p, _, _ in LEP[r][2]] if r in LEP else [p for p, _ in JETS] if r in ("E", "Gm", "Ge") else [TAUTAU] if r == "F" else [] for r in REG}

def main():
    p = argparse.ArgumentParser(); A = p.add_argument; A("--sample", required=True); A("--files", default="0:1"); A("--max-events", type=int, default=0); A("--out", required=True); A("--year", default="2018"); A("--data", action="store_true"); A("--stage", action="store_true"); A("--chunk", type=int, default=100000); A("--select", default=""); A("--skip-events", type=int, default=0); A("--max-bins", type=int, default=0); a = p.parse_args()
    S = (json.load(open(f"{ROOT}/config/data_{a.year}.json"))["samples"] if a.data else reader.samples(a.year))[a.sample]; i, j = map(int, a.files.split(":")); regions = OF[S["pd"]] if a.data else list(REG); paths = [q for r in regions for q in NEED[r]]; P = Classifier(S["process"], a.year, a.select, a.sample, S["group"], S.get("pd") if a.data else None); C = P.C
    # Z+jets: only the inclusive sample is used in the control regions, with its full weight. The weight that joins it with the samples binned in pT(Z) and in the number of
    # partons (overlap.share) is right only when all ten are run; applied to the inclusive sample alone it made the Z subtraction three times too small (docs/audit2.md, finding 2).
    st = C.get("stitch", {}).get(S["process"]); assert not st or a.sample.split("_ext")[0] == st["inclusive"], (a.sample, "is not used in the control regions: run the inclusive sample", st and st["inclusive"])
    R = []; m = dict(sample=a.sample, group=S["group"], process=S["process"], select=a.select, data=S.get("pd") if a.data else None, events=0, sumgenw=0.0, triggered=0, kept=0, files_done=[], files_failed=[], runs=[]); t0 = time.time(); left = a.max_events or 10**12; bad = False
    for f in S["files"][i:j]:
        loc = None; 
        try:
            loc = reader.stage(f) if a.stage else None; src = loc or f; done = []
            for u, x, y, ev in reader.chunks(src, 0, min(left, reader.open_any(src)[1]), a.chunk):
                w = np.ones(len(ev)); g = 0.0
                if not a.data: gw, w = P.weights(ev); g = gw.sum(); keep = overlap.keep(ev, S["process"], a.sample) & overlap.part(ev, a.select)
                else: keep = P.certified(ev)
                h = np.zeros(len(ev), bool)
                for q in paths:
                    if q in ev.HLT.fields: h |= ak.to_numpy(ev.HLT[q])
                if not a.data: h[:] = True                      # simulation: the closure rows need all events; the regions check their own trigger
                keep &= h; e1 = ev[keep]; r = np.zeros((0, len(COLS)), np.float32); nk = 0
                if len(e1):
                    flt, hot, hem = P.select_events(e1, not a.data); s = flt & ~hot & ~hem; nk = int(s.sum())
                    if nk: r = candidates(e1[s], C, not a.data, w[keep][s], regions)
                done.append((r, len(ev), g, int(h.sum()), nk))
            for r, n, g, h, nk in done: R.append(r); m["events"] += n; m["sumgenw"] += float(g); m["triggered"] += h; m["kept"] += nk; left -= n
            m["files_done"].append(f)
        except READERR as e: m["files_failed"].append([f, str(e)[:200]]); print("FAILED FILE", f, str(e)[:200], flush=True)
        finally:
            if loc and os.path.exists(loc): os.remove(loc)
        if left <= 0: break
    R = np.concatenate(R) if R else np.zeros((0, len(COLS)), np.float32); m["seconds"] = time.time() - t0; np.savez_compressed(a.out, R=R, meta=json.dumps(m))
    print(f"{a.sample}: {m['events']} events, {m['triggered']} with a control trigger, {len(R)} candidates, {m['seconds']:.0f}s, failed files {len(m['files_failed'])}", flush=True); sys.exit(2 if m["files_failed"] and not m["files_done"] else 3 if m["files_failed"] else 0)
if __name__ == "__main__": main()
