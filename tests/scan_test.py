"""Null, closure and grouping tests on the merged store.   python tests/scan_test.py STORE MODE [part/nparts]
 null[s][t] pseudo-data = half A, background = half B, nothing removed; exclusive classes and inclusive combinations, statistics only and with systematics
 closure   the same, but one process removed from the background: WZ, H->ZZ->4l, J/psi, Z->tautau
 peaknull  peak finder on the ungrouped masses of all simulation without the processes that contain narrow resonances
"""
import sys, json, time, numpy as np; sys.path.insert(0, ".")
from mis import scan as X
from mis.store import Store, LAYER
from mis.defs import *
O, mode = sys.argv[1], sys.argv[2]; k, npart = map(int, (sys.argv[3] if len(sys.argv) > 3 else "0/1").split("/")); np_ = int(sys.argv[4]) if len(sys.argv) > 4 else 6
S = X._S = Store(O); I = S.index; t0 = time.time(); out = {}
def pick(layer, miny, maxobj=99):
    q = np.nonzero((I["layer"] == LAYER[layer]) & (I["y"] >= miny))[0]; return q[k::npart]
VAR3 = ("ST", "M", "MET")
DROP = {"WZ": ["WZ"], "H4l": [p for p in S.proc if p in ("ggH_ZZ", "VBF_ZZ")], "Jpsi": ["JpsiPrompt"], "Ztautau": ["DY_M50_tautau"]}
if mode.startswith("null"):
    # null: baseline method, nulls: variant that accounts for simulated samples without events in a region. Suffix t: triggered events only
    sm = "s" in mode[4:]; tr = 1 if "t" in mode[4:] else None
    for layer in ("raw_excl", "grouped_excl"):
        for syst in (False, True):
            q = pick(layer, 1.0); r = X.run(O, [(int(i), v, dict(syst=syst, ntoy=500, maxtoy=5000, samples=sm, trig=tr)) for i in q for v in VAR3], X.region_job, np_); out[f"{layer} {'syst' if syst else 'stat'}"] = r; s = [a for a in r if a["scanned"]]
            for t, u in (("all scanned", s), ("trusted by the weight rule", [a for a in s if a["trusted"]])):
                p = np.array([a["p_global"] for a in u] or [np.nan]); print(f"{mode} {layer:13s} syst={syst!s:5s} {t:27s}: {len(u)} of {len(r)} histograms; fraction with global p<0.32: {(p<.32).mean():.3f}, <0.05: {(p<.05).mean():.4f}, <0.01: {(p<.01).mean():.4f}, <0.00135: {(p<.00135).mean():.5f} ({(p<.00135).sum()})  [{time.time()-t0:.0f}s]", flush=True)
comb = base
TARGET = {  # the final states named in the task; inclusive combinations of ungrouped objects, then labelled compounds
 "WZ": [comb(em=1, ep=1, mm=1), comb(em=1, ep=1, mp=1), comb(mm=1, mp=1, em=1), comb(mm=1, mp=1, ep=1), comb(em=2, ep=1), comb(em=1, ep=2), comb(mm=2, mp=1), comb(mm=1, mp=2)],
 "H4l": [comb(em=2, ep=2), comb(em=1, ep=1, mm=1, mp=1), comb(mm=2, mp=2)], "Jpsi": [comb(mm=1, mp=1), comb(mm=1, smp=1), comb(smm=1, mp=1), comb(smm=1, smp=1)],
 "Ztautau": [comb(tm=1, tp=1), comb(em=1, mp=1), comb(ep=1, mm=1), comb(em=1, tp=1), comb(ep=1, tm=1), comb(mm=1, tp=1), comb(mp=1, tm=1)]}
GROUPED = {"WZ": [(comb(**{l: 1}), comp(z)) for z in ("Z(ee)", "Z(mm)") for l in ("em", "ep", "mm", "mp")] + [(0, comp(z, w)) for z in ("Z(ee)", "Z(mm)") for w in ("W-(e)", "W+(e)", "W-(mu)", "W+(mu)")],
           "H4l": [(0, comp("H(ZZ)"))], "Jpsi": [(0, comp("Jpsi(mm)"))], "Ztautau": [(0, comp("Z(tautau)"))]}
WZ_MET = [c + comb(met=1) for c in TARGET["WZ"]]
if mode.startswith("closure"):
    # closure: baseline method; closures: variant with samples; suffix t: triggered events only
    sm = "s" in mode[7:]; tr = 1 if "t" in mode[7:] else None
    for name, dr in DROP.items():
        if not dr or any(d not in S.proc for d in dr): print(name, "process not in store:", dr); continue
        # (a) every exclusive class where the removed process is expected to give at least one event
        q = []
        for i in pick("raw_excl", 1.0):
            h = S.hist(int(i), "ST", trig=tr)
            if h is not None and sum(h[2][S.proc.index(d)].sum() for d in dr) >= 1: q.append(int(i))
        kw = dict(syst=True, ntoy=500, maxtoy=5000, drop=dr, trig=tr, samples=sm); r = X.run(O, [(i, v, kw) for i in q for v in VAR3], X.region_job, np_); s = [a for a in r if a["scanned"]]; f = [a for a in s if a["p_global"] < 0.00135]; good = [a for a in f if a.get("removed_in_region", 0) > 0.5 * (a["n"] - a["b"])]
        print(f"== {name} {mode}: {len(q)} exclusive classes, {len(s)} scannable histograms, {len(f)} flagged (global p<0.00135), {len(good)} of them because of the removed process [{time.time()-t0:.0f}s]")
        print(f"   trusted by the weight rule: {sum(a['trusted'] for a in s)} scanned, {sum(a['trusted'] for a in f)} flagged, {sum(a['trusted'] for a in good)} because of the removed process")
        for a in sorted(good, key=lambda a: -a["lnp"])[:4]: print(f"      {S.label(a['i']):36s} {a['var']:4s} {a['x0']:.4g}-{a['x1']:.4g} GeV: N={a['n']} B={a['b']:.4g}+-{a['sb']:.3g}, removed process {a['removed_in_region']:.4g}, local p={a['p_local']:.2g}", flush=True)
        # (b) the named final states
        t = [S.find(c, 0, "raw") for c in TARGET[name] + (WZ_MET if name == "WZ" else [])] + [S.find(b, c, "grouped") for b, c in GROUPED[name]]; t = [i for i in t if i is not None]
        rt = X.run(O, [(i, v, kw) for i in t for v in VAR3], X.region_job, np_); out[name] = dict(exclusive=r, target=rt, lumi=[])
        for a in sorted([a for a in rt if a["scanned"]], key=lambda a: -a["lnp"])[:5]: print(f"   target {S.label(a['i']):33s} {a['var']:4s} {a['x0']:.4g}-{a['x1']:.4g} GeV: N={a['n']} B={a['b']:.4g}+-{a['sb']:.3g}, removed {a.get('removed_in_region', 0):.4g}, heaviest event {a['wmax']:.3g}, local p={a['p_local']:.2g} global p{'<' if a['p_global_is_limit'] else '='}{a['p_global']:.2g}", flush=True)
        print(f"   target histograms: {len(rt)}, scannable {sum(a['scanned'] for a in rt)}")
        if not sm:
            L = X.run(O, [(i, v, dict(drop=dr, trig=tr)) for i in t for v in VAR3], X.needed_lumi, np_); out[name]["lumi"] = L; k3 = ("as simulated", "unlimited simulation", "unlimited simulation, no systematics")
            for a in sorted(L, key=lambda a: min(a[k3[1]] or 1e9, a[k3[0]] or 1e9))[:3]: print(f"   luminosity for local 5 sigma, {S.label(a['i']):30s} {a['var']:4s}: " + "; ".join(f"{k}: {('%.3g/fb' % a[k]) if a[k] else 'never (up to 60 /ab)'}" for k in k3) + f"  (removed {a['signal']:.3g}, other {a['background']:.3g} events)", flush=True)
RES = ["JpsiPrompt", "Upsilon"]                                    # narrow resonances are real peaks; everything else in the simulation is kept
if mode == "peaks":
    # peak finder on every ungrouped inclusive mass spectrum with visible objects only, all processes in: it should find J/psi, Upsilon and Z and little else
    q = pick("raw", 100.0); r = X.run(O, [(int(i), "M", dict(ntoy=100, maxtoy=2000, trig=1)) for i in q], X.peak_job, np_); s = sorted([a for a in r if a["scanned"]], key=lambda a: -a["Z_local"]); out["peaks"] = r
    print(f"{len(q)} spectra, {len(s)} with enough pseudo-data [{time.time()-t0:.0f}s]")
    for a in s[:25]: print(f"   {S.label(a['i']):36s} m={a['mass']:.4g} GeV Z={a['Z_local']:.1f} global p{'<' if a['p_global_is_limit'] else '='}{a['p_global']:.2g} N={a['N']} at {59.7*a['f']:.3g}/fb chi2/ndf={a['chi2ndf']:.2f} order {a['order']}")
if mode == "grouping":
    # ttbar alone: has real W and top, no real Z, H, J/psi (prompt) or Upsilon
    others = [p for p in S.proc if p != "TT"]
    for layer in ("raw", "grouped"):
        q = [i for i in pick(layer, 1500.0) if (S.index["b"][i] == 0 or layer == "grouped")]; r = X.run(O, [(int(i), "M", dict(ntoy=200, trig=1, drop=others)) for i in q], X.peak_job, np_); out[layer] = r
        s = sorted([a for a in r if a["scanned"]], key=lambda a: -a["Z_local"]); p = np.array([a["p_global"] for a in s]); print(f"tt alone, {layer}: {len(q)} spectra, {len(s)} scanned; global p<0.05: {(p<.05).mean() if len(p) else 0:.3f}, <0.01: {(p<.01).mean() if len(p) else 0:.3f} [{time.time()-t0:.0f}s]")
        for a in s[:15]: print(f"   {S.label(a['i']):44s} m={a['mass']:.4g} GeV Z={a['Z_local']:.1f} global p{'<' if a['p_global_is_limit'] else '='}{a['p_global']:.2g} N={a['N']} S={a['signal']:.0f}+-{a['signal_err']:.0f} chi2/ndf={a['chi2ndf']:.2f}")
json.dump(out, open(f".cache/tests_scan_{mode}_{k}.json", "w"))
