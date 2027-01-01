"""Muon FSR recovery: does adding the FsrPhoton back to the muon move Z -> mu mu events from the low tail into the peak?
  python tests/test_fsr.py [events]     (Drell-Yan M-50 simulation; prints the dimuon mass before and after, same events)"""
import sys, json, copy, numpy as np; sys.path.insert(0, ".")
from mis import reader, objects, overlap
from mis.config import load
from mis.defs import *
n = int(sys.argv[1]) if len(sys.argv) > 1 else 150000; C = load(); C0 = dict(C); C0["objects"] = dict(C["objects"], fsr_drovert2=-1.0)       # -1: no photon passes
S = reader.samples()["DYJetsToLL_M-50_TuneCP5_13TeV-amcatnloFXFX-pythia8"]; R = {}
for url, a, b, ev in reader.chunks(S["files"][0], 0, n, 75000):
    for tag, cfg in (("without", C0), ("with", C)):
        M = objects.prepare(ev, cfg); off, typ, X, iso = objects.build(*M, np.zeros(objects.ND)); r = R.setdefault(tag, dict(m=[], nmu=0, nadd=0))
        mu = ((typ == MM) | (typ == MP)) & (iso == 1); r["nmu"] += int(mu.sum()); evi = np.repeat(np.arange(len(off) - 1), np.diff(off))[mu]; x = X[mu]
        u, st, c = np.unique(evi, return_index=True, return_counts=True); st = st[c == 2]; p, q = x[st], x[st + 1]; os = p[:, 4] * q[:, 4] < 0
        m = np.sqrt(np.maximum(0, 2 * p[:, 0] * q[:, 0] * (np.cosh(p[:, 1] - q[:, 1]) - np.cos(p[:, 2] - q[:, 2])))); r["m"].append(m[os])
out = {}
for tag, r in R.items():
    m = np.concatenate(r["m"]); z = m[(m > 60) & (m < 120)]; out[tag] = dict(isolated_muons=r["nmu"], pairs=len(m), in_60_120=len(z), in_86_96=int(((m > 86.2) & (m < 96.2)).sum()), in_60_86=int(((m > 60) & (m < 86.2)).sum()), median=float(np.median(z)), width68=float((np.quantile(z, .84) - np.quantile(z, .16)) / 2))
    print(f"{tag:8s} FSR: isolated muons {r['nmu']}, opposite-charge pairs {len(m)}, 60-120 GeV {len(z)}, within 5 GeV of the Z mass {out[tag]['in_86_96']}, low tail 60-86 GeV {out[tag]['in_60_86']}, median {out[tag]['median']:.2f}, half-width (68%) {out[tag]['width68']:.2f} GeV")
json.dump(out, open(".cache/tests_fsr.json", "w"))
