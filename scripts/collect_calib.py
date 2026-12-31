"""collect_calib.py <sample> <max events> <out.npz>: calibration inputs from one file of one sample."""
import sys, numpy as np, awkward as ak
sys.path.insert(0, ".")
from mis import objects, calib, processor, reader, overlap
from mis.config import load
from mis.defs import *
name, nmax, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
C = load(); S = reader.samples()[name]; rows, fat, obj, low = [], [], [], []; nev = 0; drop = np.zeros(objects.ND)
def allchunks():
    left = nmax
    for f in S["files"][:15]:
        for c in reader.chunks(f, 0, left): left -= c[2] - c[1]; yield c
        if left <= 0: return
for url, a, b, ev in allchunks():
    ev = ev[overlap.keep(ev, S["process"])]
    if not len(ev): continue
    M = objects.prepare(ev, C); off, typ, X, iso = objects.build(*M, drop); gen = processor.flat_gen(ev)
    r, f = calib.collect(off, typ, X, iso, M[8], gen, C["objects"]["met_w"]); rows += r; fat += f
    evi = np.repeat(np.arange(len(ev)) + nev, np.diff(off)); keep = np.random.default_rng(1).random(len(typ)) < min(1, 6e5 / max(len(typ), 1)); obj.append(np.column_stack([X[:, :4], evi, typ, iso])[keep]); nev += len(ev)
    L = ev.LowPtElectron; el = ev.Electron
    iso_ = ak.all(ak.cartesian([L.eta, el.eta], nested=True)["0"] * 0 + np.hypot(ak.cartesian([L.eta, el.eta], nested=True)["0"] - ak.cartesian([L.eta, el.eta], nested=True)["1"],
           (ak.cartesian([L.phi, el.phi], nested=True)["0"] - ak.cartesian([L.phi, el.phi], nested=True)["1"] + np.pi) % (2 * np.pi) - np.pi) > 0.05, axis=2)
    q = (L.pt > 1) & (abs(L.eta) < 2.5) & L.convVeto & iso_
    low.append(np.column_stack([ak.to_numpy(ak.flatten(L[k][q])).astype(float) for k in ("pt", "ID", "genPartFlav")]))
np.savez_compressed(out, rows=np.array(rows).reshape(-1, 4), fat=np.array(fat).reshape(-1, 2), obj=np.concatenate(obj) if obj else np.zeros((0, 7)), low=np.concatenate(low) if low else np.zeros((0, 3)), nev=nev)
h = np.bincount(np.array(rows).reshape(-1, 4)[:, 0].astype(int), minlength=NC); print(name[:50], nev, "events; matched:", {HYP[i]: int(h[i]) for i in range(NC) if h[i]})
