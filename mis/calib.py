"""Collect what config/shapes_<year>.json is made from: truth-matched masses, objects for event mixing, tagged-jet masses,
low-pT electron scores. Only simulation is used."""
import numpy as np, awkward as ak, numba as nb
from .defs import *
from . import objects, processor
from .objects import mass2, dr2
from .truth import find, match, merged, ML
U = np.uint64

@nb.njit(cache=True)
def collect(off, typ, X, iso, met, gen, metmin):
    """Rows (hyp, m, sigma, code) for truth-matched compounds. code: 0 resolved pair/quad mass, 1 mT with MET, 2 merged jet mass,
    10/11/12 tau pair (two hadronic, lepton + hadronic, e mu); for tau pairs the third column is pT1 x pT2, not a resolution."""
    goff, pdg, mom, flags, gpt, geta, gphi, voff, vmom, vX = gen; out = []; H = np.empty(40, np.int64); NL = np.empty(40, np.int64); LV = np.empty((40, ML, 5))
    fat = []; one = U(1)
    for i in range(len(off) - 1):
        a, b = off[i], off[i + 1]; nt = find(i, goff[i], goff[i + 1], pdg, mom, flags, gpt, geta, gphi, voff, vmom, vX, H, NL, LV); usedfat = U(0)
        for t in range(nt):
            h = H[t]; mk, acc, _ = match(LV[t], NL[t], typ, X, a, b)
            if mk == U(0):
                mj = merged(LV[t], NL[t], typ, X, a, b)
                if mj >= 0: out.append((float(h), X[a + mj, 3], 0.0, 2.0)); usedfat |= one << U(mj)
                continue
            px = py = pz = en = r2 = 0.0; k = 0; idx = np.zeros(ML, np.int64)
            for r in range(a, min(b, a + 62)):
                if (mk >> U(r - a)) & one:
                    px += X[r, 0] * np.cos(X[r, 2]); py += X[r, 0] * np.sin(X[r, 2]); pz += X[r, 0] * np.sinh(X[r, 1]); en += np.sqrt(X[r, 3] ** 2 + (X[r, 0] * np.cosh(X[r, 1])) ** 2); r2 += X[r, 5] ** 2; idx[k] = r; k += 1
            m = np.sqrt(max(0.0, en * en - px * px - py * py - pz * pz)); pt = np.hypot(px, py)
            if H_WEM <= h <= H_WTP:
                if met[i, 0] > metmin: out.append((float(h), np.sqrt(2 * pt * met[i, 0] * (1 - np.cos(np.arctan2(py, px) - met[i, 1]))), 0.0, 1.0))
            elif h == H_HWW:
                if met[i, 0] > metmin: out.append((float(h), np.sqrt(2 * pt * met[i, 0] * (1 - np.cos(np.arctan2(py, px) - met[i, 1]))), 0.0, 1.0))
            else:
                s = 0.5 * m * np.sqrt(r2) if h != H_HZZ else 0.5 * m * np.sqrt(r2 / 2)
                if h == H_THAD:                 # sigma as in grouping: b jet and the W pair
                    ib = idx[0]
                    for z in range(k):
                        if typ[idx[z]] == JB: ib = idx[z]
                    s = 0.5 * m * np.sqrt(X[ib, 5] ** 2 + 0.5 * (r2 - X[ib, 5] ** 2))
                c = 0.0
                if h in (H_ZTT, H_HTT):         # tau pairs: channel in the code, and pT1 x pT2 in place of the resolution (scripts/tt_cond.py)
                    f0, f1 = typ[idx[0]] // 2, typ[idx[1]] // 2; c = 10.0 if (f0 == 2 and f1 == 2) else (11.0 if (f0 == 2 or f1 == 2) else 12.0); s = X[idx[0], 0] * X[idx[1], 0]
                out.append((float(h), m, s, c))
        for r in range(a, min(b, a + 62)):
            if FV <= typ[r] <= FT and not (usedfat >> U(r - a)) & one: fat.append((float(typ[r]), X[r, 3]))
    return out, fat

@nb.njit(cache=True)
def mix(o1, o2, npair, drmin, m1min, seed):
    """x = (m^2-m1^2-m2^2)/(pT1 pT2) for objects drawn from different events (rows: pt, eta, phi, mass, event)."""
    np.random.seed(seed); out = np.empty(npair); n = 0; tries = 0
    while n < npair and tries < 50 * npair:
        tries += 1; i = np.random.randint(len(o1)); j = np.random.randint(len(o2))
        if o1[i, 4] == o2[j, 4]: continue
        if dr2(o1[i, 1], o1[i, 2], o2[j, 1], o2[j, 2]) < drmin * drmin: continue
        m2 = mass2(o1[i, 0], o1[i, 1], o1[i, 2], o1[i, 3], o2[j, 0], o2[j, 1], o2[j, 2], o2[j, 3])
        out[n] = max(m2 - o1[i, 3] ** 2 - o2[j, 3] ** 2, 1e-12) / (o1[i, 0] * o2[j, 0]); n += 1
    return out[:n]
