"""Compiled event loop: masks, grouping, histogram filling, truth counters."""
import numpy as np, numba as nb
from .defs import *
from .combos import base_mask, fill_objects, add, addv, lbin, SH, MX
from .grouping import candidates, solve, MAXC, MAXPACK
from .truth import find, match, merged, ML
from .objects import dr2, field
U = np.uint64
COARSE = np.array([0, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0] + [0]*8 + [1]*13 + [0, 0, 1, 1, 1, 0], np.bool_)  # 5% bins if jets, taus or neutrinos enter
NUH = np.zeros(NC, np.bool_); NUH[[H_ZTT, H_WEM, H_WEP, H_WMM, H_WMP, H_WTM, H_WTP, H_TLM, H_TLP, H_HWW, H_HTT]] = True

@nb.njit(cache=True)
def _p4(X, i, o):
    c, s = np.cos(X[i, 2]), np.sin(X[i, 2]); pz = X[i, 0] * np.sinh(X[i, 1])
    o[0] = X[i, 0] * c; o[1] = X[i, 0] * s; o[2] = pz; o[3] = np.sqrt(X[i, 3] ** 2 + X[i, 0] ** 2 + pz * pz); o[4] = np.sqrt(X[i, 3] ** 2 + X[i, 0] ** 2); o[5] = X[i, 0]; o[6] = 0.0

@nb.njit(cache=True)
def _sysfill(oX, oN, E_b, E_c, small0, ws, c0, KS, VS, usedS, cntS):
    """Systematics table: one exclusive class, S_T, mass, MET in 10% bins and the yield. ws: values added to the columns c0, c0+1, ... of the row."""
    px = py = pz = en = et = st = 0.0; nu = False; nobj = 0; mpt = 0.0
    for f in range(NB + NC):
        c = min(int(oN[f + 1] - oN[f]), int(MX[f]) if f < NB else 3)          # the same objects as in fill_objects: counts saturate
        for q in range(oN[f], oN[f] + c):
            x = oX[q]; px += x[0]; py += x[1]; pz += x[2]; en += x[3]; et += x[4]; st += x[5]; nobj += 1
            if x[6] > 0: nu = True
            if f == ME: mpt = x[5]
    m2 = et * et - px * px - py * py if nu else en * en - px * px - py * py - pz * pz; m = np.sqrt(max(0.0, m2)); one = U(1)
    sb = lbin(st); mb = lbin(m); pb = lbin(mpt)
    addv(KS, VS, usedS, cntS, E_b, E_c, small0 | (one << U(16)) | U(sb - sb % 10), ws, c0)
    if nobj > 1 or E_c != U(0): addv(KS, VS, usedS, cntS, E_b, E_c, small0 | (one << U(16)) | U(mb - mb % 10) | (one << U(11)), ws, c0)
    if mpt > 0: addv(KS, VS, usedS, cntS, E_b, E_c, small0 | (one << U(16)) | U(pb - pb % 10) | (U(2) << U(11)), ws, c0)
    addv(KS, VS, usedS, cntS, E_b, E_c, small0 | (one << U(16)) | (U(3) << U(11)), ws, c0)

@nb.njit(cache=True)
def loop(off, typ, X, iso, met, w, half, trig, consts, tabs, gen, K, V, used, cnt, KR, VR, usedR, cntR, out, i0, i1, extra, KS, VS, usedS, cntS, WS, c0, mode):
    """Process events i0..i1. out: dict-like tuple of counter arrays (see processor.new_counters).
    extra: further bits of the small key per event (bit 17: an isolated lepton or tau of a simulated event is not real, bit 18: prediction from the
    sideband of the lepton identification). WS[event, :]: values for the systematics table, written from column c0 on (triggered events only).
    mode 0: everything. mode 1: the systematics table only (energy variations). mode 2: the histograms only. mode 3: both for the sideband prediction; the table is then the
    one of the factor uncertainties, whose key has the number of the factor in the bits from 19 on (mis/fakes.py); the histograms never carry these bits."""
    F, cdf, T, ks, ds, PD, smin = tabs; metmin, mcut = consts
    goff, pdg, mom, flags, gpt, geta, gphi, voff, vmom, vX = gen
    drop, stat, TR, TRn, LA, LAn, CONF, DS, TAU, SCO, BSC = out
    ohyp = np.empty(MAXC, np.int64); osc = np.empty(MAXC); omk = np.empty(MAXC, np.uint64); oma = np.empty(MAXC); best = np.empty((2, MAXPACK + 1), np.int64)
    oX = np.empty((128, 7)); oN = np.zeros(NB + NC + 1, np.int64); tmp = np.empty(7)
    top = np.empty(NK); topm = np.zeros(NK, np.uint64); H = np.empty(40, np.int64); NL = np.empty(40, np.int64); LV = np.empty((40, ML, 5)); METBIT = U(1) << U(63); one = U(1)
    for i in range(i0, i1):
        a, b = off[i], off[i + 1]; wi = w[i]
        s0 = (U(half[i]) << U(13)) | (U(trig[i]) << U(14)) | (U(extra[i]) & U(0x7FFFF)); ssys = (U(trig[i]) << U(14)) | U(extra[i]); dosys = mode != 2 and trig[i] > 0
        if mode == 1 and not dosys: continue
        E = base_mask(typ, iso, a, b, drop)
        # ungrouped layer
        for f in range(NB + NC + 1): oN[f] = 0
        for r in range(a, b): oN[field(typ[r], iso[r]) + 1] += 1
        for f in range(NB + NC): oN[f + 1] += oN[f]
        for r in range(a, min(b, a + 128)): _p4(X, r, oX[r - a])
        for r in range(a, min(b, a + 128)):
            if typ[r] == ME: oX[r - a, 6] = 1.0
        if mode != 1: fill_objects(oX, oN, E, U(0), wi, s0, COARSE, K, V, used, cnt, False)
        if dosys: _sysfill(oX, oN, E, U(0), ssys, WS[i], c0, KS, VS, usedS, cntS)
        # grouping
        n = candidates(typ, X, iso, a, b, met[i, 0], met[i, 1], metmin, mcut, PD, F, cdf, T, ks, ds, smin, top, topm, ohyp, osc, omk, oma, stat) if b - a > 1 or (b - a == 1 and typ[a] <= FT) else 0
        s1, s2, n1, n2 = solve(n, osc, omk, best, stat) if n else (0.0, -1.0, 0, 0)
        c1 = U(0); c2 = U(0)
        for q in range(n1):
            sh = U(CB * ohyp[best[0, q]])
            if (c1 >> sh) & U(3) < U(3): c1 += one << sh
        for q in range(n2):
            sh = U(CB * ohyp[best[1, q]])
            if (c2 >> sh) & U(3) < U(3): c2 += one << sh
        # grouped layer: leftover objects + compounds
        umask = U(0); nuused = False
        for q in range(n1): umask |= omk[best[0, q]]; nuused |= NUH[ohyp[best[0, q]]]
        m = 0; cn = np.zeros(NB + NC + 1, np.int64)
        for r in range(a, min(b, a + 100)):
            if (r - a < 62 and (umask >> U(r - a)) & one) or (typ[r] == ME and nuused): continue
            _p4(X, r, oX[m]); 
            if typ[r] == ME: oX[m, 6] = 1.0
            m += 1; cn[field(typ[r], iso[r]) + 1] += 1
        for h in range(NC):
            st = m
            for q in range(n1):
                c = best[0, q]
                if ohyp[c] != h: continue
                for z in range(7): oX[m, z] = 0.0
                for r in range(a, min(b, a + 62)):
                    if (omk[c] >> U(r - a)) & one:
                        _p4(X, r, tmp)
                        for z in range(5): oX[m, z] += tmp[z]
                if omk[c] & METBIT and NUH[h] and h not in (H_ZTT, H_HTT):
                    oX[m, 0] += met[i, 0] * np.cos(met[i, 1]); oX[m, 1] += met[i, 0] * np.sin(met[i, 1]); oX[m, 3] += met[i, 0]; oX[m, 4] += met[i, 0]; oX[m, 6] = 1.0
                oX[m, 5] = np.hypot(oX[m, 0], oX[m, 1])
                if oX[m, 6] == 0: oX[m, 4] = np.sqrt(max(0.0, oX[m, 3] ** 2 - oX[m, 2] ** 2))
                p = m
                while p > st and oX[p - 1, 5] < oX[p, 5]:
                    for z in range(7): tt = oX[p, z]; oX[p, z] = oX[p - 1, z]; oX[p - 1, z] = tt
                    p -= 1
                m += 1; cn[NB + h + 1] += 1
        for f in range(NB + NC): cn[f + 1] += cn[f]
        Eb = U(0)
        for f in range(NB): Eb |= U(min(cn[f + 1] - cn[f], MX[f])) << SH[f]
        if mode != 1: fill_objects(oX, cn, Eb, c1, wi, s0 | (one << U(15)), COARSE, K, V, used, cnt, True)
        if dosys: _sysfill(oX, cn, Eb, c1, ssys | (one << U(15)), WS[i], c0, KS, VS, usedS, cntS)
        if mode > 0: continue
        if n1: 
            DS[min(int((s1 - max(s2, 0.0)) * 10), 199)] += wi
            add(KR, VR, usedR, cntR, c1, c2, U(0), wi)
        nt = find(i, goff[i], goff[i + 1], pdg, mom, flags, gpt, geta, gphi, voff, vmom, vX, H, NL, LV) if goff[i + 1] > goff[i] else 0
        # truth
        if goff[i + 1] > goff[i]:
            tmask = np.zeros(40, np.uint64)
            for t in range(nt):
                h = H[t]; mk, acc, _ = match(LV[t], NL[t], typ, X, a, b)
                if mk == U(0):
                    mj = merged(LV[t], NL[t], typ, X, a, b)
                    if mj >= 0: mk = one << U(mj); acc = True
                tmask[t] = mk; st = 0
                TR[h, 0] += wi; TRn[h, 0] += 1
                if acc: TR[h, 1] += wi; TRn[h, 1] += 1
                if mk != U(0) and acc:
                    TR[h, 2] += wi; TRn[h, 2] += 1; got = False
                    for q in range(n1):
                        c = best[0, q]
                        if (omk[c] & ~METBIT) == mk: CONF[h, ohyp[c]] += wi; got = got or ohyp[c] == h
                    if not got and H_WEM <= h <= H_WQQ:      # a W found as part of a correctly labelled top
                        for t2 in range(nt):
                            if HYP_PDG[H[t2]] != 6: continue
                            m2, _, _ = match(LV[t2], NL[t2], typ, X, a, b)
                            if m2 == U(0) or (m2 & mk) != mk: continue
                            for q in range(n1):
                                c = best[0, q]
                                if (omk[c] & ~METBIT) == m2 and ohyp[c] == H[t2]: got = True
                        if got: TR[h, 5] += wi; TRn[h, 5] += 1
                    if got: TR[h, 3] += wi; TRn[h, 3] += 1
                    else:
                        for q in range(n2):
                            c = best[1, q]
                            if (omk[c] & ~METBIT) == mk and ohyp[c] == h: TR[h, 4] += wi; TRn[h, 4] += 1; break
            # working points: best score per slot before any minimum (bin 0: tried, not above 0), split into
            # 0 no real particle of this kind in the event, 1 the best candidate IS a real one, 2 a real one exists but the best candidate is not it
            if b - a > 1 and n >= 0:
                for hk in WPSLOT:
                    if top[hk] < -1e8: continue
                    h = SLOT_HYP[hk]; cl = 0
                    for t in range(nt):
                        if HYP_PDG[H[t]] != HYP_PDG[h]: continue
                        cl = max(cl, 2)
                        if tmask[t] != U(0) and (topm[hk] & ~METBIT) == tmask[t]: cl = 1; break
                    BSC[hk, cl, 0 if top[hk] <= 0 else min(int(top[hk] * 10) + 1, 100)] += wi
            for q in range(n1):
                c = best[0, q]; h = ohyp[c]; LA[h, 0] += wi; LAn[h, 0] += 1; good = 0
                for t in range(nt):
                    if tmask[t] != U(0) and (omk[c] & ~METBIT) == tmask[t]:
                        if H[t] == h: good = 2; break
                        if HYP_PDG[H[t]] == HYP_PDG[h]: good = max(good, 1)
                SCO[h, 1 if good == 2 else 0, min(int(osc[c] * 10), 99)] += wi
                if good == 2: LA[h, 1] += wi; LAn[h, 1] += 1
                elif good == 1: LA[h, 2] += wi; LAn[h, 2] += 1
            # hadronic taus against GenVisTau (0: gen in acceptance, 1: found, 2: selected, 3: selected and real; +4 for boosted-tau objects)
            for v in range(voff[i], voff[i + 1]):
                if vX[v, 0] > 20 and abs(vX[v, 1]) < 2.3:
                    TAU[0] += 1
                    for r in range(a, b):
                        if (typ[r] == TM or typ[r] == TP) and dr2(vX[v, 1], vX[v, 2], X[r, 1], X[r, 2]) < 0.09: TAU[1 if iso[r] < 2 else 5] += 1; break
            for r in range(a, b):
                if typ[r] == TM or typ[r] == TP:
                    o = 0 if iso[r] < 2 else 4; TAU[2 + o] += 1
                    for v in range(voff[i], voff[i + 1]):
                        if dr2(vX[v, 1], vX[v, 2], X[r, 1], X[r, 2]) < 0.09: TAU[3 + o] += 1; break
