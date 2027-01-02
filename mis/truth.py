"""Generator truth: find every real J/psi, psi2S, Upsilon, Z, W, top and Higgs decay, match its visible decay products to
the selected objects, and compare with what the grouping labelled."""
import numpy as np, numba as nb
from .defs import *
from .objects import dr2
U = np.uint64
K_E, K_M, K_T, K_G, K_Q, K_B = range(6)      # leaf kinds
ML = 4                                        # max visible decay products

@nb.njit(cache=True)
def _last(pdg, mom, i, b):
    """Follow copies of the same particle to the last one."""
    while True:
        nxt = -1
        for j in range(i + 1, b):
            if mom[j] == i and pdg[j] == pdg[i]: nxt = j; break
        if nxt < 0: return i
        i = nxt

@nb.njit(cache=True)
def _lep(pdg, mom, eta, phi, pt, i, a, b, voff, vmom, vX, ev, L, n):
    """Append the visible decay product of lepton i. Returns new n, or -1 if not representable."""
    ap = abs(pdg[i])
    if ap in (11, 13): L[n, 0] = K_E if ap == 11 else K_M; L[n, 1] = pt[i]; L[n, 2] = eta[i]; L[n, 3] = phi[i]; L[n, 4] = -np.sign(pdg[i]); return n + 1
    if ap != 15: return -1
    i = _last(pdg, mom, i, b)
    for j in range(i + 1, b):
        if mom[j] == i and abs(pdg[j]) in (11, 13):
            L[n, 0] = K_E if abs(pdg[j]) == 11 else K_M; L[n, 1] = pt[j]; L[n, 2] = eta[j]; L[n, 3] = phi[j]; L[n, 4] = -np.sign(pdg[j]); return n + 1
    for v in range(voff[ev], voff[ev + 1]):
        if vmom[v] == i - a: L[n, 0] = K_T; L[n, 1] = vX[v, 0]; L[n, 2] = vX[v, 1]; L[n, 3] = vX[v, 2]; L[n, 4] = -np.sign(pdg[i]); return n + 1
    return -1

@nb.njit(cache=True)
def _wleaves(pdg, mom, eta, phi, pt, w, a, b, voff, vmom, vX, ev, L, n):
    """Visible products of W boson w. Returns (n, leptonic?)."""
    w = _last(pdg, mom, w, b); q = 0
    for j in range(w + 1, b):
        if mom[j] != w: continue
        ap = abs(pdg[j])
        if ap in (11, 13, 15): return _lep(pdg, mom, eta, phi, pt, j, a, b, voff, vmom, vX, ev, L, n), True
        if ap <= 5 and n + q < ML: L[n + q, 0] = K_B if ap == 5 else K_Q; L[n + q, 1] = pt[j]; L[n + q, 2] = eta[j]; L[n + q, 3] = phi[j]; L[n + q, 4] = 0; q += 1
    return (n + q if q == 2 else -1), False

@nb.njit(cache=True)
def find(ev, a, b, pdg, mom0, flags, pt, eta, phi, voff, vmom, vX, H, NL, LV):
    """Real compound decays in event ev. Fills H (hypothesis), NL (number of leaves), LV (leaves). Returns count."""
    n = 0; mom = mom0
    for i in range(a, b):
        ap = abs(pdg[i])
        if not ((flags[i] >> 13) & 1) or n >= 40: continue
        h = -1; k = 0; L = LV[n]
        if ap in (443, 100443, 553, 100553, 200553):
            f = 0
            for j in range(i + 1, b):
                if mom[j] == i and abs(pdg[j]) in (11, 13) and k < 2: k = _lep(pdg, mom, eta, phi, pt, j, a, b, voff, vmom, vX, ev, L, k); f = abs(pdg[j])
            if k == 2: h = (H_JEE if ap == 443 else H_PEE if ap == 100443 else H_UEE) + (1 if f == 13 else 0)
        elif ap == 23 or ap == 25 or ap == 22 and False:
            nd = 0; d = np.zeros(2, np.int64)
            for j in range(i + 1, b):
                if mom[j] == i and abs(pdg[j]) in (1, 2, 3, 4, 5, 11, 13, 15, 22, 23, 24) and not (abs(pdg[j]) == 22 and ap == 23):
                    if nd < 2: d[nd] = j
                    nd += 1
            if nd < 2: continue
            f0, f1 = abs(pdg[d[0]]), abs(pdg[d[1]])
            if f0 != f1: continue
            if f0 in (11, 13):
                k = _lep(pdg, mom, eta, phi, pt, d[0], a, b, voff, vmom, vX, ev, L, 0); k = _lep(pdg, mom, eta, phi, pt, d[1], a, b, voff, vmom, vX, ev, L, 1)
                if ap == 23: h = H_ZEE if f0 == 11 else H_ZMM
                elif f0 == 13: h = H_HMM
            elif f0 == 15:
                k = _lep(pdg, mom, eta, phi, pt, d[0], a, b, voff, vmom, vX, ev, L, 0)
                if k == 1: k = _lep(pdg, mom, eta, phi, pt, d[1], a, b, voff, vmom, vX, ev, L, 1)
                if k == 2: h = H_ZTT if ap == 23 else H_HTT
            elif f0 <= 5:
                for z in range(2): L[z, 0] = K_B if f0 == 5 else K_Q; L[z, 1] = pt[d[z]]; L[z, 2] = eta[d[z]]; L[z, 3] = phi[d[z]]; L[z, 4] = 0
                k = 2; h = (H_ZBB if f0 == 5 else H_ZQQ) if ap == 23 else (H_HBB if f0 == 5 else -1)
            elif f0 == 22 and ap == 25:
                for z in range(2): L[z, 0] = K_G; L[z, 1] = pt[d[z]]; L[z, 2] = eta[d[z]]; L[z, 3] = phi[d[z]]; L[z, 4] = 0
                k = 2; h = H_HGG
            elif f0 == 23:
                for z in range(2):
                    zz = _last(pdg, mom, d[z], b)
                    for j in range(zz + 1, b):
                        if mom[j] == zz and abs(pdg[j]) in (11, 13) and k < ML and k >= 0: k = _lep(pdg, mom, eta, phi, pt, j, a, b, voff, vmom, vX, ev, L, k)
                if k == 4: h = H_HZZ
            elif f0 == 24:
                k, l0 = _wleaves(pdg, mom, eta, phi, pt, d[0], a, b, voff, vmom, vX, ev, L, 0)
                if k == 1 and l0:
                    k, l1 = _wleaves(pdg, mom, eta, phi, pt, d[1], a, b, voff, vmom, vX, ev, L, 1)
                    if k == 2 and l1 and L[0, 0] <= K_M and L[1, 0] <= K_M: h = H_HWW
        elif ap == 24:
            k, lep = _wleaves(pdg, mom, eta, phi, pt, i, a, b, voff, vmom, vX, ev, L, 0)
            if k == 1 and lep: h = H_WEM + 2 * (0 if L[0, 0] == K_E else 1 if L[0, 0] == K_M else 2) + (1 if L[0, 4] > 0 else 0)
            elif k == 2 and not lep: h = H_WQQ
        elif ap == 6:
            w = q = -1
            for j in range(i + 1, b):
                if mom[j] == i:
                    if abs(pdg[j]) == 24: w = j
                    elif abs(pdg[j]) == 5: q = j
            if w < 0 or q < 0: continue
            L[0, 0] = K_B; L[0, 1] = pt[q]; L[0, 2] = eta[q]; L[0, 3] = phi[q]; L[0, 4] = 0
            k, lep = _wleaves(pdg, mom, eta, phi, pt, w, a, b, voff, vmom, vX, ev, L, 1)
            if k > 0: h = (H_TLP if pdg[i] > 0 else H_TLM) if lep else H_THAD
        if h >= 0 and k > 0: H[n] = h; NL[n] = k; n += 1
    return n

@nb.njit(cache=True)
def match(L, nl, typ, X, a, b):
    """Bitmask of selected objects matched to the leaves (0 if any leaf has no match), and whether all leaves are in acceptance."""
    m = U(0); acc = True
    for z in range(nl):           # all leaves, also those after the first one without a match (docs/audit2.md, finding 4; tests/test_acceptance.py)
        k = int(L[z, 0]); e = abs(L[z, 2]); p = L[z, 1]
        if k == K_E: acc &= p > 5 and e < 2.5
        elif k == K_M: acc &= p > 3 and e < 2.4
        elif k == K_T: acc &= p > 20 and e < 2.3
        elif k == K_G: acc &= p > 20 and e < 2.5
        else: acc &= p > 30 and e < 2.5
    for z in range(nl):
        k = int(L[z, 0]); best = 0.01 if k in (K_E, K_M, K_G) else (0.09 if k == K_T else 0.16); bi = -1
        for i in range(a, min(b, a + 62)):
            t = typ[i]
            ok = (k == K_E and t <= EP) or (k == K_M and (t == MM or t == MP)) or (k == K_T and (t == TM or t == TP)) or (k == K_G and t == GA) or (k == K_Q and (t == JL or t == JC)) or (k == K_B and t == JB)
            if not ok or (m >> U(i - a)) & U(1): continue
            if k <= K_T and X[i, 4] * L[z, 4] < 0: continue
            d = dr2(L[z, 2], L[z, 3], X[i, 1], X[i, 2])
            if d < best: best = d; bi = i
        if bi < 0: return U(0), acc, z
        m |= U(1) << U(bi - a)
    return m, acc, nl

@nb.njit(cache=True)
def merged(L, nl, typ, X, a, b):
    """Index of a tagged large-radius jet containing all leaves, or -1."""
    for i in range(a, min(b, a + 62)):
        if typ[i] < FV or typ[i] > FT: continue
        ok = True
        for z in range(nl):
            if L[z, 0] < K_Q or dr2(L[z, 2], L[z, 3], X[i, 1], X[i, 2]) > 0.64: ok = False; break
        if ok: return i - a
    return -1
