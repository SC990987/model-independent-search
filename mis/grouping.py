"""Score every possible compound (J/psi, psi2S, Upsilon, Z, W, top, H) and find the best set of non-overlapping ones.

Score of one compound = ln S(m) - ln B(m) - ln N
  S(m): mass shape of the real particle, given the resolution of these objects (Voigt), or a truth-matched template with neutrinos
  B(m): mass shape of unrelated objects with these pT values, from mixing objects of different events
  N   : number of object pairs in the event that could have been tried for the same compound
Soft leptons (not isolated, kept only because of a low-mass partner) can form J/psi, psi2S and Upsilon, nothing else.
Labels with a broad mass shape (those with jets or neutrinos) need a minimum score, chosen per label to maximise efficiency^2 / chance rate
(scripts/min_score.py; the same criterion as for the low-pT electron ID). Tagged large-radius jets are exempt: their taggers have working points.
Leaving objects separate scores 0. The best grouping maximises the summed score; the runner-up is the next best set.
"""
import numpy as np, numba as nb
from .defs import *
from .objects import dphi, mass2
U = np.uint64
# chance-mass classes
CL = ["mumu", "ee", "gamgam", "jj", "bb", "bW", "ZZ", "tautau", "b-lep"]
Q_MM, Q_EE, Q_GG, Q_JJ, Q_BB, Q_BW, Q_ZZ, Q_TT, Q_BL = range(9)
XLO, XHI, NX = -14.0, 8.0, 220             # ln x, x = (m^2-m1^2-m2^2)/(pT1 pT2)
MLO, MHI, NM = 0.0, 7.0, 140               # ln(m/GeV) templates
TPL = ["Z_tt(hh)", "Z_tt(lh)", "Z_tt(em)", "H_tt(hh)", "H_tt(lh)", "H_tt(em)", "W_lnu mT", "t m(bl)", "H_WW mT",
       "W msd", "Zqq msd", "Zbb msd", "Hbb msd", "t msd", "bkg msd V", "bkg msd bb", "bkg msd t",
       "tt chance(hh)", "tt chance(lh)", "tt chance(em)"]
T_TTCH = len(TPL) - 3     # visible mass of opposite-charge pairs that are no tau pair, per channel, at real rates (scripts/tt_chance.py)
NT = len(TPL)
# Mass shape of real tau pairs given pT1 x pT2 (scripts/tt_cond.py): NPP bins in ln sqrt(pT1 pT2) from 5 to 160 GeV. In the compiled code
# these are rows NT + ((0 for Z, 3 for H) + channel) * NPP + bin of the template table.
PPLO, PPHI, NPP = 1.6094379124341003, 5.075173815233827, 10
MAXC, MAXPACK, MAXNODE = 400, 40, 20000

def tables(shapes):
    """Arrays for the compiled code from config/shapes_<year>.json."""
    F = np.array(shapes["chance_lnx_density"]); T = np.array(shapes["lnm_templates"])
    c = shapes.get("tt_cond")                 # without it (older shape files): the shape that ignores pT, in every pT bin
    C = np.array(c["density"]).reshape(6 * NPP, NM) if c else np.repeat(T[:6], NPP, axis=0)
    assert c is None or (c["bins"] == NPP and abs(c["ln_sqrt_pt1pt2_lo"] - PPLO) < 1e-9 and abs(c["ln_sqrt_pt1pt2_hi"] - PPHI) < 1e-9)
    T = np.concatenate([T[:NT], C])
    cdf = np.cumsum(F, 1) * (XHI - XLO) / NX
    k = np.array(shapes["res_scale"]); d = np.array(shapes["mass_shift"])
    return F, cdf, T, k, d

@nb.njit(cache=True, inline="always")
def lnvoigt(m, m0, g, s):
    """ln of the pseudo-Voigt density (Thompson, Cox, Hastings, J. Appl. Cryst. 20 (1987) 79). g: natural width, s: resolution."""
    fg = 2.3548200450309493 * s
    f = (fg**5 + 2.69269 * fg**4 * g + 2.42843 * fg**3 * g**2 + 4.47163 * fg**2 * g**3 + 0.07842 * fg * g**4 + g**5) ** 0.2
    r = g / f; eta = 1.36603 * r - 0.47719 * r * r + 0.11116 * r**3
    d = m - m0; sg = f / 2.3548200450309493
    return np.log(eta * f / (2 * np.pi) / (d * d + f * f / 4) + (1 - eta) * np.exp(-0.5 * (d / sg) ** 2) / (sg * 2.5066282746310002) + 1e-300)

@nb.njit(cache=True, inline="always")
def lnchance(F, cdf, q, m, m1, m2, p1, p2, mcut):
    """ln dP/dm for unrelated objects with transverse momenta p1, p2; renormalised below mcut if the selection required m<mcut."""
    d = m * m - m1 * m1 - m2 * m2
    if d <= 0: d = 1e-6 * p1 * p2
    u = (np.log(d / (p1 * p2)) - XLO) / (XHI - XLO) * NX; i = min(max(int(u), 0), NX - 1)
    v = np.log(max(F[q, i], 1e-6)) + np.log(2 * m / d)
    if mcut > 0:
        u = (np.log(max(mcut * mcut - m1 * m1 - m2 * m2, 1e-6) / (p1 * p2)) - XLO) / (XHI - XLO) * NX; i = min(max(int(u), 0), NX - 1)
        v -= np.log(max(cdf[q, i], 1e-6))
    return v

@nb.njit(cache=True, inline="always")
def lntpl(T, t, m):
    """ln dP/dm from a template stored as a density in ln m."""
    if m <= 1.0: return -30.0
    i = int((np.log(m) - MLO) / (MHI - MLO) * NM)
    if i >= NM: return -30.0
    return np.log(max(T[t, i], 1e-6)) - np.log(m)

@nb.njit(cache=True, inline="always")
def lnmtchance(mt, pl, met):
    """Unrelated lepton and MET: uniform azimuth, so mT^2 = 2 pl met (1-cos phi) has density dP/dmT = 2/(pi sqrt(mmax^2-mT^2))."""
    mm2 = 4 * pl * met; return np.log(2 / np.pi) - 0.5 * np.log(max(mm2 - mt * mt, 1e-3 * mm2))

@nb.njit(cache=True)
def candidates(typ, X, iso, a, b, met, metphi, metmin, mcutsoft, PD, F, cdf, T, ks, ds, smin, top, topm, ohyp, oscore, omask, omass, stat):
    """List all compounds with a score above the minimum for objects a..b. Returns the number found.
    top, topm: best score and its objects per working-point slot, before the minimum is applied (-1e9: none tried)."""
    top[:] = -1e9; n = 0; one = U(1); no = min(b - a, 62); METBIT = one << U(63)
    nj = nbj = nlep = 0; jidx = np.empty(8, np.int64); bidx = np.empty(4, np.int64); lidx = np.empty(8, np.int64)
    niso = ng = 0; ntrunc = 0
    for r in range(no):
        t = typ[a + r]
        if t == JL or t == JC:
            if nj < 8: jidx[nj] = r; nj += 1
            else: ntrunc = 1
        elif t == JB:
            if nbj < 4: bidx[nbj] = r; nbj += 1
            else: ntrunc = 1
        elif t <= TP:
            if nlep < 8:
                lidx[nlep] = r; nlep += 1               # isolated leptons and taus come first in the list, soft ones last
                if iso[a + r] != 0: niso += 1
            else: ntrunc = 1
        elif t == GA: ng += 1
    if ntrunc: stat[0] += 1
    # ---- opposite-sign lepton pairs
    npairs = np.zeros(5, np.int64)          # mumu, ee, tau-like; mumu, ee with both isolated
    for u in range(nlep):
        for v in range(u + 1, nlep):
            i, j = a + lidx[u], a + lidx[v]
            if X[i, 4] * X[j, 4] >= 0: continue
            fi, fj = typ[i] // 2, typ[j] // 2
            both = u < niso and v < niso
            if fi == fj and fi < 2:
                npairs[1 - fi] += 1
                if both: npairs[4 - fi] += 1
            elif both: npairs[2] += 1
    zp = np.empty((16, 7)); nz = 0           # OSSF pairs for H->ZZ: i, j, m, lnZ, pt, eta, phi
    for u in range(nlep):
        for v in range(u + 1, nlep):
            ri, rj = lidx[u], lidx[v]; i, j = a + ri, a + rj
            if X[i, 4] * X[j, 4] >= 0: continue
            fi, fj = typ[i] // 2, typ[j] // 2; msk = (one << U(ri)) | (one << U(rj))
            m = np.sqrt(mass2(X[i, 0], X[i, 1], X[i, 2], X[i, 3], X[j, 0], X[j, 1], X[j, 2], X[j, 3]))
            if fi == fj and fi < 2:
                q = Q_MM if fi == 1 else Q_EE; o = 1 if fi == 1 else 0
                soft = u >= niso or v >= niso
                lb = lnchance(F, cdf, q, m, X[i, 3], X[j, 3], X[i, 0], X[j, 0], mcutsoft if soft else -1.0)
                s0 = 0.5 * m * np.sqrt(X[i, 5] ** 2 + X[j, 5] ** 2)
                for h, r0, r1 in ((H_JEE + o, 0, 1), (H_PEE + o, 1, 2), (H_UEE + o, 2, 5), (H_ZEE + o, 5, 6), (H_HMM if o else -1, 7, 8)):
                    if h < 0 or (soft and r0 >= 5): continue
                    ln = 0.0
                    for r in range(r0, r1): ln += np.exp(lnvoigt(m, PD[r, 0] * (1 + ds[h]), PD[r, 1], max(s0 * ks[h], 1e-3 * m)))
                    sc = np.log(ln / (r1 - r0) + 1e-300) - lb - np.log(npairs[1 - fi] if r0 < 5 else npairs[4 - fi])
                    if sc > 0 and n < MAXC: ohyp[n] = h; oscore[n] = sc; omask[n] = msk; omass[n] = m; n += 1
                if nz < 16 and m > 4 and not soft:
                    zp[nz, 0] = ri; zp[nz, 1] = rj; zp[nz, 2] = m; zp[nz, 3] = lnvoigt(m, PD[5, 0], PD[5, 1], s0 * ks[H_ZEE + o] + 1e-3) - lb - np.log(npairs[4 - fi])
                    px = X[i, 0] * np.cos(X[i, 2]) + X[j, 0] * np.cos(X[j, 2]); py = X[i, 0] * np.sin(X[i, 2]) + X[j, 0] * np.sin(X[j, 2])
                    zp[nz, 4] = np.sqrt(px * px + py * py); zp[nz, 5] = np.arcsinh((X[i, 0] * np.sinh(X[i, 1]) + X[j, 0] * np.sinh(X[j, 1])) / max(zp[nz, 4], 1e-6)); zp[nz, 6] = np.arctan2(py, px); nz += 1
            elif u < niso and v < niso:       # e mu, l tau, tau tau: visible mass of a tau pair
                ch = 0 if (fi == 2 and fj == 2) else (1 if (fi == 2 or fj == 2) else 2)
                # Signal: mass shape of real tau pairs GIVEN pT1 x pT2 (scripts/tt_cond.py). The chance model below is also given the pT.
                # With a signal shape that ignores pT, pairs with a rare combination of mass and pT got the highest scores and the
                # purity fell with the score (docs/audit.md, finding 5).
                # Chance: the larger of two densities, so that a tau pair has to beat both kinds of coincidence:
                # (1) unrelated objects with these pT values (event mixing), the model of every other label;
                # (2) the mass shape of pairs of this channel that are no tau pair, all processes at their real rates (mostly low-mass
                #     pairs from jets, which event mixing does not describe).
                ipp = min(max(int((0.5 * np.log(X[i, 0] * X[j, 0]) - PPLO) / (PPHI - PPLO) * NPP), 0), NPP - 1)
                lb = max(lntpl(T, T_TTCH + ch, m), lnchance(F, cdf, Q_TT, m, X[i, 3], X[j, 3], X[i, 0], X[j, 0], -1.0)) + np.log(npairs[2])
                for h, t0 in ((H_ZTT, 0), (H_HTT, 3)):
                    sc = lntpl(T, NT + (t0 + ch) * NPP + ipp, m) - lb; hk = h if ch == 0 else NC + (0 if h == H_ZTT else 2) + ch - 1
                    if sc > top[hk]: top[hk] = sc; topm[hk] = msk
                    if sc > smin[hk] and sc > 0 and n < MAXC: ohyp[n] = h; oscore[n] = sc; omask[n] = msk | METBIT; omass[n] = m; n += 1
            if met > metmin and fi < 2 and fj < 2 and u < niso and v < niso:     # H->WW->2l2nu
                px = X[i, 0] * np.cos(X[i, 2]) + X[j, 0] * np.cos(X[j, 2]); py = X[i, 0] * np.sin(X[i, 2]) + X[j, 0] * np.sin(X[j, 2]); ptll = np.sqrt(px * px + py * py)
                mt = np.sqrt(max(0.0, 2 * ptll * met * (1 - np.cos(np.arctan2(py, px) - metphi))))
                sc = lntpl(T, 8, mt) - lnmtchance(mt, ptll, met) - np.log(npairs[3] + npairs[4] + npairs[2])
                if sc > top[H_HWW]: top[H_HWW] = sc; topm[H_HWW] = msk
                if sc > smin[H_HWW] and sc > 0 and n < MAXC: ohyp[n] = H_HWW; oscore[n] = sc; omask[n] = msk | METBIT; omass[n] = mt; n += 1
    # ---- H->ZZ->4l: one on-shell Z, any second same-flavour pair, four-lepton mass at 125 GeV
    nq = 0
    for u in range(nz):
        for v in range(u + 1, nz):
            if zp[u, 0] != zp[v, 0] and zp[u, 0] != zp[v, 1] and zp[u, 1] != zp[v, 0] and zp[u, 1] != zp[v, 1]: nq += 1
    for u in range(nz):
        for v in range(u + 1, nz):
            if zp[u, 0] == zp[v, 0] or zp[u, 0] == zp[v, 1] or zp[u, 1] == zp[v, 0] or zp[u, 1] == zp[v, 1]: continue
            m = np.sqrt(mass2(zp[u, 4], zp[u, 5], zp[u, 6], zp[u, 2], zp[v, 4], zp[v, 5], zp[v, 6], zp[v, 2])); s2 = 0.0; msk = U(0)
            for w in (zp[u, 0], zp[u, 1], zp[v, 0], zp[v, 1]):
                i = a + int(w); s2 += (X[i, 5] * X[i, 0]) ** 2; msk |= one << U(int(w))
            pts = zp[u, 4] + zp[v, 4]; s0 = 0.5 * m * np.sqrt(X[a + int(zp[u, 0]), 5] ** 2 + X[a + int(zp[u, 1]), 5] ** 2 + X[a + int(zp[v, 0]), 5] ** 2 + X[a + int(zp[v, 1]), 5] ** 2) / np.sqrt(2.0)
            sc = lnvoigt(m, PD[7, 0] * (1 + ds[H_HZZ]), PD[7, 1], max(s0 * ks[H_HZZ], 1e-3 * m)) - lnchance(F, cdf, Q_ZZ, m, zp[u, 2], zp[v, 2], zp[u, 4], zp[v, 4], -1.0) - np.log(max(nq, 1)) + max(zp[u, 3], zp[v, 3])
            if sc > 0 and n < MAXC: ohyp[n] = H_HZZ; oscore[n] = sc; omask[n] = msk; omass[n] = m; n += 1
    # ---- photon pairs
    if ng > 1:
        for ri in range(no):
            if typ[a + ri] != GA: continue
            for rj in range(ri + 1, no):
                if typ[a + rj] != GA: continue
                i, j = a + ri, a + rj; m = np.sqrt(mass2(X[i, 0], X[i, 1], X[i, 2], 0.0, X[j, 0], X[j, 1], X[j, 2], 0.0))
                sc = lnvoigt(m, PD[7, 0] * (1 + ds[H_HGG]), PD[7, 1], max(0.5 * m * np.sqrt(X[i, 5] ** 2 + X[j, 5] ** 2) * ks[H_HGG], 1e-3 * m)) \
                     - lnchance(F, cdf, Q_GG, m, 0.0, 0.0, X[i, 0], X[j, 0], -1.0) - np.log(ng * (ng - 1) / 2)
                if sc > 0 and n < MAXC: ohyp[n] = H_HGG; oscore[n] = sc; omask[n] = (one << U(ri)) | (one << U(rj)); omass[n] = m; n += 1
    # ---- lepton + MET -> W
    if met > metmin:
        for u in range(niso):
            i = a + lidx[u]; f = typ[i]; mt = np.sqrt(2 * X[i, 0] * met * (1 - np.cos(X[i, 2] - metphi)))
            sw = lntpl(T, 6, mt) - lnmtchance(mt, X[i, 0], met)
            if sw - np.log(niso) > top[H_WEM + f]: top[H_WEM + f] = sw - np.log(niso); topm[H_WEM + f] = one << U(lidx[u])
            if sw - np.log(niso) > smin[H_WEM + f] and sw - np.log(niso) > 0 and n < MAXC:
                ohyp[n] = H_WEM + f; oscore[n] = sw - np.log(niso); omask[n] = (one << U(lidx[u])) | METBIT; omass[n] = mt; n += 1
            for v in range(nbj):              # leptonic top: visible mass of b + lepton, plus the W score if there is only one lepton
                j = a + bidx[v]; m = np.sqrt(mass2(X[i, 0], X[i, 1], X[i, 2], X[i, 3], X[j, 0], X[j, 1], X[j, 2], X[j, 3]))
                sc = lntpl(T, 7, m) - lnchance(F, cdf, Q_BL, m, X[i, 3], X[j, 3], X[i, 0], X[j, 0], -1.0) - np.log(niso * nbj); mk = (one << U(lidx[u])) | (one << U(bidx[v]))
                if niso == 1: sc += sw; mk |= METBIT
                h = H_TLP if f % 2 == 1 else H_TLM
                if sc > top[h]: top[h] = sc; topm[h] = mk
                if sc > smin[h] and sc > 0 and n < MAXC: ohyp[n] = h; oscore[n] = sc; omask[n] = mk; omass[n] = m; n += 1
    # ---- jet pairs -> W, Z; with a b jet -> hadronic top
    npj = nj * (nj - 1) / 2
    for u in range(nj):
        for v in range(u + 1, nj):
            i, j = a + jidx[u], a + jidx[v]; mk = (one << U(jidx[u])) | (one << U(jidx[v]))
            m = np.sqrt(mass2(X[i, 0], X[i, 1], X[i, 2], X[i, 3], X[j, 0], X[j, 1], X[j, 2], X[j, 3])); s0 = 0.5 * m * np.sqrt(X[i, 5] ** 2 + X[j, 5] ** 2)
            lb = lnchance(F, cdf, Q_JJ, m, X[i, 3], X[j, 3], X[i, 0], X[j, 0], -1.0)
            lw = lnvoigt(m, PD[6, 0] * (1 + ds[H_WQQ]), PD[6, 1], s0 * ks[H_WQQ]) - lb; lz = lnvoigt(m, PD[5, 0] * (1 + ds[H_ZQQ]), PD[5, 1], s0 * ks[H_ZQQ]) - lb
            if lw - np.log(npj) > top[H_WQQ]: top[H_WQQ] = lw - np.log(npj); topm[H_WQQ] = mk
            if lz - np.log(npj) > top[H_ZQQ]: top[H_ZQQ] = lz - np.log(npj); topm[H_ZQQ] = mk
            if lw - np.log(npj) > smin[H_WQQ] and lw - np.log(npj) > 0 and n < MAXC: ohyp[n] = H_WQQ; oscore[n] = lw - np.log(npj); omask[n] = mk; omass[n] = m; n += 1
            if lz - np.log(npj) > smin[H_ZQQ] and lz - np.log(npj) > 0 and n < MAXC: ohyp[n] = H_ZQQ; oscore[n] = lz - np.log(npj); omask[n] = mk; omass[n] = m; n += 1
            if nbj and lw > -3:
                px = X[i, 0] * np.cos(X[i, 2]) + X[j, 0] * np.cos(X[j, 2]); py = X[i, 0] * np.sin(X[i, 2]) + X[j, 0] * np.sin(X[j, 2]); pw = max(np.sqrt(px * px + py * py), 1e-3)
                ew = np.arcsinh((X[i, 0] * np.sinh(X[i, 1]) + X[j, 0] * np.sinh(X[j, 1])) / pw); fw = np.arctan2(py, px)
                for w in range(nbj):
                    k = a + bidx[w]; mt = np.sqrt(mass2(pw, ew, fw, m, X[k, 0], X[k, 1], X[k, 2], X[k, 3]))
                    sg = 0.5 * mt * np.sqrt(X[k, 5] ** 2 + 0.5 * (X[i, 5] ** 2 + X[j, 5] ** 2))
                    sc = lw + lnvoigt(mt, PD[8, 0] * (1 + ds[H_THAD]), PD[8, 1], sg * ks[H_THAD]) - lnchance(F, cdf, Q_BW, mt, m, X[k, 3], pw, X[k, 0], -1.0) - np.log(npj * nbj)
                    if sc > top[H_THAD]: top[H_THAD] = sc; topm[H_THAD] = mk | (one << U(bidx[w]))
                    if sc > smin[H_THAD] and sc > 0 and n < MAXC: ohyp[n] = H_THAD; oscore[n] = sc; omask[n] = mk | (one << U(bidx[w])); omass[n] = mt; n += 1
    # ---- b-jet pairs -> Z, H
    npb = nbj * (nbj - 1) / 2
    for u in range(nbj):
        for v in range(u + 1, nbj):
            i, j = a + bidx[u], a + bidx[v]; m = np.sqrt(mass2(X[i, 0], X[i, 1], X[i, 2], X[i, 3], X[j, 0], X[j, 1], X[j, 2], X[j, 3])); s0 = 0.5 * m * np.sqrt(X[i, 5] ** 2 + X[j, 5] ** 2)
            lb = lnchance(F, cdf, Q_BB, m, X[i, 3], X[j, 3], X[i, 0], X[j, 0], -1.0) + np.log(npb)
            for h, r in ((H_ZBB, 5), (H_HBB, 7)):
                sc = lnvoigt(m, PD[r, 0] * (1 + ds[h]), PD[r, 1], s0 * ks[h]) - lb
                if sc > top[h]: top[h] = sc; topm[h] = (one << U(bidx[u])) | (one << U(bidx[v]))
                if sc > smin[h] and sc > 0 and n < MAXC: ohyp[n] = h; oscore[n] = sc; omask[n] = (one << U(bidx[u])) | (one << U(bidx[v])); omass[n] = m; n += 1
    # ---- tagged large-radius jets: soft-drop mass against that of ordinary jets with the same tag
    for r in range(no):
        t = typ[a + r]; m = X[a + r, 3]
        if t == FV: hs = ((H_WQQ, 9, 14), (H_ZQQ, 10, 14))
        elif t == FB: hs = ((H_ZBB, 11, 15), (H_HBB, 12, 15))
        elif t == FT: hs = ((H_THAD, 13, 16), (H_THAD, 13, 16))
        else: continue
        for z in range(2 if t != FT else 1):
            sc = lntpl(T, hs[z][1], m) - lntpl(T, hs[z][2], m)
            if sc > 0 and n < MAXC: ohyp[n] = hs[z][0]; oscore[n] = sc; omask[n] = one << U(r); omass[n] = m; n += 1
    if n >= MAXC: stat[1] += 1
    return n

@nb.njit(cache=True)
def solve(n, score, mask, best, stat):
    """Best and second-best set of compounds that share no object (depth-first search with an upper bound).
    best[0], best[1]: chosen indices ended by -1. Returns (score1, score2, n1, n2)."""
    order = np.argsort(-score[:n]); k = min(n, MAXPACK)
    if n > MAXPACK: stat[2] += 1
    sc = np.empty(k); mk = np.empty(k, np.uint64)
    for i in range(k): sc[i] = score[order[i]]; mk[i] = mask[order[i]]
    suf = np.zeros(k + 1)
    for i in range(k - 1, -1, -1): suf[i] = suf[i + 1] + sc[i]
    s1, s2 = 0.0, -1.0; n1 = n2 = 0            # the empty set (everything separate) scores 0
    st_i = np.zeros(k + 2, np.int64); pick = np.empty(k + 1, np.int64); d = 0; used = U(0); cur = 0.0; nodes = 0
    st_i[0] = 0
    while d >= 0:
        i = st_i[d]; nodes += 1
        if nodes > MAXNODE: stat[3] += 1; break
        while i < k and (mk[i] & used) != U(0): i += 1
        if i >= k or cur + suf[i] <= s2:
            d -= 1
            if d >= 0: used ^= mk[pick[d]]; cur -= sc[pick[d]]
            continue
        st_i[d] = i + 1; pick[d] = i; used |= mk[i]; cur += sc[i]; d += 1; st_i[d] = i + 1
        if cur > s1:
            s2 = s1; n2 = n1
            for q in range(n1): best[1, q] = best[0, q]
            s1 = cur; n1 = d
            for q in range(d): best[0, q] = order[pick[q]]
        elif cur > s2:
            s2 = cur; n2 = d
            for q in range(d): best[1, q] = order[pick[q]]
    return s1, s2, n1, n2
