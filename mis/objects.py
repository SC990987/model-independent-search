"""Object selection and cleaning: NanoAOD collections -> one flat list of objects per event, each particle counted once.

Order of priority: muon, electron, photon, tau, tagged large-radius jet, jet (MUSiC order, extended).
Every rejected object is counted with its reason in DROP.
"""
import numpy as np, awkward as ak, numba as nb
from .defs import *
DROP = ["mu:pt/eta", "mu:no ID", "mu:not isolated, no low-mass partner", "el:pt/eta/gap", "el:no ID", "el:not isolated, no low-mass partner",
        "el:overlaps muon", "lowpt-el:no ID", "lowpt-el:same as electron", "lowpt-el:no low-mass partner", "gam:pt/eta/ID", "gam:overlaps lepton",
        "tau:pt/eta/ID", "tau:overlaps lepton/photon", "boosted-tau:pt/eta/ID", "boosted-tau:same as tau", "boosted-tau:overlaps lepton/photon",
        "fatjet:no W/Z/H/top tag (kept as jets)", "fatjet:pt/eta/mass/ID", "fatjet:overlaps lepton/photon/tau", "fatjet:overlaps better fatjet",
        "jet:pt/eta/ID", "jet:overlaps lepton/photon", "jet:is a tau", "jet:inside tagged fatjet", "jet:below pt after removing soft leptons",
        "MET:below object threshold", "count:above the largest count of its type"]
ND = len(DROP)

def _mat(coll, cols):
    """awkward collection -> (offsets, float64 matrix)"""
    n = ak.to_numpy(ak.num(coll.pt if hasattr(coll, "pt") else cols[0])); off = np.concatenate([[0], np.cumsum(n)]).astype(np.int64)
    m = np.empty((off[-1], len(cols)), np.float64)
    for k, c in enumerate(cols): m[:, k] = ak.to_numpy(ak.flatten(c)) if not np.isscalar(c) else c
    return off, m

def prepare(ev, C):
    """Per-object quality flags with vectorised cuts; returns the matrices the compiled builder needs."""
    O = C["objects"]; S = C["shapes"] or {}
    mu, el, le, ta, bt, ph, je, fj = ev.Muon, ev.Electron, ev.LowPtElectron, ev.Tau, ev.boostedTau, ev.Photon, ev.Jet, ev.FatJet
    one = lambda x: ak.values_astype(x, np.float64)
    ip = (abs(mu.dxy) < 0.05) & (abs(mu.dz) < 0.1)
    M = _mat(mu, [mu.pt, mu.eta, mu.phi, mu.mass, one(mu.charge), mu.ptErr / mu.pt, one((mu.pt > O["mu_pt"]) & (abs(mu.eta) < O["mu_eta"])),
                  one(mu.mediumId & ip & (mu.pfRelIso04_all < O["mu_iso"])), one(mu.softId | mu.mediumId)])
    aes = abs(el.eta + el.deltaEtaSC); gap = (aes > 1.4442) & (aes < 1.566)
    eip = ((aes < 1.479) & (abs(el.dxy) < 0.05) & (abs(el.dz) < 0.1)) | ((aes >= 1.479) & (abs(el.dxy) < 0.1) & (abs(el.dz) < 0.2))
    E = _mat(el, [el.pt, el.eta, el.phi, el.mass, one(el.charge), el.energyErr / (el.pt * np.cosh(el.eta)),
                  one((el.pt > O["el_pt"]) & (abs(el.eta) < O["el_eta"]) & ~gap), one(el.mvaFall17V2Iso_WP90 & eip & el.convVeto),
                  one(el.mvaFall17V2noIso_WPL & el.convVeto)])
    cut = S.get("lowptel_id_cut", 1e9)
    L = _mat(le, [le.pt, le.eta, le.phi, le.mass, one(le.charge), le.energyErr / (le.pt * np.cosh(le.eta)),
                  one((le.pt > O["lowptel_pt"]) & (abs(le.eta) < O["el_eta"])), one(le.pt * 0), one((le.ID > cut) & le.convVeto)])
    aps = abs(ph.eta); pgap = (aps > 1.4442) & (aps < 1.566)
    P = _mat(ph, [ph.pt, ph.eta, ph.phi, ph.mass * 0, one(ph.mass * 0), ph.energyErr / (ph.pt * np.cosh(ph.eta)),
                  one((ph.pt > O["pho_pt"]) & (abs(ph.eta) < O["pho_eta"]) & ~pgap & ph.mvaID_WP90 & ph.electronVeto)])
    dm = ta.decayMode; okdm = (dm == O["tau_dms"][0])
    for d in O["tau_dms"][1:]: okdm = okdm | (dm == d)
    T = _mat(ta, [ta.pt, ta.eta, ta.phi, ta.mass, one(ta.charge), one(ta.pt * 0 + 0.1),
                  one((ta.pt > O["tau_pt"]) & (abs(ta.eta) < O["tau_eta"]) & (abs(ta.dz) < 0.2) & okdm & (abs(ta.charge) == 1)
                      & ((ta.idDeepTau2017v2p1VSjet & O["tau_vsjet"]) > 0) & ((ta.idDeepTau2017v2p1VSe & O["tau_vse"]) > 0)
                      & ((ta.idDeepTau2017v2p1VSmu & O["tau_vsmu"]) > 0))])
    B = _mat(bt, [bt.pt, bt.eta, bt.phi, bt.mass, one(bt.charge), one(bt.pt * 0 + 0.1),
                  one((bt.pt > O["btau_pt"]) & (abs(bt.eta) < O["btau_eta"]) & (abs(bt.charge) == 1) & ((bt.idMVAnewDM2017v2 & O["btau_iso_bit"]) > 0)
                      & ((bt.idAntiMu & 1) > 0) & ((bt.idAntiEle2018 & 1) > 0))])
    vq = (fj.particleNetMD_Xqq + fj.particleNetMD_Xcc) / (fj.particleNetMD_Xqq + fj.particleNetMD_Xcc + fj.particleNetMD_QCD)
    xb = fj.particleNetMD_Xbb / (fj.particleNetMD_Xbb + fj.particleNetMD_QCD)
    tag = ak.where(fj.particleNet_TvsQCD > C["cut_top"], FT, ak.where(xb > C["cut_xbb"], FB, ak.where(vq > C["cut_vqq"], FV, 0)))
    F = _mat(fj, [fj.pt, fj.eta, fj.phi, fj.msoftdrop, one(fj.pt * 0), one(fj.pt * 0 + 0.1),
                  one((fj.pt > O["fat_pt"]) & (abs(fj.eta) < O["fat_eta"]) & (fj.msoftdrop > O["fat_msd"]) & ((fj.jetId & 2) > 0)), one(tag)])
    ae = abs(je.eta); isb = je.btagDeepFlavB > C["cut_b"]; isc = (je.btagDeepFlavCvL > C["cut_cvl"]) & (je.btagDeepFlavCvB > C["cut_cvb"])
    typ = ak.where(ae >= O["jet_eta"], JF, ak.where(isb, JB, ak.where(isc, JC, JL)))
    rho = np.repeat(ak.to_numpy(ev.fixedGridRhoFastjetAll), ak.to_numpy(ak.num(je.pt)))
    q = C["cs"]["jer"][C["corrections"]["jer_name"]]
    res = q.evaluate(np.clip(ak.to_numpy(ak.flatten(je.eta)).astype(float), -4.7, 4.7), np.clip(ak.to_numpy(ak.flatten(je.pt)).astype(float), 15, 3000), np.clip(rho.astype(float), 0, 44))
    J = _mat(je, [je.pt, je.eta, je.phi, je.mass, one(je.pt * 0), ak.unflatten(res, ak.num(je.pt)),
                  one((je.pt > O["jet_pt"]) & (ae < O["fwd_eta"]) & ((je.jetId & 2) > 0) & ((je.pt > 50) | ((je.puId & 4) > 0))), one(typ)])
    met = np.stack([ak.to_numpy(ev.PuppiMET.pt), ak.to_numpy(ev.PuppiMET.phi)], 1).astype(np.float64)
    cuts = np.array([O["softpair_mmax"], O["dr_clean"], O["dr_fat"], O["jet_pt"], O["met_object"]])
    return M, E, L, P, T, B, F, J, met, cuts

@nb.njit(cache=True, inline="always")
def dphi(a, b):
    d = a - b
    while d > np.pi: d -= 2 * np.pi
    while d < -np.pi: d += 2 * np.pi
    return d

@nb.njit(cache=True, inline="always")
def dr2(e1, p1, e2, p2):
    d = dphi(p1, p2); return (e1 - e2) ** 2 + d * d

@nb.njit(cache=True, inline="always")
def mass2(p1, e1, f1, m1, p2, e2, f2, m2):
    a = np.sqrt(m1 * m1 + (p1 * np.cosh(e1)) ** 2); b = np.sqrt(m2 * m2 + (p2 * np.cosh(e2)) ** 2)
    x = p1 * np.cos(f1) + p2 * np.cos(f2); y = p1 * np.sin(f1) + p2 * np.sin(f2); z = p1 * np.sinh(e1) + p2 * np.sinh(e2)
    return max(0.0, (a + b) ** 2 - x * x - y * y - z * z)

@nb.njit(cache=True)
def field(t, iso):
    """Position in the base mask: isolated leptons and everything else keep their type, soft-pair leptons have their own."""
    return SEM + t if iso == 0 and t <= MP else t

@nb.njit(cache=True)
def build(M, E, L, P, T, B, F, J, met, cuts, drop):
    """Returns offsets, typ[int8], X[n,6]=(pt,eta,phi,mass,charge,relative pT resolution), iso[int8]."""
    mo, m = M; eo, e = E; lo, l = L; po, p = P; to, t = T; bo, b = B; fo, f = F; jo, j = J
    nev = len(mo) - 1; cap = len(m) + len(e) + len(l) + len(p) + len(t) + len(b) + len(f) + len(j) + nev
    typ = np.empty(cap, np.int8); X = np.empty((cap, 6)); iso = np.empty(cap, np.int8); off = np.zeros(nev + 1, np.int64); n = 0
    smax2, dc2, df2 = cuts[0] ** 2, cuts[1] ** 2, cuts[2] ** 2
    keep = np.zeros(256, np.int8)
    for i in range(nev):
        s = n
        # --- muons: isolated, or ID'd and in an opposite-sign pair below the low-mass limit
        a0, a1 = mo[i], mo[i + 1]
        for k in range(a0, a1):
            if m[k, 6] == 0: drop[0] += 1; continue
            if m[k, 7] == 0 and m[k, 8] == 0: drop[1] += 1; continue
            ok = m[k, 7] > 0
            if not ok:
                for q in range(a0, a1):
                    if q != k and m[q, 6] > 0 and (m[q, 7] > 0 or m[q, 8] > 0) and m[q, 4] * m[k, 4] < 0 and \
                       mass2(m[k, 0], m[k, 1], m[k, 2], m[k, 3], m[q, 0], m[q, 1], m[q, 2], m[q, 3]) < smax2: ok = True; break
            if not ok: drop[2] += 1; continue
            typ[n] = MP if m[k, 4] > 0 else MM; X[n] = m[k, :6]; iso[n] = 1 if m[k, 7] > 0 else 0; n += 1
        nmu = n
        # --- electrons (standard, then low-pT ones that are not the same electron)
        a0, a1 = eo[i], eo[i + 1]; b0, b1 = lo[i], lo[i + 1]; ne, nl = a1 - a0, b1 - b0
        ntot = min(ne + nl, 256)
        for k in range(ntot):            # keep: 0 no, 1 soft candidate, 2 isolated
            keep[k] = 0
            if k < ne:
                r = e[a0 + k]
                if r[6] == 0: drop[3] += 1; continue
                if r[7] == 0 and r[8] == 0: drop[4] += 1; continue
                keep[k] = 2 if r[7] > 0 else 1
            else:
                r = l[b0 + k - ne]
                if r[6] == 0 or r[8] == 0: drop[7] += 1; continue
                dup = False
                for q in range(a0, a1):
                    if dr2(r[1], r[2], e[q, 1], e[q, 2]) < 0.0025: dup = True; break
                if dup: drop[8] += 1; continue
                keep[k] = 1
            for q in range(s, nmu):
                if dr2(r[1], r[2], X[q, 1], X[q, 2]) < 0.0025: keep[k] = 0; drop[6] += 1; break
        for k in range(ntot):
            if keep[k] == 0: continue
            r = e[a0 + k] if k < ne else l[b0 + k - ne]
            ok = keep[k] == 2
            if not ok:
                for q in range(ntot):
                    if q == k or keep[q] == 0: continue
                    u = e[a0 + q] if q < ne else l[b0 + q - ne]
                    if u[4] * r[4] < 0 and mass2(r[0], r[1], r[2], r[3], u[0], u[1], u[2], u[3]) < smax2: ok = True; break
            if not ok: drop[5 if k < ne else 9] += 1; continue
            typ[n] = EP if r[4] > 0 else EM; X[n] = r[:6]; iso[n] = 1 if keep[k] == 2 else 0; n += 1
        nlep = n
        # --- photons
        for k in range(po[i], po[i + 1]):
            if p[k, 6] == 0: drop[10] += 1; continue
            ok = True
            for q in range(s, nlep):
                if dr2(p[k, 1], p[k, 2], X[q, 1], X[q, 2]) < dc2: ok = False; break
            if not ok: drop[11] += 1; continue
            typ[n] = GA; X[n] = p[k, :6]; iso[n] = 1; n += 1
        npho = n
        # --- taus, then boosted taus not already found
        for k in range(to[i], to[i + 1]):
            if t[k, 6] == 0: drop[12] += 1; continue
            ok = True
            for q in range(s, npho):
                if dr2(t[k, 1], t[k, 2], X[q, 1], X[q, 2]) < dc2: ok = False; break
            if not ok: drop[13] += 1; continue
            typ[n] = TP if t[k, 4] > 0 else TM; X[n] = t[k, :6]; iso[n] = 1; n += 1
        nt1 = n
        for k in range(bo[i], bo[i + 1]):
            if b[k, 6] == 0: drop[14] += 1; continue
            ok = 0
            for q in range(s, n):
                if dr2(b[k, 1], b[k, 2], X[q, 1], X[q, 2]) < dc2: ok = 15 if q >= npho else 16; break
            if ok: drop[ok] += 1; continue
            typ[n] = TP if b[k, 4] > 0 else TM; X[n] = b[k, :6]; iso[n] = 2; n += 1
        ntau = n
        # --- tagged large-radius jets
        for k in range(fo[i], fo[i + 1]):
            if f[k, 6] == 0: drop[18] += 1; continue
            if f[k, 7] == 0: drop[17] += 1; continue
            ok = True
            for q in range(s, ntau):
                if iso[q] > 0 and dr2(f[k, 1], f[k, 2], X[q, 1], X[q, 2]) < df2: ok = False; break
            if not ok: drop[19] += 1; continue
            for q in range(ntau, n):
                if dr2(f[k, 1], f[k, 2], X[q, 1], X[q, 2]) < df2: ok = False; break
            if not ok: drop[20] += 1; continue
            typ[n] = np.int8(f[k, 7]); X[n] = f[k, :6]; iso[n] = 1; n += 1
        nfat = n
        # --- jets
        for k in range(jo[i], jo[i + 1]):
            if j[k, 6] == 0: drop[21] += 1; continue
            why = 0
            for q in range(s, nfat):
                d = dr2(j[k, 1], j[k, 2], X[q, 1], X[q, 2])
                if q < npho:
                    if iso[q] > 0 and d < dc2: why = 22; break
                elif q < ntau:
                    if d < dc2: why = 23; break
                elif d < df2: why = 24; break
            if why: drop[why] += 1; continue
            # soft-pair leptons inside the jet are counted as leptons, so take their momentum out of the jet
            px = j[k, 0] * np.cos(j[k, 2]); py = j[k, 0] * np.sin(j[k, 2]); pz = j[k, 0] * np.sinh(j[k, 1]); en = np.sqrt(j[k, 3] ** 2 + (j[k, 0] * np.cosh(j[k, 1])) ** 2); hit = False
            for q in range(s, nlep):
                if iso[q] == 0 and dr2(j[k, 1], j[k, 2], X[q, 1], X[q, 2]) < dc2:
                    hit = True; px -= X[q, 0] * np.cos(X[q, 2]); py -= X[q, 0] * np.sin(X[q, 2]); pz -= X[q, 0] * np.sinh(X[q, 1]); en -= X[q, 0] * np.cosh(X[q, 1])
            X[n] = j[k, :6]
            if hit:
                pt = np.sqrt(px * px + py * py)
                if pt < cuts[3]: drop[25] += 1; continue
                X[n, 0] = pt; X[n, 1] = np.arcsinh(pz / pt); X[n, 2] = np.arctan2(py, px); X[n, 3] = np.sqrt(max(0.0, en * en - pt * pt - pz * pz))
            typ[n] = np.int8(j[k, 7]); iso[n] = 1; n += 1
        # --- missing energy as an object
        if met[i, 0] > cuts[4]:
            typ[n] = ME; X[n, 0] = met[i, 0]; X[n, 1] = 0; X[n, 2] = met[i, 1]; X[n, 3] = 0; X[n, 4] = 0; X[n, 5] = 0; iso[n] = 1; n += 1
        else: drop[26] += 1
        # sort by (field of the base mask, falling pT): insertion sort, lists are short
        for a in range(s + 1, n):
            tt = typ[a]; xx = X[a].copy(); ii = iso[a]; kk = field(tt, ii); c = a - 1
            while c >= s and (field(typ[c], iso[c]) > kk or (field(typ[c], iso[c]) == kk and X[c, 0] < xx[0])):
                typ[c + 1] = typ[c]; X[c + 1] = X[c]; iso[c + 1] = iso[c]; c -= 1
            typ[c + 1] = tt; X[c + 1] = xx; iso[c + 1] = ii
        off[i + 1] = n
    return off, typ[:n].copy(), X[:n].copy(), iso[:n].copy()
