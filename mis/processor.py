"""Coffea processor: NanoAOD events -> exclusive classes, combination histograms, truth counters."""
import numpy as np, awkward as ak
from coffea import processor
from .config import load
from .defs import *
from . import objects, overlap, combos, core, weights as W_, trigger as TR_, fakes as FK
from .grouping import tables, NT, NX, NM, CL

def csr(coll, name, dtype): return ak.to_numpy(ak.flatten(coll[name])).astype(dtype)

def flat_gen(ev):
    """Generator arrays for the compiled truth code (mother index made absolute)."""
    n = len(ev)
    if "GenPart" not in ev.fields:
        z = np.zeros(0); return (np.zeros(n + 1, np.int64), z.astype(np.int64), z.astype(np.int64), z.astype(np.int64), z, z, z, np.zeros(n + 1, np.int64), z.astype(np.int64), np.zeros((0, 3)))
    g, v = ev.GenPart, ev.GenVisTau; ng = ak.to_numpy(ak.num(g.pt)); off = np.concatenate([[0], np.cumsum(ng)]).astype(np.int64)
    mom = csr(g, "genPartIdxMother", np.int64); mom = np.where(mom >= 0, mom + np.repeat(off[:-1], ng), -1)
    voff = np.concatenate([[0], np.cumsum(ak.to_numpy(ak.num(v.pt)))]).astype(np.int64)
    vX = np.stack([csr(v, k, float) for k in ("pt", "eta", "phi")], 1) if voff[-1] else np.zeros((0, 3))
    return (off, csr(g, "pdgId", np.int64), mom, csr(g, "statusFlags", np.int64), csr(g, "pt", float), csr(g, "eta", float), csr(g, "phi", float),
            voff, csr(v, "genPartIdxMother", np.int64), vX)

def pdg_table(C):
    p = C["pdg"]; return np.array([p[k] for k in ("Jpsi", "Psi2S", "Ups1S", "Ups2S", "Ups3S", "Z", "W", "H", "t")], float)

def halves(event, lumi):
    """Half 0 or 1 for the null and closure tests, from a hash of event and luminosity-block number. Not event % 2: in some samples the
    parity of the event number is tied to the physics (W+jets 0J, UL18 NanoAODv9: 5.8% fewer l- and 15% more tau+ among even events,
    15 sigma, .cache/audit/parity.py), which makes the two halves differ by more than chance."""
    x = ak.to_numpy(event).astype(np.uint64) * np.uint64(0x9E3779B97F4A7C15) + ak.to_numpy(lumi).astype(np.uint64) * np.uint64(0xBF58476D1CE4E5B9)
    x ^= x >> np.uint64(31); x *= np.uint64(0x94D049BB133111EB); return ((x >> np.uint64(40)) & np.uint64(1)).astype(np.int64)

class Classifier(processor.ProcessorABC):
    """One instance per dataset. process(events) can be called on successive chunks; results accumulate in self."""
    def __init__(self, process, year="2018", select="", sample="", group="", data=None):
        """data: name of the primary data set if this is collision data (only the sideband prediction is filled then; mis/fakes.py), else None."""
        self.group = group; self.data = data; self.Y = combos.new_table(1 << 16, W_.NSYS, np.float32); self.C = load(year); self.key = process; self.select = select; self.sample = sample; self.T = combos.new_table(); self.R = combos.new_table(1 << 12); self.Z = combos.new_table(1 << 16, 1)
        self.out = (np.zeros(objects.ND), np.zeros(4), np.zeros((NC, 6)), np.zeros((NC, 6)), np.zeros((NC, 3)), np.zeros((NC, 3)), np.zeros((NC, NC)), np.zeros(200), np.zeros(8), np.zeros((NC, 2, 100)), np.zeros((NK, 3, 101)))
        self.meta = dict(events=0, sumgenw=0.0, sumgenw2=0.0, kept=0, overlap_removed=0, filter_removed=0, sumw_kept=0.0, trig=0.0, vetoed_map=0, vetoed_hem=0, sideband_copies=0, sumw_factor=0.0, scale_events=0, pdf_events=0, pdf_n=0, pdf_doc="")
        self.sum_scale = np.zeros(9); self.sum_pdf = np.zeros(103)
        self.F, self.cdf, self.TT, self.ks, self.ds = tables(self.C["shapes"]); self.PD = pdg_table(self.C)
        sm = np.array((self.C["shapes"] or {}).get("min_score", [0.0] * NK), float); self.smin = np.zeros(NK); self.smin[:len(sm)] = sm

    def weights(self, ev):
        g = ak.to_numpy(ev.genWeight).astype(float)
        pu = self.C["cs"]["pu"][self.C["corrections"]["pu_name"]].evaluate(np.clip(ak.to_numpy(ev.Pileup.nTrueInt).astype(float), 0, 98), "nominal")
        return g, g * pu * ak.to_numpy(ev.L1PreFiringWeight.Nom).astype(float)

    def finite(self, x):
        """Some generator events have variation weights that are not numbers: they keep their nominal weight (factor 1) under every variation, and are counted (once for the scale and once for the PDF weights)."""
        bad = ~np.isfinite(x).all(1); self.meta["bad_variation_weights"] = self.meta.get("bad_variation_weights", 0) + int(bad.sum())
        return np.where(bad[:, None], 1.0, x) if bad.any() else x

    def theory(self, ev, g):
        """Sums of generator weight x scale variation (9: muR, muF = 0.5, 1, 2; index 4 is the nominal) and x PDF member, over ALL events read.
        They give the change of the sample's total cross section under each variation; nothing is cut before."""
        sc = pdf = None; doc = ""
        if "LHEScaleWeight" in ev.fields:
            n = ak.to_numpy(ak.num(ev.LHEScaleWeight))
            if len(n) and n.min() == n.max() and n[0] in (8, 9):
                x = ak.to_numpy(ev.LHEScaleWeight).astype(float)
                if n[0] == 8: x = np.concatenate([x[:, :4], np.ones((len(x), 1)), x[:, 4:]], 1)      # files without the nominal entry
                sc = (g[:, None] * self.finite(x)).sum(0)
        if "LHEPdfWeight" in ev.fields:
            n = ak.to_numpy(ak.num(ev.LHEPdfWeight))
            if len(n) and n.min() == n.max() and 0 < n[0] <= 103:
                x = self.finite(ak.to_numpy(ev.LHEPdfWeight).astype(float)); pdf = np.zeros(103); pdf[:n[0]] = (g[:, None] * x).sum(0); doc = str(ev.LHEPdfWeight.__doc__ or "")[:120]
        return sc, pdf, doc

    def filters(self, ev):
        ok = np.ones(len(ev), bool)
        for f in self.C["met_filters"]["flags"]: ok &= ak.to_numpy(ev.Flag[f])
        return ok

    def select_events(self, ev, sim):
        """Filters, and the vetoes for detector regions (jet veto map, HEM 15/16)."""
        flt = self.filters(ev); hot, hem = objects.veto(ev, self.C, sim); return flt, hot, hem

    def prediction(self, ev, mats, fails, hlt, trig0, w, half, real):
        """Sideband prediction (mis/fakes.py). real: anything but None for simulation (its events are subtracted), None for collision data. Returns what the
        compiled loop needs."""
        C = self.C; n = len(ev); use = np.ones(n, bool)
        e, kind, pos = FK.subsets(mats, fails, use)
        if not len(e): return None
        vm, new = FK.promote(mats, e, kind, pos); off, typ, X, iso, col, src = objects.build_src(*vm, np.zeros(objects.ND)); ok = FK.survived(kind, new, off, col, src)
        O = TR_.Objects(off, typ, X, iso, vm[8]); t, _, lf = TR_.decide({p: v[e] for p, v in hlt.items()}, C, O, len(e)); ok &= t         # only triggered events: nothing else is ever compared with data
        f = np.ones(len(e)); need = ~trig0[e]; num = np.full((len(e), 2), -1); rel = np.zeros((len(e), 2))          # number and relative uncertainty of the factor of each promoted object
        for c in range(2):
            q = np.nonzero(kind[:, c] >= 0)[0]
            for k in range(3):
                j = q[kind[q, c] == k]
                if len(j): m = vm[FK.MATS[k]][1][new[j, c]]; f[j] *= FK.factor(C, np.full(len(j), k), m[:, 0], m[:, 1], need[j]); num[j, c], rel[j, c] = FK.factor_number(C, np.full(len(j), k), m[:, 0], m[:, 1], need[j])
        f *= np.where(kind[:, 1] >= 0, -1.0, 1.0) * (w[e] if real is None else -w[e] * lf); ok &= f != 0
        return (off, typ, X, iso, vm[8], np.where(ok, f, 0.0), half[e], ok, len(e), num, rel) if ok.any() else None

    def fill(self, A, w, half, trig, extra, WS, c0, mode, gen, tab="Y"):
        """Run the compiled loop in steps; the hash tables are grown between steps, never inside compiled code. tab: table for the systematics (Y) or the factor uncertainties (Z)."""
        off, typ, X, iso, met = A; O = self.C["objects"]; consts = (float(O["met_w"]), float(O["softpair_mmax"])); tabs = (self.F, self.cdf, self.TT, self.ks, self.ds, self.PD, self.smin); n = len(off) - 1; step = 5000
        out = self.out if mode == 0 else (np.zeros(objects.ND), np.zeros(4)) + self.out[2:]
        for a in range(0, n, step):
            if mode != 1: self.T = combos.grow(self.T, step * 400)
            if mode == 0: self.R = combos.grow(self.R, step)
            if mode != 2: setattr(self, tab, combos.grow(getattr(self, tab), step * 8))
            core.loop(off, typ, X, iso, met, w, half, trig, consts, tabs, gen, *self.T, *self.R, out, a, min(a + step, n), extra, *getattr(self, tab), WS, c0, mode)

    def process(self, ev):
        if self.data: return self.process_data(ev)
        # Everything that reads from the file comes first. If a read fails, nothing has been counted yet, so the chunk can be read again
        # without counting its weights twice.
        m = self.meta; C = self.C; g, w = self.weights(ev); sc, pdf, doc = self.theory(ev, g); n_all = len(ev)
        stitch = overlap.share(ev, self.key, self.sample, C) * overlap.forced(ev, self.key, C); ok = overlap.keep(ev, self.key, self.sample) & overlap.part(ev, self.select); flt, hot, hem = self.select_events(ev, True); sel = ok & flt & ~hot & ~hem; evk = ev[sel]; wk = (w * stitch)[sel]
        if len(evk):
            fails = {} if C["fakes"] else None; mats = objects.prepare(evk, C, fails=fails); gen = flat_gen(evk); half = halves(evk.event, evk.luminosityBlock); hlt = TR_.fired(evk, C); real = FK.real_flags(evk); n = len(evk)
            drop = np.zeros(objects.ND); self.nom = off, typ, X, iso, col, src = objects.build_src(*mats, drop); trig, only_mu, lf = TR_.decide(hlt, C, TR_.Objects(off, typ, X, iso, mats[8]), n)
            sf, R, miss = W_.object_factors(evk, C, self.group, off, typ, X, iso, col, src); R.update(W_.event_ratios(evk, C, None)); R["missing"] = miss
            tf, tu = self.trigger_factor(evk, only_mu); R["trigger"] = tu; wk0 = wk; wk = wk * sf * tf * lf; WS = np.empty((n, 1 + W_.NW), np.float32); WS[:, 0] = wk
            for k, c in enumerate(W_.WCOLS): WS[:, 1 + k] = wk * R[c]
            en = np.repeat(np.arange(n), np.diff(off)); fake = np.zeros(n, bool)
            for k, c in zip(FK.KINDS, FK.COLL): q = (col == c) & (iso > 0); fake[en[q][~real[k][src[q]]]] = True
            extra = fake.astype(np.int64) << 17
            h = ak.to_numpy(evk.event).astype(np.uint64) * np.uint64(0xC2B2AE3D27D4EB4F); h ^= h >> np.uint64(33); h *= np.uint64(0x9E3779B97F4A7C15); sub = (h >> np.uint64(40)) % np.uint64(W_.NSUB) == 0; S = []
            if sub.any():                                          # energy variations on a fixed part of the events; the nominal version of the same events is column "sub_nominal"
                es = evk[sub]; hs = {p: v[sub] for p, v in hlt.items()}
                for k, sh in enumerate(("",) + tuple(W_.SHIFTS)):
                    ms = objects.prepare(es, C, sh); A = objects.build(*ms, np.zeros(objects.ND)); t, _, _ = TR_.decide(hs, C, TR_.Objects(*A, ms[8]), int(sub.sum())); S.append((A + (ms[8],), t, W_.S_SUB + k))
            P = self.prediction(evk, mats, fails, hlt, trig, wk, half, real) if C["fakes"] and self.group not in FK.FROM_DATA else None
        # ---- no file access below this line
        m["events"] += n_all; m["sumgenw"] += g.sum(); m["sumgenw2"] += (g * g).sum(); m["overlap_removed"] += int((~ok).sum()); m["filter_removed"] += int((ok & ~flt).sum()); m["vetoed_map"] += int((ok & flt & hot).sum()); m["vetoed_hem"] += int((ok & flt & ~hot & hem).sum())
        if sc is not None: self.sum_scale += sc; m["scale_events"] += n_all
        if pdf is not None: self.sum_pdf += pdf; m["pdf_events"] += n_all; m["pdf_n"] = int((pdf != 0).sum()); m["pdf_doc"] = doc
        if len(evk) == 0: return m
        m["kept"] += n; m["sumw_kept"] += wk.sum(); m["trig"] += wk[trig].sum(); m["sumw_factor"] += wk.sum() - wk0.sum(); self.out[0][:] += drop
        self.fill((off, typ, X, iso, mats[8]), wk, half, trig.astype(np.int64), extra, WS, 0, 0, gen)
        nogen = self.nogen(int(sub.sum())) if S else None; ws = np.ascontiguousarray(wk[sub][:, None].astype(np.float32)); hz = half[sub]; xs = extra[sub]
        for A, t, c0 in S: self.fill(A, wk[sub], hz, t.astype(np.int64), xs, ws, c0, 1, nogen)
        if P: self.fill_prediction(P)
        return m

    def nogen(self, n): z = np.zeros(0); return (np.zeros(n + 1, np.int64), z.astype(np.int64), z.astype(np.int64), z.astype(np.int64), z, z, z, np.zeros(n + 1, np.int64), z.astype(np.int64), np.zeros((0, 3)))

    def fill_prediction(self, P):
        off, typ, X, iso, met, f, half, ok, n, num, rel = P; self.meta["sideband_copies"] += int(ok.sum()); keep = np.nonzero(ok)[0]
        # drop the virtual events that do not count before the (slow) classification
        cnt = np.diff(off)[keep]; idx = np.concatenate([np.arange(off[i], off[i + 1]) for i in keep]) if len(keep) else np.zeros(0, np.int64); o2 = np.concatenate([[0], np.cumsum(cnt)]).astype(np.int64)
        A = (o2, typ[idx], np.ascontiguousarray(X[idx]), iso[idx], np.ascontiguousarray(met[keep])); q = lambda c: ((1 << 18) | (np.maximum(num[keep, c], 0) << FK.FBIT), (f[keep] * rel[keep, c])[:, None])
        # the predicted yields, and for the first promoted object the shift of the yield when its factor is one standard deviation larger; then the same shift for the second object
        ex, ws = q(0); self.fill(A, f[keep], half[keep], np.ones(len(keep), np.int64), ex, ws, 0, 3, self.nogen(len(keep)), "Z"); two = num[keep, 1] >= 0
        if two.any(): ex, ws = q(1); self.fill(A, f[keep], half[keep], two.astype(np.int64), ex, ws, 0, 1, self.nogen(len(keep)), "Z")          # mode 1 skips copies with trig = 0

    def trigger_factor(self, ev, only_mu):
        """Official factor for the isolated single-muon trigger, applied where it is the only path that triggers the event (leading isolated muon). The other
        paths have no official factor in the correction files: 1, MISSING. Returns factor and relative 'up' ratio."""
        n = len(only_mu); f = np.ones(n); u = np.ones(n)
        if only_mu.any():
            off, typ, X, iso, col, src = self.nom; en = np.repeat(np.arange(n), np.diff(off)); m = np.isin(typ, (MM, MP)) & (iso > 0); q = np.nonzero(m)[0]; o = q[np.lexsort((-X[q, 0], en[q]))]; e, i = np.unique(en[o], return_index=True); j = np.full(n, -1); j[e] = o[i]; s = only_mu & (j >= 0)
            c = self.C["cs"]["mu_z"]["NUM_IsoMu24_DEN_CutBasedIdTight_and_PFIsoTight"]; pt = np.clip(X[j[s], 0], 26.01, 199.); eta = np.clip(X[j[s], 1], -2.399, 2.399); a = c.evaluate(eta, pt, "nominal"); f[s] = a; u[s] = c.evaluate(eta, pt, "systup") / a
        return f, u

    def process_data(self, ev):
        """Collision data: certified luminosity sections, filters, vetoes, one primary data set per event; then ONLY the sideband prediction is filled."""
        m = self.meta; C = self.C; good = self.certified(ev); hlt0 = TR_.fired(ev, C); own = TR_.primary(hlt0, C, self.data, len(ev)); pre = good & own; n_all = len(ev); P = None
        if pre.any():
            e1 = ev[pre]; flt, hot, hem = self.select_events(e1, False); evk = e1[flt & ~hot & ~hem]
            if len(evk):
                n = len(evk); fails = {}; mats = objects.prepare(evk, C, sim=False, fails=fails); hlt = TR_.fired(evk, C); half = halves(evk.event, evk.luminosityBlock); A = objects.build(*mats, np.zeros(objects.ND)); trig0, _, _ = TR_.decide(hlt, C, TR_.Objects(*A, mats[8]), n)
                P = self.prediction(evk, mats, fails, hlt, trig0, np.ones(n), half, None); m["kept"] += n
            m["filter_removed"] += int((~flt).sum()); m["vetoed_map"] += int((flt & hot).sum()); m["vetoed_hem"] += int((flt & ~hot & hem).sum())
        m["events"] += n_all; m["overlap_removed"] += int((~pre).sum())
        if P: self.fill_prediction(P)
        return m

    def certified(self, ev):
        """Runs and luminosity sections of the official certification file."""
        J = self.C["golden"]; r = ak.to_numpy(ev.run); l = ak.to_numpy(ev.luminosityBlock); ok = np.zeros(len(r), bool)
        for x in np.unique(r):
            for a, b in J.get(str(x), ()): ok |= (r == x) & (l >= a) & (l <= b)
        return ok

    def postprocess(self, acc): return acc

    def save(self, path, extra=None):
        import json
        K, V, u, _ = self.T; KS, VS, uS, _ = self.Y; KR, VR, uR, _ = self.R; KF, VF, uF, _ = self.Z; d, st, TR, TRn, LA, LAn, CONF, DS, TAU, SCO, BSC = self.out
        meta = dict(self.meta, sum_scale=self.sum_scale.tolist(), sum_pdf=self.sum_pdf.tolist(), factors=FK.factor_table(self.C["fakes"])[1] if self.C["fakes"] else [], process=self.key + ("_" + self.select if self.select else ""), drop=dict(zip(objects.DROP, d.tolist())),
                    limits=dict(zip(["events with more objects than the grouping considers", "candidate list full", "candidates beyond the best 40 ignored", "search stopped at node limit"], st.tolist())), **(extra or {}))
        np.savez_compressed(path, K=K[u], V=V[u].astype(np.float64), KS=KS[uS], VS=VS[uS], KR=KR[uR], VR=VR[uR], KF=KF[uF], VF=VF[uF], TR=TR, TRn=TRn, LA=LA, LAn=LAn, CONF=CONF, DS=DS, TAU=TAU, SCO=SCO, BSC=BSC, meta=json.dumps(meta))
