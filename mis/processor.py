"""Coffea processor: NanoAOD events -> exclusive classes, combination histograms, truth counters."""
import numpy as np, awkward as ak
from coffea import processor
from .config import load
from .defs import *
from . import objects, overlap, combos, core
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

class Classifier(processor.ProcessorABC):
    """One instance per dataset. process(events) can be called on successive chunks; results accumulate in self."""
    def __init__(self, process, year="2018", select=""):
        self.C = load(year); self.key = process; self.select = select; self.T = combos.new_table(); self.R = combos.new_table(1 << 12)
        self.out = (np.zeros(objects.ND), np.zeros(4), np.zeros((NC, 6)), np.zeros((NC, 6)), np.zeros((NC, 3)), np.zeros((NC, 3)), np.zeros((NC, NC)), np.zeros(200), np.zeros(8), np.zeros((NC, 2, 100)), np.zeros((NC, 2, 101)))
        self.meta = dict(events=0, sumgenw=0.0, sumgenw2=0.0, kept=0, overlap_removed=0, sumw_kept=0.0, trig=0.0)
        self.F, self.cdf, self.TT, self.ks, self.ds = tables(self.C["shapes"]); self.PD = pdg_table(self.C); self.smin = np.array((self.C["shapes"] or {}).get("min_score", [0.0] * NC), float)

    def weights(self, ev):
        g = ak.to_numpy(ev.genWeight).astype(float)
        pu = self.C["cs"]["pu"][self.C["corrections"]["pu_name"]].evaluate(np.clip(ak.to_numpy(ev.Pileup.nTrueInt).astype(float), 0, 98), "nominal")
        return g, g * pu * ak.to_numpy(ev.L1PreFiringWeight.Nom).astype(float)

    def trigger(self, ev):
        t = np.zeros(len(ev), bool); have = set(ev.HLT.fields)
        for k, paths in self.C["triggers"].items():
            if k.startswith("_"): continue
            for p in paths:
                if p in have: t |= ak.to_numpy(ev.HLT[p])
        return t

    def process(self, ev):
        m = self.meta; g, w = self.weights(ev); m["events"] += len(ev); m["sumgenw"] += g.sum(); m["sumgenw2"] += (g * g).sum()
        ok = overlap.keep(ev, self.key) & overlap.part(ev, self.select); m["overlap_removed"] += int((~ok).sum()); ev = ev[ok]; w = w[ok]
        if len(ev) == 0: return m
        trig = self.trigger(ev); m["kept"] += len(ev); m["sumw_kept"] += w.sum(); m["trig"] += w[trig].sum()
        mats = objects.prepare(ev, self.C); off, typ, X, iso = objects.build(*mats, self.out[0])
        O = self.C["objects"]; gen = flat_gen(ev); half = (ak.to_numpy(ev.event) % 2).astype(np.int64)
        consts = (float(O["met_w"]), float(O["softpair_mmax"])); tabs = (self.F, self.cdf, self.TT, self.ks, self.ds, self.PD, self.smin)
        step = 5000                                      # the hash table is grown between steps, never inside compiled code
        for a in range(0, len(ev), step):
            self.T = combos.grow(self.T, step * 400); self.R = combos.grow(self.R, step)
            core.loop(off, typ, X, iso, mats[8], w, half, trig.astype(np.int64), consts, tabs, gen, *self.T, *self.R, self.out, a, min(a + step, len(ev)))
        return m

    def postprocess(self, acc): return acc

    def save(self, path, extra=None):
        import json
        K, V, u, _ = self.T; KR, VR, uR, _ = self.R; d, st, TR, TRn, LA, LAn, CONF, DS, TAU, SCO, BSC = self.out
        meta = dict(self.meta, process=self.key + ("_" + self.select if self.select else ""), drop=dict(zip(objects.DROP, d.tolist())),
                    limits=dict(zip(["events with more objects than the grouping considers", "candidate list full", "candidates beyond the best 40 ignored", "search stopped at node limit"], st.tolist())), **(extra or {}))
        np.savez_compressed(path, K=K[u], V=V[u].astype(np.float64), KR=KR[uR], VR=VR[uR], TR=TR, TRn=TRn, LA=LA, LAn=LAn, CONF=CONF, DS=DS, TAU=TAU, SCO=SCO, BSC=BSC, meta=json.dumps(meta))
