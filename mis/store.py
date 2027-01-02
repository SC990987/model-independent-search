"""Read access to the merged store: histograms per combination, split by process, event-number half and trigger decision."""
import json, functools
import numpy as np
from .merge import NP, part
from .weights import SYS, NSYS, WCOLS
from .fakes import FROM_DATA
from .combos import LMIN, DL
from .defs import *
VARS = {"ST": 0, "M": 1, "MET": 2, "yield": 3}; LAYER = {"raw": 0, "grouped": 1, "raw_excl": 2, "grouped_excl": 3}

class Store:
    def __init__(self, path, cache=4):
        self.path = path; self.samples = json.load(open(f"{path}/samples.json")); N = list(json.load(open(f"{path}/norms.json")).values()); self.norms = N
        gr = {n["primary"] + n["select"]: n["group"] for n in N}; self.from_data = np.array([gr[x] in FROM_DATA for x in self.samples]); of = {n["primary"] + n["select"]: n["process"] for n in N}; self.proc = sorted({of[x] for x in self.samples}); self.s2p = np.array([self.proc.index(of[x]) for x in self.samples])
        self.unc = np.array([max(n["rel_unc"] for n in N if n["process"] == p and n["norm"]) for p in self.proc])         # cross-section uncertainty per process
        self.index = np.concatenate([np.load(f"{path}/index_{k}.npy") for k in range(NP)]); self.ipart = np.concatenate([np.full(len(np.load(f"{path}/index_{k}.npy", mmap_mode="r")), k) for k in range(NP)])
        self._rows = {}; self._sys = {}; self.has_sideband = any(n["process"] == "NONPROMPT" for n in N); self.closure = next((n["closure_unc"] for n in N if n["process"] == "NONPROMPT"), None)
        # real events per simulated event, for every sample of the background model (the zero-event floor of the region scan needs it)
        we = {}
        for n in N:                          # one value per sample, but one per output for the sideband of the collision data: the largest counts (the smallest would understate the zero-event limit)
            if n["norm"]: q = n["primary"] + n["select"]; we[q] = max(we.get(q) or 0.0, n.get("wevent") or 0.0)
        self.wevent = np.array([we.get(x) or 0.0 for x in self.samples])
    def rows(self, k):
        """Rows of partition k, mapped on demand; only a few partitions are kept open (the machine limits virtual memory)."""
        if k not in self._rows:
            while len(self._rows) >= 3: self._rows.pop(next(iter(self._rows)))
            self._rows[k] = np.load(f"{self.path}/rows_{k}.npy", mmap_mode="r")
        return self._rows[k]
    def find(self, base, comp=0, layer="raw"):
        l = LAYER[layer]; I = self.index; q = np.nonzero((I["a"] == base) & (I["b"] == comp) & (I["layer"] == l))[0]; return int(q[0]) if len(q) else None
    def label(self, i): return label(self.index["a"][i], self.index["b"][i])
    def covered(self, i):
        """Does the sideband prediction (mis/fakes.py) describe ALL simulated QCD, photon+jets and diphoton events of combination i? Yes for exclusive classes with an isolated electron, muon or tau
        and no possible pair of electrons or muons from one parent: no soft lepton, no e+e- or mu+mu-, no label that contains one. The factors are measured with single leptons in data and contain every source
        of them (also photon conversions and heavy quarks), but not pairs from virtual photons, J/psi and the like (docs/audit.md, Section 6). Inclusive combinations contain events of other classes: no."""
        I = self.index
        if I["layer"][i] not in (LAYER["raw_excl"], LAYER["grouped_excl"]): return False
        a = np.array(unpack(I["a"][i])); n = {HYP[k]: int(c) for k, c in enumerate(unpack_comp(I["b"][i])) if c}; q = lambda *names: sum(n.get(x, 0) for x in names)
        if a[[SEM, SEP, SMM, SMP]].any() or any(x.startswith(("Jpsi", "psi2S", "Ups")) for x in n) or q("Z(ee)", "Z(mm)", "H(ZZ)", "H(WW)", "H(mm)"): return False
        e = (a[EM] + q("W-(e)"), a[EP] + q("W+(e)")); m = (a[MM] + q("W-(mu)"), a[MP] + q("W+(mu)")); u = (q("tbar(l)"), q("t(l)")); tt = q("Z(tautau)", "H(tautau)"); known = sum(e) + sum(m)     # u: flavour not known from the label
        if (e[0] and e[1]) or (m[0] and m[1]) or (u[0] and (u[1] or e[1] or m[1])) or (u[1] and (e[0] or m[0])) or (tt and (tt > 1 or known or sum(u))): return False
        return bool(known or sum(u) or tt or a[TM] or a[TP] or q("W-(tau)", "W+(tau)"))
    def in_model(self, model):
        """Which samples belong to the background model (one answer for the yields and for the zero-event limit of the region scan)."""
        return ~self.from_data if model == "data" else np.array(self.samples) != "NONPROMPT"
    def unc_of(self, i, model="sim"):
        """Relative uncertainty per process for combination i. The sideband prediction from collision data has one uncertainty per kind of object (config/fakes_<year>.json:
        closure_unc); a combination gets the largest one of the kinds it contains. A compound that may contain an electron (leptonic top, H(ZZ), Z(tautau), ...) counts as one."""
        if model != "data" or not self.closure: return self.unc
        a = np.array(unpack(self.index["a"][i])); b = np.array(unpack_comp(self.index["b"][i])); names = [HYP[k] for k in np.nonzero(b)[0]]; u = self.unc.copy()
        k = [q for q, n in (("mu", (MM, MP)), ("el", (EM, EP)), ("tau", (TM, TP))) if a[list(n)].any()] + ["mu" if n.endswith(("(mm)", "(mu)")) else "tau" if n.endswith(("(tau)", "(qq)", "(bb)", "(had)", "(gamgam)")) else "el" for n in names]
        u[self.proc.index("NONPROMPT")] = max(self.closure[q] for q in k) if k else max(self.closure.values()); return u
    @functools.cached_property
    def fakeunc(self):
        """Shifts of the sideband prediction per class, 10% bin and factor (mis/fakeunc.py), sorted by class, and the column of the classes; None if the store does not have them."""
        import os
        if not os.path.exists(f"{self.path}/fakeunc.npy"): return None
        F = np.load(f"{self.path}/fakeunc.npy", mmap_mode="r"); return F, np.array(F["i"])
    def factor_shifts(self, i, var):
        """{number of the factor: shift of the predicted yield in each 10% bin if the factor is one standard deviation larger}, first bin; None if there are none."""
        F = self.fakeunc
        if F is None: return None
        k = np.int32(i); r = np.array(F[0][np.searchsorted(F[1], k):np.searchsorted(F[1], k, side="right")]); r = r[r["var"] == VARS[var]]
        if not len(r): return None
        b0 = int(r["bin"].min()); n = int(r["bin"].max()) - b0 + 1; out = {}
        for f in np.unique(r["f"]): q = r[r["f"] == f]; out[int(f)] = np.zeros(n); out[int(f)][q["bin"].astype(int) - b0] = q["v"]
        return b0, out
    def shapes(self, i, var, trig=None):
        """Relative shifts of the total yield, {name: array over 10% bins}, first bin; None if the combination has no systematics rows (only exclusive classes
        of triggered events have them). Detector effects move all processes together; the scale variation is one entry per process (envelope)."""
        I = self.index[i]
        if I["j1"] <= I["j0"] or not trig: return None
        k = int(self.ipart[i])
        if k not in self._sys:
            while len(self._sys) >= 3: self._sys.pop(next(iter(self._sys)))
            self._sys[k] = np.load(f"{self.path}/sys_{k}.npy", mmap_mode="r")
        r = self._sys[k][I["j0"]:I["j1"]]; r = r[((r["s"] >> 11) & 3) == VARS[var]]
        if not len(r): return None
        b = (r["s"] & 2047).astype(np.int64) // 10; b0 = b.min(); n = b.max() - b0 + 1; A = np.zeros((len(self.proc), n, NSYS)); np.add.at(A, (r["p"].astype(np.int64), b - b0), r["v"].astype(float)); T = A.sum(0); c = {s: T[:, j] for j, s in enumerate(SYS)}; t = np.where(c["nominal"] > 0, c["nominal"], np.inf); out = {}
        for s in WCOLS[:9] + ["trigger", "pdf"]: out[s] = c[s] / t - (c["nominal"] > 0)
        for s in ("pileup", "prefire"): out[s] = (c[s + "_up"] - c[s + "_dn"]) / 2 / t
        q = np.where(c["sub_nominal"] > 0, c["sub_nominal"], np.inf)
        for s in ("jes", "jer", "unc", "tes"): out[s] = (c[s + "_up"] - c[s + "_dn"]) / 2 / q
        j = SYS.index("muR05_muF05")
        for p, name in enumerate(self.proc):
            d = A[p, :, j:j + 6] - A[p, :, :1]
            if np.any(d): out["scale " + name] = np.take_along_axis(d, np.abs(d).argmax(1)[:, None], 1)[:, 0] / t
        out["missing"] = c["missing"] / t; return int(b0), out
    def hist(self, i, var, half=None, trig=None, drop=(), by="process", model="sim"):
        """Returns first bin, bin step, W[process, bin], V[process, bin]; None if empty. by="sample" gives one row per dataset instead. half 0/1 is scaled by two to the full luminosity.
        model "sim": all of the simulation. "data": QCD, photon+jets and diphoton events are replaced by the prediction from the identification sideband of the
        collision data (process NONPROMPT); only for combinations where covered(i) is true."""
        I = self.index[i]; r = self.rows(int(self.ipart[i]))[I["i0"]:I["i1"]]; s = r["s"]; m = ((s >> 11) & 3) == VARS[var]
        if half is not None: m &= ((s >> 13) & 1) == half
        if trig is not None: m &= ((s >> 14) & 1) == trig
        side = ((s >> 18) & 1) == 1; m &= ~side if model == "sim" else side | self.in_model(model)[r["p"].astype(np.int64)]; side = side[m]
        r = r[m]
        if drop and side.any():              # a removed process is removed everywhere: also where its real leptons are subtracted from the sideband
            k = ~(side & np.isin(self.s2p[r["p"].astype(np.int64)], [self.proc.index(p) for p in drop])); r = r[k]; side = side[k]
        if not len(r): return None
        b = (r["s"] & 2047).astype(np.int64); step = 10 if var in ("ST", "MET") else self.step(I["a"], I["b"]); b0 = b.min() // step; n = b.max() // step - b0 + 1
        W = np.zeros((len(self.proc if by == "process" else self.samples), n)); V = np.zeros_like(W); q = r["p"].astype(np.int64)
        if side.any(): q = np.where(side, self.samples.index("NONPROMPT"), q)
        j = (self.s2p[q] if by == "process" else q, b // step - b0); f = 1.0 if half is None else 2.0; np.add.at(W, j, r["W"] * f); np.add.at(V, j, r["V"] * f * f)
        for p in drop: k = self.proc.index(p) if by == "process" else self.s2p == self.proc.index(p); W[k] = 0; V[k] = 0
        return int(b0), step, W, V
    @staticmethod
    def edges(b0, step, n): return np.exp(LMIN + DL * step * (b0 + np.arange(n + 1)))
    @staticmethod
    @functools.lru_cache(100000)
    def _step(a, b):
        from .core import COARSE, NUH
        t = [c > 0 for c in unpack(a)] + [c > 0 for c in unpack_comp(b)]; return 5 if t[ME] or (np.array(t) & COARSE).any() or (np.array(t[NB:]) & NUH).any() else 1
    def step(self, a, b): return self._step(int(a), int(b))
