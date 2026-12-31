"""Read access to the merged store: histograms per combination, split by process, event-number half and trigger decision."""
import json, functools
import numpy as np
from .merge import NP, part
from .combos import LMIN, DL
from .defs import *
VARS = {"ST": 0, "M": 1, "MET": 2, "yield": 3}; LAYER = {"raw": 0, "grouped": 1, "raw_excl": 2, "grouped_excl": 3}

class Store:
    def __init__(self, path, cache=4):
        self.path = path; self.samples = json.load(open(f"{path}/samples.json")); N = list(json.load(open(f"{path}/norms.json")).values()); self.norms = N
        of = {n["primary"] + n["select"]: n["process"] for n in N}; self.proc = sorted({of[x] for x in self.samples}); self.s2p = np.array([self.proc.index(of[x]) for x in self.samples])
        self.unc = np.array([max(n["rel_unc"] for n in N if n["process"] == p and n["norm"]) for p in self.proc])         # cross-section uncertainty per process
        self.index = np.concatenate([np.load(f"{path}/index_{k}.npy") for k in range(NP)]); self.ipart = np.concatenate([np.full(len(np.load(f"{path}/index_{k}.npy", mmap_mode="r")), k) for k in range(NP)])
        self._rows = {}
    def rows(self, k):
        """Rows of partition k, mapped on demand; only a few partitions are kept open (the machine limits virtual memory)."""
        if k not in self._rows:
            while len(self._rows) >= 3: self._rows.pop(next(iter(self._rows)))
            self._rows[k] = np.load(f"{self.path}/rows_{k}.npy", mmap_mode="r")
        return self._rows[k]
    def find(self, base, comp=0, layer="raw"):
        l = LAYER[layer]; I = self.index; q = np.nonzero((I["a"] == base) & (I["b"] == comp) & (I["layer"] == l))[0]; return int(q[0]) if len(q) else None
    def label(self, i): return label(self.index["a"][i], self.index["b"][i])
    def hist(self, i, var, half=None, trig=None, drop=(), by="process"):
        """Returns first bin, bin step, W[process, bin], V[process, bin]; None if empty. by="sample" gives one row per dataset instead. half 0/1 is scaled by two to the full luminosity."""
        I = self.index[i]; r = self.rows(int(self.ipart[i]))[I["i0"]:I["i1"]]; s = r["s"]; m = ((s >> 11) & 3) == VARS[var]
        if half is not None: m &= ((s >> 13) & 1) == half
        if trig is not None: m &= ((s >> 14) & 1) == trig
        r = r[m]
        if not len(r): return None
        b = (r["s"] & 2047).astype(np.int64); step = 10 if var in ("ST", "MET") else self.step(I["a"], I["b"]); b0 = b.min() // step; n = b.max() // step - b0 + 1
        W = np.zeros((len(self.proc if by == "process" else self.samples), n)); V = np.zeros_like(W); q = r["p"].astype(np.int64); j = (self.s2p[q] if by == "process" else q, b // step - b0); f = 1.0 if half is None else 2.0; np.add.at(W, j, r["W"] * f); np.add.at(V, j, r["V"] * f * f)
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
