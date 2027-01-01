"""Excess finder 1: scan contiguous regions of a histogram against the simulated background (MUSiC, arXiv:2010.02984 Sec. 5.3-5.4).

p-value of a region: Poisson probability averaged over a Gaussian prior on the background, truncated at zero (MUSiC Eq. 3).
sigma^2 = MC statistics (uncorrelated between bins) + systematics (each source fully correlated between bins).
Above BIGN expected events the integral is replaced by the likelihood-ratio form of the same model.
Global p-value of a histogram (p-tilde): fraction of background-only pseudo-experiments whose smallest p is below the observed one.

Differences from MUSiC, all deliberate:
 * only excesses are searched for;
 * histograms with more than 60 bins use a ladder of region widths (1,2,3,4,6,8,12,16,...) instead of all n(n+1)/2 regions;
 * pseudo-experiments also vary the MC statistics (gamma distributed), because sigma contains them too.
"""
import numpy as np, numba as nb
from math import lgamma, exp, log, log1p, sqrt, erfc, pi
NQ = 41; BIGN = 40.0          # closed form agrees with the integral to < 0.05 sigma above this (checked)
MAXMC = 0.30          # regions with a larger relative MC-statistics uncertainty are not scanned (largest value MUSiC quotes, Table 8)

@nb.njit(cache=True)
def _pois_sf(n, l):
    """P(X >= n | l), summed directly; stable for small tails."""
    if n <= 0: return 1.0
    if l <= 0: return 0.0
    if n > l:
        t = exp(n * log(l) - l - lgamma(n + 1.0)); s = 0.0; k = n
        while t > 0 and (t > 1e-17 * s or k < l + 5): s += t; k += 1; t *= l / k
        return min(s, 1.0)
    s = 0.0; k = n - 1; t = exp(k * log(l) - l - lgamma(n + 0.0))
    while k >= 0 and t > 0:
        s += t; t *= k / l; k -= 1
        if t < 1e-17 * s: break
    return max(1.0 - s, 0.0)

@nb.njit(cache=True)
def _lnsf(z):
    """ln of the Gaussian upper tail, valid for any z."""
    return log(0.5 * erfc(z / sqrt(2.0))) if z < 30 else -0.5 * z * z - log(z * sqrt(2 * pi)) - 1.0 / (z * z)

@nb.njit(cache=True)
def zbig(n, b, sig):
    """Signed significance from the profile likelihood of Poisson(n | l) x Gauss(l | b, sig), with continuity correction."""
    x = n - 0.5; s2 = sig * sig
    if x <= 0: return -sqrt(2 * b / (1 + s2 / b)) if b > 0 else 0.0
    if s2 <= 0: l = b
    else:                                      # root of l^2 - (b - s2) l - x s2 = 0, written so that nothing cancels for b, s2 up to 1e25
        r = sqrt((b - s2) ** 2 + 4 * x * s2); l = 0.5 * ((b - s2) + r) if b > s2 else 2 * x * s2 / ((s2 - b) + r)
    d = (l - x) / x; q = 2 * x * (d - log1p(d) if abs(d) > 1e-4 else d * d * (0.5 - d / 3)) + ((l - b) ** 2 / s2 if s2 > 0 else 0.0)
    return sqrt(max(q, 0.0)) * (1.0 if x > b else -1.0)

@nb.njit(cache=True)
def lnp_exact(n, b, sig):
    """-ln p by numerical integration."""
    if n <= 0: return 0.0
    if sig <= 1e-4 * b: return -log(max(_pois_sf(n, b), 1e-300))
    s = w = 0.0; lo = max(b - 6 * sig, 0.0); hi = b + 8 * sig; h = (hi - lo) / (2 * NQ - 2)
    for q in range(2 * NQ - 1):
        l = lo + q * h; g = exp(-0.5 * ((l - b) / sig) ** 2) * (0.5 if q in (0, 2 * NQ - 2) else 1.0); w += g; s += g * _pois_sf(n, l)
    return -log(max(s / w, 1e-300))

@nb.njit(cache=True)
def lnp(n, b, sig): return -_lnsf(zbig(n, b, sig)) if b > BIGN else lnp_exact(n, b, sig)

@nb.njit(cache=True)
def regions(B, V, S, minbins, minexp, maxmc):
    """Allowed regions [i, j) with background and uncertainty. B yields, V MC variance, S[nsyst, nbins] shifts."""
    n = len(B); cB = np.zeros(n + 1); cV = np.zeros(n + 1); cS = np.zeros((S.shape[0], n + 1))
    for i in range(n):
        cB[i + 1] = cB[i] + B[i]; cV[i + 1] = cV[i] + V[i]
        for k in range(S.shape[0]): cS[k, i + 1] = cS[k, i] + S[k, i]
    W = []; w = 1
    while w <= n:
        W.append(w); w = w + 1 if (n <= 60 or w < 4) else (w // 2 * 3 if bin_is_pow2(w) else w // 3 * 4)
    if W[-1] != n: W.append(n)
    ri = []; rj = []; rb = []; rs = []
    for w in W:
        if w < minbins: continue
        step = 1 if n <= 60 else max(1, w // 4)
        for i in range(0, n - w + 1, step):
            j = i + w; b = cB[j] - cB[i]; v = cV[j] - cV[i]
            if b < minexp or v > (maxmc * b) ** 2: continue
            t = v
            for k in range(S.shape[0]): t += (cS[k, j] - cS[k, i]) ** 2
            ri.append(i); rj.append(j); rb.append(b); rs.append(sqrt(t))
    return np.array(ri, np.int64), np.array(rj, np.int64), np.array(rb, np.float64), np.array(rs, np.float64)

@nb.njit(cache=True)
def bin_is_pow2(w): return w & (w - 1) == 0

@nb.njit(cache=True)
def _fill(T, n0, b, sig):
    """-ln p for N = n0, n0+1, ... in one go: for each prior point the Poisson tail is accumulated from above."""
    m = len(T); P = np.zeros(m); w = 0.0; one = sig <= 1e-4 * b; nq = 1 if one else 2 * NQ - 1
    lo = max(b - 6 * sig, 0.0); hi = b + 8 * sig; h = (hi - lo) / (2 * NQ - 2)
    for q in range(nq):
        l = b if one else lo + q * h; g = 1.0 if one else exp(-0.5 * ((l - b) / sig) ** 2) * (0.5 if q in (0, nq - 1) else 1.0); w += g
        if l <= 0:
            if n0 == 0: P[0] += g
            continue
        top = n0 + m - 1; s = _pois_sf(top, l); P[m - 1] += g * s; t = exp((top - 1) * log(l) - l - lgamma(top + 0.0)) if top > 0 else 0.0
        if t > 0:
            for k in range(top - 1, n0 - 1, -1): s += t; P[k - n0] += g * min(s, 1.0); t *= k / l
        else:                                                             # the top term underflows: evaluate directly
            for k in range(top - 1, n0 - 1, -1): P[k - n0] += g * _pois_sf(k, l)
    for k in range(m): T[k] = -log(max(P[k] / w, 1e-300))

@nb.njit(cache=True)
def tables(rb, rs):
    """-ln p for N from b to b + 8 sigma for the low-yield regions, so pseudo-experiments need only look-ups."""
    R = len(rb); off = np.zeros(R + 1, np.int64)
    for r in range(R): off[r + 1] = off[r] + (int(8 * sqrt(rb[r] + rs[r] ** 2) + 12) if rb[r] <= BIGN else 0)
    T = np.empty(off[-1])
    for r in range(R):
        if off[r + 1] > off[r]: _fill(T[off[r]:off[r + 1]], int(rb[r]), rb[r], rs[r])
    return T, off

@nb.njit(cache=True)
def best(N, ri, rj, rb, rs, T, off):
    """Largest -ln p over the regions, and its region index. High-yield regions are compared by z and converted at the end."""
    c = np.zeros(len(N) + 1, np.int64)
    for i in range(len(N)): c[i + 1] = c[i] + N[i]
    bp = 0.0; br = -1; bz = 0.0; bzr = -1
    for r in range(len(ri)):
        n = c[rj[r]] - c[ri[r]]
        if n <= rb[r]: continue
        if rb[r] > BIGN:
            if (n - rb[r]) ** 2 < bz * bz * rb[r]: continue            # cannot beat the best: z <= (n-b)/sqrt(b)
            z = zbig(n, rb[r], rs[r])
            if z > bz: bz = z; bzr = r
        else:
            q = n - int(rb[r]); p = T[off[r] + q] if q < off[r + 1] - off[r] else lnp_exact(n, rb[r], rs[r])
            if p > bp: bp = p; br = r
    if bzr >= 0:
        p = -_lnsf(bz)
        if p > bp: bp = p; br = bzr
    return bp, br

@nb.njit(cache=True)
def toys(B, V, S, ri, rj, rb, rs, T, off, ntoy, seed):
    """-ln p_min of background-only pseudo-experiments: shift each source, vary the MC statistics, draw Poisson counts."""
    np.random.seed(seed); out = np.empty(ntoy); n = len(B); N = np.empty(n, np.int64)
    for t in range(ntoy):
        L = B.copy()
        for k in range(S.shape[0]):
            g = np.random.normal()
            for i in range(n): L[i] += g * S[k, i]
        for i in range(n):
            if B[i] <= 0: N[i] = 0; continue
            l = max(L[i], 0.0) * (np.random.gamma(B[i] * B[i] / V[i], V[i] / B[i]) / B[i] if V[i] > 0 else 1.0); N[i] = np.random.poisson(l) if l > 0 else 0
        out[t] = best(N, ri, rj, rb, rs, T, off)[0]
    return out

def trials(q):
    """Effective number of independent regions of one histogram, from its pseudo-experiments (q = largest -ln p of each): the number T for
    which 1-(1-p)^T reproduces the fraction of pseudo-experiments beyond the 95% point (the tail is what matters for small p).
    Used to extend the global p-value below 1/(number of pseudo-experiments): p_global = 1-(1-p_local)^T (mis/scan.py, search_wide)."""
    q = np.sort(np.asarray(q, float)); x = q[int(0.95 * len(q))] if len(q) >= 100 else (q[len(q) // 2] if len(q) else 0.0)
    f = float((q >= x).mean()) if len(q) else 1.0; p = np.exp(-x)
    return float(max(1.0, np.log1p(-min(f, 0.999)) / np.log1p(-min(p, 0.999)))) if p > 0 else 1.0

def scan(N, B, V, S, ntoy=1000, minbins=1, minexp=0.1, maxmc=MAXMC, seed=1, maxtoy=None):
    """Scan one histogram. Returns None if no region is usable, else the most significant region with local and global p."""
    N = np.asarray(N, np.int64); B, V = np.asarray(B, float), np.maximum(np.asarray(V, float), 0); S = np.atleast_2d(np.asarray(S, float)) if len(S) else np.zeros((1, len(B)))
    ri, rj, rb, rs = regions(B, V, S, minbins, minexp, maxmc)
    if not len(ri): return None
    T, off = tables(rb, rs); lp, r = best(N, ri, rj, rb, rs, T, off); q = toys(B, V, S, ri, rj, rb, rs, T, off, ntoy, seed); k = int((q >= lp).sum()); n = ntoy
    if maxtoy and k < 10 and maxtoy > ntoy: k += int((toys(B, V, S, ri, rj, rb, rs, T, off, maxtoy - ntoy, seed + 1) >= lp).sum()); n = maxtoy
    d = dict(lnp=float(lp), p_local=float(np.exp(-lp)), lo=-1, hi=-1, n=0, b=0.0, sb=0.0) if r < 0 else dict(lnp=float(lp), p_local=float(np.exp(-lp)), lo=int(ri[r]), hi=int(rj[r]), n=int(N[ri[r]:rj[r]].sum()), b=float(rb[r]), sb=float(rs[r]))
    return dict(d, p_global=max(k, 1) / n, p_global_is_limit=k == 0, ntoy=n, nregions=len(ri), trials=trials(q))

# ---------------------------------------------------------------------------------------------------------------------------------
# Variant "samples": the baseline above only knows the simulated events that exist. A sample whose events each stand for many real
# events can be absent from a region by chance, and then neither B nor its uncertainty shows it. Here every sample that has events
# somewhere in the histogram but none in a region adds the 68% upper limit on its yield there, and pseudo-experiments
# redraw the simulated events of every sample instead of varying the bins that happen to be filled.
ZERO = -log(1 - 0.6827)          # 68.27% upper limit on a Poisson mean when no event is seen: 1.148 events

@nb.njit(cache=True)
def regions_s(C, w, S, mult, minbins, minexp, maxmc, floor2, Vs, wz):
    """As regions(), with C[sample, bin] event counts and w[sample] event weights; mult = 2 if the data themselves come from equally sized simulation.
    floor2: sum over the samples that have no event anywhere in this histogram of (68% upper limit on their yield)^2. Such a sample is
    absent from every region, and nothing but its event weight is known about what it could contribute.
    Vs[sample, bin]: sum of squared weights. It is the variance of a sample wherever the sample has events; counts times weight squared
    would be wrong for samples with negative weights, where few net events can hide many simulated ones.
    wz[sample]: what one simulated event adds, for the zero-event limit (w is the effective weight, larger when weights have both signs)."""
    ns, n = C.shape; cN = np.zeros((ns, n + 1)); cV = np.zeros((ns, n + 1)); cS = np.zeros((S.shape[0], n + 1)); W = []; x = 1
    for i in range(n):
        for s in range(ns): cN[s, i + 1] = cN[s, i] + C[s, i]; cV[s, i + 1] = cV[s, i] + Vs[s, i]
        for k in range(S.shape[0]): cS[k, i + 1] = cS[k, i] + S[k, i]
    while x <= n:
        W.append(x); x = x + 1 if (n <= 60 or x < 4) else (x // 2 * 3 if bin_is_pow2(x) else x // 3 * 4)
    if W[-1] != n: W.append(n)
    ri = []; rj = []; rb = []; rs = []
    for x in W:
        if x < minbins: continue
        for i in range(0, n - x + 1, 1 if n <= 60 else max(1, x // 4)):
            j = i + x; b = v = 0.0
            for s in range(ns): q = cN[s, j] - cN[s, i]; vv = cV[s, j] - cV[s, i]; b += w[s] * q; v += vv if vv > 0 else wz[s] * wz[s] * ZERO * ZERO
            v = (v + floor2) * mult
            if b < minexp or v > (maxmc * b) ** 2: continue
            for k in range(S.shape[0]): v += (cS[k, j] - cS[k, i]) ** 2
            ri.append(i); rj.append(j); rb.append(b); rs.append(sqrt(v))
    return np.array(ri, np.int64), np.array(rj, np.int64), np.array(rb, np.float64), np.array(rs, np.float64)

@nb.njit(cache=True)
def spread(C, k=10):
    """Smooth the event counts of each sample just enough: every bin takes the average over the smallest window around it holding k events."""
    ns, n = C.shape; out = np.zeros((ns, n))
    for s in range(ns):
        c = np.zeros(n + 1)
        for i in range(n): c[i + 1] = c[i] + C[s, i]
        t = 0.0
        for i in range(n):
            h = 0
            while c[min(i + h + 1, n)] - c[max(i - h, 0)] < k and (i - h > 0 or i + h + 1 < n): h += 1
            out[s, i] = (c[min(i + h + 1, n)] - c[max(i - h, 0)]) / (min(i + h + 1, n) - max(i - h, 0)); t += out[s, i]
        if t > 0:
            for i in range(n): out[s, i] *= c[n] / t
    return out

@nb.njit(cache=True)
def toys_s(D, w, grp, unc, lumi, mult, ri, rj, rb, rs, T, off, ntoy, seed, floor, H):
    """Pseudo-experiments: redraw each sample's events, shift cross sections (grp = process of a sample) and luminosity, draw Poisson counts.
    H[source, bin]: detector and theory shape shifts, added with one Gaussian per source. They are part of sigma in every region, so the
    pseudo-experiments must contain them too (tests/test_scan_shape.py shows what happens otherwise).
    floor: uncertainty from the samples without any event in the histogram. It is part of sigma in every region, so the pseudo-experiments
    must contain it too, or they would fluctuate less than sigma says and every small excess in the data would look rare. An absent sample
    can only add events, and all in one place: one bin, drawn in proportion to the expected yield, gets |Gaussian| x floor."""
    np.random.seed(seed); out = np.empty(ntoy); ns, n = D.shape; N = np.empty(n, np.int64); g = np.empty(len(unc)); cD = np.zeros(n)
    for i in range(n):
        for s in range(ns): cD[i] += w[s] * D[s, i]
        if i > 0: cD[i] += cD[i - 1]
    for t in range(ntoy):
        L = np.zeros(n); gl = 1 + lumi * np.random.normal()
        if floor > 0 and cD[n - 1] > 0: L[min(np.searchsorted(cD, np.random.random() * cD[n - 1]), n - 1)] += abs(np.random.normal()) * floor
        for k in range(len(unc)): g[k] = max(1 + unc[k] * np.random.normal(), 0.0) * gl
        for s in range(ns):
            f = mult * w[s] * g[grp[s]]
            for i in range(n):
                if D[s, i] > 0: L[i] += f * np.random.poisson(D[s, i] / mult)
        for k in range(H.shape[0]):
            h = np.random.normal()
            for i in range(n): L[i] += h * H[k, i]
        for i in range(n): N[i] = np.random.poisson(L[i]) if L[i] > 0 else 0
        out[t] = best(N, ri, rj, rb, rs, T, off)[0]
    return out

def scan_samples(N, C, w, S, grp, unc, lumi, mult=1.0, ntoy=1000, minbins=1, minexp=0.1, maxmc=MAXMC, seed=1, maxtoy=None, floor2=0.0, Vs=None, wz=None, shape=None):
    """S: every shift that enters sigma (normalisations and shapes). The pseudo-experiments build the normalisation shifts from grp, unc and lumi; the shape
    shifts, the last rows of S, must be given again as `shape`."""
    N = np.asarray(N, np.int64); H = np.zeros((0, len(N))) if shape is None else np.ascontiguousarray(np.asarray(shape, float).reshape(-1, len(N))); S = np.atleast_2d(np.asarray(S, float)) if len(S) else np.zeros((1, len(N)))
    w = np.asarray(w, float); C = np.ascontiguousarray(C, dtype=np.float64)
    if Vs is None: Vs = C * (w ** 2)[:, None]
    if wz is None: wz = w
    ri, rj, rb, rs = regions_s(C, w, S, mult, minbins, minexp, maxmc, floor2, np.ascontiguousarray(Vs, dtype=np.float64), np.asarray(wz, float))
    if not len(ri): return None
    T, off = tables(rb, rs); lp, r = best(N, ri, rj, rb, rs, T, off); D = spread(C); fl = sqrt(floor2 * mult); q = toys_s(D, w, grp, unc, lumi, mult, ri, rj, rb, rs, T, off, ntoy, seed, fl, H); k = int((q >= lp).sum()); n = ntoy
    if maxtoy and k < 10 and maxtoy > ntoy: k += int((toys_s(D, w, grp, unc, lumi, mult, ri, rj, rb, rs, T, off, maxtoy - ntoy, seed + 1, fl, H) >= lp).sum()); n = maxtoy
    d = dict(lnp=float(lp), p_local=float(np.exp(-lp)), lo=-1, hi=-1, n=0, b=0.0, sb=0.0) if r < 0 else dict(lnp=float(lp), p_local=float(np.exp(-lp)), lo=int(ri[r]), hi=int(rj[r]), n=int(N[ri[r]:rj[r]].sum()), b=float(rb[r]), sb=float(rs[r]))
    return dict(d, p_global=max(k, 1) / n, p_global_is_limit=k == 0, ntoy=n, nregions=len(ri), trials=trials(q))

@nb.njit(cache=True)
def asimov(L, ri, rj, rb, rs):
    """Largest -ln p when the data equal their expectation L exactly."""
    c = np.zeros(len(L) + 1); b = 0.0; k = -1
    for i in range(len(L)): c[i + 1] = c[i] + L[i]
    for r in range(len(ri)):
        n = c[rj[r]] - c[ri[r]]
        if n > rb[r]:
            p = lnp(n, rb[r], rs[r]) if rb[r] > BIGN else lnp_exact(int(np.floor(n)), rb[r], rs[r])
            if p > b: b = p; k = r
    return b, k
