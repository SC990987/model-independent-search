"""Excess finder 2: look for a narrow peak on a smooth curve fitted to the same histogram. No simulated background is used.

At each mass m a window of +-W resolutions is fitted twice with a binned Poisson likelihood:
  background only: exp(polynomial in ln x), and background + s * Gaussian(m, resolution).
The polynomial order is the smallest one that a likelihood-ratio test does not reject (chosen on the background-only fit, 1..max).
Local significance Z = sqrt(2 (lnL_sb - lnL_b)) for s > 0. Global p: background-only pseudo-experiments drawn from the smooth fit.
"""
import numpy as np, numba as nb
from math import exp, log, sqrt, erfc, lgamma

@nb.njit(cache=True)
def _solve(A, b):
    """Gaussian elimination with pivoting for the small Newton systems; returns ok flag and solution."""
    n = len(b); A = A.copy(); x = b.copy()
    for i in range(n):
        p = i
        for r in range(i + 1, n):
            if abs(A[r, i]) > abs(A[p, i]): p = r
        if abs(A[p, i]) < 1e-14: return False, x
        if p != i:
            for c in range(n): t = A[i, c]; A[i, c] = A[p, c]; A[p, c] = t
            t = x[i]; x[i] = x[p]; x[p] = t
        for r in range(i + 1, n):
            f = A[r, i] / A[i, i]
            for c in range(i, n): A[r, c] -= f * A[i, c]
            x[r] -= f * x[i]
    for i in range(n - 1, -1, -1):
        for c in range(i + 1, n): x[i] -= A[i, c] * x[c]
        x[i] /= A[i, i]
    return True, x

@nb.njit(cache=True)
def _lnl(N, P, g, k, th, s):
    l = 0.0
    for i in range(len(N)):
        e = 0.0
        for a in range(k): e += P[i, a] * th[a]
        mu = exp(min(e, 50.0)) + s * g[i]
        if mu <= 0: return -1e300
        l += (N[i] * log(mu) if N[i] > 0 else 0.0) - mu
    return l

@nb.njit(cache=True)
def _climb(N, P, g, k, th0, s0, withs):
    """Fisher scoring with step halving from one starting point: every accepted step raises the likelihood, and the fit counts as converged
    only when the expected further gain in lnL is below 1e-6. Returns (lnL, theta, s, converged). s is kept >= 0."""
    n = len(N); m = k + (1 if withs else 0); th = th0.copy(); s = s0 if withs else 0.0; l = _lnl(N, P, g, k, th, s); t1 = th.copy(); J = np.zeros(m)
    for it in range(200):
        G = np.zeros(m); F = np.zeros((m, m))
        for i in range(n):
            e = 0.0
            for a in range(k): e += P[i, a] * th[a]
            b = exp(min(e, 50.0)); mu = b + s * g[i]
            if mu <= 0: return l, th, s, False
            for a in range(k): J[a] = b * P[i, a]
            if withs: J[k] = g[i]
            r = N[i] / mu - 1
            for a in range(m):
                G[a] += r * J[a]
                for c in range(a, m): F[a, c] += J[a] * J[c] / mu
        if withs and s <= 0 and G[k] <= 0: return l, th, 0.0, True            # no positive signal from here: same as background only
        for a in range(m):
            for c in range(a): F[a, c] = F[c, a]
            F[a, a] *= 1 + 1e-9
        ok, st = _solve(F, G)
        if not ok: return l, th, s, False
        gain = 0.0
        for a in range(m): gain += 0.5 * G[a] * st[a]
        if gain < 1e-6: return l, th, s, True
        f = 1.0; done = False
        for h in range(40):
            for a in range(k): t1[a] = th[a] + f * st[a]
            s1 = max(s + f * st[k], 0.0) if withs else 0.0; l1 = _lnl(N, P, g, k, t1, s1)
            if l1 > l: done = True; break
            f *= 0.5
        if not done: return l, th, s, gain < 1e-3                             # rounding limit reached
        for a in range(k): th[a] = t1[a]
        s = s1; l = l1
    return l, th, s, False

@nb.njit(cache=True)
def _start(N, P, k, skip):
    """Weighted straight least squares on ln(N + 0.5), leaving out the bins marked in skip: starting point close to the maximum."""
    A = np.zeros((k, k)); y = np.zeros(k); used = 0
    for i in range(len(N)):
        if skip[i]: continue
        w = N[i] + 0.5; used += 1
        for a in range(k):
            y[a] += w * P[i, a] * log(w)
            for c in range(k): A[a, c] += w * P[i, a] * P[i, c]
    if used < k + 2: return False, y
    return _solve(A, y)

@nb.njit(cache=True)
def fitb(N, P, k):
    """Background only, exp(polynomial). This likelihood has a single maximum."""
    g = np.zeros(len(N)); no = np.zeros(len(N), np.bool_); ok, th = _start(N, P, k, no)
    if not ok: th = np.zeros(k); th[0] = log(max(N.sum() / len(N), 1e-3))
    l, th, _, c = _climb(N, P, g, k, th, 0.0, False); return l, th, c

@nb.njit(cache=True)
def fits(N, P, g, k, tb, lb):
    """Background + s * g with s >= 0. This likelihood can have several maxima, so it is climbed from two starting points: the background-only
    result, and a background taken from the bins outside the peak. The better maximum is returned; it is never below the background-only one."""
    n = len(N); gm = g.max(); skip = np.zeros(n, np.bool_)
    for i in range(n): skip[i] = g[i] > 0.02 * gm
    s0 = 0.0
    l, th, s, c = _climb(N, P, g, k, tb, 0.0, True); ok, t2 = _start(N, P, k, skip)
    if ok:
        for i in range(n):
            if skip[i]:
                e = 0.0
                for a in range(k): e += P[i, a] * t2[a]
                s0 += N[i] - exp(min(e, 50.0))
        if s0 > 0:
            l2, t2, s2, c2 = _climb(N, P, g, k, t2, s0, True)
            if l2 > l or not c: l, th, s, c = l2, t2, s2, c2
    if l < lb: l, th, s = lb, tb.copy(), 0.0
    return l, th, s, c

@nb.njit(cache=True)
def _window(x, c, m, W, res, pmax):
    """Bins within +-W resolutions of m, with orthogonal-ish polynomials in ln x scaled to [-1, 1]."""
    lo = 0
    while lo < len(c) and c[lo] < m * (1 - W * res): lo += 1
    hi = lo
    while hi < len(c) and c[hi] < m * (1 + W * res): hi += 1
    n = hi - lo; P = np.ones((n, pmax + 1))
    if n > 1:
        a, b = log(c[lo]), log(c[hi - 1])
        for i in range(n):
            u = 2 * (log(c[lo + i]) - a) / (b - a) - 1
            for q in range(1, pmax + 1): P[i, q] = u ** q
    return lo, hi, P

@nb.njit(cache=True)
def _phi(z): return 0.5 * erfc(-z / sqrt(2.0))

@nb.njit(cache=True)
def scan_one(N, x, c, masses, res, W, pmax, minn, Z, SH, SE, BG, CH, OR):
    """Significance at every test mass. Z=0 where the window has too few events or bins (CH=-1) or a fit does not converge (CH=-2, counted as nfailed)."""
    crit = np.array([3.841, 3.841, 3.841, 3.841, 3.841])   # chi2(1) 95% point: add a power only if the data demand it
    for t in range(len(masses)):
        Z[t] = 0; CH[t] = -1; m = masses[t]; lo, hi, P = _window(x, c, m, W, res[t], pmax); n = hi - lo
        if n < pmax + 6 or c[lo] > m * (1 - 0.5 * W * res[t]) or c[hi - 1] < m * (1 + 0.5 * W * res[t]): continue
        D = N[lo:hi]; tot = D.sum()
        if tot < minn: continue
        w = x[lo + 1:hi + 1] - x[lo:hi]; g = np.empty(n); s = m * res[t]
        for i in range(n): g[i] = _phi((x[lo + i + 1] - m) / s) - _phi((x[lo + i] - m) / s)
        lb, tb, ok = fitb(D, P, 2); k = 2
        while k <= pmax:
            l2, tb2, ok2 = fitb(D, P, k + 1)
            if ok2 and 2 * (l2 - lb) > crit[k - 2]: lb, tb, ok = l2, tb2, ok2; k += 1
            else: break
        ls, ts, sh, oks = fits(D, P, g, k, tb, lb)
        if not (ok and oks): CH[t] = -2; continue
        q = 2 * (ls - lb); Z[t] = sqrt(max(q, 0.0)) if sh > 0 else 0.0; SH[t] = sh; OR[t] = k - 1; b0 = ch = 0.0
        for i in range(n):
            e = 0.0
            for a in range(k): e += P[i, a] * ts[a]
            b = exp(e); mu = b + sh * g[i]; ch += (D[i] - mu) ** 2 / max(mu, 1.0)
            if abs(c[lo + i] - m) < 1.5 * s: b0 += b
        BG[t] = b0; CH[t] = ch / max(n - k - 1, 1); SE[t] = sh / Z[t] if Z[t] > 0 else 0.0

@nb.njit(cache=True)
def smooth(N, x, c, masses, res, W, pmax, minn):
    """Smooth background estimate for pseudo-experiments: in each bin, the background-only fit of the window centred closest to it."""
    n = len(N); out = np.zeros(n); d = np.full(n, 1e9); crit = 3.841
    for t in range(len(masses)):
        lo, hi, P = _window(x, c, masses[t], W, res[t], pmax)
        if hi - lo < pmax + 6: continue
        D = N[lo:hi]; tot = D.sum()
        if tot < minn: continue
        lb, tb, ok = fitb(D, P, 2); k = 2
        while k <= pmax:
            l2, tb2, ok2 = fitb(D, P, k + 1)
            if ok2 and 2 * (l2 - lb) > crit: lb, tb, ok = l2, tb2, ok2; k += 1
            else: break
        if not ok: continue
        for i in range(hi - lo):
            q = abs(log(c[lo + i] / masses[t])) / res[t]
            if q < d[lo + i]:
                e = 0.0
                for a in range(k): e += P[i, a] * tb[a]
                d[lo + i] = q; out[lo + i] = exp(e)
    return out

@nb.njit(cache=True)
def toymax(B, x, c, masses, res, W, pmax, minn, ntoy, seed):
    np.random.seed(seed); T = len(masses); Z, SH, SE, BG, CH, OR = np.zeros(T), np.zeros(T), np.zeros(T), np.zeros(T), np.zeros(T), np.zeros(T); out = np.empty(ntoy); N = np.empty(len(B))
    for t in range(ntoy):
        for i in range(len(B)): N[i] = np.random.poisson(B[i]) if B[i] > 0 else 0
        scan_one(N, x, c, masses, res, W, pmax, minn, Z, SH, SE, BG, CH, OR); out[t] = Z.max()
    return out

def scan(N, edges, resfun, ntoy=200, W=8.0, pmax=4, minn=30, step=0.5, seed=1, maxtoy=None):
    """Scan one mass histogram (counts N, bin edges). resfun(m) = relative peak width. Returns None if nothing can be fitted."""
    N = np.asarray(N, float); x = np.asarray(edges, float); c = np.sqrt(x[1:] * x[:-1]); nz = np.nonzero(N)[0]
    if len(nz) < 8 or N.sum() < minn: return None
    ms = []; m = c[nz[0]]
    while m < c[nz[-1]]: ms.append(m); m *= 1 + step * resfun(m)
    ms = np.array(ms); r = np.array([resfun(v) for v in ms]); T = len(ms); A = [np.zeros(T) for _ in range(6)]
    scan_one(N, x, c, ms, r, W, pmax, minn, *A); Z, SH, SE, BG, CH, OR = A
    if not (CH >= 0).any(): return None
    i = int(np.argmax(Z)); B = smooth(N, x, c, ms, r, W, pmax, minn); q = toymax(B, x, c, ms, r, W, pmax, minn, ntoy, seed); k = int((q >= Z[i]).sum()); n = ntoy
    if maxtoy and k < 5 and maxtoy > ntoy: q2 = toymax(B, x, c, ms, r, W, pmax, minn, maxtoy - ntoy, seed + 1); k += int((q2 >= Z[i]).sum()); n = maxtoy
    return dict(mass=float(ms[i]), Z_local=float(Z[i]), p_local=float(0.5 * erfc(Z[i] / sqrt(2))), signal=float(SH[i]), signal_err=float(SE[i]), bkg_in_peak=float(BG[i]), chi2ndf=float(CH[i]), order=int(OR[i]),
                p_global=(k + 1) / (n + 1) if k == 0 else k / n, p_global_is_limit=k == 0, ntoy=n, ntested=int((CH >= 0).sum()), nfailed=int((CH == -2).sum()), profile=(ms, Z), smooth=B)
