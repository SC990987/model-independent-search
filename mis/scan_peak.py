"""Excess finder 2: look for a narrow peak on a smooth curve fitted to the same histogram. No simulated background is used.

At each mass m a window of +-W resolutions is fitted twice with a binned Poisson likelihood:
  background only: exp(polynomial in ln x), and background + s * Gaussian(m, resolution).
The polynomial order (1..max) is the smallest one a likelihood-ratio test accepts, tested so that a real peak cannot raise it (see _order):
on the sidebands where the resolution is better than 3% (leptons, photons), on the fit with the Gaussian included elsewhere.
Local significance Z = sqrt(2 (lnL_sb - lnL_b)) for s > 0. Global p: background-only pseudo-experiments drawn from the smooth fit, without the
regions under the peaks found (see scan).

A spectrum can hold several peaks. Where the resolution is better than LISTRES = 3% (leptons, photons), the bins within 3 widths of the
strongest peak are taken out of every fit and the scan is repeated, up to MAXPEAKS times or until nothing above Z = 3 is left. (With a
broader resolution such a mask would cover most of the spectrum; there only the strongest excess is reported.) A later maximum within
2 resolutions of an earlier mask is marked as belonging to that peak (`near`): tails that the Gaussian does not describe. Peaks
closer together than two masks are reported as one structure (`lo`, `hi`).
A peak that lies BETWEEN two found peaks of one structure cannot be seen by masking, because the masks cover it (Upsilon(2S) between
Upsilon(1S) and Upsilon(3S)). It is searched for with a common fit instead (`companions`): the found peaks stay in the fit.

What kind of excess is it? The same window is fitted with other one-parameter shapes in place of the Gaussian: Gaussians 1.5, 2, 3, 4 and
6 times as wide, a shelf that ends at m and a shelf that starts at m. The best one gives the width in units of the resolution. The excess
is "narrow" if its width is at most NARROW = 2 resolutions, "broad" if wider, "edge" if a shelf fits best. Two, not one: the resolution
used is one number per object type, while the real one varies with pseudorapidity and momentum by more than that (muons: about 1% in
the barrel, 3% in the endcaps, arXiv:1804.04528). Only a narrow peak is something this finder can claim: a hump or an edge is a feature
of the spectrum that needs the comparison with simulation (finder 1).

Spectra with a resolution worse than LISTRES (every combination with a jet, a tau or missing momentum): the scan starts above the maximum
of the spectrum (bins below it are left out of every fit). Such a spectrum starts at a threshold (a Z on its mass shell plus a 30 GeV jet
cannot be lighter than about 120 GeV), rises steeply and has a maximum a few resolutions wide, which exp(polynomial) cannot describe and which
is not a particle. Until 2026-12-31 this held only above 8% resolution; with ten times more Z+jets events e+e- + jet, + b and + tau (7%) then
gave "peaks" at 127-137 GeV.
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

MAXPEAKS = 8; ZLIST = 3.0; MASKW = 3.0; NEARW = 2.0; SIDEW = 6.0; NARROW = 2.0; LISTRES = 0.03
RATIO = np.array([1.0, 1.5, 2.0, 3.0, 4.0, 6.0])

@nb.njit(cache=True)
def _prep(N, x, c, m, r, W, pmax, mask):
    """Window around m without the masked bins: counts, polynomial terms, Gaussian template, bin indices. n = 0 if the window is not usable."""
    lo, hi, P = _window(x, c, m, W, r, pmax); n = hi - lo; e0 = np.zeros(0); P0 = np.zeros((0, pmax + 1)); i0 = np.zeros(0, np.int64)
    if n < pmax + 6 or c[lo] > m * (1 - 0.5 * W * r) or c[hi - 1] < m * (1 + 0.5 * W * r): return 0, e0, P0, e0, i0
    nk = 0; below = 0; above = 0
    for i in range(n):
        if not mask[lo + i]:
            nk += 1
            if c[lo + i] < m: below += 1
            else: above += 1
    if nk < pmax + 6 or below < 3 or above < 3: return 0, e0, P0, e0, i0
    first = lo
    while mask[first]: first += 1
    last = hi - 1
    while mask[last]: last -= 1
    if c[first] > m * (1 - 0.5 * W * r) or c[last] < m * (1 + 0.5 * W * r): return 0, e0, P0, e0, i0          # kept bins must reach half the window on both sides
    D = np.empty(nk); Q = np.empty((nk, pmax + 1)); g = np.empty(nk); idx = np.empty(nk, np.int64); s = m * r; j = 0
    for i in range(n):
        if mask[lo + i]: continue
        D[j] = N[lo + i]; idx[j] = lo + i; g[j] = _phi((x[lo + i + 1] - m) / s) - _phi((x[lo + i] - m) / s)
        for q in range(pmax + 1): Q[j, q] = P[i, q]
        j += 1
    return nk, D, Q, g, idx

BUMP = 2.0          # a background curve that falls by more than e^BUMP from an inner maximum to BOTH ends of the window is a peak, not a background

@nb.njit(cache=True)
def _bump(Q, th, k):
    """Does exp(polynomial) have its maximum inside the window and fall by more than e^BUMP towards both ends? With little background under
    a peak whose tails reach the sidebands, a quadratic or higher polynomial takes the shape of the peak and nothing is left for the
    Gaussian. A window is +-8 resolutions wide; a smooth background does not rise and fall by a factor 7 within it."""
    n = Q.shape[0]; em = -1e300; im = 0; e0 = 0.0; e1 = 0.0
    for i in range(n):
        e = 0.0
        for a in range(k): e += Q[i, a] * th[a]
        if i == 0: e0 = e
        if i == n - 1: e1 = e
        if e > em: em = e; im = i
    return 0 < im < n - 1 and em - e0 > BUMP and em - e1 > BUMP

ZERO = 1.148        # 68% upper limit for zero observed events (Poisson), as in scan_region

@nb.njit(cache=True)
def _empty(D, Q, g, ns, nside):
    """Sidebands with (almost) no events, fewer than the smallest number of sideband bins required: they cannot fix a polynomial. Its level
    runs to zero, low orders do not converge, and with a quadratic term exp(polynomial) takes the shape of the peak itself, so that a peak
    of hundreds of events on no background came out with Z = 1. The background is then a constant per bin at an upper value of what the
    sidebands allow (count + its square root + the 68% limit for zero events), and only the Gaussian's size is fitted (Newton steps on one
    parameter). Same return values as _order, with one polynomial term."""
    n = len(D); b = (nside + sqrt(nside) + ZERO) / ns; tb = np.zeros(1); tb[0] = log(b); lb = _lnl(D, Q, g, 1, tb, 0.0); gs = 0.0
    for i in range(n): gs += g[i]
    s = max(D.sum() - b * n, 0.0) / max(gs, 1e-12)
    for it in range(100):
        d1 = 0.0; d2 = 0.0
        for i in range(n): mu = b + s * g[i]; d1 += g[i] * (D[i] / mu - 1); d2 -= D[i] * g[i] * g[i] / (mu * mu)
        if d2 >= 0: break
        st = -d1 / d2; s1 = max(s + st, 0.0)
        if abs(s1 - s) < 1e-9 * max(s, 1.0): s = s1; break
        s = s1
    ls = _lnl(D, Q, g, 1, tb, s)
    if ls < lb: ls = lb; s = 0.0
    return 1, lb, tb, True, ls, tb, s, True

@nb.njit(cache=True)
def _order(D, Q, g, pmax, side):
    """Number of polynomial terms k (2..pmax+1), and the background-only and background + Gaussian fits at that order.
    The order is the lowest one that no higher order beats in a likelihood-ratio test (_pick). What the test is made on decides what a
    strong peak does to it:
      side = True (resolution better than LISTRES, window of +-8 resolutions): on the sidebands alone, the bins more than about 2.8
        resolutions from the test mass. A peak at the test mass, however strong and whatever its tails, cannot raise the order and be
        absorbed by the polynomial.
      side = False (broader resolution, where a window has little or no sideband and the spectrum's own maximum is about as wide as
        the window): on the background + Gaussian fit of the whole window. A peak of the resolution is taken by the Gaussian and does not
        raise the order; a hump wider than the resolution does, and ends up in the background, where it belongs."""
    n = len(D); nk = pmax; L = np.empty(nk)
    if side:
        gm = g.max(); ns = 0
        for i in range(n):
            if g[i] <= 0.02 * gm: ns += 1
        if ns >= pmax + 6:
            Ds = np.empty(ns); Qs = np.empty((ns, Q.shape[1])); j = 0
            for i in range(n):
                if g[i] <= 0.02 * gm:
                    Ds[j] = D[i]
                    for q in range(Q.shape[1]): Qs[j, q] = Q[i, q]
                    j += 1
            if Ds.sum() < pmax + 6: return _empty(D, Q, g, ns, Ds.sum())
            for a in range(nk): l1, t1, o1 = fitb(Ds, Qs, a + 2); L[a] = l1 if o1 else -1e300
            k = _pick(L) + 2; lb, tb, ok = fitb(D, Q, k)
            while k > 2 and ok and _bump(Q, tb, k): k -= 1; lb, tb, ok = fitb(D, Q, k)
            ls, ts, sh, oks = fits(D, Q, g, k, tb, lb); return k, lb, tb, ok, ls, ts, sh, oks
    for a in range(nk):
        lb, tb, ok = fitb(D, Q, a + 2); ls, ts, sh, oks = fits(D, Q, g, a + 2, tb, lb); L[a] = ls if (ok and oks) else -1e300
    k = _pick(L) + 2; lb, tb, ok = fitb(D, Q, k); ls, ts, sh, oks = fits(D, Q, g, k, tb, lb)
    return k, lb, tb, ok, ls, ts, sh, oks

CRIT = np.array([0.0, 3.841, 5.991, 7.815, 9.488])     # chi2 95% points for 1..4 degrees of freedom

@nb.njit(cache=True)
def _pick(L):
    """Index of the lowest order that no higher order beats significantly (2 dlnL above the chi2 95% point for the number of added powers).
    Each order is compared with all higher ones, not only the next: an odd power may add nothing where the next even one adds a lot."""
    for a in range(len(L)):
        if L[a] <= -1e299: continue
        good = True
        for b in range(a + 1, len(L)):
            if L[b] > -1e299 and 2 * (L[b] - L[a]) > CRIT[b - a]: good = False; break
        if good: return a
    return 0

@nb.njit(cache=True)
def scan_one(N, x, c, masses, res, W, pmax, minn, Z, SH, SE, BG, CH, OR, mask=None):
    """Significance at every test mass. Z=0 where the window has too few events or bins (CH=-1), a fit does not converge (CH=-2, counted as
    nfailed) or the mass lies inside a masked peak (CH=-3)."""
    if mask is None: mask = np.zeros(len(N), np.bool_)
    for t in range(len(masses)):
        Z[t] = 0; CH[t] = -1; m = masses[t]; b = 0
        while b < len(c) - 1 and x[b + 1] < m: b += 1
        if mask[b]: CH[t] = -3; continue
        n, D, P, g, idx = _prep(N, x, c, m, res[t], W, pmax, mask)
        if n == 0 or D.sum() < minn: continue
        k, lb, tb, ok, ls, ts, sh, oks = _order(D, P, g, pmax, W >= SIDEW and res[t] <= LISTRES)
        if not (ok and oks): CH[t] = -2; continue
        q = 2 * (ls - lb); Z[t] = sqrt(max(q, 0.0)) if sh > 0 else 0.0; SH[t] = sh; OR[t] = k - 1; b0 = ch = 0.0; s = m * res[t]
        for i in range(n):
            e = 0.0
            for a in range(k): e += P[i, a] * ts[a]
            bb = exp(e); mu = bb + sh * g[i]; ch += (D[i] - mu) ** 2 / max(mu, 1.0)
            if abs(c[idx[i]] - m) < 1.5 * s: b0 += bb
        BG[t] = b0; CH[t] = ch / max(n - k - 1, 1); SE[t] = sh / Z[t] if Z[t] > 0 else 0.0

@nb.njit(cache=True)
def shapes(N, x, c, m, r, W, pmax, mask):
    """2 (lnL - lnL background only) for one-parameter shapes at m: Gaussians of RATIO times the resolution, then a shelf ending at m and
    a shelf starting at m. All with the polynomial order chosen for the resolution Gaussian. -1 if not fittable."""
    nr = len(RATIO); out = np.full(nr + 2, -1.0); n, D, P, g, idx = _prep(N, x, c, m, r, W, pmax, mask)
    if n == 0: return out
    k, lb, tb, ok, ls, ts, sh, oks = _order(D, P, g, pmax, W >= SIDEW and r <= LISTRES)
    if not ok: return out
    s = m * r; t = np.empty(n)
    for j in range(nr + 2):
        for i in range(n):
            a = x[idx[i]]; b = x[idx[i] + 1]
            if j < nr: t[i] = _phi((b - m) / (RATIO[j] * s)) - _phi((a - m) / (RATIO[j] * s))
            elif j == nr: t[i] = (b - a) / s * _phi((m - c[idx[i]]) / s)
            else: t[i] = (b - a) / s * _phi((c[idx[i]] - m) / s)
        ls, ts, sh, oks = fits(D, P, t, k, tb, lb)
        if oks: out[j] = 2 * (ls - lb) if sh > 0 else 0.0
    return out

@nb.njit(cache=True)
def smooth(N, x, c, masses, res, W, pmax, minn, mask):
    """Smooth background estimate for pseudo-experiments: in each bin, the background-only fit of the window centred closest to it.
    Masked bins (the peaks found) take no part in the fits and get the value of the polynomial that passes under them, so the
    pseudo-experiments contain no peak."""
    n = len(N); out = np.zeros(n); d = np.full(n, 1e9); crit = 3.841
    for t in range(len(masses)):
        lo, hi, P = _window(x, c, masses[t], W, res[t], pmax); nk = 0
        for i in range(lo, hi):
            if not mask[i]: nk += 1
        if nk < pmax + 6: continue
        D = np.empty(nk); Q = np.empty((nk, pmax + 1)); j = 0
        for i in range(lo, hi):
            if mask[i]: continue
            D[j] = N[i]
            for q in range(pmax + 1): Q[j, q] = P[i - lo, q]
            j += 1
        if D.sum() < minn: continue
        LL = np.empty(pmax)
        for a in range(pmax): l1, t1, o1 = fitb(D, Q, a + 2); LL[a] = l1 if o1 else -1e300
        k = _pick(LL) + 2; lb, tb, ok = fitb(D, Q, k)
        if not ok: continue
        for i in range(hi - lo):
            if mask[lo + i]: continue
            q = abs(log(c[lo + i] / masses[t])) / res[t]
            if q < d[lo + i]:
                e = 0.0
                for a in range(k): e += P[i, a] * tb[a]
                d[lo + i] = q; out[lo + i] = exp(min(e, 50.0))
    # under a mask: straight line in ln(counts) between the curve just below and just above it (mean of up to three bins on each side).
    # A polynomial fitted on one side only must not be continued into the mask: it can run away by orders of magnitude.
    i = 0
    while i < n:
        if not mask[i]: i += 1; continue
        b = i
        while b < n and mask[b]: b += 1
        la = 0.0; na = 0; q = i - 1
        while q >= 0 and na < 3 and not mask[q]:
            if out[q] > 0: la += log(out[q]); na += 1
            q -= 1
        lb_ = 0.0; nb_ = 0; q = b
        while q < n and nb_ < 3 and not mask[q]:
            if out[q] > 0: lb_ += log(out[q]); nb_ += 1
            q += 1
        if na > 0 and nb_ > 0:
            la /= na; lb_ /= nb_; x0 = i - 0.5 * (na + 1); x1 = b - 1 + 0.5 * (nb_ + 1)
            for q in range(i, b): out[q] = exp(la + (lb_ - la) * (q - x0) / (x1 - x0))
        elif na > 0 or nb_ > 0:
            v = exp(la / na) if na > 0 else exp(lb_ / nb_)
            for q in range(i, b): out[q] = v
        i = b
    return out

@nb.njit(cache=True)
def toymax(B, x, c, masses, res, W, pmax, minn, ntoy, seed, mask):
    np.random.seed(seed); T = len(masses); Z, SH, SE, BG, CH, OR = np.zeros(T), np.zeros(T), np.zeros(T), np.zeros(T), np.zeros(T), np.zeros(T); out = np.empty(ntoy); N = np.empty(len(B))
    for t in range(ntoy):
        for i in range(len(B)): N[i] = np.random.poisson(B[i]) if B[i] > 0 else 0
        scan_one(N, x, c, masses, res, W, pmax, minn, Z, SH, SE, BG, CH, OR, mask); out[t] = Z.max()
    return out


def spectrum_mode(N, c, r):
    """Mass at which the spectrum, averaged over +-1 resolution, is highest."""
    N = np.asarray(N, float); l = np.log(c); cs = np.concatenate([[0.0], np.cumsum(N)]); a = np.searchsorted(l, l - r); b = np.searchsorted(l, l + r, side="right")
    return float(c[int(np.argmax((cs[b] - cs[a]) / np.maximum(b - a, 1)))])

def _close_gaps(mask, mask0, c, width):
    """Unmasked bins between two masked peaks are masked too if the gap is narrower than `width` (in ln m): nothing can be fitted there, and
    a peak sitting in the gap (the middle one of three close peaks) would otherwise stay in the null spectrum."""
    idx = np.nonzero(mask & ~mask0)[0]
    for a, b in zip(idx[:-1], idx[1:]):
        if b - a > 1 and np.log(c[b] / c[a]) < width: mask[a:b] = True

def _trials(q):
    """Effective number of independent mass points, from the largest Z of each pseudo-experiment at their 90% point (see scan_region.trials)."""
    q = np.sort(np.asarray(q, float))
    if len(q) < 50: return 1.0
    z = q[int(0.9 * len(q))]; f = float((q >= z).mean()); p = 0.5 * erfc(max(z, 0.0) / sqrt(2))
    return float(max(1.0, np.log1p(-min(f, 0.999)) / np.log1p(-min(p, 0.499)))) if p > 0 else 1.0

def tail(q, top=0.1):
    """How the chance of a largest Z above z falls beyond the reach of the pseudo-experiments: [z0, p0, a] with p(z) = p0 exp(-a (z^2 - z0^2) / 2). z0 is the point with a part
    p0 = 10% of the pseudo-experiments above it, a is fitted to those (maximum likelihood) and lowered by its statistical error, and is at most 1. a = 1 is the
    asymptotic formula for a scan in one variable (Gross and Vitells, arXiv:1005.1891: expected number of upcrossings); the choice of the polynomial order makes the tail longer
    (a about 0.9). A fixed number of independent masses (_trials) made these p-values 2 to 7 times too small (docs/audit2.md, finding 3; tests/test_search_peak.py)."""
    q = np.sort(np.asarray(q, float)); k = int(top * len(q))
    if k < 5 or q[-k - 1] <= 0: return None
    z0 = float(q[-k - 1]); m = float(((q[-k:] ** 2 - z0 ** 2) / 2).mean()); return [z0, k / len(q), float(min(1 / m, 1.0) * (1 - 1 / sqrt(k)))] if m > 0 else None

def p_tail(t, z): return float(min(1.0, t[1] * np.exp(-t[2] * (z * z - t[0] ** 2) / 2)))

COMPW = 2.0         # a companion must be at least this many resolutions away from both neighbours
ZWIDE = 5.0         # smallest Z of a companion on the upper side of a peak found wider than the resolution (no second neighbour there)

def _template(x, m, r, f):
    """Peak shape per unit area in bins x: a Gaussian of relative width r and a fraction f with twice that width (dimuon resolution differs
    between barrel and endcaps, so one Gaussian is not enough for a strong peak)."""
    from scipy.special import ndtr
    a = np.diff(ndtr((x - m) / (m * r))); return (1 - f) * a + f * np.diff(ndtr((x - m) / (2 * m * r)))


def companions(N, x, peaks, mask0, resfun, W=8.0, pmax=4, zmin=ZLIST):
    """Peaks between two neighbouring found peaks whose masks touch. Common binned Poisson fit in one window: exp(polynomial) + every peak of
    the structure, each with free size, position (+-1 resolution), width (0.5-2 resolutions) and a free share of a twice as wide Gaussian,
    + one more Gaussian of the detector resolution at the test mass. Test masses: steps of half a resolution between the two neighbours, at
    least COMPW resolutions from both. Only the region between two peaks is searched: outside, the tail of the outermost peak (photon
    radiation) could not be told from a companion. One exception: a peak that came out wider than the resolution, without a
    second narrow one in its structure and without another strong excess of any kind within 20 resolutions (it would distort the fit), may be two peaks taken as one; then the masses up to 10 resolutions above it are tested too, with the higher threshold ZWIDE. Polynomial: the lowest order that no higher one beats, without companion.
    Local Z from the likelihood ratio with and without the companion; global p-value: local p times the number of masses tested (bound)."""
    from scipy.optimize import least_squares
    c = np.sqrt(x[1:] * x[:-1]); found = []; P = sorted([p for p in peaks if p["Z"] >= zmin and p["kind"] == "narrow"], key=lambda p: p["mass"]); groups = []
    for p in P:
        if groups and np.log(p["mass"] / groups[-1][-1]["mass"]) < p["mask"] + groups[-1][-1]["mask"] + 2 * MASKW * p["res"]: groups[-1].append(p)
        else: groups.append([p])
    for G in groups:
        wide1 = [p for p in G if len(G) == 1 and p["width_ratio"] > 1.0 and p["Z"] >= 2 * ZWIDE and all(q is p or q["Z"] < 2 * ZWIDE for q in peaks if abs(np.log(q["mass"] / p["mass"])) < 20 * resfun(p["mass"]))]
        if len(G) < 2 and not wide1: continue
        r0 = max(resfun(p["mass"]) for p in G); sel = (c > G[0]["mass"] * (1 - W * r0)) & (c < G[-1]["mass"] * (1 + (W + (8 if wide1 else 0)) * r0)) & ~mask0
        for p in P:                                                 # other strong peaks inside the window stay masked
            if p not in G: sel &= np.abs(np.log(c / p["mass"])) > p["mask"]
        if sel.sum() < 20: continue
        D = np.asarray(N, float)[sel]; u = np.log(c[sel]); u = 2 * (u - u[0]) / (u[-1] - u[0]) - 1; known = [(p["mass"], p["res"], max(p["signal"], 1.0)) for p in G]; base0 = np.log(max(np.median(D), 0.5))
        def dev(mu): mu = np.maximum(mu, 1e-9); return np.sign(D - mu) * np.sqrt(np.maximum(2 * (mu - D + np.where(D > 0, D * np.log(np.where(D > 0, D, 1.0) / mu), 0.0)), 0.0))
        def fit(k, pk, start=None):
            """pk: list of (mass, resolution, size, floating shape?). Returns deviance and parameters."""
            nb_ = k + 1; lo = [-50.0] * nb_; hi = [50.0] * nb_; q = [base0] + [0.0] * k
            for m, r, s, fl in pk:
                lo += [0.0] + ([m * (1 - r), 0.5 * r, 0.0] if fl else []); hi += [np.inf] + ([m * (1 + r), 2 * r, 0.6] if fl else []); q += [s] + ([m, r, 0.1] if fl else [])
            if start is not None: q = list(start) + q[len(start):]
            def mu(t):
                e = np.zeros(len(u)); a = nb_
                for j in range(nb_ - 1, -1, -1): e = e * u + t[j]
                y = np.exp(np.clip(e, -50, 50))
                for m, r, s, fl in pk:
                    y = y + t[a] * (_template(x, t[a + 1], t[a + 2], t[a + 3]) if fl else _template(x, m, r, 0.0))[sel]; a += 4 if fl else 1
                return y
            z = least_squares(lambda t: dev(mu(t)), np.clip(q, np.array(lo) + 1e-12, np.array(hi) - 1e-12), bounds=(lo, hi), x_scale=np.maximum(np.abs(q), 1e-2), max_nfev=400); return 2 * z.cost, z.x, mu(z.x)
        while True:
            pk = [(m, r, s, True) for m, r, s in known]; F = [fit(k, pk) for k in range(1, pmax + 1)]; k = _pick(np.array([-f[0] / 2 for f in F])) + 1; d0, t0, mu0 = F[k - 1]; best = None; ntest = 0
            ms = sorted(m for m, _, _ in known)
            rng = [(a, b * (1 - COMPW * resfun(b)), zmin) for a, b in zip(ms[:-1], ms[1:])]
            if wide1: rng.append((float(t0[k + 1 + 4 * [v[0] for v in known].index(ms[-1]) + 1]), wide1[-1]["mass"] * (1 + 10 * r0), ZWIDE))          # also above a companion found there
            for a, b, zc in rng:
                m = a * (1 + COMPW * resfun(a))
                while m < b:
                    r = resfun(m); s0 = max(float((D - mu0)[np.abs(np.log(c[sel] / m)) < 1.5 * r].sum()), 1.0); d1, t1, mu1 = fit(k, pk + [(m, r, s0, False)], t0); ntest += 1; q = max(d0 - d1, 0.0)
                    if q > zc * zc and (best is None or q > best[0]): best = (q, m, r, float(t1[-1]), mu1)
                    m *= 1 + 0.5 * r
            if best is None or len(found) >= MAXPEAKS: break
            q, m, r, s, mu1 = best; z = sqrt(q); near = np.abs(c[sel] - m) < 1.5 * m * r; b = float((mu1 - s * _template(x, m, r, 0.0)[sel])[near].sum())
            found.append(dict(mass=float(m), Z=z, kind="narrow", width_ratio=1.0, near=None, res=float(r), mask=float(MASKW * r), signal=s, signal_err=s / z, bkg_in_peak=b, chi2ndf=float((((D - mu1) ** 2) / np.maximum(mu1, 1.0)).sum() / max(len(D) - len(t0) - 1, 1)), order=int(k), shapes=[],
                              companion_of=[float(v) for v in sorted(ms, key=lambda v: abs(v - m))[:2]], p_global=float(min(1.0, 0.5 * erfc(z / sqrt(2)) * ntest)), p_global_is_limit=False))
            known.append((m, r, s))
    return found

DSPLIT = 25.0       # the narrow peaks must describe the region better than the labelled shapes by this much in 2 lnL, per narrow peak
SMALL = 0.05        # a further narrow peak must hold at least this share of the largest one (smaller ones cannot be told from its radiative tail)

def resolve(N, x, peaks, mask0, resfun, W=8.0, pmax=4, zmin=ZLIST):
    """A strong excess called "edge" or "broad" may be a narrow peak with close neighbours: it is classified while the neighbours are still in the spectrum, and the events of
    Upsilon(2S) and (3S) on one side of Upsilon(1S) look like a step (until 2027-01-02 this hid one of the three states in half of the random draws). Here the whole region is fitted again with all
    its excesses at once, in two ways, each with exp(polynomial):
      A  every excess with the shape it was given: narrow peak, wide Gaussian (2 to 8 resolutions), shelf ending or starting at m; positions free; if all are narrow, one
         wide Gaussian in addition (a hump that the background curve has swallowed);
      B  narrow peaks only. Narrow peaks have free size and position, and one width scale (0.5-2 resolutions) and one share of a twice as wide Gaussian for all of them (the same objects, so the
         same relative resolution); the same in A. Peaks are added one at a time where most events are missing, as long as each improves 2 lnL by more than DSPLIT and holds at least SMALL of the largest one.
    The polynomial of A may have any order up to pmax, that of B only 1 or 2. B is taken only if it still describes the region better than A by more than DSPLIT per narrow peak. A real edge or hump stays what it is: shape A has fewer parameters and fits it.
    The excess then becomes narrow at the position of the nearest peak of B, and peaks of B that were not in the list are added.
    Groups with a strong narrow peak (Z >= 2 ZWIDE) are tested too: the curve may have swallowed its neighbours, or it may be two peaks taken as one (Upsilon(1S) and (2S)). Changes `peaks` in place; returns the number of regions changed."""
    from scipy.optimize import least_squares
    from scipy.special import ndtr
    c = np.sqrt(x[1:] * x[:-1]); N = np.asarray(N, float); P = sorted([p for p in peaks if p["Z"] >= zmin and p["kind"] in ("narrow", "edge", "broad")], key=lambda p: p["mass"]); groups = []; changed = 0
    for p in P:
        if groups and np.log(p["mass"] / groups[-1][-1]["mass"]) < p["mask"] + groups[-1][-1]["mask"] + 2 * MASKW * p["res"]: groups[-1].append(p)
        else: groups.append([p])
    for G in groups:
        # tested: groups with a strong excess that is not narrow, and groups with a strong narrow peak, whose neighbours the curve may have swallowed. bad: excesses that get a new
        # position and shape if B is taken; also narrow peaks that came out wider than the resolution (Upsilon(1S) and (2S) taken as one)
        real = lambda p: p["kind"] == "narrow" and p["near"] is None; odd = [p for p in G if p["kind"] != "narrow" and p["Z"] >= ZWIDE]; nreal = sum(map(real, G)); bad = odd + [p for p in G if real(p) and p["width_ratio"] > 1.0 and p["Z"] >= 2 * ZWIDE]
        if not odd and not any(real(p) and p["Z"] >= 2 * ZWIDE for p in G): continue
        r0 = max(resfun(p["mass"]) for p in G); a0, a1 = G[0]["mass"] * (1 - W * r0), G[-1]["mass"] * (1 + W * r0); sel = (c > a0) & (c < a1) & ~mask0
        for p in P:
            if all(p is not q for q in G): sel &= np.abs(np.log(c / p["mass"])) > p["mask"]
        if sel.sum() < 20: continue
        D = N[sel]; u = np.log(c[sel]); u = 2 * (u - u[0]) / (u[-1] - u[0]) - 1; base0 = np.log(max(np.median(D), 0.5)); cs = c[sel]; dx = np.diff(x)[sel]; lg = np.where(D > 0, D * np.log(np.where(D > 0, D, 1.0)), 0.0)
        def dev(mu): mu = np.maximum(mu, 1e-9); return np.sign(D - mu) * np.sqrt(np.maximum(2 * (mu - D + lg - D * np.log(mu)), 0.0))
        def fit(k, q, lo, hi, signal):
            """k: polynomial order; q, lo, hi: start values and limits of the parameters of signal(t)."""
            s0 = np.array([base0] + [0.0] * k + list(q), float); lo = np.array([-50.0] * (k + 1) + list(lo), float); hi = np.array([50.0] * (k + 1) + list(hi), float); d = 1e-9 * np.maximum(np.abs(s0), 1e-3)
            def mu(t):
                e = np.zeros(len(u))
                for j in range(k, -1, -1): e = e * u + t[j]
                return np.exp(np.clip(e, -50, 50)) + signal(t[k + 1:])
            z = least_squares(lambda t: dev(mu(t)), np.clip(s0, lo + d, hi - d), bounds=(lo, hi), x_scale=np.maximum(np.abs(s0), 1e-2), max_nfev=400); return 2 * z.cost, z.x, mu(z.x)
        def order(q, lo, hi, signal):
            F = [fit(k, q, lo, hi, signal) for k in range(1, pmax + 1)]; k = _pick(np.array([-f[0] / 2 for f in F])) + 1; return k, F[k - 1]
        # A: as labelled. Parameters 0 and 1: width scale and tail share of the narrow peaks, as in B
        qa, la, ha, fa = [1.0, 0.1], [0.5, 0.0], [2.0, 0.6], []
        for p in G:
            m, r, s = p["mass"], p["res"], max(p["signal"], 1.0); j = int(np.argmax(p["shapes"])) if p["shapes"] else 0; w = 2 * r; i = len(qa)
            if p["kind"] == "narrow": qa += [s, m]; la += [0.0, m * (1 - w)]; ha += [np.inf, m * (1 + w)]; fa.append(lambda t, i=i: t[i] * _template(x, t[i + 1], t[0] * resfun(t[i + 1]), t[1])[sel])
            elif p["kind"] == "broad": R = max(p["width_ratio"], 2.1); qa += [s, m, R * r]; la += [0.0, m * (1 - R * r), 2 * r]; ha += [np.inf, m * (1 + R * r), 8 * r]; fa.append(lambda t, i=i: t[i] * _template(x, t[i + 1], t[i + 2], 0.0)[sel])
            else: sg = 1.0 if j == len(RATIO) else -1.0; qa += [s / 3, m, r]; la += [0.0, m * (1 - w), 0.5 * r]; ha += [np.inf, m * (1 + w), 2 * r]; fa.append(lambda t, i=i, sg=sg: t[i] * dx / (t[i + 1] * t[i + 2]) * ndtr(sg * (t[i + 1] - cs) / (t[i + 1] * t[i + 2])))
        ka, (da, ta, _) = order(qa, la, ha, lambda t: sum(f(t) for f in fa))
        # B: narrow peaks only. The background order (1 or 2) is chosen on the bins outside the excesses, as in _order, so that the polynomial cannot imitate a peak
        out = np.ones(len(D), bool); Q = np.stack([u ** q for q in range(3)], 1)
        for p in G: out &= np.abs(np.log(cs / p["mass"])) > p["mask"]
        if out.sum() < 5: continue
        F = [fitb(D[out], Q[out], a + 2) for a in range(2 if out.sum() >= 8 else 1)]; kb = _pick(np.array([f[0] if f[2] else -1e300 for f in F])) + 1; mub = np.exp(np.clip(Q[:, :kb + 1] @ F[kb - 1][1][:kb + 1], -50, 50))
        def peaksfit(pos):
            f = lambda t: sum(t[2 + 2 * i] * _template(x, t[3 + 2 * i], t[0] * resfun(t[3 + 2 * i]), t[1]) for i in range(len(pos)))[sel]
            q = [1.0, 0.1] + [v for m, s in pos for v in (s, m)]; lo = [0.5, 0.0] + [v for m, s in pos for v in (0.0, m * (1 - 1.5 * resfun(m)))]; hi = [2.0, 0.6] + [v for m, s in pos for v in (np.inf, m * (1 + 1.5 * resfun(m)))]
            return fit(kb, q, lo, hi, f)
        pos = []; db = dev(mub) @ dev(mub); tb = None; free = lambda t: [(float(t[kb + 4 + 2 * i]), max(float(t[kb + 3 + 2 * i]), 1.0)) for i in range((len(t) - kb - 3) // 2)]
        while len(pos) < len(G) + 3:
            best = None; m = a0 * (1 + 2 * r0)                       # where is most missing? matched filter on the differences, then the full fit with a peak there
            while m < a1 * (1 - 2 * r0):
                r = resfun(m)
                if all(abs(np.log(m / v[0])) > COMPW * r for v in pos): g = _template(x, m, r, 0.0)[sel]; v = np.maximum(mub, 1.0); w = float((g * g / v).sum()); z = float((g * (D - mub) / v).sum()) / sqrt(max(w, 1e-12)); best = (z, m, z / sqrt(max(w, 1e-12))) if best is None or z > best[0] else best
                m *= 1 + 0.25 * r
            if best is None or best[0] <= 0: break
            d2, t2, mu2 = peaksfit(pos + [(best[1], max(best[2], 1.0))]); new = free(t2)
            if db - d2 < DSPLIT or new[-1][1] < SMALL * max(s for _, s in new): break
            pos, db, tb, mub = new, d2, t2, mu2
        while len(pos) > 1:                                         # a peak that became useless when later ones were added is taken out
            T = [peaksfit(pos[:i] + pos[i + 1:]) for i in range(len(pos))]; i = min(range(len(pos)), key=lambda i: T[i][0])
            if T[i][0] - db >= DSPLIT: break
            db, tb, mub = T[i]; pos = free(tb)
        if not pos or (not odd and len(pos) <= nreal): continue
        if not odd:                                                 # the curve of A may also have swallowed a hump: A gets one wide Gaussian at the centre of the peaks that only B has
            add = [v for v in pos if all(abs(np.log(v[0] / p["mass"])) > COMPW * r0 for p in G if real(p))] or pos; m = sum(a * b for a, b in add) / sum(b for _, b in add); i = len(qa)
            da = min(da, order(qa + [sum(b for _, b in add), m, 3 * r0], la + [0.0, m * (1 - 4 * r0), 2 * r0], ha + [np.inf, m * (1 + 4 * r0), 8 * r0], lambda t: sum(f(t) for f in fa) + t[i] * _template(x, t[i + 1], t[i + 2], 0.0)[sel])[1][0])
        if da - db < DSPLIT * max(len(pos) - nreal, 1): continue
        changed += 1; w, f = float(tb[kb + 1]), float(tb[kb + 2]); left = list(range(len(pos))); chi = float(((D - mub) ** 2 / np.maximum(mub, 1.0)).sum() / max(len(D) - len(tb), 1))
        def entry(i):
            """Peak i of B: significance from the same fit without it; global p-value: local p times the number of masses in the region (bound)."""
            m, s = pos[i]; rest = pos[:i] + pos[i + 1:]; z = sqrt(max((peaksfit(rest)[0] if rest else float(dev(np.exp(np.clip(Q[:, :kb + 1] @ F[kb - 1][1][:kb + 1], -50, 50))) ** 2 @ np.ones(len(D)))) - db, 0.0)); r = resfun(m); nt = int(np.log(a1 / a0) / (0.5 * r)) + 1
            b = float(np.maximum(mub - s * _template(x, m, w * r, f)[sel], 0.0)[np.abs(cs - m) < 1.5 * m * r].sum())
            return dict(mass=m, Z=z, kind="narrow", width_ratio=w, near=None, res=float(r), mask=float(MASKW * r), signal=s, signal_err=s / max(z, 1e-9), bkg_in_peak=b, chi2ndf=chi, order=int(kb), p_global=float(min(1.0, 0.5 * erfc(z / sqrt(2)) * nt)), p_global_is_limit=False, resolved=True, dlnl=float(da - db))
        for p in sorted(G, key=lambda p: -p["Z"]):                 # every excess of the list gets the nearest peak of B; narrow ones that were not in question stay as they were found
            j = min(left, key=lambda i: abs(np.log(pos[i][0] / p["mass"])), default=None); close = j is not None and abs(np.log(pos[j][0] / p["mass"])) < 2 * p["res"]
            if real(p) and all(p is not q for q in bad): left = [i for i in left if not (close and i == j)]
        for p in sorted(bad, key=lambda p: -p["Z"]):
            j = min(left, key=lambda i: abs(np.log(pos[i][0] / p["mass"])), default=None)
            if j is not None: left.remove(j); p.update(entry(j), shape_before=p["kind"], Z_before=p["Z"])
        for i in left: peaks.append(dict(entry(i), shapes=[], shape_before=None))
    return changed

def scan(N, edges, resfun, ntoy=200, W=8.0, pmax=4, minn=30, step=0.5, seed=1, maxtoy=None, maxpeaks=MAXPEAKS):
    """Scan one mass histogram (counts N, bin edges). resfun(m) = relative peak width. Returns None if nothing can be fitted.
    The top-level entries describe the strongest excess; "peaks" lists every excess with Z > 3 in the order found."""
    N = np.asarray(N, float); x = np.asarray(edges, float); c = np.sqrt(x[1:] * x[:-1]); nz = np.nonzero(N)[0]
    if len(nz) < 8 or N.sum() < minn: return None
    mask = np.zeros(len(N), np.bool_); wide = W >= SIDEW and resfun(c[len(c) // 2]) <= LISTRES; start = c[nz[0]]
    if not wide:                                         # resolution worse than LISTRES: falling side only
        mode = spectrum_mode(N, c, resfun(c[len(c) // 2])); mask |= c < mode * (1 + resfun(mode)); start = mode * (1 + resfun(mode))
        if (~mask).sum() < 8 or N[~mask].sum() < minn: return None
    mask0 = mask.copy(); ms = []; m = start
    while m < c[nz[-1]]: ms.append(m); m *= 1 + step * resfun(m)
    if not ms: return None
    ms = np.array(ms); r = np.array([resfun(v) for v in ms]); T = len(ms); A = [np.zeros(T) for _ in range(6)]
    scan_one(N, x, c, ms, r, W, pmax, minn, *A, mask); Z, SH, SE, BG, CH, OR = A
    if not (CH >= 0).any(): return None
    Z0 = Z.copy(); CH0 = CH.copy(); peaks = []; nr = len(RATIO); maskn = mask.copy()
    lists = wide and float(r.max()) <= LISTRES
    for it in range(maxpeaks if lists else 1):
        i = int(np.argmax(Z))
        if it and Z[i] < ZLIST: break
        sh = shapes(N, x, c, ms[i], r[i], W, pmax, mask); b = int(np.argmax(sh)); ratio = float(RATIO[b]) if b < nr else 0.0
        kind = "none" if sh.max() <= 0 else "edge" if b >= nr else "narrow" if ratio <= NARROW else "broad"; mw = MASKW * r[i] * min(max(ratio, 1.0), NARROW)
        near = next((p["mass"] for p in peaks if abs(np.log(ms[i] / p["mass"])) < p["mask"] + NEARW * max(r[i], p["res"])), None)
        peaks.append(dict(mass=float(ms[i]), Z=float(Z[i]), kind=kind, width_ratio=ratio, near=near, res=float(r[i]), mask=float(mw), signal=float(SH[i]), signal_err=float(SE[i]), bkg_in_peak=float(BG[i]), chi2ndf=float(CH[i]), order=int(OR[i]), shapes=[float(v) for v in sh]))
        if Z[i] < ZLIST or not lists: break
        mask |= np.abs(np.log(c / ms[i])) < mw; _close_gaps(mask, mask0, c, 2 * MASKW * r[i]); maskn |= mask | (np.abs(np.log(c / ms[i])) < mw * (1 + NEARW / MASKW)); scan_one(N, x, c, ms, r, W, pmax, minn, Z, SH, SE, BG, CH, OR, mask)
    # the null hypothesis: the smooth curve under the peaks found. Its pseudo-experiments give the chance of a maximum this large anywhere.
    # (Broad resolution: nothing is masked, the curve follows the data, and a real peak makes its own p-value larger: conservative.)
    # For this curve the masks are widened by NEARW resolutions: the tails of a strong peak reach beyond its mask, and a curve that follows them
    # on both sides and runs straight in between has a plateau that pseudo-experiments would find as a peak.
    # Under the widened masks the curve is only a straight bridge. Beside a very strong peak it has a corner at each end of the bridge (the tails rise up to it), which pseudo-experiments find
    # with many sigma (e+e- with 5.6 million events: 28 sigma at 76 GeV, so that every weaker excess had global p = 1; until 2027-01-02). Nothing is known about the background there, so the
    # pseudo-experiments leave the bridges out. The masses lost are made up for: with `share` = masses tested in the data / masses tested in the pseudo-experiments, p -> 1 - (1 - p)^share (independent
    # masses are equally dense in ln m), from `share` times as many pseudo-experiments (at most 5 times), so that the smallest possible p-value stays the same.
    B = smooth(N, x, c, ms, r, W, pmax, minn, maskn); B[mask0] = 0.0; share = 1.0; maskt = mask0
    if (maskn & ~mask0).any():
        A = [np.zeros(T) for _ in range(6)]; scan_one(B, x, c, ms, r, W, pmax, minn, *A, maskn); left = int((A[4] >= 0).sum())
        if left: share = max(1.0, int((CH0 >= 0).sum()) / left); maskt = maskn
        else: B[:] = 0.0                                  # nothing left outside the bridges: treated as "no smooth curve" below
    more = min(share, 5.0); n = int(np.ceil(ntoy * more)); q = toymax(B, x, c, ms, r, W, pmax, minn, n, seed, maskt); full = int(np.ceil((maxtoy or 0) * more))
    if full > n and int((q >= peaks[0]["Z"]).sum()) < 5: q = np.concatenate([q, toymax(B, x, c, ms, r, W, pmax, minn, full - n, seed + 1, maskt)]); n = full
    nonull = B[~mask0].sum() <= 0                         # no smooth curve could be fitted: no statement
    for p in peaks:
        k = int((q >= p["Z"]).sum()); p["p_global"] = (k + 1) / (n + 1) if k == 0 else k / n; p["p_global_is_limit"] = k == 0
        if share > 1: p["p_global"] = float(1 - (1 - p["p_global"]) ** share)
        # no background left outside the peaks: pseudo-experiments from an empty curve say nothing. Then: local p-value times the number of masses tested (an upper bound).
        if nonull: p["p_global"] = float(min(1.0, 0.5 * erfc(p["Z"] / sqrt(2)) * max(int((CH0 >= 0).sum()), 1))); p["p_global_is_limit"] = False
        j = int(np.argmin(np.abs(c - p["mass"]))); a = b = j                 # extent of the masked structure this peak belongs to
        while a > 0 and mask[a - 1] and not mask0[a - 1]: a -= 1
        while b < len(c) - 1 and mask[b + 1]: b += 1
        p["lo"], p["hi"] = (float(x[a]), float(x[b + 1])) if mask[j] else (p["mass"], p["mass"])
    if lists:                                             # strong "edges" and "broad" excesses that are narrow peaks with close neighbours
        old = len(peaks); resolve(N, x, peaks, mask0, resfun, W, pmax)
        for p in peaks[old:]: q0 = min(peaks[:old], key=lambda v: abs(v["mass"] - p["mass"])); p["lo"], p["hi"] = q0["lo"], q0["hi"]
    if lists and len(peaks) > 1:                          # peaks hidden between two others: common fit
        for p in companions(N, x, peaks, mask0, resfun, W, pmax): q0 = min(peaks, key=lambda v: abs(v["mass"] - p["mass"])); p["lo"], p["hi"] = q0["lo"], q0["hi"]; peaks.append(p)
    p = peaks[0]; tl = tail(q)
    if tl: tl[1] *= share
    return dict(mass=p["mass"], Z_local=p["Z"], p_local=float(0.5 * erfc(p["Z"] / sqrt(2))), signal=p["signal"], signal_err=p["signal_err"], bkg_in_peak=p["bkg_in_peak"], chi2ndf=p["chi2ndf"], order=p["order"], kind=p["kind"], width_ratio=p["width_ratio"],
                p_global=p["p_global"], p_global_is_limit=p["p_global_is_limit"], ntoy=n, trials=_trials(q) * share, tail=tl, share=share, ntested=int((CH0 >= 0).sum()), nfailed=int((CH0 == -2).sum()), peaks=peaks, profile=(ms, Z0), smooth=B)
