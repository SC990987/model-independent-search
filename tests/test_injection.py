"""Inject peaks of known size on smooth spectra and check the significance both finders recover; compare the region scan with pyBumpHunter.
Expected significance: Asimov sqrt(2((s+b)ln(1+s/b)-s)) with s, b in the 1.5-sigma window for the region scan (background known);
median of the peak finder is compared with the Asimov likelihood ratio of the same fit (background floating)."""
import sys, json, time, numpy as np; sys.path.insert(0, ".")
from scipy import stats
from mis import scan_region as R, scan_peak as P
part = sys.argv[1]; rng = np.random.default_rng(7); e = np.exp(np.arange(np.log(50), np.log(500), 0.01)); c = np.sqrt(e[1:] * e[:-1]); res = 0.015
g = lambda m: np.diff(stats.norm.cdf(e, m, res * m)); out = []
za = lambda s, b: np.sqrt(2 * ((s + b) * np.log(1 + s / b) - s))
if part in ("peak", "region"):
    for tot in (3e3, 1e5):
        B = np.exp(-c / 60) * np.diff(e); B *= tot / B.sum()
        for m in (90., 125., 250.):
            G = g(m); lo, hi = np.searchsorted(e, [m * (1 - 1.5 * res), m * (1 + 1.5 * res)]); b = B[lo:hi].sum(); f = G[lo:hi].sum()
            for zt in (3., 5., 8.):
                s = max(__import__("scipy.optimize", fromlist=["brentq"]).brentq(lambda s: za(s * f, b) - zt, 1e-3, 1e6), 0); Z = []; M = []
                for t in range(60):
                    N = rng.poisson(B + s * G)
                    if part == "region": r = R.scan(N, B, np.zeros_like(B), [], ntoy=1); Z.append(stats.norm.isf(np.exp(-r["lnp"]))); M.append(np.sqrt(e[r["lo"]] * e[r["hi"]]))
                    else: r = P.scan(N, e, lambda x: res, ntoy=1); Z.append(r["Z_local"]); M.append(r["mass"])
                near = np.abs(np.array(M) / m - 1) < 3 * res; Z = np.array(Z); a = zt
                if part == "peak":
                    ms = np.array([m]); A = [np.zeros(1) for _ in range(6)]; P.scan_one(B + s * G, e, c, ms, np.array([res]), 8.0, 4, 30, *A, np.zeros(len(B), bool)); a = float(A[0][0])
                out.append(dict(tot=tot, mass=m, injected=zt, signal=float(s), asimov=a, median=float(np.median(Z)), rms=float(Z.std()), right_place=float(near.mean())))
    for r in out: print(json.dumps({k: round(v, 3) for k, v in r.items()}))
else:
    import pyBumpHunter as BH
    B = np.exp(-c / 60) * np.diff(e); B *= 2e4 / B.sum(); W = [1, 2, 3, 4, 6, 8]
    for k in range(int(sys.argv[2]), int(sys.argv[2]) + 6):
        rng = np.random.default_rng(100 + k); s = [0, 0, 60, 120, 200, 300][k % 6]; m = [90, 125, 180, 90, 125, 180][k // 2 % 6]; N = rng.poisson(B + s * g(m))
        bh = BH.BumpHunter1D(rang=(50, e[-1]), width_min=1, width_max=8, width_step=1, scan_step=1, npe=1000, nworker=1, bins=e, seed=k, use_sideband=False)
        bh.bump_scan(N, B, is_hist=True); ri, rj, rb, rs = R.regions(B, np.zeros_like(B), np.zeros((1, len(B))), 1, 0.0, 1.0); q = (rj - ri) <= 8
        # all widths 1..8 at every start, as pyBumpHunter does
        ri = np.concatenate([np.arange(len(B) - w + 1) for w in range(1, 9)]); rj = ri + np.concatenate([np.full(len(B) - w + 1, w) for w in range(1, 9)]); cB = np.append(0, np.cumsum(B)); rb = cB[rj] - cB[ri]; rs = np.zeros_like(rb)
        T, off = R.tables(rb, rs); lp, r = R.best(N, ri, rj, rb, rs, T, off); t = R.toys(B, np.zeros_like(B), np.zeros((1, len(B))), ri, rj, rb, rs, T, off, 1000, k); lb = float(np.atleast_1d(bh.min_Pval_ar)[0])
        out.append(dict(signal=s, mass=m, mine_lnp=float(lp), pbh_lnp=-float(np.log(lb)), mine_region=[float(e[ri[r]]), float(e[rj[r]])], pbh_region=[float(e[bh.min_loc_ar[0]]), float(e[bh.min_loc_ar[0] + bh.min_width_ar[0]])], mine_global=float((t >= lp).mean()), pbh_global=float(np.atleast_1d(bh.global_Pval)[0])))
        print(json.dumps(out[-1]))
json.dump(out, open(f".cache/tests_injection_{part}{sys.argv[2] if len(sys.argv) > 2 else ''}.json", "w"), indent=1)
