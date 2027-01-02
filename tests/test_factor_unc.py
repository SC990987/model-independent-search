"""Uncertainties of the sideband prediction from the measured factors (mis/fakes.py: factor_table, mis/processor.py: fill_prediction, mis/fakeunc.py, mis/scan.py: fake_shifts).
  python tests/test_factor_unc.py            simulated events, the code path of collision data and that of simulation
 1. A factor in the configuration is raised and lowered by 1% of its uncertainty and the same events are processed again: half the difference of every predicted yield must be 1% of the stored shift (to 1e-3 of
    the largest shift). Done for the five factors with the largest shifts in each sample. The first version only raised the factor and failed for one of them (3.6e-3): an event with the same factor twice
    adds a term of second order, which halves with the step and cancels between up and down.
 2. The stored shifts belong to the prediction only (bit 18), and the predicted yields themselves do not depend on the uncertainties.
 3. The shifts of data minus subtraction (mis/fakeunc.py) on invented numbers; the region scan on worlds whose factors are wrong by one unit of these uncertainties.
 4. fake_shifts: what a 10% bin holds is kept when it is shared out over finer bins; the lumped row is the quadratic sum of the small ones."""
import sys, json, copy, multiprocessing as mp, numpy as np; sys.path.insert(0, ".")
U = np.uint64
def table(T, col=0): K, V, used, _ = T; K, V = K[used], V[used][:, col]; o = np.lexsort(K.T); return K[o], V[o]
def coarse(K, V):
    """Predicted yields in the 10% bins and with the key of the table of shifts (no half)."""
    m = ((K[:, 2] >> U(18)) & U(1) == 1) & ((K[:, 2] >> U(16)) & U(1) == 1); K, V = K[m].copy(), V[m]; s = K[:, 2] & ~(U(1) << U(13)); b = s & U(2047); K[:, 2] = (s & ~U(2047)) | (b - b % U(10)); return K, V
def one(job):
    from mis import reader; from mis.processor import Classifier; from mis import fakes as FK
    n, pd = job; S = reader.samples(); base = json.load(open("config/fakes_2018.json")); ev = [e[3] for e in reader.chunks(S[n]["files"][0], 0, 40000, 20000)]; out = []
    def run(fakes):
        P = Classifier("NONPROMPT" if pd else S[n]["process"], "2018", "", n, "DATA" if pd else S[n]["group"], pd); P.C["fakes"] = fakes; P.certified = lambda ev: np.ones(len(ev), bool)
        for e in ev: P.process(e)
        return P
    N, L = FK.factor_table(base); P0 = run(base); K0, V0 = table(P0.T); KF, VF = table(P0.Z); num = (KF[:, 2] >> U(FK.FBIT)).astype(int); only = bool(((KF[:, 2] >> U(18)) & U(1) == 1).all()); ok = only and len(KF) > 0
    z = copy.deepcopy(base)
    for d in z.values():
        if isinstance(d, dict) and "unc" in d: d["unc"] = [[2 * u for u in r] for r in d["unc"]]
    same = np.array_equal(table(run(z).T)[1], V0); ok &= same; out.append(f"{n[:40]} ({'data path, ' + pd if pd else 'simulation path'}): {len(KF)} shifts, {len(np.unique(num))} factors, only prediction rows: {only}, yields independent of the uncertainties: {same}")
    big = sorted(np.unique(num), key=lambda k: -np.abs(VF[num == k]).sum())[:5]
    for k in big:
        eps = 0.01; W = []
        for sign in (1, -1):
            f = copy.deepcopy(base)
            for s, a in N.items():
                for j, i in zip(*np.nonzero(a == k)): f[s]["F"][j][i] *= 1 + sign * eps * f[s]["unc"][j][i]
            K1, V1 = table(run(f).T); assert np.array_equal(K0, K1); W.append(V1)
        A, dV = coarse(K0, (W[0] - W[1]) / (2 * eps)); B = KF[num == k].copy(); B[:, 2] &= U((1 << FK.FBIT) - 1); q, inv = np.unique(np.concatenate([A, B]), axis=0, return_inverse=True); inv = inv.ravel(); x = np.zeros(len(q)); y = np.zeros(len(q)); np.add.at(x, inv[:len(A)], dV); np.add.at(y, inv[len(A):], VF[num == k])
        d = float(np.abs(x - y).max() / np.abs(y).max()); ok &= d < 1e-3; out.append(f"   {L[k][0]:42s} sum of |shifts| {np.abs(y).sum():12.2f}, largest difference / largest shift {d:.1e}")
    return ok, out
def finer():
    from mis import scan as X
    class S:
        def factor_shifts(self, i, var): return 20, {0: np.array([1.0, 2.0, 3.0]), 1: np.array([0.0, 0.01, 0.0]), 2: np.array([0.004, 0.0, 0.0])}
    B = np.concatenate([np.arange(10.0), np.zeros(10), np.ones(10)]); H = X.fake_shifts(S(), 0, "M", 200, 1, B); c = H.reshape(len(H), 3, 10).sum(2); ok = np.allclose(c[0], [1, 2, 3]) and len(H) == 2 and np.isclose(H[1, 10:20].sum(), 0.01) and np.isclose(H[1, :10].sum(), 0.004); G = X.fake_shifts(S(), 0, "ST", 20, 10, np.ones(3), 0.5); return ok and np.allclose(G[0], [0.5, 1.0, 1.5]), ["sharing out over finer bins and lumping: " + ("correct" if ok else f"WRONG {c}")]
def composing():
    """mis/fakeunc.py: compose, on invented numbers. Class 0 has simulated events of its own (share from them), class 1 too few (share of its data), class 2 neither (share of all classes)."""
    from mis import fakeunc as X
    sh = lambda *r: np.array(list(r), X.FU); nom = lambda *r: np.array(list(r), X.NOM); D = sh((0, 0, 1, 0, 10.0), (0, 0, 2, 1, 6.0), (1, 0, 5, 1, 8.0)); N = nom((0, 0, 1, 100, -20, 4), (0, 0, 2, 30, -10, 4), (1, 0, 5, 40, -4, 1), (2, 0, 7, 0, -2, 1))
    T = sh((0, 0, 1, 0, -30.0), (0, 0, 1, 2, -10.0), (1, 0, 5, 2, -100.0)); t = nom((0, 0, 1, 0, -100, 100), (1, 0, 5, 0, -100, 9000)); q, used, pool = X.compose(D, N, *X.sources(D, N, T, t, 3))
    want = {(0, 1, 0): 10 - 20 * 0.3, (0, 1, 2): -20 * 0.1, (0, 2, 0): -10 * 0.3, (0, 2, 1): 6.0, (0, 2, 2): -10 * 0.1, (1, 5, 1): 8 - 4 * 0.2, (2, 7, 0): -2 * 30 / 200, (2, 7, 2): -2 * 110 / 200}; got = {(int(a["i"]), int(a["bin"]), int(a["f"])): float(a["v"]) for a in q}
    ok = got.keys() == want.keys() and all(np.isclose(got[k], want[k]) for k in want) and np.allclose(used, [30, 4, 2]) and list(pool) == [8]; return ok, ["shifts of data minus subtraction from three sources of shares: " + ("correct" if ok else f"WRONG {got} {used} {pool}")]
def scanning():
    """The scan with the shifts: sigma of the region over everything is the quadratic sum of the flat part and of every factor, and worlds in which the factors really are wrong by these amounts are not
    flagged more often than 5% + 2 standard deviations at p < 0.05 (they are without the shifts)."""
    from mis import scan_region as R
    rng = np.random.default_rng(5); n = 12; B = 3000 * np.exp(-np.arange(n) / 3.0); H = np.stack([0.5 * B * (np.arange(n) >= 6), 0.3 * B * (np.arange(n) < 3)]); flat = 0.1 * B[None]; f = {"with": [], "without": []}; nw = 300
    for k in range(nw):
        L = np.maximum(B + rng.normal() * flat[0] + rng.normal(size=2) @ H, 0); N = rng.poisson(L)
        for name, sy in (("with", np.vstack([flat, H])), ("without", flat)): f[name].append(R.scan(N, B, B * 1e-4, sy, ntoy=200, seed=k + 1)["p_global"] < 0.05)
    a, b = np.mean(f["with"]), np.mean(f["without"]); lim = 0.05 + 2 * np.sqrt(0.05 * 0.95 / nw); return a <= lim and b > lim, [f"scan of {nw} worlds with wrong factors: global p < 0.05 in {a:.3f} with the shifts (limit {lim:.3f}), {b:.3f} without them"]
if __name__ == "__main__":
    from mis import reader
    S = reader.samples(); g = lambda s: [k for k in S if k.startswith(s)][0]
    with mp.get_context("spawn").Pool(3) as p: R = p.map(one, [(g("QCD_Pt-80To120_MuEnriched"), "SingleMuon"), (g("TTToSemiLeptonic"), None), (g("WJetsToLNu_2J"), None)], chunksize=1)
    R += [finer(), composing(), scanning()]; [print("\n".join(o)) for _, o in R]; ok = all(a for a, _ in R); print("PASS" if ok else "FAIL"); sys.exit(not ok)
