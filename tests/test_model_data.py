"""Consistency of the background models of the region scan (mis/store.py).   python tests/test_model_data.py STORE
1. Every sample that gives a yield in a model belongs to that model, so that its zero-event limit counts where it has no event (Store.in_model).
2. The model "data" contains no simulated QCD, photon+jets or diphoton event; apart from them and the prediction itself both models agree.
3. Store.covered against a slow, independent reading of the class names, on all exclusive classes of a few partitions."""
import sys, re, numpy as np; sys.path.insert(0, ".")
from mis.store import Store, LAYER
S = Store(sys.argv[1]); I = S.index; rng = np.random.default_rng(3); ex = np.nonzero(np.isin(I["layer"], [LAYER["raw_excl"], LAYER["grouped_excl"]]))[0]; bad = []
def slow(name):
    """Possible leptons of a class from its name: list of sets of (flavour, charge)."""
    P = []; iso = False
    for t in name.split(" + "):
        if " " not in t: continue                            # MET has no number; the class without any object
        n, x = t.split(" ", 1); n = int(n)
        if x.startswith("soft") or re.match(r"(Jpsi|psi2S|Ups)\(", x) or x in ("Z(ee)", "Z(mm)", "H(ZZ)", "H(WW)", "H(mm)"): return False
        m = re.fullmatch(r"(e|mu|tau)([+-])", x) or re.fullmatch(r"W([+-])\((e|mu|tau)\)", x)
        if m: f, c = m.groups() if x[0] != "W" else m.groups()[::-1]; iso = True; P += [] if f == "tau" else [{(f, c)}] * n
        elif x in ("t(l)", "tbar(l)"): iso = True; P += [{(f, "+" if x == "t(l)" else "-") for f in ("e", "mu")}] * n
        elif x in ("Z(tautau)", "H(tautau)"): iso = True; P += [{("any", "any")}] * n
    for i in range(len(P)):
        for j in range(i):
            if ("any", "any") in P[i] | P[j] or any(f == g and c != d for f, c in P[i] for g, d in P[j]): return False
    return iso
q = ex[np.isin(S.ipart[ex], [0, 17, 33])]; c = np.array([S.covered(int(i)) for i in q]); s = np.array([slow(S.label(int(i))) for i in q]); print(f"covered(): {len(q)} classes, {c.sum()} covered, {int((c != s).sum())} different from the slow version"); bad += [S.label(int(i)) for i in q[c != s][:5]]
pick = np.sort(rng.choice(q[c], min(1500, int(c.sum())), replace=False)); k = S.samples.index("NONPROMPT"); n = 0
other = ~S.from_data & (np.arange(len(S.samples)) != k)
for i in pick:
    Y = {}
    for mo in ("data", "sim"):
        h = S.hist(int(i), "ST", trig=1, by="sample", model=mo); W, V = (h[2], h[3]) if h is not None else np.zeros((2, len(S.samples), 1)); on = V.sum(1) > 0; n += 1; Y[mo] = W.sum(1)[other]
        if (on & ~S.in_model(mo)).any(): bad.append((S.label(int(i)), mo, "yield of a sample outside the model"))
        if mo == "data" and (on & S.from_data).any(): bad.append((S.label(int(i)), "simulated QCD in the model data"))
    if not np.allclose(Y["data"], Y["sim"]): bad.append((S.label(int(i)), "the other samples differ between the models"))
print(f"{n} histograms checked"); print("PASS" if not bad else f"FAIL {len(bad)}: {bad[:5]}"); sys.exit(bool(bad))
