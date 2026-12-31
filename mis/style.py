"""Figure style: validated categorical palette in fixed order, thin marks, recessive axes. Every figure states that it is simulation."""
import matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt
C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]; INK, INK2, GRID, OTHER = "#191919", "#666666", "#e4e4e4", "#b9b9b9"
SEQ = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]; CRIT = "#dc3c3d"
mpl.rcParams.update({"figure.dpi": 150, "savefig.bbox": "tight", "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": "#bdbdbd", "axes.linewidth": 0.8, "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.7, "axes.axisbelow": True, "legend.frameon": False, "legend.fontsize": 8, "lines.linewidth": 1.8, "axes.titlesize": 9.5, "axes.titleweight": "bold", "axes.titlelocation": "left"})
# colour follows the physics process, in every figure
GROUPS = [("QCD jets", ("QCD_HT", "QCD_Mu", "QCD_bcToE"), OTHER), ("Drell-Yan / Z", ("DY_M50_tautau", "DY_M50_notautau", "DY_M50", "DY_M10to50", "DY_M4to50_HT", "ZJetsQQ", "ZNuNu"), C[0]), ("W+jets", ("WJets", "WJetsQQ"), C[1]), ("top", ("TT", "ST", "TTW", "TTZ", "TTG", "tZq", "TTTT"), C[2]),
          (r"$\gamma$+jets, $\gamma\gamma$, V$\gamma$", ("GJets", "DiPhoton", "WG", "ZG", "ZG_lowMLL", "ZNuNuG"), C[3]), (r"J/$\psi$, $\Upsilon$", ("JpsiPrompt", "Upsilon"), C[4]), ("WW, WZ, ZZ, VVV", ("WW", "WZ", "ZZ", "ggZZ", "VVV"), C[5]), ("Higgs", None, C[7])]
def grouped(S, W):
    """Rows of W (per process) added up into the display groups."""
    known = {p for _, g, _ in GROUPS if g for p in g}; out = []
    for name, g, col in GROUPS: k = [i for i, p in enumerate(S.proc) if (p in g if g else p not in known)]; out.append((name, W[k].sum(0), col))
    return out
def tag(ax, text="Simulation, 2018 conditions"): ax.annotate(text, (1, 0), xycoords="axes fraction", xytext=(0, -36), textcoords="offset points", ha="right", va="top", fontsize=7, color=INK2)
def save(fig, name): fig.savefig(f"docs/fig/{name}.pdf"); fig.savefig(f".cache/tmp/{name}.png", dpi=110); plt.close(fig)
