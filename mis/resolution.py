"""Expected relative width of a narrow resonance in the mass of a combination, used by the peak finder.

Per-object momentum resolutions r are derived from the measured mass widths of known particles in simulation (config/shapes_<year>.json):
for two equal objects m^2 = 2 E1 E2 (1 - cos) gives dm/m = r / sqrt(2). For n objects sharing the mass equally dm/m = sqrt(sum r_i^2) / n.
"""
import json, os, functools
import numpy as np
from .defs import *
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

@functools.lru_cache(None)
def table(year="2018"):
    """Per-object r from the 68% half-widths; taus and boosted jets take the jet value (their own mass peaks are broader: visible decay products only)."""
    L = json.load(open(f"{ROOT}/config/shapes_{year}.json"))["report"]["line_shapes"]; M = json.load(open(f"{ROOT}/config/year_{year}.json"))["pdg"]; q = np.sqrt(2.0); T = np.full(NB, np.nan)
    f = lambda k, m: L[k]["width68_GeV"] / M[m][0] * q
    T[[MM, MP, SMM, SMP]] = f("Ups(mm)", "Ups1S"); T[[EM, EP, SEM, SEP]] = L["Z(ee)"]["median_sigma_GeV"] / M["Z"][0] * q; T[GA] = f("H(gamgam)", "H"); T[[JL, JF, JC, TM, TP, FV, FB, FT]] = f("W(qq)", "W"); T[JB] = f("Z(bb)", "Z"); return T

COMP = {"Jpsi(ee)": (EM, EP), "Jpsi(mm)": (MM, MP), "psi2S(ee)": (EM, EP), "psi2S(mm)": (MM, MP), "Ups(ee)": (EM, EP), "Ups(mm)": (MM, MP), "Z(ee)": (EM, EP), "Z(mm)": (MM, MP), "Z(tautau)": (TM, TP), "Z(qq)": (JL, JL), "Z(bb)": (JB, JB),
        "W(qq)": (JL, JL), "t(had)": (JL, JL, JB), "H(gamgam)": (GA, GA), "H(ZZ)": (EM, EP, MM, MP), "H(tautau)": (TM, TP), "H(bb)": (JB, JB), "H(mm)": (MM, MP)}

def width(base, year="2018", comp=0):
    """Relative mass width of a combination whose objects are all visible (nan otherwise). Compounds count as their decay products."""
    c = np.array(unpack(base), float); T = table(year)
    for k, n in enumerate(unpack_comp(comp)):
        if n and HYP[k] not in COMP: return np.nan                   # contains a neutrino
        for t in COMP.get(HYP[k], ()) if n else (): c[t] += n
    if c[ME] or c.sum() < 2: return np.nan
    return float(np.sqrt((c * np.nan_to_num(T) ** 2).sum()) / c.sum())
