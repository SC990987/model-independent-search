"""Object types, compound hypotheses, and the bitmasks that count them.

base mask     : uint64, 19 object types, each a count plus a guard bit that is 0 in stored masks (with the guard bits set,
                 "combination C is contained in event E" is a single subtraction). Counts saturate at 7 for jets, 1 for MET, 3 otherwise.
                 "e-" ... "mu+" are isolated leptons; "soft e-" ... "soft mu+" are leptons that are not isolated and are kept only
                 because they form an opposite-charge pair below the low-mass limit (12 GeV).
compound mask : uint64, 27 compound types x 2 bits (counts 0-3, saturating)
"""
import numpy as np
BASE = ["e-", "e+", "mu-", "mu+", "tau-", "tau+", "gam", "j", "c", "b", "fj", "V-jet", "bb-jet", "t-jet", "MET", "soft e-", "soft e+", "soft mu-", "soft mu+"]
EM, EP, MM, MP, TM, TP, GA, JL, JC, JB, JF, FV, FB, FT, ME, SEM, SEP, SMM, SMP = range(19)
NB = 19
BW = np.array([3, 3, 3, 3, 3, 3, 3, 4, 4, 4, 4, 3, 3, 3, 2, 3, 3, 3, 3])      # bits per type, guard bit included (60 in total)
BS = np.concatenate([[0], np.cumsum(BW)])[:-1]                                  # position of each field
BMAX = (1 << (BW - 1)) - 1                                                     # largest count
BOTH = {"e": (EM, EP, SEM, SEP), "mu": (MM, MP, SMM, SMP)}
HYP = ["Jpsi(ee)", "Jpsi(mm)", "psi2S(ee)", "psi2S(mm)", "Ups(ee)", "Ups(mm)", "Z(ee)", "Z(mm)", "Z(tautau)", "Z(qq)", "Z(bb)",
       "W-(e)", "W+(e)", "W-(mu)", "W+(mu)", "W-(tau)", "W+(tau)", "W(qq)", "tbar(l)", "t(l)", "t(had)",
       "H(gamgam)", "H(ZZ)", "H(WW)", "H(tautau)", "H(bb)", "H(mm)"]
(H_JEE, H_JMM, H_PEE, H_PMM, H_UEE, H_UMM, H_ZEE, H_ZMM, H_ZTT, H_ZQQ, H_ZBB, H_WEM, H_WEP, H_WMM, H_WMP, H_WTM, H_WTP, H_WQQ,
 H_TLM, H_TLP, H_THAD, H_HGG, H_HZZ, H_HWW, H_HTT, H_HBB, H_HMM) = range(27)
NC, CB = 27, 2
# labels that contain a jet: they need a minimum score (config/shapes_<year>.json, scripts/min_score.py)
JETHYP = (H_ZQQ, H_ZBB, H_WQQ, H_TLM, H_TLP, H_THAD, H_HBB)
# Working-point slots. A label whose mass shape is broad (jets or neutrinos) gets a minimum score; the tau-pair labels get one per channel
# (two hadronic taus / lepton + hadronic tau / e mu), because their backgrounds differ by orders of magnitude. Slot = label index, except
# for the lepton+tau and e-mu channels of Z(tautau) and H(tautau), which use the four extra slots.
NK = NC + 4
SLOT_NAME = HYP + ["Z(tautau) l+tau", "Z(tautau) e+mu", "H(tautau) l+tau", "H(tautau) e+mu"]
SLOT_HYP = np.array(list(range(NC)) + [H_ZTT, H_ZTT, H_HTT, H_HTT])
WPHYP = JETHYP + (H_ZTT, H_HTT, H_WEM, H_WEP, H_WMM, H_WMP, H_WTM, H_WTP, H_HWW)       # labels with a working point
WPSLOT = tuple(k for k in range(NK) if SLOT_HYP[k] in WPHYP)
# truth particle behind each hypothesis (PDG id)
HYP_PDG = np.array([443, 443, 100443, 100443, 553, 553, 23, 23, 23, 23, 23, 24, 24, 24, 24, 24, 24, 24, 6, 6, 6, 25, 25, 25, 25, 25, 25])

CMAX = 3
def unpack(mask): return [(int(mask) >> int(BS[i])) & int(BMAX[i]) for i in range(NB)]                      # base counts
def pack(counts): return sum(min(int(c), int(BMAX[i])) << int(BS[i]) for i, c in enumerate(counts))
def unpack_comp(mask): return [(int(mask) >> (CB * i)) & CMAX for i in range(NC)]                           # compound counts
def pack_comp(counts): return sum(min(int(c), CMAX) << (CB * i) for i, c in enumerate(counts))
KEYS = ("em", "ep", "mm", "mp", "tm", "tp", "g", "j", "c", "b", "fj", "V", "bb", "t", "met", "sem", "sep", "smm", "smp")
def base(**k):
    """Base mask from counts by short name: base(em=1, ep=1, met=1)."""
    assert set(k) <= set(KEYS), k; return pack([k.get(n, 0) for n in KEYS])
def comp(*names):
    """Compound mask from label names: comp("Z(mm)", "W+(mu)")."""
    assert set(names) <= set(HYP), names; return pack_comp([names.count(h) for h in HYP])

def label(base, comp=0):
    """Readable class name, e.g. '1 Z(mm) + 1 mu+ + MET'."""
    out = [f"{c} {HYP[i]}" for i, c in enumerate(unpack_comp(comp)) if c]
    out += [("MET" if i == ME else f"{c} {BASE[i]}") for i, c in enumerate(unpack(base)) if c]
    return " + ".join(out) if out else "empty"
