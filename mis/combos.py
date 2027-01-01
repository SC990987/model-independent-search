"""Bitmask per event, enumeration of the combinations it contains, and the sparse histogram store."""
import numpy as np, numba as nb
from .defs import *
from .objects import field
U = np.uint64
GUARD = U(sum(1 << int(BS[i] + BW[i] - 1) for i in range(NB)))      # top bit of every field
SH, FM, MX = BS.astype(np.uint64), BMAX.astype(np.uint64), BMAX.astype(np.int64)      # shift, count mask and largest count per base type
CSH, CFM = (np.arange(NC) * CB).astype(np.uint64), np.full(NC, CMAX, np.uint64)        # the same for compounds
VAR = ["ST", "M", "MET", "yield"]
LMIN, DL = np.log(0.2), 0.01                                        # 1% bins in ln(x) from 0.2 GeV
NBIN = 1200
# small key: bin(11) | var(2)<<11 | half(1)<<13 | trig(1)<<14 | grouped(1)<<15 | exclusive(1)<<16 | not real(1)<<17 | sideband prediction(1)<<18

@nb.njit(cache=True, inline="always")
def contains(E, C):
    """True if every count in C is <= the count in E (one subtraction, no loop)."""
    return ((U(E) | GUARD) - U(C)) & GUARD == GUARD            # explicit uint64: int64 - uint64 would silently become float64

@nb.njit(cache=True)
def base_mask(typ, iso, a, b, drop):
    cnt = np.zeros(NB, np.int64)
    for k in range(a, b): cnt[field(typ[k], iso[k])] += 1
    m = U(0)
    for i in range(NB):
        c = cnt[i]
        if c > MX[i]: drop[27] += 1; c = MX[i]
        m |= U(c) << SH[i]
    return m

@nb.njit(cache=True)
def next_combo(C, E, sh_, fm_):
    """Next sub-combination of E after C: add one to the lowest field that is not full, clearing the full ones below it.
    Bit operations on the packed counts only; returns 0 after the last one."""
    one = U(1)
    for i in range(len(sh_)):
        sh = sh_[i]; fm = fm_[i]; ne = (E >> sh) & fm
        if ne == U(0): continue
        if (C >> sh) & fm < ne: return C + (one << sh)
        C &= ~(fm << sh)
    return U(0)

@nb.njit(cache=True)
def list_combos(E):
    """All non-empty combinations contained in base mask E."""
    E = U(E); out = []; C = next_combo(U(0), E, SH, FM)
    while C != U(0): out.append(C); C = next_combo(C, E, SH, FM)
    return out

@nb.njit(cache=True, inline="always")
def lbin(x):
    b = int((np.log(x) - LMIN) / DL) if x > 0.2 else 0
    return b if b < NBIN else NBIN - 1

@nb.njit(cache=True, inline="always")
def _hash(a, b, c):
    h = a * U(0x9E3779B97F4A7C15) ^ (b + U(0x7F4A7C15)) * U(0xBF58476D1CE4E5B9) ^ c * U(0x94D049BB133111EB)
    h ^= h >> U(31); h *= U(0xBF58476D1CE4E5B9); h ^= h >> U(29)
    return h

def new_table(n=1 << 20, ncol=3, dtype=np.float64):
    return np.zeros((n, 3), np.uint64), np.zeros((n, ncol), dtype), np.zeros(n, np.bool_), np.zeros(1, np.int64)

@nb.njit(cache=True)
def add(K, V, used, cnt, a, b, c, w):
    mask = U(len(used) - 1); h = _hash(a, b, c) & mask
    while used[h]:
        if K[h, 0] == a and K[h, 1] == b and K[h, 2] == c: break
        h = (h + U(1)) & mask
    else:
        used[h] = True; K[h, 0] = a; K[h, 1] = b; K[h, 2] = c; cnt[0] += 1
    V[h, 0] += w; V[h, 1] += w * w; V[h, 2] += 1

@nb.njit(cache=True)
def addv(K, V, used, cnt, a, b, c, ws, c0):
    """Add the values ws to the columns c0, c0+1, ... of the row with key (a, b, c)."""
    mask = U(len(used) - 1); h = _hash(a, b, c) & mask
    while used[h]:
        if K[h, 0] == a and K[h, 1] == b and K[h, 2] == c: break
        h = (h + U(1)) & mask
    else:
        used[h] = True; K[h, 0] = a; K[h, 1] = b; K[h, 2] = c; cnt[0] += 1
    for q in range(len(ws)): V[h, c0 + q] += ws[q]

@nb.njit(cache=True)
def rehash(K, V, used, K2, V2, u2, cnt2):
    mask = U(len(u2) - 1)
    for i in range(len(used)):
        if not used[i]: continue
        h = _hash(K[i, 0], K[i, 1], K[i, 2]) & mask
        while u2[h]: h = (h + U(1)) & mask
        u2[h] = True; K2[h] = K[i]; V2[h] = V[i]; cnt2[0] += 1

def grow(T, need):
    """Make sure the table can take `need` more keys while staying under half full."""
    n = len(T[2]); want = n
    while 2 * (T[3][0] + need) > want: want *= 2
    if want == n: return T
    T2 = new_table(want, T[1].shape[1], T[1].dtype); rehash(*T[:3], T2[0], T2[1], T2[2], T2[3]); return T2

@nb.njit(cache=True)
def fill_objects(oX, oN, E_b, E_c, w, small0, coarse_types, K, V, used, cnt, needc):
    """Fill S_T, mass (transverse if a neutrino is involved) and MET for every combination contained in (E_b, E_c).
    oX = (px,py,pz,E,ET,scalar pT, nu flag), objects sorted by (field, falling pT); oN per-field start in the list.
    needc: inclusive combinations are kept only if they contain a compound (the rest are already in the ungrouped layer)."""
    nf = NB + NC
    Cb, Cc = U(0), U(0); one = U(1); nfill = 0
    while True:
        nb_ = next_combo(Cb, E_b, SH, FM)
        if nb_ == U(0):
            Cc = next_combo(Cc, E_c, CSH, CFM)
            if Cc == U(0): break
            Cb = U(0)
        else: Cb = nb_
        full = Cb == E_b and Cc == E_c
        if needc and Cc == U(0) and not full: continue
        px = py = pz = en = et = st = 0.0; nu = False; coarse = False; nobj = 0; mpt = 0.0
        for f in range(nf):
            c = int((Cb >> SH[f]) & FM[f]) if f < NB else int((Cc >> U(CB * (f - NB))) & U(3))
            if c == 0: continue
            if coarse_types[f]: coarse = True
            for q in range(oN[f], oN[f] + c):
                x = oX[q]; px += x[0]; py += x[1]; pz += x[2]; en += x[3]; et += x[4]; st += x[5]; nobj += 1
                if x[6] > 0: nu = True
                if f == ME: mpt = x[5]
        m2 = et * et - px * px - py * py if nu else en * en - px * px - py * py - pz * pz
        m = np.sqrt(max(0.0, m2)); mb = lbin(m); mb = mb - mb % 5 if (coarse or nu) else mb
        sb = lbin(st); sb -= sb % 10
        for ex in range(2 if full else 1):
            if ex == 0 and needc and Cc == U(0): continue
            s = small0 | (U(ex) << U(16))
            add(K, V, used, cnt, Cb, Cc, s | U(sb), w)
            if nobj > 1 or Cc != U(0): add(K, V, used, cnt, Cb, Cc, s | U(mb) | (U(1) << U(11)), w)
            if mpt > 0: pb = lbin(mpt); add(K, V, used, cnt, Cb, Cc, s | U(pb - pb % 10) | (U(2) << U(11)), w)
        nfill += 1
    add(K, V, used, cnt, E_b, E_c, small0 | (U(3) << U(11)) | (one << U(16)), w)   # exclusive class yield (also for empty events)
    return nfill
