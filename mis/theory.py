"""Uncertainty of a sample's total cross section from its own scale and PDF weights (sums over all generated events, stored by every job).
Used for samples whose cross section is the generator's own NLO value (GenXSecAnalyzer); published cross sections keep their published
uncertainty and leading-order samples keep 50% (MUSiC, arXiv:2010.02984).
 - scale: largest change among the 7 combinations of renormalisation and factorisation scale x0.5, x1, x2 that do not move the two in
   opposite directions. NanoAODv9 order of LHEScaleWeight (its own description): (muR, muF) = (.5,.5) (.5,1) (.5,2) (1,.5) (1,1) (1,2)
   (2,.5) (2,1) (2,2); entries 2 and 6 are the opposite ones.
 - PDF: formulas of the PDF4LHC recommendations, arXiv:1510.03865 Sec. 6.2: Hessian sets Eq. (20), replica sets Eq. (21)-(22), alpha_s
   Eq. (27), sum in quadrature Eq. (28). The NNPDF3.1 sets vary alpha_s by 0.002 (0.116, 0.120: set descriptions in LHAPDF), the
   recommendation is 0.0015 (Eq. 26), so the alpha_s part is scaled by 0.75 (Eq. 29-30).
   Which set a sample has is read from the LHAPDF IDs in the NanoAOD description of LHEPdfWeight; error types from the LHAPDF set files.
These are uncertainties of the RATE only. How a variation changes the shape of a distribution is not stored (docs/audit.md)."""
import re, numpy as np
SETS = {306000: ("NNPDF31_nnlo_hessian_pdfas", "hessian", True), 325300: ("NNPDF31_nnlo_as_0118_mc_hessian_pdfas", "hessian", True),
        325500: ("NNPDF31_nnlo_as_0118_nf_4_mc_hessian", "hessian", False), 320900: ("NNPDF31_nnlo_as_0118_nf_4", "replicas", False)}
AS_SCALE = 0.0015 / 0.002

def scale(sums):
    s = np.asarray(sums, float)
    if len(s) != 9 or s[4] == 0: return None
    return float(np.abs(s[[0, 1, 3, 5, 7, 8]] / s[4] - 1).max())

def pdf(sums, doc):
    """(relative uncertainty, set name) or (None, reason)."""
    m = re.search(r"LHA IDs (\d+) - (\d+)", doc or ""); s = np.asarray(sums, float)
    if not m or int(m.group(1)) not in SETS: return None, f"PDF set not known to mis/theory.py: {doc}"
    name, kind, has_as = SETS[int(m.group(1))]; n = int(m.group(2)) - int(m.group(1)) + 1
    if s[0] == 0 or n < 101: return None, "no PDF weights"
    r = s[1:101] / s[0]
    d = float(np.sqrt(((r - 1) ** 2).sum())) if kind == "hessian" else float(r.std(ddof=1))
    if has_as and n >= 103: d = float(np.hypot(d, AS_SCALE * abs(s[102] - s[101]) / s[0] / 2))
    return d, name

def rate(sum_scale, sum_pdf, doc):
    """dict(rel_unc, scale, pdf, pdf_set) or None if the sample has no scale weights."""
    sc = scale(sum_scale)
    if sc is None: return None
    p, name = pdf(sum_pdf, doc)
    return dict(rel_unc=float(np.hypot(sc, p or 0.0)), scale=sc, pdf=p, pdf_set=name)
