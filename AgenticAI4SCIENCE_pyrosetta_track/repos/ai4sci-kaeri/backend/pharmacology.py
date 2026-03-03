"""
Peptide Pharmacological Property Calculations
===============================================
13 literature-established computational methods for SST-14 analogue evaluation.
All methods require only the amino acid sequence as input.

References are cited inline per method.
"""
from __future__ import annotations

import math
from typing import Any

# ─── Reference constants ────────────────────────────────────────────────────

SST14_NATIVE = "AGCKNFFWKTFTSC"

# ─── 1. GRAVY (Kyte & Doolittle 1982) ───────────────────────────────────────

_KD: dict[str, float] = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5,
    "M": 1.9, "A": 1.8, "G": -0.4, "T": -0.7, "S": -0.8,
    "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5,
    "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}


def gravy(seq: str) -> float:
    """Grand Average of Hydropathy (Kyte & Doolittle 1982)."""
    vals = [_KD.get(aa, 0.0) for aa in seq]
    return round(sum(vals) / len(vals), 4) if vals else 0.0


# ─── 2. Boman Index (Boman 2003; Radzicka & Wolfenden 1988) ─────────────────

_RADZICKA_WOLFENDEN: dict[str, float] = {
    "R": 14.92, "D": 8.72, "E": 6.81, "N": 6.64, "K": 5.55,
    "Q": 5.54, "T": 2.57, "H": 2.06, "Y": 0.14, "G": -0.94,
    "C": -1.28, "A": -1.81, "W": -2.09, "F": -2.98, "V": -4.04,
    "I": -4.92, "L": -4.92, "S": 1.15, "P": 0.0, "M": -2.35,
}


def boman_index(seq: str) -> float:
    """Boman Index — protein binding potential (kcal/mol per residue).
    BI >= 2.48 → high protein binding potential (hormone/receptor ligand).
    """
    vals = [_RADZICKA_WOLFENDEN.get(aa, 0.0) for aa in seq]
    return round(-sum(vals) / len(vals), 4) if vals else 0.0


# ─── 3. Instability Index (Guruprasad et al. 1990) ──────────────────────────

# Dipeptide Instability Weight Values (DIWV) — 400 entries from the original
# publication. Keys are two-character dipeptide strings.
_DIWV: dict[str, float] = {
    "WW": 1.0, "WC": 1.0, "WM": 24.68, "WH": 24.68, "WY": 1.0,
    "WF": 1.0, "WQ": 1.0, "WN": 13.34, "WK": 1.0, "WE": 1.0,
    "WD": 1.0, "WR": 1.0, "WS": 1.0, "WT": -14.03, "WG": -9.37,
    "WA": -14.03, "WV": -7.49, "WI": 1.0, "WL": 13.34, "WP": 1.0,
    "CW": 24.68, "CC": 1.0, "CM": 33.6, "CH": 33.6, "CY": 1.0,
    "CF": 1.0, "CQ": -6.54, "CN": 1.0, "CK": 1.0, "CE": 1.0,
    "CD": 20.26, "CR": 1.0, "CS": 1.0, "CT": 33.6, "CG": 1.0,
    "CA": 1.0, "CV": -6.54, "CI": 1.0, "CL": 20.26, "CP": 20.26,
    "MW": 1.0, "MC": 1.0, "MM": -1.88, "MH": 58.28, "MY": 24.68,
    "MF": 1.0, "MQ": -6.54, "MN": 1.0, "MK": 1.0, "ME": 1.0,
    "MD": 1.0, "MR": -6.54, "MS": 44.94, "MT": -1.88, "MG": 1.0,
    "MA": 13.34, "MV": 1.0, "MI": 1.0, "ML": 1.0, "MP": 44.94,
    "HW": -1.88, "HC": 1.0, "HM": 1.0, "HH": 1.0, "HY": 44.94,
    "HF": -9.37, "HQ": 1.0, "HN": 24.68, "HK": 24.68, "HE": 1.0,
    "HD": 1.0, "HR": 1.0, "HS": 1.0, "HT": -6.54, "HG": -9.37,
    "HA": 1.0, "HV": 1.0, "HI": 44.94, "HL": 1.0, "HP": -1.88,
    "YW": -9.37, "YC": 1.0, "YM": 44.94, "YH": 13.34, "YY": 13.34,
    "YF": 1.0, "YQ": 1.0, "YN": 1.0, "YK": 1.0, "YE": -6.54,
    "YD": 24.68, "YR": -15.91, "YS": 1.0, "YT": 33.6, "YG": -7.49,
    "YA": 24.68, "YV": 1.0, "YI": 1.0, "YL": 1.0, "YP": 13.34,
    "FW": 1.0, "FC": 1.0, "FM": 1.0, "FH": 1.0, "FY": 33.6,
    "FF": 1.0, "FQ": 1.0, "FN": 1.0, "FK": -14.03, "FE": 1.0,
    "FD": 13.34, "FR": 1.0, "FS": 1.0, "FT": 1.0, "FG": 1.0,
    "FA": 1.0, "FV": 1.0, "FI": 1.0, "FL": 1.0, "FP": 20.26,
    "QW": 1.0, "QC": -6.54, "QM": 1.0, "QH": 1.0, "QY": -6.54,
    "QF": -6.54, "QQ": 20.26, "QN": 1.0, "QK": 1.0, "QE": 20.26,
    "QD": 20.26, "QR": 1.0, "QS": 44.94, "QT": 1.0, "QG": 1.0,
    "QA": 1.0, "QV": -6.54, "QI": 1.0, "QL": 1.0, "QP": 20.26,
    "NW": -9.37, "NC": -1.88, "NM": 1.0, "NH": 1.0, "NY": 1.0,
    "NF": -14.03, "NQ": -6.54, "NN": 1.0, "NK": 24.68, "NE": 1.0,
    "ND": 1.0, "NR": 1.0, "NS": 1.0, "NT": -7.49, "NG": -14.03,
    "NA": 1.0, "NV": 1.0, "NI": 44.94, "NL": 1.0, "NP": -1.88,
    "KW": 1.0, "KC": 1.0, "KM": 33.6, "KH": 1.0, "KY": 1.0,
    "KF": 1.0, "KQ": 24.68, "KN": 1.0, "KK": 1.0, "KE": 1.0,
    "KD": 1.0, "KR": 33.6, "KS": 1.0, "KT": 1.0, "KG": -7.49,
    "KA": 1.0, "KV": -7.49, "KI": -7.49, "KL": -7.49, "KP": -7.49,
    "EW": -9.37, "EC": 44.94, "EM": 1.0, "EH": -6.54, "EY": 1.0,
    "EF": 1.0, "EQ": 20.26, "EN": 1.0, "EK": 1.0, "EE": 33.6,
    "ED": 20.26, "ER": 1.0, "ES": 20.26, "ET": 1.0, "EG": 1.0,
    "EA": 1.0, "EV": 1.0, "EI": 20.26, "EL": 1.0, "EP": 20.26,
    "DW": 1.0, "DC": 1.0, "DM": 1.0, "DH": 1.0, "DY": 1.0,
    "DF": -6.54, "DQ": 1.0, "DN": 1.0, "DK": -7.49, "DE": 1.0,
    "DD": 1.0, "DR": -6.54, "DS": 20.26, "DT": -14.03, "DG": 1.0,
    "DA": 1.0, "DV": 1.0, "DI": 1.0, "DL": 1.0, "DP": 1.0,
    "RW": 58.28, "RC": 1.0, "RM": 1.0, "RH": 20.26, "RY": -6.54,
    "RF": 1.0, "RQ": 20.26, "RN": 13.34, "RK": 1.0, "RE": 1.0,
    "RD": 1.0, "RR": 58.28, "RS": 44.94, "RT": 1.0, "RG": -7.49,
    "RA": 1.0, "RV": 1.0, "RI": 1.0, "RL": 1.0, "RP": 20.26,
    "SW": 1.0, "SC": 33.6, "SM": 1.0, "SH": 1.0, "SY": 1.0,
    "SF": 1.0, "SQ": 20.26, "SN": 1.0, "SK": 1.0, "SE": 20.26,
    "SD": 1.0, "SR": 20.26, "SS": 20.26, "ST": 1.0, "SG": 1.0,
    "SA": 1.0, "SV": 1.0, "SI": 1.0, "SL": 1.0, "SP": 44.94,
    "TW": -14.03, "TC": 1.0, "TM": 1.0, "TH": 1.0, "TY": 1.0,
    "TF": 13.34, "TQ": -6.54, "TN": -14.03, "TK": 1.0, "TE": 20.26,
    "TD": 1.0, "TR": 1.0, "TS": 1.0, "TT": 1.0, "TG": -7.49,
    "TA": 1.0, "TV": 1.0, "TI": 1.0, "TL": 1.0, "TP": 1.0,
    "GW": 13.34, "GC": 1.0, "GM": 1.0, "GH": 1.0, "GY": -7.49,
    "GF": 1.0, "GQ": 1.0, "GN": -7.49, "GK": -7.49, "GE": -6.54,
    "GD": 1.0, "GR": 1.0, "GS": 1.0, "GT": -7.49, "GG": 13.34,
    "GA": -7.49, "GV": 1.0, "GI": -7.49, "GL": 1.0, "GP": 1.0,
    "AW": 1.0, "AC": 44.94, "AM": 1.0, "AH": -7.49, "AY": 1.0,
    "AF": 1.0, "AQ": 1.0, "AN": 1.0, "AK": 1.0, "AE": 1.0,
    "AD": -7.49, "AR": 1.0, "AS": 1.0, "AT": 1.0, "AG": 1.0,
    "AA": 1.0, "AV": 1.0, "AI": 1.0, "AL": 1.0, "AP": 20.26,
    "VW": 1.0, "VC": 1.0, "VM": 1.0, "VH": 1.0, "VY": -6.54,
    "VF": 1.0, "VQ": 1.0, "VN": 1.0, "VK": -14.03, "VE": 1.0,
    "VD": -14.03, "VR": 1.0, "VS": 1.0, "VT": -7.49, "VG": -7.49,
    "VA": 1.0, "VV": 1.0, "VI": 1.0, "VL": 1.0, "VP": 20.26,
    "IW": 1.0, "IC": 1.0, "IM": 1.0, "IH": 13.34, "IY": 1.0,
    "IF": 1.0, "IQ": 1.0, "IN": 1.0, "IK": -7.49, "IE": 44.94,
    "ID": 1.0, "IR": 1.0, "IS": 1.0, "IT": 1.0, "IG": 1.0,
    "IA": 1.0, "IV": -7.49, "II": 1.0, "IL": 20.26, "IP": -1.88,
    "LW": 24.68, "LC": 1.0, "LM": 1.0, "LH": 1.0, "LY": 1.0,
    "LF": 1.0, "LQ": 33.6, "LN": 1.0, "LK": -7.49, "LE": 1.0,
    "LD": 1.0, "LR": 20.26, "LS": 1.0, "LT": 1.0, "LG": 1.0,
    "LA": 1.0, "LV": 1.0, "LI": 1.0, "LL": 1.0, "LP": 20.26,
    "PW": -1.88, "PC": -6.54, "PM": -6.54, "PH": 1.0, "PY": 1.0,
    "PF": 20.26, "PQ": 20.26, "PN": 1.0, "PK": 1.0, "PE": 18.38,
    "PD": -6.54, "PR": -6.54, "PS": 20.26, "PT": 1.0, "PG": 1.0,
    "PA": 20.26, "PV": 20.26, "PI": 1.0, "PL": 1.0, "PP": 20.26,
}


def instability_index(seq: str) -> float:
    """Instability Index (Guruprasad et al. 1990). II < 40 → stable."""
    n = len(seq)
    if n < 2:
        return 0.0
    total = sum(_DIWV.get(seq[i : i + 2], 0.0) for i in range(n - 1))
    return round(10.0 / n * total, 4)


# ─── 4. Aliphatic Index (Ikai 1980) ─────────────────────────────────────────


def aliphatic_index(seq: str) -> float:
    """Aliphatic Index — relative volume of aliphatic side chains."""
    n = len(seq)
    if n == 0:
        return 0.0
    x_a = 100 * seq.count("A") / n
    x_v = 100 * seq.count("V") / n
    x_i = 100 * seq.count("I") / n
    x_l = 100 * seq.count("L") / n
    return round(x_a + 2.9 * x_v + 3.9 * (x_i + x_l), 4)


# ─── 5. Isoelectric Point (Henderson-Hasselbalch bisection) ─────────────────

_PKA = {
    "Nterm": 9.69, "Cterm": 2.34,
    "D": 3.65, "E": 4.25, "H": 6.00, "C": 8.18,
    "Y": 10.07, "K": 10.53, "R": 12.48,
}


def _net_charge_at_ph(seq: str, ph: float) -> float:
    """Compute net charge at a given pH using Henderson-Hasselbalch."""
    charge = 0.0
    # N-terminal
    charge += 1.0 / (1.0 + 10 ** (ph - _PKA["Nterm"]))
    # C-terminal
    charge -= 1.0 / (1.0 + 10 ** (_PKA["Cterm"] - ph))
    for aa in seq:
        if aa in ("D", "E", "C", "Y"):
            charge -= 1.0 / (1.0 + 10 ** (_PKA[aa] - ph))
        elif aa in ("K", "R", "H"):
            charge += 1.0 / (1.0 + 10 ** (ph - _PKA[aa]))
    return charge


def isoelectric_point(seq: str) -> float:
    """Isoelectric point by bisection (Bjellqvist et al. 1993)."""
    lo, hi = 0.0, 14.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if _net_charge_at_ph(seq, mid) > 0:
            lo = mid
        else:
            hi = mid
    return round((lo + hi) / 2, 4)


# ─── 6. Molar Extinction Coefficient (Pace et al. 1995) ─────────────────────


def molar_extinction_coefficient(seq: str, n_disulfide: int = 1) -> dict:
    """ε₂₈₀ calculation. Default n_disulfide=1 for SST-14 Cys3-Cys14 bond."""
    n_trp = seq.count("W")
    n_tyr = seq.count("Y")
    eps_ss = n_trp * 5500 + n_tyr * 1490 + n_disulfide * 125
    eps_no_ss = n_trp * 5500 + n_tyr * 1490
    return {
        "epsilon_280_ss": eps_ss,
        "epsilon_280_reduced": eps_no_ss,
        "n_trp": n_trp,
        "n_tyr": n_tyr,
        "n_disulfide": n_disulfide,
    }


# ─── 7. N-end Rule Predicted Half-life (Varshavsky 1996) ────────────────────

_NEND_HALFLIFE_MAMMAL: dict[str, tuple[float, str]] = {
    "M": (30.0, "stable"), "S": (30.0, "stable"), "A": (30.0, "stable"),
    "T": (30.0, "stable"), "V": (30.0, "stable"), "G": (30.0, "stable"),
    "I": (20.0, "intermediate"), "C": (1.2, "intermediate"),
    "Y": (2.8, "unstable"), "W": (2.8, "unstable"),
    "H": (3.5, "unstable"), "L": (5.5, "unstable"),
    "P": (30.0, "stable"),
    "F": (1.1, "very_unstable"), "D": (1.1, "very_unstable"),
    "K": (1.3, "very_unstable"), "R": (1.0, "very_unstable"),
    "E": (1.0, "very_unstable"), "N": (1.4, "very_unstable"),
    "Q": (0.8, "very_unstable"),
}


def n_end_rule(seq: str) -> dict:
    """N-end rule predicted intracellular half-life (mammalian reticulocyte)."""
    if not seq:
        return {"error": "empty sequence"}
    n_term = seq[0]
    halflife, category = _NEND_HALFLIFE_MAMMAL.get(n_term, (30.0, "unknown"))
    return {
        "n_terminal_residue": n_term,
        "predicted_halflife_hours": halflife,
        "stability_category": category,
    }


# ─── 8. Hydrophobic Moment μH (Eisenberg et al. 1982) ───────────────────────

_EISENBERG: dict[str, float] = {
    "I": 1.38, "F": 1.19, "V": 1.08, "L": 1.06, "W": 0.81,
    "M": 0.64, "A": 0.62, "G": 0.48, "C": 0.29, "Y": 0.26,
    "P": 0.12, "T": -0.05, "S": -0.18, "H": -0.40, "E": -0.74,
    "N": -0.78, "Q": -0.85, "D": -0.90, "K": -1.50, "R": -2.53,
}


def hydrophobic_moment(seq: str, angle: float = 100.0, window: int = 11) -> dict:
    """Hydrophobic moment (Eisenberg et al. 1982).
    Default angle=100° (α-helix). Returns max μH over sliding window.
    """
    n = len(seq)
    if n == 0:
        return {"mu_h_max": 0.0, "angle": angle, "window": window}
    delta = math.radians(angle)
    win = min(window, n)
    max_mu = 0.0
    for start in range(n - win + 1):
        sin_sum = 0.0
        cos_sum = 0.0
        for j in range(win):
            h = _EISENBERG.get(seq[start + j], 0.0)
            sin_sum += h * math.sin(j * delta)
            cos_sum += h * math.cos(j * delta)
        mu = math.sqrt(sin_sum ** 2 + cos_sum ** 2) / win
        if mu > max_mu:
            max_mu = mu
    return {
        "mu_h_max": round(max_mu, 4),
        "angle_deg": angle,
        "window": win,
    }


# ─── 9. Wimley-White Whole-Residue Hydrophobicity (1996) ────────────────────

_WW_INTERFACE: dict[str, float] = {
    "W": -1.85, "F": -1.13, "Y": -0.94, "L": -0.56, "I": -0.31,
    "M": -0.23, "V": 0.07, "P": 0.45, "C": -0.24, "A": 0.17,
    "G": 0.01, "T": 0.14, "S": 0.13, "Q": 0.58, "N": 0.42,
    "H": 0.96, "E": 2.02, "D": 1.23, "K": 0.99, "R": 0.81,
}


def wimley_white(seq: str) -> dict:
    """Wimley-White whole-residue water→interface transfer ΔG."""
    vals = [_WW_INTERFACE.get(aa, 0.0) for aa in seq]
    total = sum(vals)
    per_res = total / len(vals) if vals else 0.0
    return {
        "ww_total_kcal": round(total, 4),
        "ww_per_residue": round(per_res, 4),
        "interpretation": "membrane-favorable" if total < 0 else "aqueous-favorable",
    }


# ─── 10. Net Charge vs pH Profile ───────────────────────────────────────────


def charge_ph_profile(seq: str) -> dict:
    """Net charge at pharmacologically relevant pH values."""
    phs = [2.0, 4.0, 5.0, 6.0, 6.5, 7.0, 7.4, 8.0, 10.0, 12.0]
    profile = {f"pH_{p:.1f}": round(_net_charge_at_ph(seq, p), 4) for p in phs}
    charge_74 = _net_charge_at_ph(seq, 7.4)
    charge_65 = _net_charge_at_ph(seq, 6.5)
    return {
        "charge_at_ph74": round(charge_74, 4),
        "charge_at_ph65": round(charge_65, 4),
        "delta_charge_tumor_vs_plasma": round(charge_65 - charge_74, 4),
        "profile": profile,
    }


# ─── 11. Protease Cleavage Site Analysis ────────────────────────────────────

_CHYMOTRYPSIN_SITES = set("FWYLM")
_TRYPSIN_SITES = set("KR")
_NEPRILYSIN_HYDROPHOBIC = set("FWYLIMV")
_PEPSIN_SITES = set("FYL")


def protease_cleavage_sites(seq: str) -> dict:
    """Predict protease cleavage sites for chymotrypsin, trypsin, NEP, pepsin."""
    n = len(seq)
    chymo: list[int] = []
    trypsin: list[int] = []
    nep: list[int] = []
    pepsin: list[int] = []

    for i in range(n):
        aa = seq[i]
        # Chymotrypsin: cleaves C-terminal of F, W, Y, L, M
        if aa in _CHYMOTRYPSIN_SITES and i < n - 1:
            chymo.append(i + 1)
        # Trypsin: cleaves C-terminal of K, R (not if followed by P)
        if aa in _TRYPSIN_SITES and i < n - 1:
            if seq[i + 1] != "P":
                trypsin.append(i + 1)
        # NEP: cleaves N-terminal of hydrophobic residues
        if aa in _NEPRILYSIN_HYDROPHOBIC and i > 0:
            nep.append(i)
        # Pepsin: cleaves N-terminal of F, Y, L (acidic pH)
        if aa in _PEPSIN_SITES and i > 0:
            pepsin.append(i)

    return {
        "chymotrypsin": {"count": len(chymo), "positions": chymo},
        "trypsin": {"count": len(trypsin), "positions": trypsin},
        "neprilysin": {"count": len(nep), "positions": nep},
        "pepsin": {"count": len(pepsin), "positions": pepsin},
        "total_sites": len(chymo) + len(trypsin) + len(nep) + len(pepsin),
    }


# ─── 12. BLOSUM62 Mutation Conservation ─────────────────────────────────────

_BLOSUM62: dict[tuple[str, str], int] = {}

_BLOSUM62_HALF = {
    "AA": 4, "AR": -1, "AN": -2, "AD": -2, "AC": 0, "AQ": -1, "AE": -1,
    "AG": 0, "AH": -2, "AI": -1, "AL": -1, "AK": -1, "AM": -1, "AF": -2,
    "AP": -1, "AS": 1, "AT": 0, "AW": -3, "AY": -2, "AV": 0,
    "RR": 5, "RN": 0, "RD": -2, "RC": -3, "RQ": 1, "RE": 0,
    "RG": -2, "RH": 0, "RI": -3, "RL": -2, "RK": 2, "RM": -1, "RF": -3,
    "RP": -2, "RS": -1, "RT": -1, "RW": -3, "RY": -2, "RV": -3,
    "NN": 6, "ND": 1, "NC": -3, "NQ": 0, "NE": 0,
    "NG": 0, "NH": 1, "NI": -3, "NL": -3, "NK": 0, "NM": -2, "NF": -3,
    "NP": -2, "NS": 1, "NT": 0, "NW": -4, "NY": -2, "NV": -3,
    "DD": 6, "DC": -3, "DQ": 0, "DE": 2,
    "DG": -1, "DH": -1, "DI": -3, "DL": -4, "DK": -1, "DM": -3, "DF": -3,
    "DP": -1, "DS": 0, "DT": -1, "DW": -4, "DY": -3, "DV": -3,
    "CC": 9, "CQ": -3, "CE": -4,
    "CG": -3, "CH": -3, "CI": -1, "CL": -1, "CK": -3, "CM": -1, "CF": -2,
    "CP": -3, "CS": -1, "CT": -1, "CW": -2, "CY": -2, "CV": -1,
    "QQ": 5, "QE": 2,
    "QG": -2, "QH": 0, "QI": -3, "QL": -2, "QK": 1, "QM": 0, "QF": -3,
    "QP": -1, "QS": 0, "QT": -1, "QW": -2, "QY": -1, "QV": -2,
    "EE": 5,
    "EG": -2, "EH": 0, "EI": -3, "EL": -3, "EK": 1, "EM": -2, "EF": -3,
    "EP": -1, "ES": 0, "ET": -1, "EW": -3, "EY": -2, "EV": -2,
    "GG": 6,
    "GH": -2, "GI": -4, "GL": -4, "GK": -2, "GM": -3, "GF": -3,
    "GP": -2, "GS": 0, "GT": -2, "GW": -2, "GY": -3, "GV": -3,
    "HH": 8,
    "HI": -3, "HL": -3, "HK": -1, "HM": -2, "HF": -1,
    "HP": -2, "HS": -1, "HT": -2, "HW": -2, "HY": 2, "HV": -3,
    "II": 4,
    "IL": 2, "IK": -3, "IM": 1, "IF": 0,
    "IP": -3, "IS": -2, "IT": -1, "IW": -3, "IY": -1, "IV": 3,
    "LL": 4, "LK": -2, "LM": 2, "LF": 0,
    "LP": -3, "LS": -2, "LT": -1, "LW": -2, "LY": -1, "LV": 1,
    "KK": 5, "KM": -1, "KF": -3,
    "KP": -1, "KS": 0, "KT": -1, "KW": -3, "KY": -2, "KV": -2,
    "MM": 5, "MF": 0,
    "MP": -2, "MS": -1, "MT": -1, "MW": -1, "MY": -1, "MV": 1,
    "FF": 6,
    "FP": -4, "FS": -2, "FT": -2, "FW": 1, "FY": 3, "FV": -1,
    "PP": 7,
    "PS": -1, "PT": -1, "PW": -4, "PY": -3, "PV": -2,
    "SS": 4,
    "ST": 1, "SW": -3, "SY": -2, "SV": -2,
    "TT": 5, "TW": -2, "TY": -2, "TV": 0,
    "WW": 11, "WY": 2, "WV": -3,
    "YY": 7, "YV": -1,
    "VV": 4,
}

# Build symmetric lookup
for pair, score in _BLOSUM62_HALF.items():
    a, b = pair[0], pair[1]
    _BLOSUM62[(a, b)] = score
    _BLOSUM62[(b, a)] = score


def blosum62_analysis(seq: str, reference: str = SST14_NATIVE) -> dict:
    """BLOSUM62 mutation conservation analysis vs reference sequence."""
    mutations = []
    total_score = 0
    min_len = min(len(seq), len(reference))

    for i in range(min_len):
        if seq[i] != reference[i]:
            score = _BLOSUM62.get((reference[i], seq[i]), 0)
            cat = (
                "conservative" if score >= 1 else
                "semi-conservative" if score == 0 else
                "non-conservative"
            )
            mutations.append({
                "position": i + 1,
                "from": reference[i],
                "to": seq[i],
                "blosum62_score": score,
                "category": cat,
            })
            total_score += score

    n_conservative = sum(1 for m in mutations if m["category"] == "conservative")
    n_nonconservative = sum(1 for m in mutations if m["category"] == "non-conservative")
    return {
        "n_mutations": len(mutations),
        "total_blosum62_score": total_score,
        "avg_score": round(total_score / len(mutations), 2) if mutations else 0.0,
        "n_conservative": n_conservative,
        "n_semi_conservative": len(mutations) - n_conservative - n_nonconservative,
        "n_non_conservative": n_nonconservative,
        "mutations": mutations,
    }


# ─── 13. Metal Coordination Residue Analysis ────────────────────────────────

_METAL_COORD: dict[str, dict[str, Any]] = {
    "H": {"site": "imidazole N", "preferred_metals": ["Zn²⁺", "Cu²⁺", "Ga³⁺"], "strength": "strong"},
    "C": {"site": "thiolate S", "preferred_metals": ["Cu⁺", "Zn²⁺"], "strength": "strong"},
    "D": {"site": "carboxylate O", "preferred_metals": ["Ca²⁺", "Mg²⁺", "lanthanides"], "strength": "medium"},
    "E": {"site": "carboxylate O", "preferred_metals": ["Ca²⁺", "Mg²⁺", "lanthanides"], "strength": "medium"},
    "M": {"site": "thioether S", "preferred_metals": ["Cu²⁺", "Pt²⁺"], "strength": "weak"},
}


def metal_coordination(seq: str) -> dict:
    """Identify metal-coordinating residues relevant to chelator interference."""
    residues: list[dict] = []
    for i, aa in enumerate(seq):
        if aa in _METAL_COORD:
            info = _METAL_COORD[aa]
            residues.append({
                "position": i + 1,
                "residue": aa,
                "coordination_site": info["site"],
                "preferred_metals": info["preferred_metals"],
                "binding_strength": info["strength"],
            })
    strong = sum(1 for r in residues if r["binding_strength"] == "strong")
    return {
        "coordinating_residues": residues,
        "total_count": len(residues),
        "n_strong": strong,
        "chelator_interference_risk": "high" if strong >= 2 else "moderate" if strong == 1 else "low",
    }


# ─── Combined full report ───────────────────────────────────────────────────


def compute_pharmacology(sequence: str, reference: str = SST14_NATIVE) -> dict:
    """Compute all 13 pharmacological properties for a peptide sequence."""
    seq = sequence.upper().strip()
    if not seq:
        return {"error": "empty sequence"}

    # Count disulfide bonds (assume Cys pairs form bonds)
    n_cys = seq.count("C")
    n_ss = n_cys // 2

    return {
        "sequence": seq,
        "length": len(seq),
        "gravy": gravy(seq),
        "boman_index": boman_index(seq),
        "instability_index": instability_index(seq),
        "instability_classification": "stable" if instability_index(seq) < 40 else "unstable",
        "aliphatic_index": aliphatic_index(seq),
        "isoelectric_point": isoelectric_point(seq),
        "extinction_coefficient": molar_extinction_coefficient(seq, n_ss),
        "n_end_rule": n_end_rule(seq),
        "hydrophobic_moment": hydrophobic_moment(seq),
        "wimley_white": wimley_white(seq),
        "charge_ph_profile": charge_ph_profile(seq),
        "protease_sites": protease_cleavage_sites(seq),
        "blosum62": blosum62_analysis(seq, reference),
        "metal_coordination": metal_coordination(seq),
    }
