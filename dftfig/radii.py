"""Shared element covalent (Cordero et al. 2008) and van der Waals (Bondi/Mantina) radii in Angstrom.

Kept free of Qt and rendering imports so headless modules (``esp_surface``, ``charge_export``,
``qvf_viewer``) share one authoritative table.
"""
from __future__ import annotations

#: Covalent radii in Angstrom (Cordero et al., Dalton Trans. 2008, 2832-2838), keyed by uppercase symbol.
COV_RADII: dict[str, float] = {
    "H": 0.31, "HE": 0.28, "LI": 1.28, "BE": 0.96, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66,
    "F": 0.57, "NE": 0.58, "NA": 1.66, "MG": 1.41, "AL": 1.21, "SI": 1.11, "P": 1.07, "S": 1.05,
    "CL": 1.02, "AR": 1.06, "K": 2.03, "CA": 1.76,
    # 3d transition metals
    "SC": 1.70, "TI": 1.60, "V": 1.53, "CR": 1.39, "MN": 1.39,
    "FE": 1.32, "CO": 1.26, "NI": 1.24, "CU": 1.32, "ZN": 1.22,
    # 4p & 5s
    "GA": 1.22, "GE": 1.20, "AS": 1.19, "SE": 1.20, "BR": 1.20, "KR": 1.16,
    "RB": 2.20, "SR": 1.95,
    # 4d transition metals
    "Y": 1.90, "ZR": 1.75, "NB": 1.64, "MO": 1.54, "TC": 1.47,
    "RU": 1.46, "RH": 1.42, "PD": 1.39, "AG": 1.45, "CD": 1.44,
    # 5p & 6s
    "IN": 1.42, "SN": 1.39, "SB": 1.39, "TE": 1.38, "I": 1.39, "XE": 1.40,
    "CS": 2.44, "BA": 2.15, "LA": 2.07,
    # 5d transition metals & 6p
    "HF": 1.75, "TA": 1.70, "W": 1.62, "RE": 1.51, "OS": 1.44,
    "IR": 1.41, "PT": 1.36, "AU": 1.36, "HG": 1.32,
    "TL": 1.45, "PB": 1.46, "BI": 1.48,
}

#: Van der Waals radii in Angstrom (Bondi 1964 / Mantina et al. 2009 / Alvarez 2013), uppercase symbol.
VDW_RADII: dict[str, float] = {
    "H": 1.10, "HE": 1.40, "LI": 1.82, "BE": 1.53, "B": 1.92, "C": 1.70, "N": 1.55, "O": 1.52,
    "F": 1.47, "NE": 1.54, "NA": 2.27, "MG": 1.73, "AL": 1.84, "SI": 2.10, "P": 1.80, "S": 1.80,
    "CL": 1.75, "AR": 1.88, "K": 2.75, "CA": 2.31,
    # 3d transition metals
    "SC": 2.11, "TI": 2.00, "V": 2.00, "CR": 2.00, "MN": 2.00,
    "FE": 2.00, "CO": 2.00, "NI": 1.63, "CU": 1.40, "ZN": 1.39,
    # 4p & 5s
    "GA": 1.87, "GE": 2.11, "AS": 1.85, "SE": 1.90, "BR": 1.85, "KR": 2.02,
    "RB": 3.03, "SR": 2.49,
    # 4d transition metals
    "Y": 2.19, "ZR": 2.00, "NB": 2.00, "MO": 2.00, "TC": 2.00,
    "RU": 2.05, "RH": 2.00, "PD": 1.63, "AG": 1.72, "CD": 1.58,
    # 5p & 6s
    "IN": 1.93, "SN": 2.17, "SB": 2.06, "TE": 2.06, "I": 1.98, "XE": 2.16,
    "CS": 3.43, "BA": 2.68, "LA": 2.40,
    # 5d transition metals & 6p
    "HF": 2.12, "TA": 2.17, "W": 2.10, "RE": 2.05, "OS": 2.00,
    "IR": 2.00, "PT": 1.75, "AU": 1.66, "HG": 1.55,
    "TL": 1.96, "PB": 2.02, "BI": 2.07,
}


def cov_radius(symbol: str, default: float = 0.77) -> float:
    return COV_RADII.get(str(symbol).strip().upper(), default)


def vdw_radius(symbol: str, default: float = 1.70) -> float:
    return VDW_RADII.get(str(symbol).strip().upper(), default)
