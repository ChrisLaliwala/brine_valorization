"""
Specific heat capacity of the tank solutions, Laliberte (2009),
J. Chem. Eng. Data 54, 1725-1760 (Lugo et al. 2026 ref [48]).

  Eq 9:  water Cp by quadratic interpolation of Table 1 (IAPWS data)
  Eq 10: Cp_m = w_w Cp_w + sum_i w_i Cp_i
  Eq 11: Cp_i = a1 exp(alpha) + a5 (1 - w_w)^a6
  Eq 12: alpha = a2 t + a3 exp(0.01 t) + a4 (1 - w_w)

with t in deg C and Cp in kJ/(kg K). The coefficients a1-a6 are not printed in
the paper; they are from its Supporting Information spreadsheets (NaCl.xls,
HCl.xls, NaOH.xls, sheet "Cp"), and reproduce the spreadsheets' calculated
solute heat capacities to 1e-10.
"""

import math

# Laliberte (2009) Table 1, kJ/(kg K), 0.1 MPa
_CP_WATER = {
    0: 4.21944, 5: 4.20495, 10: 4.19545, 15: 4.18910, 20: 4.18480,
    25: 4.18190, 30: 4.18002, 35: 4.17895, 40: 4.17886, 45: 4.17877,
    50: 4.17956, 55: 4.18089, 60: 4.18277, 65: 4.18517, 70: 4.18810,
    75: 4.19155, 80: 4.19552,
}

# Laliberte (2009) SI spreadsheets, sheet "Cp": a1..a6
CP_COEFFS = {
    "NaCl": (-0.06935596689933224, -0.0782134167486952, 3.847984794086355,
             -11.276210924707238, 8.731876985426716, 1.8124593047275528),
    "HCl": (-1.4437341111991215, -0.01622614534714771, 0.7601456246263687,
            -0.2517937045298068, -0.08538859663151738, -0.37397241015545984),
    "NaOH": (-0.9227807648344692, -0.04123534624504852, 1.8722524604358999,
             -5.942235651473033, 3.1300761784264934, 0.14104080550881287),
}
MW_SALT = {"NaCl": 58.443e-3, "HCl": 36.461e-3, "NaOH": 39.997e-3}  # kg/mol


def cp_water(t):
    """Eq 9: water Cp (kJ/kg/K) at t (deg C), 5-degree Table 1 nodes."""
    t1 = min(max(5 * math.floor(t / 5), 0), 70)
    c1, c2, c3 = _CP_WATER[t1], _CP_WATER[t1 + 5], _CP_WATER[t1 + 10]
    u = (t - t1) / 5
    return c1 + (c2 - c1) * u + 0.5 * (c3 - 2 * c2 + c1) * u * (u - 1)


def cp_solution(masses, t):
    """Eqs 10-12: solution Cp (kJ/kg/K).

    Args:
        masses: dict with "H2O" and any of "NaCl", "HCl", "NaOH" -> kg
        t: temperature, deg C
    """
    total = sum(masses.values())
    ww = masses["H2O"] / total
    cp = ww * cp_water(t)
    for k, m in masses.items():
        if k == "H2O" or m <= 0:
            continue
        a1, a2, a3, a4, a5, a6 = CP_COEFFS[k]
        alpha = a2 * t + a3 * math.exp(0.01 * t) + a4 * (1 - ww)
        cp += (m / total) * (a1 * math.exp(alpha) + a5 * (1 - ww) ** a6)
    return cp


def tank_electrolytes(n, mw_water):
    """Assign the moles of a tank (dict of H2O, Na_+, Cl_-, H_+, OH_-) to
    NaCl, HCl and NaOH masses (kg): NaCl from min(Na+, Cl-), then HCl from the
    remaining Cl- or NaOH from the remaining Na+. The tanks are not
    electroneutral in this model, so the unpaired charge is ignored."""
    na, cl = n["Na_+"], n["Cl_-"]
    nacl = min(na, cl)
    hcl = min(n["H_+"], cl - nacl)
    naoh = min(n["OH_-"], na - nacl)
    return {
        "H2O": n["H2O"] * mw_water,
        "NaCl": nacl * MW_SALT["NaCl"],
        "HCl": hcl * MW_SALT["HCl"],
        "NaOH": naoh * MW_SALT["NaOH"],
    }
