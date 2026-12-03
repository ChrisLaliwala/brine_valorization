"""
Pitzer single-ion activity coefficients for aqueous Na+ / H+ / Cl- / OH-
mixtures (all monovalent), usable with floats or Pyomo expressions.

Parameters: PHREEQC ``pitzer.dat`` as distributed with Reaktoro
(Appelo, Parkhurst & Post 2014, Geochim. Cosmochim. Acta 125, 49; NaCl from
Appelo 2015, Appl. Geochem. 55, 62). Temperature functions follow PHREEQC:

    P(T) = A0 + A1 (1/T - 1/Tr) + A2 ln(T/Tr) + A3 (T - Tr)
           + A4 (T^2 - Tr^2) + A5 (1/T^2 - 1/Tr^2),   Tr = 298.15 K.

The Debye-Hueckel slope A_phi is computed from the water permittivity of
Malmberg & Maryott (1956) and a constant water density. Equations: Pitzer (1991), the Harvie-Moller-Weare form, with
the unsymmetrical-mixing E-theta terms zero (all ions monovalent).
"""

import math

try:
    from pyomo.environ import exp as _exp, log as _log, sqrt as _sqrt
except ImportError:  # pragma: no cover
    _exp, _log, _sqrt = math.exp, math.log, math.sqrt

TR = 298.15
CATIONS = ("Na_+", "H_+")
ANIONS = ("Cl_-", "OH_-")

# (cation, anion): (beta0, beta1, Cphi), each [A0, A1, A2, A3, A4, A5]
BINARY = {
    ("Na_+", "Cl_-"): (
        [7.534e-2, 9598.4, 35.48, -5.8731e-2, 1.798e-5, -5e5],
        [0.2769, 1.377e4, 46.8, -6.9512e-2, 2e-5, -7.4823e5],
        [1.48e-3, -120.5, -0.2081, 0, 1.166e-7, 11121],
    ),
    ("H_+", "Cl_-"): ([0.1775, 0, 0, -3.081e-4], [0.2945, 0, 0, 1.419e-4],
                      [0.0008, 0, 0, 6.213e-5]),
    ("Na_+", "OH_-"): ([0.0864, 0, 0, 7.00e-4], [0.253, 0, 0, 1.34e-4],
                       [0.0044, 0, 0, -18.94e-5]),
}
THETA = {("H_+", "Na_+"): 0.036, ("Cl_-", "OH_-"): -0.05}
PSI = {("Cl_-", "H_+", "Na_+"): -0.004, ("Cl_-", "Na_+", "OH_-"): -0.006}


def _tfun(a, T):
    a = list(a) + [0] * (6 - len(a))
    return (a[0] + a[1] * (1 / T - 1 / TR) + a[2] * _log(T / TR) + a[3] * (T - TR)
            + a[4] * (T**2 - TR**2) + a[5] * (1 / T**2 - 1 / TR**2))


def a_phi(T):
    """Debye-Hueckel osmotic slope (kg/mol)^0.5 at temperature T (K)."""
    t = T - 273.15
    eps = 87.740 - 0.40008 * t + 9.398e-4 * t**2 - 1.410e-6 * t**3
    rho = 997.0  # kg/m3; A_phi ~ rho^0.5 varies < 0.3 % over 15-50 C
    e, na, kb, e0 = 1.602176634e-19, 6.02214076e23, 1.380649e-23, 8.8541878128e-12
    lb = e**2 / (4 * math.pi * e0 * eps * kb * T)  # Bjerrum length, m
    return (1 / 3) * _sqrt(2 * math.pi * na * rho) * lb**1.5


def ln_gamma(molality, T):
    """ln of the single-ion activity coefficients.

    ``molality``: dict ion -> mol/kg for Na_+, H_+, Cl_-, OH_- (floats or
    Pyomo expressions); ``T`` in K. Returns dict ion -> ln gamma."""
    m = molality
    I = 0.5 * sum(m[j] for j in CATIONS + ANIONS) + 1e-20
    Z = 2 * I
    sI = _sqrt(I)
    b = 1.2
    A = a_phi(T)
    f = -A * (sI / (1 + b * sI) + (2 / b) * _log(1 + b * sI))
    # g(x) and g'(x) are differences of nearly equal terms at small x; their
    # derivatives lose precision as I -> 0 (a pure-water channel). They
    # multiply molalities, so evaluating them at I + 1e-3 mol/kg changes
    # gamma by < 1e-4 relative while keeping the Jacobian well conditioned.
    Ig = I + 1e-3
    x = 2 * _sqrt(Ig)
    g = 2 * (1 - (1 + x) * _exp(-x)) / x**2
    gp = -2 * (1 - (1 + x + x**2 / 2) * _exp(-x)) / x**2
    B, Bp, C = {}, {}, {}
    for (c, a), (b0, b1, cphi) in BINARY.items():
        beta0, beta1 = _tfun(b0, T), _tfun(b1, T)
        B[c, a] = beta0 + beta1 * g
        Bp[c, a] = beta1 * gp / Ig
        C[c, a] = _tfun(cphi, T) / 2
    F = f + sum(m[c] * m[a] * Bp[c, a] for (c, a) in B)
    sum_mmC = sum(m[c] * m[a] * C[c, a] for (c, a) in B)

    def theta(i, j):
        return THETA.get((i, j), THETA.get((j, i), 0.0))

    def psi(i, j, k):
        for key in [(i, j, k), (i, k, j), (j, i, k), (j, k, i), (k, i, j), (k, j, i)]:
            if key in PSI:
                return PSI[key]
        return 0.0

    out = {}
    for M in CATIONS:
        v = F + sum_mmC
        v += sum(m[a] * (2 * B[M, a] + Z * C[M, a]) for a in ANIONS if (M, a) in B)
        v += sum(m[c] * (2 * theta(M, c) + sum(m[a] * psi(M, c, a) for a in ANIONS))
                 for c in CATIONS if c != M)
        v += m["Cl_-"] * m["OH_-"] * psi(M, "Cl_-", "OH_-")
        out[M] = v
    for X in ANIONS:
        v = F + sum_mmC
        v += sum(m[c] * (2 * B[c, X] + Z * C[c, X]) for c in CATIONS if (c, X) in B)
        v += sum(m[a] * (2 * theta(X, a) + sum(m[c] * psi(c, X, a) for c in CATIONS))
                 for a in ANIONS if a != X)
        v += m["Na_+"] * m["H_+"] * psi("Na_+", "H_+", X)
        out[X] = v
    return out
