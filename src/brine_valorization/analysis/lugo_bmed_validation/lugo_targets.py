"""
Lugo et al. (2026) model outputs used as replication targets.

Sources:
  - SI Table A1: acid H+ and base OH- tank concentrations (Lugo model and
    experiment columns).
  - SI Fig C1 (chart data embedded in the SI .docx, chart3): tank volumes of
    the Lugo model. Its salt tank starts at 2.26 L, not the 2 L of Table 1,
    so the comparison uses volume changes.
  - SI Figs D1/D2 (chart4/chart5): acid and base purity of the Lugo model.
    The purity definition is not stated.
  - Fig 3a experimental points (open squares): read off the figure at 45, 90,
    135 and 180 min (about +-0.1 V); error bars are approximate half-widths,
    0 where none is visible.
  - Fig 3a/3b: read off the figure (digitized, about +-5 %); Fig 3 starts at
    15 min.
"""

T_MIN = [45, 90, 135, 180]

# SI Table A1, Lugo model column (mol/m3)
CONC = {
    "acid": [1009.6, 1480.1, 1691.2, 1770.8],
    "base": [966.9, 1498.8, 1771.9, 1895.8],
}

# SI Table A1, experiment column (mol/m3)
CONC_EXP = {
    "acid": [705.5, 1242.3, 1513.5, 1772.2],
    "base": [933.3, 1529.3, 1860.4, 1949.4],
}

# SI Fig C1, experiment (chart3 "Volume ... (Exp)"): volume change from t = 0 (L)
DVOL_EXP = {
    "salt": [2.1542 - 2.26, 2.0 - 2.26, 1.87 - 2.26, 1.7437 - 2.26],
    "acid": [1.055 - 1.003, 1.0444 - 1.003, 1.0609 - 1.003, 0.9871 - 1.003],
    "base": [1.1681 - 1.0058, 1.3432 - 1.0058, 1.4599 - 1.0058, 1.6079 - 1.0058],
}

# SI Fig C1, Lugo model: volume change from t = 0 (L)
DVOL = {
    "salt": [2.104 - 2.2596, 1.960 - 2.2596, 1.830 - 2.2596, 1.709 - 2.2596],
    "acid": [1.191 - 1.0005, 1.375 - 1.0005, 1.559 - 1.0005, 1.749 - 1.0005],
    "base": [1.206 - 1.0005, 1.407 - 1.0005, 1.602 - 1.0005, 1.798 - 1.0005],
}

# SI Figs D1/D2, Lugo model purity at 180 min
PURITY_180 = {"acid": 0.869, "base": 0.902}

# Fig 3a / 3b, Lugo model, at 15 min and 180 min
FIG3 = {
    "V_applied": (17.5, 14.6),
    "V_cell": (9.5, 6.0),
    "R_BPM": (1.35e-3, 1.0e-3),  # ohm m2
    "R_CEM": (0.73e-3, 0.47e-3),
    "R_AEM": (0.38e-3, 0.16e-3),
    "R_CEM_ERS": (0.9e-3, 0.55e-3),
}

# Fig 3a experiment at T_MIN (V): value, error-bar half-width
FIG3_EXP = {
    "V_applied": ([16.4, 15.8, 15.3, 14.9], [0.9, 0.2, 0.25, 0.2]),
    "V_cell": ([8.8, 8.7, 8.6, 8.7], [1.0, 0.7, 0.9, 0.0]),
}
