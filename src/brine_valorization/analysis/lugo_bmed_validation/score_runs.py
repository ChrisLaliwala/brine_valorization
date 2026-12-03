"""
Score quasi-steady batch runs (lugo_batch.py CSVs) against the Lugo model
outputs in lugo_targets.py.

Usage:
    python score_runs.py run1.csv run2.csv ...

Columns: mean absolute relative deviation of acid H+ and base OH- from SI
Table A1 (45-180 min), the 180-min values, volume changes at 180 min,
voltages and BPM resistance at 15 / 180 min, a candidate purity
(H+/(H+ + Na+) in the acid, OH-/(OH- + Cl-) in the base), the temperature at
180 min, and the 180-min / 15-min ratios of R_BPM and R_CEM@ERS (Lugo Fig 3b
trends; the Lugo T of ~39 C is inferred from its ERS trend, not reported),
and the mean absolute deviation (V) of V_applied and V_cell from the Fig 3a
experimental points at 45-180 min (dVaX, dVcX), and the acid and base MARD
from the Table A1 experiment column (acidX, baseX). For the updated model,
dVwX is the mean absolute deviation of the wire-to-wire voltage V_stack (the
quantity the experiment's V_cell measures, Lugo et al. 2025 Section 3.3) from
the measured V_cell, and Vw45 / Vw180 its values. The "Experiment" row gives
the experimental 180-min values (SI Table A1, SI Fig C1, Fig 3a).
"""

import csv
import os
import sys

from lugo_targets import CONC, CONC_EXP, DVOL, DVOL_EXP, FIG3, FIG3_EXP, PURITY_180, T_MIN


def load(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    return {k: [float(r[k]) for r in rows] for k in rows[0]}


def at(d, col, t):
    """Linear interpolation of column col at time t (min)."""
    ts = d["t_min"]
    for k in range(1, len(ts)):
        if ts[k] >= t - 1e-9:
            w = (t - ts[k - 1]) / (ts[k] - ts[k - 1])
            return d[col][k - 1] + w * (d[col][k] - d[col][k - 1])
    return d[col][-1]


def score(d):
    s = {}
    for ch, col in [("acid", "acid_H_+"), ("base", "base_OH_-")]:
        dev = [at(d, col, t) / ref - 1 for t, ref in zip(T_MIN, CONC[ch])]
        s[f"{ch}_mard"] = sum(abs(x) for x in dev) / len(dev)
        s[f"{ch}_180"] = at(d, col, 180)
        dev = [at(d, col, t) / ref - 1 for t, ref in zip(T_MIN, CONC_EXP[ch])]
        s[f"{ch}_mard_exp"] = sum(abs(x) for x in dev) / len(dev)
    for ch in ["salt", "acid", "base"]:
        s[f"dV_{ch}"] = at(d, f"V_{ch}_L", 180) - d[f"V_{ch}_L"][0]
    for k in ["V_applied", "V_cell", "R_BPM"]:
        s[f"{k}_15"] = at(d, k, 15)
        s[f"{k}_180"] = at(d, k, 180)
    h, na = at(d, "acid_H_+", 180), at(d, "acid_Na_+", 180)
    oh, cl = at(d, "base_OH_-", 180), at(d, "base_Cl_-", 180)
    s["pur_acid"] = h / (h + na)
    s["pur_base"] = oh / (oh + cl)
    s["T_180"] = at(d, "T_C", 180) if "T_C" in d else float("nan")
    for k in ["R_BPM", "R_CEM_ERS"]:
        s[f"{k}_ratio"] = at(d, k, 180) / at(d, k, 15)
    for k in ["V_applied", "V_cell"]:
        s[f"{k}_exp_mad"] = sum(abs(at(d, k, t) - v) for t, v in zip(T_MIN, FIG3_EXP[k][0])) / len(T_MIN)
    if "V_stack" in d:  # wire-to-wire voltage vs the measured V_cell
        s["V_stack_exp_mad"] = sum(
            abs(at(d, "V_stack", t) - v) for t, v in zip(T_MIN, FIG3_EXP["V_cell"][0])
        ) / len(T_MIN)
        s["V_stack_45"], s["V_stack_180"] = at(d, "V_stack", 45), at(d, "V_stack", 180)
    s["total"] = s["acid_mard"] + s["base_mard"]
    return s


def main(paths):
    hdr = (f"{'run':22s} {'acid':>6s} {'base':>6s} {'H180':>6s} {'OH180':>6s} "
           f"{'dVs':>6s} {'dVa':>6s} {'dVb':>6s} {'Va15':>5s} {'Va180':>5s} "
           f"{'Vc15':>5s} {'Vc180':>5s} {'RBPM':>8s} {'purA':>5s} {'purB':>5s} "
           f"{'T180':>5s} {'rBPM':>5s} {'rERS':>5s} {'dVaX':>5s} {'dVcX':>5s} {'acidX':>6s} {'baseX':>6s} {'dVwX':>5s} {'Vw45':>5s} {'Vw180':>5s}")
    print(hdr)
    print(f"{'Lugo target':22s} {0:6.0%} {0:6.0%} {CONC['acid'][-1]:6.0f} "
          f"{CONC['base'][-1]:6.0f} {DVOL['salt'][-1]:6.2f} {DVOL['acid'][-1]:6.2f} "
          f"{DVOL['base'][-1]:6.2f} {FIG3['V_applied'][0]:5.1f} {FIG3['V_applied'][1]:5.1f} "
          f"{FIG3['V_cell'][0]:5.1f} {FIG3['V_cell'][1]:5.1f} {FIG3['R_BPM'][0]:8.2e} "
          f"{PURITY_180['acid']:5.3f} {PURITY_180['base']:5.3f} {'~39':>5s} "
          f"{FIG3['R_BPM'][1] / FIG3['R_BPM'][0]:5.2f} "
          f"{FIG3['R_CEM_ERS'][1] / FIG3['R_CEM_ERS'][0]:5.2f} {'':>5s} {'':>5s} {'':>6s} {'':>6s}")
    print(f"{'Experiment':22s} {'':>6s} {'':>6s} {CONC_EXP['acid'][-1]:6.0f} "
          f"{CONC_EXP['base'][-1]:6.0f} {DVOL_EXP['salt'][-1]:6.2f} {DVOL_EXP['acid'][-1]:6.2f} "
          f"{DVOL_EXP['base'][-1]:6.2f} {'':>5s} {14.9:5.1f} {'':>5s} {8.7:5.1f}")
    out = []
    for p in paths:
        try:
            s = score(load(p))
        except Exception as e:  # incomplete run
            print(f"{os.path.basename(p):22s} unreadable ({e})")
            continue
        out.append((p, s))
        print(f"{os.path.basename(p)[:-4]:22s} {s['acid_mard']:6.0%} {s['base_mard']:6.0%} "
              f"{s['acid_180']:6.0f} {s['base_180']:6.0f} {s['dV_salt']:6.2f} "
              f"{s['dV_acid']:6.2f} {s['dV_base']:6.2f} {s['V_applied_15']:5.1f} "
              f"{s['V_applied_180']:5.1f} {s['V_cell_15']:5.1f} {s['V_cell_180']:5.1f} "
              f"{s['R_BPM_15']:8.2e} {s['pur_acid']:5.3f} {s['pur_base']:5.3f} "
              f"{s['T_180']:5.1f} {s['R_BPM_ratio']:5.2f} {s['R_CEM_ERS_ratio']:5.2f} "
              f"{s['V_applied_exp_mad']:5.2f} {s['V_cell_exp_mad']:5.2f} "
              f"{s['acid_mard_exp']:6.0%} {s['base_mard_exp']:6.0%}"
              + (f" {s['V_stack_exp_mad']:5.2f} {s['V_stack_45']:5.1f} {s['V_stack_180']:5.1f}"
                 if "V_stack_exp_mad" in s else ""))
    return out


if __name__ == "__main__":
    main(sys.argv[1:])
