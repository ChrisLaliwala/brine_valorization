"""
Quasi-steady batch run of the NMSU BPMED model on the Lugo et al. (2026)
bench experiment (Table 1), with the same well-mixed tanks as
``analysis/lugo_bmed_validation/lugo_batch.py``.

Each time step: fix the stack inlets to the tank compositions, solve the stack
at steady state (warm start), advance the tanks by forward Euler and
re-equilibrate H+ + OH- <-> H2O in each tank.

The NMSU model has no temperature dependence of its transport or resistance
terms, so the batch is isothermal at 24 C, and it runs at constant current
(600 A/m2) throughout: no supply-voltage limit is applied.

Usage:
    python nmsu_batch.py --out results/nmsu.csv [--fix-bpm] [--holdup 0.3]
"""

import argparse
import csv
import os
import sys
import time as wallclock

from pyomo.environ import check_optimal_termination, value
import idaes.logger as idaeslog
from watertap.core.solvers import get_solver

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "analysis", "lugo_bmed_validation"))
from lugo_batch import (  # noqa: E402
    Tank, FLOW, VOLUME0, CONC0, TEMPERATURE, CHARGE, MW,
)
from brine_valorization.validation.nmsu_stack import (  # noqa: E402
    build_nmsu, scale, patch_bpm_check, charge_flux, CHANNEL_MAP, COMPS, IONS,
)

FARADAY = 96485.33212


def set_inlets(u, tanks):
    for lugo_ch, ch in CHANNEL_MAP.items():
        port = getattr(u, f"inlet_{ch}")
        tank = tanks[lugo_ch]
        q_over_v = FLOW[lugo_ch] / tank.volume
        for k in COMPS:
            port.flow_mol_phase_comp[0, "Liq", k].fix(tank.n[k] * q_over_v)


def record(u, tanks, t_s, holdup):
    xs = list(u.diluate.length_domain)
    n = len(xs)
    avg = lambda var: sum(value(var[0, x]) for x in xs) / n
    row = {"t_min": t_s / 60, "T_C": TEMPERATURE - 273.15}
    for lugo_ch in CHANNEL_MAP:
        row[f"V_{lugo_ch}_L"] = (tanks[lugo_ch].volume - holdup) * 1e3
        for j in IONS:
            row[f"{lugo_ch}_{j}"] = tanks[lugo_ch].conc(j)
    row["i_A_m2"] = avg(u.current_density_x)
    row["i_lim_bpm"] = avg(u.current_dens_lim_bpem)
    row["V_applied"] = avg(u.voltage_x)  # stack voltage incl. electrodes
    row["V_m"] = avg(u.voltage_membrane_drop)  # BPM water-splitting drop
    # Areal resistances per triplet (ohm m2), eq_get_total_areal_resistance_x
    r_bpm = 0.0
    r_sol = {k: 0.0 for k in CHANNEL_MAP}
    for x in xs:
        a = u.acidate.properties[0, x].conc_mass_phase_comp
        b = u.basate.properties[0, x].conc_mass_phase_comp
        s = value(a["Liq", "H_+"] + a["Liq", "Cl_-"] + b["Liq", "Na_+"] + b["Liq", "OH_-"])
        r_bpm += (0.108 / s + 0.0492) / 5 / n
        for lugo_ch, ch in CHANNEL_MAP.items():
            kappa = value(getattr(u, ch).properties[0, x].elec_cond_phase["Liq"])
            r_sol[lugo_ch] += value(u.channel_height[ch]) / kappa / n
    row["R_BPM_lumped"] = r_bpm
    for k, v in r_sol.items():
        row[f"R_sol_{k}"] = v
    row["R_total"] = avg(u.total_areal_resistance_x)
    cf = charge_flux(u)
    for lugo_ch, ch in CHANNEL_MAP.items():
        row[f"chargeflux_{lugo_ch}"] = sum(cf[ch]) / n
    return row


# Start-up: the NMSU initialization routine does not converge with the
# ion-free acid and base of Table 1, so the stack is initialized with seeded
# acid/base tanks and then moved to the Table 1 state by continuation
# (warm-started solves along a linear blend of the two inlet states).
SEED = {
    "acid": {"Na_+": 50, "Cl_-": 150, "H_+": 100, "OH_-": 1e-6},
    "base": {"Na_+": 150, "Cl_-": 50, "H_+": 1e-6, "OH_-": 100},
}
BLEND = [0.5, 0.8, 0.9, 0.95, 0.99, 0.999, 0.9999, 1.0]


def initialize_by_continuation(m, tanks, holdup, solver):
    u = m.fs.stack[0]
    seeded = {ch: Tank(VOLUME0[ch] + holdup, SEED.get(ch, CONC0[ch]))
              for ch in CHANNEL_MAP}
    set_inlets(u, seeded)
    u.initialize(outlvl=idaeslog.WARNING)
    if not check_optimal_termination(solver.solve(m)):
        raise RuntimeError("NMSU stack: seeded initialization failed")
    for lam in BLEND:
        mix = {}
        for ch in CHANNEL_MAP:
            t = Tank(VOLUME0[ch] + holdup, CONC0[ch])
            for k in t.n:
                t.n[k] = (1 - lam) * seeded[ch].n[k] + lam * tanks[ch].n[k]
            mix[ch] = t
        set_inlets(u, mix)
        res = solver.solve(m, load_solutions=False)
        if not check_optimal_termination(res):
            raise RuntimeError(f"NMSU stack: continuation failed at blend {lam}")
        m.solutions.load_from(res)
    return res


def run(fix_bpm=False, holdup=0.3e-3, dt_min=1.0, t_end_min=180.0,
        finite_elements=5, out=None, verbose=True):
    m = build_nmsu(finite_elements=finite_elements, temperature=TEMPERATURE)
    u = m.fs.stack[0]
    tanks = {ch: Tank(VOLUME0[ch] + holdup, CONC0[ch]) for ch in CHANNEL_MAP}
    set_inlets(u, tanks)  # values for scaling
    scale(m)
    if fix_bpm:
        patch_bpm_check(u)
    solver = get_solver()
    rows = []
    dt = dt_min * 60
    nsteps = int(round(t_end_min / dt_min))
    tic = wallclock.time()
    for k in range(nsteps + 1):
        if k == 0:
            res = initialize_by_continuation(m, tanks, holdup, solver)
        else:
            set_inlets(u, tanks)
            res = solver.solve(m, load_solutions=False)
            if check_optimal_termination(res):
                m.solutions.load_from(res)
            else:
                print(f"  t={k*dt_min:.1f} min: warm start failed, re-initializing")
                u.initialize(outlvl=idaeslog.WARNING)
                res = solver.solve(m)
        if not check_optimal_termination(res):
            raise RuntimeError(f"NMSU stack solve failed at t = {k*dt_min:.1f} min")
        rows.append(record(u, tanks, k * dt, holdup))
        if verbose and k % 15 == 0:
            r = rows[-1]
            print(f"t={r['t_min']:6.1f} min  H+acid={r['acid_H_+']:8.1f}  "
                  f"OH-base={r['base_OH_-']:8.1f}  V={r['V_applied']:10.2f}  "
                  f"q_salt={r['chargeflux_salt']:7.2f} A/m2  "
                  f"[{wallclock.time()-tic:.0f} s]", flush=True)
        if k == nsteps:
            break
        for lugo_ch, ch in CHANNEL_MAP.items():
            cv = getattr(u, ch)
            x0, x1 = cv.length_domain.first(), cv.length_domain.last()
            for kk in COMPS:
                fin = value(cv.properties[0, x0].flow_mol_phase_comp["Liq", kk])
                fout = value(cv.properties[0, x1].flow_mol_phase_comp["Liq", kk])
                tanks[lugo_ch].n[kk] = max(tanks[lugo_ch].n[kk] + (fout - fin) * dt, 0.0)
            tanks[lugo_ch].equilibrate()
    if out:
        os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
        with open(out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fix-bpm", action="store_true",
                   help="repair bug A (BPM salt flux switched off at initialization)")
    p.add_argument("--holdup", type=float, default=0.3,
                   help="loop hold-up outside each tank, L (default 0.3, as the "
                   "adopted updated-model run)")
    p.add_argument("--dt", type=float, default=1.0, help="time step, min")
    p.add_argument("--tend", type=float, default=180.0, help="end time, min")
    p.add_argument("--fe", type=int, default=5, help="finite elements")
    p.add_argument("--out", default=None, help="CSV output path")
    a = p.parse_args()
    run(a.fix_bpm, a.holdup * 1e-3, a.dt, a.tend, a.fe, a.out)
