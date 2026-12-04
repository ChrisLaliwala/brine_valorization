"""
Quasi-steady batch simulation of the Lugo et al. (2026) bench BMED experiment
(Table 1) with the LugoBMED unit model, for comparison with Lugo Figs 2-3 and
SI Table A1. Method: equations doc (documentation/lugo_bmed_equations.md),
Section 10.

Each time step:
  1. set the stack inlets to the tank compositions (Table 1 flowrates),
  2. solve the stack at steady state (warm-started from the previous step),
  3. advance the well-mixed tanks with a forward-Euler step,
     dn/dt = F_out - F_in, then re-equilibrate H+ + OH- <-> H2O in each tank.

Usage:
    python lugo_batch.py --leak 1.95 --out results_leak1.95.csv
"""

import argparse
import csv
import math
import time as wallclock

from pyomo.environ import ConcreteModel, check_optimal_termination, value
from idaes.core import FlowsheetBlock
import idaes.core.util.scaling as iscale
import idaes.logger as idaeslog
from watertap.core.solvers import get_solver
from watertap.property_models.multicomp_aq_sol_prop_pack import (
    MCASParameterBlock,
    ActivityCoefficientModel,
    DensityCalculation,
)

from heat_capacity import cp_solution, tank_electrolytes
from brine_valorization.unit_models.lugo_bmed import (
    LugoBMED,
    TransportNumberBasis,
    IEMTransportIons,
    BPMSaltSplit,
    BPMLimitingCurrent,
)
from brine_valorization.unit_models.lugo_bmed_updated import LugoBMEDUpdated

IONS = ["Na_+", "Cl_-", "H_+", "OH_-"]
COMPS = ["H2O"] + IONS
MW = {"H2O": 18.015e-3, "Na_+": 22.99e-3, "Cl_-": 35.45e-3, "H_+": 1.008e-3, "OH_-": 17.007e-3}
CHARGE = {"Na_+": 1, "Cl_-": -1, "H_+": 1, "OH_-": -1}
CHANNELS = ["salt", "acid", "base"]
RHO = 1000.0  # kg/m3, MCAS constant density
KW = 1e-8  # (mol/m3)^2

# Lugo Table 1
FLOW = {"salt": 1.5e-5, "acid": 1.25e-5, "base": 1.5e-5}  # m3/s
VOLUME0 = {"salt": 2e-3, "acid": 1e-3, "base": 1e-3}  # m3
CONC0 = {
    "salt": {"Na_+": 3756, "Cl_-": 3756, "H_+": 1e-4, "OH_-": 1e-4},
    "acid": {j: 1e-4 for j in IONS},
    "base": {j: 1e-4 for j in IONS},
}
TEMPERATURE = 297.15  # 24 C
CURRENT_DENSITY = 600  # A/m2

# SI Table A1 (mol/m3)
TABLE_A1 = {
    "t_min": [0, 45, 90, 135, 180],
    "acid_exp": [0, 705.5, 1242.3, 1513.5, 1772.2],
    "acid_lugo": [0, 1009.6, 1480.1, 1691.2, 1770.8],
    "base_exp": [0, 933.3, 1529.3, 1860.4, 1949.4],
    "base_lugo": [0, 966.9, 1498.8, 1771.9, 1895.8],
}


class Tank:
    """Well-mixed tank holding moles of each component."""

    def __init__(self, volume, conc):
        water = (RHO * volume - sum(c * MW[j] * volume for j, c in conc.items())) / MW["H2O"]
        self.n = {"H2O": water}
        self.n.update({j: c * volume for j, c in conc.items()})

    @property
    def volume(self):
        return sum(self.n[k] * MW[k] for k in COMPS) / RHO

    def conc(self, j):
        return self.n[j] / self.volume

    def equilibrate(self):
        """Instantaneous H+ + OH- <-> H2O in the tank (stable quadratic root)."""
        v = self.volume
        ch, coh = self.n["H_+"] / v, self.n["OH_-"] / v
        a = ch - coh
        s = math.sqrt(a * a + 4 * KW)
        if a >= 0:
            ch_new = 0.5 * (a + s)
            coh_new = KW / ch_new
        else:
            coh_new = 0.5 * (s - a)
            ch_new = KW / coh_new
        xi = (ch - ch_new) * v  # mol of water formed
        self.n["H_+"] = ch_new * v
        self.n["OH_-"] = coh_new * v
        self.n["H2O"] += xi


HYDRATION_SETS = {
    # Culcasi et al. 2020 Eq 16 (Lugo ref [21]); model default
    "culcasi2020": {"Na_+": 6, "Cl_-": 8, "H_+": 1, "OH_-": 1},
    # Marcus 2015 Table 4.9 electrostriction set (D17)
    "marcus": {"Na_+": 2.9, "Cl_-": 1.7, "H_+": 2.6, "OH_-": 2.3},
}


def build_model(leak, finite_elements, basis, hydration="culcasi2020",
                transition_thickness=None, iem_permittivity=None, model="replica",
                **config):
    """Build the stack. ``iem_permittivity`` overrides eps_r of the AEM and
    CEM (None keeps the model default). ``config`` is passed to LugoBMED. ``transition_thickness``
    (m) overrides the BPM transition layer; 0 switches it off, None keeps the
    model default. ``model`` is "replica" (LugoBMED) or "updated"
    (LugoBMEDUpdated, which has no transport-number basis or replica
    switches; ``basis`` is then ignored)."""
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.props = MCASParameterBlock(
        solute_list=IONS,
        mw_data=MW,
        charge=CHARGE,
        activity_coefficient_model=ActivityCoefficientModel.ideal,
        density_calculation=DensityCalculation.constant,
    )
    if model == "updated":
        m.fs.stack = LugoBMEDUpdated(
            property_package=m.fs.props,
            finite_elements=finite_elements,
            has_bpm_transition_resistance=transition_thickness != 0,
            **config,
        )
    else:
        m.fs.stack = LugoBMED(
            property_package=m.fs.props,
            finite_elements=finite_elements,
            transport_number_basis=basis,
            has_bpm_transition_resistance=transition_thickness != 0,
            **config,
        )
    u = m.fs.stack
    if transition_thickness:
        u.bpm_transition_thickness.fix(transition_thickness)
    u.h_leakage_factor.fix(leak)
    if iem_permittivity is not None:
        for mem in ("AEM", "CEM"):
            u.relative_permittivity[mem].fix(iem_permittivity)
    for j, n in HYDRATION_SETS[hydration].items():
        u.hydration_number[j] = n
    u.current_density.fix(CURRENT_DENSITY)
    for ch in CHANNELS:
        port = getattr(u, f"inlet_{ch}")
        port.temperature[0].fix(TEMPERATURE)
        port.pressure[0].fix(101325)
    for j in IONS:
        m.fs.props.set_default_scaling("flow_mol_phase_comp", 1e2, index=("Liq", j))
    m.fs.props.set_default_scaling("flow_mol_phase_comp", 1, index=("Liq", "H2O"))
    # Trace H+/OH- (see equations doc, Section 14)
    for ch, j in [("acid", "OH_-"), ("base", "H_+"), ("salt", "OH_-"), ("salt", "H_+")]:
        for sb in getattr(u, ch).properties.values():
            iscale.set_scaling_factor(sb.flow_mol_phase_comp["Liq", j], 1e8)
    iscale.calculate_scaling_factors(m)
    return m


def set_inlets(u, tanks, warm_start=True, temperature=None):
    """Fix the stack inlets to the tank compositions (and temperature).

    With ``warm_start`` the previous solution along each channel is shifted by
    the change in its inlet flows and the property blocks are re-solved, which
    gives IPOPT a starting point close to the new solution.
    """
    for ch in CHANNELS:
        cv = getattr(u, ch)
        port = getattr(u, f"inlet_{ch}")
        if temperature is not None:
            port.temperature[0].fix(temperature)
            if warm_start:
                for sb in cv.properties.values():
                    sb.temperature.set_value(temperature)
        tank = tanks[ch]
        q_over_v = FLOW[ch] / tank.volume
        x0 = cv.length_domain.first()
        for k in COMPS:
            new = tank.n[k] * q_over_v
            old = value(port.flow_mol_phase_comp[0, "Liq", k])
            port.flow_mol_phase_comp[0, "Liq", k].fix(new)
            if warm_start:
                for x in cv.length_domain:
                    if x == x0:
                        continue
                    v = cv.properties[0, x].flow_mol_phase_comp["Liq", k]
                    if k in ("H_+", "OH_-"):
                        # trace ions: keep the ratio to the inlet
                        ratio = new / old if old > 0 else 1.0
                        v.set_value(max(value(v) + (new - old), 0.0)
                                    if value(v) > 10 * old else value(v) * ratio)
                    else:
                        v.set_value(max(value(v) + (new - old), 1e-20))
        if warm_start:
            cv.properties.initialize(outlvl=idaeslog.ERROR)


# Share of the stack Joule heat that heats the liquid. Calibrated: 0.25 gives
# 38.9 C at 180 min, the temperature implied by Lugo's Fig 3b ERS-resistance
# trend (McCleskey kappa(T) of 0.37 M Na2SO4), and R_BPM(180)/R_BPM(15) = 0.77
# against Lugo's 0.74. Peng et al. (2024) has no heat-loss term (fraction 1).
HEAT_FRACTION = 0.25
SUPPLY_VOLTAGE_MAX = 30.0  # V, Lugo Section 2.1 (NICE-POWER 30 V-30 A supply)


def joule_heat(u):
    """Ohmic heat of the stack main circuit, W: I^2 R_cell = I (V_cell - V_t)
    (Peng et al. 2024 Appendix D, Eqs D1-D2, summed over compartments and
    membranes; ducts and slots neglected as in Lugo Section 2.2.1).

    The ohmic voltage is capped at the supply's 30 V: in the first minutes the
    nearly ion-free acid and base give V ~ 1e5 V, which a 30 V supply cannot
    deliver."""
    v_ohm = value(u.voltage_cell[0] - u.thermal_voltage)
    return value(u.current[0]) * min(v_ohm, SUPPLY_VOLTAGE_MAX)


def heat_capacity_total(tanks, temperature):
    """Sum of m Cp over the three tanks, J/K (Laliberte 2009 Eqs 9-12)."""
    tc = temperature - 273.15
    total = 0.0
    for tank in tanks.values():
        masses = tank_electrolytes(tank.n, MW["H2O"])
        total += sum(masses.values()) * cp_solution(masses, tc) * 1e3
    return total


def record(u, tanks, t_s, temperature=TEMPERATURE, holdup=0.0):
    x1 = u.salt.length_domain.last()
    xs = list(u.salt.length_domain)
    row = {"t_min": t_s / 60, "T_C": temperature - 273.15}
    for ch in CHANNELS:
        row[f"V_{ch}_L"] = (tanks[ch].volume - holdup) * 1e3  # tank only
        for j in IONS:
            row[f"{ch}_{j}"] = tanks[ch].conc(j)
        row[f"{ch}_netcharge"] = sum(CHARGE[j] * tanks[ch].conc(j) for j in IONS)
    row["i_A_m2"] = value(u.current_density[0])
    row["Q_joule_W"] = joule_heat(u)
    row["V_applied"] = value(u.voltage_applied[0])
    row["V_cell"] = value(u.voltage_cell[0])
    row["V_m"] = value(u.voltage_membrane[0])
    if hasattr(u, "voltage_stack"):  # updated model: wire-to-wire voltage
        row["V_stack"] = value(u.voltage_stack[0])
    row["R_cell"] = value(u.resistance_cell_avg[0])
    row["R_AEM"] = value(u.resistance_membrane_avg[0, "AEM"])
    row["R_CEM"] = value(u.resistance_membrane_avg[0, "CEM"])
    row["R_BPM"] = value(u.resistance_bpm_avg[0])
    row["R_CEM_ERS"] = value(u.resistance_cem_ers_avg[0])
    for ch in CHANNELS:
        row[f"R_sol_{ch}"] = value(u.resistance_solution_avg[0, ch])
    row["R_DBL_sum"] = sum(value(v) for v in u.resistance_dbl_avg.values())
    row["CE_acid"] = value(u.current_efficiency_acid[0])
    row["CE_base"] = value(u.current_efficiency_base[0])
    row["bpm_t_salt"] = value(u.bpm_salt_trans_num[0, x1])
    for ch in CHANNELS:
        row[f"chargeflux_{ch}"] = sum(
            value(u.charge_flux_into_channel[0, x, ch]) for x in xs
        ) / len(xs)
    return row


def _solve(m, solver):
    """Warm-started solve; returns True on an optimal solution (loaded)."""
    res = solver.solve(m, load_solutions=False)
    if check_optimal_termination(res):
        m.solutions.load_from(res)
        return True
    return False


def limit_voltage(m, solver, v_max, i_prev, tol=0.02):
    """Supply voltage limit: with the stack solved at the set current, if
    V_applied > v_max, find the current density (A/m2) at which
    V_applied = v_max by bisection on ln(i). The model stays in
    constant-current form; only current_density is changed. Returns the
    current density used."""
    u = m.fs.stack
    i_set = value(u.current_density[0])
    if value(u.voltage_applied[0]) <= v_max:
        return i_set
    saved = [(v, v.value) for v in m.component_data_objects(ctx_var(), descend_into=True)]

    def v_at(i):
        u.current_density[0].fix(i)
        if not _solve(m, solver):
            try:  # far from the warm start: re-initialize at this current
                u.initialize(outlvl=idaeslog.CRITICAL)
                ok = _solve(m, solver)
            except Exception:
                ok = False
            if not ok:
                for var, val in saved:
                    var.set_value(val, skip_validation=True)
                return None
        return value(u.voltage_applied[0])

    hi = i_set
    lo = min(max(i_prev, 1e-6), i_set) * 0.5
    v_lo = v_at(lo)
    while v_lo is None or v_lo > v_max:
        lo *= 0.1
        if lo < 1e-9:
            raise RuntimeError("no current density meets the supply voltage limit")
        v_lo = v_at(lo)
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        v = v_at(mid)
        if v is None or v > v_max:
            hi = mid
        else:
            lo, v_lo = mid, v
            if v_max - v < tol:
                break
    if abs(value(u.current_density[0]) - lo) > 0:
        v_at(lo)
    return lo


def r_limited(rows):
    """True while the last step ran below the set current (start-up)."""
    return rows[-1]["i_A_m2"] < CURRENT_DENSITY - 1e-6


def ctx_var():
    from pyomo.environ import Var
    return Var


def run(leak=1.0, dt_min=1.0, t_end_min=180.0, finite_elements=5,
        basis=TransportNumberBasis.channel_face, out=None, verbose=True,
        hydration="culcasi2020", transition_thickness=None, salt_volume=None,
        heat_fraction=HEAT_FRACTION, iem_permittivity=None, model="replica",
        v_max=None, holdup=0.0, overrides=None, **config):
    """Quasi-steady batch run. ``heat_fraction`` switches the heat balance on:
    the tanks and stack share one temperature, heated by that fraction of the
    stack Joule heat (1 = Peng 2024 main circuit with no heat losses). None
    keeps the batch isothermal at TEMPERATURE. ``v_max`` (V) applies a
    supply voltage limit: while the stack needs more than v_max at
    CURRENT_DENSITY, it runs at the current that gives v_max (the 30 V-30 A
    supply of Lugo Section 2.1). None keeps constant current throughout.
    ``holdup`` (m3) is the liquid in each loop outside the tank (stack
    channels, tubing, pumps, probe cells), initially of the tank composition
    and well mixed with it; reported volumes are tank volumes. ``overrides``
    maps unit-model Var names to values to fix (e.g. electrode_voltage)."""
    m = build_model(leak, finite_elements, basis, hydration,
                    transition_thickness, iem_permittivity, model, **config)
    u = m.fs.stack
    for name, val in (overrides or {}).items():
        if "[" in name:  # indexed Var, e.g. relative_permittivity[CEM]
            base, idx = name[:-1].split("[")
            getattr(u, base)[idx].fix(val)
        else:
            getattr(u, name).fix(val)
    solver = get_solver()
    v0 = dict(VOLUME0)
    if salt_volume is not None:
        v0["salt"] = salt_volume
    tanks = {ch: Tank(v0[ch] + holdup, CONC0[ch]) for ch in CHANNELS}
    x0, x1 = u.salt.length_domain.first(), u.salt.length_domain.last()
    rows = []
    dt = dt_min * 60
    nsteps = int(round(t_end_min / dt_min))
    tic = wallclock.time()
    temp = TEMPERATURE
    i_now = CURRENT_DENSITY
    for k in range(nsteps + 1):
        t_s = k * dt
        set_inlets(u, tanks, warm_start=k > 0,
                   temperature=temp if heat_fraction is not None else None)
        if k == 0:
            u.initialize(outlvl=idaeslog.WARNING)
            res = solver.solve(m)
        else:
            res = solver.solve(m, load_solutions=False)
            if check_optimal_termination(res):
                m.solutions.load_from(res)
            else:
                print(f"  step at t={t_s/60:.1f} min: warm start failed, re-initializing")
                set_inlets(u, tanks, warm_start=False,
                           temperature=temp if heat_fraction is not None else None)
                u.initialize(outlvl=idaeslog.WARNING)
                res = solver.solve(m)
        if not check_optimal_termination(res):
            raise RuntimeError(f"Stack solve failed at t = {t_s/60:.1f} min")
        if v_max is not None:
            i_now = limit_voltage(m, solver, v_max, i_now)
        rows.append(record(u, tanks, t_s, temp, holdup))
        if verbose and (k % 15 == 0 or r_limited(rows)):
            r = rows[-1]
            print(
                f"t={r['t_min']:6.1f} min  H+acid={r['acid_H_+']:8.1f}  "
                f"OH-base={r['base_OH_-']:8.1f}  V={r['V_applied']:10.2f}  "
                f"T={r["T_C"]:5.1f} C  i={r["i_A_m2"]:7.2f}  "
                f"[{wallclock.time()-tic:.0f} s]",
                flush=True,
            )
        if k == nsteps:
            break
        u.current_density[0].fix(CURRENT_DENSITY)
        # Forward-Euler heat balance on the well-mixed liquid inventory
        if heat_fraction is not None:
            temp += heat_fraction * joule_heat(u) * dt / heat_capacity_total(tanks, temp)
        # Forward-Euler tank update: tank gains outlet, loses inlet
        for ch in CHANNELS:
            cv = getattr(u, ch)
            for kk in COMPS:
                fin = value(cv.properties[0, x0].flow_mol_phase_comp["Liq", kk])
                fout = value(cv.properties[0, x1].flow_mol_phase_comp["Liq", kk])
                tanks[ch].n[kk] = max(tanks[ch].n[kk] + (fout - fin) * dt, 0.0)
            tanks[ch].equilibrate()
    if out:
        with open(out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--leak", type=float, default=1.0, help="H+ leakage factor xi_H+")
    p.add_argument("--dt", type=float, default=1.0, help="time step, min")
    p.add_argument("--tend", type=float, default=180.0, help="end time, min")
    p.add_argument("--fe", type=int, default=5, help="finite elements")
    p.add_argument(
        "--basis",
        default="channel_face",
        choices=[b.name for b in TransportNumberBasis],
    )
    p.add_argument("--hydration", default="culcasi2020", choices=list(HYDRATION_SETS))
    p.add_argument("--tn-ions", default="all_ions",
                   choices=[b.name for b in IEMTransportIons])
    p.add_argument("--bpm-split", default="selectivity",
                   choices=[b.name for b in BPMSaltSplit])
    p.add_argument("--bpm-ilim", default="strathmann",
                   choices=[b.name for b in BPMLimitingCurrent])
    p.add_argument("--transition", type=float, default=None,
                   help="BPM transition-layer thickness 2l in nm (0 = off; "
                   "default: model value, 6.7 nm)")
    p.add_argument("--salt-v0", type=float, default=None,
                   help="initial salt tank volume, L (Table 1: 2)")
    p.add_argument("--heat-fraction", type=float, default=HEAT_FRACTION,
                   help="fraction of the stack Joule heat that heats the "
                   "liquid (1 = no losses; default 0.25, calibrated)")
    p.add_argument("--isothermal", action="store_true",
                   help="no heat balance: batch stays at 24 C")
    p.add_argument("--eps-iem", type=float, default=None,
                   help="relative permittivity of the AEM and CEM "
                   "(default: model value)")
    p.add_argument("--model", default="replica", choices=["replica", "updated"],
                   help="LugoBMED (replica) or LugoBMEDUpdated")
    p.add_argument("--v-max", type=float, default=None,
                   help="supply voltage limit, V (Lugo: 30 V supply); "
                   "default: constant current throughout")
    p.add_argument("--holdup", type=float, default=0.0,
                   help="loop hold-up outside each tank, L (default 0)")
    p.add_argument("--v-el", type=float, default=None,
                   help="electrode voltage V_el, V (default: model value, 4 V)")
    p.add_argument("--eps-aem", type=float, default=None,
                   help="relative permittivity of the AEM only")
    p.add_argument("--eps-cem", type=float, default=None,
                   help="relative permittivity of the CEM only")
    p.add_argument("--v-t", type=float, default=None,
                   help="thermal voltage V_t, V (default: model value, 0.3 V)")
    p.add_argument("--membrane-diffusivity", default=None, choices=["lugo", "kamcev"],
                   help="updated model: diffusivity model of all membranes (default: model default)")
    p.add_argument("--alpha-aem", type=float, default=None,
                   help="updated model, kamcev: condensed-counter-ion mobility alpha, AEM")
    p.add_argument("--alpha-cem", type=float, default=None,
                   help="updated model, kamcev: condensed-counter-ion mobility alpha, CEM")
    p.add_argument("--out", default=None, help="CSV output path")
    a = p.parse_args()
    replica_switches = ({} if a.membrane_diffusivity is None
                        else {"membrane_diffusivity_model": a.membrane_diffusivity}) \
        if a.model == "updated" else dict(
        iem_transport_ions=IEMTransportIons[a.tn_ions],
        bpm_salt_split=BPMSaltSplit[a.bpm_split],
        bpm_limiting_current=BPMLimitingCurrent[a.bpm_ilim])
    run(a.leak, a.dt, a.tend, a.fe, TransportNumberBasis[a.basis], a.out,
        hydration=a.hydration,
        transition_thickness=None if a.transition is None else a.transition * 1e-9,
        salt_volume=None if a.salt_v0 is None else a.salt_v0 * 1e-3,
        heat_fraction=None if a.isothermal else a.heat_fraction,
        iem_permittivity=a.eps_iem, model=a.model, v_max=a.v_max, holdup=a.holdup * 1e-3,
        overrides={k: v for k, v in [("electrode_voltage", a.v_el),
                                     ("thermal_voltage", a.v_t),
                                     ("relative_permittivity[AEM]", a.eps_aem),
                                     ("relative_permittivity[CEM]", a.eps_cem),
                                     ("condensed_mobility_factor[AEM]", a.alpha_aem),
                                     ("condensed_mobility_factor[CEM]", a.alpha_cem)]
                   if v is not None},
        **replica_switches)
