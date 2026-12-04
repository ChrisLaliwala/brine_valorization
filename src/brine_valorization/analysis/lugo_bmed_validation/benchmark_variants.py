"""
Complexity / robustness / accuracy benchmark for variants of LugoBMEDUpdated.

Each model change is judged on three things:

1. Size: number of variables and equality constraints of the stack model.
2. Robustness:
   a. Cold-start stress test. The stack is built, initialized with its own
      ``initialize()`` routine and solved, from scratch, at N conditions
      drawn by Latin-hypercube sampling (fixed seed) over a range wider than
      the Lugo batch:
        salt NaCl 0.5-5 M; acid HCl 1e-3-2.5 M with NaCl 0-0.3 M;
        base NaOH 1e-3-2.5 M with NaCl 0-0.3 M; T 15-50 C;
        i 100-1000 A/m2.
      Recorded per point: success of initialize + solve, IPOPT iterations
      and wall time.
   b. Batch run (the calibrated Lugo case): IPOPT iterations per time step,
      warm-start failures (steps that needed a re-initialization) and total
      wall time.
3. Accuracy: the score_runs.py metrics of the batch run against the
   experiment (acid / base MARD, V_applied and V_stack MAD, volumes).

Usage:
    python benchmark_variants.py baseline kw_t ... --n 40 --out-dir DIR

Variants are defined in VARIANTS below as (config, overrides). Results go to
DIR/<variant>_stress.csv, DIR/<variant>_batch.csv and DIR/summary.csv.
"""

import argparse
import csv
import os
import random
import re
import time as wallclock

from pyomo.common.tee import capture_output
from pyomo.environ import check_optimal_termination, value
from idaes.core.util.model_statistics import (
    number_variables,
    number_activated_equalities,
    degrees_of_freedom,
)
import idaes.logger as idaeslog
from watertap.core.solvers import get_solver

import lugo_batch as lb
from score_runs import score

# The calibrated batch case of lugo_bmed_updated.md Section 3.4
BATCH = dict(model="updated", heat_fraction=0.25, holdup=3e-4, v_max=30.0,
             finite_elements=5, dt_min=1.0)
CAL_LEAK = 8.0

# Ideal Donnan, counter-ion electrostatic factor for co-ions (the model
# before the non-ideal options were adopted as defaults)
IDEAL = {"has_nonideal_donnan": False, "membrane_diffusivity_model": "lugo"}

# name -> (LugoBMEDUpdated config, Var overrides, xi_H+)
VARIANTS = {
    "baseline": (IDEAL, {}, CAL_LEAK),
    "kw_t": ({**IDEAL, "has_kw_temperature_dependence": True}, {}, CAL_LEAK),
    # K_w(T) with 2l rescaled by sqrt(K_w(30 C)/K_w(25 C)) = 1.21 so that the
    # mean transition resistance matches the calibration at 25 C
    "kw_t_refit": ({**IDEAL, "has_kw_temperature_dependence": True},
                   {"bpm_transition_thickness": 5.45e-9}, CAL_LEAK),
    # mechanistic H+ leakage, xi_H+ = 1. "mcd" and "nid_mcd" were run, for
    # the results in lugo_bmed_updated.md Section 3.7, with the earlier
    # co-ion-only Manning-Meares form; they now use Kamcev Eqs 16-17 for all
    # ions (membrane_diffusivity_model="kamcev", alpha = 0)
    "nid": ({"has_nonideal_donnan": True, "membrane_diffusivity_model": "lugo"},
            {}, 1.0),
    "mcd": ({"has_nonideal_donnan": False, "membrane_diffusivity_model": "kamcev"},
            {}, 1.0),
    "nid_mcd": ({"has_nonideal_donnan": True, "membrane_diffusivity_model": "kamcev"},
                {}, 1.0),
    # step 3: solution activities in the Donnan and BPM potentials
    "act": ({"has_activity_potentials": True}, {}, 1.0),
    # one diffusivity theory for all AEM/CEM ions (Section 3.10): Lugo
    # exp(-O z^2), or Kamcev Eqs 16-17 with alpha = 0 or Kamcev Table 2 alpha
    "lugo_all": ({"membrane_diffusivity_model": "lugo"}, {}, 1.0),
    "kamcev_a0": ({"membrane_diffusivity_model": "kamcev"}, {}, 1.0),
    "kamcev_tab2": ({"membrane_diffusivity_model": "kamcev"},
                    {"condensed_mobility_factor[AEM]": 0.38,
                     "condensed_mobility_factor[CEM]": 0.68}, 1.0),
}

_ITER = re.compile(r"Number of Iterations\.+:\s*(\d+)")


def solve_counted(solver, m, **kw):
    """Solve with IPOPT output captured; returns (results, iterations)."""
    with capture_output() as out:
        res = solver.solve(m, tee=True, **kw)
    hits = _ITER.findall(out.getvalue())
    return res, int(hits[-1]) if hits else -1


def sample_points(n, seed=1):
    """Latin-hypercube sample of stack inlet conditions."""
    rng = random.Random(seed)
    ranges = {
        "c_salt": (500, 5000),          # mol/m3 NaCl
        "log_c_acid": (0.0, 3.4),       # log10 mol/m3 HCl (1-2500)
        "na_acid": (0, 300),
        "log_c_base": (0.0, 3.4),
        "cl_base": (0, 300),
        "T_C": (15, 50),
        "i": (100, 1000),
    }
    cols = {}
    for k, (lo, hi) in ranges.items():
        bins = [(j + rng.random()) / n for j in range(n)]
        rng.shuffle(bins)
        cols[k] = [lo + b * (hi - lo) for b in bins]
    return [{k: cols[k][j] for k in ranges} for j in range(n)]


def point_tanks(p):
    kw = 1e-8
    ca, cb = 10 ** p["log_c_acid"], 10 ** p["log_c_base"]
    conc = {
        "salt": {"Na_+": p["c_salt"], "Cl_-": p["c_salt"], "H_+": 1e-4, "OH_-": 1e-4},
        "acid": {"Na_+": p["na_acid"] + 1e-4, "Cl_-": ca + p["na_acid"],
                 "H_+": ca, "OH_-": kw / ca},
        "base": {"Na_+": cb + p["cl_base"], "Cl_-": p["cl_base"] + 1e-4,
                 "H_+": kw / cb, "OH_-": cb},
    }
    return {ch: lb.Tank(lb.VOLUME0[ch], conc[ch]) for ch in lb.CHANNELS}


def apply(m, config_overrides, leak):
    u = m.fs.stack
    for name, val in config_overrides.items():
        if "[" in name:
            base, idx = name[:-1].split("[")
            getattr(u, base)[idx].fix(val)
        else:
            getattr(u, name).fix(val)
    u.h_leakage_factor.fix(leak)


def stress(variant, n, out_csv):
    config, overrides, leak = VARIANTS[variant]
    solver = get_solver()
    rows = []
    size = None
    for j, p in enumerate(sample_points(n)):
        m = lb.build_model(leak, BATCH["finite_elements"], None, model="updated", **config)
        apply(m, overrides, leak)
        u = m.fs.stack
        u.current_density.fix(p["i"])
        lb.set_inlets(u, point_tanks(p), warm_start=False, temperature=273.15 + p["T_C"])
        if size is None:
            size = (number_variables(m), number_activated_equalities(m), degrees_of_freedom(m))
        tic = wallclock.time()
        ok, its, err = False, -1, ""
        try:
            u.initialize(outlvl=idaeslog.CRITICAL)
            res, its = solve_counted(solver, m)
            ok = check_optimal_termination(res)
            if not ok:
                err = str(res.solver.termination_condition)
        except Exception as e:  # initialization failure
            err = type(e).__name__
        rows.append({**p, "ok": int(ok), "iters": its,
                     "time_s": wallclock.time() - tic, "err": err})
        print(f"  {variant} stress {j + 1}/{n}: ok={ok} its={its} "
              f"t={rows[-1]['time_s']:.1f}s {err}", flush=True)
    jump(variant, rows)
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return rows, size


# Reference state for the jump test: the Lugo batch at about 90 min
REF_POINT = {"c_salt": 3700, "log_c_acid": 3.1, "na_acid": 25, "log_c_base": 3.18,
             "cl_base": 60, "T_C": 30, "i": 600}


def jump(variant, rows):
    """Basin-of-attraction test: solve each sample point directly from the
    converged reference state, without re-initialization (adds jump_ok,
    jump_iters to rows)."""
    from pyomo.environ import Var
    config, overrides, leak = VARIANTS[variant]
    solver = get_solver()
    m = lb.build_model(leak, BATCH["finite_elements"], None, model="updated", **config)
    apply(m, overrides, leak)
    u = m.fs.stack
    u.current_density.fix(REF_POINT["i"])
    lb.set_inlets(u, point_tanks(REF_POINT), warm_start=False,
                  temperature=273.15 + REF_POINT["T_C"])
    u.initialize(outlvl=idaeslog.CRITICAL)
    if not check_optimal_termination(solver.solve(m)):
        raise RuntimeError("reference point failed")
    ref = [(v, v.value) for v in m.component_data_objects(Var, descend_into=True)
           if not v.fixed]
    for r in rows:
        for v, val in ref:
            v.set_value(val, skip_validation=True)
        u.current_density.fix(r["i"])
        lb.set_inlets(u, point_tanks(r), warm_start=False, temperature=273.15 + r["T_C"])
        try:
            res, its = solve_counted(solver, m)
            ok = check_optimal_termination(res)
        except Exception:
            ok, its = False, -1
        r["jump_ok"], r["jump_iters"] = int(ok), its


class CountingSolver:
    """Wraps the IPOPT solver to count iterations and calls in a batch run."""

    def __init__(self):
        self.inner = get_solver()
        self.calls, self.iters = 0, 0

    def solve(self, m, **kw):
        res, its = solve_counted(self.inner, m, **kw)
        self.calls += 1
        self.iters += max(its, 0)
        return res


def batch(variant, out_csv):
    config, overrides, leak = VARIANTS[variant]
    counter = CountingSolver()
    orig = lb.get_solver
    lb.get_solver = lambda: counter
    captured = {}
    tic = wallclock.time()
    try:
        with capture_output() as out:
            lb.run(leak=leak, dt_min=BATCH["dt_min"], finite_elements=BATCH["finite_elements"],
                   model="updated", heat_fraction=BATCH["heat_fraction"],
                   holdup=BATCH["holdup"], v_max=BATCH["v_max"], out=out_csv,
                   verbose=False, overrides=overrides, **config)
        log = out.getvalue()
        captured["ok"] = 1
    except Exception as e:
        log = str(e)
        captured["ok"] = 0
    finally:
        lb.get_solver = orig
    captured.update(
        wall_s=wallclock.time() - tic,
        solves=counter.calls,
        iters=counter.iters,
        reinit=log.count("re-initializing"),
    )
    return captured


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("variants", nargs="+", choices=list(VARIANTS))
    p.add_argument("--n", type=int, default=40, help="stress-test points")
    p.add_argument("--out-dir", default="benchmark")
    p.add_argument("--skip-batch", action="store_true")
    a = p.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    summ_path = os.path.join(a.out_dir, "summary.csv")
    summary = []
    for v in a.variants:
        rows, size = stress(v, a.n, os.path.join(a.out_dir, f"{v}_stress.csv"))
        okr = [r for r in rows if r["ok"]]
        s = {
            "variant": v, "n_var": size[0], "n_eq": size[1], "dof": size[2],
            "stress_ok": f"{len(okr)}/{len(rows)}",
            "stress_iters_med": sorted(r["iters"] for r in okr)[len(okr) // 2] if okr else "",
            "stress_time_med": round(sorted(r["time_s"] for r in okr)[len(okr) // 2], 2) if okr else "",
            "jump_ok": f"{sum(r['jump_ok'] for r in rows)}/{len(rows)}",
            "jump_iters_med": sorted(r["jump_iters"] for r in rows if r["jump_ok"])[
                sum(r["jump_ok"] for r in rows) // 2] if any(r["jump_ok"] for r in rows) else "",
        }
        if not a.skip_batch:
            bcsv = os.path.join(a.out_dir, f"{v}_batch.csv")
            b = batch(v, bcsv)
            s.update({f"batch_{k}": (round(x, 1) if isinstance(x, float) else x)
                      for k, x in b.items()})
            if b["ok"]:
                sc = score(lb_load(bcsv))
                for k in ("acid_mard_exp", "base_mard_exp", "V_applied_exp_mad",
                          "V_stack_exp_mad", "V_stack_45", "V_stack_180",
                          "dV_salt", "dV_acid", "dV_base", "T_180"):
                    s[k] = round(sc.get(k, float("nan")), 3)
        print(s, flush=True)
        summary.append(s)
    keys = list(dict.fromkeys(k for s in summary for k in s))
    with open(summ_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(summary)


def lb_load(path):
    from score_runs import load
    return load(path)


if __name__ == "__main__":
    main()
