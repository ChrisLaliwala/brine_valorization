"""Calibrated Lugo batch (lugo_batch.run) for membrane_diffusivity_model="kamcev"
with a condensed-counter-ion mobility alpha > 0 (lugo_bmed_updated.md
Section 3.10).

    python run_kamcev_alpha.py ALPHA_AEM ALPHA_CEM OUT.csv
    python run_kamcev_alpha.py 0.38 0.68 results/kamcev_tab2.csv

ALPHA_AEM also applies to the BPM anion-exchange layer and ALPHA_CEM to the
cation-exchange layer (Kamcev Table 2: AR103 0.38, CR61 0.68).

Initialization starts at alpha = 0 and steps alpha up. At t = 0 (deionized
acid and base, ~1e5 V at 600 A/m2) the supply-limit search is done at
alpha = 0, as in the alpha = 0 batch, and alpha is then stepped to its
target at the current found. The solved states are the same model at the
target alpha; only the path to them differs."""
import sys
sys.path.insert(0, ".")
from pyomo.environ import value, check_optimal_termination
from watertap.core.solvers import get_solver
import lugo_batch as LB
from brine_valorization.unit_models.lugo_bmed_updated import LugoBMEDUpdatedData

ALPHA = {"AEM": float(sys.argv[1]), "AEL": float(sys.argv[1]),
         "CEM": float(sys.argv[2]), "CEL": float(sys.argv[2])}

def step_alpha(u, solver, n=20):
    for k in range(1, n + 1):
        for mm, v in ALPHA.items():
            u.condensed_mobility_factor[mm].fix(v * k / n)
        res = solver.solve(u)
        if not check_optimal_termination(res):
            raise RuntimeError(f"alpha continuation failed at {k}/{n}")

orig_init = LugoBMEDUpdatedData.initialize_build
def init(self, *a, **k):
    for mm in ALPHA:
        self.condensed_mobility_factor[mm].fix(0)
    res = orig_init(self, *a, **k)
    step_alpha(self, get_solver())
    return res
LugoBMEDUpdatedData.initialize_build = init

orig_limit = LB.limit_voltage
calls = {"n": 0}
def limit(m, solver, v_max, i_prev, **kw):
    calls["n"] += 1
    u = m.fs.stack
    if calls["n"] > 1 or value(u.voltage_applied[0]) <= v_max:
        return orig_limit(m, solver, v_max, i_prev, **kw)
    for mm in ALPHA:
        u.condensed_mobility_factor[mm].fix(0)
    assert check_optimal_termination(solver.solve(m))
    LugoBMEDUpdatedData.initialize_build = orig_init   # alpha = 0 path
    try:
        i = orig_limit(m, solver, v_max, i_prev, **kw)
    finally:
        LugoBMEDUpdatedData.initialize_build = init
    step_alpha(u, solver)
    print(f"t=0: supply limit at alpha=0 gives i={i:.4g}; V at target alpha = "
          f"{value(u.voltage_applied[0]):.3f}", flush=True)
    return i
LB.limit_voltage = limit

LB.run(1.0, 1.0, 180.0, 5, None, sys.argv[3], heat_fraction=0.25, model="updated",
       v_max=30.0, holdup=3e-4, membrane_diffusivity_model="kamcev",
       overrides={f"condensed_mobility_factor[{k}]": v for k, v in ALPHA.items()})
