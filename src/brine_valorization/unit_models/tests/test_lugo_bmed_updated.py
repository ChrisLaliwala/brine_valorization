"""Tests for the electroneutral update of the Lugo BMED model
(lugo_bmed_updated.py)."""

import math

import pytest

from pyomo.environ import assert_optimal_termination, value
from pyomo.util.check_units import assert_units_consistent

from idaes.core.util.model_statistics import degrees_of_freedom

from watertap.core.solvers import get_solver

from brine_valorization.unit_models.lugo_bmed_updated import (
    LugoBMEDUpdated,
    _goldman,
)
from brine_valorization.unit_models.tests.test_lugo_bmed import (
    IONS,
    MID,
    START,
    build,
    total_flow,
)

F = 96485.33212
CHANNELS = ["salt", "acid", "base"]


@pytest.mark.core
def test_goldman_factor():
    """g(y) = y/(1 - e^-y): g(0) = 1 (Fick limit) and g(y) - g(-y) = y."""
    assert value(_goldman(0.0)) == pytest.approx(1, rel=1e-5)
    for y in [-30.0, -2.0, 0.5, 8.0, 40.0]:
        assert value(_goldman(y) - _goldman(-y)) == pytest.approx(y, rel=1e-5)
    assert value(_goldman(-40.0)) == pytest.approx(40 * math.exp(-40), rel=1e-4)


@pytest.mark.core
@pytest.mark.component
def test_build_dof_units():
    m = build(MID, unit_class=LugoBMEDUpdated)
    assert degrees_of_freedom(m) == 0
    assert_units_consistent(m)


@pytest.fixture(scope="module")
def solved_mid():
    m = build(MID, finite_elements=2, unit_class=LugoBMEDUpdated)
    m.fs.unit.initialize()
    res = get_solver().solve(m)
    assert_optimal_termination(res)
    return m


@pytest.fixture(scope="module")
def solved_mid_ideal():
    """Ideal Donnan with the counter-ion electrostatic factor for co-ions (the
    Donnan-Manning checks are in test_lugo_bmed_options.py)."""
    m = build(MID, finite_elements=2, unit_class=LugoBMEDUpdated,
              has_nonideal_donnan=False, has_manning_coion_diffusivity=False)
    m.fs.unit.initialize()
    assert_optimal_termination(get_solver().solve(m))
    return m


@pytest.mark.core
@pytest.mark.component
def test_electroneutral_and_conservative(solved_mid):
    """Every membrane carries i, no net charge enters any channel, and Na+,
    Cl- and (H+ - OH-) are conserved over the stack."""
    u = solved_mid.fs.unit
    i = value(u.current_density[0])
    for x in u.salt.length_domain:
        for m in ["AEM", "CEM"]:
            q = F * sum(
                c * value(u.flux_ion[0, x, m, j])
                for j, c in zip(IONS, [1, -1, 1, -1])
            )
            assert q == pytest.approx(i, rel=1e-6)
        for ch in CHANNELS:
            assert value(u.charge_flux_into_channel[0, x, ch]) == pytest.approx(
                0, abs=1e-6 * i
            )
    for j in ["Na_+", "Cl_-"]:
        assert total_flow(u, j, "out") == pytest.approx(total_flow(u, j, "in"), rel=1e-6)
    d_in = total_flow(u, "H_+", "in") - total_flow(u, "OH_-", "in")
    d_out = total_flow(u, "H_+", "out") - total_flow(u, "OH_-", "out")
    assert d_out == pytest.approx(d_in, abs=1e-9)


@pytest.mark.core
@pytest.mark.component
def test_donnan_and_voltage(solved_mid_ideal):
    """Donnan: membrane electroneutrality and C_ct C_co = C_ct^b C_co^b (the
    ideal 1:1 Donnan product, Lugo Eq 3 for a neutral bulk); the IEM voltage
    is Donnan + internal drop; the counter-ions carry most of the current."""
    u = solved_mid_ideal.fs.unit
    x1 = u.salt.length_domain.last()
    cat, an = ["Na_+", "H_+"], ["Cl_-", "OH_-"]
    for m, ch in [("CEM", "salt"), ("AEM", "salt"), ("CEM", "base"), ("AEM", "acid")]:
        X = value(u.fixed_charge[m])
        ct_ions, co_ions = (cat, an) if m == "CEM" else (an, cat)
        props = getattr(u, ch).properties[0, x1]
        bulk = {j: value(props.conc_mol_phase_comp["Liq", j]) for j in IONS}
        cm = {j: value(u.conc_membrane[0, x1, m, ch, j]) for j in IONS}
        ct, co = sum(cm[j] for j in ct_ions), sum(cm[j] for j in co_ions)
        assert ct - co == pytest.approx(X, rel=1e-6)
        assert ct * co == pytest.approx(
            sum(bulk[j] for j in ct_ions) * sum(bulk[j] for j in co_ions), rel=1e-6
        )
    for m in ["AEM", "CEM"]:
        assert 0.8 < value(u.counter_ion_current_share[0, x1, m]) <= 1
        r = value(u.resistance_membrane[0, x1, m])
        assert 1e-4 < r < 2e-3
    v_parts = value(u.voltage_cell_x[0, x1] + u.voltage_membrane_x[0, x1] + u.electrode_voltage)
    assert value(u.voltage_applied_x[0, x1]) == pytest.approx(v_parts, rel=1e-9)
    assert 10 < value(u.voltage_applied[0]) < 30
    # wire-to-wire stack voltage + ERS drops + V_t + V_el = V_applied
    i = value(u.current_density[0])
    v_split = value(
        u.voltage_stack_x[0, x1] + 2 * u.resistance_ers[0, x1] * i
        + u.thermal_voltage + u.electrode_voltage
    )
    assert value(u.voltage_applied_x[0, x1]) == pytest.approx(v_split, rel=1e-9)


@pytest.mark.core
@pytest.mark.component
def test_solve_batch_start_lumped():
    """Start of the batch: nearly ion-free acid and base, still feasible
    (the replica needs channel_face transport numbers for this)."""
    m = build(START, finite_elements=1, trace_scaling=1e8, unit_class=LugoBMEDUpdated)
    u = m.fs.unit
    u.initialize()
    res = get_solver().solve(m)
    assert_optimal_termination(res)
    x1 = u.salt.length_domain.last()
    h = value(u.acid.properties[0, x1].conc_mol_phase_comp["Liq", "H_+"])
    oh = value(u.base.properties[0, x1].conc_mol_phase_comp["Liq", "OH_-"])
    assert 10 < h < 100
    assert 10 < oh < 100
    for ch in CHANNELS:
        for j in IONS:
            assert value(getattr(u, f"outlet_{ch}").flow_mol_phase_comp[0, "Liq", j]) >= 0
