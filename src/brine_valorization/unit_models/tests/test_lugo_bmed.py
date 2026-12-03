"""Tests for the Lugo et al. (2026) BMED stack model (lugo_bmed.py)."""

import pytest

from pyomo.environ import (
    ConcreteModel,
    assert_optimal_termination,
    value,
)
from pyomo.util.check_units import assert_units_consistent

from idaes.core import FlowsheetBlock
from idaes.core.util.model_statistics import degrees_of_freedom
import idaes.core.util.scaling as iscale

from watertap.core.solvers import get_solver
from watertap.property_models.multicomp_aq_sol_prop_pack import (
    MCASParameterBlock,
    ActivityCoefficientModel,
    DensityCalculation,
)

from brine_valorization.unit_models.lugo_bmed import (
    LugoBMED,
    TransportNumberBasis,
    IEMTransportIons,
    BPMSaltSplit,
    BPMLimitingCurrent,
    mccleskey_conductivity,
)

IONS = ["Na_+", "Cl_-", "H_+", "OH_-"]
MW = {"H2O": 18.015e-3, "Na_+": 22.99e-3, "Cl_-": 35.45e-3, "H_+": 1.008e-3, "OH_-": 17.007e-3}
CHARGE = {"Na_+": 1, "Cl_-": -1, "H_+": 1, "OH_-": -1}
# Table 1 flowrates (m3/s)
FLOW = {"salt": 1.5e-5, "acid": 1.25e-5, "base": 1.5e-5}
# Mid-batch state (mol/m3), roughly Lugo Fig 2 at ~45 min
MID = {
    "salt": {"Na_+": 3000, "Cl_-": 3000, "H_+": 50, "OH_-": 1e-4},
    "acid": {"Na_+": 20, "Cl_-": 1020, "H_+": 1000, "OH_-": 1e-8},
    "base": {"Na_+": 1020, "Cl_-": 20, "H_+": 1e-8, "OH_-": 1000},
}
# Start of the batch (Table 1)
START = {
    "salt": {"Na_+": 3756, "Cl_-": 3756, "H_+": 1e-4, "OH_-": 1e-4},
    "acid": {j: 1e-4 for j in IONS},
    "base": {j: 1e-4 for j in IONS},
}


def build(conc, finite_elements=2, trace_scaling=None, unit_class=None, **kwargs):
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.props = MCASParameterBlock(
        solute_list=IONS,
        mw_data=MW,
        charge=CHARGE,
        activity_coefficient_model=ActivityCoefficientModel.ideal,
        density_calculation=DensityCalculation.constant,
    )
    m.fs.unit = (unit_class or LugoBMED)(
        property_package=m.fs.props, finite_elements=finite_elements, **kwargs
    )
    u = m.fs.unit
    for ch in ["salt", "acid", "base"]:
        port = getattr(u, f"inlet_{ch}")
        port.temperature[0].fix(297.15)
        port.pressure[0].fix(101325)
        q = FLOW[ch]
        for j, c in conc[ch].items():
            port.flow_mol_phase_comp[0, "Liq", j].fix(c * q)
        water_mass = 1000 * q - sum(c * MW[j] * q for j, c in conc[ch].items())
        port.flow_mol_phase_comp[0, "Liq", "H2O"].fix(water_mass / MW["H2O"])
    for j in IONS:
        m.fs.props.set_default_scaling("flow_mol_phase_comp", 1e2, index=("Liq", j))
    m.fs.props.set_default_scaling("flow_mol_phase_comp", 1, index=("Liq", "H2O"))
    if trace_scaling:
        # Minority H+/OH- are ~K_w/C after recombination; give them large
        # scaling factors so IPOPT resolves them.
        for ch, j in [("acid", "OH_-"), ("base", "H_+"), ("salt", "OH_-"), ("salt", "H_+")]:
            for sb in getattr(u, ch).properties.values():
                iscale.set_scaling_factor(sb.flow_mol_phase_comp["Liq", j], trace_scaling)
    iscale.calculate_scaling_factors(m)
    return m


def total_flow(u, j, end):
    x = u.salt.length_domain.first() if end == "in" else u.salt.length_domain.last()
    return sum(
        value(getattr(u, ch).properties[0, x].flow_mol_phase_comp["Liq", j])
        for ch in ["salt", "acid", "base"]
    )


@pytest.mark.core
def test_mccleskey_conductivity():
    # Equations doc 5.2 table, 24 C (mS/cm -> S/m is /10)
    assert mccleskey_conductivity({"Na_+": 1, "Cl_-": 1}, 24) == pytest.approx(8.3, rel=0.02)
    assert mccleskey_conductivity({"H_+": 1, "Cl_-": 1}, 24) == pytest.approx(34.0, rel=0.02)
    assert mccleskey_conductivity({"Na_+": 1, "OH_-": 1}, 24) == pytest.approx(17.7, rel=0.02)


@pytest.mark.core
@pytest.mark.component
def test_build_dof_units():
    m = build(MID, finite_elements=1)
    u = m.fs.unit
    assert degrees_of_freedom(m) == 0
    assert_units_consistent(m)
    for ch in ["salt", "acid", "base"]:
        assert hasattr(u, f"inlet_{ch}") and hasattr(u, f"outlet_{ch}")
    # Mackie-Meares structure, Table 1 membranes
    assert value(u.fixed_charge["CEM"]) == pytest.approx(7400, rel=1e-6)
    assert value(u.water_volume_fraction["CEM"]) == pytest.approx(0.2966, rel=1e-3)


@pytest.fixture(scope="module")
def solved_mid():
    m = build(MID, finite_elements=2)
    m.fs.unit.initialize()
    res = get_solver().solve(m)
    assert_optimal_termination(res)
    return m


@pytest.mark.core
@pytest.mark.component
def test_solve_mid_batch(solved_mid):
    u = solved_mid.fs.unit
    x1 = u.salt.length_domain.last()
    c = lambda ch, j: value(getattr(u, ch).properties[0, x1].conc_mol_phase_comp["Liq", j])
    # Acid and base are produced; salt is depleted
    assert c("acid", "H_+") > MID["acid"]["H_+"]
    assert c("base", "OH_-") > MID["base"]["OH_-"]
    assert c("salt", "Na_+") < MID["salt"]["Na_+"]
    # Recombination keeps the minority ion at ~K_w / C
    assert c("acid", "OH_-") < 1e-3
    assert c("base", "H_+") < 1e-3
    # Voltages: V_m ~ 4 V (Fig 3a); applied voltage is the sum of its parts
    assert 3.0 < value(u.voltage_membrane[0]) < 5.0
    assert value(u.voltage_applied[0]) == pytest.approx(
        value(u.voltage_cell[0] + u.voltage_membrane[0] + u.electrode_voltage), rel=1e-9
    )
    # Current efficiencies are fractions
    assert 0 < value(u.current_efficiency_acid[0]) < 1
    assert 0 < value(u.current_efficiency_base[0]) < 1
    # BPM is far above its limiting current, so salt leakage is small
    assert 0 < value(u.bpm_salt_trans_num[0, x1]) < 0.1
    u.report()


@pytest.mark.core
@pytest.mark.component
def test_charge_diagnostics_reported(solved_mid):
    u = solved_mid.fs.unit
    x1 = u.salt.length_domain.last()
    # Lugo's uncoupled fluxes are not electroneutral (equations doc, Section 11):
    # the diagnostics must show it.
    q = [abs(value(u.charge_flux_into_channel[0, x1, ch])) for ch in ["salt", "acid", "base"]]
    assert max(q) > 1.0  # A/m2


@pytest.mark.core
@pytest.mark.component
def test_membrane_average_conserves_ions():
    """With one transport number per membrane every membrane flux leaves one
    channel and enters the next, so Na+, Cl- and (H+ - OH-) are conserved over
    the three channels and the net charge entering the stack is zero."""
    m = build(MID, finite_elements=2, transport_number_basis=TransportNumberBasis.membrane_average)
    u = m.fs.unit
    u.initialize()
    res = get_solver().solve(m)
    assert_optimal_termination(res)
    for j in ["Na_+", "Cl_-"]:
        assert total_flow(u, j, "out") == pytest.approx(total_flow(u, j, "in"), rel=1e-6)
    d_in = total_flow(u, "H_+", "in") - total_flow(u, "OH_-", "in")
    d_out = total_flow(u, "H_+", "out") - total_flow(u, "OH_-", "out")
    assert d_out == pytest.approx(d_in, abs=1e-9)
    for x in u.salt.length_domain:
        net = sum(value(u.charge_flux_into_channel[0, x, ch]) for ch in ["salt", "acid", "base"])
        assert net == pytest.approx(0, abs=1e-6)


@pytest.mark.core
@pytest.mark.component
def test_salt_face_conserves_migration():
    """salt_face: every monopolar migration flux is single-valued (the same at
    both faces), the counter-ions use the salt-face transport numbers, and the
    co-ion share leaves the product channel as its own co-ions."""
    m = build(MID, finite_elements=2, transport_number_basis=TransportNumberBasis.salt_face)
    u = m.fs.unit
    u.initialize()
    res = get_solver().solve(m)
    assert_optimal_termination(res)
    x1 = u.salt.length_domain.last()
    for mem, prod in [("AEM", "acid"), ("CEM", "base")]:
        for j in IONS:
            assert value(u.flux_migration[0, x1, mem, "salt", j]) == pytest.approx(
                value(u.flux_migration[0, x1, mem, prod, j]), rel=1e-9, abs=1e-12
            )
    # CEM: Na+ at its salt-face transport number; the co-ion share (Cl- at
    # the salt face) leaves the base mostly as OH-
    t_na = value(u.trans_num_face[0, x1, "CEM", "salt", "Na_+"])
    t_cl = value(u.trans_num_face[0, x1, "CEM", "salt", "Cl_-"])
    i_f = value(u.current_density[0]) / 96485.33212
    assert value(u.flux_migration[0, x1, "CEM", "base", "Na_+"]) == pytest.approx(t_na * i_f, rel=1e-6)
    oh = -value(u.flux_migration[0, x1, "CEM", "base", "OH_-"])
    cl = -value(u.flux_migration[0, x1, "CEM", "base", "Cl_-"])
    assert oh > cl > 0
    assert oh + cl < t_cl * i_f


@pytest.mark.core
@pytest.mark.component
def test_solve_batch_start_lumped():
    """Start of the batch (Table 1): acid and base nearly ion-free."""
    m = build(START, finite_elements=1, trace_scaling=1e8)
    u = m.fs.unit
    u.initialize()
    res = get_solver().solve(m)
    assert_optimal_termination(res)
    x1 = u.salt.length_domain.last()
    # One pass at 600 A/m2 makes tens of mol/m3 of acid and base
    h = value(u.acid.properties[0, x1].conc_mol_phase_comp["Liq", "H_+"])
    oh = value(u.base.properties[0, x1].conc_mol_phase_comp["Liq", "OH_-"])
    assert 10 < h < 100
    assert 10 < oh < 100
    # Nearly ion-free channels give a very large solution resistance
    assert value(u.voltage_applied[0]) > 1e3


@pytest.mark.core
@pytest.mark.component
def test_lugo_replica_switches():
    """Lugo-replica options: salt-ion transport numbers, Culcasi BPM split,
    bulk-salt BPM limiting current and the BPM transition layer."""
    m = build(
        MID,
        finite_elements=2,
        iem_transport_ions=IEMTransportIons.salt_ions,
        bpm_salt_split=BPMSaltSplit.culcasi,
        bpm_limiting_current=BPMLimitingCurrent.bulk_salt,
    )
    u = m.fs.unit
    assert degrees_of_freedom(m) == 0
    assert_units_consistent(m)
    u.initialize()
    res = get_solver().solve(m)
    assert_optimal_termination(res)
    x1 = u.salt.length_domain.last()
    # H+ and OH- carry no IEM current: the AEM H+ flux is diffusion only
    for ch in ["acid", "salt"]:
        assert value(u.flux_migration[0, x1, "AEM", ch, "H_+"]) == 0
        assert value(u.trans_num_face[0, x1, "AEM", ch, "Na_+"]) + value(
            u.trans_num_face[0, x1, "AEM", ch, "Cl_-"]
        ) == pytest.approx(1, rel=1e-9)
    # Culcasi: each layer passes 0.99 of the salt current as its counter-ion
    ts_i = value(u.bpm_salt_trans_num[0, x1] * u.current_density[0]) / 96485.33
    assert value(u.flux_bpm[0, x1, "CEL", "Na_+"]) == pytest.approx(0.99 * ts_i, rel=1e-4)
    assert value(u.flux_bpm[0, x1, "AEL", "Cl_-"]) == pytest.approx(-0.99 * ts_i, rel=1e-4)
    # Bulk-salt limiting current: D_NaCl F <C_Na> / (l_BPM / 2)
    c_na = 0.5 * sum(
        value(getattr(u, ch).properties[0, x1].conc_mol_phase_comp["Liq", "Na_+"])
        for ch in ["acid", "base"]
    )
    ilim = (
        value(u.diffusivity_channel_salt["salt"] * u.diffusivity_temperature_factor[0, x1])
        * 96485.33
        * c_na
        / 3e-4
    )
    assert value(u.bpm_limiting_current[0, x1]) == pytest.approx(ilim, rel=1e-4)
    # Transition layer (default on, 2l = 6.7 nm calibrated to Lugo Fig 3b):
    # R_tr = RT/F^2 * 2l / ((D_H + D_OH) sqrt(K_w))
    m0 = build(MID, finite_elements=1, has_bpm_transition_resistance=False)
    x = m0.fs.unit.salt.length_domain.last()
    u1 = build(MID, finite_elements=1).fs.unit
    temp = value(u1.salt.properties[0, x].temperature)
    r_tr = (
        8.314462618 * temp / 96485.33212**2 * 6.7e-9 / ((9.31e-9 + 5.27e-9) * 1e-4)
        / value(u1.diffusivity_temperature_factor[0, x])
    )
    assert value(u1.resistance_bpm[0, x] - m0.fs.unit.resistance_bpm[0, x]) == pytest.approx(
        r_tr, rel=1e-6
    )
    assert value(u1.resistance_bpm[0, x]) == pytest.approx(1.35e-3, rel=0.05)


@pytest.mark.core
@pytest.mark.component
def test_temperature_dependent_diffusivity():
    """Stokes-Einstein scaling with the Laliberte (2009) water viscosity."""
    m = build(MID, finite_elements=1)
    u = m.fs.unit
    x = u.salt.length_domain.last()
    for sb in (u.salt.properties[0, x], u.acid.properties[0, x], u.base.properties[0, x]):
        sb.temperature.set_value(298.15)
    assert value(u.diffusivity_temperature_factor[0, x]) == pytest.approx(1, abs=1e-12)
    for sb in (u.salt.properties[0, x],):
        sb.temperature.set_value(313.15)
    # 25 -> 40 C: (313.15/298.15) * eta(25)/eta(40) = 1.050 * 0.8904/0.6527
    f = value(u.diffusivity_temperature_factor[0, x])
    assert f == pytest.approx(313.15 / 298.15 * 0.8904 / 0.6527, rel=2e-3)
    off = build(MID, finite_elements=1, has_temperature_dependence=False)
    assert value(off.fs.unit.diffusivity_temperature_factor[0, x]) == 1


@pytest.mark.unit
def test_documentation_code_refs_current():
    """The line references in lugo_bmed_documentation.md match the code;
    regenerate with documentation/update_code_refs.py."""
    import importlib.util
    from pathlib import Path

    path = Path(__file__).parents[1] / "documentation" / "update_code_refs.py"
    spec = importlib.util.spec_from_file_location("update_code_refs", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod.render(mod.DOC.read_text()) == mod.DOC.read_text()
