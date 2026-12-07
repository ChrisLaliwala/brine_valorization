"""Tests for the optional physics of LugoBMEDUpdated: K_w(T), the
Donnan-Manning sorption with Pitzer activities, and the Manning-Meares co-ion
diffusivity, and for the Pitzer module they use."""

import math

import pytest

from pyomo.environ import assert_optimal_termination, value
from pyomo.util.check_units import assert_units_consistent

from idaes.core.util.model_statistics import degrees_of_freedom
from watertap.core.solvers import get_solver

from brine_valorization.unit_models import pitzer
from brine_valorization.unit_models.lugo_bmed_updated import (
    LugoBMEDUpdated,
    _manning_A,
    _FACES,
)
from brine_valorization.unit_models.tests.test_lugo_bmed import MID, build


@pytest.mark.core
def test_pitzer_reference_values():
    """Mean activity coefficients against the classic 25 C tables (Robinson &
    Stokes): NaCl 1 m 0.657, HCl 1 m 0.809, NaOH 1 m 0.679 (the PHREEQC
    parameters give 0.667 for NaOH); and single-ion
    values against Reaktoro's PHREEQC Pitzer model (pitzer.dat) for a salt
    channel with leaked acid (3.7 m NaCl + 0.75 m HCl, 25 C)."""
    tr = 1e-12

    def mean(c, a, mol):
        g = pitzer.ln_gamma(mol, 298.15)
        return math.exp(0.5 * (g[c] + g[a]))

    assert mean("Na_+", "Cl_-", {"Na_+": 1, "Cl_-": 1, "H_+": tr, "OH_-": tr}) == \
        pytest.approx(0.657, abs=0.005)
    assert mean("H_+", "Cl_-", {"Na_+": tr, "Cl_-": 1, "H_+": 1, "OH_-": tr}) == \
        pytest.approx(0.809, abs=0.005)
    assert mean("Na_+", "OH_-", {"Na_+": 1, "Cl_-": tr, "H_+": tr, "OH_-": 1}) == \
        pytest.approx(0.679, abs=0.015)  # pitzer.dat gives 0.667
    g = pitzer.ln_gamma({"Na_+": 3.7, "Cl_-": 4.45, "H_+": 0.75, "OH_-": tr}, 298.15)
    ref = {"Na_+": 0.854, "Cl_-": 0.945, "H_+": 2.493}  # Reaktoro, pitzer.dat
    for j, v in ref.items():
        assert math.exp(g[j]) == pytest.approx(v, rel=0.005)
    assert pitzer.a_phi(298.15) == pytest.approx(0.3915, rel=0.003)


@pytest.mark.core
def test_manning_A():
    """Lattice sum of Kamcev 2018 Eq 13 (direct sums over |m| <= 300)."""
    for s, ref in [(1, 0.40328), (2, 0.29641), (5, 0.16111), (20, 0.0475)]:
        assert _manning_A(s) == pytest.approx(ref, abs=3e-4)


@pytest.mark.core
@pytest.mark.component
@pytest.mark.parametrize(
    "opts",
    [
        {"has_kw_temperature_dependence": True, "has_nonideal_donnan": False,
         "membrane_diffusivity_model": "lugo"},
        {"has_nonideal_donnan": True, "membrane_diffusivity_model": "lugo"},
        {"has_nonideal_donnan": False, "membrane_diffusivity_model": "kamcev"},
        {},  # defaults: Donnan-Manning + Manning-Meares (Kamcev) diffusivities
        {"has_activity_potentials": True},
    ],
)
def test_options_build_and_solve(opts):
    m = build(MID, finite_elements=2, unit_class=LugoBMEDUpdated, **opts)
    assert degrees_of_freedom(m) == 0
    assert_units_consistent(m)
    m.fs.unit.initialize()
    assert_optimal_termination(get_solver().solve(m))
    u = m.fs.unit
    if opts.get("has_kw_temperature_dependence"):
        # 24 C: pK_w = 14.03 (Harned & Robinson 1940)
        kw = value(u.kw[0, 0])
        assert -math.log10(kw / 1e6) == pytest.approx(14.03, abs=0.01)
    if opts.get("has_nonideal_donnan", True):
        # the Donnan-Manning equilibrium holds at every face
        for (mem, ch) in _FACES:
            r = value(u.donnan_coion_ratio[0, 1, mem, ch])
            xi = value(u.manning_parameter[mem])
            assert 0 < r < 1
            co = sum(value(u.conc_membrane[0, 1, mem, ch, j]) for j in
                     (["Na_+", "H_+"] if mem in ("AEM", "AEL") else ["Cl_-", "OH_-"]))
            assert co == pytest.approx(r * value(u.fixed_charge[mem]), rel=1e-6)
            assert xi == 2


@pytest.mark.core
@pytest.mark.component
def test_nonideal_donnan_raises_acid_coion_uptake():
    """Manning condensation lowers the membrane activity coefficients, so
    the AEM takes up more H+ from the acid than with ideal Donnan."""
    def h_uptake(**opts):
        m = build(MID, finite_elements=2, unit_class=LugoBMEDUpdated, **opts)
        m.fs.unit.initialize()
        assert_optimal_termination(get_solver().solve(m))
        return value(m.fs.unit.conc_membrane[0, 1, "AEM", "acid", "H_+"])

    assert h_uptake(membrane_diffusivity_model="lugo") > 2 * h_uptake(
        has_nonideal_donnan=False, membrane_diffusivity_model="lugo")


@pytest.mark.core
@pytest.mark.component
def test_kamcev_diffusivities():
    """Kamcev et al. (2018) Eqs 16-17 in every membrane phase (AEM, CEM and
    both BPM layers): co-ions tau (1 - A/3); counter-ions
    f_u tau (1 - A/3) + (1 - f_u) alpha / 3, with f_u = (1/xi + r)/(1 + r)."""
    m = build(MID, finite_elements=2, unit_class=LugoBMEDUpdated,
              membrane_diffusivity_model="kamcev")
    u = m.fs.unit
    u.condensed_mobility_factor["AEM"].fix(0.38)
    u.condensed_mobility_factor["CEL"].fix(0.2)
    u.initialize()
    assert_optimal_termination(get_solver().solve(m))
    faces = {"AEM": ("acid", "salt"), "CEM": ("salt", "base"),
             "AEL": ("base",), "CEL": ("acid",)}
    for mem, ct, co in [("AEM", "Cl_-", "Na_+"), ("CEM", "Na_+", "Cl_-"),
                        ("AEL", "OH_-", "Na_+"), ("CEL", "H_+", "Cl_-")]:
        th = value(u.water_volume_fraction[mem])
        tau = (th / (2 - th)) ** 2
        xi = value(u.manning_parameter[mem])
        r = sum(value(u.donnan_coion_ratio[0, 1, mem, ch]) for ch in faces[mem]) / len(faces[mem])
        elec = 1 - _manning_A(1 + 2 * xi * r) / 3
        f_u = (1 / xi + r) / (1 + r)
        alpha = value(u.condensed_mobility_factor[mem])
        def rel(j):
            return value(u.diffusivity_membrane[0, 1, mem, j]
                         / (u.diffusivity_solution[j] * u.diffusivity_temperature_factor[0, 1]))
        assert rel(co) == pytest.approx(tau * elec, rel=1e-8)
        assert rel(ct) == pytest.approx(f_u * tau * elec + (1 - f_u) * alpha / 3, rel=1e-8)
    # defaults fitted to the manufacturer resistances (Section 3.11); the
    # AEM and CEL values were set above
    assert value(u.condensed_mobility_factor["CEM"]) == pytest.approx(0.24)
    assert value(u.condensed_mobility_factor["AEL"]) == pytest.approx(0.40)


@pytest.mark.unit
def test_activity_potentials_need_nonideal_donnan():
    from idaes.core.util.exceptions import ConfigurationError
    with pytest.raises(ConfigurationError):
        build(MID, finite_elements=2, unit_class=LugoBMEDUpdated,
              has_nonideal_donnan=False, has_activity_potentials=True)


@pytest.mark.component
def test_activity_potentials_match_definitions():
    """With activity potentials, E_BPM uses a_H,acid a_OH,base and the
    Donnan partition uses the counter-ion solution activity."""
    m = build(MID, finite_elements=2, unit_class=LugoBMEDUpdated,
              has_activity_potentials=True)
    u = m.fs.unit
    u.initialize()
    assert_optimal_termination(get_solver().solve(m))
    x = u.salt.length_domain.last()
    g = lambda ch, j: math.exp(value(u.ln_gamma_solution[0, x, ch, j]))
    c = lambda ch, j: value(getattr(u, ch).properties[0, x].conc_mol_phase_comp["Liq", j])
    rt_f = 8.314462618 * value(u.salt.properties[0, x].temperature) / 96485.33212
    e = rt_f * math.log(c("acid", "H_+") * g("acid", "H_+") * c("base", "OH_-")
                        * g("base", "OH_-") / value(u.kw[0, x]))
    assert value(u.potential_bpm[0, x]) == pytest.approx(e, rel=1e-6)
    act = c("salt", "Na_+") * g("salt", "Na_+") + c("salt", "H_+") * g("salt", "H_+")
    lam = value(u.fixed_charge["CEM"]) * (1 + value(u.donnan_coion_ratio[0, x, "CEM", "salt"])) / act
    assert value(u.donnan_log_partition[0, x, "CEM", "salt"]) == pytest.approx(math.log(lam), rel=1e-6)
