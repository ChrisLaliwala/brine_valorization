"""
Electroneutrality of the NMSU and updated BMED models on the Lugo stack.

The updated model must carry no net charge into any channel. The NMSU tests
pin down the known imbalance and its two causes (see electroneutrality.md):
they pass while the NMSU model behaves as documented and fail if it is
changed, so a fix to it shows up here.

Run:  pytest src/brine_valorization/validation/test_electroneutrality.py
"""

import pytest
from pyomo.environ import value

from brine_valorization.validation.electroneutrality import (
    F, MID, LUGO_CHANNELS, solve_nmsu, solve_updated, nmsu_breakdown,
    nmsu_net, updated_breakdown, updated_net,
)

I = 600.0  # A/m2
# Acid and base carrying 1 M NaCl: the NMSU empirical BPM limiting current is
# then ~27 A/m2 instead of ~0.01 A/m2, so bug A is visible.
SALTY = {
    "salt": {"Na_+": 3000, "Cl_-": 3000, "H_+": 1e-4, "OH_-": 1e-4},
    "acid": {"Na_+": 1000, "Cl_-": 2000, "H_+": 1000, "OH_-": 1e-8},
    "base": {"Na_+": 2000, "Cl_-": 1000, "H_+": 1e-8, "OH_-": 1000},
}


@pytest.fixture(scope="module")
def updated():
    return {s: solve_updated(c, finite_elements=2)[1] for s, c in
            (("mid", MID), ("salty", SALTY))}


@pytest.fixture(scope="module")
def nmsu():
    return {(s, fix): solve_nmsu(c, fix_bpm=fix, finite_elements=2)[1]
            for s, c in (("mid", MID), ("salty", SALTY)) for fix in (False, True)}


@pytest.mark.component
@pytest.mark.parametrize("state", ["mid", "salty"])
def test_updated_channels_electroneutral(updated, state):
    """No net charge enters any channel, at every x."""
    u = updated[state]
    for x in u.salt.length_domain:
        for ch, q in updated_net(u, x).items():
            assert q == pytest.approx(0, abs=1e-6 * I), (ch, x)
        bd = updated_breakdown(u, x)
        for ch in LUGO_CHANNELS:
            assert bd[ch]["net"] == pytest.approx(0, abs=1e-6 * I)


@pytest.mark.component
@pytest.mark.parametrize("state", ["mid", "salty"])
def test_updated_membranes_carry_current(updated, state):
    """F sum z_j J_j = i through each IEM; the BPM passes i as water
    splitting plus salt leak."""
    u = updated[state]
    z = {"Na_+": 1, "Cl_-": -1, "H_+": 1, "OH_-": -1}
    for x in u.salt.length_domain:
        for m in ("AEM", "CEM"):
            q = F * sum(z[j] * value(u.flux_ion[0, x, m, j]) for j in z)
            assert q == pytest.approx(I, rel=1e-6)
        bd = updated_breakdown(u, x)["acid"]
        assert bd["water splitting"] + bd["BPM salt leak"] == pytest.approx(I, rel=1e-6)


@pytest.mark.component
@pytest.mark.parametrize("state", ["mid", "salty"])
def test_updated_outlets_electroneutral(updated, state):
    """The solution leaving each channel is electroneutral."""
    u = updated[state]
    for x in u.salt.length_domain:
        for ch in LUGO_CHANNELS:
            c = value(u.charge_concentration[0, x, ch])
            assert c == pytest.approx(0, abs=1e-6)


@pytest.mark.component
@pytest.mark.parametrize("state", ["mid", "salty"])
@pytest.mark.parametrize("fix", [False, True])
def test_nmsu_breakdown_matches_mass_transfer(nmsu, state, fix):
    """The mechanism breakdown adds up to the solved mass-transfer terms, and
    the three channels together are charge-neutral (charge is conserved
    over a triplet; it is only misplaced between channels)."""
    u = nmsu[state, fix]
    for x in u.diluate.length_domain:
        bd = nmsu_breakdown(u, x)
        net = nmsu_net(u, x)
        for ch in LUGO_CHANNELS:
            assert bd[ch]["net"] == pytest.approx(net[ch], abs=1e-6 * I)
        assert sum(net.values()) == pytest.approx(0, abs=1e-6 * I)


@pytest.mark.component
@pytest.mark.parametrize("state", ["mid", "salty"])
def test_nmsu_iem_migration_is_neutral(nmsu, state):
    """Fixed transport numbers summing to 1 make IEM migration carry exactly
    i: migration is not a source of imbalance."""
    u = nmsu[state, False]
    for x in u.diluate.length_domain:
        bd = nmsu_breakdown(u, x)
        assert bd["salt"]["IEM migration"] == pytest.approx(0, abs=1e-6 * I)
        assert bd["acid"]["IEM migration"] == pytest.approx(-I, rel=1e-6)
        assert bd["base"]["IEM migration"] == pytest.approx(I, rel=1e-6)


@pytest.mark.component
@pytest.mark.parametrize("state", ["mid", "salty"])
def test_nmsu_bug_a_bpm_salt_flux_switched_off(nmsu, state):
    """Bug A: initialization fixes the BPM Na+/Cl- flux at zero, so the BPM
    carries only i - i_lim; acid and base are short of +-i_lim."""
    u = nmsu[state, False]
    for x in u.diluate.length_domain:
        i_lim = value(u.current_dens_lim_bpem[0, x])
        bd = nmsu_breakdown(u, x)
        assert bd["acid"]["BPM salt leak"] == 0
        assert bd["acid"]["water splitting"] == pytest.approx(I - i_lim, rel=1e-6)
        assert bd["acid"]["net"] - bd["acid"]["IEM diffusion"] == pytest.approx(
            -i_lim, abs=1e-6 * I)
        assert bd["base"]["net"] - bd["base"]["IEM diffusion"] == pytest.approx(
            i_lim, abs=1e-6 * I)
    if state == "salty":
        assert i_lim > 20


@pytest.mark.component
@pytest.mark.parametrize("state", ["mid", "salty"])
def test_nmsu_bug_a_repaired(nmsu, state):
    """With the check repaired, the BPM passes i (water splitting + salt)."""
    u = nmsu[state, True]
    for x in u.diluate.length_domain:
        bd = nmsu_breakdown(u, x)
        for ch in ("acid", "base"):
            assert bd[ch]["net"] == pytest.approx(bd[ch]["IEM diffusion"], abs=1e-6 * I)
        assert bd["acid"]["water splitting"] + bd["acid"]["BPM salt leak"] == \
            pytest.approx(I, rel=1e-6)


@pytest.mark.component
@pytest.mark.parametrize("state", ["mid", "salty"])
def test_nmsu_bug_b_independent_diffusion(nmsu, state):
    """Bug B: each ion diffuses on its own Fick law, so diffusion carries net
    charge, a few % of i, even with bug A repaired. The salt channel imbalance
    is diffusion only."""
    u = nmsu[state, True]
    for x in u.diluate.length_domain:
        bd = nmsu_breakdown(u, x)
        assert bd["salt"]["net"] == pytest.approx(bd["salt"]["IEM diffusion"], rel=1e-9)
        assert 0.02 * I < bd["salt"]["net"] < 0.1 * I
