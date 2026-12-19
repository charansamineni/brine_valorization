"""
Electroneutrality of the NMSU BMED model (with the electroneutrality fixes) on
the bpmed.py stack design used by simple_bmed.py, at constant current
(electroneutrality_validation/nmsu_test_stack.py).

The model must carry no net charge into any channel. The NMSU tests check
the fixes for the two causes of the former imbalance (bugs A and B of
documentation/biploar_and_Electrodialysis_1D_nmsu_model_findings.md):
the BPM Na+/Cl- leak is no longer switched off at initialization, and IEM
diffusion carries no net current (diffusion potential, fix F2b).

Run:  pytest src/brine_valorization/electroneutrality_validation/test_nmsu_electroneutrality.py
"""

import pytest
from pyomo.environ import value

from brine_valorization.electroneutrality_validation.nmsu_test_stack import (
    F, MID, BRINE, CHANNELS, CURRENT_DENSITY, solve_nmsu, nmsu_breakdown,
    nmsu_net,
)

I = CURRENT_DENSITY  # A/m2
# Acid and base carrying 1 M NaCl: the NMSU empirical BPM limiting current is
# then ~27 A/m2 instead of ~0.01 A/m2, so bug A is visible.
SALTY = {
    "salt": BRINE,
    "acid": {"Na_+": 1000, "Cl_-": 2000, "H_+": 1000, "OH_-": 1e-8},
    "base": {"Na_+": 2000, "Cl_-": 1000, "H_+": 1e-8, "OH_-": 1000},
}


@pytest.fixture(scope="module")
def nmsu():
    return {s: solve_nmsu(c, finite_elements=2)[1]
            for s, c in (("mid", MID), ("salty", SALTY))}


@pytest.mark.component
@pytest.mark.parametrize("state", ["mid", "salty"])
def test_nmsu_breakdown_matches_mass_transfer(nmsu, state):
    """The mechanism breakdown adds up to the solved mass-transfer terms and
    to the model's own charge_flux_into_channel diagnostic."""
    u = nmsu[state]
    for x in u.diluate.length_domain:
        bd = nmsu_breakdown(u, x)
        net = nmsu_net(u, x)
        for ch, k in (("salt", "diluate"), ("acid", "acidate"), ("base", "basate")):
            assert bd[ch]["net"] == pytest.approx(net[ch], abs=1e-6 * I)
            assert value(u.charge_flux_into_channel[0, x, k]) == pytest.approx(
                net[ch], abs=1e-6 * I)


@pytest.mark.component
@pytest.mark.parametrize("state", ["mid", "salty"])
def test_nmsu_channels_electroneutral(nmsu, state):
    """No net charge flux into any channel at any node."""
    u = nmsu[state]
    for x in u.diluate.length_domain:
        for ch, q in nmsu_net(u, x).items():
            assert q == pytest.approx(0, abs=1e-6 * I), (x, ch)


@pytest.mark.component
@pytest.mark.parametrize("state", ["mid", "salty"])
def test_nmsu_outlets_electroneutral(nmsu, state):
    """Outlet streams stay electroneutral, sum z_j c_j = 0."""
    u = nmsu[state]
    x = u.diluate.length_domain.last()
    for k in ("diluate", "acidate", "basate"):
        c_tot = sum(value(getattr(u, k).properties[0, x].conc_mol_phase_comp["Liq", j])
                    for j in ("Na_+", "Cl_-"))
        assert value(u.charge_concentration[0, x, k]) == pytest.approx(
            0, abs=1e-8 * c_tot)


@pytest.mark.component
@pytest.mark.parametrize("state", ["mid", "salty"])
def test_nmsu_iem_migration_is_neutral(nmsu, state):
    """Fixed transport numbers summing to 1 make IEM migration carry exactly
    i."""
    u = nmsu[state]
    for x in u.diluate.length_domain:
        bd = nmsu_breakdown(u, x)
        assert bd["salt"]["IEM migration"] == pytest.approx(0, abs=1e-6 * I)
        assert bd["acid"]["IEM migration"] == pytest.approx(-I, rel=1e-6)
        assert bd["base"]["IEM migration"] == pytest.approx(I, rel=1e-6)


@pytest.mark.component
@pytest.mark.parametrize("state", ["mid", "salty"])
def test_nmsu_bpm_carries_current(nmsu, state):
    """Bug A fixed: the BPM Na+/Cl- leak is active and carries i_lim; water
    splitting carries the rest of i."""
    u = nmsu[state]
    for (t, x, p, j), v in u.elec_migration_bpem_flux.items():
        if j in ("Na_+", "Cl_-"):
            assert not v.fixed
    for x in u.diluate.length_domain:
        i_lim = value(u.current_dens_lim_bpem[0, x])
        bd = nmsu_breakdown(u, x)
        assert bd["acid"]["BPM salt leak"] == pytest.approx(i_lim, rel=1e-6)
        assert bd["acid"]["water splitting"] + bd["acid"]["BPM salt leak"] == \
            pytest.approx(I, rel=1e-6)
    if state == "salty":
        assert i_lim > 20


@pytest.mark.component
@pytest.mark.parametrize("state", ["mid", "salty"])
def test_nmsu_diffusion_carries_no_current(nmsu, state):
    """Bug B fixed: on each IEM, salt diffuses (non-zero ion fluxes) but the
    diffusion potential makes the diffusive fluxes carry no net current."""
    u = nmsu[state]
    for x in u.diluate.length_domain:
        bd = nmsu_breakdown(u, x)
        for ch in CHANNELS:
            assert bd[ch]["IEM diffusion"] == pytest.approx(0, abs=1e-6 * I)
        for mem, flux in (("cem", u.nonelec_mono_cem_flux),
                          ("aem", u.nonelec_mono_aem_flux)):
            # Without the diffusion potential these fluxes carried a few % of i
            assert F * abs(value(flux[0, x, "Liq", "Na_+"])) > 1e-3 * I
            assert abs(value(u.potential_diffusion_x[mem, 0, x])) > 1e-6
