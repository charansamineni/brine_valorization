"""
Charge balance of the NMSU BMED model, broken down by transport mechanism.

The net charge flux into channel k is

    q_k = F * sum_j z_j * N_kj        (A per m2 of membrane, per triplet)

where N_kj is the net molar flux of ion j into the channel. An electroneutral
formulation has q_k = 0 in every channel; otherwise the channel solution
leaving the stack carries net charge, sum_j z_j c_j != 0. See
``unit_models/documentation/biploar_and_Electrodialysis_1D_nmsu_model_findings.md``.

Mechanisms:
  water splitting   H+ into acid, OH- into base (BPM)
  BPM salt leak     Na+ base->acid, Cl- acid->base (BPM)
  IEM migration     t_j i / (z_j F) through the AEM and CEM
  IEM diffusion     diffusion flux through the AEM and CEM
"""

from pyomo.environ import value

F = 96485.33212
CHARGE = {"Na_+": 1, "Cl_-": -1, "H_+": 1, "OH_-": -1}
IONS = list(CHARGE)
CHANNELS = ["salt", "acid", "base"]
NMSU_NAME = {"salt": "diluate", "acid": "acidate", "base": "basate"}


def _q(flux):
    """F * sum z_j * flux_j for a dict of molar fluxes, A/m2."""
    return F * sum(CHARGE[j] * flux[j] for j in IONS)


def nmsu_breakdown(u, x, t=0):
    """Charge flux into each channel of the NMSU stack ``u`` at position
    ``x``, by mechanism, A/m2. Terms follow eq_mass_transfer_term_* of
    Biploar_and_Electrodialysis_1D_nmsu.py (the area factor
    cell_width*shadow_factor*cell_triplet_num divided out)."""
    p = "Liq"

    def get(var, j):
        return value(var[t, x, p, j])

    def flux(var, sign=1):
        return {j: sign * get(var, j) for j in IONS}

    mig_aem = flux(u.elec_migration_mono_aem_flux)
    mig_cem = flux(u.elec_migration_mono_cem_flux)
    dif_aem = flux(u.nonelec_mono_aem_flux)
    dif_cem = flux(u.nonelec_mono_cem_flux)
    bpm = flux(u.elec_migration_bpem_flux)
    gen_acid = flux(u.generation_cem_flux)
    gen_base = flux(u.generation_aem_flux)
    out = {
        "salt": {
            "IEM migration": -(_q(mig_aem) + _q(mig_cem)),
            "IEM diffusion": -(_q(dif_aem) + _q(dif_cem)),
        },
        "acid": {
            "water splitting": _q(gen_acid),
            "BPM salt leak": _q(bpm),
            "IEM migration": _q(mig_aem),
            "IEM diffusion": _q(dif_aem),
        },
        "base": {
            "water splitting": _q(gen_base),
            "BPM salt leak": -_q(bpm),
            "IEM migration": _q(mig_cem),
            "IEM diffusion": _q(dif_cem),
        },
    }
    for ch, terms in out.items():
        terms["net"] = sum(terms.values())
    return out


def nmsu_net(u, x, t=0):
    """Net charge flux into each channel from the solved mass-transfer terms
    (independent check of ``nmsu_breakdown``), A/m2."""
    area = value(u.cell_width * u.shadow_factor * u.cell_triplet_num)
    return {
        ch: F * sum(CHARGE[j] * value(getattr(u, NMSU_NAME[ch]).mass_transfer_term[t, x, "Liq", j])
                    for j in IONS) / area
        for ch in CHANNELS
    }


# ---------------------------------------------------------------------------
# The NMSU stack solved at one state (inlet compositions), Lugo et al. (2026) Table 1
# geometry, flows and 600 A/m2
# ---------------------------------------------------------------------------
FLOW = {"salt": 1.5e-5, "acid": 1.25e-5, "base": 1.5e-5}  # m3/s, Table 1
# Mid-batch state of the Lugo et al. (2026) batch, electroneutral inlets
MID = {
    "salt": {"Na_+": 3000, "Cl_-": 3000, "H_+": 1e-4, "OH_-": 1e-4},
    "acid": {"Na_+": 20, "Cl_-": 1020, "H_+": 1000, "OH_-": 1e-8},
    "base": {"Na_+": 1020, "Cl_-": 20, "H_+": 1e-8, "OH_-": 1000},
}


def _fix_inlet(port, conc, q, mw):
    for j, c in conc.items():
        port.flow_mol_phase_comp[0, "Liq", j].fix(c * q)
    water = 1000 * q - sum(c * mw[j] * q for j, c in conc.items())
    port.flow_mol_phase_comp[0, "Liq", "H2O"].fix(water / mw["H2O"])


def solve_nmsu(conc=MID, fix_bpm=False, finite_elements=5):
    """NMSU stack (nmsu_stack.build_nmsu) solved at inlet state ``conc``."""
    import idaes.logger as idaeslog
    from pyomo.environ import assert_optimal_termination
    from watertap.core.solvers import get_solver
    from brine_valorization.validation.nmsu_stack import (
        build_nmsu, scale, patch_bpm_check, MW,
    )

    m = build_nmsu(finite_elements=finite_elements)
    u = m.fs.stack[0]
    for ch in CHANNELS:
        _fix_inlet(getattr(u, f"inlet_{NMSU_NAME[ch]}"), conc[ch], FLOW[ch], MW)
    scale(m)
    if fix_bpm:
        patch_bpm_check(u)
    u.initialize(outlvl=idaeslog.WARNING)
    assert_optimal_termination(get_solver().solve(m))
    return m, u
