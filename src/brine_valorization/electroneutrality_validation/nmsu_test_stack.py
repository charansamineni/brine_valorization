"""
Helpers for the NMSU BMED electroneutrality tests.

Builds the NMSU bipolar-membrane electrodialysis model
(``unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py``, the model with
electroneutrality fixes F1a and F2b) with the stack design of
``unit_models/bpmed.py::BPMEDData.set_fixed_operation`` (50 triplets, 1 m x 1 m
cells, 0.38 mm channels), the same stack as ``simple_bmed.py``, run at constant
current. It solves the stack at a given inlet state and breaks the net charge
flux into each channel down by transport mechanism.

The constitutive parameters (transport numbers, membrane diffusivities,
empirical BPM resistance and limiting current, catalyst water splitting,
water transport) are the values that
``unit_models/bpmed.py::BPMEDData.set_fixed_operation`` sets.

The net charge flux into channel k is

    q_k = F * sum_j z_j * N_kj        (A per m2 of membrane, per triplet)

where N_kj is the net molar flux of ion j into the channel. An electroneutral
formulation has q_k = 0 in every channel. See
``documentation/biploar_and_Electrodialysis_1D_nmsu_model_findings.md``.

Mechanisms:
  water splitting   H+ into acid, OH- into base (BPM)
  BPM salt leak     Na+ base->acid, Cl- acid->base (BPM)
  IEM migration     t_j i / (z_j F) through the AEM and CEM
  IEM diffusion     diffusion flux through the AEM and CEM
"""

from pyomo.environ import ConcreteModel, value, assert_optimal_termination
import idaes.logger as idaeslog
from watertap.core.solvers import get_solver
from idaes.core import FlowsheetBlock
import idaes.core.util.scaling as iscale
from watertap.property_models.multicomp_aq_sol_prop_pack import (
    MCASParameterBlock,
    ActivityCoefficientModel,
    DensityCalculation,
)

from brine_valorization.unit_models.bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix import (
    Bipolar_and_Electrodialysis1D,
    ElectricalOperationMode,
    LimitingCurrentDensitybpemMethod,
)

IONS = ["Na_+", "Cl_-", "H_+", "OH_-"]
COMPS = ["H2O"] + IONS
CHARGE = {"Na_+": 1, "Cl_-": -1, "H_+": 1, "OH_-": -1}
# Unrounded molar masses (bpmed.py uses rounded values, 23e-3, ...).
MW = {"H2O": 18.015e-3, "Na_+": 22.99e-3, "Cl_-": 35.45e-3, "H_+": 1.008e-3,
      "OH_-": 17.007e-3}
# bpmed.py::create_bpmed_property_package
MOBILITY = {"Na_+": 5.19e-8, "Cl_-": 7.92e-8, "H_+": 36.23e-8, "OH_-": 20.64e-8}
DIFFUSIVITY = {"Na_+": 1.33e-9, "Cl_-": 2.03e-9, "H_+": 9.31e-9, "OH_-": 5.27e-9}

# Channel names used by the tests -> NMSU channel names
CHANNEL_MAP = {"salt": "diluate", "acid": "acidate", "base": "basate"}

# Stack design of bpmed.py::set_fixed_operation, as in simple_bmed.py
STACK_GEOMETRY = {
    "cell_length": 1.0,  # m
    "cell_width": 1.0,  # m
    "cell_triplet_num": 50,
    "channel_height": 3.8e-4,  # m
}
# Close to the average current density of the simple_bmed.py stack at 150 V
CURRENT_DENSITY = 190.0  # A/m2

F = 96485.33212
CHANNELS = ["salt", "acid", "base"]
NMSU_NAME = CHANNEL_MAP


def fix_parameters(u):
    """Constitutive parameters as in bpmed.py::set_fixed_operation."""
    u.electrical_stage_num.fix(1)
    u.spacer_porosity.fix(0.9)
    u.shadow_factor.fix(1)
    u.membrane_thickness["aem"].fix(570e-6)
    u.membrane_thickness["cem"].fix(570e-6)
    u.membrane_thickness["bpem"].fix(2 * 570e-6)
    u.diffus_mass.fix(1.6e-9)
    for j in IONS:
        z = CHARGE[j]
        if j in ("H_+", "OH_-"):
            u.ion_trans_number_membrane["aem", j].fix(0)
            u.ion_trans_number_membrane["cem", j].fix(0)
            u.ion_trans_number_membrane["bpem", j].fix(1)
            u.solute_diffusivity_membrane["aem", j].fix(0)
            u.solute_diffusivity_membrane["cem", j].fix(0)
        elif z == 1:
            u.ion_trans_number_membrane["aem", j].fix(1 - 0.97)
            u.ion_trans_number_membrane["cem", j].fix(0.96)
            u.ion_trans_number_membrane["bpem", j].fix(0)
            u.solute_diffusivity_membrane["cem", j].fix(2.0e-10)
            u.solute_diffusivity_membrane["aem", j].fix(7.5e-11)
        else:
            u.ion_trans_number_membrane["aem", j].fix(0.97)
            u.ion_trans_number_membrane["cem", j].fix(1 - 0.96)
            u.ion_trans_number_membrane["bpem", j].fix(0)
            u.solute_diffusivity_membrane["cem", j].fix(1.5e-10)
            u.solute_diffusivity_membrane["aem", j].fix(1.9e-10)
        u.solute_diffusivity_membrane["bpem", j].fix(0)
    u.water_trans_number_membrane["cem"].fix(5.8)
    u.water_trans_number_membrane["aem"].fix(4.3)
    u.water_trans_number_membrane["bpem"].fix((5.8 + 4.3) / 2)
    u.water_permeability_membrane["cem"].fix(2.16e-14)
    u.water_permeability_membrane["aem"].fix(1.75e-14)
    u.water_permeability_membrane["bpem"].fix((2.16e-14 + 1.75e-14) / 2)
    u.current_utilization.fix(1)
    u.electrodes_resistance.fix(0.01)
    u.membrane_fixed_charge.fix(5e3)
    u.conc_water.fix(50e3)
    u.kr.fix(1.3e10)
    u.k2_zero.fix(2e-6)
    u.relative_permittivity.fix(30)
    u.membrane_fixed_catalyst_cem.fix(5e3)
    u.membrane_fixed_catalyst_aem.fix(5e3)
    u.k_a.fix(1e1)
    u.k_b.fix(5e4)


def build_nmsu(finite_elements=5, temperature=298.15,
               current_density=CURRENT_DENSITY):
    """NMSU stack with the bpmed.py geometry, constant current. Inlet flows are left
    at their defaults; set them with ``set_inlet``."""
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.props = MCASParameterBlock(
        solute_list=IONS,
        mw_data=MW,
        charge=CHARGE,
        elec_mobility_data={("Liq", j): v for j, v in MOBILITY.items()},
        diffusivity_data={("Liq", j): v for j, v in DIFFUSIVITY.items()},
        activity_coefficient_model=ActivityCoefficientModel.ideal,
        density_calculation=DensityCalculation.constant,
    )
    m.fs.stack = Bipolar_and_Electrodialysis1D(
        [0],
        property_package=m.fs.props,
        operation_mode=ElectricalOperationMode.Constant_Current,
        finite_elements=finite_elements,
        has_catalyst=True,
        salt_calculation=True,
        limiting_current_density_method_bpem=LimitingCurrentDensitybpemMethod.Empirical,
    )
    u = m.fs.stack[0]
    fix_parameters(u)
    g = STACK_GEOMETRY
    u.cell_length.fix(g["cell_length"])
    u.cell_width.fix(g["cell_width"])
    u.cell_triplet_num.fix(g["cell_triplet_num"])
    for ch in CHANNEL_MAP.values():
        u.channel_height[ch].fix(g["channel_height"])
    # The empirical BPM resistance 0.108/sum(c_mass) is very large for
    # nearly ion-free acid and base; widen the upper bounds, as in
    # simple_bmed.py, so initialization stays feasible.
    u.total_areal_resistance_x.setub(None)
    u.voltage_x.setub(None)
    u.current_applied[0].fix(
        current_density * g["cell_width"] * g["cell_length"] * value(u.shadow_factor)
    )
    for ch in CHANNEL_MAP.values():
        port = getattr(u, f"inlet_{ch}")
        port.temperature[0].fix(temperature)
        port.pressure[0].fix(101325)
    for j in IONS:
        m.fs.props.set_default_scaling("flow_mol_phase_comp", 1e2, index=("Liq", j))
    m.fs.props.set_default_scaling("flow_mol_phase_comp", 1, index=("Liq", "H2O"))
    return m


def scale(m):
    """Scaling factors of bpmed.py::scale_before_initialization that apply to
    the stack, plus trace-ion scaling."""
    u = m.fs.stack[0]
    for var in (u.solute_diffusivity_membrane, u.membrane_thickness,
                u.water_permeability_membrane, u.channel_height,
                u.conc_water, u.membrane_fixed_charge, u.diffus_mass,
                u.relative_permittivity, u.kr, u.k2_zero):
        for idx in var:
            v = value(var[idx])
            iscale.set_scaling_factor(var[idx], 1 / v if v else 1)
    iscale.set_scaling_factor(u.cell_width, 1)
    iscale.set_scaling_factor(u.cell_length, 1)
    iscale.set_scaling_factor(u.k_a, 1e-2)
    iscale.set_scaling_factor(u.k_b, 1e-3)
    iscale.set_scaling_factor(u.flux_splitting, 1e2)
    iscale.set_scaling_factor(u.current_density_x, 1e-2)
    iscale.set_scaling_factor(u.voltage_x, 1e-1)
    iscale.set_scaling_factor(u.current_applied, 1e-2)
    iscale.set_scaling_factor(u.cell_triplet_num, 1e-2)
    iscale.set_scaling_factor(u.electrodes_resistance, 1e2)
    for v in (u.velocity_diluate, u.velocity_acidate, u.velocity_basate):
        iscale.set_scaling_factor(v, 1e2)
    for ch, j in [("acidate", "OH_-"), ("basate", "H_+"),
                  ("diluate", "OH_-"), ("diluate", "H_+")]:
        for sb in getattr(u, ch).properties.values():
            iscale.set_scaling_factor(sb.flow_mol_phase_comp["Liq", j], 1e8)
    iscale.calculate_scaling_factors(m)


def _q(flux):
    """F * sum z_j * flux_j for a dict of molar fluxes, A/m2."""
    return F * sum(CHARGE[j] * flux[j] for j in IONS)


def nmsu_breakdown(u, x, t=0):
    """Charge flux into each channel of the NMSU stack ``u`` at position
    ``x``, by mechanism, A/m2. Terms follow eq_mass_transfer_term_* of
    bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py (the area factor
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


# Inlet flows of simple_bmed.py (bpmed.py::setup_feeds): 1 L/s brine, and
# 1 L/s low-TDS water split between the acid and base channels
FLOW = {"salt": 1e-3, "acid": 5e-4, "base": 5e-4}  # m3/s
# 360 g/L NaCl brine, as in simple_bmed.py
BRINE = {"Na_+": 6160, "Cl_-": 6160, "H_+": 1e-4, "OH_-": 1e-4}  # mol/m3
# Acid and base partway to product strength (about 1 M HCl / NaOH with a
# little NaCl); electroneutral inlets
MID = {
    "salt": BRINE,
    "acid": {"Na_+": 20, "Cl_-": 1020, "H_+": 1000, "OH_-": 1e-8},
    "base": {"Na_+": 1020, "Cl_-": 20, "H_+": 1e-8, "OH_-": 1000},
}


def _fix_inlet(port, conc, q, mw):
    for j, c in conc.items():
        port.flow_mol_phase_comp[0, "Liq", j].fix(c * q)
    water = 1000 * q - sum(c * mw[j] * q for j, c in conc.items())
    port.flow_mol_phase_comp[0, "Liq", "H2O"].fix(water / mw["H2O"])


def solve_nmsu(conc=MID, finite_elements=5):
    """NMSU stack (``build_nmsu``) solved at inlet state ``conc``."""

    m = build_nmsu(finite_elements=finite_elements)
    u = m.fs.stack[0]
    for ch in CHANNELS:
        _fix_inlet(getattr(u, f"inlet_{NMSU_NAME[ch]}"), conc[ch], FLOW[ch], MW)
    scale(m)
    u.initialize(outlvl=idaeslog.WARNING)
    assert_optimal_termination(get_solver().solve(m))
    return m, u
