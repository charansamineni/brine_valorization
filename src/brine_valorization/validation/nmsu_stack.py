"""
Build the NMSU bipolar-membrane electrodialysis model
(``unit_models/Biploar_and_Electrodialysis_1D_nmsu.py``) for the Lugo et al.
(2026) bench stack.

Geometry and operation are Lugo Table 1. The constitutive parameters
(transport numbers, membrane diffusivities, empirical BPM resistance and
limiting current, catalyst water splitting, water transport) are kept at the
values that ``unit_models/bpmed.py::BPMEDData.set_fixed_operation`` sets, so
the model is run as it exists in the repository, not refitted to Lugo.

``patch_bpm_check`` repairs bug A of
``unit_models/documentation/biploar_and_Electrodialysis_1D_nmsu_model_findings.md``: the
initialization routine ``disable_zero_transport_constraints`` fixes the BPM
Na+/Cl- flux at zero because the BPM diffusivity is zero, although that flux
does not depend on it. The model equations are unchanged.

Bug A is now fixed in the model itself (fix F1a), so ``patch_bpm_check`` no
longer changes anything; it is kept so older scripts still run.
"""

from pyomo.environ import ConcreteModel, value
from idaes.core import FlowsheetBlock
import idaes.core.util.scaling as iscale
from watertap.property_models.multicomp_aq_sol_prop_pack import (
    MCASParameterBlock,
    ActivityCoefficientModel,
    DensityCalculation,
)

from brine_valorization.unit_models.Biploar_and_Electrodialysis_1D_nmsu import (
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

# Lugo channel names -> NMSU channel names
CHANNEL_MAP = {"salt": "diluate", "acid": "acidate", "base": "basate"}

# Lugo Table 1 stack
LUGO_GEOMETRY = {
    "cell_length": 0.551,  # m; L * b = 207 cm2
    "cell_width": 0.0376,  # m
    "cell_triplet_num": 5,
    "channel_height": 7.6e-4,  # m
}
CURRENT_DENSITY = 600.0  # A/m2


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


def build_nmsu(finite_elements=5, temperature=297.15,
               current_density=CURRENT_DENSITY):
    """NMSU stack with Lugo geometry, constant current. Inlet flows are left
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
    g = LUGO_GEOMETRY
    u.cell_length.fix(g["cell_length"])
    u.cell_width.fix(g["cell_width"])
    u.cell_triplet_num.fix(g["cell_triplet_num"])
    for ch in CHANNEL_MAP.values():
        u.channel_height[ch].fix(g["channel_height"])
    # The empirical BPM resistance 0.108/sum(c_mass) diverges for the
    # ion-free acid and base of Table 1 at t = 0 (~1e5 ohm m2); widen the
    # upper bounds so the start-up steps are feasible.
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
    iscale.set_scaling_factor(u.cell_width, 10)
    iscale.set_scaling_factor(u.cell_length, 10)
    iscale.set_scaling_factor(u.k_a, 1e-2)
    iscale.set_scaling_factor(u.k_b, 1e-3)
    iscale.set_scaling_factor(u.flux_splitting, 1e2)
    iscale.set_scaling_factor(u.current_density_x, 1e-2)
    iscale.set_scaling_factor(u.voltage_x, 1e-1)
    iscale.set_scaling_factor(u.current_applied, 1e-1)
    iscale.set_scaling_factor(u.cell_triplet_num, 1 / 5)
    iscale.set_scaling_factor(u.electrodes_resistance, 1e2)
    for v in (u.velocity_diluate, u.velocity_acidate, u.velocity_basate):
        iscale.set_scaling_factor(v, 1e2)
    for ch, j in [("acidate", "OH_-"), ("basate", "H_+"),
                  ("diluate", "OH_-"), ("diluate", "H_+")]:
        for sb in getattr(u, ch).properties.values():
            iscale.set_scaling_factor(sb.flow_mol_phase_comp["Liq", j], 1e8)
    iscale.calculate_scaling_factors(m)


def patch_bpm_check(u):
    """Repair bug A (see the NMSU findings doc) on stack ``u``.

    ``disable_zero_transport_constraints`` (called by ``initialize``) fixes
    the BPM migration flux of an ion to zero when its BPM *diffusivity* is
    zero. bpmed.py sets every BPM diffusivity to zero, so the Na+/Cl- BPM
    flux of the catalyst branch, 0.5 i_lim / (z F), which depends on neither
    the diffusivity nor the transport number, is switched off. The patched
    routine runs the original one and then restores that flux: the
    constraint is reactivated and the variable unfixed, except where the
    equation itself was skipped (H+, OH-) or really is zero (no catalyst and
    a zero BPM transport number)."""
    import types

    original = type(u).disable_zero_transport_constraints

    def patched(self):
        original(self)
        for (t, x, p, j), con in self.eq_elec_migration_bpem_flux.items():
            if j == "H2O":
                continue
            if not self.config.has_catalyst and value(
                self.ion_trans_number_membrane["bpem", j]
            ) == 0:
                continue
            con.activate()
            self.elec_migration_bpem_flux[t, x, p, j].unfix()
        # Mass-transfer terms that the original routine fixed at zero only
        # because the BPM flux was zero
        for ch in ("acidate", "basate"):
            eq = getattr(self, f"eq_mass_transfer_term_{ch}")
            cv = getattr(self, ch)
            for (t, x, p, j), con in eq.items():
                if not con.active and (t, x, p, j) in self.eq_elec_migration_bpem_flux:
                    con.activate()
                    cv.mass_transfer_term[t, x, p, j].unfix()

    u.disable_zero_transport_constraints = types.MethodType(patched, u)


def charge_flux(u, t=0):
    """Net charge flux into each channel per membrane area, A/m2, at every x:
    F * sum_j z_j * mass_transfer_term / (b * beta * N). Zero for an
    electroneutral model. The NMSU mass_transfer_term is per unit length of
    the stack (mol/m/s), scaled by cell_width*shadow_factor*cell_triplet_num.
    """
    F = 96485.33212
    area_per_len = value(u.cell_width * u.shadow_factor * u.cell_triplet_num)
    out = {}
    for ch in CHANNEL_MAP.values():
        cv = getattr(u, ch)
        out[ch] = [
            F * sum(CHARGE[j] * value(cv.mass_transfer_term[t, x, "Liq", j])
                    for j in IONS) / area_per_len
            for x in cv.length_domain
        ]
    return out
