"""
Stack-only BMED flowsheet: one NMSU bipolar-membrane electrodialysis unit,
no pumps, splitters, mixers or recycles.

    S1 brine (NaCl, 1 L/s)        -> inlet_diluate  | outlet_diluate -> S4 desalted brine
    S2 low-TDS water (0.5 L/s)    -> inlet_acidate  | outlet_acidate -> S5 acid (HCl)
    S3 low-TDS water (0.5 L/s)    -> inlet_basate   | outlet_basate  -> S6 base (NaOH)

Unit configuration, parameters, inlet streams and stack design are those of
``unit_models/bpmed.py`` (``build`` and ``set_fixed_operation``) and
``flowsheets/bpmed.py`` (``setup_feeds``):

* constant voltage, 150 V; 50 triplets; 1 m x 1 m cells; 0.38 mm diluate
  channel; acid and base channel heights free, set by equal channel
  velocities (``equal_acidate_velocity``, ``equal_basate_velocity``);
* brine 360 g/L NaCl at 1 L/s; acid and base channels fed 0.5 L/s each of
  0.01 g/L NaCl; H+ and OH- at 1e-8 mol/s in every inlet (as the bpmed.py
  input translators set them);
* outlet pressures 1 atm, inlet pressures computed (bpmed.py fixes the stack
  outlets at 101325 Pa and lets the pumps supply the pressure drop).

Run either NMSU model, before or after the electroneutrality fixes:

    python simple_bmed.py --model {original,fixed}

``original`` is ``unit_models/Biploar_and_Electrodialysis_1D_nmsu.py`` (the
model as on main); ``fixed`` is
``unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py``.
Run each model in its own process. The measurements are written to
``electroneutrality_validation/results/simple_bmed_<model>.json``.
"""

import argparse
import json
import os

import numpy as np

from pyomo.environ import ConcreteModel, Constraint, value, assert_optimal_termination
from idaes.core import FlowsheetBlock
import idaes.core.util.scaling as iscale
import idaes.logger as idaeslog
from idaes.core.util.model_statistics import degrees_of_freedom
from idaes.core.util.exceptions import InitializationError
from watertap.core.solvers import get_solver
from watertap.property_models.multicomp_aq_sol_prop_pack import (
    ActivityCoefficientModel,
    DensityCalculation,
)

from brine_valorization.property_models.mcas_with_enthalpy import (
    MCASWEParameterBlock,
)

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results")

IONS = ("Na_+", "Cl_-", "H_+", "OH_-")
CHARGE = {"Na_+": 1, "Cl_-": -1, "H_+": 1, "OH_-": -1}
CHANNELS = ("diluate", "acidate", "basate")

# bpmed.py::create_bpmed_property_package
PROPS = {
    "solute_list": list(IONS),
    "mw_data": {"H2O": 18e-3, "Na_+": 23e-3, "Cl_-": 35.5e-3, "H_+": 1e-3, "OH_-": 17.0e-3},
    "elec_mobility_data": {
        ("Liq", "Na_+"): 5.19e-8,
        ("Liq", "Cl_-"): 7.92e-8,
        ("Liq", "H_+"): 36.23e-8,
        ("Liq", "OH_-"): 20.64e-8,
    },
    "charge": CHARGE,
    "diffusivity_data": {
        ("Liq", "Na_+"): 1.33e-9,
        ("Liq", "Cl_-"): 2.03e-9,
        ("Liq", "H_+"): 9.31e-9,
        ("Liq", "OH_-"): 5.27e-9,
    },
    "activity_coefficient_model": ActivityCoefficientModel.ideal,
    "density_calculation": DensityCalculation.constant,
}

# flowsheets/bpmed.py::setup_feeds (feed molar masses of NaCl)
MW_NA_FEED, MW_CL_FEED, MW_H2O_FEED = 22.98977e-3, 35.45e-3, 18e-3
BRINE_NACL = 360.0  # g/L
LOW_TDS_NACL = 0.01  # g/L
BRINE_FLOW = 1e-3  # m3/s (1 L/s)
LOW_TDS_FLOW = 1e-3  # m3/s, split 50/50 to acid and base channels
TRACE = 1e-8  # mol/s of H+ and OH- in each inlet
TEMPERATURE = 298.15
P_OUT = 101325.0
P_IN_GUESS = 101325.0 + 3e5  # bpmed.py pump deltaP during initialization

# bpmed.py::set_fixed_operation, membrane transport properties
TRANSPORT = {
    "aem": 0.97,
    "cem": 0.96,
    "cem_+1_diffusivity": 2.00e-10,
    "aem_+1_diffusivity": 7.50e-11,
    "cem_-1_diffusivity": 1.50e-10,
    "aem_-1_diffusivity": 1.90e-10,
    "cem_water": 5.8,
    "aem_water": 4.3,
}


def _model_module(model):
    if model == "original":
        from brine_valorization.unit_models import (
            Biploar_and_Electrodialysis_1D_nmsu as mod,  # original, as on main
        )
    elif model == "fixed":
        from brine_valorization.unit_models import (
            bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix as mod,
        )
    else:
        raise ValueError(f"model must be 'original' or 'fixed', not {model!r}")
    return mod


def inlet_flows(nacl_g_per_L, flow_m3_s):
    """Molar flows (mol/s) of an NaCl solution at constant density 1000 kg/m3,
    as MultiCompFeed sets them in flowsheets/bpmed.py."""
    m_salt = nacl_g_per_L * flow_m3_s  # g/L = kg/m3, so kg/s
    n_nacl = m_salt / (MW_NA_FEED + MW_CL_FEED)
    m_water = 1000.0 * flow_m3_s - m_salt
    return {
        "H2O": m_water / MW_H2O_FEED,
        "Na_+": n_nacl,
        "Cl_-": n_nacl,
        "H_+": TRACE,
        "OH_-": TRACE,
    }


def fix_parameters(u):
    """Stack design and constitutive parameters of
    bpmed.py::set_fixed_operation."""
    u.cell_triplet_num.fix(50)
    u.electrical_stage_num.fix(1)
    u.cell_length.fix(1)
    u.cell_width.fix(1)
    u.channel_height["diluate"].fix(0.00038)
    u.channel_height["acidate"].fix(0.00038)
    u.channel_height["basate"].fix(0.00038)
    u.channel_height["acidate"].setlb(0.00015)
    u.channel_height["basate"].setlb(0.00015)
    u.velocity_diluate[0, 0].setlb(0.05)
    u.velocity_diluate[0, 0].setub(0.25)
    for v in (u.velocity_acidate, u.velocity_basate):
        v[0, 0].setlb(0.01)
        v[0, 0].setub(0.25)

    u.spacer_porosity.fix(0.9)
    u.shadow_factor.fix(1)
    u.membrane_thickness["aem"].fix(570.0e-6)
    u.membrane_thickness["cem"].fix(570.0e-6)
    u.membrane_thickness["bpem"].fix(2 * 570.0e-6)
    u.diffus_mass.fix(1.6e-9)

    for j in IONS:
        z = CHARGE[j]
        if j in ("H_+", "OH_-"):
            t_aem, t_cem, t_bpm = 0, 0, 1
            d_aem = d_cem = 0
        elif z == 1:
            t_aem, t_cem, t_bpm = 1 - TRANSPORT["aem"], TRANSPORT["cem"], 0
            d_cem, d_aem = TRANSPORT["cem_+1_diffusivity"], TRANSPORT["aem_+1_diffusivity"]
        else:
            t_aem, t_cem, t_bpm = TRANSPORT["aem"], 1 - TRANSPORT["cem"], 0
            d_cem, d_aem = TRANSPORT["cem_-1_diffusivity"], TRANSPORT["aem_-1_diffusivity"]
        u.ion_trans_number_membrane["aem", j].fix(t_aem)
        u.ion_trans_number_membrane["cem", j].fix(t_cem)
        u.ion_trans_number_membrane["bpem", j].fix(t_bpm)
        u.solute_diffusivity_membrane["aem", j].fix(d_aem)
        u.solute_diffusivity_membrane["cem", j].fix(d_cem)
        u.solute_diffusivity_membrane["bpem", j].fix(0)

    u.water_trans_number_membrane["cem"].fix(TRANSPORT["cem_water"])
    u.water_trans_number_membrane["aem"].fix(TRANSPORT["aem_water"])
    u.water_trans_number_membrane["bpem"].fix(
        (TRANSPORT["cem_water"] + TRANSPORT["aem_water"]) / 2
    )
    u.water_permeability_membrane["bpem"].fix((2.16e-14 + 1.75e-14) / 2)
    u.water_permeability_membrane["cem"].fix(2.16e-14)
    u.water_permeability_membrane["aem"].fix(1.75e-14)

    u.current_utilization.fix(1)
    u.electrodes_resistance.fix(0.01)
    u.voltage_applied[0].fix(150)
    u.membrane_fixed_charge.fix(5e3)
    u.conc_water.fix(50e3)
    u.kr.fix(1.3e10)
    u.k2_zero.fix(2e-6)
    u.relative_permittivity.fix(30)
    u.membrane_fixed_catalyst_cem.fix(5e3)
    u.membrane_fixed_catalyst_aem.fix(5e3)
    u.k_a.fix(1e1)
    u.k_b.fix(5e4)


def add_equal_velocity(u):
    """bpmed.py::set_fixed_operation: acid and base channel velocities equal
    the diluate velocity; their channel heights are freed."""
    u.equal_acidate_velocity = Constraint(
        expr=u.velocity_acidate[0, 0] == u.velocity_diluate[0, 0]
    )
    u.equal_basate_velocity = Constraint(
        expr=u.velocity_basate[0, 0] == u.velocity_diluate[0, 0]
    )
    iscale.constraint_scaling_transform(u.equal_acidate_velocity, 1 / 0.0001)
    iscale.constraint_scaling_transform(u.equal_basate_velocity, 1 / 0.0001)
    u.channel_height["acidate"].unfix()
    u.channel_height["basate"].unfix()


def scale(m):
    """Scaling factors of bpmed.py::scale_before_initialization that apply to
    the stack."""
    u = m.fs.stack[0]
    for var in (
        u.solute_diffusivity_membrane,
        u.membrane_thickness,
        u.water_permeability_membrane,
        u.channel_height,
        u.conc_water,
        u.membrane_fixed_charge,
        u.diffus_mass,
        u.relative_permittivity,
        u.kr,
        u.k2_zero,
    ):
        for idx in var:
            v = value(var[idx])
            iscale.set_scaling_factor(var[idx], 1 / v if v else 1)
    iscale.set_scaling_factor(u.cell_width, 1)
    iscale.set_scaling_factor(u.cell_length, 1)
    iscale.set_scaling_factor(u.pressure_drop, 1e-5)
    iscale.set_scaling_factor(u.pressure_drop_total, 1e-5)
    iscale.set_scaling_factor(u.N_Re, 1e-2)
    iscale.set_scaling_factor(u.N_Sh, 1)
    iscale.set_scaling_factor(u.N_Sc, 1)
    iscale.set_scaling_factor(u.friction_factor, 1e-2)
    iscale.set_scaling_factor(u.hydraulic_diameter, 1e4)
    iscale.constraint_scaling_transform(u.eq_hydraulic_diameter, 1e4)
    for v in (u.velocity_diluate, u.velocity_acidate, u.velocity_basate):
        iscale.set_scaling_factor(v, 1e2)
    iscale.set_scaling_factor(u.k_a, 1e-2)
    iscale.set_scaling_factor(u.k_b, 1e-3)
    iscale.set_scaling_factor(u.flux_splitting, 1e4)
    iscale.set_scaling_factor(u.current_density_x, 1e-3)
    iscale.set_scaling_factor(u.voltage_x, 1e-2)
    iscale.set_scaling_factor(u.cell_triplet_num, 1 / 100)
    iscale.set_scaling_factor(u.electrodes_resistance, 1e2)
    iscale.calculate_scaling_factors(m)


def build(model="fixed", finite_elements=10):
    mod = _model_module(model)
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.properties = MCASWEParameterBlock(**PROPS)
    m.fs.properties.set_default_scaling("flow_mol_phase_comp", 1e-1, index=("Liq", "H2O"))
    for j in ("Na_+", "Cl_-"):
        m.fs.properties.set_default_scaling("flow_mol_phase_comp", 1, index=("Liq", j))
    for j in ("H_+", "OH_-"):
        m.fs.properties.set_default_scaling("flow_mol_phase_comp", 1, index=("Liq", j))

    # unit_models/bpmed.py::build
    m.fs.stack = mod.Bipolar_and_Electrodialysis1D(
        [0],
        property_package=m.fs.properties,
        has_pressure_change=True,
        pressure_drop_method=mod.PressureDropMethod.Darcy_Weisbach,
        operation_mode=mod.ElectricalOperationMode.Constant_Voltage,
        finite_elements=finite_elements,
        friction_factor_method=mod.FrictionFactorMethod.Gurreri,
        hydraulic_diameter_method=mod.HydraulicDiameterMethod.conventional,
        has_catalyst=True,
        salt_calculation=True,
        limiting_current_density_method_bpem=mod.LimitingCurrentDensitybpemMethod.Empirical,
    )
    u = m.fs.stack[0]
    fix_parameters(u)
    add_equal_velocity(u)
    # The acid and base inlets carry almost no ions (0.01 g/L NaCl and trace
    # H+/OH-), so the empirical BPM resistance 0.108/sum(c_mass) is very large
    # at x = 0 (~470 ohm m2) and exceeds the default bounds. In bpmed.py the
    # feed-and-bleed recycle keeps ions in those inlets; here the bounds are
    # widened, as in electroneutrality_validation/nmsu_test_stack.py.
    u.total_areal_resistance_x.setub(None)
    u.voltage_x.setub(None)

    feeds = {
        "diluate": inlet_flows(BRINE_NACL, BRINE_FLOW),
        "acidate": inlet_flows(LOW_TDS_NACL, LOW_TDS_FLOW / 2),
        "basate": inlet_flows(LOW_TDS_NACL, LOW_TDS_FLOW / 2),
    }
    for ch, flows in feeds.items():
        port = getattr(u, f"inlet_{ch}")
        for j, n in flows.items():
            port.flow_mol_phase_comp[0, "Liq", j].fix(n)
        port.temperature[0].fix(TEMPERATURE)
        port.pressure[0].fix(P_IN_GUESS)
    scale(m)
    return m


def _set_low_tds_inlets(u, nacl_g_per_L):
    for ch in ("acidate", "basate"):
        port = getattr(u, f"inlet_{ch}")
        for j, n in inlet_flows(nacl_g_per_L, LOW_TDS_FLOW / 2).items():
            port.flow_mol_phase_comp[0, "Liq", j].fix(n)


# Continuation start for the acid/base inlet NaCl (g/L). Initializing directly
# at 0.01 g/L fails: the x = 0 node has almost no ions in the acid/base
# channels, so the empirical BPM resistance is ~470 ohm m2 there and IPOPT
# lands in restoration. Starting at 10 g/L and stepping down converges.
CONTINUATION_START = 10.0  # g/L
CONTINUATION_STEPS = 12


def solve(m, tee=False):
    """Initialize with acid/base inlets at CONTINUATION_START g/L, step them
    down (log-spaced) to LOW_TDS_NACL, then fix the outlet pressures at 1 atm
    and solve for the inlet pressures, as bpmed.py does."""
    u = m.fs.stack[0]
    assert degrees_of_freedom(m) == 0, degrees_of_freedom(m)
    solver = get_solver(options={"max_iter": 5000})
    _set_low_tds_inlets(u, CONTINUATION_START)
    try:
        u.initialize(outlvl=idaeslog.ERROR)
    except InitializationError:
        print("initialize() did not converge; re-solving from its end point")
    res = solver.solve(m, tee=tee)
    assert_optimal_termination(res)
    for c in np.logspace(
        np.log10(CONTINUATION_START), np.log10(LOW_TDS_NACL), CONTINUATION_STEPS + 1
    )[1:]:
        _set_low_tds_inlets(u, c)
        res = solver.solve(m, tee=tee)
        assert_optimal_termination(res)
    _set_low_tds_inlets(u, LOW_TDS_NACL)
    # Hydrostatic pressure enters only the momentum balances (the membrane
    # water flux uses osmotic pressure), so shifting every channel pressure by
    # the same offset keeps the solution. Do that so the outlets sit at 1 atm
    # before swapping the fixed inlet pressures for fixed outlet pressures; a
    # plain re-solve across a ~3 bar step fails for the fixed model.
    shift = P_OUT - value(u.outlet_diluate.pressure[0])
    for ch in CHANNELS:
        for sb in getattr(u, ch).properties.values():
            sb.pressure.set_value(value(sb.pressure) + shift)
    for ch in CHANNELS:
        getattr(u, f"inlet_{ch}").pressure[0].unfix()
        getattr(u, f"outlet_{ch}").pressure[0].fix(P_OUT)
    assert degrees_of_freedom(m) == 0, degrees_of_freedom(m)
    res = solver.solve(m, tee=tee)
    assert_optimal_termination(res)
    return res


def measurements(m):
    """The measurements of interest at the solved state."""
    u = m.fs.stack[0]
    mw = {j: value(m.fs.properties.mw_comp[j]) for j in ("H2O",) + IONS}
    mw_hcl = mw["H_+"] + mw["Cl_-"]
    mw_naoh = mw["Na_+"] + mw["OH_-"]
    mw_nacl = mw["Na_+"] + mw["Cl_-"]

    def outlet_state(ch):
        cv = getattr(u, ch)
        return cv.properties[0, cv.length_domain.last()]

    def stream(ch):
        s = outlet_state(ch)
        n = {j: value(s.flow_mol_phase_comp["Liq", j]) for j in ("H2O",) + IONS}
        m_tot = sum(n[j] * mw[j] for j in n)
        return s, n, m_tot

    out = {}

    # Acid and base products: volumetric flow, wt% (bpmed.py basis: HCl mass
    # = H+ flow x M_HCl, NaOH mass = OH- flow x M_NaOH, over total stream
    # mass) and purity (product over product + NaCl carried by the impurity
    # ion: Na+ in the acid, Cl- in the base).
    for ch, product, ion, impurity, mw_p in (
        ("acidate", "HCl", "H_+", "Na_+", mw_hcl),
        ("basate", "NaOH", "OH_-", "Cl_-", mw_naoh),
    ):
        s, n, m_tot = stream(ch)
        m_product = n[ion] * mw_p
        m_impurity_salt = n[impurity] * mw_nacl
        out[ch] = {
            "product": product,
            "flow_vol_L_per_s": value(s.flow_vol_phase["Liq"]) * 1e3,
            "flow_mass_kg_per_s": m_tot,
            "product_flow_kg_per_s": m_product,
            "product_wt_pct": 100 * m_product / m_tot,
            "impurity_ion": impurity,
            "impurity_conc_mol_per_L": value(s.conc_mol_phase_comp["Liq", impurity]) * 1e-3,
            "impurity_NaCl_wt_pct": 100 * m_impurity_salt / m_tot,
            "purity_pct": 100 * m_product / (m_product + m_impurity_salt),
            "conc_mol_per_L": {
                j: value(s.conc_mol_phase_comp["Liq", j]) * 1e-3 for j in IONS
            },
        }

    # Desalted brine: outlet NaCl concentration
    s, n, m_tot = stream("diluate")
    c = {j: value(s.conc_mol_phase_comp["Liq", j]) * 1e-3 for j in IONS}
    out["diluate"] = {
        "flow_vol_L_per_s": value(s.flow_vol_phase["Liq"]) * 1e3,
        "conc_mol_per_L": c,
        # NaCl counted on each ion: they differ when the outlet is not neutral
        "NaCl_g_per_L_Na_basis": c["Na_+"] * mw_nacl * 1e3,
        "NaCl_g_per_L_Cl_basis": c["Cl_-"] * mw_nacl * 1e3,
    }

    # Net charge sum_j z_j c_j (mol/m3) along each channel, and relative to
    # the total ion concentration sum_j |z_j| c_j
    xs = list(u.diluate.length_domain)
    net = {"x": xs}
    for ch in CHANNELS:
        cv = getattr(u, ch)
        zc, rel = [], []
        for x in xs:
            cc = {j: value(cv.properties[0, x].conc_mol_phase_comp["Liq", j]) for j in IONS}
            q = sum(CHARGE[j] * cc[j] for j in IONS)
            zc.append(q)
            rel.append(q / sum(abs(CHARGE[j]) * cc[j] for j in IONS))
        net[ch] = {
            "net_charge_mol_per_m3": zc,
            "net_charge_relative": rel,
            "outlet_net_charge_mol_per_m3": zc[-1],
            "outlet_net_charge_relative": rel[-1],
        }
    out["net_charge"] = net

    # Operating point, for context. In constant-voltage mode the model has no
    # total-current variable: integrate i(x) over the normalized length
    # (trapezoid rule).
    i_x = [value(u.current_density_x[0, x]) for x in xs]
    i_avg = sum(0.5 * (i_x[k] + i_x[k + 1]) * (xs[k + 1] - xs[k]) for k in range(len(xs) - 1))
    current_A = i_avg * value(u.cell_width * u.cell_length * u.shadow_factor)
    out["operation"] = {
        "voltage_V": value(u.voltage_applied[0]),
        "current_A": current_A,
        "current_density_avg_A_per_m2": i_avg,
        "current_density_A_per_m2": i_x,
        "velocity_m_per_s": value(u.velocity_diluate[0, 0]),
        "channel_height_mm": {
            ch: value(u.channel_height[ch]) * 1e3 for ch in CHANNELS
        },
        "inlet_pressure_bar": {
            ch: value(getattr(u, f"inlet_{ch}").pressure[0]) / 1e5 for ch in CHANNELS
        },
    }
    return out


def run(model, finite_elements=10, tee=False, save=True):
    m = build(model, finite_elements=finite_elements)
    solve(m, tee=tee)
    res = {"model": model, **measurements(m)}
    if save:
        os.makedirs(RESULTS, exist_ok=True)
        path = os.path.join(RESULTS, f"simple_bmed_{model}.json")
        with open(path, "w") as f:
            json.dump(res, f, indent=2)
        print(f"wrote {path}")
    return m, res


def summarize(res):
    a, b, d, op = res["acidate"], res["basate"], res["diluate"], res["operation"]
    print(f"\n=== {res['model']} model ===")
    print(f"V = {op['voltage_V']:.1f} V, I = {op['current_A']:.1f} A "
          f"({op['current_density_avg_A_per_m2']:.1f} A/m2), "
          f"v = {op['velocity_m_per_s']:.4f} m/s, heights (mm) {op['channel_height_mm']}")
    for s in (a, b):
        print(f"{s['product']:>5}: {s['flow_vol_L_per_s']:.4f} L/s, "
              f"{s['product_wt_pct']:.3f} wt%, purity {s['purity_pct']:.2f} % "
              f"({s['impurity_ion']} {s['impurity_conc_mol_per_L']:.4g} mol/L)")
    print(f"diluate: {d['flow_vol_L_per_s']:.4f} L/s, NaCl "
          f"{d['NaCl_g_per_L_Na_basis']:.2f} g/L (Na basis), "
          f"{d['NaCl_g_per_L_Cl_basis']:.2f} g/L (Cl basis)")
    nc = res["net_charge"]
    for ch in CHANNELS:
        print(f"net charge {ch:>8}: outlet {nc[ch]['outlet_net_charge_mol_per_m3']:+.4g} mol/m3 "
              f"({100 * nc[ch]['outlet_net_charge_relative']:+.3g} % of ions), "
              f"max |.| along x {max(abs(q) for q in nc[ch]['net_charge_mol_per_m3']):.4g}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--model", choices=["original", "fixed"], required=True)
    ap.add_argument("--finite-elements", type=int, default=10)
    ap.add_argument("--tee", action="store_true")
    args = ap.parse_args()
    _, res = run(args.model, finite_elements=args.finite_elements, tee=args.tee)
    summarize(res)
