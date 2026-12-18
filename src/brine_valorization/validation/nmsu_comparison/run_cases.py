"""
Run the bpmed.py benchmark flowsheet with the original or the fixed NMSU BMED
model and save the results as JSON.

    python run_cases.py --model {original,fixed} --case {square,sweep}

square  360 g/L NaCl, solved square after BPMED.initialize. That routine sizes
        the stack itself (voltage, triplets, cell length and width fitted to
        150 V, 0.05 m/s diluate velocity and 50 % NaCl recovery) and then fixes
        that design, so each model gets its own stack. With
        --design-from results/square_fixed.json the voltage, triplet number,
        cell length and width are then set to that run's values and the
        flowsheet re-solved, so both models run the same stack; the result is
        written to square_<model>_on_fixed_design.json.
sweep   flowsheets/bpmed.py::initialize at 360 g/L (the optimized benchmark
        point), then the feed NaCl concentration stepped down to 20 g/L, the
        flowsheet re-optimized at each step from the previous solution.

The original model is the frozen copy validation/nmsu_original.py (commit
2dacba7); it is swapped into unit_models/bpmed.py before the flowsheet is
built. Each run should be its own process.
"""

import argparse
import json
import os
import sys

import numpy as np
from pyomo.environ import value
from idaes.core.util.model_serializer import to_json, from_json

HERE = os.path.dirname(os.path.abspath(__file__))
F = 96485.33212
IONS = ("Na_+", "Cl_-", "H_+", "OH_-")
CHARGE = {"Na_+": 1, "Cl_-": -1, "H_+": 1, "OH_-": -1}
CHANNELS = ("diluate", "acidate", "basate")


def use_original_model():
    """Make unit_models/bpmed.py build the original NMSU model."""
    import brine_valorization.unit_models.bpmed as bpmed_mod
    from brine_valorization.validation import nmsu_original as orig

    for name in (
        "Bipolar_and_Electrodialysis1D",
        "ElectricalOperationMode",
        "LimitingCurrentDensitybpemMethod",
        "PressureDropMethod",
        "FrictionFactorMethod",
        "HydraulicDiameterMethod",
    ):
        setattr(bpmed_mod, name, getattr(orig, name))


def termination(res):
    return str(res.solver.termination_condition)


def stack_profiles(u):
    """Profiles along the stack (t = 0) of the NMSU unit ``u``."""
    xs = list(u.diluate.length_domain)
    area = value(u.cell_width * u.shadow_factor * u.cell_triplet_num)
    out = {"x": xs}
    for k in CHANNELS:
        cv = getattr(u, k)
        out[f"q_{k}"] = [
            F
            * sum(
                CHARGE[j] * value(cv.mass_transfer_term[0, x, "Liq", j]) for j in IONS
            )
            / area
            for x in xs
        ]
        out[f"zc_{k}"] = [
            sum(
                CHARGE[j] * value(cv.properties[0, x].conc_mol_phase_comp["Liq", j])
                for j in IONS
            )
            for x in xs
        ]
        for j in IONS:
            out[f"c_{k}_{j}"] = [
                value(cv.properties[0, x].conc_mol_phase_comp["Liq", j]) for x in xs
            ]
    out["current_density"] = [value(u.current_density_x[0, x]) for x in xs]
    out["voltage_bpm"] = [value(u.voltage_membrane_drop[0, x]) for x in xs]
    out["areal_resistance"] = [value(u.total_areal_resistance_x[0, x]) for x in xs]
    out["i_lim_bpm"] = [value(u.current_dens_lim_bpem[0, x]) for x in xs]
    return out


def bleed_ratio(state, minor, major):
    fl = state.flow_mol_phase_comp
    return value(fl["Liq", minor]) / value(fl["Liq", major])


def flowsheet_summary(m):
    b = m.fs.bpmed
    u = b.bpmed[0]
    c = m.fs.costing
    if hasattr(b, "acidate_splitter"):
        acid, base = b.acidate_splitter.bleed_state[0], b.basate_splitter.bleed_state[0]
    else:
        acid = u.acidate.properties[0, u.diluate.length_domain.last()]
        base = u.basate.properties[0, u.diluate.length_domain.last()]
    xl = u.diluate.length_domain.last()
    s = {
        "nacl_feed_g_L": value(m.fs.nacl_concentration),
        "LCOP_HCl": value(c.LCOP_HCl),
        "LCOP_NaOH": value(c.LCOP_NaOH),
        "SEC_HCl": value(c.SEC_HCl),
        "SEC_NaOH": value(c.SEC_NaOH),
        "voltage": value(u.voltage_applied[0]),
        "triplets": value(u.cell_triplet_num),
        "cell_length": value(u.cell_length),
        "cell_width": value(u.cell_width),
        "membrane_area_per_type": value(u.cell_length * u.cell_width * u.cell_triplet_num),
        "power_kW": value(u.get_power_electrical(0)) / 1e3
        if hasattr(u, "get_power_electrical")
        else None,
        "nacl_recovery": value(b.nacl_recovery),
        "conc_HCl": value(b.product_mass_concentration["bpmed", "HCl"]),
        "conc_NaOH": value(b.product_mass_concentration["bpmed", "NaOH"]),
        "flow_HCl_kg_s": value(b.flow_mass_product["bpmed", "HCl"]),
        "flow_NaOH_kg_s": value(b.flow_mass_product["bpmed", "NaOH"]),
        # Salt contamination of the products, mol per mol of acid / base
        "Na_per_H_acid": bleed_ratio(acid, "Na_+", "H_+"),
        "Cl_per_OH_base": bleed_ratio(base, "Cl_-", "OH_-"),
        # Product net charge: use profiles["zc_acidate"][-1] etc. (the
        # bleed has the stack-outlet composition; the bleed state's
        # concentrations are not evaluated).
        "mean_current_density": float(
            np.mean([value(u.current_density_x[0, x]) for x in u.diluate.length_domain])
        ),
        "outlet_current_density": value(u.current_density_x[0, xl]),
    }
    if hasattr(b, "acidate_splitter"):
        s["recycle_acid"] = value(b.acidate_splitter.split_fraction[0, "recycle"])
        s["recycle_base"] = value(b.basate_splitter.split_fraction[0, "recycle"])
    return s


def snapshot(m, terminations):
    return {
        "terminations": terminations,
        "summary": flowsheet_summary(m),
        "profiles": stack_profiles(m.fs.bpmed.bpmed[0]),
    }


DESIGN_VARS = {
    "voltage": lambda u: u.voltage_applied[0],
    "triplets": lambda u: u.cell_triplet_num,
    "cell_length": lambda u: u.cell_length,
    "cell_width": lambda u: u.cell_width,
}


def run_square(fsmod, design=None):
    from idaes.core.util.model_statistics import degrees_of_freedom
    from watertap.core.solvers import get_solver

    m = fsmod.build_bpmed(
        NaCl=360, stages=1, add_feed_bleed_for_acid_base=True,
        add_feed_bleed_for_brine=False, add_mvc=False,
    )
    m.fs.ion_conc_constraint["Na_+"].deactivate()
    assert int(degrees_of_freedom(m)) == 0
    m.fs.feed.initialize()
    m.fs.dilute_feed.initialize()
    m.fs.bpmed.initialize()
    m.fs.costing.initialize()
    assert int(degrees_of_freedom(m)) == 0
    solver = get_solver(options={"max_iter": 3000})
    terms = [termination(solver.solve(m))]
    if design is not None:
        # Step from this model's own design to the target in small moves,
        # re-solving at each, so every solve starts from a nearby solution.
        # BPMED.initialize leaves the stack where the BPM salt leak equals
        # the current at the outlet (no water splitting there); a design with
        # saltier products is infeasible. So shorten the stack first, then
        # move the other design variables.
        u = m.fs.bpmed.bpmed[0]
        start = {k: value(var(u)) for k, var in DESIGN_VARS.items()}
        own_len = start["cell_length"]
        for w in np.linspace(0, 1, 6)[1:]:
            u.cell_length.fix(own_len + w * (min(design["cell_length"], own_len) - own_len))
            terms.append(termination(solver.solve(m)))
            print(f"shorten step {w:.1f}: {terms[-1]}", flush=True)
            if terms[-1] != "optimal":
                return snapshot(m, terms)
        start["cell_length"] = value(u.cell_length)
        for w in np.linspace(0, 1, 11)[1:]:
            for k, var in DESIGN_VARS.items():
                if k in ("triplets", "cell_width"):
                    # Geometric steps keep triplets x width, and so the
                    # diluate velocity (lower bound 0.05 m/s, which the
                    # initialized design sits on), monotone between the ends.
                    var(u).fix(start[k] * (design[k] / start[k]) ** w)
                else:
                    var(u).fix(start[k] + w * (design[k] - start[k]))
            assert int(degrees_of_freedom(m)) == 0
            terms.append(termination(solver.solve(m)))
            print(f"design step {w:.1f}: {terms[-1]}", flush=True)
            if terms[-1] != "optimal":
                break
    return snapshot(m, terms)


def run_sweep(fsmod, concs):
    terms = []
    orig_solve = fsmod.solve_model

    def logged(m, **kw):
        r = orig_solve(m, **kw)
        terms.append(termination(r))
        return r

    fsmod.solve_model = logged
    fsmod.report = lambda m: None  # keep the logs short
    m = fsmod.build_bpmed(
        NaCl=360, stages=1, add_feed_bleed_for_acid_base=True,
        add_feed_bleed_for_brine=False, add_mvc=False,
    )
    fsmod.initialize(m)
    points = [dict(snapshot(m, list(terms)), nacl=360.0)]
    good = to_json(m, return_dict=True)
    c_prev = 360.0
    for c in concs:
        terms.clear()
        # Try the full step; if it fails, go back to the last good solution
        # and approach c in smaller steps.
        for n_sub in (1, 4, 10):
            ok = True
            for cc in np.linspace(c_prev, c, n_sub + 1)[1:]:
                m.fs.nacl_concentration.fix(cc)
                fsmod.solve_model(m)
                if terms[-1] != "optimal":
                    ok = False
                    break
            if ok:
                break
            from_json(m, sd=good)
        if ok:
            points.append(dict(snapshot(m, list(terms)), nacl=float(c)))
            good = to_json(m, return_dict=True)
            c_prev = float(c)
        else:
            points.append({"nacl": float(c), "terminations": list(terms),
                           "failed": True})
        print(f"NaCl {c:.0f} g/L: {terms}", flush=True)
    return points


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", choices=["original", "fixed"], required=True)
    ap.add_argument("--case", choices=["square", "sweep"], required=True)
    ap.add_argument("--design-from", default=None)
    ap.add_argument("--length-scale", type=float, default=1.0,
                    help="multiply the cell length of --design-from by this")
    a = ap.parse_args()
    if a.model == "original":
        use_original_model()
    import brine_valorization.flowsheets.bpmed as fsmod

    suffix = ""
    if a.case == "square":
        design = None
        if a.design_from:
            with open(a.design_from) as f:
                design = json.load(f)["summary"]
            design["cell_length"] *= a.length_scale
            suffix = "_on_" + os.path.basename(a.design_from)[len("square_"):-5] + "_design"
            if a.length_scale != 1.0:
                suffix += f"_L{a.length_scale:g}"
        out = run_square(fsmod, design)
    else:
        out = run_sweep(fsmod, np.linspace(340, 20, 17))
    path = os.path.join(HERE, "results", f"{a.case}_{a.model}{suffix}.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", path)


if __name__ == "__main__":
    sys.exit(main())
