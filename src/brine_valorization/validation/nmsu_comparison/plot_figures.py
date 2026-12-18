"""
Figures comparing the original and fixed NMSU BMED models on the bpmed.py
benchmark flowsheet. Reads results/*.json written by run_cases.py and writes
PNG and PDF files to figures/.

    python plot_figures.py

fig1_charge_flux       Net charge flux into each channel along the stack (square point)
fig4_concentrations    Ion concentrations and net charge along the stack (square point)
fig5_electrical        Current density, BPM voltage and areal resistance (square point)
fig7_optimized         Optimized benchmark point, key results
fig9_feed_sweep        Re-optimized results against feed NaCl concentration
"""

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
OUT = os.path.join(HERE, "figures")

# Categorical slots 1 and 2 of the reference palette (dataviz skill), fixed
# per model so the colors never swap between figures.
COLOR = {"fixed": "#257de0", "original": "#f47230"}
LABEL = {"original": "Original model", "fixed": "Fixed model"}
TEXT = "#191919"
TEXT2 = "#666666"
GRID = "#e6e6e6"
ORDER = ("original", "fixed")

plt.rcParams.update(
    {
        "font.size": 9,
        "axes.edgecolor": "#bdbdbd",
        "axes.labelcolor": TEXT,
        "axes.titlesize": 9.5,
        "axes.titleweight": "bold",
        "axes.titlecolor": TEXT,
        "xtick.color": TEXT2,
        "ytick.color": TEXT2,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "figure.dpi": 100,
        "savefig.dpi": 200,
        "lines.linewidth": 2,
        "lines.solid_capstyle": "round",
    }
)

CH_TITLE = {"diluate": "Salt (diluate)", "acidate": "Acid", "basate": "Base"}
ION_TITLE = {"Na_+": "Na⁺", "Cl_-": "Cl⁻", "H_+": "H⁺", "OH_-": "OH⁻"}


# Square-point figures use one stack for both models: the fixed model's
# initialized design at 70 % of its length (run_cases.py --design-from
# results/square_fixed.json --length-scale 0.7). The initialized designs
# themselves cannot be shared: each sits where the BPM salt leak equals the
# current at the outlet, and the other model is infeasible there.
SQUARE = "square_{}_on_fixed_design_L0.7"


def design_note(sq):
    s = sq["fixed"]["summary"]
    return (f"{s['triplets']:.0f} triplets, {s['cell_length']:.1f} m × "
            f"{s['cell_width']:.2f} m cells, {s['voltage']:.0f} V, "
            f"{s['nacl_feed_g_L']:.0f} g/L NaCl")


def load(name):
    out = {}
    for mdl in ORDER:
        p = os.path.join(RES, (name.format(mdl) if "{}" in name else f"{name}_{mdl}") + ".json")
        if os.path.exists(p):
            with open(p) as f:
                out[mdl] = json.load(f)
    return out


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


def legend_top(fig, ncol=2):
    handles = [
        plt.Line2D([], [], color=COLOR[m], lw=2, label=LABEL[m]) for m in ORDER
    ]
    fig.legend(handles=handles, loc="upper left", ncol=ncol,
               bbox_to_anchor=(0.0, 1.0), fontsize=9, handlelength=1.8)


def zero_line(ax):
    ax.axhline(0, color="#9c9c9c", lw=0.8, zorder=1)


def profile_lines(ax, data, key, scale=1.0):
    for mdl in ORDER:
        if mdl not in data:
            continue
        p = data[mdl]["profiles"]
        ax.plot(p["x"], [v * scale for v in p[key]], color=COLOR[mdl], zorder=3)
    ax.set_xlim(0, 1)


def fig1(sq):
    fig, axs = plt.subplots(1, 3, figsize=(10, 3.1), sharey=True)
    for ax, k in zip(axs, ("diluate", "acidate", "basate")):
        zero_line(ax)
        profile_lines(ax, sq, f"q_{k}")
        ax.set_title(CH_TITLE[k], loc="left")
        ax.set_xlabel("Position along stack, x/L")
    axs[0].set_ylabel("Net charge flux into channel\nF Σ zⱼ Nⱼ  (A/m²)")
    legend_top(fig)
    fig.suptitle(
        f"Same stack, both models ({design_note(sq)}): charge entering each channel",
        x=0.0, y=1.08, ha="left", fontsize=10.5, fontweight="bold", color=TEXT,
    )
    fig.text(0.0, -0.08, "Zero means the channel stays electroneutral. "
             "Positive: the channel gains positive charge.",
             color=TEXT2, fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    save(fig, "fig1_charge_flux")


def fig4(sq):
    # Only the ions present at more than trace level in each channel
    rows = (
        ("acidate", ("Na_+", "Cl_-", "H_+")),
        ("basate", ("Na_+", "Cl_-", "OH_-")),
        ("diluate", ("Na_+", "Cl_-")),
    )
    fig, axs = plt.subplots(3, 4, figsize=(11, 7.2))
    for r, (k, ions) in enumerate(rows):
        for c in range(3):
            ax = axs[r, c]
            if c >= len(ions):
                ax.axis("off")
                continue
            j = ions[c]
            profile_lines(ax, sq, f"c_{k}_{j}", scale=1e-3)
            ax.set_title(f"{CH_TITLE[k]}: {ION_TITLE[j]}", loc="left")
            ax.set_ylim(bottom=0)
            if c == 0:
                ax.set_ylabel("Concentration (mol/L)")
        ax = axs[r, 3]
        zero_line(ax)
        profile_lines(ax, sq, f"zc_{k}", scale=1e-3)
        ax.set_title(f"{CH_TITLE[k]}: net charge Σ zⱼcⱼ", loc="left")
        ax.set_ylabel("mol/L", color=TEXT2)
    for ax in axs[-1]:
        ax.set_xlabel("x/L")
    axs[1, 2].set_xlabel("x/L")
    legend_top(fig)
    fig.suptitle(f"Same stack, both models ({design_note(sq)}): "
                 "ion concentrations along the stack",
                 x=0.0, y=1.04, ha="left", fontsize=10.5, fontweight="bold",
                 color=TEXT)
    fig.text(0.0, -0.02, "H⁺ in the base and diluate and OH⁻ in the acid and "
             "diluate stay at trace level (about 1e-8 mol/L) and are not shown.",
             color=TEXT2, fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    save(fig, "fig4_concentrations")


def fig5(sq):
    fig, axs = plt.subplots(1, 3, figsize=(10, 3.1))
    spec = (
        ("current_density", 1.0, "Current density", "i (A/m²)"),
        ("voltage_bpm", 1.0, "BPM junction voltage", "U_bpm (V)"),
        ("areal_resistance", 1e4, "Total areal resistance of the stack", "r_tot (Ω cm²)"),
    )
    for ax, (key, s, title, yl) in zip(axs, spec):
        profile_lines(ax, sq, key, scale=s)
        ax.set_title(title, loc="left")
        ax.set_ylabel(yl)
        ax.set_xlabel("Position along stack, x/L")
    axs[0].set_ylim(bottom=0)
    legend_top(fig)
    fig.suptitle(f"Same stack, both models ({design_note(sq)}): electrical profiles",
                 x=0.0, y=1.08, ha="left", fontsize=10.5, fontweight="bold",
                 color=TEXT)
    fig.tight_layout()
    save(fig, "fig5_electrical")


def fig7(sw):
    pts = {m: sw[m][0]["summary"] for m in ORDER if m in sw}
    spec = (
        ("LCOP_HCl", 1, "LCOP HCl", "USD/kg", "{:.3f}"),
        ("LCOP_NaOH", 1, "LCOP NaOH", "USD/kg", "{:.3f}"),
        ("SEC_HCl", 1, "SEC HCl", "kWh/kg", "{:.2f}"),
        ("SEC_NaOH", 1, "SEC NaOH", "kWh/kg", "{:.2f}"),
        ("voltage", 1, "Applied voltage", "V", "{:.0f}"),
        ("triplets", 1, "Cell triplets", "", "{:.0f}"),
        ("membrane_area_per_type", 1, "Area per membrane type", "m²", "{:.0f}"),
        ("mean_current_density", 1, "Mean current density", "A/m²", "{:.0f}"),
        ("nacl_recovery", 100, "NaCl recovery", "%", "{:.1f}"),
        ("conc_HCl", 100, "HCl product strength", "wt %", "{:.2f}"),
        ("Na_per_H_acid", 1, "Na⁺ in acid product", "mol Na⁺ / mol H⁺", "{:.3f}"),
        ("Cl_per_OH_base", 1, "Cl⁻ in base product", "mol Cl⁻ / mol OH⁻", "{:.3f}"),
    )
    fig, axs = plt.subplots(3, 4, figsize=(10, 7))
    for ax, (key, s, title, unit, fmt) in zip(axs.flat, spec):
        vals = [pts[m][key] * s for m in ORDER]
        bars = ax.bar([0, 1], vals, width=0.6,
                      color=[COLOR[m] for m in ORDER], zorder=3)
        for b, v in zip(bars, vals):
            ax.annotate(fmt.format(v), (b.get_x() + b.get_width() / 2, v),
                        xytext=(0, 2), textcoords="offset points",
                        ha="center", va="bottom", fontsize=8, color=TEXT)
        ax.set_xticks([0, 1], ["Original", "Fixed"])
        ax.set_title(title, loc="left")
        ax.set_ylabel(unit, color=TEXT2)
        ax.grid(axis="x", visible=False)
        ax.set_ylim(0, max(vals) * 1.2 if max(vals) > 0 else 1)
    fig.suptitle("Optimized benchmark point (360 g/L NaCl): original vs fixed model",
                 x=0.0, y=1.0, ha="left", fontsize=10.5, fontweight="bold",
                 color=TEXT)
    fig.text(0.0, -0.01, "Each model's flowsheet optimized separately "
             "(flowsheets/bpmed.py::initialize). HCl and NaOH strengths are "
             "constrained equal.", color=TEXT2, fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    save(fig, "fig7_optimized")


def val(p, key):
    """Summary value, or for zc_* the stack-outlet value (the product bleed
    has the outlet composition)."""
    if key.startswith("zc_"):
        return p["profiles"][key][-1]
    return p["summary"][key]


def depleted(p, c_min=1.0):
    """Na+ in the acid pushed to its lower bound (< c_min mol/m3) somewhere
    in the stack: the fixed AEM co-ion transport number removes more Na+
    than the acid holds, so the point is a model artifact."""
    return min(p["profiles"]["c_acidate_Na_+"]) < c_min


def fig9(sw):
    spec = (
        ("LCOP_HCl", 1, "LCOP HCl", "USD/kg"),
        ("LCOP_NaOH", 1, "LCOP NaOH", "USD/kg"),
        ("SEC_HCl", 1, "SEC HCl", "kWh/kg"),
        ("conc_HCl", 100, "Product strength (HCl = NaOH)", "wt %"),
        ("Na_per_H_acid", 1, "Na⁺ in acid product", "mol Na⁺ / mol H⁺"),
        ("Cl_per_OH_base", 1, "Cl⁻ in base product", "mol Cl⁻ / mol OH⁻"),
        ("zc_acidate", 1e-3, "Net charge of acid product", "Σ zⱼcⱼ (mol/L)"),
        ("zc_basate", 1e-3, "Net charge of base product", "Σ zⱼcⱼ (mol/L)"),
    )
    fig, axs = plt.subplots(2, 4, figsize=(12, 5.6))
    for ax, (key, s, title, unit) in zip(axs.flat, spec):
        if key.startswith("zc_"):
            zero_line(ax)

        for mdl in ORDER:
            if mdl not in sw:
                continue
            ok = [p for p in sw[mdl] if not p.get("failed")]
            bad = [p for p in sw[mdl] if p.get("failed")]
            xs = [p["nacl"] for p in ok]
            ys = [val(p, key) * s for p in ok]
            ax.plot(xs, ys, color=COLOR[mdl], zorder=3)
            dep = [depleted(p) for p in ok]
            ax.plot([x for x, d in zip(xs, dep) if not d],
                    [y for y, d in zip(ys, dep) if not d], ls="none",
                    marker="o", ms=4, color=COLOR[mdl], zorder=4)
            ax.plot([x for x, d in zip(xs, dep) if d],
                    [y for y, d in zip(ys, dep) if d], ls="none", marker="o",
                    ms=6, mfc="white", mec=COLOR[mdl], mew=1.5, zorder=4)
            for p in bad:
                ax.axvline(p["nacl"], color=COLOR[mdl], lw=1, ls=":", zorder=2)
        ax.set_title(title, loc="left")
        ax.set_ylabel(unit, color=TEXT2)
    for ax in axs[-1]:
        ax.set_xlabel("Feed NaCl (g/L)")
    legend_top(fig)
    fig.suptitle("Flowsheet re-optimized at each feed concentration",
                 x=0.0, y=1.04, ha="left", fontsize=10.5, fontweight="bold",
                 color=TEXT)
    fig.text(0.0, -0.035,
             "Hollow markers: Na⁺ in the acid is at its lower bound (≈ 0) somewhere "
             "in the stack. The fixed AEM transport number of Na⁺ (0.03) keeps "
             "removing Na⁺ the acid no longer holds,\nso the optimizer is forced "
             "to cut the current; these points are model artifacts, not "
             "physical results. Dotted vertical line: no optimal solution found.",
             color=TEXT2, fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    save(fig, "fig9_feed_sweep")


def main():
    os.makedirs(OUT, exist_ok=True)
    sq = load(SQUARE)
    if sq:
        fig1(sq)
        fig4(sq)
        fig5(sq)
    sw = load("sweep")
    if sw:
        fig7(sw)
        fig9(sw)


if __name__ == "__main__":
    main()
