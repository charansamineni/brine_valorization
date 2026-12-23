"""Net charge along x in each channel of the simple BMED flowsheet, original
vs fixed NMSU model. Reads results/simple_bmed_{original,fixed}.json written
by simple_bmed.py and writes results/simple_bmed_net_charge.png.
"""

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results")
MODELS = {"original": ("Original model", "#257de0"), "fixed": ("Fixed model", "#f47230")}
CHANNELS = {"diluate": "Brine (diluate)", "acidate": "Acid (HCl)", "basate": "Base (NaOH)"}
TEXT, MUTED, GRID = "#1a1a1a", "#6b6b6b", "#e3e3e3"


def load():
    return {k: json.load(open(os.path.join(RESULTS, f"simple_bmed_{k}.json"))) for k in MODELS}


def plot(res):
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": TEXT,
                         "xtick.color": MUTED, "ytick.color": MUTED})
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8))
    for c, (ch, title) in enumerate(CHANNELS.items()):
        ax = axes[c]
        ax.axhline(0, color=MUTED, lw=0.8, zorder=1)
        for mdl, (label, color) in MODELS.items():
            nc = res[mdl]["net_charge"]
            ax.plot(nc["x"], nc[ch]["net_charge_mol_per_m3"], color=color, lw=2, marker="o",
                    ms=4, zorder=3, label=label, markeredgecolor="white", markeredgewidth=0.8)
        ax.grid(axis="y", color=GRID, lw=0.6)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.set_title(title, color=TEXT, fontsize=11)
        ax.set_xlabel("Position along channel, x (m)")
        if c == 0:
            ax.set_ylabel("Net charge (mol/m$^{3}$)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    out = os.path.join(RESULTS, "simple_bmed_net_charge.png")
    fig.savefig(out, dpi=200)
    return out


if __name__ == "__main__":
    print("wrote", plot(load()))
