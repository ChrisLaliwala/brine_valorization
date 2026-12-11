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
# Axes-fraction position of the fixed-model note, chosen to avoid the curves
NOTE_POS = [[(0.04, 0.80), (0.04, 0.12), (0.04, 0.80)],
            [(0.04, 0.80), (0.30, 0.45), (0.30, 0.38)]]
TEXT, MUTED, GRID = "#1a1a1a", "#6b6b6b", "#e3e3e3"


def load():
    return {k: json.load(open(os.path.join(RESULTS, f"simple_bmed_{k}.json"))) for k in MODELS}


def plot(res):
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": TEXT,
                         "xtick.color": MUTED, "ytick.color": MUTED})
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.6), sharex=True)
    rows = [("net_charge_mol_per_m3", 1.0, "Net charge Σ z·c (mol/m³)"),
            ("net_charge_relative", 100.0, "Net charge / Σ |z|·c (%)")]
    for r, (key, mult, ylabel) in enumerate(rows):
        for c, (ch, title) in enumerate(CHANNELS.items()):
            ax = axes[r, c]
            ax.axhline(0, color=MUTED, lw=0.8, zorder=1)
            for mdl, (label, color) in MODELS.items():
                nc = res[mdl]["net_charge"]
                x, y = nc["x"], [v * mult for v in nc[ch][key]]
                ax.plot(x, y, color=color, lw=2, marker="o", ms=4, zorder=3, label=label,
                        markeredgecolor="white", markeredgewidth=0.8)
            fixed_max = max(abs(v) * mult for v in res["fixed"]["net_charge"][ch][key])
            unit = "mol/m³" if r == 0 else "%"
            ax.text(*NOTE_POS[r][c], f"Fixed model: max |net charge|\n= {fixed_max:.0e} {unit}",
                    transform=ax.transAxes, fontsize=8.5, color=MUTED)
            ax.grid(axis="y", color=GRID, lw=0.6)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
            if r == 0:
                ax.set_title(title, color=TEXT, fontsize=11)
            if c == 0:
                ax.set_ylabel(ylabel)
            if r == 1:
                ax.set_xlabel("Position along channel, x (m)")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.0))
    fig.text(0.5, 0.005, "Simple BMED flowsheet: 360 g/L brine, 0.01 g/L acid/base feed, "
             "50 triplets, 1×1 m, 150 V, no recycle.", ha="center", fontsize=8.5, color=MUTED)
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    out = os.path.join(RESULTS, "simple_bmed_net_charge.png")
    fig.savefig(out, dpi=200)
    return out


if __name__ == "__main__":
    print("wrote", plot(load()))
