"""
Plot quasi-steady batch results of LugoBMED against Lugo et al. (2026)
Figs 2-3 / SI Table A1.

Usage:
    python plot_lugo_figs.py --runs leak_1.csv:1 leak_1.95.csv:1.95 leak_20.csv:20 \
        --fig3 leak_20.csv:20 --outdir figs [--prefix updated_]

A numeric run label is read as xi_H+; any other label is shown as-is.
"""

import argparse
import csv
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from lugo_batch import TABLE_A1
from lugo_targets import FIG3_EXP, T_MIN

# Reference categorical palette, slots 1-3 (validated all-pairs)
SERIES = ["#257de0", "#f47230", "#00b894"]
TEXT = "#191919"
TEXT2 = "#666666"
GRID = "#e5e5e5"

plt.rcParams.update(
    {
        "font.size": 10,
        "axes.edgecolor": TEXT2,
        "axes.labelcolor": TEXT,
        "xtick.color": TEXT2,
        "ytick.color": TEXT2,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "lines.linewidth": 2,
        "legend.frameon": False,
    }
)


def load(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    return {k: [float(r[k]) for r in rows] for k in rows[0]}


def _run_label(label):
    """Numeric labels are xi_H+ values of this model; others are used as-is."""
    try:
        float(label)
    except ValueError:
        return label
    return f"this model, ξ_H⁺ = {label}"


def fig2(runs, outdir, prefix=""):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    for ax, (key, col, title) in zip(
        axes,
        [("acid", "acid_H_+", "Acid tank H⁺ (Fig 2a/c)"),
         ("base", "base_OH_-", "Base tank OH⁻ (Fig 2b/d)")],
    ):
        for (label, d), color in zip(runs, SERIES):
            ax.plot(d["t_min"], d[col], color=color, label=_run_label(label))
        ax.plot(TABLE_A1["t_min"], TABLE_A1[f"{key}_lugo"], "s--", color=TEXT2,
                ms=8, lw=1.2, mfc="white", label="Lugo model (Table A1)")
        ax.plot(TABLE_A1["t_min"], TABLE_A1[f"{key}_exp"], "o", color=TEXT,
                ms=8, label="Experiment (Table A1)")
        ax.set_title(title, color=TEXT, loc="left")
        ax.set_xlabel("Time (min)")
        ax.set_xlim(0, 180)
    axes[0].set_ylabel("Concentration (mol m⁻³)")
    axes[1].legend(loc="lower right", fontsize=9)
    fig.tight_layout()
    p = os.path.join(outdir, f"{prefix}fig2_concentrations.png")
    fig.savefig(p, dpi=200)
    return p


def fig3(d, label, outdir, prefix=""):
    t = d["t_min"]
    keep = [i for i, x in enumerate(t) if x >= 15]  # Lugo Fig 3 starts at 15 min
    tt = [t[i] for i in keep]
    sel = lambda k: [d[k][i] for i in keep]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.6))
    ax = axes[0]
    # The measured V_cell is taken between the end CEMs (Lugo et al. 2025,
    # Section 3.3); runs that record V_stack, the same quantity, plot it
    # instead of Lugo's ohmic V_cell.
    wires = "V_stack" in d
    cell = ("V_stack", "V_stack (between end CEMs)") if wires else ("V_cell", "V_cell (ohmic + V_t)")
    for (k, name), color in zip([("V_applied", "V_applied"), cell, ("V_m", "V_m")], SERIES):
        ax.plot(tt, sel(k), color=color, label=name)
    for (k, name), color in zip([("V_applied", "V_applied"), ("V_cell", "V_cell")], SERIES):
        val, err = FIG3_EXP[k]
        ax.errorbar(T_MIN, val, yerr=err, fmt="o", color=color, mfc="white", mew=1.5,
                    ms=7, capsize=3, lw=1, label=f"{name}, experiment (Fig 3a)")
    if not wires:
        ax.axhline(4.0, color=TEXT2, lw=1, ls=":", label="V_el = 4 V")
    # Lugo Fig 3a, read off the figure (equations doc Section 10)
    ax.annotate("Lugo model (15→180 min): V_applied ≈ 17.5→14.6 V,\nV_cell ≈ 9.5→6.0 V, V_m ≈ 4–4.5 V",
                xy=(0, -0.2), xycoords="axes fraction", va="top", fontsize=8, color=TEXT2)
    ax.set_ylim(0, 24)  # headroom for the legend
    ax.set_xlabel("Time (min)")
    ax.set_ylabel("Voltage (V)")
    title = f"Stack voltages (Fig 3a), {_run_label(label).replace('this model, ', '')}"
    if "T_C" in d:
        title += f"\nliquid {sel('T_C')[0]:.0f} → {sel('T_C')[-1]:.0f} °C"
    ax.set_title(title, color=TEXT, loc="left")
    ax.legend(loc="upper right", fontsize=8, ncol=2)

    ax = axes[1]
    sol = [d["R_sol_salt"][i] + d["R_sol_acid"][i] + d["R_sol_base"][i] for i in keep]
    for (vals, name), color in zip(
        [(sel("R_BPM"), "BPM"), (sel("R_CEM"), "CEM"), (sel("R_AEM"), "AEM")], SERIES
    ):
        ax.plot(tt, vals, color=color, label=name)
    ax.plot(tt, sol, color=TEXT2, lw=1.5, ls="--", label="solutions (3 channels)")
    ax.plot(tt, sel("R_DBL_sum"), color=TEXT2, lw=1.5, ls=":", label="DBLs (6 faces)")
    ax.annotate("Lugo model (15→180 min): BPM ≈ 1.35→1.0e-3, CEM ≈ 7.3→4.7e-4,\n"
                "AEM ≈ 3.8→1.6e-4, CEM@ERS ≈ 9→5.5e-4 Ω m²",
                xy=(0, -0.2), xycoords="axes fraction", va="top", fontsize=8, color=TEXT2)
    ax.set_yscale("log")
    ax.set_ylim(1e-7, 3e-3)  # room under the DBL curve for the legend
    ax.set_xlabel("Time (min)")
    ax.set_ylabel("Areal resistance per triplet (Ω m²)")
    ax.set_title("Resistances (Fig 3b)", color=TEXT, loc="left")
    ax.legend(loc="lower center", fontsize=8, ncol=2)
    fig.tight_layout()
    fig.subplots_adjust(bottom=0.27)
    p = os.path.join(outdir, f"{prefix}fig3_voltages_resistances.png")
    fig.savefig(p, dpi=200)
    return p


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("--runs", nargs="+", required=True, help="csv:label ...")
    a.add_argument("--fig3", required=True, help="csv:label for Fig 3")
    a.add_argument("--outdir", default=".")
    a.add_argument("--prefix", default="", help="output file name prefix")
    args = a.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    runs = [(r.split(":")[1], load(r.split(":")[0])) for r in args.runs]
    f3path, f3label = args.fig3.split(":")
    print(fig2(runs, args.outdir, args.prefix))
    print(fig3(load(f3path), f3label, args.outdir, args.prefix))
