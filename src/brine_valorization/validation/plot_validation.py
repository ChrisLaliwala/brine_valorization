"""
Validation figures: the NMSU BPMED model (as set up in unit_models/bpmed.py)
and the updated Lugo BMED model (lugo_bmed_updated.py, adopted defaults) on
the Lugo et al. (2026) bench batch, against the experiment and the Lugo model
(SI Table A1, Fig 3), plus the charge balance of each model.

Inputs (CSV, written by the batch drivers):
    results/nmsu.csv        python nmsu_batch.py --out results/nmsu.csv
    results/nmsu_fixA.csv   python nmsu_batch.py --fix-bpm --out results/nmsu_fixA.csv
    results/updated.csv     python ../analysis/lugo_bmed_validation/lugo_batch.py
                                --model updated --leak 1 --heat-fraction 0.25
                                --holdup 0.3 --v-max 30 --out results/updated.csv

Usage:
    python plot_validation.py [--breakdown]

``--breakdown`` also solves both models at two fixed stack states and writes
results/breakdown.json plus the charge-breakdown figure.
"""

import argparse
import csv
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "analysis", "lugo_bmed_validation"))
from lugo_targets import FIG3_EXP, T_MIN  # noqa: E402

RESULTS = os.path.join(HERE, "results")
FIGS = os.path.join(HERE, "figures")

TABLE_A1 = {
    "t_min": [0, 45, 90, 135, 180],
    "acid_exp": [0, 705.5, 1242.3, 1513.5, 1772.2],
    "acid_lugo": [0, 1009.6, 1480.1, 1691.2, 1770.8],
    "base_exp": [0, 933.3, 1529.3, 1860.4, 1949.4],
    "base_lugo": [0, 966.9, 1498.8, 1771.9, 1895.8],
}

# Reference categorical palette, slots 1-3 (validated all-pairs; same as
# analysis/lugo_bmed_validation/plot_lugo_figs.py)
BLUE, ORANGE, GREEN = "#257de0", "#f47230", "#00b894"
TEXT, TEXT2, GRID = "#191919", "#666666", "#e5e5e5"
MODEL_COLOR = {"nmsu": ORANGE, "nmsu_fixA": GREEN, "updated": BLUE}
MODEL_LABEL = {
    "nmsu": "NMSU model (bpmed.py parameters)",
    "nmsu_fixA": "NMSU model, BPM check repaired (bug A)",
    "updated": "Updated model (lugo_bmed_updated.py)",
}
CHANNEL_COLOR = {"salt": BLUE, "acid": ORANGE, "base": GREEN}

plt.rcParams.update({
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
})


def load(name):
    with open(os.path.join(RESULTS, f"{name}.csv")) as f:
        rows = list(csv.DictReader(f))
    return {k: [float(r[k]) for r in rows] for k in rows[0]}


def net_charge(d, ch):
    """Tank net charge sum z c, mol/m3."""
    return [a - b + c - e for a, b, c, e in zip(
        d[f"{ch}_Na_+"], d[f"{ch}_Cl_-"], d[f"{ch}_H_+"], d[f"{ch}_OH_-"])]


def _save(fig, name):
    os.makedirs(FIGS, exist_ok=True)
    p = os.path.join(FIGS, name)
    fig.savefig(p, dpi=200)
    plt.close(fig)
    print(p)
    return p


# ---------------------------------------------------------------------------
# Lugo Fig 2: acid H+ and base OH- in the tanks
# ---------------------------------------------------------------------------
def fig2(runs):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
    for ax, (key, col, title) in zip(axes, [
        ("acid", "acid_H_+", "Acid tank H⁺ (Lugo Fig 2a/c)"),
        ("base", "base_OH_-", "Base tank OH⁻ (Lugo Fig 2b/d)"),
    ]):
        for name in ("nmsu", "updated"):
            d = runs[name]
            ax.plot(d["t_min"], d[col], color=MODEL_COLOR[name], label=MODEL_LABEL[name])
        ax.plot(TABLE_A1["t_min"], TABLE_A1[f"{key}_lugo"], "s--", color=TEXT2,
                ms=7, lw=1.2, mfc="white", label="Lugo model (SI Table A1)")
        ax.plot(TABLE_A1["t_min"], TABLE_A1[f"{key}_exp"], "o", color=TEXT,
                ms=7, label="Experiment (SI Table A1)")
        ax.set_title(title, color=TEXT, loc="left")
        ax.set_xlabel("Time (min)")
        ax.set_xlim(0, 180)
    axes[0].set_ylabel("Concentration (mol m⁻³)")
    axes[0].legend(loc="upper left", fontsize=8.5)
    fig.tight_layout()
    return _save(fig, "fig2_concentrations_nmsu_vs_updated.png")


# ---------------------------------------------------------------------------
# Lugo Fig 3: stack voltage and areal resistances
# ---------------------------------------------------------------------------
def fig3(runs):
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4))
    ax = axes[0]
    for name in ("nmsu", "updated"):
        d = runs[name]
        keep = [i for i, t in enumerate(d["t_min"]) if t >= 15]
        t = [d["t_min"][i] for i in keep]
        ax.plot(t, [d["V_applied"][i] for i in keep], color=MODEL_COLOR[name],
                label=MODEL_LABEL[name])
    d = runs["updated"]
    keep = [i for i, t in enumerate(d["t_min"]) if t >= 15]
    ax.plot([d["t_min"][i] for i in keep], [d["V_stack"][i] for i in keep],
            color=BLUE, lw=1.5, ls="--", label="Updated, between end CEMs")
    val, err = FIG3_EXP["V_applied"]
    ax.errorbar(T_MIN, val, yerr=err, fmt="o", color=TEXT, ms=6, capsize=3, lw=1,
                label="Experiment, V_applied (Fig 3a)")
    val, err = FIG3_EXP["V_cell"]
    ax.errorbar(T_MIN, val, yerr=err, fmt="o", color=TEXT, mfc="white", ms=6,
                capsize=3, lw=1, label="Experiment, V_cell (Fig 3a)")
    ax.set_ylim(0, 50)
    ax.set_xlim(0, 180)
    ax.set_xlabel("Time (min)")
    ax.set_ylabel("Voltage (V)")
    ax.set_title("Stack voltage at 600 A m⁻² (Lugo Fig 3a)", color=TEXT, loc="left")
    ax.legend(loc="upper right", fontsize=8)

    ax = axes[1]
    for name, ls in (("nmsu", "-"), ("updated", "-")):
        d = runs[name]
        keep = [i for i, t in enumerate(d["t_min"]) if t >= 15]
        t = [d["t_min"][i] for i in keep]
        if name == "nmsu":
            mem = [d["R_BPM_lumped"][i] for i in keep]
        else:
            mem = [d["R_BPM"][i] + d["R_AEM"][i] + d["R_CEM"][i] for i in keep]
        sol = [d["R_sol_salt"][i] + d["R_sol_acid"][i] + d["R_sol_base"][i] for i in keep]
        ax.plot(t, mem, color=MODEL_COLOR[name], label=f"{name.upper() if name == 'nmsu' else 'Updated'}: membranes (BPM+AEM+CEM)")
        ax.plot(t, sol, color=MODEL_COLOR[name], ls="--", lw=1.5,
                label=f"{name.upper() if name == 'nmsu' else 'Updated'}: solutions (3 channels)")
    lugo = 1.35e-3 + 0.73e-3 + 0.38e-3, 1.0e-3 + 0.47e-3 + 0.16e-3
    ax.plot([15, 180], lugo, "s", color=TEXT2, mfc="white", ms=7,
            label="Lugo model, BPM+CEM+AEM (Fig 3b)")
    ax.set_yscale("log")
    ax.set_xlim(0, 180)
    ax.set_ylim(1e-5, 3e-2)
    ax.set_xlabel("Time (min)")
    ax.set_ylabel("Areal resistance per triplet (Ω m²)")
    ax.set_title("Resistances (Lugo Fig 3b)", color=TEXT, loc="left")
    ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    return _save(fig, "fig3_voltage_resistance_nmsu_vs_updated.png")


# ---------------------------------------------------------------------------
# Charge balance over the batch
# ---------------------------------------------------------------------------
def fig_charge_batch(runs):
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))
    for ax, name in zip(axes[:2], ("nmsu", "updated")):
        d = runs[name]
        for ch in ("salt", "acid", "base"):
            ax.plot(d["t_min"], d[f"chargeflux_{ch}"], color=CHANNEL_COLOR[ch],
                    label=f"{ch} channel")
        ax.axhline(0, color=TEXT2, lw=0.8)
        ax.set_xlim(0, 180)
        ax.set_ylim(-120, 80)
        ax.set_xlabel("Time (min)")
        ax.set_title(("NMSU model" if name == "nmsu" else "Updated model")
                     + "\nnet charge flux into channel", color=TEXT, loc="left")
    axes[0].set_ylabel("F Σ z_j N_j  (A m⁻², of 600 A m⁻²)")
    axes[0].legend(loc="lower left", fontsize=8.5)

    ax = axes[2]
    for name, ls in (("nmsu", "-"), ("updated", "-")):
        d = runs[name]
        for ch in ("salt", "acid", "base"):
            ax.plot(d["t_min"], net_charge(d, ch), color=CHANNEL_COLOR[ch],
                    ls="-" if name == "nmsu" else ":",
                    label=f"{ch}, {'NMSU' if name == 'nmsu' else 'updated'}")
    ax.axhline(0, color=TEXT2, lw=0.8)
    ax.set_xlim(0, 180)
    ax.set_xlabel("Time (min)")
    ax.set_ylabel("Σ z_j c_j  (mol m⁻³)")
    ax.set_title("Net charge of the tank solutions", color=TEXT, loc="left")
    ax.legend(loc="upper left", fontsize=8, ncol=2)
    fig.tight_layout()
    return _save(fig, "fig_electroneutrality_batch.png")


# ---------------------------------------------------------------------------
# Charge breakdown at fixed stack states
# ---------------------------------------------------------------------------
SALTY = {
    "salt": {"Na_+": 3000, "Cl_-": 3000, "H_+": 1e-4, "OH_-": 1e-4},
    "acid": {"Na_+": 1000, "Cl_-": 2000, "H_+": 1000, "OH_-": 1e-8},
    "base": {"Na_+": 2000, "Cl_-": 1000, "H_+": 1e-8, "OH_-": 1000},
}


def compute_breakdown():
    from brine_valorization.validation.electroneutrality import (
        MID, solve_nmsu, solve_updated, nmsu_breakdown, nmsu_net,
        updated_breakdown, updated_net,
    )
    from pyomo.environ import value

    out = {}
    for state, conc in (("mid_batch", MID), ("salt_loaded", SALTY)):
        res = {}
        for name, fix in (("nmsu", False), ("nmsu_fixA", True)):
            _, u = solve_nmsu(conc, fix_bpm=fix)
            x = u.diluate.length_domain.last()
            res[name] = {"breakdown": nmsu_breakdown(u, x), "check": nmsu_net(u, x),
                         "i_lim_bpm": value(u.current_dens_lim_bpem[0, x])}
        _, u = solve_updated(conc)
        x = u.salt.length_domain.last()
        res["updated"] = {"breakdown": updated_breakdown(u, x), "check": updated_net(u, x),
                          "i_lim_bpm": value(u.bpm_limiting_current[0, x])}
        out[state] = {"inlet": conc, "x": "outlet", "models": res}
    os.makedirs(RESULTS, exist_ok=True)
    with open(os.path.join(RESULTS, "breakdown.json"), "w") as f:
        json.dump(out, f, indent=1)
    return out


def fig_charge_breakdown(bd):
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.6), sharey=True)
    titles = {"mid_batch": "Mid-batch Lugo state\n(acid 1 M HCl, base 1 M NaOH, 0.02 M salt)",
              "salt_loaded": "Salt-loaded acid and base\n(+1 M NaCl in acid and base)"}
    names = ("nmsu", "nmsu_fixA", "updated")
    w = 0.26
    for ax, state in zip(axes, ("mid_batch", "salt_loaded")):
        models = bd[state]["models"]
        for k, name in enumerate(names):
            vals = [models[name]["breakdown"][ch]["net"] for ch in ("salt", "acid", "base")]
            xs = [i + (k - 1) * w for i in range(3)]
            bars = ax.bar(xs, vals, width=w - 0.03, color=MODEL_COLOR[name],
                          label=MODEL_LABEL[name])
            for xx, v in zip(xs, vals):
                ax.annotate("0" if abs(v) < 0.05 else f"{v:+.1f}", (xx, v), xytext=(0, 3 if v >= 0 else -11),
                            textcoords="offset points", ha="center", fontsize=7.5,
                            color=TEXT)
        ax.axhline(0, color=TEXT2, lw=0.8)
        ax.set_ylim(-40, 40)
        ax.set_xticks(range(3), ["salt", "acid", "base"])
        ax.grid(axis="x", visible=False)
        il = models["nmsu"]["i_lim_bpm"]
        ax.set_title(titles[state] + f"\nNMSU BPM i_lim = {il:.2g} A m⁻²",
                     color=TEXT, loc="left", fontsize=9.5)
    axes[0].set_ylabel("Net charge flux into channel (A m⁻²)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=8.5)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    return _save(fig, "fig_electroneutrality_breakdown.png")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--breakdown", action="store_true",
                   help="recompute the fixed-state charge breakdown")
    a = p.parse_args()
    runs = {n: load(n) for n in ("nmsu", "nmsu_fixA", "updated")
            if os.path.exists(os.path.join(RESULTS, f"{n}.csv"))}
    if "nmsu" in runs and "updated" in runs:
        fig2(runs)
        fig3(runs)
        fig_charge_batch(runs)
    bpath = os.path.join(RESULTS, "breakdown.json")
    if a.breakdown or not os.path.exists(bpath):
        bd = compute_breakdown()
    else:
        with open(bpath) as f:
            bd = json.load(f)
    fig_charge_breakdown(bd)
