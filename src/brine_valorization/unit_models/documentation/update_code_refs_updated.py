"""Regenerate the *Code:* and *Source:* lines under each equation of
lugo_bmed_updated_reference.md (the LugoBMEDUpdated model).

Same mechanism as update_code_refs.py (which serves the replica document):
each ``\\tag{n}`` equation gets the line ranges of the named code objects and
its literature source. Re-run after any change to the code.

    python update_code_refs_updated.py          # rewrite the document
    python update_code_refs_updated.py --check  # exit 1 if the document is stale
"""

import re
import sys
from pathlib import Path

from update_code_refs import _index, _regex

HERE = Path(__file__).resolve().parent
DOC = HERE / "lugo_bmed_updated_reference.md"
U, M, P, B = "updated", "replica", "pitzer", "batch"
SOURCES = {
    U: HERE.parent / "lugo_bmed_updated.py",
    M: HERE.parent / "lugo_bmed.py",
    P: HERE.parent / "pitzer.py",
    B: HERE.parents[1] / "analysis" / "lugo_bmed_validation" / "lugo_batch.py",
}

REFS = {
    "1": [(M, "smooth_max"), (M, "smooth_min")],
    "2": [(U, "water_volume_fraction"), (U, "fixed_charge")],
    "3": [(U, "_eta_water")],
    "4": [(U, "diffusivity_temperature_factor"), (U, "viscosity_temperature_factor"),
          (U, "ers_conductivity_temperature_factor")],
    "5": [(U, "kw")],
    "6": [(U, "osmotic_pressure")],
    "7": [(U, "conductivity_solution"), (M, "MCCLESKEY_COEFFS"), (M, "mccleskey_conductivity")],
    "8": [(P, "ln_gamma"), (U, "ln_gamma_solution"), (U, "eq_ln_gamma_solution")],
    "9": [(P, "ln_gamma")],
    "10": [(P, "a_phi")],
    "11": [(P, "_tfun"), (P, "BINARY"), (P, "THETA"), (P, "PSI")],
    "12": [(U, "obstruction_factor")],
    "13": [(U, "diffusivity_membrane")],
    "14": [(U, "diffusivity_membrane"), (U, "condensed_mobility_factor"), (U, "_manning_A"),
           (U, "_R2")],
    "15": [(U, "donnan_log_coion_ratio"), (U, "donnan_manning_homotopy"),
           (U, "eq_donnan_manning"), (U, "_activity_sums")],
    "16": [(U, "conc_membrane")],
    "17": [(U, "conc_membrane"), (U, "_donnan"), (U, "eq_donnan_ratio")],
    "18": [(U, "donnan_log_partition")],
    "19": [(U, "trans_num_face")],
    "20": [(U, "membrane_field"), (U, "flux_ion"), (U, "_goldman")],
    "21": [(U, "eq_membrane_current")],
    "22": [(U, "counter_ion_current_share")],
    "23": [(U, "osmotic_permeability")],
    "24": [(U, "flux_water")],
    "25": [(U, "bpm_layer_limiting_current")],
    "26": [(U, "bpm_layer_limiting_current"), (U, "bpm_limiting_current")],
    "27": [(U, "bpm_salt_trans_num")],
    "28": [(U, "bpm_na_share")],
    "29": [(U, "flux_bpm"), (U, "bpm_water_splitting")],
    "30": [(U, "flux_water_bpm")],
    "31": [(U, "flux_into_channel")],
    "32": [(U, "flux_water_into_channel")],
    "33": [(U, "_mt_rule"), (U, "nu"), (U, "recombination_extent"), (U, "eq_recombination")],
    "34": [(U, "velocity"), (U, "sherwood"), (U, "dbl_thickness")],
    "35": [(U, "dbl_conc_ratio")],
    "36": [(U, "resistance_dbl"), (U, "_layer_resistance"), (U, "_GL_NODES")],
    "37": [(U, "conductivity_membrane_face"), (U, "resistance_membrane")],
    "38": [(U, "transition"), (U, "resistance_bpm")],
    "39": [(U, "resistance_solution"), (U, "resistance_cem_ers"), (U, "resistance_ers")],
    "40": [(U, "resistance_triplet"), (U, "resistance_cell")],
    "41": [(U, "potential_donnan"), (U, "voltage_iem_internal")],
    "42": [(U, "potential_bpm")],
    "43": [(U, "voltage_membrane_x"), (U, "voltage_cell_x"), (U, "voltage_applied_x"),
           (U, "voltage_stack_x")],
    "44": [(M, "_trapezoid_weights"), (U, "_avg"), (U, "voltage_applied")],
    "45": [(U, "current"), (U, "power"), (U, "_ce")],
    "46": [(U, "charge_flux_into_channel"), (U, "charge_concentration")],
}

OURS = "ours"
UNCHECKED = "†"
SRC = {
    "1": f"{OURS}: smooth max/min for differentiability.",
    "2": f"{OURS}: volume additivity of water and dry polymer, with IEC and water content from "
         "Lugo 2026 Table 1. $X$ uses only IEC and $w$; $\\rho_p$ enters only $\\theta_w$.",
    "3": "Laliberté 2009, Eq 6.",
    "4": "$f_T$: Stokes–Einstein scaling (Lugo 2026 §2.2.1 corrects for temperature but prints no "
         "equation); $f_\\nu$: ours (constant density); $f_{ERS}$: McCleskey 2012, Eqs 7–8.",
    "5": "Harned & Robinson 1940, Table II, Eq 5a ($\\Delta F^\\circ = 20454.96 - 27.8506\\,T + "
         "0.078050\\,T^2$ cal mol⁻¹) divided by $2.303RT$. Gives 13.995 at 25 °C (measured 13.9965).",
    "6": "van 't Hoff relation; $\\phi = 1$ is our choice.",
    "7": "McCleskey 2012, Eqs 7–8 and Table 1 (0.1 converts mS cm⁻¹ to S m⁻¹).",
    "8": "Harvie 1984, Eqs A.3b (cations) and A.3c (anions). Parameters from PHREEQC `pitzer.dat` "
         "(as shipped with Reaktoro 2.13; values identical). The 25 °C HCl and NaOH "
         "$\\beta^{(0)}$, $\\beta^{(1)}$, $C^\\phi$ and the $\\theta$, $\\psi$ mixing terms equal Harvie 1984, "
         "Tables 1–2; the temperature-dependent NaCl set is Appelo 2015, Table 1. "
         "Agrees with Reaktoro to within 0.4 % (`tests/test_lugo_bmed_options.py`).",
    "9": "Harvie 1984, Eqs A.4a (with $b = 1.2$), A.4b, A.5b–A.5c ($\\alpha = 2$, $\\beta^{(2)} = 0$) and "
         "A.5d–A.5e (the functions $g$ and $g'$). Evaluating $g$ and $g'$ at $I + 10^{-3}$ mol kg⁻¹ instead of $I$ is ours, to keep them finite and well conditioned as $I \\to 0$.",
    "10": "$A_\\phi$: one third of the Debye–Hückel limiting slope (Harvie 1984, p 749, which gives "
          "0.39 at 25 °C; this code gives 0.392), written out by us with constant $\\rho$. "
          "$\\varepsilon_w(t)$: Malmberg & Maryott 1956, Eq 5.",
    "11": "Appelo 2015, Table 1 (caption: the polynomial and $T_R$ = 298.15 K), which also lists the NaCl "
          "$\\beta^{(0)}$, $\\beta^{(1)}$, $C^\\phi$ coefficients used here (from Pitzer et al. 1984). The "
          "temperature terms of the HCl and NaOH parameters are those of `pitzer.dat`.",
    "12": "Lugo 2026, Eq 2 (= Fan 2022, Eq 3b); $\\theta = 5.48$ from the same sources.",
    "13": "Lugo 2026, Eq 1 (= Fan 2022, Eq 4a; Ledingham 2024a, Eq 13). $\\xi_{\\mathrm{H^+}}$ follows "
          "Lugo 2026 §3.1, which prints no equation.",
    "14": "Kamcev 2018, Eq 17 (co-ions), Eq 16 with Eqs 14–15 (counter-ions, $D_{cond} = \\alpha D/3$), "
          "Eq 13 (the function $A$) and p 5525 ($f_u$ for 1:1 electrolytes). Ours: evaluating $A$ and "
          "$f_u$ at the mean $\\bar r$ of the two faces (at the channel face for a BPM layer); applying them to the BPM layers; one $f_u$ and $\\alpha$ for all counter-ions of "
          "the mixed electrolyte (Kamcev treats NaCl alone); the default $\\alpha = 0$; the truncated "
          "lattice sum.",
    "15": "Kitto 2022, Eqs 16, 17, 19 and 20 (Donnan–Manning, 1:1 electrolyte, $\\xi_M \\ge 1$), "
          "written in $\\ln r$. The continuation parameter (0 gives ideal Donnan) is ours.",
    "16": "membrane electroneutrality $C^m_{ct} = X + C^m_{co}$ (Kitto 2022, stated with Eq 16); the "
          f"split of each total by solution activity is {OURS}.",
    "17": "Lugo 2026, Eq 3 (= Ledingham 2024a, Eqs 18–19 with unit activity coefficients), applied to "
          f"the counter- and co-ion totals; the split by bulk share is {OURS}.",
    "18": f"{OURS}, from Eqs 15–17. The Manning membrane activity coefficient is left out: for a "
          "near-ideally selective membrane its face-to-face difference cancels the activity-gradient "
          "term of the internal diffusion potential, which the concentration-based Eq 20 does not "
          "carry either.",
    "19": "Lugo 2026, Eq 4.",
    "20": "Goldman 1943, Eq 11 (its Nernst–Planck Eq 1 integrated at constant field); the "
          "$10^{-6}$ offset is ours.",
    "21": f"{OURS}: replaces the uncoupled diffusion + $t\\,i/(zF)$ flux of Lugo 2026, Eq 7.",
    "22": "definition.",
    "23": "Lugo 2026, Eq 6; the $f_T$ factor is ours; $D_w$ from Mills 1973.",
    "24": "Lugo 2026, Eq 8 without the hydraulic term; electro-osmosis as Culcasi 2020, Eq 16.",
    "25": "the two-ion salt diffusivity is the 1:1 case of CRC 2016, p 5-75 ($D_{salt}$). The BPM "
          "papers use one common diffusivity instead: Strathmann 1997 (p 129), Wilhelm 2001 (p 20), "
          "Culcasi 2022 (Eqs 4–5). $t^*$ is Strathmann's counter-ion transport number (p 129), summed "
          "here over both counter-ions.",
    "26": "derived from Strathmann 1997, Eqs 24, 27 and 30, with the transition-region salt set to "
          "zero (no closed form printed; same balance as Culcasi 2022, Eqs 1–16). Lugo 2026 cites "
          "Wilhelm 2001 (Eqs 18, 22) for the BPM limiting current. The smooth minimum is ours.",
    "27": f"{OURS}; Lugo 2026 §2.2.2 uses the BPM limiting current for the H⁺/OH⁻ transport numbers "
          "but prints no equation.",
    "28": "`selectivity`: Ledingham 2024b, Eqs 35–36; `fixed`: ours.",
    "29": "Ledingham 2024b, Eq 29 ($i/F$ split), reduced by the salt share (ours).",
    "30": "Lugo 2026, Eq 8 applied to the BPM, layers in series (ours); electro-osmosis as Culcasi "
          "2020, Eq 16.",
    "31": "channel balances implied by the Lugo 2026, Eq 7 sign convention; water-splitting H⁺/OH⁻ "
          "from Ledingham 2024b, Eq 29.",
    "32": "Lugo 2026, Eq 8 ($G_{split/recombination}$ term), split ½ $r_{ws}$ to each side (ours).",
    "33": "IDAES 1D control-volume balance; water equilibrium $C_{H^+}C_{OH^-} = K_w$ rearranged (same "
          "root as Ledingham 2024b, Eq 18).",
    "34": "Fidaleo 2005, Table 5 (spacer-filled channels, 50 < Re < 700) and its Re, Sc definitions; "
          "$\\delta_{DBL} = d_h/Sh$ by definition.",
    "35": "interface flux balance of Culcasi 2020, Eqs 24–26 (solution transport number as its Eq 25); "
          "the 0.01 floor is ours.",
    "36": "Fidaleo 2005, Eq 18 (linear profile); Ledingham 2024a, Eqs 22–23; Gauss–Legendre "
          "quadrature is ours.",
    "37": "$\\kappa^m$: Lugo 2026, Eq 5 (= Ledingham 2024a, Eq 15); $R_m$: definition from Eq 20.",
    "38": "Ledingham 2024b, Eq 28, plus the transition-region resistance of Strathmann 1997, Eqs 3–5.",
    "39": "Lugo 2026, Eq 9 ($\\beta\\delta/\\kappa$ and $R_{CEM@ERS}$ terms); $R_{CEM@ERS}$ evaluated "
          "with Lugo 2026, Eqs 3 and 5 (ours).",
    "40": "Lugo 2026, Eq 9, without $R_{AEM}$ and $R_{CEM}$ (their voltage comes from Eq 41).",
    "41": f"{OURS}: the IEM voltage split into two Donnan potentials and the internal drop, "
          "replacing Lugo's $R_m i + (2\\alpha-1)(RT/F)\\ln(C_2/C_1)$.",
    "42": "Li 2021, Eq 11 (= Peng 2024, Eq 6 with $\\alpha_{BM} = 1$); activities are our option.",
    "43": "Lugo 2026, Eqs 10–11 (grouping kept for comparison); $V_{stack}$ is ours, matching the "
          "measurement between the end CEMs (Lugo 2025 §3.3).",
    "44": f"{OURS}: trapezoid rule.",
    "45": "definitions; current efficiency as Lugo 2026, Eq 12 (flow form).",
    "46": f"{OURS}: charge diagnostics.",
}


def build_lines():
    idx = {k: _index(p) for k, p in SOURCES.items()}
    out = {}
    for tag, items in REFS.items():
        parts = []
        for src, name in items:
            path = SOURCES[src]
            tree, found = idx[src]
            if name.startswith("re:"):
                first, last = _regex(path, tree, name[3:])
                label = "loop"
            else:
                first, last = found[name]
                label = name
            rel = Path("..") / path.name if src != B else Path(
                "../../analysis/lugo_bmed_validation") / path.name
            rng = f"L{first}" if first == last else f"L{first}–{last}"
            anchor = f"#L{first}" if first == last else f"#L{first}-L{last}"
            parts.append(f"[`{label}`]({rel.as_posix()}{anchor}) ({path.name} {rng})")
        out[tag] = "*Code:* " + ", ".join(parts) + "\n\n*Source:* " + SRC[tag]
    missing = set(REFS) ^ set(SRC)
    if missing:
        raise KeyError(f"REFS and SRC differ for equations {sorted(missing)}")
    return out


def render(doc_text):
    lines = [ln for ln in doc_text.split("\n")
             if not ln.startswith(("*Code:* ", "*Source:* "))]
    refs = build_lines()
    seen, result, pending = set(), [], None
    for ln in lines:
        mt = re.search(r"\\tag\{([0-9.a]+)\}", ln)
        if mt:
            pending = mt.group(1)
        result.append(ln)
        if pending and ln.strip() == "$$" and not mt:
            if pending not in refs:
                raise KeyError(f"no code reference for equation {pending}")
            result += ["", refs[pending]]
            seen.add(pending)
            pending = None
    missing = set(refs) - seen
    if missing:
        raise KeyError(f"tags not found in the document: {sorted(missing)}")
    return re.sub(r"\n{3,}", "\n\n", "\n".join(result))


if __name__ == "__main__":
    old = DOC.read_text()
    new = render(old)
    if "--check" in sys.argv:
        sys.exit(0 if new == old else 1)
    DOC.write_text(new)
    print(f"wrote {len(REFS)} code references to {DOC.name}")
