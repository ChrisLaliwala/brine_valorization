"""Regenerate the code line references under each equation of
lugo_bmed_documentation.md.

Every displayed equation there carries a tag, ``\\tag{5.7}``. This script
looks up, for each tag in REFS below, the line range of each named code
object, and writes two lines after the equation block, the code location and
the literature source (SRC below, with the equation number in that source):

    *Code:* [`diffusivity_membrane`](../lugo_bmed.py#L835-L851) (L835–851)

    *Source:* Lugo 2026, Eq 1 (= Fan 2022, Eq 4a; ...)

Existing ``*Code:*`` lines are replaced, so the script can be re-run after
any change to the code. A name is resolved as, in order: a function
definition (from its first decorator to its last line), an assignment to
``self.<name>`` or ``<name>``, or, with the prefix ``re:``, the statement that
starts on the first line matching a regular expression.

    python update_code_refs.py          # rewrite the document
    python update_code_refs.py --check  # exit 1 if the document is stale
"""

import ast
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DOC = HERE / "lugo_bmed_documentation.md"
MODEL = HERE.parent / "lugo_bmed.py"
BATCH = HERE.parents[1] / "analysis" / "lugo_bmed_validation" / "lugo_batch.py"

M, B = "model", "batch"
REFS = {
    "5.0": [(M, "smooth_max"), (M, "smooth_min")],
    "5.1": [(M, "water_volume_fraction")],
    "5.2": [(M, "fixed_charge")],
    "5.2a": [(M, "_eta_water")],
    "5.3": [(M, "diffusivity_temperature_factor")],
    "5.4": [(M, "viscosity_temperature_factor")],
    "5.5": [(M, "ers_conductivity_temperature_factor")],
    "5.6": [(M, "obstruction_factor")],
    "5.7": [(M, "diffusivity_membrane")],
    "5.8": [(M, "osmotic_pressure")],
    "5.9": [(M, "conductivity_solution"), (M, "mccleskey_conductivity")],
    "5.10": [(M, "conductivity_solution"), (M, "MCCLESKEY_COEFFS")],
    "5.11": [(M, "conc_membrane"), (M, "counter_ions"), (M, "co_ions")],
    "5.12": [(M, "conc_membrane")],
    "5.13": [(M, "trans_num_face"), (M, "tn_ions")],
    "5.14": [(M, "trans_num_avg")],
    "5.15": [(M, "tnum_salt_face"), (M, "tnum")],
    "5.16": [(M, "flux_diffusion")],
    "5.17": [(M, "flux_migration")],
    "5.18": [(M, "flux_ion")],
    "5.19": [(M, "osmotic_permeability")],
    "5.20": [(M, "flux_water")],
    "5.21": [(M, "bpm_layer_limiting_current")],
    "5.22": [(M, "bpm_layer_limiting_current")],
    "5.23": [(M, "bpm_limiting_current")],
    "5.24": [(M, "bpm_limiting_current")],
    "5.25": [(M, "bpm_salt_trans_num")],
    "5.26": [(M, "bpm_na_share"), (M, "flux_bpm")],
    "5.27": [(M, "flux_bpm")],
    "5.28": [(M, "bpm_water_splitting")],
    "5.29": [(M, "flux_water_bpm")],
    "5.30": [(M, "flux_into_channel")],
    "5.31": [(M, "flux_into_channel")],
    "5.32": [(M, "flux_into_channel")],
    "5.33": [(M, "flux_water_into_channel")],
    "5.34": [(M, "_mt_rule"), (M, r"re:^[ \t]+for ch in _CHANNELS:\n\s+cv = cvs\[ch\]\n\s+setattr")],
    "5.35": [(M, "nu")],
    "5.36": [(M, "recombination_extent"), (M, "eq_recombination")],
    "5.37": [(M, "conductivity_membrane_face")],
    "5.38": [(M, "_layer_resistance")],
    "5.39": [(M, "_layer_resistance"), (M, "_GL_NODES"), (M, "_GL_WEIGHTS")],
    "5.40": [(M, "resistance_membrane")],
    "5.41": [(M, "transition"), (M, "resistance_bpm")],
    "5.42": [(M, "resistance_solution")],
    "5.43": [(M, "resistance_cem_ers")],
    "5.44": [(M, "resistance_cell")],
    "5.45": [(M, "velocity"), (M, "sherwood")],
    "5.46": [(M, "sherwood")],
    "5.47": [(M, "dbl_thickness"), (M, "dbl_conc_ratio")],
    "5.48": [(M, "dbl_conc_ratio")],
    "5.49": [(M, "dbl_conc_ratio")],
    "5.50": [(M, "resistance_dbl")],
    "5.51": [(M, "resistance_triplet")],
    "5.52": [(M, "resistance_cell")],
    "5.53": [(M, "potential_membrane")],
    "5.54": [(M, "potential_bpm")],
    "5.55": [(M, "voltage_membrane_x"), (M, "voltage_cell_x"), (M, "voltage_applied_x")],
    "5.56": [(M, "_trapezoid_weights"), (M, "_avg"),
             (M, "voltage_applied"), (M, "resistance_dbl_avg")],
    "5.57": [(M, "membrane_area"), (M, "current"), (M, "power")],
    "5.58": [(M, "_ce"), (M, "current_efficiency_acid"), (M, "current_efficiency_base")],
    "5.59": [(M, "charge_flux_into_channel"), (M, "charge_concentration"),
             (M, "membrane_flux_imbalance")],
    "7.1": [(B, "Tank"), (B, "set_inlets")],
    "8.1": [(B, "limit_voltage")],
    "8.2": [(B, r"re:^[ \t]+# Forward-Euler tank update"), (B, "equilibrate")],
    "8.3": [(B, r"re:^[ \t]+# Forward-Euler heat balance"), (B, "joule_heat"),
            (B, "heat_capacity_total")],
}
SOURCES = {M: MODEL, B: BATCH}

# Literature source of each equation, with the equation number in that
# reference (checked against the PDFs in the Zotero library). "Ours" marks a
# closure or numerical device of this implementation. Short names refer to
# Section 10 of the document.
OURS = "our implementation (no literature equation)"
SRC = {
    "5.0": f"{OURS}: smooth max/min for differentiability.",
    "5.1": "our closure (equations doc, decision D11): volume additivity of water and dry polymer; "
           "Lugo 2026 Table 1 gives IEC and water content but no polymer density.",
    "5.2": "our closure (D11): Lugo 2026 Table 1 IEC per dry mass, expressed per volume of sorbed water.",
    "5.2a": "Laliberté 2009, Eq 6 (pure-water viscosity, p 1726); checked against the PDF.",
    "5.3": "Stokes–Einstein scaling $D \\propto T/\\eta_w$ (Lugo 2026 §2.2.1 corrects diffusivities "
           "for temperature but prints no equation).",
    "5.4": f"{OURS}: kinematic viscosity scaled with $\\eta_w$ at constant density.",
    "5.5": "McCleskey 2012, Eqs 7–8 with the Table 1 coefficients, for the ERS solution of Lugo 2026 Table 1.",
    "5.6": "Lugo 2026, Eq 2; form confirmed against Fan 2022, Eq 3b (Lugo ref. [57]); "
           "$\\theta = 5.48$ from the same sources.",
    "5.7": "Lugo 2026, Eq 1 (= Fan 2022, Eq 4a; Ledingham 2024a, Eq 13). The $\\xi_{\\mathrm{H^+}}$ "
           "multiplier follows Lugo 2026 §3.1, which prints no equation.",
    "5.8": "van 't Hoff relation with osmotic coefficient $\\phi = 1$ (our choice, D7); Lugo 2026 prints "
           "no osmotic-pressure equation.",
    "5.9": "McCleskey 2012, Eq 8 (ionic molal conductivity), coefficients from its Table 1.",
    "5.10": "McCleskey 2012, Eq 7; the factor 0.1 converts mS cm⁻¹ to S m⁻¹.",
    "5.11": "Lugo 2026, Eq 3 (ideal Donnan, 1:1 salt; = Ledingham 2024a, Eq 18 with unit activity "
            "coefficients), applied to the counter-ion total (our choice, D3).",
    "5.12": "co-ion total from membrane electroneutrality, Ledingham 2024a, Eq 19; the split by bulk "
            "share is our choice (D3).",
    "5.13": "Lugo 2026, Eq 4.",
    "5.14": "Lugo 2026, Eq 4, evaluated at the face-averaged concentrations (our choice).",
    "5.15": f"{OURS}: the `salt_face` transport-number basis.",
    "5.16": "Lugo 2026, Eq 7 (diffusive term), written per membrane, anode → cathode positive (D4).",
    "5.17": "Lugo 2026, Eq 7 (migration term $t\\,i/(zF)$), per membrane (D4).",
    "5.18": "Lugo 2026, Eq 7.",
    "5.19": "Lugo 2026, Eq 6 (method of Lugo ref. [65]); the $f_T$ factor is our addition; "
            "$D_w$ = 2.299×10⁻⁹ m² s⁻¹ at 25 °C from Mills 1973.",
    "5.20": "Lugo 2026, Eq 8 without the hydraulic term; electro-osmotic term as Culcasi 2020, Eq 16 "
            "(Lugo ref. [21]).",
    "5.21": "our closure. The two-ion salt diffusivity is the 1:1 case of CRC 2016, p 5-75 ($D_{salt}$); it is "
            "not taken from Strathmann 1997, Wilhelm 2001 or Culcasi 2022, which all use one common salt diffusivity "
            "(Strathmann p 129, Wilhelm p 20, Culcasi Eqs 4–5). $t^*$ is Strathmann's counter-ion transport "
            "number (p 129), summed here over both counter-ions of each layer.",
    "5.22": "derived from Strathmann 1997, Eqs 24, 27 and 30, with the salt concentration in the "
            "transition region set to zero (Lugo ref. [62]); the paper prints no closed form. "
            "Same balance as Culcasi 2022, Eqs 1–16 (Lugo ref. [22]).",
    "5.23": f"{OURS}: the lower of the two layer limiting currents, smoothed.",
    "5.24": "option only: Eq 24 of the collaborator's unreviewed reference notes "
            "(`claude_docs/bmed_model_reference.pdf`); not in Lugo 2026 or a published source.",
    "5.25": "our closure (equations doc §5.4, D8); Lugo 2026 §2.2.2 uses the BPM limiting current "
            "(Lugo ref. [68]) for the H⁺/OH⁻ transport numbers but prints no equation.",
    "5.26": "`selectivity`: Ledingham 2024b, Eqs 35–36 (like-charge selectivity); `culcasi`: "
            "Culcasi 2022, Eqs 6–11 (Lugo ref. [22]); `fixed`: our option.",
    "5.27": f"{OURS}: salt-leakage fluxes from Eqs 5.25–5.26, directions as in Section 2.",
    "5.28": "Ledingham 2024b, Eq 29 ($J_{BPM} = i/F$), reduced by the salt share (our closure).",
    "5.29": "Lugo 2026, Eq 8 applied to the BPM (our closure: layers in series); electro-osmosis as "
            "Culcasi 2020, Eq 16.",
    "5.30": "channel balance implied by the Lugo 2026 Eq 7 sign convention (flux positive into the "
            "channel); written out by us.",
    "5.31": "as Eq 5.30, plus water-splitting OH⁻ (Ledingham 2024b, Eq 29).",
    "5.32": "as Eq 5.30, plus water-splitting H⁺ (Ledingham 2024b, Eq 29).",
    "5.33": "Lugo 2026, Eq 8 (the $G_{split/recombination}$ term), split ½ $r_{ws}$ to each side "
            "(our stoichiometric reading).",
    "5.34": f"{OURS}: the IDAES 1D control-volume material balance.",
    "5.35": "reaction stoichiometry H⁺ + OH⁻ → H₂O.",
    "5.36": "water equilibrium $C_{H^+}C_{OH^-} = K_w$ in our rearranged form; the same root as "
            "Ledingham 2024b, Eq 18.",
    "5.37": "Lugo 2026, Eq 5 (= Ledingham 2024a, Eq 15).",
    "5.38": "Ledingham 2024a, Eqs 22–23 (Lugo ref. [63]).",
    "5.39": f"{OURS}: Gauss–Legendre quadrature of Eq 5.38.",
    "5.40": "Ledingham 2024a, Eq 23.",
    "5.41": "Ledingham 2024b, Eq 28, plus the transition-region resistance of Strathmann 1997, "
            "Eqs 3–5 (Lugo refs. [24], [62]).",
    "5.42": "Lugo 2026, Eq 9 ($\\beta\\delta/\\kappa$ terms).",
    "5.43": "Lugo 2026, Eq 9 ($R_{CEM@ERS}$), evaluated with Lugo 2026 Eqs 3 and 5 (our evaluation).",
    "5.44": "Lugo 2026, Eq 9 ($\\beta\\delta/\\kappa_{ERS}$); $\\kappa_{ERS}(T)$ from McCleskey 2012, Eqs 7–8.",
    "5.45": "the Re and Sc definitions of the Fidaleo 2005 Table 5 correlations (Lugo ref. [76]).",
    "5.46": "Fidaleo 2005, Table 5 (spacer-filled channels, 50 < Re < 700).",
    "5.47": "definition of the Sherwood number, with $d_h$ as the length scale (Fidaleo 2005).",
    "5.48": "solution transport number as Culcasi 2020, Eq 25 (monovalent ions); membrane value from "
            "Eqs 5.13–5.15.",
    "5.49": "interface flux balance of Culcasi 2020, Eqs 24 and 26 (the polarization behind Fidaleo 2005, "
            "Eq 19), with the 0.01 floor ours.",
    "5.50": "Fidaleo 2005, Eq 18 (linear profile across the boundary layer).",
    "5.51": "Lugo 2026, Eq 9.",
    "5.52": "Lugo 2026, Eq 9.",
    "5.53": "Peng 2024, Eqs 4–5, with concentrations for activities and the permselectivity written as "
            "$2\\alpha_m - 1$ (our choice). Lugo 2026 cites refs. [30, 78] without an equation.",
    "5.54": "Li 2021, Eq 11 (Lugo ref. [83]); = Peng 2024, Eq 6 with $\\alpha_{BM} = 1$ and concentrations.",
    "5.55": "Lugo 2026, Eqs 10–11.",
    "5.56": f"{OURS}: trapezoid average over the discretization.",
    "5.57": "definitions.",
    "5.58": "Lugo 2026, Eq 12 (second, flow form).",
    "5.59": f"{OURS}: charge diagnostics.",
    "7.1": f"{OURS}: inlet specification for MCAS with constant density.",
    "8.1": f"{OURS}; the 30 V–30 A supply is from Lugo 2026 §2.1.",
    "8.2": f"{OURS}: forward Euler on the well-mixed tank balance (Ledingham 2024b, Eq 45, without its "
           "loop delay).",
    "8.3": f"{OURS}: lumped heat balance; the heat fraction $f$ is calibrated (Section 8).",
}


def _index(path):
    """name -> (first, last) line of function defs and assignments."""
    tree = ast.parse(path.read_text())
    found = {}
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            first = min([node.lineno] + [d.lineno for d in node.decorator_list])
            found.setdefault(node.name, (first, node.end_lineno))
        elif isinstance(node, ast.Assign):
            for tgt in node.targets:
                name = None
                if isinstance(tgt, ast.Name):
                    name = tgt.id
                elif (isinstance(tgt, ast.Attribute) and isinstance(tgt.value, ast.Name)
                      and tgt.value.id == "self"):
                    name = tgt.attr
                if name:
                    found.setdefault(name, (node.lineno, node.end_lineno))
    return tree, found


def _regex(path, tree, pattern):
    text = path.read_text()
    mt = re.search(pattern, text, flags=re.M)
    if not mt:
        raise KeyError(pattern)
    line = text.count("\n", 0, mt.start()) + 1
    best = None
    for node in ast.walk(tree):
        if isinstance(node, ast.stmt) and node.lineno >= line:
            if best is None or node.lineno < best.lineno:
                best = node
    # from the matched line (a comment is kept) to the end of the statement
    return line, best.end_lineno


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
                label = "loop" if src == M else "step"
            else:
                first, last = found[name]
                label = name
            rel = Path("..") / path.relative_to(HERE.parent) if src == M else Path(
                "../../analysis/lugo_bmed_validation") / path.name
            rng = f"L{first}" if first == last else f"L{first}–{last}"
            anchor = f"#L{first}" if first == last else f"#L{first}-L{last}"
            parts.append(f"[`{label}`]({rel.as_posix()}{anchor}) ({path.name} {rng})")
        out[tag] = "*Code:* " + ", ".join(parts)
        if tag in SRC:
            out[tag] += "\n\n*Source:* " + SRC[tag]
    missing = set(REFS) - set(SRC)
    if missing:
        raise KeyError(f"no source for equations {sorted(missing)}")
    return out


def render(doc_text):
    lines = [ln for ln in doc_text.split("\n")
             if not ln.startswith(("*Code:* ", "*Source:* "))]
    refs = build_lines()
    seen = set()
    result = []
    pending = None
    for ln in lines:
        mt = re.search(r"\\tag\{([0-9.a]+)\}", ln)
        if mt:
            pending = mt.group(1)
        result.append(ln)
        if pending and ln.strip() == "$$" and not mt:
            if pending not in refs:
                raise KeyError(f"no code reference for equation {pending}")
            result.append("")
            result.append(refs[pending])
            seen.add(pending)
            pending = None
    missing = set(refs) - seen
    if missing:
        raise KeyError(f"tags not found in the document: {sorted(missing)}")
    # collapse the blank lines doubled by re-running
    return re.sub(r"\n{3,}", "\n\n", "\n".join(result))


if __name__ == "__main__":
    old = DOC.read_text()
    new = render(old)
    if "--check" in sys.argv:
        sys.exit(0 if new == old else 1)
    DOC.write_text(new)
    print(f"wrote {len(REFS)} code references to {DOC.name}")
