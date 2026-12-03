"""Regenerate the code line references under each equation of
lugo_bmed_documentation.md.

Every displayed equation there carries a tag, ``\\tag{5.7}``. This script
looks up, for each tag in REFS below, the line range of each named code
object, and writes one line after the equation block:

    *Code:* [`diffusivity_membrane`](../lugo_bmed.py#L835-L851) (L835–851)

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
    return out


def render(doc_text):
    lines = [ln for ln in doc_text.split("\n") if not ln.startswith("*Code:* ")]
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
