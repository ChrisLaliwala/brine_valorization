# Validation of `lugo_bmed` against Lugo et al. (2026) Figs 2–3 (Phase 3)

**Status: first pass, 2026-12-02.** The pass criterion of the equations doc (Section 10: Table A1 model column within ~10 %, Fig 3a voltages within ~15 %) is **not met**. This page reports what the model does, and the three discrepancies.

## Method

The quasi-steady batch loop of the equations doc Section 10 is in `analysis/lugo_bmed_validation/lugo_batch.py`.

- Setup: Table 1 conditions, 600 A m⁻², 24 °C.
- Discretization: 5 finite elements along the flow path.
- Time stepping: 1 min forward-Euler steps for 180 min.
- Tanks: H⁺/OH⁻ re-equilibrated in each tank after every step.
- Transport numbers: `transport_number_basis = channel_face` (D19).
- Each run takes about 9 min. All 181 stack solves converged with the warm start, for each value of the H⁺ leakage factor $\xi_{\mathrm{H^+}}$ (1, 1.95, 20).

Reproduce with:

```bash
cd src/brine_valorization/analysis/lugo_bmed_validation
python lugo_batch.py --leak 1.95 --out results/leak_1.95.csv
python plot_lugo_figs.py --runs results/leak_1.csv:1 results/leak_1.95.csv:1.95 results/leak_20.csv:20 --fig3 results/leak_1.95.csv:1.95 --outdir results
```

The CSVs are git-ignored; the figures are in `analysis/lugo_bmed_validation/results/`.

## Results vs SI Table A1 (Lugo model column)

Each cell is this model in mol m⁻³, with the deviation from Lugo's model value in brackets.

| $\xi_{\mathrm{H^+}}$ | 45 min acid / base | 90 min | 135 min | 180 min |
|---|---|---|---|---|
| 1 | 1383 (+37 %) / 1437 (+49 %) | 2144 (+45 %) / 2325 (+55 %) | 2570 (+52 %) / 2883 (+63 %) | 2784 (+57 %) / 3241 (+71 %) |
| 1.95 | 1269 (+26 %) / 1436 (+48 %) | 1810 (+22 %) / 2319 (+55 %) | 1981 (+17 %) / 2869 (+62 %) | 1923 (+9 %) / 3246 (+71 %) |
| 20 | 704 (−30 %) / 1429 (+48 %) | 809 (−45 %) / 2305 (+54 %) | 672 (−60 %) / 2862 (+62 %) | 394 (−78 %) / 3241 (+71 %) |

![Fig 2](../../analysis/lugo_bmed_validation/results/fig2_concentrations.png)

![Fig 3](../../analysis/lugo_bmed_validation/results/fig3_voltages_resistances.png)

## Findings

1. **Acid ($\xi_{\mathrm{H^+}}$).**
   - 1.95 is the closer of the two readings of D2. It ends within 9 % at 180 min, but runs 17–26 % high earlier, then peaks and declines.
   - 20 collapses the acid. That reading is ruled out.
   - The base is insensitive to $\xi_{\mathrm{H^+}}$, as Lugo reports for Fig 2b.
2. **Base too high (+48 % to +71 %).** The model's base keeps rising, reaching 3,240 mol m⁻³, where Lugo's model and the experiment level off near 1,900.
   - The only OH⁻ loss mechanisms are co-ion migration and diffusion through the CEM. Base-face $t_{\mathrm{OH^-}}^{CEM}$ only reaches about 0.33 at 3,000 mol m⁻³, because the CEM's fixed charge is high ($X = 7{,}400$ mol m⁻³).
   - Lugo's model must lose much more OH⁻. With D19, H⁺ that leaves the salt channel through the CEM does not reach the base, which is consistent with the base being insensitive to $\xi_{\mathrm{H^+}}$. So the missing loss is not H⁺ neutralization in the base.
3. **Cell voltage too low.** $V_{cell}$ is 5.0 → 3.8 V, against Lugo's 9.5 → 6 V, so $V_{applied}$ is about 12.5 V against 17.5 → 14.5 V. $V_m$ (3.6–4.5 V) matches. Fig 3b shows where the gap is:

   | Resistance | This model | Lugo Fig 3b | Verdict |
   |---|---|---|---|
   | CEM | 5.6 → 3.9×10⁻⁴ Ω m² | 7 → 5×10⁻⁴ | Close |
   | AEM | 2.7 → 1.5×10⁻⁴ | 4 → 2×10⁻⁴ | Close |
   | BPM (Ledingham Eq 28) | 1.3×10⁻⁴, constant | 1.4 → 1.0×10⁻³ | **About 10× low** |

   With Lugo's BPM resistance, $R_{cell}\,i$ would rise by about 3.8 V at 15 min, which closes most of the gap. Lugo's BPM value falls with time, so it depends on the acid/base concentrations. That points to the transition-layer description Lugo cites ([62, 73]), not the fixed-charge-only Eq 28.
4. **Tanks drift far from electroneutral.** This is the Section 11 weakness, made larger by D19's non-conservation. With $\xi_{\mathrm{H^+}} = 1.95$ at 180 min, $\sum_j z_j C_j$ is −1,104 mol m⁻³ in the acid, +632 in the salt and +115 in the base. The salt channel ends with Na⁺ 2,240 vs Cl⁻ 1,757. That is a physically meaningless state, and it feeds back into every transport number. It is the main motivation for `lugo_bmed_updated.py`.

## Options for discussion

- **BPM resistance.** Option A: add a transition-layer resistance with an explicit concentration dependence (needs [62, 73]). Option B: calibrate an extra BPM areal resistance to Fig 3b.
- **Base saturation.** Check the CEM co-ion uptake: εr (O), X_cc (D11), the Donnan split (D3). Also check whether Lugo applies a hydroxide-leakage adjustment analogous to the H⁺ one.
- **Calibration order.** Fitting $\xi_{\mathrm{H^+}}$ (somewhere between 1.95 and 20) to the acid column is only meaningful after the electroneutrality fix, because the tank drift distorts every transport number. This argues for doing Phase 5's coupled Nernst–Planck flux before any calibration.
