# Validation of `lugo_bmed` against Lugo et al. (2026) Figs 2–3 (Phase 3)

**Status: second pass (Lugo-replica switches), 2026-12-02.** The goal of `lugo_bmed.py` is to reproduce Lugo's model, including its approximations. The second pass (section "Lugo-replica switches" below) brings the acid and the voltages close to Lugo; the base remains about 40 % high. The first-pass results are kept below for reference; the figures are from the second pass.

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

## First-pass results vs SI Table A1 (Lugo model column)

First pass: Marcus hydration numbers, no BPM transition layer.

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

## Lugo-replica switches (second pass)

Each difference between this model and Lugo's that could be identified was added as an option of `LugoBMED`, then screened on the coarse grid (2 elements, 2 min steps; within 0.3 % of the fine grid) with $\xi_{\mathrm{H^+}} = 1.95$. Targets are in `analysis/lugo_bmed_validation/lugo_targets.py`, scoring in `score_runs.py`. The targets are:

- SI Table A1, Lugo model column.
- Tank volumes of the Lugo model, read from the chart data in the SI (Fig C1). The salt tank starts at 2.26 L there, not the 2 L of Table 1, so volume changes are compared.
- Purity of the Lugo model at 180 min (SI Figs D1/D2), definition not stated. Compared here as $C_{\mathrm{H^+}}/(C_{\mathrm{H^+}}+C_{\mathrm{Na^+}})$ in the acid and $C_{\mathrm{OH^-}}/(C_{\mathrm{OH^-}}+C_{\mathrm{Cl^-}})$ in the base.
- Fig 3a voltages and the Fig 3b BPM resistance at 15 min, digitized.

| Option | Source | Effect | Kept |
|---|---|---|---|
| Hydration numbers 1 / 1 / 6 / 8 (H⁺, OH⁻, Na⁺, Cl⁻) | Culcasi et al. 2020 Eq 16 (Lugo ref [21]) | Acid within 4 %, acid purity 0.869 (Lugo 0.869), acid/base volume gains +0.58 / +0.77 L (Lugo +0.75 / +0.80) | **Yes, default** |
| BPM transition layer, `has_bpm_transition_resistance` | Strathmann et al. 1997 Eqs 1–5; Lugo §2.2.4 ("thickness of the membrane's transition layer [62, 73]") | $R_{BPM}$ = 1.31×10⁻⁴ + $R_{tr}$. Strathmann's 2l = 2.7 nm gives 6.2×10⁻⁴; **2l = 6.7 nm** gives Lugo's 1.35×10⁻³ Ω m² | **Yes, default, 6.7 nm (calibrated)** |
| `iem_transport_ions = salt_ions` (H⁺/OH⁻ by diffusion only) | Lugo §2.2: "transport number for the salt ions (Na⁺ and Cl⁻) in IEMs" | Acid and base both far too high (+71 %, +72 %) | No |
| `bpm_salt_split = culcasi` (0.01 / 0.99 per layer) | Culcasi et al. 2022 Eqs 6–11 (Lugo ref [22]) | Small change in H⁺/OH⁻; acid purity drops to 0.79 with the default hydration | No |
| `bpm_limiting_current = bulk_salt` | [R] Eq 24 only (not in Lugo or a cited paper) | BPM leakage far too large; acid collapses to 84 mol m⁻³ | No |
| `transport_number_basis = membrane_average` | [R] Eq 14 | Infeasible at the batch start, even with 20 mol m⁻³ NaCl seeded in acid and base | No |
| IEM fixed charge × 0.5 / × 0.3 (sensitivity only) | — | Base improves (+25 % / +11 %), acid worsens (−24 % / −42 %) | No |

Not implemented: [R] Eq 18 (difference of the same membrane's transport numbers at its two faces). For Na⁺ in the CEM both faces give $t \approx 1$, so it would remove nearly all salt transport.

### Fine grid with the replica defaults

5 elements, 1 min steps. Each cell is this model in mol m⁻³, with the deviation from Lugo's model value in brackets.

| $\xi_{\mathrm{H^+}}$ | 45 min acid / base | 90 min | 135 min | 180 min |
|---|---|---|---|---|
| 1 | 1200 (+19 %) / 1328 (+37 %) | 1747 (+18 %) / 2055 (+37 %) | 2034 (+20 %) / 2480 (+40 %) | 2196 (+24 %) / 2743 (+45 %) |
| 1.95 | 1118 (+11 %) / 1327 (+37 %) | 1538 (+4 %) / 2052 (+37 %) | 1708 (+1 %) / 2475 (+40 %) | 1770 (0 %) / 2746 (+45 %) |
| 20 | 686 (−32 %) / 1321 (+37 %) | 961 (−35 %) / 2038 (+36 %) | 1218 (−28 %) / 2448 (+38 %) | 1445 (−18 %) / 2687 (+42 %) |

With $\xi_{\mathrm{H^+}} = 1.95$ (Lugo's "increase of 95 %"):

| Quantity | This model | Lugo model |
|---|---|---|
| $V_{applied}$, 15 → 180 min | 16.2 → 15.5 V | 17.5 → 14.6 V |
| $V_{cell}$, 15 → 180 min | 8.6 → 7.3 V | 9.5 → 6.0 V |
| $R_{BPM}$ | 1.35×10⁻³, constant | 1.35 → 1.0×10⁻³ |
| $R_{CEM}$ | 5.6 → 3.6×10⁻⁴ | 7.3 → 4.7×10⁻⁴ |
| $R_{AEM}$ | 2.6 → 1.5×10⁻⁴ | 3.8 → 1.6×10⁻⁴ |
| $R_{CEM@ERS}$ | 7.0×10⁻⁴, constant | 9 → 5.5×10⁻⁴ |
| Volume change at 180 min, salt / acid / base | −1.24 / +0.58 / +0.77 L | −0.55 / +0.75 / +0.80 L |
| Purity at 180 min, acid / base | 0.868 / 0.912 | 0.869 / 0.902 |

### Remaining differences

1. **Base 37–45 % high.** In Lugo's model about a third of the OH⁻ is already lost in the first 45 min (base CE ≈ 0.67), and the acid and base CEs are nearly equal throughout (0.69 / 0.67 in the first 45 min, 0.26 / 0.33 in the last). Here the base CE starts near 0.85 and the acid and base diverge. No identified switch reproduces this without breaking the acid.
2. **Temperature.** Lugo models it (§2.2.1: "Temperature changes throughout operation were adapted from the modeling work presented in Ref. [47]", heat capacities from [48]; solution diffusivities, viscosities, densities, conductivities and osmotic coefficients are temperature dependent). This is why all of Lugo's Fig 3b resistances fall with time, including the ERS term, whose composition is constant. This model is isothermal. Next step: temperature-dependent diffusivities in the stack, plus a heat balance on the tanks following Peng et al. 2024 [47] (needs the paper).
3. **Water balance.** Lugo's three tank volumes gain about 1 L in total over 180 min (SI Fig C1), so his water balance does not close; this model conserves water. The acid and base gains match, so the difference is in the salt tank.
4. **Tank electroneutrality.** Still violated (acid −475, salt +851 mol m⁻³ net charge at 180 min, $\xi_{\mathrm{H^+}} = 1.95$). This is inherent to the uncoupled fluxes and is left for `lugo_bmed_updated.py`.
