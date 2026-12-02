# Validation of `lugo_bmed` against Lugo et al. (2026) Figs 2–3 (Phase 3)

**Status: third pass (replica switches + temperature), 2026-12-02.** The goal of `lugo_bmed.py` is to reproduce Lugo's model, including its approximations. The second pass (section "Lugo-replica switches") brings the acid and the voltages close to Lugo. The third pass (section "Temperature") adds Lugo's temperature model, which reproduces the falling resistances of Fig 3b. The base remains about 37 % high. The first-pass results are kept for reference; the figures are from the third pass.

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
2. **Temperature** (done in the third pass, below). Lugo models it (§2.2.1: "Temperature changes throughout operation were adapted from the modeling work presented in Ref. [47]", heat capacities from [48]; solution diffusivities, viscosities, densities, conductivities and osmotic coefficients are temperature dependent). This is why all of Lugo's Fig 3b resistances fall with time, including the ERS term, whose composition is constant. This model is isothermal. Next step: temperature-dependent diffusivities in the stack, plus a heat balance on the tanks following Peng et al. 2024 [47] (needs the paper).
3. **Water balance.** Lugo's three tank volumes gain about 1 L in total over 180 min (SI Fig C1), so his water balance does not close; this model conserves water. The acid and base gains match, so the difference is in the salt tank.
4. **Tank electroneutrality.** Still violated (acid −475, salt +851 mol m⁻³ net charge at 180 min, $\xi_{\mathrm{H^+}} = 1.95$). This is inherent to the uncoupled fluxes and is left for `lugo_bmed_updated.py`.

## Temperature (third pass)

Lugo §2.2.1: "Temperature changes throughout operation were adapted from the modeling work presented in Ref. [47]" (Peng et al. 2024), with solution heat capacities from Ref. [48] (Laliberté 2009), and diffusivities, viscosities and conductivities that depend on temperature. Implemented as:

- **Stack** (`has_temperature_dependence`, default on): solution diffusivities $D_j(T) = D_j(25\,°C)\,(T/T_{ref})\,\eta_w(T_{ref})/\eta_w(T)$ (Stokes–Einstein; the water viscosity is Laliberté 2009 Eq 6). The same factor scales the water diffusivity in $L_p$, the DBL diffusivities, the transition-layer conductivity and the BPM limiting current; the kinematic viscosity scales with $\eta_w(T)/\eta_w(T_{ref})$; the ERS conductivity follows McCleskey $\kappa(T)$. Lugo's own source for the diffusivity correction (Krauss & Spinks 1954, ref [36]) is not in the library, so the Stokes–Einstein form is this model's choice. Each stack pass stays isothermal at the tank temperature.
- **Batch** (`lugo_batch.py`): the three tanks and the stack share one temperature, $\sum_i m_i c_{p,i}\,dT/dt = f\,I\,(V_{cell} - V_t)$. The right side is Peng's main-circuit Joule heat (Appendix D, Eqs D1–D2, compartments and membranes); the duct and slot terms are dropped, as Lugo states. $c_{p,i}$ is from Laliberté Eqs 9–12, with NaCl, HCl and NaOH coefficients from the paper's SI spreadsheets (`heat_capacity.py`). The heating voltage is capped at the 30 V of Lugo's supply (§2.1), because the nearly ion-free acid and base give about 10⁵ V at $t = 0$.
- **Heat fraction $f$ (calibrated, 0.25).** Peng's model has no heat-loss term, and $f = 1$ heats the liquid to 68 °C at 180 min. Lugo does not report the temperature. Its Fig 3b ERS resistance falls by a factor of 1.35 from 15 to 180 min, which for 0.37 M Na₂SO₄ (McCleskey) means about 25 → 39 °C. $f = 0.25$ gives 26 → 38.9 °C.

Coarse screen of $f$ ($\xi_{\mathrm{H^+}} = 1.95$):

| $f$ | T at 180 min | Acid / base MARD | $V_{applied}$ 15 → 180 | $V_{cell}$ 15 → 180 | $R_{BPM}$ 180/15 | $R_{CEM@ERS}$ 180/15 |
|---|---|---|---|---|---|---|
| isothermal | 24.0 °C | 5 % / 40 % | 16.4 → 15.7 V | 8.8 → 7.5 V | 1.00 | 1.00 |
| 0.15 | 33.5 °C | 5 % / 38 % | 16.1 → 14.4 | 8.6 → 6.1 | 0.84 | 0.81 |
| **0.25** | **38.9 °C** | 7 % / 37 % | 16.0 → 13.9 | 8.4 → 5.5 | 0.77 | 0.73 |
| 0.4 | 46.1 °C | 9 % / 35 % | 15.7 → 13.3 | 8.2 → 4.8 | 0.69 | 0.65 |
| 1 | 68.1 °C | 18 % / 28 % | 15.0 → 12.2 | 7.4 → 3.5 | 0.54 | 0.49 |
| Lugo | ~39 °C (inferred) | — | 17.5 → 14.6 | 9.5 → 6.0 | 0.74 | 0.61 |

### Fine grid, replica defaults with temperature ($f = 0.25$)

| $\xi_{\mathrm{H^+}}$ | 45 min acid / base | 90 min | 135 min | 180 min |
|---|---|---|---|---|
| 1 | 1196 (+18 %) / 1325 (+37 %) | 1719 (+16 %) / 2033 (+36 %) | 1957 (+16 %) / 2412 (+36 %) | 2045 (+15 %) / 2604 (+37 %) |
| 1.95 | 1113 (+10 %) / 1325 (+37 %) | 1502 (+1 %) / 2029 (+35 %) | 1610 (−5 %) / 2407 (+36 %) | 1588 (−10 %) / 2618 (+38 %) |
| 20 | 680 (−33 %) / 1319 (+36 %) | 945 (−36 %) / 2014 (+34 %) | 1173 (−31 %) / 2379 (+34 %) | 1341 (−24 %) / 2550 (+35 %) |

With $\xi_{\mathrm{H^+}} = 1.95$, from 15 to 180 min (Lugo Fig 3b, digitized, in brackets):

| Quantity | This model | Lugo model |
|---|---|---|
| Liquid temperature | 26 → 38.8 °C | not reported |
| $V_{applied}$ | 16.0 → 13.9 V | 17.5 → 14.6 V |
| $V_{cell}$ | 8.4 → 5.5 V | 9.5 → 6.0 V |
| $V_m$ | 3.6 → 4.4 V | 4 → 4.5 V |
| $R_{BPM}$ | 1.33 → 1.01×10⁻³ Ω m² | 1.35 → 1.0×10⁻³ |
| $R_{CEM}$ | 5.4 → 2.6×10⁻⁴ | 7.3 → 4.7×10⁻⁴ |
| $R_{AEM}$ | 2.6 → 1.1×10⁻⁴ | 3.8 → 1.6×10⁻⁴ |
| $R_{CEM@ERS}$ | 6.8 → 5.0×10⁻⁴ | 9 → 5.5×10⁻⁴ |
| Acid / base purity at 180 min | 0.827 / 0.890 | 0.869 / 0.902 |

Findings:

1. The temperature model reproduces the shape of Fig 3: every resistance now falls with time, and $R_{BPM}$ matches Lugo's to within 2 % at both ends.
2. The IEM resistances are 30–40 % below Lugo's at both ends. Since the trend is right, this is a level difference (εr, X_cc, or Lugo's conductivity averaging), not a temperature effect. It accounts for most of the 1.1 V gap in $V_{cell}$ at 15 min.
3. Heating raises the H⁺ leakage (higher $D$), so the acid with $\xi_{\mathrm{H^+}} = 1.95$ now peaks near 135 min and ends 10 % low. The base improves only slightly (+40 % → +37 %), so temperature is not the missing OH⁻ loss.

## OH⁻ loss investigation

**Where the base loses OH⁻ in this model.** Base-channel budget at the batch state of the $\xi_{\mathrm{H^+}} = 1.95$, $f = 0.25$ run, as fractions of $i/F$:

| Term | 10 min | 45 min | 135 min |
|---|---|---|---|
| BPM water splitting (gain) | +0.997 | +0.955 | +0.841 |
| OH⁻ migration out through the CEM (base face) | −0.011 | −0.111 | −0.273 |
| OH⁻ diffusion out through the CEM | −0.001 | −0.009 | −0.035 |
| H⁺ entering through the CEM (recombines) | 0.000 | −0.003 | −0.029 |
| Stack CE (base) | 0.98 | 0.83 | 0.50 |

Lugo's base CE is already 0.67 over the first 45 min (from Table A1 and the SI Fig C1 volumes), and the experiment is close to Lugo's base. This model's losses scale with the base concentration, so they are near zero while the base is dilute.

**Mechanism.** At the salt face the 3.5 M brine drives strong co-ion uptake into both IEMs. In the CEM, Cl⁻ is 1580 mol m⁻³ against X = 7400, so $t_{\mathrm{Na^+}} = 0.79$. In the AEM, Na⁺ is 2050 against X = 4850, so $t_{\mathrm{Cl^-}} = 0.84$. At the product faces both membranes are nearly ideal ($t_{\mathrm{Na^+}} = 0.99$ at the base face, $t_{\mathrm{Cl^-}} = 0.94$ at the acid face at 10 min). `channel_face` (D19) gives each product channel its own face's numbers, so the product channels never see the co-ion current that the brine forces through the membranes. In a conserving membrane that current must leave each product channel as its own co-ion (OH⁻ out of the base, H⁺ out of the acid). This is a loss from $t = 0$, roughly symmetric between acid and base, as in Lugo (acid / base CE 0.69 / 0.67 in the first 45 min).

**Test: `transport_number_basis = salt_face`** (new, not default). Counter-ion fluxes use the salt-face transport numbers on both sides. The co-ion share of the current leaves the product channel as that channel's co-ions, scaled by $C_{co}/(C_{co} + 10\ \mathrm{mol\,m^{-3}})$ so that the start stays feasible. Migration then conserves every ion. Coarse grid, $\xi_{\mathrm{H^+}} = 1.95$, $f = 0.25$:

| mol m⁻³ | 45 min | 90 min | 135 min | 180 min |
|---|---|---|---|---|
| Acid, `channel_face` | 1115 | 1503 | 1610 | 1586 |
| Acid, `salt_face` | 1117 | 1700 | 1950 | 2018 |
| Acid, Lugo / experiment | 1010 / 706 | 1480 / 1242 | 1691 / 1514 | 1771 / 1772 |
| Base, `channel_face` | 1326 | 2030 | 2407 | 2617 |
| Base, `salt_face` | 1154 | 1883 | 2234 | 2331 |
| Base, Lugo / experiment | 967 / 933 | 1499 / 1529 | 1772 / 1860 | 1896 / 1949 |

- The base improves from +37 % to +24 % (MARD against Lugo), and is +20 % to +24 % against the experiment. The early base is still too high (1154 against 967 at 45 min), so the salt-face co-ion leak explains about half the missing early loss.
- The acid gets worse (MARD 7 % → 14 %) and no longer levels off. With `salt_face`, the H⁺ loss through the AEM is capped at the salt-face co-ion share (~0.16–0.2), while under `channel_face` it grew with the acid concentration.
- The salt tank still drifts far from electroneutral (+2374 mol m⁻³ at 180 min). Migration is now neutral, so this is from the uncoupled diffusion fluxes, mainly H⁺ through the AEM with $\xi_{\mathrm{H^+}}$.

`salt_face` is a closure of this project, not Lugo's. It points to the physics a coupled (Nernst–Planck with electroneutrality) membrane model would capture, so it is most relevant to `lugo_bmed_updated.py`.

## IEM permittivity tune and the Fig 3a experiment (fourth pass)

**Permittivity.** Lugo gives no $\varepsilon_r$, and $R_m \propto e^{O}$ with $O \propto \varepsilon_r^{-2}$ (P-L2), so $\varepsilon_r$ sets the IEM resistance level. At $\varepsilon_r = 60$ the obstruction factor is $O = 0.52$ (AEM) and $0.59$ (CEM), and the resistances are 30–45 % below Lugo's. Matching the AEM and CEM together needs $\varepsilon_r \approx 45$. This is a little below Fan et al.'s (2022) fitted range of 51–74. It is now the AEM/CEM default. The BPM layers stay at 60, because $R_{BPM}$ is calibrated through the transition thickness. Fine grid, $\xi_{\mathrm{H^+}} = 1.95$, $f = 0.25$:

| 15 → 180 min | $\varepsilon_r = 60$ | 50 | **45** | Lugo |
|---|---|---|---|---|
| $R_{AEM}$ (10⁻⁴ Ω m²) | 2.6 → 1.1 | 3.2 → 1.3 | 3.8 → 1.5 | 3.8 → 1.6 |
| $R_{CEM}$ | 5.4 → 2.5 | 7.0 → 3.2 | 8.4 → 3.8 | 7.3 → 4.7 |
| $R_{CEM@ERS}$ | 6.8 → 5.0 | 8.7 → 6.1 | 10.6 → 7.1 | 9 → 5.5 |
| $V_{applied}$ (V) | 16.0 → 13.9 | 16.9 → 14.2 | 17.7 → 14.5 | 17.5 → 14.6 |
| $V_{cell}$ (V) | 8.4 → 5.5 | 9.3 → 5.8 | 10.1 → 6.1 | 9.5 → 6.0 |
| Acid / base MARD vs Lugo | 7 % / 37 % | 6 % / 37 % | 5 % / 38 % | |
| $T$ at 180 min (°C) | 38.8 | 40.0 | 41.1 | ~39 |

- The AEM now matches Lugo throughout.
- The CEM falls faster than Lugo's: 15 % high at 15 min, 20 % low at 180 min. Our CEM conductivity rises more with the base concentration and temperature.
- The extra Joule heat raises $T_{180}$ by 2 °C. $f$ was not re-tuned.
- The concentrations barely change. $\varepsilon_r$ scales every monovalent $D^m$ by the same factor, so the transport numbers are unchanged, and only the diffusion fluxes grow slightly.

**Fig 3a experiment.** The experimental $V_{applied}$ and $V_{cell}$ points (read off Fig 3a at 45–180 min, `lugo_targets.FIG3_EXP`) are now plotted and scored (`score_runs.py`, columns dVaX and dVcX: mean absolute deviation in V).

| Mean abs. deviation from the experiment (V) | $V_{applied}$ | $V_{cell}$ |
|---|---|---|
| This model, $\varepsilon_r = 60$ | 1.00 | 2.35 |
| This model, $\varepsilon_r = 45$ | 0.24 | 1.44 |
| Lugo model (Fig 3a curves) | ~0.2 | ~1.7 |

- The experimental $V_{cell}$ stays flat at about 8.7 V, while both models fall to about 6 V. This is a disagreement that Lugo's model has too.
- The experimental "cell voltage" is presumably measured across the stack without the electrodes, so it may include potentials that the model puts in $V_m$, not $V_{cell}$. The experimental $V_{applied}$, which is unambiguous, is matched.
