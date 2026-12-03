# `lugo_bmed_updated`: electroneutral BMED model

`LugoBMEDUpdated` (`unit_models/lugo_bmed_updated.py`) is the physically consistent version of the Lugo et al. (2026) replica, `LugoBMED`. It changes only the parts of the formulation that create or destroy charge or ions. Everything else stays as in the replica: properties, BPM, DBL, temperature dependence, parameter values and calibrations. Tests are in `tests/test_lugo_bmed_updated.py`.

The equations of the replica are written out in `lugo_bmed_documentation.md` (Section 5, Eqs 5.1–5.59; Section 9 has the electroneutrality analysis); equation numbers below refer to it. `lugo_bmed_validation.md` has the replica validation.

---

## 1. What changed

| | Replica (`LugoBMED`) | Updated (`LugoBMEDUpdated`) |
|---|---|---|
| IEM ion flux | Diffusion + $t_j i/(z_jF)$, uncoupled (Eqs 5.16–5.18), migration seen per channel face (`channel_face`) | Nernst–Planck with a constant internal field (Goldman), one field per membrane |
| Current through an IEM | Migration carries $i$; diffusion adds an unbalanced current | $F\sum_j z_j J_j = i$ is a constraint |
| Ion conservation across an IEM | No (`channel_face`) | Yes: one flux per ion per membrane |
| Channel electroneutrality | Drifts (tanks reach +759 / −442 mol m⁻³ net charge) | Kept: $\le 10^{-11}$ mol m⁻³ over the batch |
| Donnan | Lugo Eq 3 on the counter-ion sum, split by bulk share (Eqs 5.11–5.12) | Ideal 1:1 Donnan from $C_{ct}C_{co}$, exact for the four monovalent ions |
| IEM voltage | $R_m i$ (Eq 5.40) + $(2\alpha-1)(RT/F)\ln(C_2/C_1)$ (Eq 5.53) | Donnan potentials + internal drop $(RT/F)\psi$ |
| Permselectivity $\alpha$ | Input | Not used: selectivity follows from Donnan and the fluxes |
| BPM salt leakage | Option `culcasi`: different Na⁺/Cl⁻ per layer | One flux per ion (`selectivity` or `fixed` split) |
| Replica switches | `transport_number_basis`, `iem_transport_ions`, `bpm_limiting_current`, `culcasi` | Removed |

---

## 2. Equations

### 2.1 Donnan equilibrium

At each membrane face, with bulk counter-ion and co-ion sums $C_{ct}$ and $C_{co}$ and fixed charge $X$:

$$
\lambda = \frac{X + \sqrt{X^2 + 4 C_{ct} C_{co}}}{2 C_{ct}}, \qquad
C^m_j = C_j\,\lambda \ \ (\text{counter-ions}), \qquad
C^m_j = C_j/\lambda \ \ (\text{co-ions})
$$

This is ideal Donnan equilibrium for monovalent ions. All counter-ions share one partition coefficient, so splitting in proportion to the bulk is exact. Membrane electroneutrality, $\sum C^m_{ct} - \sum C^m_{co} = X$, holds by construction. With a neutral bulk, $C_{ct} = C_{co}$, and it reduces to Lugo Eq 3. The Donnan potential at a face is $\phi_m - \phi_b = -(RT/F)\ln\lambda_c$, with $\lambda_c = \lambda$ for the CEM and $1/\lambda$ for the AEM.

Code: `conc_membrane[t,x,m,ch,j]`, `donnan_log_partition[t,x,m,ch]` ($\ln\lambda$).

### 2.2 Ion flux: constant-field Nernst–Planck

Nernst–Planck with a constant field inside the membrane phase, integrated between the two face concentrations, gives the Goldman flux (anode → cathode positive):

$$
J_j = \frac{D^m_j}{\ell_m}\Big[C^m_{j,an}\,g(z_j\psi) - C^m_{j,ca}\,g(-z_j\psi)\Big], \qquad g(y) = \frac{y}{1-e^{-y}}
$$

Here $\psi = F(\phi_{an,m} - \phi_{ca,m})/(RT)$ is the dimensionless potential drop across the membrane phase. It is a variable (`membrane_field[t,x,m]`) fixed by

$$
F\sum_j z_j J_j = i \qquad (\texttt{eq\_membrane\_current})
$$

Properties:

- **Fick limit.** $g(0) = 1$, so with no field $J_j = D^m_j (C^m_{an} - C^m_{ca})/\ell_m$. Also $g(y) - g(-y) = y$, which gives the Ohm's-law limit for equal face concentrations.
- **Coupling.** Diffusion and migration share one field, so the diffusion potential is included. H⁺ leaking through the AEM must be matched by Cl⁻ (HCl leakage) or by cations moving the other way.
- **Availability.** An ion's flux out of a channel is proportional to its concentration at that face. A channel can't be drained of an ion it doesn't hold, which is what made `membrane_average` infeasible in the replica.
- **Constant field.** This is a good approximation in an IEM, because the counter-ion concentration stays close to $X$ across the membrane. $g$ is evaluated with a $10^{-6}$ offset in $y$ so that it stays finite at $y = 0$. The membranes always carry the stack current, so $|\psi| \gg 10^{-6}$ (typically 5–25).

Code: `flux_ion[t,x,m,j]` (one value per membrane), `counter_ion_current_share[t,x,m]` (used in the DBL polarization), `flux_water[t,x,m]` (electro-osmosis of the total flux + osmosis, as in the replica).

### 2.3 Voltage

The voltage from the anode-side bulk to the cathode-side bulk of an IEM is

$$
V_{IEM} = \underbrace{\frac{RT}{F}\left(s\ln\lambda_{an} - s\ln\lambda_{ca}\right)}_{\texttt{potential\_donnan}} + \underbrace{\frac{RT}{F}\,\psi}_{\texttt{voltage\_iem\_internal}}, \qquad s = +1\ (\mathrm{CEM}),\ -1\ (\mathrm{AEM})
$$

The terms are grouped like Lugo's Eq 11 (Eq 5.55), so that the outputs compare directly:

- $V_m = N_{Tr}\big(\sum_{IEM} V_{Donnan} + E_{BPM}\big)$ (`voltage_membrane`)
- $V_{cell} = R_{cell}\,i + N_{Tr}\sum_{IEM}(RT/F)\psi + V_t$ (`voltage_cell`). Here $R_{cell}$ is Eq 5.52 without $R_{AEM}$ and $R_{CEM}$ (BPM, solutions, DBLs, end membranes, ERS).
- $V_{applied} = V_{cell} + V_m + V_{el}$

`resistance_membrane[t,x,m]` $= (RT/F)\psi/i$ is reported as the effective IEM resistance. It includes the internal diffusion potential.

### 2.4 Unchanged

Membrane structure and Mackie–Meares diffusivities with $\xi_{\mathrm{H^+}}$ on H⁺ in the AEM (Eqs 5.1–5.7), solution properties (Eqs 5.8–5.10), temperature factors (Eqs 5.3–5.5), osmotic permeability and water fluxes (Eqs 5.19–5.20, with the single-valued ion flux), the BPM model (Strathmann limiting current, salt leakage and water splitting, Eqs 5.21–5.29, without the `culcasi` split), channel balances and recombination (Eqs 5.30–5.36), the BPM, solution, end-membrane, ERS and DBL resistances (Eqs 5.41–5.50; the DBL uses the counter-ion current share of the Goldman flux as $t^{mem}_{ct}$), $E_{BPM}$ (Eq 5.54), and the parameter values, including $\varepsilon_r = 45$ (AEM/CEM) and $2l = 6.7$ nm. $V_t = 0.3$ V is still an unexplained additive term carried over from Lugo, kept so that the results stay comparable.

### 2.5 Degrees of freedom and initialization

The new `membrane_field` variables are matched one-to-one by `eq_membrane_current`, so the inputs are the same as the replica's (minus permselectivity). `initialize_build` sets $\psi$ from the ohmic estimate $i\ell F/(RT\bar\kappa)$ before the two-stage solve. The batch start, with nearly ion-free acid and base, solves directly.

---

## 3. Validation against the experiment (batch, fine grid)

The batch harness is unchanged (`lugo_batch.py --model updated`): heat fraction $f = 0.25$, 5 elements, 1 min steps. The replica column is its current default ($\xi_{\mathrm{H^+}} = 1.95$, $\varepsilon_r = 45$).

**Calibration of $\xi_{\mathrm{H^+}}$.** With coupled fluxes the same $\xi$ gives much less acid loss, because bare H⁺ leakage is no longer allowed. $\xi$ was therefore refitted to the experiment (SI Table A1, experiment column):

| $\xi_{\mathrm{H^+}}$ | 1.95 | 5 | 10 | **15** | 20 |
|---|---|---|---|---|---|
| Acid MARD vs experiment | 47 % | 28 % | 14 % | **12 %** | 14 % |
| Base MARD vs experiment | 28 % | 19 % | 14 % | **11 %** | 9 % |

($\xi$ = 5 is from the coarse grid; coarse and fine agree to about 1 %.) $\xi_{\mathrm{H^+}} = 15$ is adopted for the updated model.

**Concentrations** (mol m⁻³; `results/updated_fig2_concentrations.png`):

| | 45 | 90 | 135 | 180 min | MARD vs exp. |
|---|---|---|---|---|---|
| Acid, experiment | 706 | 1242 | 1514 | 1772 | |
| Acid, Lugo model | 1010 | 1480 | 1691 | 1771 | 19 % |
| Acid, replica ($\xi$ 1.95) | 1133 | 1563 | 1712 | 1722 | 26 % |
| Acid, updated ($\xi$ 15) | 916 | 1248 | 1434 | 1549 | **12 %** |
| Base, experiment | 933 | 1529 | 1860 | 1949 | |
| Base, Lugo model | 967 | 1499 | 1772 | 1896 | 3 % |
| Base, replica | 1330 | 2046 | 2433 | 2648 | 36 % |
| Base, updated ($\xi$ 15) | 1200 | 1689 | 1903 | 1980 | **11 %** |

**Other outputs at 180 min:**

| | Experiment | Lugo | Replica | Updated ($\xi$ 15) |
|---|---|---|---|---|
| ΔV salt / acid / base (L) | −0.52 / −0.02 / +0.60 | −0.55 / +0.75 / +0.80 | −1.22 / +0.55 / +0.78 | −0.72 / +0.17 / +0.55 |
| $V_{applied}$ (V); mean abs. dev. 45–180 min | 14.9 | 14.6; ~0.2 | 14.5; 0.24 | 13.8; 1.00 |
| $V_{cell}$ (V) | 8.7 | 6.0 | 6.1 | 5.4 |
| Purity acid / base | – | 0.869 / 0.902 | 0.849 / 0.893 | 0.878 / 0.908 |
| Max tank net charge (mol m⁻³) | – | – | 759 | $10^{-11}$ |
| $T$ (°C) | – | ~39 (inferred) | 41.1 | 39.7 |

### 3.1 Findings

1. **The base OH⁻ loss now follows from the physics.** The replica could not lose OH⁻ early (base CE 0.84 at 45 min). In the updated model, at 45 min and $\xi = 15$, 0.63 of the AEM current is carried by H⁺ leaking from the acid into the salt channel. That H⁺ then crosses the CEM into the base (0.30 of the CEM current) and neutralizes OH⁻. Base CE drops to 0.61 (experiment ≈ 0.6). So the acid and base losses have one cause, proton leakage through the AEM, and the base is *not* insensitive to it, contrary to what Lugo reports for its model. In the replica, `channel_face` hid this path: H⁺ that entered the salt never reached the base.
2. **Volumes improve.** The acid volume change is +0.17 L (experiment −0.02, Lugo +0.75), and the salt change is −0.72 L (replica −1.22). HCl leaking back with its hydration water offsets the electro-osmotic gain of the acid.
3. **Remaining concentration error is early.** At 45 min the acid is 30 % and the base 29 % above the experiment. From 90 min on the acid is within 6 % up to 135 min and 13 % low at 180 min. The base is 10 % high at 90 min and within 2 % after that. Lugo's acid shows the same early excess (+43 %). The experimental curves rise more slowly in the first 45 min than any of the models. Section 3.2 traces most of it to the liquid hold-up of the circulation loops.
4. **The voltage is now about 1 V low late in the run.** The effective IEM resistances fall faster than in the replica (R_AEM 2.5 → 0.45 × 10⁻⁴ Ω m²), because leaking H⁺ makes the AEM more conductive. The heat fraction $f$ and $\varepsilon_r$ were calibrated on the replica and were deliberately not re-tuned. Both raise the late-time voltage: a lower $f$ gives a cooler liquid, and a lower $\varepsilon_r$ gives higher IEM resistances. Section 3.2 re-tunes them. The experimental $V_{cell}$ (flat at 8.7 V) remains unexplained by all three models.

### 3.2 Recalibration against the experimental voltage, and the early-time gap

The first pass above kept the replica's heat fraction ($f = 0.25$) and $\varepsilon_r$, and left the voltage about 1 V low and the 45 min concentrations about 30 % high. Three harness options were added to test the candidate causes (`lugo_batch.py`, documented in `lugo_bmed_documentation.md` Section 8): `--v-max` (supply voltage limit), `--holdup` (loop hold-up) and the IEM permittivity `--eps-iem`. The runs below are scored against the experiment: MARD of the tank concentrations at 45–180 min, and the mean absolute deviation (MAD) of $V_{applied}$ and $V_{cell}$ from the four Fig 3a points (16.4, 15.8, 15.3, 14.9 V and 8.8, 8.7, 8.6, 8.7 V).

**Permittivity and heat fraction** (coarse grid, no hold-up). A lower $\varepsilon_r$ raises the IEM resistances, but it also lowers $D^m_{\mathrm{H^+}}$ (Eq 5.6–5.7), so $\xi$ was raised with it to keep $D^m_{\mathrm{H^+}}$ in the AEM, and so the acid leakage, about the same. The net effect is a steeper voltage decline:

| $\varepsilon_r$, $\xi$, $f$ | Acid / base MARD | $V_{applied}$ MAD | $V_{applied}$ 15 → 180 min | $V_{cell}$ MAD | $T_{180}$ (°C) |
|---|---|---|---|---|---|
| 45, 15, 0.25 (first pass, fine grid) | 12 % / 11 % | 1.00 V | 17.2 → 13.8 | | 39.7 |
| 45, 15, 0.10 | 10 % / 10 % | 0.25 V | 17.7 → 14.7 | 1.45 V | 31.4 |
| 45, 15, 0.05 | 10 % / 10 % | 0.13 V | 17.8 → 15.1 | 1.04 V | 27.8 |
| 40, 19.2, 0.10 | 12 % / 8 % | 0.41 V | 19.0 → 15.1 | 1.07 V | 32.1 |
| 40, 19.2, 0.25 | 14 % / 7 % | 0.62 V | 18.5 → 14.0 | 1.90 V | 41.9 |
| 35, 27.6, 0.15 | 16 % / 6 % | 1.10 V | 21.5 → 15.4 | 1.10 V | 37.4 |

$\varepsilon_r = 45$ stays. The voltage mostly constrains $f$: the experiment needs the liquid to warm only to about 28–31 °C, i.e. $f \approx 0.05$–0.10, not the 39 °C inferred from Lugo's ERS-resistance trend. $f = 0.10$ is adopted (it also matches the late-time slope best once the hold-up is included).

**Early-time gap.** Two start-up effects were tested:

- *Supply voltage limit.* At $t = 0$ the acid and base hold only $10^{-4}$ mol m⁻³, and 600 A m⁻² would need $V \sim 10^5$ V. With the 30 V limit the current is 0.15, 66 and 523 A m⁻² in the first three 1 min steps, and 600 A m⁻² from 3 min on. This is realistic but removes only about 2 min of production; the effect on the 45 min concentrations is about 1 %.
- *Loop hold-up.* Liquid in the stack channels, tubing, pumps and probe cells is part of each circuit but not of the tank. If the samples are taken from the tank, the hold-up dilutes the measured concentration by $V_0/(V_0 + V_h)$. The experimental average current efficiencies over 0–45 min, $CE = F\,\Delta C\, V_0 / (N_{Tr}\, i\, A\, t)$ from Table A1, are 0.41 (acid) and 0.54 (base); the updated model ($\xi = 15$, no hold-up) gives 0.53 and 0.69. Both ratios are 0.77, i.e. the same dilution of both 1 L product tanks, which a hold-up of $V_h \approx 0.3$ L gives ($1/1.3 = 0.77$). A loss mechanism would not normally act equally on both. The spacer void volume alone is $N_{Tr}\,\delta\,\epsilon_{sp}\,A = 0.07$ L per circuit over the active area and about 0.2 L over the full 580 cm² membrane, before the manifolds and tubing, so 0.3 L is plausible. The hold-up volume of the bench system is reported in the setup paper (Lugo et al. 2025, *Desalination* 615, 119290), which is not in the Zotero library; it should be checked there.

With a hold-up, the same tank concentrations need less leakage, so $\xi$ was refitted (fine grid, $\varepsilon_r = 45$, $f = 0.10$, 30 V limit):

| $\xi$, $V_h$ | Acid / base MARD | $V_{applied}$ MAD | $V_{cell}$ MAD | Acid 45 / 90 / 135 / 180 | Base 45 / 90 / 135 / 180 | ΔV salt / acid / base (L) | $T_{180}$ (°C) |
|---|---|---|---|---|---|---|---|
| Experiment | | | | 706 / 1242 / 1514 / 1772 | 933 / 1529 / 1860 / 1949 | −0.52 / −0.02 / +0.60 | |
| 15, 0 | 11 % / 11 % | 0.23 V | 1.43 V | 898 / 1245 / 1448 / 1585 | 1171 / 1684 / 1921 / 2026 | −0.72 / +0.17 / +0.54 | 31.2 |
| 10, 0.3 L | 8 % / 3 % | 0.13 V | 1.10 V | 827 / 1210 / 1444 / 1608 | 991 / 1518 / 1797 / 1949 | −0.89 / +0.30 / +0.59 | 30.1 |
| 10, 0.4 L | 9 % / 3 % | 0.20 V | 1.05 V | | | −0.92 / +0.32 / +0.60 | 29.8 |
| **8, 0.3 L** | **7 % / 3 %** | **0.20 V** | 1.08 V | 854 / 1263 / 1512 / 1687 | 1000 / 1541 / 1829 / 1985 | −0.94 / +0.34 / +0.61 | 30.2 |

**Adopted calibration of the updated model** (revised in Section 3.3: the heat fraction should be 0.25): $\varepsilon_r = 45$ (AEM/CEM), $\xi_{\mathrm{H^+}} = 8$, $f = 0.10$, $V_h = 0.3$ L, 30 V supply limit:

```bash
python lugo_batch.py --model updated --leak 8 --heat-fraction 0.10 --holdup 0.3 --v-max 30
```

$V_{applied}$ is then 17.9 V at 15 min and 16.8 / 15.9 / 15.4 / 15.0 V at 45 / 90 / 135 / 180 min (experiment 16.4 / 15.8 / 15.3 / 14.9). The figures `analysis/lugo_bmed_validation/results/updated_fig2_concentrations.png` and `updated_fig3_voltages_resistances.png` show this run against the replica and the first pass.

**What is still open:**

- The acid at 45 min is still 21 % above the experiment (base 7 %). From 90 min on the acid is within 5 % (−5 % at 180 min) and the base within 2 %.
- $V_{cell}$ falls from 9.0 V at 45 min to 6.8 V at 180 min, while the experiment stays flat at 8.7 V. $V_{applied}$ matches only because $V_m$ rises from 3.8 to 4.2 V. The split between $V_{cell}$ and $V_m$ in Lugo's Fig 3a depends on how Lugo defines them, which the paper doesn't fully state, so this gap may be one of definition.
- The volume changes get worse with the hold-up and the lower $\xi$ (salt −0.94 L against −0.52 L measured; acid +0.34 L against −0.02 L). Less HCl leaks back with its hydration water. The hydration numbers (Culcasi 2020, Na⁺ 6, Cl⁻ 8) were kept from the replica and are the natural next parameter for the volumes.

### 3.3 Check against the setup paper (Lugo et al. 2025)

The setup paper (Lugo et al. 2025, *Desalination* 615, 119290, with its SI, now in the Zotero library) reports the bench system used for these experiments. Three points bear on the calibration of Section 3.2:

1. **The liquid does heat to about 35–40 °C.** SI Figs D1–D2 give the acid and base tank temperatures for six runs at 400–600 A m⁻². At 600 A m⁻² with 5 triplets they rise by 15–18 °C in 180 min, to 35.6–41.2 °C; the text gives "~23 °C to ~39 °C". None of the six runs matches the Lugo 2026 conditions exactly (3.76 M NaCl, 11.7 cm s⁻¹); the closest are 3.0 M NaCl at 10 and 16 cm s⁻¹ (+15 and +18 °C). So $f = 0.10$ (24 → 30 °C) is too cool, and $f \approx 0.20$–0.25 is consistent with the measurements. With $\xi = 8$ and 0.3 L hold-up:

   | $f$ | $T_{180}$ (°C) | Acid / base MARD | $V_{applied}$ MAD | $V_{applied}$ 45 → 180 min |
   |---|---|---|---|---|
   | 0.10 | 30.2 | 7 % / 3 % | 0.20 V | 16.8 → 15.0 |
   | 0.20 | 35.5 | 7 % / 3 % | 0.38 V | 16.5 → 14.4 |
   | 0.25 | 38.0 | 7 % / 3 % | 0.58 V | 16.3 → 14.1 |

   The concentrations are insensitive to $f$; only the voltage changes. The low $f$ of Section 3.2 was therefore compensating a voltage error elsewhere, not describing the heat balance. $f = 0.25$ should be used.

2. **The measured $V_{cell}$ is not Lugo's model $V_{cell}$.** It is measured with platinum wires placed between each electrode-rinse spacer and the adjacent end CEM (Lugo 2025 §3.3). It therefore spans all triplets and both end CEMs, ohmic drops *and* membrane potentials (including the BPM water-splitting potential), and excludes only the electrode compartments. The model's $V_{cell} = R_{cell} i + V_t$ instead includes the ERS ohmic drop and excludes $V_m$. In model terms the measured quantity is $V_{cell} - V_t - 2R_{ERS}\,i + V_m$, which for the $f = 0.10$ run is 12.2 V at 45 min and 10.4 V at 180 min, against the measured 8.8 and 8.7 V. Conversely, the measured $V_{applied} - V_{cell}$ (electrodes and rinse compartments) is 7.6 V falling to 6.2 V, while the model puts only about 4.6 V there ($V_{el} = 4$ V plus the ERS). So the model's $V_{applied}$ agrees with the experiment for the wrong reason: the triplets take about 2–3.5 V too much and the electrode compartments about 2–3 V too little. Lugo 2025 states that the cell voltage excludes the membrane potentials; with this wire placement it can't exclude the BPM potential.
3. **No loop hold-up volume is given.** Tanks of 2 / 1 / 1 L (rinse 2.5 L), 40 mL titration samples, data every 45 min. The tank volumes at $t = 0$ in SI Fig C1–C2 are 1.0–1.26 L for nominal 1 L tanks. The 0.3 L hold-up of Section 3.2 is neither confirmed nor ruled out.

Consequences for the next calibration: set $f = 0.25$, compare the model to the measured $V_{cell}$ through the wire-to-wire quantity above, and treat the electrode-compartment voltage (now $V_{el} = 4$ V) as the term that has to absorb $V_{applied} - V_{cell}$ (6–7.6 V measured). The triplet voltage is then too high, which points at the IEM and BPM resistances (e.g. $\varepsilon_r$, the BPM transition thickness calibrated to Lugo Fig 3b) rather than at the heat balance.

### 3.4 Remaining simplifications

- Concentration polarization enters only through the DBL resistance. The Donnan equilibria use bulk, not membrane-surface, concentrations.
- Ideal solutions: activity coefficients = 1, osmotic coefficient φ = 1, and the McCleskey conductivity over-predicts concentrated NaCl by about 30 %.
- Constant field inside the membranes; one water uptake and fixed charge per membrane, independent of the external concentration.
- $\xi_{\mathrm{H^+}}$ is still an empirical multiplier on the AEM H⁺ diffusivity. A mechanistic proton-leakage model (e.g. Grotthuss transport or concentration-dependent uptake of HCl) would replace it.
- BPM salt leakage from the Strathmann limiting current, unchanged.
- $V_t$ is a lumped term; heat loss is treated as a flowsheet matter (the batch heat fraction $f$).
