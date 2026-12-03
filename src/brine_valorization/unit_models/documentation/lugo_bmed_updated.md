# `lugo_bmed_updated`: electroneutral BMED model

`LugoBMEDUpdated` (`unit_models/lugo_bmed_updated.py`) is the physically consistent version of the Lugo et al. (2026) replica, `LugoBMED`. It changes only the parts of the formulation that create or destroy charge or ions. Everything else stays as in the replica: properties, BPM, DBL, temperature dependence, parameter values and calibrations. Tests are in `tests/test_lugo_bmed_updated.py`.

Related documents: `lugo_bmed_equations.md` (equations and decisions), `lugo_bmed_documentation.md` (replica code map and the electroneutrality analysis, Section 9), `lugo_bmed_validation.md` (replica validation).

---

## 1. What changed

| | Replica (`LugoBMED`) | Updated (`LugoBMEDUpdated`) |
|---|---|---|
| IEM ion flux | Diffusion + $t_j i/(z_jF)$, uncoupled (P-L7), migration seen per channel face (D19) | Nernst–Planck with a constant internal field (Goldman), one field per membrane |
| Current through an IEM | Migration carries $i$; diffusion adds an unbalanced current | $F\sum_j z_j J_j = i$ is a constraint |
| Ion conservation across an IEM | No (`channel_face`) | Yes: one flux per ion per membrane |
| Channel electroneutrality | Drifts (tanks reach +759 / −442 mol m⁻³ net charge) | Kept: $\le 10^{-11}$ mol m⁻³ over the batch |
| Donnan | L3 with the counter-ion sum, split by bulk share (D3) | Ideal 1:1 Donnan from $C_{ct}C_{co}$, exact for the four monovalent ions |
| IEM voltage | $R_m i$ (Ledingham Eq 23) + $(2\alpha-1)(RT/F)\ln(C_2/C_1)$ | Donnan potentials + internal drop $(RT/F)\psi$ |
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

The terms are grouped like Lugo's L11, so that the outputs compare directly:

- $V_m = N_{Tr}\big(\sum_{IEM} V_{Donnan} + E_{BPM}\big)$ (`voltage_membrane`)
- $V_{cell} = R_{cell}\,i + N_{Tr}\sum_{IEM}(RT/F)\psi + V_t$ (`voltage_cell`). Here $R_{cell}$ is L9 without $R_{AEM}$ and $R_{CEM}$ (BPM, solutions, DBLs, end membranes, ERS).
- $V_{applied} = V_{cell} + V_m + V_{el}$

`resistance_membrane[t,x,m]` $= (RT/F)\psi/i$ is reported as the effective IEM resistance. It includes the internal diffusion potential.

### 2.4 Unchanged

Mackie–Meares diffusivities with $\xi_{\mathrm{H^+}}$ on H⁺ in the AEM, solution properties, the BPM model (Strathmann limiting current, Ledingham resistance plus transition layer, $E_{BPM}$ from ΔpH, water splitting $(1-t_{salt})i/F$), recombination, DBL resistances, temperature dependence, and the parameter values, including $\varepsilon_r = 45$ (AEM/CEM) and $2l = 6.7$ nm. $V_t = 0.3$ V is still an unexplained additive term carried over from Lugo (D10), kept so that the results stay comparable.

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
3. **Remaining concentration error is early.** At 45 min the acid is 30 % and the base 29 % above the experiment. From 90 min on the acid is within 6 % up to 135 min and 13 % low at 180 min. The base is 10 % high at 90 min and within 2 % after that. Lugo's acid shows the same early excess (+43 %). The experimental curves rise more slowly in the first 45 min than any of the models. The cause is not identified. Candidates are start-up conditions (stack and tubing hold-up, current ramp) and an early loss that doesn't scale with the product concentration.
4. **The voltage is now about 1 V low late in the run.** The effective IEM resistances fall faster than in the replica (R_AEM 2.5 → 0.45 × 10⁻⁴ Ω m²), because leaking H⁺ makes the AEM more conductive. The heat fraction $f$ and $\varepsilon_r$ were calibrated on the replica and were deliberately not re-tuned. Both raise the late-time voltage: a lower $f$ gives a cooler liquid, and a lower $\varepsilon_r$ gives higher IEM resistances. The experimental $V_{cell}$ (flat at 8.7 V) remains unexplained by all three models.

### 3.2 Remaining simplifications

- Concentration polarization enters only through the DBL resistance. The Donnan equilibria use bulk, not membrane-surface, concentrations.
- Ideal solutions: activity coefficients = 1, osmotic coefficient φ = 1, and the McCleskey conductivity over-predicts concentrated NaCl (D6).
- Constant field inside the membranes; one water uptake and fixed charge per membrane, independent of the external concentration.
- $\xi_{\mathrm{H^+}}$ is still an empirical multiplier on the AEM H⁺ diffusivity. A mechanistic proton-leakage model (e.g. Grotthuss transport or concentration-dependent uptake of HCl) would replace it.
- BPM salt leakage from the Strathmann limiting current, unchanged.
- $V_t$ is a lumped term; heat loss is treated as a flowsheet matter (the batch heat fraction $f$).
