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
| Donnan | Lugo Eq 3 on the counter-ion sum, split by bulk share (Eqs 5.11–5.12) | Donnan–Manning (Kitto & Kamcev 2022) with Pitzer solution activities; ideal 1:1 Donnan as an option |
| Co-ion diffusivity in the AEM/CEM | Counter-ion factor $\exp(-Oz^2)$ (Eq 5.6) | Manning–Meares (Kamcev et al. 2018 Eq 17); $\exp(-Oz^2)$ as an option |
| H⁺ leakage factor $\xi_{\mathrm{H^+}}$ | Fitted (Lugo: 20) | 1: leakage predicted (Section 3.7) |
| IEM voltage | $R_m i$ (Eq 5.40) + $(2\alpha-1)(RT/F)\ln(C_2/C_1)$ (Eq 5.53) | Donnan potentials + internal drop $(RT/F)\psi$ |
| Permselectivity $\alpha$ | Input | Not used: selectivity follows from Donnan and the fluxes |
| BPM salt leakage | Option `culcasi`: different Na⁺/Cl⁻ per layer | One flux per ion (`selectivity` or `fixed` split) |
| Replica switches | `transport_number_basis`, `iem_transport_ions`, `bpm_limiting_current`, `culcasi` | Removed |

---

## 2. Equations

### 2.1 Donnan equilibrium

Two forms are available. The default is **Donnan–Manning** (`has_nonideal_donnan=True`); ideal Donnan is kept as the option `has_nonideal_donnan=False`. All four ions are monovalent.

**Donnan–Manning (default).** The co-ion ratio $r = C^m_{co}/X$ at each face solves the non-ideal Donnan condition (Kitto & Kamcev 2022, Eq 16) with Manning's membrane activity coefficients for a 1:1 electrolyte and $\xi_M \ge 1$ (Eqs 17, 19, 20, written with $X/C^m_{co} = 1/r$):

$$
f_u = \frac{1/\xi_M + r}{1 + r}, \qquad
\ln\gamma^m_{ct} = \ln f_u - \frac{1}{2(1 + 2\xi_M r)}, \qquad
\ln\gamma^m_{co} = -\frac{1}{2(1 + 2\xi_M r)}
$$

Multiplying out $\gamma^m_{ct}\gamma^m_{co}C^m_{ct}C^m_{co} = a_{ct}a_{co}$, with $C^m_{ct} = X(1+r)$ and $C^m_{co} = Xr$, gives the equation the model solves, in log form:

$$
\ln r + \ln\!\left(\frac{1}{\xi_M} + r\right) - \frac{1}{1 + 2\xi_M r} = \ln\frac{a_{ct}\,a_{co}}{X^2},
\qquad a_{ct} = \sum_{ct} \gamma_k C_k,\quad a_{co} = \sum_{co} \gamma_k C_k
$$

The membrane concentrations follow from electroneutrality, split among the ions of each sign in proportion to their solution activities:

$$
C^m_j = X(1 + r)\,\frac{\gamma_j C_j}{a_{ct}} \ \ (\text{counter-ions}), \qquad
C^m_j = X r\,\frac{\gamma_j C_j}{a_{co}} \ \ (\text{co-ions})
$$

- $\xi_M = 2$ for all monopolar and BPM layers (`manning_parameter`, fixed). This is the "rough first approximation for commercial IEMs" of Kitto & Kamcev (2022); Kamcev et al. (2018, Table 2) fitted 1.8–2.5 for three commercial membranes. It is not fitted here.
- $\gamma_k$ are Pitzer single-ion activity coefficients of the channel solution (Harvie–Møller–Weare form), computed by `pitzer.py` from the channel molalities and temperature. The parameters are those of PHREEQC `pitzer.dat` (Appelo, Parkhurst & Post 2014; NaCl from Appelo 2015), as used by Reaktoro, and agree with Reaktoro to within 0.4 % (`tests/test_lugo_bmed_options.py`). They are variables, `ln_gamma_solution[t,x,ch,j]`, set by `eq_ln_gamma_solution`; written as an Expression, the Pitzer tree makes the model about 20× larger.
- The Donnan potential uses the counter-ion concentration partition, $\ln\lambda = \ln[X(1+r)/C_{ct}]$ (`donnan_log_partition`). Its activity form is step 3 of Section 3.6.

**Ideal Donnan (option).** With bulk counter-ion and co-ion sums $C_{ct}$ and $C_{co}$:

$$
\lambda = \frac{X + \sqrt{X^2 + 4 C_{ct} C_{co}}}{2 C_{ct}}, \qquad
C^m_j = C_j\,\lambda \ \ (\text{counter-ions}), \qquad
C^m_j = C_j/\lambda \ \ (\text{co-ions})
$$

All counter-ions share one partition coefficient, so splitting in proportion to the bulk is exact. Membrane electroneutrality, $\sum C^m_{ct} - \sum C^m_{co} = X$, holds by construction. With a neutral bulk, $C_{ct} = C_{co}$, and it reduces to Lugo Eq 3. It is not a limit of the Donnan–Manning equation ($\xi_M \to \infty$ gives $r^2$, not $r(1+r)$), so the initialization reaches it through the continuation parameter of Section 2.5 instead.

In both forms the Donnan potential at a face is $\phi_m - \phi_b = -(RT/F)\ln\lambda_c$, with $\lambda_c = \lambda$ for the CEM and $1/\lambda$ for the AEM.

Code: `donnan_log_coion_ratio[t,x,m,ch]` ($\ln r$), `eq_donnan_manning`, `conc_membrane[t,x,m,ch,j]`, `donnan_log_partition[t,x,m,ch]` ($\ln\lambda$).

### 2.1a Membrane diffusivities

Mackie–Meares tortuosity as in the replica (Eqs 5.6–5.7), $\tau = [\phi_w/(2-\phi_w)]^2$. `membrane_diffusivity_model` applies one electrostatic theory to every ion in every membrane phase, the AEM, the CEM and both BPM layers:

- `kamcev` (default): Manning–Meares, Kamcev et al. (2018) Eqs 16–17. Co-ions: $D^m_j = D_j f_T\,\tau E$, with $E = 1 - A(1;\,X/\xi_M)/3$ and
  $$A = \sum_{(m_1,m_2)\neq(0,0)}\left[\pi(m_1^2+m_2^2) + 1 + 2\xi_M r\right]^{-2}.$$
  Counter-ions: the uncondensed fraction $f_u = (1/\xi_M + r)/(1 + r)$ moves like a co-ion and the condensed fraction with $\alpha D_j/3$, so $D^m_j = D_j f_T[f_u \tau E + (1-f_u)\alpha/3]$. $A$ and $f_u$ are evaluated at the mean $r$ of the two faces of the AEM or CEM, and at the channel face of a BPM layer (15 lattice shells summed exactly plus a tail term, `_manning_A`). $\alpha$ = 0 by default (Section 3.10).
- `lugo`: $D^m_j = D_j f_T\,\tau\,\exp(-O z_j^2)$ (Fan et al. 2022, Eq 3a) for all ions, as in the replica.

$\varepsilon_r$ (and so $O$) enters only the `lugo` option. An earlier default used Manning–Meares for the co-ions and $\exp(-O z_j^2)$ for the counter-ions of the same membrane (Sections 3.7–3.9). That mixes two theories inside one membrane and was removed (Section 3.10).

$\xi_{\mathrm{H^+}}$ (`h_leakage_factor`) still multiplies $D^m_{\mathrm{H^+}}$ in the AEM; its default is 1.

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

The experiment measures its cell voltage with wires between each electrode-rinse spacer and the adjacent end CEM (Lugo et al. 2025, §3.3). The model quantity that corresponds to it, the voltage across all triplets and both end CEMs, ohmic drops and membrane potentials together, is

$$
V_{stack} = V_{cell} - V_t - 2R_{ERS}\,i + V_m, \qquad V_{applied} = V_{stack} + 2R_{ERS}\,i + V_t + V_{el}
$$

(`voltage_stack`, `voltage_stack_x`). The electrode-rinse channel holds two stacked spacers (Lugo 2025), so $R_{ERS} = \beta\,\delta_{ERS}/(\kappa_{ERS} f_{ERS})$ with $\delta_{ERS} = 2\delta$ (`ers_spacer_thickness`, `resistance_ers`); the replica uses $\delta$.

`resistance_membrane[t,x,m]` $= (RT/F)\psi/i$ is reported as the effective IEM resistance. It includes the internal diffusion potential.

### 2.4 Unchanged

Membrane structure (Eqs 5.1–5.5), solution properties (Eqs 5.8–5.10), temperature factors (Eqs 5.3–5.5), osmotic permeability and water fluxes (Eqs 5.19–5.20, with the single-valued ion flux), the BPM model (Strathmann limiting current, salt leakage and water splitting, Eqs 5.21–5.29, without the `culcasi` split), channel balances and recombination (Eqs 5.30–5.36), the BPM, solution, end-membrane, ERS and DBL resistances (Eqs 5.41–5.50; the DBL uses the counter-ion current share of the Goldman flux as $t^{mem}_{ct}$), $E_{BPM}$ (Eq 5.54), and the remaining parameter values. Parameters recalibrated in Section 3.4 and now the defaults: $\varepsilon_r$ = 47 / 57 / 60 (AEM / CEM / BPM layers), $2l$ = 4.5 nm, $V_{el}$ = 6.3 V (Section 3.8), $V_t$ = 0 (Lugo's 0.3 V can be restored for comparison), $\delta_{ERS} = 2\delta$.

### 2.5 Degrees of freedom and initialization

The new `membrane_field` variables are matched one-to-one by `eq_membrane_current`, so the inputs are the same as the replica's (minus permselectivity). `initialize_build` sets $\psi$ from the ohmic estimate $i\ell F/(RT\bar\kappa)$ before the two-stage solve. The batch start, with nearly ion-free acid and base, solves directly. With Donnan–Manning the direct solve fails from that start, so `initialize_build` solves both stages with ideal Donnan and ideal activities (`ln_gamma_solution` fixed at 0, continuation parameter `donnan_manning_homotopy` $\lambda = 0$, which turns `eq_donnan_manning` into $\ln r + \ln(1+r) = \ln(C_{ct}C_{co}/X^2)$). It then steps $\lambda$ to 1, halving the step after a failed solve, and finally switches on the Pitzer activities (Section 3.7).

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

**Calibration adopted at this stage** (superseded by Section 3.4): $\varepsilon_r = 45$ (AEM/CEM), $\xi_{\mathrm{H^+}} = 8$, $f = 0.10$, $V_h = 0.3$ L, 30 V supply limit:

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

### 3.4 Calibration against the stack voltage between the end CEMs (current)

Following Section 3.3, the voltage is now calibrated in two separate parts: the stack between the end CEMs ($V_{stack}$, against the measured $V_{cell}$) and the electrode compartments ($V_{el}$, against the measured $V_{applied} - V_{cell}$). The heat fraction is $f = 0.25$, consistent with the measured tank temperatures, and $V_t = 0$, since Lugo's additive 0.3 V has no place in this split.

1. **IEM permittivities from the manufacturer resistances.** Lugo 2025 Table 1 gives the resistances of the AEM and CEM in 0.1 N NaCl: 5.1 and 7.5 Ω cm². Evaluating the model's own equations for that test (ideal Donnan in 0.1 M NaCl on both faces, Mackie–Meares diffusivities at 25 °C, Nernst–Einstein conductivity) and solving for $\varepsilon_r$ gives **47 for the AEM and 57 for the CEM** (previously 45 and 45, tuned to Lugo's model Fig 3b). This is an independent calibration: it uses no batch data. The BPM layers keep $\varepsilon_r = 60$. Table 1's BPM value, 3.2 Ω cm², is the average of the two layer membranes, and the layer pair gives 5.4 Ω cm² against about 6.4 for the sum. The CEM change lowers the CEM resistance by about 35 % and leaves the concentrations unchanged (the acid leakage is set by $\xi$ in the AEM).
2. **BPM transition thickness from $V_{stack}$.** With the layer resistances fixed by $\varepsilon_r$, the transition layer is the only adjustable part of $R_{BPM}$: about $1.8\times10^{-4}$ Ω m² per nm against $1.3\times10^{-4}$ for both layers. Coarse grid, $\xi = 8$, 0.3 L hold-up, 30 V limit:

   | $\varepsilon_r$ AEM / CEM | $2l$ (nm) | $V_{stack}$ 45 → 180 min (V) | $V_{stack}$ MAD vs measured $V_{cell}$ |
   |---|---|---|---|
   | 45 / 45 | 6.7 | 11.6 → 9.5 | 1.66 V |
   | 45 / 45 | 2.7 | 9.7 → 8.0 | 0.50 V |
   | 45 / 45 | 0 | 8.4 → 7.0 | 1.15 V |
   | 47 / 57 | 2.7 | 8.7 → 7.5 | 0.67 V |
   | 47 / 57 | 3.5 | 9.1 → 7.8 | 0.48 V |
   | 47 / 57 | **4.5** | 9.6 → 8.2 | **0.39 V** |
   | 47 / 57 | 5.0 (fine grid) | 9.9 → 8.4 | 0.48 V |

   $2l = 4.5$ nm is adopted, between Strathmann's 2.7 nm estimate and the 6.7 nm needed to reproduce Lugo's model $R_{BPM}$. $R_{BPM}$ is then $9.3\times10^{-4}$ Ω m² at 15 min (Lugo's model: $1.35\times10^{-3}$).
3. **Electrode voltage.** The electrode compartments must take up $V_{applied,exp} - (V_{stack} + 2R_{ERS} i)$. For this calibration that is 6.16, 6.31, 6.24 and 6.12 V at 45, 90, 135 and 180 min: constant to within 0.1 V, as electrode reactions at constant current should be. **$V_{el} = 6.2$ V** (Lugo assumes 4.0 V). The measured $V_{applied} - V_{cell}$ falls from 7.6 to 6.2 V only because the measured $V_{cell}$ stays flat while the model's $V_{stack}$ falls.

**Calibration of the updated model** (now its defaults, except $\xi$ and the harness options):

| Parameter | Value | Basis |
|---|---|---|
| $\varepsilon_r$ AEM / CEM / BPM layers | 47 / 57 / 60 | Manufacturer resistances in 0.1 N NaCl (Lugo 2025 Table 1); Fan et al. 2022 for the layers |
| BPM transition thickness $2l$ | 4.5 nm | Measured $V_{cell}$ (as $V_{stack}$) |
| Electrode voltage $V_{el}$, thermal voltage $V_t$ | 6.2 V (6.3 V with the activity potentials of Section 3.8, now the default), 0 | Measured $V_{applied} - V_{stack}$ |
| ERS thickness $\delta_{ERS}$ | $2\delta$ = 1.52 mm | Two stacked spacers (Lugo 2025) |
| $\xi_{\mathrm{H^+}}$ | 8 | Tank concentrations (Section 3.2) |
| Heat fraction $f$ | 0.25 | Measured tank temperatures (Section 3.3) |
| Loop hold-up | 0.3 L | Early current efficiencies (Section 3.2); not reported in Lugo 2025 |
| Supply limit | 30 V | Lugo 2025 §3.3 |

```bash
python lugo_batch.py --model updated --leak 8 --heat-fraction 0.25 --holdup 0.3 --v-max 30
```

Results (fine grid; `analysis/lugo_bmed_validation/results/updated_fig2_concentrations.png`, `updated_fig3_voltages_resistances.png`):

| | 45 | 90 | 135 | 180 min | Error vs experiment |
|---|---|---|---|---|---|
| Acid H⁺ (mol m⁻³), model / exp. | 855 / 706 | 1259 / 1242 | 1501 / 1514 | 1664 / 1772 | MARD 7 % |
| Base OH⁻ (mol m⁻³), model / exp. | 1001 / 933 | 1538 / 1529 | 1817 / 1860 | 1961 / 1949 | MARD 3 % |
| $V_{applied}$ (V), model / exp. | 16.5 / 16.4 | 15.7 / 15.8 | 15.3 / 15.3 | 15.0 / 14.9 | MAD 0.06 V |
| $V_{stack}$ / measured $V_{cell}$ (V) | 9.6 / 8.8 | 8.9 / 8.7 | 8.5 / 8.6 | 8.3 / 8.7 | MAD 0.40 V |
| Liquid $T$ (°C) | 28.1 | 30.8 | 33.2 | 35.4 | Measured (Lugo 2025, comparable runs) 35.6–41.2 at 180 min |

Remaining gaps:

- $V_{stack}$ falls by 1.4 V between 45 and 180 min while the measured $V_{cell}$ stays flat; the gap is within the measurement error bars (±0.7–1.0 V) except at 180 min. In the model the fall comes mostly from the CEM (−0.76 V over five triplets, as the base becomes conductive), the BPM (−0.38 V, warming) and the AEM (−0.35 V), partly offset by the rising $V_m$ (+0.45 V).
- The acid is 21 % high at 45 min, and the volume changes are as in Section 3.2.
- The late-time rates are off in opposite directions: in the last 45 min the base gains 144 mol m⁻³ against 89 measured, and the acid 163 against 259 measured. The model's acid plateaus too early and its base too late.

### 3.5 Remaining simplifications

- Concentration polarization enters only through the DBL resistance. The Donnan equilibria use bulk, not membrane-surface, concentrations.
- Ideal solutions: activity coefficients = 1, osmotic coefficient φ = 1, and the McCleskey conductivity over-predicts concentrated NaCl by about 30 %.
- Constant field inside the membranes; one water uptake and fixed charge per membrane, independent of the external concentration.
- $\xi_{\mathrm{H^+}}$ is still an empirical multiplier on the AEM H⁺ diffusivity; Section 3.6 (b) outlines a mechanistic replacement.
- BPM salt leakage from the Strathmann limiting current, unchanged.
- $V_t$ is a lumped term; heat loss is treated as a flowsheet matter (the batch heat fraction $f$).

### 3.6 Assessment of further improvements

This compares the model with the NMSU BPED model (`Biploar_and_Electrodialysis_1D_nmsu.py`) and with the collaborator's reference review (`claude_docs/bmed_model_reference.pdf`). The review is unreviewed, so it was used only for leads. Every equation and value below is checked against a published source or computed here. The numbers come from short stand-alone evaluations of the quoted equations.

#### (a) BPM water splitting: second Wien effect + catalyst (NMSU)

The NMSU model (WaterTAP BPED) solves the junction potential drop $U$ from

$$i = i_{lim}^{BPM} + F\,k_2^0\,c_w\,W(E^*)\left(\frac{X^{cat}_{CEL}}{K_a}+\frac{X^{cat}_{AEL}}{K_b}\right)\lambda,
\qquad E^* = \frac{0.0936}{T^2\varepsilon_r}\sqrt{\frac{F X U}{\varepsilon_0\varepsilon_r}},\qquad
\lambda=\sqrt{\frac{U\varepsilon_0\varepsilon_r}{F X}},$$

where $W(E^*)=\sum_n 2^n E^{*n}/(n!(n+1)!)$ is the Onsager series. The Onsager series and the $b = 0.0964\,|\nabla\Phi|/(\varepsilon T^2)$ field parameter also appear in Ledingham et al. (2024, *Chem. Eng. J.* 497, 154895, Eqs 4–6).

At 600 A m⁻², with the NMSU parameters ($X = 5000$ mol m⁻³, $\varepsilon_r = 30$, $k_2^0 = 2\times10^{-6}$ s⁻¹, $X^{cat} = 5000$ mol m⁻³, $K_a = 10$, $K_b = 5\times10^4$ mol m⁻³), $U = 0.54$ V. Our calibrated transition layer ($2l = 4.5$ nm, $R_{tr} = 8.2\times10^{-4}\ \Omega$ m²) gives 0.49 V. The two agree in magnitude.

The Wien model does not remove the tuning, however. It replaces one fitted length with five constants that are not reported for the Lugo membranes ($k_2^0$, two catalyst loadings, $K_a$, $K_b$), and its result depends steeply on a sixth, $\varepsilon_r$:

| change from NMSU defaults | $U$ at 600 A m⁻² (V) |
|---|---|
| none | 0.54 |
| $k_2^0$ ×10 / ÷10 | 0.31 / 0.90 |
| $\varepsilon_r$ = 15 / 60 | 0.09 / 3.11 |
| $X$ = 1500 mol m⁻³ | 1.36 |
| $K_a$ = 1000 mol m⁻³ | 1.40 |

Ledingham (2024, Eq 15, after Chen et al.) uses the other common closure, $i = G_0 e^{-E_{bp}/RT}\eta_{bp}$. With their quoted $G_0\approx10^{10}$ S m⁻² and $E_{bp}$ = 25–30 kJ mol⁻¹ it gives $\eta_{bp}$ = 1–11 mV at 600 A m⁻². That is far below the ~0.5 V the Lugo data need. The extra BPM voltage is therefore not well explained by catalysed splitting kinetics at their quoted values.

**Recommendation.** At the single current density of the Lugo batch (600 A m⁻²), a linear transition resistance and the Wien law are interchangeable fits. Add the Wien/catalyst closure as an optional `bpm_water_splitting_model` only when the model is run at varying current or at constant voltage, where the nonlinear $i$–$U$ shape matters. It should then be fitted to a measured BPM $i$–$V$ curve, not to the batch.

#### (b) H⁺ leakage through the AEM without $\xi_{\mathrm{H^+}}$

The review (Section 4.3) attributes the missing AEM proton flux to Grotthuss hopping that Mackie–Meares does not capture. That argument does not hold as stated. Mackie–Meares scales the bulk $D_{H^+} = 9.31\times10^{-9}$ m² s⁻¹, which already includes the Grotthuss contribution in water, and proton hopping is usually suppressed, not enhanced, at membrane water contents.

Two mechanistic effects that the model omits each raise the AEM H⁺ flux, and neither needs a fitted multiplier.

1. **Non-ideal Donnan sorption of HCl.** The Donnan condition is $c^m_{H}c^m_{Cl}\,\gamma^{m\,2}_\pm = c_{HCl}^2\gamma^{s\,2}_\pm$.
   - In the solution: HCl's $\gamma_\pm$ rises with concentration. Pitzer (β⁰ = 0.1775, β¹ = 0.2945, $C^\phi$ = 0.0008) gives 0.79, 0.86 and 0.93 at 0.86, 1.28 and 1.66 M. The NaCl value at 1 m, 0.656, matches the tabulated 0.657.
   - In the membrane: Manning counter-ion condensation gives low activity coefficients. In the $c_{co}\ll X$ limit, $\gamma^{m\,2}_\pm\to e^{-1}/\xi_M$, with a Manning parameter $\xi_M \approx$ 1.5–3 for commercial IEMs (Kamcev et al.; Kitto & Kamcev 2022 review).
   - With $X_{AEM}$ = 4850 mol m⁻³ and the acid at 0.86–1.66 M, the H⁺ concentration in the AEM rises **2.5–5×** over ideal Donnan, increasing with the acid concentration.
2. **Co-ion mobility.** The electrostatic factor $\exp(-Az^2)$ of Fan et al. (2022, *ACS ES&T Eng.* 2, 1274, Eq 3a) was derived and validated for *counter-ions*. The model applies it to every ion, including the H⁺ co-ion in the AEM, where $\exp(-O)$ = 0.44. Manning–Meares theory treats co-ion diffusion separately; Kamcev et al. (2018, *Macromolecules* 51, 5519) report that it predicts co-ion diffusivities with no adjustable parameter. Dropping the counter-ion penalty for co-ions alone raises the H⁺ mobility in the AEM **2.3×**.

Together these give roughly 6–11×, which brackets the calibrated $\xi_{\mathrm{H^+}} = 8$. So the leakage can plausibly be predicted from $X$, $\varepsilon_r$, $\xi_M$ and Pitzer coefficients. Of these, $\xi_M$ is the only new input, and it can be estimated from the polymer's charge spacing.

The concentration dependence is not settled, though. The non-ideal Donnan factor grows with the acid concentration. The present misfit runs the other way: the acid is too high early (largely the hold-up) and gains too little late (163 vs 259 mol m⁻³ in the last 45 min), so late-time leakage is already too high. A full run is needed to see whether the mechanistic version improves the late rates or only replaces $\xi$. A likely partner is concentration-dependent deswelling (Kozmai et al., cited by Ledingham 2024 as the way to add it). Deswelling raises $X$ in the 3.7 M salt-side environment and lowers co-ion uptake.

*Sources still to add to Zotero before implementing:* Kamcev, Paul & Freeman (2015, *Macromolecules* 48, 8011, doi:10.1021/acs.macromol.5b01654) for the Manning activity coefficients; Kamcev et al. (2018, *Macromolecules* 51, 5519) for Manning–Meares diffusion; Kitto & Kamcev (2022, *J. Polym. Sci.*, doi:10.1002/pol.20210810); Pitzer & Mayorga (1973, *J. Phys. Chem.* 77, 2300) for the HCl/NaCl coefficients. The Manning formula above is the limiting form only, quoted from memory. The full expression must be checked against Kamcev 2015 before it goes into code.

#### (c) Other improvements found

| Item | Now | Proposed | Expected effect |
|---|---|---|---|
| $K_w(T)$ | fixed 10⁻¹⁴ M² | standard $pK_w(T)$ (13.99 at 25 °C, 13.68 at 35 °C) | $R_{tr}\propto K_w^{-1/2}$ falls about 30 % over the 24→35 °C batch, and $E_{BPM}$ shifts by tens of mV. It strengthens the $V_{stack}$ decline, so it should go in before the decline is attributed elsewhere. |
| Activities in $E_m$, $E_{BPM}$ and Donnan | concentrations | Pitzer $\gamma_\pm$ (same coefficients as (b)) | tens of mV per membrane; consistent with (b) |
| Solution conductivity | McCleskey, ~30 % high for concentrated NaCl | Pitzer/Onsager–Fuoss or Laliberté-type fit to measured κ | about 0.1 V on $V_{stack}$ in the 3.7 M salt channel |
| Electro-osmotic water | solution hydration numbers 6/8/1/1 (Culcasi 2020) | water transport number per membrane, concentration-dependent | the salt-volume loss is 0.94 L in the model vs 0.52 L measured, so it is over-predicted |
| Donnan at the surface | bulk concentrations | DBL-polarized face concentrations (the DBL is already computed) | small at 16 cm s⁻¹; matters near the limiting current |
| BPM salt leakage | Strathmann $i_{lim}$ | unchanged; NMSU uses an empirical $D\bar c^2 F/(\ell X)$ with the same physics | none |
| Constant-voltage mode, Darcy–Weisbach pressure drop | absent | port from NMSU | features, not fit improvements |

#### Suggested order

1. $K_w(T)$: trivial, and physically required.
2. Non-ideal Donnan (Pitzer + Manning) with co-ion-specific mobility, behind a config flag; rerun the batch with $\xi_{\mathrm{H^+}} = 1$.
3. Activities in the membrane potentials.
4. Deswelling, if step 2 leaves the late-time rates off.
5. Wien/catalyst only together with a constant-voltage mode.

### 3.7 Measured cost and benefit of steps 1–2

Steps 1 and 2 are implemented as config flags on `LugoBMEDUpdated`, all off by default:
- `has_kw_temperature_dependence`: $pK_w(T)$ of Harned & Robinson (1940), 13.995 at 25 °C.
- `has_nonideal_donnan`: Donnan–Manning sorption (Kitto & Kamcev 2022, Eqs 16–21, 1:1 ions, $\xi_M \ge 1$) with Pitzer single-ion activities in the solution (`pitzer.py`, PHREEQC `pitzer.dat` parameters, within 0.4 % of Reaktoro).
- `has_manning_coion_diffusivity` (since replaced by `membrane_diffusivity_model`, Section 3.10): Manning–Meares co-ion diffusivity (Kamcev et al. 2018, Eq 17) in place of $\exp(-O z^2)$ for co-ions, with $\exp(-O z^2)$ kept for the counter-ions.

$\xi_M = 2$ is not fitted. It is the "rough first approximation for commercial IEMs" of Kitto & Kamcev (2022). Tests are in `tests/test_lugo_bmed_options.py`.

Each variant was run through `analysis/lugo_bmed_validation/benchmark_variants.py`:
- **Stress test:** cold-start `initialize()` + solve at 40 Latin-hypercube points: salt 0.5–5 M, acid/base 1 mM–2.5 M with up to 0.3 M NaCl, 15–50 °C, 100–1000 A m⁻².
- **Jump test:** a solve from the converged ≈90-min batch state straight to each of the 40 points, without re-initializing. This measures the basin of attraction.
- **Batch:** the calibrated 180-min run of Section 3.4 (hold-up 0.3 L, $f$ = 0.25, 30 V limit, 1-min steps).

| Variant | $\xi_{\mathrm{H^+}}$ | Vars / eqs | Init (s) | Stress OK | Jump OK | Batch IPOPT its | Acid MARD | Base MARD | $V_{app}$ MAD (V) | $V_{stack}$ MAD (V) | $\Delta V_{salt}$ (L) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| baseline | 8 (fitted) | 964 / 870 | 2.0 | 40/40 | 28/40 | 2133 | **7.4 %** | **2.7 %** | **0.063** | 0.40 | −0.94 |
| $K_w(T)$ | 8 | 964 / 870 | 2.0 | 40/40 | 28/40 | 2190 | 7.3 % | 2.7 % | 0.46 | 0.63 | −0.94 |
| $K_w(T)$, $2l$ rescaled to 5.45 nm | 8 | 964 / 870 | 2.0 | 40/40 | 28/40 | 2272 | 7.4 % | 2.7 % | 0.26 | 0.57 | −0.94 |
| co-ion mobility only | 1 | 1004 / 906 | 2.0 | 40/40 | 23/40 | 1845 | 27 % | 11 % | 0.41 | 0.56 | −1.28 |
| Donnan–Manning only | 1 | 1076 / 978 | 4.4 | 37/40 | 20/40 | 2884 | 25 % | 5.4 % | 0.25 | 0.45 | −1.27 |
| **Donnan–Manning + co-ion mobility** | **1** | 1076 / 978 | 4.4 | 40/40 | 21/40 | 2129 | 13 % | 4.8 % | 0.083 | **0.34** | −1.03 |

Experiment: $\Delta V_{salt}$ = −0.52 L.

Wall time: the batch takes 1035 s with both non-ideal options, against 941 s for the baseline (+10 %), run back to back on the same machine. Per IPOPT iteration it is about 10 % slower, from the Pitzer evaluations; the iteration counts are the same.

Acid H⁺ (mol m⁻³) at 45 / 90 / 135 / 180 min:

| | 45 | 90 | 135 | 180 |
|---|---|---|---|---|
| experiment | 705 | 1242 | 1513 | 1772 |
| baseline ($\xi_{\mathrm{H^+}}$ = 8) | 855 | 1259 | 1501 | 1664 |
| Donnan–Manning + co-ion mobility | 905 | 1376 | 1661 | 1847 |

**What each change costs.**

- **$K_w(T)$** costs nothing: same size, same robustness and same iterations.
- **Co-ion mobility** adds 40 variables (the co-ion ratio $r$ at each membrane face). It shrinks the jump-test basin from 28 to 23 points.
- **Donnan–Manning**, with or without co-ion mobility, costs the most:
  - It adds 112 variables and equations: $\ln r$ per face and $\ln\gamma$ per ion and channel.
  - The Pitzer model must be a variable with a constraint. Written as an Expression it is 73 M nodes, compared with the baseline's 3.4 M, and the model takes 104 s to build instead of 5 s.
  - `initialize()` needs new machinery, because the direct solve fails from the pure-water batch start. It now solves with ideal Donnan and ideal activities, steps a continuation parameter λ from ideal Donnan to Donnan–Manning (halving the step on failure), and then switches on Pitzer. That is two extra solves, so initialization takes 2.2× as long (4.4 s vs 2.0 s).
  - The jump basin falls from 28 to 21 points.
  - Donnan–Manning alone fails 3 stress points: dilute acid (6–60 mM) with 0.2–0.3 M NaCl at 650–960 A m⁻². The combined option fails none.
- **Batch run:** neither option adds iterations or re-initializations. The only two re-initializations, at 1–2 min, also occur in the baseline.

**What each change gains.**

- **$K_w(T)$ makes the fit worse.** $R_{tr}\propto K_w^{-1/2}$ falls by about 30 % over the 24→35 °C batch, so $V_{stack}$ declines too fast: 9.36→7.61 V, against 9.64→8.26 V for the baseline. Rescaling $2l$ to restore the 25 °C resistance does not recover the fit. In this model the transition-region resistance is calibrated at fixed $K_w$, and the extra temperature dependence is not supported by the data. It may be compensated elsewhere, for example by the Arrhenius factor on the transition region. **Not adopted**; the flag stays off.
- **Either non-ideal option alone under-predicts H⁺ leakage** and is not usable alone: acid is 27 % or 25 % high.
- **Donnan–Manning + co-ion mobility removes the fitted $\xi_{\mathrm{H^+}}$ = 8**, replacing it with a literature $\xi_M$ = 2, and comes within a factor of two of the fitted model's accuracy:
  - Acid MARD is 13 % (fitted: 7.4 %) and base MARD 4.8 % (2.7 %).
  - $V_{stack}$ improves (0.34 vs 0.40 V MAD), and $V_{app}$ is about as good (0.083 vs 0.063 V).
  - It gets the late-time acid gain closer: 186 mol m⁻³ in the last 45 min, against 163 for the baseline and 259 measured.
  - It over-predicts early acid more: +200 mol m⁻³ at 45 min, against +150 for the baseline.
  - The salt-volume loss gets slightly worse: −1.03 vs −0.94 L, against −0.52 L measured.

**Other observation (step 5 input).** Strathmann (1997) Eqs 12 and 18, with $X$ = 1 M and $\varepsilon_r$ = 78.5, give a transition-region thickness $2l \approx$ 4.8 nm, close to the adopted 4.5 nm. That fitted value could therefore be replaced by a prediction.

**Recommendation.**
1. Keep $K_w(T)$ off.
2. Adopt Donnan–Manning and co-ion mobility together, never separately, if a mechanistic leakage is preferred to the fitted $\xi_{\mathrm{H^+}}$. It costs about 12 % in model size, a more elaborate initialization and a smaller warm-start basin. It costs nothing in batch iterations and 10 % in wall time.
3. The remaining acid error could be reduced by fitting $\xi_M$ (one parameter, physically bounded at about 1–3), or by step 4 (deswelling). Either should be judged the same way.

**Adopted (superseded by Section 3.10).** `has_nonideal_donnan` and `has_manning_coion_diffusivity` now default to True, and $\xi_{\mathrm{H^+}}$ = 1 (its default). The ideal-Donnan model with $\xi_{\mathrm{H^+}}$ = 8 of Section 3.4 is recovered by setting both flags to False. The calibrated batch (`lugo_batch.py --model updated --leak 1 --heat-fraction 0.25 --holdup 0.3 --v-max 30`) is plotted against the experiment in `analysis/lugo_bmed_validation/results/adopted_fig2_concentrations.png` and `adopted_fig3_voltages_resistances.png`, with the previous calibration shown for comparison.

Deviation from the experiment (Lugo SI Table A1):

| | 45 min | 90 min | 135 min | 180 min |
|---|---|---|---|---|
| acid H⁺ | +28 % | +11 % | +10 % | +4 % |
| base OH⁻ | +3 % | −5 % | −7 % | −4 % |

**The 45-min acid gap is not the hold-up.** The hold-up dilutes both product tanks equally, and with it the base is within 3 % at 45 min while the acid is 28 % high. The gap is specific to the acid. Over 0–45 min the experiment makes about 24 % less acid than base; the model makes about 6 % less. In Donnan–Manning the AEM's H⁺ uptake, and so the leakage, rises steeply with the acid concentration: too little leakage while the acid is dilute, about right later (hence the better late-time slope). The experiment implies a leakage that depends less on the acid concentration. Lugo's model has the same pattern (acid +43 %, base +4 % at 45 min). Either both formulations miss a mechanism that acts at low acid concentration, or the first acid measurement is low (for example the acid tank's starting volume). One experiment cannot tell these apart. It is a model-form limitation, not an error: charge and ions are conserved (tank net charge ≤ 5×10⁻¹² mol m⁻³ over the batch) and the Donnan–Manning equilibrium holds at every face (`tests/`). Deswelling (step 4) is the candidate that would weaken the concentration dependence.

### 3.8 Step 3: solution activities in the membrane potentials

Option `has_activity_potentials` (default False; needs `has_nonideal_donnan`):
- **Donnan potentials:** the counter-ion solution activity $a_{ct} = \sum_{ct}\gamma_k C_k$ replaces $C_{ct}$, so $\ln\lambda = \ln[X(1+r)/a_{ct}]$.
- **BPM potential:** $E_{BPM} = (RT/F)\ln(a_{\mathrm{H^+},acid}\,a_{\mathrm{OH^-},base}/K_w)$, with the Pitzer $\gamma$ of Section 2.1. $K_w$ is a thermodynamic (activity) constant, so this is the consistent form of Eq 5.54.
- **Manning membrane coefficient:** left out of the Donnan potential. For a near-ideally selective membrane, its difference between the two faces cancels the activity-gradient term of the internal diffusion potential. The Goldman flux, written in concentrations, does not carry that term either, so including $\gamma^m$ at the faces alone would be inconsistent.

Benchmark (same protocol as Section 3.7), against the adopted model:

| | Vars / eqs | Stress OK | Jump OK | Batch IPOPT its | Acid / base MARD | $V_{app}$ MAD (V) | $V_{stack}$ MAD (V) | $V_m$ 45 → 180 min (V) |
|---|---|---|---|---|---|---|---|---|
| adopted | 1076 / 978 | 40/40 | 21/40 | 2129 | 13 % / 4.8 % | 0.083 | 0.34 | 3.89 → 4.34 |
| + activity potentials | 1076 / 978 | 40/40 | 21/40 | 2557 | 13 % / 4.8 % | 0.135 (≈0.10 with $V_{el}$ = 6.3 V) | 0.32 | 3.76 → 4.26 |

- **Cost: none of substance.** There are no new variables. The potentials enter no constraint at constant current, so the concentrations and the robustness are unchanged. The higher iteration count most likely comes from the voltage-limit bisection taking a different path in the first minutes, since $V_{applied}$ shifts. It is within the variation seen between variants.
- **Gain: small.** $V_m$ falls by about 0.1 V over the five triplets (about 20 mV per triplet; the earlier estimate of tens of mV per membrane was too high). $V_{stack}$ improves slightly. The $V_{applied}$ change is a uniform offset that $V_{el}$ absorbs: the measured $V_{applied} - V_{stack} - 2R_{ERS}i$ gives $V_{el}$ = 6.3 V instead of 6.2 V.
- **Verdict:** thermodynamically more consistent at no cost, but it does not change the fit.

**Adopted** with $V_{el}$ = 6.3 V. `has_activity_potentials` defaults to None, which follows `has_nonideal_donnan`. The regenerated calibrated batch gives acid / base MARD 13 % / 4.8 %, $V_{applied}$ MAD 0.10 V and $V_{stack}$ MAD 0.32 V. The `adopted_*.png` figures show this run.

### 3.9 Water transport: investigation (no change adopted)

Measured volume changes over 180 min (Lugo 2026 SI Fig C1): salt −0.52, acid −0.02, base +0.60 L. The adopted model gives −1.03 / +0.46 / +0.57 L. The base is right, so the error is across the AEM.

**Flux budget.** Each membrane passes $N_{Tr}\,i\,A\,t$ = 6.96 mol of charge over the run. At the ≈90-min state, per mole of charge, the AEM moves 3.18 mol of water salt → acid:
- Cl⁻ electro-osmosis carries 4.17 (Cl⁻ carries 52 % of the AEM current, with $n_h$ = 8).
- Returning H⁺ carries back 0.49 (H⁺ carries 49 % of the current, with $n_h$ = 1).
- Osmosis carries back 0.55.

Net, the acid gains 2.34 mol of water per mole of charge.

**Single-parameter changes** (full calibrated batch):

| $n_h$ Na⁺ / Cl⁻ / H⁺ / OH⁻ | AEM $\xi_M$ | Acid / base MARD | ΔV salt / acid / base (L) | Acid moles at 180 min (mol) |
|---|---|---|---|---|
| 6 / 8 / 1 / 1 (adopted) | 2 | 13 % / 4.8 % | −1.03 / +0.46 / +0.57 | 3.25 |
| 6 / 4 / 1 / 1 | 2 | 22 % / 5.8 % | −0.72 / +0.19 / +0.53 | |
| 6 / 8 / 4 / 1 | 2 | 18 % / 7.4 % | −0.93 / +0.26 / +0.67 | |
| 6 / 6 / 2.5 / 1 | 2 | 20 % / 6.7 % | −0.82 / +0.22 / +0.60 | |
| 6 / 3.3 / 1 / 1 | 2 | 23 % / 6.0 % | −0.67 / +0.14 / +0.53 | 2.93 |
| 6 / 3.3 / 1 / 1 | 3 | 20 % / 6.9 % | −0.65 / +0.13 / +0.52 | 2.83 |
| 6 / 3.3 / 1 / 1 | 4 | 18 % / 7.7 % | −0.64 / +0.13 / +0.52 | 2.77 |
| experiment | | | −0.52 / −0.02 / +0.60 | 2.28 |

Acid moles are $c\,(V_{tank} + V_h)$. For the base: 3.72 mol measured, 3.50 mol in the adopted model.

**Findings.**
1. **The acid fit relies on a compensating error.** The model makes about 43 % more acid, in moles, than the experiment: acid current efficiency 0.47 vs 0.33. The base is 0.50 vs 0.53. The excess acid is diluted by the excess water, so its concentration looks right. Every change that removes water from the acid raises its concentration, so the acid MARD worsens from 13 % to 18–23 %.
2. **The volumes improve** with less Cl⁻ drag or more H⁺ drag. Neither reaches the measured acid volume within the ranges tried.
3. **$\xi_M$ is a weak lever.** Raising $\xi_M$ from 2 to 4, beyond the 1.8–2.5 that Kamcev et al. (2018, Table 2) fitted for commercial membranes, cuts the acid moles by only 6 %. The mechanistic leakage is short by about 25 % in moles once the water is corrected.

**Literature for the hydration numbers.**
- Culcasi 2020 takes $n_h$ = 6 (Na⁺) and 8 (Cl⁻) from Han et al. and 1 for H⁺ and OH⁻.
- Fidaleo & Moresi (2005, *J. Membr. Sci.* 260, 90) fitted an electro-osmotic water transport number of $t_W$ = 9.31 ± 0.07 mol F⁻¹ for an AEM + CEM pair (Neosepta, NaCl up to about 0.8 M), against 14 for 6 + 8. With Na⁺ at 6, that would imply Cl⁻ ≈ 3.3.
- Lugo et al. (2025) state that leaking protons carry "0.5 to 2 mol of H₂O per mole of H⁺" (their ref. 68), and attribute the acid volume loss to proton leakage and to the osmotic pressure difference.

**Open measurement question.** Lugo 2025 takes 40 mL samples from the acid and base, and "Samples and data were taken and recorded every 45 min". The main text and SI do not say whether the samples were returned. If they were not, up to 0.12 L per tank is missing from the measured volume changes. The model's acid excess would then be about 0.35 L rather than 0.47 L, and the acid-mole gap would shrink by about 0.13 mol. The model does not remove samples.

**Options.**
- (a) Keep the adopted model: good concentrations, but the volumes are off, through partly compensating errors.
- (b) Lower $n_{h,\mathrm{Cl^-}}$ (Fidaleo) and raise $n_{h,\mathrm{H^+}}$ to 2 (Lugo 2025), and restore a fitted leakage factor ($\xi_{\mathrm{H^+}}$ of about 1.5–2 on top of Donnan–Manning) to recover the acid concentrations.
- (c) Look for the missing leakage mechanism first.
- In all cases, resolve the sampling question with the authors if possible.

**Option (b) tested.** With $n_h$ Na⁺ / Cl⁻ / H⁺ / OH⁻ = 6 / 3.3 / 2 / 1:

| $\xi_{\mathrm{H^+}}$ | Acid / base MARD | ΔV salt / acid / base (L) | Acid / base moles at 180 min |
|---|---|---|---|
| 1.5 | 16 % / 10.5 % | −0.57 / +0.03 / +0.55 | 2.53 / 3.08 |
| 2 | 8.8 % / 13.5 % | −0.53 / −0.01 / +0.54 | 2.30 / 2.94 |
| 2.5 | initialization failed at the batch start | | |

At $\xi_{\mathrm{H^+}}$ = 2 the volumes and the acid (concentration and moles) match the experiment, but the base loses about 20 % of its moles. The cause is the extra H⁺ that reaches the salt channel (363 mol m⁻³ at 180 min, against 190 without the factor) and crosses the CEM into the base. At 135 min H⁺ carries 53 % of the CEM current, against 37 % without the factor, because the model gives H⁺ its full solution mobility (about 7× Na⁺) in the CEM.

**Non-fitted inputs checked before accepting a leakage factor.**
- **AEM fixed charge $X$.** $X = \mathrm{IEC}\,(1-w)/w\,\rho_w$ uses only the manufacturer's IEC and water content (Lugo 2025 Table 1: AR103TP, 2.50 meq g⁻¹, 34.2 %). The assumed polymer density enters only $\theta_w$, so $X$ cannot be adjusted within the data. It would differ only if the AEM swells differently in HCl, and no water-content data in acid are available.
- **Donnan at the DBL face concentrations.** At 135 min the AEM–acid face is enriched by only 0.9 % over the bulk (all faces lie within 3 %), so the H⁺ uptake would rise by about 2 %, against the 25 % gap. Not implemented.
- **New evidence on the Cl⁻ drag.** Lugo 2025 Table 1, note a, gives the manufacturer's water transfer for the BPM layer membranes: 180 mL F⁻¹ for CR61N and 115 mL F⁻¹ for AR103N, that is 10 and 6.4 mol F⁻¹. AR103 is the same AEM family as the stack AEM. Its 6.4 mol F⁻¹ (presumably measured in dilute NaCl) lies closer to the original $n_{h,\mathrm{Cl^-}}$ = 8 than to the 3.3 inferred from Fidaleo & Moresi's Neosepta pair value, which weakens the case for 3.3.

**Status.** No physical input tried closes the leakage gap. $\xi_{\mathrm{H^+}}$ has no physical basis as a multiplier on $D_{\mathrm{H^+}}$: the bulk value already includes Grotthuss transport, which is usually suppressed in a membrane, not enhanced. It remains a lumped correction for missing leakage. Decision pending.

**Decision: model frozen at the adopted defaults** (the IEM diffusivities were later revised, Section 3.10). The model is physically grounded: Donnan–Manning partitioning, Manning–Meares co-ion diffusivity, Pitzer activities, activity-based potentials, and parameters from manufacturer data or the literature. It reproduces the base within 5 % and the acid within 13 %. Closing the rest of the acid gap would need at least one parameter with no physical basis ($\xi_{\mathrm{H^+}}$), plus re-tuned hydration numbers, and it would trade base accuracy for acid accuracy. We did not judge that worthwhile, so no leakage factor is adopted.

Part of the remaining gap may come from differences between the experiment and the model's assumptions rather than from the membrane physics:
- **Sampling.** 40 mL samples of acid and base were taken every 45 min (Lugo 2025); whether they were returned is not reported. The model assumes closed tanks.
- **Shunt (bypass) currents and internal leakage** through the manifolds and gaskets. These lower the measured current efficiency, and the model does not include them.
- **Membrane state.** The membranes may differ from the manufacturer's data after conditioning, and may swell differently in HCl than in NaCl.
- **Operating details not reported,** for example the tank temperature and the hold-up volumes.

The low measured acid current efficiency (0.33, against 0.53 for the base) is consistent with an acid-specific loss of this kind.

### 3.10 One diffusivity theory for the whole model: Lugo or Kamcev

**Why the earlier default was dropped.** The default of Sections 3.7–3.9 used Manning–Meares (Kamcev et al. 2018, Eq 17) for the co-ions and Lugo's $\exp(-O z^2)$ for the counter-ions of the same membrane. These are two different electrostatic theories. In Manning–Meares, uncondensed counter-ions and co-ions get the same factor $1 - A/3$. The mix instead gave the AEM counter-ions 0.43 and its co-ions 0.90 at mid-batch, which neither theory predicts. Its counter-ion side also carried $\varepsilon_r$, which was calibrated with $\exp(-O z^2)$ (Section 3.4). The mix was chosen from variants run on the same batch, and there is no basis for expecting it to extrapolate to other conditions.

**What replaces it.** `membrane_diffusivity_model` applies one theory to every ion in every membrane phase: the AEM, the CEM and both BPM layers.
- `lugo`: $\exp(-O z^2)$ for all ions (Lugo Eqs 1–2; Fan et al. 2022 for the BPM layers).
- `kamcev`: Kamcev et al. (2018) Eq 17 for co-ions and Eq 16 for counter-ions (Section 2.1a; reference document Eq 14). $\varepsilon_r$ is then not used anywhere.

$\xi_{\mathrm{H^+}}$ (default 1) acts on the AEM only, in both options. The BPM layers have no H⁺ co-ion leakage term: water splitting carries the BPM current not carried by salt ions.

**The one new parameter, $\alpha$, calibrated without batch data.** Eq 16 has one adjustable parameter: $\alpha$, the mobility of condensed counter-ions relative to the solution ($D_{cond} = \alpha D/3$, Kamcev Eq 15). Kamcev fitted it to the conductivity of his membranes: 0.68 (CR61), 0.38 (AR103) and 0.66 (AR204) (Table 2). We calibrate it the way $\varepsilon_r$ was calibrated in Section 3.4, against the manufacturer resistances in 0.1 N NaCl (Lugo 2025 Table 1):
- AEM AR103TP: 5.1 Ω cm²;
- CEM CR63TP: 7.5 Ω cm²;
- BPM: 3.2 Ω cm², the average of the two layer membranes CR61N and AR103N, so 6.4 Ω cm² for the pair.

The model's own equations are evaluated for that test, at 25 °C with 0.1 M NaCl on both faces: Donnan–Manning with $\gamma_\pm$ = 0.778, Eqs 16–17, and Nernst–Einstein conductivity. Each BPM layer is treated as a free-standing membrane, 300 µm thick.

| | AEM (Ω cm²) | CEM (Ω cm²) | BPM layer pair (Ω cm²) |
|---|---|---|---|
| Manufacturer, 0.1 N NaCl | 5.1 | 7.5 | 6.4 |
| Lugo ($\varepsilon_r$ = 47 / 57 / 60) | 5.1 | 7.5 | 5.4 |
| Kamcev, $\alpha$ = 0 | 5.0 | 9.0 | 7.9 |
| Kamcev, $\alpha$ = 0.38 | 1.4 | 1.6 | 3.1 |
| Kamcev, $\alpha$ = 0.68 | 0.9 | 0.9 | 2.1 |
| Kamcev, $\alpha$ = 0, $\xi_M$ = 2.2 / 1.8 (Kamcev Table 2, AR103 / CR61) | 5.5 | 8.1 | |

The condensed term has no tortuosity factor, so even a small $\alpha$ dominates. Fitted separately, $\alpha$ would be below 0 for the AEM, 0.016 for the CEM and 0.055 for the BPM layers. **$\alpha$ = 0 is adopted for all four phases.** It is Manning's original limit, in which condensed counter-ions do not move. With no fitted parameter it reproduces all three manufacturer values to within 23 % (AEM 2 % low, CEM 20 % and BPM layer pair 23 % high).

**Caveat.** Kamcev's own diffusion data contradict $\alpha$ = 0. His samples are the older CR61/AR103/AR204, the same families as the BPM layers. With $\alpha$ = 0, counter-ions diffuse more slowly than co-ions ($D^m_{ct}/D^m_{co} = f_u D_{ct}/D_{co}$; at mid-batch in the AEM, 0.029 against 0.049 relative to solution). Kamcev measured the opposite, which is why he added $\alpha$. Either these membranes (or the manufacturer's resistance test) differ from Kamcev's samples, or the model's structural inputs are off. One example is $\theta_w$: 0.38 / 0.30 here for the AEM / CEM, from IEC, water content and an assumed 1200 kg m⁻³ polymer density, against Kamcev's 0.40 / 0.50 for AR103 / CR61. The data here cannot tell these apart. The Kamcev Table 2 values are therefore also run below, as the literature alternative: 0.38 for the AEM and the anion-exchange layer (AR103 family), and 0.68 for the CEM and the cation-exchange layer (CR61 family).

**Recalibration of the stack voltage.** With the BPM layers on Kamcev, $R_{BPM}$ rises from 9.35 to 9.88 × 10⁻⁴ Ω m² at 15 min. The BPM transition thickness was refit as in Section 3.4, by $V_{stack}$ MAD against the measured $V_{cell}$:

| $2l$ (nm) | 3.5 | 4.0 | **4.5** | 5.0 | 5.5 |
|---|---|---|---|---|---|
| $V_{stack}$ MAD (V) | 0.44 | 0.35 | **0.33** | 0.41 | 0.53 |

The minimum stays at the existing 4.5 nm. At 4.5 nm the electrode voltage implied by $V_{applied,exp} - V_{applied}$ is 6.24 V, against the default 6.3 V; the 0.06 V difference is not significant. **Both calibrated values therefore serve both options**, and the defaults do not depend on the option.

**Batch results.** Calibrated Lugo batch (`--leak 1 --heat-fraction 0.25 --holdup 0.3 --v-max 30`, $2l$ = 4.5 nm, $V_{el}$ = 6.3 V). MARD and MAD are taken against the experiment (SI Table A1, Fig 3a), 45–180 min. CE is the cumulative current efficiency at 180 min. The stress test is that of Section 3.7 (40 cold starts).

| Membrane diffusivities | Fitted parameters | Acid MARD | Base MARD | $V_{app}$ MAD (V) | $V_{stack}$ vs $V_{cell}$ MAD (V) | H⁺ / OH⁻ at 180 min (mol m⁻³) | CE acid / base | Stress OK |
|---|---|---|---|---|---|---|---|---|
| experiment | | | | | | 1772 / 1949 | 0.33 / 0.53 | |
| earlier default (mixed in the IEMs) | none new | 13 % | 5 % | 0.10 | 0.32 | 1847 / 1865 | 0.47 / 0.50 | 40/40 |
| `lugo`, all membranes | none new | 25 % | 5 % | 0.26 | 0.39 | 2104 / 2090 | 0.58 / 0.59 | 37/40 |
| **`kamcev`, $\alpha$ = 0, all membranes (default)** | **none** | **16 %** | **4 %** | **0.09** | **0.33** | 1879 / 1891 | 0.49 / 0.52 | 37/40 |
| `kamcev`, Kamcev Table 2 $\alpha$, all membranes | none (literature) | 23 % | 4 % | 1.49 | 1.51 | 1988 / 1898 | 0.57 / 0.58 | not run |

For reference, Kamcev with $\alpha$ = 0 in the AEM and CEM only (BPM layers on Lugo) gave 17 % / 3 % / 0.11 V / 0.31 V.

The plots are `analysis/lugo_bmed_validation/results/diffusivity_fig2_concentrations.png` (the three single-theory runs) and `diffusivity_fig3_voltages_resistances.png` (the default).

- **Kamcev with $\alpha$ = 0** is the most accurate single-theory model. It needs no fitted parameter beyond the BPM transition and electrode calibration of Section 3.4, which it leaves unchanged. The base is within 4 %; the acid is 6 % high at 180 min and 16 % on average, mostly from the early-time gap of Section 3.7. Moving the BPM layers to Kamcev raises the BPM salt leakage, because the co-ion factor rises from $e^{-O}$ ≈ 0.62–0.66 to $1 - A/3$ ≈ 0.87. At the mid-batch state of `validation/electroneutrality.py` the leakage goes from 21.5 to 24.2 A m⁻². This lowers both products slightly (acid 1915 → 1879, base 1942 → 1891 mol m⁻³).
- **Lugo for all membranes** leaks too little H⁺ through the AEM. $e^{-O}$ = 0.43 suppresses the co-ion H⁺ as much as the counter-ions, so the acid comes out 25 % high. Lugo compensates with a fitted $\xi_{\mathrm{H^+}}$.
- **Kamcev with the Table 2 $\alpha$** makes every membrane 2.5–8 times more conductive in the 0.1 N test. $V_{stack}$ falls to 7.3 → 7.1 V against a measured 8.8 → 8.7 V, and the acid gets worse (23 %). The faster counter-ions take a larger share of the AEM current, so less H⁺ leaks. Matching the voltage would need the BPM and electrode calibration redone, and the acid would still be off.
- **Robustness.** Both single-theory models fail the same 3 of 40 cold starts, all in `initialize()`: dilute acid (1.7–59 mM HCl) at 650–960 A m⁻², two of them with 0.24–0.28 M NaCl in the acid. The mixed model passed all 40. The jump test gives 21/40 for Kamcev $\alpha$ = 0, the same as the mixed model. In the batch every step solves; the only re-initializations are at 1–2 min, as in every earlier variant. With $\alpha > 0$, neither `initialize()` from the deionized start nor the t = 0 supply-limit search converges directly. That run was made with `run_kamcev_alpha.py`, which does both at $\alpha$ = 0 and then steps $\alpha$ up; the solved states are those of the target $\alpha$.

**Adopted.** `membrane_diffusivity_model="kamcev"` with $\alpha$ = 0 in all four phases (`condensed_mobility_factor`), $\xi_M$ = 2, $\xi_{\mathrm{H^+}}$ = 1, $2l$ = 4.5 nm and $V_{el}$ = 6.3 V. The mixed option no longer exists. `membrane_diffusivity_model="lugo"` (optionally with a fitted $\xi_{\mathrm{H^+}}$) remains available for comparison with Lugo.

**Extrapolation.** Each option now rests on a single theory throughout the stack. Kamcev's was derived and tested for 1:1 salts (NaCl, 0.01–1 M). Applying one $f_u$ and $\alpha$ to all counter-ions of the HCl + NaCl and NaOH + NaCl mixtures is our extension. With $\alpha$ = 0 it introduces no assumption about the relative mobility of condensed H⁺, Na⁺, Cl⁻ and OH⁻. $\xi_M$ = 2 is used for all four phases, against Kamcev's 1.8–2.5 for these families.
