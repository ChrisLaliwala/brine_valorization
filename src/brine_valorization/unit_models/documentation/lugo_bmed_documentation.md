# `lugo_bmed`: model documentation

`LugoBMED` (`unit_models/lugo_bmed.py`) is an IDAES unit model of the bipolar membrane electrodialysis (BMED) stack model of Lugo et al. (2026), *J. Membr. Sci.* 742, 125113. Its purpose is to **replicate Lugo's model**, including its known weaknesses. The physically corrected version is `lugo_bmed_updated.py`, documented in `lugo_bmed_updated.md`.

This document is self-contained: Section 5 states every equation the code solves, with its symbols, units, source and the Pyomo component that implements it. The derivation record (`lugo_bmed_equations.md`) and the validation record (`lugo_bmed_validation.md`) explain *why* each closure was chosen, but are not needed to read the model.

---

## 1. Files

| File | Role |
|---|---|
| `unit_models/lugo_bmed.py` | The unit model, its option enums, and the McCleskey (2012) conductivity helper |
| `unit_models/lugo_bmed_updated.py` | Electroneutral update, documented in `lugo_bmed_updated.md` |
| `unit_models/tests/test_lugo_bmed.py` | Unit tests: units and degrees of freedom, solves at the batch start and mid batch, charge diagnostics, conservation under `membrane_average` and `salt_face`, the replica switches, temperature dependence |
| `unit_models/tests/test_lugo_bmed_updated.py` | Tests of the update |
| `analysis/lugo_bmed_validation/lugo_batch.py` | Quasi-steady batch simulation of the Lugo experiment (Section 8) |
| `analysis/lugo_bmed_validation/heat_capacity.py` | Solution heat capacity, Laliberté (2009) Eqs 9–12 |
| `analysis/lugo_bmed_validation/lugo_targets.py` | Lugo model outputs and experimental points used as targets |
| `analysis/lugo_bmed_validation/score_runs.py` | Scores batch CSVs against the targets |
| `analysis/lugo_bmed_validation/plot_lugo_figs.py` | Plots Lugo Figs 2 and 3 |

---

## 2. Structure

The model is a steady-state, 1D, constant-current stack model. One triplet, with the anode on the left:

```
anode (+) ... | AEM | salt | CEM | base | BPM [AEL | CEL] | acid | AEM | ... cathode (−)
                      └──────────────── one triplet ─────────────────┘
```

- **Channels.** Three WaterTAP `ControlVolume1DBlock`s, `salt`, `acid` and `base`, share one flow-path length $L$ (`cell_length`). They use the MCAS property package with components H₂O, Na⁺, Cl⁻, H⁺ and OH⁻; other solutes raise a `ConfigurationError`. Each has a component-total material balance with mass transfer, no energy balance (isothermal; the batch script sets $T$ at the inlet), and a pressure balance with no pressure change.
- **Membranes.** Four membrane entries, $m \in$ {AEM, CEM, AEL, CEL} (`membrane_set`). AEL and CEL are the anion- and cation-exchange layers of the BPM. Six membrane faces $(m, s)$ are indexed by `face_set`:

| Membrane | Anode-side channel ("an") | Cathode-side channel ("ca") |
|---|---|---|
| AEM | acid (of the previous triplet) | salt |
| CEM | salt | base |
| BPM: AEL faces base, CEL faces acid | base | acid |

- **Counter- and co-ions.** For the AEM and AEL the counter-ions are the anions {Cl⁻, OH⁻} and the co-ions the cations {Na⁺, H⁺}; for the CEM and CEL the reverse. Below, $\mathrm{ct}(m)$ and $\mathrm{co}(m)$ denote these sets.
- **Sign convention.** Every membrane flux $J$ is positive from the anode side to the cathode side. A channel gains the flux of the membrane on its anode side and loses the flux of the membrane on its cathode side (Section 5.8).
- **Position.** Everything is evaluated locally at position $x$ along the flow path, from the bulk concentrations at that $x$. All triplets are identical. Stack voltages and resistances are trapezoid averages over $x$. `finite_elements = 1` gives the lumped model.
- **Current.** The current density $i$ (`current_density[t]`) is fixed and uniform along $x$. Nothing depends on the voltage, so all voltages are Expressions.

---

## 3. Configuration options

| Option | Default | Meaning |
|---|---|---|
| `finite_elements`, `collocation_points`, `transformation_method`, `transformation_scheme` | 10, 3, `dae.finite_difference`, `BACKWARD` | Discretization along the flow path |
| `material_balance_type` | `componentTotal` | IDAES material balance type |
| `transport_number_basis` | `channel_face` | Where the IEM transport numbers are evaluated (Eqs 5.13–5.15). `channel_face`: each channel uses the face touching it (Lugo's reading). `membrane_average`: one value per membrane; infeasible at the batch start. `salt_face`: conservative test closure (Section 9.4) |
| `iem_transport_ions` | `all_ions` | `salt_ions` restricts the IEM transport numbers to Na⁺ and Cl⁻, as Lugo's text says. Tested; worse fit |
| `has_recombination` | True | H⁺ + OH⁻ → H₂O as an equilibrium in every channel (Eq 5.36) |
| `has_diffusion_boundary_layer` | True | Boundary-layer resistances (Eqs 5.45–5.50) |
| `has_bpm_salt_leakage` | True | BPM salt leakage from the limiting current (Eq 5.25); off gives $t_{salt} = 0$ |
| `bpm_salt_split` | `selectivity` | Na⁺/Cl⁻ split of the BPM salt current (Eq 5.26): like-charge selectivity (Ledingham 2024), `fixed` (`bpm_na_fraction`), or `culcasi` (Culcasi 2022, 0.01/0.99 per layer) |
| `bpm_limiting_current` | `strathmann` | BPM limiting current: Strathmann 1997 per-layer form (Eqs 5.21–5.23), or `bulk_salt` (Eq 5.24, a hypothesis only) |
| `has_bpm_transition_resistance` | True | Adds the BPM transition-layer resistance (third term of Eq 5.41) |
| `has_temperature_dependence` | True | Temperature factors of Eqs 5.3–5.5; off sets all three to 1 |

---

## 4. Inputs (fixed variables) and parameters

All `Var`s below are fixed at build time; change them with `.fix(value)`. `Param`s are mutable.

**Geometry**

| Component | Symbol | Default | Meaning |
|---|---|---|---|
| `cell_length` | $L$ | 0.551 m | Flow-path length; $L b = A$, the effective area of one membrane, 207.35 cm² (Lugo Table 1) |
| `cell_width` | $b$ | 0.0376 m | Flow-path width, back-calculated from Lugo's crossflow velocities, $u = Q/(N_{Tr} b \delta \epsilon_{sp})$ |
| `num_triplets` | $N_{Tr}$ | 5 | Number of triplets |
| `spacer_thickness` | $\delta$ | 0.76 mm | Channel (spacer) thickness |
| `spacer_porosity` | $\epsilon_{sp}$ | 0.897 | Spacer porosity |
| `shadow_factor` | $\beta$ | 1.55 | Spacer shadow factor |
| `hydraulic_diameter` | $d_h$ | $2\delta$ | Hydraulic diameter in the Sherwood correlation |

**Membranes** (indexed by `membrane_set`; Lugo Table 1 unless stated)

| Component | Symbol | AEM | CEM | AEL | CEL |
|---|---|---|---|---|---|
| `membrane_thickness` (mm) | $\ell_m$ | 0.45 | 0.44 | 0.30 | 0.30 |
| `ion_exchange_capacity` (mol kg⁻¹ dry) | IEC$_m$ | 2.5 | 2.6 | 2.37 | 2.2 |
| `water_content` (mass fraction of the wet membrane) | $w_{c,m}$ | 0.34 | 0.26 | 0.39 | 0.44 |
| `permselectivity` | $\alpha_m$ | 0.92 | 0.99 | 0.92 | 0.95 |
| `relative_permittivity` | $\varepsilon_{r,m}$ | 45 | 45 | 60 | 60 |
| `polymer_density` (kg m⁻³) | $\rho_p$ | 1200 | 1200 | 1200 | 1200 |

Lugo gives no $\varepsilon_r$. 60 is the middle of the range Fan et al. (2022) fitted for commercial CEMs (51–74); the AEM and CEM values were tuned to Lugo Fig 3b. $\rho_p$ is an assumption (Lugo gives no polymer density).

**Operation and calibration**

| Component | Symbol | Default | Meaning |
|---|---|---|---|
| `current_density[t]` | $i$ | 600 A m⁻² | Uniform along $x$ |
| `h_leakage_factor` | $\xi_{\mathrm{H^+}}$ | 1 | Multiplier on the H⁺ diffusivity in the AEM (Eq 5.7). The batch script uses 1.95 for the replica |
| `thermal_voltage` | $V_t$ | 0.3 V | Lugo's "thermal voltage" in $V_{cell}$, read off Lugo Fig 3a |
| `electrode_voltage` | $V_{el}$ | 4.0 V | Electrode reaction voltage (Lugo Eq 11) |
| `ers_conductivity` | $\kappa_{ERS}^{24}$ | 4.1 S m⁻¹ | Electrode-rinse solution conductivity at 24 °C: Eq 5.10 for 0.74 m Na⁺ / 0.37 m SO₄²⁻ |
| `bpm_na_fraction` | $f_{Na}$ | 0.5 | Used only with `bpm_salt_split = fixed` |
| `bpm_coion_fraction` | $c_{co}$ | 0.01 | Used only with `bpm_salt_split = culcasi` |
| `bpm_transition_thickness` | $2l$ | 6.7 nm | BPM transition-layer thickness, calibrated to $R_{BPM} = 1.35\times10^{-3}$ Ω m² at 15 min (Lugo Fig 3b). Strathmann et al. (1997) estimate 2.7 nm |

**Parameters**

| Component | Symbol | Value |
|---|---|---|
| `diffusivity_solution` | $D^{sol}_j$ | Na⁺ 1.33, Cl⁻ 2.03, H⁺ 9.31, OH⁻ 5.27 (×10⁻⁹ m² s⁻¹), infinite dilution at 25 °C (CRC values; within 1 % of McCleskey 2012 λ⁰ through Nernst–Einstein) |
| `charge` | $z_j$ | +1, −1, +1, −1 |
| `hydration_number` | $n_{h,j}$ | Na⁺ 6, Cl⁻ 8, H⁺ 1, OH⁻ 1 (Culcasi et al. 2020 Eq 16, Lugo ref. 21) |
| `diffusivity_water` | $D_w$ | 2.299×10⁻⁹ m² s⁻¹, water self-diffusion at 25 °C (Mills 1973) |
| `dens_water`, `mw_water` | $\rho_w$, $M_w$ | 1000 kg m⁻³, 0.018015 kg mol⁻¹ |
| `water_ionization_constant` | $K_w$ | 10⁻⁸ mol² m⁻⁶ ($10^{-14}$ M²) |
| `obstruction_theta` | $\theta$ | 5.48 (Lugo Eq 2) |
| `osmotic_coefficient` | $\phi$ | 1 |
| `kinematic_viscosity` | $\nu_0$ | 0.91×10⁻⁶ m² s⁻¹ at 25 °C |
| `diffusivity_channel_salt` | $D_s$ | Binary (Nernst–Hartley) diffusivity $2D_+D_-/(D_++D_-)$ of NaCl (salt), HCl (acid), NaOH (base), from $D^{sol}$ |
| `sherwood_coefficient`, `sherwood_re_exponent`, `sherwood_sc_exponent` | $a$, $p$, $q$ | 0.43, 1/2, 1/3 |
| `ers_cation_conc` | $C_{ERS}$ | 740 mol m⁻³ Na⁺ |
| `coion_availability_conc` | $C_{1/2}$ | 10 mol m⁻³ (`salt_face` only) |

Physical constants: $F$, $R$, elementary charge $e$, Avogadro number $N_A$, vacuum permittivity $\varepsilon_0$, Boltzmann constant $k_B$ (IDAES `Constants`).

**Degrees of freedom.** With the inlets fixed (molar flows of the five components, $T$ and $P$ for each of the three channels), the model has zero degrees of freedom.

---

## 5. Model equations

Notation: $j, k$ ions; $m$ membrane; $s$ channel; $C_{j,s}$ bulk concentration of $j$ in channel $s$ at $x$ (mol m⁻³); $C^m_{j,s}$ membrane-phase concentration of $j$ in $m$ at the face touching $s$. $T$ is the salt-channel temperature at $x$ (in the batch all channels share one temperature) and $T_c = T - 273.15$. Two smooth approximations are used to keep the equations differentiable:

$$
\mathrm{smax}(a,b;\epsilon) = \tfrac12\left(a+b+\epsilon\sqrt{((a-b)/\epsilon)^2+1}\right), \qquad
\mathrm{smin}(a,b;\epsilon) = \tfrac12\left(a+b-\epsilon\sqrt{((a-b)/\epsilon)^2+1}\right) \tag{5.0}
$$

A guard $\tau = 10^{-12}$ mol m⁻³ is added to denominators that can be zero for trace ions; it is omitted from the equations below.

### 5.1 Membrane structure

Water volume fraction of the swollen membrane, and fixed-charge concentration per volume of sorbed water:

$$
\theta_{w,m} = \frac{w_{c,m}/\rho_w}{w_{c,m}/\rho_w + (1-w_{c,m})/\rho_p} \tag{5.1}
$$

$$
X_m = \mathrm{IEC}_m\,\frac{1-w_{c,m}}{w_{c,m}}\,\rho_w \qquad [\mathrm{mol\ m^{-3}}] \tag{5.2}
$$

Components: `water_volume_fraction[m]`, `fixed_charge[m]`. For the CEM, $X = 2.6\times(0.74/0.26)\times1000 = 7400$ mol m⁻³.

### 5.2 Temperature factors

Water viscosity (Laliberté 2009, Eq 6), in mPa s:

$$
\eta_w(T_c) = \frac{T_c + 246}{(0.05594\,T_c + 5.2842)\,T_c + 137.37}
$$

Diffusivity factor (Stokes–Einstein), viscosity factor and ERS conductivity factor:

$$
f_T = \frac{T}{298.15\ \mathrm{K}}\,\frac{\eta_w(25)}{\eta_w(T_c)} \tag{5.3}
$$

$$
f_\nu = \frac{\eta_w(T_c)}{\eta_w(25)} \tag{5.4}
$$

$$
f_{ERS} = \frac{\kappa_{McC}(\text{0.74 m Na⁺, 0.37 m SO₄²⁻};\ T_c)}{\kappa_{McC}(\text{same};\ 24)} \tag{5.5}
$$

with $\kappa_{McC}$ from Eq 5.10. Components: `diffusivity_temperature_factor[t,x]`, `viscosity_temperature_factor[t,x]`, `ers_conductivity_temperature_factor[t,x]`. With `has_temperature_dependence = False`, $f_T = f_\nu = f_{ERS} = 1$.

### 5.3 Membrane diffusivity (Mackie–Meares)

Obstruction factor (Lugo Eq 2, with $kT^2$ read as $(k_BT)^2$ and $\varepsilon_m$ as the absolute permittivity $\varepsilon_0\varepsilon_r$; this is the form of Fan et al. 2022, Eq 3b, whose fixed charge is per volume of swollen membrane, $\theta_w X$):

$$
O_m = \frac{\theta\, e^4\,(N_A\,\theta_{w,m} X_m)^{2/3}}{16\pi^4\,(\varepsilon_0\varepsilon_{r,m})^2\,(k_B T)^2} \tag{5.6}
$$

Membrane-phase diffusivity (Lugo Eq 1), with the H⁺ leakage calibration in the AEM only (Lugo §3.1):

$$
D^m_j = D^{sol}_j\, f_T \left(\frac{\theta_{w,m}}{2-\theta_{w,m}}\right)^2 \exp\!\left(-O_m z_j^2\right) \times \begin{cases}\xi_{\mathrm{H^+}} & m = \mathrm{AEM},\ j = \mathrm{H^+}\\ 1 & \text{otherwise}\end{cases} \tag{5.7}
$$

Components: `obstruction_factor[t,x,m]`, `diffusivity_membrane[t,x,m,j]`.

### 5.4 Solution properties

Osmotic pressure (van 't Hoff, over the four ions):

$$
\pi_s = \phi\, R T \sum_j C_{j,s} \tag{5.8}
$$

Solution conductivity (McCleskey et al. 2012, Eqs 7–9). With molalities $m_j$ (mol kg⁻¹, from MCAS) and $T_c$ in °C,

$$
I = \tfrac12 \sum_j z_j^2 m_j, \qquad \lambda_j = \lambda^0_j(T_c) - \frac{A_j(T_c)\sqrt{I}}{1 + B_j\sqrt{I}} \tag{5.9}
$$

$$
\kappa_s = 0.1 \sum_j \lambda_j\, m_j \qquad [\mathrm{S\ m^{-1}}] \tag{5.10}
$$

with $\lambda$ in mS kg cm⁻¹ mol⁻¹ and the coefficients of McCleskey Table 1:

| Ion | $\lambda^0(T_c)$ | $A(T_c)$ | $B$ |
|---|---|---|---|
| Na⁺ | $0.003763T_c^2 + 0.8770T_c + 26.23$ | $0.000227T_c^2 + 1.141T_c + 32.07$ | 1.7 |
| Cl⁻ | $0.003817T_c^2 + 1.337T_c + 40.99$ | $0.00613T_c^2 + 0.9469T_c + 22.01$ | 1.5 |
| H⁺ | $-0.01414T_c^2 + 5.355T_c + 224.2$ | $-0.00918T_c^2 + 1.842T_c + 39.23$ | 0.3 |
| OH⁻ | $0.003396T_c^2 + 2.925T_c + 121.3$ | $0.009933T_c^2 + 0.1086T_c + 35.90$ | 0.01 |
| SO₄²⁻ (ERS only) | $0.01037T_c^2 + 2.838T_c + 82.37$ | $0.03324T_c^2 + 5.889T_c + 193.5$ | 2.6 |

McCleskey fitted these for $I \le 1$ mol kg⁻¹; at the 3.76 M salt-channel start they over-predict $\kappa$ by about 30 %. Lugo used McCleskey, so the replica keeps it. Components: `osmotic_pressure[t,x,s]`, `conductivity_solution[t,x,s]`, and the helper `mccleskey_conductivity`.

### 5.5 Donnan equilibrium at a membrane face

Lugo Eq 3 is ideal Donnan equilibrium for a single 1:1 salt. At face $(m, s)$ it is applied to the total bulk counter-ion concentration $C^{b}_{ct} = \sum_{k\in\mathrm{ct}(m)} C_{k,s}$:

$$
C^m_{ct,s} = \tfrac12\left(X_m + \sqrt{X_m^2 + 4\,(C^b_{ct})^2}\right) \tag{5.11}
$$

The co-ion total follows from electroneutrality in the membrane, $C^m_{co,s} = C^m_{ct,s} - X_m$, written without cancellation as $C^m_{co,s} = 2(C^b_{ct})^2/\left(X_m + \sqrt{X_m^2 + 4(C^b_{ct})^2}\right)$ (Ledingham et al. 2024, *Desalination* 576, 117386, Eqs 18–19). Each total is then split among its ions in proportion to their bulk concentrations:

$$
C^m_{j,s} = \begin{cases}
C^m_{ct,s}\; C_{j,s} \big/ \sum_{k\in\mathrm{ct}(m)} C_{k,s} & j \in \mathrm{ct}(m)\\[4pt]
C^m_{co,s}\; C_{j,s} \big/ \sum_{k\in\mathrm{co}(m)} C_{k,s} & j \in \mathrm{co}(m)
\end{cases} \tag{5.12}
$$

This reduces to Lugo Eq 3 for a single salt; it is not rigorous multi-ion Donnan. Component: `conc_membrane[t,x,m,s,j]`.

### 5.6 Transport numbers of the monopolar membranes

Lugo Eq 4 weights each ion by $z^2 D^m C^m$. Let $\mathcal{I}(m)$ be the ions included: all four, or only {Na⁺, Cl⁻} for the AEM and CEM with `iem_transport_ions = salt_ions` ($t_j = 0$ for the others). At one face:

$$
t^{m,s}_j = \frac{z_j^2 D^m_j C^m_{j,s}}{\sum_{k\in\mathcal{I}(m)} z_k^2 D^m_k C^m_{k,s}} \tag{5.13}
$$

From the face-average concentrations:

$$
\bar t^{m}_j = \frac{z_j^2 D^m_j \tfrac12(C^m_{j,an} + C^m_{j,ca})}{\sum_{k\in\mathcal{I}(m)} z_k^2 D^m_k \tfrac12(C^m_{k,an} + C^m_{k,ca})} \tag{5.14}
$$

Components: `trans_num_face[t,x,m,s,j]` (also evaluated for the BPM layers, Eq 5.23), `trans_num_avg[t,x,m,j]`.

The transport number $\tau^{m,s}_j$ that channel $s$ uses for membrane $m$ is chosen by `transport_number_basis`:

- `channel_face`: $\tau^{m,s}_j = t^{m,s}_j$, the face touching $s$. This is the literal reading of Lugo's "$t_{j,m}$ of the specific ion within the IEMs present in the channel of focus". The two faces of a membrane then use different values, so migration is not conserved across the membrane ($\Delta J_{m,j}$ of Eq 5.59).
- `membrane_average`: $\tau^{m,s}_j = \bar t^m_j$ at both faces.
- `salt_face`: both faces use the salt-face values for the counter-ions, $\tau_j = t^{m,salt}_j$ for $j\in\mathrm{ct}(m)$. The co-ion current at the salt face is carried out of the product channel $p$ (acid for the AEM, base for the CEM) by that channel's own co-ions, limited by their availability:

$$
\tau_j = \Big(\sum_{k\in\mathrm{co}(m)} t^{m,salt}_k\Big)\,\frac{C^b_{co,p}}{C^b_{co,p} + C_{1/2}}\,\frac{z_j^2 D^m_j C^m_{j,p}}{\sum_{k\in\mathrm{co}(m)} z_k^2 D^m_k C^m_{k,p}}, \qquad j\in\mathrm{co}(m) \tag{5.15}
$$

with $C^b_{co,p} = \sum_{k\in\mathrm{co}(m)} C_{k,p}$. It is the local function `tnum` in the code.

### 5.7 Monopolar membrane fluxes

Lugo Eq 7 is a Nernst–Planck flux without a diffusion potential. Written per membrane, anode → cathode positive (mol m⁻² s⁻¹):

$$
J^{diff}_{m,j} = -D^m_j\,\frac{C^m_{j,ca} - C^m_{j,an}}{\ell_m} \tag{5.16}
$$

$$
J^{mig}_{m,s,j} = \frac{\tau^{m,s}_j\, i}{z_j F} \tag{5.17}
$$

$$
J_{m,s,j} = J^{diff}_{m,j} + J^{mig}_{m,s,j} \tag{5.18}
$$

The diffusion term is one value per membrane. The migration term, and so the total, is the flux **as seen by channel $s$**. Summed over the two membranes bounding a channel, Eq 5.17 gives Lugo's $(t_{j,m_1} - t_{j,m_2})\,i/(z_jF)$. For anions $z_j < 0$, so migration is toward the anode. Components: `flux_diffusion[t,x,m,j]`, `flux_migration[t,x,m,s,j]`, `flux_ion[t,x,m,s,j]` (zero for the BPM layers).

Osmotic permeability (Lugo Eq 6), m s⁻¹ Pa⁻¹:

$$
L_{p,m} = \frac{0.2\,\theta_{w,m}\, D_w f_T}{(1-\theta_{w,m})\,\ell_m}\,\frac{M_w}{\rho_w R T} \tag{5.19}
$$

Water flux through a monopolar membrane: electro-osmosis driven by the total ion flux, plus osmosis toward the higher osmotic pressure (Lugo Eq 8 with no hydraulic flow):

$$
G_{m,s} = \sum_j n_{h,j}\, J_{m,s,j} + \frac{\rho_w}{M_w}\, L_{p,m}\,(\pi_{ca} - \pi_{an}) \tag{5.20}
$$

Components: `osmotic_permeability[t,x,m]`, `flux_water[t,x,m,s]`.

### 5.8 Bipolar membrane

The BPM sits as base | AEL | CEL | acid, so its anode side is the base. Each layer is evaluated at the face it touches (AEL: base, CEL: acid).

**Limiting current** (Strathmann et al. 1997, *J. Membr. Sci.* 125, 123, Eqs 24 and 29–32, with the salt concentration in the transition region set to zero), per layer:

$$
D^{lay}_{\mathrm{NaCl}} = \frac{2 D^{lay}_{\mathrm{Na^+}} D^{lay}_{\mathrm{Cl^-}}}{D^{lay}_{\mathrm{Na^+}} + D^{lay}_{\mathrm{Cl^-}}}, \qquad t^*_{lay} = \sum_{k\in\mathrm{ct}(lay)} t^{lay,s}_k \tag{5.21}
$$

$$
i_{lim,lay} = \frac{2F\, D^{lay}_{\mathrm{NaCl}}\, C^{lay}_{co,s}}{\ell_{lay}\;\mathrm{smax}(2t^*_{lay} - 1,\ 10^{-3};\ 10^{-5})} \tag{5.22}
$$

with $C^{lay}_{co,s}$ the layer's co-ion total at its face (Eq 5.11 and the co-ion form below it), $t^{lay,s}_k$ from Eq 5.13 over all four ions, and $\ell_{lay}$ the thickness of the one layer. The BPM limiting current is the smaller of the two:

$$
i_{lim} = \mathrm{smin}(i_{lim,AEL},\ i_{lim,CEL};\ 10^{-3}\ \mathrm{A\,m^{-2}}) \tag{5.23}
$$

With `bpm_limiting_current = bulk_salt` it is instead

$$
i_{lim} = \frac{D_{s,\mathrm{salt}}\, f_T\, F\, \tfrac12(C_{\mathrm{Na^+},acid} + C_{\mathrm{Na^+},base})}{(\ell_{AEL} + \ell_{CEL})/2} \tag{5.24}
$$

Components: `bpm_layer_limiting_current[t,x,lay]`, `bpm_limiting_current[t,x]`.

**Salt leakage.** The share of the BPM current carried by salt ions (zero with `has_bpm_salt_leakage = False`) is

$$
t_{salt} = \mathrm{smin}(1,\ i_{lim}/i;\ 10^{-5}) \tag{5.25}
$$

The Na⁺ share $f_{Na}$ of that current depends on `bpm_salt_split`:

$$
f_{Na} = \begin{cases}
\dfrac{D^{AEL}_{\mathrm{Na^+}} C^{AEL}_{\mathrm{Na^+},base}}{D^{AEL}_{\mathrm{Na^+}} C^{AEL}_{\mathrm{Na^+},base} + D^{CEL}_{\mathrm{Cl^-}} C^{CEL}_{\mathrm{Cl^-},acid}} & \text{selectivity}\\[8pt]
\text{bpm\_na\_fraction} & \text{fixed}\\[4pt]
c_{co}\ \text{(AEL)},\quad 1 - c_{co}\ \text{(CEL)} & \text{culcasi}
\end{cases} \tag{5.26}
$$

The `selectivity` form is the like-charge selectivity of Ledingham et al. (2024, *Chem. Eng. J.* 497, 154895, Eqs 35–36), the "OH⁻/Cl⁻ selectivity factor" Lugo borrows, applied to the BPM; the `culcasi` form is Culcasi et al. (2022, *Chem. Eng. J.* 437, 135317, Eqs 6–11).

The weights in the `selectivity` case are those of the co-ions in the layer each ion must cross. Under `culcasi` the two layers see different splits. Salt-ion fluxes across the BPM, anode (base) → cathode (acid) positive, as seen by the channel facing layer $lay$:

$$
J^{BPM}_{lay,\mathrm{Na^+}} = f_{Na}\, t_{salt}\,\frac{i}{F}, \qquad J^{BPM}_{lay,\mathrm{Cl^-}} = -(1-f_{Na})\, t_{salt}\,\frac{i}{F}, \qquad J^{BPM}_{lay,\mathrm{H^+}} = J^{BPM}_{lay,\mathrm{OH^-}} = 0 \tag{5.27}
$$

So Na⁺ leaks from the base into the acid and Cl⁻ from the acid into the base. Components: `bpm_salt_trans_num[t,x]`, `bpm_na_share[t,x]`, `flux_bpm[t,x,lay,j]`.

**Water splitting.** The rest of the current is carried by water splitting, which adds H⁺ to the acid and OH⁻ to the base (Ledingham et al. 2024, *Chem. Eng. J.*, Eq 29, $J_{BPM} = i/F$, generalized for leakage):

$$
r_{ws} = (1 - t_{salt})\,\frac{i}{F} \tag{5.28}
$$

**BPM water flux.** Electro-osmosis of the leaked salt ions plus osmosis through the two layers in series:

$$
L_{p,BPM} = \left(\frac{1}{L_{p,AEL}} + \frac{1}{L_{p,CEL}}\right)^{-1}, \qquad
G^{BPM}_{lay} = \sum_j n_{h,j} J^{BPM}_{lay,j} + \frac{\rho_w}{M_w} L_{p,BPM}\,(\pi_{acid} - \pi_{base}) \tag{5.29}
$$

The water consumed by splitting, $r_{ws}$, is taken half from each side (Eq 5.33). Components: `bpm_water_splitting[t,x]`, `flux_water_bpm[t,x,lay]`.

### 5.9 Channel balances

Net ion flux into each channel per unit membrane area (anode-side membrane adds, cathode-side membrane removes); $\delta_{jk}$ is the Kronecker delta:

$$
\Phi_{j,salt} = J_{AEM,salt,j} - J_{CEM,salt,j} \tag{5.30}
$$

$$
\Phi_{j,base} = J_{CEM,base,j} - J^{BPM}_{AEL,j} + \delta_{j,\mathrm{OH^-}}\, r_{ws} \tag{5.31}
$$

$$
\Phi_{j,acid} = J^{BPM}_{CEL,j} - J_{AEM,acid,j} + \delta_{j,\mathrm{H^+}}\, r_{ws} \tag{5.32}
$$

Net water flux:

$$
\Phi_{w,salt} = G_{AEM,salt} - G_{CEM,salt}, \quad
\Phi_{w,base} = G_{CEM,base} - G^{BPM}_{AEL} - \tfrac12 r_{ws}, \quad
\Phi_{w,acid} = G^{BPM}_{CEL} - G_{AEM,acid} - \tfrac12 r_{ws} \tag{5.33}
$$

The AEM on the anode side of the salt channel belongs to the previous triplet; since all triplets are identical, its flux is the same $J_{AEM}$. Components: `flux_into_channel[t,x,s,j]`, `flux_water_into_channel[t,x,s]`.

**Material balance.** With $\dot n_{j,s}$ the molar flow of component $j$ in channel $s$ (summed over all triplets) and $z$ the distance along the flow path (0 to $L$), the IDAES control volume solves

$$
\frac{d\dot n_{j,s}}{dz} = \mathcal{M}_{j,s}, \qquad \mathcal{M}_{j,s} = b\, N_{Tr}\, \Phi_{j,s} + \nu_j\, \xi_s \tag{5.34}
$$

where $\mathcal{M}$ is `mass_transfer_term`, $\Phi_{\mathrm{H_2O},s} = \Phi_{w,s}$, $\xi_s$ (mol s⁻¹ m⁻¹) is the recombination extent per unit length, and the stoichiometry is

$$
\nu_{\mathrm{H^+}} = \nu_{\mathrm{OH^-}} = -1, \qquad \nu_{\mathrm{H_2O}} = +1, \qquad \nu_{\mathrm{Na^+}} = \nu_{\mathrm{Cl^-}} = 0 \tag{5.35}
$$

Components: `eq_mass_transfer_salt`, `eq_mass_transfer_acid`, `eq_mass_transfer_base`.

**Recombination.** H⁺ + OH⁻ → H₂O is at equilibrium, $C_{\mathrm{H^+}}C_{\mathrm{OH^-}} = K_w$, in every channel. It is written in a form whose Jacobian stays well scaled when one ion is trace (concentrations in mol m⁻³, made dimensionless):

$$
C_{\mathrm{H^+},s} + C_{\mathrm{OH^-},s} = \sqrt{(C_{\mathrm{H^+},s} - C_{\mathrm{OH^-},s})^2 + 4K_w} \tag{5.36}
$$

Squaring both sides gives $C_{\mathrm{H^+}}C_{\mathrm{OH^-}} = K_w$. Eq 5.36 holds at every point except the inlet, where $\xi_s = 0$ is fixed. With `has_recombination = False`, $\xi_s = 0$ everywhere. Components: `recombination_extent[t,x,s]`, `eq_recombination[t,x,s]`.

### 5.10 Resistances

All resistances are areal (Ω m²).

**Membrane conductivity at a face** (Lugo Eq 5, Nernst–Einstein), over all four ions:

$$
\kappa^m_s = \frac{F^2}{RT}\sum_j z_j^2 D^m_j C^m_{j,s} \tag{5.37}
$$

**Layer with a linear conductivity profile.** Lugo takes the IEM resistance from Ledingham et al. (2024, *Desalination* 576, 117386, Eqs 20–23): $\kappa$ varies linearly from $\kappa_1$ to $\kappa_2$ across a layer of thickness $\ell$, and the resistance is the series integral

$$
R(\ell, \kappa_1, \kappa_2) = \int_0^{\ell}\frac{dy}{\kappa(y)} = \frac{\ell\,\ln(\kappa_2/\kappa_1)}{\kappa_2 - \kappa_1} \tag{5.38}
$$

The code evaluates the integral by 5-point Gauss–Legendre quadrature, which is smooth and has no 0/0 at $\kappa_1 = \kappa_2$:

$$
R(\ell, \kappa_1, \kappa_2) \approx \ell\sum_{k=1}^{5}\frac{w_k}{\kappa_1 + (\kappa_2 - \kappa_1)\,y_k} \tag{5.39}
$$

with nodes $y_k = \tfrac12(1 + \zeta_k)$, $\zeta_k \in \{0, \pm0.538469, \pm0.906180\}$, and weights $w_k = \tfrac12\{0.568889, 0.478629, 0.478629, 0.236927, 0.236927\}$ (in the same order). It is accurate to better than 0.1 % for $\kappa_2/\kappa_1 \lesssim 10$ (function `_layer_resistance`).

**Monopolar membranes:**

$$
R_m = R(\ell_m,\ \kappa^m_{an},\ \kappa^m_{ca}), \qquad m \in \{\mathrm{AEM}, \mathrm{CEM}\} \tag{5.40}
$$

**BPM** (Ledingham et al. 2024, *Chem. Eng. J.*, Eq 28, with each layer's counter-ion at the fixed-charge concentration, plus the transition layer of Strathmann et al. 1997, Eqs 1–5, which holds only water-ionization H⁺ and OH⁻ at $\sqrt{K_w}$ each):

$$
R_{BPM} = \frac{RT}{F^2}\left[\frac{\ell_{AEL}}{D^{AEL}_{\mathrm{OH^-}} X_{AEL}} + \frac{\ell_{CEL}}{D^{CEL}_{\mathrm{H^+}} X_{CEL}} + \frac{2l}{(D^{sol}_{\mathrm{H^+}} + D^{sol}_{\mathrm{OH^-}})\, f_T\, \sqrt{K_w}}\right] \tag{5.41}
$$

The third term is dropped with `has_bpm_transition_resistance = False`.

**Channel solutions:**

$$
R_s = \frac{\beta\,\delta}{\kappa_s} \tag{5.42}
$$

**End CEM facing the ERS.** The CEM's Donnan counter-ion concentration in 740 mol m⁻³ Na⁺, with only Na⁺ conducting:

$$
C^{CEM}_{ERS} = \tfrac12 X_{CEM}\left(1 + \sqrt{1 + 4\,(C_{ERS}/X_{CEM})^2}\right), \qquad
R_{CEM,ERS} = \ell_{CEM}\left(\frac{F^2}{RT} D^{CEM}_{\mathrm{Na^+}} C^{CEM}_{ERS}\right)^{-1} \tag{5.43}
$$

**ERS channel:**

$$
R_{ERS} = \frac{\beta\,\delta}{\kappa^{24}_{ERS}\, f_{ERS}} \tag{5.44}
$$

**Diffusion boundary layers** (Fidaleo & Moresi 2005, *J. Membr. Sci.* 260, 90, Eqs 17–18 and Table 5). One boundary layer on each of the six faces (four on the AEM and CEM, one on each BPM face). Hydrodynamics of channel $s$, with $Q_s$ the volumetric flow at $x$ (all triplets):

$$
u_s = \frac{Q_s}{N_{Tr}\, b\,\delta\,\epsilon_{sp}}, \qquad \nu = \nu_0 f_\nu, \qquad Re_s = \frac{u_s d_h}{\nu}, \qquad Sc_s = \frac{\nu}{D_s f_T} \tag{5.45}
$$

$$
Sh_s = a\, Re_s^{p}\, Sc_s^{q} = 0.43\,Re_s^{1/2}Sc_s^{1/3} \tag{5.46}
$$

This is the Fidaleo Table 5 correlation for spacer-filled ED channels with $50 < Re < 700$; its geometry factor $d_e/d_{eR}$ is set to 1 because it is unknown for this spacer.

$$
\delta_{DBL,s} = \frac{d_h}{Sh_s}, \qquad k_{m,s} = \frac{D_s f_T}{\delta_{DBL,s}} \tag{5.47}
$$

At face $(m, s)$, the counter-ion transport number in solution and in the membrane are

$$
t^{sol}_{ct} = \frac{\sum_{k\in\mathrm{ct}(m)} D^{sol}_k C_{k,s}}{\sum_k D^{sol}_k C_{k,s}}, \qquad
t^{mem}_{ct} = \begin{cases}\sum_{k\in\mathrm{ct}(m)} \tau^{m,s}_k & m \in \{\mathrm{AEM}, \mathrm{CEM}\}\\ 1 & m \in \{\mathrm{AEL}, \mathrm{CEL}\}\end{cases} \tag{5.48}
$$

and the polarization of the total counter-ion concentration $C^b_{ct}$ gives the surface-to-bulk ratio

$$
\Delta c = \frac{(t^{mem}_{ct} - t^{sol}_{ct})\, i}{F\, k_{m,s}}, \qquad
r_{m,s} = \begin{cases}\mathrm{smax}(1 - \Delta c/C^b_{ct},\ 0.01;\ 10^{-4}) & \text{depleting faces: (AEM, salt), (CEM, salt)}\\ 1 + \Delta c/C^b_{ct} & \text{all other faces (enriched)}\end{cases} \tag{5.49}
$$

The conductivity is taken proportional to concentration across the boundary layer, from $\kappa_s$ at the bulk to $r_{m,s}\kappa_s$ at the surface:

$$
R_{DBL,m,s} = R(\delta_{DBL,s},\ \kappa_s,\ r_{m,s}\kappa_s) \tag{5.50}
$$

It is zero with `has_diffusion_boundary_layer = False`. Components: `velocity`, `sherwood`, `dbl_thickness[t,x,s]`, `dbl_conc_ratio[t,x,m,s]`, `resistance_dbl[t,x,m,s]`.

**Stack resistance** (Lugo Eq 9): $N_{Tr}$ triplets plus, at the two ends, an end CEM and an ERS channel:

$$
R_{tr} = R_{AEM} + R_{CEM} + R_{BPM} + \sum_{s} R_s + \sum_{(m,s)} R_{DBL,m,s} \tag{5.51}
$$

$$
R_{cell} = N_{Tr}\, R_{tr} + 2\,(R_{CEM,ERS} + R_{ERS}) \tag{5.52}
$$

Components: `conductivity_membrane_face[t,x,m,s]`, `resistance_membrane[t,x,m]`, `resistance_bpm[t,x]`, `resistance_solution[t,x,s]`, `resistance_cem_ers[t,x]`, `resistance_triplet[t,x]`, `resistance_cell[t,x]`.

### 5.11 Potentials and voltages

**Monopolar membrane potential** (the standard permselective membrane potential with ideal activities), from the salt channel (source) to the product channel (destination: acid for the AEM, base for the CEM), using total counter-ion concentrations:

$$
E_m = (2\alpha_m - 1)\,\frac{RT}{F}\,\ln\frac{\sum_{k\in\mathrm{ct}(m)} C_{k,dest}}{\sum_{k\in\mathrm{ct}(m)} C_{k,salt}} \tag{5.53}
$$

**BPM potential** from the pH difference (Li et al. 2021, *Environ. Sci. Technol.* 55, 14886, Eq 11, $E = (RT\ln 10/F)\,\Delta\mathrm{pH}$), written in concentrations:

$$
E_{BPM} = \frac{RT}{F}\ln\frac{C_{\mathrm{H^+},acid}\; C_{\mathrm{OH^-},base}}{K_w} \tag{5.54}
$$

**Stack voltages** at $x$ (Lugo Eqs 10–11):

$$
V_m = N_{Tr}\,(E_{AEM} + E_{CEM} + E_{BPM}), \qquad
V_{cell} = R_{cell}\, i + V_t, \qquad
V_{applied} = V_{cell} + V_m + V_{el} \tag{5.55}
$$

**Averages over the flow path.** Each reported stack quantity is the trapezoid average over the discretization points $x_k$ of the normalized length,

$$
\langle \psi\rangle = \sum_k \omega_k\, \psi(x_k), \qquad \omega_k = \frac{(x_k - x_{k-1}) + (x_{k+1} - x_k)}{2\,(x_{last} - x_{first})} \tag{5.56}
$$

(with the missing neighbour term zero at the ends). Components: `potential_membrane[t,x,m]`, `potential_bpm[t,x]`, `voltage_membrane_x`, `voltage_cell_x`, `voltage_applied_x`, and the averages `voltage_applied`, `voltage_cell`, `voltage_membrane`, `resistance_cell_avg`, `resistance_membrane_avg`, `resistance_bpm_avg`, `resistance_cem_ers_avg`, `resistance_solution_avg`, `resistance_dbl_avg`.

### 5.12 Performance and diagnostics

Stack current, power, and current efficiency (Lugo Eq 12 in its continuous form, with outlet minus inlet molar flows):

$$
I = i\,A = i\,L\,b, \qquad P = \langle V_{applied}\rangle\, I \tag{5.57}
$$

$$
CE_{acid} = \frac{F\,(\dot n^{out}_{\mathrm{H^+},acid} - \dot n^{in}_{\mathrm{H^+},acid})}{N_{Tr}\, I}, \qquad
CE_{base} = \frac{F\,(\dot n^{out}_{\mathrm{OH^-},base} - \dot n^{in}_{\mathrm{OH^-},base})}{N_{Tr}\, I} \tag{5.58}
$$

Charge diagnostics:

$$
q_s = F\sum_j z_j\,\Phi_{j,s}, \qquad \rho_s = \sum_j z_j\, C_{j,s}, \qquad \Delta J_{m,j} = J_{m,ca,j} - J_{m,an,j} \tag{5.59}
$$

$q_s$ (A m⁻²) is the net current of ions entering channel $s$ and is zero for an electroneutral formulation; $\rho_s$ is the net charge of the channel solution; $\Delta J_{m,j}$ is the flux of $j$ lost inside membrane $m$ (nonzero only under `channel_face`). Components: `current[t]`, `power[t]`, `current_efficiency_acid[t]`, `current_efficiency_base[t]`, `charge_flux_into_channel[t,x,s]`, `charge_concentration[t,x,s]`, `membrane_flux_imbalance[t,x,m,j]`.

---

## 6. Initialization and scaling

`initialize_build`:

1. Copies each inlet state along its channel and initializes the three control volumes (states held).
2. Solves the unit with the recombination extents fixed at 0 and `eq_recombination` deactivated.
3. Releases the extents and solves again with recombination.
4. Releases the inlet states; raises `InitializationError` if the last solve isn't optimal.

`calculate_scaling_factors` scales `mass_transfer_term` and the material-transfer constraints by the flow scaling times $L$, and the recombination extents by the larger of the H⁺/OH⁻ flow scaling factors. The trace (minority) H⁺/OH⁻ concentrations reach about $K_w/C \approx 10^{-11}$ mol m⁻³ after recombination. They need large user scaling factors (1e8 in the tests and the batch script) or IPOPT doesn't resolve them.

---

## 7. Usage

```python
from pyomo.environ import ConcreteModel
from idaes.core import FlowsheetBlock
import idaes.core.util.scaling as iscale
from watertap.core.solvers import get_solver
from watertap.property_models.multicomp_aq_sol_prop_pack import (
    MCASParameterBlock, ActivityCoefficientModel, DensityCalculation)
from brine_valorization.unit_models.lugo_bmed import LugoBMED

m = ConcreteModel()
m.fs = FlowsheetBlock(dynamic=False)
m.fs.props = MCASParameterBlock(
    solute_list=["Na_+", "Cl_-", "H_+", "OH_-"],
    mw_data={"H2O": 18.015e-3, "Na_+": 22.99e-3, "Cl_-": 35.45e-3,
             "H_+": 1.008e-3, "OH_-": 17.007e-3},
    charge={"Na_+": 1, "Cl_-": -1, "H_+": 1, "OH_-": -1},
    activity_coefficient_model=ActivityCoefficientModel.ideal,
    density_calculation=DensityCalculation.constant)
m.fs.stack = LugoBMED(property_package=m.fs.props, finite_elements=5)
u = m.fs.stack
u.h_leakage_factor.fix(1.95)
for ch in ["salt", "acid", "base"]:
    port = getattr(u, f"inlet_{ch}")
    port.temperature[0].fix(297.15)
    port.pressure[0].fix(101325)
    # fix port.flow_mol_phase_comp[0, "Liq", j] for H2O, Na_+, Cl_-, H_+, OH_-
# set default scaling for the flows, 1e8 on trace H+/OH- flows, then
iscale.calculate_scaling_factors(m)
u.initialize()
get_solver().solve(m)
u.report()
```

MCAS with constant density counts the solute mass in the volume. To get a volumetric flow $Q$ at concentrations $C_j$, set the water molar flow to

$$
\dot n_{\mathrm{H_2O}} = \frac{\rho_w Q - \sum_j C_j M_j Q}{M_w}
$$

`tests/test_lugo_bmed.py::build` and `lugo_batch.py::build_model` are complete working examples.

---

## 8. Batch validation harness (`lugo_batch.py`)

The Lugo experiment is a batch run with recirculating tanks (salt 2 L, acid 1 L, base 1 L; flows 15, 12.5 and 15 mL s⁻¹; 24 °C start; 600 A m⁻² for 180 min). The stack residence time (about 13 s) is much shorter than the tank time scale, so the harness treats the run as quasi-steady. Each tank $s$ holds moles $n_{j,s}$, with volume $V_s = \sum_j n_{j,s} M_j/\rho_w$ and concentrations $C_{j,s} = n_{j,s}/V_s$. At each step $k$ (step $\Delta t$):

1. Set the stack inlet molar flows to $C_{j,s} Q_s$ and the common temperature $T^k$.
2. Solve the stack, warm-started from the previous step (re-initialized if that fails).
3. Optional supply-voltage limit (`v_max`, Lugo's supply is 30 V–30 A). If $\langle V_{applied}\rangle(i_{set}) > V_{max}$, find the current density $i < i_{set}$ with $\langle V_{applied}\rangle(i) = V_{max}$ (within 0.02 V) by bisection on $\ln i$. The stack stays a constant-current model; only $i$ changes. The next step starts again from $i_{set}$.
4. Advance the tanks by forward Euler on the stack outlet − inlet flows, then re-equilibrate water in each tank:

$$
n^{k+1}_{j,s} = \max\!\left(n^k_{j,s} + (\dot n^{out}_{j,s} - \dot n^{in}_{j,s})\,\Delta t,\ 0\right)
$$

   followed by setting $C_{\mathrm{H^+}}C_{\mathrm{OH^-}} = K_w$ in the tank, with the H⁺ and OH⁻ lost converted to water.
5. Advance the temperature with a lumped heat balance on the liquid inventory:

$$
T^{k+1} = T^k + \frac{f\; I\,\min(\langle V_{cell}\rangle - V_t,\ 30\ \mathrm{V})\;\Delta t}{\sum_s m_s\, c_{p,s}}
$$

   Here $I(V_{cell} - V_t) = I^2 R_{cell}$ is the ohmic heat of the stack main circuit (Peng et al. 2024, App. D), capped at the supply's 30 V because the nearly ion-free acid and base give $V \sim 10^5$ V on the first step. $c_{p,s}$ comes from Laliberté (2009) Eqs 9–12, and $m_s$ is the tank mass. $f$ is the fraction of the heat that stays in the liquid; heat loss from the tanks is a flowsheet matter, so $f$ lumps it.

**Loop hold-up** (`holdup`, $V_h$ per loop). The liquid outside the tank (stack channels, tubing, pumps) is added to each tank initially, $V_s(0) = V_{s,0} + V_h$, at the tank composition, and is treated as well mixed with it. Reported tank volumes are $V_s - V_h$.

**Defaults:** `channel_face`, Culcasi hydration numbers, $f = 0.25$ (calibrated to the about 39 °C implied by Lugo's Fig 3b ERS-resistance trend), no voltage limit, no hold-up, and $\xi_{\mathrm{H^+}} = 1$ (the replica runs use `--leak 1.95`). The fine grid is 5 elements with a 1 min step; the coarse grid is 2 elements with a 2 min step. Each run records the tank compositions, volumes, $T$, $i$, voltages, resistances, CEs and charge fluxes to a CSV. Command-line flags select the model (`--model replica|updated`), the replica switches, the transition thickness, the IEM permittivity (`--eps-iem`), the heat fraction, the transport-number basis, the supply limit (`--v-max`, V) and the hold-up (`--holdup`, L). The calibration of the updated model with these options is in `lugo_bmed_updated.md`.

---

## 9. Electroneutrality

### 9.1 What the model does

The replica adds no neutrality constraint. Each channel's ion balances (Eq 5.34) are solved independently, so the channels can, and do, drift from $\rho_s = \sum_j z_j C_{j,s} = 0$. Lugo's paper doesn't mention electroneutrality or a coupled flux, and its code isn't public, so we can't tell whether Lugo's model drifts the same way.

### 9.2 Where the net charge comes from

In the fine-grid batch run with $\xi_{\mathrm{H^+}} = 1.95$ (before the permittivity tune, $\varepsilon_r = 60$), the tanks at 180 min hold:

| Tank | Na⁺ | Cl⁻ | H⁺ | OH⁻ | $\sum z C$ (mol m⁻³) |
|---|---|---|---|---|---|
| Salt | 4507 | 3783 | 290 | 0 | +1015 |
| Acid | 333 | 2514 | 1588 | 0 | −593 |
| Base | 3025 | 324 | 0 | 2618 | +84 |

The charge budget ($q_s$ of Eq 5.59, split by membrane and mechanism, at the batch states) shows:

1. **Migration creates no charge.** Under `channel_face` each face's transport numbers sum to 1 (Eq 5.13), so by Eq 5.17 migration carries exactly $F\sum_j z_j J^{mig}_{m,s,j} = i$ into and out of every channel. It moves the *wrong ions* ($\Delta J_{m,j} \neq 0$ changes the ion identity), but no net charge.
2. **The BPM creates no charge** with the default `selectivity` split: by Eqs 5.27–5.28, salt leakage carries $F(J_{Na} - J_{Cl}) = t_{salt}\,i$ and water splitting $F r_{ws} = (1-t_{salt})\,i$. Under `culcasi` the two layers see different splits, which is non-conservative in ion identity, but charge still balances in each channel.
3. **All the net charge is uncoupled diffusion.** Eq 5.16 has no diffusion potential, so each membrane carries a diffusion current $F\sum_j z_j J^{diff}_{m,j}$ on top of $i$:

| A m⁻² (anode → cathode) | Na⁺ | Cl⁻ | H⁺ | OH⁻ | Total |
|---|---|---|---|---|---|
| AEM, 45 min | −21.5 | +28.4 | +39.4 | 0 | **+46.3** |
| CEM, 45 min | +7.3 | −13.6 | +1.8 | +5.2 | **+0.8** |
| AEM, 135 min | −24.3 | +24.1 | +116.5 | 0 | **+116.3** |
| CEM, 135 min | +4.9 | −19.4 | +17.6 | +21.0 | **+24.1** |

So the acid loses positive charge, and the salt gains it, at 8–19 % of $i$. This is mostly H⁺ leaking through the AEM by bare diffusion, the very term that $\xi_{\mathrm{H^+}}$ amplifies. Na⁺ and Cl⁻ co-ion diffusion largely cancel in the AEM. The CEM's diffusion current is small until the base is concentrated.

### 9.3 Consequences

- The tank compositions at late times are not physical states. For example, the salt tank holds 4507 Na⁺ against 3783 Cl⁻. Every Donnan concentration and transport number is evaluated on that state.
- $\xi_{\mathrm{H^+}}$ is doing two jobs: it sets the acid loss and it injects charge. A coupled model needs it recalibrated, since H⁺ leakage then has to be accompanied by Cl⁻ (HCl leakage) or matched by Na⁺ counter-diffusion.
- The early base OH⁻ loss that Lugo and the experiment show (base CE ≈ 0.67 in the first 45 min against 0.83–0.98 here) is not produced by this formulation. The validation doc traces it to co-ion leakage at the brine face that `channel_face` hides from the product channels.

### 9.4 What has been tried

- `membrane_average` (Eq 5.14, one transport number per membrane) conserves ions but is infeasible at the start of the batch. The Na⁺ co-ion concentration in the AEM at the salt face is about 2000 mol m⁻³, so $\bar t^{AEM}_{\mathrm{Na^+}} \approx 0.09$, and migration pulls Na⁺ out of an acid that holds almost none. Migration isn't coupled to what is available.
- `salt_face` (Eq 5.15) conserves migration and sends the brine-face co-ion current out of the product channels as their own co-ions (OH⁻ from the base through the CEM, H⁺ from the acid through the AEM). It improves the base (37 % → 24 % deviation from Lugo) but worsens the acid, and leaves the diffusion charge in place.

### 9.5 The fix in `lugo_bmed_updated.py`

Neutrality should follow from the flux law, not from a constraint (adding $\sum z C = 0$ would over-specify the model or put the whole error on one ion). The updated model:

1. Replaces Eqs 5.16–5.18 with a constant-field (Goldman) Nernst–Planck flux, single-valued per membrane, whose field is set so that $F\sum_j z_j J_{m,j} = i$ in every membrane. Every channel then stays neutral if it starts neutral, and the flux can't drain a channel of an ion it doesn't hold.
2. Replaces the proportional split (Eqs 5.11–5.12) with ideal multi-ion Donnan equilibrium at each face.
3. Recalibrates $\xi_{\mathrm{H^+}}$.
4. Reports the same diagnostics, which read zero to solver tolerance.

See `lugo_bmed_updated.md`.
