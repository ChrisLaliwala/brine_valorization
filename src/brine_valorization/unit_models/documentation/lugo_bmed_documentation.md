# `lugo_bmed`: model documentation and code map

`LugoBMED` (`unit_models/lugo_bmed.py`) is an IDAES unit model of the bipolar membrane electrodialysis (BMED) stack model of Lugo et al. (2026), *J. Membr. Sci.* 742, 125113. Its purpose is to **replicate Lugo's model**, including its known weaknesses. A physically corrected version is planned as `lugo_bmed_updated.py` (Phase 5).

Companion documents:

| Document | Contents |
|---|---|
| `lugo_bmed_equations.md` | Lugo's printed equations (L1–L14), the closures they need, the interpretation decisions D1–D19, and their sources. The equation tags below (L1, P-L7, S-ilim, …) refer to it |
| `lugo_bmed_validation.md` | Reproduction of Lugo Figs 2–3 and the investigations behind the current defaults |
| This document | How the code is organized, what each component computes, how to use it, and the electroneutrality discussion (Section 9) |

---

## 1. Files

| File | Role |
|---|---|
| `unit_models/lugo_bmed.py` | The unit model, its option enums, and the McCleskey (2012) conductivity helper |
| `unit_models/lugo_bmed_updated.py` | Electroneutral update (Phase 5), documented in `lugo_bmed_updated.md` |
| `unit_models/tests/test_lugo_bmed_updated.py` | Tests of the update: Goldman factor, conservation and neutrality, Donnan, batch start |
| `unit_models/tests/test_lugo_bmed.py` | Unit tests: units and degrees of freedom, solves at the batch start and mid batch, charge diagnostics, conservation under `membrane_average` and `salt_face`, the replica switches, temperature dependence |
| `analysis/lugo_bmed_validation/lugo_batch.py` | Quasi-steady batch simulation of the Lugo experiment (tanks, forward Euler, heat balance) |
| `analysis/lugo_bmed_validation/heat_capacity.py` | Solution heat capacity, Laliberté (2009) Eqs 9–12 |
| `analysis/lugo_bmed_validation/lugo_targets.py` | Lugo model outputs and Fig 3a experimental points used as targets |
| `analysis/lugo_bmed_validation/score_runs.py` | Scores batch CSVs against the targets |
| `analysis/lugo_bmed_validation/plot_lugo_figs.py` | Plots Figs 2 and 3 |

---

## 2. Structure

The model is a steady-state, 1D, constant-current stack model. One triplet, with the anode on the left:

```
... | AEM | salt | CEM | base | BPM [AEL | CEL] | acid | AEM | ...
```

- **Channels.** Three WaterTAP `ControlVolume1DBlock`s, `salt`, `acid` and `base`, share one flow-path length (`cell_length`). They use the MCAS property package with components H₂O, Na⁺, Cl⁻, H⁺ and OH⁻; other solutes raise a `ConfigurationError`. Each has a component-total material balance with mass transfer, no energy balance (isothermal; the batch script sets T at the inlet), and a pressure balance with no pressure change.
- **Membranes.** Four membrane entries, `AEM`, `CEM`, `AEL` and `CEL`, indexed by `membrane_set`. Six membrane faces `(membrane, channel)` are indexed by `face_set`:

| Membrane | Anode-side channel | Cathode-side channel |
|---|---|---|
| AEM | acid (of the previous triplet) | salt |
| CEM | salt | base |
| BPM: AEL faces base, CEL faces acid | base | acid |

- **Sign convention.** Fluxes are positive from anode to cathode. A channel gains the flux of its anode-side membrane and loses that of its cathode-side membrane (equations doc, Section 6).
- **Position.** Everything is local in $x$ along the flow path, using the bulk concentrations at that $x$. Stack voltages and resistances are trapezoid length averages (`_trapezoid_weights`). `finite_elements = 1` gives the lumped model.
- **Current.** The current density `current_density[t]` is fixed and uniform along $x$ (D15). Nothing depends on the voltage, so all voltages are Expressions.

---

## 3. Configuration options

| Option | Default | Meaning |
|---|---|---|
| `finite_elements`, `collocation_points`, `transformation_method`, `transformation_scheme` | 10, 3, `dae.finite_difference`, `BACKWARD` | Discretization along the flow path |
| `material_balance_type` | `componentTotal` | IDAES material balance type |
| `transport_number_basis` | `channel_face` | Where the L4 transport numbers are evaluated (D19). `channel_face`: each channel uses the face touching it (Lugo's reading). `membrane_average`: one value per membrane; infeasible at the batch start. `salt_face`: conservative test closure (Section 9.4) |
| `iem_transport_ions` | `all_ions` | `salt_ions` restricts the IEM transport numbers to Na⁺ and Cl⁻, as Lugo's text says. Tested; worse fit |
| `has_recombination` | True | H⁺ + OH⁻ → H₂O as an equilibrium in every channel (D12) |
| `has_diffusion_boundary_layer` | True | DBL resistances in L9 (D18) |
| `has_bpm_salt_leakage` | True | BPM salt leakage from the limiting current (D8) |
| `bpm_salt_split` | `selectivity` | Na⁺/Cl⁻ split of the BPM salt current: like-charge selectivity (Ledingham), `fixed` (`bpm_na_fraction`), or `culcasi` (Culcasi 2022, 0.01/0.99 per layer) |
| `bpm_limiting_current` | `strathmann` | BPM $i_{lim}$: Strathmann 1997 per-layer form, or `bulk_salt` (the collaborator review's form, a hypothesis only) |
| `has_bpm_transition_resistance` | True | Adds the BPM transition-layer resistance (Strathmann 1997 Eqs 1–5) |
| `has_temperature_dependence` | True | Scales solution diffusivities, kinematic viscosity and ERS conductivity with T (Section 5.5) |

---

## 4. Inputs (fixed variables) and parameters

All `Var`s below are fixed at build time; the user changes them with `.fix(value)`. `Param`s are mutable.

**Geometry** (Table 1 and D14)

| Component | Default | Meaning |
|---|---|---|
| `cell_length` | 0.551 m | Flow-path length $L$ ($L b = A_{eff}$, 207.35 cm²) |
| `cell_width` | 0.0376 m | Flow-path width $b$, back-calculated from the velocity |
| `num_triplets` | 5 | $N_{Tr}$ |
| `spacer_thickness`, `spacer_porosity`, `shadow_factor` | 0.76 mm, 0.897, 1.55 | $\delta$, $\epsilon_{sp}$, $\beta$ |
| `hydraulic_diameter` | $2\delta$ | $d_h$ in the Sherwood correlation |

**Membranes** (Table 1, indexed by `membrane_set`)

| Component | AEM | CEM | AEL | CEL | Source |
|---|---|---|---|---|---|
| `membrane_thickness` (mm) | 0.45 | 0.44 | 0.30 | 0.30 | Table 1 |
| `ion_exchange_capacity` (mol kg⁻¹) | 2.5 | 2.6 | 2.37 | 2.2 | Table 1 |
| `water_content` | 0.34 | 0.26 | 0.39 | 0.44 | Table 1 |
| `permselectivity` | 0.92 | 0.99 | 0.92 | 0.95 | Table 1 |
| `relative_permittivity` | 45 | 45 | 60 | 60 | Not given by Lugo. 60 from Fan et al. 2022 (51–74). AEM/CEM tuned to Lugo Fig 3b (validation doc) |
| `polymer_density` (kg m⁻³) | 1200 | 1200 | 1200 | 1200 | D11 assumption |

**Operation and calibration**

| Component | Default | Meaning |
|---|---|---|
| `current_density[t]` | 600 A m⁻² | Uniform along $x$ |
| `h_leakage_factor` | 1 | $\xi_{\mathrm{H^+}}$, multiplier on $D^m_{\mathrm{H^+}}$ in the AEM (L-cal). The batch script uses 1.95 |
| `thermal_voltage` | 0.3 V | $V_t$ of L11 (D10) |
| `electrode_voltage` | 4.0 V | $V_{el}$ of L11 |
| `ers_conductivity` | McCleskey, 0.74 m Na⁺ / 0.37 m SO₄²⁻, 24 °C | $\kappa_{ERS}$ at 24 °C |
| `bpm_na_fraction` | 0.5 | Used only with `bpm_salt_split = fixed` |
| `bpm_coion_fraction` | 0.01 | Used only with `bpm_salt_split = culcasi` |
| `bpm_transition_thickness` | 6.7 nm | $2l$, calibrated to $R_{BPM} = 1.35\times10^{-3}$ Ω m² at 15 min (Strathmann: 2.7 nm) |

**Parameters:** `diffusivity_solution` (25 °C, infinite dilution), `charge`, `hydration_number` (Culcasi 2020: H⁺ 1, OH⁻ 1, Na⁺ 6, Cl⁻ 8), `diffusivity_water`, `dens_water`, `mw_water`, `water_ionization_constant` ($K_w = 10^{-8}$ mol² m⁻⁶), `obstruction_theta` (5.48), `osmotic_coefficient` (1), `kinematic_viscosity`, `diffusivity_channel_salt` (Nernst–Hartley NaCl/HCl/NaOH), `sherwood_*` (0.43, 1/2, 1/3), `ers_cation_conc` (740 mol m⁻³), `coion_availability_conc` (10 mol m⁻³, `salt_face` only).

**Degrees of freedom.** With the inlets fixed (molar flows of the five components, T and P for each of the three channels), the model has zero degrees of freedom.

---

## 5. Equation-to-code map

Indices: `t` time, `x` position, `m` membrane, `ch` channel, `j` ion, `lay` BPM layer.

### 5.1 Membrane structure and diffusivity

| Equation | Component | Notes |
|---|---|---|
| $\theta_w$ (5.11) | `water_volume_fraction[m]` | From $w_c$ and $\rho_p$ |
| $X_{cc}$ (5.11) | `fixed_charge[m]` | IEC per sorbed-water volume |
| L2 / P-L2 | `obstruction_factor[t,x,m]` | Mackie–Meares $O$ with $(kT)^2$ and $\varepsilon_0\varepsilon_r$, fixed charge on the swollen-membrane basis $\theta_w X_{cc}$ (D1) |
| L1, L-cal | `diffusivity_membrane[t,x,m,j]` | $D^{sol}_j\,f_T\,(\theta_w/(2-\theta_w))^2 e^{-Oz^2}$, times $\xi_{\mathrm{H^+}}$ for H⁺ in the AEM |

### 5.2 Solution properties

| Equation | Component | Notes |
|---|---|---|
| Osmotic pressure (D7) | `osmotic_pressure[t,x,ch]` | van 't Hoff, $\phi = 1$ |
| Conductivity (5.2, D6) | `conductivity_solution[t,x,ch]` | McCleskey 2012 Eqs 7–9 from MCAS molality at the channel temperature |

### 5.3 Donnan equilibrium and transport numbers

| Equation | Component | Notes |
|---|---|---|
| L3 with D3 | `conc_membrane[t,x,m,ch,j]` | Total counter-ion from L3 with the bulk counter-ion sum, split in proportion to the bulk; co-ions get $C_{ct} - X$ (written without cancellation), split likewise |
| L4 at a face | `trans_num_face[t,x,m,ch,j]` | $z^2 D^m C^m$ weights at one face |
| L4, face average | `trans_num_avg[t,x,m,j]` | Used by `membrane_average` |
| D19 selection | `tnum(t,x,m,ch,j)` (local function) | Picks the transport number for the chosen `transport_number_basis`; `tnum_salt_face` implements `salt_face` |

### 5.4 Monopolar membrane fluxes

| Equation | Component | Notes |
|---|---|---|
| P-L7, diffusion | `flux_diffusion[t,x,m,j]` | $-D^m_j (C^m_{cath} - C^m_{an})/\ell_m$; one value per membrane |
| P-L7, migration | `flux_migration[t,x,m,ch,j]` | $t_j i/(z_j F)$ **as seen by channel `ch`**; it differs between the two faces under `channel_face` |
| P-L7, total | `flux_ion[t,x,m,ch,j]` | Diffusion + migration |
| L6 | `osmotic_permeability[t,x,m]` | Scaled with $f_T$ through $D_{\mathrm{H_2O}}$ |
| L8, monopolar | `flux_water[t,x,m,ch]` | Electro-osmosis $\sum n_{h,j} J_j$ (total flux, D13) + osmosis |

### 5.5 Temperature dependence

| Quantity | Component | Form |
|---|---|---|
| $D(T)/D(25\,°C)$ | `diffusivity_temperature_factor[t,x]` | Stokes–Einstein: $(T/298.15)\,\eta_w(25)/\eta_w(T)$, $\eta_w$ from Laliberté 2009 Eq 6 |
| $\nu(T)/\nu(25\,°C)$ | `viscosity_temperature_factor[t,x]` | $\eta_w(T)/\eta_w(25)$ |
| $\kappa_{ERS}(T)/\kappa_{ERS}(24\,°C)$ | `ers_conductivity_temperature_factor[t,x]` | McCleskey |

$T$ is the salt-channel temperature at $x$ (all channels are fed at one temperature in the batch). With `has_temperature_dependence = False` all three factors are 1.

### 5.6 Bipolar membrane

| Equation | Component | Notes |
|---|---|---|
| S-ilim | `bpm_layer_limiting_current[t,x,lay]` | Strathmann 1997, from the layer's co-ion uptake at its face |
| | `bpm_limiting_current[t,x]` | Smooth min of the two layers, or the `bulk_salt` form |
| 5.4 | `bpm_salt_trans_num[t,x]` | $t_{salt} = \min(1, i_{lim}/i)$ |
| 5.4 | `bpm_na_share[t,x]` | Na⁺ share of the salt current (`selectivity` or `fixed`) |
| 5.4 | `flux_bpm[t,x,lay,j]` | Salt-ion fluxes as seen by the channel facing `lay`; different per layer only under `culcasi` |
| Ledingham *CEJ* Eq 29 | `bpm_water_splitting[t,x]` | $(1 - t_{salt})\,i/F$, adds H⁺ to the acid and OH⁻ to the base |
| L8, BPM | `flux_water_bpm[t,x,lay]` | Electro-osmosis of the leaked salt + osmosis through the two layers in series |

### 5.7 Channel balances

| Equation | Component | Notes |
|---|---|---|
| Section 6 | `flux_into_channel[t,x,ch,j]`, `flux_water_into_channel[t,x,ch]` | Net flux per membrane area. The water split by the BPM is taken half from each side |
| Section 6 | `eq_mass_transfer_{salt,acid,base}` | `mass_transfer_term = flux * cell_width * num_triplets + nu_j * recombination_extent` |
| 5.12, D12 | `recombination_extent[t,x,ch]`, `eq_recombination[t,x,ch]` | $C_H + C_{OH} = \sqrt{(C_H - C_{OH})^2 + 4K_w}$, i.e. $C_H C_{OH} = K_w$ in a well-conditioned form. Fixed to 0 at the inlet |

### 5.8 Resistances and voltages

| Equation | Component | Notes |
|---|---|---|
| L5 | `conductivity_membrane_face[t,x,m,ch]` | $F^2/(RT)\sum z^2 D^m C^m$ at a face |
| Ledingham 2024 Eq 23 | `resistance_membrane[t,x,m]` | $\int dy/\kappa$ with $\kappa$ linear between the faces, 5-point Gauss–Legendre (`_layer_resistance`) |
| Ledingham 2024 Eq 28 + Strathmann | `resistance_bpm[t,x]` | AEL and CEL counter-ion terms plus the transition layer |
| L9, solutions | `resistance_solution[t,x,ch]` | $\beta\delta/\kappa_s$ |
| L9, end membranes | `resistance_cem_ers[t,x]` | End CEM in 0.74 M Na⁺ |
| 5.7, D18 | `velocity`, `sherwood`, `dbl_thickness`, `dbl_conc_ratio`, `resistance_dbl[t,x,m,ch]` | Fidaleo & Moresi 2005, $Sh = 0.43 Re^{1/2} Sc^{1/3}$; surface/bulk ratio from $(t_m - t_{sol})\,i/(F k_m)$ |
| L9 | `resistance_triplet[t,x]`, `resistance_cell[t,x]` | $N_{Tr}\times$ triplet + 2 × (end CEM + ERS gap) |
| L10 | `potential_membrane[t,x,m]`, `potential_bpm[t,x]`, `voltage_membrane_x[t,x]` | $(2\alpha - 1)(RT/F)\ln(C_{dest}/C_{src})$ per IEM; $(RT/F)\ln(C_H C_{OH}/K_w)$ for the BPM |
| L11 | `voltage_cell_x`, `voltage_applied_x` | $V_{cell} = R_{cell} i + V_t$; $V_{applied} = V_{cell} + V_m + V_{el}$ |
| Averages | `voltage_applied`, `voltage_cell`, `voltage_membrane`, `resistance_cell_avg`, `resistance_membrane_avg`, `resistance_bpm_avg`, `resistance_cem_ers_avg`, `resistance_solution_avg`, `resistance_dbl_avg` | Trapezoid length averages |

### 5.9 Performance and diagnostics

| Quantity | Component |
|---|---|
| Stack current and power | `current[t]`, `power[t]` |
| L12 (continuous form) | `current_efficiency_acid[t]`, `current_efficiency_base[t]` |
| Net charge entering a channel, $F\sum_j z_j \Phi_{j}$ | `charge_flux_into_channel[t,x,ch]` (A m⁻²; 0 for a neutral formulation) |
| Net charge of a channel, $\sum_j z_j C_j$ | `charge_concentration[t,x,ch]` |
| Ion lost inside a membrane | `membrane_flux_imbalance[t,x,m,j]` (nonzero only under `channel_face`) |

---

## 6. Initialization and scaling

`initialize_build`:

1. Copies each inlet state along its channel and initializes the three control volumes (states held).
2. Solves the unit with the recombination extents fixed at 0 and `eq_recombination` deactivated.
3. Releases the extents and solves again with recombination.
4. Releases the inlet states; raises `InitializationError` if the last solve isn't optimal.

`calculate_scaling_factors` scales `mass_transfer_term` and the material-transfer constraints by the flow scaling times $L$, and the recombination extents by the larger of the H⁺/OH⁻ flow scaling factors. The trace (minority) H⁺/OH⁻ flows reach about $K_w/C \approx 10^{-11}$ mol m⁻³ after recombination. They need large user scaling factors (1e8 in the tests and the batch script) or IPOPT doesn't resolve them.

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
    # (water: (rho*Q - sum C_j M_j Q)/M_H2O for MCAS with constant density)
# set default scaling for the flows, 1e8 on trace H+/OH- flows, then
iscale.calculate_scaling_factors(m)
u.initialize()
get_solver().solve(m)
u.report()
```

`tests/test_lugo_bmed.py::build` and `lugo_batch.py::build_model` are complete working examples.

---

## 8. Batch validation harness (`lugo_batch.py`)

The Lugo experiment is a batch run with recirculating tanks. The harness treats it as quasi-steady. At each step:

1. Set the stack inlets to the tank concentrations and the common temperature.
2. Solve the stack, warm-started from the previous step (with a re-initialization fallback).
3. Advance the tanks by forward Euler on the outlet − inlet flows.
4. Advance the temperature with a lumped heat balance: $\sum_s m_s c_{p,s}\,dT/dt = f\,I\,\min(V_{cell} - V_t,\ 30\ \mathrm{V})$. The $c_p$ values come from Laliberté 2009, the heat path follows Peng 2024 App. D, and the supply cap of 30 V prevents a blow-up on the first step. $f = 0.25$ is calibrated to the ~39 °C implied by Lugo's ERS trend. Heat loss from the tanks is a flowsheet matter and isn't modeled here.

Defaults: $\xi_{\mathrm{H^+}} = 1.95$, `channel_face`, Culcasi hydration numbers. The fine grid is 5 elements with a 1 min step; the coarse grid is 2 elements with a 2 min step. Each run records the tank compositions, volumes, T, voltages, resistances, CEs and charge fluxes to a CSV. The command-line flags select the replica switches, the transition thickness, the IEM permittivity, the heat fraction and the transport-number basis.

---

## 9. Electroneutrality

### 9.1 What the model does

The replica adds no neutrality constraint. Each channel's ion balances are solved independently, so the channels can, and do, drift from $\sum_j z_j C_j = 0$. Lugo's paper doesn't mention electroneutrality or a coupled flux, and its code isn't public, so we can't tell whether Lugo's model drifts the same way.

### 9.2 Where the net charge comes from

In the fine-grid batch run with $\xi_{\mathrm{H^+}} = 1.95$ (before the permittivity tune, $\varepsilon_r = 60$), the tanks at 180 min hold:

| Tank | Na⁺ | Cl⁻ | H⁺ | OH⁻ | $\sum z C$ (mol m⁻³) |
|---|---|---|---|---|---|
| Salt | 4507 | 3783 | 290 | 0 | +1015 |
| Acid | 333 | 2514 | 1588 | 0 | −593 |
| Base | 3025 | 324 | 0 | 2618 | +84 |

The per-term charge budget (`charge_flux_into_channel` split by membrane and mechanism, at the batch states) shows:

1. **Migration creates no charge.** Under `channel_face` each face's transport numbers sum to 1, so migration carries exactly $i$ into and out of every channel. It moves the *wrong ions* (the membrane imbalance changes the ion identity), but no net charge.
2. **The BPM creates no charge** with the default `selectivity` split: salt leakage carries $t_{salt}\,i$ and water splitting $(1-t_{salt})\,i$. Under `culcasi` the two layers see different splits, which is non-conservative in ion identity, but charge still balances in each channel.
3. **All the net charge is uncoupled diffusion** (equations doc Section 11, item 1). P-L7 has no diffusion potential, so each membrane carries a diffusion current $F\sum_j z_j J^{diff}_j$ on top of $i$:

| A m⁻² (anode → cathode) | Na⁺ | Cl⁻ | H⁺ | OH⁻ | Total |
|---|---|---|---|---|---|
| AEM, 45 min | −21.5 | +28.4 | +39.4 | 0 | **+46.3** |
| CEM, 45 min | +7.3 | −13.6 | +1.8 | +5.2 | **+0.8** |
| AEM, 135 min | −24.3 | +24.1 | +116.5 | 0 | **+116.3** |
| CEM, 135 min | +4.9 | −19.4 | +17.6 | +21.0 | **+24.1** |

So the acid loses positive charge, and the salt gains it, at 8–19 % of $i$. This is mostly H⁺ leaking through the AEM by bare diffusion, the very term that $\xi_{\mathrm{H^+}}$ amplifies. Na⁺ and Cl⁻ co-ion diffusion largely cancel in the AEM. The CEM's diffusion current is small until the base is concentrated.

### 9.3 Consequences

- The tank compositions at late times are not physical states. For example, the salt tank holds 4507 Na⁺ against 3783 Cl⁻. Every Donnan concentration and transport number is evaluated on that state.
- $\xi_{\mathrm{H^+}}$ is doing two jobs: it sets the acid loss and it injects charge. A coupled model will need it recalibrated, probably to a smaller value, since H⁺ leakage would then have to be accompanied by Cl⁻ (HCl leakage) or matched by Na⁺ counter-diffusion.
- The early base OH⁻ loss that Lugo and the experiment show (base CE ≈ 0.67 in the first 45 min against 0.83–0.98 here) is not produced by this formulation. The validation doc traces it to co-ion leakage at the brine face that `channel_face` hides from the product channels.

### 9.4 What has been tried

- `membrane_average` (one transport number per membrane) conserves ions but is infeasible at the start of the batch. Co-ion migration drains ions the product channels don't hold, because the migration isn't coupled to what is available.
- `salt_face` conserves migration and sends the brine-face co-ion current out of the product channels as OH⁻/H⁺. It improves the base (37 % → 24 % deviation from Lugo) but worsens the acid, and leaves the diffusion charge in place (validation doc).

### 9.5 Plan for `lugo_bmed_updated.py`

Neutrality should follow from the flux law, not from a constraint (adding $\sum z C = 0$ would over-specify the model or put the whole error on one ion). The proposal is:

1. **Coupled Nernst–Planck with a Henderson (linear) profile in every membrane:**
   $J_j = -D^m_j \dfrac{\Delta C^m_j}{\ell_m} + \dfrac{t^m_j}{z_j}\left(\dfrac{i}{F} + \sum_k z_k D^m_k \dfrac{\Delta C^m_k}{\ell_m}\right)$
   with one set of $t^m_j$ per membrane (from the face-average concentrations). Then $F\sum_j z_j J_j = i$ exactly, so every channel stays neutral if it starts neutral. The diffusion potential converts bare H⁺ leakage into HCl leakage plus Na⁺ counter-transport, and makes co-ion migration self-limiting as a product channel runs out of an ion. That removes the cause of the `membrane_average` infeasibility.
2. **Single-valued fluxes.** Each membrane flux leaves one channel and enters the next, so ions are conserved across membranes (no `membrane_flux_imbalance`).
3. **Multi-ion Donnan equilibrium** in the mixed channels (replacing the proportional split, D3), so the co-ion uptake from the concentrated brine is consistent at both faces.
4. **Recalibrate** $\xi_{\mathrm{H^+}}$, and check whether the base OH⁻ loss then follows without further closures.
5. **Report the same diagnostics.** They should read zero, to solver tolerance.

Status: implemented in `lugo_bmed_updated.py` with a constant-field (Goldman) flux in place of the Henderson form of item 1. Unlike the Henderson form, it can't drain a channel of an ion it doesn't hold, so the transport numbers don't need to be evaluated at either face. See `lugo_bmed_updated.md`.
