# `LugoBMEDUpdated`: model reference

Steady-state, 1D, constant-current model of a bipolar membrane electrodialysis (BMED) stack. It started as a replica of Lugo et al. (2026) and replaces that paper's flux and potential equations with an electroneutral Nernst–Planck formulation and Donnan–Manning sorption.

- Code: [`lugo_bmed_updated.py`](../lugo_bmed_updated.py); Pitzer activities in [`pitzer.py`](../pitzer.py); shared helpers in [`lugo_bmed.py`](../lugo_bmed.py).
- Validation and calibration history: [`lugo_bmed_updated.md`](lugo_bmed_updated.md).

Every equation below is followed by its code location and its source. "Ours" marks a closure or numerical device of this implementation with no literature equation. Every source was checked against its PDF in the Zotero library. The *Code:* and *Source:* lines are written by [`update_code_refs_updated.py`](update_code_refs_updated.py), which must be re-run after the code changes.

## 1. Layout and conventions

One triplet, anode on the left:

```
... | AEM | salt | CEM | base | BPM [AEL | CEL] | acid | AEM | ...
```

- Three `ControlVolume1DBlock` channels, `salt`, `acid` and `base`, share one flow path $x$ of length $L$ and width $b$. There are $N_{Tr}$ identical triplets.
- Ions: $j \in$ {Na⁺, Cl⁻, H⁺, OH⁻}, with charge $z_j = \pm1$. Membranes: $m \in$ {AEM, CEM} (monopolar) and the BPM layers {AEL, CEL}.
- Counter-ions (ct) carry the opposite charge to the membrane's fixed groups: anions in AEM and AEL, cations in CEM and CEL. Co-ions (co) are the rest.
- Fluxes are per unit membrane area and positive from anode to cathode. Each monopolar membrane has an anode face and a cathode face: AEM acid | salt, CEM salt | base. Each BPM layer is evaluated at the face it touches: AEL base, CEL acid.
- $C_j$ is the bulk channel concentration and $C^m_j$ the membrane-phase concentration at a face, both per volume of water (mol m⁻³). $F$, $R$, $T$ have their usual meanings. $T$ is the salt-channel temperature.

## 2. Equations

### 2.1 Smoothing

$$
\mathrm{smax}(a,b;\varepsilon) = \tfrac12\Big(a + b + \varepsilon\sqrt{((a-b)/\varepsilon)^2 + 1}\Big), \qquad \mathrm{smin}(a,b;\varepsilon) = \tfrac12\Big(a + b - \varepsilon\sqrt{((a-b)/\varepsilon)^2 + 1}\Big) \tag{1}
$$

*Code:* [`smooth_max`](../lugo_bmed.py#L233-L235) (lugo_bmed.py L233–235), [`smooth_min`](../lugo_bmed.py#L238-L240) (lugo_bmed.py L238–240)

*Source:* ours: smooth max/min for differentiability.

### 2.2 Membrane structure

Water volume fraction $\theta_w$ and fixed-charge concentration $X$ (per volume of sorbed water), from the water mass fraction $w$, ion-exchange capacity IEC and dry polymer density $\rho_p$:

$$
\theta_{w,m} = \frac{w_m/\rho_w}{w_m/\rho_w + (1-w_m)/\rho_p}, \qquad X_m = \mathrm{IEC}_m\,\frac{1-w_m}{w_m}\,\rho_w \tag{2}
$$

*Code:* [`water_volume_fraction`](../lugo_bmed_updated.py#L726-L730) (lugo_bmed_updated.py L726–730), [`fixed_charge`](../lugo_bmed_updated.py#L732-L742) (lugo_bmed_updated.py L732–742)

*Source:* ours: volume additivity of water and dry polymer, with IEC and water content from Lugo 2026 Table 1. $X$ uses only IEC and $w$; $\rho_p$ enters only $\theta_w$.

### 2.3 Temperature dependence

Water viscosity ($t$ is the temperature in °C as a number, $\eta_w$ in mPa s):

$$
\eta_w(t) = \frac{t + 246}{(0.05594\,t + 5.2842)\,t + 137.37} \tag{3}
$$

*Code:* [`_eta_water`](../lugo_bmed_updated.py#L763-L765) (lugo_bmed_updated.py L763–765)

*Source:* Laliberté 2009, Eq 6.

Factors on the 25 °C solution diffusivities and kinematic viscosity, and on the 24 °C electrode-rinse conductivity (all equal to 1 with `has_temperature_dependence=False`):

$$
f_T = \frac{T}{298.15\ \mathrm{K}}\,\frac{\eta_w(25)}{\eta_w(t)}, \qquad f_\nu = \frac{\eta_w(t)}{\eta_w(25)}, \qquad f_{ERS} = \frac{\kappa_{ERS}(t)}{\kappa_{ERS}(24)} \tag{4}
$$

*Code:* [`diffusivity_temperature_factor`](../lugo_bmed_updated.py#L767-L777) (lugo_bmed_updated.py L767–777), [`viscosity_temperature_factor`](../lugo_bmed_updated.py#L793-L798) (lugo_bmed_updated.py L793–798), [`ers_conductivity_temperature_factor`](../lugo_bmed_updated.py#L781-L791) (lugo_bmed_updated.py L781–791)

*Source:* $f_T$: Stokes–Einstein scaling (Lugo 2026 §2.2.1 corrects for temperature but prints no equation); $f_\nu$: ours (constant density); $f_{ERS}$: McCleskey 2012, Eqs 7–8.

Water ionization constant, $K_w = 10^{-8}$ mol² m⁻⁶, or with `has_kw_temperature_dependence=True` ($T$ in K):

$$
\mathrm{p}K_w = \frac{4470.99}{T} - 6.0875 + 0.01706\,T, \qquad K_w = 10^{6-\mathrm{p}K_w}\ \mathrm{mol^2\,m^{-6}} \tag{5}
$$

*Code:* [`kw`](../lugo_bmed_updated.py#L751-L761) (lugo_bmed_updated.py L751–761)

*Source:* Harned & Robinson 1940, Table II, Eq 5a ($\Delta F^\circ = 20454.96 - 27.8506\,T + 0.078050\,T^2$ cal mol⁻¹) divided by $2.303RT$. Gives 13.995 at 25 °C (measured 13.9965).

### 2.4 Solution properties

Osmotic pressure, with osmotic coefficient $\phi = 1$:

$$
\pi_{ch} = \phi\,RT\sum_j C_{j,ch} \tag{6}
$$

*Code:* [`osmotic_pressure`](../lugo_bmed_updated.py#L894-L904) (lugo_bmed_updated.py L894–904)

*Source:* van 't Hoff relation; $\phi = 1$ is our choice.

Conductivity ($m_j$ molality in mol kg⁻¹, $I = \tfrac12\sum_j m_j$; $\lambda^0_j$, $A_j$, $B_j$ quadratic or constant in $t$, McCleskey Table 1):

$$
\Lambda_j = \lambda^0_j(t) - \frac{A_j(t)\sqrt I}{1 + B_j\sqrt I}, \qquad \kappa_{ch} = 0.1\sum_j \Lambda_j\, m_j\ \ \mathrm{S\,m^{-1}} \tag{7}
$$

*Code:* [`conductivity_solution`](../lugo_bmed_updated.py#L906-L924) (lugo_bmed_updated.py L906–924), [`MCCLESKEY_COEFFS`](../lugo_bmed.py#L202-L208) (lugo_bmed.py L202–208), [`mccleskey_conductivity`](../lugo_bmed.py#L212-L230) (lugo_bmed.py L212–230)

*Source:* McCleskey 2012, Eqs 7–8 and Table 1 (0.1 converts mS cm⁻¹ to S m⁻¹).

Single-ion activity coefficients (Pitzer, all ions monovalent, unsymmetrical-mixing terms zero; $c$ cations, $a$ anions, $Z = \sum_j m_j$). For a cation $M$:

$$
\ln\gamma_M = \mathcal F + \sum_a m_a(2B_{Ma} + Z C_{Ma}) + \sum_{c\ne M} m_c\Big(2\theta_{Mc} + \sum_a m_a\psi_{Mca}\Big) + m_{\mathrm{Cl}}m_{\mathrm{OH}}\psi_{M\,\mathrm{Cl\,OH}} + \sum_c\sum_a m_c m_a C_{ca} \tag{8}
$$

*Code:* [`ln_gamma`](../pitzer.py#L60-L113) (pitzer.py L60–113), [`ln_gamma_solution`](../lugo_bmed_updated.py#L946-L955) (lugo_bmed_updated.py L946–955), [`eq_ln_gamma_solution`](../lugo_bmed_updated.py#L971-L979) (lugo_bmed_updated.py L971–979)

*Source:* Harvie 1984, Eqs A.3b (cations) and A.3c (anions). Parameters from PHREEQC `pitzer.dat` (as shipped with Reaktoro 2.13; values identical). The 25 °C HCl and NaOH $\beta^{(0)}$, $\beta^{(1)}$, $C^\phi$ and the $\theta$, $\psi$ mixing terms equal Harvie 1984, Tables 1–2; the temperature-dependent NaCl set is Appelo 2015, Table 1. Agrees with Reaktoro to within 0.4 % (`tests/test_lugo_bmed_options.py`).

and the same with cations and anions swapped for an anion $X$. The terms are

$$
\mathcal F = -A_\phi\Big(\frac{\sqrt I}{1+b\sqrt I} + \frac2b\ln(1+b\sqrt I)\Big) + \sum_c\sum_a m_c m_a B'_{ca},\quad B = \beta^{(0)} + \beta^{(1)}g(2\sqrt I),\quad B' = \frac{\beta^{(1)}g'(2\sqrt I)}{I},\quad C = \frac{C^\phi}{2} \tag{9}
$$

*Code:* [`ln_gamma`](../pitzer.py#L60-L113) (pitzer.py L60–113)

*Source:* Harvie 1984, Eqs A.4a (with $b = 1.2$), A.4b, A.5b–A.5c ($\alpha = 2$, $\beta^{(2)} = 0$) and A.5d–A.5e (the functions $g$ and $g'$). Evaluating $g$ and $g'$ at $I + 10^{-3}$ mol kg⁻¹ instead of $I$ is ours, to keep them finite and well conditioned as $I \to 0$.

with $b = 1.2$ kg^½ mol^−½, $g(x) = 2[1-(1+x)e^{-x}]/x^2$ and $g'(x) = -2[1-(1+x+x^2/2)e^{-x}]/x^2$. Debye–Hückel slope, with the water permittivity $\varepsilon_w(t)$ and $\rho = 997$ kg m⁻³:

$$
A_\phi = \tfrac13\sqrt{2\pi N_A\rho}\;\Big(\frac{e^2}{4\pi\varepsilon_0\varepsilon_w k_B T}\Big)^{3/2}, \qquad \varepsilon_w = 87.740 - 0.40008\,t + 9.398\times10^{-4}t^2 - 1.410\times10^{-6}t^3 \tag{10}
$$

*Code:* [`a_phi`](../pitzer.py#L50-L57) (pitzer.py L50–57)

*Source:* $A_\phi$: one third of the Debye–Hückel limiting slope (Harvie 1984, p 749, which gives 0.39 at 25 °C; this code gives 0.392), written out by us with constant $\rho$. $\varepsilon_w(t)$: Malmberg & Maryott 1956, Eq 5.

Temperature dependence of the Pitzer parameters. $P$ stands for any one of $\beta^{(0)}$, $\beta^{(1)}$ or $C^\phi$ of a cation–anion pair. Each has its own constants $A_0 \dots A_5$, and $P(T)$ is that parameter's value at the solution temperature $T$. At $T = T_r = 298.15$ K every bracket vanishes, so $A_0$ is the 25 °C value:

$$
P(T) = A_0 + A_1\Big(\frac1T - \frac1{T_r}\Big) + A_2\ln\frac T{T_r} + A_3(T-T_r) + A_4(T^2-T_r^2) + A_5\Big(\frac1{T^2} - \frac1{T_r^2}\Big) \tag{11}
$$

*Code:* [`_tfun`](../pitzer.py#L44-L47) (pitzer.py L44–47), [`BINARY`](../pitzer.py#L29-L39) (pitzer.py L29–39), [`THETA`](../pitzer.py#L40) (pitzer.py L40), [`PSI`](../pitzer.py#L41) (pitzer.py L41)

*Source:* Appelo 2015, Table 1 (caption: the polynomial and $T_R$ = 298.15 K), which also lists the NaCl $\beta^{(0)}$, $\beta^{(1)}$, $C^\phi$ coefficients used here (from Pitzer et al. 1984). The temperature terms of the HCl and NaOH parameters are those of `pitzer.dat`.

### 2.5 Membrane diffusivities

Mackie–Meares obstruction factor:

$$
O_m = \frac{\theta\, e^4\,(N_A\,\theta_{w,m} X_m)^{2/3}}{16\pi^4(\varepsilon_0\varepsilon_{r,m})^2(k_BT)^2} \tag{12}
$$

*Code:* [`obstruction_factor`](../lugo_bmed_updated.py#L800-L819) (lugo_bmed_updated.py L800–819)

*Source:* Lugo 2026, Eq 2 (= Fan 2022, Eq 3b); $\theta = 5.48$ from the same sources.

Membrane-phase diffusivities. `membrane_diffusivity_model` selects one theory for every ion in every membrane phase (AEM, CEM and both BPM layers), counter-ions and co-ions alike. $\xi_{\mathrm{H^+}}$ (`h_leakage_factor`, default 1) multiplies $D^m_{\mathrm{H^+}}$ in the AEM only, in both forms.

`membrane_diffusivity_model="lugo"`: Mackie–Meares tortuosity and the electrostatic factor of Fan 2022,

$$
D^m_{j} = D_j\, f_T\,\tau_m\, e^{-O_m z_j^2}, \qquad \tau_m = \Big(\frac{\theta_{w,m}}{2-\theta_{w,m}}\Big)^2 \tag{13}
$$

*Code:* [`diffusivity_membrane`](../lugo_bmed_updated.py#L847-L886) (lugo_bmed_updated.py L847–886)

*Source:* Lugo 2026, Eq 1 (= Fan 2022, Eq 4a; Ledingham 2024a, Eq 13). $\xi_{\mathrm{H^+}}$ follows Lugo 2026 §3.1, which prints no equation.

`membrane_diffusivity_model="kamcev"` (default): Manning–Meares. Co-ions (first line) feel the polymer's electrostatic field and the tortuosity. Of the counter-ions, a fraction $f_u$ is uncondensed and moves like a co-ion; the condensed fraction $1 - f_u$ moves along the polymer chains with $\alpha_m D_j/3$ (`condensed_mobility_factor`), without the tortuosity factor (second line). $\xi_M$ is the Manning parameter and $\bar r$ the co-ion ratio (Eq 15): the mean of the two faces of the AEM or CEM, and the value at the channel face of a BPM layer (its other face is the transition region):

$$
\begin{aligned}
D^m_{co} &= D_{co}\, f_T\, \tau_m\, E_m, \\
D^m_{ct} &= D_{ct}\, f_T \Big[f_u\, \tau_m\, E_m + (1 - f_u)\,\frac{\alpha_m}{3}\Big], \qquad f_u = \frac{1/\xi_M + \bar r}{1 + \bar r}, \\
E_m &= 1 - \tfrac13 A\big(1 + 2\xi_M\bar r\big), \qquad A(s) = \sum_{(m_1,m_2)\ne(0,0)}\big[\pi(m_1^2+m_2^2) + s\big]^{-2}
\end{aligned} \tag{14}
$$

*Code:* [`diffusivity_membrane`](../lugo_bmed_updated.py#L847-L886) (lugo_bmed_updated.py L847–886), [`condensed_mobility_factor`](../lugo_bmed_updated.py#L629-L642) (lugo_bmed_updated.py L629–642), [`_manning_A`](../lugo_bmed_updated.py#L127-L128) (lugo_bmed_updated.py L127–128), [`_R2`](../lugo_bmed_updated.py#L123-L124) (lugo_bmed_updated.py L123–124)

*Source:* Kamcev 2018, Eq 17 (co-ions), Eq 16 with Eqs 14–15 (counter-ions, $D_{cond} = \alpha D/3$), Eq 13 (the function $A$) and p 5525 ($f_u$ for 1:1 electrolytes). Ours: evaluating $A$ and $f_u$ at the mean $\bar r$ of the two faces (at the channel face for a BPM layer); applying them to the BPM layers; one $f_u$ and $\alpha$ for all counter-ions of the mixed electrolyte (Kamcev treats NaCl alone); the default $\alpha = 0$; the truncated lattice sum.

Kamcev writes the argument of $A$ and $f_u$ with his $X = C^m_A/C^m_s$, the fixed charge over the sorbed salt. That is $1/\bar r$ here, so his $A(1; X/\xi)$ is $A(1 + 2\xi_M\bar r)$ and his $f_u = (X/\xi + 1)/(X + 1)$ is the $f_u$ above.

The defaults, $\alpha$ = 0.23 (AEM), 0.24 (CEM) and 0.40 (each BPM layer), are fitted to the manufacturer resistances in 0.1 N NaCl (AEM 5.1, CEM 7.5, BPM layer pair 6.4 Ω cm²), with fluxes on the swollen-membrane basis (Section 2.7). The two newer monopolar membranes give nearly the same value. The layer value lies close to Kamcev's 0.38 for AR103 (Table 2), the family of the anion-exchange layer; his 0.68 for CR61 is higher. With $\alpha$ = 0 (Manning's original limit, condensed counter-ions immobile) the model would give 13, 30 and 17 Ω cm². `lugo_bmed_updated.md` Section 3.11 has the calibration.

The lattice sum is evaluated as $\sum_{n\le30} r_2(n)/(\pi n + s)^2 + 1/(30.5\pi + s)$, where $r_2(n)$ counts the lattice points with $m_1^2 + m_2^2 = n$ (error < 2×10⁻⁴).

### 2.6 Donnan equilibrium at a membrane face

Donnan–Manning (default, `has_nonideal_donnan=True`). The co-ion ratio $r = C^m_{co}/X$ at each face solves, for a 1:1 electrolyte and $\xi_M \ge 1$,

$$
\ln r + \ln\Big(\frac1{\xi_M} + r\Big) - \frac1{1+2\xi_M r} = \ln\frac{a_{ct}\,a_{co}}{X^2}, \qquad a_{ct} = \sum_{k\in ct}\gamma_k C_k,\quad a_{co} = \sum_{k\in co}\gamma_k C_k \tag{15}
$$

*Code:* [`donnan_log_coion_ratio`](../lugo_bmed_updated.py#L826-L834) (lugo_bmed_updated.py L826–834), [`donnan_manning_homotopy`](../lugo_bmed_updated.py#L836-L841) (lugo_bmed_updated.py L836–841), [`eq_donnan_manning`](../lugo_bmed_updated.py#L993-L1012) (lugo_bmed_updated.py L993–1012), [`_activity_sums`](../lugo_bmed_updated.py#L981-L989) (lugo_bmed_updated.py L981–989)

*Source:* Kitto 2022, Eqs 16, 17, 19 and 20 (Donnan–Manning, 1:1 electrolyte, $\xi_M \ge 1$), written in $\ln r$. The continuation parameter (0 gives ideal Donnan) is ours.

with the solution activity coefficients $\gamma_k$ of Eq 8. The membrane concentrations split each total in proportion to the solution activities:

$$
C^m_j = X(1+r)\frac{\gamma_jC_j}{a_{ct}}\ \ (j\in ct), \qquad C^m_j = X r\,\frac{\gamma_jC_j}{a_{co}}\ \ (j\in co) \tag{16}
$$

*Code:* [`conc_membrane`](../lugo_bmed_updated.py#L1026-L1049) (lugo_bmed_updated.py L1026–1049)

*Source:* membrane electroneutrality $C^m_{ct} = X + C^m_{co}$ (Kitto 2022, stated with Eq 16); the split of each total by solution activity is ours.

Ideal Donnan (`has_nonideal_donnan=False`), with $C_{ct} = \sum_{ct}C_k$ and $C_{co} = \sum_{co}C_k$:

$$
C^m_j = \frac{X + \sqrt{X^2 + 4C_{ct}C_{co}}}{2}\,\frac{C_j}{C_{ct}}\ \ (j\in ct), \qquad C^m_j = \frac{2C_{ct}}{X + \sqrt{X^2+4C_{ct}C_{co}}}\,C_j\ \ (j\in co) \tag{17}
$$

*Code:* [`conc_membrane`](../lugo_bmed_updated.py#L1026-L1049) (lugo_bmed_updated.py L1026–1049), [`_donnan`](../lugo_bmed_updated.py#L935-L940) (lugo_bmed_updated.py L935–940), [`eq_donnan_ratio`](../lugo_bmed_updated.py#L1016-L1024) (lugo_bmed_updated.py L1016–1024)

*Source:* Lugo 2026, Eq 3 (= Ledingham 2024a, Eqs 18–19 with unit activity coefficients), applied to the counter- and co-ion totals; the split by bulk share is ours.

With ideal Donnan and `membrane_diffusivity_model="kamcev"`, Eq 14 still needs $r$, which then solves $r(1+r) = C_{ct}C_{co}/X^2$.

Log partition coefficient of the counter-ions at a face, used in the Donnan potential (Eq 39). Activities replace concentrations with `has_activity_potentials` (default: on with Donnan–Manning):

$$
\ln\lambda = \ln\frac{X(1+r)}{a_{ct}}\ \ \text{(Donnan–Manning)}, \qquad \ln\lambda = \ln\frac{X + \sqrt{X^2+4C_{ct}C_{co}}}{2\,C_{ct}}\ \ \text{(ideal)} \tag{18}
$$

*Code:* [`donnan_log_partition`](../lugo_bmed_updated.py#L1051-L1071) (lugo_bmed_updated.py L1051–1071)

*Source:* ours, from Eqs 15–17. The Manning membrane activity coefficient is left out: for a near-ideally selective membrane its face-to-face difference cancels the activity-gradient term of the internal diffusion potential, which the concentration-based Eq 20 does not carry either.

Transport number from the concentrations at one face:

$$
t^{m,s}_j = \frac{z_j^2 D^m_j C^m_j}{\sum_k z_k^2 D^m_k C^m_k} \tag{19}
$$

*Code:* [`trans_num_face`](../lugo_bmed_updated.py#L1073-L1088) (lugo_bmed_updated.py L1073–1088)

*Source:* Lugo 2026, Eq 4.

### 2.7 Monopolar membrane fluxes

Nernst–Planck with a constant internal field (Goldman). $\psi_m$ is the dimensionless potential drop across the membrane phase, $F(\phi_{an} - \phi_{ca})/RT$, and $g(y) = y/(1-e^{-y})$, evaluated at $y + 10^{-6}$ to stay finite at $y = 0$:

$$
J_{j,m} = \frac{\theta_{w,m}D^m_j}{\ell_m}\Big[C^m_{j,an}\,g(z_j\psi_m) - C^m_{j,ca}\,g(-z_j\psi_m)\Big] \tag{20}
$$

*Code:* [`membrane_field`](../lugo_bmed_updated.py#L1091-L1099) (lugo_bmed_updated.py L1091–1099), [`flux_ion`](../lugo_bmed_updated.py#L1101-L1118) (lugo_bmed_updated.py L1101–1118), [`_goldman`](../lugo_bmed_updated.py#L159-L162) (lugo_bmed_updated.py L159–162)

*Source:* Goldman 1943, Eq 11 (its Nernst–Planck Eq 1 integrated at constant field); the $10^{-6}$ offset is ours.

**Concentration basis.** $C^m$ from Donnan (Section 2.6) is per volume of sorbed water, the basis of the equilibrium. Fluxes per geometric membrane area, and the diffusivities $D^m$ of Eq 14, are on the swollen-membrane basis, $\theta_w C^m$ (Kamcev 2018, Results, and Supporting Information S1, where $\kappa = (F^2/RT)\sum D^m C^m$ with $C$ in mol per cm³ of swollen membrane). Every transport quantity below (Eqs 20, 26, 28, 37–39) therefore carries $\theta_w$. Eq 19 and the Donnan equations do not: the factor cancels or does not apply.

One $\psi_m$ per membrane is fixed by the current it carries, so the ion fluxes always carry exactly $i$ and the channels stay electroneutral:

$$
F\sum_j z_j J_{j,m} = i \tag{21}
$$

*Code:* [`eq_membrane_current`](../lugo_bmed_updated.py#L1120-L1130) (lugo_bmed_updated.py L1120–1130)

*Source:* ours: replaces the uncoupled diffusion + $t\,i/(zF)$ flux of Lugo 2026, Eq 7.

Counter-ion share of the current (used in the boundary layer, Eq 34):

$$
t^{mem}_{ct,m} = \frac{F}{i}\sum_{j\in ct} z_j J_{j,m} \tag{22}
$$

*Code:* [`counter_ion_current_share`](../lugo_bmed_updated.py#L1132-L1144) (lugo_bmed_updated.py L1132–1144)

*Source:* definition.

### 2.8 Water transport

Osmotic permeability of a membrane or BPM layer ($D_w$ water self-diffusion, $M_w$ molar mass of water):

$$
L_{p,m} = \frac{0.2\,\theta_{w,m} D_w f_T}{(1-\theta_{w,m})\,\ell_m}\,\frac{M_w}{\rho_w RT} \tag{23}
$$

*Code:* [`osmotic_permeability`](../lugo_bmed_updated.py#L1146-L1159) (lugo_bmed_updated.py L1146–1159)

*Source:* Lugo 2026, Eq 6; the $f_T$ factor is ours; $D_w$ from Mills 1973.

Water flux through a monopolar membrane, electro-osmosis with hydration numbers $n_{h,j}$ plus osmosis:

$$
J_{w,m} = \sum_j n_{h,j}J_{j,m} + \frac{\rho_w}{M_w}L_{p,m}(\pi_{ca} - \pi_{an}) \tag{24}
$$

*Code:* [`flux_water`](../lugo_bmed_updated.py#L1164-L1180) (lugo_bmed_updated.py L1164–1180)

*Source:* Lugo 2026, Eq 8 without the hydraulic term; electro-osmosis as Culcasi 2020, Eq 16.

### 2.9 Bipolar membrane

Limiting current of each layer. $C^{lay}_{co,s}$ is the co-ion total at the layer's face (Eq 16 or 17) and $t^*$ the counter-ion transport number there (Eq 19):

$$
D^{lay}_{\mathrm{NaCl}} = \frac{2D^{lay}_{\mathrm{Na^+}}D^{lay}_{\mathrm{Cl^-}}}{D^{lay}_{\mathrm{Na^+}} + D^{lay}_{\mathrm{Cl^-}}}, \qquad t^*_{lay} = \sum_{k\in ct}t^{lay,s}_k \tag{25}
$$

*Code:* [`bpm_layer_limiting_current`](../lugo_bmed_updated.py#L1183-L1199) (lugo_bmed_updated.py L1183–1199)

*Source:* the two-ion salt diffusivity is the 1:1 case of CRC 2016, p 5-75 ($D_{salt}$). The BPM papers use one common diffusivity instead: Strathmann 1997 (p 129), Wilhelm 2001 (p 20), Culcasi 2022 (Eqs 4–5). $t^*$ is Strathmann's counter-ion transport number (p 129), summed here over both counter-ions.

$$
i_{lim,lay} = \frac{2F\,\theta_{w,lay}D^{lay}_{\mathrm{NaCl}}\,C^{lay}_{co,s}}{\ell_{lay}\,\mathrm{smax}(2t^*_{lay}-1,\,10^{-3};\,10^{-5})}, \qquad i_{lim} = \mathrm{smin}(i_{lim,AEL},\,i_{lim,CEL};\,10^{-3}\ \mathrm{A\,m^{-2}}) \tag{26}
$$

*Code:* [`bpm_layer_limiting_current`](../lugo_bmed_updated.py#L1183-L1199) (lugo_bmed_updated.py L1183–1199), [`bpm_limiting_current`](../lugo_bmed_updated.py#L1201-L1207) (lugo_bmed_updated.py L1201–1207)

*Source:* derived from Strathmann 1997, Eqs 24, 27 and 30, with the transition-region salt set to zero (no closed form printed; same balance as Culcasi 2022, Eqs 1–16). Lugo 2026 cites Wilhelm 2001 (Eqs 18, 22) for the BPM limiting current. The smooth minimum is ours.

Share of the BPM current carried by salt ions (0 with `has_bpm_salt_leakage=False`):

$$
t_{salt} = \mathrm{smin}(1,\ i_{lim}/i;\ 10^{-5}) \tag{27}
$$

*Code:* [`bpm_salt_trans_num`](../lugo_bmed_updated.py#L1211-L1220) (lugo_bmed_updated.py L1211–1220)

*Source:* ours; Lugo 2026 §2.2.2 uses the BPM limiting current for the H⁺/OH⁻ transport numbers but prints no equation.

Na⁺ share of that current, `selectivity` (default) or `fixed` (`bpm_na_fraction`):

$$
f_{Na} = \frac{\theta_{w,AEL}D^{AEL}_{\mathrm{Na^+}}C^{AEL}_{\mathrm{Na^+}}}{\theta_{w,AEL}D^{AEL}_{\mathrm{Na^+}}C^{AEL}_{\mathrm{Na^+}} + \theta_{w,CEL}D^{CEL}_{\mathrm{Cl^-}}C^{CEL}_{\mathrm{Cl^-}}} \tag{28}
$$

*Code:* [`bpm_na_share`](../lugo_bmed_updated.py#L1222-L1235) (lugo_bmed_updated.py L1222–1235)

*Source:* `selectivity`: Ledingham 2024b, Eqs 35–36; `fixed`: ours.

Salt fluxes (base → acid) and water-splitting rate:

$$
J^{BPM}_{\mathrm{Na^+}} = f_{Na}\,t_{salt}\,\frac iF, \qquad J^{BPM}_{\mathrm{Cl^-}} = -(1-f_{Na})\,t_{salt}\,\frac iF, \qquad r_{ws} = (1-t_{salt})\frac iF \tag{29}
$$

*Code:* [`flux_bpm`](../lugo_bmed_updated.py#L1237-L1252) (lugo_bmed_updated.py L1237–1252), [`bpm_water_splitting`](../lugo_bmed_updated.py#L1254-L1256) (lugo_bmed_updated.py L1254–1256)

*Source:* Ledingham 2024b, Eq 29 ($i/F$ split), reduced by the salt share (ours).

BPM water flux (base → acid), with the two layers in series:

$$
J^{BPM}_w = \sum_j n_{h,j}J^{BPM}_j + \frac{\rho_w}{M_w}\,\frac{1}{1/L_{p,AEL} + 1/L_{p,CEL}}\,(\pi_{acid} - \pi_{base}) \tag{30}
$$

*Code:* [`flux_water_bpm`](../lugo_bmed_updated.py#L1258-L1273) (lugo_bmed_updated.py L1258–1273)

*Source:* Lugo 2026, Eq 8 applied to the BPM, layers in series (ours); electro-osmosis as Culcasi 2020, Eq 16.

### 2.10 Channel balances

Net ion flux into each channel:

$$
N_{j,salt} = J_{j,AEM} - J_{j,CEM}, \qquad N_{j,base} = J_{j,CEM} - J^{BPM}_j + \delta_{j,\mathrm{OH^-}}r_{ws}, \qquad N_{j,acid} = J^{BPM}_j - J_{j,AEM} + \delta_{j,\mathrm{H^+}}r_{ws} \tag{31}
$$

*Code:* [`flux_into_channel`](../lugo_bmed_updated.py#L1276-L1294) (lugo_bmed_updated.py L1276–1294)

*Source:* channel balances implied by the Lugo 2026, Eq 7 sign convention; water-splitting H⁺/OH⁻ from Ledingham 2024b, Eq 29.

Net water flux; each side supplies half a water molecule per split:

$$
N_{w,salt} = J_{w,AEM} - J_{w,CEM}, \qquad N_{w,base} = J_{w,CEM} - J^{BPM}_w - \tfrac12r_{ws}, \qquad N_{w,acid} = J^{BPM}_w - J_{w,AEM} - \tfrac12r_{ws} \tag{32}
$$

*Code:* [`flux_water_into_channel`](../lugo_bmed_updated.py#L1296-L1312) (lugo_bmed_updated.py L1296–1312)

*Source:* Lugo 2026, Eq 8 ($G_{split/recombination}$ term), split ½ $r_{ws}$ to each side (ours).

Mass-transfer term of each control volume (mol s⁻¹ per m of flow path), with recombination H⁺ + OH⁻ → H₂O of extent $\zeta_{ch}$ ($\nu$ = −1 for H⁺ and OH⁻, +1 for H₂O, 0 otherwise). With `has_recombination=True`, $\zeta$ is set by the water equilibrium $C_{\mathrm{H^+}}C_{\mathrm{OH^-}} = K_w$, written in a well-scaled form (concentrations in mol m⁻³):

$$
\dot n_{j,ch} = N_{j,ch}\,b\,N_{Tr} + \nu_j\zeta_{ch}, \qquad C_{\mathrm{H^+}} + C_{\mathrm{OH^-}} = \sqrt{(C_{\mathrm{H^+}} - C_{\mathrm{OH^-}})^2 + 4K_w} \tag{33}
$$

*Code:* [`_mt_rule`](../lugo_bmed_updated.py#L1351-L1363) (lugo_bmed_updated.py L1351–1363), [`nu`](../lugo_bmed_updated.py#L1349) (lugo_bmed_updated.py L1349), [`recombination_extent`](../lugo_bmed_updated.py#L1315-L1322) (lugo_bmed_updated.py L1315–1322), [`eq_recombination`](../lugo_bmed_updated.py#L1332-L1346) (lugo_bmed_updated.py L1332–1346)

*Source:* IDAES 1D control-volume balance; water equilibrium $C_{H^+}C_{OH^-} = K_w$ rearranged (same root as Ledingham 2024b, Eq 18).

### 2.11 Boundary layers

Velocity, Reynolds, Schmidt and Sherwood numbers, and boundary-layer thickness ($Q$ volumetric flow of one channel type summed over the $N_{Tr}$ triplets, $\epsilon_{sp}$ spacer porosity, $d_h$ hydraulic diameter, $D_{s,ch}$ the binary diffusivity of NaCl, HCl or NaOH):

$$
u = \frac{Q}{N_{Tr}\,b\,\delta\,\epsilon_{sp}}, \quad Re = \frac{u\,d_h}{\nu f_\nu}, \quad Sc = \frac{\nu f_\nu}{D_{s,ch}f_T}, \quad Sh = 0.43\,Re^{1/2}Sc^{1/3}, \quad \delta_{DBL} = \frac{d_h}{Sh} \tag{34}
$$

*Code:* [`velocity`](../lugo_bmed_updated.py#L1475-L1479) (lugo_bmed_updated.py L1475–1479), [`sherwood`](../lugo_bmed_updated.py#L1481-L1492) (lugo_bmed_updated.py L1481–1492), [`dbl_thickness`](../lugo_bmed_updated.py#L1494-L1496) (lugo_bmed_updated.py L1494–1496)

*Source:* Fidaleo 2005, Table 5 (spacer-filled channels, 50 < Re < 700) and its Re, Sc definitions; $\delta_{DBL} = d_h/Sh$ by definition.

Counter-ion concentration at the membrane surface over its bulk value, from the flux balance across the layer ($t^{sol}_{ct} = \sum_{ct}D_kC_k/\sum_kD_kC_k$; $t^{mem}_{ct}$ from Eq 22, 1 for the BPM layers). Faces that deplete (both salt-channel faces) use $\mathrm{smax}(1 - \Delta C/C_{ct},\,10^{-2};\,10^{-4})$; the others $1 + \Delta C/C_{ct}$:

$$
\Delta C = \frac{(t^{mem}_{ct} - t^{sol}_{ct})\,i\,\delta_{DBL}}{F\,D_{s,ch}f_T} \tag{35}
$$

*Code:* [`dbl_conc_ratio`](../lugo_bmed_updated.py#L1498-L1521) (lugo_bmed_updated.py L1498–1521)

*Source:* interface flux balance of Culcasi 2020, Eqs 24–26 (solution transport number as its Eq 25); the 0.01 floor is ours.

Boundary-layer resistance, with the conductivity linear from the bulk value $\kappa$ to the surface value $\kappa\,C^{surf}/C$ (5-point Gauss–Legendre quadrature):

$$
R_{DBL} = \delta_{DBL}\int_0^1\frac{dy}{\kappa\,[1 + (C^{surf}/C - 1)\,y]} \tag{36}
$$

*Code:* [`resistance_dbl`](../lugo_bmed_updated.py#L1523-L1533) (lugo_bmed_updated.py L1523–1533), [`_layer_resistance`](../lugo_bmed_updated.py#L1381-L1385) (lugo_bmed_updated.py L1381–1385), [`_GL_NODES`](../lugo_bmed_updated.py#L140-L146) (lugo_bmed_updated.py L140–146)

*Source:* Fidaleo 2005, Eq 18 (linear profile); Ledingham 2024a, Eqs 22–23; Gauss–Legendre quadrature is ours.

### 2.12 Resistances

Membrane conductivity at a face (diagnostic) and the effective resistance of a monopolar membrane, which includes its diffusion potential:

$$
\kappa^m = \frac{F^2}{RT}\,\theta_w\sum_j z_j^2D^m_jC^m_j, \qquad R_m = \frac{RT}{F}\,\frac{\psi_m}{i} \tag{37}
$$

*Code:* [`conductivity_membrane_face`](../lugo_bmed_updated.py#L1387-L1401) (lugo_bmed_updated.py L1387–1401), [`resistance_membrane`](../lugo_bmed_updated.py#L1403-L1415) (lugo_bmed_updated.py L1403–1415)

*Source:* $\kappa^m$: Lugo 2026, Eq 5 (= Ledingham 2024a, Eq 15); $R_m$: definition from Eq 20.

BPM resistance: the two layers with their counter-ion at $X$, plus the transition layer of thickness $2l$, which holds only water-ionization H⁺ and OH⁻ at $\sqrt{K_w}$ each (switched off with `has_bpm_transition_resistance=False`):

$$
R_{BPM} = \frac{RT}{F^2}\Big[\frac{\ell_{AEL}}{\theta_{w,AEL}D^{AEL}_{\mathrm{OH^-}}X_{AEL}} + \frac{\ell_{CEL}}{\theta_{w,CEL}D^{CEL}_{\mathrm{H^+}}X_{CEL}} + \frac{2l}{(D_{\mathrm{H^+}} + D_{\mathrm{OH^-}})\,f_T\sqrt{K_w}}\Big] \tag{38}
$$

*Code:* [`transition`](../lugo_bmed_updated.py#L1423-L1430) (lugo_bmed_updated.py L1423–1430), [`resistance_bpm`](../lugo_bmed_updated.py#L1432-L1448) (lugo_bmed_updated.py L1432–1448)

*Source:* Ledingham 2024b, Eq 28, plus the transition-region resistance of Strathmann 1997, Eqs 3–5.

Solution, end-CEM and electrode-rinse (ERS) resistances. $\beta$ is the spacer shadow factor, $\delta$ the channel thickness, and $C_{ERS}$ the ERS Na⁺ concentration:

$$
R_{sol,ch} = \frac{\beta\delta}{\kappa_{ch}}, \qquad R_{CEM@ERS} = \frac{\ell_{CEM}}{\frac{F^2}{RT}\theta_{w,CEM}D^{CEM}_{\mathrm{Na^+}}\,\frac X2\big(1 + \sqrt{1 + 4C_{ERS}^2/X^2}\big)}, \qquad R_{ERS} = \frac{\beta\,\delta_{ERS}}{\kappa_{ERS}f_{ERS}} \tag{39}
$$

*Code:* [`resistance_solution`](../lugo_bmed_updated.py#L1450-L1457) (lugo_bmed_updated.py L1450–1457), [`resistance_cem_ers`](../lugo_bmed_updated.py#L1459-L1472) (lugo_bmed_updated.py L1459–1472), [`resistance_ers`](../lugo_bmed_updated.py#L1548-L1555) (lugo_bmed_updated.py L1548–1555)

*Source:* Lugo 2026, Eq 9 ($\beta\delta/\kappa$ and $R_{CEM@ERS}$ terms); $R_{CEM@ERS}$ evaluated with Lugo 2026, Eqs 3 and 5 (ours).

Ohmic resistance outside the monopolar membranes (their voltage comes from Eq 41):

$$
R_{triplet} = R_{BPM} + \sum_{ch}R_{sol,ch} + \sum_{faces}R_{DBL}, \qquad R_{cell} = N_{Tr}R_{triplet} + 2(R_{CEM@ERS} + R_{ERS}) \tag{40}
$$

*Code:* [`resistance_triplet`](../lugo_bmed_updated.py#L1535-L1546) (lugo_bmed_updated.py L1535–1546), [`resistance_cell`](../lugo_bmed_updated.py#L1557-L1561) (lugo_bmed_updated.py L1557–1561)

*Source:* Lugo 2026, Eq 9, without $R_{AEM}$ and $R_{CEM}$ (their voltage comes from Eq 41).

### 2.13 Potentials and voltages

Donnan potentials of a monopolar membrane (sum over its two faces, anode bulk to cathode bulk; $s = +1$ for the CEM, −1 for the AEM) and its internal drop:

$$
E_{Don,m} = s\,\frac{RT}F\big(\ln\lambda_{an} - \ln\lambda_{ca}\big), \qquad V_{int,m} = \frac{RT}F\,\psi_m \tag{41}
$$

*Code:* [`potential_donnan`](../lugo_bmed_updated.py#L1567-L1585) (lugo_bmed_updated.py L1567–1585), [`voltage_iem_internal`](../lugo_bmed_updated.py#L1587-L1591) (lugo_bmed_updated.py L1587–1591)

*Source:* ours: the IEM voltage split into two Donnan potentials and the internal drop, replacing Lugo's $R_m i + (2\alpha-1)(RT/F)\ln(C_2/C_1)$.

BPM potential (activities with `has_activity_potentials`, concentrations otherwise):

$$
E_{BPM} = \frac{RT}F\ln\frac{\gamma_{\mathrm{H^+}}C_{\mathrm{H^+},acid}\;\gamma_{\mathrm{OH^-}}C_{\mathrm{OH^-},base}}{K_w} \tag{42}
$$

*Code:* [`potential_bpm`](../lugo_bmed_updated.py#L1593-L1603) (lugo_bmed_updated.py L1593–1603)

*Source:* Li 2021, Eq 11 (= Peng 2024, Eq 6 with $\alpha_{BM} = 1$); activities are our option.

Local voltages: membrane potentials $V_m$, ohmic and internal drops $V_{cell}$, applied voltage, and the stack voltage measured between the end CEMs ($V_t$ thermal voltage, default 0; $V_{el}$ electrode voltage):

$$
V_m = N_{Tr}\Big(\sum_{m}E_{Don,m} + E_{BPM}\Big), \quad V_{cell} = R_{cell}\,i + N_{Tr}\sum_mV_{int,m} + V_t, \quad V_{app} = V_{cell} + V_m + V_{el}, \quad V_{stack} = V_{cell} - V_t - 2R_{ERS}\,i + V_m \tag{43}
$$

*Code:* [`voltage_membrane_x`](../lugo_bmed_updated.py#L1605-L1615) (lugo_bmed_updated.py L1605–1615), [`voltage_cell_x`](../lugo_bmed_updated.py#L1617-L1631) (lugo_bmed_updated.py L1617–1631), [`voltage_applied_x`](../lugo_bmed_updated.py#L1633-L1639) (lugo_bmed_updated.py L1633–1639), [`voltage_stack_x`](../lugo_bmed_updated.py#L1641-L1657) (lugo_bmed_updated.py L1641–1657)

*Source:* Lugo 2026, Eqs 10–11 (grouping kept for comparison); $V_{stack}$ is ours, matching the measurement between the end CEMs (Lugo 2025 §3.3).

Reported stack quantities ($V_{app}$, $V_{cell}$, $V_{stack}$, $V_m$ and the resistances) are trapezoid averages over the discretization points $x_k$ of the normalized length:

$$
\bar\Phi = \sum_k w_k\,\Phi(x_k), \qquad w_k = \frac{x_{k+1} - x_{k-1}}{2(x_{last} - x_{first})}\ \ \text{(one-sided at the ends)} \tag{44}
$$

*Code:* [`_trapezoid_weights`](../lugo_bmed.py#L243-L253) (lugo_bmed.py L243–253), [`_avg`](../lugo_bmed_updated.py#L1661-L1664) (lugo_bmed_updated.py L1661–1664), [`voltage_applied`](../lugo_bmed_updated.py#L1669-L1673) (lugo_bmed_updated.py L1669–1673)

*Source:* ours: trapezoid rule.

### 2.14 Performance and diagnostics

$$
I = i\,L\,b, \qquad P = V_{app}\,I, \qquad CE_{acid} = \frac{F\,\Delta\dot n_{\mathrm{H^+},acid}}{N_{Tr}\,I}, \qquad CE_{base} = \frac{F\,\Delta\dot n_{\mathrm{OH^-},base}}{N_{Tr}\,I} \tag{45}
$$

*Code:* [`current`](../lugo_bmed_updated.py#L1705-L1707) (lugo_bmed_updated.py L1705–1707), [`power`](../lugo_bmed_updated.py#L1709-L1713) (lugo_bmed_updated.py L1709–1713), [`_ce`](../lugo_bmed_updated.py#L1715-L1725) (lugo_bmed_updated.py L1715–1725)

*Source:* definitions; current efficiency as Lugo 2026, Eq 12 (flow form).

where $\Delta\dot n$ is the outlet minus the inlet molar flow. Charge checks, both zero for an electroneutral solution:

$$
F\sum_j z_jN_{j,ch} = 0, \qquad \sum_j z_jC_{j,ch} = 0 \tag{46}
$$

*Code:* [`charge_flux_into_channel`](../lugo_bmed_updated.py#L1735-L1746) (lugo_bmed_updated.py L1735–1746), [`charge_concentration`](../lugo_bmed_updated.py#L1748-L1755) (lugo_bmed_updated.py L1748–1755)

*Source:* ours: charge diagnostics.

## 3. Inputs and parameters

All `Var`s are fixed at build time (change with `.fix(value)`); `Param`s are mutable.

| Component | Default | Source |
|---|---|---|
| `cell_length`, `cell_width` ($L$, $b$) | 0.551 m, 0.0376 m | $Lb$ = 207 cm² (Lugo 2026 Table 1); $b$ from Lugo's crossflow velocities |
| `num_triplets` ($N_{Tr}$) | 5 | Lugo 2026 Table 1 |
| `spacer_thickness` ($\delta$), `spacer_porosity`, `shadow_factor` ($\beta$) | 0.76 mm, 0.897, 1.55 | Lugo 2026 Table 1 |
| `hydraulic_diameter` ($d_h$), `ers_spacer_thickness` ($\delta_{ERS}$) | $2\delta$, $2\delta$ | ours; ERS channel is two stacked spacers (Lugo 2025 §3.3) |
| `membrane_thickness` (AEM/CEM/AEL/CEL) | 0.45 / 0.44 / 0.30 / 0.30 mm | Lugo 2026 Table 1 |
| `ion_exchange_capacity` | 2.5 / 2.6 / 2.37 / 2.2 mol kg⁻¹ | Lugo 2026 Table 1 |
| `water_content` ($w$) | 0.34 / 0.26 / 0.39 / 0.44 | Lugo 2026 Table 1 |
| `relative_permittivity` ($\varepsilon_r$) | 60 | used only with `membrane_diffusivity_model="lugo"`; within Fan 2022's 51–74. With fluxes on the swollen-membrane basis no $\varepsilon_r$ reproduces the manufacturer resistances ([validation doc](lugo_bmed_updated.md) §3.11) |
| `polymer_density` ($\rho_p$) | 1200 kg m⁻³ | assumption |
| `manning_parameter` ($\xi_M$) | 2 | Kitto & Kamcev 2022 §2.2.1, first approximation for commercial IEMs |
| `condensed_mobility_factor` ($\alpha$) AEM / CEM / AEL / CEL | 0.23 / 0.24 / 0.40 / 0.40 | fitted to the manufacturer resistances in 0.1 N NaCl (Lugo 2025 Table 1; [validation doc](lugo_bmed_updated.md) §3.11); Kamcev 2018 Table 2: 0.38 (AR103), 0.68 (CR61) |
| `h_leakage_factor` ($\xi_{\mathrm{H^+}}$) | 1 | 1 = no correction |
| `current_density` ($i$) | 600 A m⁻² | Lugo 2026 |
| `electrode_voltage` ($V_{el}$) | 6.3 V | fitted: measured $V_{app} - V_{stack} - 2R_{ERS}i$ ([validation doc](lugo_bmed_updated.md) §3.8) |
| `thermal_voltage` ($V_t$) | 0 | Lugo uses 0.3 V |
| `bpm_transition_thickness` ($2l$) | 4.5 nm | fitted to the measured $V_{stack}$; Strathmann 1997 gives ≈2.7 nm |
| `ers_conductivity` | Eq 7 for 0.74 m Na⁺ / 0.37 m SO₄²⁻ at 24 °C | Lugo 2026 Table 1 |
| `bpm_na_fraction` | 0.5 | used only with `bpm_salt_split=fixed` |
| `diffusivity_solution` ($D_j$, 25 °C) | Na⁺ 1.33, Cl⁻ 2.03, H⁺ 9.31, OH⁻ 5.27 ×10⁻⁹ m² s⁻¹ | CRC 2016, p 5-75 (1.334, 2.032, 9.311, 5.273, rounded) |
| `hydration_number` ($n_{h,j}$) | Na⁺ 6, Cl⁻ 8, H⁺ 1, OH⁻ 1 | Culcasi 2020, Eq 16 |
| `diffusivity_water` ($D_w$) | 2.299×10⁻⁹ m² s⁻¹ | Mills 1973 |
| `obstruction_theta` ($\theta$) | 5.48 | Lugo 2026 Eq 2 |
| `water_ionization_constant` ($K_w$) | 10⁻⁸ mol² m⁻⁶ | 10⁻¹⁴ M² |
| `kinematic_viscosity` ($\nu$, 25 °C) | 0.91×10⁻⁶ m² s⁻¹ | pure water |
| `diffusivity_channel_salt` ($D_{s,ch}$) | $2D_+D_-/(D_++D_-)$ of NaCl, HCl, NaOH | CRC 2016, p 5-75 |
| `sherwood_coefficient`, exponents | 0.43, 1/2, 1/3 | Fidaleo 2005 Table 5 |
| `ers_cation_conc` ($C_{ERS}$) | 740 mol m⁻³ | Lugo 2026 Table 1 (0.37 M Na₂SO₄) |
| `osmotic_coefficient`, `dens_water`, `mw_water` | 1, 1000 kg m⁻³, 0.018015 kg mol⁻¹ | |

## 4. Configuration options

| Option | Default | Effect |
|---|---|---|
| `finite_elements`, `transformation_method`, `transformation_scheme` | 10, finite difference, BACKWARD | discretization along $x$ (1 element gives the lumped form) |
| `has_nonideal_donnan` | True | Donnan–Manning with Pitzer activities (Eqs 8–11, 15–16); False: ideal Donnan (Eq 17) |
| `membrane_diffusivity_model` | `kamcev` | diffusivities of all ions in all membrane phases (AEM, CEM, BPM layers): `kamcev` (Eq 14) or `lugo` (Eq 13) |
| `has_activity_potentials` | None (= `has_nonideal_donnan`) | activities in Eqs 18 and 42; True needs `has_nonideal_donnan` |
| `has_temperature_dependence` | True | $f_T$, $f_\nu$, $f_{ERS}$ of Eq 4; False sets them to 1 |
| `has_kw_temperature_dependence` | False | $K_w(T)$ of Eq 5 |
| `has_recombination` | True | water equilibrium in each channel (Eq 33) |
| `has_diffusion_boundary_layer` | True | $R_{DBL}$ of Eq 36; False sets it to 0 |
| `has_bpm_salt_leakage` | True | $t_{salt}$ of Eq 27; False sets it to 0 |
| `bpm_salt_split` | `selectivity` | Eq 28, or `fixed` |
| `has_bpm_transition_resistance` | True | transition term of Eq 38 |

## 5. Usage

The property package must be MCAS with exactly the solutes Na⁺, Cl⁻, H⁺, OH⁻.

```python
from pyomo.environ import ConcreteModel
from idaes.core import FlowsheetBlock
import idaes.core.util.scaling as iscale
from watertap.core.solvers import get_solver
from watertap.property_models.multicomp_aq_sol_prop_pack import (
    MCASParameterBlock, ActivityCoefficientModel, DensityCalculation)
from brine_valorization.unit_models.lugo_bmed_updated import LugoBMEDUpdated

IONS = ["Na_+", "Cl_-", "H_+", "OH_-"]
MW = {"H2O": 18.015e-3, "Na_+": 22.99e-3, "Cl_-": 35.45e-3, "H_+": 1.008e-3, "OH_-": 17.007e-3}

m = ConcreteModel()
m.fs = FlowsheetBlock(dynamic=False)
m.fs.props = MCASParameterBlock(
    solute_list=IONS, mw_data=MW, charge={"Na_+": 1, "Cl_-": -1, "H_+": 1, "OH_-": -1},
    activity_coefficient_model=ActivityCoefficientModel.ideal,
    density_calculation=DensityCalculation.constant)
m.fs.stack = LugoBMEDUpdated(property_package=m.fs.props, finite_elements=5)
u = m.fs.stack

conc = {"salt": {"Na_+": 3000, "Cl_-": 3000, "H_+": 50, "OH_-": 1e-4},   # mol/m3
        "acid": {"Na_+": 20, "Cl_-": 1020, "H_+": 1000, "OH_-": 1e-8},
        "base": {"Na_+": 1020, "Cl_-": 20, "H_+": 1e-8, "OH_-": 1000}}
Q = 1.5e-5                                                                  # m3/s per channel
for ch in ["salt", "acid", "base"]:
    port = getattr(u, f"inlet_{ch}")
    port.temperature[0].fix(297.15)
    port.pressure[0].fix(101325)
    for j, c in conc[ch].items():
        port.flow_mol_phase_comp[0, "Liq", j].fix(c * Q)
    # constant-density MCAS counts the solute mass in the volume
    water = (1000 * Q - sum(c * MW[j] * Q for j, c in conc[ch].items())) / MW["H2O"]
    port.flow_mol_phase_comp[0, "Liq", "H2O"].fix(water)

for j in IONS:
    m.fs.props.set_default_scaling("flow_mol_phase_comp", 1e2, index=("Liq", j))
m.fs.props.set_default_scaling("flow_mol_phase_comp", 1, index=("Liq", "H2O"))
iscale.calculate_scaling_factors(m)

u.current_density.fix(600)
u.initialize()
get_solver().solve(m)
u.report()   # voltages, resistances, current efficiencies
```

- **Degrees of freedom.** Zero once the three inlets and `current_density` are fixed. The voltage is an output (constant-current mode).
- **Initialization.** `initialize()` copies the inlet states along $x$, solves without recombination, then with it. With `has_nonideal_donnan=True` these first solves use ideal Donnan and $\gamma = 1$; it then steps the continuation parameter `donnan_manning_homotopy` from 0 (ideal Donnan) to 1 (Donnan–Manning), halving the step on failure, and finally turns on the Pitzer coefficients. It raises `InitializationError` if the step falls below 1/64.
- **Scaling.** Minority H⁺/OH⁻ flows (OH⁻ in the acid, H⁺ in the base and salt) are ~$K_w/C$. Give them scaling factors of about 10⁸ (`iscale.set_scaling_factor` on each state block's `flow_mol_phase_comp`) when the channels are strongly acidic or basic, as [`lugo_batch.py`](../../analysis/lugo_bmed_validation/lugo_batch.py) does.
- **Outputs.** `voltage_applied[t]`, `voltage_stack[t]`, `voltage_membrane[t]`, `resistance_*_avg[t]`, `current_efficiency_acid[t]`, `current_efficiency_base[t]`, `power[t]`; local values such as `flux_ion[t,x,m,j]`, `conc_membrane[t,x,m,ch,j]` and `charge_flux_into_channel[t,x,ch]`.
- **Batch operation.** [`lugo_batch.py`](../../analysis/lugo_bmed_validation/lugo_batch.py) runs the stack quasi-steadily with well-mixed tanks, a heat balance and a supply-voltage limit. Reproduce the validation run with

  ```bash
  python src/brine_valorization/analysis/lugo_bmed_validation/lugo_batch.py --model updated --holdup 0.3 --out updated.csv
  ```

  (`--holdup` is in litres per loop; `lb.run(holdup=...)` takes m³.)
- **Tests.** `unit_models/tests/test_lugo_bmed_updated.py` and `test_lugo_bmed_options.py` are complete working examples.

## 6. References

- **Appelo 2014**: C.A.J. Appelo, D.L. Parkhurst, V.E.A. Post, Equations for calculating hydrogeochemical reactions of minerals and gases such as CO₂ at high pressures and temperatures, *Geochim. Cosmochim. Acta* 125 (2014) 49–67. doi:10.1016/j.gca.2013.10.003 (the PHREEQC `pitzer.dat` database paper; it does not list the Pitzer coefficients used here)
- **Appelo 2015**: C.A.J. Appelo, Principles, caveats and improvements in databases for calculating hydrogeochemical reactions in saline waters from 0 to 200 °C and 1 to 1000 atm, *Appl. Geochem.* 55 (2015) 62–71. doi:10.1016/j.apgeochem.2014.11.007 (Table 1: NaCl Pitzer parameters and their temperature function)
- **CRC 2016**: W.M. Haynes (Ed.), *CRC Handbook of Chemistry and Physics*, 97th ed., CRC Press, 2016; P. Vanýsek, Ionic conductivity and diffusion at infinite dilution, pp 5-75–5-77
- **Culcasi 2020**: A. Culcasi et al., On the modelling of an acid/base flow battery, *Appl. Energy* 277 (2020) 115576. doi:10.1016/j.apenergy.2020.115576
- **Culcasi 2022**: A. Culcasi et al., A comprehensive multi-scale model for bipolar membrane electrodialysis (BMED), *Chem. Eng. J.* 437 (2022) 135317. doi:10.1016/j.cej.2022.135317
- **Fan 2022**: H. Fan et al., Counterion mobility in ion-exchange membranes: spatial effect and valency-dependent electrostatic interaction, *ACS ES&T Eng.* 2 (2022) 1274–1286. doi:10.1021/acsestengg.1c00457
- **Fidaleo 2005**: M. Fidaleo, M. Moresi, Optimal strategy to model the electrodialytic recovery of a strong electrolyte, *J. Membr. Sci.* 260 (2005) 90–111. doi:10.1016/j.memsci.2005.01.048
- **Goldman 1943**: D.E. Goldman, Potential, impedance, and rectification in membranes, *J. Gen. Physiol.* 27 (1943) 37–60. doi:10.1085/jgp.27.1.37
- **Harned & Robinson 1940**: H.S. Harned, R.A. Robinson, A note on the temperature variation of the ionisation constants of weak electrolytes, *Trans. Faraday Soc.* 36 (1940) 973–978. doi:10.1039/TF9403600973
- **Harvie 1984**: C.E. Harvie, N. Møller, J.H. Weare, The prediction of mineral solubilities in natural waters: the Na–K–Mg–Ca–H–Cl–SO₄–OH–HCO₃–CO₃–CO₂–H₂O system to high ionic strengths at 25 °C, *Geochim. Cosmochim. Acta* 48 (1984) 723–751. doi:10.1016/0016-7037(84)90098-X
- **Kamcev 2018**: J. Kamcev, D.R. Paul, G.S. Manning, B.D. Freeman, Ion diffusion coefficients in ion exchange membranes: significance of counterion condensation, *Macromolecules* 51 (2018) 5519–5529. doi:10.1021/acs.macromol.8b00645
- **Kitto 2022**: D. Kitto, J. Kamcev, Manning condensation in ion exchange membranes: a review on ion partitioning and diffusion models, *J. Polym. Sci.* 60 (2022) 2929–2973. doi:10.1002/pol.20210810
- **Laliberté 2009**: M. Laliberté, A model for calculating the heat capacity of aqueous solutions, with updated density and viscosity data, *J. Chem. Eng. Data* 54 (2009) 1725–1760. doi:10.1021/je8008123
- **Ledingham 2024a**: J. Ledingham et al., The development and validation of a novel, parameter-free, modelling strategy for electromembrane processes, *Desalination* 576 (2024) 117386. doi:10.1016/j.desal.2024.117386
- **Ledingham 2024b**: J. Ledingham et al., The development and evaluation of a parameter-free circuit-based model of bipolar membrane electrodialysis, *Chem. Eng. J.* 497 (2024) 154895. doi:10.1016/j.cej.2024.154895
- **Li 2021**: Y. Li et al., Bipolar membrane electrodialysis for ammonia recovery from synthetic urine, *Environ. Sci. Technol.* 55 (2021) 14886. doi:10.1021/acs.est.1c05316
- **Lugo 2025**: A. Lugo et al., Operational optimization of bipolar membrane electrodialysis for acid and base production in zero liquid discharge of high-salinity brine, *Desalination* 615 (2025) 119290. doi:10.1016/j.desal.2025.119290
- **Lugo 2026**: A. Lugo et al., Bipolar membrane electrodialysis for acid and base production in high salinity desalination brine – dynamic modeling and system design evaluation, *J. Membr. Sci.* 742 (2026) 125113. doi:10.1016/j.memsci.2025.125113
- **Malmberg & Maryott 1956**: C.G. Malmberg, A.A. Maryott, Dielectric constant of water from 0° to 100 °C, *J. Res. Natl. Bur. Stand.* 56 (1956) 1–8. doi:10.6028/jres.056.001
- **McCleskey 2012**: R.B. McCleskey et al., A new method of calculating electrical conductivity with applications to natural waters, *Geochim. Cosmochim. Acta* 77 (2012) 369–382. doi:10.1016/j.gca.2011.10.031
- **Mills 1973**: R. Mills, Self-diffusion in normal and heavy water in the range 1–45°, *J. Phys. Chem.* 77 (1973) 685. doi:10.1021/j100624a025
- **Strathmann 1997**: H. Strathmann, J.J. Krol, H.-J. Rapp, G. Eigenberger, Limiting current density and water dissociation in bipolar membranes, *J. Membr. Sci.* 125 (1997) 123–142. doi:10.1016/S0376-7388(96)00185-8
- **Wilhelm 2001**: F.G. Wilhelm, I. Pünt, N.F.A. van der Vegt, M. Wessling, H. Strathmann, Optimisation strategies for the preparation of bipolar membranes with reduced salt ion leakage in acid–base electrodialysis, *J. Membr. Sci.* 182 (2001) 13–28. doi:10.1016/S0376-7388(00)00519-6
