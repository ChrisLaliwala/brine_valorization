# Equation derivation and decisions: `lugo_bmed`

**Status: Phase 1 complete; decisions D1–D18 approved (2026-12-02). Phase 2 implementation notes in Section 14; D19 needs sign-off.** This file lists the equations the unit model `unit_models/lugo_bmed.py` implements, and why. It was written before the code and is kept as the permanent record of the derivation. It has three jobs:

1. Record the equations Lugo et al. (2026) actually print (Eqs 1–14), together with Table 1 and the SI data.
2. List everything else needed to close the model: equations Lugo only cites, and the closure proposed for each one.
3. List every interpretation choice where the paper is ambiguous, so they can be reviewed before coding.

The code reference is a **separate file** in this directory, `lugo_bmed_documentation.md`, written in Phase 4 after the model is validated. It maps each equation to its Pyomo constraint name and line range in `lugo_bmed.py`, in the same format as [`claude_docs/Bipolar_and_Electrodialysis_1D_nmsu_equations.md`](../../../../claude_docs/Bipolar_and_Electrodialysis_1D_nmsu_equations.md). This file stays as the derivation record and is not overwritten.

Source tags used throughout:

| Tag | Meaning |
|---|---|
| **[L]** | Printed in Lugo et al. (2026), *J. Membr. Sci.* 742, 125113 |
| **[L-SI]** | Lugo et al. (2026) supporting information (`claude_docs/Lugo2026_supplementary_info.docx`) |
| **[R]** | `claude_docs/bmed_model_reference.pdf`: an unreviewed literature review by a collaborator. **Not authoritative.** Used only as a starting point; every item taken from it is checked against a published source (see the source audit below) |
| **[V: …]** | Value or equation verified against the published source named |
| **[C22]** | Culcasi et al. (2022), *Chem. Eng. J.* 437, 135317 (Lugo's ref. 22) |
| **[P]** | Proposed here to close the model; not in Lugo. Needs your sign-off |

---

## Contents

1. [Scope and modeling decisions already made](#1-scope-and-modeling-decisions-already-made)
2. [Stack layout and sign conventions](#2-stack-layout-and-sign-conventions)
3. [Nomenclature](#3-nomenclature)
4. [Lugo's printed equations (Eqs 1–14)](#4-lugos-printed-equations-eqs-114)
5. [Equations Lugo cites but does not print: proposed closures](#5-equations-lugo-cites-but-does-not-print-proposed-closures)
6. [Channel balances in the 1D IDAES form](#6-channel-balances-in-the-1d-idaes-form)
7. [Interpretation decisions to confirm](#7-interpretation-decisions-to-confirm)
8. [Parameters (Table 1) and derived geometry](#8-parameters-table-1-and-derived-geometry)
9. [Degrees of freedom and inputs](#9-degrees-of-freedom-and-inputs)
10. [Validation case: Figs 2 and 3 (batch, quasi-steady)](#10-validation-case-figs-2-and-3-batch-quasi-steady)
11. [Known charge-balance weaknesses of the Lugo formulation](#11-known-charge-balance-weaknesses-of-the-lugo-formulation)
12. [Open items](#12-open-items)
13. [Source audit of the [R] notes](#13-source-audit-of-the-r-notes)
14. [Phase 2 implementation notes](#14-phase-2-implementation-notes)

---

## 1. Scope and modeling decisions already made

| Decision | Choice | Notes |
|---|---|---|
| Model type | Steady-state IDAES unit model, 1D along the flow path, three `ControlVolume1DBlock`s (salt, acid, base) | Running with one finite element gives a lumped (0D) form. Lugo's paper does not say whether its stack model is lumped or discretized |
| Species | Na⁺, Cl⁻, H⁺, OH⁻, H₂O (MCAS property package) | Lugo assumes divalent ions are removed upstream |
| Temperature | Isothermal | Lugo tracks temperature rise. This is a known limitation, mostly affecting Fig 3 |
| ERS (electrode rinse) channel | Resistance term in Eq 9 only | No fourth control volume |
| Batch validation | Quasi-steady time loop outside the unit model (Section 10) | The stack residence time (~13 s) is much shorter than the tank time scale (minutes) |
| Figures to reproduce | Fig 2 (a–d) and Fig 3 (a, b) | Figs 4–10 are out of scope |
| Faithfulness | `lugo_bmed.py` follows Lugo as written, including its charge-balance weaknesses (Section 11). Fixes go into `lugo_bmed_updated.py` | |

---

## 2. Stack layout and sign conventions

Lugo's Fig 1 gives no layout. The layout below is derived from the ion directions Lugo describes (cations to the cathode through the CEM into the base, anions to the anode through the AEM into the acid, H⁺/OH⁻ from the BPM). It is the only arrangement consistent with them, and it is the standard BMED triplet (e.g. Ledingham et al. 2024, *Chem. Eng. J.* 497, 154895, Fig 2):

```
anode (+)                                                                   cathode (−)
  … | AEM | salt (S) | CEM | base (B) | BPM [AEL | interlayer | CEL] | acid (A) | AEM | salt | …
        └────────────────── one triplet ─────────────────────────────────────┘
```

- Cations move toward the cathode. Na⁺ leaves S through the CEM into B.
- Anions move toward the anode. Cl⁻ leaves S through the AEM into A.
- In the BPM, water splits at the interlayer. H⁺ leaves through the CEL into A, and OH⁻ leaves through the AEL into B.
- **Proton leakage:** H⁺ diffuses from A back into S through the AEM, as a co-ion.
- **Hydroxide leakage:** OH⁻ diffuses from B back into S through the CEM, as a co-ion.

**Sign convention [P]:** a membrane flux $J^m_j$ (mol m⁻² s⁻¹) is positive in the direction of conventional current, i.e. from the anode side to the cathode side. Each channel balance then gets $+J$ from the membrane on its anode side and $-J$ from the membrane on its cathode side. Lugo instead writes each flux as "positive if entering the channel". The two conventions give the same channel terms; using a single direction per membrane makes the charge check in Section 11 straightforward.

Indices: $j$ species, $m \in \{\mathrm{AEM}, \mathrm{CEM}, \mathrm{CEL}, \mathrm{AEL}\}$ membrane or layer, $s \in \{S, A, B\}$ channel, $x \in [0,1]$ normalized length.

---

## 3. Nomenclature

| Symbol | Units | Description |
|---|---|---|
| $C_{j,s}$ | mol m⁻³ | Bulk concentration of $j$ in channel $s$ |
| $C^{m}_{j,s}$ | mol m⁻³ | Membrane-phase concentration of $j$ in membrane $m$, at the face touching channel $s$ |
| $\langle C^m_j\rangle$ | mol m⁻³ | Average of the two face concentrations of membrane $m$ |
| $D^{sol}_j$, $D^m_j$ | m² s⁻¹ | Diffusivity in solution and in membrane $m$ |
| $t^m_j$ | – | Transport number of $j$ in membrane $m$ |
| $X_{cc}$ | mol m⁻³ | Fixed-charge concentration (per volume of sorbed water) |
| $\theta_w$ | – | Water volume fraction of the swollen membrane |
| $w_c$ | – | Water content (mass fraction of the wet membrane), Table 1 |
| IEC | mol kg⁻¹ (dry) | Ion-exchange capacity |
| $\ell_m$ | m | Membrane (or layer) thickness |
| $\varepsilon_m$ | – | Membrane relative permittivity |
| $\alpha_m$ | – | Permselectivity, Table 1 |
| $i$ | A m⁻² | Current density |
| $N_{Tr}$ | – | Number of triplets |
| $\delta$, $\beta$, $\epsilon_{sp}$ | m, –, – | Spacer thickness, shadow factor, porosity |
| $\kappa_s$, $\kappa_m$ | S m⁻¹ | Solution and membrane conductivity |
| $L_{pm}$ | m s⁻¹ Pa⁻¹ | Membrane osmotic permeability |
| $\pi_s$ | Pa | Osmotic pressure |
| $n_{h,j}$ | – | Hydration number |
| $F, R, T$ | | Faraday constant, gas constant, temperature |

---

## 4. Lugo's printed equations (Eqs 1–14)

### 4.1 Membrane diffusivity, Mackie–Meares [L Eq 1–2]

$$
D^m_j = D^{sol}_j\left(\frac{\theta_w}{2-\theta_w}\right)^2 \exp\!\left(-O\,z_j^2\right) \tag{L1}
$$

$$
O = \frac{\theta\, e^4 N_A^{2/3}}{16\pi^4 \varepsilon_m^2\, k T^2}\,(X_{cc})^{2/3} \quad\text{(as printed)}, \qquad \theta = 5.48 \tag{L2}
$$

**Notation in L2 (decision D1).** $X_{cc}$ is in the numerator, as it should be: the obstruction term is an ion–fixed-charge electrostatic energy over $kT$ at a spacing $d \sim (N_A X_{cc})^{-1/3}$ (Fan et al. 2022, Lugo ref. 57). Two typesetting issues remain. For $O$ to be dimensionless, $kT^2$ must be read as $(kT)^2$, and $\varepsilon_m$ as the absolute permittivity $\varepsilon_0\varepsilon_m$. With both, L2 is:

$$
O = \frac{\theta\, e^4 \,(N_A X_{cc})^{2/3}}{16\pi^4\,(\varepsilon_0\varepsilon_m)^2\,(kT)^2} \tag{P-L2}
$$

**Confirmed against Fan et al. (2022), Eq 3b** (read from the PDF in the Zotero library). Fan writes $A = \theta e^4 N_A^{2/3} (c^m_{fix})^{2/3} / (16\pi^4 \varepsilon^2 k_B^2 T^2)$ with $\varepsilon = \varepsilon_0\varepsilon_r$, which is exactly P-L2. Two details from Fan matter here:

- $c^m_{fix}$ is the fixed charge **per volume of swollen membrane**, not per volume of sorbed water. In terms of the water-based $X_{cc}$ of Section 5.11, $c^m_{fix} = \theta_w X_{cc}$. Donnan (L3) keeps the water-based $X_{cc}$.
- The fitted effective dielectric constants for three commercial CEMs are $\varepsilon_r = 51$–$74$, with $c^m_{fix} = 1.7$–$2.2$ M and $A = 0.34$–$0.69$. P-L2 reproduces Fan's $A$ values within 2 %.

**Proposal:** default $\varepsilon_r = 60$ for all membranes, as a parameter. The table below (computed with water-based $X_{cc}$ before this check) overstates $O$; with Fan's swollen-membrane basis and $\varepsilon_r \approx 60$, $O \approx 0.3$–$0.7$.

This keeps Lugo's $16\pi^4$. Replacing it with $16\pi^2$ (the pure Bjerrum-length form) makes $O$ about 10× larger. P-L2 is extremely sensitive to $\varepsilon_m$, and Lugo never gives a value. With $X_{cc} = 3000$–$6000$ mol m⁻³ and $T = 297$ K:

| $\varepsilon_m$ | $O$ (P-L2) | $e^{-O}$ |
|---|---|---|
| 20 | 6.5–10.3 | 0.001–0.00003 |
| 30 | 2.9–4.6 | 0.06–0.01 |
| 40 | 1.6–2.6 | 0.20–0.08 |
| 78 (water) | 0.43–0.68 | 0.65–0.51 |

**Proposal:** implement P-L2 with $\varepsilon_m$ as a fixed parameter per membrane, default $\varepsilon_r = 60$ (see the Fan check above). As a sanity check, Fan's fitted values ($\ln(D^m/D^{sol}) = b - A z^2$, their Eq 4b and Table 1) give $D^m/D^{sol} = 0.031$–$0.045$ for monovalent counter-ions in three commercial CEMs; our CEM with $\varepsilon_r = 60$ gives about 0.02. If needed, $\varepsilon_m$ can be calibrated against Fig 2b (base channel), which Lugo says is insensitive to the H⁺ adjustment.

**Proton-leakage calibration [L §3.1] (decision D2).** Lugo multiplies $D^m_{\mathrm{H^+}}$ in the AEM only. The text has two readings:

- "underpredicting … by 90–95 %" suggests the true value is $1/(1-0.95) = 20\times$ the Mackie–Meares value. ([R] Eq 11 uses 20 and attributes it to Lugo, but Lugo never prints a factor.)
- "an increase of 95 % in the H⁺ diffusion coefficient" suggests $\times 1.95$.

$$
D^m_{\mathrm{H^+},\mathrm{AEM}} \leftarrow \xi_{\mathrm{H^+}}\, D^m_{\mathrm{H^+},\mathrm{AEM}} \tag{L-cal}
$$

**Proposal:** make $\xi_{\mathrm{H^+}}$ a fixed parameter (default 1). Run both 1.95 and 20 and see which reproduces the Table A1 model column.

### 4.2 Donnan membrane-phase concentration [L Eq 3]

$$
C^m_{j} = \frac{X_{cc} + \sqrt{X_{cc}^2 + 4\,(C^{bulk}_i)^2}}{2} \tag{L3}
$$

Eq 3 is ideal Donnan equilibrium for a **single 1:1 salt**, and it gives the **counter-ion** concentration. The co-ion follows from electroneutrality inside the membrane, $C^m_{co} = C^m_{ct} - X_{cc}$ [V: Ledingham et al. 2024, *Desalination* 576, 117386, Eqs 18–19, which also give L3]. Lugo doesn't say how it applies Eq 3 to the mixed acid (HCl + NaCl) and base (NaOH + NaCl) channels (decision D3). Proposal [P], applied at each membrane face using that face's bulk channel:

1. Use the total counter-ion equivalent concentration as $C^{bulk}$: $\sum_{\text{anions}} C_{j,s}$ for the AEM, $\sum_{\text{cations}} C_{j,s}$ for the CEM. Evaluate Eq 3 for the total membrane counter-ion concentration $C^m_{ct}$.
2. Set the total co-ion concentration to $C^m_{co} = C^m_{ct} - X_{cc}$.
3. Split each total among the individual ions in proportion to their bulk fractions. For example, in the AEM facing the acid, $C^m_{\mathrm{H^+}} = C^m_{co}\cdot C_{\mathrm{H^+},A}/(C_{\mathrm{H^+},A}+C_{\mathrm{Na^+},A})$.

For a single salt, this reduces exactly to Eq 3. It isn't rigorous multi-ion Donnan, where each ion partitions by $\exp(-z_j F\Delta\phi_D/RT)$. That rigorous version is a candidate for `lugo_bmed_updated.py`.

This step sets the H⁺ co-ion concentration in the AEM at the acid face, which, together with L-cal, controls proton leakage.

### 4.3 Transport numbers [L Eq 4]

$$
t^m_j = \frac{z_j^2 D^m_j \langle C^m_j\rangle}{\sum_k z_k^2 D^m_k \langle C^m_k\rangle} \tag{L4}
$$

Proposal [P]: use the average of the two face concentrations $\langle C^m_j\rangle$. This is our choice; Lugo does not say where Eq 4 is evaluated. By construction $\sum_j t^m_j = 1$ in each monopolar membrane. This applies to the AEM and CEM. The BPM uses the closure in Section 5.4 instead, because Lugo computes its transport numbers from $i_{lim}$ rather than from Eq 4.

### 4.4 Membrane conductivity [L Eq 5] and IEM resistance [via L ref 63]

$$
\kappa_m = \frac{F^2}{RT}\sum_j z_j^2 D^m_j C^m_j \tag{L5}
$$

Printed as above (with $D^m_j$), the Nernst–Einstein (Einstein–Smoluchowski) membrane conductivity.

**Resistance.** Lugo does not print an equation for $R_m$. It says only that "the resistance of the IEMs (assuming it applies to the IELs as well) can be calculated as a function of the membrane conductivity, as presented in Ref. [63]". Ref. [63] is Ledingham et al. (2024), *Desalination* 576, 117386, Eqs 20–23:

- evaluate L5 at each membrane face with that face's Donnan concentrations, giving $\kappa_{m1}$ and $\kappa_{m2}$;
- assume $\kappa$ varies linearly across the thickness;
- integrate the resistors in series, $R_m = \int_0^{\ell_m} dy/\kappa_m(y)$.

This gives

$$
R_m = \frac{\ell_m \ln(\kappa_{m2}/\kappa_{m1})}{\kappa_{m2} - \kappa_{m1}} \tag{L-Rm, Ledingham Eq 23}
$$

Ledingham notes that a simple average of the face conductivities is not sufficient, because resistance is the reciprocal of conductivity. $R_m = \ell_m/\kappa_m$ is the limit $\kappa_{m1} \to \kappa_{m2}$. It can be well off for the AEM, which sits between concentrated salt and dilute acid.

**Proposal:** implement L-Rm for the AEM and CEM. Write it in a form that stays well defined as $\kappa_{m1} \to \kappa_{m2}$, e.g. $R_m = \ell_m / \kappa_{lm}$ with the logarithmic mean $\kappa_{lm} = (\kappa_{m2}-\kappa_{m1})/\ln(\kappa_{m2}/\kappa_{m1})$, smoothed near equality. The BPM layers use Ledingham's BPM Eq 28 instead (Section 5.6).

### 4.5 Osmotic permeability [L Eq 6]

$$
L_{pm} = \frac{0.2\,\theta_w\, D^{sol}_{\mathrm{H_2O}}}{(1-\theta_w)\,\ell_m}\cdot\frac{M_{\mathrm{H_2O}}}{\rho_w R T} \tag{L6}
$$

with $D^{sol}_{\mathrm{H_2O}} = 2.299\times10^{-9}$ m² s⁻¹, the self-diffusion coefficient of water at 25 °C [V: Mills 1973, *J. Phys. Chem.* 77, 685, Table I]. Lugo gives no value. The units of L6 come out as m s⁻¹ Pa⁻¹, which is consistent.

### 4.6 Ion flux, Nernst–Planck without diffusion potential [L Eq 7]

As printed, per channel:

$$
J_j = D^m_j\,\frac{C^m_{j,ch2}-C^m_{j,ch1}}{\ell_m} + \frac{(t_{j,m_1}-t_{j,m_2})\, i}{z_j F} \tag{L7}
$$

**Reading of the migration term (decision D4).** Lugo's text: "$t_{j,m}$ of the specific ion within the IEMs present in the channel of focus … ($m_1$ = membrane 1 and $m_2$ = membrane 2)". So $m_1$ and $m_2$ are the **two membranes bounding a channel**, not the two faces of one membrane. The term is the classic ED channel balance: the ion enters through one membrane and leaves through the other. (The [R] notes, Eqs 18–20, read $t_{ch1}-t_{ch2}$ as the transport number at the two faces of one membrane.) Under that reading, migration would vanish whenever the two faces are alike, which is unphysical. Proposal: write the flux per membrane, in the anode→cathode convention of Section 2:

$$
J^m_j = \underbrace{-D^m_j\,\frac{C^m_{j,\text{cath}} - C^m_{j,\text{an}}}{\ell_m}}_{\text{diffusion}} \;+\; \underbrace{\frac{t^m_j\, i}{z_j F}}_{\text{migration}} \tag{P-L7}
$$

Here "an" and "cath" are the membrane faces touching the anode-side and cathode-side channels. Summing over the two membranes bounding a channel recovers Lugo's $(t_{j,m_1} - t_{j,m_2})\,i/(z_jF)$ exactly.

For anions $z_j<0$, so migration is negative, i.e. toward the anode. That is the physical direction.

### 4.7 Water flux [L Eq 8]

$$
G_{\text{total}} = G_{\text{eosm}} - \left(G_{\text{osm}} - G_{\text{hyd}}\right) + G_{\text{split/recomb}} \tag{L8}
$$

Lugo neglects hydraulic flow ($G_{\text{hyd}} = 0$) because channel pressures are equal. The closures are in Section 5.5.

### 4.8 Stack resistance [L Eq 9]

$$
R_{cell} = N_{Tr}\left(R_{\mathrm{CEM}} + R_{\mathrm{AEM}} + R_{\mathrm{BPM}} + \beta\delta\left[\frac{1}{\kappa_A}+\frac{1}{\kappa_B}+\frac{1}{\kappa_S}\right] + \sum R_{DBL}\right) + 2\left(R_{\mathrm{CEM@ERS}} + \frac{\beta\delta}{\kappa_{ERS}}\right) \quad [\Omega\,\mathrm{m^2}] \tag{L9}
$$

The last term is the two end CEMs plus the ERS channels.

### 4.9 Membrane potential and applied voltage [L Eq 10–11]

$$
V_m = N_{Tr}\,(E_{\mathrm{CEM}} + E_{\mathrm{AEM}} + E_{\mathrm{BPM}}) \tag{L10}
$$

$$
V_{applied} = (R_{cell}\, i + V_t) + V_m + V_{el} = V_{cell} + V_m + V_{el},\qquad V_{el} = 4.0\ \mathrm{V} \tag{L11}
$$

### 4.10 Current efficiency and SEC [L Eq 12–13]

Batch:

$$
CE = \frac{F\left[C_{out}V_{out} - C_{in}V_{in}\right]}{N_{Tr}\, i\, A_{eff}\, t_{op}} \tag{L12}
$$

Continuous: replace the volumes $V$ with flows $Q$ and drop $t_{op}$.

$$
SEC = \frac{\int_0^{t} I\,V_{cell}\,dt}{(C_{out}-C_{in})\,V_{tank}\,MW} \tag{L13}
$$

Lugo uses $V_{cell}$ in Eq 13. Decision D9: use $V_{cell}$ as printed or $V_{applied}$? Proposal: compute both and report Lugo's.

### 4.11 Triplet count [L Eq 14]

$N_{Tr} = Q_{design}/(u\,b_{sp}\,\delta\,\epsilon_{sp})$. Only needed for continuous design, so it is not used in Figs 2–3. I'll include it as an optional helper.

---

## 5. Equations Lugo cites but does not print: proposed closures

| # | Quantity | Lugo's source | Proposed closure | Status |
|---|---|---|---|---|
| 5.1 | $D^{sol}_j$ | Literature values at 25 °C, adjusted for T and ionic strength [32–39] | Values (×10⁻⁹ m² s⁻¹): Na⁺ 1.33, Cl⁻ 2.03, H⁺ 9.31, OH⁻ 5.27, the standard infinite-dilution values (Lugo cites the CRC Handbook [35]). [V: McCleskey et al. 2012 Table 1 λ⁰ at 25 °C through Nernst–Einstein, $D = RT\lambda^0/(z^2F^2)$, gives 1.35, 2.05, 9.30, 5.23, within 1 %]. Isothermal at 24 °C, so no Arrhenius correction. **No ionic-strength correction at first** (Lugo doesn't give the method) | [P], D5 |
| 5.2 | $\kappa_s$ (solution conductivity) | McCleskey et al. 2012 [43] | McCleskey Eqs 7–9: $\kappa_s = \sum_j \lambda_j m_j$, $\lambda_j = \lambda^0_j(T) - A_j(T)\sqrt{I}/(1+B_j\sqrt{I})$, $I = \tfrac12\sum m_j z_j^2$, with molalities $m_j$. Coefficients in 5.2 below | [L], D6 |
| 5.3 | $\pi_s$ (osmotic pressure) | NaCl: Mistry & Lienhard [46]. HCl, NaOH: Wang et al. [45] | $\pi_s = \phi_s\,R T \sum_j C_{j,s}$ (van 't Hoff with osmotic coefficient). Start with $\phi=1$; add a Pitzer-type $\phi(m)$ for NaCl if the water flux matters (Fig C1 volume change) | [P], D7 |
| 5.4 | BPM transport numbers and $i_{lim}$ | Strathmann [62], Culcasi [22], Ledingham [24] | See 5.4 below | [P], D8 |
| 5.5 | Water-flux terms | Text only | See 5.5 below | [P] |
| 5.6 | $R_{\mathrm{BPM}}$ | "thickness of transition layer [62,73], flat profile [24,30,74]" | Ledingham et al. 2024 Eq 28 (the "flat concentration profile" source): $R_{\mathrm{BPM}} = \frac{RT}{F^2}\left(\frac{\ell_{AEL}}{D^{AEL}_{\mathrm{OH^-}}C^{AEL}_{\mathrm{OH^-}}} + \frac{\ell_{CEL}}{D^{CEL}_{\mathrm{H^+}}C^{CEL}_{\mathrm{H^+}}}\right)$, with the counter-ion concentration equal to the layer's fixed charge and $D$ from L1. This is L5 applied to each layer with only its counter-ion present | [L], via [24] |
| 5.7 | $R_{DBL}$ (diffusion boundary layer) | [75–77] | Fidaleo & Moresi 2005 method with a Fidaleo Table 5 Sherwood correlation; see 5.7 below | [L via 76], D18 |
| 5.8 | $E_{\mathrm{CEM}}, E_{\mathrm{AEM}}$ | Activity-coefficient based [30, 78] | $E_m = (2\alpha_m - 1)\frac{RT}{F}\ln\frac{a_{\pm,1}}{a_{\pm,2}}$ (the standard permselective membrane potential, using $\alpha_m$ from Table 1). Mean activity of the salt on each side; start with $\gamma=1$. Lugo says these are negligible (<2 % of $V_m$) | [P] |
| 5.9 | $E_{\mathrm{BPM}}$ | ΔpH [26, 79, 80] | $E_{\mathrm{BPM}} = \frac{RT\ln 10}{F}(\mathrm{pH}_B - \mathrm{pH}_A) = 0.0591\,\Delta\mathrm{pH}$ at 25 °C [V: Li et al. 2021, *Environ. Sci. Technol.* 55, 14886, Eq 11, Lugo ref. 83]. Smooth form: $E_{\mathrm{BPM}} = \frac{RT}{F}\ln\frac{C_{\mathrm{H^+},A}\,C_{\mathrm{OH^-},B}}{K_w}$ | [L via 83] |
| 5.10 | $V_t$ (thermal voltage) | [83, 84], "estimated from solution temperature" | **Still unclear after reading both sources.** In both [83] (Li et al. 2021, Eq 10) and [84] (Biesheuvel et al. 2022), the thermal voltage is $U_T = RT/F \approx 0.0256$ V, and it appears only as a factor inside the solution ohmic drop $U_j = i L_j U_T / (F \sum_k z_k^2 c_k D_k)$. That drop is already in $R_{cell}$ through $\kappa_s$. Neither source has a separate additive "thermal voltage", and Fig 3a shows about 0.3 V. Proposal: a fixed parameter $V_t$, default 0.3 V (read from Fig 3a), reported separately so it can be zeroed | **Gap**, D10 |
| 5.11 | $\theta_w$, $X_{cc}$ from manufacturer data | [49–56] | See 5.11 below | [P], D11 |
| 5.12 | Water recombination $\mathrm{H^+ + OH^- \to H_2O}$ in channels | Mentioned in the Eq 8 discussion | Instantaneous equilibrium in each channel: a reaction-extent variable $\xi_s(x)$ plus $C_{\mathrm{H^+}}C_{\mathrm{OH^-}} = K_w$. This matters in S (H⁺ from the AEM meets OH⁻ from the CEM) and in B (H⁺ leakage through the CEM) | [P], D12 |

### 5.2 McCleskey et al. (2012) conductivity coefficients [L via 43]

From McCleskey Table 1. $\lambda$ is in mS kg cm⁻¹ mol⁻¹, $T$ in °C, and the result $\kappa = \sum\lambda_j m_j$ is in mS cm⁻¹ (×0.1 for S m⁻¹):

| Ion | $\lambda^0(T)$ | $A(T)$ | $B$ |
|---|---|---|---|
| Na⁺ | $0.003763T^2 + 0.8770T + 26.23$ | $0.000227T^2 + 1.141T + 32.07$ | 1.7 |
| Cl⁻ | $0.003817T^2 + 1.337T + 40.99$ | $0.00613T^2 + 0.9469T + 22.01$ | 1.5 |
| H⁺ | $-0.01414T^2 + 5.355T + 224.2$ | $-0.00918T^2 + 1.842T + 39.23$ | 0.3 |
| OH⁻ | $0.003396T^2 + 2.925T + 121.3$ | $0.009933T^2 + 0.1086T + 35.90$ | 0.01 |

At 25 °C these give $\lambda^0_{\mathrm{H^+}} = 349$ and $\lambda^0_{\mathrm{OH^-}} = 199$, matching the values Lugo quotes in §3.1 (350 and 198).

**Validity caveat.** McCleskey fitted these for $I \le 1$ mol kg⁻¹. The salt channel here starts near 4 mol kg⁻¹. At 24 °C, extrapolated, they give:

| Solution | McCleskey $\kappa$ (mS cm⁻¹) | Typical handbook value (approximate) |
|---|---|---|
| NaCl 1 m | 83 | ≈ 86 |
| NaCl 3.76 m | 278 | ≈ 200–215 |
| HCl 1 m | 340 | ≈ 330 |
| HCl 2 m | 641 | ≈ 560 |
| NaOH 1 m | 177 | ≈ 175–200 |

So McCleskey over-predicts the concentrated salt channel by about 30 %. The salt channel's share of $R_{cell}$ is small in Fig 3b, so this matters little. `lugo_bmed.py` uses McCleskey as Lugo did. A better high-concentration correlation can go into the updated model.

**Molality** is needed as input: $m_j = C_j / (\rho_s w_{\mathrm{H_2O}})$, where $w_{\mathrm{H_2O}}$ is the water mass fraction. With MCAS's constant-density option this is approximate; see D16.

### 5.4 BPM closure [P] (decision D8)

Lugo: BPM transport numbers are "determined through the method presented in [22, 62], which account for $i_{lim}$ in the BPM", with an extra OH⁻/Cl⁻ selectivity factor from Ledingham [24].

**What Ledingham et al. (2024) actually do.** I checked the Zotero copy. Ledingham assumes **total exclusion** of salt ions from the BPM, so $J_{BPM} = i/F$ (their Eq 29). Their selectivity factor is the **like-charge selectivity** of their Eqs 35–36. It sets how the current carried by one charge class (counter-ions, or co-ions) splits among the ions of that class:

$$
S_{i\in ct} = \frac{z_i C_i D_i}{\sum_{k\in ct} z_k C_k D_k}, \qquad S_{i\in co} = \frac{z_i C_i D_i}{\sum_{k\in co} z_k C_k D_k}
$$

They apply it in the monopolar membranes, together with an "intrinsic" transport number $t_{m,0}$ for counter-ions vs co-ions (their Eqs 30–32). So the "OH⁻/Cl⁻ selectivity factor" Lugo borrows is most likely this $S_i$. Applied to the BPM, it means the BPM salt current $t^{BPM}_{salt}\,i$ is split between OH⁻-side and Cl⁻-side carriers in proportion to $z C D$ in the layer. That replaces the fixed $f_{\mathrm{Na}}$ below.

Proposal:

$$
i_{lim} = \frac{2\,F\, D^{m}_{\mathrm{NaCl}}\, C^{m}_{co}}{\delta^m\,(2t^* - 1)}, \qquad D^m_{\mathrm{NaCl}} = \frac{2 D^m_{\mathrm{Na^+}} D^m_{\mathrm{Cl^-}}}{D^m_{\mathrm{Na^+}}+D^m_{\mathrm{Cl^-}}} \tag{S-ilim}
$$

[V: Strathmann et al. 1997, *J. Membr. Sci.* 125, 123, Eqs 24, 29–32, Lugo ref. 62.] Strathmann gets $i_{lim}$ by setting the salt concentration in the BPM transition region to zero in Eq 32. That requires $c^{mtr} = X$ in Eqs 30–31, which gives S-ilim. The symbols are:

- $\delta^m$: thickness of **one** monopolar layer (not the whole BPM).
- $C^m_{co} = c^{mb}_{\mathrm{Na^+}} - X$: the Donnan **co-ion** concentration in the layer at its outer surface (L3 with Eq 27).
- $t^*$: the counter-ion transport number of the layer.
- $D^m_{\mathrm{NaCl}}$: the salt diffusion coefficient in the layers.

Check: Strathmann's Fig 12 example ($X = 1.5$ M, $c^b = 0.5$ M, $\delta^m = 100$ µm, $t^* = 0.99$, $D = 7\times10^{-11}$ m² s⁻¹) gives 20.8 A m⁻² from S-ilim. Strathmann reports 2.09 mA cm⁻² (20.9 A m⁻²).

Two choices remain [P]:

- Strathmann treats a symmetric BPM. For our asymmetric layers (Table 1), evaluate S-ilim with each layer's own properties and co-ion concentration, and take the smaller value (the layer that depletes first). The alternative is the average.
- $t^*$ comes from L4 applied to the layer. Strathmann doesn't define $D_{\mathrm{NaCl}}$; the harmonic mean above is the standard binary-salt (Nernst–Hartley) diffusivity.

The form previously taken from [R] Eq 24, $i_{lim} = D^{sol} F\,\bar C/(\ell_{BPM}/2)$, is **not** Strathmann's: it uses solution diffusivity and bulk concentration and drops $(2t^*-1)$.

Then the BPM salt leakage is $t^{BPM}_{salt} = \min(1, i_{lim}/i)$, smoothed. The non-salt share is $t^{BPM}_{\mathrm{H^+}} = t^{BPM}_{\mathrm{OH^-}} = 1 - t^{BPM}_{salt}$. The salt share splits between cations and anions. **Direction (corrected):** cations move toward the cathode and anions toward the anode. The BPM sits as base | AEL | CEL | acid with the anode on the base side. So salt leakage carries:

- Na⁺ from B, across the BPM, into A, with share $f_{\mathrm{Na}}\, t^{BPM}_{salt}$. The acid becomes contaminated with Na⁺.
- Cl⁻ from A, across the BPM, into B, with share $(1-f_{\mathrm{Na}})\, t^{BPM}_{salt}$. The base becomes contaminated with Cl⁻.

An earlier draft of this section had both directions reversed.

$f_{\mathrm{Na}}$ follows Ledingham's like-charge selectivity idea: $f_{\mathrm{Na}} = D^{BPM}_{\mathrm{Na^+}}\bar C_{\mathrm{Na^+}} / (D^{BPM}_{\mathrm{Na^+}}\bar C_{\mathrm{Na^+}} + D^{BPM}_{\mathrm{Cl^-}}\bar C_{\mathrm{Cl^-}})$, using the co-ion concentrations in the layers the ions must cross (Na⁺ in the AEL at the B face, Cl⁻ in the CEL at the A face). There is an option to fix it at 0.5. [R] Eqs 25–28 use 0.01/0.99; this is Culcasi et al. 2022 Eqs 6–11 (Lugo ref [22]). It is available as `bpm_salt_split = culcasi` (correction added in Phase 3; see the validation doc).

**Water splitting:** H⁺ flux into A $= t^{BPM}_{\mathrm{H^+}}\, i/F$ and OH⁻ flux into B $= t^{BPM}_{\mathrm{OH^-}}\, i/F$. This avoids adding both a generation term $i/F$ and a separate CEL migration term for H⁺ (a double count that appears in [R] Eqs 35–38). It matches Ledingham et al. 2024 (*Chem. Eng. J.*) Eq 29, $J_{BPM} = i/F$ [V]. At $i \gg i_{lim}$ this reduces to Lugo's "$i/F$ water splitting".

BPM ion diffusion through the layers is neglected at first. Decision: include it via Mackie–Meares on CEL/AEL, or not?

### 5.5 Water-flux closures [P]

For each monopolar membrane $m$:

$$
J^m_{\mathrm{H_2O}} = \underbrace{\sum_j n_{h,j}\,J^{m}_{j}}_{\text{electro-osmosis}} \;-\; \underbrace{\frac{\rho_w}{M_{\mathrm{H_2O}}} L_{pm}\,(\pi_{\text{an}} - \pi_{\text{cath}})}_{\text{osmosis, toward higher }\pi}
$$

in mol m⁻² s⁻¹, using the Section 2 direction convention.

**Hydration numbers.** Lugo prints no values; it cites Marcus [33] for ion properties. The values in [R] (Na⁺ 6, Cl⁻ 8, H⁺ 1, OH⁻ 1) do **not** match Marcus (2015, *Ions in Solution and their Solvation*, Wiley). Marcus's infinite-dilution values (Tables 4.7–4.9) are:

| Ion | Diffraction (Table 4.7) | QM-MM first shell (Table 4.8) | Electrostriction / compressibility / entropy (Table 4.9) |
|---|---|---|---|
| Na⁺ | 4–8 | 5.4 | 2.9 / 3.9 / 3.0 |
| Cl⁻ | 5.3–8 | 5.6 | 1.7 / 2.1 / 2.3 |
| H⁺ | 3.1–4 (as H₃O⁺) | – | 2.6 / – / 4.0 |
| OH⁻ | – | 3.7 | 2.3 / 6.6 / 5.9 |

Marcus also notes that hydration numbers fall at high concentration as the shells overlap (his Eq 4.42). That matters at 3.7 M. Proposal (decision D17): use one consistent set, the Table 4.9 electrostriction column (Na⁺ 2.9, Cl⁻ 1.7, H⁺ 2.6, OH⁻ 2.3), as fixed parameters. The alternative is the QM-MM first-shell values (Na⁺ 5.4, Cl⁻ 5.6, OH⁻ 3.7, H⁺ ≈ 3–4). These only affect water transport, i.e. the tank volumes in SI Fig C1, which can be used to pick between them.

Note:

- Using the total ion flux (migration plus diffusion) for electro-osmosis is a choice. The alternative is migration only (decision D13).

For the BPM:

- Water consumed by splitting: $(t^{BPM}_{\mathrm{H^+}}\, i/F)$ mol m⁻² s⁻¹ in total, supplied half from A and half from B. This split is our assumption [P]; Lugo doesn't say.
- BPM osmosis between A and B uses L6 with the BPM layer properties.

### 5.7 Diffusion boundary layer [L via 75–77]

Lugo includes $\sum R_{DBL}$ in Eq 9 and cites refs 75–77 without giving an equation.

**What the cited sources do** (read from the Zotero copies):

- **Fidaleo & Moresi 2005** (*J. Membr. Sci.* 260, 90; ref. 76) give the full method in their Eq 17 and Table 3. Rohman et al. 2010 (*Chem. Eng. J.* 162, 466; ref. 75) use the same structure for HCl recovery. The method has five parts:
  - The stack resistance is $R = (R_c + R_{fc,D} + R_D + R_{fa,D} + R_a + R_{fa,C} + R_C + R_{fc,C})N_{cell} + 2R_{ERS}$. That is one boundary-layer resistance on each side of each membrane, the same structure as Lugo Eq 9.
  - Each resistance is $R_k = \int dx/\chi$ (their Eq 18), integrated over a linear concentration profile across the boundary layer.
  - The surface concentration comes from the current: $c_{s} = c_b \pm \frac{(t_m - t)}{F k_m}\,j$, where $t_m$ and $t$ are the ion's transport numbers in the membrane and in solution.
  - The mass-transfer coefficient is $k_m = Sh\,D_B/d_e$, from a Sherwood correlation.
  - With equivalent conductance $\Lambda = A_0 + \beta_1\sqrt{c}$, the integral has the closed form in their Table 3, $R_f = \frac{2D_BF}{j A_0 (t_m - t)}\ln\!\left[\frac{A_0+\beta_1\sqrt{c_b}}{A_0+\beta_1\sqrt{c_s}}\cdot\frac{\sqrt{c_s}}{\sqrt{c_b}}\right]$ (per unit area).
- **Sherwood correlations** (Fidaleo Table 5, all for spacer-filled ED cells):

  | Correlation | Range | Source in Fidaleo |
  |---|---|---|
  | $Sh = 0.43\,Re^{1/2}Sc^{1/3}\,(d_e/d_{eR})$ | $50 < Re < 700$ | their ref. 52 |
  | $Sh = 1.9\,Re^{1/2}Sc^{1/3}\,(h/\Delta l)$ | $300 < Re < 2000$ | their ref. 51 |
  | $Sh = 8.09\,Re^{0.13}Sc^{1/3}\,(h/\Delta l)$ | $100 < Re < 300$ | their ref. 37 |
  | $Sh = 0.53\,Re^{1/2}Sc^{1/3}$ | $10 < Re < 25$ | Fidaleo's own fit |

- **Pawlowski et al. 2014** (*J. Membr. Sci.* 471, 72; ref. 77) measure DBL thicknesses by chronopotentiometry in RED cells. They find that spacers thin the DBL and that entrance effects matter. They give no correlation for our geometry, and their velocities (≤ about 2 cm s⁻¹) are well below our 10–12 cm s⁻¹.
- The earlier [R] correlation ($b_1 = 0.29$, $b_2 = 0.5$) and Culcasi 2020 Eq 2 ($b_1$ missing, woven spacer, $Re<30$) are not used.

**Proposal (decision D18).** Follow Fidaleo's method, which is what Lugo's citations point to:

1. A boundary layer on each face of each monopolar membrane (4 per triplet: AEM-salt, AEM-acid, CEM-salt, CEM-base), plus the two faces of the BPM (acid and base).
2. $\delta_{DBL} = d_h/Sh$, with $Sh = 0.43\,Re^{1/2}Sc^{1/3}$, the Fidaleo Table 5 correlation whose range covers our $Re$. Taking $d_h \approx 2\delta_{sp}$, $Re \approx 150$–$200$ in all three channels. The geometry factor $d_e/d_{eR}$ is set to 1 because it is unknown for the Veolia spacer. For the salt channel this gives $Sh \approx 50$ and $\delta_{DBL} \approx 30$ µm.
3. Surface concentration from $c_s = c_b \pm (t_m - t_{sol})\,i/(F k_m)$, using L4 for $t_m$ and solution transport numbers from $z^2 D C$.
4. $R_{DBL} = \delta_{DBL}/\kappa_{lm}$, with $\kappa_{lm}$ the logarithmic mean of $\kappa_s$ at the bulk and surface concentrations. This is the same linear-profile integral as Fidaleo's Eq 18 (and Ledingham's Eq 23), with McCleskey's $\kappa$ in place of Fidaleo's two-term $\Lambda$.
5. **On by default.** Lugo includes it. A switch turns it off.

$Sh$ and $\delta_{DBL}$ can be overridden. The geometry transfer from another spacer is a known uncertainty. Fig 3b (solution resistances $10^{-5}$–$10^{-4}$ Ω m²) gives a check on its size.

**Phase 3 note.** At $t = 0$ the acid and base hold only $10^{-4}$ mol m⁻³, so $\kappa_A$ and $\kappa_B$ are near zero and the solution and DBL resistances, and the voltage, are huge for the first time step. The mass balances are unaffected in constant-current mode. Lugo's Fig 3 starts at 15 min, presumably for this reason.

### 5.11 Membrane water fraction and fixed charge [P] (decision D11)

Table 1 gives IEC (mmol g⁻¹ dry) and water content $w_c$ (mass fraction of the wet membrane), but not the dry polymer density. Proposal:

$$
X_{cc} = \mathrm{IEC}\cdot\frac{1-w_c}{w_c}\cdot \rho_w \qquad [\mathrm{mol\ per\ m^3\ of\ sorbed\ water}]
$$

This needs no polymer density. For example, CEM: $2.6\times(0.74/0.26)\times1000 = 7400$ mol m⁻³.

$$
\theta_w = \frac{w_c/\rho_w}{w_c/\rho_w + (1-w_c)/\rho_{p}}
$$

with $\rho_p$ (dry polymer density) a parameter, default 1200 kg m⁻³. Any route from IEC to a volumetric fixed charge needs some polymer or wet-membrane density.

---

## 6. Channel balances in the 1D IDAES form

Each channel is an IDAES `ControlVolume1DBlock` with molar flow basis. In the code these will be `salt`, `acid` and `base`. The `mass_transfer_term` per unit normalized length is:

$$
\frac{dF_{j,s}}{dx} = L\,b\,N_{Tr}\;\Phi_{j,s}(x) \;+\; \nu_j\,L\,b\,N_{Tr}\,\xi_s(x)
$$

Here $L$ is the flow-path length and $b$ the flow-path width (Section 8, $L\,b = A_{eff}$). $\Phi_{j,s}$ is the net flux into channel $s$, and $\xi_s$ is the recombination extent from 5.12, with $\nu = -1$ for H⁺ and OH⁻ and $+1$ for H₂O.

With the Section 2 convention, where the anode-side membrane adds and the cathode-side membrane removes:

| Channel | Anode-side membrane (adds $+J$) | Cathode-side membrane (adds $-J$) |
|---|---|---|
| S (salt) | AEM (from the A of the previous triplet) | CEM |
| B (base) | CEM | BPM-AEL side |
| A (acid) | BPM-CEL side | AEM |

So $\Phi_{j,S} = J^{AEM}_j - J^{CEM}_j$, $\Phi_{j,B} = J^{CEM}_j - J^{BPM\to B}_j$, $\Phi_{j,A} = J^{BPM\to A}_j - J^{AEM}_j$.

The BPM terms are written directly from 5.4:

- B gains OH⁻: $-J^{BPM\to B}_{\mathrm{OH^-}} = +t_{\mathrm{OH^-}} i/F$, because OH⁻ moves toward the anode.
- B gains Cl⁻ and loses Na⁺ by BPM salt leakage.
- A gains H⁺ and Na⁺, and loses Cl⁻.

The membrane-phase concentrations use the bulk channel concentration at the same $x$. In the lumped (one-element) limit this is the channel-average concentration. Concentration polarization enters only as the $R_{DBL}$ resistance, as in Lugo.

---

## 7. Interpretation decisions to confirm

| ID | Question | Proposal |
|---|---|---|
| D1 | Eq 2 notation: $kT^2$ and $\varepsilon_m$ | Read as $(kT)^2$ and $\varepsilon_0\varepsilon_m$ (P-L2), confirmed by Fan et al. 2022 Eq 3b. Fixed charge on swollen-membrane basis $c^m_{fix} = \theta_w X_{cc}$; $\varepsilon_r = 60$ default (Fan: 51–74) |
| D2 | H⁺ leakage factor: ×1.95 or ×20? | Parameter $\xi_{\mathrm{H^+}}$; test both against Table A1 |
| D3 | Donnan (Eq 3) in mixed channels | Total counter-ion, then a proportional split (4.2) |
| D4 | Meaning of $t_{m_1} - t_{m_2}$ in Eq 7 | The two membranes bounding the channel (P-L7) |
| D5 | $D^{sol}$ ionic-strength correction | None at first |
| D6 | Solution conductivity | McCleskey (2012) as Lugo did (5.2). Over-predicts concentrated NaCl by about 30 %; note it and revisit in the updated model |
| D7 | Osmotic coefficient | $\phi = 1$ first |
| D8 | BPM $i_{lim}$ and transport numbers | Strathmann-type $i_{lim}$, $t_{salt} = i_{lim}/i$, salt split by Ledingham-style like-charge selectivity (5.4) |
| D9 | SEC uses $V_{cell}$ or $V_{applied}$ | Compute both |
| D10 | Thermal voltage $V_t$ | Parameter, default 0.3 V from Fig 3a; the cited sources only use $RT/F$ inside the ohmic drop |
| D11 | $X_{cc}$, $\theta_w$ without polymer density | 5.11, $\rho_p = 1200$ kg m⁻³ |
| D12 | H⁺/OH⁻ recombination in channels | Include as an equilibrium (5.12) |
| D13 | Electro-osmosis driven by total flux or migration only | Total flux |
| D14 | Flow-path geometry of the bench stack | Back-calculated from velocity (Section 8) |
| D15 | Current distribution along $x$ in constant-current mode | Uniform $i$ (Section 9) |
| D16 | Molality for McCleskey with MCAS constant density | Compute $m_j$ from $C_j$ and the water mass fraction at $\rho = 1000$ kg m⁻³, or add a NaCl density correlation |
| D17 | Hydration numbers for electro-osmosis | Marcus 2015 Table 4.9 electrostriction set (Na⁺ 2.9, Cl⁻ 1.7, H⁺ 2.6, OH⁻ 2.3); alternative QM-MM first shell (5.5) |
| D18 | DBL closure | Fidaleo & Moresi 2005 method, $Sh = 0.43Re^{1/2}Sc^{1/3}$ ($50<Re<700$), on by default (5.7) |

---

## 8. Parameters (Table 1) and derived geometry

**Solutions (batch experiment) [L Table 1]**

| | Salt | Acid | Base | ERS |
|---|---|---|---|---|
| Flowrate (m³ s⁻¹) | 1.5×10⁻⁵ | 1.25×10⁻⁵ | 1.5×10⁻⁵ | 2.25×10⁻⁵ |
| Crossflow velocity (cm s⁻¹) | 11.7 | 9.75 | 11.7 | 17.4 |
| Initial conc. (mol m⁻³) | Na⁺ = Cl⁻ = 3756, H⁺ = OH⁻ = 10⁻⁴ | Na⁺ = Cl⁻ = H⁺ = OH⁻ = 10⁻⁴ | Na⁺ = Cl⁻ = H⁺ = OH⁻ = 10⁻⁴ | Na⁺ = 370, SO₄²⁻ = 370 (as printed: not charge balanced, used for $\kappa_{ERS}$ only) |
| Initial tank volume (L) | 2 | 1 | 1 | – |
| Temperature (°C) | 24 | | | |

**Membranes [L Table 1]**

| | CEM (CR63TP) | AEM (AR103TP) | BPM-CEL (CR61N) | BPM-AEL (AR103N-BP) |
|---|---|---|---|---|
| Thickness (cm) | 0.044 | 0.045 | 0.03 | 0.03 |
| IEC (mmol g⁻¹ dry) | 2.6 | 2.5 | 2.2 | 2.37 |
| Water content | 26 % | 34 % | 44 % | 39 % |
| Permselectivity | 99 % | 92 % | 95 % | 92 % |

The membrane length (25.40 cm) and width (22.86 cm) apply to all membranes. Effective area: 207.35 cm².

**Spacer and stack:** thickness 0.076 cm, porosity 89.7 %, shadow factor 1.55, 5 triplets, 600 A m⁻², 10 psi (11 psi ERS).

**Derived geometry (D14).** $L \times W = 580.6$ cm² is almost 3× $A_{eff}$, and the velocity is inconsistent with flow across the full width. Taking $u = Q/(N_{Tr}\, b\, \delta\, \epsilon_{sp})$ gives a flow-path width $b = 3.76$ cm and length $A_{eff}/b = 55.1$ cm. That fits the tortuous-path Veolia MK1 spacer shown in SI Fig E1. Proposal: the unit model takes $b$ and $L$ as inputs, and the bench case uses $b = 3.76$ cm, $L = 55.1$ cm. Acid at 9.75 cm s⁻¹ checks out with the same $b$. Velocity matters only for $R_{DBL}$ (Sh) here.

**Plausibility check.** At 100 % current efficiency, 180 min at 600 A m⁻² over 5 × 207.35 cm² makes 6.96 mol of H⁺. That would give about 7,000 mol m⁻³ in a 1 L acid tank. Lugo's model reaches 1,771 mol m⁻³ (Table A1), so its average CE is about 25 %, and the saturating curve in Fig 2 suggests leakage (H⁺ back through the AEM) nearly balances generation by 180 min. If $A_{eff}$ were the total area, the 100 %-CE ceiling would be 1,390 mol m⁻³, *below* Lugo's result. So $A_{eff}$ must be per membrane.

---

## 9. Degrees of freedom and inputs

Unknowns at each $x$ are the IDAES state variables for 3 channels × 5 components, plus the following algebraic variables:

- membrane-phase concentrations: 4 ions × (2 faces × 2 monopolar membranes + 2 BPM faces)
- $D^m_j$, $t^m_j$, $\kappa_m$, $R_m$
- fluxes per membrane
- $\kappa_s$, $\pi_s$
- $i_{lim}$, $t^{BPM}$
- recombination extents
- local resistance and voltage terms

Each of these has one defining equation, so they add no degrees of freedom.

**Inputs to fix (unit-level DOF):**

| Group | Variables |
|---|---|
| Inlets (×3 channels) | Molar flows of Na⁺, Cl⁻, H⁺, OH⁻, H₂O; T; P |
| Electrical | $i$ (constant-current mode, as in the batch experiment). Constant-voltage mode is an option: fix $V_{applied}$, $i$ becomes free |
| Geometry | $N_{Tr}$, $L$, $b$, $\delta$, $\epsilon_{sp}$, $\beta$ |
| Membranes (×4) | $\ell_m$, IEC, $w_c$, $\alpha_m$, $\varepsilon_m$, $\rho_p$ |
| Calibration | $\xi_{\mathrm{H^+}}$, $f_{\mathrm{Na}}$ (BPM salt split), $V_t$, $V_{el}$ (4 V) |
| ERS | $\kappa_{ERS}$ (or its composition), $\delta_{ERS}$ |
| Constants | $D^{sol}_j$, $n_{h,j}$, $\lambda_j$ coefficients, $K_w$, $\theta = 5.48$ |

Since $i$ is uniform along $x$ (one current per stack in constant-current mode), the local voltage varies along $x$. The stack voltage is the length-average. In constant-voltage mode the local $i(x)$ would vary; in constant-current mode $i$ is the fixed average and is treated as uniform. Constant-current is simpler and is what the experiment uses (D15, proposed: uniform $i$).

---

## 10. Validation case: Figs 2 and 3 (batch, quasi-steady)

**Batch loop [P].** Tanks $s \in \{S, A, B\}$ with volume $V_s(t)$ and moles $n_{j,s}(t)$. At each step:

1. Set the unit inlets to the tank concentrations $C_{j,s} = n_{j,s}/V_s$, using the Table 1 flows, $i = 600$ A m⁻² and $T = 24$ °C.
2. Solve `lugo_bmed`, starting from the previous step's solution.
3. Update the tanks with a forward-Euler step (or RK2 if the step size matters): $\frac{dn_{j,s}}{dt} = F^{out}_{j,s} - F^{in}_{j,s}$ and $\frac{dV_s}{dt} = Q^{out}_s - Q^{in}_s$.
4. Use a step $\Delta t$ of about 1 min, so about 180 solves. Check convergence with $\Delta t = 0.5$ min.

For each step, record:

- Fig 2: $C_{\mathrm{H^+},A}$, $C_{\mathrm{OH^-},B}$
- Fig 3a: $V_{cell}$, $V_m$, $V_t$, $V_{el}$, $V_{applied}$
- Fig 3b: $R_{\mathrm{CEM}}, R_{\mathrm{AEM}}, R_{\mathrm{BPM}}, R_{\mathrm{CEM,ERS}}$ and the solution resistances
- tank volumes (SI Fig C1)
- the charge diagnostics (Section 11)

The stack hold-up is about 0.2 L per channel. It is optionally added to the tank volumes.

**Targets [L-SI Table A1]** (mol m⁻³):

| t (min) | Acid, exp. | Acid, Lugo model | Base, exp. | Base, Lugo model |
|---|---|---|---|---|
| 0 | 0 | 0 | 0 | 0 |
| 45 | 705.5 | 1,009.6 | 933.3 | 966.9 |
| 90 | 1,242.3 | 1,480.1 | 1,529.3 | 1,498.8 |
| 135 | 1,513.5 | 1,691.2 | 1,860.4 | 1,771.9 |
| 180 | 1,772.2 | 1,770.8 | 1,949.4 | 1,895.8 |

The "Lugo model" column is the adjusted-leakage model (Fig 2c/d). The unadjusted curve (Fig 2a) reaches about 2,050 mol m⁻³ at 180 min (read off the figure).

Fig 3a targets: $V_{applied}$ about 17.5 V falling to about 14.5 V; $V_{cell}$ about 9.5 V falling to about 6 V; $V_m$ about 4.0–4.5 V; $V_{el} = 4$ V; $V_t$ about 0.3 V.

Fig 3b (Ω m²) is read off the figure: BPM about 1.4×10⁻³ falling to 1.0×10⁻³, CEM about 7×10⁻⁴ falling to 5×10⁻⁴, AEM about 4×10⁻⁴ falling to 2×10⁻⁴. Solutions are on the order of 10⁻⁵–10⁻⁴.

**Pass criterion [P]:** reproduce the Table A1 Lugo-model column within about 10 %, and the Fig 3a voltages within about 15 %. The isothermal assumption may limit the Fig 3 match.

---

## 11. Known charge-balance weaknesses of the Lugo formulation

These are deliberately **kept** in `lugo_bmed.py` and reported by diagnostic expressions $\sum_j z_j \Phi_{j,s}$ per channel. They are the subject of the check-in after Phase 4.

1. **Uncoupled diffusion.** P-L7 has no diffusion-potential term. Migration carries exactly $i$ through each membrane, since $\sum_j t_j = 1$, but diffusion carries an unbalanced current $F\sum_j z_j D^m_j\,\Delta C^m_j/\ell_m$. The fix discussed earlier adds $\frac{t^m_j}{z_j}\sum_k z_k D^m_k \Delta C^m_k/\ell_m$ to each flux. That is full Nernst–Planck with a linear (Henderson) profile; it adds no variables. With it, $F\sum_j z_j J^m_j = i$ in every membrane, and every channel stays neutral.
2. **Proton leakage as a bare H⁺ flux.** Without item 1, H⁺ leaking through the AEM carries net positive charge into S. With item 1 it becomes HCl leakage. The $\xi_{\mathrm{H^+}}$ calibration would then need to be redone against Table A1.
3. **BPM salt leakage split.** With $f_{\mathrm{Na}}\ne 0.5$, or any split not tied to $t^{BPM}$, the BPM current isn't $i$. The closure in 5.4 conserves charge by construction ($t_{salt} + t_{\mathrm{H^+}} = 1$ on each side).
4. **Proportional Donnan split (D3)** isn't true multi-ion equilibrium.
5. **No neutrality constraint is added.** Forcing $\sum z C = 0$ would over-specify the model or push the error onto one ion.

---

## 12. Open items

- ~~McCleskey (2012) conductivity coefficients (D6).~~ Done: coefficients in 5.2.
- ~~Fan et al. (2022) for the correct form of Eq 2 (D1).~~ Done: confirmed from the Zotero copy.
- ~~Ledingham et al. [24] for the BPM selectivity factor (D8).~~ Done: like-charge selectivity (5.4), BPM resistance (5.6).
- Refs [83, 84] read; they don't explain an additive thermal voltage (D10). Default 0.3 V from Fig 3a.
- Your sign-off on D1–D15 before Phase 2.
- All items from the [R] notes are now resolved (Section 13). Open decisions: D17 (hydration numbers) and D18 (DBL Sherwood correlation).
- Decision D17 (hydration-number set, 5.5).

---

## 13. Source audit of the [R] notes

`claude_docs/bmed_model_reference.pdf` is a collaborator's literature review. It hasn't been reviewed and may contain errors, so it is **not an authoritative source**. This table lists everything in this document that first came from it and what each item rests on now.

| Item | Where used | [R] said | Status now |
|---|---|---|---|
| Stack layout (triplet order, AEL faces base) | §2 | §1.1 | Derived from Lugo's stated ion directions; standard BMED arrangement (Ledingham 2024 *CEJ* Fig 2). Verified |
| "Lugo is a 0D model" | §1 | §1.3 | Removed: Lugo doesn't say |
| $\xi_{\mathrm{H^+}} = 20$ attributed to Lugo | §4.1, D2 | Eq 11 | Lugo prints no factor. Kept only as one of two readings to test (D2) |
| Co-ion concentration $C_{co} = C_{ct} - X$ | §4.2 | Eq 13 | Verified: Ledingham 2024 *Desalination* Eqs 18–19 |
| Transport number at average membrane concentration | §4.3 | Eq 14 | Re-labelled as our own choice [P] |
| $R_m = \ell_m/\kappa_m$ | §4.4 | Eq 16 | Replaced by Lugo's cited source, Ledingham 2024 *Desalination* Eq 23 |
| $D^{sol}_{\mathrm{H_2O}} = 2.3\times10^{-9}$ | §4.5 | §4.7 | Verified: 2.299×10⁻⁹ m² s⁻¹ at 25 °C (Mills 1973) |
| Eq 7 migration as $t$ at two faces of one membrane | §4.6 | Eqs 18–20 | Rejected (D4) |
| $D^{sol}_j$ of Na⁺, Cl⁻, H⁺, OH⁻ | §5.1 | §3.1 | Verified within 1 % against McCleskey 2012 λ⁰ via Nernst–Einstein |
| Sherwood correlation coefficients | §5.7 | Eqs 46–47 | Not found in Culcasi 2020 or 2022. Replaced by Lugo's own source, Fidaleo & Moresi 2005 (Eq 17, Tables 3 and 5) (D18) |
| $E_{\mathrm{BPM}}$ from ΔpH | §5.9 | Eq 48 | Verified: Li et al. 2021 Eq 11 (Lugo ref. 83) |
| $i_{lim}$ "Lugo empirical estimate" | §5.4 | Eq 24 | Not in Lugo, and not Strathmann's form. Replaced by Strathmann 1997 Eqs 24, 29–32 (S-ilim), checked against his Fig 12 example |
| BPM transport numbers 0.01 / 0.99 | §5.4 | Eqs 25–28 | Source is Culcasi et al. 2022 Eqs 6–11 (Lugo ref [22]); the earlier "no source found" was wrong. Option `bpm_salt_split = culcasi`; default stays Ledingham like-charge selectivity |
| H⁺ generation $i/F$ plus CEL migration | §5.4 | Eqs 35–38 | Not used (double count). Replaced by Ledingham *CEJ* Eq 29, $J_{BPM} = i/F$ |
| Hydration numbers Na⁺ 6, Cl⁻ 8, H⁺ 1, OH⁻ 1 | §5.5 | §3.1 | Lugo prints none, and they don't match Marcus 2015. Replaced by Marcus Table 4.9 values (D17) |
| Water from splitting supplied half from each side | §5.5 | Eq 32 | Re-labelled as our assumption [P] |
| $\theta_w$, $X_{cc}$ from IEC with dry density | §5.11 | Eqs 7–8 | Not used; replaced by the water-uptake form [P] |

---

## 14. Phase 2 implementation notes

These are the changes and additions made while coding `lugo_bmed.py`. Each is marked [P] unless stated otherwise.

**D19 (new, needs sign-off): where the transport numbers are evaluated.** This changes the L4 proposal in 4.3, which used one transport number per membrane from its face-average concentrations. That choice is infeasible at the Table 1 start.

- The Na⁺ co-ion concentration in the AEM at the salt face is about 2,000 mol m⁻³, so $t^{AEM}_{\mathrm{Na^+}} \approx 0.09$.
- Migration then pulls Na⁺ out of the acid toward the salt at $0.09\,i/F$ even though the acid holds almost no Na⁺.
- The acid Na⁺ (and base Cl⁻) flows go negative.
- The model reports a locally infeasible point at the start-of-batch inlet. It solves at the mid-batch state only because the acid there already holds 20 mol m⁻³ of Na⁺.

This is a consequence of the uncoupled flux (Section 11, item 1). The code therefore has a config option, `transport_number_basis`:

| Option | Meaning | Property |
|---|---|---|
| `channel_face` (default) | Each channel uses the transport numbers of its two bounding membranes, evaluated at the Donnan concentrations of the face touching that channel. This is the literal reading of Lugo's "$t_{j,m}$ of the specific ion within the IEMs present in the channel of focus" | Feasible: migration out of a channel scales with what that channel holds. Migration is **not conserved across a membrane**. The loss is reported as `membrane_flux_imbalance` |
| `membrane_average` | The original 4.3 proposal | Conserves ions across each membrane, but is infeasible at the batch start |

Both options keep D4: the migration term of a channel is the difference between its two membranes.

**Implementation choices:**

- **Recombination (D12)** is written as $C_{\mathrm{H^+}} + C_{\mathrm{OH^-}} = \sqrt{(C_{\mathrm{H^+}} - C_{\mathrm{OH^-}})^2 + 4K_w}$, in mol m⁻³ made dimensionless. It is algebraically identical to $C_{\mathrm{H^+}}C_{\mathrm{OH^-}} = K_w$ for non-negative concentrations, and its Jacobian stays O(1) when one ion is trace. It applies at every point except the inlet. It is a config option, `has_recombination`, on by default.
  - Initialization solves first without recombination, then with it.
  - The minority ion ends up near $K_w/C \approx 10^{-11}$ mol m⁻³. At the batch start, IPOPT needs large scaling factors on those flows (1e8 in the tests).
- **Log-mean resistances.** Ledingham Eq 23 (IEMs) and the DBL resistance are both $\int_0^\ell dy/\kappa(y)$ with $\kappa$ linear in $y$. Both are evaluated by 5-point Gauss–Legendre quadrature. This is smooth, has no 0/0 at $\kappa_1 = \kappa_2$, and is accurate to better than 0.1 % for $\kappa_2/\kappa_1 \lesssim 10$. It under-predicts the DBL resistance at the batch start, where the acid and base face ratios reach about $10^5$; that only affects the first-step voltage.
- **DBL (D18) in mixed channels.** The polarization is computed for the total counter-ion concentration of the facing membrane, with $t_m$ = the counter-ion share of the membrane (1 for the BPM layers) and $t_{sol}$ = the counter-ion share of $D_jC_j$ in solution. The surface conductivity is $\kappa_b\,c_s/c_b$. Each channel uses one binary diffusivity (NaCl, HCl, NaOH, Nernst–Hartley) in $k_m$ and $Sc$. The kinematic viscosity is $0.91\times10^{-6}$ m² s⁻¹.
- **End CEM facing the ERS.** $R = \ell_{CEM}/\kappa$, with $\kappa$ from L5 using only the Na⁺ counter-ion at the Donnan concentration for 740 mol m⁻³ Na⁺. $\kappa_{ERS}$ comes from McCleskey for 0.74 m Na⁺ / 0.37 m SO₄²⁻ at 24 °C (about 7.5 S m⁻¹) and is a fixed variable.
- **Voltage.** In constant-current mode nothing depends on the voltage, so the stack voltages are Expressions (trapezoid length averages), not Vars. As a Var with an equality constraint, the voltage could not be converged at the batch start, where $V \approx 10^5$ V.
- **BPM osmosis** uses $L_{p}$ of the two layers in series. BPM electro-osmosis is $\sum n_h J$ of the leaked salt ions only.
- **Inlet water flow.** MCAS with constant density counts solute mass in the volume. To get the Table 1 flowrates, set $\dot n_{\mathrm{H_2O}} = (\rho Q - \sum_j C_j M_j Q)/M_{\mathrm{H_2O}}$.

