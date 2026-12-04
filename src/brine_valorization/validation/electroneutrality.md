# Electroneutrality in the NMSU and updated BMED models

This note covers three things:

- why the NMSU bipolar-membrane electrodialysis model, [`Biploar_and_Electrodialysis_1D_nmsu.py`](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py) as set up by [`bpmed.py`](../unit_models/bpmed.py), sends net electric charge into its channels;
- how the updated model, [`lugo_bmed_updated.py`](../unit_models/lugo_bmed_updated.py), avoids it;
- how both behave on the Lugo et al. (2026) bench batch.

Every number below comes from code in this folder:

- [`electroneutrality.py`](electroneutrality.py): charge breakdown by mechanism;
- [`test_electroneutrality.py`](test_electroneutrality.py): 18 tests;
- [`nmsu_stack.py`](nmsu_stack.py) and [`nmsu_batch.py`](nmsu_batch.py): the NMSU model on the Lugo stack;
- [`plot_validation.py`](plot_validation.py): the figures.

## 1. Summary

| | NMSU model | Updated model |
|---|---|---|
| Net charge flux into a channel, $F\sum_j z_jN_j$ | ≠ 0: up to 18 % of $i$ (salt channel 39–53 A m⁻², base up to 108 A m⁻², at 600 A m⁻²) | 0 (≤ 10⁻¹² A m⁻²) |
| Net charge of the tank solutions after 180 min, $\sum_j z_jc_j$ | +735 (salt), +24 (acid), −399 (base) mol m⁻³ | 0 |
| Cause | **A.** The BPM salt flux is switched off at initialization. **B.** Every ion diffuses through the AEM and CEM by its own Fick law, uncoupled from the field. | One Nernst–Planck flux per ion, with a single membrane field solved so the ions carry exactly $i$; BPM current split into salt and water splitting that sum to $i$ |

Charge is still conserved over a triplet in the NMSU model: the three channels' imbalances sum to zero. The charge is put in the wrong channel, not created. Each channel stream, though, leaves the stack carrying net charge. A real solution cannot do that: 1 mol m⁻³ of uncompensated charge in a 1 L tank is about 100 C, enough to raise it to about 10¹³ V.

## 2. What electroneutrality requires

Let $N_{j,k}$ be the net molar flux of ion $j$ into channel $k$ per membrane area. A channel stays electroneutral only if

$$
q_k \equiv F\sum_j z_j N_{j,k} = 0 \qquad (k = \text{salt, acid, base}).
$$

Each channel is bounded by two membranes, and each membrane passes the same current density $i$. So $q_k = 0$ holds if, and only if, the ionic fluxes through each membrane carry exactly $i$: $F\sum_j z_jJ_{j,m} = i$. Any flux term not tied to the current breaks this, unless something else compensates it.

## 3. The NMSU model's channel balances

The mass-transfer terms ([`eq_mass_transfer_term_diluate/basate/acidate`](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2021-L2085)) are sums of independent flux variables, per unit membrane area:

- diluate: $-(M_{AEM} + M_{CEM} + D_{AEM} + D_{CEM})$;
- acid: $G_{H^+} + B + M_{AEM} + D_{AEM}$;
- base: $G_{OH^-} - B + M_{CEM} + D_{CEM}$.

The terms are:

- **Migration** $M$ ([`eq_elec_migration_mono_cem/aem_flux`](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1768-L1813)): $t_{j,m}\,u\,i/(z_jF)$, with fixed transport numbers.
- **Diffusion** $D$ ([`eq_nonelec_mono_cem/aem_flux`](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1874-L1997)): $-(D_{j,m}/\ell_m)(c_{j,out} - c_{j,in})$ on the bulk concentrations.
- **BPM salt** $B$ ([`eq_elec_migration_bpem_flux`](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1814-L1872)): $0.5\,u\,i_{lim}/(z_jF)$ for Na⁺ and Cl⁻ when `has_catalyst=True`.
- **Water splitting** $G$ ([`eq_generation_cem/aem_flux`](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1631-L1767)): `flux_splitting` for H⁺ (acid) and OH⁻ (base). It is tied to the current by [`eq_current_relationship`](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1484-L1493): $i = i_{lim} + F\,\mathrm{flux\_splitting}$.

`electroneutrality.nmsu_breakdown` evaluates each term's charge, $F\sum_j z_j(\cdot)$. Its sum matches the solved `mass_transfer_term` to 10⁻⁶ $i$ (test `test_nmsu_breakdown_matches_mass_transfer`). The terms behave as follows:

- **IEM migration is neutral.** bpmed.py sets $t_{Na^+} + t_{Cl^-} = 1$ in each IEM (AEM 0.03/0.97, CEM 0.96/0.04), so migration carries exactly $\pm i$ (`test_nmsu_iem_migration_is_neutral`).
- **BPM: water splitting and salt together carry $i$** by construction: $(i - i_{lim}) + i_{lim} = i$, but only if $B$ is active (cause A).
- **Diffusion carries net charge** (cause B).

## 4. Cause A: the BPM salt flux is switched off at initialization

[`initialize_build`](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3051-L3077) first calls [`disable_zero_transport_constraints`](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2984-L3048). That routine deactivates flux equations whose flux "is zero" and fixes the variable at 0. The BPM block ([L3014–3019](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3014-L3019)) decides this from the BPM *diffusivity*:

```python
for t, x, p, j in self.eq_elec_migration_bpem_flux:
    if ("bpem", j) in self.solute_diffusivity_membrane and value(
        self.solute_diffusivity_membrane["bpem", j]
    ) == 0:
        self.eq_elec_migration_bpem_flux[t, x, p, j].deactivate()
        self.elec_migration_bpem_flux[t, x, p, j].fix(0)
```

This flux is a migration flux. With a catalyst it is $0.5\,u\,i_{lim}/(z_jF)$ ([L1854–1859](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1854-L1859)) and depends on neither the diffusivity nor the BPM transport number. bpmed.py fixes every BPM diffusivity to 0 ([`set_fixed_operation`](../unit_models/bpmed.py#L1150-L1151)), so the Na⁺ and Cl⁻ BPM fluxes are always fixed at 0.

Water splitting still carries only $i - i_{lim}$, so the acid is short of $i_{lim}$ of positive charge and the base of $i_{lim}$ of negative charge. In the salt-loaded state of the test below the acid is short +26.9 A m⁻², and the base −26.9 A m⁻².

The ion fluxes are fixed at 0, so the bug is the same whether the check uses the diffusivity or the BPM transport number. bpmed.py also sets $t_{bpem,Na^+} = t_{bpem,Cl^-} = 0$.

The catalyst-branch equation needs no check at all. [`nmsu_stack.patch_bpm_check`](nmsu_stack.py) repairs the bug on a model instance without editing the NMSU file: it runs the original routine, then reactivates the BPM salt equations (and any mass-transfer term the routine fixed at zero only because of them).

**Size.** The empirical $i_{lim} = D\,F\,c_{salt}^2/(\ell_{BPM}X)$ ([`eq_current_dens_lim_bpem`](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1251-L1276)) uses $c_{salt}$ = (Cl⁻ in base + Na⁺ in acid)/2, so it scales with the square of the salt in the acid and base.

- **Lugo batch:** the acid and base start as deionized water, $i_{lim}$ stays at 0.001–1.0 A m⁻², and bug A is invisible. The `nmsu` and `nmsu_fixA` runs differ by < 0.02 % in concentration.
- **Salt-loaded acid and base (1 M NaCl each):** $i_{lim}$ = 27 A m⁻² (4.5 % of $i$). That is the situation of bpmed.py, where acid and base are fed from a brine split.

Tests: `test_nmsu_bug_a_bpm_salt_flux_switched_off` checks the ±$i_{lim}$ deficit; `test_nmsu_bug_a_repaired` checks that the BPM passes $i$ after the repair.

## 5. Cause B: independent Fickian diffusion through the IEMs

Each ion's diffusion flux is $-(D_{j,m}/\ell_m)\,\Delta c_j$, with its own membrane diffusivity (bpmed.py):

- CEM: 2.0 × 10⁻¹⁰ m² s⁻¹ for Na⁺, 1.5 × 10⁻¹⁰ for Cl⁻;
- AEM: 7.5 × 10⁻¹¹ for Na⁺, 1.9 × 10⁻¹⁰ for Cl⁻.

The flux is added to the migration term, which is fixed by $t_j$, and is not coupled to the electric field. Na⁺ and Cl⁻ diffuse at different rates down the same gradient, so diffusion carries a net current:

$$
q^{diff}_m = -F\sum_j z_j \frac{D_{j,m}}{\ell_m}\Delta c_j \neq 0 .
$$

In a real membrane that current would set up a diffusion potential, which slows the faster ion and speeds the slower one until the fluxes carry no net current beyond $i$. The NMSU model has no such potential: the field enters only through $t_j\,i$.

The diluate loses Cl⁻ faster than Na⁺ (AEM $D_{Cl^-} > D_{Na^+}$), so it gains positive charge.

**Size.** At the mid-batch Lugo state (salt 3 M NaCl; acid 1 M HCl + 0.02 M NaCl; base 1 M NaOH + 0.02 M NaCl; outlet; [`results/breakdown.json`](results/breakdown.json)), the net charge flux into each channel, in A m⁻² (of 600), is:

| channel | NMSU model | NMSU model, bug A repaired | updated model |
|---|---|---|---|
| salt | +34.1 | +34.1 | 0 |
| acid | −23.9 | −23.9 | 0 |
| base | −10.2 | −10.2 | 0 |

The NMSU columns are diffusion only. Over the Lugo batch the salt channel takes +39 to +53 A m⁻². The acid and base swing from −70 / +30 at the start to +65 / −108 at 180 min, as their salt content grows. The diluate has the same sign throughout, so its net charge accumulates.

The test `test_nmsu_bug_b_independent_diffusion` checks that, with bug A repaired, the salt-channel imbalance equals the diffusion charge and lies between 2 % and 10 % of $i$.

## 6. Checked and not a charge problem

- **Co-ion transport numbers.** bpmed.py gives the AEM a 3 % Na⁺ and the CEM a 4 % Cl⁻ share of the current. With $t_{H^+} = t_{OH^-} = 0$, the co-ion current is carried by salt ions, not by H⁺/OH⁻ leaking back. This affects acid and base purity and current efficiency, not charge, because the shares still sum to 1.
- **No H⁺ + OH⁻ recombination.** In the NMSU model H⁺ and OH⁻ never enter the same channel ($t = D = 0$ in the IEMs), and the reaction is charge-neutral anyway.

**Latent (not triggered by bpmed.py's settings):**

- With `current_utilization` $u \neq 1$, migration and the BPM salt flux scale with $u$, but water splitting does not ($i = i_{lim} + F\,\mathrm{flux\_splitting}$). The acid and base then get $\pm(1-u)(i - i_{lim})$.
- With `electrical_stage_num` ≠ 1, only the diluate mass-transfer term is divided by it, so the diffusion terms of the diluate no longer match those of the acid and base. Charge is then not conserved over a triplet.

## 7. Consequences in the Lugo batch

![NMSU vs updated charge balance over the batch](figures/fig_electroneutrality_batch.png)

*Left and centre:* net charge flux into each channel over the batch. *Right:* net charge $\sum_j z_jc_j$ of the tank solutions.

Charge leaves the stack with the streams, so it builds up in the NMSU tanks: +735 (salt), +24 (acid) and −399 (base) mol m⁻³ after 180 min. In the salt tank that is a third of the Na⁺ concentration (Na⁺ 2206, Cl⁻ 1472 mol m⁻³); in the base it is 9 %. Recomputing acid or base strength from the H⁺ or OH⁻ concentration alone therefore misstates the product. Anything downstream that assumes neutral streams (pH speciation, Reaktoro equilibrium, a property package that charge-balances its inlets) sees an inconsistent composition.

![Charge breakdown at two fixed states](figures/fig_electroneutrality_breakdown.png)

*Net charge flux into each channel at two fixed stack states (outlet).* With Lugo's deionized acid and base, cause B dominates. With salt-loaded acid and base, cause A appears: −32.1 → −5.3 A m⁻² in the acid, and +8.5 → −18.3 A m⁻² in the base once it is repaired. In the updated model all bars are 0.

## 8. How the updated model fixes it

The updated model removes the uncoupled terms rather than patching them. Equation numbers refer to [`lugo_bmed_updated_reference.md`](../unit_models/documentation/lugo_bmed_updated_reference.md).

1. **One Nernst–Planck flux per ion and membrane** (Eq 20, [`flux_ion`](../unit_models/lugo_bmed_updated.py#L1093-L1110)). Migration and diffusion are one Goldman constant-field flux, $J_j = (D_j/\ell)[C_{j,an}\,g(z_j\psi) - C_{j,ca}\,g(-z_j\psi)]$. The membrane potential drop $\psi$ is an unknown, one per membrane and position.
2. **The field is fixed by the current** (Eq 21, [`eq_membrane_current`](../unit_models/lugo_bmed_updated.py#L1112-L1122)): $F\sum_j z_jJ_{j,m} = i$. This is the diffusion potential the NMSU model lacks. Unequal diffusivities change how the current is shared among ions (a fast co-ion leaks more), never how much current is carried. There are no fixed transport numbers. The counter-ion share (Eq 22) is a result.
3. **The BPM current is split, not added** (Eqs 27 and 29, [`flux_bpm`](../unit_models/lugo_bmed_updated.py#L1229-L1244), [`bpm_water_splitting`](../unit_models/lugo_bmed_updated.py#L1246-L1248)):
   - a salt share $t_{salt} = \mathrm{smin}(1, i_{lim}/i)$ goes to Na⁺ and Cl⁻ ($f_{Na}$ and $1 - f_{Na}$);
   - water splitting takes $r_{ws} = (1 - t_{salt})\,i/F$.

   The two always sum to $i$. They are expressions, not variables fixed by an initialization routine, so nothing can switch one off.
4. **Channel fluxes are differences of membrane fluxes** (Eq 31, [`flux_into_channel`](../unit_models/lugo_bmed_updated.py#L1268-L1286)). With items 2 and 3, $q_k = i - i = 0$ in every channel and at every $x$, identically, whatever the parameters.
5. **Recombination** of H⁺ and OH⁻ (Eq 33, [`eq_recombination`](../unit_models/lugo_bmed_updated.py#L1324-L1338)) handles H⁺ and OH⁻ meeting in one channel without touching the charge balance.
6. **Diagnostics** (Eq 46): [`charge_flux_into_channel`](../unit_models/lugo_bmed_updated.py#L1727-L1738) and [`charge_concentration`](../unit_models/lugo_bmed_updated.py#L1740-L1747).

The updated model's BPM salt leak is 21.5 A m⁻² at the mid-batch state and 55.2 A m⁻² when the acid and base are salt-loaded. Both values are larger than NMSU's empirical $i_{lim}$, and both are carried consistently.

Tests (updated model, both states, every $x$):

- `test_updated_channels_electroneutral`: $q_k = 0$ to 10⁻⁶ $i$;
- `test_updated_membranes_carry_current`: each IEM carries $i$, and the BPM passes $r_{ws}F + $ salt $= i$;
- `test_updated_outlets_electroneutral`: $\sum_j z_jC_j = 0$ along each channel.

## 9. Reproducing

From `src/brine_valorization/validation`:

```bash
python nmsu_batch.py --out results/nmsu.csv
```

```bash
python nmsu_batch.py --fix-bpm --out results/nmsu_fixA.csv
```

```bash
(cd ../analysis/lugo_bmed_validation && python lugo_batch.py --model updated --leak 1 --heat-fraction 0.25 --holdup 0.3 --v-max 30 --out ../../validation/results/updated.csv)
```

```bash
python plot_validation.py --breakdown
```

```bash
pytest test_electroneutrality.py
```

CSV files are git-ignored; `results/breakdown.json` and the figures are committed.

## References

Goldman, D. E. (1943). Potential, impedance, and rectification in membranes. *J. Gen. Physiol.* 27, 37–60.

Lugo, A., et al. (2026). Bipolar membrane electrodialysis for acid and base production: dynamic modeling and system design evaluation. *J. Membr. Sci.* 742, 125113.
