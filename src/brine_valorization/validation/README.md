# Validation: NMSU model vs updated model on the Lugo et al. (2026) batch

This folder runs two models on the Lugo et al. (2026) bench experiment (Table 1):

- the NMSU bipolar-membrane electrodialysis model, [`unit_models/Biploar_and_Electrodialysis_1D_nmsu.py`](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py), with the parameters of [`unit_models/bpmed.py`](../unit_models/bpmed.py);
- the updated model, [`unit_models/lugo_bmed_updated.py`](../unit_models/lugo_bmed_updated.py), at its adopted defaults (Kamcev diffusivities with $\alpha$ = 0 in every membrane, BPM layers included; `lugo_bmed_updated.md` Section 3.10).

Both are compared with the experiment and the Lugo model (SI Table A1, Fig 3). [`electroneutrality.md`](electroneutrality.md) explains the NMSU charge imbalance and how the updated model removes it.

## Files

| File | Purpose |
|---|---|
| [`nmsu_stack.py`](nmsu_stack.py) | NMSU stack with Lugo geometry and the bpmed.py constitutive parameters; `patch_bpm_check` (bug A repair) |
| [`nmsu_batch.py`](nmsu_batch.py) | quasi-steady batch driver for the NMSU model (same tanks as `analysis/lugo_bmed_validation/lugo_batch.py`) |
| [`electroneutrality.py`](electroneutrality.py) | charge flux into each channel by mechanism, for both models; both models solved at a fixed state |
| [`test_electroneutrality.py`](test_electroneutrality.py) | 18 tests (updated model neutral; NMSU imbalance and its causes pinned down) |
| [`plot_validation.py`](plot_validation.py) | all figures |
| `figures/` | the figures below |
| `results/breakdown.json` | fixed-state charge breakdown (batch CSVs are git-ignored) |

## How the NMSU model is run

The goal is to run the NMSU model as it is in the repository, not to fit it to Lugo. Only the stack and the operation come from Lugo.

**Taken from Lugo Table 1:**

- stack: 5 triplets, $L \times b$ = 0.551 × 0.0376 m (207 cm²), 0.76 mm channels;
- operation: 600 A m⁻² at constant current (`Constant_Current`), Table 1 flows and tank volumes, 24 °C;
- loop hold-up: 0.3 L per loop, as in the adopted updated-model run.

`shadow_factor` = 1, as in bpmed.py. In the NMSU model it multiplies the current and the mass-transfer width.

**Taken from `bpmed.py::set_fixed_operation`, unchanged:**

- transport numbers: AEM 0.97/0.03, CEM 0.96/0.04;
- membrane diffusivities and water transport;
- the empirical BPM resistance $(0.108/\sum c_{mass} + 0.0492)/5$ and limiting current;
- catalytic water splitting;
- electrode resistance 0.01 Ω m².

**Differences from the updated run:**

- **Isothermal.** The NMSU model has no temperature dependence in its transport or resistance terms. The updated run heats from 24 °C (heat fraction 0.25).
- **No supply-voltage cap.** The updated run is capped at 30 V (`--v-max 30`). The NMSU model needs about 39 V throughout, so a 30 V cap would lower its current for the whole batch.
- **Start-up by continuation.** The NMSU initialization does not converge with the deionized acid and base of Table 1. `nmsu_batch.initialize_by_continuation` therefore initializes with seeded acid and base, then reaches the Table 1 state by warm-started solves along a blend of the two inlet states. The t = 0 state solved is the Table 1 state.
- **Widened bounds.** The upper bounds on `total_areal_resistance_x` and `voltage_x` are removed. The empirical BPM resistance diverges as the acid and base approach zero ions (~10⁶ V at t = 0, as for any model with these start conditions).

## Figures

### Lugo Fig 2: acid and base concentrations

![Fig 2 comparison](figures/fig2_concentrations_nmsu_vs_updated.png)

At 180 min, the tank concentrations in mol m⁻³ are:

| | Experiment | Lugo model | Updated model | NMSU model |
|---|---|---|---|---|
| Acid H⁺ | 1772 | 1771 | 1879 (+6 %) | 2607 (+47 %) |
| Base OH⁻ | 1949 | 1896 | 1891 (−3 %) | 4621 (+137 %) |

The NMSU model overpredicts mainly because it has no H⁺/OH⁻ leakage. bpmed.py sets $t = D = 0$ for H⁺ and OH⁻ in the AEM and CEM, so both products reach about 100 % current efficiency: 6.95 mol each, the Faradaic maximum. The updated model reaches 49 % (acid) and 52 % (base).

The NMSU model also moves water differently. After 180 min its tanks hold 0.43 L (salt), 2.37 L (acid) and 1.20 L (base). The updated model gives 0.88 / 1.52 / 1.60 L; the experiment (SI Fig C1) gives about 1.74 / 0.99 / 1.61 L. The NMSU base OH⁻ also includes the uncompensated charge of Section 7 of `electroneutrality.md`.

### Lugo Fig 3: stack voltage and resistances

![Fig 3 comparison](figures/fig3_voltage_resistance_nmsu_vs_updated.png)

- **Updated model:** applied voltage 17.2 → 15.1 V, within the experimental error bars (16.4 → 14.9 V). Between the end CEMs it gives 10.2 → 8.3 V, against a measured V_cell of 8.8 → 8.7 V.
- **NMSU model:** 40.3 → 38.6 V, about 2.5 times the experiment. Its total areal resistance of 0.060 Ω m² comes from:
  - the empirical BPM-plus-IEM term $(0.108/\sum c_{mass} + 0.0492)/5$, which levels off at 0.0099 Ω m² per triplet (30 V for 5 triplets at 600 A m⁻²);
  - the 0.01 Ω m² electrode resistance (6 V).

  The BPM water-splitting drop is only 0.55 V per triplet.
- **Membrane resistance per triplet:** 1.7 → 1.0 × 10⁻³ Ω m² in the updated model, against 2.5 → 1.6 × 10⁻³ in the Lugo model and about 10⁻² in the NMSU model. The empirical NMSU term is not refitted to Lugo's membranes here.

### Electroneutrality

![Charge balance over the batch](figures/fig_electroneutrality_batch.png)

![Charge breakdown at two fixed states](figures/fig_electroneutrality_breakdown.png)

See [`electroneutrality.md`](electroneutrality.md).

## Reproducing

From this folder:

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

Each NMSU batch takes about 2 min. The updated batch takes about 13 min.
