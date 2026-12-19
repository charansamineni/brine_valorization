# Findings: `Biploar_and_Electrodialysis_1D_nmsu.py` (bugs, electroneutrality, physics)

**Status (2026-12-07): fixes F1a, F2b, F3, F4, F5, F6 and the small bugs C, G–N are implemented; see [Changes made](#0-changes-made). Sections 1–8 are the original review and describe the model *before* the changes.** This note reviews the NMSU bipolar-membrane electrodialysis unit model, [`unit_models/Biploar_and_Electrodialysis_1D_nmsu.py`](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py) (class `Bipolar_and_Electrodialysis1D`, 4,306 lines). It covers:

1. a benchmark flowsheet that shows the electroneutrality problem (Section 1);
2. the bugs flagged in earlier documents, each checked against the code (Section 2);
3. why electroneutrality breaks, and how big each cause is (Section 3);
4. other physics inaccuracies (Section 4);
5. proposed fixes, for you to choose from (Section 5);
6. the full equation set, with line numbers and candidate citations (Section 6).

Line numbers refer to the file as of this date (commit `0633d95`); constraint names will not change if lines shift. "Upstream" means WaterTAP 1.8.0, `watertap/unit_models/electrodialysis_bipolar_1D.py`, the model this file was adapted from.

**Earlier documents checked:**

- [`Bipolar_and_Electrodialysis_1D_nmsu_equations.md`](Bipolar_and_Electrodialysis_1D_nmsu_equations.md): equation reference, Section 16 lists 15 issues;
- `claude_docs/BMED_electroneutrality_chat.pdf`: first diagnosis (causes A–E);
- `validation/electroneutrality.md`: the same analysis on the Lugo et al. (2026) bench stack, comparing against the Lugo-based model.

> **Note on this branch (`chris_NMSU_electroneutrality_fix`).** This branch carries only the NMSU model, its tests, the simple flowsheet that compares the original and fixed models (`electroneutrality_validation/simple_bmed.py`), and this documentation. The `validation/` folder is not on this branch: its electroneutrality test and helpers are now `electroneutrality_validation/test_nmsu_electroneutrality.py` and `electroneutrality_validation/nmsu_test_stack.py`, The original model keeps its `main` name and content, `unit_models/Biploar_and_Electrodialysis_1D_nmsu.py`, and the fixed model is `unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py`; `bpmed.py` still uses the original. Other files this note mentions (`claude_docs/`, `CLAUDE.md`, `validation/electroneutrality.md`, `validation/README.md`, `validation/nmsu_batch.py`, `validation/plot_validation.py`, `validation/nmsu_comparison/`, `lugo_bmed_updated.py`) are on the `updated_bmed` branch only.

`claude_docs/bmed_model_reference.pdf` was not used as a source (see `CLAUDE.md`). Every citation below was checked against the paper's full text in the Zotero library, except where marked **[not verified]**.

---

## 0. Changes made

All edits are in [`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py`](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py), a copy of [`Biploar_and_Electrodialysis_1D_nmsu.py`](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py) with the fixes; the original file and `bpmed.py` are unchanged. Search by constraint or method name (line numbers below in Sections 1–8 refer to the original file).

### 0.1 Electroneutrality (the minimal set)

| Fix | Bug | What changed |
|---|---|---|
| F1a | A | `disable_zero_transport_constraints` no longer zeroes the BPM Na⁺/Cl⁻ flux on a zero BPM diffusivity. With a catalyst the BPM migration loop is skipped (that flux uses neither $D$ nor $t$); without one it tests `ion_trans_number_membrane["bpem", j] == 0` |
| F2b | B | New variable `potential_diffusion_x[mem, t, x]` (mem = `cem`, `aem`; volts, non-diluate side minus diluate side) and constraint `eq_zero_diffusion_current`: $\sum_j z_j J^{diff}_{m,j} = 0$. Ion diffusion is now $J^{diff}_{m,j} = -(D_{m,j}/\ell_m)\,[\Delta c_j + z_jar c_j (F/RT)\Delta\phi^d_m]$, in the new helper `_diffusion_flux`, used by both the bulk and the Nernst-diffusion-layer branches of `eq_nonelec_mono_cem_flux` / `eq_nonelec_mono_aem_flux`. Water osmosis is unchanged. When every ion diffusivity of a membrane is 0, the constraint is deactivated and $\Delta\phi^d_m$ fixed at 0. Scaling: $F/(R\cdot 298.15)$ for the potential; the smallest scaling factor of that membrane's ion diffusion fluxes for the constraint |
| F3 | D | `eq_current_relationship` is now $\eta\, i = i^{bpm}_{lim} + F J_{split}$, and $\eta$ is removed from the catalyst-branch BPM salt flux. $\eta i$ is the ionic current through every membrane |
| F4 | E | `/ self.electrical_stage_num` removed from `eq_mass_transfer_term_diluate`. **Interpretation used:** $N_{es}$ electrically parallel groups of $N/N_{es}$ triplets, all $N$ triplets carrying flow (the reading of the voltage, current and power equations). If $N_{es}$ is meant as hydraulic stages in series, the voltage and power equations need changing instead |
| F5 | F | CEM migration now includes H⁺/OH⁻ (`elif j in self.ion_set:`), as the AEM does |
| F6 | — | New expressions `charge_flux_into_channel[t, x, k]` $= F\sum_j z_j \dot m_{k,j}/(weta N)$ (A/m², zero when neutral) and `charge_concentration[t, x, k]` $= \sum_j z_j c_j$, for k = `diluate`, `basate`, `acidate` |

### 0.2 Smaller bugs

| Bug | What changed |
|---|---|
| C | Catalyst-branch BPM salt flux: the salt-leak current $i^{bpm}_{lim}$ is split half to salt cations and half to salt anions (Wilhelm et al. 2001, Eq. 7), shared equally among the salt ions of each sign (H⁺/OH⁻ excluded). Same as before for NaCl; the BPM now carries exactly $i^{bpm}_{lim}$ of salt current with more salt ions |
| G | `eq_nonelec_bpem_flux` uses $(\pi_A - \pi_B)$: water moves toward the higher osmotic pressure |
| H | Non-catalyst water consumption halved on each side (stoichiometric $(i - i_{lim})/(2F)$ per side). The `has_catalyst=False` build error elsewhere is not addressed |
| I | `_get_performance_contents` calls `self.get_power_electrical(time_point)` |
| J | Scaling conditions are `ind[3] in ("H_+", "H2O")` and `ind[3] in ("OH_-", "H2O")` |
| K | State-variable check tests both names (`any(v in define_state_vars() for v in (...))`; the loop variable `set` shadows the builtin, so a set intersection would not work) |
| L | Acid-channel guess loop de-indented out of the base-channel loop |
| M | `disable_zero_transport_constraints` first restores everything it disabled on a previous call, so re-initializing after a parameter becomes non-zero re-enables its flux |
| N | Docstring says "1D" |

### 0.3 Benchmark results (Section 1 flowsheet)

Max over nodes of $|q_k|$, A/m², and outlet $\sum_j z_jc_j$, mol/m³:

| Point | Model | $\max\lvert q
vert$ salt / acid / base | Outlet $\sum zc$ diluate / acid / base | Solver |
|---|---|---|---|---|
| Optimized ($i pprox 450$ A/m²) | before | 44.5 / 20.2 / 63.9 | 23.1 / 223 / −606 | optimal ×3 |
| | after | 2e−13 / 1e−13 / 2e−13 | 0 / 2e−11 / −3e−11 | optimal, **maxIterations**, optimal |
| Square (150 V) | before | 61.8 / 108 / 46.2 | 148 / −1704 / 1375 | optimal |
| | after | 1e−12 / 4e−10 / 4e−10 | 3e−6 / −6e−6 / 1e−6 | optimal |

The benchmark is fixed: no channel gains net charge, and outlets are neutral to solver tolerance (the ~1e−6 mol/m³ at the square point is the $10^{-5}$ mol/m³ H⁺/OH⁻ of the feed, against 3500 mol/m³ NaCl).

Effect on results: at the optimized point LCOP falls slightly (HCl 0.568 → 0.562, NaOH 0.518 → 0.513 USD/kg). At the square point the current at 150 V rises from 87 to 118 A/m² at the outlet, since the BPM now passes the salt-leak current that was dropped before.

With the fixed model used in `bpmed.py`: in `flowsheets/bpmed.py::initialize`, the second solve (optimization at fixed `nacl_recovery`) now stops at the iteration limit; the final solve still ends optimal. The same cause made `unit_models/tests/test_bpmed.py::test_BPMED_direct_pass_through` fail: jumping from the initialized point (recovery 0.50) straight to an optimization at 0.55 does not converge with both A and G fixed (reverting either one alone makes it converge). Solving first at the initialized recovery fixes it (warm start, then 0.55, 0.6). On this branch `bpmed.py` and `test_bpmed.py` still use the original model and are unchanged from `main`, so this warm start is needed only once `bpmed.py` is switched to the fixed model.

### 0.4 Tests

`electroneutrality_validation/test_nmsu_electroneutrality.py` asserts, on the `bpmed.py` stack design used by `simple_bmed.py` (50 triplets, 1 m × 1 m, 0.38 mm channels, 190 A/m², 360 g/L brine) at two inlet states: zero charge flux into every channel at every node; neutral outlets; the BPM salt leak active and equal to $i^{bpm}_{lim}$; IEM migration carrying $i$; ion diffusion non-zero but carrying no net current, with a non-zero diffusion potential; and agreement with the new `charge_flux_into_channel`. Its helper `electroneutrality_validation/nmsu_test_stack.py::nmsu_breakdown` no longer divides the diluate terms by $N_{es}$. The run-time patch `patch_bpm_check` used for the benchmark in Section 1 is no longer needed and has been removed. On this branch `test_bpmed.py` and `test_nmsu_electroneutrality.py` pass (15 tests).

---

## Contents

0. [Changes made](#0-changes-made)
1. [Benchmark: the `bpmed.py` flowsheet](#1-benchmark-the-bpmedpy-flowsheet)
2. [Bug list, verified](#2-bug-list-verified)
3. [Electroneutrality: causes and sizes](#3-electroneutrality-causes-and-sizes)
4. [Physics inaccuracies](#4-physics-inaccuracies)
5. [Proposed fixes](#5-proposed-fixes)
6. [Equations](#6-equations)
7. [Reproducing the benchmark](#7-reproducing-the-benchmark)
8. [References](#8-references)

---

## 1. Benchmark: the `bpmed.py` flowsheet

### 1.1 Which flowsheets use the model

| File | Role |
|---|---|
| [`unit_models/bpmed.py`](../unit_models/bpmed.py) | `BPMED` flowsheet block. Builds the stack (L348–360), pumps, splitter, acid/base feed-and-bleed loops, optional MVC. Sets every model parameter in `set_fixed_operation` (L1004–1175) |
| [`flowsheets/bpmed.py`](../flowsheets/bpmed.py) | Top-level flowsheet: NaCl brine feed + low-TDS water feed → `BPMED` → costing. Its `__main__` block is the benchmark |
| [`analysis/data_generation/bpmed_sweep.py`](../analysis/data_generation/bpmed_sweep.py) | Parameter sweep over `flowsheets/bpmed.build_bpmed` |
| [`unit_models/tests/test_bpmed.py`](../unit_models/tests/test_bpmed.py) | Tests of the `BPMED` block |
| [`electroneutrality_validation/nmsu_test_stack.py`](../electroneutrality_validation/nmsu_test_stack.py) | The stack alone with the `bpmed.py` stack design (as in `simple_bmed.py`), used by `test_nmsu_electroneutrality.py` |
| [`electroneutrality_validation/simple_bmed.py`](../electroneutrality_validation/simple_bmed.py) | One stack, no recycles, `bpmed.py` parameters; runs the original or fixed model and records the net charge along each channel |

So the stack is used by one real flowsheet, `flowsheets/bpmed.py`. Its `__main__` case is the benchmark proposed here:

- `build_bpmed(NaCl=360, stages=1, add_feed_bleed_for_acid_base=True, add_feed_bleed_for_brine=False, add_mvc=False)`;
- `initialize(m)`: square initialization, then three optimization solves (LCOP objective);
- stack settings from `bpmed.py`: 50 triplets, constant voltage (fixed at 150 V for initialization, free in 50–800 V for the optimization), catalyst on, empirical BPM limiting current, 10 finite elements.

### 1.2 Yes, electroneutrality fails in this flowsheet

I ran the flowsheet in the project environment (`environment.yml`; IPOPT; WaterTAP 1.8.0, IDAES 2.13.0, Pyomo 6.11.0) at two points:

- **Optimized** (`__main__` as written): all three solves `optimal`; the voltage goes to its 800 V upper bound and $i \approx 450$ A m⁻².
- **Square** (fixed operation at 150 V, after `m.fs.bpmed.initialize()`, DOF = 0): solve `optimal`; $i$ = 52–87 A m⁻².

Each was run with the model as is ("baseline") and with bug A repaired by a run-time patch, `patch_bpm_check` ("A fixed"; no source edit; since removed).

**Net charge of the stack outlet streams**, $\sum_j z_jc_j$ in mol m⁻³. The percentage is relative to the cation equivalents $\sum_{cations} z_jc_j$ of the same stream. A physical solution has 0.

| Point | Channel | Baseline | A fixed |
|---|---|---|---|
| Optimized (`__main__`) | diluate | +23 (0.4 %) | +21 (0.3 %) |
| | acid | **+223 (4.1 %)** | +376 (6.8 %) |
| | base | **−606 (12.3 %)** | −725 (15.0 %) |
| Square (150 V) | diluate | +148 (4.4 %) | +164 (4.6 %) |
| | acid | **−1,704 (85 %)** | −341 (12.6 %) |
| | base | **+1,375 (32 %)** | −53 (1.6 %) |

Inlets are charged too (acid +220, base −541 mol m⁻³ at the optimized point), because the feed-and-bleed loops recycle the charged outlets.

**Net charge flux into each channel** (A m⁻², per m² of membrane, per triplet), by mechanism, at the outlet ($x = 1$):

| Point / variant | Channel | Water splitting | BPM salt leak | IEM migration | IEM diffusion | Net |
|---|---|---|---|---|---|---|
| Optimized, baseline | acid | +428.6 | **0.0** | −449.9 | +40.7 | **+19.4** |
| | base | −428.6 | **0.0** | +449.9 | −85.2 | **−63.9** |
| | diluate | | | 0.0 | +44.5 | **+44.5** |
| Optimized, A fixed | acid | +455.1 | +23.3 | −478.4 | +36.4 | **+36.4** |
| | base | −455.1 | −23.3 | +478.4 | −81.0 | **−81.0** |
| | diluate | | | 0.0 | +44.6 | **+44.6** |
| Square, baseline | acid | 0.0 | **0.0** | −86.8 | +41.8 | **−45.1** |
| | base | 0.0 | **0.0** | +86.8 | −55.1 | **+31.8** |
| | diluate | | | 0.0 | +13.3 | **+13.3** |

The breakdown sums match the solved `mass_transfer_term` to < 0.01 A m⁻² in every case. The three channels always sum to zero: the stack conserves charge, but moves it into the wrong channel.

**Proposed benchmark criterion.** After the fix, in both the optimized and the square runs:

- $|F\sum_j z_jN_{j,k}| < 10^{-6}\,i$ in every channel $k$ and at every $x$;
- $|\sum_j z_jc_j| < 10^{-6}\sum_{cations} z_jc_j$ at every outlet.

The baseline fails both by 4 to 7 orders of magnitude.

---

## 2. Bug list, verified

"Verified" means I read the code path and, where marked, saw the effect in the benchmark. "Origin" says whether the bug is in upstream WaterTAP or was introduced in the NMSU copy.

| # | Bug | Where | Verified? | Origin | Effect |
|---|---|---|---|---|---|
| **A** | `disable_zero_transport_constraints` decides whether the BPM migration flux is zero from the BPM **diffusivity**. The catalyst-branch flux, $0.5\,\eta\,i^{bpm}_{lim}/(z_jF)$, depends on neither the diffusivity nor the transport number. `bpmed.py` sets every BPM diffusivity to 0, so the Na⁺/Cl⁻ BPM fluxes are always fixed at 0, while `eq_current_relationship` still gives $i^{bpm}_{lim}$ of the current to them | [L3014–3019](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3014-L3019); called first in `initialize_build` [L3077](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3077) | **Yes, in the benchmark**: the "BPM salt leak" column is 0 and the BPM flux variables are fixed (Section 1.2) | NMSU (upstream has no such routine) | Acid short of $i^{bpm}_{lim}$ positive charge, base short of $i^{bpm}_{lim}$ negative charge. Dominant at the square point, where $i^{bpm}_{lim}$ reaches $i$ |
| **B** | Each ion diffuses through the AEM and CEM by its own Fick law, $-(D_{m,j}/\ell_m)\Delta c_j$, with no coupling. Na⁺ and Cl⁻ have different $D$ and different gradients, so diffusion carries net current | [L1928–1934](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1928-L1934), [L1990–1996](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1990-L1996) | **Yes, in the benchmark**: with A fixed, the whole imbalance equals the diffusion column | Upstream | Dominant at the optimized point: 8–17 % of $i$ |
| C | Catalyst branch hard-codes a 50/50 split of $i^{bpm}_{lim}$ per salt ion and ignores $t_{bpem,j}$. With more than one salt cation or anion (e.g. `bpmed_tracked_ions` adding K⁺), the BPM carries more than $i^{bpm}_{lim}$ | [L1855–1860](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1855-L1860) | Yes, by reading. Upstream uses $t_{bpm,j}\,\eta\,i_{lim}/(z_jF)$ | NMSU | Charge error with > 2 salt ions; none for NaCl only |
| D | `current_utilization` $\eta$ multiplies IEM and BPM-salt migration but not `flux_splitting` (`eq_current_relationship`) | [L1489–1493](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1489-L1493) vs [L1783](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1783), [L1806](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1806), [L1856](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1856) | Yes, by reading | Upstream | Acid and base get $\pm(1-\eta)(i - i^{bpm}_{lim})$. Latent: $\eta = 1$ in `bpmed.py` |
| E | The diluate mass-transfer term is divided by `electrical_stage_num` $N_{es}$; the acid and base terms are not | [L2037–2039](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2037-L2039) vs [L2060–2061](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2060-L2061), [L2082–2083](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2082-L2083) | Yes, by reading. Upstream has no $N_{es}$ | NMSU | Mass and charge not conserved over a triplet if $N_{es} \ne 1$. Latent: fixed to 1 |
| F | CEM migration excludes H⁺/OH⁻ (`j not in ["H_+", "OH_-"]`); AEM migration includes them | [L1780](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1780) vs [L1803](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1803) | Yes. Upstream includes all ions in both | NMSU | OH⁻ leakage through the CEM cannot be modeled even with $t_{cem,OH^-} > 0$; the transport numbers set for the CEM then no longer sum to 1, and charge balance breaks |
| G | BPM osmosis goes the wrong way: $J = L_p(\pi_B - \pi_A)$ is counted base → acid, so water flows toward the **lower** osmotic pressure. The CEM and AEM terms go the right way | [L2005–2018](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2005-L2018) with [L2056](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2056), [L2078](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2078) | Yes, by reading | Upstream | Water balance only (no charge effect) |
| H | `has_catalyst=False` raises `TypeError`; in that dead branch, each side consumes $(i - i_{lim})/F$ of water, twice the stoichiometric amount | [L1283–1288](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1283-L1288); [L1675–1693](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1675-L1693), [L1744–1762](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1744-L1762) | Yes | NMSU | Model only builds with a catalyst |
| I | `_get_performance_contents` uses `self.power_electrical`, which is commented out ([L826–833](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L826-L833)) | [L4281–4297](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L4281-L4297) | Yes, by reading. The benchmark does not call the unit's `report()` | NMSU | `AttributeError` if the stack's own `report()` is called |
| J | Scaling: `if ind[3] == "H_+" or "H2O":` and `if ind[3] == "OH_-" or "H2O":` are always true | [L3643](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3643), [L3658](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3658) | Yes | — | Scaling factors only |
| K | `("flow_mol_phase_comp" or "flow_mass_phase_comp") not in …` only tests the first string | [L3085](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3085), [L3166](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3166), [L3208](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3208) | Yes | — | Config check never fires for a mass-basis package |
| L | The acid-channel guess loop is indented inside the base-channel loop, so it runs once per base state block | [L3206–3249](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3206-L3249) | Yes | — | Initialization time only |
| M | `disable_zero_transport_constraints` runs once, at initialization, and compares the *current* values. If a parameter that was 0 is later made non-zero (e.g. in a sweep), its flux stays fixed at 0 | [L2984–3048](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2984-L3048) | Yes, by reading | NMSU | Silent wrong results in sweeps |
| N | Docstring says "0D" | [L113](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L113) | Yes | Upstream name | Cosmetic |

**Claims in earlier documents that needed qualifying:**

- *"Salt-concentration proxies use one ion"* (equations doc, Section 16.10). True, but in normal operation `smooth_min(Na⁺, Cl⁻)`, which upstream uses, gives the same value: Cl⁻ is the minority ion in the base and Na⁺ in the acid. It is a robustness issue (wrong if the acid ever holds more Na⁺ than Cl⁻), not an error at the benchmark points.
- *"Co-ion transport assigned to salt ions"* (chat cause C; equations doc, Section 16.3). Confirmed, but it is **not** a charge-balance problem: the IEM transport numbers still sum to 1 in `bpmed.py`. It is a physics and feasibility problem (Section 4, P2).

---

## 3. Electroneutrality: causes and sizes

### 3.1 The condition

Neither the model nor MCAS enforces $\sum_j z_jc_j = 0$. Each channel stays neutral only if the net charge flux into it is zero at every $x$:

$$
q_k(x) \equiv F\sum_j z_j\,N_{j,k}(x) = 0,\qquad k \in \{D, A, B\}.
$$

Each channel lies between two membranes that carry the same current density $i$. So $q_k = 0$ holds if, and only if, the ionic fluxes through each membrane carry exactly $i$ (Biesheuvel et al., 2022, use the same local-electroneutrality assumption to write their channel balances, their Eq. 48 and after). Summing $z_j\dot m_{k,j}$ of Section 6.8:

$$
\begin{aligned}
q_A &= \underbrace{F J_{split}}_{=\ i - i^{bpm}_{lim}} + \underbrace{F\textstyle\sum_j z_jJ^{mig}_{bpm,j}}_{\eta\, i^{bpm}_{lim}\ \text{if active; 0 with bug A}} + \underbrace{F\textstyle\sum_j z_jJ^{mig}_{aem,j}}_{-\eta\, i\,\sum_j t_{aem,j}} + \underbrace{F\textstyle\sum_j z_jJ^{diff}_{aem,j}}_{\ne 0\ \text{(bug B)}} \\
q_B &= -F J_{split} - F\textstyle\sum_j z_jJ^{mig}_{bpm,j} + \eta\, i\textstyle\sum_j t_{cem,j} + F\textstyle\sum_j z_jJ^{diff}_{cem,j} \\
q_D &= \tfrac{1}{N_{es}}\Big[\eta\, i\textstyle\sum_j t_{aem,j} - \eta\, i\textstyle\sum_j t_{cem,j} - F\textstyle\sum_j z_j\big(J^{diff}_{aem,j} + J^{diff}_{cem,j}\big)\Big]
\end{aligned}
$$

With $\eta = 1$, $\sum t = 1$ in each IEM, bug A repaired and only one salt cation and anion, the migration and splitting terms cancel exactly. **What remains is the diffusion term (bug B).**

### 3.2 Sizes in the benchmark

| | Optimized point ($i \approx 450$ A m⁻²) | Square point ($i$ = 52–87 A m⁻²) |
|---|---|---|
| Bug A, $i^{bpm}_{lim}$ | 18–21 A m⁻² (4–5 % of $i$) | 0.8 → 87 A m⁻²; at the outlet $i^{bpm}_{lim} = i$ and water splitting stops |
| Bug B, IEM diffusion | diluate +33 → +44, acid +38 → +41, base −71 → −85 A m⁻² (8–19 % of $i$) | up to −111 A m⁻² in the acid at the inlet, i.e. more than $i$ |
| Which dominates | B. Fixing A alone makes the outlet imbalance *worse* (Section 1.2) | A. Fixing A alone cuts the acid imbalance from 85 % to 13 % |
| Bugs C, D, E, F | 0 (latent) | 0 (latent) |

Why bug B is large here: the diluate is 6 M NaCl, the acid and base start almost salt-free, and the AEM/CEM diffusivities differ by a factor of 1.3–2.5 between Na⁺ and Cl⁻. The AEM passes Cl⁻ 2.5 times faster than Na⁺ ($1.9\times10^{-10}$ vs $7.5\times10^{-11}$ m² s⁻¹), so the diluate gains positive charge and the acid gains Cl⁻. In the base, Cl⁻ (1,136 mol m⁻³) diffuses back into the diluate far more slowly than its concentration gradient suggests, while Na⁺ (4,933 mol m⁻³) faces almost no gradient.

**Conclusion: A and B must both be fixed.** C, D, E and F should be fixed at the same time so they do not become the next cause.

---

## 4. Physics inaccuracies

These do not break charge balance (except P1, which is bug B), but they make the model's predictions questionable. Ordered by expected impact on the flowsheet results.

| # | Issue | Evidence | Impact |
|---|---|---|---|
| P1 | **Uncoupled ion diffusion** (bug B). A real membrane develops a diffusion potential that slows the faster ion and speeds the slower one, so diffusion carries no net current. Fidaleo & Moresi (2005, Eq. 2) and Wright et al. (2018, Eqs. 14–15, the ED formulation Dhanasekaran et al. 2025 cite for their Eq. 6) diffuse the *salt* as one neutral solute; Wilhelm et al. (2001, Eqs. 15–17) eliminate the shared potential drop between the cation and anion flux equations | Section 3 | Charge balance; salt leakage into acid and base |
| P2 | **No proton or hydroxide leakage.** `bpmed.py` sets $t = D = 0$ for H⁺ and OH⁻ in the AEM and CEM. The non-selective share of the IEM current (3 % AEM, 4 % CEM) is carried by Na⁺ *leaving the acid* and Cl⁻ *leaving the base*. In reality H⁺ leaks back through the AEM and OH⁻ through the CEM; Lugo et al. (2026) found proton leakage to be "a dominant mass transfer loss at all scales" and calibrated a +95 % H⁺ diffusivity in the AEM to match it | `bpmed.py` L1114–1117, L1152–1155; `validation/README.md`: NMSU predicts acid +47 % and base +137 % above the Lugo experiment at 180 min, at ~100 % current efficiency | Current efficiency and product strength overpredicted. Also a feasibility risk: if Na⁺ in the acid or Cl⁻ in the base nears 0, the fixed co-ion flux would drive it negative (the chat found that the model fails to solve with IEM diffusion switched off) |
| P3 | **Fixed transport numbers at 6 M NaCl.** $t_{aem,Cl^-} = 0.97$ and $t_{cem,Na^+} = 0.96$ are constants. Donnan exclusion weakens as the external concentration approaches the fixed-charge concentration, so co-ion transport rises with salinity. Lugo et al. (2026, Eq. 4) and Culcasi et al. (2022) compute $t$ from membrane-phase concentrations and diffusivities | `bpmed.py` L1087–1112 | Underpredicts co-ion leakage at high salinity |
| P4 | **BPM salt leakage (empirical $i^{bpm}_{lim}$).** Three problems: (a) the code has $D F\bar c^2/(\ell_{bpem}X)$; Wilhelm et al. (2001, Eq. 22) give $2FD_mc_s^2/(s\,c_{FIX})$ with $s$ the thickness of **one** layer. `bpmed.py` sets $\ell_{bpem} = 2 \times 570$ µm, so the code is 4 times smaller than Wilhelm. (b) In Wilhelm, $c_s$ is the electrolyte concentration next to the BPM; in production it maps to the acid/base concentration (their Eqs. 8 and 23 use $c_{H^+}^{PROD}$), not to the salt impurity the code uses ($c_{B,Cl^-}$, $c_{A,Na^+}$). With pure acid and base the code predicts almost no leakage. (c) Nothing caps $i^{bpm}_{lim}$ at $i$. Because `flux_splitting` ≥ 0, `eq_current_relationship` forces $i \ge i^{bpm}_{lim}$; at the square-point outlet water splitting stops and the BPM current is all salt | [L1256–1276](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1256-L1276), [L1489–1493](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1489-L1493); Section 1.2, square point, $x = 1$ | Product purity; in constant-voltage mode it can pin the current |
| P5 | **BPM voltage below the thermodynamic minimum.** $U_{bpm}$ comes only from the field-enhanced kinetics (Section 6.4). There is no reversible term for the pH difference. Strathmann et al. (1997, Eq. 16) give 0.814 V for a BPM in water; the validation run gives only 0.55 V per triplet. Lugo et al. (2026, Eq. 10) add $E_{BPM}$ from ΔpH | `validation/README.md` | Underpredicts BPM voltage; with an empirical resistance compensating, the overall voltage is still off (2.5× on the Lugo stack) |
| P6 | **Empirical membrane resistance.** $\tfrac15(0.108/\sum\rho + 0.0492)$ Ω m² per triplet, hard-coded. The form $r_0 + r_1/c$ is upstream's (`membrane_areal_resistance_coef_0/1`, which upstream exposes as variables); the numbers and the $/5$ have no source in the code. The $/5$ may be a per-triplet conversion of a fit to a 5-triplet stack (the Lugo bench stack has 5 triplets) **[hypothesis]**. It uses mass concentrations of only four ions and ignores the diluate, the membrane thickness and conductivity | [L1443–1480](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1443-L1480) | Voltage and energy; the NMSU voltage is 2.5× the Lugo experiment |
| P7 | **BPM water transport.** (a) An electro-osmotic term $t_{w,bpem}\,i/F$ moves water from base to acid through the BPM ($t_{w,bpem} = 5.05$ in `bpmed.py`, i.e. ~0.024 mol m⁻² s⁻¹ at 450 A m⁻²). In a BPM, H⁺ and OH⁻ leave the junction in opposite directions, so there is no net migration path from base to acid. (b) Osmosis goes the wrong way (bug G) | [L1823–1825](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1823-L1825), [L2005–2018](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2005-L2018) | Acid/base volumes and concentrations; the validation run already shows the NMSU acid tank gaining far too much water (2.37 L vs ~1 L measured) |
| P8 | **Onsager constant.** The code uses 0.0936 K² V⁻¹ m. $e^3/(8\pi\varepsilon_0k_B^2)$ = 0.0970 K² V⁻¹ m (CODATA constants); 0.09636 is the value commonly quoted. 0.0936 looks like a transcription of 0.09636 **[original source not verified]** | [L2761](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2761) | ~3 % on the field term; absorbed by the fitted $k_2^0$, $k_a$, $k_b$ |
| P9 | **No H⁺ + OH⁻ recombination** ($K_w$). Once H⁺ or OH⁻ leakage is added (fixing P2), both ions can coexist in one channel | — | Needed only after P2 is fixed |
| P10 | **Isothermal**; hydrodynamics ($Re$, $\Delta P$) from the diluate inlet only; constant density | Section 6.10 | Lugo (2026) models a temperature rise; smaller effect |

---

## 5. Proposed fixes

These were the proposals. **F1a, F2b, F3, F4, F5, F6 and F7 (G–N) are now implemented, together with bug C (Section 0).** Each lists the edits it needs, so you can pick. The **recommended minimal set for electroneutrality** is **F1 + F2b + F3 + F4 + F5**, plus the diagnostic **F6**. That set makes $q_k = 0$ hold identically, for any parameter values, with about 40 changed lines in the model file and none in `bpmed.py`.

### F1. Bug A: stop zeroing the BPM salt flux (required)

**Option F1a (smallest; recommended).** In the BPM loop of `disable_zero_transport_constraints` ([L3014–3019](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3014-L3019)):

- skip the loop entirely when `has_catalyst=True` (that branch uses neither $D$ nor $t$);
- otherwise test `ion_trans_number_membrane["bpem", j] == 0` instead of the diffusivity.

About 3 changed lines. Same effect as the run-time patch `patch_bpm_check` (since removed) that the benchmark used.

**Option F1b (also fixes bug C).** Return to the upstream form for the catalyst branch,

$$
J^{mig}_{bpm,j} = t_{bpem,j}\,\frac{\eta\, i^{bpm}_{lim}}{z_jF},
$$

and keep the check on $t_{bpem,j}$. This needs `bpmed.py` to set $t_{bpem,Na^+} = t_{bpem,Cl^-} = 0.5$ (they are 0 now, L1128–1129), which is Wilhelm et al. (2001, Eq. 7) for a quasi-symmetric BPM. It is more general (any number of salt ions, with $\sum_{cat}t + \sum_{an}t = 1$), but it is a flowsheet change too.

### F2. Bug B: make IEM diffusion carry no net current (required)

**Option F2a: diffuse NaCl as a neutral salt.** Following Fidaleo & Moresi (2005, Eq. 2), give Na⁺ and Cl⁻ the same diffusive flux through each IEM:

$$
J^{diff}_{m,\mathrm{Na^+}} = J^{diff}_{m,\mathrm{Cl^-}} = -\frac{D^{salt}_m}{\ell_m}\left(c^{salt}_{out} - c^{salt}_{D}\right),
\qquad c^{salt} = \text{smooth\_min}(c_{\mathrm{Na^+}}, c_{\mathrm{Cl^-}}),
$$

with, for example, the Nernst–Hartley salt diffusivity $D^{salt}_m = 2D_{m,+}D_{m,-}/(D_{m,+} + D_{m,-})$ from the existing per-ion inputs **[standard result; textbook source not in Zotero]**.

- Edits: the two bulk branches of `eq_nonelec_mono_cem_flux` / `eq_nonelec_mono_aem_flux`.
- Pros: tiny; matches the salt-proxy approach already used for the BPM.
- Cons: NaCl-only (the model already hard-codes Na⁺/Cl⁻ elsewhere); cannot represent H⁺ or OH⁻ diffusion, so it does not help P2.

**Option F2b: add a diffusion potential (recommended).** Keep one Fick term per ion, and add one potential $\Delta\phi^d_m(t,x)$ per IEM that is fixed by requiring the diffusion fluxes to carry zero net current (a linearized Nernst–Planck, or Henderson-type, closure):

$$
J^{diff}_{m,j} = -\frac{D_{m,j}}{\ell_m}\left[\Delta c_j + z_j\,\bar c_j\,\frac{F}{RT}\,\Delta\phi^d_m\right],\qquad
\bar c_j = \tfrac12\left(c_{j,out} + c_{j,D}\right),\qquad
\sum_j z_j\,J^{diff}_{m,j} = 0 .
$$

- This is the same finite-difference Nernst–Planck form, with arithmetic-mean concentrations, that Wilhelm et al. (2001, Eqs. 15–16) use, applied here to the diffusive part only. Wilhelm write it for monovalent ions, so $z_j = \pm1$ appears only as the sign of the migration term, and the potential drop is shared by both ions, as $\Delta\phi^d_m$ is here (one per membrane, not per ion). Three differences: Wilhelm use one average diffusivity $D^m$ for both ions, membrane-phase concentrations (the counter-ion mean includes $c_{FIX}$, Eqs. 13–14), and a single $\Delta U$ for the whole layer, eliminated through flux continuity and BPM symmetry (Eqs. 17–18) rather than a zero-current condition. The migration part stays $t_j\,\eta\,i/(z_jF)$, so each IEM still carries exactly $\eta\, i$. The exact constant-field version is Goldman (1943), which `lugo_bmed_updated.py` already uses.
- Edits: one new variable `potential_diff_x["cem"/"aem", t, x]`; one new constraint `eq_zero_diffusion_current`; the two bulk diffusion branches; one scaling factor. In `disable_zero_transport_constraints`, fix $\Delta\phi^d_m = 0$ and deactivate the new constraint when every ion diffusivity in that membrane is 0 (otherwise the constraint is $0 = 0$).
- Pros: general (any ions, including H⁺/OH⁻ once P2 is addressed); neutral for any parameters; no flowsheet change.
- Cons: about 25 lines; one extra unknown per membrane per node. The fixed $t_j$ and the diffusion-potential correction are not a fully consistent Nernst–Planck model, but they are consistent in charge.

**Option F2c: full Nernst–Planck flux with the field solved from the current.** This is what `lugo_bmed_updated.py` does (Goldman flux, $F\sum_jz_jJ_j = i$). It replaces $t_j$ altogether, so it is not a minimal edit; listed for completeness.

Both F2a and F2b keep the Nernst-diffusion-layer branches (L1918–1925, L1980–1987) inconsistent unless the same change is applied there. These branches are off in `bpmed.py`.

### F3. Bug D: apply $\eta$ consistently (latent; 2 edits)

Treat $\eta i$ as the ionic current everywhere:

- `eq_current_relationship`: $\eta\, i = i^{bpm}_{lim} + F J_{split}$;
- drop $\eta$ from the catalyst-branch BPM salt flux (L1856).

Then the acid gets $F J_{split} + i^{bpm}_{lim} - \eta i = 0$. (Alternative: remove `current_utilization` from the ion terms altogether.)

### F4. Bug E: one $N_{es}$ convention for all channels (latent; 1 edit)

The voltage equation treats the stack as $N_{es}$ groups of $N/N_{es}$ triplets in parallel, while all $N$ triplets carry flow. On that reading, every channel exchanges $\propto N$, so remove `/ self.electrical_stage_num` from `eq_mass_transfer_term_diluate` (L2039), as upstream has it. **Please confirm what $N_{es}$ is meant to represent**; if it means hydraulic stages in series instead, the voltage and power equations are what need changing.

### F5. Bug F: let H⁺/OH⁻ migrate through the CEM (1 edit)

Change `elif j in self.ion_set and j not in ["H_+", "OH_-"]` (L1780) to `elif j in self.ion_set`, as upstream and the AEM have it. No change at current settings ($t_{cem,H^+} = t_{cem,OH^-} = 0$, and the zero-check removes them), but it is a prerequisite for modeling OH⁻ leakage.

### F6. Diagnostic and benchmark test (recommended)

- Add an `Expression` `charge_flux_into_channel[t, x, k]` $= F\sum_j z_j\,\dot m_{k,j}/(w\beta N)$ and `charge_concentration[t, x, k]` $= \sum_j z_jc_j$ (the names `lugo_bmed_updated.py` uses).
- Add a test that solves the benchmark of Section 1 (square point; optimized point marked slow) and checks the criterion of Section 1.2.

### F7. Other bugs (optional, small)

| Bug | Fix |
|---|---|
| G (BPM osmosis sign) | Use $(\pi_A - \pi_B)$ in `eq_nonelec_bpem_flux`, so water moves base → acid when the acid has the higher osmotic pressure |
| H | Leave as is, or delete the non-catalyst branches and the `has_catalyst` option |
| I | Return `self.get_power_electrical(time_point)` instead of `self.power_electrical[time_point]` |
| J | `ind[3] in ("H_+", "H2O")`, `ind[3] in ("OH_-", "H2O")` |
| K | `not ({"flow_mol_phase_comp", "flow_mass_phase_comp"} & set(...define_state_vars()))` |
| L | De-indent the acid loop |
| M | Note in the docstring, or re-run the check at each `initialize` and reactivate constraints whose parameter became non-zero |

### F8. Physics improvements (not needed for electroneutrality; for a later stage)

| Issue | Option |
|---|---|
| P2 (proton/hydroxide leakage) | Move the IEM co-ion share from Na⁺/Cl⁻ to H⁺ (AEM) and OH⁻ (CEM), with F5 and P9; or use concentration-weighted co-ion transport numbers $t_j \propto z_j^2D_jc_j$ (Lugo 2026, Eq. 4), which vanish when the ion is absent and so also remove the feasibility risk |
| P4 (BPM leakage) | Use Wilhelm's Eq. 22 with layer thickness $s = \ell_{bpem}/2$ and $c_s$ = total electrolyte concentration next to the BPM; cap the salt share with `smooth_min(i, i_lim)` as the non-catalyst branch already does |
| P5 | Add $E_{BPM} = (RT/F)\ln 10\,\Delta\mathrm{pH}$ to the voltage (Lugo 2026, Eq. 10) |
| P6 | Expose the resistance coefficients as variables (as upstream does) and refit them, or use a conductivity-based IEM resistance (Lugo 2026, Eqs. 5 and 9) |
| P7 | Drop the electro-osmotic BPM term or set $t_{w,bpem} = 0$ in `bpmed.py`; fix the osmosis sign (G) |
| P8 | Use $e^3/(8\pi\varepsilon_0k_B^2)$ from `Constants` |

---

## 6. Equations

Notation as in [`Bipolar_and_Electrodialysis_1D_nmsu_equations.md`](Bipolar_and_Electrodialysis_1D_nmsu_equations.md). Fluxes are molar fluxes (mol m⁻² s⁻¹) **into** the channel named in the variable's docstring. Indices: $t$ time, $x\in[0,1]$ normalized length, $j$ component, $m\in\{cem, aem, bpem\}$.

**Citation key:** **[U]** = as in upstream WaterTAP; **[V: …]** = equation form checked against that paper's full text; **[nv]** = candidate source not verified (not in the Zotero library); **[E]** = empirical, no source given in code.

### 6.1 Stack layout

```
cathode (−)                                                         anode (+)
   … | BPM | base (B) | CEM | diluate (D) | AEM | acid (A) | BPM | base | …
```

Cations leave D through the CEM into B; anions leave D through the AEM into A. In each BPM, H⁺ goes toward the cathode into A and OH⁻ toward the anode into B. Salt leaking through a BPM moves Na⁺ from B to A and Cl⁻ from A to B.

### 6.2 Control-volume balances (IDAES)

For each channel $k\in\{D,B,A\}$ and component $j$ (steady state), with molar flow $F_{k,j}$ and mass-transfer term $\dot m_{k,j}$ (mol m⁻¹ s⁻¹):

$$
\frac{1}{L}\frac{dF_{k,j}}{dx} = \dot m_{k,j}(x),\qquad
\frac{1}{L}\frac{dP_k}{dx} = \Delta P_k(x),\qquad T_k(x) = T_k(0).
$$

Built by `ControlVolume1DBlock` (L527–646); backward finite differences, 10 elements. **[U]**. Plug-flow channel balance of the same form: Biesheuvel et al. (2022), Eq. 48 **[V]**.

### 6.3 Geometry

| Eq. | Expression | Constraint, lines | Source |
|---|---|---|---|
| (1) | $A_{bpm} = wLN$ | `membrane_area_constraint`, [L703–705](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L703-L705) | geometry (NMSU addition) |
| (2) | $v_k = Q_k/(w\beta h_k\varepsilon N)$ | `eq_get_velocity_*`, [L1128–1175](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1128-L1175) | geometry **[U]** |

### 6.4 BPM: salt leakage, current split and water splitting

| Eq. | Expression | Constraint, lines | Source |
|---|---|---|---|
| (3) | $c^{salt}_{aem} = c_{B,\mathrm{Cl^-}}$, $c^{salt}_{cem} = c_{A,\mathrm{Na^+}}$, $c^{salt}_D = c_{D,\mathrm{Na^+}}$ (or fixed references) | `eq_salt_aem/cem/dilu`, [L1182–1249](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1182-L1249) | upstream uses `smooth_min(Na⁺, Cl⁻)` |
| (4) | $i^{bpm}_{lim} = \dfrac{D_{salt}\,F\left[\tfrac12(c^{salt}_{aem} + c^{salt}_{cem})\right]^2}{\ell_{bpem}\,X}$ (`Empirical`), or a fixed value (`InitialValue`) | `eq_current_dens_lim_bpem`, [L1256–1276](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1256-L1276) | **[U]**; same scaling as Wilhelm et al. (2001), Eq. 22, $i_{lim} = 2FD_m c_s^2/(s\,c_{FIX})$ **[V]**, but differs by a factor 2 (or 4 if $\ell_{bpem} = 2s$) and in what $c_s$ means (P4). Strathmann et al. (1997), Eqs. 20–32, derive the full form **[V]** |
| (5) | $i = i^{bpm}_{lim} + F J_{split}$ | `eq_current_relationship`, [L1489–1493](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1489-L1493) | **[U]**; Wilhelm et al. (2001): H⁺ and OH⁻ carry $i_{APP} - i_{LIM}$ (Eq. 3) **[V]** |
| (6) | $\hat E = \dfrac{0.0936}{T_B^2\,\varepsilon_r}\sqrt{\dfrac{F X U_{bpm}}{\varepsilon_0\varepsilon_r}}$ | `eq_voltage_membrane_drop_non_dim`, [L2768–2778](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2768-L2778) | Onsager (1934) field parameter $b = e^3E/(8\pi\varepsilon_0\varepsilon_rk_B^2T^2)$ **[nv]**; constant see P8. $E = \sqrt{FXU/(\varepsilon_0\varepsilon_r)}$ is the peak field of an abrupt symmetric junction, consistent with Strathmann et al. (1997), Eq. 12 **[V]** |
| (7) | $J_{split} = k_2^0\,c_w\,f(\hat E)\left(\dfrac{X^{cat}_{cem}}{k_a} + \dfrac{X^{cat}_{aem}}{k_b}\right)\lambda$, with $f(\hat E) = \sum_{n=0}^{39}\dfrac{(2\hat E)^n}{n!\,(n+1)!}$ and $\lambda = \sqrt{\left|\dfrac{U_{bpm}\varepsilon_0\varepsilon_r}{FX}\right|}$ | `eq_flux_splitting`, [L2785–2805](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2785-L2805) | **[U]**. $f$ is the Onsager (1934) second-Wien-effect series, $I_1(2\sqrt{2b})/\sqrt{2b}$ **[nv]**. Catalytic (protonation/deprotonation) enhancement as in Mareev et al. (2020) **[nv]**, cited by Lugo et al. (2025) for BPM water splitting. $\lambda$ = one-side depletion width, Strathmann et al. (1997), Eq. 12 **[V]** (0.814 V, $X$ = 1 M, $\varepsilon_r$ = 78.5 gives $2\lambda$ = 4.84 nm, reproduced) |
| (8) | Acid side: $G^A_{\mathrm{H^+}} = J_{split}$, $G^A_{\mathrm{H_2O}} = -\tfrac12J_{split}$. Base side: $G^B_{\mathrm{OH^-}} = J_{split}$, $G^B_{\mathrm{H_2O}} = -\tfrac12J_{split}$ | `eq_generation_cem_flux` [L1638–1697](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1638-L1697), `eq_generation_aem_flux` [L1706–1766](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1706-L1766) | stoichiometry H₂O → H⁺ + OH⁻ **[U]** |
| (9) | BPM salt: $J^{mig}_{bpm,j} = \tfrac12\,\eta\,i^{bpm}_{lim}/(z_jF)$ for each salt ion (base → acid positive); BPM water: $J^{mig}_{bpm,\mathrm{H_2O}} = t_{w,bpem}\,i/F$ | `eq_elec_migration_bpem_flux`, [L1821–1872](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1821-L1872) | ½: Wilhelm et al. (2001), Eq. 7, $i_{LIM} = 2FJ^{LIM}_{M^+}$ **[V]**; upstream uses $t_{bpm,j}$ instead |
| (10) | BPM osmosis: $J^{diff}_{bpm,\mathrm{H_2O}} = \dfrac{\rho_w}{M_w}L_{p,bpem}(\pi_B - \pi_A)$ (base → acid positive) | `eq_nonelec_bpem_flux`, [L2005–2018](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2005-L2018) | **[U]**; sign wrong (bug G) |

### 6.5 IEM fluxes

| Eq. | Expression | Constraint, lines | Source |
|---|---|---|---|
| (11) | CEM (D → B): $J^{mig}_{cem,j} = t_{cem,j}\dfrac{\eta\, i}{z_jF}$ ($j$ ion, not H⁺/OH⁻); $J^{mig}_{cem,\mathrm{H_2O}} = t_{w,cem}\,i/F$ | `eq_elec_migration_mono_cem_flux`, [L1775–1789](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1775-L1789) | Fidaleo & Moresi (2005), Eqs. 1–3 (migration and electro-osmosis) **[V]**; Lugo et al. (2026), Eqs. 7–8 **[V]** |
| (12) | AEM (D → A): $J^{mig}_{aem,j} = -t_{aem,j}\dfrac{\eta\, i}{z_jF}$ (all ions); $J^{mig}_{aem,\mathrm{H_2O}} = t_{w,aem}\,i/F$ | `eq_elec_migration_mono_aem_flux`, [L1798–1812](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1798-L1812) | as (11) |
| (13) | Ion diffusion: $J^{diff}_{cem,j} = -\dfrac{D_{cem,j}}{\ell_{cem}}(c_{B,j} - c_{D,j})$, $J^{diff}_{aem,j} = -\dfrac{D_{aem,j}}{\ell_{aem}}(c_{A,j} - c_{D,j})$ | `eq_nonelec_mono_cem_flux` [L1881–1934](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1881-L1934), `eq_nonelec_mono_aem_flux` [L1943–1996](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1943-L1996) | **[U]**. Per ion; Fidaleo & Moresi (2005, Eq. 2) apply it to the neutral salt, Lugo et al. (2026, Eq. 7) to membrane-phase (Donnan) concentrations **[V]**. Bug B |
| (14) | Osmosis: $J^{diff}_{cem,\mathrm{H_2O}} = \dfrac{\rho_w}{M_w}L_{p,cem}(\pi_B - \pi_D)$, $J^{diff}_{aem,\mathrm{H_2O}} = \dfrac{\rho_w}{M_w}L_{p,aem}(\pi_A - \pi_D)$ | same constraints | Spiegler–Kedem form with $\sigma = 1$, $\Delta P = 0$: Fidaleo & Moresi (2005), Eq. 4 **[V]** |

With the Nernst diffusion layer on, (13) uses membrane-surface concentrations and (14) scales $\pi$ by $(1 \pm i/i_{lim})$ (Section 6.9).

### 6.6 Electrical model

| Eq. | Expression | Constraint, lines | Source |
|---|---|---|---|
| (15) | $r_{tot} = \left[\tfrac15\left(\dfrac{0.108}{\rho_{A,\mathrm{H^+}} + \rho_{A,\mathrm{Cl^-}} + \rho_{B,\mathrm{Na^+}} + \rho_{B,\mathrm{OH^-}}} + 0.0492\right) + \dfrac{h_B}{\kappa_B} + \dfrac{h_A}{\kappa_A} + \dfrac{h_D}{\kappa_D}\right]\dfrac{N}{N_{es}} + r_{el}$ | `eq_get_total_areal_resistance_x`, [L1392–1480](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1392-L1480) | form $r_0 + r_1/c$ **[U]**; numbers **[E]** (P6). $h/\kappa$: series ohmic resistance of the channels, as in Lugo et al. (2026), Eq. 9 **[V]** |
| (16) | Constant current: $i\,w\beta L = I$ | `eq_get_current_density`, [L1500–1508](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1500-L1508) | **[U]** |
| (17) | Constant voltage: $i\,r_{tot} + \dfrac{N}{N_{es}}\left(U_{bpm} + \Phi\right) = V$ | [L1511–1566](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1511-L1566) | **[U]**; $\Phi$ = optional IEM and diffusion-layer potentials (6.9) |
| (18) | $V(x)$ = left side of (17) | `eq_get_voltage_x`, [L1573–1629](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1573-L1629) | **[U]** |

### 6.7 Power

| Eq. | Expression | Constraint, lines | Source |
|---|---|---|---|
| (19) | $P(0) = 0$, $\dfrac{dP}{dx} = V(x)\,i(x)\,N_{es}\,w\beta L$ | `eq_power_electrical`, [L2091–2104](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2091-L2104) | $P = \int V\,i\,dA$ **[U]** |
| (20) | $SEC \cdot Q_D(1) = P(1)$ | `eq_specific_power_electrical`, [L2110–2120](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2110-L2120) | **[U]** |

### 6.8 Channel mass-transfer terms

| Eq. | Expression | Constraint, lines |
|---|---|---|
| (21) | $\dot m_{D,j} = -\left(J^{mig}_{aem,j} + J^{mig}_{cem,j} + J^{diff}_{aem,j} + J^{diff}_{cem,j}\right)w\beta\,\dfrac{N}{N_{es}}$ | `eq_mass_transfer_term_diluate`, [L2028–2040](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2028-L2040) |
| (22) | $\dot m_{B,j} = \left(G^B_j - J^{mig}_{bpm,j} - J^{diff}_{bpm,j} + J^{mig}_{cem,j} + J^{diff}_{cem,j}\right)w\beta N$ | `eq_mass_transfer_term_basate`, [L2050–2062](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2050-L2062) |
| (23) | $\dot m_{A,j} = \left(G^A_j + J^{mig}_{bpm,j} + J^{diff}_{bpm,j} + J^{mig}_{aem,j} + J^{diff}_{aem,j}\right)w\beta N$ | `eq_mass_transfer_term_acidate`, [L2072–2084](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2072-L2084) |

Upstream form, except for $N_{es}$ in (21) (bug E).

### 6.9 Optional blocks (off in `bpmed.py`)

**Non-ohmic membrane potential** (`has_nonohmic_potential_membrane`, [L2122–2208](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2122-L2208)):

$$
\phi^{mem}_m = \frac{RT_D}{F}\left(\sum_{cat}\frac{t_{m,j}}{z_j} + \sum_{an}\frac{t_{m,j}}{z_j}\right)\ln\frac{\sum_jc^s_{m,cl,j}}{\sum_jc^s_{m,ar,j}}
$$

Membrane (Donnan + diffusion) potential from transport numbers, as in WaterTAP's ED models **[U]**; a standard IEM membrane-potential form (e.g. Strathmann, 2004) **[nv]**. Note: for an ideal CEM ($t_{Na^+} = 1$) the bracket is 1; for an ideal AEM ($t_{Cl^-} = 1$) it is −1.

**Nernst diffusion layer** (`has_Nernst_diffusion_layer`, [L2210–2722](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2210-L2722)): limiting current $i_{lim}$ (`InitialValue` scaled by diluate cations; `Empirical` $a\,v_D^b\,c^{salt}_D$ with $a = 25$, $b = 0.5$ **[E]**; `Theoretical` $Sh\,D_{salt}F/(d_h\,\Delta t_{cem})\sum_{cat}z_jc_{D,j}$), polarization ratios $c^s/c = 1 \pm i/i_{lim}$, ohmic and non-ohmic potentials across the layers, and layer thicknesses $\delta = F\bar D\,c/(\Delta t\,i_{lim})$. The Nernst film model is standard (Strathmann, 2004) **[nv]**; the code follows WaterTAP's monopolar ED 1D model **[U]**. Two caveats: the polarization ratio is applied to every ion (including the BPM faces), and $\delta_{aem}$ carries a minus sign that gives a positive thickness only because $\Delta t_{aem} < 0$ for an anion-selective membrane.

### 6.10 Hydrodynamics (`Darcy_Weisbach`, `Gurreri`, `conventional` in `bpmed.py`)

| Eq. | Expression | Constraint, lines | Source |
|---|---|---|---|
| (24) | $d_h = \dfrac{2h_Dw\beta\varepsilon}{h_D + w\beta}$ (or $\dfrac{4\varepsilon}{2/h_D + (1-\varepsilon)S_v}$) | `eq_hydraulic_diameter`, [L2840–2874](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2840-L2874) | **[U]** |
| (25) | $Re = \rho v_D(0)d_h/\mu$, $Sc = \mu/(\rho D_{salt})$, $Sh = 0.29\,Re^{0.5}Sc^{0.33}$ | `eq_Re/Sc/Sh`, [L2879–2901](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2879-L2901) | **[U]**; $Sh$ correlation as in WaterTAP's ED documentation (attributed there to Kuroda et al., 1983) **[nv]** |
| (26) | $\Delta P' = \rho f v_D(0)^2/(2d_h)$ | `eq_pressure_drop`, [L2940–2948](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2940-L2948) | Darcy–Weisbach **[U]** |
| (27) | $f = 4\cdot50.6\,\varepsilon^{-7.06}Re^{-1}$ (Gurreri) or $4\cdot9.6\,\varepsilon^{-1}Re^{-0.5}$ (Kuroda) | `eq_friction_factor`, [L2957–2973](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2957-L2973) | **[U]**; Gurreri et al. and Kuroda et al. (1983) per WaterTAP's ED documentation **[nv]** |
| (28) | $\Delta P_k(x) = -\Delta P'$ for all three channels | `eq_deltaP_*`, [L1085–1104](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1085-L1104) | **[U]**; all channels use the diluate inlet (P10) |

### 6.11 Initialization step that changes the equations

`disable_zero_transport_constraints` ([L2984–3048](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2984-L3048)) deactivates each flux equation whose driving parameter is 0 and fixes the flux at 0: IEM migration if $t_{m,j} = 0$, IEM diffusion if $D_{m,j} = 0$, **BPM migration if $D_{bpem,j} = 0$ (bug A)**, and any mass-transfer term whose fluxes are all 0.

---

## 7. Reproducing the benchmark

Environment: the project's `brine-valorization` conda environment, built from `environment.yml` with micromamba (Python 3.12, Reaktoro 2.13, cyipopt, WaterTAP 1.8.0, IDAES 2.13.0; IPOPT from `idaes get-extensions`).

The run script is not in the repository (no code was added in this review). It does the following, using functions that are already in the repository:

1. `m = flowsheets.bpmed.build_bpmed(NaCl=360, stages=1, add_feed_bleed_for_acid_base=True, add_feed_bleed_for_brine=False, add_mvc=False)`, with `u = m.fs.bpmed.bpmed[0]`.
2. Optionally, the run-time patch `patch_bpm_check(u)` (the "A fixed" variant; since removed, as fix F1a makes it unnecessary) before any initialization.
3. Either `flowsheets.bpmed.initialize(m)` (optimized point), or the square point: the first part of `initialize` up to `m.fs.costing.initialize()`, then one IPOPT solve.
4. At each $x$: `electroneutrality_validation.nmsu_test_stack.nmsu_breakdown(u, x)` (by mechanism) and `nmsu_net(u, x)` (from the solved mass-transfer terms), and $\sum_j z_j c_j$ from `conc_mol_phase_comp` of each channel.

Run time: about 10 min for the optimized point, 2 min for the square point. F6 proposes turning this into a test.

---

## 8. References

Verified against the full text in the Zotero library unless marked **[not in library]**.

- **Biesheuvel 2022**: P.M. Biesheuvel, S. Porada, M. Elimelech, J.E. Dykstra, Tutorial review of reverse osmosis and electrodialysis, *J. Membr. Sci.* 647 (2022) 120221. doi:10.1016/j.memsci.2021.120221
- **Culcasi 2022**: A. Culcasi, L. Gurreri, A. Cipollina, A. Tamburini, G. Micale, A comprehensive multi-scale model for bipolar membrane electrodialysis (BMED), *Chem. Eng. J.* 437 (2022) 135317. doi:10.1016/j.cej.2022.135317
- **Fidaleo 2005**: M. Fidaleo, M. Moresi, Optimal strategy to model the electrodialytic recovery of a strong electrolyte, *J. Membr. Sci.* 260 (2005) 90–111. doi:10.1016/j.memsci.2005.01.048
- **Goldman 1943**: D.E. Goldman, Potential, impedance, and rectification in membranes, *J. Gen. Physiol.* 27 (1943) 37–60. doi:10.1085/jgp.27.1.37
- **Lugo 2025**: A. Lugo et al., Operational optimization of bipolar membrane electrodialysis for acid and base production in zero liquid discharge of high-salinity brine, *Desalination* 615 (2025) 119290. doi:10.1016/j.desal.2025.119290 (experimental; cites Mareev 2020 for BPM water splitting)
- **Lugo 2026**: A. Lugo et al., Bipolar membrane electrodialysis for acid and base production in high salinity desalination brine – dynamic modeling and system design evaluation, *J. Membr. Sci.* 742 (2026) 125113. doi:10.1016/j.memsci.2025.125113
- **Strathmann 1997**: H. Strathmann, J.J. Krol, H.-J. Rapp, G. Eigenberger, Limiting current density and water dissociation in bipolar membranes, *J. Membr. Sci.* 125 (1997) 123–142. doi:10.1016/S0376-7388(96)00185-8
- **Wilhelm 2001**: F.G. Wilhelm, I. Pünt, N.F.A. van der Vegt, M. Wessling, H. Strathmann, Optimisation strategies for the preparation of bipolar membranes with reduced salt ion leakage in acid–base electrodialysis, *J. Membr. Sci.* 182 (2001) 13–28. doi:10.1016/S0376-7388(00)00519-6
- **Wright 2018**: N.C. Wright, S.R. Shah, S.E. Amrose, A.G. Winter V, A robust model of brackish water electrodialysis desalination with experimental comparison at different size scales, *Desalination* 443 (2018) 27–43. doi:10.1016/j.desal.2018.04.018
- **Kuroda 1983** **[not in library]**: O. Kuroda, S. Takahashi, M. Nomura, Characteristics of flow and mass transfer rate in an electrodialyzer compartment including spacer, *Desalination* 46 (1983) 225–232.
- **Mareev 2020** **[not in library]**: S.A. Mareev, E. Evdochenko, M. Wessling, O.A. Kozaderova, S.I. Niftaliev, N.D. Pismenskaya, V.V. Nikonenko, A comprehensive mathematical model of water splitting in bipolar membranes: impact of the spatial distribution of fixed charges and catalyst at bipolar junction, *J. Membr. Sci.* 603 (2020) 118010 (reference as printed in Lugo 2025, ref. 45).
- **Onsager 1934** **[not in library]**: L. Onsager, Deviations from Ohm's law in weak electrolytes, *J. Chem. Phys.* 2 (1934) 599–615.
- **Strathmann 2004** **[not in library]**: H. Strathmann, *Ion-Exchange Membrane Separation Processes*, Elsevier, 2004 (as cited in Lugo 2025, ref. 42).
- **WaterTAP**: `watertap/unit_models/electrodialysis_bipolar_1D.py`, WaterTAP 1.8.0 (the upstream model; authors as in the file header).

The bibliographic details of the four **[not in library]** entries are from memory or from the citing paper and were not checked. They should be added to Zotero and checked before any of them is cited in a paper; for Gurreri, the exact paper behind the friction-factor correlation could not be identified from the code.
