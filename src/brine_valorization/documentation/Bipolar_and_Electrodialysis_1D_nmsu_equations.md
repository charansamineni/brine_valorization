# Equation reference: `Bipolar_and_Electrodialysis1D`

Source file: [`brine_valorization/src/brine_valorization/unit_models/Biploar_and_Electrodialysis_1D_nmsu.py`](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py) (4,306 lines, as of 2026-12-01).

Every equation below gives the Pyomo constraint name and the line range where it is built. Each range starts at the constraint's `def` line and ends at the end of its body; links open the file at those lines on GitHub-style viewers. If the file is edited, line numbers will shift; constraint names will not.

This model is WaterTAP's bipolar membrane electrodialysis 1D model (authors: Bi, Ladshaw, Hu, Dhanasekaran). It is **not** the Lugo et al. (2026) *J. Membr. Sci.* 742, 125113 model; see Section 17 for the differences.

**Source paper.** The model is described and validated in Dhanasekaran, Senanayake, Lugo, Xu, Walker, Wang & Allu (2025), "Optimal design of power constrained bipolar membrane electrodialysis over a wide brine range", *Chem. Eng. J.* 517, 163497, [doi:10.1016/j.cej.2025.163497](https://doi.org/10.1016/j.cej.2025.163497). It is in the Zotero library. Each equation below has a **Source** note, and Section 18 maps the whole model to the paper. The notes describe the **original** model (before the electroneutrality fixes), which is what the line numbers in this file point to; that file is unchanged from `main`. The model with the fixes is [`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py`](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py).

---

## Contents

1. [Stack layout and sign conventions](#1-stack-layout-and-sign-conventions)
2. [Nomenclature](#2-nomenclature)
3. [Control-volume balances (IDAES, implicit)](#3-control-volume-balances-idaes-implicit)
4. [Geometry and velocity](#4-geometry-and-velocity)
5. [Salt concentrations next to the BPM and the BPM limiting current](#5-salt-concentrations-next-to-the-bpm-and-the-bpm-limiting-current)
6. [Electrical model: resistance, current and voltage](#6-electrical-model-resistance-current-and-voltage)
7. [Water splitting with catalyst (second Wien effect)](#7-water-splitting-with-catalyst-second-wien-effect)
8. [Membrane fluxes](#8-membrane-fluxes)
9. [Channel mass-transfer terms](#9-channel-mass-transfer-terms)
10. [Power and specific energy](#10-power-and-specific-energy)
11. [Optional: non-ohmic membrane potential](#11-optional-non-ohmic-membrane-potential)
12. [Optional: Nernst diffusion layer (concentration polarization)](#12-optional-nernst-diffusion-layer-concentration-polarization)
13. [Hydrodynamics and pressure drop](#13-hydrodynamics-and-pressure-drop)
14. [Equations removed at initialization (`disable_zero_transport_constraints`)](#14-equations-removed-at-initialization)
15. [Which equations are active in the `bpmed.py` flowsheet](#15-which-equations-are-active-in-the-bpmedpy-flowsheet)
16. [Implementation notes and inconsistencies](#16-implementation-notes-and-inconsistencies)
17. [Comparison with Lugo et al. (2026)](#17-comparison-with-lugo-et-al-2026)
18. [Mapping to the source paper (Dhanasekaran et al. 2025)](#18-mapping-to-the-source-paper-dhanasekaran-et-al-2025)

---

## 1. Stack layout and sign conventions

The model has three 1D channels, each an IDAES `ControlVolume1DBlock`:

| Code name | Channel | Built at |
|---|---|---|
| `diluate` | salt (feed) channel, D | [L527–583](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L527-L583) |
| `basate` | base channel, B | [L586–614](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L586-L614) |
| `acidate` | acid channel, A | [L617–646](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L617-L646) |

The repeating triplet, read from how the code assigns membrane surfaces to channels (`eq_set_surface_conc`, [L2142–2166](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2142-L2166)). In the code, `cathode_left` is a membrane's cathode-facing side and `anode_right` its anode-facing side:

```
cathode (−)                                                         anode (+)
   … | BPM | base (B) | CEM | diluate (D) | AEM | acid (A) | BPM | base | …
                  └ CEM cathode_left = B      AEM cathode_left = D
                        CEM anode_right = D   AEM anode_right = A
```

- H⁺ from the BPM goes toward the cathode, into A. OH⁻ goes toward the anode, into B.
- Cations leave D through the CEM into B; anions leave D through the AEM into A.

**Sign convention:** every flux variable `*_flux[t, x, p, j]` is a molar flux (mol m⁻² s⁻¹) *into* the channel named in its docstring. The channel mass-transfer terms (Section 9) add or subtract each flux depending on which side of the membrane the channel sits.

Indices: $t$ time, $x \in [0,1]$ normalized length (the `length_domain`), $p$ phase (`"Liq"`), $j$ component (H₂O plus ions).

---

## 2. Nomenclature

| Symbol | Code variable | Units | Declared at |
|---|---|---|---|
| $L$ | `cell_length` | m | [L519–524](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L519-L524) |
| $w$ | `cell_width` | m | [L678–683](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L678-L683) |
| $h_k$ | `channel_height[k]`, $k\in\{D,B,A\}$ | m | [L684–689](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L684-L689) |
| $\varepsilon$ | `spacer_porosity` | – | [L690–695](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L690-L695) |
| $\beta$ | `shadow_factor` | – | [L810–815](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L810-L815) |
| $N$ | `cell_triplet_num` | – | [L662–668](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L662-L668) |
| $N_{es}$ | `electrical_stage_num` | – | [L669–675](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L669-L675) |
| $A_{bpm}$ | `bipolar_membrane_area` | m² | [L697–701](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L697-L701) |
| $\ell_m$ | `membrane_thickness[m]`, $m\in\{cem,aem,bpem\}$ | m | [L709–715](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L709-L715) |
| $D_{m,j}$ | `solute_diffusivity_membrane[m, j]` | m² s⁻¹ | [L716–723](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L716-L723) |
| $t_{m,j}$ | `ion_trans_number_membrane[m, j]` | – | [L724–731](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L724-L731) |
| $t_{w,m}$ | `water_trans_number_membrane[m]` | – | [L732–738](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L732-L738) |
| $L_{p,m}$ | `water_permeability_membrane[m]` | m s⁻¹ Pa⁻¹ | [L739–744](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L739-L744) |
| $r_{tot}(x)$ | `total_areal_resistance_x` | Ω m² | [L745–752](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L745-L752) |
| $I$ | `current_applied` (constant-current mode only) | A | [L753–760](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L753-L760) |
| $i(x)$ | `current_density_x` | A m⁻² | [L762–769](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L762-L769) |
| $U_{bpm}(x)$ | `voltage_membrane_drop` (BPM depletion-layer drop) | V | [L770–777](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L770-L777) |
| $V$ | `voltage_applied` (constant-voltage mode only) | V | [L779–786](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L779-L786) |
| $V(x)$ | `voltage_x` | V | [L788–795](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L788-L795) |
| $r_{el}$ | `electrodes_resistance` | Ω m² | [L797–803](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L797-L803) |
| $\eta$ | `current_utilization` | – | [L804–809](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L804-L809) |
| $v_k(x)$ | `velocity_diluate / _basate / _acidate` | m s⁻¹ | [L843–863](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L843-L863) |
| $\hat E(x)$ | `elec_field_non_dim` | – | [L864–871](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L864-L871) |
| $\varepsilon_r$ | `relative_permittivity` | – | [L872–878](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L872-L878) |
| $X$ | `membrane_fixed_charge` | mol m⁻³ | [L879–884](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L879-L884) |
| $k_r$ | `kr` (declared, only used in commented code) | L mol⁻¹ s⁻¹ | [L885–890](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L885-L890) |
| $k_2^0$ | `k2_zero` | s⁻¹ | [L891–896](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L891-L896) |
| $c^{ref}_{\cdot}$ | `salt_conc_aem_ref`, `salt_conc_cem_ref`, `salt_conc_dilu_ref` | mol m⁻³ | [L897–914](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L897-L914) |
| $c^{salt}_{aem}, c^{salt}_{cem}, c^{salt}_{D}$ | `salt_conc_aem_x`, `salt_conc_cem_x`, `salt_conc_dilu_x` | mol m⁻³ | [L915–938](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L915-L938) |
| $i_{lim}^{bpm}(x)$ | `current_dens_lim_bpem` | A m⁻² | [L939–946](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L939-L946) |
| $D_{salt}$ | `diffus_mass` | m² s⁻¹ | [L948–953](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L948-L953) |
| $c_w$ | `conc_water` | mol m⁻³ | [L954–959](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L954-L959) |
| $\rho_w$ | `water_density` (Param, 1000) | kg m⁻³ | [L656–660](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L656-L660) |
| $J_{split}(x)$ | `flux_splitting` | mol m⁻² s⁻¹ | [L2726–2734](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2726-L2734) |
| $X^{cat}_{cem}, X^{cat}_{aem}$ | `membrane_fixed_catalyst_cem / _aem` | mol m⁻³ | [L2735–2746](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2735-L2746) |
| $k_a, k_b$ | `k_a`, `k_b` | mol m⁻³ | [L2748–2759](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2748-L2759) |

**Flux variables** (all indexed `[t, x, p, j]`, mol m⁻² s⁻¹), declared at [L976–1049](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L976-L1049):

| Symbol | Code variable | Meaning |
|---|---|---|
| $G^{A}_j$ | `generation_cem_flux` | water-splitting generation into the acid channel (BPM cation-exchange-layer side) |
| $G^{B}_j$ | `generation_aem_flux` | water-splitting generation into the base channel (BPM anion-exchange-layer side) |
| $J^{mig}_{bpm,j}$ | `elec_migration_bpem_flux` | migration through the BPM, base → acid |
| $J^{diff}_{bpm,j}$ | `nonelec_bpem_flux` | non-electrical flux through the BPM (water only) |
| $J^{mig}_{cem,j}$ | `elec_migration_mono_cem_flux` | migration through the CEM, diluate → base |
| $J^{diff}_{cem,j}$ | `nonelec_mono_cem_flux` | diffusion/osmosis through the CEM, diluate → base |
| $J^{mig}_{aem,j}$ | `elec_migration_mono_aem_flux` | migration through the AEM, diluate → acid |
| $J^{diff}_{aem,j}$ | `nonelec_mono_aem_flux` | diffusion/osmosis through the AEM, diluate → acid |

**Property-package quantities** (MCAS, from `channel.properties[t, x]`): $c_{k,j}$ = `conc_mol_phase_comp`, $\rho_{k,j}$ = `conc_mass_phase_comp`, $\kappa_k$ = `elec_cond_phase`, $\pi_k$ = `pressure_osm_phase`, $Q_k$ = `flow_vol_phase`, $T_k$ = `temperature`, $z_j$ = `charge_comp`, $M_j$ = `mw_comp`, $D_j$ = `diffus_phase_comp`, $t^{sol}_j$ = `trans_num_phase_comp`, $\Lambda$ = `equiv_conductivity_phase`. Constants: $F$, $R$, $\varepsilon_0$ from `idaes.core.util.constants`.

**Operators:** `smooth_min(a, b, eps)` from IDAES is a smooth approximation of $\min(a,b)$. Below, $\max_\epsilon(a,0) \equiv -\text{smooth\_min}(-a, 0)$.

---

## 3. Control-volume balances (IDAES, implicit)

These are built by IDAES inside each `ControlVolume1DBlock`, not written out in the model file. The model only supplies the `mass_transfer_term` (Section 9) and `deltaP` (Section 13).

**Material balance**, each channel $k \in \{D, B, A\}$ and component $j$ (steady state; `dynamic` and `has_holdup` must be `False`, [L119–141](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L119-L141)):

> **Source:** not written out in Dhanasekaran et al. (2025). The paper only says the models are "implemented with local mass balance" (Section 1.1) and solved with Pyomo.DAE finite differences along $x$, with $x = 0$ at the inlet and $x = 1$ at the exit (Section 2.3). The paper's Eq. 1, $\nabla J_j + R_j = 0$, is **not** this balance. It is the transport equation across a single membrane triplet (normal to the flow), with $R_j$ the water-splitting generation in the BPM; the paper reduces it to Eq. 3 (see 7.2). The channel balance here could be derived from a conservation law of the same form by integrating over the channel cross-section (convective flux → $dF/dx$, wall fluxes → $\dot m$, $R = 0$), but the paper doesn't do that. The paper uses **50 elements** by default and reports 10 as enough in many cases; the NMSU validation used 5. Not stated: BACKWARD scheme.

$$
\frac{1}{L}\frac{d F_{k,j}}{dx} = \dot m_{k,j}(x)
$$

where $F_{k,j}$ is the molar flow (mol s⁻¹) and $\dot m_{k,j}$ = `mass_transfer_term` (mol m⁻¹ s⁻¹, per unit length). Built by `add_material_balances(..., has_mass_transfer=True)`: D [L539–541](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L539-L541), B [L598–600](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L598-L600), A [L630–632](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L630-L632).

**Energy:** isothermal by default, $T_k(x) = T_k(0)$ (`add_isothermal_assumption`): D [L548–549](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L548-L549), B [L607–608](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L607-L608), A [L639–640](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L639-L640). Config check that the energy balance is `none` when isothermal: [L486–493](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L486-L493).

**Momentum** (`pressureTotal`):

$$
\frac{1}{L}\frac{dP_k}{dx} = \Delta P_k(x)
$$

with $\Delta P_k$ = `deltaP` (Pa m⁻¹) set in Section 13. Built at D [L551–554](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L551-L554), B [L610–613](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L610-L613), A [L642–645](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L642-L645).

**Discretization:** `dae.finite_difference`, `BACKWARD`, 10 elements by default ([L444–484](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L444-L484)); applied at [L583](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L583), [L614](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L614), [L646](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L646).

**No electroneutrality constraint** is written anywhere in the model or added by the property package. Charge balance only holds if the fluxes in Section 9 happen to carry zero net charge into each channel.

---

## 4. Geometry and velocity

**(4.1) Membrane area** — `membrane_area_constraint`, [L703–705](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L703-L705)

> **Source:** not written out in Dhanasekaran et al. (2025); Table 7 reports total membrane area.

$$
A_{bpm} = w\,L\,N
$$

(Shadow factor is not applied here.)

**(4.2) Channel velocities** — `eq_get_velocity_diluate` [L1128–1137](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1128-L1137), `eq_get_velocity_basate` [L1145–1156](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1145-L1156), `eq_get_velocity_acidate` [L1164–1175](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1164-L1175)

> **Source:** not written out in Dhanasekaran et al. (2025). The paper's design study imposes a minimum diluate inlet velocity of 6 cm/s (Section 2.3); `bpmed.py` uses 5 cm/s.

$$
v_k(x) = \frac{Q_k(x)}{w\,\beta\,h_k\,\varepsilon\,N}, \qquad k \in \{D, B, A\}
$$

---

## 5. Salt concentrations next to the BPM and the BPM limiting current

**(5.1) Salt concentration on the base side of the BPM** — `eq_salt_aem`, [L1182–1199](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1182-L1199)

> **Source:** $C_{\mathrm{NaCl,B}}$ in Dhanasekaran et al. (2025), Eq. 5. The paper calls it the NaCl concentration; the code uses Cl⁻, the co-ion that leaks through the BPM. The paper's text agrees ("chloride diffuses into the base channel", Section 3.3).

$$
c^{salt}_{aem}(x) =
\begin{cases}
c_{B,\mathrm{Cl^-}}(x) & \texttt{salt\_calculation = True} \\
c^{ref}_{aem} & \text{otherwise}
\end{cases}
$$

**(5.2) Salt concentration on the acid side of the BPM** — `eq_salt_cem`, [L1206–1224](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1206-L1224)

> **Source:** $C_{\mathrm{NaCl,A}}$ in Dhanasekaran et al. (2025), Eq. 5; the code uses Na⁺.

$$
c^{salt}_{cem}(x) =
\begin{cases}
c_{A,\mathrm{Na^+}}(x) & \texttt{salt\_calculation = True} \\
c^{ref}_{cem} & \text{otherwise}
\end{cases}
$$

**(5.3) Salt concentration in the diluate** — `eq_salt_dilu`, [L1231–1249](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1231-L1249)

> **Source:** not in Dhanasekaran et al. (2025) (only feeds the optional Section 12).

$$
c^{salt}_{D}(x) =
\begin{cases}
c_{D,\mathrm{Na^+}}(x) & \texttt{salt\_calculation = True} \\
c^{ref}_{D} & \text{otherwise}
\end{cases}
$$

In each case the original `smooth_min(Na⁺, Cl⁻)` is commented out; only one ion is used. The ion names `"Na_+"` and `"Cl_-"` are hard-coded.

**(5.4) BPM limiting current density** — `eq_current_dens_lim_bpem`, [L1256–1276](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1256-L1276)

> **Source:** Dhanasekaran et al. (2025), Eq. 5: $i_{lim} = 2\,D_{BPM}F\,(C_{\mathrm{NaCl,A}} + C_{\mathrm{NaCl,B}})^2/(\sigma\delta)$, after Wilhelm et al. (2001), Eq. 22: $i_{lim} = 2F D^m (c_s)^2/(s\,c_{FIX})$, with $c_s$ the salt concentration on each side and $s$ the thickness of **one** layer. **The three disagree.** With $\bar c = (C_A + C_B)/2$ and $\ell_{bpem} = 2s$: code $= F D \bar c^2/(X\ell)$, Wilhelm $= 4FD\bar c^2/(X\ell)$, paper $= 8FD\bar c^2/(X\ell)$. The code is 4× below Wilhelm and 8× below the paper's Eq. 5. A constant factor can be absorbed into $D_{salt}$, which is a fitted value, but the code then doesn't match the published equation.

`InitialValue` ([L1261–1265](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1261-L1265)):

$$
i^{bpm}_{lim}(x) = \texttt{limiting\_current\_density\_bpem\_data}
$$

`Empirical` ([L1270–1276](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1270-L1276)):

$$
i^{bpm}_{lim}(x) = \frac{D_{salt}\,F\,\left[\tfrac{1}{2}\left(c^{salt}_{aem} + c^{salt}_{cem}\right)\right]^2}{\ell_{bpem}\,X}
$$

This is the co-ion (salt) leakage current through the BPM; it rises with the square of salt contamination in the acid and base.

---

## 6. Electrical model: resistance, current and voltage

**(6.1) BPM voltage drop without catalyst** — `eq_voltage_membrane_drop_no_catalyst`, [L1283–1288](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1283-L1288)

> **Source:** Dhanasekaran et al. (2025) only uses the catalyst formulation (Section 7). The non-catalyst branch follows Wilhelm et al. (2001), Eq. 3 ($J = (i_{APP} - i_{LIM})/F$).

- `has_catalyst = True`: `Constraint.Skip`. $U_{bpm}$ is then determined by the catalyst equations (Section 7).
- `has_catalyst = False`: raises `TypeError("The other config is broken, need to fix constraints.")`. The non-catalyst formulation (second Wien effect at a fraction of $i_{lim}$) is commented out at [L1289–1385](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1289-L1385).

**In practice the model only builds with `has_catalyst=True`.**

**(6.2) Total areal resistance** — `eq_get_total_areal_resistance_x`, [L1392–1480](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1392-L1480)

> **Source:** Dhanasekaran et al. (2025), Section 3.1 and Table 4: $r = k_0 + k_1/c_{acid/base}$ (form from Galama et al. 2014), with $c$ the total acid and base mass concentration in kg m⁻³, fitted on NMSU batch III: $k_0 = 0.00984$ Ω m², $k_1 = 0.0216$. These are the code's $0.0492/5$ and $0.108/5$: the fit was made per triplet on the 5-triplet NMSU stack. Solution resistances $h/\kappa$ are "easily computed" (Section 2.1); $r_{{el}} = 0.01$ Ω m² (Table 6). Galama et al. is not in the Zotero library, so the original form wasn't checked.

Without the diffusion layer ([L1443–1480](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1443-L1480)):

$$
r_{tot}(x) = \left[
\underbrace{\frac{1}{5}\left(\frac{0.108}{\rho_{A,\mathrm{H^+}} + \rho_{A,\mathrm{Cl^-}} + \rho_{B,\mathrm{Na^+}} + \rho_{B,\mathrm{OH^-}}} + 0.0492\right)}_{\text{membrane term (empirical, Ω m}^2\text{)}}
+ \frac{h_B}{\kappa_B} + \frac{h_A}{\kappa_A} + \frac{h_D}{\kappa_D}
\right]\frac{N}{N_{es}} + r_{el}
$$

where $\rho_{k,j}$ are mass concentrations in kg m⁻³ (the 0.108 carries kg m⁻³ and the bracket is multiplied by 1 Ω m² to fix units).

With the Nernst diffusion layer ([L1393–1441](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1393-L1441)), the solution path lengths shrink by the diffusion-layer thicknesses $\delta$ (Section 12.5):

$$
\frac{h_B - \delta_{cem,cl}}{\kappa_B} + \frac{h_A - \delta_{aem,ar}}{\kappa_A} + \frac{h_D - \delta_{cem,ar} - \delta_{aem,cl}}{\kappa_D}
$$

**(6.3) Current split at the BPM (catalyst)** — `eq_current_relationship`, [L1489–1493](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1489-L1493)

> **Source:** Dhanasekaran et al. (2025), Section 2.1 ("production of protons and hydroxide ions occurs above the limiting current") and Wilhelm et al. (2001), Eq. 3. Matches.

$$
i(x) = i^{bpm}_{lim}(x) + F\,J_{split}(x)
$$

The current through the BPM is carried by salt-ion leakage ($i^{bpm}_{lim}$) plus water splitting ($F J_{split}$).

**(6.4) Current density from the electrical input** — `eq_get_current_density`, [L1500–1566](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1500-L1566)

> **Source:** Dhanasekaran et al. (2025), Section 2.1: the stack drop includes $\phi(x)$ over all membrane triplets plus the solution and membrane areal resistances. Matches; the paper gives no explicit formula.

Constant current ([L1502–1508](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1502-L1508)):

$$
i(x)\,w\,\beta\,L = I
$$

Constant voltage ([L1511–1566](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1511-L1566)):

$$
i(x)\,r_{tot}(x) + \frac{N}{N_{es}}\Big[\,U_{bpm}(x) + \Phi(x)\Big] = V
$$

where $\Phi$ depends on the configuration:

| `has_nonohmic_potential_membrane` | `has_Nernst_diffusion_layer` | $\Phi(x)$ | Lines |
|---|---|---|---|
| False | False | $0$ | [L1559–1566](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1559-L1566) |
| True | False | $\phi^{mem}_{cem} + \phi^{mem}_{aem}$ | [L1530–1541](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1530-L1541) |
| False | True | $\sum_{m\in\{cem,aem\}}\left(\phi^{ohm,dl}_{m} + \phi^{non,dl}_{m}\right)$ | [L1544–1557](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1544-L1557) |
| True | True | both of the above | [L1513–1528](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1513-L1528) |

**(6.5) Local stack voltage** — `eq_get_voltage_x`, [L1573–1629](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1573-L1629)

> **Source:** as (6.4).

Same expression as (6.4), with $V(x)$ on the right:

$$
V(x) = i(x)\,r_{tot}(x) + \frac{N}{N_{es}}\Big[\,U_{bpm}(x) + \Phi(x)\Big]
$$

In constant-voltage mode, (6.4) and (6.5) together give $V(x) = V$ everywhere.

---

## 7. Water splitting with catalyst (second Wien effect)

Built only when `has_catalyst=True` (`_make_catalyst`, [L2724–2805](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2724-L2805)). The constant $0.0936$ K² V⁻¹ m is set at [L2761](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2761).

**(7.1) Non-dimensional field in the depletion layer** — `eq_voltage_membrane_drop_non_dim`, [L2768–2778](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2768-L2778)

> **Source:** field from Dhanasekaran et al. (2025), Eq. 4: $\lambda = E\varepsilon_0\varepsilon_r/(F\sigma)$ with $\phi = E\lambda$, so $E = \sqrt{F\sigma\phi/(\varepsilon_0\varepsilon_r)}$. Matches. The prefactor is Strathmann et al. (1997), Eq. 35: $b = 0.09636\,E/(\varepsilon_r T^2)$. **The code has 0.0936, not 0.09636** (a dropped digit; the physical value $e^3/(8\pi\varepsilon_0 k_B^2)$ is 0.0970). At $U_{{bpm}}$ = 0.5–1.5 V ($b \approx$ 35–60 with the flowsheet values) this makes $f$, and so $J_{{split}}$, 20–25 % lower. Also note a convention difference: Strathmann takes $E = \Delta\varphi/(2\lambda)$ across the full layer $2\lambda$, while the paper and code use $E = \phi/\lambda$. The paper's source, Mareev et al. (2020), is not in the library, so this wasn't settled.

$$
\hat E(x) = \frac{0.0936}{T_B^2\,\varepsilon_r}\sqrt{\frac{F\,X\,U_{bpm}(x)}{\varepsilon_0\,\varepsilon_r}}
$$

The square root is the field strength $E$ at the BPM junction for a depletion layer of fixed charge $X$ (V m⁻¹).

**(7.2) Water-splitting flux** — `eq_flux_splitting`, [L2785–2805](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2785-L2805)

> **Source:** Dhanasekaran et al. (2025), Eq. 1 (cell-scale transport $\nabla J_j + R_j = 0$, whose generation term $R$ is integrated over the depletion layer $2\lambda$) and Eq. 3 (Eq. 2 of Mareev et al. 2020 with $C_{\mathrm{H^+}}C_{\mathrm{OH^-}} = 0$ in the depletion layer, which is why there is no $k_r$ term) and Eq. 4 for $\lambda$ (Melnikov 2022). Matches. The series is Strathmann et al. (1997), Eq. 34, term for term ($1 + b + b^2/3 + b^3/18 + b^4/180 + \dots$). Naming: the code's $k_a$ is the paper's $K_{{CEL}}$ and $k_b$ is $K_{{AEL}}$ (flowsheet $k_a$ = 10 mol m⁻³ = 0.01 M = $K_{{CEL}}$ in Table 6; $k_b$ = 5×10⁴ mol m⁻³ = 50 M = $K_{{AEL}}$ in Table 3).

$$
J_{split}(x) = k_2^0\,c_w\,f(\hat E)\left(\frac{X^{cat}_{cem}}{k_a} + \frac{X^{cat}_{aem}}{k_b}\right)\lambda(x)
$$

with the truncated Onsager series (40 terms, [L2786–2793](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2786-L2793))

$$
f(\hat E) = \sum_{n=0}^{39}\frac{(2\hat E)^n}{n!\,(n+1)!} \;\approx\; \frac{I_1\!\left(2\sqrt{2\hat E}\right)}{\sqrt{2\hat E}}
$$

and depletion-layer thickness

$$
\lambda(x) = \sqrt{\left|\frac{U_{bpm}(x)\,\varepsilon_0\,\varepsilon_r}{F\,X}\right|}
$$

So the dissociation rate per volume ($k_2^0 c_w f$) is enhanced by the catalyst terms and integrated over the depletion layer. There is no recombination ($k_r$) term in the active code.

---

## 8. Membrane fluxes

Each flux constraint is indexed over all components $j$. Where the code returns `Constraint.Skip`, the flux variable is fixed to 0 at build time (noted below).

### 8.1 Water-splitting generation

**(8.1a) Acid side** — `eq_generation_cem_flux`, [L1638–1697](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1638-L1697)

> **Source:** Dhanasekaran et al. (2025), Section 2.1: "water is consumed at the rate of $i_{diss}/F$, drawn equally from AEL and CEL side". Matches the catalyst branch.

| $j$ | `has_catalyst=True` | `has_catalyst=False` |
|---|---|---|
| H⁺ | $G^A_{\mathrm{H^+}} = J_{split}$ [L1640–1644](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1640-L1644) | $G^A_{\mathrm{H^+}} = \max_\epsilon\!\left(i - i^{bpm}_{lim},0\right)/F$ [L1647–1665](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1647-L1665) |
| H₂O | $G^A_{\mathrm{H_2O}} = -\tfrac{1}{2}J_{split}$ [L1669–1673](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1669-L1673) | $G^A_{\mathrm{H_2O}} = -\max_\epsilon\!\left(i - i^{bpm}_{lim},0\right)/F$ [L1675–1693](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1675-L1693) |
| others | fixed 0 [L1696](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1696) | fixed 0 |

**(8.1b) Base side** — `eq_generation_aem_flux`, [L1706–1766](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1706-L1766)

> **Source:** as (8.1a).

| $j$ | `has_catalyst=True` | `has_catalyst=False` |
|---|---|---|
| OH⁻ | $G^B_{\mathrm{OH^-}} = J_{split}$ [L1708–1712](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1708-L1712) | $G^B_{\mathrm{OH^-}} = \max_\epsilon\!\left(i - i^{bpm}_{lim},0\right)/F$ [L1715–1733](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1715-L1733) |
| H₂O | $G^B_{\mathrm{H_2O}} = -\tfrac{1}{2}J_{split}$ [L1737–1741](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1737-L1741) | $G^B_{\mathrm{H_2O}} = -\max_\epsilon\!\left(i - i^{bpm}_{lim},0\right)/F$ [L1744–1762](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1744-L1762) |
| others | fixed 0 [L1765](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1765) | fixed 0 |

With catalyst, total water consumed is $J_{split}$ (½ on each side), matching H₂O → H⁺ + OH⁻.

### 8.2 Electromigration

**(8.2a) Through the CEM** (diluate → base) — `eq_elec_migration_mono_cem_flux`, [L1775–1789](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1775-L1789)

> **Source:** Dhanasekaran et al. (2025), Eq. 6, first term $t^{IEM} i/(z_j F)$ (the paper cites Wright et al. 2018 for this formulation). Transport numbers in Table 4 ($t_{cem,\mathrm{Na^+}}$ = 0.96, $t_{cem,\mathrm{Cl^-}}$ = 0.04); H⁺/OH⁻ transport "below detection limits" and set to zero (Section 3.1). Matches. **Wright et al. (2018) is a salt-level model, not a per-ion one:** Eqs. 14–15 track one NaCl concentration per stream, migration is $N\phi I/(zF)$ with ideal membranes ($t_{AEM} = t_{CEM} = 1$, Section 2.2.2), so co-ion transport numbers don't appear. The per-ion form with $t_{m,j}$ for every ion is WaterTAP's (`electrodialysis_1D.py`), not Wright's.

$$
J^{mig}_{cem,\mathrm{H_2O}} = t_{w,cem}\,\frac{i}{F}
\qquad
J^{mig}_{cem,j} = t_{cem,j}\,\frac{\eta\,i}{z_j F}\quad (j \text{ ion},\ j \ne \mathrm{H^+, OH^-})
$$

H⁺ and OH⁻: fixed 0 ([L1788](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1788)). For an anion ($z_j<0$) the flux is negative: anions move base → diluate.

**(8.2b) Through the AEM** (diluate → acid) — `eq_elec_migration_mono_aem_flux`, [L1798–1812](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1798-L1812)

> **Source:** as (8.2a); Table 4 gives $t_{aem,\mathrm{Cl^-}}$ = 0.97, $t_{aem,\mathrm{Na^+}}$ = 0.03.

$$
J^{mig}_{aem,\mathrm{H_2O}} = t_{w,aem}\,\frac{i}{F}
\qquad
J^{mig}_{aem,j} = -\,t_{aem,j}\,\frac{\eta\,i}{z_j F}\quad (j \text{ any ion, including H}^+\text{, OH}^-)
$$

For anions ($z_j<0$) the flux is positive (diluate → acid); for cations it is negative (acid → diluate).

**(8.2c) Through the BPM** (base → acid) — `eq_elec_migration_bpem_flux`, [L1821–1872](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1821-L1872)

> **Source:** Dhanasekaran et al. (2025), Section 2.1: "assuming an equal split between the salt ions", $J^{BPM}_{\mathrm{Na}} = -0.5\,i_{lim}/F$, $J^{BPM}_{\mathrm{Cl}} = 0.5\,i_{lim}/F$; this is Wilhelm et al. (2001), Eqs. 6–7 ($i_{LIM} = 2FJ_{LIM}$ for a quasi-symmetric BPM). The catalyst branch matches. BPM water transport: the paper says the electrical and osmotic water fluxes are "expected to be the same as the CEM and AEM".

$$
J^{mig}_{bpm,\mathrm{H_2O}} = t_{w,bpem}\,\frac{i}{F}\qquad\text{[L1823–1825]}
$$

Salt ions ($j \ne$ H⁺, OH⁻):

$$
J^{mig}_{bpm,j} =
\begin{cases}
t_{bpem,j}\,\dfrac{\eta\,\text{smooth\_min}\!\left(i,\ i^{bpm}_{lim}\right)}{z_j F} & \texttt{has\_catalyst=False}\quad\text{[L1830–1853]} \\[2ex]
\dfrac{1}{2}\,\dfrac{\eta\,i^{bpm}_{lim}}{z_j F} & \texttt{has\_catalyst=True}\quad\text{[L1855–1860]}
\end{cases}
$$

With catalyst, the leakage current $i^{bpm}_{lim}$ is split 50/50 between every salt ion (Na⁺ base → acid, Cl⁻ acid → base) and $t_{bpem,j}$ is ignored. H⁺, OH⁻ and non-ions: fixed 0 ([L1864–1871](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1864-L1871)).

### 8.3 Non-electrical transport (osmosis and diffusion)

**(8.3a) Through the CEM** — `eq_nonelec_mono_cem_flux`, [L1881–1934](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1881-L1934)

> **Source:** Dhanasekaran et al. (2025), Eq. 6, second term $(D^{IEM}_j/\delta^{IEM})\,\Delta C_j$. Diffusivities and water permeabilities in Table 4. Matches. The paper treats each ion independently too (no diffusion potential). **This is not what Wright et al. (2018) do:** their back-diffusion terms (Eqs. 14–15) are $N A_y D_{AEM}(C^{AEM}_c - C^{AEM}_d)/l_{AEM}$ and the same for the CEM, with $D$ "the diffusion coefficient of the **solute**" and $C$ the salt concentration. Diffusing the neutral salt carries no current, so Wright's model has no charge imbalance. Splitting it into independent per-ion Fick terms with different $D_{m,j}$ is what WaterTAP's multicomponent ED model does, and is where the imbalance (bug B) comes from. Wright's Eqs. 14–15 are said to be derived from the Nernst–Planck equation (Lee et al., ref. 16, not checked).

Water (osmosis):

$$
J^{diff}_{cem,\mathrm{H_2O}} = \frac{\rho_w}{M_{\mathrm{H_2O}}}\,L_{p,cem}\,(\pi_B - \pi_D)\qquad\text{[L1905–1914]}
$$

With diffusion layer, the osmotic pressures are scaled by the polarization ratios ([L1884–1903](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1884-L1903)):

$$
J^{diff}_{cem,\mathrm{H_2O}} = \frac{\rho_w}{M_{\mathrm{H_2O}}}\,L_{p,cem}\left[\pi_B\left(1+\frac{i}{i_{lim}}\right) - \pi_D\left(1-\frac{i}{i_{lim}}\right)\right]
$$

Ions (Fick's law, each ion independent):

$$
J^{diff}_{cem,j} = -\frac{D_{cem,j}}{\ell_{cem}}\left(c_{B,j} - c_{D,j}\right)\qquad\text{[L1928–1934]}
$$

With diffusion layer, membrane-surface concentrations replace bulk ([L1918–1925](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1918-L1925)): $-\tfrac{D_{cem,j}}{\ell_{cem}}\left(c^s_{cem,cl,j} - c^s_{cem,ar,j}\right)$.

**(8.3b) Through the AEM** — `eq_nonelec_mono_aem_flux`, [L1943–1996](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1943-L1996)

> **Source:** as (8.3a).

$$
J^{diff}_{aem,\mathrm{H_2O}} = \frac{\rho_w}{M_{\mathrm{H_2O}}}\,L_{p,aem}\,(\pi_A - \pi_D)\qquad\text{[L1967–1976]}
$$

With diffusion layer: $\pi_A(1+i/i_{lim}) - \pi_D(1-i/i_{lim})$ ([L1946–1965](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1946-L1965)).

$$
J^{diff}_{aem,j} = -\frac{D_{aem,j}}{\ell_{aem}}\left(c_{A,j} - c_{D,j}\right)\qquad\text{[L1990–1996]}
$$

With diffusion layer: $-\tfrac{D_{aem,j}}{\ell_{aem}}\left(c^s_{aem,ar,j} - c^s_{aem,cl,j}\right)$ ([L1980–1987](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1980-L1987)).

**(8.3c) Through the BPM** — `eq_nonelec_bpem_flux`, [L2005–2018](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2005-L2018)

> **Source:** Dhanasekaran et al. (2025), Section 2.1 (osmosis as for the CEM and AEM). The sign question in note 16.9 isn't addressed.

$$
J^{diff}_{bpm,\mathrm{H_2O}} = \frac{\rho_w}{M_{\mathrm{H_2O}}}\,L_{p,bpem}\,(\pi_B - \pi_A)
$$

All ions: fixed 0 ([L2017](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2017)). The positive direction is base → acid (Section 9), so a positive $\pi_B - \pi_A$ moves water from B to A, i.e. toward the *lower* osmotic pressure. See note 16.9.

---

## 9. Channel mass-transfer terms

These link the fluxes to the control-volume balances in Section 3. Units: mol m⁻¹ s⁻¹.

**(9.1) Diluate** — `eq_mass_transfer_term_diluate`, [L2028–2040](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2028-L2040)

> **Source:** Dhanasekaran et al. (2025), Section 2.1: "the total sodium ion flux into the base channel is $J^{CEM}_{\mathrm{Na,elec}} + J^{CEM}_{\mathrm{Na,diff}} + J^{BPM}_{\mathrm{Na}}$", with "the same structure" for the other channels. Width, shadow factor and $N$ aren't written out, and the paper has no $N_{es}$.

$$
\dot m_{D,j} = -\left(J^{mig}_{aem,j} + J^{mig}_{cem,j} + J^{diff}_{aem,j} + J^{diff}_{cem,j}\right) w\,\beta\,\frac{N}{N_{es}}
$$

**(9.2) Base** — `eq_mass_transfer_term_basate`, [L2050–2062](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2050-L2062)

$$
\dot m_{B,j} = \left(G^B_j - J^{mig}_{bpm,j} - J^{diff}_{bpm,j} + J^{mig}_{cem,j} + J^{diff}_{cem,j}\right) w\,\beta\,N
$$

**(9.3) Acid** — `eq_mass_transfer_term_acidate`, [L2072–2084](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2072-L2084)

$$
\dot m_{A,j} = \left(G^A_j + J^{mig}_{bpm,j} + J^{diff}_{bpm,j} + J^{mig}_{aem,j} + J^{diff}_{aem,j}\right) w\,\beta\,N
$$

**Implied charge balance.** Summing $z_j \dot m_{k,j}$ over ions, electroneutral transport requires, for the acid channel, $F\,G^A_{\mathrm{H^+}} + F\sum_j z_j J^{mig}_{bpm,j} + F\sum_j z_j J^{mig}_{aem,j} + F\sum_j z_j J^{diff}_{aem,j} = 0$. With catalyst and $\eta=1$ the first three terms give $(i - i^{bpm}_{lim}) + i^{bpm}_{lim} - i = 0$; the diffusion term is generally non-zero. Similar for the base and diluate.

---

## 10. Power and specific energy

**(10.1) Cumulative electrical power along the length** — `eq_power_electrical`, [L2091–2104](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2091-L2104); variable and derivative declared at [L559–572](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L559-L572)

> **Source:** Dhanasekaran et al. (2025), Section 2.3 (Pyomo.DAE used "to obtain quantities such as power utilisation"). The paper limits stack power to **12.1 kW** (Section 2.3, 163 triplets); the code's bound on `power_electrical_x` is 121 000 W, ten times larger, and a commented-out `power_electrical` still has `bounds=(0, 12100)` (L826–833).

$$
P(0) = 0\ \ \text{(fixed, [L2093])},\qquad
\frac{dP}{dx} = V(x)\,i(x)\,N_{es}\,w\,\beta\,L
$$

Total stack power $= P(1)$ (`get_power_electrical`, [L4299–4302](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L4299-L4302)).

**(10.2) Specific energy per volume of diluate** — `eq_specific_power_electrical`, [L2110–2120](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2110-L2120)

> **Source:** differs: Dhanasekaran et al. (2025) reports SEC in kWh per kg NaOH (Table 7).

$$
SEC\ [\text{kWh m}^{-3}] \times Q_D(1) = P(1)
$$

(with unit conversion from kWh m⁻³ to W s m⁻³).

---

## 11. Optional: non-ohmic membrane potential

Built when `has_nonohmic_potential_membrane=True` (`_make_performance_nonohm_mem`, [L2122–2208](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2122-L2208)). **Off by default and off in the `bpmed.py` flowsheet.** Uses the surface-concentration variable $c^s_{m,side,j}$ = `conc_mem_surf_mol_x`, declared at [L1051–1065](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1051-L1065).

> **Source:** not in Dhanasekaran et al. (2025) (off in the paper's runs).

**(11.1) Surface concentrations equal bulk (no diffusion layer)** — `eq_set_surface_conc`, [L2142–2166](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2142-L2166)

$$
c^s_{cem,cl,j} = c_{B,j},\qquad c^s_{aem,ar,j} = c_{A,j},\qquad c^s_{m,side,j} = c_{D,j}\ \text{(all other combinations, including BPM)}
$$

Skipped when the diffusion layer is on (Section 12.2 sets them instead).

**(11.2) Membrane (Donnan + diffusion) potential** — `eq_potential_nonohm_membrane_x`, [L2174–2208](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2174-L2208)

$$
\phi^{mem}_m(x) = \frac{R\,T_D}{F}\left(\sum_{j\in\text{cat}}\frac{t_{m,j}}{z_j} + \sum_{j\in\text{an}}\frac{t_{m,j}}{z_j}\right)\ln\frac{\sum_j c^s_{m,cl,j}}{\sum_j c^s_{m,ar,j}}
$$

At $x=0$ without the diffusion layer, $\phi^{mem}_m$ is fixed to 0 ([L2176–2180](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2176-L2180)). Only the CEM and AEM terms enter the voltage equations.

---

## 12. Optional: Nernst diffusion layer (concentration polarization)

Built when `has_Nernst_diffusion_layer=True` (`_make_performance_dl_polarization`, [L2210–2722](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2210-L2722)). **Off by default and off in the `bpmed.py` flowsheet.** Variables declared at [L2212–2250](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2212-L2250).

> **Source:** Dhanasekaran et al. (2025), Section 2.1, states the Nernst diffusion layer is **not** included in their analysis. These equations come from the WaterTAP ED 1D model. Against Wright et al. (2018): the surface concentrations $c^s = c \mp \phi i\,(t_{mem} - t_{sol})/(zFk)$ (Eqs. 16–19) and $i_{lim} = C zFk/(t_{mem} - t_{sol})$ (Eq. 22) with $k = Sh\,D_{aq}/d_h$ (Eq. 23) give the code's ratio $c^s/c = 1 \pm i/i_{lim}$ and its `Theoretical` $i_{lim}$ (12.1–12.2). The membrane potential $E = (2t-1)(RT/F)\ln(C_c/C_d)$ (Eqs. 9–10, $\gamma = 1$) is (11.2) for one salt. Wright uses $D_{aq} = 1.6\times10^{-9}$ m² s⁻¹ (Section 2.6), the same number as the code's `diffus_mass`, which the code uses as the **BPM** salt diffusivity in (5.4) **[the shared value is suggestive; its origin in the code isn't documented]**. The film-thickness and ohmic-layer equations (12.3–12.5) weren't found in Wright.

Shorthands used below:

$$
\bar D = \frac{n_{ion}}{\sum_j D_j^{-1}}\ \ \text{(harmonic-mean ion diffusivity in the diluate)},\qquad
\Delta t_m = \sum_{j\in\text{cat}}\frac{t_{m,j}}{z_j} - \sum_{j\in\text{cat}}\frac{t^{sol}_{D,j}}{z_j}
$$

**(12.1) Monopolar limiting current density** — `eq_current_dens_lim_x`, three options:

`InitialValue` ([L2262–2275](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2262-L2275)):

$$
i_{lim}(x) = i_{lim}^{data}\,\frac{\sum_{j\in\text{cat}} c_{D,j}(x)}{\sum_{j\in\text{cat}} c_{D,j}(0)}
$$

`Empirical` ([L2300–2307](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2300-L2307); parameters $a = 25$, $b = 0.5$ at [L2281–2293](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2281-L2293)):

$$
i_{lim}(x) = a\,v_D(x)^{b}\,c^{salt}_D(x)
$$

`Theoretical` ([L2320–2338](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2320-L2338); requires Section 13.1):

$$
i_{lim}(x) = \frac{Sh\,D_{salt}\,F}{d_h}\,\left(\Delta t_{cem}\right)^{-1}\sum_{j\in\text{cat}} z_j\,c_{D,j}(x)
$$

**(12.2) Concentration-polarization ratio** — `eq_conc_polarization_ratio`, [L2348–2365](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2348-L2365)

$$
\frac{c^s_{cem,cl,j}}{c_{B,j}} = 1 + \frac{i}{i_{lim}},\qquad
\frac{c^s_{aem,ar,j}}{c_{A,j}} = 1 + \frac{i}{i_{lim}},\qquad
\frac{c^s_{m,side,j}}{c_{D,j}} = 1 - \frac{i}{i_{lim}}\ \ \text{(diluate sides; also applied to the BPM)}
$$

**(12.3) Non-ohmic (diffusion) potential across the two diffusion layers** — `eq_potential_nonohm_dl`, [L2373–2466](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2373-L2466)

CEM ([L2375–2415](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2375-L2415)):

$$
\phi^{non,dl}_{cem} = \frac{R T_D}{F}\left(\sum_{j\in\text{cat}}\frac{t^{sol}_{D,j}}{z_j} + \sum_{j\in\text{an}}\frac{t^{sol}_{D,j}}{z_j}\right)
\ln\frac{\sum_j c^s_{cem,ar,j}\ \sum_j c_{B,j}}{\sum_j c^s_{cem,cl,j}\ \sum_j c_{D,j}}
$$

AEM ([L2418–2464](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2418-L2464)):

$$
\phi^{non,dl}_{aem} = \frac{R T_D}{F}\left(\sum_{j\in\text{cat}}\frac{t^{sol}_{D,j}}{z_j} + \sum_{j\in\text{an}}\frac{t^{sol}_{D,j}}{z_j}\right)
\ln\frac{\sum_j c^s_{aem,ar,j}\ \sum_j c_{D,j}}{\sum_j c^s_{aem,cl,j}\ \sum_j c_{A,j}}
$$

BPM: skipped.

**(12.4) Ohmic potential across the two diffusion layers** — `eq_potential_ohm_dl_x`, [L2474–2587](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2474-L2587)

CEM ([L2476–2526](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2476-L2526)):

$$
\phi^{ohm,dl}_{cem} = \frac{F\,\bar D}{\Delta t_{cem}\,\Lambda_D}\,
\ln\frac{\sum_j c^s_{cem,cl,j}\ \sum_j c_{D,j}}{\sum_j c^s_{cem,ar,j}\ \sum_j c_{B,j}}
$$

AEM ([L2529–2585](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2529-L2585)):

$$
\phi^{ohm,dl}_{aem} = -\frac{F\,\bar D}{\Delta t_{aem}\,\Lambda_D}\,
\ln\frac{\sum_j c^s_{aem,ar,j}\ \sum_j c_{D,j}}{\sum_j c^s_{aem,cl,j}\ \sum_j c_{A,j}}
$$

BPM: skipped.

**(12.5) Diffusion-layer thickness** — `eq_dl_thickness`, [L2596–2722](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2596-L2722)

$$
\delta_{cem,cl} = \frac{F\bar D}{\Delta t_{cem}}\frac{\sum_{j\in\text{cat}} c_{B,j}}{i_{lim}}\ \ \text{[L2598–2627]}\qquad
\delta_{cem,ar} = \frac{F\bar D}{\Delta t_{cem}}\frac{\sum_{j\in\text{cat}} c_{D,j}}{i_{lim}}\ \ \text{[L2629–2658]}
$$

$$
\delta_{aem,cl} = -\frac{F\bar D}{\Delta t_{aem}}\frac{\sum_{j\in\text{cat}} c_{D,j}}{i_{lim}}\ \ \text{[L2660–2689]}\qquad
\delta_{aem,ar} = -\frac{F\bar D}{\Delta t_{aem}}\frac{\sum_{j\in\text{cat}} c_{A,j}}{i_{lim}}\ \ \text{[L2691–2720]}
$$

BPM: skipped. These thicknesses feed the resistance in (6.2).

---

## 13. Hydrodynamics and pressure drop

**(13.0) Channel pressure drop** — `eq_deltaP_diluate` [L1085–1086](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1085-L1086), `eq_deltaP_basate` [L1094–1095](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1094-L1095), `eq_deltaP_acidate` [L1103–1104](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1103-L1104). Built only when a pressure-drop method is set *and* `has_pressure_change=True`; any other combination raises `ConfigurationError` ([L1075–1114](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1075-L1114)).

> **Source:** Dhanasekaran et al. (2025), Section 2.1: Darcy–Weisbach with the Gurreri friction factor, "details in the WaterTAP repository". Checked against Wright et al. (2018), who compile these correlations: Darcy–Weisbach $\Delta P = \rho f L u^2/(4h)$ (Eq. 28; the code's $\rho f v^2/(2d_h)$ per length is the same with $d_h = 2h$), hydraulic diameter $d_h = 4\epsilon/(2/h + (1-\epsilon)(8/h))$ (Eq. 24; the code's spacer form with $S_v = 8/h$), $Sh = 0.29\,Re^{0.5}Sc^{0.33}$ (Eq. 25), Gurreri woven spacer $f = 4\cdot 50.6/(\epsilon^{7.06}Re)$ (Eq. 37) and Kuroda $f = 4\cdot 9.6/(\epsilon\,Re^{0.5})$ (Eq. 38). All match. The original Gurreri and Kuroda papers are not in the library.

$$
\Delta P_k(x) = -\,\Delta P'\qquad k\in\{D,B,A\}
$$

All three channels get the same per-length pressure drop $\Delta P'$ = `pressure_drop` (Pa m⁻¹), computed from the diluate.

**(13.1) Hydraulic diameter** — `eq_hydraulic_diameter`, [L2840–2874](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2840-L2874). With `HydraulicDiameterMethod.fixed` there is no equation; the user must fix $d_h$ ([L2833–2834](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2833-L2834)).

Conventional ([L2845–2857](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2845-L2857)):

$$
d_h = \frac{2\,h_D\,w\,\beta\,\varepsilon}{h_D + w\,\beta}
$$

Spacer specific area known ([L2859–2874](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2859-L2874)):

$$
d_h = \frac{4\,\varepsilon}{2/h_D + (1-\varepsilon)\,S_v}
$$

**(13.2) Dimensionless numbers** — `eq_Re` [L2879–2887](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2879-L2887), `eq_Sc` [L2892–2894](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2892-L2894), `eq_Sh` [L2899–2901](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2899-L2901)

$$
Re = \frac{\rho\,v_D(0)\,d_h}{\mu},\qquad
Sc = \frac{\mu}{\rho\,D_{salt}},\qquad
Sh = 0.29\,Re^{0.5}\,Sc^{0.33}
$$

$\rho$ and $\mu$ are taken from the diluate inlet state, `diluate.properties[0, 0]` ([L575–580](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L575-L580)).

**(13.3) Pressure drop per length (Darcy–Weisbach)** — `eq_pressure_drop`, [L2940–2948](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2940-L2948). With `PressureDropMethod.experimental` there is no equation; the user fixes $\Delta P'$.

$$
\Delta P' = \frac{\rho\,f\,v_D(0)^2}{2\,d_h}
$$

**(13.4) Friction factor** — `eq_friction_factor`, [L2957–2973](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2957-L2973). With `FrictionFactorMethod.fixed` the user fixes $f$.

$$
f_{\text{Gurreri}} = 4 \cdot 50.6\,\varepsilon^{-7.06}\,Re^{-1}\ \ \text{[L2962–2965]},\qquad
f_{\text{Kuroda}} = 4 \cdot 9.6\,\varepsilon^{-1}\,Re^{-0.5}\ \ \text{[L2970–2973]}
$$

**(13.5) Total stack pressure drop** — `eq_pressure_drop_total`, [L2979–2982](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2979-L2982)

$$
\frac{\Delta P_{total}}{L} = \Delta P'
$$

---

## 14. Equations removed at initialization

`disable_zero_transport_constraints`, [L2984–3048](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2984-L3048), runs first thing in `initialize_build` ([L3077](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3077)). It deactivates a constraint and fixes its flux to 0 when the driving parameter is exactly zero:

> **Source:** not a model equation. Dhanasekaran et al. (2025), Section 3.1, says salt transport and diffusivity in the BPM are negligible for the NMSU validation. In the code that setting ($D_{bpem,j}$ = 0) is exactly what removes the BPM salt leak (bug A), even though the paper's own equations (Section 2.1) keep it. Whether the published runs went through this path can't be told from the paper.

| Constraint deactivated | Condition checked | Lines | Correct? |
|---|---|---|---|
| `eq_elec_migration_mono_aem_flux[j]` | $t_{aem,j} = 0$ | [L2986–2991](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2986-L2991) | yes |
| `eq_elec_migration_mono_cem_flux[j]` | $t_{cem,j} = 0$ | [L2993–2998](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L2993-L2998) | yes |
| `eq_nonelec_mono_aem_flux[j]` | $D_{aem,j} = 0$ | [L3000–3005](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3000-L3005) | yes |
| `eq_nonelec_mono_cem_flux[j]` | $D_{cem,j} = 0$ | [L3007–3012](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3007-L3012) | yes |
| `eq_elec_migration_bpem_flux[j]` | $D_{bpem,j} = 0$ | [L3014–3019](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3014-L3019) | **no** — migration is checked against a *diffusivity* |
| `eq_mass_transfer_term_basate[j]` | all five base-side fluxes = 0 | [L3021–3029](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3021-L3029) | yes |
| `eq_mass_transfer_term_acidate[j]` | all five acid-side fluxes = 0 | [L3031–3039](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3031-L3039) | yes |
| `eq_mass_transfer_term_diluate[j]` | all four diluate fluxes = 0 | [L3041–3048](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3041-L3048) | yes |

The `bpmed.py` flowsheet fixes $D_{bpem,j} = 0$ for every ion, so this step removes the BPM salt leakage (8.2c) while (6.3) still reserves $i^{bpm}_{lim}$ of the current for it. This leaves an unbalanced charge of $i^{bpm}_{lim}$ in the acid and base channels (confirmed by the diagnostic run on 2026-11-03).

---

## 15. Which equations are active in the `bpmed.py` flowsheet

The flowsheet ([`unit_models/bpmed.py` L348–360](../unit_models/bpmed.py#L348-L360)) builds the model with:

| Config | Value | Effect |
|---|---|---|
| `operation_mode` | `Constant_Voltage` | (6.4) constant-voltage form, $\Phi = 0$ |
| `has_catalyst` | `True` | Section 7 active; catalyst branches of 8.1 and 8.2c |
| `salt_calculation` | `True` | (5.1)–(5.3) use channel concentrations |
| `limiting_current_density_method_bpem` | `Empirical` | (5.4) empirical form |
| `has_nonohmic_potential_membrane` | `False` (default) | Section 11 not built |
| `has_Nernst_diffusion_layer` | `False` (default) | Section 12 not built; bulk forms of 8.3 |
| `has_pressure_change`, `pressure_drop_method` | `True`, `Darcy_Weisbach` | Section 13 built |
| `friction_factor_method` | `Gurreri` | (13.4) Gurreri |
| `hydraulic_diameter_method` | `conventional` | (13.1) conventional |
| `finite_elements` | 10 | |

Key parameter values set in `fix_and_scale` ([`bpmed.py` L1040–1174](../unit_models/bpmed.py#L1040-L1174)): $t_{aem,\text{anion}} = 0.97$, $t_{cem,\text{cation}} = 0.96$ (co-ions get the remainder); $t = 0$ for H⁺/OH⁻ in the AEM and CEM; $D$ for H⁺/OH⁻ in the AEM and CEM $= 0$; all BPM diffusivities $= 0$; $\eta = 1$; $N_{es} = 1$.

---

## 16. Implementation notes and inconsistencies

Things found while documenting. Items 16.1–16.3 affect electroneutrality.

1. **BPM migration zeroed by the wrong check** ([L3014–3019](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3014-L3019)). See Section 14. Should check `ion_trans_number_membrane["bpem", j]`, or skip salt ions when `has_catalyst=True`.
2. **Independent Fickian diffusion of ions** (8.3a/8.3b). Each ion diffuses on its own with no coupling (no diffusion potential), and H⁺/OH⁻ diffusion is off in the flowsheet. This carries net charge between channels; it was the larger of the two imbalances in the 2026-11-03 diagnostic.
3. **Co-ion migration assigned to salt ions.** The non-selective fraction of the AEM current ($1 - 0.97$) is carried by Na⁺ leaving the acid, and of the CEM current by Cl⁻ leaving the base (8.2a/b). Physically this should be H⁺ (proton leakage) and OH⁻.
4. **$\eta$ (`current_utilization`) is applied to ion migration but not to $J_{split}$** (6.3, 8.1). Any $\eta \ne 1$ breaks charge balance.
5. **$N_{es}$ divides the diluate mass transfer only** (9.1 vs 9.2/9.3). Harmless while $N_{es}=1$.
6. **AEM vs CEM treatment of H⁺/OH⁻ differs**: the AEM migration equation includes H⁺/OH⁻ ([L1803](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1803)), the CEM one excludes them ([L1780](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1780)).
7. **Catalyst BPM leakage ignores the transport number** and splits $i^{bpm}_{lim}$ 50/50 across *every* salt ion ([L1855–1860](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1855-L1860)). With more than one cation or anion, the BPM would carry more than $i^{bpm}_{lim}$.
8. **Non-catalyst water consumption is double-counted**: each side consumes $(i - i^{bpm}_{lim})/F$ of water ([L1675–1693](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1675-L1693), [L1744–1762](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L1744-L1762)), twice the stoichiometric amount. Moot at present since the non-catalyst branch raises `TypeError` (6.1).
9. **BPM osmosis direction**: $J^{diff}_{bpm,\mathrm{H_2O}} \propto (\pi_B - \pi_A)$ counted as base → acid (8.3c, 9.2–9.3), i.e. water flows toward the lower osmotic pressure. The CEM and AEM equations use the physical direction (toward higher $\pi$). Worth checking.
10. **Salt-concentration proxies use one ion**: $c_{B,\mathrm{Cl^-}}$ and $c_{A,\mathrm{Na^+}}$ ((5.1), (5.2)), and Na⁺/Cl⁻ names are hard-coded.
11. **Membrane resistance term is empirical**: $\tfrac{1}{5}(0.108/\Sigma\rho + 0.0492)$ Ω m² (6.2); it doesn't use membrane conductivity, thickness or the IEM transport properties.
12. **Hydrodynamics use the diluate at $x=0$** for all channels ((13.2), (13.3)).
13. **`_get_performance_contents` references `self.power_electrical`** ([L4284](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L4284)), which is commented out at [L826–833](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L826-L833). Calling the unit's `report()` would fail.
14. **Scaling conditions always true**: `if ind[3] == "H_+" or "H2O":` ([L3643](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3643)) and `if ind[3] == "OH_-" or "H2O":` ([L3658](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L3658)). This only affects scaling factors, not the equations.
15. **Docstring says "0D"** ([L113](../unit_models/Biploar_and_Electrodialysis_1D_nmsu.py#L113)); the model is 1D.

---

## 17. Comparison with Lugo et al. (2026)

| Lugo et al. (2026), *J. Membr. Sci.* 742, 125113 | This model |
|---|---|
| Eq 1–2: Mackie–Meares membrane diffusivity | $D_{m,j}$ fixed by the user (8.3) |
| Eq 3: Donnan membrane-phase concentrations | Bulk (or polarized surface) concentrations (8.3) |
| Eq 4: transport numbers from $z^2 D C$ | $t_{m,j}$ fixed by the user (8.2) |
| Eq 5: membrane conductivity (Einstein–Smoluchowski) | Not used; empirical membrane resistance (6.2) |
| Eq 6: osmotic permeability estimate | $L_{p,m}$ fixed by the user (8.3) |
| Eq 7: $J = D_m\,\Delta C_m/\ell_m + (t_{m1} - t_{m2})\,i/(zF)$ | Same structure, split into migration (8.2) + diffusion (8.3) |
| H⁺ leakage through the AEM (calibrated, +95 % $D_{\mathrm{H^+}}$) | Not modeled (H⁺ $t$ and $D$ = 0 in the flowsheet) |
| BPM: $i/F$ water splitting, $i_{lim}$ for transport numbers | Second Wien effect + catalyst kinetics (Section 7), $i = i^{bpm}_{lim} + F J_{split}$ (6.3) |
| Eq 8: electro-osmosis + osmosis + split/recombination water | Same mechanisms (8.1–8.3); no recombination |
| Eq 9: $R_{cell}$ from IEM, BPM, solution and DBL resistances | (6.2): empirical membrane term + $h/\kappa$ per channel |
| Eq 10: $V_m = N(E_{CEM} + E_{AEM} + E_{BPM})$, $E_{BPM}$ from ΔpH | $U_{bpm}$ from the depletion-layer model (Section 7); IEM potentials optional (Section 11) |
| Eq 11: $V_{applied} = V_{cell} + V_m + V_{el}$, $V_{el} = 4$ V | (6.4); electrodes only as $r_{el}$, no fixed electrode voltage |
| Eq 12–13: current efficiency, SEC per kg product | SEC per m³ of diluate (10.2) |
| Temperature change modeled | Isothermal (Section 3) |


---

## 18. Mapping to the source paper (Dhanasekaran et al. 2025)

The original model (before the electroneutrality fixes) against Dhanasekaran et al. (2025), *Chem. Eng. J.* 517, 163497. Equation numbers on the right are the paper's. "Matches" means the same equation up to notation; parameter values are compared in the second table.

| This doc | Code | Paper | Status |
|---|---|---|---|
| (3) balances, discretization | IDAES `ControlVolume1DBlock`, 10 elements | not written out ("local mass balance", Sections 1.1, 2.3); 50 elements default, 5 for NMSU | no equation to compare; **element count differs** |
| (7.2) origin | — | Eq. 1, $\nabla J_j + R_j = 0$ across the triplet, reduced to Eq. 3 | see (7.2) |
| (5.1)–(5.2) BPM-side salt | $c_{B,\mathrm{Cl^-}}$, $c_{A,\mathrm{Na^+}}$ | $C_{\mathrm{NaCl,B}}$, $C_{\mathrm{NaCl,A}}$ in Eq. 5 | matches (co-ion choice) |
| (5.4) BPM limiting current | $D F \bar c^{\,2}/(\ell X)$ | Eq. 5, $2DF(C_A + C_B)^2/(\sigma\delta) = 8DF\bar c^{\,2}/(\sigma\delta)$ | **differs, factor 8** (Wilhelm 2001 Eq. 22 gives factor 4) |
| (6.2) membrane resistance | $(0.108/\Sigma\rho + 0.0492)/5$ | Galama form $k_0 + k_1/c$, Table 4 | matches |
| (6.2) solution resistance | $h_k/\kappa_k$ | "easily computed" | matches |
| (6.3) BPM current split | $i = i^{bpm}_{lim} + F J_{split}$ | Section 2.1; Wilhelm Eq. 3 | matches |
| (6.4)–(6.5) voltage | $V = i\,r_{tot} + N U_{bpm}$ | Section 2.1, text only | matches |
| (7.1) junction field | $E = \sqrt{F X U/(\varepsilon_0\varepsilon_r)}$, $b = 0.0936\,E/(\varepsilon_r T^2)$ | Eq. 4; Strathmann 1997 Eq. 35, $b = 0.09636\,E/(\varepsilon_r T^2)$ | $E$ matches; **constant mistyped** |
| (7.2) water splitting | $k_2^0 c_w f(b)(X/k_a + X/k_b)\lambda$ | Eq. 3; Strathmann Eq. 34 for $f$ | matches |
| (8.1) water consumed | $\tfrac12 J_{split}$ per side | Section 2.1 | matches |
| (8.2a,b) IEM migration | $\pm t\,\eta i/(zF)$ | Eq. 6, first term | matches |
| (8.2c) BPM salt leak | $\tfrac12 \eta\, i^{bpm}_{lim}/(zF)$ | Section 2.1, $\mp 0.5\,i_{lim}/F$ | matches (but removed at initialization, Section 14) |
| (8.3a,b) IEM diffusion, osmosis | $-(D/\ell)\Delta c$, $L_p\Delta\pi$ | Eq. 6, second term | matches the paper; **Wright 2018, which the paper cites, diffuses the neutral salt** |
| (8.3c) BPM osmosis | $L_p(\pi_B - \pi_A)$ | Section 2.1, text only | matches; sign not addressed |
| (9) mass-transfer terms | Section 9 | Section 2.1, $J_{\mathrm{Na,B}}$ | matches; paper has no $N_{es}$ |
| (10.1) power | $dP/dx$, bound 121 kW | Section 2.3, limit 12.1 kW | **bound 10× larger** |
| (10.2) SEC | kWh m⁻³ diluate | kWh kg⁻¹ NaOH | differs (definition) |
| 11, 12 non-ohmic, diffusion layer | optional, off | "not included" | consistent |
| 13 pressure drop | Darcy–Weisbach, Gurreri | Section 2.1, refers to WaterTAP | matches Wright 2018, Eqs. 24–25, 28, 37–38 |
| — | electroneutrality | not discussed | the paper has no charge-balance check |

**Parameters.** The NMSU test stack in `electroneutrality_validation/nmsu_test_stack.py` matches Tables 4 and 6 of the paper. That covers the transport numbers and diffusivities of Na⁺ and Cl⁻ in the AEM and CEM, the water transport numbers (4.3, 5.8), water permeabilities, $\sigma = Q = 5$ M, $k_2(0) = 2\times10^{-6}$ s⁻¹, $\varepsilon_r = 30$, $K_{AEL}$ = 50 M, $K_{CEL}$ = 0.01 M (Table 6), $r_{el}$ = 0.01 Ω m², $k_0$, $k_1$. Differences:

| Parameter | Paper | Code | Note |
|---|---|---|---|
| $D_{BPM,\mathrm{NaCl}}$ (`diffus_mass`) | 1.995×10⁻⁹ m² s⁻¹ (Table 3, used where Table 4 is silent) | 1.6×10⁻⁹ | — |
| $\delta_{AEM}$, $\delta_{CEM}$, $\delta_{BPM}$ | 575 µm, 5.8 mm, 1.15 mm (Table 4) | 570 µm, 570 µm, 1.14 mm | 5.8 mm is almost certainly a typo for 0.58 mm |
| $k_r$ | 1.33×10¹¹ M⁻¹ s⁻¹ (Table 3) | 1.3×10¹⁰ | unused in the catalyst branch |
| stack power limit | 12.1 kW | 121 kW | see (10.1) |
| triplets, channel height (design study) | 163, 0.5 mm (Table 6) | `bpmed.py`: 50 (free in optimization), 0.38 mm | different flowsheet setup |
| min diluate inlet velocity | 6 cm s⁻¹ | `bpmed.py`: 5 cm s⁻¹ | — |
| finite elements | 50 (5 for NMSU) | 10 (`bpmed.py`), 5 (`nmsu_test_stack.py`) | see (3) |

### References

In the Zotero library (checked):

- Dhanasekaran, J., Senanayake, P.S., Lugo, A., Xu, P., Walker, W.S., Wang, H., Allu, S. (2025). Optimal design of power constrained bipolar membrane electrodialysis over a wide brine range. *Chem. Eng. J.* 517, 163497. [doi:10.1016/j.cej.2025.163497](https://doi.org/10.1016/j.cej.2025.163497)
- Wilhelm, F.G., Pünt, I., van der Vegt, N.F.A., Wessling, M., Strathmann, H. (2001). Optimisation strategies for the preparation of bipolar membranes with reduced salt ion leakage in acid–base electrodialysis. *J. Membr. Sci.* 182, 13–28. [doi:10.1016/S0376-7388(00)00519-6](https://doi.org/10.1016/S0376-7388(00)00519-6). Eqs. 3, 6–7 and 22.
- Strathmann, H., Krol, J.J., Rapp, H.-J., Eigenberger, G. (1997). Limiting current density and water dissociation in bipolar membranes. *J. Membr. Sci.* 125, 123–142. [doi:10.1016/S0376-7388(96)00185-8](https://doi.org/10.1016/S0376-7388(96)00185-8). Eqs. 12, 18, 34–35.
- Wright, N.C., Shah, S.R., Amrose, S.E., Winter V, A.G. (2018). A robust model of brackish water electrodialysis desalination with experimental comparison at different size scales. *Desalination* 443, 27–43. [doi:10.1016/j.desal.2018.04.018](https://doi.org/10.1016/j.desal.2018.04.018). Cited by Dhanasekaran et al. for Eq. 6 and the pressure drop. Eqs. 9–10 (membrane potential), 14–15 (salt mass balance), 16–19 and 22–25 (diffusion layer, limiting current, Sherwood), 28, 36–38 (pressure drop).

Cited by Dhanasekaran et al. but **not in the library, so not checked**:

- Mareev, S. et al. (2020), *J. Membr. Sci.* 603, 118010, [doi:10.1016/j.memsci.2020.118010](https://doi.org/10.1016/j.memsci.2020.118010): Eqs. 1–3, catalyst-enhanced water splitting.
- Melnikov, S. (2022), *Membranes* 13, 47, [doi:10.3390/membranes13010047](https://doi.org/10.3390/membranes13010047): Eq. 4, depletion length.
- Galama, A.H. et al. (2014), *J. Membr. Sci.* 467, 279–291, [doi:10.1016/j.memsci.2014.05.046](https://doi.org/10.1016/j.memsci.2014.05.046): membrane areal resistance form.
- Bi, X. et al. (2025), *Desalination*, 118512, [doi:10.1016/j.desal.2024.118512](https://doi.org/10.1016/j.desal.2024.118512): WaterTAP ED stack optimization and costing.
