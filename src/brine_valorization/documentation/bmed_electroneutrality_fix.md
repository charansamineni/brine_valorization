# Code changes explained

## Fix 1

[`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py` L3074–L3086](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L3074-L3086)

```diff
-        for t, x, p, j in self.eq_elec_migration_bpem_flux:
-            if ("bpem", j) in self.solute_diffusivity_membrane and value(
-                self.solute_diffusivity_membrane["bpem", j]
-            ) == 0:
-                self.eq_elec_migration_bpem_flux[t, x, p, j].deactivate()
-                self.elec_migration_bpem_flux[t, x, p, j].fix(0)
+        # Electroneutrality fix 1: the BPM salt flux was switched off whenever
+        # the BPM diffusivity was 0 (always, in bpmed.py), although
+        # eq_current_relationship still gives it current_dens_lim_bpem. With a
+        # catalyst that flux uses neither the BPM diffusivity nor the BPM
+        # transport number, so it is never switched off; without one, test the
+        # transport number that its equation uses.
+        if not self.config.has_catalyst:
+            for t, x, p, j in self.eq_elec_migration_bpem_flux:
+                if ("bpem", j) in self.ion_trans_number_membrane and value(
+                    self.ion_trans_number_membrane["bpem", j]
+                ) == 0:
+                    self.eq_elec_migration_bpem_flux[t, x, p, j].deactivate()
+                    self.elec_migration_bpem_flux[t, x, p, j].fix(0)
```

### What the deleted code did

The loop is in [`disable_zero_transport_constraints()`](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L3033), which runs at the start of initialization. That routine finds fluxes that are physically zero and removes them from the problem, so the solver does not carry equations that reduce to 0 = 0.

| Name | What it represents |
|---|---|
| `t, x, p, j` | Time point, position along the channel, phase (`"Liq"`) and component (an ion or H₂O) |
| `self.eq_elec_migration_bpem_flux[t, x, p, j]` | The constraint that defines the migration flux of component $j$ through the bipolar membrane (BPM) at node $(t, x)$ |
| `self.elec_migration_bpem_flux[t, x, p, j]` | The migration flux variable, mol m⁻² s⁻¹, positive from base to acid |
| `self.solute_diffusivity_membrane["bpem", j]` | Diffusivity of solute $j$ in the BPM, m² s⁻¹ |
| `.deactivate()` / `.fix(0)` | Drop the constraint and pin the flux variable at 0 |

The loop said: for every component that has a BPM migration equation, if its BPM diffusivity is 0, delete the equation and set its migration flux to 0. In practice this affected only Na⁺ and Cl⁻. H⁺ and OH⁻ never get a BPM migration equation (their migration flux is fixed at 0 when the constraint is built), and H₂O has no entry in `solute_diffusivity_membrane`.

### What was wrong with it

1. **It tested the wrong parameter.** With a catalyst (`has_catalyst=True`, as in `bpmed.py`), the [Na⁺/Cl⁻ migration equation](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L1867-L1872) is

   ```python
   elec_migration_bpem_flux[t, x, p, j] == 0.5 * current_utilization * current_dens_lim_bpem[t, x] / (z_j * F)
   ```

   Each salt ion carries half of the salt-leak current $i^{bpm}_{lim}$ (`current_dens_lim_bpem`). The diffusivity does not appear in the equation, so a zero diffusivity says nothing about whether this flux is zero.

2. **`bpmed.py` sets every BPM diffusivity to 0** ([`bpmed.py` L1150–L1151](../unit_models/bpmed.py#L1150-L1151)):

   ```python
   for ion in self.bpmed_property_package.config.solute_list:
       bpmed.solute_diffusivity_membrane["bpem", ion].fix(0)
   ```

   So the test was always true, and the Na⁺/Cl⁻ BPM flux was always fixed at 0.

3. **The current balance still counted the salt leak.** With a catalyst, [`eq_current_relationship`](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L1501-L1505) splits the BPM current as

   ```python
   current_density_x == current_dens_lim_bpem + flux_splitting * F
   ```

   Only `flux_splitting` (water splitting, which makes H⁺ and OH⁻) had ions attached once the salt flux was fixed at 0. The share $i^{bpm}_{lim}$ of the current entered the membrane with no ion carrying it. At every node the acid channel was short $i^{bpm}_{lim}$ of positive charge and the base channel short $i^{bpm}_{lim}$ of negative charge, so neither channel stayed electroneutral.

### How the new code fixes it

- **With a catalyst**, the salt flux is never switched off. Its equation stays active, so Na⁺ (base → acid) and Cl⁻ (acid → base) carry the $i^{bpm}_{lim}$ share of the current, and the charge entering each channel through the BPM matches the current.
- **Without a catalyst**, the flux equation is $t_{bpem,j}\,\eta\,\min(i, i^{bpm}_{lim})/(z_jF)$, which depends on the BPM transport number `ion_trans_number_membrane`. The check now tests that parameter, so the flux is switched off only when its own equation makes it zero.

## Fix 2

[`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py` L1050–L1061](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L1050-L1061)

```diff
+        # Electroneutrality fix 2: diffusion potential across each monopolar
+        # membrane, set by eq_zero_diffusion_current.
+        self.potential_diffusion_x = Var(
+            ["cem", "aem"],
+            self.flowsheet().time,
+            self.diluate.length_domain,
+            initialize=0,
+            units=pyunits.volt,
+            doc="Diffusion potential across a monopolar membrane, potential on the "
+            "non-diluate side minus the diluate side. Set by eq_zero_diffusion_current "
+            "so that ion diffusion carries no net current",
+        )
```

[`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py` L1929–L1938](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L1929-L1938)

```diff
-                if self.config.has_Nernst_diffusion_layer:
-                    return self.nonelec_mono_cem_flux[t, x, p, j] == -(
-                        self.solute_diffusivity_membrane["cem", j]
-                        * self.membrane_thickness["cem"] ** -1
-                        * (
-                            self.conc_mem_surf_mol_x["cem", "cathode_left", t, x, j]
-                            - self.conc_mem_surf_mol_x["cem", "anode_right", t, x, j]
-                        )
-                    )
-
-                else:
-                    return self.nonelec_mono_cem_flux[t, x, p, j] == -(
-                        self.solute_diffusivity_membrane["cem", j]
-                        / self.membrane_thickness["cem"]
-                    ) * (
-                        self.basate.properties[t, x].conc_mol_phase_comp[p, j]
-                        - self.diluate.properties[t, x].conc_mol_phase_comp[p, j]
-                    )
+                # Electroneutrality fix 2: Fick term plus diffusion potential
+                if self.config.has_Nernst_diffusion_layer:
+                    c_out = self.conc_mem_surf_mol_x["cem", "cathode_left", t, x, j]
+                    c_dil = self.conc_mem_surf_mol_x["cem", "anode_right", t, x, j]
+                else:
+                    c_out = self.basate.properties[t, x].conc_mol_phase_comp[p, j]
+                    c_dil = self.diluate.properties[t, x].conc_mol_phase_comp[p, j]
+                return self.nonelec_mono_cem_flux[t, x, p, j] == self._diffusion_flux(
+                    "cem", t, x, j, c_out, c_dil
+                )
```

[`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py` L1983–L1995](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L1983-L1995)

```diff
-                if self.config.has_Nernst_diffusion_layer:
-                    return self.nonelec_mono_aem_flux[t, x, p, j] == -(
-                        self.solute_diffusivity_membrane["aem", j]
-                        * self.membrane_thickness["aem"] ** -1
-                        * (
-                            self.conc_mem_surf_mol_x["aem", "anode_right", t, x, j]
-                            - self.conc_mem_surf_mol_x["aem", "cathode_left", t, x, j]
-                        )
-                    )
-
-                else:
-                    return self.nonelec_mono_aem_flux[t, x, p, j] == -(
-                        self.solute_diffusivity_membrane["aem", j]
-                        / self.membrane_thickness["aem"]
-                    ) * (
-                        self.acidate.properties[t, x].conc_mol_phase_comp[p, j]
-                        - self.diluate.properties[t, x].conc_mol_phase_comp[p, j]
-                    )
+                # Electroneutrality fix 2: Fick term plus diffusion potential
+                if self.config.has_Nernst_diffusion_layer:
+                    c_out = self.conc_mem_surf_mol_x["aem", "anode_right", t, x, j]
+                    c_dil = self.conc_mem_surf_mol_x["aem", "cathode_left", t, x, j]
+                else:
+                    c_out = self.acidate.properties[t, x].conc_mol_phase_comp[p, j]
+                    c_dil = self.diluate.properties[t, x].conc_mol_phase_comp[p, j]
+                return self.nonelec_mono_aem_flux[t, x, p, j] == self._diffusion_flux(
+                    "aem", t, x, j, c_out, c_dil
+                )
+
+        # Electroneutrality fix 2: the closure that sets the diffusion potential
+        @self.Constraint(
```

[`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py` L1997–L2015](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L1997-L2015)

```diff
+            self.flowsheet().time,
+            self.diluate.length_domain,
+            doc="Ion diffusion through a monopolar membrane carries no net current "
+            "(sets the diffusion potential)",
+        )
+        def eq_zero_diffusion_current(self, mem, t, x):
+            flux = (
+                self.nonelec_mono_cem_flux
+                if mem == "cem"
+                else self.nonelec_mono_aem_flux
+            )
+            return (
+                sum(
+                    self.config.property_package.charge_comp[j] * flux[t, x, p, j]
+                    for p in self.config.property_package.phase_list
+                    for j in self.ion_set
+                )
+                == 0
+            )
```

[`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py` L3003–L3031](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L3003-L3031)

```diff
+    def _diffusion_flux(self, mem, t, x, j, c_out, c_dil):
+        """Electroneutrality fix 2. Diffusion flux of solute ``j`` through
+        monopolar membrane ``mem``, diluate -> other side (mol m-2 s-1).
+
+        Simplified Nernst-Planck:
+
+            J_j = -(D_j / l) * [ (c_out - c_dil)
+                                 + z_j * (c_out + c_dil) / 2 * F / (R T) * dphi ]
+
+        dphi = potential_diffusion_x[mem] is set by eq_zero_diffusion_current
+        (sum_j z_j J_j = 0), so diffusion moves ions in electroneutral
+        combinations. Migration is handled separately by the transport numbers.
+        Water (not an ion) keeps the plain Fick term.
+        """
+        gradient = c_out - c_dil
+        if j in self.ion_set:
+            gradient += (
+                self.config.property_package.charge_comp[j]
+                * 0.5
+                * (c_out + c_dil)
+                * Constants.faraday_constant
+                / (Constants.gas_constant * self.diluate.properties[t, x].temperature)
+                * self.potential_diffusion_x[mem, t, x]
+            )
+        return (
+            -self.solute_diffusivity_membrane[mem, j]
+            / self.membrane_thickness[mem]
+            * gradient
+        )
```

[`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py` L3063–L3072](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L3063-L3072)

```diff
+        # Electroneutrality fix 2: with no ion diffusing through a membrane,
+        # eq_zero_diffusion_current is 0 = 0 and the diffusion potential is
+        # undetermined, so fix it.
+        for mem, t, x in self.eq_zero_diffusion_current:
+            if all(
+                value(self.solute_diffusivity_membrane[mem, j]) == 0
+                for j in self.ion_set
+            ):
+                self.eq_zero_diffusion_current[mem, t, x].deactivate()
+                self.potential_diffusion_x[mem, t, x].fix(0)
```

[`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py` L3989–L3996](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L3989-L3996)

```diff
+        if iscale.get_scaling_factor(self.potential_diffusion_x) is None:
+            for ind in self.potential_diffusion_x:
+                sf = (
+                    value(Constants.faraday_constant)
+                    * value(Constants.gas_constant) ** -1
+                    * 298.15**-1
+                )
+                iscale.set_scaling_factor(self.potential_diffusion_x[ind], sf)
```

[`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py` L4259–L4270](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L4259-L4270)

```diff
+        for (mem, t, x), c in self.eq_zero_diffusion_current.items():
+            flux = (
+                self.nonelec_mono_cem_flux
+                if mem == "cem"
+                else self.nonelec_mono_aem_flux
+            )
+            sf = min(
+                iscale.get_scaling_factor(flux[t, x, p, j], default=1)
+                for p in self.config.property_package.phase_list
+                for j in self.ion_set
+            )
+            iscale.constraint_scaling_transform(c, sf)
```

This fix replaces the original Nernst-Planck simplified equation for calculating flux, with a new, corrected equation (see derivation in [Derivation of New Model Equations](#derivation-of-new-model-equations)). In the original equation:

$$
\begin{equation}
    J_j = J_j^{mig} + J_j^{diff} \tag{1}
\end{equation}
$$

$$
\begin{equation}
    J_j^{mig} = \frac{t_j \eta i}{z_j F}, \tag{2}
\end{equation}
$$

$$
\begin{equation}
    J_j^{diff} = -\frac{D_j}{\ell} \Delta C_j, \tag{3}
\end{equation}
$$

the authors incorrectly dropped the E-field term. They also do not enforce that the concentration-driven flux should carry no current. In the new model, Equation (3) is replaced with:

$$
\begin{equation}
    J_j^{diff} = -\frac{D_j}{\ell} \left[\Delta C_j + \frac{F}{RT} \bar{C}_j z_j \Delta \phi^d\right], \tag{4}
\end{equation}
$$

$$
\begin{equation}
    \bar{C}_j = \frac{1}{2}(C_j^0 + C_j^\ell). \tag{5}
\end{equation}
$$

And the following constraint is added:

$$
\begin{equation}
    F \sum_j J_j^{diff} z_j = 0. \tag{6}
\end{equation}
$$

# Derivation of New Model Equations

## Electroneutrality Fix

The electroneutrality issue of the original NMSU model stems from the fact that the authors do not enforce that the part of the flux driven by concentration gradients should carry zero net current. Related to this issue, the authors also drop the term accounting for the electric field from the Nernst-Planck equation without giving a reason. This is incorrect because the concentration and the E-field should be coupled. To illustrate how they are related, consider NaCl diffusing through a membrane. Because Na+ and Cl- have different diffusivities, they will move through the membrane at different rates, which would lead to electroneutrality being broken. However, this is avoided as the difference in concentration across the membrane leads to the creation of an electric field which slows the faster diffusing ion, while speeding up the slower diffusing one, and thus ensuring electroneutrality is not broken [1].

### Derivation

In this section, I start from the Nernst-Planck equation (minus convection), and derive the correct equation that satisfies electroneutrality. The derivation is made under the following assumptions:

1. The system operates at steady-state
2. The electric field is constant across the membrane
3. The concentration profile across the membrane for each species is linear.

*Note: the assumptions were made to simplify the derivation. I don't know how good they are (besides steady-state), but I plan to look into this further.*

Here $\xi$ is the position across the membrane, from $\xi = 0$ on the diluate side to $\xi = \ell$ on the other side (the base for the CEM, the acid for the AEM). $\Delta$ denotes the value at $\xi = \ell$ minus the value at $\xi = 0$: $\Delta C_j = C_j^\ell - C_j^0$ and $\Delta \phi = \phi^\ell - \phi^0$.

Starting from the Nernst-Planck equation (ignoring convection):

$$
\begin{equation}
    J_j = -D_j \frac{dC_j}{d \xi} - C_j z_j F \frac{D_j}{RT} \frac{d \phi}{d \xi}. \tag{7}
\end{equation}
$$

Since steady-state is assumed, flux across the membrane (of length $\ell$) is constant,

$$
\begin{equation}
    J_j \cdot \ell = -D_j \Delta C_j - z_j D_j \frac{F}{RT} \int_0^\ell C_j(\xi) (\frac{d \phi}{d \xi}) d \xi \tag{8}
\end{equation}
$$

Since we assumed the electric field ($E = -\frac{d \phi}{d\xi}$) is constant across the membrane, $\frac{d\phi}{d\xi} = \frac{\Delta \phi}{\ell}$. Thus,

$$
\begin{equation}
    J_j \cdot \ell = -D_j \Delta C_j - z_j D_j \frac{F \Delta \phi}{RT\ell} \int_0^\ell C_j(\xi) d\xi. \tag{9}
\end{equation}
$$

By assuming a linear concentration profile across the membrane ($C_j(\xi) = C_j^0 + \frac{C_j^\ell - C_j^0}{\ell} \xi$):

$$
\begin{equation}
    \int_0^\ell C_j(\xi) d\xi = \ell \cdot \bar{C}_j, \quad \bar{C}_j = \frac{1}{2}(C_j^0 + C_j^\ell). \tag{10}
\end{equation}
$$

Thus,

$$
\begin{equation}
    J_j = - \frac{D_j}{\ell} [\Delta C_j + \frac{F}{RT} z_j \bar{C}_j \Delta \phi]. \tag{11}
\end{equation}
$$

Next, we will solve for $\Delta \phi$:

$$
\begin{equation}
    i = F \sum_j J_j z_j = -\frac{F}{\ell} [\sum_j D_j z_j \Delta C_j + \frac{F \Delta \phi}{RT} \sum_j D_j z_j^2 \bar{C}_j]. \tag{12}
\end{equation}
$$

Let $S_1 = \sum D_j z_j \Delta C_j$, and $S_2 = \sum D_j z_j^2 \bar{C}_j$. Then,

$$
\begin{equation}
    i = -\frac{F}{\ell} S_1 - \frac{F^2}{RT\ell} \Delta \phi S_2. \tag{13}
\end{equation}
$$

Finally, from re-arranging:

$$
\begin{equation}
    \Delta \phi = \frac{-i\ell}{\kappa_m} - \frac{RT}{F} \frac{S_1}{S_2}. \tag{14}
\end{equation}
$$

Where $\kappa_m$ is the membrane conductivity defined as $\kappa_m = \frac{F^2}{RT} S_2$ [2]. Let $\Delta \phi^{ohmic} = -\frac{i\ell}{\kappa_m}$ and $\Delta \phi^{d} = - \frac{RT}{F} \frac{S_1}{S_2}.$ Then,

$$
\begin{equation}
    \Delta \phi = \Delta \phi^{ohmic} + \Delta  \phi^d. \tag{15}
\end{equation}
$$

Where $\Delta \phi^{ohmic}$ represents the difference due to the current density and the conductivity of the membrane (mirrors Ohm's Law), and $\Delta \phi^d$ represents the potential due to diffusion potential [1].

By subbing Eqn. (15) into Eqn. (11) and simplifying:

$$
\begin{equation}
    J_j = J_j^{mig} + J_j^{diff} \tag{16}
\end{equation}
$$

Where $J_j^{mig}$ is the flux driven by electromigration, and $J_j^{diff}$ is the flux driven by concentration differences:

$$
\begin{equation}
    J_j^{mig} = \frac{t_j i}{z_j F}, \tag{17}
\end{equation}
$$

where $t_j$ is the transport number ($t_j = \frac{z_j^2 D_j \bar{C}_j}{\sum z_j^2 D_j \bar{C}_j}$) [2],

$$
\begin{equation}
    J_j^{diff} = \frac{-D_j}{\ell} [\Delta C_j + \frac{F}{RT} \bar{C}_j z_j \Delta \phi^d]. \tag{18}
\end{equation}
$$

In the model, the migration flux is not computed from this expression for $t_j$. It uses fixed transport numbers multiplied by the current efficiency $\eta$ (Eq. (2)). Fix 2 still makes ion diffusion carry no net current, but fixed $t_j$ combined with Eq. (18) is not fully consistent with the Nernst-Planck equation derived here.

To enforce electroneutrality, the following equation was also added to the model:

$$
\begin{equation}
    F \sum_j J_j^{diff} z_j = 0. \tag{19}
\end{equation}
$$

This is equivalent to defining $\Delta \phi^{d} = - \frac{RT}{F} \frac{S_1}{S_2}$ as a constraint within the model, but may be computationally more tractable since it avoids potential divide by zero errors. It can be shown the two are equivalent by first subbing in Eqn. (18) and Eqn. (19):

$$
\begin{equation}
    -\frac{F}{\ell} \sum_j D_j z_j [\Delta C_j + \frac{F}{RT} \bar{C}_j z_j \Delta \phi^d] = 0. \tag{20}
\end{equation}
$$

Subbing in $\Delta \phi^{d} = - \frac{RT}{F} \frac{S_1}{S_2}$:

$$
\begin{equation}
    -\frac{F}{\ell} \sum_j D_j z_j \Delta C_j - \frac{F^2}{\ell R T} \sum_j D_j \bar{C}_j z_j^2 (-\frac{RT}{F} \frac{S_1}{S_2}). \tag{21}
\end{equation}
$$

Simplifying:

$$
\begin{equation}
    -\frac{F}{\ell} S_1 + \frac{F S_2}{\ell} \frac{S_1}{S_2} = -\frac{F}{\ell}S_1 + \frac{F}{\ell}S_1 = 0. \tag{22}
\end{equation}
$$

## References

1. J. Newman, N. P. Balsara, Ch. 11 Infinitely Dilute Solutions, in: *Electrochemical Systems*, 4th ed., John Wiley & Sons, Inc., 2021, pp. 229–247. [Wiley](https://www.wiley.com/en-us/electrochemical-systems-4th-edition-p-9781119514602)
2. A. Lugo, T. L. Oddonetto, M. F. Ahmed, P. S. Senanayake, Z. Stoll, N. Moe, J. Barber, H. Wang, P. Xu, Bipolar membrane electrodialysis for acid and base production in high salinity desalination brine – dynamic modeling and system design evaluation, *J. Membr. Sci.* 742 (2026) 125113. [doi:10.1016/j.memsci.2025.125113](https://doi.org/10.1016/j.memsci.2025.125113)
