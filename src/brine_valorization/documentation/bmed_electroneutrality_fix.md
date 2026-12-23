# Code changes explained

## Fix F1a

[`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py` L3074–L3086](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L3074-L3086)

```diff
-        for t, x, p, j in self.eq_elec_migration_bpem_flux:
-            if ("bpem", j) in self.solute_diffusivity_membrane and value(
-                self.solute_diffusivity_membrane["bpem", j]
-            ) == 0:
-                self.eq_elec_migration_bpem_flux[t, x, p, j].deactivate()
-                self.elec_migration_bpem_flux[t, x, p, j].fix(0)
+        # Electroneutrality fix F1a: the BPM salt flux was switched off whenever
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

## Fix F2b

[`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py` L1050–L1061](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L1050-L1061)

```diff
+        # Electroneutrality fix F2b: diffusion potential across each monopolar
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
+                # Electroneutrality fix F2b: Fick term plus diffusion potential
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
+                # Electroneutrality fix F2b: Fick term plus diffusion potential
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
+        # Electroneutrality fix F2b: the closure that sets the diffusion potential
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
+        """Electroneutrality fix F2b. Diffusion flux of solute ``j`` through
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
+        # Electroneutrality fix F2b: with no ion diffusing through a membrane,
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

This fix replaces the original Nernst-Planck simplified equation for calculating flux, with a new, corrected equation (see derivation in Section X). In the original equation:

Equation,

$$
\begin{equation}
    J_j = J_j^{mig} + J_j^{diff}
\end{equation}
$$

$$
\begin{equation}
    J_j^{mig} = \frac{t_j \eta i}{z_j F},
\end{equation}
$$

$$
\begin{equation}
    J_j^{diff} = -\frac{D_j}{\ell} \Delta C_j,
\end{equation}
$$

the authors incorrectly dropped the E-field term. They also do not enforce that the concentration-driven flux should carry no current. In the new model, Equation (3) is replaced with:

$$
\begin{equation}
    J_j^{diff} = -\frac{D_j}{\ell} \left[\Delta C_j + \frac{F}{RT} \bar{C}_j z_j \Delta \phi^d\right],
\end{equation}
$$

$$
\begin{equation}
    \bar{C}_j = \frac{1}{2}(C_j^0 + C_j^\ell).
\end{equation}
$$

And the following constraint is added:

$$
\begin{equation}
    F \sum_j J_j^{diff} z_j = 0.
\end{equation}
$$


