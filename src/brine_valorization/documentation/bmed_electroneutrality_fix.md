# Code changes explained

## Fix F1a

[`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py` L3075–L3087](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L3075-L3087)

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

[`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py` L3003–L3032](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L3003-L3032)

```diff
+    def _diffusion_flux(self, mem, t, x, j, c_out, c_dil):
+        """Electroneutrality fix F2b. Diffusion flux of solute ``j`` through
+        monopolar membrane ``mem``, diluate -> other side (mol m-2 s-1).
+
+        Linearized Nernst-Planck with arithmetic-mean concentrations (as in
+        Wilhelm et al. 2001, J. Membr. Sci. 182, 13, Eqs. 15-16):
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

[`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py` L3064–L3073](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L3064-L3073)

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

[`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py` L3990–L3997](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L3990-L3997)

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

[`bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py` L4260–L4271](../unit_models/bipolar_and_Electrodialysis_1D_nmsu_electroneutrality_fix.py#L4260-L4271)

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
