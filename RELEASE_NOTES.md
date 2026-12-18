# hi_class 3.4.5.1

This development version integrates CLASS 3.4.5. The final component of the version number identifies the hi_class revision.

## Upgrading

- The default Python build now uses generated bindings. Continue to import `HiClass` from `hiclassy`. Rebuild the extension after updating the source with `python -m pip install .`.
- For scalar modified gravity, use synchronous gauge and a flat background. If the braiding parameter α_B reaches or crosses 2, hi_class warns and evolves h′ from the trace equation for the entire run.
- Tracker quintessence now evolves δφ by default to handle zeros of φ′. Scripts reading the per-mode perturbation tables should use the corresponding δφ columns for this model.
- The example files use `harmonic_verbose` and the current `write_*` parameter names.

## Quasi-static evolution

Full dynamics remains the default. To reproduce an older automatic run, set its switching parameters explicitly. The new defaults for automatic mode are

```ini
method_qs_smg = automatic
trigger_mass_qs_smg = 50
trigger_rad_qs_smg = 50
eps_s_qs_smg = 0.01
z_fd_qs_smg = 1
```

The solver shares time-dependent switching coefficients across wavenumbers and preserves active species hierarchies, including massive neutrinos, across transitions. It refreshes the scalar perturbation when returning to full dynamics.

For beyond-Horndeski models with nonzero α_H, automatic mode warns that the default thresholds may be insufficient. Check the observables of interest against `method_qs_smg = fully_dynamic`, especially for the Weyl potential.

## Numerical changes

- Corrected canonical quintessence perturbations, background derivatives and initialisation, and cleanup after failed background calculations.
- Added a self-consistent quartic GLPV example in `gravity_models/glpv_galileon_cg.ini`. The separate `glpv_galileon_4.ini` example uses debug mode with stability checks disabled.
- Added optional `low_ell_TT.pre` settings tested for unlensed TT over 2 ≤ ℓ ≤ 150. Remove duplicate precision keys from the input file before combining it with this preset.
