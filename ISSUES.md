# Issues

Inconsistencies that need a judgment call. See `AGENTS.md` for how this file is used.

- `BaseSystem.calc_defect_current_density` divides by `psi0*pi`, while `calc_defect_density` divides
  by `psi0**2*pi`, so the current equals density times velocity only when `psi0 = 1`. The default
  `psi0=0` divides by zero. Nothing in the package calls the function.
- `BoseEinsteinCondensate.calc_vortex_density_singular` returns the same as `calc_vortex_density`. It
  never calls `calc_defect_density_singular`; its TODO asks for the equilibrium value of `psi`.
