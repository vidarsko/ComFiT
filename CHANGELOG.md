# Changelog

All notable changes to this project will be documented in this file.
Full documentation can be found here: [https://comfitlib.com/](https://comfitlib.com/).

## [Unreleased] - 2.0.0

A cleanup pass over naming consistency and documentation ahead of 2.0.0. No functional/numerical
changes are included in this pass — only renames (breaking, since names are part of the public
API) and documentation fixes, except for those listed under Fixed (numerical results change) and
Changed (breaking) below. Consistency issues that are deferred (ambiguous naming calls, or changes
judged too large/risky for this pass) are kept as
[GitHub issues](https://github.com/vidarsko/ComFiT/issues).

### Renamed (breaking)

- `QuantumMechanics.__init__`: `dimension` parameter renamed to `dim`, for consistency with
  `BoseEinsteinCondensate`, `NematicLiquidCrystal`, and `PhaseFieldCrystal`, which all take `dim`.
- `NematicLiquidCrystal.calc_disclination_nodes_nem` renamed to `calc_disclination_nodes`, for
  consistency with `calc_vortex_nodes` (BEC) and `calc_dislocation_nodes` (PFC), neither of which
  carry a model-specific suffix.
- `NematicLiquidCrystal.calc_disclination_density_nematic` renamed to `calc_disclination_density`,
  for the same reason (also removes a second, differently-spelled redundant-suffix convention that
  coexisted with the `_nem` one above).
- `NematicLiquidCrystal.conf_active_channel`: `d` parameter renamed to `interface_width`, for
  consistency with the same concept in `BoseEinsteinCondensate.conf_dissipative_frame`.
- `BoseEinsteinCondensate.conf_vortex_remover`: `Area` parameter renamed to `area` (lowercase, for
  consistency with every other parameter name in the codebase; PEP8 also reserves capitalized names
  for classes).
- `BoseEinsteinCondensate.evolve_comoving_dGPE`: `velx` parameter renamed to `vel_x`.
- `BoseEinsteinCondensate.calc_harmonic_potential`: `R_tf` parameter renamed to
  `thomas_fermi_radius`, for consistency with the descriptive-parameter-name convention (see
  `docs/Conventions.md`) — `R_tf` was an ad hoc abbreviation of a bare mathematical symbol rather
  than a spelled-out name. This is the same quantity as `QuantumMechanics.conf_harmonic_potential`'s
  `trapping_strength` (both build `1/thomas_fermi_radius**2 * (r - r_mid)**2`), just parametrized
  differently — deliberately, since interactions give the Thomas-Fermi radius a physical meaning
  `QuantumMechanics` lacks, so the two parameters were kept distinct rather than unified.
- `BaseSystem.calc_defect_current_density`: `psi_0` parameter renamed to `psi0`, for consistency
  with the identical equilibrium-amplitude parameter on `calc_defect_density`,
  `calc_defect_density_singular`, and `calc_delta_function`.
- `BaseSystem.get_sym`, `get_sym_tl`, and `get_anti_sym` renamed to
  `get_component_from_symmetric_tensor`, `get_component_from_symmetric_traceless_tensor`, and
  `get_component_from_antisymmetric_tensor` respectively, spelling out what the abbreviated names
  left implicit (see `docs/ClassNematicLiquidCrystal.md`, `AGENTS.md`, and ISSUES.md, all updated
  to match). `get_anti_sym`'s `omega` parameter was also renamed to `tensor` along the way, for
  consistency with the identical parameter on the other two.
- `BaseSystem`: internal `_check_if_fourier_and_adjust` renamed to `check_if_fourier_and_adjust`
  (dropped the leading underscore — it was the only "private" name in the codebase; the codebase
  does not otherwise use underscore-privacy).
- `comfit.tool.tool_math_functions`: `levi_civita_symbol` renamed to `tool_levi_civita_symbol`, for
  consistency with the `tool_` prefix convention used by every other function in `comfit/tool/`.
- `comfit.tool.tool_plotly_colorbar` (internal helpers): `format_tick_value` and
  `generate_numbers_between` renamed to `tool_format_tick_value` and `tool_generate_numbers_between`.
- `comfit.tool`: `tool_add_spacing_2D`/`tool_add_spacing_3D`, `tool_matplotlib_define_2D_plot_ax`/
  `_3D_plot_ax`, and `tool_plotly_define_2D_plot_ax`/`_3D_plot_ax` (and their files) renamed to
  lowercase `2d`/`3d`, per PEP8's lowercase module/function naming convention (now stated
  explicitly in `docs/Conventions.md`) and for consistency with `comfit/phase_field_crystal/`'s
  existing lowercase `2d`/`3d` file naming.
- `QuantumMechanics.conf_initial_condition_Gaussian` renamed to `conf_initial_condition_gaussian`,
  `BoseEinsteinCondensate.conf_initial_condition_Thomas_Fermi` renamed to
  `conf_initial_condition_thomas_fermi`, and `BaseSystem.calc_Gaussian_filter_f`/`calc_Gaussian`
  renamed to `calc_gaussian_filter_f`/`calc_gaussian` — function and variable names are always
  lowercase in this codebase, with no exception for embedded proper nouns (now stated explicitly
  in `docs/Conventions.md`), matching the convention used by NumPy/SciPy/scikit-learn.
- `PhaseFieldCrystal.evolve_PFC_mechanical_equilibrium`: `Delta_t` parameter renamed to `delta_t`
  (PEP8 gives no exception for a capitalized local/parameter name). Confirmed first that this
  quantity is not literally `self.dt` under another name — it's a distinct, coarser interval that
  the method divides `self.dt` into (`round(Delta_t/self.dt)`) to get a step count — and recorded
  the resulting `dt`-vs-`delta_t` naming rule in `docs/Conventions.md` before renaming.
  `NematicLiquidCrystal.calc_dt_psi`'s `delta_t` parameter was already correct under this rule and
  needed no change.
- `NematicLiquidCrystal.calc_disclination_velocity_field`: `T`, `Omega_R`, `g`, `omega` parameters
  renamed to `tangent_vector`, `rotation_vector`, `g_matrix`, `disclination_density_magnitude`.
  This function implements the disclination velocity law of Schimming & Viñals, "Kinematics and
  dynamics of disclination lines in three-dimensional nematics," Proc. R. Soc. A 479:20230042
  (2023) (arXiv:2212.10620), Eq. (8) — confirmed against the paper before renaming, per AGENTS.md's
  requirement that a physics-informed rename be checked rather than guessed. The new names match
  what the call site and the sibling `calc_disclination_density_decoupled`'s docstring already used
  informally. Also filled in the previously-missing `Parameters` docstring entries for these four
  arguments, and fixed `calc_g_matrix`'s `Returns` docstring (said "The disclination density",
  copy-pasted from a neighboring function; now says "The g matrix"). Recorded the general
  descriptive-parameter-naming rule this implies in `docs/Conventions.md`.
- Plotting functions: the keyword `alpha` is replaced by `opacity`, which did the same in other cases (#57).
  `opacity` now works for `plot_field` in both 2D and 3D, with both plotly and matplotlib, with the default
  values 1 and 0.5 as before. `alpha` raises an error that points to `opacity`. The corresponding argument of
  `plot_surface_matplotlib` is renamed as well.

### Changed (breaking)

- `BaseSystem.get_component_from_antisymmetric_tensor` (see rename above) took its `tensor`
  argument inconsistently depending on `self.dim`: a length-3 array of component fields in 3D, but
  a bare scalar field (no array wrapper at all) in 2D, flagged by a pre-existing `# TODO` on the
  function (see ISSUES.md). Since a 2D antisymmetric tensor has exactly one independent component,
  it now takes a length-1 array in 2D too, consistent with the 3D convention. Updated the one call
  site, `NematicLiquidCrystal.calc_passive_stress_f` (both the 2D and 3D branches build
  `Antisym_QH`), to match. The computed stress values are unchanged — this only changes the storage
  convention of the intermediate argument.
- `PhaseFieldCrystal.psi`/`psi_f` now always carry a leading component axis: `psi[0]` is the
  crystalline density, and `psi[1:]` (added lazily, zero-initialized, the first time
  `evolve_PFC_hydrodynamic` is called) holds the velocity field. Previously `psi` was bare-shaped
  (`ndim == dim`) until hydrodynamic evolution engaged, at which point it silently switched to
  `ndim == dim+1` — every reader of `self.psi`/`self.psi_f` had to branch on
  `hasattr(self, 'bool_has_velocity_field')` or `psi.ndim` to know which shape it currently had
  (fixes #36). Removed the `bool_has_velocity_field` flag and every such branch — `psi[0]`/`psi_f[0]`
  is now unconditionally the density in `evolve_PFC`, `calc_PFC_free_energy_density_and_chemical_potential`,
  `calc_demodulate_PFC`, `calc_orientation_field`, `calc_stress_tensor_microscopic`,
  `calc_stress_divergence_f`, `calc_structure_tensor_f`, and `plot_PFC`. `conf_PFC_from_amplitudes`
  and `conf_create_polycrystal`'s region-based assignments (previously `self.psi[region] = ...`) now
  operate on `self.psi[0]`, since `self.psi` is no longer guaranteed bare-shaped; calling
  `conf_PFC_from_amplitudes` after hydrodynamic evolution has begun now correctly preserves the
  velocity-field components (reset to zero) instead of silently corrupting them into a shape
  mismatch. Updated the `docs/ClassPhaseFieldCrystal.md` example, `COMFIT_USER_GUIDE.md`, and the
  `tutorial/phase_field_crystal_polycrystalline_systems.ipynb` tutorial (which set `pfc.psi`
  directly, bypassing `conf_PFC_from_amplitudes`, and used the now-invalid
  `pfc.psi[inclusion_region] = ...`/raw `scipy.fft.fftn(pfc.psi)` pattern in several cells) to
  match, and added a regression test (`test_phase_field_crystal_2d_triangular_psi_component_axis`)
  covering the shape transition and the reconfigure-after-hydrodynamic case, since neither had any
  test coverage before.
- `QuantumMechanics.psi`/`psi_f` and `BoseEinsteinCondensate.psi`/`psi_f` now always carry a
  leading component axis of size 1 (`psi[0]` is the wavefunction), for consistency with
  `PhaseFieldCrystal.psi` above and `NematicLiquidCrystal.Q` — every field in the codebase now
  follows the same "leading component axis" convention, whether or not the model has more than one
  component. `conf_wavefunction`, `conf_initial_condition_gaussian`, `conf_hydrogen_state`
  (`QuantumMechanics`), and `conf_initial_condition_disordered`, `conf_initial_condition_thomas_fermi`
  (`BoseEinsteinCondensate`) now wrap their result in `np.array([...])`; the latter's boolean-mask
  assignment (`self.psi[V_0 > 1] = 0`) is now done on the bare array before wrapping, since it would
  otherwise mismatch the leading axis (the same class of bug as the `conf_create_polycrystal` fix
  above). `BoseEinsteinCondensate.calc_superfluid_current`, `calc_velocity`,
  `calc_hamiltonian_density`, `calc_force_on_external_potential`, `calc_vortex_density`,
  `calc_vortex_density_singular`, `calc_vortex_velocity_field`, and `calc_vortex_nodes` now
  explicitly read `self.psi[0]`/`self.psi_f[0]` rather than relying on `self.psi`/`self.psi_f`
  broadcasting correctly against derived bare-shaped arrays (which happened to still work today,
  since `calc_defect_density`/`calc_defect_velocity_field` in `base_system_calc.py` are
  shape-agnostic list-of-real-arrays functions — but only as long as every element of the list has
  the same shape; a caller passing one bare and one leading-axis element, as `calc_vortex_nodes`
  would have with an unfixed `dt_psi`, breaks the boolean-mask indexing inside
  `calc_defect_velocity_field`). Fixed two tutorials that fed a leading-axis `dt_psi` (computed as
  `bec.psi - psi_prev`) into `calc_vortex_nodes` for exactly this reason —
  `bose_einstein_condensate_basic_framework.ipynb` and
  `bose_einstein_condensate_comoving_frame_and_defect_tracking.ipynb` now compute `dt_psi` from
  `bec.psi[0]`. Also fixed `quantum_mechanics_harmonic_oscillator.ipynb` and
  `quantum_mechanics_stirring_potential.ipynb`, which set `qm.psi` directly (bypassing
  `conf_initial_condition_gaussian`) to a bare array — wrapped the initial assignment in
  `np.array([...])`; every downstream cell (including the harmonic oscillator tutorial's own
  `a_dag` ladder-operator function) only ever does elementwise arithmetic on `qm.psi`, which
  preserves the leading axis automatically, so no other cell needed changing.
  `QuantumMechanics`/`BoseEinsteinCondensate` never gain more than one component, so
  raw (unrestricted-`axes`) `scipy.fft`/`np.fft` calls elsewhere in both files were left as-is —
  see the note added to `AGENTS.md`. Added regression tests
  (`test_psi_component_axis` in both `tests_quantum_mechanics` and `tests_bose_einstein_condensate`)
  covering the shape and, for BEC, the `dt_psi` case that was actually broken in the tutorials.

### Fixed (numerical results change)

- `NematicLiquidCrystal.calc_passive_stress_f` stored the Ericksen stress as a traceless tensor, which it is
  not, so its last diagonal component (yy in 2D, zz in 3D) was wrong. This changes the passive part of the
  flow, and thereby simulations with `evolve_nematic`. The effect is small at the default activity, but large
  without activity: The highest velocity around a defect pair in 2D was twice what it should be.
- `dx` given alone or only with `xmax` did not match the distance between the grid points when it did not
  divide the length of the axis. `dx` is now adjusted to match, as it already was when both `xmin` and
  `xmax` were given. The same goes for the y- and z-axes.
- The grid was wrong when `dx` was given together with `xlim`, `xmin` and `xmax`, and `BaseSystem` crashed
  when only one of `xmin` and `xmax` was added. `xlim` and `dx` now give the same grid in all cases.
  `xmin` and `xmax` alone no longer crash when the distance between them is not an integer. The same goes
  for the y- and z-axes.
- `BaseSystem.calc_angle_field_vortex_dipole` and `calc_angle_field_vortex_ring` placed the defects twice
  as far from the middle of the grid as the given position, and could distort a ring placed off the middle.
  This affects `conf_insert_vortex_dipole` and `conf_insert_vortex_ring` in `BoseEinsteinCondensate`,
  the dipoles in `NematicLiquidCrystal`, and `calc_amplitudes_with_dislocation_dipole` and
  `calc_amplitudes_with_dislocation_ring` in `PhaseFieldCrystal`. Positions in the middle are unaffected.
- `BaseSystem.calc_defect_velocity_field` returned twice the true defect velocity in 2D (3D was
  correct). This affects the `velocity` of nodes from `BoseEinsteinCondensate.calc_vortex_nodes` and
  `NematicLiquidCrystal.calc_disclination_nodes` in 2D. Verified against a rigidly translated field.
- `NematicLiquidCrystal.calc_disclination_velocity_field` returned velocities too large by a factor
  `pi*S0**2` in 3D, since it divided by the normalized disclination density where the velocity law
  uses the unnormalized tensor. Verified against a rigidly translated `Q`.
- `BoseEinsteinCondensate.calc_force_on_external_potential` transformed the potential with `ifftn`
  instead of `fftn`, giving a force from a mirrored potential, too small by the number of grid points.
- `BaseSystem.calc_evolution_integrating_factors_ETD4RK` lost precision to cancellation for small
  `omega_f*dt` (up to 100 % relative error in the factors near `omega_f*dt = 1e-5`), so the ETD4RK
  error grew again when `dt` was reduced. The factors are now evaluated from their power series for
  `abs(omega_f)*dt < 0.5`; the default of `tol` changed accordingly. ETD2RK is unchanged.
- `BaseSystem.calc_defect_current_density` divided by `psi0*pi` instead of `psi0**2*pi`, so it did not
  equal `calc_defect_density` times the defect velocity unless `psi0 = 1`. The default `psi0` is now 1;
  the previous default 0 divided by zero.
- `BaseSystem.calc_defect_density_singular` was a factor `pi` too small: it used the determinant field
  already divided by `pi`, although `calc_delta_function` is itself normalized.
  `calc_delta_function` now also works in 3D (it returned `None`).
- `BoseEinsteinCondensate.calc_vortex_density_singular` returned the same as `calc_vortex_density`. It
  now uses `calc_defect_density_singular`, with 1 as the equilibrium value of `abs(psi)`.
- `PhaseFieldCrystal.conf_apply_distortion` set `xmax`, `ymax` and `zmax` to the last grid point in 2D
  and 3D, one grid spacing short of the period. They are now `xmin + size_x` and so on, as in
  `BaseSystem`. This affects every 2D and 3D PFC object, since the constructor strains the crystal to
  equilibrium. Features placed at fractions of `xmax` shift slightly. (#62)
- `PhaseFieldCrystal.conf_apply_distortion` did not update `xmid`, `ymid`, `zmid`, `rmid`, `rmin`,
  `rmax`, `size_min` and `size_max`. Defect positions are computed relative to the midpoint, so
  `calc_dislocation_nodes` returned displaced positions in a strained crystal (about ten grid points
  at 10 % strain in a 30 by 18 triangular crystal). Default positions, which use `rmid`, were off too.
  The constructor's own equilibrium strain gave a smaller error in 2D and 3D, up to 0.8 grid spacings
  for fcc. `calc_dislocation_nodes` still raises an exception for shear-distorted crystals. (#45)
- `PhaseFieldCrystal.conf_apply_distortion` did not update `dV` in 1D, so `calc_integrate_field` and
  `calc_free_energy` were off by a factor `1/(1+distortion)` in a strained 1D crystal.
  `conf_strain_to_equilibrium`, which compares free energy per volume, now finds the equilibrium in 1D.
- `PhaseFieldCrystal.calc_PFC_free_energy_density_and_chemical_potential` multiplied the gradient term
  of the chemical potential by `psi` once too often. It now equals the functional derivative of the
  free energy. Nothing else in the package uses the chemical potential.
- The expression for the elastic constant `gamma` of the fcc crystal was a factor 2 too small, in
  `el_gamma_proto`, in the value `calc_strained_amplitudes` prints for comparison, and in the docs. It
  is `64/81*(2*B**2 - A**2)`. `el_gamma` of an ordinary fcc object is computed numerically and is
  unchanged.

### Fixed

- `plot_subplots` crashed if `plot_lib='matplotlib'` was given in the call.
- In 3D, `plot_field` with matplotlib, and `plot_complex_field` with `plot_method='phase_angle'` in both
  libraries, crashed if the field or phase was constant except for rounding errors.
- `plot_nodes` with matplotlib and without `ax` cleared the current figure, or the one given by `fig`. Now it
  makes a new figure, or adds new axes to the given one, like the other plotting functions.
- With matplotlib, giving `ax` without `fig` made an extra, empty figure and returned it. Now the figure that
  the axes belong to is used and returned.
- `conf_create_polycrystal('circular')` crashed in 3D. It now creates a cylinder along the z-axis, as the
  documentation says. In 1D, the error message says that the type is not valid.
- `NematicLiquidCrystal.plot_field_velocity_and_director` crashed with plotly, and with `plot_lib` given only
  in the call. With plotly it now returns `(fig, ax)` like the other plots, and works in subplots. With
  matplotlib it no longer clears the current figure, and the streamlines and the director are scaled with
  `a0` like the field. The keyword `spacing` sets the distance between the line segments in both libraries.
- `QuantumMechanics.calc_hydrogen_state` and `conf_hydrogen_state` crashed with SciPy 1.17 and newer, where
  `sph_harm` is removed. They now use `sph_harm_y` where it exists.
- `BoseEinsteinCondensate.conf_external_potential` with `additive=True` ended in infinite recursion when
  the potential was used. The new potential is now added to the existing one.
- `plot_nodes` in 3D with plotly showed neither the nodes nor their vectors, since the arrows had size
  zero, and did not include the Burgers vectors at all. The nodes are now shown as black points, with
  arrows for the tangent vectors (blue), velocities (green), Burgers vectors (red) and rotation vectors
  (black), in the same colors as with matplotlib.
- `plot_nodes` in 3D with matplotlib did not divide the positions by `a0`, as the axes do, so that the nodes
  of a `PhaseFieldCrystal` were drawn outside the plot.
- `PhaseFieldCrystal.calc_amplitudes_with_dislocation` always crashed, and
  `calc_amplitudes_with_dislocation_ring` crashed when `eta` or a numpy array as `position` was given, so
  that several rings could not be inserted. These two and `calc_amplitudes_with_dislocation_dipole` now
  return a new array instead of changing the given `eta`.
- `plot_complex_field_in_plane` and `plot_angle_field_in_plane` with matplotlib used the `viridis` colormap
  instead of the cyclic `angle` colormap, so that the angles -π and π had different colors.
- With matplotlib, plotting in 3D axes that already had a plot removed the first plot. The plots are now drawn
  on top of each other, as in 2D and with plotly. Use `ax.clear()` to start again in the same axes.
- `plot_vector_field` with matplotlib drew far too long arrows for vector fields with three components in 2D
  systems. The arrows now have the right direction and proportions, and `zlim` can be set.
- `plot_vector_field` with matplotlib drew too long arrows with too wide heads for vector fields with three
  components in 1D systems with 40 or more grid points.
- `plot_vector_field` and `plot_vector_field_in_plane` with plotly gave arrows in 3D systems wrong colors
  when the system was not cubic, and colors that did not match the color bar when the shortest arrow was not
  zero. Such systems are now also drawn with their true proportions rather than as a cube, and the hover text
  gives the actual components.
- `plot_vector_field` with plotly drew nearly invisible arrows for vector fields with three components in 2D
  systems. The arrows now show the direction and the colors the length, also in systems that are not square,
  the hover text gives the actual components, and `zlim` can be set.
- `plot_vector_field` with plotly drew vector fields with two or three components in 1D systems as
  overlapping spikes or nearly invisible dots. The arrows now show the direction and the colors the length,
  and the hover text gives the actual components. (#50)
- `PhaseFieldCrystal.calc_dislocation_nodes` works for sheared crystals, in 2D and 3D, when the shear was
  applied with `update_q_and_a_vectors=True`. Without it, an error explains what is needed. (#45)
- `PhaseFieldCrystal.calc_demodulate_PFC` and `calc_PFC_from_amplitudes` use the actual positions in a sheared
  crystal whose `q` follows the shear. Before, both were wrong there.
- `PhaseFieldCrystal.conf_apply_distortion` keeps the positions `X`, `Y` and `Z` correct when a sheared crystal
  is distorted again. Before, the earlier shear was forgotten.
- `PhaseFieldCrystal.conf_apply_distortion` gave wrong wave vectors, and thereby wrong derivatives, for
  distortions that are not symmetric, such as simple shear. With `update_q_and_a_vectors=True`, `q` was
  wrong in the same way. Symmetric distortions, which the elastic constants use, are not affected.
- `plot_vector_field_in_plane` with plotly showed no visible arrows, because several arrows were placed
  at the same position. Arrows closer than half a grid spacing are now merged, also with matplotlib.
- `plot_vector_field_in_plane` drew the arrows in the wrong place. `position` and `normal_vector` were
  swapped, so a given plane was not the one that was plotted. With plotly, the x and y coordinates were
  also used as y and z.
- Vector and complex fields with some `nan` values can be plotted (#60). They either crashed
  `plot_vector_field` and `plot_complex_field`, or made the whole plot blank. Arrows and points with
  `nan` values are now left out, also in the `_in_plane` versions. `plot_complex_field` with matplotlib
  no longer crashes for a field that is zero everywhere.
- `type_of_evolution` could not be passed to the 2D and 3D `PhaseFieldCrystal` constructors: they
  raised `TypeError: got multiple values for keyword argument 'type_of_evolution'`.
- `plot_field_velocity_and_director` with matplotlib raised `NameError` for the colormaps
  `bluewhitered` and `sunburst`. It now uses `tool_colormap`, like the other plot functions.
- Removed two leftover debug `print` calls from `NematicLiquidCrystal.calc_disclination_nodes`, and
  a `SyntaxWarning` (invalid escape sequence) raised by `tool_math_functions.py` on import.
- `NematicLiquidCrystal.calc_active_force_f` and 17 other call sites across
  `nematic_liquid_crystal.py` (plus one in `BoseEinsteinCondensate.calc_kinetic_energy`) passed a
  generator expression to `np.sum(...)`. Recent NumPy raises `TypeError: Calling np.sum(generator)
  is deprecated` instead of the old (undocumented) behavior of silently falling back to Python's
  builtin `sum()` — which is what these calls actually relied on, since `np.sum(generator)` never
  summed over all axes as the array form would. Replaced with the builtin `sum(...)` directly,
  preserving the original (elementwise-add-the-yielded-arrays) behavior explicitly. This was
  blocking the entire `tests_nematic_liquid_crystal` suite on current NumPy.
- `setup.py`: `kaleido==0.2.1` pinned against an unpinned `plotly` broke on any environment that
  resolved a current `plotly` (7.0 dropped support for Kaleido below v1.0.0 — see
  [plotly.py changelog](https://github.com/plotly/plotly.py)), causing every `plot_save`
  (`fig.write_image`) call to fail with `RuntimeError: Image export requires the Kaleido package,
  v1.0.0 or greater`. Bumped to `kaleido>=1.0.0`, `plotly>=6.1.1`. Kaleido v1 requires a system
  Chrome install rather than bundling one; `.github/workflows/tests_plot.yml` now fetches a
  compatible build via `plotly.io.get_chrome()` before running the plot test suite.
- `BaseSystem.calc_k2()`'s new cache (see `### Performance` below) was never invalidated, but
  `self.k` is not actually fixed for a system's lifetime: `PhaseFieldCrystal.conf_apply_distortion`
  mutates it in place to strain the lattice. Once `calc_k2()` had been called on an instance, every
  later call — including on a `copy.deepcopy` made after distortion, since the stale attribute
  copies along with everything else — kept silently returning the pre-distortion k². This broke
  `conf_strain_to_equilibrium`'s free-energy search (every PFC type converged to a near-zero
  "equilibrium" strain, with the numerically-differentiated elastic constants all coming out as
  `0.00000`) and destabilized `evolve_PFC_mechanical_equilibrium`, which relies on `calc_k2()` for
  the elastic Green's function used to advect the field toward equilibrium (fed through enough
  iterations, this surfaced as a `psi**3` overflow and crashed the dislocation-annihilation test).
  Fixed by invalidating `_k2_cache` at the top of `conf_apply_distortion`, before any of its `self.k`
  mutations.
- `PhaseFieldCrystal.calc_PFC_free_energy_density_and_chemical_potential` defaulted to
  `self.psi`/`self.psi_f` rather than `self.psi[0]`/`self.psi_f[0]`. Since `self.psi` already
  carried a leading component axis once hydrodynamic evolution had engaged (before this pass, via
  the now-removed `bool_has_velocity_field` lazy wrap), `calc_free_energy()` called after
  `evolve_PFC_hydrodynamic` computed the free energy density over the velocity components too, not
  just the crystal density. Found while auditing every `self.psi`/`self.psi_f` use for the
  leading-component-axis change above.
- `BaseSystem.calc_advect_field` called raw `scipy.fft.fftn`/`ifftn` with no `axes` restriction,
  unlike `self.fft`/`.ifft` (which restrict to the trailing `self.dim` axes specifically so a field
  can carry leading component axes — see `AGENTS.md`). Harmless while its only caller
  (`PhaseFieldCrystal.conf_advect_PFC`) always passed a bare-shaped field, but would silently
  corrupt a field carrying a leading component axis (mixing information across components in
  Fourier space) — a real risk now that `PhaseFieldCrystal.psi` always carries one. Switched to
  `self.fft`/`.ifft`, consistent with the rest of the codebase, which also gets it `self.workers`
  threading as a side effect.
- `BaseSystemPlot.plot_prepare` computed real-field colorbar limits with plain `np.min`/`np.max`,
  which propagate `NaN` rather than ignore it. Plotting any real field containing `NaN` (e.g. a
  masked/undefined region, or a diverged simulation) passed `NaN` through as `vmin`/`vmax` into
  `tool_generate_numbers_between`, whose `cmin > cmax` guard never triggers on `NaN` (all `NaN`
  comparisons are `False`) — execution fell through every `number_of_steps` branch (also all `False`
  against `NaN`) and crashed with `UnboundLocalError` instead of producing a plot. Switched to
  `np.nanmin`/`np.nanmax` so a field with some `NaN` entries still gets a valid colorbar range from
  the rest, and added an explicit `NaN` check to `tool_generate_numbers_between` that raises a clear
  `ValueError` for the genuinely-unplottable case (a field that is entirely `NaN`). (#60)

### Added

- Type hints for all the functions. Hints that did not match the values in use are corrected (#42).
- `strain_to_equilibrium` keyword for the 2D and 3D `PhaseFieldCrystal` constructors. The default,
  `True`, strains the crystal to equilibrium as before. With `False`, the crystal keeps `|q| = 1` with
  the proto amplitudes and elastic constants.
- `BaseSystem` (and every model class, via `**kwargs`): new `workers` keyword, stored as
  `self.workers`, controlling the number of threads `scipy.fft` uses for `self.fft`/`.ifft` and the
  evolve loops. Defaults to `-1` (all available cores) — see `### Performance` below. Documented in
  `docs/ClassBaseSystem.md`'s keyword table.

### Performance

- `BaseSystem.calc_k2()` recomputed the squared-wavenumber grid from scratch on every call. Several
  systems' per-timestep nonlinear evolution functions
  (`PhaseFieldCrystal.calc_nonlinear_evolution_function_conserved_f`/`_unconserved_f`,
  `BoseEinsteinCondensate.calc_nonlinear_evolution_term_comoving_f`) call it on every Runge-Kutta
  stage of every step, even though `self.k` (and hence its square) is fixed for the lifetime of a
  system. Cached the result; still returns a copy on each call, since some callers (e.g.
  `NematicLiquidCrystal.conf_initial_condition_ordered`'s `k2_press`) mutate the returned array in
  place.
- `BaseSystem.fft`/`.ifft` ran `scipy.fft` single-threaded (its default, `workers=1`). Both now pass
  the new `self.workers` (default `-1`, i.e. all available cores), and
  `evolve_ETD2RK_loop`/`evolve_ETD4RK_loop` are wrapped in `scipy.fft.set_workers(self.workers)` so
  nonlinear evolution functions that call `scipy.fft` directly rather than going through
  `self.fft`/`.ifft` (as in `BoseEinsteinCondensate` and `NematicLiquidCrystal`) are threaded too.
  No numerical/behavioral change at the default.

### CI

- The documentation (`ci.yml`) is deployed by one run at a time. Runs started close together could
  push to `gh-pages` at the same time, and one of them then failed.
- Added `workflow_dispatch` to all `tests_*.yml` workflows, so any of them can be run manually
  (Actions tab, or `gh workflow run`) regardless of their path filters — useful for changes in
  `comfit/core/` that can affect every model but only auto-trigger `tests_core.yml`.

### Documentation

- Moved the section on stochastic noise from `docs/ClassBaseSystem.md` to
  [#59](https://github.com/vidarsko/ComFiT/issues/59), since the package has no solver for it.
- The nematic liquid crystal page explains the tensor notation, such as $Q^2$ and $\text{Tr}(Q^2)$, and uses it
  throughout (#33). The formulas for the free energy, the $C$ term, the lower limit of `B` in 3D, the active
  channel and the $Q$ tensor of an initial state are corrected, and so are the names of two functions.
- The 2D active nematic tutorial is rewritten (#41): Every exercise now has a solution right after it, the
  animation included. The velocity of the defects is found from a single time step. Before, ten steps were
  used, which gave far too low velocities.
- The hydrogen atom tutorial uses 100 points along each axis when the wave function evolves in the potential
  `-1/r`. With the default 101, one point was at the nucleus, and the wave function became `nan`.
- `docs/ClassPhaseFieldCrystal.md`: the section on dislocation dipoles and loops now explains how
  dislocations are inserted, what `dislocation_type` means and how a ring is oriented, with an example
  with two rings (#37). The docstrings are updated accordingly.
- `docs/Plotting.md`: the keywords `plot_lib`, `axis_equal`, `size`, `number_of_layers`, `layer_values`,
  `plot_method` and `phase_blob_threshold` are added to the table, `Z`, which does not exist, is removed, and
  the use of `opacity` is described. The docstrings of the plotting functions now link to this page.
- All the code examples in `docs/Plotting.md` now run as written. The matplotlib examples lacked
  `plot_lib='matplotlib'` and `fig=fig`, some plotly examples lacked the import of numpy, and the keywords
  `hold` and `figsize`, which do not exist, are removed. The description of what happens to existing plots
  now follows the code.
- Regenerated the demo figures of `plot_vector_field_in_plane`. The matplotlib figures showed the wrong
  plane, and the interactive figure was empty.
- The LLM preprompt on the documentation landing page is now included from the library overview in
  `AGENTS.md`, so there is one text to maintain. `COMFIT_USER_GUIDE.md`, which held a separate copy,
  is removed, and its examples are moved to `AGENTS.md`.
- Corrected references to functions that do not exist (`calc_wavenum`, `evolve_PFC_unconserved`,
  `calc_chemical_potential_linear_part_f`) and the description of how the PFC elastic constants are
  computed. The docs now say that the fcc constants differ from the analytical expressions.
- The docstrings of the PFC stress functions and `docs/ClassPhaseFieldCrystal.md` now say that the
  stress is `h_ij`, the response at constant macroscopic density, and how it relates to the full
  stress of a mass-conserving deformation.
- Large documentation cleanup pass: docstring style/consistency fixes across the codebase, several
  stale/incorrect docstrings corrected to match actual behavior, typo fixes, and removal of an
  orphaned scratch file (`docs/compiled_document.md`). No behavioral changes.
- Follow-up dedicated sweeps deferred from the pass above (see former ISSUES.md entries): a
  package-wide spell-check across every docstring and `docs/*.md` page (more typos found and
  fixed), and a full markdownlint compliance pass across `docs/*.md` (missing image alt text,
  malformed/inconsistent tables, indented code blocks converted to fenced, a duplicate heading, a
  missing top-level heading, and false-positive footnote-reference warnings resolved). Added
  `.markdownlint.json` disabling `MD013` (line-length — doesn't fit this project's prose/math/table
  style) and `MD033` (inline HTML — needed for the card-grid templates in `docs/Templates.md` and
  `docs/index.md`) project-wide, and fixing `MD046` (code-block style) to `fenced`. No behavioral
  changes.
- Rewrote the LLM preprompt on the documentation landing page (`docs/index.md`): fixed stale/
  incorrect API references and a bug in the example code, and reorganized it into clearer
  sections. No behavioral changes.
- `docs/Plotting.md`: every plotting-function example (`plot_field`, `plot_field_in_plane`,
  `plot_complex_field`, `plot_complex_field_in_plane`, `plot_angle_field`,
  `plot_angle_field_in_plane`, `plot_vector_field`, `plot_vector_field_in_plane`) now has a
  `matplotlib`/`plotly` tab pair, with the `plotly` tab embedding a live, interactive version of
  the plot (generated via `docs/img/generate_plotly_html_demos.py`) instead of a static
  screenshot. No behavioral changes.

### Structural

- `comfit/tool/tool_plotly_colorbar.py` bundled three distinct functions
  (`tool_plotly_colorbar`, `tool_format_tick_value`, `tool_generate_numbers_between`) in one file,
  unlike the one-function-per-file pattern used everywhere else in `comfit/tool/`. Split into
  `tool_plotly_colorbar.py`, `tool_format_tick_value.py`, and `tool_generate_numbers_between.py`.
  `tool_format_tick_value` and `tool_generate_numbers_between` are now exported directly from
  `comfit.tool` (previously reachable only via `comfit.tool.tool_plotly_colorbar`);
  `tool_plotly_colorbar`'s own import path and behavior are unchanged. Also dropped an unused
  `tool_colormap` import from `tool_plotly_colorbar.py`.

### Reviewed (no change)

- `comfit/plot/plot_vector_field_in_plane_both_plot_libs.py` was flagged as the only file in
  `comfit/plot/` combining both backends in one file instead of following the
  `plot_X_matplotlib.py` / `plot_X_plotly.py` per-backend file-pair pattern. Confirmed with the
  maintainer this was intentional: unlike the other pairs, most of this function's body (marching
  cubes, interpolation, vector scaling) is backend-agnostic setup shared by both backends, with only
  the final rendering calls differing — splitting it would duplicate that shared code across two
  files rather than clean anything up. Left as-is.

- `comfit/nematic_liquid_crystal/plot_field_velocity_and_director_matplotlib.py` and `_plotly.py`
  were flagged as the only backend-split `plot_*` files living outside `comfit/plot/`. Confirmed
  with the maintainer this is intentional: `comfit/plot/` holds generic plotting primitives backing
  `BaseSystem`'s generic `plot_*` methods, while `plot_field_velocity_and_director` is a composite
  visualization specific to nematic physics (overlaying a scalar field, a velocity streamplot, and
  a headless director quiver plotted for the ±n symmetry) that isn't meaningful for other models.
  It is correctly defined only on `NematicLiquidCrystal`, not `BaseSystem`. Left as-is.

## [1.9.6] - 2025-04-24
- Added `calc_coarse_grain` method to the BaseSystem class.

## [1.9.5] - 2025-04-16
- Bug fix for tool_configure_axis function.

## [1.9.4] - 2025-04-16
- Removed the need to pass both `ax` and `fig` to plot functions.

## [1.9.3] - 2025-04-16
- Changed definition of `xlim`. It is now the limit of the x-axis, not the size `xmax` of the domain. See comfitlib.com for more details.
- Added shadows to 3D complex plots with plotly.
- Changed default plotting setting for fourier space from 2pi/a0 to 1/a0. 
- Bug fixes.

## [1.9.2] - 2025-03-25
- Fixed bug related to trying to plot a constant field.

## [1.9.1] - 2025-03-24
- Bug fix: setting ylim with plotly now works for 2D plots. 
- Added `width` and `height` parameters to plot_save-function.
- Added phase angle plot to `plotly` library.
- Changing the requirements to work with numpy>=2.2.4

## [1.9.0] - 2025-03-18
- Added the option to pass `fourier=True` to the plot functions to plot a field that is in Fourier space.

## [1.8.7] - 2025-03-13
- Changed default colormap to 'angle' for plot_complex_field_in_plane function.

## [1.8.6] - 2025-03-13
- Fixed bug in plot_save-function.

## [1.8.5] - 2025-03-11
- Added 'opacity' to 3D plot field functions.

## [1.8.4] - 2025-03-03
- Changed plotting convention cfi.plot_save(n,fig) -> cfi.plot_save(fig,n)

## [1.8.3] - 2025-02-28
- Changed calculation of integrating factors in base system class remove division by zero errors.

## [1.8.2] - 2025-02-21
- Fixed plotly colorbar placement.

## [1.8.1] - 2025-02-21
- Plotly now returns a fig, ax object, like the matplotlib functions.

## [1.8.0] - 2025-02-04
- Created more seamless transition between plotly and matplotlib. 

## [1.7.0] - 2025-01-08
- Changed default plotting library to plotly
- Changes to PFC class

## [1.6.2] - 2024-09-07
- Bug fixes for plotly vector plots.

## [1.6.1] - 2024-09-05
- Added more plotly features for alternative plotting.

## [1.6.0] - 2024-06-30
- Added plotly feature integration for alternative plotting (under development).
- Added polycrystalline methods for the PFC models.

## [1.5.0] - 2024-05-30
- Finalized version of software after JOSS software review. 

## [1.4.2] - 2024-03-18
- Bug fixes and stability improvements.

## [1.4.1] - 2024-03-15
- Fixed error in plot_complex_field function.

## [1.4.0] - 2024-03-15
- Completed writing all the plot functions. 
- Added stress tensor calculations for all the PFC models.
- Completed much of the documentation.

## [1.3.1] - 2024-02-24
- Added stress divergence calculation method to all PFC models.

## [1.3.0] - 2024-02-24
- All mayavi functionality removed and placed in optional extension (ComFiT-mayavi)

## [1.2.2] - 2024-02-24
- Relaxed vtk requirement

## [1.2.1] - 2024-02-24
- Made a wheel for the distribution

## [1.2.0] - 2024-02-24
- Bug fixes and stability improvements.
- Included the Mayavi package for 3D plotting.

## [1.1.0] - 2023-12-07
### Fixed
- Many bug fixes and stability improvements, in particular for the BoseEinsteinCondensate class.

## [1.0.0] - 2023-11-22
- Initial release of the package.
- Containing most functions, but lacking in stability.