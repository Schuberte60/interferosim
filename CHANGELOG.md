<!-- CHANGELOG.md -- Interferosim change log -->
# Changelog

All versions use three-part numbers (major.minor.patch); every release is
strictly higher than the previous one.

## [Unreleased]

## [1.1.0] — 2026-12-26

Release for the project submission of the course "Open Source Software
Development for Astronomy" (University of Vienna, winter semester 2026). It
collects the changes since 1.0.3 (versions 1.0.4 to 1.0.9, listed below):
tests with coverage, doctests and Hypothesis; test certificates; notebook
runs with nbval; FITS input/output; Ruff formatting and linting; type hints
checked with ty; pre-PR routine, GitHub Actions CI and the documentation on
GitHub Pages.

### Added
- `CONTRIBUTING.md` (version 1.1.0): reporting issues, development
  environment, conventions, pre-PR checks, pull requests, licence of
  contributions. README sections "Contributing" and "Citation".
- Pre-PR routine and continuous integration (version 1.0.9):
  `scripts/pre_pr_check.sh` and `scripts/pre_pr_check.ps1` (format, lint
  with fixes, type check, tests with doctests and coverage, notebooks,
  documentation build). GitHub Actions: `.github/workflows/ci.yml` runs on
  every pull request to `main` -- job "Code quality" (ruff format --check,
  ruff check, ty, nbval, Sphinx with -W) and "Tests" on Python 3.11/3.12/
  3.13 x Linux/macOS/Windows; `.github/workflows/docs.yml` publishes the
  Sphinx documentation on GitHub Pages after every merge into `main`.
  `.python-version` (3.13) as the default development Python. README
  section "Pre-PR checks", Sphinx `installation.rst` 1.0.9.

### Changed
- Repository (version 1.1.0): moved from `eschubi/interferosim` to
  `Schuberte60/interferosim` (23 Nov 2026, full history); links in the
  README, Sphinx and LaTeX documentation updated. `CITATION.cff`:
  version 1.1.0, new repository, documentation URL. LaTeX documentation
  1.0.8, chapter "Requirements" 0.5.0 (N-12 to N-16).
- Type hints (version 1.0.8): all 306 functions and methods of
  `src/interferosim` have annotated parameters and return values (before:
  211). `ty check src` reports no diagnostics (ty is in the dependency group
  `dev`). Quantities that accept a float or an array use the internal alias
  `interferosim._typing.FloatArray`; names needed only in annotations are
  imported under `TYPE_CHECKING`. `measure_visibilities` and
  `FXCorrelator`: the stream blocks are typed as `dict[str, IQBlock]`.
- Code quality (version 1.0.7): Ruff formats and lints the whole repository
  (`uv run ruff format`, `uv run ruff check`, default rules; configuration
  in `[tool.ruff]`; Ruff is in the dependency group `dev`). All files are
  formatted; lint fixes are behaviour-neutral (import order, modern
  annotations `X | None`, `list[...]`, `__all__` sorted, unused imports and
  variables). `tools/testzertifikat.py` is excluded because it is shared
  unchanged with AAS7. RUF046 is ignored: `int(round(...))` stays because
  `round()` of a NumPy scalar does not return an `int` on every supported
  NumPy version. `regrid_to_lsr`: return type `VisData` now imported for
  type checking. Tests: 164 passed; all 15 notebooks run (nbval).

### Added
- `FieldCenter.radec_deg()` (1.0.8): RA/Dec of the field centre as floats;
  `ValueError` if they are not set (used by the simulators).

### Fixed
- `interferosim.io` docstring: module list as a definition list (Sphinx
  reported a docutils error).
- Clearer errors (1.0.8): `gha_deg` without `unix_time_s` and `lha_deg`,
  and `reference_image` with `antenna` but without `freq_hz` now raise a
  `ValueError` with a message instead of a `TypeError` deep inside.
  Tests: 3 new.
- Notebook `01_sky_models.ipynb`: the table header used an f-string with
  backslashes and nested quotes, which needs Python 3.12; the package
  supports Python 3.11 (found by Ruff).

### Added
- FITS input/output (version 1.0.6, requirement F-DAT-2):
  `interferosim.io.write_visibility` / `read_visibility` and
  `VisData.to_fits` / `VisData.from_fits`. Format of `aas6sim` 1.3.1
  (`visibility.py`, table `VISIBILITY`, `SIMULATD`); a file with one channel
  and one baseline is read by `aas6sim` unchanged. Extensions: channel
  vectors plus table `FREQUENCY`, baseline names `NBASELIN`/`BLNAMnnn` and
  column `BASELIDX`. `interferosim.io.headers`: port of `aas6sim.headers`
  (`ORIGIN = "interferosim <version>"`). Tests: `tests/test_io.py`
  (10 tests, one skipped without `aas6sim`) with the fixture
  `tests/data/aas6sim_1.3.1_visibility.fits` written by aas6sim 1.3.1;
  2 doctests. `save_npz`/`load_npz` stay. Documentation: "Data Formats"
  0.5.0, "Requirements" 0.4.2, "Tests and Validation" 0.6.1, LaTeX
  documentation 1.0.7; README, Sphinx.
- Notebook runs with nbval (requirement N-4): `pytest --nbval-lax
  --current-env notebooks` runs all 15 notebooks (132 code cells, about two
  minutes; outputs are not compared). Separate from the plain `pytest` call.
  Documentation: "Tests and Validation" 0.6.0 (section "Notebook runs"),
  "Requirements" 0.4.1, LaTeX documentation 1.0.6; README, Sphinx
  `installation.rst` 1.0.3.
- Test certificate (version 1.0.5): `tools/testzertifikat.py` 1.1.0, taken
  over from AAS7 (Python standard library only, usable in any project).
  New in 1.1.0: `--sprache de|en` (German default, output identical to
  1.0.0; Interferosim uses English) and the newest JUnit XML
  `logs/tests/*.xml` as default test log when there is no AAS7 JSON log.
  Certificates go to `certificates/<TC_...>/` (HTML, TeX/PDF, JSON, copy
  of the log) with the history in `certificates/verlauf.csv`;
  `logs/` is ignored by git. Tests: `tests/test_certificate.py` (10 tests).
  Documentation: chapter "Tests and Validation" 0.5.0, "Repository
  Structure" 0.3.0, LaTeX documentation 1.0.4; README.
- Test requirements of the course (version 1.0.4):
  - line coverage with `pytest-cov`: settings `[tool.coverage.*]` in
    `pyproject.toml`, `fail_under = 75`; `pytest --cov` reports 91 %;
  - executable examples (doctests) in the docstrings of `constants`,
    `sky.spectra`, `sky.components`, `observation.geometry`,
    `instrument.sensitivity` and `signal.baseband` (13 doctests); every
    `pytest` call runs them (`--doctest-modules`, `testpaths` includes
    `src/interferosim`);
  - property-based tests with Hypothesis, `tests/test_properties.py`
    (11 tests: velocity round trip, Hermitian visibilities, |V| <= S,
    JSON round trip, orthonormal sky basis, linear uvw, quantisation,
    Van Vleck, image rejection, coherence factor);
  - `pytest-cov` and `hypothesis` in the extra and dependency group
    `test`; `uv.lock` updated.
- LaTeX documentation 1.0.3, chapter "Tests and Validation" 0.4.0:
  sections on coverage, doctests, property-based tests and the
  representative test for the presentation
  (`test_visibility_simulator_agrees_with_iq_simulation`); requirements
  N-9 to N-11 (`requirements.tex` 0.3.0); Sphinx `installation.rst` 1.0.2.
- Sphinx documentation: chapter "Introduction and workflow"
  (`docs/sphinx/introduction.rst`), first chapter of the user guide. It
  describes the simulation branch (Sim-Measure), the measurement branch
  (SDR-Measure), the common IQ interface, the common processing and the
  analytic shortcut, with a table of the matching notebooks.
- `docs/images/workflow.tex` (TikZ) with `workflow.pdf` / `workflow.png`:
  workflow figure for the new chapter, drawn after the hand sketch; also
  shown as overview on the start page (`docs/sphinx/index.rst`).

### Changed
- README, "Quick start": expected output of `interferosim-sky` and a
  first result in Python (visibility of Cygnus A over the baseline, SEFD of
  a 3 m dish with the B210) with expected output and an explanation.
- LaTeX documentation 1.0.5, chapter "Requirements" (`requirements.tex`
  0.4.0): status of all requirements brought up to date with the code
  (most functional requirements were still marked "open"); new status
  "partly" (F-OBS-4, F-UI-1); new section "Open points" (F-OBS-4, F-DAT-2,
  F-UI-1, N-3, N-4).
- Licence: the documentation (`docs/`), the own figures and the text cells
  of the notebooks are released under CC BY 4.0 (new file `LICENSE-docs`);
  the code stays under the MIT License (`LICENSE`). Updated: README,
  `CITATION.cff` (both licences), Sphinx `conf.py` 1.0.1, LaTeX chapter
  "Licence" (`licence.tex` 0.4.0, overview table) and "Version Control"
  (0.1.4); LaTeX documentation 1.0.2.
- LaTeX documentation 1.0.1, chapter "Tests and Validation"
  (`docs/texte/40_qa/tests.tex` 0.3.1): table of all eight test modules
  (was two), further calls (`-k`, `--collect-only`, `uv run pytest`);
  the table is a `longtable`.
- Sphinx start page: status paragraph brought up to date (observation,
  signal/FX correlator, imaging, deconvolution and all notebooks are
  available; open: `io` and `widgets`).
- README, chapter "Notebooks": new section "Workflow" with the workflow
  figure and a table of the notebooks per workflow step.

### Fixed
- LaTeX documentation: overfull lines removed. `interferosim.tex` 0.2.5
  allows line breaks in `\texttt` after `\_`, `/`, `.` and
  `\textbackslash` and sets `\emergencystretch`; tables wider than the
  text use `tabularx` (environment, repository, data formats, API
  documentation, sky models, antennas, array); the notebook table is a
  `longtable` (was higher than the page); the UML package diagram is
  scaled to the text width.
- README, table "Processing chain": the correlator is in
  `interferosim.signal`, not in `interferosim.observation`; row for the SDR
  signal simulation and FX correlator (`interferosim.signal`) added, the
  observation row lists transit, Sun and spectral lines.
- Sphinx chapter "The radio interferometer", table "Processing chain of
  Interferosim": same correction (FX correlator in `interferosim.signal`);
  the outdated notes "correlator in preparation" and "deconvolution in
  preparation" removed.

## [1.0.3] — 2026-11-09

### Fixed
- Live demo 0.2.1: `besselJ1()` used the wrong sign for the first sine
  correction of the asymptotic branch (x > 25): J1 ~ sqrt(2/(pi x))
  [cos w - 3/(8x) sin w]. The error of J1 drops from 4·10⁻³ to 2·10⁻⁵;
  far sidelobes of the primary beam (now within 4·10⁻⁸ of
  `ParabolicDish.beam()` over ±60°) and the visibility of large sources
  are correct again.

## [1.0.2] — 2026-11-09

### Changed
- LaTeX documentation 1.0.0: chapter "Licence" written out (MIT License),
  section "Live Demo" in the chapter "Interactive Notebooks", repository
  structure with `signal/`, `demo/` and the API documentation; requirement
  N-7 done.
- `docs/images/array_geometry.tex`: the original of the redrawn standard
  figure cannot be traced; the note is changed accordingly.
- Title page of the LaTeX documentation: version 1.0.0 (was 0.0.1).

### Fixed
- Live demo 0.2.0 (`demo/interferometer_demo.html`): the primary beam is now
  the Airy pattern of `ParabolicDish.beam()` (equivalent aperture
  1.02 D / 1.2, HPBW 1.2 λ/D) instead of a Gaussian with the same HPBW.
  Off-axis the beam gain shown in the demo (readout, sensitivity, envelope
  of the fringe pattern) now agrees with the package (checked numerically to
  5·10⁻⁶); before, the Gaussian had no sidelobes and no null.
- Live demo: the IBM Plex fonts (Latin-1 subsets, SIL Open Font License 1.1,
  `demo/fonts/OFL.txt`) are embedded instead of loaded from Google Fonts. The
  page no longer contacts third parties (no IP address sent to Google) and
  looks the same offline.

## [1.0.1] — 2026-11-09

### Added
- `uv.lock`: lockfile for a reproducible development environment (`uv sync`).
- `pyproject.toml`: development dependencies as PEP 735 dependency groups
  `dev` (JupyterLab, ipywidgets, ipykernel, group `test`), `test` (pytest,
  nbval) and `docs` (Sphinx, Furo, MyST, sphinx-copybutton); `[tool.uv]`
  installs `dev` by default. `pip install .` installs only the runtime
  dependencies.
- README and Sphinx page "Installation": installation from a fresh clone
  with `pip install .` (without uv), a usage example, and how to recreate
  the development environment with uv.

### Unchanged
- The optional extras `notebooks`, `test` and `docs` and the scripts
  `setup_venv.*` remain available as the pip-based alternative.

## [1.0.0] — 2026-11-03

First stable release: the simulation chain 00–09 and the theory notebooks
A–E are complete; the code is under the MIT License.

### Changed
- Licence: MIT License instead of CC BY 4.0 (`LICENSE`, `pyproject.toml`,
  `CITATION.cff`, README, Sphinx and LaTeX documentation).
- The repository is public: the notes "private until the licence questions
  are settled" are removed from the README and the chapter "Version Control".

### Removed
- Hello-world example `interferosim.hello`, the command `interferosim-hello`
  and its tests (only a test of the repository set-up).

### Fixed
- README: the notebook tables showed 07–09 and C–E as "proposal" and B as
  "planned"; they now match `notebooks/README.md` (all notebooks available).

## [0.9.7] — 2026-11-01

### Fixed
- Live demo: the scope traces now use the same absolute time as the
  wavefronts of panel 1 (before, antenna 2 was the time reference and the
  traces ran out of step with the wavefronts); the right edge of each trace
  is marked "now", and a bar beside each antenna shows the signal it
  receives at this moment.

### Changed
- Live demo: German as default language; the angle of incidence e is shown
  in panel 1 (arc at antenna 2) and at the marker of the fringe pattern
  (panel 5), so the current direction can be compared with the fringe peak.

## [0.9.6] — 2026-11-01

### Added
- `demo/interferometer_demo.html`: live two-element interferometer demo
  (canvas and JavaScript, no libraries, EN/DE). Sliders for frequency, flux
  density, direction, distance (spherical or plane wave), source size,
  baseline, dish diameter, pointing, bandwidth (wave-train length), system
  temperature, integration time, instrumental delay, slow motion and Earth
  rotation; panels for the wavefronts, the received signals, the correlator
  with the complex visibility, the fringe pattern, the fringes over time and
  the sensitivity; seven guided steps for demonstrations and screen
  recordings. Delay compensation acts on the envelope after mixing, as in a
  real receiver; the formulas follow the package.

## [0.9.5] — 2026-11-01

### Changed
- Notebook `D_noise_sensitivity.ipynb`, section 7 "Summary": a formula table
  (step, quantity, formula, dependence, package function, section) and a
  table of project values computed in the notebook (conditions stated per
  row, 12- and 2-bit times, coherence, incoherent detection, image noise)
  instead of the former static table with rounded values.

## [0.9.4] — 2026-11-01

### Added
- `interferosim.observation.geometry`: `lst_deg`, `azimuth_elevation_deg`,
  `parallactic_angle_deg`, `precess_deg` (IAU 1976 precession, within 0.1″
  of astropy).
- Theory notebook `E_coordinates.ipynb`; with it all planned notebooks
  (00–09, A–E) are available.
- Documentation: subsection "Horizontal coordinates and precession" in
  chapter "Observation" (one figure); test.

## [0.9.3] — 2026-11-01

### Added
- Module `interferosim.instrument.sensitivity`: `antenna_temperature_k`,
  `radiometer_sigma_k`, `visibility_sigma_jy`, `integration_time_s`,
  `image_noise_jy`, `coherence_factor`, `phase_rms_white_fm_rad`,
  `coherence_time_s`, `random_walk_coherence`, `incoherent_snr`.
- Theory notebook `D_noise_sensitivity.ipynb`.
- Documentation: section "Sensitivity" in chapter "Receiver" (one figure);
  test.

## [0.9.2] — 2026-11-01

### Added
- Module `interferosim.signal.baseband`: `iq_imbalance`,
  `image_rejection_db`, `quantizer_levels`, `quantization_efficiency`,
  `van_vleck_1bit`.
- Theory notebook `C_sampling_iq.ipynb`.
- Doxygen: `docs/style/doxygen_unicode.sty` (Unicode characters of the
  docstrings for the PDF reference manual), `LATEX_EXTRA_STYLESHEET` in the
  `Doxyfile`; the reference manual builds without errors (321 pages for 0.9.1).
- Documentation: section "Baseband and quantisation" in chapter "Signal
  Simulation" (two figures); tests.

## [0.9.1] — 2026-11-01

### Added
- `interferosim.signal`: `lag_correlation` (cross-correlation function over
  the lags) and `xf_cross_spectrum` (XF correlator, Wiener–Khinchin).
- Theory notebook `B_fourier.ipynb` (transform pairs, convolution theorem,
  van Cittert–Zernike with numerical check, one baseline = one Fourier
  component, aperture autocorrelation, XF vs. FX, delay beam, selector).
- Documentation: section "XF and FX" in chapter "Correlator" (two figures);
  test.

## [0.9.0] — 2026-11-01

### Added
- Module `interferosim.sky.spectra`: `FlatSpectrum`, `PowerLawSpectrum`,
  `GaussianLineSpectrum`, `AbsorptionSpectrum`, `spectrum_from_dict`,
  `radio_velocity_kms`, `frequency_from_velocity`.
- `SkyModel.spectra` (JSON key `"spectrum"` per component), `set_spectrum`,
  `flux_at`, `at_frequency`, `spectrum_jy`, `visibility_spectrum`.
- Module `interferosim.observation.doppler`: `observer_velocity_kms`,
  `v_lsr_correction_kms` (checked against astropy within 0.02 km/s),
  `topocentric_frequency_hz`, `lsr_velocity_from_topocentric`,
  `regrid_to_lsr`.
- `interferosim.observation.SpectralVisibilitySimulator` (multichannel
  visibilities with spectra and Doppler shift).
- `Imager.channel_images` (image cube).
- Sky models `w3oh_masers_lines.json`, `cyg_a_hi.json`.
- Notebook `09_spectral_lines.ipynb`.
- Documentation: chapter "Spectral Lines" (five figures); tests.

## [0.8.1] — 2026-10-31

### Added
- Module `interferosim.observation.solar`: `sun_flux_jy`,
  `solar_transit_mjd` (local apparent noon), `SolarTransitSimulator`
  (drift scan with the position of the Sun recomputed per dump, solar-day
  rate), `disc_amplitude`, `fit_disc_diameter`.
- Notebook `08_sun_first_target.ipynb` (Appendix B: signal strength,
  baseline choice, fringe rate over the year, raw-signal checks with the IQ
  simulation, transit, radio diameter, procedure, selector).
- Documentation: section "The Sun as the first target" in chapter
  "Observation" (five figures); tests.

## [0.8.0] — 2026-10-31

### Added
- Package `interferosim.deconvolution`: interface `Deconvolver`
  (`deconvolve`, alias `run`), `HogbomClean` (loop gain, iteration limit,
  absolute and relative threshold, CLEAN window, positivity; convergence
  history), `CleanBeam` (Gaussian fitted to the main lobe, kernel,
  convolution), `DeconvResult` (model, residual, restored image,
  components, flux within a circle), `WienerFilter` (W = S*/(|S|^2+NSR),
  optional target resolution), `reference_image` (sky model on the image
  grid, optionally attenuated by the primary beam and convolved with the
  clean beam), `rms_error`.
- `interferosim.plotting`: `plot_clean_history`.
- Notebook `07_deconvolution.ipynb` (principle, CLEAN on the maser group,
  convergence and loop gain, Wiener against CLEAN, three stations, limits
  for Cygnus A, selector).
- Documentation: chapter "Deconvolution" (implementation, results, five
  figures); Sphinx API page; tests.

## [0.7.0] — 2026-10-31

### Added
- Package `interferosim.imaging`: `Gridder` (nearest-cell gridding with
  Hermitian conjugates, multi-frequency synthesis, phase-centre shift),
  `NaturalWeighting`, `UniformWeighting`, `WienerWeighting` (notebook A),
  `Imager` (dirty image and dirty beam in Jy/beam), `Image` (peak, value at
  a position, rms, main-lobe FWHM).
- `interferosim.plotting`: `plot_image`, `sky_marks`.
- Notebook `06_imaging.ipynb` (principle, OH masers with the project
  baseline, weighting comparison, three stations, Cygnus A, selector).
- Documentation: chapter "Imaging" (implementation, results, four figures);
  Sphinx API page; tests.

### Changed
- Road map: imaging in 0.7, deconvolution in 0.8, spectral lines in 0.9.

## [0.6.0] — 2026-10-31

### Added
- FX correlator `interferosim.signal.FXCorrelator`: model correction,
  fringe search per station (`search`, with refinement), cross spectra per
  integration with weights from the auto spectra, result as `VisData` with
  a frequency axis.
- Correlation kernels taken over from AAS6 `modules/interfero/correlate.py`
  1.0.0: `integer_align`, `fringe_stop`, `Accumulator`, `cross_spectrum`,
  `FringeSolution`, `delay_rate_search`, `apply_fringe_solution`,
  `stokes_from_products`; new `refine_fringe_solution` (phase-slope and
  phase-drift fits remove the sub-sample bias of the search).
- Notebook `05_correlator.ipynb` (Sun with two dishes 15 m apart, each
  with its own B210; station B with clock and LO offset: cross and lag
  spectrum, search surface, refinement, cross spectra after the solution,
  channels and noise, selector).
- Documentation: chapter "Correlator" with three figures; Sphinx API page;
  tests for the kernels and the correlator.

### Changed
- Road map: correlator in version 0.6, spectral lines in 0.7, imaging and
  deconvolution in 0.8.

## [0.5.1] — 2026-10-31

### Added
- Theory notebook `A_fringes.ipynb` (first version): fringe pattern on the
  sky, fringe rate from the Earth's rotation, fringe contrast and source size
  (Sun with two horns), fringes in a long track -- Cygnus A on 11.5 km with
  zooms of 5, 10, 15 and 20 min and the natural and structure fringe rates;
  selector.
- Notebook 04: section "Why the track is not symmetric about transit" with
  the counter-check (jet axis turned east-west); documentation chapter
  "Observation": subsection "Asymmetry of a track", figure
  `obs_track_symmetry.png`.

## [0.5.0] — 2026-10-31

### Added
- `interferosim.observation`: `Observation` (hour angles, times of a
  transit on a date, elevation per station, visibility mask, uvw, delay,
  fringe rate), `UVCoverage`, `VisibilitySimulator` (analytic visibilities
  with radiometer noise, tracking antennas), `TransitSimulator` (fixed
  antennas, drift scan without fringe stopping, notebook B); module `sun`
  (Sun position, low precision; `mjd_from_iso`).
- Module `interferosim.visdata`: `VisData` (rows per integration and
  baseline, columns as aas6sim plus baseline index and frequency axis;
  `select_baseline`, `channel`, `average_channels`, `concatenate`,
  `save_npz`/`load_npz`, `from_measurements` for the results of notebook 03).
- `interferosim.plotting`: `plot_uv_coverage`, `plot_elevation`, `plot_visdata`.
- Notebook `04_observation.ipynb` (sources over the day, delay and fringe
  rate, uv-coverage for several declinations and a hypothetical
  three-station array, visibilities over a track, Sun transit with two
  horns, selector).
- Documentation: chapter "Observation" (observation and uv-coverage,
  simulated visibilities, transit), VisData in "Data Formats", UML and
  design text updated, figures; Sphinx API pages; tests
  `tests/test_observation.py`.

## [0.4.1] — 2026-10-31

### Changed
- Notebook 03, section 2: the titles of the IQ figure say which part of the
  recording is shown (first 2 ms of 10 s, all samples for the histogram,
  number of blocks for the spectrum); new slider to move a window of
  selectable length through the whole recording of both stations, with the
  correlation coefficient of the window.

## [0.4.0] — 2026-10-31

### Added
- Package `interferosim.signal`: `IQSimulator` (IQ samples of all stations
  from the sky model: covariance from the analytic component visibilities,
  phase-centre delay and fringe phase per sample, primary beams, receiver
  noise), `IQBlock` (with SigMF output), `StationErrors` (LO offset and
  phase, clock offset; `from_receiver` within the data-sheet limits),
  `quantize`; `correlate`: `fractional_delay` (from AAS6), `correct_geometry`,
  `cross_correlate`, `measure_visibilities`.
- `interferosim.observation.geometry`: GMST, Greenwich hour angle, sky basis
  and source direction in ECEF, geometric delay and rate, uvw, elevation.
- Notebook `03_signal_simulation.ipynb` (signal model, IQ statistics and
  spectrum, raw fringes, measured vs. model visibilities over the baseline
  length, clock errors, quantisation, SigMF, selector).
- Documentation: chapter "Signal Simulation", section "Geometry" in
  "Observation", figure `signal_check.png`; Sphinx API pages for
  `observation` and `signal`; tests `tests/test_signal.py`.

### Changed
- Road map: the signal simulation (package `signal`) is brought forward to
  version 0.4; observation (uv-coverage, transit) and `visdata` follow.

## [0.3.2] — 2026-10-31

### Added
- B210 device profile: `Receiver` with data-sheet fields (RF range, ADC,
  maximum sample rate and bandwidth for one and two channels, noise figure,
  gain range, IIP3, SFDR, reference accuracy TCXO/GPSDO, PPS accuracy, host
  interface, FPGA) and operating settings `center_freq_hz`, `rx_gain_db`,
  `sample_format`, `time_source`, `external_lna`; derived quantities
  `data_rate_bytes_per_s`, `receiver_noise_temperature_k`,
  `relative_frequency_error`, `lo_offset_hz`, `phase_coherence_time_s`;
  `validate()`; profiles with `base = "<name>"`.
- `configs/receivers/b210.toml` 0.2.0 (data-sheet values), new profiles
  `b210_gpsdo.toml` (one VLBI station with GPSDO) and `b210_aas6_sim.toml`
  (settings of the AAS6 simulation).
- `docs/images/b210_blockdiagram.tex` (TikZ, standalone) with PDF/PNG:
  receive path of the B210; notebook 02 section "B210 device profile";
  documentation chapter "Receiver" extended, data formats, bibliography.
- Hello-world example `interferosim.hello` / `interferosim-hello`
  (E. Schubert).
- `docs/images/array_geometry.tex` (TikZ, standalone class) and its PDF:
  array of J antennas with geometric delay, primary beams, field of view,
  baseline and receiver chains g_k -> x_k(t); PNG rendering embedded in
  notebook 00 (section 1) with an explanation.
- Notebook `00_general.ipynb`: project overview with the goal of a VLB
  interferometer on the 11.5 km baseline Wilhelmsburg-Michelbach (principle,
  VLBI concept, key figures, clock/timing requirements with B210 data-sheet
  values, sensitivity, road map).
- Sphinx documentation in `docs/sphinx/` (Furo theme): the radio
  interferometer in brief, installation, quick start, sky models,
  instrument, notebooks, API reference from the docstrings, change log;
  `build_sphinx_docs.bat`; optional dependency group `docs`.
- README, `notebooks/README.md`, Sphinx page "Notebooks": notebook plan --
  simulation chain 01-09 (03 signal simulation planned) and theory
  notebooks A-E (A fringes, B Fourier transformation and correlation
  planned), further notebooks as proposals.

### Removed
- `notebooks/01_sky_models.local-backup.ipynb.bak` (local backup copy,
  committed by mistake); `*.bak` added to `.gitignore`.

### Changed
- Notebooks 00-02: first cell with `id: notebooks/<name>.ipynb` and the short
  description of the notebook (01: the machine-specific localhost link
  replaced by the repository path); author line below the title of each
  notebook (as added by E. Schubert in notebook 00).

### Fixed
- Notebooks 00-02 name the kernel `interferosim` ("Python (interferosim)",
  installed by `setup_venv`) instead of the generic `python3`, so Jupyter
  starts them in the project environment; `binder/postBuild` registers the
  kernel.
- Docstrings of `DiscSource` and `otf_circular`: valid reStructuredText.

## [0.3.1] — 2026-10-12

### Added
- Documentation, chapter "Stations and Array": section "Choice of the
  baseline length" with the example Cyg A (|V| and noise over the baseline,
  three regimes, options for the long baseline), figure `cyga_baseline.png`.
- Notebook 02, section 3: the same analysis as code (figure and table).

## [0.3.0] — 2026-10-12

### Added
- Package `interferosim.instrument`:
  - `Antenna` (abstract) with `Horn`, `Yagi`, `ParabolicDish`: gain,
    effective area, HPBW, primary beam, `jy_to_k`, `from_toml`; dish with
    `u_max`, `u_cut_eff`, `otf` (from aas6sim `model.Instrument`).
  - `Receiver` (B210 profile): `sefd_jy`, `single_dish_sigma_jy`,
    `baseline_sigma_jy`.
  - `Site`, `Station`, `Array`: WGS84 <-> ECEF (from AAS6
    `interfero/geometry.py`), local east/north/up frame, baselines;
    `Array.from_toml` reads site, antennas and receiver named in the file.
- `interferosim.plotting`: `plot_beams`, `plot_array`.
- Notebook `02_instrument.ipynb` (antennas, dish transfer function,
  sensitivity of both arrays for the sky models, arrays, selector).
- `configs/sites/two_horns_10m.toml` (notebook B); `aas6_sim_stations.toml`
  names site, antenna and receiver.
- Documentation: chapters "Antennas" (implementation), "Receiver",
  "Stations and Array" (new), "Interactive Notebooks"; data formats and
  UML diagram updated.

### Changed
- `configs/antennas/yagi.toml`: typical example values (13 elements,
  0.85 m boom, 15 dBi) instead of `nan` (decision 2026-10-12).

## [0.2.2] — 2026-10-12

### Added
- Known sky regions at 1420 MHz in `configs/skies/`: `cas_a`, `cyg_a`,
  `tau_a`, `vir_a` (flux densities from Perley & Butler 2017, Cas A/Tau A
  corrected for secular fading to epoch 2026) and `orion_a` (approximate).
- Notebook 01, section 6: selector (sky file, scale, view incl. visibility
  amplitude over the baseline) and a static gallery of all sky files.
- `interferosim.plotting.plot_sky_gallery()`: several sky models side by
  side; used in notebook 01 and for the documentation figure
  `docs/images/sky_gallery.png`.
- README: section "Example skies".
- `Doxyfile`: API documentation of the package with Doxygen
  (HTML and LaTeX into `docs/api/`, excluded from version control).
- Documentation: chapters "Version Control", "API Documentation",
  "Tests and Validation" (running the tests), git workflow diagram.
- Documentation: requirements with identifiers, chapter "Data Formats",
  antenna types (Yagi; proposals helix, LPDA, dipole, patch), basic design
  0.2 (package `signal` for the closed simulation with SDR signal,
  spectra per component, `TransitSimulator`, module `visdata`).
- Configuration: `configs/antennas/yagi.toml` (template),
  `configs/sites/aas6_sim_stations.toml` (stations A/B of the AAS6
  simulation); `wilhelmsburg.toml` with the confirmed position of station A
  (48.088056°, 15.756111°, 470 m).
- `binder/postBuild`; `repository-code` in `CITATION.cff`.
- `build_api_docs.bat` / `build_api_docs.ps1`: install Doxygen (winget) if
  needed, generate and open the API documentation.

## [0.2.1] — 2026-10-12

### Changed
- Demo sky (`SkyModel.demo()`, `configs/skies/aas6_demo.json`): component
  names in English (positions and fluxes unchanged; the AAS6 names are
  listed in the docstring of `SkyModel.demo`).

### Added
- Project virtual environment scripts: `setup_venv.ps1` / `setup_venv.bat`
  (Windows) and `setup_venv.sh` (Linux/macOS); they create `.venv`, install
  the package with the extras `notebooks,test`, register the Jupyter kernel
  "Python (interferosim)" and run the tests.
- `ipykernel` added to the extra `notebooks`.

## [0.2.0] — 2026-10-12

### Added
- Package `interferosim.sky`: `SkyComponent` (abstract), `PointSource`,
  `GaussianSource` (rendering and visibility from aas6sim 1.3.1),
  `DiscSource` (uniform / limb-brightened disc, notebook B),
  `FieldCenter`, `SkyModel` with `render_map()`, `visibility()`,
  `demo()` and JSON input/output in the format of AAS6
  `json/interfero/sim_sky.json` (new component kind `disc`).
- `interferosim.plotting`: `plot_sky_map()`, `plot_sky_overview()`.
- Command line tool `interferosim-sky`.
- Example skies `configs/skies/` (aas6_demo, w3oh_masers, sun_21cm).
- Notebook `notebooks/01_sky_models.ipynb`.
- Tests `tests/test_sky.py` (format, flux conservation, visibilities
  against FFT and analytic formulas, plots, CLI).
- Documentation: chapter "Sky Models", UML class diagram updated.

## [0.1.0] — 2026-10-12

### Added
- Repository skeleton: `pyproject.toml`, `LICENSE` (CC BY 4.0),
  `CITATION.cff`, `README.md`, `.gitignore`, `binder/environment.yml`.
- Package skeleton `src/interferosim/` with sub-packages `sky`,
  `instrument`, `observation`, `imaging`, `deconvolution`, `io`,
  `plotting`, `widgets`.
- Configuration files: antenna types (horn, 3 m dish), receiver (B210),
  sites.
- Smoke test `tests/test_import.py`.
- Documentation moved to an English, self-contained LaTeX project
  (`docs/interferosim.tex`, local style copy, project-specific list of
  abbreviations, `latexmkrc`).
