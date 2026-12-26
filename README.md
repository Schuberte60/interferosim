<!-- README.md -- Interferosim project overview -->
# Interferosim

An open-source simulator for radio interferometry — from a two-element
system up to small arrays — with interactive Jupyter notebooks for
teaching. A project of the University of Vienna.

Repository: <https://github.com/Schuberte60/interferosim>
(until 23 Nov 2026: <https://github.com/eschubi/interferosim>) ·
Documentation: <https://schuberte60.github.io/interferosim/>

**Status:** 1.1.0 — sky models (`interferosim.sky`, notebook
`01_sky_models.ipynb` with a selector for all example skies),
instrument (`interferosim.instrument`: horn, parabolic dish and Yagi,
Ettus USRP B210 receiver, sites, stations and arrays; notebook
`02_instrument.ipynb`) and signal simulation (`interferosim.signal`:
IQ samples of every station from the sky model, instrument errors,
quantisation, SigMF output; notebook `03_signal_simulation.ipynb`) and
observation (`interferosim.observation`: uv-coverage, visibilities with
noise, transit of fixed antennas; data class `interferosim.visdata.VisData`;
notebook `04_observation.ipynb`) and the FX correlator
(`interferosim.signal.FXCorrelator` with delay/rate search; notebook
`05_correlator.ipynb`) and imaging (`interferosim.imaging`: gridding,
natural/uniform/Wiener weighting, dirty image and beam; notebook
`06_imaging.ipynb`) and deconvolution (`interferosim.deconvolution`:
Högbom CLEAN, clean beam and restoration, Wiener filter; notebook
`07_deconvolution.ipynb`) implemented, together with the first experiment:
the Sun with two horns on one B210 (`interferosim.observation.solar`;
notebook `08_sun_first_target.ipynb`), and spectral lines (spectra of the
sky components, Doppler correction to the LSR, multichannel visibilities,
channel maps; notebook `09_spectral_lines.ipynb`). The simulation chain
00–09 is complete; the theory notebooks A (fringes), B (Fourier
transformation and correlation), C (sampling and complex baseband), D
(noise and sensitivity) and E (coordinate frames) are available.
Visibilities are written and read as FITS in the format of `aas6sim`
(`VisData.to_fits` / `VisData.from_fits`, `interferosim.io`; since 1.0.6).

**Live demo:** `demo/interferometer_demo.html` – a self-contained page
(open it in any browser, no installation): a source above and to the right
of two antennas radiates with the flux density p at the frequency f; every
parameter is a slider and all panels follow in real time – wavefronts and
path difference, received wave trains, delay compensation, correlator and
complex visibility, fringe pattern over the direction, fringes over time
(Earth rotation, delay tracking, fringe stopping), sensitivity. Steps 1–7
guide a demonstration; German (default) and English. The
further stages are being migrated from `aas6sim` and the teaching
notebooks step by step.

## Installation

Requires Python >= 3.11. The package installs with plain `pip` from a fresh
clone; `uv` is not needed for this:

```
git clone https://github.com/Schuberte60/interferosim
cd interferosim
python -m venv .venv
.\.venv\Scripts\Activate.ps1    # Windows PowerShell
                                # (cmd.exe: .venv\Scripts\activate.bat; Linux/macOS: source .venv/bin/activate)
python -m pip install .         # runtime dependencies only
python -m pip install ".[notebooks]"   # optional: JupyterLab and ipywidgets for the notebooks
```

If PowerShell refuses `Activate.ps1` ("running scripts is disabled"),
allow local scripts once for your user:
`Set-ExecutionPolicy -Scope CurrentUser RemoteSigned`.

Usage:

```python
import interferosim
from interferosim.sky import SkyModel

print(interferosim.__version__)
sky = SkyModel.from_json("configs/skies/cyg_a.json")  # see "Example skies"
print(sky.total_flux_jy)  # Jy
print(abs(sky.visibility(1000.0, 0.0)))  # |V| at u = 1000 wavelengths
```

```
interferosim-sky configs/skies/aas6_demo.json --overview -o demo.png
```

## Development environment (uv)

The development environment is managed with [uv](https://docs.astral.sh/uv/)
and is reproducible from the lockfile `uv.lock` in the repository:

```
uv sync                  # creates .venv with the exact versions of uv.lock
                         # (runtime dependencies + group "dev": JupyterLab,
                         #  ipywidgets, ipykernel, pytest, nbval,
                         #  pytest-cov, hypothesis)
uv sync --group docs     # additionally Sphinx and its extensions
uv run ruff format       # format the code (Ruff, since 1.0.7)
uv run ruff check        # lint
uv run ty check src      # type checks (ty, since 1.0.8)
uv run pytest            # tests and doctests of the docstrings
uv run pytest --cov      # with line coverage (fails below 75 %)
uv run pytest --nbval-lax --current-env notebooks   # run all notebooks (about 2 min)
uv run pytest --junitxml=logs/tests/junit.xml   # test log for a certificate
uv run python tools/testzertifikat.py --sprache en   # test certificate
uv run jupyter lab notebooks
```

Dependencies are declared in `pyproject.toml`:

| Where | What | Installed by |
|---|---|---|
| `[project] dependencies` | runtime: numpy, scipy, astropy, matplotlib | `pip install .`, `uv sync` |
| `[project.optional-dependencies]` | extras `notebooks`, `test`, `docs` | `pip install ".[notebooks]"` |
| `[dependency-groups]` | development: `dev` (notebooks + `test`), `test`, `docs` | `uv sync` (`dev` by default) |

After changing a dependency in `pyproject.toml` run `uv lock` and commit
`uv.lock` together with `pyproject.toml`. The environment `.venv/` itself is
never committed (see `.gitignore`). The scripts `setup_venv.bat` /
`setup_venv.sh` (below) remain as a pip-based alternative without uv.

### Pre-PR checks

Every change goes through a pull request to `main`; nothing is committed to
`main` directly. Before opening or updating a pull request, run the pre-PR
checks from the root of the repository:

```
./scripts/pre_pr_check.sh          # Linux, macOS, Git Bash
.\scripts\pre_pr_check.ps1         # Windows PowerShell
```

The script 1. formats the code (`ruff format`), 2. runs the linter and
applies automatic fixes (`ruff check --fix`), 3. type-checks the package
(`ty check src`), 4. runs the test suite with doctests and line coverage
(`pytest --cov`), 5. runs all notebooks (nbval) and 6. builds the Sphinx
documentation with warnings treated as errors. Review and commit any
changes the script makes; the pull request should only be opened when all
steps pass.

GitHub Actions runs the same checks on every pull request to `main`
(`.github/workflows/ci.yml`): the job **Code quality** checks formatting,
linting, types, the notebooks and the documentation build without editing
the code, and the **Tests** jobs run the test suite on Python 3.11, 3.12
and 3.13 under Linux and Windows and on Python 3.13 under macOS. `main` is protected: a pull request
can only be merged when these checks have passed. Every merge into `main`
publishes the documentation on GitHub Pages
(`.github/workflows/docs.yml`):
<https://schuberte60.github.io/interferosim/>.

## Quick start

Create the project environment `.venv` (Python >= 3.11 required):

```
setup_venv.bat                 # Windows (double-click or command line)
./setup_venv.sh                # Linux / macOS
```

Then:

```
.\.venv\Scripts\Activate.ps1    # Windows PowerShell
                                # (cmd.exe: .venv\Scripts\activate.bat; Linux/macOS: source .venv/bin/activate)
interferosim-sky configs/skies/aas6_demo.json --overview -o demo.png
jupyter lab notebooks          # kernel "Python (interferosim)"
```

The command line tool writes the map of the demo field and prints

```
saved demo.png
```

`demo.png` shows the whole field and a zoom on its centre, as in
[docs/images/sky_demo_overview.png](docs/images/sky_demo_overview.png).

A first result in Python -- the visibility of Cygnus A on an east-west
baseline (run in the project folder):

```python
from interferosim.sky import SkyModel
from interferosim.instrument import Antenna, Receiver

sky = SkyModel.from_json("configs/skies/cyg_a.json")
print(f"Cygnus A: {sky.total_flux_jy:.0f} Jy in {len(sky.components)} components")
for u in (0.0, 100.0, 1000.0, 5000.0):  # east-west baseline [wavelengths]
    print(f"|V(u = {u:6.0f} lambda)| = {abs(complex(sky.visibility(u, 0.0))):7.1f} Jy")

dish = Antenna.from_toml("configs/antennas/dish_3m.toml")
b210 = Receiver.from_toml("configs/receivers/b210.toml")
print(f"SEFD of a 3 m dish with the B210: {b210.sefd_jy(dish):.3g} Jy")
```

Expected output:

```
Cygnus A: 1556 Jy in 5 components
|V(u =      0 lambda)| =  1556.0 Jy
|V(u =    100 lambda)| =  1535.4 Jy
|V(u =   1000 lambda)| =    62.3 Jy
|V(u =   5000 lambda)| =   139.4 Jy
SEFD of a 3 m dish with the B210: 7.81e+04 Jy
```

At zero spacing the interferometer sees the total flux density. A baseline
of 100 wavelengths (21 m at 21 cm) hardly resolves the source. At 1000
wavelengths the fringe spacing is about 3.4 arcmin, comparable to the
distance of the two radio lobes, and the amplitude drops to a few percent;
at 5000 wavelengths it rises again -- the typical signature of a double
source. The SEFD of about 78 000 Jy is far above the flux density of the
source; the correlation still detects it, because the noise of one
baseline falls as SEFD / sqrt(2 B t): about 39 Jy for B = 2 MHz and
t = 1 s.

## Example skies

`configs/skies/` contains sky models in the JSON format of AAS6
(`json/interfero/sim_sky.json`, plus the component kind `disc`):

| File | Content | S (1.42 GHz) |
|---|---|---|
| `aas6_demo.json` | demo field of `aas6sim` around W3(OH) | 7695 Jy |
| `w3oh_masers.json` | the three OH masers of the demo field | 135 Jy |
| `sun_21cm.json` | quiet Sun, limb-brightened disc 34′ | 476 kJy |
| `cas_a.json` | Cassiopeia A, supernova remnant | 1636 Jy |
| `cyg_a.json` | Cygnus A, radio galaxy (lobes, hotspots, core) | 1556 Jy |
| `tau_a.json` | Taurus A (Crab Nebula) | 806 Jy |
| `vir_a.json` | Virgo A (M87): core, jet, inner lobes, halo | 210 Jy |
| `orion_a.json` | Orion A (M42), approximate model | ~400 Jy |

Flux densities of Cas A, Cyg A, Tau A and Vir A follow Perley & Butler
(2017, ApJS 230, 7); Cas A and Tau A are corrected for their secular fading
to epoch 2026. Each file documents sources and simplifications in `_note`.
In notebook 01, section 6, a selector shows each sky as map, overview or
visibility amplitude over the baseline;
`interferosim.plotting.plot_sky_gallery()` draws all of them side by side.

![Example skies](docs/images/sky_gallery.png)

## Instrument

```python
from interferosim.instrument import Antenna, Receiver, Array

dish = Antenna.from_toml("configs/antennas/dish_3m.toml")
b210 = Receiver.from_toml("configs/receivers/b210.toml")
arr = Array.from_toml("configs/sites/aas6_sim_stations.toml")  # site, dishes, B210
b210.sefd_jy(dish), arr.baselines_enu(), b210.baseline_sigma_jy(dish, dish, 10.0)
```

Antennas: `horn_15dbi`, `dish_3m`, `yagi` (typical example values);
arrays: `aas6_sim_stations` (two 3 m dishes, 11.1 km east-west) and
`two_horns_10m` (notebook B).

## Notebooks

Teaching notebooks in `notebooks/`, one per topic, each with an
interactive selector (ipywidgets):

### Workflow

The notebooks follow the workflow of Interferosim from the sky to the
image. A simulated observation (branch 1, "Sim-Measure") and a real
measurement with SDR receivers (branch 2, "SDR-Measure") both deliver IQ
samples of every station; from this common interface on, correlation,
imaging and deconvolution are the same (block 3). "NB" in the figure gives
the notebook for each step; the dashed blue path is the analytic shortcut
(`VisibilitySimulator`) without IQ samples. Details: chapter "Introduction
and workflow" of the Sphinx documentation (`docs/sphinx/introduction.rst`).

<p align="center">
  <img src="docs/images/workflow.png" alt="Interferosim workflow: simulation and measurement branch, common IQ interface, FX correlator, visibilities, imaging, deconvolution" width="620">
</p>

| Workflow step | Notebook |
|---|---|
| Sky model | `01_sky_models.ipynb` |
| Instrument and observation | `02_instrument.ipynb`, `04_observation.ipynb` |
| Signal simulation (Sim-Measure) | `03_signal_simulation.ipynb` |
| FX correlator | `05_correlator.ipynb` |
| Imaging | `06_imaging.ipynb` |
| Deconvolution | `07_deconvolution.ipynb` |
| Applications | `08_sun_first_target.ipynb`, `09_spectral_lines.ipynb` |

### Simulation chain

| Notebook | Content | Status |
|---|---|---|
| `00_general.ipynb` | project overview: goal of a VLB interferometer with an 11.5 km baseline (Wilhelmsburg–Michelbach), principle, key figures (resolution, delay, fringe rate, data rate), clock and timing requirements, sensitivity, road map | available |
| `01_sky_models.ipynb` | sky models, file format, maps, own skies, visibilities, catalogue of known regions with selector | available |
| `02_instrument.ipynb` | antenna types and primary beams, dish transfer function, B210 receiver and sensitivity, arrays and baselines, choice of the baseline length (Cyg A), selector | available |
| `03_signal_simulation.ipynb` | generating SDR receiver signals (IQ samples of the B210 at each station) based on the sky model under variable baseline parameters: signal model, raw fringes, measured vs. model visibilities over the baseline length, clock errors (TCXO/GPSDO), quantisation, SigMF output, selector | available |
| `04_observation.ipynb` | source tracking, geometric delay and fringe rate, uv-tracks by Earth rotation, visibilities over a track, transit (drift scan) of fixed antennas (Sun with two horns), asymmetry of a track, selector | available |
| `05_correlator.ipynb` | FX correlator on the simulated SDR signals: fractional delay, fringe stopping, delay/rate search and refinement, cross spectra, visibilities; station clock and LO offsets; selector | available |
| `06_imaging.ipynb` | gridding, natural/uniform/Wiener weighting, dirty beam and dirty image: OH masers with the project baseline and three stations, Cygnus A, selector | available |
| `07_deconvolution.ipynb` | Högbom CLEAN, clean beam and restoration, Wiener filter (migrated from Appendix A): maser group with the project baseline, convergence and loop gain, Wiener against CLEAN, three stations, limits for Cygnus A, selector | available |
| `08_sun_first_target.ipynb` | the Sun with two horns on one B210 (migrated from Appendix B): signal strength, baseline choice, fringe rate over the year, raw-signal checks (covered horns, crosstalk, channel phase), transit with the solar day, radio diameter, procedure, selector | available |
| `09_spectral_lines.ipynb` | spectral lines: channels and velocities, Doppler correction to the LSR, sky models with spectra, OH masers on the 11.5 km baseline (spectra towards a position, channel maps), effect of a missing Doppler correction, HI absorption against Cygnus A, planning of a line observation, selector | available |

### Theory

| Notebook | Content | Status |
|---|---|---|
| `A_fringes.ipynb` | shows and explains how fringes evolve: fringe pattern on the sky, fringe rate from the Earth's rotation, effect of the source size (fringe contrast), fringes in a long track (Cygnus A with zooms of 5–20 min, natural and structure fringe rate), selector | available (first version) |
| `B_fourier.ipynb` | explains the Fourier transformation and the correlation: transform pairs and convolution theorem, van Cittert–Zernike (numerical check against the analytic visibilities), one baseline = one Fourier component, the dish as low-pass filter, cross-correlation and cross spectrum (XF vs. FX, Wiener–Khinchin), the delay beam, selector | available |
| `C_sampling_iq.ipynb` | sampling and complex baseband: Nyquist and aliasing, IQ mixing, IQ imbalance and DC offset, band edges, quantisation (efficiency, input level, Van Vleck), what the B210 delivers, selector | available |
| `D_noise_sensitivity.ipynb` | radiometer equation, SEFD and antenna temperature, noise of a visibility (simulation check), S/N against integration time, bandwidth and baseline length for the project targets, coherence and clocks (random-walk phase, coherent vs. incoherent averaging), image noise, selector | available |
| `E_coordinates.ipynb` | coordinate frames: equatorial (RA/Dec, hour angle, sidereal time), horizontal (azimuth/elevation, circumpolar sources, parallactic angle), WGS84/ECEF/ENU and the baseline vector, uvw and the uv-ellipse (checked against the classical formulas), delay and w, precession J2000 → date, selector | available |

*available*: in the repository; *planned*: decided, not yet written;
*proposal*: suggestion for discussion. The former Appendices A (Wiener
filter vs. CLEAN) and B (the Sun) of the teaching material become the
numbered notebooks 07 and 08, so that the letters A, B, C, … are free for
the theory notebooks.

## Processing chain

| Stage | Package module |
|---|---|
| Sky models (point, extended, HI 21 cm, OH masers, solar disc) | `interferosim.sky` |
| Antennas (selectable types), receiver (Ettus USRP B210), array | `interferosim.instrument` |
| Geometry, uv-coverage, analytic visibilities, transit, Sun, spectral lines | `interferosim.observation` |
| SDR signal simulation (IQ samples per station), FX correlator | `interferosim.signal` |
| Gridding, weighting, dirty image and beam | `interferosim.imaging` |
| Högbom-CLEAN, Wiener filter, restoration | `interferosim.deconvolution` |
| FITS input/output (visibilities, format of `aas6sim`) | `interferosim.io` |

## Repository layout

```
src/interferosim/   Python package (core, independent of the user interface)
configs/            antenna types, receivers, sites (TOML)
notebooks/          one notebook per topic
tests/              pytest and nbval
tools/              test certificate tool (testzertifikat.py, standard library only)
certificates/       test certificates, one folder each, history in verlauf.csv
binder/             environment for Binder / JupyterHub
docs/               LaTeX documentation (build: cd docs && latexmk)
docs/sphinx/        Sphinx documentation (build: build_sphinx_docs.bat)
```

## Installation (development, without the scripts)

```
python -m venv .venv
.venv\Scripts\python -m pip install -e ".[notebooks,test]"
.venv\Scripts\python -m pytest
.venv\Scripts\python -m pytest --cov     # line coverage
.venv\Scripts\python -m pytest --nbval-lax --current-env notebooks   # all notebooks
.venv\Scripts\python -m pytest --junitxml=logs/tests/junit.xml
.venv\Scripts\python tools\testzertifikat.py --sprache en   # test certificate
```

Requires Python >= 3.11.

## Test certificate

`tools/testzertifikat.py` turns a test log into a test certificate. The tool
uses only the Python standard library and is shared with other projects
(AAS7); `--sprache en` gives English output.

```
pytest --junitxml=logs/tests/junit.xml
python tools/testzertifikat.py --sprache en
```

Without `--log` the tool takes the newest test log in `logs/tests/`. Each
certificate gets its own folder in `certificates/`, named
`TC_<UTC time>_<project>_<branch>_<commit>_<checksum>`, with
`zertifikat.html`, `zertifikat.tex`, `zertifikat.pdf` (if `pdflatex` is
installed), `zertifikat.json` and an unchanged copy of the test log; a line
in `certificates/verlauf.csv` keeps the history. The result is PASSED when
at least one test ran and none failed (`--min-tests N`, `--streng` for
stricter rules). Exit code: 0 passed, 1 failed, 2 no or unreadable log.

## Documentation (Sphinx)

User guide (the interferometer in brief, installation, sky models,
instrument, notebooks) and API reference from the docstrings, published
online at <https://schuberte60.github.io/interferosim/> (built by GitHub
Actions on every merge into `main`). Local build:

```
uv run --group docs sphinx-build -b html docs/sphinx docs/sphinx/_build/html
```

or without uv:

```
.venv\Scripts\python -m pip install -e ".[docs]"
build_sphinx_docs.bat               # -> docs/sphinx/_build/html/index.html
```

## API documentation (Doxygen)

The source code documentation is also generated with Doxygen
(<https://www.doxygen.nl>):

```
doxygen Doxyfile                    # -> docs/api/html/index.html
```

On Windows `build_api_docs.bat` does everything, including the
installation of Doxygen with winget.

## Contributing

Contributions are welcome: bug reports and proposals as
[issues](https://github.com/Schuberte60/interferosim/issues), changes as pull
requests after running the pre-PR checks. Details in
[CONTRIBUTING.md](CONTRIBUTING.md).

## Citation

If you use Interferosim, please cite it with the metadata in
[CITATION.cff](CITATION.cff) (GitHub shows it as "Cite this repository").

## Licence

- **Code** (`src/`, `tests/`, `configs/`, scripts, live demo `demo/`, code
  cells of the notebooks): MIT License, see `LICENSE`.
- **Documentation** (`docs/`), own figures and the text cells of the
  notebooks: Creative Commons Attribution 4.0 International (CC BY 4.0),
  see `LICENSE-docs`.
- Third-party figures keep the licence of their source, which is named in
  the caption.

## Author

DI Erich Schubert, 07925151
