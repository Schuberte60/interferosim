.. docs/sphinx/installation.rst -- installation
.. Version 1.0.1 (2026-11-09): pip installation and uv development environment added
.. Version 1.0.2 (2026-11-23): coverage (pytest-cov), doctests and Hypothesis in the group "test"
.. Version 1.0.3 (2026-11-25): notebook runs with nbval
.. Version 1.0.9 (2026-12-26): section "Pre-PR checks and continuous integration"
.. Version 1.1.0 (2026-12-26): repository Schuberte60/interferosim
.. 2026-11-09: activation command per Windows shell (PowerShell Activate.ps1, cmd activate.bat)

Installation
============

Python 3.11 or newer is required.

Installation with pip
---------------------

The package installs from a fresh clone with plain ``pip``; ``uv`` is not
needed for this:

.. code-block:: text

   git clone https://github.com/Schuberte60/interferosim
   cd interferosim
   python -m venv .venv
   .\.venv\Scripts\Activate.ps1               # Windows PowerShell
                                               # (cmd.exe: .venv\Scripts\activate.bat;
                                               #  Linux/macOS: source .venv/bin/activate)
   python -m pip install .                     # runtime dependencies only
   python -m pip install ".[notebooks]"        # optional: JupyterLab, ipywidgets

Development environment with uv
-------------------------------

The development environment is managed with `uv <https://docs.astral.sh/uv/>`_
and reproduced exactly from the lockfile ``uv.lock`` in the repository:

.. code-block:: text

   uv sync                  # .venv with runtime dependencies + group "dev"
   uv sync --group docs     # additionally the documentation tools
   uv run pytest            # tests and doctests of the docstrings
   uv run pytest --cov      # with line coverage (fails below 75 %)
   uv run pytest --nbval-lax --current-env notebooks   # run all notebooks
   uv run jupyter lab notebooks

Development dependencies are PEP 735 dependency groups
(``[dependency-groups]`` in ``pyproject.toml``): ``dev`` (JupyterLab,
ipywidgets, ipykernel and the group ``test``), ``test`` (pytest, nbval,
pytest-cov, Hypothesis) and
``docs``. ``pip install .`` never installs them. After a change of
dependencies run ``uv lock`` and commit ``uv.lock`` with ``pyproject.toml``;
``.venv/`` is never committed.

With the scripts
----------------

Create the project environment ``.venv``:

.. code-block:: text

   setup_venv.bat                 # Windows (double-click or command line)
   ./setup_venv.sh                # Linux / macOS

Development installation
------------------------

.. code-block:: text

   python -m venv .venv
   .venv\Scripts\python -m pip install -e ".[notebooks,test]"
   .venv\Scripts\python -m pytest

Optional dependency groups (``pyproject.toml``):

``notebooks``
   JupyterLab, ipywidgets, ipykernel
``test``
   pytest, nbval, pytest-cov, Hypothesis
``docs``
   Sphinx, the Furo theme, MyST parser, sphinx-copybutton

Building this documentation
---------------------------

.. code-block:: text

   .venv\Scripts\python -m pip install -e ".[docs]"
   build_sphinx_docs.bat                    # -> docs/sphinx/_build/html/index.html

or directly:

.. code-block:: text

   python -m sphinx -b html docs/sphinx docs/sphinx/_build/html

The Doxygen API documentation (``build_api_docs.bat``) and the LaTeX
documentation (``cd docs && latexmk``) remain available.

Pre-PR checks and continuous integration
----------------------------------------

Every change goes through a pull request to ``main``. Before opening or
updating a pull request, run the pre-PR checks from the root of the
repository:

.. code-block:: text

   ./scripts/pre_pr_check.sh          # Linux, macOS, Git Bash
   .\scripts\pre_pr_check.ps1         # Windows PowerShell

The script formats the code (``ruff format``), runs the linter with
automatic fixes (``ruff check --fix``), type-checks the package
(``ty check src``), runs the tests with doctests and line coverage
(``pytest --cov``), runs all notebooks (nbval) and builds this
documentation with warnings treated as errors. Review and commit any
changes it makes.

GitHub Actions runs the same checks on every pull request
(``.github/workflows/ci.yml``): the job *Code quality* (formatting, linting,
types, notebooks, documentation build) and the *Tests* jobs on Python 3.11,
3.12 and 3.13 under Linux and Windows and on Python 3.13 under macOS. ``main`` is protected, so a
pull request can only be merged when the checks pass. Every merge into
``main`` publishes this documentation on GitHub Pages
(``.github/workflows/docs.yml``).
