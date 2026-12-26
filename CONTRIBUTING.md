<!-- CONTRIBUTING.md -- how to contribute to Interferosim (version 1.1.0, 2026-12-26) -->
# Contributing to Interferosim

Thank you for your interest in Interferosim! Bug reports, corrections of the
notebooks and documentation, new sky models or antenna types and code
improvements are all welcome. The project is a teaching tool, so clear code
and clear explanations matter as much as new features.

## Reporting a bug or proposing a change

Open an [issue](https://github.com/Schuberte60/interferosim/issues) and
describe

- what you did (code or notebook cell, the configuration files you used),
- what you expected and what happened instead (full error message),
- your Python version and operating system, and the output of
  `python -c "import interferosim; print(interferosim.__version__)"`.

For a larger change, please open an issue first so we can agree on the
approach before you write the code.

## Making a change

1. **Fork** the repository on GitHub and clone your fork.
2. **Create the development environment** with [uv](https://docs.astral.sh/uv/)
   (see "Development environment (uv)" in the [README](README.md)):

   ```
   uv sync
   ```

3. **Create a branch** for one well-scoped change, e.g.
   `git switch -c fix/beam-units` (prefixes in use: `feature/`, `fix/`,
   `docs/`, `test/`, `chore/`, `ci/`).
4. **Make the change** and follow the conventions of the project:
   - code, notebooks and documentation in English;
   - every file starts with a comment line with its relative path and module
     name, e.g. `# src/interferosim/sky/models.py -- ...`;
   - type hints on all function and method signatures;
   - docstrings with units and assumptions for public functions and classes;
   - keep existing comments; explain new logic with new comments;
   - tests for new behaviour in `tests/` (pytest); line coverage stays
     at 75 % or more;
   - three-part version numbers (major.minor.patch): a change that is
     released raises the version in `pyproject.toml`,
     `src/interferosim/__init__.py` and `tests/test_import.py`, with an
     entry in `CHANGELOG.md`.
5. **Run the pre-PR checks** from the root of the repository and commit any
   changes they make:

   ```
   ./scripts/pre_pr_check.sh          # Linux, macOS, Git Bash
   .\scripts\pre_pr_check.ps1         # Windows PowerShell
   ```

   They format the code (Ruff), lint it, type-check it (ty), run the tests
   with doctests and coverage, run all notebooks and build the documentation.
6. **Open a pull request** to `main` and describe what the change does and
   why. Refer to the issue it addresses (e.g. "Closes #12").

GitHub Actions runs the same checks on every pull request (job "Code
quality" and the "Tests" jobs on Python 3.11–3.13 under Linux, macOS and
Windows). `main` is protected: a pull request can only be merged after all
checks have passed. Nothing is committed to
`main` directly.

## Licence of contributions

By contributing you agree that your code is published under the
[MIT License](LICENSE) and documentation, figures and notebook texts under
[CC BY 4.0](LICENSE-docs), like the rest of the project.
