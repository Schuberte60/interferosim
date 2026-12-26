#!/usr/bin/env bash
# scripts/pre_pr_check.sh -- local pre-PR checks of Interferosim (Linux/macOS/Git Bash)
# Version 1.0.9 (2026-12-26): first version (course requirement "pre-PR routine").
#
# Run from the repository root before opening or updating a pull request:
#   ./scripts/pre_pr_check.sh
# 1. formats the code, 2. runs the linter and applies automatic fixes,
# 3. type-checks the package, 4. runs the tests with doctests and coverage,
# 5. runs all notebooks (nbval), 6. builds the Sphinx documentation.
# Review and commit any changes the script makes. The same checks run in
# GitHub Actions (.github/workflows/ci.yml), there without editing the code.
set -euo pipefail

uv sync --locked --group docs
uv run --locked ruff format
uv run --locked ruff check --fix
uv run --locked ty check src
uv run --locked pytest --cov
uv run --locked pytest --nbval-lax --nbval-current-env notebooks -o addopts=""
uv run --locked sphinx-build -W --keep-going -b html docs/sphinx docs/sphinx/_build/html

echo "pre-PR checks passed"
