# scripts/pre_pr_check.ps1 -- local pre-PR checks of Interferosim (Windows PowerShell)
# Version 1.0.9 (2026-12-26): first version, same steps as pre_pr_check.sh.
#
# Run from the repository root before opening or updating a pull request:
#   .\scripts\pre_pr_check.ps1
# (if scripts are blocked: Set-ExecutionPolicy -Scope CurrentUser RemoteSigned)
# 1. formats the code, 2. runs the linter and applies automatic fixes,
# 3. type-checks the package, 4. runs the tests with doctests and coverage,
# 5. runs all notebooks (nbval), 6. builds the Sphinx documentation.
# Review and commit any changes the script makes.
$ErrorActionPreference = "Stop"

$steps = @(
    @("uv", "sync", "--locked", "--group", "docs"),
    @("uv", "run", "--locked", "ruff", "format"),
    @("uv", "run", "--locked", "ruff", "check", "--fix"),
    @("uv", "run", "--locked", "ty", "check", "src"),
    @("uv", "run", "--locked", "pytest", "--cov"),
    @("uv", "run", "--locked", "pytest", "--nbval-lax", "--nbval-current-env", "notebooks", "-o", "addopts="),
    @("uv", "run", "--locked", "sphinx-build", "-W", "--keep-going", "-b", "html", "docs/sphinx", "docs/sphinx/_build/html")
)
foreach ($s in $steps) {
    Write-Host ">> $($s -join ' ')" -ForegroundColor Cyan
    & $s[0] $s[1..($s.Length - 1)]
    if ($LASTEXITCODE -ne 0) {
        Write-Host "pre-PR checks FAILED at: $($s -join ' ')" -ForegroundColor Red
        exit $LASTEXITCODE
    }
}
Write-Host "pre-PR checks passed" -ForegroundColor Green
