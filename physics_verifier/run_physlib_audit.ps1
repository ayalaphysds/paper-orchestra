# run_physlib_audit.ps1
# Executes the complete 3-layer formal physics + certified interval audit stack
# for the paper-orchestra repository.
$ErrorActionPreference = "Stop"
$env:PATH = "C:\Users\sayal\.elan\bin;" + $env:PATH
$RepoRoot = Split-Path -Parent $PSScriptRoot

Write-Host "=== [1/3] Certified Interval Arithmetic Audit (python-flint Arb + mpmath.iv) ==="
Push-Location "$RepoRoot\Paper with Marco\Haz de Maldacena\scripts"
python 12_v5_certified_interval_audit.py
if ($LASTEXITCODE -ne 0) { Pop-Location; exit $LASTEXITCODE }
Pop-Location

Write-Host "`n=== [2/3] Pure-Kernel Lean 4.36.0 Suite (35 theorems: Analytics + SI + Arb Intervals) ==="
Push-Location "$RepoRoot\Paper with Marco\Haz de Maldacena\lean_v5"
lake build
if ($LASTEXITCODE -ne 0) { Pop-Location; exit $LASTEXITCODE }
lake exe mmp_v5_audit
if ($LASTEXITCODE -ne 0) { Pop-Location; exit $LASTEXITCODE }
Pop-Location

Write-Host "`n=== [3/3] Upstream Physlib (Lean 4.36.0 + Mathlib) Formal Physics Bridge (7 theorems) ==="
Push-Location "$PSScriptRoot\physlib"
lake env lean "..\PhysicsAudit\MaldacenaPhyslibBridge.lean"
if ($LASTEXITCODE -ne 0) { Pop-Location; exit $LASTEXITCODE }
Pop-Location

Write-Host "`nALL THREE FORMAL & CERTIFIED PHYSICS AUDIT LAYERS PASSED (EXIT 0)!"
