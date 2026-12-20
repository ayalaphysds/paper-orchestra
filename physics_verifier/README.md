# Physics Verifier (`Physlib` + SI Dimensions + Certified Intervals)

Pila de auditoría física formal y numérica certificada para el repositorio `paper-orchestra` (Lean 4.36.0 + `Physlib`/Mathlib + `python-flint` Arb + `mpmath.iv`).

## Ejecución en un comando (3 capas)
```powershell
powershell -ExecutionPolicy Bypass -File .\physics_verifier\run_physlib_audit.ps1
```

## Capas instaladas
1. **Aritmética de intervalos certificada (`python-flint 0.9.0` Arb 256-bit + `mpmath 1.3.0` `mpmath.iv` 60 dígitos):**
   - `Paper with Marco/Haz de Maldacena/scripts/12_v5_certified_interval_audit.py`
   - Exporta cotas racionales demostradas en `Paper with Marco/Haz de Maldacena/results/v5_certified_intervals.json`.
2. **Núcleo puro de Lean 4.36.0 (`Paper with Marco/Haz de Maldacena/lean_v5/` — 35/35 teoremas, 0 `sorry`):**
   - `MMPV5/SIDimensions.lean`: sistema de tipos dimensionales SI (`Dim`, `Qty d`) en tiempo de compilación (7 teoremas, 0 axiomas).
   - `MMPV5/IntervalAudit.lean`: auditoría por `decide` en el núcleo de las cotas racionales certificadas por Arb (4 teoremas, `[propext, Quot.sound]`).
3. **Upstream `Physlib` (`leanprover-community/physlib`, Lean 4.36.0 + Mathlib + 6,779 artefactos cacheados):**
   - `physics_verifier/PhysicsAudit/MaldacenaPhyslibBridge.lean` (7/7 teoremas, 0 `sorry`): invarianza de unidades `IsDimensionallyCorrect`, refutación negativa `¬ IsDimensionallyCorrect`, y `Physlib.Relativity.MinkowskiMatrix`.
   - Para verificar cualquier archivo nuevo contra `Physlib` sin duplicar Mathlib:
     ```powershell
     cd physics_verifier\physlib
     lake env lean ..\PhysicsAudit\TuArchivo.lean
     ```
