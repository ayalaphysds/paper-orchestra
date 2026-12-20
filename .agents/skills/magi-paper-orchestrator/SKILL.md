---
name: magi-paper-orchestrator
description: >-
  Orquestador maestro Elephant-MAGI para crear, verificar y auditar artículos científicos
  de principio a fin a partir de una idea y un contrato `paper_spec.yaml`. Úsalo cuando el
  usuario proponga una nueva idea de artículo, quiera iniciar o refactorizar un proyecto de
  paper con criterios explícitos, o pida que el equipo (PaperOrchestra, Lean 4, Physlib,
  Python y Consejo Goldfish MAGI) trabaje coordinadamente.
---

# MAGI Paper Orchestrator (Coordinador Elephant)

Este skill coordina los 4 programas del repositorio bajo la arquitectura híbrida MAGI-EGM:
**Idea + Criterios (`paper_spec.yaml`) → Formalización & Simulación → Compuerta Determinista Nivel 1 (Veto Absoluto) → Redacción (`PaperOrchestra` / LaTeX) → Consejo Goldfish MAGI Nivel 2 (MELCHIOR / BALTHASAR / CASPER) → Entrega**.

## Cuándo activar

- El usuario entrega una idea de investigación + criterios (revista, límite de páginas, rigor formal, restricciones de gráficas, etc.).
- El usuario pide ejecutar el flujo completo de creación y auditoría cruzada de un artículo.

## Procedimiento paso a paso

### Fase 0 — Contrato de Especificación (`paper_spec.yaml`)

1. Si el proyecto aún no tiene un `paper_spec.yaml`, crea su estructura usando [init_paper_project.py](../../../magi/scripts/init_paper_project.py) basado en [paper_spec.template.yaml](../../../magi/schemas/paper_spec.template.yaml):
   ```powershell
   python magi/scripts/init_paper_project.py --project_dir "<carpeta_del_proyecto>" --title "<título>" --venue "<revista>"
   ```
2. Rellena `paper_spec.yaml` únicamente con los requisitos dados por el usuario (sin inventar preferencias no especificadas). Si faltan decisiones críticas de alcance (por ejemplo, régimen físico, axiomas base o revista objetivo), haz **una pregunta concreta** al usuario antes de comenzar.
3. **Compuerta Humana 1 (Alcance):** confirma que la idea central, las hipótesis falsables y los criterios de aceptación en `paper_spec.yaml` están cerrados antes de invertir tiempo en pruebas largas.

### Fase 1 — Núcleo Formal y Numérico Cruzado (Sin redactar aún el manuscrito)

Trabaja en paralelo o secuencialmente según dependencias, respetando la auditoría mutua:
1. **Matemática formal (Lean 4):** formaliza las definiciones, lemas y teoremas clave declarados en `paper_spec.yaml` (`gates.lean`). Requisitos estrictos: `lake build` con código 0, `0 sorry`, sin axiomas no estándar.
2. **Física formal (`Physlib`):** crea o actualiza el puente dimensional/covariante en `physics_verifier/PhysicsAudit/` (`IsDimensionallyCorrect`, signatura métrica, simetrías) y verifícalo con:
   ```powershell
   Push-Location physics_verifier\physlib
   lake env lean "..\PhysicsAudit\<TuPuente>.lean"
   Pop-Location
   ```
3. **Simulación e intervalos certificados (Python):** implementa scripts con `python-flint` (Arb) / `mpmath.iv` y un integrador independiente (`scipy.integrate` / `sympy`), exportando resultados y cotas racionales en JSON para que Lean 4 los audite con `decide`.

### Fase 2 — Compuerta Determinista Nivel 1 (Veto Absoluto)

Antes de redactar o dar por válida una versión del manuscrito, ejecuta:
```powershell
python magi/scripts/run_deterministic_gates.py --spec "<ruta_al_paper_spec.yaml>" --skip-latex
```
- Si el código de salida es distinto de `0` (`VETO_DETERMINISTIC`), **detente** y corrige las pruebas o simulaciones. No pases a redacción con resultados no certificados.

### Fase 3 — Redacción del Manuscrito (`PaperOrchestra` o LaTeX directo)

Según `drafting.engine` en `paper_spec.yaml`:
- **`paper_orchestra_cli`:** sincroniza `raw_materials/idea_sparse.md` y `raw_materials/experimental_log.md` únicamente a partir de resultados certificados en Fase 2 y ejecuta:
  ```powershell
  python paper_writing_cli.py --raw_materials_dir "<raw_materials>" --latex_template_dir "<template>" --output_dir "<output>"
  ```
- **`direct_latex` (por defecto en Antigravity):** redacta directamente el `.tex` usando la clase/plantilla indicada (p. ej. `optica-article.cls` para JOSA) citando exclusivamente ecuaciones, teoremas y cotas verificadas en Fase 2, respetando estrictamente `constraints.max_pages`, `constraints.figure_policy` y `constraints.numeric_density`.
- Compila el PDF y ejecuta la Compuerta Nivel 1 **completa** (incluyendo verificación de páginas, errores y *overfulls* LaTeX):
  ```powershell
  python magi/scripts/run_deterministic_gates.py --spec "<ruta_al_paper_spec.yaml>"
  ```

### Fase 4 — Consejo Adversarial Goldfish MAGI (Nivel 2)

Sigue el skill [`magi-review-council`](../magi-review-council/SKILL.md) para lanzar en paralelo a **MELCHIOR-1**, **BALTHASAR-2** y **CASPER-3** en contexto fresco (`run_workflow` con `magi/workflows/magi_audit_workflow.py`):
- **Ronda 1:** analiza `magi_audit_report.md`.
- Si el veredicto es `VETO_DETERMINISTIC` o `REJECTED_BY_MAGI`:
  - Corrige los `BLOCKER` y `MAJOR` técnicos en código/Lean/LaTeX.
  - Vuelve a correr **Nivel 1 + Nivel 2** (Ronda 2).
  - Respeta el tope `magi.max_review_rounds` (máx. 2–3 rondas). Si persiste un `BLOCKER` o desacuerdo científico entre cámaras, detente y escala a la **Compuerta Humana 2**.
- Si el veredicto es `HUMAN_DECISION_REQUIRED`: presenta las opciones y el conflicto exacto entre cámaras al usuario sin decidir unilateralmente trade-offs científicos.

### Fase 5 — Entrega

Cuando el veredicto sea `APPROVED_BY_MAGI` (Nivel 1 = `PASS` y Consejo Goldfish aprobado sin `BLOCKER`s):
1. Verifica que existan y estén actualizados: PDF final, `tier1_gate_result.json` y `magi_audit_report.md`.
2. Entrega un resumen conciso con enlaces clicables a los artefactos generados y cualquier observación `NIT` remanente.
