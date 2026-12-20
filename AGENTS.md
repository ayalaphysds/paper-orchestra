---
description: Reglas operativas MAGI-EGM para el repositorio paper-orchestra (jerarquía de veto determinista, protocolo Elephant-Goldfish y coordinación de redactores y verificadores).
---

# Protocolo MAGI-EGM de `paper-orchestra`

Este repositorio opera bajo una arquitectura híbrida de cuatro componentes inspirada en el **Elephant-Goldfish Model (EGM)** y en una matriz de arbitraje **MAGI** de dos niveles:

1. **Redactor (`PaperOrchestra` / LaTeX):** `paper_writing_cli.py`, `methods/`, plantillas JOSA/Optica (`optica-article.cls`).
2. **Auditor Matemático (Nivel 1 — Determinista):** Lean 4.36.0 (`lake build`, `0 sorry`, `0` axiomas no estándar) + SymPy.
3. **Auditor Físico y Numérico (Nivel 1 — Determinista):** `Physlib` (`physics_verifier/physlib/`, `IsDimensionallyCorrect`, covarianza/signatura) + aritmética de intervalos certificados (`python-flint` Arb + `mpmath.iv`) + integradores numéricos independientes.
4. **Árbitro y Coordinador MAGI-EGM:**
   - **Elephant (agente principal):** mantiene el contexto del proyecto, el contrato `paper_spec.yaml`, el historial de decisiones y aplica las correcciones.
   - **Consejo Goldfish MAGI (Nivel 2 — 3 cámaras independientes, solo lectura, contexto cero):**
     - **MELCHIOR-1:** Físico teórico y auditor de *drift* (`.tex` ↔ `.lean` / `Physlib` / `.py` / `.json`).
     - **BALTHASAR-2:** Arquitecto editorial y cumplimiento de criterios de revista (`paper_spec.yaml`).
     - **CASPER-3:** Abogado del diablo, árbitro de novedad, casos límite y teoremas *no-go*.

---

## Invariantes No Negociables

1. **Veto Absoluto de Nivel 1 (Sin votación LLM sobre teoremas ni cotas):**
   - Ningún voto mayoritario de LLMs puede anular un fallo de Lean 4, `Physlib`, intervalos certificados (`python-flint` / `mpmath.iv`), tests numéricos o compilación LaTeX.
   - Si `magi/scripts/run_deterministic_gates.py` retorna código distinto de 0 (`VETO_DETERMINISTIC`), el manuscrito **no puede aprobarse ni avanzar de fase** hasta corregir la causa raíz.
2. **Aislamiento Real Goldfish (Cero auto-auditoría):**
   - El agente Elephant que redactó una sección o una derivación **no puede certificar su propia revisión cualitativa**.
   - Toda auditoría de Nivel 2 debe delegarse a subagentes frescos de solo lectura (`run_workflow` con `magi/workflows/magi_audit_workflow.py`, o `invoke_subagent` en paralelo con `type_name="research"`).
3. **Auditoría Cruzada Obligatoria entre Programas:**
   - Python/Arb exporta cotas racionales certificadas → Lean 4 las verifica en el núcleo (`decide`).
   - Lean 4 y `Physlib` fijan convenciones, unidades e identidades → MELCHIOR-1 audita que el `.tex` no tenga *drift* respecto a esos archivos.
   - `PaperOrchestra` / LaTeX redacta bajo `paper_spec.yaml` → BALTHASAR-2 y CASPER-3 auditan cumplimiento y rigor científico.
4. **Rigor Adversarial (Cero condescendencia):**
   - Reportar primero errores, vacíos, hipótesis ocultas y riesgos antes de los méritos.
   - No usar adjetivos aduladores ni afirmar que un cálculo "está verificado" sin salida ejecutable que lo respalde.
5. **Compuertas Humanas y Bucle Acotado:**
   - Acotar los ciclos de corrección Goldfish a un máximo de `max_review_rounds` definido en `paper_spec.yaml` (por defecto `2`, nunca más de `3`).
   - Detener y escalar al usuario ante bifurcaciones físicas de fondo, contradicciones con `paper_spec.yaml` o desacuerdos irreconciliables entre cámaras sobre alcance científico.
6. **Entrega Basada en Artefactos (*Artifact-First*):**
   - Los informes de auditoría MAGI (`magi_audit_report.md`), reportes de *drift* (`drift_report.md`) y resultados deterministas (`tier1_gate_result.json`) se guardan siempre como archivos en la carpeta del proyecto antes de resumir el veredicto en el chat.
