---
name: magi-review-council
description: >-
  Ejecuta la auditoría híbrida MAGI-EGM de dos niveles sobre un proyecto de artículo:
  Nivel 1 determinista (Lean 4, Physlib, intervalos certificados Python, LaTeX) con veto
  absoluto, seguido del Nivel 2 con 3 subagentes Goldfish frescos en paralelo
  (MELCHIOR-1 Física/Drift, BALTHASAR-2 Editorial/Estándar, CASPER-3 Novedad/Referee).
  Úsalo cuando el usuario pida auditar, revisar o arbitrar un manuscrito con MAGI o EGM.
---

# MAGI Review Council (Nivel 1 Determinista + Nivel 2 Goldfish)

Este skill ejecuta el arbitraje formal + adversarial sobre cualquier proyecto que cuente con un `paper_spec.yaml`.

## Prerrequisitos

- Ruta absoluta o relativa al archivo `paper_spec.yaml` del proyecto (ejemplo de referencia: [haz_de_maldacena_v5.spec.yaml](../../../magi/examples/haz_de_maldacena_v5.spec.yaml)).
- Acceso al tool `run_workflow` (preferido) o `invoke_subagent` con `TypeName="research"` para garantizar contexto fresco y solo lectura.

## Ejecución preferida (vía `run_workflow`)

1. Lanza el workflow determinista + paralelo con `run_workflow`:
   - `ScriptPath`: ruta absoluta a `magi/workflows/magi_audit_workflow.py`
   - `Args`:
     ```json
     {
       "spec_path": "<ruta_al_paper_spec.yaml>",
       "round": 1,
       "run_goldfish_on_veto": false
     }
     ```
   - `Description`: `"MAGI Hybrid Audit (Tier 1 + 3 Goldfish Chambers)"`
2. El workflow ejecutará automáticamente:
   - **Fase Tier 1:** `magi/scripts/run_deterministic_gates.py` (Lean 4 + Physlib + Python Arb/simulaciones + LaTeX) y guardará `tier1_gate_result.json`.
   - **Regla de Veto:** si Tier 1 falla y `run_goldfish_on_veto` es `false`, el workflow detiene la revisión y emite `VETO_DETERMINISTIC`.
   - **Fase Tier 2:** lanza en paralelo 3 agentes de solo lectura (`type_name="research"`) con contexto completamente vacío y esquema JSON validado:
     - [melchior_physics_drift.md](../../../magi/personas/melchior_physics_drift.md)
     - [balthasar_editorial_josa.md](../../../magi/personas/balthasar_editorial_josa.md)
     - [casper_devil_advocate.md](../../../magi/personas/casper_devil_advocate.md)
   - **Agregación y Artefacto:** deduplica hallazgos, calcula el veredicto híbrido y escribe `magi_audit_report.md` en la carpeta `magi_reports/` del proyecto.

## Reglas de decisión MAGI (No modificables por los LLMs)

| Condición | Veredicto | Acción requerida |
| :--- | :--- | :--- |
| Falla cualquier compuerta obligatoria de Nivel 1 | `VETO_DETERMINISTIC` | Corregir Lean/Physlib/Python/LaTeX antes de re-auditar |
| Nivel 1 `PASS`, pero alguna cámara vota `REJECT`, reporta >= 1 `BLOCKER`, o menos de 2/3 aprueban | `REJECTED_BY_MAGI` | Elephant corrige hallazgos y ejecuta nueva ronda (hasta `max_review_rounds`) |
| Nivel 1 `PASS`, 0 `BLOCKER`s, pero alguna cámara solicita escalación científica (`human_escalation_needed: true`) o hay desacuerdo 2-1 con `MAJOR` de alcance | `HUMAN_DECISION_REQUIRED` | Presentar el conflicto al usuario y esperar resolución |
| Nivel 1 `PASS`, 0 `BLOCKER`s, >= 2/3 `APPROVE` sin escalación humana | `APPROVED_BY_MAGI` | Listo para entrega final |

## Fallback manual (si `run_workflow` no está disponible)

1. Corre manualmente `python magi/scripts/run_deterministic_gates.py --spec "<spec_path>"`.
2. Si retorna `0`, invoca en paralelo 3 llamadas `invoke_subagent` con `TypeName="research"`, cada una leyendo su archivo de persona en `magi/personas/`, el estándar `magi/standards/scientific_paper_standard.md`, el `paper_spec.yaml` y los archivos del proyecto.
3. Consolida manualmente el veredicto en `magi_audit_report.md` siguiendo la tabla anterior. **Nunca ejecutes una auditoría Goldfish en el mismo hilo/contexto del Elephant.**
