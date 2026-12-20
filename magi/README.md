# Sistema MAGI-EGM para `paper-orchestra` (Opción A — Nativa en Antigravity)

Esta capa refactoriza la operación de `paper-orchestra` en un equipo coordinado de **cuatro roles especializados con auditoría cruzada**, inspirado en el **Elephant-Goldfish Model (EGM)** y la arquitectura **MAGI**:

```text
             ┌──────────────────────────────────────────────┐
             │      Usuario: Idea + paper_spec.yaml         │
             └──────────────────────┬───────────────────────┘
                                    ▼
             ┌──────────────────────────────────────────────┐
             │  COORDINADOR ELEPHANT (magi-paper-orchestr.) │
             └──────┬───────────────┬───────────────┬───────┘
                    ▼               ▼               ▼
            ┌──────────────┐ ┌─────────────┐ ┌──────────────┐
            │   Lean 4 +   │ │  Physlib +  │ │PaperOrchestra│
            │    SymPy     │ │ Python Arb  │ │   / LaTeX    │
            └──────┬───────┘ └──────┬──────┘ └──────┬───────┘
                   └────────┬───────┘               │
                            ▼                       │
          ╔═══════════════════════════════════╗     │
          ║ NIVEL 1: COMPUERTA DETERMINISTA   ║◄────┘
          ║  run_deterministic_gates.py       ║
          ║  (VETO ABSOLUTO — sin voto LLM)   ║
          ╚═════════════════╤═════════════════╝
                            │ PASS (EXIT 0)
                            ▼
          ╔═══════════════════════════════════╗
          ║ NIVEL 2: CONSEJO GOLDFISH MAGI    ║
          ║  3 subagentes frescos solo lectura║
          ║  • MELCHIOR-1 (Física + Drift)    ║
          ║  • BALTHASAR-2 (Editorial/JOSA)   ║
          ║  • CASPER-3 (Abogado del Diablo)  ║
          ╚═════════════════╤═════════════════╝
                            ▼
             magi_reports/magi_audit_report.md
```

## Estructura

- `AGENTS.md`: reglas siempre activas del repositorio (invariantes de veto determinista, aislamiento Goldfish y entrega *artifact-first*).
- `.agents/skills/`:
  - `magi-paper-orchestrator/SKILL.md`: flujo completo desde una idea hasta la entrega final.
  - `magi-review-council/SKILL.md`: arbitraje híbrido Nivel 1 + Nivel 2.
  - `magi-drift-audit/SKILL.md`: auditoría de *drift* `.tex` ↔ `.lean` / `Physlib` / `.py` / `.json`.
- `magi/personas/`: prompts aislados de **MELCHIOR-1**, **BALTHASAR-2** y **CASPER-3**.
- `magi/standards/scientific_paper_standard.md`: estándar científico auditable.
- `magi/schemas/paper_spec.template.yaml`: contrato de entrada para nuevos artículos.
- `magi/scripts/init_paper_project.py`: crea un proyecto nuevo listo para MAGI y `paper_writing_cli.py`.
- `magi/scripts/run_deterministic_gates.py`: ejecutor determinista de Nivel 1 (JSON + código de salida).
- `magi/workflows/magi_audit_workflow.py`: script de `run_workflow` que encadena Nivel 1 + Nivel 2 en paralelo y redacta `magi_audit_report.md`.
- `magi/examples/haz_de_maldacena_v5.spec.yaml`: especificación piloto conectada al artículo real *Haz de Maldacena v5*.

## Uso rápido

### 1. Crear un proyecto nuevo desde una idea
```powershell
python magi/scripts/init_paper_project.py `
  --project_dir "Paper Nuevo/Mi Experimento" `
  --title "Título del artículo" `
  --venue "JOSA A" `
  --max_pages 10
```
Edita `paper_spec.yaml` con tu tesis central, hipótesis y restricciones, y dile al agente:
> *"Ejecuta el flujo MAGI sobre `Paper Nuevo/Mi Experimento/paper_spec.yaml`."*

### 2. Correr solo las compuertas deterministas (Nivel 1)
```powershell
python magi/scripts/run_deterministic_gates.py --spec magi/examples/haz_de_maldacena_v5.spec.yaml
```

### 3. Correr la auditoría híbrida completa (Nivel 1 + Consejo MAGI Goldfish)
Pide al agente en Antigravity:
> *"Audita `magi/examples/haz_de_maldacena_v5.spec.yaml` con el consejo MAGI."*

El agente activará `magi-review-council` y lanzará `magi/workflows/magi_audit_workflow.py` mediante `run_workflow`.

### (Opcional) Instalar también el plugin EGM genérico a nivel global
Si además quieres usar los skills generales de `elephant-goldfish-model` (`/egm-brainstorm`, `/egm-draft`, `/egm-review`) en otros repositorios de tu equipo:
```powershell
agy plugin install https://github.com/google/elephant-goldfish-model
```
