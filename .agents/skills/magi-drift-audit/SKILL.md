---
name: magi-drift-audit
description: >-
  Audita divergencias (drift) entre un manuscrito científico (.tex) y sus artefactos
  verificables (pruebas Lean 4, puentes Physlib, scripts Python y archivos JSON de cotas
  certificadas). Adaptación científica de `egm-drift-report`. Úsalo tras editar un .tex
  o modificar código/teoremas para comprobar que documento y evidencia siguen sincronizados.
---

# MAGI Drift Audit (Documento `.tex` ↔ Código / Pruebas)

Inspirado en `egm-drift-report`, este skill detecta silenciosas desincronizaciones entre lo que afirma el manuscrito y lo que realmente demuestran Lean 4, `Physlib` y los scripts numéricos.

## Procedimiento

1. **Identifica los artefactos:** lee `paper_spec.yaml` del proyecto (o pide al usuario las rutas de `.tex`, carpeta Lean, archivos `Physlib`, scripts Python y JSON de resultados).
2. **Delegación Goldfish (contexto fresco):** lanza un subagente `research` de solo lectura usando la persona [melchior_physics_drift.md](../../../magi/personas/melchior_physics_drift.md) en modo **DRIFT-ONLY** pasándole las rutas exactas de:
   - Manuscrito `.tex`
   - Archivos `.lean` (núcleo puro + puente `Physlib`)
   - Scripts `.py` y archivos `.json` de resultados certificados
3. **Vectores obligatorios de *drift*:**
   - **Signos y convenciones métricas:** signatura `(-,+,+,+)` vs `(+,−,−,−)`, factores de $2$, $\pi$, $c$, $\hbar$, $\varepsilon_0$, $\mu_0$.
   - **Enunciados vs. teoremas probados:** afirmaciones en el `.tex` que se presentan como "demostradas en Lean 4 / Physlib" pero que en realidad son más fuertes que el lema formalizado, tienen hipótesis adicionales omitidas en el texto, o están ausentes.
   - **Cifras y cotas:** números, exponentes o anchos de intervalo citados en tablas/texto del `.tex` que difieren de los JSON certificados generados por Python/Arb.
   - **Símbolos y archivos huérfanos:** archivos, scripts o teoremas mencionados por nombre en el `.tex` que no existen o fueron renombrados.
4. **Formato de entrega (*Artifact-First*):**
   - Reporta **únicamente diferencias reales** (o `"No drift detected."` si todo coincide exactamente).
   - Escribe el resultado en `<proyecto>/magi_reports/YYYY-MM-DD_drift_report.md` y comparte el enlace clicable en chat.
