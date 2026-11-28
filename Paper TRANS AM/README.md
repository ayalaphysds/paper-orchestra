# Paper TRANS AM — División Fotónica Determinista Selectiva en Degeneración mediante un Campo Efectivo $X$

Proyecto teórico modular y trazable desarrollado dentro del repositorio `paper-orchestra`, alineado con la colección de referencias de `Paper PVB/V15/` y `Paper 5/`.

## Estructura del directorio

```text
Paper TRANS AM/
├── README.md                              # Índice general y comandos de reproducción
├── 01_viabilidad.md                       # Fase 1: Estudio de viabilidad, límites fundamentales y estrategia
├── 02_preguntas_investigacion.md          # Fase 2: Respuestas sistemáticas a los 5 bloques de investigación
├── 03_modelo_y_calculos.md                # Fase 2 (Anexo): Derivaciones matemáticas paso a paso
├── preprint_trans_am.tex                  # Fase 3: Manuscrito LaTeX completo (2 columnas)
├── preprint_trans_am.pdf                  # Fase 3: Preprint compilado en PDF (0 errores / 0 advertencias)
├── preprint_trans_am.md                   # Fase 3: Versión estructurada en Markdown del preprint
├── references_trans_am.bib                # Bibliografía verificada (repositorio + QED/SPDC/cQED)
├── References/                            # 21 PDFs de acceso abierto (arXiv) descargados y verificados
│   ├── README.md                          # Catálogo anotado de referencias descargadas
│   └── *.pdf
├── Step_by_Step_Derivations/              # Tratado completo desde ecuaciones de Maxwell hasta (E1)–(E8)
│   ├── README.md                          # Mapa de capítulos y comando de compilación
│   ├── Trans_Am_First_Principles_Step_by_Step.tex  # Maestro LaTeX (9 capítulos)
│   ├── Trans_Am_First_Principles_Step_by_Step.pdf  # PDF compilado (0 errores / 0 advertencias)
│   └── chapters/                          # Módulos LaTeX (Partes I, II y III)
├── Curso_Beamer_TRANS_AM/                 # Curso completo en diapositivas Beamer (10 módulos, 16:9)
│   ├── README.md                          # Programa del curso y comando de compilación
│   ├── Curso_TRANS_AM_Beamer.tex          # Maestro Beamer 16:9 con diagramas TikZ y figuras
│   ├── Curso_TRANS_AM_Beamer.pdf          # Diapositivas compiladas (0 errores / 0 desbordamientos)
│   └── slides/                            # 10 módulos didácticos paso a paso (mod01..mod10)
├── figures/
│   ├── fig1_spectral_purging.pdf          # Purga supergaussiana cuártica y cota zeta(4) en cavidad
│   ├── fig2_unitary_rabi_fock.pdf         # Ráfaga unitaria pi/2 vs techo de vacío comprimido (19.25%)
│   ├── fig3_impedance_schmidt.pdf         # Adaptación de impedancia C_nl=1 y compromiso de Schmidt
│   └── fig4_phase_diagram_selectivity.pdf # Diagrama de fase (C_nl, rho) y selectividad n_p=1 vs n_p=2
└── scripts/
    ├── verify_trans_am.py                 # Suite 6/6 de verificación simbólica (SymPy) y numérica (SciPy)
    ├── verify_trans_am_results.json       # Archivo JSON canónico con todas las métricas auditadas
    └── generate_figures_trans_am.py       # Generador de las 4 figuras vectoriales PDF
```

## Reproducción en un solo comando (PowerShell)

```powershell
python "Paper TRANS AM\scripts\verify_trans_am.py"
python "Paper TRANS AM\scripts\generate_figures_trans_am.py"
Push-Location "Paper TRANS AM"; pdflatex preprint_trans_am.tex; bibtex preprint_trans_am; pdflatex preprint_trans_am.tex; pdflatex preprint_trans_am.tex; Pop-Location
```
