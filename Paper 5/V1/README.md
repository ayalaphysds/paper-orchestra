# Paper 5 (Version 1 — APS *Physical Review A*, Track A)

**Title:** *Perturbative Wave Optics and Orbital Angular Momentum Mode Dynamics of Ring-Core Fibers in Gravitational Fields and Weak Gravitational Waves*  
**Author:** Sebastián Ayala (`ayala.phys.ds@gmail.com`)

---

## Directory Contents

- `main_paper5_pra.tex` — Complete APS `revtex4-2` (*Physical Review A* two-column) manuscript.
- `references.bib` — Curated, verified BibTeX bibliography.
- `main_paper5_pra.pdf` — Compiled manuscript PDF.
- `rcf_vector_solver.py` — Exact 3-region $8\times 8$ full-vector cylindrical Maxwell eigenmode solver for step-index ring-core fibers (RCFs), solving all 18 fundamental radial modes ($|l|=0\text{--}8$, $m \ge 0$) and their $-m$ mirror partners.
- `grav_perturbation_physics.py` — First-principles covariant Lorentz-reciprocity TT-gauge GW coupled-mode integrals ($k = 0, \pm 1, \pm 2$), bulk photoelasticity, exact Johnson *et al.* (2002) moving-boundary core-ellipticity integrals, Mieling (2021) SMF benchmark, full-vector circular PVB coupling $\eta_{\mathrm{PVB}}$, effective mode area $A_{\mathrm{eff}}$, and Wanser (1992) thermo-optic noise ASD.
- `verify_all_tables.py` — Master verification script that reproduces every benchmark, table entry, selection rule, and CHSH curve, saving the canonical archive `verified_metrics.json`.
- `generate_figures.py` — Publication-grade vector PDF figure generator producing all four manuscript figures in `figures/`.
- `verified_metrics.json` — Canonical JSON archive of all verified numerical results quoted in the manuscript.
- `figures/` — Vector PDF figures (`fig1_vector_rcf_spectrum.pdf`, `fig2_gw_selection_diffeomorphism.pdf`, `fig3_gravites_noise_budget.pdf`, `fig4_quantum_strain_chsh.pdf`).

---

## One-Command Reproduction

Requires Python $\ge 3.10$ with `numpy`, `scipy`, and `matplotlib`, plus a LaTeX distribution (`pdflatex` and `bibtex` with `revtex4-2`).

```powershell
# 1. Run full first-principles solver & verify all tables (writes verified_metrics.json)
python verify_all_tables.py

# 2. Generate all 4 vector PDF figures in figures/
python generate_figures.py

# 3. Compile APS Physical Review A manuscript
pdflatex main_paper5_pra.tex
bibtex main_paper5_pra
pdflatex main_paper5_pra.tex
pdflatex main_paper5_pra.tex
```
