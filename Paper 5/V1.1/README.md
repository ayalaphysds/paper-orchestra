# Paper 5 — Version 1.1: Complete Pen-and-Paper Mathematical Walkthrough

**Companion to:** `Paper 5/V1/main_paper5_pra.pdf` (*Perturbative Wave Optics and Orbital Angular Momentum Mode Dynamics of Ring-Core Fibers in Gravitational Fields and Weak Gravitational Waves*)  
**Author:** Sebastián Ayala (`ayala.phys.ds@gmail.com`)

---

## Purpose

This folder provides a **zero-skipped-steps, pen-and-paper derivation manual** that builds every single numbered equation of Version 1—**Eqs. (1)–(30) and Appendix Eqs. (A1)–(A4)**—from fundamental first principles (Maxwell's curl equations, Bessel's equation, Gordon–Plebański covariant electrodynamics, Lorentz reciprocity, isotropic silica photoelasticity, Johnson's moving-boundary regularization, spatial diffeomorphism covariance, weak-field general-relativistic redshift, Wanser's heat-diffusion equipartition, Marcuse's stochastic coupled-power theory, and the Horodecki Bell–CHSH theorem).

Every algebraic identity, minus sign, factor of $2$, factor of $i$, azimuthal Fourier integral, natural-to-SI unit conversion, and worked numerical substitution is shown explicitly and cross-checked symbolically via SymPy.

---

## Contents

- `V1_1_Step_by_Step_Derivations.tex` — Complete LaTeX source of the pen-and-paper walkthrough monograph.
- `V1_1_Step_by_Step_Derivations.pdf` — Compiled, bookmarked, visually verified PDF manual.
- `verify_walkthrough_identities.py` — Independent SymPy symbolic verification script auditing all core tensor, cylindrical-harmonic, ODE, and Horodecki quantum-channel identities.

---

## Reproduction

```powershell
# 1. Run SymPy symbolic audit of all walkthrough identities
python verify_walkthrough_identities.py

# 2. Recompile the walkthrough PDF (2 passes for Table of Contents & cross-references)
pdflatex V1_1_Step_by_Step_Derivations.tex
pdflatex V1_1_Step_by_Step_Derivations.tex
```
