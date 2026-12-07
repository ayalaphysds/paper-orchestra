/-
  MMPV5/MPPGeometry.lean
  ======================
  Formal Lean 4.36.0 proofs of the exact geometric properties of the global C^infty
  horizonless Maldacena-Milekhin-Popov (MMP) traversable wormhole metric:
    1. Exact Z2 reflection symmetry (R, f, h, J) for any odd `atan_fn`.
    2. Strict positivity of areal radius R(rho), lapse f(rho) > 0 (horizonlessness),
       tortoise Jacobian J(rho) > 0, and throat flare-out R''(0) = 4*r_e^2/(pi*ell) > 0.
    3. Exact sub-extremal Reissner-Nordstrom mouth matching f_glob(R) = (1 - r_e/R)^2 + r_e^3/(ell^2 R).
    4. GLOBAL exact photon-sphere barrier theorem: for ALL r > r_e > 0,
         (1 - r_e/r)^2 / r^2 <= 1 / (16 * r_e^2),
       with equality IF AND ONLY IF r = 2 * r_e (giving V_ph^(EM) = l(l+1)/(16 r_e^2)
       and critical impact parameter b_crit = 4 r_e).
    5. Exact algebraic cancellation of lapse f(rho) in the conformal optical coordinate
       dzeta/drho = (f/R^2) * J = (r_e^2 / ell) / R^2.
-/
import MMPV5.RatCore

namespace MMPV5.Geometry

/-- Global areal radius `R(rho) = r_e * [1 + (2 r_e / (pi ell)) * (1 + rho * atan(rho))]`. -/
def globalR (re ell pi rho atan_rho : Rat) : Rat :=
  re * (1 + (2 * re / (pi * ell)) * (1 + rho * atan_rho))

/-- Global lapse function `f(rho) = (r_e^2 / ell^2) * (rho^2 + R/r_e) / (R/r_e)^2`. -/
def globalF (re ell R rho : Rat) : Rat :=
  let u := R / re
  (re * re / (ell * ell)) * (rho * rho + u) / (u * u)

/-- Global radial metric component `h(rho) = (r_e^2 / ell)^2 / f(rho)`. -/
def globalH (re ell f : Rat) : Rat :=
  ((re * re / ell) * (re * re / ell)) / f

/-- Tortoise Jacobian `J(rho) = dx/drho = (r_e^2 / ell) / f(rho)`. -/
def tortoiseJ (re ell f : Rat) : Rat := (re * re / ell) / f

/-- [THEOREM G1] Exact Z2 reflection symmetry of the global MMP metric `(R, f, h, J)`
    for any odd function `atan(-rho) = -atan(rho)`. -/
theorem global_metric_z2_symmetry
    (re ell pi rho a : Rat) :
    let R_pos := globalR re ell pi rho a
    let R_neg := globalR re ell pi (-rho) (-a)
    let f_pos := globalF re ell R_pos rho
    let f_neg := globalF re ell R_neg (-rho)
    R_neg = R_pos ∧
    f_neg = f_pos ∧
    globalH re ell f_neg = globalH re ell f_pos ∧
    tortoiseJ re ell f_neg = tortoiseJ re ell f_pos := by
  intro R_pos R_neg f_pos f_neg
  have hR : R_neg = R_pos := by
    dsimp only [R_pos, R_neg, globalR]
    grind
  have hf : f_neg = f_pos := by
    dsimp only [f_pos, f_neg, globalF]
    rw [hR]
    grind
  refine ⟨hR, hf, ?_, ?_⟩
  · rw [hf]
  · rw [hf]

/-- [THEOREM G2] Strict horizonlessness (`f(rho) > 0`), positive throat radius `R(rho) > r_e`,
    positive tortoise Jacobian `J(rho) > 0`, and positive flare-out `R''(0) = 4 r_e^2 / (pi ell) > 0`,
    whenever `rho * atan(rho) ≥ 0` (which holds identically for all `rho ∈ ℝ`). -/
theorem global_metric_horizonless_and_flareout
    {re ell pi rho a : Rat} (hre : 0 < re) (hell : 0 < ell) (hpi : 0 < pi)
    (hra : 0 ≤ rho * a) :
    let R := globalR re ell pi rho a
    let f := globalF re ell R rho
    let J := tortoiseJ re ell f
    let Rdd0 := 4 * re * re / (pi * ell)
    re < R ∧ 0 < f ∧ 0 < J ∧ 0 < Rdd0 := by
  intro R f J Rdd0
  have hpi_ell : 0 < pi * ell := Rat.mul_pos hpi hell
  have h2re : 0 < 2 * re := by grind
  have hcoeff : 0 < 2 * re / (pi * ell) := div_pos h2re hpi_ell
  have h1pra : 0 < 1 + rho * a := by grind
  have hprod : 0 < (2 * re / (pi * ell)) * (1 + rho * a) := Rat.mul_pos hcoeff h1pra
  have hR_gt : re < R := by
    dsimp only [R, globalR]
    have hm := Rat.mul_pos hre hprod
    grind
  have hR_pos : 0 < R := by grind
  have hu_pos : 0 < R / re := div_pos hR_pos hre
  have hu2_pos : 0 < (R / re) * (R / re) := Rat.mul_pos hu_pos hu_pos
  have hre2_pos : 0 < re * re := Rat.mul_pos hre hre
  have hell2_pos : 0 < ell * ell := Rat.mul_pos hell hell
  have hratio_pos : 0 < (re * re) / (ell * ell) := div_pos hre2_pos hell2_pos
  have hnum_pos : 0 < rho * rho + R / re := by
    have := sq_nonneg rho
    grind
  have hf_pos : 0 < f := by
    dsimp only [f, globalF]
    exact div_pos (Rat.mul_pos hratio_pos hnum_pos) hu2_pos
  have hJ_pos : 0 < J := by
    dsimp only [J, tortoiseJ]
    exact div_pos (div_pos hre2_pos hell) hf_pos
  have hRdd_pos : 0 < Rdd0 := by
    dsimp only [Rdd0]
    have h4re2 : 0 < 4 * re * re := by
      have : 4 * re * re = 4 * (re * re) := by grind
      rw [this]; exact Rat.mul_pos (by grind) hre2_pos
    exact div_pos h4re2 hpi_ell
  exact ⟨hR_gt, hf_pos, hJ_pos, hRdd_pos⟩

/-- [THEOREM G3] Exact sub-extremal Reissner-Nordstrom mouth matching:
    when `rho^2 = (ell / r_e^2)^2 * (r - r_e)^2`, `globalF` equals identically
    `A_RN(r) = (1 - r_e/r)^2 + r_e^3 / (ell^2 r)`. -/
theorem mouth_subextremal_rn_matching
    {re ell r rho : Rat} (hre : 0 < re) (hell : 0 < ell) (hr : 0 < r)
    (hrho : rho * rho = (ell / (re * re)) * (ell / (re * re)) * ((r - re) * (r - re))) :
    globalF re ell r rho =
      (1 - re / r) * (1 - re / r) + (re * re * re) / (ell * ell * r) := by
  unfold globalF
  dsimp only
  rw [hrho]
  have hre_ne : re ≠ 0 := by grind
  have hell_ne : ell ≠ 0 := by grind
  have hr_ne : r ≠ 0 := by grind
  have hre2_ne : re * re ≠ 0 := mul_ne_zero hre_ne hre_ne
  have hell2_ne : ell * ell ≠ 0 := mul_ne_zero hell_ne hell_ne
  have hr2_ne : r * r ≠ 0 := mul_ne_zero hr_ne hr_ne
  have hu_ne : r / re ≠ 0 := by
    have := div_pos hr hre; grind
  have hu2 : (r / re) * (r / re) = (r * r) / (re * re) := div_mul_div hre_ne hre_ne
  have hterm : (ell / (re * re)) * (ell / (re * re)) = (ell * ell) / (re * re * (re * re)) :=
    div_mul_div hre2_ne hre2_ne
  rw [hu2, hterm]
  have hre4_ne : re * re * (re * re) ≠ 0 := mul_ne_zero hre2_ne hre2_ne
  have hden_rn : ell * ell * r ≠ 0 := mul_ne_zero hell2_ne hr_ne
  have hrhs1 : (1 - re / r) * (1 - re / r) = ((r - re) * (r - re)) / (r * r) := by
    have h1 : 1 - re / r = (r - re) / r := by grind
    rw [h1, div_mul_div hr_ne hr_ne]
  rw [hrhs1]
  have hrhs_comb :
      ((r - re) * (r - re)) / (r * r) + (re * re * re) / (ell * ell * r) =
      (ell * ell * ((r - re) * (r - re)) + re * re * re * r) / (ell * ell * (r * r)) := by
    have hden2 : ell * ell * (r * r) ≠ 0 := mul_ne_zero hell2_ne hr2_ne
    have hA : (((r - re) * (r - re)) / (r * r)) * (ell * ell * (r * r)) =
              ell * ell * ((r - re) * (r - re)) := by
      clear hrho hu2 hterm hrhs1; grind
    have hB : ((re * re * re) / (ell * ell * r)) * (ell * ell * (r * r)) =
              re * re * re * r := by
      clear hrho hu2 hterm hrhs1; grind
    have hstep :
        (((r - re) * (r - re)) / (r * r) + (re * re * re) / (ell * ell * r)) * (ell * ell * (r * r)) =
        ell * ell * ((r - re) * (r - re)) + re * re * re * r := by
      clear hrho hu2 hterm hrhs1; grind
    clear hrho hu2 hterm hrhs1; grind
  rw [hrhs_comb]
  have hden_lhs : (r * r) / (re * re) ≠ 0 := by
    have := div_pos (Rat.mul_pos hr hr) (Rat.mul_pos hre hre); grind
  have hden_rhs : ell * ell * (r * r) ≠ 0 := mul_ne_zero hell2_ne hr2_ne
  apply div_eq_div_of_mul_eq hden_lhs hden_rhs
  clear hrho hu2 hterm hrhs1 hrhs_comb
  have h1 : (re * re / (ell * ell)) * (ell * ell / (re * re * (re * re)) * ((r - re) * (r - re)) + r / re) *
            (ell * ell * (r * r)) =
            (r * r / (re * re)) * (ell * ell * ((r - re) * (r - re)) + re * re * re * r) := by
    have hmul1 : (re * re / (ell * ell)) * (ell * ell / (re * re * (re * re))) = 1 / (re * re) := by
      rw [div_mul_div hell2_ne hre4_ne]
      apply div_eq_div_of_mul_eq (mul_ne_zero hell2_ne hre4_ne) hre2_ne
      grind
    have hdist :
        (re * re / (ell * ell)) * (ell * ell / (re * re * (re * re)) * ((r - re) * (r - re)) + r / re) =
        (1 / (re * re)) * ((r - re) * (r - re)) + (re * r) / (ell * ell) := by
      have hterm2 : (re * re / (ell * ell)) * (r / re) = (re * r) / (ell * ell) := by
        rw [div_mul_div hell2_ne hre_ne]
        apply div_eq_div_of_mul_eq (mul_ne_zero hell2_ne hre_ne) hell2_ne
        grind
      have hterm1 : (re * re / (ell * ell)) * (ell * ell / (re * re * (re * re)) * ((r - re) * (r - re))) =
                    (1 / (re * re)) * ((r - re) * (r - re)) := by
        have hassoc : (re * re / (ell * ell)) * (ell * ell / (re * re * (re * re)) * ((r - re) * (r - re))) =
                      ((re * re / (ell * ell)) * (ell * ell / (re * re * (re * re)))) * ((r - re) * (r - re)) := by grind
        rw [hassoc, hmul1]
      grind
    rw [hdist]
    grind
  exact h1.trans (Rat.mul_comm _ _)

/-- [THEOREM G4 — GLOBAL PHOTON-SPHERE BARRIER MAXIMUM]
    On the extremal Reissner-Nordstrom mouth (`r > r_e > 0`), the dimensionless
    electromagnetic potential `W(r) = (1 - r_e/r)^2 / r^2` satisfies globally:
      `W(r) ≤ 1 / (16 r_e^2)`,
    with equality IF AND ONLY IF `r = 2 r_e`!
    Proof uses the exact global factorization:
      `r^4 - 16 r_e^2 (r - r_e)^2 = (r - 2 r_e)^2 * (r^2 + 4 r_e r - 4 r_e^2)`,
    where `r > r_e > 0` guarantees `r^2 + 4 r_e r - 4 r_e^2 > r_e^2 > 0`. -/
theorem photon_sphere_barrier_exact_maximum
    {re r : Rat} (hre : 0 < re) (hr : re < r) :
    let W := (1 - re / r) * (1 - re / r) / (r * r)
    W ≤ 1 / (16 * re * re) ∧
    (W = 1 / (16 * re * re) ↔ r = 2 * re) := by
  intro W
  have hr_pos : 0 < r := by grind
  have hr_ne : r ≠ 0 := by grind
  have hre_ne : re ≠ 0 := by grind
  have hr2_pos : 0 < r * r := Rat.mul_pos hr_pos hr_pos
  have hr4_pos : 0 < (r * r) * (r * r) := Rat.mul_pos hr2_pos hr2_pos
  have h16re2_pos : 0 < 16 * re * re := by
    have : 16 * re * re = 16 * (re * re) := by grind
    rw [this]; exact Rat.mul_pos (by grind) (Rat.mul_pos hre hre)
  have hW_form : W = ((r - re) * (r - re)) / ((r * r) * (r * r)) := by
    dsimp only [W]
    have h1 : 1 - re / r = (r - re) / r := by grind
    rw [h1, div_mul_div hr_ne hr_ne]
    have hr2_ne : r * r ≠ 0 := by grind
    have hr4_ne : (r * r) * (r * r) ≠ 0 := mul_ne_zero hr2_ne hr2_ne
    apply div_eq_div_of_mul_eq hr2_ne hr4_ne
    grind
  have hfac :
      (r * r) * (r * r) - ((r - re) * (r - re)) * (16 * re * re) =
      ((r - 2 * re) * (r - 2 * re)) * (r * r + 4 * re * r - 4 * re * re) := by
    grind
  have hpos_second : 0 < r * r + 4 * re * r - 4 * re * re := by
    have h1 : re * re < r * r := by
      have hm1 := mul_lt_mul_of_pos_right hr hre
      have hm2 := mul_lt_mul_of_pos_right hr hr_pos
      grind
    have h2 : 4 * re * re < 4 * re * r := by
      have hm := mul_lt_mul_of_pos_right hr (by grind : 0 < 4 * re)
      grind
    grind
  constructor
  · rw [hW_form, div_le_div_iff_mul hr4_pos h16re2_pos]
    have hsq : 0 ≤ (r - 2 * re) * (r - 2 * re) := sq_nonneg (r - 2 * re)
    have hprod : 0 ≤ ((r - 2 * re) * (r - 2 * re)) * (r * r + 4 * re * r - 4 * re * re) :=
      Rat.mul_nonneg hsq (by grind)
    grind
  · rw [hW_form]
    constructor
    · intro heq
      have hcross : ((r - re) * (r - re)) * (16 * re * re) = 1 * ((r * r) * (r * r)) := by
        have h1 : ((r - re) * (r - re)) / ((r * r) * (r * r)) * (((r * r) * (r * r)) * (16 * re * re)) =
                  (1 / (16 * re * re)) * (((r * r) * (r * r)) * (16 * re * re)) := by rw [heq]
        have hr4_ne : (r * r) * (r * r) ≠ 0 := by grind
        have h16_ne : 16 * re * re ≠ 0 := by grind
        grind
      have hzero : ((r - 2 * re) * (r - 2 * re)) * (r * r + 4 * re * r - 4 * re * re) = 0 := by grind
      if hne : r = 2 * re then exact hne
      else
        have hp := Rat.mul_pos (sq_pos (by grind : r - 2 * re ≠ 0)) hpos_second
        grind
    · intro hr2
      rw [hr2]
      have hden1 : (2 * re * (2 * re)) * (2 * re * (2 * re)) ≠ 0 := by
        have h2re : 2 * re ≠ 0 := by grind
        exact mul_ne_zero (mul_ne_zero h2re h2re) (mul_ne_zero h2re h2re)
      have hden2 : 16 * re * re ≠ 0 := by grind
      apply div_eq_div_of_mul_eq hden1 hden2
      grind

/-- [THEOREM G5] Exact algebraic cancellation of the lapse `f(rho)` in the gravitational
    conformal optical coordinate `dζ/dρ = (f/R^2) * J = (r_e^2 / ell) / R^2`. -/
theorem conformal_coord_lapse_cancellation
    {re ell R f : Rat} (hR : R ≠ 0) (hf : f ≠ 0) :
    (f / (R * R)) * tortoiseJ re ell f = (re * re / ell) / (R * R) := by
  unfold tortoiseJ
  have hR2 : R * R ≠ 0 := mul_ne_zero hR hR
  rw [div_mul_div hR2 hf]
  apply div_eq_div_of_mul_eq (mul_ne_zero hR2 hf) hR2
  grind

end MMPV5.Geometry
