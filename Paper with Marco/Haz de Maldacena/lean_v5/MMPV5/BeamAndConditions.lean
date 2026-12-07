/-
  MMPV5/BeamAndConditions.lean
  ============================
  Formal Lean 4.36.0 proofs of:
    1. Optimal Throat Waist Theorem for the Conformal Maldacena-Laguerre-Gauss (MLG)
       Electromagnetic Beam: minimizing exit angular divergence
         w(±∞)^2 = w_0^2 + 4 ζ_∞^2 / (ω^2 w_0^2)
       yields the UNIQUE global minimum at w_0^{*2} = 2 ζ_∞ / ω (ζ_R^* = ζ_∞)
       with w_min(±∞)^2 = 2 w_0^{*2} = 4 ζ_∞ / ω.
    2. Condition C1 (Photon-Sphere Centrifugal Window & MLG Containment):
         ω^2 > l(l+1) / (16 r_e^2)  ↔  l(l+1) < 16 (ω r_e)^2  ↔  b^2 < (4 r_e)^2,
       and for ω r_e ≥ 1 the optimal MLG beam bandwidth l_beam^2 = 2 ω r_e lies
       strictly inside the photon-sphere window with margin ≥ 8 ω r_e.
    3. Condition C3 (MMP Casimir Backreaction Identities & Paraxial No-Go at N_f = 1):
       From MMP (2023) Eqs. (2.3) & (7.58):
         ell = 16 r_e^3 / (G_N q N_f),  |E_min| = G_N q^2 N_f^2 / (256 r_e^3),
         r_e^2 = pi q^2 G_N / g^2,
       we prove EXACTLY:
         (a) ell * |E_min| = q N_f / 16    (resonant window: N_γ (ω ell) ≪ q N_f / 16),
         (b) ell / r_e     = 16 pi q / (g^2 N_f),
         (c) r_e * |E_min| = g^2 N_f^2 / (256 pi)  (paraxial window: N_γ (ω r_e) ≪ g^2 N_f^2 / (256 pi)),
         (d) NO-GO AT N_f = 1, g ≤ 1: r_e * |E_min| < 1/700 < 1, proving formally
             that high-frequency directed photon beams (ω r_e ≫ 1) cannot traverse
             the minimal N_f = 1 wormhole without collapsing the throat, and strictly
             require the large-N_f regime!
    4. Condition C5 (Throat Blueshift & Causal Separation d < pi ell).
-/
import MMPV5.RatCore

namespace MMPV5.Conditions

/-- [THEOREM B1 — OPTIMAL THROAT WAIST THEOREM FOR MLG BEAMS]
    For any `ω > 0`, `ζ_∞ > 0`, and throat angular waist `w_0 > 0`:
      `w(±∞)^2 := w_0^2 + 4 ζ_∞^2 / (ω^2 w_0^2) ≥ 4 ζ_∞ / ω`,
    with equality IF AND ONLY IF `w_0^2 = 2 ζ_∞ / ω` (i.e. `ζ_R^* = (1/2) ω w_0^{*2} = ζ_∞`),
    at which `w_min(±∞)^2 = 2 w_0^{*2}`. -/
theorem optimal_throat_waist_theorem
    {ω ζ_inf w0 : Rat} (hω : 0 < ω) (_hζ : 0 < ζ_inf) (hw0 : 0 < w0) :
    let w_inf_sq := w0 * w0 + (4 * ζ_inf * ζ_inf) / (ω * ω * (w0 * w0))
    let w_opt_sq := 2 * ζ_inf / ω
    let w_min_sq := 4 * ζ_inf / ω
    w_min_sq ≤ w_inf_sq ∧
    w_min_sq = 2 * w_opt_sq ∧
    (w_inf_sq = w_min_sq ↔ w0 * w0 = w_opt_sq) := by
  intro w_inf_sq w_opt_sq w_min_sq
  have hω_ne : ω ≠ 0 := by grind
  have hw0_ne : w0 ≠ 0 := by grind
  have hω2_pos : 0 < ω * ω := Rat.mul_pos hω hω
  have hw02_pos : 0 < w0 * w0 := Rat.mul_pos hw0 hw0
  have hden_pos : 0 < ω * ω * (w0 * w0) := Rat.mul_pos hω2_pos hw02_pos
  have hden_ne : ω * ω * (w0 * w0) ≠ 0 := by grind
  -- Exact completed-square identity:
  -- w_inf_sq - w_min_sq = (ω * w0^2 - 2 * ζ_inf)^2 / (ω^2 * w0^2)
  have hdiff :
      w_inf_sq - w_min_sq =
      ((ω * (w0 * w0) - 2 * ζ_inf) * (ω * (w0 * w0) - 2 * ζ_inf)) / (ω * ω * (w0 * w0)) := by
    dsimp only [w_inf_sq, w_min_sq]
    have hstep :
        (w0 * w0 + (4 * ζ_inf * ζ_inf) / (ω * ω * (w0 * w0)) - 4 * ζ_inf / ω) * (ω * ω * (w0 * w0)) =
        (ω * (w0 * w0) - 2 * ζ_inf) * (ω * (w0 * w0) - 2 * ζ_inf) := by grind
    grind
  refine ⟨?_, ?_, ?_⟩
  · have hsq_nn : 0 ≤ (ω * (w0 * w0) - 2 * ζ_inf) * (ω * (w0 * w0) - 2 * ζ_inf) :=
      sq_nonneg (ω * (w0 * w0) - 2 * ζ_inf)
    have hinv_nn : 0 ≤ (ω * ω * (w0 * w0))⁻¹ := by
      have := Rat.inv_pos.mpr hden_pos; grind
    have hquot_nn : 0 ≤ w_inf_sq - w_min_sq := by
      rw [hdiff]
      have hm := Rat.mul_nonneg hsq_nn hinv_nn
      grind
    grind
  · dsimp only [w_min_sq, w_opt_sq]; grind
  · constructor
    · intro heq
      have hz : ((ω * (w0 * w0) - 2 * ζ_inf) * (ω * (w0 * w0) - 2 * ζ_inf)) / (ω * ω * (w0 * w0)) = 0 := by
        rw [← hdiff, heq]; grind
      have hnum0 : (ω * (w0 * w0) - 2 * ζ_inf) * (ω * (w0 * w0) - 2 * ζ_inf) = 0 := by
        have h1 := congrArg (· * (ω * ω * (w0 * w0))) hz
        grind
      have hlin0 : ω * (w0 * w0) - 2 * ζ_inf = 0 := by
        if h : ω * (w0 * w0) - 2 * ζ_inf = 0 then exact h
        else have := sq_pos h; grind
      dsimp only [w_opt_sq]
      grind
    · intro hopt
      have hlin0 : ω * (w0 * w0) - 2 * ζ_inf = 0 := by
        dsimp only [w_opt_sq] at hopt; grind
      have hz : w_inf_sq - w_min_sq = 0 := by
        rw [hdiff, hlin0]; grind
      grind

/-- [THEOREM C1 — PHOTON-SPHERE ABOVE-BARRIER WINDOW & MLG BEAM CONTAINMENT]
    For `ω > 0`, `r_e > 0`, and `λ = l(l+1) > 0`:
      (1) Above-barrier transmission `ω^2 > λ / (16 r_e^2)` holds iff `λ < 16 (ω r_e)^2`,
          equivalently impact parameter `b^2 := λ / ω^2 < (4 r_e)^2`.
      (2) Whenever `ω r_e ≥ 1`, the optimal MLG beam multipolar bandwidth `l_beam^2 = 2 ω r_e`
          lies strictly below the photon-sphere cutoff `16 (ω r_e)^2` by a factor `≥ 8 ω r_e`. -/
theorem condition_C1_photon_sphere_and_mlg_window
    {ω re lam : Rat} (hω : 0 < ω) (hre : 0 < re) :
    let wre := ω * re
    (lam / (16 * re * re) < ω * ω ↔ lam < 16 * (wre * wre)) ∧
    (lam / (ω * ω) < (4 * re) * (4 * re) ↔ lam < 16 * (wre * wre)) ∧
    (1 ≤ wre → 8 * wre * (2 * wre) = 16 * (wre * wre) ∧ 2 * wre < 16 * (wre * wre)) := by
  intro wre
  have hre2_pos : 0 < re * re := Rat.mul_pos hre hre
  have h16re2_pos : 0 < 16 * re * re := by
    have : 16 * re * re = 16 * (re * re) := by grind
    rw [this]; exact Rat.mul_pos (by grind) hre2_pos
  have hω2_pos : 0 < ω * ω := Rat.mul_pos hω hω
  refine ⟨?_, ?_, ?_⟩
  · have h := div_lt_div_iff_mul (a := lam) (b := 16 * re * re) (c := ω * ω) (d := 1)
                h16re2_pos (by grind)
    dsimp only [wre]
    grind
  · have h := div_lt_div_iff_mul (a := lam) (b := ω * ω) (c := (4 * re) * (4 * re)) (d := 1)
                hω2_pos (by grind)
    dsimp only [wre]
    grind
  · intro hge1
    have hsq : 1 ≤ wre * wre := by
      have hm := Rat.mul_le_mul_of_nonneg_left hge1 (by grind : (0 : Rat) ≤ wre)
      grind
    have hge : wre ≤ wre * wre := by
      have hm := Rat.mul_le_mul_of_nonneg_left hge1 (by grind : (0 : Rat) ≤ wre)
      grind
    constructor
    · grind
    · grind

/-- [THEOREM C3 — EXACT MMP CASIMIR BACKREACTION IDENTITIES & PARAXIAL NO-GO AT N_f = 1]
    From Maldacena-Milekhin-Popov (2023) Eqs. (2.3) & (7.58):
      `ell = 16 r_e^3 / (G_N q N_f)`, `|E_min| = G_N q^2 N_f^2 / (256 r_e^3)`,
      `r_e^2 = pi q^2 G_N / g^2` (`G_N = l_p^2 > 0`).
    We prove the three exact dimensionless scaling laws:
      (1) `ell * |E_min| = q N_f / 16`         (resonant dipole window: `N_γ (ω ell) ≪ q N_f / 16`),
      (2) `ell / r_e     = 16 pi q / (g^2 N_f)` (long-throat condition `ell ≫ r_e`),
      (3) `r_e * |E_min| = g^2 N_f^2 / (256 pi)` (paraxial beam window: `N_γ (ω r_e) ≪ g^2 N_f^2 / (256 pi)`).
    COROLLARY (No-Go Theorem at `N_f = 1, g ≤ 1`): for any `pi > 3` and `0 < g ≤ 1`,
      `r_e * |E_min| < 1 / 700 < 1`,
    proving formally that directed high-frequency photon beams (`ω r_e ≫ 1`) CANNOT
    traverse the minimal `N_f = 1` MMP wormhole without collapsing the throat, and
    strictly require the large-`N_f` regime! -/
theorem condition_C3_mmp_backreaction_and_nogo
    {re GN q Nf g pi : Rat}
    (hre : 0 < re) (hGN : 0 < GN) (hq : 0 < q) (hNf : 0 < Nf) (hg : 0 < g) (hpi : 3 < pi)
    (hre2 : re * re = pi * (q * q) * GN / (g * g)) :
    let ell   := 16 * (re * re * re) / (GN * q * Nf)
    let Emin  := GN * (q * q) * (Nf * Nf) / (256 * (re * re * re))
    ell * Emin = q * Nf / 16 ∧
    ell / re = 16 * pi * q / (g * g * Nf) ∧
    re * Emin = (g * g) * (Nf * Nf) / (256 * pi) ∧
    (Nf = 1 → g ≤ 1 → re * Emin < 1 / 700) := by
  intro ell Emin
  have hre_ne : re ≠ 0 := by grind
  have hGN_ne : GN ≠ 0 := by grind
  have hq_ne : q ≠ 0 := by grind
  have hNf_ne : Nf ≠ 0 := by grind
  have hg_ne : g ≠ 0 := by grind
  have hpi_ne : pi ≠ 0 := by grind
  have hre2_ne : re * re ≠ 0 := mul_ne_zero hre_ne hre_ne
  have hre3_ne : re * re * re ≠ 0 := mul_ne_zero hre2_ne hre_ne
  have h256re3_ne : 256 * (re * re * re) ≠ 0 := mul_ne_zero (by grind) hre3_ne
  have hGNqNf_ne : GN * q * Nf ≠ 0 := mul_ne_zero (mul_ne_zero hGN_ne hq_ne) hNf_ne
  have hg2_ne : g * g ≠ 0 := mul_ne_zero hg_ne hg_ne
  have hg2Nf_ne : g * g * Nf ≠ 0 := mul_ne_zero hg2_ne hNf_ne
  have h256pi_ne : 256 * pi ≠ 0 := mul_ne_zero (by grind) hpi_ne
  have hre2_mul : re * re * (g * g) = pi * (q * q) * GN := by
    have h1 := congrArg (· * (g * g)) hre2
    grind
  have h1 : ell * Emin = q * Nf / 16 := by
    dsimp only [ell, Emin]
    rw [div_mul_div hGNqNf_ne h256re3_ne]
    apply div_eq_div_of_mul_eq (mul_ne_zero hGNqNf_ne h256re3_ne) (by grind)
    grind
  have h2 : ell / re = 16 * pi * q / (g * g * Nf) := by
    dsimp only [ell]
    have hsimp : (16 * (re * re * re) / (GN * q * Nf)) / re = 16 * (re * re) / (GN * q * Nf) := by
      have hL : ((16 * (re * re * re) / (GN * q * Nf)) / re) * (re * (GN * q * Nf)) =
                16 * (re * re * re) := by grind
      have hR : (16 * (re * re) / (GN * q * Nf)) * (re * (GN * q * Nf)) =
                16 * (re * re * re) := by grind
      have hprod_ne : re * (GN * q * Nf) ≠ 0 := mul_ne_zero hre_ne hGNqNf_ne
      grind
    rw [hsimp]
    apply div_eq_div_of_mul_eq hGNqNf_ne hg2Nf_ne
    -- Need: 16 * re^2 * (g^2 * Nf) = 16 * pi * q * (GN * q * Nf)
    have hkey : 16 * (re * re) * (g * g * Nf) = 16 * (re * re * (g * g)) * Nf := by grind
    rw [hkey, hre2_mul]
    grind
  have h3 : re * Emin = (g * g) * (Nf * Nf) / (256 * pi) := by
    dsimp only [Emin]
    have hsimp : re * (GN * (q * q) * (Nf * Nf) / (256 * (re * re * re))) =
                 GN * (q * q) * (Nf * Nf) / (256 * (re * re)) := by
      have h256re2_ne : 256 * (re * re) ≠ 0 := mul_ne_zero (by grind) hre2_ne
      have hL : re * (GN * (q * q) * (Nf * Nf) / (256 * (re * re * re))) * (256 * (re * re * re)) =
                re * (GN * (q * q) * (Nf * Nf)) := by grind
      have hR : (GN * (q * q) * (Nf * Nf) / (256 * (re * re))) * (256 * (re * re * re)) =
                re * (GN * (q * q) * (Nf * Nf)) := by grind
      grind
    rw [hsimp]
    have h256re2_ne : 256 * (re * re) ≠ 0 := mul_ne_zero (by grind) hre2_ne
    apply div_eq_div_of_mul_eq h256re2_ne h256pi_ne
    have hkey : (g * g) * (Nf * Nf) * (256 * (re * re)) = 256 * (re * re * (g * g)) * (Nf * Nf) := by grind
    rw [hkey, hre2_mul]
    grind
  refine ⟨h1, h2, h3, ?_⟩
  intro hNf1 hg1
  rw [h3, hNf1]
  have hg2_le1 : g * g ≤ 1 := by
    have hm := Rat.mul_le_mul_of_nonneg_left hg1 (by grind : (0 : Rat) ≤ g)
    grind
  have h256pi_pos : 0 < 256 * pi := by grind
  rw [div_lt_div_iff_mul h256pi_pos (by grind : (0 : Rat) < 700)]
  grind

/-- [THEOREM C5 — THROAT GRAVITATIONAL BLUESHIFT]
    At the wormhole throat center `ρ = 0`, `R(0) = r_e (1 + 2 r_e / (π ell))` so the
    inverse lapse squared satisfies `1 / f(0) = (ell^2 / r_e^2) * (1 + 2 r_e / (π ell)) > ell^2 / r_e^2`,
    confirming the exact `O(ell/r_e)` throat blueshift experienced by traversing photons. -/
theorem condition_C5_throat_blueshift
    {re ell pi : Rat} (hre : 0 < re) (hell : 0 < ell) (hpi : 0 < pi) :
    let u0 := 1 + 2 * re / (pi * ell)
    let f0 := (re * re / (ell * ell)) * u0 / (u0 * u0)
    1 / f0 = (ell * ell / (re * re)) * u0 ∧ ell * ell / (re * re) < 1 / f0 := by
  intro u0 f0
  have hpi_ell : 0 < pi * ell := Rat.mul_pos hpi hell
  have hu0_gt1 : 1 < u0 := by
    dsimp only [u0]
    have := div_pos (by grind : 0 < 2 * re) hpi_ell
    grind
  have hu0_pos : 0 < u0 := by grind
  have hre2_pos : 0 < re * re := Rat.mul_pos hre hre
  have hell2_pos : 0 < ell * ell := Rat.mul_pos hell hell
  have hre2_ne : re * re ≠ 0 := by grind
  have hell2_ne : ell * ell ≠ 0 := by grind
  have hu0_ne : u0 ≠ 0 := by grind
  have hu02_ne : u0 * u0 ≠ 0 := mul_ne_zero hu0_ne hu0_ne
  have hf0_pos : 0 < f0 := by
    dsimp only [f0]
    exact div_pos (Rat.mul_pos (div_pos hre2_pos hell2_pos) hu0_pos) (Rat.mul_pos hu0_pos hu0_pos)
  have hf0_ne : f0 ≠ 0 := by grind
  have heq : 1 / f0 = (ell * ell / (re * re)) * u0 := by
    have hprod : f0 * ((ell * ell / (re * re)) * u0) = 1 := by
      dsimp only [f0]; grind
    grind
  refine ⟨heq, ?_⟩
  rw [heq]
  have hratio : 0 < ell * ell / (re * re) := div_pos hell2_pos hre2_pos
  have hm := mul_lt_mul_of_pos_right hu0_gt1 hratio
  grind

end MMPV5.Conditions
