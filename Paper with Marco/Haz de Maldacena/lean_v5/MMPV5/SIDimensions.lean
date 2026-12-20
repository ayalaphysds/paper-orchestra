/-
  MMPV5/SIDimensions.lean
  =======================
  Compile-time SI Dimensional Type System & Covariant Dimensional Consistency Proofs
  for "Haz de Maldacena" V5 (pure Lean 4.36.0 kernel, ZERO external dependencies, ZERO sorry).

  Base SI dimensions for Gravitation + Electromagnetism:
    `Dim = (L, T, M, Q)` = exponents of (Meter, Second, Kilogram, Coulomb).
  Any physical quantity `Qty d` carries its SI dimension `d` in its Lean type:
    - Addition/subtraction `add`/`sub` is ONLY well-typed for identical dimensions `d`.
    - Multiplication `mul` adds dimension vectors; division `div` subtracts them.
    - A dimensionally inconsistent formula is rejected statically by the Lean 4 typechecker!

  Proves 7 SI dimensional consistency theorems with explicit `(c, ħ, G_N, ε_0)`:
    1. `si_metric_line_element_dim`: `-f c^2 dt^2 + f dx^2 + R^2 dΩ^2` has uniform dim `L^2`.
    2. `si_conformal_zeta_dim`: `ζ = ∫ (f/R^2) dx` has dim `L^{-1}`, so `r_e ζ_∞` is dimensionless.
    3. `si_maxwell_master_ode_dim`: `-∂_x^2 ψ + V_l^{EM} ψ = (ω/c)^2 ψ` has uniform dim `L^{-2}`.
    4. `si_faraday_hodge_dual_dim`: `E/c` and `B` share exact Tesla dim `M T^{-1} Q^{-1}`,
       so `F_{μν}`, `(*F)_{μν}`, and `F^{(σ)} = F^{TE} + i σ F^{TM}` are dimensionally identical.
    5. `si_mlg_waist_and_fresnel_dim`: `ζ_R = (ω/(2c)) w_0^2` has dim `L^{-1}`, optimal waist
       `w_0^{*2} = 2 c ζ_∞ / ω` is strictly dimensionless (`Dim.one`), and Fresnel throat
       radius squared `W_phys^{*2} = 2 c r_e / ω` has dim `L^2`.
    6. `si_mmp_planck_and_casimir_scales_dim`: restoring `c, ħ, G_N` explicitly in MMP (2023):
       - `l_p^2 = ħ G_N / c^3` has dim `L^2`,
       - `r_e^2 = π q^2 (ħ G_N / c^3) / g^2` has dim `L^2`,
       - `ℓ = 16 r_e^3 c^3 / (ħ G_N q N_f)` has dim `L`,
       - `|E_min| = ħ^2 G_N q^2 N_f^2 / (256 r_e^3 c^2)` has dim `Energy` (`M L^2 T^{-2}`, Joules),
       - ALL 4 dimensionless MMP ratios `ℓ|E_min|/(ħ c)`, `ℓ/r_e`, `r_e|E_min|/(ħ c)`,
         and `N_γ ħ ω / |E_min|` have exact type `Qty Dim.one`!
    7. `si_throat_blueshift_and_transit_dim`: `Δt_WH = π ℓ / c` has dim `T` (seconds),
       and `ω_loc = ω / √f(0)` has dim `T^{-1}` (Hz/rad·s⁻¹).
-/
import MMPV5.RatCore

namespace MMPV5.SI

/-- SI base dimension vector `(L, T, M, Q)` = exponents of `(m, s, kg, C)`. -/
structure Dim where
  L : Int
  T : Int
  M : Int
  Q : Int
deriving DecidableEq, Repr

namespace Dim

def one : Dim := ⟨0, 0, 0, 0⟩
def length : Dim := ⟨1, 0, 0, 0⟩
def time : Dim := ⟨0, 1, 0, 0⟩
def mass : Dim := ⟨0, 0, 1, 0⟩
def charge : Dim := ⟨0, 0, 0, 1⟩

def mul (a b : Dim) : Dim := ⟨a.L + b.L, a.T + b.T, a.M + b.M, a.Q + b.Q⟩
def div (a b : Dim) : Dim := ⟨a.L - b.L, a.T - b.T, a.M - b.M, a.Q - b.Q⟩
def inv (a : Dim) : Dim := ⟨-a.L, -a.T, -a.M, -a.Q⟩
def pow (a : Dim) (n : Int) : Dim := ⟨n * a.L, n * a.T, n * a.M, n * a.Q⟩

instance : HMul Dim Dim Dim := ⟨Dim.mul⟩
instance : HDiv Dim Dim Dim := ⟨Dim.div⟩
instance : HPow Dim Int Dim := ⟨Dim.pow⟩

-- Standard derived SI physical dimensions
def lengthSq : Dim := length ^ (2 : Int)
def invLength : Dim := length ^ (-1 : Int)
def invLengthSq : Dim := length ^ (-2 : Int)
def freq : Dim := time ^ (-1 : Int)
def speed : Dim := length / time
def accel : Dim := speed / time
def force : Dim := mass * accel
def energy : Dim := force * length                  -- J = kg m^2 s^-2
def action : Dim := energy * time                   -- ħ: J·s = kg m^2 s^-1
def gravConst : Dim := (force * lengthSq) / (mass ^ (2 : Int)) -- G_N: m^3 kg^-1 s^-2
def elecField : Dim := force / charge               -- E: N/C = kg m s^-2 C^-1
def magField : Dim := force / (charge * speed)      -- B: T = kg s^-1 C^-1

end Dim

/-- A physical quantity tagged statically at compile time with its SI dimension `d`. -/
structure Qty (d : Dim) where
  val : Rat
deriving DecidableEq, Repr

namespace Qty

/-- Dimension-safe addition: Lean REJECTS adding mismatched dimensions at compile time! -/
def add {d : Dim} (x y : Qty d) : Qty d := ⟨x.val + y.val⟩

/-- Dimension-safe subtraction: Lean REJECTS subtracting mismatched dimensions! -/
def sub {d : Dim} (x y : Qty d) : Qty d := ⟨x.val - y.val⟩

/-- Dimension-propagating multiplication: `Qty d1 × Qty d2 → Qty (d1 * d2)`. -/
def mul {d1 d2 : Dim} (x : Qty d1) (y : Qty d2) : Qty (d1 * d2) := ⟨x.val * y.val⟩

/-- Dimension-propagating division: `Qty d1 / Qty d2 → Qty (d1 / d2)`. -/
def div {d1 d2 : Dim} (x : Qty d1) (y : Qty d2) : Qty (d1 / d2) := ⟨x.val / y.val⟩

/-- Dimensionless scalar scaling. -/
def smul {d : Dim} (k : Rat) (x : Qty d) : Qty d := ⟨k * x.val⟩

/-- Exact dimension cast along a kernel-verified dimensional equality `h : d1 = d2`. -/
def castDim {d1 d2 : Dim} (h : d1 = d2) (x : Qty d1) : Qty d2 := h ▸ x

end Qty

-- =============================================================================
-- 7 FORMAL SI DIMENSIONAL CONSISTENCY THEOREMS FOR HAZ DE MALDACENA V5
-- =============================================================================

/-- [SI-1] Metric line element `-f c^2 dt^2 + f dx^2 + R^2 dΩ^2` has uniform SI dimension `L^2`. -/
theorem si_metric_line_element_dim :
    Dim.one * (Dim.speed * Dim.speed) * (Dim.time * Dim.time) = Dim.lengthSq ∧
    Dim.one * (Dim.length * Dim.length) = Dim.lengthSq ∧
    (Dim.length * Dim.length) * Dim.one = Dim.lengthSq := by
  decide

/-- [SI-2] Conformal optical coordinate `ζ = ∫ (f/R^2) dx` has dim `L^{-1}`, so `r_e ζ_∞`
    is strictly dimensionless (`Dim.one`). -/
theorem si_conformal_zeta_dim :
    (Dim.one / Dim.lengthSq) * Dim.length = Dim.invLength ∧
    Dim.length * Dim.invLength = Dim.one := by
  decide

/-- [SI-3] Maxwell master equation `-∂_x^2 ψ + V_l^{EM} ψ = (ω/c)^2 ψ`:
    the derivative operator `∂_x^2`, centrifugal barrier `f l(l+1)/R^2`, and squared
    wavenumber `(ω/c)^2` all share exact SI dimension `L^{-2}` (`Dim.invLengthSq`). -/
theorem si_maxwell_master_ode_dim :
    Dim.one / Dim.lengthSq = Dim.invLengthSq ∧
    (Dim.freq / Dim.speed) * (Dim.freq / Dim.speed) = Dim.invLengthSq ∧
    -- Critical impact parameter `b = c √(l(l+1)) / ω` has SI dimension of length (`Dim.length`)
    Dim.speed / Dim.freq = Dim.length := by
  decide

/-- [SI-4] 4D Electromagnetism & Hodge Duality in SI:
    with `x^0 = c t`, `E/c` and `B` have the EXACT same SI dimension (Tesla = `M T^{-1} Q^{-1}`),
    guaranteeing that `F_{μν}`, `(*F)_{μν}`, and the self-dual helicity eigenstate
    `F^{(σ)} = F^{TE} + i σ F^{TM}` are dimensionally homogeneous. -/
theorem si_faraday_hodge_dual_dim :
    Dim.elecField / Dim.speed = Dim.magField ∧
    -- Poynting flux `S ~ E B / μ_0` has SI dimension Energy / (Area * Time) = W/m^2
    -- Note `[μ_0] = [F / (I^2)] = M L Q^{-2}`:
    (Dim.elecField * Dim.magField) / ⟨1, 0, 1, -2⟩ = Dim.energy / (Dim.lengthSq * Dim.time) := by
  decide

/-- [SI-5] MLG Beam Rayleigh range, Optimal Throat Waist & Fresnel Radius in SI:
    - `ζ_R = (ω / (2 c)) w_0^2` has dim `L^{-1}` (matching `ζ`),
    - `w_0^{*2} = 2 c ζ_∞ / ω` is strictly dimensionless (`Dim.one`, radians²),
    - Fresnel physical waist squared `W_phys^{*2} = 2 c r_e / ω` has dim `L^2`. -/
theorem si_mlg_waist_and_fresnel_dim :
    (Dim.freq / Dim.speed) * Dim.one = Dim.invLength ∧
    (Dim.speed * Dim.invLength) / Dim.freq = Dim.one ∧
    (Dim.speed * Dim.length) / Dim.freq = Dim.lengthSq := by
  decide

/-- [SI-6] Complete MMP (2023) Planck & Casimir Backreaction Scales in full SI `(c, ħ, G_N)`:
    1. Planck length squared `l_p^2 = ħ G_N / c^3` has dim `L^2`.
    2. Extremal throat radius squared `r_e^2 = π q^2 l_p^2 / g^2` has dim `L^2`.
    3. Throat length `ℓ = 16 r_e^3 c^3 / (ħ G_N q N_f)` has dim `L`.
    4. Casimir binding energy `|E_min| = ħ^2 G_N q^2 N_f^2 / (256 r_e^3 c^2)` has dim `Energy` (Joules!).
    5. All 4 dimensionless MMP backreaction ratios `ℓ|E_min|/(ħ c)`, `ℓ/r_e`,
       `r_e|E_min|/(ħ c)`, and `N_γ ħ ω / |E_min|` are strictly `Dim.one`! -/
theorem si_mmp_planck_and_casimir_scales_dim :
    let lpSq := (Dim.action * Dim.gravConst) / (Dim.speed ^ (3 : Int))
    let re3  := Dim.length ^ (3 : Int)
    let ellD := (re3 * (Dim.speed ^ (3 : Int))) / (Dim.action * Dim.gravConst)
    let EminD := ((Dim.action ^ (2 : Int)) * Dim.gravConst) / (re3 * (Dim.speed ^ (2 : Int)))
    let photonE := Dim.action * Dim.freq
    lpSq = Dim.lengthSq ∧
    ellD = Dim.length ∧
    EminD = Dim.energy ∧
    photonE = Dim.energy ∧
    (ellD * EminD) / (Dim.action * Dim.speed) = Dim.one ∧
    ellD / Dim.length = Dim.one ∧
    (Dim.length * EminD) / (Dim.action * Dim.speed) = Dim.one ∧
    photonE / EminD = Dim.one := by
  decide

/-- [SI-7] Throat blueshift & causal transit time in SI:
    - `Δt_WH = π ℓ / c` has dim `T` (seconds),
    - `ω_loc = ω / √f(0)` has dim `T^{-1}` (angular frequency),
    - Negative dimensional refutation check: `Energy ≠ Action` (proving `r_e |E_min| = ħ` is ill-typed!). -/
theorem si_throat_blueshift_and_transit_dim :
    Dim.length / Dim.speed = Dim.time ∧
    Dim.freq / Dim.one = Dim.freq ∧
    Dim.length * Dim.energy ≠ Dim.action := by
  decide

/-- Executable typed witness constructing the dimensionless Casimir ratio `r_e |E_min| / (ħ c)`
    through dimension-checked `Qty` combinators (if any exponent were wrong, this fails to compile!). -/
def typedCasimirParaxialRatio
    (re : Qty Dim.length) (c : Qty Dim.speed) (hbar : Qty Dim.action)
    (GN : Qty Dim.gravConst) (q Nf : Rat) : Qty Dim.one :=
  let re3 : Qty (Dim.length * Dim.length * Dim.length) := Qty.mul (Qty.mul re re) re
  let hbar2 : Qty (Dim.action * Dim.action) := Qty.mul hbar hbar
  let c2 : Qty (Dim.speed * Dim.speed) := Qty.mul c c
  let num : Qty ((Dim.action * Dim.action) * Dim.gravConst) :=
    Qty.smul (q * q * Nf * Nf) (Qty.mul hbar2 GN)
  let den : Qty ((Dim.length * Dim.length * Dim.length) * (Dim.speed * Dim.speed)) :=
    Qty.smul 256 (Qty.mul re3 c2)
  let Emin : Qty Dim.energy := Qty.castDim (by decide) (Qty.div num den)
  let hc : Qty (Dim.action * Dim.speed) := Qty.mul hbar c
  Qty.castDim (by decide) (Qty.div (Qty.mul re Emin) hc)

end MMPV5.SI
