/-
  MMPV5/RatCore.lean
  ==================
  Core exact-arithmetic lemmas over `Rat`, `ComplexQ`, and kernel-transparent
  exact rationals `Q` (Lean 4.36.0 pure Init, zero `sorry`, zero custom axioms)
  supporting the formal analytical proofs for "Haz de Maldacena" Version 5.
-/

namespace MMPV5

/-- Every square in `Rat` is non-negative. -/
theorem sq_nonneg (x : Rat) : 0 ≤ x * x := by
  by_cases h : 0 ≤ x
  · exact Rat.mul_nonneg h h
  · have hneg : 0 ≤ -x := by grind
    have hmul : 0 ≤ (-x) * (-x) := Rat.mul_nonneg hneg hneg
    grind

/-- Every square of a nonzero rational is strictly positive. -/
theorem sq_pos {x : Rat} (hx : x ≠ 0) : 0 < x * x := by
  by_cases h : 0 < x
  · exact Rat.mul_pos h h
  · have hneg : 0 < -x := by grind
    have hmul : 0 < (-x) * (-x) := Rat.mul_pos hneg hneg
    grind

/-- Product of two nonzero rationals is nonzero. -/
theorem mul_ne_zero {a b : Rat} (ha : a ≠ 0) (hb : b ≠ 0) : a * b ≠ 0 := by
  intro h
  have : a * b * b⁻¹ = 0 * b⁻¹ := by rw [h]
  grind

/-- Strict right multiplication by a positive rational. -/
theorem mul_lt_mul_of_pos_right {a b c : Rat} (hab : a < b) (hc : 0 < c) : a * c < b * c := by
  have hd : 0 < b - a := by grind
  have hm : 0 < (b - a) * c := Rat.mul_pos hd hc
  grind

/-- Quotient of two positive rationals is positive. -/
theorem div_pos {a b : Rat} (ha : 0 < a) (hb : 0 < b) : 0 < a / b := by
  have hinv : 0 < b⁻¹ := Rat.inv_pos.mpr hb
  have hm : 0 < a * b⁻¹ := Rat.mul_pos ha hinv
  grind

/-- Exact multiplication of two fractions with nonzero denominators. -/
theorem div_mul_div {a b c d : Rat} (hb : b ≠ 0) (hd : d ≠ 0) :
    (a / b) * (c / d) = (a * c) / (b * d) := by
  have hbd : b * d ≠ 0 := mul_ne_zero hb hd
  have h1 : (a / b) * (c / d) * (b * d) = a * c := by grind
  have h2 : (a * c) / (b * d) * (b * d) = a * c := by grind
  grind

/-- Two fractions with nonzero denominators are equal if their cross-products agree. -/
theorem div_eq_div_of_mul_eq {a b c d : Rat} (hb : b ≠ 0) (hd : d ≠ 0) (h : a * d = c * b) :
    a / b = c / d := by
  have hbd : b * d ≠ 0 := mul_ne_zero hb hd
  have h1 : (a / b) * (b * d) = a * d := by grind
  have h2 : (c / d) * (b * d) = c * b := by grind
  grind

/-- Division inequality from cross-multiplication with positive denominators. -/
theorem div_le_div_iff_mul {a b c d : Rat} (hb : 0 < b) (hd : 0 < d) :
    a / b ≤ c / d ↔ a * d ≤ c * b := by
  constructor
  · intro h
    have hbd : 0 < b * d := Rat.mul_pos hb hd
    have hm := Rat.mul_le_mul_of_nonneg_right h (by grind : (0 : Rat) ≤ b * d)
    have hl : (a / b) * (b * d) = a * d := by grind
    have hr : (c / d) * (b * d) = c * b := by grind
    grind
  · intro h
    have hinv_b : 0 < b⁻¹ := Rat.inv_pos.mpr hb
    have hinv_d : 0 < d⁻¹ := Rat.inv_pos.mpr hd
    have hinv : 0 ≤ b⁻¹ * d⁻¹ := by
      have := Rat.mul_pos hinv_b hinv_d
      grind
    have hm := Rat.mul_le_mul_of_nonneg_right h hinv
    have hl : (a * d) * (b⁻¹ * d⁻¹) = a / b := by grind
    have hr : (c * b) * (b⁻¹ * d⁻¹) = c / d := by grind
    grind

/-- Strict division inequality from cross-multiplication with positive denominators. -/
theorem div_lt_div_iff_mul {a b c d : Rat} (hb : 0 < b) (hd : 0 < d) :
    a / b < c / d ↔ a * d < c * b := by
  constructor
  · intro h
    have hbd : 0 < b * d := Rat.mul_pos hb hd
    have hm := mul_lt_mul_of_pos_right h hbd
    have hl : (a / b) * (b * d) = a * d := by grind
    have hr : (c / d) * (b * d) = c * b := by grind
    grind
  · intro h
    have hinv_b : 0 < b⁻¹ := Rat.inv_pos.mpr hb
    have hinv_d : 0 < d⁻¹ := Rat.inv_pos.mpr hd
    have hinv : 0 < b⁻¹ * d⁻¹ := Rat.mul_pos hinv_b hinv_d
    have hm := mul_lt_mul_of_pos_right h hinv
    have hl : (a * d) * (b⁻¹ * d⁻¹) = a / b := by grind
    have hr : (c * b) * (b⁻¹ * d⁻¹) = c / d := by grind
    grind

/-- Exact AM-GM inequality over `Rat`: `4 * a * b ≤ (a + b)^2`. -/
theorem am_gm_sq (a b : Rat) : 4 * a * b ≤ (a + b) * (a + b) := by
  have h := sq_nonneg (a - b)
  grind

/-- Strict AM-GM inequality when `a ≠ b`. -/
theorem am_gm_sq_strict {a b : Rat} (hne : a ≠ b) : 4 * a * b < (a + b) * (a + b) := by
  have h : a - b ≠ 0 := by grind
  have hp := sq_pos h
  grind

/-- Exact complex numbers over `Rat`. -/
structure ComplexQ where
  re : Rat
  im : Rat
deriving DecidableEq, Repr

namespace ComplexQ
def add (z w : ComplexQ) : ComplexQ := ⟨z.re + w.re, z.im + w.im⟩
def sub (z w : ComplexQ) : ComplexQ := ⟨z.re - w.re, z.im - w.im⟩
def neg (z : ComplexQ) : ComplexQ := ⟨-z.re, -z.im⟩
def mul (z w : ComplexQ) : ComplexQ := ⟨z.re * w.re - z.im * w.im, z.re * w.im + z.im * w.re⟩
def scale (c : Rat) (z : ComplexQ) : ComplexQ := ⟨c * z.re, c * z.im⟩
def conj (z : ComplexQ) : ComplexQ := ⟨z.re, -z.im⟩
def normSq (z : ComplexQ) : Rat := z.re * z.re + z.im * z.im
def ofRat (r : Rat) : ComplexQ := ⟨r, 0⟩
def I : ComplexQ := ⟨0, 1⟩
end ComplexQ

-- =============================================================================
-- Kernel-Transparent Exact Rational `Q` (pure kernel `decide`, zero `ofReduceBool`)
-- =============================================================================

structure Q where
  num : Int
  den : Nat
  den_pos : 0 < den := by decide
deriving Repr

namespace Q
def reduce (n : Int) (d : Nat) (hd : 0 < d) : Q :=
  let g := Nat.gcd n.natAbs d
  if hg : 0 < g then
    ⟨n / (g : Int), d / g, Nat.div_pos (Nat.le_of_dvd hd (Nat.gcd_dvd_right _ _)) hg⟩
  else
    ⟨n, d, hd⟩

def ofInt (n : Int) : Q := ⟨n, 1, Nat.zero_lt_one⟩
def ofNat (n : Nat) : Q := ⟨(n : Int), 1, Nat.zero_lt_one⟩
def mkQ (n : Int) (d : Nat) (hd : 0 < d := by decide) : Q := reduce n d hd
def add (a b : Q) : Q := reduce (a.num * b.den + b.num * a.den) (a.den * b.den) (Nat.mul_pos a.den_pos b.den_pos)
def neg (a : Q) : Q := ⟨-a.num, a.den, a.den_pos⟩
def sub (a b : Q) : Q := add a (neg b)
def mul (a b : Q) : Q := reduce (a.num * b.num) (a.den * b.den) (Nat.mul_pos a.den_pos b.den_pos)
def abs (a : Q) : Q := ⟨(a.num.natAbs : Int), a.den, a.den_pos⟩
def inv (a : Q) : Q :=
  if h : 0 < a.num then ⟨(a.den : Int), a.num.natAbs, by omega⟩
  else if h2 : a.num < 0 then ⟨-(a.den : Int), a.num.natAbs, by omega⟩
  else ofInt 0
def div (a b : Q) : Q := mul a (inv b)

def eqv (a b : Q) : Prop := a.num * (b.den : Int) = b.num * (a.den : Int)
def lt (a b : Q) : Prop := a.num * (b.den : Int) < b.num * (a.den : Int)
def le (a b : Q) : Prop := a.num * (b.den : Int) ≤ b.num * (a.den : Int)

instance (a b : Q) : Decidable (eqv a b) := inferInstanceAs (Decidable (_ = _))
instance (a b : Q) : Decidable (lt a b) := inferInstanceAs (Decidable (_ < _))
instance (a b : Q) : Decidable (le a b) := inferInstanceAs (Decidable (_ ≤ _))

instance : ToString Q where
  toString q := if q.den = 1 then s!"{q.num}" else s!"{q.num}/{q.den}"
end Q

end MMPV5
