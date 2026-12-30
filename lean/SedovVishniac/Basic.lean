/-!
Zero-Mathlib prelude over an ordered field `R` (instantiated by `Rat` for exact rational data),
plus complex pairs `C R` and finite sums `sumTo`.
-/
namespace SedovVishniac
open Lean.Grind

class OF (R : Type) extends Field R, LE R, LT R, Std.IsLinearOrder R, OrderedRing R,
  Std.LawfulOrderLT R

instance : OF Rat where

instance (R : Type) [OF R] : NatCast R := Lean.Grind.Semiring.natCast

section
variable {R : Type} [OF R]

open Classical in
noncomputable def absR (x : R) : R := if 0 ≤ x then x else -x

theorem absR_nonneg (x : R) : 0 ≤ absR x := by
  unfold absR
  split <;> grind

theorem absR_neg (x : R) : absR (-x) = absR x := by
  unfold absR
  split <;> split <;> grind

theorem absR_triangle (x y : R) : absR (x + y) ≤ absR x + absR y := by
  unfold absR
  split <;> split <;> split <;> grind

theorem mul_le_mul_l {a b c : R} (ha : 0 ≤ a) (hbc : b ≤ c) : a * b ≤ a * c := by
  have := Lean.Grind.OrderedRing.mul_nonneg ha (show 0 ≤ c - b by grind)
  grind

theorem mul_le_mul_r {a b c : R} (hc : 0 ≤ c) (hab : a ≤ b) : a * c ≤ b * c := by
  have := Lean.Grind.OrderedRing.mul_nonneg (show 0 ≤ b - a by grind) hc
  grind

theorem sq_nonneg (x : R) : 0 ≤ x * x := by
  by_cases hx : 0 ≤ x
  · exact Lean.Grind.OrderedRing.mul_nonneg hx hx
  · have hnx : 0 ≤ -x := by grind
    have h := Lean.Grind.OrderedRing.mul_nonneg hnx hnx
    grind

/-- Complex number over an ordered field `R`. -/
structure C (R : Type) where
  re : R
  im : R

def cadd (z w : C R) : C R := ⟨z.re + w.re, z.im + w.im⟩
def cneg (z : C R) : C R := ⟨-z.re, -z.im⟩
def csub (z w : C R) : C R := ⟨z.re - w.re, z.im - w.im⟩
def cmul (z w : C R) : C R := ⟨z.re * w.re - z.im * w.im, z.re * w.im + z.im * w.re⟩
def cnorm2 (z : C R) : R := z.re * z.re + z.im * z.im

theorem cnorm2_nonneg (z : C R) : 0 ≤ cnorm2 z := by
  unfold cnorm2
  have h1 := sq_nonneg z.re
  have h2 := sq_nonneg z.im
  grind

theorem cnorm2_mul (z w : C R) : cnorm2 (cmul z w) = cnorm2 z * cnorm2 w := by
  unfold cnorm2 cmul
  simp only
  grind

def sumTo (f : Nat → R) : Nat → R
  | 0 => 0
  | n + 1 => sumTo f n + f n

theorem sumTo_nonneg (f : Nat → R) (n : Nat) (h : ∀ i, i < n → 0 ≤ f i) :
    0 ≤ sumTo f n := by
  induction n with
  | zero => simp [sumTo]
  | succ n ih =>
    simp only [sumTo]
    have h1 := ih (fun i hi => h i (by omega))
    have h2 := h n (by omega)
    grind

theorem sumTo_mono (f g : Nat → R) (n : Nat) (h : ∀ i, i < n → f i ≤ g i) :
    sumTo f n ≤ sumTo g n := by
  induction n with
  | zero => simp [sumTo]
  | succ n ih =>
    simp only [sumTo]
    have h1 := ih (fun i hi => h i (by omega))
    have h2 := h n (by omega)
    grind

end
end SedovVishniac
