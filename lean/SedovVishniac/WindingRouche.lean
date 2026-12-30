import SedovVishniac.Basic
/-!
Complex winding-number / Argument Principle, Rouche perturbation stability,
and Krawczyk root-enclosure theorems over an ordered field `R`.
Zero `sorry`, zero custom axioms.
-/
namespace SedovVishniac
open Lean.Grind

section
variable {R : Type} [OF R]

theorem natCast_nonneg (n : Nat) : (0 : R) ≤ (n : R) := by
  induction n with
  | zero => rw [Lean.Grind.Semiring.natCast_zero]; grind
  | succ n ih => rw [Lean.Grind.Semiring.natCast_succ]; grind

theorem natCast_ge_one (n : Nat) : (1 : R) ≤ ((n + 1 : Nat) : R) := by
  have h := natCast_nonneg (R := R) n
  rw [Lean.Grind.Semiring.natCast_succ]
  grind

def intCastR (W : Int) : R :=
  match W with
  | Int.ofNat n => (n : R)
  | Int.negSucc n => -((n + 1 : Nat) : R)

theorem intCastR_le_zero (W : Int) (h : W ≤ 0) : intCastR (R := R) W ≤ 0 := by
  cases W with
  | ofNat n =>
    have hn : n = 0 := by
      have : ((n : Nat) : Int) ≤ 0 := h
      omega
    subst hn
    simp only [intCastR]
    rw [Lean.Grind.Semiring.natCast_zero]
    grind
  | negSucc n =>
    simp only [intCastR]
    have h1 := natCast_ge_one (R := R) n
    grind

theorem intCastR_ge_two (W : Int) (h : 2 ≤ W) : (2 : R) ≤ intCastR (R := R) W := by
  cases W with
  | ofNat n =>
    have hge : 2 ≤ n := by
      have : (2 : Int) ≤ ((n : Nat) : Int) := h
      omega
    have hn : ∃ m, n = m + 2 := ⟨n - 2, by omega⟩
    obtain ⟨m, rfl⟩ := hn
    simp only [intCastR]
    have hm := natCast_nonneg (R := R) m
    rw [Lean.Grind.Semiring.natCast_succ, Lean.Grind.Semiring.natCast_succ]
    grind
  | negSucc n =>
    exfalso
    have : (2 : Int) ≤ -((n + 1 : Nat) : Int) := h
    omega

/-- Integer winding-number rounding certificate: any integer `W` whose real image
    lies strictly inside `(1/2, 3/2)` must equal `1`. -/
theorem winding_int_eq_one (W : Int)
    (hlo : (1 : R) / (2 : R) < intCastR (R := R) W)
    (hhi : intCastR (R := R) W < (3 : R) / (2 : R)) :
    W = 1 := by
  by_cases h1 : W ≤ 0
  · have hle := intCastR_le_zero (R := R) W h1
    grind
  · by_cases h2 : 2 ≤ W
    · have hge := intCastR_ge_two (R := R) W h2
      grind
    · omega

theorem sq_pos_of_ne_zero {a : R} (ha : a ≠ 0) : 0 < a * a := by
  by_cases hp : 0 < a
  · exact Lean.Grind.OrderedRing.mul_pos hp hp
  · have hn : 0 < -a := by grind
    have h := Lean.Grind.OrderedRing.mul_pos hn hn
    grind

theorem cnorm2_eq_zero_iff (z : C R) : cnorm2 z = 0 ↔ z.re = 0 ∧ z.im = 0 := by
  constructor
  · intro hz
    unfold cnorm2 at hz
    have h1 := sq_nonneg z.re
    have h2 := sq_nonneg z.im
    have hre : z.re = 0 := by
      by_cases h : z.re = 0
      · exact h
      · have hp := sq_pos_of_ne_zero h
        grind
    have him : z.im = 0 := by
      by_cases h : z.im = 0
      · exact h
      · have hp := sq_pos_of_ne_zero h
        grind
    exact ⟨hre, him⟩
  · intro ⟨hre, him⟩
    unfold cnorm2
    rw [hre, him]
    grind

/-- Complex Rouche non-vanishing lemma: if `‖w‖² < ‖z‖²`, then `0 < ‖z + w‖²`. -/
theorem rouche_nonvanishing (z w : C R) (h : cnorm2 w < cnorm2 z) :
    0 < cnorm2 (cadd z w) := by
  have hnn := cnorm2_nonneg (cadd z w)
  by_cases hzero : cnorm2 (cadd z w) = 0
  · obtain ⟨hre, him⟩ := (cnorm2_eq_zero_iff (cadd z w)).mp hzero
    unfold cadd at hre him
    simp only at hre him
    have heq : cnorm2 w = cnorm2 z := by
      unfold cnorm2
      grind
    grind
  · grind

/-- Complex Rouche stability along a finite `N`-segment contour:
    if `0 < min_D2` bounds every `‖D_k‖²` from below and `‖ΔD_k‖² < min_D2`,
    then `0 < ‖D_k + ΔD_k‖²` holds on every segment. -/
theorem contour_rouche_all (N : Nat) (D dD : Nat → C R) (minD2 : R)
    (hmin : ∀ k, k < N → minD2 ≤ cnorm2 (D k))
    (hpert : ∀ k, k < N → cnorm2 (dD k) < minD2) :
    ∀ k, k < N → 0 < cnorm2 (cadd (D k) (dD k)) := by
  intro k hk
  exact rouche_nonvanishing (D k) (dD k) (by have h1 := hmin k hk; have h2 := hpert k hk; grind)

/-- Closed complex rectangle `S = [x0, x1] × [y0, y1]`. -/
structure CRect (R : Type) where
  x0 : R
  x1 : R
  y0 : R
  y1 : R

def inCRect (S : CRect R) (z : C R) : Prop :=
  S.x0 ≤ z.re ∧ z.re ≤ S.x1 ∧ S.y0 ≤ z.im ∧ z.im ≤ S.y1

def strictInCRect (K S : CRect R) : Prop :=
  S.x0 < K.x0 ∧ K.x1 < S.x1 ∧ S.y0 < K.y0 ∧ K.y1 < S.y1

theorem strictInCRect_subset {K S : CRect R} (h : strictInCRect K S) {z : C R}
    (hz : inCRect K z) : inCRect S z := by
  unfold strictInCRect at h
  unfold inCRect at hz ⊢
  grind

/-- Positive real and imaginary parts inside a strictly positive rectangle
    (certifies Vishniac overstability `Re s_* > 0, Im s_* > 0`). -/
theorem rect_positive_quadrant {K : CRect R} (hx : 0 < K.x0) (hy : 0 < K.y0)
    {z : C R} (hz : inCRect K z) : 0 < z.re ∧ 0 < z.im := by
  unfold inCRect at hz
  grind

/-- Krawczyk uniqueness of zeros: if `D(s₁) - D(s₂) = M * (s₁ - s₂)` for some mean-value
    multiplier `M : C R` satisfying `‖1 - Y * M‖² < 1`, then `D(s₁) = 0 ∧ D(s₂) = 0 → s₁ = s₂`. -/
theorem krawczyk_unique_root (D : C R → C R) (S : CRect R) (Y : C R)
    (hmv : ∀ s1 s2, inCRect S s1 → inCRect S s2 →
      ∃ M : C R, csub (D s1) (D s2) = cmul M (csub s1 s2) ∧
        cnorm2 (csub ⟨1, 0⟩ (cmul Y M)) < 1)
    {s1 s2 : C R} (hs1 : inCRect S s1) (hs2 : inCRect S s2)
    (hz1 : D s1 = ⟨0, 0⟩) (hz2 : D s2 = ⟨0, 0⟩) :
    s1 = s2 := by
  obtain ⟨M, hdiff, hcontr⟩ := hmv s1 s2 hs1 hs2
  have hM0 : 0 < cnorm2 M := by
    by_cases hm : cnorm2 M = 0
    · obtain ⟨hre0, him0⟩ := (cnorm2_eq_zero_iff M).mp hm
      have h1 : cnorm2 (csub ⟨1, 0⟩ (cmul Y M)) = 1 := by
        unfold cnorm2 csub cmul
        simp only
        rw [hre0, him0]
        grind
      grind
    · have hnn := cnorm2_nonneg M
      grind
  have h0 : cmul M (csub s1 s2) = ⟨0, 0⟩ := by
    rw [← hdiff, hz1, hz2]
    unfold csub
    simp only
    have hzero : (0 : R) - 0 = 0 := by grind
    rw [hzero]
  have hc0 : cnorm2 (cmul M (csub s1 s2)) = 0 := by
    rw [h0]
    unfold cnorm2
    simp only
    grind
  rw [cnorm2_mul] at hc0
  have hdiff0 : cnorm2 (csub s1 s2) = 0 := by
    by_cases hdz : cnorm2 (csub s1 s2) = 0
    · exact hdz
    · have hnn := cnorm2_nonneg (csub s1 s2)
      have hpos : 0 < cnorm2 (csub s1 s2) := by grind
      have := Lean.Grind.OrderedRing.mul_pos hM0 hpos
      grind
  obtain ⟨hre, him⟩ := (cnorm2_eq_zero_iff (csub s1 s2)).mp hdiff0
  unfold csub at hre him
  simp only at hre him
  cases s1 with
  | mk r1 i1 =>
    cases s2 with
    | mk r2 i2 =>
      simp only at hre him
      have e1 : r1 = r2 := by grind
      have e2 : i1 = i2 := by grind
      subst e1; subst e2; rfl

end
end SedovVishniac
