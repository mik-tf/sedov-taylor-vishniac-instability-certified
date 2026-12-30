import SedovVishniac.Basic
/-!
Exact Rankine-Hugoniot strong-shock jump algebra and Sedov-Taylor parameter identities
over any ordered field `R` (with `γ > 1`), plus exact instantiations at `γ = 5/3` and `γ = 11/10`.
-/
namespace SedovVishniac
open Lean.Grind

section
variable {R : Type} [OF R]

/-- Post-shock dimensionless velocity `v₂ = 2 / (γ + 1)`. -/
def v2 (γ : R) : R := (2 : R) / (γ + 1)

/-- Post-shock variable `w₂ = γ v₂ - 1 = (γ - 1) / (γ + 1)`. -/
def w2 (γ : R) : R := (γ - 1) / (γ + 1)

/-- Post-shock dimensionless density `G₂ = (γ + 1) / (γ - 1)`. -/
def G2 (γ : R) : R := (γ + 1) / (γ - 1)

/-- Post-shock dimensionless pressure `P₂ = v₂ = 2 / (γ + 1)`. -/
def P2 (γ : R) : R := v2 γ

/-- Exact Sedov numerator polynomial `k_c(γ) = 13 γ² - 7 γ + 12`. -/
def kc (γ : R) : R := (13 : R) * (γ * γ) - (7 : R) * γ + (12 : R)

theorem w2_eq_gamma_v2_sub_one {γ : R} (hgp : γ + 1 ≠ 0) :
    w2 γ = γ * v2 γ - 1 := by
  unfold w2 v2
  grind

theorem rh_mass_flux {γ : R} (hgp : γ + 1 ≠ 0) (hgm : γ - 1 ≠ 0) :
    G2 γ * (1 - v2 γ) = 1 := by
  unfold G2 v2
  grind

theorem rh_momentum_flux {γ : R} (hgp : γ + 1 ≠ 0) (hgm : γ - 1 ≠ 0) :
    G2 γ * ((v2 γ - 1) * (v2 γ - 1)) + P2 γ = 1 := by
  unfold G2 P2 v2
  grind

theorem rh_energy_flux {γ : R} (hgp : γ + 1 ≠ 0) (hgm : γ - 1 ≠ 0) :
    ((v2 γ - 1) * (v2 γ - 1)) / (2 : R) + (γ / (γ - 1)) * (P2 γ / G2 γ) = (1 : R) / (2 : R) := by
  unfold G2 P2 v2
  grind

theorem kc_pos (γ : R) : 0 < kc γ := by
  unfold kc
  have hsq : 0 ≤ ((26 : R) * γ - (7 : R)) * ((26 : R) * γ - (7 : R)) := sq_nonneg _
  have hid : (52 : R) * ((13 : R) * (γ * γ) - (7 : R) * γ + (12 : R)) =
      ((26 : R) * γ - (7 : R)) * ((26 : R) * γ - (7 : R)) + (575 : R) := by grind
  grind

/-- Sound-speed inverse identity at the shock: `c₂² = γ P₂ / G₂ = 2 γ (γ - 1) / (γ + 1)²`. -/
theorem c2_sq_shock {γ : R} (hgp : γ + 1 ≠ 0) (hgm : γ - 1 ≠ 0) :
    γ * P2 γ / G2 γ = ((2 : R) * γ * (γ - 1)) / ((γ + 1) * (γ + 1)) := by
  unfold P2 v2 G2
  grind

end

/-- Exact rational values at `γ = 5/3`. -/
theorem gamma_5_3_values :
    v2 ((5 : Rat) / 3) = 3 / 4 ∧
    w2 ((5 : Rat) / 3) = 1 / 4 ∧
    G2 ((5 : Rat) / 3) = 4 ∧
    P2 ((5 : Rat) / 3) = 3 / 4 ∧
    kc ((5 : Rat) / 3) = 328 / 9 := by
  unfold P2
  simp only [v2, w2, G2, kc]
  grind

/-- Exact rational values at `γ = 11/10`. -/
theorem gamma_11_10_values :
    v2 ((11 : Rat) / 10) = 20 / 21 ∧
    w2 ((11 : Rat) / 10) = 1 / 21 ∧
    G2 ((11 : Rat) / 10) = 21 ∧
    P2 ((11 : Rat) / 10) = 20 / 21 ∧
    kc ((11 : Rat) / 10) = 2003 / 100 := by
  unfold P2
  simp only [v2, w2, G2, kc]
  grind

end SedovVishniac
