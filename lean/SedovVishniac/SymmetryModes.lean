import SedovVishniac.RankineHugoniot
/-!
Exact symmetry modes of the 3D Sedov-Taylor blast wave at `γ = 5/3`:
  1. Time-shift invariance (`ℓ = 0, s = -1`): `w_shock(-1) = [-12, -21/8, 0, -33/16]`,
     derived directly from the `γ = 5/3` post-shock slope formulas.
  2. Spatial-translation invariance (`ℓ = 1, s = -2/5`): `w_shock(-2/5) = [-12, -3/2, -3/4, -3/2]`.
  3. Exact 4x4 Frobenius matrix `M53(L, s) = M0_53(L) + (5/2) s M1_53` derived at `ξ = 0` (`w = 0`):
     - At `ℓ = 0, s = -1` (`L = 0`): exact 4x4 determinant `det(lam I - M53(0, -1))` equals
       `(lam + 17/2) * (lam + 2) * (lam + 21/4) * (lam + 11/2)`.
     - At `ℓ = 1, s = -2/5` (`L = 2`): exact null vector `(15, 2, 2, 19/5)` satisfies
       `M53(2, -2/5) v = 0`, and exact 4x4 determinant `det(lam I - M53(2, -2/5))` equals
       `lam * (16 lam³ + 220 lam² + 1008 lam + 1755) / 16` with `P(-7) < 0 < P(-6)`.
-/
namespace SedovVishniac
open Lean.Grind

/-- Exact linearized Rankine-Hugoniot shock vector at `γ = 5/3`, computed directly
    from the background derivative formula at `w₂ = 1/4`. -/
def shockVec53 (hasAngular : Bool) (s : Rat) : Rat × Rat × Rat × Rat :=
  let g : Rat := 5 / 3
  let v2R : Rat := v2 g
  let w2R : Rat := w2 g
  let G2R : Rat := G2 g
  let kcR : Rat := kc g
  let twoGp1 : Rat := 2 * g + 1
  let threeGm1 : Rat := 3 * g - 1
  let f3_1 : Rat := (twoGp1 - threeGm1 * w2R) / g
  let dlnxi_1 : Rat := g * (g - 1) / (twoGp1 * w2R) + kcR / (5 * twoGp1 * f3_1) - 2 / (5 * v2R)
  let dV_1 : Rat := v2R + 1 / dlnxi_1
  let u_1 : Rat := v2R - 1
  let glogp_1 : Rat := -(dV_1 + 2 * v2R) / u_1
  let pslope_1 : Rat := (3 / 2) * v2R - u_1 * dV_1
  let q : Rat := (5 / 2) * s
  let c0 : Rat := -glogp_1
  let c1 : Rat := (v2R - dV_1) + q * v2R
  let c2 : Rat := if hasAngular then -v2R else 0
  let c3 : Rat := (2 * v2R / G2R - pslope_1) + q * (2 * v2R / G2R)
  (c0, c1, c2, c3)

theorem shockVec53_ell0_m1 :
    shockVec53 false (-1) = (-12, -21 / 8, 0, -33 / 16) := by
  simp only [shockVec53, v2, w2, G2, kc, Prod.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

theorem shockVec53_ell1_m2_5 :
    shockVec53 true (-2 / 5) = (-12, -3 / 2, -3 / 4, -3 / 2) := by
  simp only [shockVec53, v2, w2, G2, kc, Prod.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

/-- Exact `γ = 5/3` origin limiting matrix `M(0; s) = M_0(0) + (5/2) s M_1(0)`
    constructed directly from `v₀ = 3/5`, `u₀ = -2/5`, `dV₀ = 3/5`, `glogp₀ = 9/2`,
    `pslope₀ = 57/50`, `c⁻² = 0`, `detm = -1` (rows indexed 0..3). -/
def vec4 (a b c d : Rat) (i : Fin 4) : Rat :=
  if i = 0 then a else if i = 1 then b else if i = 2 then c else d

def mat53Entry (L s : Rat) (r c : Fin 4) : Rat :=
  let g : Rat := 5 / 3
  let v0 : Rat := 1 / g
  let u0 : Rat := v0 - 1
  let dV0 : Rat := v0
  let glogp0 : Rat := -(dV0 + 2 * v0) / u0
  let pslope0 : Rat := (3 / 2) * v0 - u0 * dV0
  let q : Rat := (5 / 2) * s
  let r1 := vec4 u0 (-(glogp0 + 2)) L 0
  let r2 := vec4 pslope0 (-(dV0 - 3 / 2)) 0 (-(glogp0 + 1))
  let r3 := vec4 0 0 (-(u0 - 1 / 2)) (-1)
  let r4 := vec4 0 (-2) L 0
  let m0_1c := r4 c
  let m0_3c := r2 c - u0 * r4 c
  let m0_0c := (r1 c - m0_1c) / u0
  let m0_2c := r3 c / u0
  let m0 : Rat := if r = 0 then m0_0c else if r = 1 then m0_1c else if r = 2 then m0_2c else m0_3c
  let m1 : Rat :=
    if r = 0 ∧ c = 0 then -1 / u0
    else if r = 2 ∧ c = 2 then -1 / u0
    else if r = 3 ∧ c = 1 then -1
    else 0
  m0 + q * m1

/-- 4x4 determinant via Laplace expansion along row 0. -/
def det3 (a00 a01 a02 a10 a11 a12 a20 a21 a22 : Rat) : Rat :=
  a00 * (a11 * a22 - a12 * a21) - a01 * (a10 * a22 - a12 * a20) + a02 * (a10 * a21 - a11 * a20)

def det4 (A : Fin 4 → Fin 4 → Rat) : Rat :=
  A 0 0 * det3 (A 1 1) (A 1 2) (A 1 3) (A 2 1) (A 2 2) (A 2 3) (A 3 1) (A 3 2) (A 3 3) -
  A 0 1 * det3 (A 1 0) (A 1 2) (A 1 3) (A 2 0) (A 2 2) (A 2 3) (A 3 0) (A 3 2) (A 3 3) +
  A 0 2 * det3 (A 1 0) (A 1 1) (A 1 3) (A 2 0) (A 2 1) (A 2 3) (A 3 0) (A 3 1) (A 3 3) -
  A 0 3 * det3 (A 1 0) (A 1 1) (A 1 2) (A 2 0) (A 2 1) (A 2 2) (A 3 0) (A 3 1) (A 3 2)

/-- Exact 4x4 characteristic polynomial of the ODE limiting matrix `M(0; -1)` at `ℓ = 0, s = -1`. -/
theorem frobenius_ell0_m1_spectrum_poly (lam : Rat) :
    det4 (fun r c => (if r = c then lam else 0) - mat53Entry 0 (-1) r c) =
      (lam + 17 / 2) * (lam + 2) * (lam + 21 / 4) * (lam + 11 / 2) := by
  simp [det4, det3, mat53Entry, vec4]
  grind

/-- Exact ordering of the `ℓ = 0, s = -1` indicial exponents at `γ = 5/3`. -/
theorem symmetry_exponents_ordered :
    ((-17 : Rat) / 2) < (-11 / 2) ∧ (-11 / 2 : Rat) < (-21 / 4) ∧ (-21 / 4 : Rat) < (-2) := by
  grind

/-- Exact right null vector `(15, 2, 2, 19/5)` of the ODE limiting matrix `M(0; -2/5)` at `γ = 5/3, ℓ = 1`. -/
theorem frobenius_ell1_m2_5_null_vec :
    let v := vec4 15 2 2 (19 / 5)
    (∀ r : Fin 4,
      mat53Entry 2 (-2 / 5) r 0 * v 0 + mat53Entry 2 (-2 / 5) r 1 * v 1 +
      mat53Entry 2 (-2 / 5) r 2 * v 2 + mat53Entry 2 (-2 / 5) r 3 * v 3 = 0) := by
  intro v r
  have hr : r = 0 ∨ r = 1 ∨ r = 2 ∨ r = 3 := by omega
  rcases hr with rfl | rfl | rfl | rfl <;> simp [v, mat53Entry, vec4] <;> grind

/-- Cubic factor `P(lam) = 16 lam³ + 220 lam² + 1008 lam + 1755` of `16 * det(lam I - M(0; -2/5)) / lam`. -/
def ell1Cubic (lam : Rat) : Rat :=
  16 * (lam * lam * lam) + 220 * (lam * lam) + 1008 * lam + 1755

theorem frobenius_ell1_m2_5_spectrum_poly (lam : Rat) :
    det4 (fun r c => (if r = c then lam else 0) - mat53Entry 2 (-2 / 5) r c) =
      lam * ell1Cubic lam / 16 := by
  simp [det4, det3, mat53Entry, vec4, ell1Cubic]
  grind

theorem ell1Cubic_bracket :
    ell1Cubic (-7) < 0 ∧ 0 < ell1Cubic (-6) := by
  simp only [ell1Cubic]
  refine ⟨?_, ?_⟩ <;> grind

end SedovVishniac
