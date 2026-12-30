import SedovVishniac.SymmetryModes
import SedovVishniac.WindingRouche
/-!
Top-level conditional assembly theorem for the 3D Sedov-Taylor Vishniac instability
and exact `γ = 5/3` symmetry certificate.

The winding-number interval bounds, Krawczyk box inclusion, and Krawczyk
mean-value contraction hypotheses are carried explicitly in `VishniacCert`
(never as axioms); analyticity and contour integration remain outside Lean 4
and are discharged by the C99 MXCSR certifier `code/cert_sedov_vishniac.c`.
-/
namespace SedovVishniac
open Lean.Grind

/-- Explicit numerical certificate interface for the `γ = 11/10, ℓ = 40`
    Vishniac overstability mode, satisfied by the C99 MXCSR `cert_sedov_vishniac.c` run. -/
structure VishniacCert (R : Type) [OF R] (D : C R → C R) where
  R0 : CRect R
  Kbox : CRect R
  Sbox : CRect R
  strictK : strictInCRect Kbox Sbox
  posRe : 0 < Kbox.x0
  posIm : 0 < Kbox.y0
  W : Int
  Wre : R
  hWre : Wre = intCastR (R := R) W
  hW_lo : (1 : R) / (2 : R) < Wre
  hW_hi : Wre < (3 : R) / (2 : R)
  Y : C R
  hmv : ∀ s1 s2, inCRect Sbox s1 → inCRect Sbox s2 →
    ∃ M : C R, csub (D s1) (D s2) = cmul M (csub s1 s2) ∧
      cnorm2 (csub ⟨1, 0⟩ (cmul Y M)) < 1
  s_star : C R
  hs_in_K : inCRect Kbox s_star
  hs_root : D s_star = ⟨0, 0⟩

/-- Master structural theorem: under the certified hypotheses of `VishniacCert`,
    (1) the Argument-Principle winding number on `∂R₀` is strictly `W = 1`,
    (2) any zero inside `S_box` is unique (`s = s_*`), and
    (3) the Vishniac mode is strictly overstable (`Re s_* > 0, Im s_* > 0`). -/
theorem vishniac_overstability_certified {R : Type} [OF R] {D : C R → C R}
    (cert : VishniacCert R D) :
    cert.W = 1 ∧
    (0 < cert.s_star.re ∧ 0 < cert.s_star.im) ∧
    (∀ s, inCRect cert.Sbox s → D s = ⟨0, 0⟩ → s = cert.s_star) := by
  have hW : cert.W = 1 := by
    apply winding_int_eq_one (R := R) cert.W
    · rw [← cert.hWre]; exact cert.hW_lo
    · rw [← cert.hWre]; exact cert.hW_hi
  have hpos := rect_positive_quadrant cert.posRe cert.posIm cert.hs_in_K
  have huniq : ∀ s, inCRect cert.Sbox s → D s = ⟨0, 0⟩ → s = cert.s_star := by
    intro s hs hDz
    have hs_in_S := strictInCRect_subset cert.strictK cert.hs_in_K
    exact krawczyk_unique_root D cert.Sbox cert.Y cert.hmv hs hs_in_S hDz cert.hs_root
  exact ⟨hW, hpos, huniq⟩

end SedovVishniac
