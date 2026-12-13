import KerrRadial.Transport
import Mathlib.Analysis.SpecialFunctions.Log.Deriv

/-!
The explicit exterior Legendre branch and completeness for a fixed radial
source. All differential identities are restricted to the real interval x > 1.
-/

noncomputable section

namespace KerrRadial

def legendreQ (x : ℝ) : ℝ :=
  legendreP x * (Real.log (x + 1) - Real.log (x - 1)) / 2 - 3*x / 2

def legendreQ₁ (x : ℝ) : ℝ :=
  3*x * (Real.log (x + 1) - Real.log (x - 1)) / 2 - legendreP x / p x - 3/2

theorem exterior_p_pos {x : ℝ} (hx : 1 < x) : 0 < p x := by
  unfold p
  nlinarith

theorem exterior_legendreP_pos {x : ℝ} (hx : 1 < x) : 0 < legendreP x := by
  unfold legendreP
  nlinarith

theorem log_difference_hasDerivAt {x : ℝ} (hx : 1 < x) :
    HasDerivAt (fun y => Real.log (y + 1) - Real.log (y - 1)) (-2 / p x) x := by
  have hplus : x + 1 ≠ 0 := by linarith
  have hminus : x - 1 ≠ 0 := by linarith
  convert (((hasDerivAt_id' x).add_const 1).log hplus).sub
    (((hasDerivAt_id' x).sub_const 1).log hminus) using 1
  field_simp [hplus, hminus, (exterior_p_pos hx).ne']
  unfold p
  ring

theorem legendreQ_hasDerivAt {x : ℝ} (hx : 1 < x) :
    HasDerivAt legendreQ (legendreQ₁ x) x := by
  convert (((legendreP_hasDerivAt x).mul (log_difference_hasDerivAt hx)).div_const 2).sub
    (((hasDerivAt_id' x).const_mul 3).div_const 2) using 1
  unfold legendreQ₁
  ring

theorem legendreQ_solves :
    SolvesRadial legendreQ legendreQ₁ (fun _ => 0) := by
  intro x hx
  have hp := (exterior_p_pos hx).ne'
  refine ⟨legendreQ_hasDerivAt hx,
    3 * (Real.log (x + 1) - Real.log (x - 1)) / 2 - 6*x / p x +
      2*x*legendreP x / (p x)^2, ?_, ?_⟩
  · convert (((((hasDerivAt_id' x).const_mul 3).mul
      (log_difference_hasDerivAt hx)).div_const 2).sub
      ((legendreP_hasDerivAt x).div (p_hasDerivAt x) hp)).sub_const (3/2) using 1
    field_simp [hp]
    ring
  · dsimp only [radialJet, legendreQ, legendreQ₁]
    field_simp [hp]
    unfold p legendreP
    ring

theorem legendreQ_flux {x : ℝ} (hx : 1 < x) :
    radialFlux legendreQ legendreQ₁ x = -1 := by
  dsimp only [radialFlux, fluxJet, legendreQ, legendreQ₁]
  field_simp [(exterior_p_pos hx).ne']
  unfold p legendreP
  ring

/-- The growing branch has no flux and solves the homogeneous equation. -/
theorem legendreP_solves : SolvesRadial legendreP (fun x => 3*x) (fun _ => 0) := by
  intro x _
  refine ⟨legendreP_hasDerivAt x, 3, ?_, ?_⟩
  · simpa using (hasDerivAt_id' x).const_mul 3
  · dsimp only [radialJet, p, legendreP]
    ring

theorem legendreP_flux (x : ℝ) : radialFlux legendreP (fun t => 3*t) x = 0 := by
  dsimp only [radialFlux, fluxJet]
  ring

/-- Zero flux on the exterior forces a multiple of P, by differentiating U/P. -/
theorem exterior_zero_flux {U U₁ : ℝ → ℝ}
    (hU : ∀ x, 1 < x → HasDerivAt U (U₁ x) x)
    (hzero : ∀ x, 1 < x → radialFlux U U₁ x = 0) :
    ∃ A : ℝ, ∀ x, 1 < x → U x = A * legendreP x := by
  have hquot : ∀ x, 1 < x → HasDerivAt (fun t => U t / legendreP t) 0 x := by
    intro x hx
    have hf := hzero x hx
    unfold radialFlux fluxJet at hf
    have h := (mul_eq_zero.mp hf).resolve_left (exterior_p_pos hx).ne'
    have hnum : U₁ x * legendreP x - U x * (3*x) = 0 := by
      rw [mul_comm (U₁ x), mul_comm (U x)]
      exact h
    simpa only [hnum, zero_div] using
      (hU x hx).div (legendreP_hasDerivAt x) (exterior_legendreP_pos hx).ne'
  refine ⟨U 2 / legendreP 2, ?_⟩
  intro x hx
  exact (div_eq_iff (exterior_legendreP_pos hx).ne').mp
    (exterior_constant_of_hasDerivAt_zero _ hquot hx (by norm_num : (1 : ℝ) < 2))

/-- Every pair of exterior solutions of the same source differs by a
combination of P and Q, with Q coefficient given by the flux difference. -/
theorem exterior_same_source_decomposition {R R₁ T T₁ F : ℝ → ℝ}
    (hR : SolvesRadial R R₁ F) (hT : SolvesRadial T T₁ F) :
    ∃ A k : ℝ, ∀ x, 1 < x →
      R x - T x = A * legendreP x + k * legendreQ x ∧
      k = radialFlux T T₁ x - radialFlux R R₁ x := by
  let k := radialFlux T T₁ 2 - radialFlux R R₁ 2
  have hk : ∀ x, 1 < x → k = radialFlux T T₁ x - radialFlux R R₁ x :=
    fun _ hx => radialConnection_constant hR hT.flux_primitive (by norm_num) hx
  let U := fun t => R t - T t - k * legendreQ t
  let U₁ := fun t => R₁ t - T₁ t - k * legendreQ₁ t
  have hU : ∀ x, 1 < x → HasDerivAt U (U₁ x) x := by
    intro x hx
    exact ((hR x hx).1.sub (hT x hx).1).sub ((legendreQ_hasDerivAt hx).const_mul k)
  have hzero : ∀ x, 1 < x → radialFlux U U₁ x = 0 := by
    intro x hx
    calc
      radialFlux U U₁ x = radialFlux R R₁ x - radialFlux T T₁ x -
          k * radialFlux legendreQ legendreQ₁ x := by
        dsimp only [radialFlux, fluxJet, U, U₁]
        ring
      _ = 0 := by rw [legendreQ_flux hx, hk x hx]; ring
  obtain ⟨A, hA⟩ := exterior_zero_flux hU hzero
  exact ⟨A, k, fun x hx => ⟨sub_eq_iff_eq_add.mp (hA x hx), hk x hx⟩⟩

end KerrRadial
