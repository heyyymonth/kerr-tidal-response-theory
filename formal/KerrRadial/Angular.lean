import KerrRadial.LogBranch
import Mathlib.Tactic.LinearCombination

/-!
A change of radial separation cannot commute with a normalized quadrupole
projection on every exterior solution. The angular argument uses only an
eigenvector relation. The reference need not be regular at the horizon.
-/

noncomputable section

namespace KerrRadial

section AngularProjection

variable {V : Type*} [AddCommGroup V] [Module ℝ V]
variable {D : V →ₗ[ℝ] V} {M : V →ₗ[ℝ] ℝ} {P : V}

/-- Any normalized linear projection has this defect on the quadrupole,
independently of its moments on the other angular modes. -/
theorem quadrupole_projection_defect (hd : D P = (-6 : ℝ) • P) (hm : M P = 1)
    (d : ℝ) : M (D P) + (6+d)*M P = d := by
  rw [hd, map_smul, hm, smul_eq_mul]
  ring

theorem normalized_projection_obstruction (hd : D P = (-6 : ℝ) • P) (hm : M P = 1)
    {d : ℝ} (hne : d ≠ 0) :
    ¬ (∀ u : V, M (D u) = -(6+d)*M u) := by
  intro he
  have h := quadrupole_projection_defect hd hm d
  rw [he P] at h
  exact hne (by linarith)

/-- If the only allowed defect is an endpoint functional normalized on P,
its coefficient is forced. -/
theorem endpoint_coefficient (hd : D P = (-6 : ℝ) • P) (hm : M P = 1)
    {E : V →ₗ[ℝ] ℝ} (he : E P = 1) {d c : ℝ}
    (h : ∀ u : V, M (D u) + (6+d)*M u = c*E u) : c = d := by
  simpa only [he, mul_one] using (h P).symm.trans (quadrupole_projection_defect hd hm d)

theorem endpoint_mode_moment {E : V →ₗ[ℝ] ℝ} {d e : ℝ}
    (h : ∀ u : V, M (D u) + (6+d)*M u = d*E u)
    {v : V} (hv : D v = (-e) • v) (he : E v = 1) (hne : 6+d-e ≠ 0) :
    M v = d/(6+d-e) := by
  have hh := h v
  rw [hv, map_smul, smul_eq_mul, he, mul_one] at hh
  rw [eq_div_iff hne]
  linarith

/-- A represents the radial differential term evaluated at a fixed radius.
M is independent of radius and E is the endpoint evaluation. -/
theorem projected_source_with_trace {E : V →ₗ[ℝ] ℝ} {d : ℝ}
    (h : ∀ u : V, M (D u) + (6+d)*M u = d*E u)
    (A W : V) : M A - (6+d)*M W = M (A + D W) - d*E W := by
  rw [map_add]
  linarith [h W]

end AngularProjection

/-- Shifting a reference by kQ preserves the original radial source and
changes its displaced forcing by exactly −d kQ. No rationality is assumed. -/
theorem displaced_log_shift {T T₁ F : ℝ → ℝ} (h : SolvesRadial T T₁ F) (k d : ℝ) :
    SolvesRadial (fun x => T x + k*legendreQ x) (fun x => T₁ x + k*legendreQ₁ x) F ∧
    ∀ x, 1 < x →
      F x - d*(T x + k*legendreQ x) = F x - d*T x - d*k*legendreQ x ∧
      radialFlux (fun t => T t + k*legendreQ t) (fun t => T₁ t + k*legendreQ₁ t) x =
        radialFlux T T₁ x - k := by
  constructor
  · intro x hx
    obtain ⟨ht, t₂, ht₁, et⟩ := h x hx
    obtain ⟨hq, q₂, hq₁, eq⟩ := legendreQ_solves x hx
    refine ⟨ht.add (hq.const_mul k), t₂ + k*q₂, ht₁.add (hq₁.const_mul k), ?_⟩
    dsimp only [radialJet] at et eq ⊢
    linear_combination et + k * eq
  · intro x hx
    constructor
    · ring
    · have hf := legendreQ_flux hx
      dsimp only [radialFlux, fluxJet] at hf ⊢
      linear_combination k * hf

end KerrRadial
