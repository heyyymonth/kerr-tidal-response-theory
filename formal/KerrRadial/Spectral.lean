import KerrRadial.Basic
import Mathlib.Tactic.LinearCombination

/-!
Two Laurent recurrences for the separation parameter 6+d, with forcing F+dH.
Indices 1 and 3 here mean the coefficients of x⁻¹ and x⁻³. The recurrence
hypotheses are explicit. The full Laurent series and its convergence in x
are justified separately.
-/

noncomputable section

namespace KerrRadial

open Filter
open scoped Topology

/-- The inverse-cubic coefficient after cancellation of the resonance at d=0. -/
def spectralTail (f₁ H₁ H₃ d : ℝ) : ℝ := (2 * H₁ - f₁ / 3) / (6 + d) - H₃

theorem spectral_recurrence (f₁ f₃ H₁ H₃ d u t : ℝ)
    (hres : f₃ = f₁ / 3) (hd : d ≠ 0) (h6 : 6 + d ≠ 0)
    (hu : (-6 - d) * u = f₁ + d * H₁)
    (ht : -d * t = f₃ + d * H₃ + 2 * u) :
    t = spectralTail f₁ H₁ H₃ d := by
  rw [hres] at ht
  rw [spectralTail, eq_sub_iff_add_eq, eq_div_iff h6]
  apply mul_left_cancel₀ hd
  linear_combination -(6 + d) * ht + 2 * hu

/-- Any pair satisfying the recurrences sufficiently near zero, excluding zero,
has this real limit for the inverse-cubic coefficient. -/
theorem spectral_recurrence_limit (f₁ f₃ H₁ H₃ : ℝ) (u t : ℝ → ℝ)
    (hres : f₃ = f₁ / 3)
    (hrec : ∀ᶠ d in 𝓝[≠] (0 : ℝ),
      (-6 - d) * u d = f₁ + d * H₁ ∧ -d * t d = f₃ + d * H₃ + 2 * u d) :
    Tendsto t (𝓝[≠] (0 : ℝ)) (𝓝 (-f₁ / 18 + H₁ / 3 - H₃)) := by
  have hc : ContinuousAt (fun d : ℝ => 6 + d) 0 := continuousAt_const.add continuousAt_id
  have h6 : ∀ᶠ d in 𝓝[≠] (0 : ℝ), 6 + d ≠ 0 :=
    (hc.eventually_ne (by norm_num)).filter_mono nhdsWithin_le_nhds
  have hd : ∀ᶠ d in 𝓝[≠] (0 : ℝ), d ≠ 0 := self_mem_nhdsWithin
  have hlim : ContinuousAt (spectralTail f₁ H₁ H₃) 0 :=
    (continuousAt_const.div hc (by norm_num)).sub continuousAt_const
  rw [show -f₁ / 18 + H₁ / 3 - H₃ = spectralTail f₁ H₁ H₃ 0 by unfold spectralTail; ring]
  apply (hlim.tendsto.mono_left nhdsWithin_le_nhds).congr'
  filter_upwards [hrec, hd, h6] with d h hne hden
  exact (spectral_recurrence f₁ f₃ H₁ H₃ d (u d) (t d) hres hne hden h.1 h.2).symm

/-- The regular field has inverse-cubic coefficient h+a−2b and its source
has inverse-linear coefficient −6(h+a). The last two inputs encode H. -/
def spectralResponse (h a b H₁ H₃ : ℝ) : ℝ :=
  15 / 2 * (h + a - 2*b - spectralTail (-6 * (h+a)) H₁ H₃ 0)

theorem spectral_fixed_source (h a b : ℝ) :
    spectralResponse h a b 0 0 = 5*(h+a) - 15*b := by
  unfold spectralResponse spectralTail
  ring

theorem spectral_fixed_rotation (h a b r : ℝ) :
    spectralResponse (h+r) a b 0 0 = spectralResponse h a b 0 0 + 5*r := by
  rw [spectral_fixed_source, spectral_fixed_source]
  ring

/-- The polar part of H is −h/(x−1) − θ(a/(x+1) + b/(x+1)²).
Polynomial additions leave both inverse-power coefficients unchanged. -/
def spectralPoleResponse (h a b θ : ℝ) : ℝ :=
  spectralResponse h a b (-h - θ*a) (-h - θ*(a-2*b))

theorem spectral_interpolation (h a b θ : ℝ) :
    spectralPoleResponse h a b θ = (1-θ)*(5*a-15*b) := by
  unfold spectralPoleResponse spectralResponse spectralTail
  ring

theorem spectral_pole_rotation (h a b θ r : ℝ) :
    spectralPoleResponse (h+r) a b θ = spectralPoleResponse h a b θ := by
  rw [spectral_interpolation, spectral_interpolation]

theorem spectral_horizon_pole (h a b : ℝ) :
    spectralPoleResponse h a b 0 = 5*a-15*b := by
  rw [spectral_interpolation, sub_zero, one_mul]

theorem spectral_both_poles (h a b : ℝ) :
    spectralPoleResponse h a b 1 = 0 := by
  rw [spectral_interpolation, sub_self, zero_mul]

theorem spectral_corrected_values :
    let h : ℝ := 1088/218295
    let a : ℝ := -512/24255
    let b : ℝ := -64/24255
    spectralResponse h a b 0 0 = -256/6237 ∧
    spectralPoleResponse h a b 0 = -320/4851 ∧
    spectralPoleResponse h a b 1 = 0 ∧
    spectralPoleResponse h a b (-4/5) = -64/539 := by
  norm_num [spectral_fixed_source, spectral_interpolation]

/-- On the corrected pole data all real values occur, each for a unique θ. -/
theorem spectral_corrected_all_values (h target : ℝ) :
    ∃! θ : ℝ, spectralPoleResponse h (-512/24255) (-64/24255) θ = target := by
  refine ⟨1 + 4851*target/320, ?_, ?_⟩
  · dsimp only
    rw [spectral_interpolation]
    ring
  · intro θ heq
    rw [spectral_interpolation] at heq
    linear_combination 4851/320 * heq

/-! Source tests on the first variation. The A and B inputs are the
coefficients of (x−1)⁻ʲ and (x+1)⁻ʲ in H. The correspondence between
these data and rational residues is computed separately. -/

def positiveDefect (h A₁ A₂ : ℝ) : ℝ := A₁ + 3*A₂ + h

def negativeDefect (a b B₁ B₂ B₃ : ℝ) : ℝ := B₁ - 3*B₂ + 3*B₃/2 + a - 3*b

theorem positiveDefect_zero_iff (h A₁ A₂ : ℝ) :
    positiveDefect h A₁ A₂ = 0 ↔ ∃ u : ℝ, A₁ = -6*u-h ∧ A₂ = 2*u := by
  unfold positiveDefect
  constructor
  · intro he
    exact ⟨A₂/2, by linarith, by ring⟩
  · rintro ⟨u, rfl, rfl⟩
    ring

theorem negativeDefect_zero_iff (a b B₁ B₂ B₃ : ℝ) :
    negativeDefect a b B₁ B₂ B₃ = 0 ↔
      ∃ v w : ℝ, B₁ = -6*v-a ∧ B₂ = -2*v-4*w-b ∧ B₃ = -8*w := by
  unfold negativeDefect
  constructor
  · intro he
    exact ⟨-(B₁+a)/6, -B₃/8, by ring, by linarith, by ring⟩
  · rintro ⟨v, w, rfl, rfl, rfl⟩
    ring

theorem spectral_defect_sum (h a b A₁ A₂ B₁ B₂ B₃ : ℝ) :
    spectralResponse h a b (A₁ + B₁) (A₁ + 2*A₂ + B₁ - 2*B₂ + B₃) =
      5 * (positiveDefect h A₁ A₂ + negativeDefect a b B₁ B₂ B₃) := by
  unfold spectralResponse spectralTail positiveDefect negativeDefect
  ring

theorem spectral_zero_iff_defects_cancel (h a b A₁ A₂ B₁ B₂ B₃ : ℝ) :
    spectralResponse h a b (A₁ + B₁) (A₁ + 2*A₂ + B₁ - 2*B₂ + B₃) = 0 ↔
      positiveDefect h A₁ A₂ + negativeDefect a b B₁ B₂ B₃ = 0 := by
  rw [spectral_defect_sum]
  simp

/-- Simple pole residues of the normalized local homogeneous tests against
the affine forcing F + d H. These formulas use only the forcing data. -/
def positivePeriod (h A₁ A₂ d : ℝ) : ℝ :=
  -6*h + d*A₁ + (6+d)*(2*h + d*A₂)/2

def negativePeriod (a b B₁ B₂ B₃ d : ℝ) : ℝ :=
  -6*a + d*B₁ - (6+d)*(-2*a - 4*b + d*B₂)/2 + (6+d)*(4+d)*(-8*b + d*B₃)/16

theorem affine_period_expansion (h a b A₁ A₂ B₁ B₂ B₃ d : ℝ) :
    positivePeriod h A₁ A₂ d = d*positiveDefect h A₁ A₂ + d^2*A₂/2 ∧
    negativePeriod a b B₁ B₂ B₃ d = d*negativeDefect a b B₁ B₂ B₃ +
      d^2*(-B₂/2 + 5*B₃/8 - b/2) + d^3*B₃/16 := by
  unfold positivePeriod negativePeriod positiveDefect negativeDefect
  constructor <;> ring

/-- A condition on both local residues throughout the real parameter interval
determines the entire polar part of an affine source variation. -/
theorem affine_periods_iff (h a b A₁ A₂ B₁ B₂ B₃ : ℝ) :
    (∀ d : ℝ, |d| < 1 → positivePeriod h A₁ A₂ d = 0 ∧
       negativePeriod a b B₁ B₂ B₃ d = 0) ↔
      A₁ = -h ∧ A₂ = 0 ∧ B₁ = -a ∧ B₂ = -b ∧ B₃ = 0 := by
  constructor
  · intro hp
    obtain ⟨p, m⟩ := hp (1/2) (by rw [abs_lt]; norm_num)
    obtain ⟨q, n⟩ := hp (-1/2) (by rw [abs_lt]; norm_num)
    have r := (hp (1/4) (by rw [abs_lt]; norm_num)).2
    unfold positivePeriod at p q
    unfold negativePeriod at m n r
    exact ⟨by linarith only [p, q], by linarith only [p, q],
      by linarith only [m, n, r], by linarith only [m, n, r], by linarith only [m, n, r]⟩
  · rintro ⟨rfl, rfl, rfl, rfl, rfl⟩ d _
    unfold positivePeriod negativePeriod
    constructor <;> ring

theorem affine_periods_response_zero (h a b A₁ A₂ B₁ B₂ B₃ : ℝ)
    (hp : ∀ d : ℝ, |d| < 1 → positivePeriod h A₁ A₂ d = 0 ∧
       negativePeriod a b B₁ B₂ B₃ d = 0) :
    spectralResponse h a b (A₁ + B₁) (A₁ + 2*A₂ + B₁ - 2*B₂ + B₃) = 0 := by
  obtain ⟨rfl, rfl, rfl, rfl, rfl⟩ := (affine_periods_iff ..).mp hp
  rw [spectral_defect_sum]
  unfold positiveDefect negativeDefect
  ring

end KerrRadial
