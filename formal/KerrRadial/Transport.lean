import KerrRadial.Prescriptions

/-!
Common additive transport in the exterior radial problem.
The relation between a change of frame and the additive term D must
be established separately. The source need not lie in the original
two-dimensional span, and no horizon condition is imposed on a reference.
-/

noncomputable section

namespace KerrRadial

/-- R₁ is the actual first derivative on the exterior. The second derivative
is required pointwise and need not extend through the horizon. -/
def SolvesRadial (R R₁ F : ℝ → ℝ) : Prop :=
  ∀ x, 1 < x → HasDerivAt R (R₁ x) x ∧
    ∃ r₂, HasDerivAt R₁ r₂ x ∧ radialJet x (R x) (R₁ x) r₂ = F x

def IsRadialPrimitive (F J : ℝ → ℝ) : Prop :=
  ∀ x, 1 < x → HasDerivAt J (legendreP x * F x) x

def radialFlux (R R₁ : ℝ → ℝ) (x : ℝ) : ℝ := fluxJet x (R x) (R₁ x)

def radialConnection (J R R₁ : ℝ → ℝ) (x : ℝ) : ℝ := J x - radialFlux R R₁ x

variable {R R₁ T T₁ D D₁ F G J K : ℝ → ℝ}

theorem SolvesRadial.add (hR : SolvesRadial R R₁ F) (hD : SolvesRadial D D₁ G) :
    SolvesRadial (R + D) (R₁ + D₁) (F + G) := by
  intro x hx
  obtain ⟨hr, r₂, hr₁, er⟩ := hR x hx
  obtain ⟨hd, d₂, hd₁, ed⟩ := hD x hx
  refine ⟨hr.add hd, r₂ + d₂, hr₁.add hd₁, ?_⟩
  simp only [Pi.add_apply, ← er, ← ed, radialJet]
  ring

theorem SolvesRadial.flux_primitive (hR : SolvesRadial R R₁ F) :
    IsRadialPrimitive F (radialFlux R R₁) := by
  intro x hx
  obtain ⟨hr, r₂, hr₁, er⟩ := hR x hx
  rw [← er]
  exact flux_hasDerivAt R R₁ x r₂ hr hr₁

theorem radialFlux_add (R R₁ D D₁ : ℝ → ℝ) :
    radialFlux (R + D) (R₁ + D₁) = radialFlux R R₁ + radialFlux D D₁ := by
  funext x
  simpa only [radialFlux, one_mul, Pi.add_apply] using
    flux_linear x (R x) (R₁ x) (D x) (D₁ x) 1

theorem radialConnection_constant (hR : SolvesRadial R R₁ F) (hJ : IsRadialPrimitive F J)
    {x y : ℝ} (hx : 1 < x) (hy : 1 < y) :
    radialConnection J R R₁ x = radialConnection J R R₁ y := by
  apply exterior_constant_of_hasDerivAt_zero _ _ hx hy
  intro t ht
  simpa only [sub_self] using (hJ t ht).sub (hR.flux_primitive t ht)

/-- Adding the same field to both solutions preserves their difference of
connections, even across radii and independently of both subtraction rules.
J and K cancel algebraically, so this needs no derivative assumption on them. -/
theorem common_transport (hR : SolvesRadial R R₁ F) (hT : SolvesRadial T T₁ F)
    (hD : SolvesRadial D D₁ G) :
    SolvesRadial (R + D) (R₁ + D₁) (F + G) ∧
    SolvesRadial (T + D) (T₁ + D₁) (F + G) ∧
    ∀ (J K : ℝ → ℝ) (x y : ℝ), 1 < x → 1 < y →
      radialConnection K (R + D) (R₁ + D₁) x - radialConnection K (T + D) (T₁ + D₁) x =
      radialConnection J R R₁ y - radialConnection J T T₁ y := by
  refine ⟨hR.add hD, hT.add hD, ?_⟩
  intro J K x y hx hy
  have heq := radialConnection_constant hR hT.flux_primitive hx hy
  simp only [radialConnection, radialFlux_add, Pi.add_apply, same_source_difference]
  simpa only [add_sub_add_right_eq_sub] using heq

theorem transported_primitive (hJ : IsRadialPrimitive F J) (hD : SolvesRadial D D₁ G) :
    IsRadialPrimitive (F + G) (J + radialFlux D D₁) := by
  intro x hx
  rw [Pi.add_apply, mul_add]
  exact (hJ x hx).add (hD.flux_primitive x hx)

/-- A reference of flux J has transported flux J+C[D]. Its connection
remains zero in this transported prescription at every exterior point. -/
theorem reference_transport (hR : SolvesRadial R R₁ F) (hT : SolvesRadial T T₁ F)
    (hD : SolvesRadial D D₁ G) (hJ : IsRadialPrimitive F J)
    (hTJ : ∀ t, 1 < t → radialFlux T T₁ t = J t)
    {x y : ℝ} (hx : 1 < x) (hy : 1 < y) :
    IsRadialPrimitive (F + G) (J + radialFlux D D₁) ∧
    radialFlux (T + D) (T₁ + D₁) x = (J + radialFlux D D₁) x ∧
    radialConnection (J + radialFlux D D₁) (R + D) (R₁ + D₁) x =
      radialConnection J R R₁ y := by
  have hflux : radialFlux (T + D) (T₁ + D₁) x = (J + radialFlux D D₁) x := by
    rw [radialFlux_add, Pi.add_apply, Pi.add_apply, hTJ x hx]
  refine ⟨transported_primitive hJ hD, hflux, ?_⟩
  have heq := (common_transport hR hT hD).2.2 J (J + radialFlux D D₁) x y hx hy
  simpa only [radialConnection, hflux, hTJ y hy, sub_self, sub_zero] using heq

/-- A freshly normalized primitive K introduces exactly one constant error
for this pair of sources. Its value can be read at any exterior point y. -/
theorem transport_defect (hJ : IsRadialPrimitive F J) (hD : SolvesRadial D D₁ G)
    (hK : IsRadialPrimitive (F + G) K) (R R₁ : ℝ → ℝ)
    {x y : ℝ} (hx : 1 < x) (hy : 1 < y) :
    radialConnection K (R + D) (R₁ + D₁) x - radialConnection J R R₁ x =
      K y - (J y + radialFlux D D₁ y) := by
  have heq := exterior_constant_of_hasDerivAt_zero (fun t => K t - (J + radialFlux D D₁) t)
    (fun t ht => by
      simpa only [sub_self] using (hK t ht).sub (transported_primitive hJ hD t ht)) hx hy
  simp only [Pi.add_apply] at heq
  simp only [radialConnection, radialFlux_add, Pi.add_apply]
  rw [← heq]
  ring

/-! The rational pole terms. All differential identities are on x > 1.
The pole at −1 refers to a denominator of the rational expression. -/

theorem positive_simple_pole (h : ℝ) :
    SolvesRadial (fun x => h / (x - 1)) (fun x => -h / (x - 1)^2)
      (fun x => 2*h / (x - 1)^2 - 6*h / (x - 1)) := by
  intro x hx
  have hm : x - 1 ≠ 0 := by linarith
  have hs := (hasDerivAt_id' x).sub_const 1
  refine ⟨?_, 2*h / (x - 1)^3, ?_, ?_⟩
  · convert (hasDerivAt_const x h).div hs hm using 1
    ring
  · convert (hasDerivAt_const x (-h)).div (hs.pow 2) (pow_ne_zero 2 hm) using 1
    field_simp [hm]
    ring
  · dsimp only [radialJet, p]
    field_simp [hm]
    ring

theorem negative_simple_pole (a : ℝ) :
    SolvesRadial (fun x => a / (x + 1)) (fun x => -a / (x + 1)^2)
      (fun x => -2*a / (x + 1)^2 - 6*a / (x + 1)) := by
  intro x hx
  have hp : x + 1 ≠ 0 := by linarith
  have hs := (hasDerivAt_id' x).add_const 1
  refine ⟨?_, 2*a / (x + 1)^3, ?_, ?_⟩
  · convert (hasDerivAt_const x a).div hs hp using 1
    ring
  · convert (hasDerivAt_const x (-a)).div (hs.pow 2) (pow_ne_zero 2 hp) using 1
    field_simp [hp]
    ring
  · dsimp only [radialJet, p]
    field_simp [hp]
    ring

theorem negative_double_pole (b : ℝ) :
    SolvesRadial (fun x => b / (x + 1)^2) (fun x => -2*b / (x + 1)^3)
      (fun x => -8*b / (x + 1)^3 - 4*b / (x + 1)^2) := by
  intro x hx
  have hp : x + 1 ≠ 0 := by linarith
  have hs := (hasDerivAt_id' x).add_const 1
  refine ⟨?_, 6*b / (x + 1)^4, ?_, ?_⟩
  · convert (hasDerivAt_const x b).div (hs.pow 2) (pow_ne_zero 2 hp) using 1
    field_simp [hp]
    ring
  · convert (hasDerivAt_const x (-2*b)).div (hs.pow 3) (pow_ne_zero 3 hp) using 1
    field_simp [hp]
    ring
  · dsimp only [radialJet, p]
    field_simp [hp]
    ring

/-! Coefficient algebra conditional on the Laurent expansion.
Here t is the coefficient of x^(-3) in the field. The source coefficients
are u at (x−1)^(-2), v at (x+1)^(-1) and w at (x+1)^(-3). -/

def horizonPoleRule (t u : ℝ) : ℝ := 15/2 * (t - u/2)

def bothPolesRule (t u v w : ℝ) : ℝ := 15/2 * (t - u/2 + v/6 - w/4)

theorem pole_rule_values (t h a b k : ℝ) (ht : t = h + a - 2*b + 2*k/15) :
    horizonPoleRule t (2*h) = 15/2 * (a - 2*b) + k ∧
    bothPolesRule t (2*h) (-6*a) (-8*b) = k := by
  rw [ht]
  unfold horizonPoleRule bothPolesRule
  constructor <;> ring

/-- A common additional pole r/(x−1) adds r to t and 2r to u. -/
theorem pole_rule_transport (t u v w r : ℝ) :
    horizonPoleRule (t + r) (u + 2*r) = horizonPoleRule t u ∧
    bothPolesRule (t + r) (u + 2*r) v w = bothPolesRule t u v w := by
  unfold horizonPoleRule bothPolesRule
  constructor <;> ring

theorem corrected_pole_values (t h : ℝ) (ht : t = h - 512/24255 + 2*(64/24255)) :
    horizonPoleRule t (2*h) = -64/539 ∧
    bothPolesRule t (2*h) (1024/8085) (512/24255) = 0 := by
  rw [ht]
  unfold horizonPoleRule bothPolesRule
  constructor <;> ring

end KerrRadial
