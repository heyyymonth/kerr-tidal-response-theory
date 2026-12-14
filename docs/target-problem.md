# Target problem and project map

The immediate mathematical question is how to define an absolute response for a
sourced perturbation equation. The original physical question concerns the
aligned mass-quadrupole response at order $\eta_2\eta_4\chi^2$. These questions
meet only after the applied fields, parameter conventions and response
prescription have been identified. The constructed seed amplitudes
$\epsilon_2,\epsilon_4$ are not yet identified with the physical
$\eta_2,\eta_4$.

## Dependencies and current position

```mermaid
flowchart TD
    E["Available: governing equations and mixed source"]
    A["Open: complete target exterior data and allowed equivalences"]
    B["Established in the reduced problem: reference freedom"]
    P["Available: explicit seed-family fields through spin squared"]
    C["Available: alternative linear pair with fixed horizon time and a declared frame"]
    D["Constructed: mixed solution for one polynomial prescription"]
    F["Established: raw zeros depend on frame"]
    G["Proved: common transport preserves the radial difference"]
    H["Proved: one scalar survives static and rotation tests on five sources"]
    I["Proved: analytic radial continuations still allow every real value"]
    J["Conditional zero: the first variations of two flux residues cancel"]
    K["Computed: an angular prescription with polynomial axis data gives zero"]
    L["Proved in finite modes: polynomial traces exclude decaying differences"]
    O["Proved: five exterior coefficients suffice through degree eight"]
    U["Counterexample: degree ten can hide the comparison"]
    V["Bounded absolute flux: sharp error at finite order and uniqueness from the full sequence"]
    S["One reference on several surfaces: sharp thresholds for specified profiles"]
    W["More angular freedom: a pure quadrupole survives on every surface"]
    N["Open: derive the angular dependence and subtraction from independent data"]
    T["Audit the existing fields against the target data; correct if needed"]
    R["Prove a response theorem under the declared assumptions"]
    M["Identify external amplitudes and match to the original response"]
    E --> A
    E --> P
    E --> B
    A --> T
    P --> T
    P --> C
    C --> T
    C --> D
    D --> F
    F --> G
    G --> H
    B --> H
    H --> I
    I --> J
    J --> K
    K --> L
    L --> O
    O --> U
    U --> V
    O --> S
    V --> S
    S --> W
    S --> N
    W --> N
    D --> T
    T --> R
    N --> R
    R --> M
    M -. may supply normalization .-> N
    M -. may supply target data .-> A
```

This is a dependency map, not a fraction-complete estimate. The existing
construction solves a specified problem beside the still-open target-data
problem. The [prescription theorem](prescription-freedom.md) classifies reference
freedom in its reduced radial equation; it does not select the target data or
the additional normalization. Lean verifies selected statements along this map,
not the entire chain.

## Admissible fields: a parameterized specification

The following specification separates fixed scope from data that must still be
supplied. It defines a family of boundary-value problems indexed by complete
exterior data $d$. It does not assert existence for arbitrary $d$ or claim that
the original pure-electric problem has already been selected.

1. **Geometry and domain.** Use four-dimensional stationary, axisymmetric,
   reflection-symmetric vacuum perturbations of a reference Kerr geometry with
   $M>0$ and $|\chi|<1$. In the fixed prolate chart the exterior is $x>1$,
   $-1<y<1$. Horizon, axes and their corners are handled by metric extension.
   Small-amplitude metric statements are local on compact exterior regions;
   growing tides are not required to remain small at arbitrary radius.
2. **Formal order and function class.** Retain the coefficients of
   $\epsilon_2$, $\epsilon_4$ and $\epsilon_2\epsilon_4$ through $\chi^2$,
   with the real-even and imaginary-odd parity of the construction. Each
   coefficient has a finite Legendre expansion with rational radial coefficients
   and no poles in $x>1$. This initial rational class makes the polynomial
   exterior part and exceptional partial-fraction residue well defined; it is
   a restriction of the mathematical comparison, not a requirement of physics.
   Require sufficient differentiability for the field equation and metric
   reconstruction. No convergence of a full
   spin series, infinite angular expansion or unrestricted all-tide expansion
   is assumed. Pure amplitude-square sectors are outside the extracted mixed
   coefficient calculation, rather than asserted to vanish in the full metric.
3. **Equations.** Use the independently varied normalized Ernst equation and
   its [linear](linear-construction.md) and [mixed](mixed-construction.md)
   recursions. The mixed source is determined from the selected linear fields;
   it must be recomputed if those fields change. A purported source is never
   defined by applying the operator to a proposed solution.
4. **Inner conditions.** Require the reconstructed metric to extend smoothly
   in a common horizon-penetrating chart with a Killing horizon of constant
   angular velocity. Require a regular axis with elementary flatness and
   compatible horizon-axis corner charts. Boundedness of the Ernst potential
   is not a substitute. Nor is boundedness of
   $R_j=\Pi_2(w_j)/f$, since $f=(x-1)/(x+1)$ vanishes at the horizon.
5. **Fixed representative.** Retain the declared rod/coordinate convention,
   time and azimuth normalization, twist origin, and exceptional-mode extraction
   rule of the construction for the initial mathematical comparison. Fix the raw
   reference parameters $M,\chi$; the prescribed numerical values of the
   perturbative exceptional-mode coefficients belong to $d$.
   Equality of response values is asserted within this fixed representative.
   A transformation to another gauge must transport the fields, operator,
   exterior data, basis and response rule together; coordinate independence is
   a further theorem, not part of the present radial classification.
6. **Exterior data $d$.** Supply the full nondecaying parts at every retained
   angular and spin order, together with the prescribed exceptional spin
   residue. Supply mixed data as well as the two linear
   drivers. For the present rational family these data are the recorded
   polynomial parts, with the spin-residue rule specified in the construction
   notes. A broader class allowing nonrational radial functions or logarithmic
   asymptotics would require a new boundary-data definition and new analysis.

The known construction supplies one explicit choice $d_{\rm seed}$. Its local
regularity and finite-mode uniqueness arguments are in the construction notes.
The intended physical choice $d_{\rm target}$ is still to be calibrated. This
distinction prevents a definition chosen around an available solution from
being mistaken for a solution of the original problem.

## Compatibility calculation still required

| Data | Existing construction | Required comparison |
|---|---|---|
| Linear electric patterns | Pole-normalized harmonic seeds with explicit leading coefficients | Relate seed amplitudes to the external moments in the [response definition](response-definition.md). |
| Odd spin-dependent sectors | Explicit growing terms linked to rotation | Separate independent applied magnetic data, forced twist and frame effects. |
| Even spin-squared sectors | Explicit solutions of the seed-family recursion | Propagate any lower-order change through the recursion. |
| Mixed exterior data | Those induced with no independently added mixed seed | State target mixed data independently and compare every retained sector. |
| Background and exceptional modes | Fixed rod, spin-residue and normalization conventions | Establish how these conventions represent fixed physical mass, spin and external frame. |

Setting independent applied magnetic moments to zero does not remove every
spin-generated odd term. Erasing such terms without recomputing the affected
recursion is not an admissible change. The audit must either prove equality of
the complete data, or specify corrections and re-establish the equations and
regularity for the corrected fields.

The [explicit boundary variation](linear-construction.md#7-an-explicit-boundary-data-variation)
now supplies a first compatibility calculation: a homogeneous odd $j=3$
addition and its required real spin-squared completion remove the hexadecapolar
driver's leading odd growing term. The dipole data stay fixed, lower odd terms
remain, and the mixed source changes. Its [metric extension](linear-construction.md#8-metric-extension-and-leading-magnetic-curvature)
is now established at the formal amplitude-linear, spin-squared order. The
removed highest-growing term has nonzero magnetic octupolar curvature in the
declared frame. Full physical source identification remains open.

The [fixed-time and frame comparison](linear-construction.md#9-fixed-horizon-time-and-a-choice-of-frame)
supplies a concrete alternative linear pair. Section 8's original correction
extends in an adjusted time chart. Within the constant family, only $c=18$
uses the original Kerr time transition. The subsequent azimuthal rotation
transports the ingoing azimuth with it. Comparisons requiring identical
coordinates must use the same transported frame for all candidates.
The two rotations fix the constant weighted angular shifts. These restrictions
do not select all possible even electric multipoles or physically matched charges.

## Response requirements

The reduced problem uses the fixed radial operator, field variable and
Legendre basis in [radial response](radial-response.md). The
[prescription theorem](prescription-freedom.md) states exactly which reference
maps are being compared: real-linear maps of the two-dimensional source space,
whose derivative is $P_2F$ on $x>1$.

Within that class, agreement on the static source leaves one free scalar.
An additional independent normalization on the second source fixes the remaining
freedom on this space. This is a statement about sufficiency of data for that
mathematical class; it does not justify any particular normalization or extend
the conclusion to a larger source space. In particular, choosing the reference
after extracting a number so as to make it zero is not evidence for vanishing.

Same-source response differences cancel additive reference shifts in the fixed
coordinate and basis. They need not supply a nontrivial observable: complete
data and uniqueness may leave only one admissible solution to compare.

## Assessment and next priority

The original vanishing conjecture has not been established. The most substantial
Kerr-specific work is the explicit linear and mixed construction for known
seed-family data. The Lean prescription theorem verifies a narrower calculus
and linear-algebra statement about references for fixed radial sources. It
does not supply the missing field calibration or favor zero over nonzero.

The [alternative mixed construction](changed-drivers.md) changes the source.
The two original radial rules have disjoint zeros along the proportional
rotation path. Two common zeros appear when the rotations vary independently.
The [transport theorem](reference-transport.md) proves that carrying the
reference with the solution preserves their radial comparison. The new
classification uses five sources, including three rotation increments.
After static calibration and transport, linear rules still differ by one
scalar on the corrected spin source. The two pole prescriptions give zero
and −64/539. The reduction from the metric is a separate symbolic calculation.

The [analyticity test](analyticity.md) gives a conditional result for this
last scalar. Requiring a finite horizon remainder of the reference is
equivalent to requiring zero. Analytic continuation of the radial separation
constant allows every value if the source path is free. For the Laurent
prescription the answer depends on just two local residues of the deformed
source. Their derivatives must sum to zero for vanishing. Within the explicit
transported family, the positive-endpoint derivative always vanishes. The
negative endpoint is outside the physical exterior.

The [angular prescription](analyticity.md#5-an-angular-prescription-that-passes-both-tests)
retains an axis term when the separation constant moves. Both residues
vanish for all five full sources when the auxiliary axis data are
polynomial. The [trace theorem](analyticity.md#6-which-polynomial-traces-come-from-full-solutions)
determines their odd part from the source. Polynomiality of a full
reference trace would already exclude every decaying homogeneous difference.

The [exterior-data theorem](exterior-data.md) isolates the missing information.
Growing data and the monopole allow every value. If the prolate cutoff
is eight, four additional inverse powers determine the comparison without
measuring the inverse cube. At degree ten this fails. Without a cutoff,
bounded absolute normal flux on shrinking prolate surfaces gives a
sharp uncertainty bound from a finite record and uniqueness from the
remaining infinite sequence. Even that bound requires a hypothesis
about the reference at the interior segment.

**Current result.** The [outer boundary theorem](outer-boundary.md)
tests a single reference on several confocal surfaces. With the two
recovered pole profiles, two surfaces suffice. Adding their angular
Laplacians requires five surfaces, or four with fixed monopole. One
more column permits a pure quadrupole on every surface. Bounded flux
alone cannot distinguish these possibilities.

**Next test.** Propagate independent boundary values and normal
derivatives through a source-free annulus. Determine the resulting
angular weights and which driven terms belong to the applied field.
Check whether they imply the four-column constraint or allow the
additional quadrupole. The rule has to be derived before reading off
the comparison.
The original conjecture also requires the external electric and mixed data,
observer, mass and spin labels to be calibrated.

A mathematical theorem with explicit conventions can precede physical matching.
Identification with the original independently matched coefficient requires
the latter bridge. The present ambiguity theorem shows that the chosen reduced
conditions are insufficient, not that a well-defined Love coefficient is
impossible. The [matching discussion](regularity-and-matching.md) explains how
an independently constructed reference can supply additional structure.

## Completion criteria

| Milestone | Evidence needed |
|---|---|
| Reduced reference classification | Explicit source space, derivative assumptions, global constancy, all allowed shifts and calibrated freedom; see the prescription theorem. |
| Comparison under rigid rotations | [Proved for shared lower fields](reference-transport.md). The remaining normalization needs an independently justified condition. |
| Analytic radial reference | [Conditional theorem](analyticity.md). Analyticity alone allows arbitrary values. The residue test computes the result for an independently specified path in the stated class. |
| Angular prescription and trace | The polynomial trace rule gives zero. The source fixes the odd polynomial. Whether the applied reference must exclude the quadrupolar logarithm is open. |
| Exterior data and comparison | [Proved within stated classes](exterior-data.md). Finite recovery, its breakdown, a surface criterion and a sharp bound. The actual independent reference data remain unknown. |
| Consistency across outer surfaces | [Sharp conditional thresholds](outer-boundary.md). The allowed profile space and the treatment of the driven part still require an independent derivation. |
| Target boundary-value problem | A complete $d_{\rm target}$, parameter conventions and admissible transformations that can be checked without knowing the response. |
| Target solution | Agreement with $d_{\rm seed}$ or a corrected construction, with equation and metric-regularity evidence. |
| Mathematical response theorem | An independently specified prescription and a proof of its value or remaining ambiguity. |
| Original conjecture | Calibration and matching that identify that mathematical quantity with the stated aligned response. |

A vanishing theorem and a consistently defined nonzero result are both valid
outcomes within a declared mathematical problem. Calling either a resolution of
the original independently matched conjecture requires the last bridge. The
present classification uses standard calculus and linear algebra; no novelty
claim or general Kerr Love theorem is made.
