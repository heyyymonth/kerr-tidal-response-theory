# Kerr Tidal Response Theory

Classical general relativity · Rotating black holes · Nonlinear tidal response

**Contributed by Hemanth.**

Venkata Hemanth Athota · Independent researcher · Working research notes

[![Research verification](https://github.com/heyyymonth/kerr-tidal-response-theory/actions/workflows/verify.yml/badge.svg)](https://github.com/heyyymonth/kerr-tidal-response-theory/actions/workflows/verify.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

This project studies stationary, axisymmetric perturbations of a Kerr black
hole. The mathematical problem is to construct interacting tidal fields,
establish regularity, and define a response coefficient when the perturbation
equation itself has a nonlinear source. The physical interpretation asks which
part of the deformed geometry can be attributed to the black hole's response.

The first calculation couples quadrupolar and hexadecapolar seed fields through
second order in spin. It gives regular mixed fields for explicit boundary data
and a quadrupolar connection coefficient whose value depends on the chosen
subtraction. An independently matched physical Love coefficient remains open.

## Results

**Can the same applied field fit several outer surfaces?** The
[outer boundary calculation](docs/outer-boundary.md) gives a sharp test
for the corrected five-mode problem. With two angular profiles recovered
from the source, satisfying the rule on any two confocal surfaces forces the
comparison to vanish. Allowing one angular Laplacian on each profile
raises the threshold to five surfaces, or four with a fixed monopole.
Adding one more profile permits **every real comparison**, even with
the monopole fixed on every surface. The open question is which angular
dependence an independent exterior construction requires.

**What can be learned without measuring the quadrupole directly?**
In the five-mode problem, the [exterior calculation](docs/exterior-data.md)
recovers the comparison from the monopole and four higher axis
coefficients. Adding degree ten makes that test inconclusive. For a
broader class with bounded absolute normal flux, the complete remaining
sequence fixes the answer and finitely many terms give a sharp error
bound. A pure spherical quadrupole shows why the flux condition matters.
The independent reference data needed to apply the test remain open.

**A conditional zero.** The [angular calculation](docs/analyticity.md#5-an-angular-prescription-that-passes-both-tests)
predicts the corrected field's inverse-cubic coefficient **−2368/218295**
from the source. The actual field has that same nonzero coefficient.
Their difference gives **zero** under this prescription in every tested
frame. The prescription restricts the applied reference's value on the
symmetry axis to a polynomial. The [axis trace theorem](docs/analyticity.md#6-which-polynomial-traces-come-from-full-solutions)
shows that this restriction already excludes every decaying homogeneous
difference in the finite angular class. Smoothness on the exterior axis
alone does not require it.

**Does analyticity suffice?** Even with a convergent Laurent expansion
and a common rotation law, [analytic variations of the source](docs/analyticity.md)
can give **every real comparison** on the same regular field. Two local
flux residues explain the freedom. The comparison vanishes exactly when
their first variations cancel.

**Transporting the reference.** For the corrected mixed field, the difference
between a solution and a reference with the same source is invariant when
both undergo the same rigid rotation. Even then, two rules constructed from
the source alone give **zero** and **−64/539** on the same solution. They
disagree about which part of the inverse-cubic term belongs to the reference.
The [transport theorem](docs/reference-transport.md) shows exactly what
remains free for linear prescriptions on this five-dimensional source space.
An independent normalization is still needed.

The [linear](docs/linear-construction.md) and
[mixed](docs/mixed-construction.md) constructions give explicit Ernst
potentials satisfying their perturbative equations. Local metric regularity
uses a known distorted-Kerr family. The uniqueness argument assumes finitely
many angular modes, complete exterior data, fixed gauge and rod conventions,
and a common smooth horizon chart. The prescribed growing fields include
spin-linked odd sectors; their identification with purely electric physical
tides has not been established.

The [radial reduction](docs/radial-response.md) compares two references
constructed from the source. Writing the connection coefficient as
$b=b_0+\chi^2 b_2+\cdots$ gives:

| Reference convention | $b_0$ | $b_2$ |
|---|---:|---:|
| Primitive with zero finite part at infinity | $0$ | $-16172/218295$ |
| Formal Frobenius reference with two specified coefficients set to zero | $0$ | $-17760/218295$ |

The change is in the definition of the coefficient; the regular metric stays
the same. Homogeneous-solution calibration and a static zero therefore do not
fix an absolute sourced response. The [prescription classification](docs/prescription-freedom.md)
proves that linear reference rules on the two-dimensional source space differ
by a source-dependent constant. Static calibration leaves exactly one scalar;
same-source differences cancel it. Selecting that scalar requires an additional
independent condition. This classification is checked in Lean.

An earlier [horizon-curvature calculation](mixed-horizon.md) reconstructs a
local obstruction to a singular decaying seed in a restricted vacuum family.
That obstruction does not determine the regular solution driven by interacting
fields. A vanishing response would also allow tidal deformation of the horizon.

An [explicit boundary variation](docs/linear-construction.md#7-an-explicit-boundary-data-variation)
removes the leading magnetic octupolar term from the hexadecapolar driver.
Its [metric reconstruction](docs/linear-construction.md#8-metric-extension-and-leading-magnetic-curvature)
extends through the horizon and both axes at the retained orders. A direct
Ricci calculation admits a family of constant shifts. Keeping the Kerr time
transition fixed selects just one of them. A separate
[choice of frame](docs/linear-construction.md#9-fixed-horizon-time-and-a-choice-of-frame)
gives an explicit alternative pair of linear fields.

The [changed mixed solution](docs/changed-drivers.md) includes the product
of the two rotations. Reapplying the original radial rules along the
proportional rotation path produces two separate zeros. When the rates vary
independently, [exactly two frames](docs/reference-transport.md#4-two-simultaneous-zeros-when-the-rules-are-reset)
give simultaneous zeros. Both lie outside the rectangle between the unrotated
and prescribed frames. Even agreement on a raw zero can depend on the frame.

## Reading guide

| Note | Content |
|---|---|
| [Target problem and project map](docs/target-problem.md) | Dependencies, admissible-field specification and unresolved target data. |
| [Ernst equation](docs/ernst-equation.md) | Conventions, static seeds and mixed source equation. |
| [Linear construction](docs/linear-construction.md) | Driver fields, boundary data, regularity and restricted uniqueness. |
| [Mixed construction](docs/mixed-construction.md) | Driven interaction through spin squared. |
| [Changed drivers](docs/changed-drivers.md) | Alternative mixed field, its vacuum and horizon checks, and the two frame-dependent zeros. |
| [Radial response](docs/radial-response.md) | Source subtraction, connection coefficient and its ambiguity. |
| [Prescription freedom](docs/prescription-freedom.md) | Classification of linear references and the remaining calibrated scalar. |
| [Reference transport](docs/reference-transport.md) | Rotation of a solution and reference together, two invariant rules and the remaining freedom. |
| [Analyticity and response](docs/analyticity.md) | Horizon test, radial continuation, angular projection and the axis trace theorem. |
| [Exterior data](docs/exterior-data.md) | Recovery without the inverse cube, a sharp uncertainty bound, a surface test and an isolated mass-moment comparison. |
| [Outer boundary](docs/outer-boundary.md) | Exact numbers of surfaces needed for one field, moving-boundary limits and a pure quadrupole that survives the enlarged rule. |
| [Response definition](docs/response-definition.md) | Tensor structures and the combination accessible in alignment. |
| [Regularity and matching](docs/regularity-and-matching.md) | Physical interpretation and remaining matching obligations. |
| [Claims and evidence](CLAIMS.md) | Results, assumptions and limits. |
| [Verification](docs/verification.md) | Symbolic checks, Lean proofs and unformalized steps. |

[Research history](research-context.md) explains the choice of problem and
approaches set aside. The [project map](docs/target-problem.md) records the current
scope and remaining work. The [literature audit](docs/literature-audit.md) distinguishes
published results, preprints and the scope of each source inspection.

## Reproduction

Python calculations and reproduction tools are in
[verification](verification/README.md); Lean proofs are in
[formal](formal/README.md), and saved calculation records are in `results/`.

Use Python 3.11 and the pinned dependencies:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m pip check
.venv/bin/python verification/verify_reproduction.py
.venv/bin/python verification/verify_formal_transcription.py
```

This reruns seven calculations, compares their complete outputs and hashes with
the saved records, and checks local Markdown file links. It does not rewrite
expected results. See [provenance](PROVENANCE.md), the
[execution receipt](results/reproduction.json) and the
[CI workflow](.github/workflows/verify.yml).

The [Lean project](formal/README.md) checks selected radial and metric identities.
Its theorem statements and assumptions are listed separately from the symbolic
checks. The full Kerr construction remains outside the formalization.

## Attribution

Use [CITATION.cff](CITATION.cff) or [CITATION.bib](CITATION.bib) with the exact
Git revision, and cite the [primary papers](references.bib) for their results.
These are working notes, not a peer-reviewed manuscript. Original code and
documentation use the [MIT license](LICENSE). Contact and assistance disclosure
are in [AUTHORS.md](AUTHORS.md).
