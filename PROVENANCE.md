# Provenance and reproduction

## History

The starting directory contained nine research files and had no Git history.
All nine were read and both calculations were rerun before publication. The
fresh results matched the saved records, including script hashes. The original
files are preserved byte for byte in
[the initial import](https://github.com/heyyymonth/kerr-tidal-response-theory/commit/af774499c43b306a41612c37d629a2e41768ca43);
[import.json](provenance/import.json) records their hashes.

Subsequent commits contain the response basis, linear and mixed constructions,
and radial reduction. The
[checkpoint before the documentation review](https://github.com/heyyymonth/kerr-tidal-response-theory/tree/c5e7faaae858c8a060da524691f33ab08d1a20b6)
preserves the full accumulated handoff and research history. The review shortened
the public notes and separated the governing equations from the README. It did
not change the six calculation scripts or their expected scientific records.

The public name is **Kerr Tidal Response Theory**. The local directory retains
`kerr-tidal-response` for continuity with earlier handoff paths. Historical
context from the separate recoil project was consulted at
[revision 96f93a7](https://github.com/heyyymonth/black-hole-recoil-dynamics/tree/96f93a706f55f2c4f5d4fd1c734157553dc022a7).
No sibling or synced parent `sources/` files were changed, and none of that
project's calculations serves as evidence for the Kerr conjecture.

On 28 November 2026, the eight Python tools moved into
[verification](verification/README.md). Each of the six calculation scripts
changed only its output-path expression, so that `--write` still targets the
repository's `results/` directory. Only `script_sha256` changed in those six
saved records; all mathematical outputs were preserved. The runner and
transcription check use the new locations, and the execution receipt records
the relocated inputs. The original import manifest remains unchanged and
continues to describe the initial revision.

On 1 December 2026, the formal layer was extended to classify linear primitive
prescriptions on the exterior interval and the statically calibrated freedom
on the recorded two-source space. The static source and primitive were added
to Lean from the existing radial record, and the transcription comparison was
extended from three to five definitions. The six scientific scripts and their
expected records were unchanged. The target-problem map and theorem note state
the source-space restriction and the remaining boundary-data and normalization
questions. This is a formalization of standard calculus and linear algebra,
not a new physical Love-number result.

On 7 December 2026, 28 checks and a separate `boundary_data_audit` result were
added to the linear-driver script. They verify an odd homogeneous boundary
variation, its spin-squared completion and the resulting mixed-source change.
The original six driver expressions, 82 checks and all other existing
mathematical fields in the linear record were preserved. The other five
scientific records were unchanged. The updated script hash and reproduction
receipt bind the extended calculation. No new mixed solution or physical
response is claimed.

On 10 December 2026, the linear script gained 40 metric-reconstruction and
leading-curvature checks. All previous 110 checks and mathematical outputs were
preserved, and the five other scientific records were unchanged. The new
`metric_variation_audit` establishes formal horizon/axis admissibility through
spin squared with an adjusted horizon chart, and a leading magnetic curvature
datum in the fixed frame. Nine new written Lean theorems verify the key
polynomial cancellations; seven definitions are linked to the symbolic record
by transcription checks. The tensor extension and physical interpretation
remain written arguments, not Lean theorems. No corrected mixed solution or
response value was added.

On 12 December 2026, 45 further checks compared the constant family, its
direct Ricci variation and the weighted frame convention. The 20 direct
Ricci components are included in those 45. Unlike the earlier local frame
test, this variation uses the metric coefficients without imposing the
vacuum equations. Three more Lean theorems cover the fixed time transition.
The original linear record's `boundary_data_audit` describes the earlier
potential-only scope. For subsequent metric and frame results see
`metric_variation_audit` and `boundary_choices` in the same record.

The same update extends the mixed and radial scripts with a polynomial
solution for these alternative data, the frame transport and two extraction
rules. The [mixed note](docs/changed-drivers.md) gives the derivation. The
46 added mixed checks include 20 direct Ricci coefficients for the unit
correction before rotation. The 62 additional radial checks include the
unit projection, frame terms, total and continuous rotation polynomials.
The preceding 36 mixed and 45 radial checks and all earlier mathematical
outputs are retained. The zero-source guard in the polynomial inverse was
also checked against zero and resonant inputs. The updated record hash
includes this guard. The baseline, curvature and basis records are unchanged.

The 12 December 2026 reference comparison extends the radial calculation
from 107 to 162 checks. All 107 original checks and preceding mathematical
outputs are preserved from commit `5394e1f`. The other five calculation
records are unchanged. The [derivation](docs/reference-transport.md) and
`reference_transport` record separate the variation of the sources from the
rotation of the fields. They include source-only rational inversions, two
independent rotation rates and two invariant reference choices. Three new
Lean modules cover common transport, pole identities, the raw zero pairs
and the remaining freedom. The transcription check compares two additional
polynomials and five coefficient rows. Altering a coefficient in each new
comparison in memory made the check fail as expected.
The link checker skips fenced math displays so a flux evaluated at a radius
does not become a file link. Test documents with missing and out-of-tree
targets between two displays still failed the check.

On 13 December 2026 the [analyticity study](docs/analyticity.md) extended
the radial record from 162 to 267 checks. All 162 preceding checks and
mathematical outputs were compared with commit `0d22270` and preserved.
The other five scientific records are unchanged. The new `analyticity`
section records the separation-parameter calculation, polar variation and
five basis tests. The code also rejects nonremovable resonances at indices
2 and −3. Of the 105 additions, 53 concern the radial continuation and
52 concern the angular projection and traces. Five new Lean modules
cover the real exterior logarithm, endpoint limits, horizon selection,
spectral coefficient algebra and angular projection.
The transcription test rejected an in-memory change to each of the nine
newly compared definitions. The analytic continuation and convergence
arguments in the note remain written proofs.

The exterior-data calculation of 13 December 2026 adds a seventh
scientific record. All six previous scientific records are unchanged
from `4bcf4af`. Its 82 checks use both polynomial integration and the
exterior Legendre formula, omitted-data witnesses, probes on enclosing
surfaces, harmonic counterexamples, the isolated Ernst transformation
and six orders of extremal signed weights. Three Lean modules give
30 written theorems. The transcription check rejected individual
in-memory changes to all 22 additional comparisons. The bibliography
and source ledger distinguish the earlier Legendre equation check from
the later branch and moment conventions under separate DLMF keys.

On 14 December 2026 the [outer boundary calculation](docs/outer-boundary.md)
extended the exterior record with 39 checks and an `outer_boundary`
section. The prior 82 entries, earlier mathematical outputs and six
other scientific records were compared with `28f9af4` and preserved.
The new calculation reconstructs the pole profiles from the full
forcing and tests the actual field separately. It compares the angular
spaces, their shell constraints and sharpness algebra. Four Lean modules
cover the profile relations, limits, rigidity near infinity and the
finite integral theorem. The transcription check rejected an individual
in-memory change to each of the five new rows. Counting angular
derivatives on recovered profiles is a choice of boundary problem.

## Evidence records

| Calculation | Saved record | Checks and scope |
|---|---|---|
| [Baseline](verification/verify_baseline.py) | [baseline.json](results/baseline.json) | 32 Ernst, Legendre, variation and angular checks. |
| [Horizon curvature](verification/verify_mixed_horizon.py) | [mixed-horizon.json](results/mixed-horizon.json) | 18 curvature checks and 16 Ricci components after imposing local vacuum relations. |
| [Response basis](verification/verify_response_basis.py) | [response-basis.json](results/response-basis.json) | 33 tensor, normalization and harmonic-coordinate checks. |
| [Linear drivers](verification/verify_linear_drivers.py) | [linear-drivers.json](results/linear-drivers.json) | 195 checks including 82 original, 28 boundary/source, 40 metric/curvature and 45 fixed-chart, Ricci and frame checks. |
| [Mixed solution](verification/verify_mixed_solution.py) | [mixed-solution.json](results/mixed-solution.json) | 82 checks of original and changed fields, equations, metric, frame products and boundary data. |
| [Radial response](verification/verify_radial_response.py) | [radial-response.json](results/radial-response.json) | 267 checks of projection, references, horizon, Laurent coefficients, rotations, transport, continuation and axis data. |
| [Exterior data](verification/verify_exterior_data.py) | [exterior-data.json](results/exterior-data.json) | 121 checks of moments, surface extraction, missing data, witnesses, the isolated comparison and outer boundary profiles. |

The 764 checks include exact differential identities, controls, bookkeeping
identities and consistency checks. Counting them does not count independent
proofs. [Verification coverage](docs/verification.md) explains
which claims each method supports.

Mathematical outputs in the records are preserved unless a scientific correction
requires a reviewed replacement. Script hashes also change after documented
implementation or path edits. Their `not_established` statements describe the scope
of that individual calculation when written. For example, the baseline record
predates the mixed solution. Current status is in [CLAIMS.md](CLAIMS.md).

## Reproduction

With Python 3.11 and [pinned dependencies](requirements.txt), run:

```sh
.venv/bin/python verification/verify_reproduction.py
.venv/bin/python verification/verify_formal_transcription.py
```

The wrapper compares complete fresh outputs, serialized bytes, script hashes
and dependency versions. It also checks local Markdown file targets. The
default command writes nothing. `--report tmp/reproduction.json` saves a separate
execution receipt; it cannot overwrite expected scientific records. See
[CONTRIBUTING.md](CONTRIBUTING.md) before regenerating an expected record.

[results/reproduction.json](results/reproduction.json) records the interpreter,
platform, package versions, input hashes, comparisons and execution time.
Earlier receipts remain in Git history. The operating system and Python build
are not frozen; the actual Python patch version is recorded. Publication checks
also confirmed that changed expected results, changed calculation scripts and
attempts to overwrite an expected record with a receipt are rejected.

The [Lean project](formal/README.md) has a separate pinned toolchain and dependency
manifest. It checks selected statements from the radial calculation, including
their derivative and domain assumptions. The [CI workflow](.github/workflows/verify.yml)
runs symbolic reproduction and formal verification separately. A transcription
check compares eight radial functions, four frame polynomials, five source
coefficient rows, nine analytic formulas, 27 exterior expressions and seven metric polynomials with the
reproduced records. CI does not
certify the encoding of the full Einstein problem or the unformalized analytic
arguments.

## Sources and attribution

[sources.json](provenance/sources.json) records primary-source versions,
inspection scope and available download hashes. The
[literature audit](docs/literature-audit.md) distinguishes published papers,
preprints and abstract-only screening. The governing exact metric family comes
from the cited literature; differentiating it does not transfer authorship of
that family to this project.

The published Gounis–Kehagias–Riotto PDF was retrieved again and its SHA-256
matched `58d49474ca3438ce77fa3c9dc87002cb930c48710bbccfb246bebb3df65cd1d6`.
Selected rendered pages were checked against extracted formulas. The published
version includes a mixed-quadrupole discussion absent from arXiv v1. Downloaded
papers and page images are temporary references and are not distributed here.

Original code and documentation use the [MIT license](LICENSE). Papers and
dependencies retain their own rights. [AUTHORS.md](AUTHORS.md) records authorship,
contact and assistance disclosure; [CITATION.cff](CITATION.cff) identifies this
working collection. No repository DOI or peer review is claimed.
