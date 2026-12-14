# Verification tools

Run these scripts from the repository root with the pinned Python environment:

```sh
.venv/bin/python verification/verify_reproduction.py
.venv/bin/python verification/verify_formal_transcription.py
```

The reproduction runner imports the seven calculation scripts, reruns their exact
symbolic checks, and compares the complete output with the saved JSON records in
`results/`. It also checks dependency pins and
local Markdown links outside fenced math displays. The formal-transcription script compares eight radial
functions, four frame polynomials, five source coefficient rows, nine analytic
formulas, 27 exterior comparisons and seven metric polynomials with the saved
calculations. Lean's separate
build checks the proofs. See the [verification guide](../docs/verification.md)
and [formal package](../formal/README.md) for the boundaries of each check.

| Script | Calculation |
|---|---|
| `verify_baseline.py` | Ernst normalization and static seed identities |
| `verify_mixed_horizon.py` | Restricted curvature obstruction and vacuum Ricci components |
| `verify_response_basis.py` | Tensor contractions, response normalization, and harmonic-coordinate calibration |
| `verify_linear_drivers.py` | Linear drivers, metric reconstruction, direct Ricci variation and boundary choices |
| `verify_mixed_solution.py` | Original and changed mixed fields, polynomial inversion, metric and frame transport |
| `verify_radial_response.py` | Radial projection, rotations, reference transport, Laurent continuation, flux residues and angular trace tests |
| `verify_exterior_data.py` | Axis moments, surface probes, hidden modes, signed measures, auxiliary mass moments and outer boundary profiles |

The calculation scripts remain directly executable. Their sibling imports are
resolved from this directory, and their `--write` option writes to the
repository's `results/` directory. Ordinary reproduction does not rewrite the
seven expected records. To save a separate execution receipt, use:

```sh
.venv/bin/python verification/verify_reproduction.py --report results/reproduction.json
```

The report option rejects calculation inputs, expected records, source and
provenance directories, and aliases of protected files. A receipt records the
current paths and hashes of all nine Python scripts, the Lean sources and
pinned package files, dependencies, and seven scientific records. Recording Lean
source hashes does not mean the Python runner checked Lean proofs.

Moving the original scripts changed only the six earlier calculation scripts' output-path
expressions, from their own directory to its parent. Their saved records retain
the calculations and update `script_sha256` to bind the relocated scripts.
Earlier receipts and [`provenance/import.json`](../provenance/import.json) are
historical snapshots: their paths and hashes describe their original revisions,
not the current tree. Git history preserves those revisions.
