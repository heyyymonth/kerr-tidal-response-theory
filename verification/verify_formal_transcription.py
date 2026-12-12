"""Compare explicit Lean formulas with the saved radial and metric calculations.

This is a transcription check, not a proof checker. Lean proves the identities;
verify_reproduction.py separately regenerates the scientific record.
"""

import json
from pathlib import Path
import re

import sympy as sp


ROOT = Path(__file__).resolve().parent.parent
DECLARATIONS = {
    "source0": ("0", "radial_source"),
    "primitive0": ("0", "source_only_primitive"),
    "solution2": ("2", "radial_solution"),
    "source2": ("2", "radial_source"),
    "primitive2": ("2", "source_only_primitive"),
    "octupoleSolution": ("octupole", "radial_solution"),
    "octupoleSource": ("octupole", "radial_source"),
    "octupolePrimitive": ("octupole", "source_only_primitive"),
}
GEOMETRY = ("angularFactor", "completionU", "gammaVariation", "meridionalK",
            "crossQ", "azimuthalT", "radialNumeratorXi")


def check_transcription(lean_text, sectors):
    x = sp.Symbol("x")
    for declaration, (sector, field) in DECLARATIONS.items():
        pattern = rf"def {declaration}\s*:\s*Fraction\s*:=\s*⟨([^,]+),([^⟩]+)⟩"
        matches = re.findall(pattern, lean_text)
        if len(matches) != 1:
            raise ValueError(f"Expected one explicit Fraction definition: {declaration}")
        parts = []
        for expression in matches[0]:
            if not re.fullmatch(r"[0-9X+*^()\s-]+", expression):
                raise ValueError(f"Unsupported polynomial syntax in {declaration}")
            parts.append(sp.sympify(expression.replace("^", "**"), locals={"X": x}))
        numerator, denominator = parts
        if denominator == 0:
            raise ValueError(f"Zero denominator in {declaration}")
        expected = sp.sympify(sectors[sector][field], locals={"x": x})
        if sp.cancel(numerator / denominator - expected) != 0:
            raise ValueError(f"Lean {declaration} differs from saved {field}")
    return len(DECLARATIONS)


def check_geometry_transcription(lean_text, polynomials):
    """Read the small supported arithmetic subset; reject unexpected syntax."""
    x, y = sp.symbols("x y")
    parsed = {}
    if set(polynomials) != set(GEOMETRY):
        raise ValueError("Unexpected or missing geometry polynomials")
    for declaration in GEOMETRY:
        expected_text = polynomials[declaration]
        pattern = rf"^def {declaration} \((x y|y) : ℝ\) : ℝ :=\s*(.*?)(?=\n\n)"
        matches = re.findall(pattern, lean_text, flags=re.MULTILINE | re.DOTALL)
        if len(matches) != 1:
            raise ValueError(f"Expected one explicit geometry definition: {declaration}")
        arguments, expression = matches[0]
        for name, value in parsed.items():
            call = rf"\b{name}\s+y\b" if name == "angularFactor" else rf"\b{name}\s+x\s+y\b"
            expression = re.sub(call, f"({value})", expression)
        if not re.fullmatch(r"[0-9xy+*/^()\s-]+", expression):
            raise ValueError(f"Unsupported geometry syntax in {declaration}")
        if arguments != ("y" if declaration == "angularFactor" else "x y"):
            raise ValueError(f"Unexpected arguments in {declaration}")
        actual = sp.sympify(expression.replace("^", "**"), locals={"x": x, "y": y})
        expected = sp.sympify(expected_text, locals={"x": x, "y": y})
        if sp.cancel(actual-expected) != 0:
            raise ValueError(f"Lean {declaration} differs from the saved metric polynomial")
        parsed[declaration] = actual
    return len(parsed)


def check_frame_transcription(lean_text, polynomials):
    z = sp.Symbol("z")
    for name in ("frameFinite", "frameLaurent"):
        matches = re.findall(rf"^def {name} \(z : ℝ\) : ℝ :=\s*(.*?)(?=\n\n)",
                             lean_text, flags=re.MULTILINE | re.DOTALL)
        if len(matches) != 1 or not re.fullmatch(r"[0-9z+*/^()\s-]+", matches[0]):
            raise ValueError(f"Expected one explicit rotation polynomial: {name}")
        actual = sp.sympify(matches[0].replace("^", "**"), locals={"z": z})
        if sp.cancel(actual-sp.sympify(polynomials[name], locals={"z": z})) != 0:
            raise ValueError(f"Lean {name} differs from the radial record")


if __name__ == "__main__":
    source = (ROOT / "formal/KerrRadial/Rational.lean").read_text()
    source += "\n" + (ROOT / "formal/KerrRadial/Octupole.lean").read_text()
    record = json.loads((ROOT / "results/radial-response.json").read_text())
    count = check_transcription(source, {**record["sectors"], "octupole": record["octupole"]})
    check_frame_transcription(source, record["changed_drivers"]["rotation_polynomials"])
    geometry_source = (ROOT / "formal/KerrRadial/BoundaryGeometry.lean").read_text()
    geometry_record = json.loads((ROOT / "results/linear-drivers.json").read_text())
    geometry_count = check_geometry_transcription(
        geometry_source, geometry_record["metric_variation_audit"]["polynomials"])
    print(f"Verified {count} radial definitions, 2 frame polynomials and {geometry_count} metric polynomials against Lean.")
