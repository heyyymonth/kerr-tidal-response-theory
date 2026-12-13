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


def check_frame_transcription(lean_text, polynomials, arguments="z"):
    variables = {letter: sp.Symbol(letter) for letter in arguments.split()}
    names = ("frameFinite", "frameLaurent") if arguments == "z" else ("pairFinite", "pairLaurent")
    for name in names:
        matches = re.findall(rf"^def {name} \({arguments} : ℝ\) : ℝ :=\s*(.*?)(?=\n\n)",
                             lean_text, flags=re.MULTILINE | re.DOTALL)
        if len(matches) != 1 or not re.fullmatch(rf"[0-9{arguments}+*/^()\s-]+", matches[0]):
            raise ValueError(f"Expected one explicit rotation polynomial: {name}")
        actual = sp.sympify(matches[0].replace("^", "**"), locals=variables)
        symbols = {"z": variables["z"]} if arguments == "z" else dict(zip("pq", variables.values()))
        if sp.cancel(actual-sp.sympify(polynomials[name], locals=symbols)) != 0:
            raise ValueError(f"Lean {name} differs from the radial record")


def check_source_signature(lean_text, transport):
    if (transport["polynomial_powers"] != [6, 5, 3, 1, 0] or
            transport["basis_order"] != ["static", "corrected", "p", "q", "pq"]):
        raise ValueError("Unexpected source signature order")
    matches = re.findall(r"^def sourceSignature \(s t u v w : ℝ\) : FrameCoordinates :=\s*"
                         r"\(([0-9stuvw+*/,\s-]+)\)(?=\n\n)", lean_text, flags=re.MULTILINE)
    if len(matches) != 1 or len(matches[0].split(",")) != 5:
        raise ValueError("Expected five explicit source signature rows")
    variables = {letter: sp.Symbol(letter) for letter in "stuvw"}
    matrix = sp.Matrix(transport["source_coefficients"])
    expected = matrix*sp.Matrix(list(variables.values()))
    for row, text in enumerate(matches[0].split(",")):
        if sp.cancel(sp.sympify(text.strip(), locals=variables)-expected[row]) != 0:
            raise ValueError(f"Lean source signature row {row} differs from the radial record")


def check_analytic_transcription(lean_text, formulas):
    """Compare the explicit exterior functions and separation-parameter data."""
    signatures = {
        "legendreQ": "x", "legendreQ₁": "x", "spectralTail": "f₁ H₁ H₃ d",
        "spectralResponse": "h a b H₁ H₃", "spectralPoleResponse": "h a b θ",
        "positiveDefect": "h A₁ A₂", "negativeDefect": "a b B₁ B₂ B₃",
        "positivePeriod": "h A₁ A₂ d", "negativePeriod": "a b B₁ B₂ B₃ d",
    }
    if set(formulas) != set(signatures):
        raise ValueError("Missing or unexpected analytic formulas")
    translate = str.maketrans({"₁": "1", "₂": "2", "₃": "3", "θ": "theta"})
    parsed = {}
    for name, arguments in signatures.items():
        pattern = rf"^def {name} \({arguments} : ℝ\) : ℝ :=\s*(.*?)(?=\n\n)"
        matches = re.findall(pattern, lean_text, flags=re.MULTILINE | re.DOTALL)
        if len(matches) != 1:
            raise ValueError(f"Expected one explicit definition of {name}")
        body = " ".join(matches[0].translate(translate).split())
        symbols = {v: sp.Symbol(v) for v in arguments.translate(translate).split()}
        # Expand only these exact calls. An unknown call or symbol fails below.
        if name.startswith("legendreQ"):
            x = symbols["x"]
            body = body.replace("legendreP x", "P").replace("p x", "X")
            body = body.replace("Real.log (x + 1)", "Lp").replace("Real.log (x - 1)", "Lm")
            symbols.update(P=sp.legendre(2, x), X=x*x-1, Lp=sp.log(x+1), Lm=sp.log(x-1))
        elif name == "spectralResponse":
            body = body.replace("spectralTail (-6 * (h+a)) H1 H3 0", "tail")
            symbols["tail"] = parsed["spectralTail"].subs(
                {"f1": -6*(symbols["h"]+symbols["a"]), "d": 0})
        elif name == "spectralPoleResponse":
            body = body.replace("spectralResponse h a b (-h - theta*a) (-h - theta*(a-2*b))",
                                "response")
            h, a, b, theta = (symbols[v] for v in ("h", "a", "b", "theta"))
            symbols["response"] = parsed["spectralResponse"].subs(
                {"H1": -h-theta*a, "H3": -h-theta*(a-2*b)})
        if (not re.fullmatch(r"[a-zA-Z0-9+*/^() -]+", body) or
                set(re.findall(r"[a-zA-Z][a-zA-Z0-9]*", body)) - symbols.keys()):
            raise ValueError(f"Unsupported analytic syntax in {name}")
        actual = sp.sympify(body.replace("^", "**"), locals=symbols)
        if sp.cancel(actual-sp.sympify(formulas[name], locals=symbols)) != 0:
            raise ValueError(f"Lean {name} differs from the radial record")
        parsed[name] = actual
    return len(parsed)


if __name__ == "__main__":
    source = (ROOT / "formal/KerrRadial/Rational.lean").read_text()
    source += "\n" + (ROOT / "formal/KerrRadial/Octupole.lean").read_text()
    record = json.loads((ROOT / "results/radial-response.json").read_text())
    count = check_transcription(source, {**record["sectors"], "octupole": record["octupole"]})
    check_frame_transcription(source, record["changed_drivers"]["rotation_polynomials"])
    transport = record["reference_transport"]
    check_frame_transcription((ROOT / "formal/KerrRadial/FramePair.lean").read_text(),
                              transport["raw_polynomials"], "u v")
    check_source_signature((ROOT / "formal/KerrRadial/FrameFreedom.lean").read_text(), transport)
    analytic_source = "\n".join((ROOT / f"formal/KerrRadial/{module}.lean").read_text()
                               for module in ("LogBranch", "Spectral"))
    analytic_count = check_analytic_transcription(
        analytic_source, record["analyticity"]["coefficient_formulas"])
    geometry_source = (ROOT / "formal/KerrRadial/BoundaryGeometry.lean").read_text()
    geometry_record = json.loads((ROOT / "results/linear-drivers.json").read_text())
    geometry_count = check_geometry_transcription(
        geometry_source, geometry_record["metric_variation_audit"]["polynomials"])
    print(f"Verified {count} radial definitions, 4 frame polynomials, 5 source rows, "
          f"{analytic_count} analytic formulas and {geometry_count} metric polynomials against Lean.")
