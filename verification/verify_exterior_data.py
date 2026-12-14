"""Exterior data for differences of solutions of the same driven equation.

Check the inverse-cube determination independently in the Legendre, spherical,
and auxiliary Ernst variables. No regularity at the interior rod is assumed.
"""

import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp

from verify_linear_drivers import D, x, y


def finite_modes(check):
    t, u = sp.symbols("t u")
    degrees = (0, 2, 4, 6, 8)
    rows = (0, 2, 3, 4, 5)
    # Build the axis map from polynomial integrals, independently of the
    # closed logarithmic form. Row n measures the coefficient of x^(-2n-1).
    matrix = sp.Matrix(6, 5, lambda n, j: sp.integrate(
        t**(2*n)*sp.legendre(2*j, t)/2, (t, -1, 1)))
    branches = {}
    for j, ell in enumerate(degrees):
        pj = sp.legendre(ell, x)
        # Polynomial division of Neumann's integral.
        rem = sp.cancel((sp.legendre(ell, t)-pj)/(x-t))
        poly = sp.integrate(sp.expand(rem)/2, (t, -1, 1))
        branch = pj*(sp.log(x+1)-sp.log(x-1))/2 + poly
        branches[str(ell)] = str(branch)
        # Q0(1/u) through u^19 suffices for Q8 through u^11.
        log_half = sp.series((sp.log(1+u)-sp.log(1-u))/2, u, 0, 20).removeO()
        raw = sp.expand(pj.subs(x, 1/u)*log_half+poly.subs(x, 1/u))
        through_11 = sum(raw.coeff(u, n)*u**n for n in range(-8, 12))
        check(f"Neumann integral and Laurent column {ell}", through_11,
              sum(matrix[n, j]*u**(2*n+1) for n in range(6)))
    k = sp.Matrix(sp.symbols("k0 k2 k4 k6 k8"))
    mu = matrix*k
    check("Monopole and inverse cube isolate the quadrupole",
          sp.Rational(5, 2)*(mu[0]-3*mu[1]), -k[1])
    constraint = sp.Poly(256*sp.legendre(10, t), t)
    check("Degree-ten orthogonality constraint",
          sum(constraint.nth(2*n)*mu[n] for n in range(6)))
    selected = matrix.extract(rows, range(5))
    check("Exterior map omitting the inverse cube", selected.det(),
          sp.Rational(32768, 20691402957225))
    inverse = selected.inv()
    weights = -inverse[1, :]
    check("Recovered comparison without the inverse cube", (weights*selected*k)[0], -k[1])
    # A unit vector in each retained datum changes B while all others stay fixed.
    for column, n in enumerate(rows):
        witness = inverse[:, column]
        check(f"Omission witness for inverse power {2*n+1}",
              sum(v*u**i for i, v in enumerate(selected*witness)), u**column)
        if witness[1] == 0:
            raise AssertionError(f"Datum {n} need not be measured")
    extra = sp.Matrix([sp.integrate(t**(2*n)*sp.legendre(10, t)/2, (t, -1, 1))
                       for n in rows])
    correction = -(weights*extra)[0]
    check("Degree-ten correction to the extracted response", correction,
          -sp.Rational(128, 4851))
    expanded = selected.row_join(extra)
    hidden = sp.Matrix([0, sp.Rational(15, 2), -sp.Rational(135, 4), sp.Rational(1365, 16),
                        -sp.Rational(5355, 32), 0])
    # Add the unique degree-ten mode that hides this vector in the data.
    hidden[5] = -(expanded[4, :]*hidden)[0]/extra[4]
    check("Six-mode witness invisible to all five exterior data",
          sum(v*u**n for n, v in zip(rows, expanded*hidden)))
    check("Six-mode witness has unit inverse cube", (matrix[1, :]*hidden[:5, :])[0], 1)
    return {
        "degrees": list(degrees), "retained_moment_indices": list(rows),
        "branches": branches, "axis_matrix": [[str(a) for a in row] for row in matrix.tolist()],
        "retained_determinant": str(selected.det()),
        "response_weights": list(map(str, weights)),
        "unit_datum_witnesses": {str(n): list(map(str, inverse[:, j])) for j, n in enumerate(rows)},
        "degree_ten_correction": str(correction),
        "six_mode_witness": list(map(str, hidden)),
    }


def surface_and_ernst(check):
    r = sp.Symbol("r", positive=True)
    z, rho, v = sp.symbols("z rho v", real=True)
    a0, a2, m0, m1, m2, q = sp.symbols("a0 a2 m0 m1 m2 q")
    p2 = sp.legendre(2, v)
    g = (3*r**2*p2-1)/2
    probe = (3*(z**2-rho**2/2)-1)/2
    check("Prolate test is a regular harmonic polynomial", sp.legendre(2, x)*sp.legendre(2, y),
          probe.subs({z: x*y, rho**2: (x*x-1)*(1-y*y)}))
    check("Flat harmonic probe", sp.diff(probe, z, 2) + sp.diff(probe, rho, 2)
          + sp.diff(probe, rho)/rho)
    H = a0 + m0/r + (a2*r**2+m1/r**3)*p2
    h2, u0, u2 = sp.symbols("h2 u0 u2")
    sphere = sp.integrate(sp.expand(
        r**2*(g*(u0+u2*p2)-sp.diff(g, r)*(a0+h2*p2))/2), (v, -1, 1))
    direct = sp.integrate(sp.expand(r**2*(g*sp.diff(H, r)-H*sp.diff(g, r))/2), (v, -1, 1))
    comparison = sp.factor(5*direct)
    check("Constant and quadrupole surface pairing", sphere.subs(
        {h2: a2*r**2+m1/r**3, u0: -m0/r**2, u2: 2*a2*r-3*m1/r**4}), direct)
    check("Spherical comparison removes growing modes", comparison, sp.Rational(5, 2)*(m0-3*m1))
    check("Surface integral of prolate quadrupole squared",
          sp.integrate(sp.legendre(2, y)**2, (y, -1, 1)), sp.Rational(2, 5))

    # Asymptotically flat static comparison family, in units of the rod scale.
    e, h, u = sp.symbols("e h u")
    f = (x-1)/(x+1)
    E = f*sp.exp(e*h)
    xi = (1-E)/(1+E)
    check("Zero-order axis potential", xi.subs(e, 0), 1/x)
    variation = sp.factor(sp.diff(xi, e).subs(e, 0))
    check("First variation of auxiliary axis potential", variation, -(1-x**-2)*h/2)
    converted = sp.expand(variation.subs({h: m0*u+m1*u**3+m2*u**5, x: 1/u}))
    b0, b1, b2 = [converted.coeff(u, i) for i in (1, 3, 5)]
    check("Auxiliary mass and quadrupole normalization", 15*b1+10*b0, comparison)
    check("Transformed higher moment telescopes", 2*(b1+b2), m0-m2)
    # At Schwarzschild the background axis has only its monopole.
    p4 = e*b2 - (1+e*b0)**2 * e*b1/7
    check("Auxiliary fourth moment contains the quadrupole", sp.diff(p4, e).subs(e, 0),
          b2-b1/7)
    # A mass-neutral signed triple has only a cubic variation in xi.
    triple = q*(2/x-1/(x+1)-1/(x-1))
    check("Three-point trace changes only the raw reciprocal cube", variation.subs(h, triple), q/x**3)
    check("Fourth invariant moment changes despite a zero fifth-order axis coefficient",
          (b2-b1/7).subs({m0: 0, m1: -2*q, m2: -2*q}), -q/7)
    return {
        "sphere": str(sphere), "axis_comparison": str(comparison),
        "auxiliary_mass": str(b0), "auxiliary_quadrupole": str(b1),
        "auxiliary_fourth": str(sp.factor(b2-b1/7)),
        "three_point_axis": str(triple),
    }


def rod_tests(check):
    """Independent witnesses outside the finite angular class."""
    t, s, u = sp.symbols("t s u", real=True)
    r2 = x**2 + y**2 - 1
    distance2 = r2-2*t*x*y+t**2
    unit = 1/sp.sqrt(distance2)
    check("Unit point on Weyl segment solves full homogeneous equation",
          sp.cancel(sp.together(D(unit))))
    check("Outward flux density for one point on a prolate surface",
          -(x*x-1)*sp.diff(unit, x), (x*x-1)*(x-t*y)*unit**3)
    check("Prolate growth integral for the field trace",
          sp.diff(sp.log((x-1)/(x+1))/2, x), 1/(x*x-1))
    r, v = sp.Symbol("r", positive=True), sp.Symbol("v", real=True)
    for j in range(0, 11, 2):
        # Solid harmonic expressed in the prolate chart, with no square roots.
        pj = sp.Poly(sp.legendre(j, v), v)
        solid = sum(pj.nth(i)*(x*y)**i*r2**((j-i)//2) for i in range(0, j+1, 2))
        if sp.expand(solid.subs(x, 1)-y**j) != 0:
            raise AssertionError(f"Incorrect limiting probe at degree {j}")
        check(f"Solid harmonic probe of degree {j}", D(solid))
        growing = r**j*pj.as_expr()
        decaying = pj.as_expr()/r**(j+1)
        pair = sp.expand(r**2*(growing*sp.diff(decaying, r)-decaying*sp.diff(growing, r)))
        check(f"Normalized spherical extraction of degree {j}",
              sp.integrate(pair/2, (v, -1, 1)), -1)
    triple = 2/sp.sqrt(r2)-1/(x+y)-1/(x-y)
    check("Signed three-point field solves full homogeneous equation", sp.together(D(triple)))
    check("Signed three-point field on upper axis",
          triple.subs(y, 1).subs(sp.Abs(x), x), 2/x-1/(x+1)-1/(x-1))
    spherical = (3*x*x*y*y-r2)/(2*r2**sp.Rational(5, 2))
    check("Second source derivative generates the pure spherical quadrupole",
          sp.diff(unit, t, 2).subs(t, 0)/2, spherical)
    check("Pure spherical quadrupole solves full homogeneous equation", sp.together(D(spherical)))
    check("Pure spherical quadrupole has no other inverse powers on axis",
          spherical.subs(y, 1).subs(sp.Abs(x), x), 1/x**3)
    # Compare the prolate quadrupole measured in the large-x limit.
    X = sp.Symbol("X", positive=True)
    head = sp.limit((X**3*spherical.subs(x, X)), X, sp.oo)
    check("Leading angular term of the pure spherical quadrupole", head, sp.legendre(2, y))
    check("One point's quadrupolar moment", sp.series((1-2*t*u+u*u)**(-sp.S.Half),
          u, 0, 3).removeO().coeff(u, 2), sp.legendre(2, t))
    # For a unit moment at s=t^2 the pole pair's north trace is x/(x^2-s).
    check("Symmetric pair axis kernel", (1/(x-t)+1/(x+t))/2, x/(x**2-t**2))
    # All input moments except the linear one vanish for the dual witnesses.
    examples = {}
    for n in (1, 2, 3, 4, 5, 6):
        residual = sp.Poly(-sp.chebyshevt(n, 1-2*s)/(2*n**2), s)
        check(f"Degree {n} residual has unit linear coefficient", residual.nth(1), 1)
        check(f"Degree {n} higher-moment noise amplification",
              sum(abs(residual.nth(i)) for i in range(2, n+1)),
              (sp.chebyshevt(n, 3)-1)/(2*n**2)-1)
        nodes = [(1-sp.cos(sp.pi*j/n))/2 for j in range(n+1)]
        # Solve the annihilation equations directly, independently of the
        # Lagrange derivative formula. These nodes use only quadratic radicals.
        V = sp.Matrix([[a**i for a in nodes] for i in range(n+1)])
        rhs = sp.zeros(n+1, 1)
        rhs[1] = sp.Rational(1, 2*n*n)
        weights = [sp.radsimp(sp.simplify(w)) for w in V.inv()*rhs]
        check(f"Degree {n} witness norm", sum(abs(w) for w in weights), 1)
        check(f"Degree {n} witness moments",
              sum(w*sum((a*u)**i for i in range(n+1)) for a, w in zip(nodes, weights)),
              rhs[1]*u)
        check(f"Degree {n} dual saturation",
              sum(w*residual.eval(a) for a, w in zip(nodes, weights)), rhs[1])
        examples[str(n)] = {
            "residual": str(residual.as_expr()), "nodes_in_s": list(map(str, nodes)),
            "signed_weights": list(map(str, weights)), "hidden_inverse_cube": str(rhs[1]),
            "absolute_comparison": str(15*rhs[1]/2),
        }
    return {
        "pure_spherical_mode": str(spherical), "unit_rod_kernel": str(unit),
        "sharpness_examples": examples,
    }


def run():
    checks = []

    def check(name, actual, expected=0):
        residual = sp.simplify(sp.expand(actual-expected))
        if residual != 0:
            raise AssertionError(f"{name}: {residual}")
        checks.append({"name": name, "expected": str(expected), "status": "verified"})

    finite = finite_modes(check)
    surface = surface_and_ernst(check)
    rod = rod_tests(check)
    return {
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "sympy_version": sp.__version__, "checks_passed": len(checks), "checks": checks,
        "scope": "Reference minus actual with the same full forcing in the fixed chart. Auxiliary mass moments refer only to the static comparison family.",
        "finite_modes": finite, "surface_and_ernst": surface, "rod": rod,
        "not_established": ["External reference selected by Kerr data",
                            "A regular black hole for the singular comparison fields",
                            "Identification with the matched tidal coefficient"],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        destination = Path(__file__).resolve().parent.parent / "results/exterior-data.json"
        destination.write_text(json.dumps(result, indent=2)+"\n")
    print(f"Verified {result['checks_passed']} exterior-data checks.")
