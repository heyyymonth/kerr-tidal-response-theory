"""Quadrupolar radial reduction and a declared finite-part connection coefficient.

The reference primitive is constructed from the source alone. The resulting
coefficient is subtraction dependent and is not a matched physical Love number.
"""

import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp

from verify_linear_drivers import B, D, driver, x, y
from verify_mixed_solution import changed_mixed, mixed_fields, mixed_source, polynomial_part, project


X = x*x-1
P = sp.legendre(2, x)
Q = P*sp.log((x+1)/(x-1))/2-3*x/2
f = (x-1)/(x+1)


def radial_operator(r):
    return sp.diff(X*sp.diff(r, x), x)-6*r


def flux(r):
    return X*(P*sp.diff(r, x)-sp.diff(P, x)*r)


def finite_part_infinity(r):
    return sp.expand(polynomial_part(r)).coeff(x, 0)


def radial_sources():
    # The spin-squared source uses only already fixed lower spin coefficients.
    w0, w1 = mixed_fields()[:2]
    s0, _, s2 = mixed_source()
    t = 2*y/(x+1)**2
    g = (-x*(x+1)+2*y*y)/(x+1)**3
    effective2 = s2-g*D(w0)-w0*D(g)+2*B(g, w0)-2*B(t, w1)
    return [sp.factor(project(sp.cancel(v), 2)/f**2) for v in (s0, effective2)]


def source_primitive(source):
    """Integrate P*source using only its polynomial part and its pole data.

    This declared source class has poles only at +/-1 of order at most three,
    with no simple-pole residues. Reject any input outside that class.
    """
    integrand = sp.cancel(P*source)
    poly = polynomial_part(integrand)
    reconstruction = poly
    primitive = sp.integrate(poly, x)
    residues = {}
    for center in (-1, 1):
        cleared = sp.cancel((x-center)**3*integrand)
        for order in (1, 2, 3):
            coefficient = sp.factor(sp.diff(cleared, x, 3-order).subs(x, center)/sp.factorial(3-order))
            if order == 1:
                residues[str(center)] = coefficient
                if coefficient != 0:
                    raise ValueError("A simple pole would require a logarithmic prescription")
            else:
                primitive += coefficient*(x-center)**(1-order)/(1-order)
            reconstruction += coefficient/(x-center)**order
    if sp.cancel(integrand-reconstruction) != 0:
        raise ValueError("Source is outside the declared rational pole class")
    return sp.factor(primitive), residues


def laurent_coefficients(r, lower=-7, upper=6):
    z = sp.Symbol("z", positive=True)
    series = sp.series(sp.cancel(r.subs(x, 1/z)), z, 0, -lower+1).removeO().expand()
    return {n: series.coeff(z, -n) for n in range(lower, upper+1)}


def frobenius_particular(source):
    """Source-only formal reference, with a_2=a_-3=0, through x^-7."""
    fc = laurent_coefficients(source)
    ac, compatibility = {}, {}
    for n in range(6, -8, -1):
        rhs = sp.factor(fc[n]+(n+2)*(n+1)*ac.get(n+2, 0))
        if n in (2, -3):
            compatibility[n] = rhs
            if rhs != 0:
                raise ValueError("Resonance requires logarithms")
            ac[n] = sp.Integer(0)
        else:
            ac[n] = rhs/((n-2)*(n+3))
    return ac, compatibility


def rational_reference(source):
    """Invert the source on polynomials of degree <=6 plus three pole terms.

    The polynomial's x^2 coefficient is fixed to zero. Reject incompatible
    sources instead of interpreting a failed inversion as a zero response.
    """
    source = sp.cancel(source)
    plus = sp.cancel((x-1)**2*source)
    minus = sp.cancel((x+1)**3*source)
    h = plus.subs(x, 1)/2
    a = -sp.diff(minus, x, 2).subs(x, -1)/12
    b = -minus.subs(x, -1)/8
    if any(term.has(sp.zoo, sp.nan, sp.oo, -sp.oo) for term in (h, a, b)):
        raise ValueError("Source pole order exceeds the reference class")
    poles = h/(x-1)+a/(x+1)+b/(x+1)**2
    regular = sp.cancel(source-radial_operator(poles))
    if not regular.is_polynomial(x) or sp.degree(regular, x) > 6:
        raise ValueError("Source outside the polynomial and pole class")

    coefficients = {}
    for n in range(6, -1, -1):
        rhs = regular.coeff(x, n)+(n+2)*(n+1)*coefficients.get(n+2, 0)
        if n == 2:
            if sp.cancel(rhs) != 0:
                raise ValueError("Resonant polynomial forcing")
            coefficients[n] = sp.S.Zero
        else:
            coefficients[n] = rhs/((n-2)*(n+3))
    return poles+sum(c*x**n for n, c in coefficients.items()), (h, a, b)


def independent_rotations(check, changed):
    """Return radial changes and their independently varied sources for p, q, pq."""
    d, Y = x+1, 1-y*y
    t, V, W = 2*y/d**2, (x-2)*y, 2*Y/d
    m = sp.Rational(4, 1575)
    changes, forcing = [], []
    # p changes driver 2 and so contracts with driver 4. q contracts with 2.
    for label, ell, n in (("p", 4, sp.Rational(1, 105)), ("q", 2, sp.Rational(1, 3))):
        (u, v, _), (psi, left, right) = driver(ell)
        A = n*(X*(left+right+y*(left-right))+d*Y*(left+right)-4*psi*X)/d**2
        if ell == 4:
            A += m*(x-1)*changed["Q"]
            v += m*changed["V"]
        twist = changed[f"L{ell}"]
        # V and W are the first- and second-spin linear rotation terms.
        odd = 2*B(V, u)-u*D(V)
        even = 2*B(W, u)-2*B(V, v)-W*D(u)-u*D(W)-2*B(t, twist)
        check(f"Independent rotation {label} odd equation", f*D(twist)-2*B(f, twist), odd)
        changes.append(sp.cancel(A))
        forcing.append(sp.cancel(even))
    changes.append(-d**2*Y/2)
    forcing.append(-2*B(V, V))

    shifts, sources = [], []
    for label, field, source in zip(("p", "q", "pq"), changes, forcing):
        check(f"Independent rotation {label} real equation before projection",
              f*D(field)+field*D(f)-2*B(f, field), source)
        shift = sp.cancel(project(field, 2)/f)
        projected = sp.cancel(project(source, 2)/f**2)
        check(f"Independent rotation {label} radial equation", radial_operator(shift), projected)
        shifts.append(shift)
        sources.append(projected)

    # Compose a second rotation using the first rotation's metric cross terms.
    p, q, r, s = sp.symbols("p q r s")
    A4, A2, cross = changes
    sequential = p*A4+q*A2+p*q*cross+r*(A4+q*cross)+s*(A2+p*cross)+r*s*cross
    check("Compose rotations in the transformed frame", sequential,
          (p+r)*A4+(q+s)*A2+(p+r)*(q+s)*cross)
    check("Recover the prescribed-frame metric change",
          (p*A4+q*A2+p*q*cross).subs({p: sp.Rational(4, 3), q: sp.Rational(136, 3675)}),
          changed["frame2"])
    return shifts, sources


def reference_comparison(check, changed, static, corrected, solution, polynomials):
    """Audit source-only references and the independent two-parameter rotation."""
    shifts, sources = independent_rotations(check, changed)
    basis = [static, corrected, *sources]
    powers = (6, 5, 3, 1, 0)
    matrix = sp.Matrix([[sp.expand(polynomial_part(src)).coeff(x, n) for src in basis]
                        for n in powers])
    check("Five independent source coordinates", matrix.det(), -sp.Rational(8388608, 8338372875))

    # This construction uses no actual radial solution. The same source class
    # also supplies an exact exterior representative of the Laurent reference.
    records = {}
    finite, laurent = [], []
    names = ("static", "corrected", "p", "q", "pq")
    for name, src, shift in zip(names, basis, [None, None, *shifts]):
        T, (h, a, b) = rational_reference(src)
        check(f"{name} source-only rational inverse", radial_operator(T), src)
        check(f"{name} growing coefficient fixed", sp.expand(polynomial_part(T)).coeff(x, 2))
        J = source_primitive(src)[0]
        fp = sp.cancel(J-flux(T))
        tail = sp.Rational(15, 2)*(h+a-2*b)
        # Independent series from F, including both free Laurent coefficients.
        ref = frobenius_particular(src)[0]
        series = laurent_coefficients(T-tail*Q)
        check(f"{name} exact exterior lift of Frobenius reference through x^-7",
              sum((series[n]-ref[n])*x**n for n in ref))
        check(f"{name} finite part reference flux", flux(T-fp*Q), J)
        finite.append(fp)
        laurent.append(tail)
        records[name] = {
            "source": str(sp.apart(src, x)), "rational_reference": str(sp.apart(T, x)),
            "h": str(h), "a": str(a), "b": str(b),
            "finite_part_of_rational_reference": str(fp),
            "laurent_of_rational_reference": str(tail),
        }
        if shift is not None:
            records[name]["field_shift"] = str(sp.apart(shift, x))
            grow = sp.expand(polynomial_part(shift)).coeff(x, 2)*sp.Rational(2, 3)
            check(f"Rotation {name} rational reference transport up to P", shift-T, grow*P)
            check(f"Rotation {name} has no negative pole", a/(x+1)+b/(x+1)**2)
        elif name == "static":
            check("Both pole references agree with the static primitive", flux(T), J)
            check("Static horizon subtraction is zero", h)
        else:
            base_ref = T
            base_h, base_a, base_b = h, a, b

    # Compare with the actual projected solution only after fixing the references.
    p, q = sp.symbols("p q")
    delta = p*shifts[0]+q*shifts[1]+p*q*shifts[2]
    growth = sp.expand(polynomial_part(solution)).coeff(x, 2)*sp.Rational(2, 3)
    check("Corrected solution differs from rational reference by P", solution-base_ref, growth*P)
    rotated = solution+delta
    fresh = {
        "Finite": -finite_part_infinity(flux(rotated)),
        "Laurent": sp.Rational(15, 2)*laurent_coefficients(rotated)[-3],
    }
    pair = {}
    for label, coefficients, target in (
        ("Finite", finite, -sp.Rational(18812, 218295)-128*p/2205-44*q/21+6*p*q),
        ("Laurent", laurent, -sp.Rational(1184, 14553)-32*p/147-160*q/21+20*p*q),
    ):
        _, base, cp, cq, cpq = coefficients
        T = base_ref-base*Q
        raw = base+p*cp+q*cq+p*q*cpq
        check(f"Independent rotations {label} polynomial", raw, target)
        z = sp.Symbol("z", real=True)
        check(f"{label} original rotation line",
              raw.subs({p: 4*z/3, q: 136*z/3675}),
              sp.sympify(polynomials["frame"+label], locals={"z": z}))
        check(f"{label} transported reference and solution", flux(T+delta)-flux(solution+delta), base)
        check(f"{label} reference reset defect", fresh[label]-base, p*cp+q*cq+p*q*cpq)
        pair["pair"+label] = str(sp.expand(raw))

    # Neither invariant convention uses the value of the actual solution as input.
    # Probe the same rules on the entire homogeneous family, including Q.
    c, k = sp.symbols("c k")
    field = solution+delta+c*P+k*Q
    horizon_only = sp.Rational(15, 2)*(base_a-2*base_b)
    Th = base_ref-horizon_only*Q
    check("Horizon pole reference solves the corrected source", radial_operator(Th), corrected)
    check("Horizon pole reference with both rotations and homogeneous modes",
          flux(Th+delta)-flux(field), k-sp.Rational(64, 539))
    check("Both poles reference with both rotations and homogeneous modes",
          flux(base_ref+delta)-flux(field), k)
    check("Reference separation from negative pole data", horizon_only, -sp.Rational(64, 539))
    check("Corrected negative pole coefficients", base_a*x+base_b, -(512*x+64)/24255)
    both = sp.cancel(flux(base_ref)-flux(solution))
    check("Laurent to horizon-only change", laurent[1]-horizon_only, sp.Rational(15, 2)*base_h)
    check("Omitting the product term from the reference changes the comparison at x=2",
          -flux(shifts[2]).subs(x, 2), 162)
    return {
        "scope": "Exterior radial comparison for the corrected drivers, with independent rigid rotations p, q. No new mixed rotation.",
        "basis_order": list(names), "polynomial_powers": list(powers),
        "source_coefficients": [[str(value) for value in matrix.row(i)] for i in range(matrix.rows)],
        "source_determinant": str(matrix.det()), "basis": records,
        "raw_polynomials": pair,
        "transported_from_unrotated": {"finite_part": str(finite[1]), "laurent": str(laurent[1])},
        "pole_prescriptions": {"horizon_only": str(horizon_only), "both_poles": str(both)},
        "remaining_freedom": "One arbitrary scalar on corrected spin squared for real-linear, static-calibrated, frame-covariant primitives on this source span.",
    }


def run():
    checks, sectors = [], {}

    def check(name, actual, expected=0):
        residual = sp.cancel(sp.expand(actual-expected))
        if residual != 0:
            raise AssertionError(f"{name}: {sp.factor(residual)}")
        checks.append({"name": name, "expected": str(expected), "status": "verified"})

    check("Growing Legendre branch equation", radial_operator(P))
    check("Decaying Legendre branch equation", radial_operator(Q))
    check("Growing branch flux", flux(P))
    check("Decaying branch Wronskian normalization", flux(Q), -1)
    z = sp.Symbol("z", positive=True)
    check("Q2 asymptotic normalization", sp.expand(sp.series(Q.subs(x, 1/z), z, 0, 4).removeO()).coeff(z, 3), sp.Rational(2, 15))
    r = sp.Function("r")(x)
    check("Arbitrary-function Lagrange identity", sp.diff(flux(r), x), P*radial_operator(r))
    check("Real quadrupolar operator reduction",
          f*D(f*r*sp.legendre(2, y))+f*r*sp.legendre(2, y)*D(f)-2*B(f, f*r*sp.legendre(2, y)),
          f**2*sp.legendre(2, y)*radial_operator(r))

    w0, _, w2 = mixed_fields()
    sources = radial_sources()
    aa, bb, lam = sp.symbols("aa bb lambda", real=True)
    expected_b = [sp.Integer(0), -sp.Rational(16172, 218295)]
    expected_laurent = [sp.Integer(0), -sp.Rational(1184, 14553)]

    def verify_sector(label, field, source, expected_connection, expected_frobenius):
        projected_field = project(field, 2)
        radial = sp.factor(projected_field/f)
        J, residues = source_primitive(source)
        C = sp.factor(flux(radial))
        response = sp.factor(J-C)
        check(f"{label} projected forced equation", radial_operator(radial), source)
        for center, residue in residues.items():
            check(f"{label} source simple-pole residue {center}", residue)
        check(f"{label} source-only primitive derivative", sp.diff(J, x), P*source)
        check(f"{label} primitive zero finite part", finite_part_infinity(J))
        check(f"{label} flux source identity", sp.diff(C, x), P*source)
        check(f"{label} connection coefficient", response, expected_connection)
        check(f"{label} asymptotic extraction", -finite_part_infinity(C), response)
        check(f"{label} homogeneous additions", J-flux(radial+aa*P+bb*Q), response+bb)

        # Source-determined horizon pole and regularity-derived coefficient.
        horizon_pole = sp.limit((x-1)**2*source, x, 1, dir="+")/2
        check(f"{label} source fixes horizon pole", sp.limit((x-1)*radial, x, 1, dir="+"), horizon_pole)
        horizon_J = sp.limit(J+2*horizon_pole/(x-1), x, 1, dir="+")
        check(f"{label} source and horizon derive response", horizon_J+13*horizon_pole, response)
        check(f"{label} finite projected Ernst horizon value", projected_field.subs(x, 1), horizon_pole/2)

        # A second, source-only formal reference demonstrates subtraction dependence.
        ref, resonances = frobenius_particular(source)
        for n, residual in resonances.items():
            check(f"{label} Frobenius compatibility n={n}", residual)
        rc = laurent_coefficients(radial)
        b_laurent = sp.Rational(15, 2)*rc[-3]
        check(f"{label} Laurent-reference coefficient", b_laurent, expected_frobenius)
        check(f"{label} flux coefficient formula", sp.Rational(15, 2)*rc[-3]-5*rc[-1]-rc[1]/2, response)
        formal_reference = sum(a*x**n for n, a in ref.items())
        difference_coeffs = laurent_coefficients(radial-formal_reference-sp.Rational(2, 3)*rc[2]*P-b_laurent*Q)
        check(f"{label} independent Frobenius reference through x^-7", sum(a*x**n for n, a in difference_coeffs.items()))
        # This shift vanishes for zero source and for the static source.
        check(f"{label} source-dependent subtraction shift", (J+lam*horizon_pole)-C, response+lam*horizon_pole)

        return {
            "radial_solution": str(sp.apart(radial, x)), "radial_source": str(sp.apart(source, x)),
            "source_only_primitive": str(sp.apart(J, x)), "flux": str(sp.apart(C, x)),
            "finite_part_connection_coefficient": str(response),
            "horizon_forced_pole": str(horizon_pole), "horizon_primitive_finite_part": str(horizon_J),
            "reference_horizon_log_coefficient": str(response/2),
            "laurent_reference_coefficient": str(b_laurent),
            "laurent_reference_coefficients": {str(n): str(a) for n, a in ref.items()},
            "selected_solution_laurent_coefficients": {str(n): str(rc[n]) for n in (2, 1, -1, -3)},
        }

    for index, (order, field, source) in enumerate(zip((0, 2), (w0, w2), sources)):
        sectors[str(order)] = verify_sector(f"spin{order}", field, source, expected_b[index],
                                            expected_laurent[index])

    # Leading horizon balance for a forced pole plus a possible logarithm.
    s = sp.Symbol("s", positive=True)
    pole, logc = sp.symbols("pole logc", real=True)
    trial = pole/(x-1)+logc*sp.log(x-1)
    check("Horizon flux finite part with forced pole and logarithm",
          sp.limit((flux(trial)+2*pole/(x-1)).subs(x, 1+s), s, 0, dir="+"), 2*logc-13*pole)
    # Domain/Legendre basis are transformed together in this coordinate diagnostic.
    C2 = sp.sympify(sectors["2"]["flux"], locals={"x": x})
    shifted_fp = finite_part_infinity(C2.subs(x, x+1))
    check("Shifted-coordinate finite part diagnostic", -shifted_fp, sp.Rational(2944, 43659))

    # The same two rules are applied afresh after changing the linear data.
    # Project S2 with the lower mixed orders only. Neither Z nor the changed
    # spin-squared field enters either source or the primitive built from it.
    changed = changed_mixed()
    m4 = sp.Rational(4, 1575)
    t = 2*y/(x+1)**2
    g = (-x*(x+1)+2*y*y)/(x+1)**3
    unit_effective = changed["S2"]-2*B(t, changed["I"])
    total_effective = (changed["total_S2"]-g*D(w0)-w0*D(g)
                       +2*B(g, w0)-2*B(t, changed["w1"]))
    unit_source = sp.factor(project(sp.cancel(unit_effective), 2)/f**2)
    total_source = sp.factor(project(sp.cancel(total_effective), 2)/f**2)
    frame_source = sp.factor(total_source-sources[1]-m4*unit_source)
    check("Unit octupole independent source projection", unit_source,
          40*(63*x**4-54*x*x-20*x+15)/21)
    check("Frame transport independent source projection", frame_source,
          -128*x**3/735+2176*x/11025+sp.Rational(13696, 231525)
          -1024/(3087*(x-1))+1024/(9261*(x-1)**2))

    unit_field = sp.factor(f*changed["Z"])
    octupole = verify_sector("Unit octupole", unit_field, unit_source,
                             -sp.Rational(100, 21), sp.Integer(0))
    frame = verify_sector("Frame transport", changed["frame2"], frame_source,
                          sp.Rational(32672, 231525), sp.Rational(1280, 3087))
    total = verify_sector("Changed mixed field", changed["w2"], total_source,
                          sp.Rational(419756, 7640325), sp.Rational(33952, 101871))

    # The magnetic perturbation is added first. The ensuing frame transport
    # includes its cross term with that perturbation. Keep their contributions
    # separate so the frame change cannot be mistaken for a magnetic response.
    before_frame = {}
    for key, target in (("finite_part_connection_coefficient", -sp.Rational(18812, 218295)),
                        ("laurent_reference_coefficient", -sp.Rational(1184, 14553))):
        oct_only = sp.Rational(sectors["2"][key])+m4*sp.Rational(octupole[key])
        check(f"Magnetic correction before frame transport {key}", oct_only, target)
        check(f"Reconstructed total {key}", oct_only+sp.Rational(frame[key]), sp.Rational(total[key]))
        before_frame[key] = str(oct_only)

    # Scale the full rigid rotation by z. The term from -Omega^2 g_phiphi
    # scales quadratically. Project it independently of the total transport.
    z = sp.Symbol("z", real=True)
    quadratic = -sp.Rational(4, 3)*sp.Rational(136, 3675)*(x+1)**2*(1-y*y)/2
    quadratic_radial = sp.cancel(project(quadratic, 2)/f)
    quadratic_b = -finite_part_infinity(flux(quadratic_radial))
    quadratic_l = sp.Rational(15, 2)*laurent_coefficients(quadratic_radial)[-3]
    frame_polynomials = {}
    for name, key, second, target in (
        ("frameFinite", "finite_part_connection_coefficient", quadratic_b,
         4*(565488*z**2-295944*z-164605)/7640325),
        ("frameLaurent", "laurent_reference_coefficient", quadratic_l,
         32*(15708*z**2-9108*z-1295)/509355),
    ):
        value = sp.Rational(before_frame[key])+z*sp.Rational(frame[key])+z*(z-1)*second
        check(f"Rotation family {name} from projected quadratic term", value, target)
        frame_polynomials[name] = str(sp.factor(value))

    corrected = sp.cancel(sources[1]+m4*unit_source)
    solution = sp.cancel(project(w2+m4*unit_field, 2)/f)
    transport = reference_comparison(check, changed, sources[0], corrected, solution, frame_polynomials)
    return {
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "sympy_version": sp.__version__, "checks_passed": len(checks), "checks": checks,
        "evidence_level": "Exact quadrupolar reduction and source-only finite-part connection coefficient in fixed coordinates; subtraction dependent",
        "definition": "b=J[F]-(x^2-1)(P2 R'-P2' R), J'=P2 F, FP_infinity J=0, R=Pi2(w)/f",
        "sectors": sectors,
        "octupole": octupole,
        "reference_transport": transport,
        "changed_drivers": {
            "convention": "Spin squared, pole-fixed real completion. Add 4/1575 times the unit octupole to the seed problem, then rotate the frame.",
            "octupole_weight": str(m4),
            "before_frame": before_frame,
            "frame_transport": frame,
            "total": total,
            "rotation_polynomials": frame_polynomials,
            "scope": "The coefficients use the same two reference rules in each frame. A sign change under frame transport is not an invariant response.",
        },
        "not_established": ["Canonical response independent of subtraction or coordinates", "Physical Love coefficient",
                            "Pure-electric tidal calibration", "Disproof of the independently matched vanishing conjecture"],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        destination = Path(__file__).resolve().parent.parent / "results/radial-response.json"
        destination.write_text(json.dumps(result, indent=2)+"\n")
    print(f"Verified {result['checks_passed']} radial-response checks; the connection coefficient depends on the declared subtraction.")
