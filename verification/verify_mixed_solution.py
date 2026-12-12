"""Mixed two-seed Ernst solution through spin squared, with declared data.

Differentiate a known exact vacuum family; independently check the forced
equations and polynomial boundary data. No matched Love coefficient is inferred.
"""

import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp

from verify_linear_drivers import B, D, correction_metric, driver, harmonics, ricci_variation, x, y


def mixed_fields():
    _, (p, a, b) = driver(2)
    _, (q, c, d) = driver(4)
    n = sp.Rational(1, 315)
    f = (x-1)/(x+1)
    w0 = 4*n*f*p*q
    w1 = n*((y-x)*(2*p+a)*(2*q+c)+(y+x)*(2*p+b)*(2*q+d))/(x+1)**2
    w2 = n*((y+1)*(y-x)*(2*p+2*a)*(2*q+2*c)
            +(y-1)*(y+x)*(2*p+2*b)*(2*q+2*d)
            +2*(y*y-x*x)*(2*p+a+b)*(2*q+c+d))/(2*(x+1)**3)-3*w0
    return [sp.factor(v) for v in (w0, w1, w2)]


def mixed_source():
    a0, a1, a2 = driver(2)[0]
    b0, b1, b2 = driver(4)[0]
    return [sp.factor(v) for v in (
        2*B(a0, b0)-a0*D(b0)-b0*D(a0),
        2*B(a0, b1)+2*B(a1, b0)-a0*D(b1)-b0*D(a1),
        2*B(a0, b2)+2*B(a2, b0)-2*B(a1, b1)
        -a0*D(b2)-a2*D(b0)-b0*D(a2)-b2*D(a0),
    )]


def polynomial_part(field):
    return sp.factor(sp.div(*sp.fraction(sp.cancel(field)), x)[0])


def project(field, ell):
    return sp.factor(sp.Rational(2*ell+1, 2)*sp.integrate(sp.expand(field)*sp.legendre(ell, y), (y, -1, 1)))


def separated_inverse(source, odd):
    """Invert on polynomials, rejecting a resonant source and omitting free modes.

    For the odd equation (x-1)^2 has already been stripped off. Its radial
    basis is P_m''(x), m>=2. For the real equation the basis is P_m(x).
    """
    residual = sp.Poly(sp.cancel(source), x, y).as_expr()
    if residual == 0:
        return sp.S.Zero
    solution = sp.S.Zero
    for j in range(int(odd), sp.degree(residual, y)+1, 2):
        angular = sp.legendre(j, y)
        radial = sp.expand(project(residual, j))
        if not radial:
            continue
        residual = sp.expand(residual-radial*angular)
        for n in range(sp.degree(radial, x), -1, -1):
            m = n+2 if odd else n
            basis = sp.legendre(m, x)
            basis = sp.expand(sp.diff(basis, x, 2)) if odd else basis
            value = radial.coeff(x, n)/basis.coeff(x, n)
            radial = sp.expand(radial-value*basis)
            if m == j:
                if value != 0:
                    raise ValueError(f"Nonzero resonant source at degree {j}")
            else:
                solution += value*basis*angular/(m*(m+1)-j*(j+1))
        if radial != 0:
            raise ValueError("Incomplete radial decomposition")
    if residual != 0:
        raise ValueError("Incomplete angular decomposition")
    return sp.factor(solution)


def changed_mixed():
    """Construct a second mixed field from the changed drivers, including frame transport."""
    d, X, Y = x+1, x*x-1, 1-y*y
    f, t = (x-1)/d, 2*y/d**2
    u, v, z = driver(2)[0]
    u4, v4, z4 = driver(4)[0]
    V = 15*x*(x-1)**2*sp.legendre(3, y)
    U = -3*(25*x*y**4-15*x*y**2-5*y**4+1)+18
    W = f*U
    S1 = 2*B(u, V)-u*D(V)
    S2 = 2*B(u, W)-2*B(v, V)-u*D(W)-W*D(u)
    I = (x-1)**2*separated_inverse(S1/(f*(x-1)**2), True)
    Z0 = separated_inverse((S2-2*B(t, I))/f**2, False)
    Z = sp.factor(Z0-Z0.subs({x: 1, y: 1}))
    beta2, beta4, m = sp.Rational(4, 3), sp.Rational(136, 3675), sp.Rational(4, 1575)
    Q = -sp.Rational(15, 8)*d**2*(3*x-1)*Y*(5*y*y-1)
    L2 = 2*x*y*X*Y/3
    L4 = x*y*X*Y*(7*x*x*y*y-3*x*x-3*y*y+3)/105

    def metric_cross(ell, n):
        psi, a, b = driver(ell)[1]
        return sp.factor(n*(X*(a+b+y*(a-b))+d*Y*(a+b)-4*psi*X)/d**2)

    A2 = metric_cross(2, sp.Rational(1, 3))
    A4 = metric_cross(4, sp.Rational(1, 105))+m*(x-1)*Q
    frame1 = beta2*L4+beta4*L2
    frame2 = beta2*A4+beta4*A2-beta2*beta4*d**2*Y/2
    w0, w1, w2 = mixed_fields()
    # Compute the full source directly from the transformed linear data.
    V1, W1 = (x-2)*y, 2*Y/d
    v2p, z2p = v+beta2*V1, z+beta2*W1
    v4p, z4p = v4+m*V+beta4*V1, z4+m*W+beta4*W1
    total_S1 = 2*B(u, v4p)+2*B(v2p, u4)-u*D(v4p)-u4*D(v2p)
    total_S2 = (2*B(u, z4p)+2*B(z2p, u4)-2*B(v2p, v4p)
                -u*D(z4p)-z2p*D(u4)-u4*D(z2p)-z4p*D(u))
    return {key: sp.factor(value) for key, value in {
        "I": I, "Z": Z, "Z0": Z0, "S1": S1, "S2": S2, "V": V, "U": U, "Q": Q,
        "L2": L2, "L4": L4, "frame1": frame1, "frame2": frame2, "w0": w0,
        "w1": w1+m*I+frame1, "w2": w2+m*f*Z+frame2,
        "total_S1": total_S1, "total_S2": total_S2,
        "v2p": v2p, "z2p": z2p, "v4p": v4p, "z4p": z4p,
    }.items()}


def mixed_geometry(check, fields):
    """Quadrupole times unit octupole, before the rigid change of frame."""
    d, X, Y = x+1, x*x-1, 1-y*y
    f, t = (x-1)/d, 2*y/d**2
    u, v, _ = driver(2)[0]
    H = sp.cancel(u/f)
    U, V, Q, I, Z = (fields[key] for key in ("U", "V", "Q", "I", "Z"))
    L = sp.expand(Z-H*U)
    G, ge = sp.Rational(45, 2)*x*(1-y**4), -2*x*Y/3
    omega0, A = 2*Y/(x-1), d*Q
    omegae = 2*d*Y*(x*x-3*x*y*y+x+y*y)/(3*(x-1))

    # Integrate in y from the north axis, then check the other derivative
    # and the south-axis constant independently.
    def quadrature(label, dx, dy):
        result = sp.factor(sp.integrate(sp.cancel(dy), (y, 1, y)))
        check(f"Mixed {label} x derivative", sp.diff(result, x), dx)
        check(f"Mixed {label} y derivative", sp.diff(result, y), dy)
        check(f"Mixed {label} south axis", result.subs(y, -1))
        return result

    J = quadrature("twist", -Y*(sp.diff(I, y)-2*H*sp.diff(V, y))/f**2,
                   X*(sp.diff(I, x)-2*H*sp.diff(V, x))/f**2)

    def gradient_pair(i, j):
        def sym(a, b):
            return sp.diff(a, i)*sp.diff(b, j)+sp.diff(a, j)*sp.diff(b, i)
        return sp.cancel(sym(sp.log(f), L)+sym(H, U)
                         +(sym(t, I)+sym(v, V)-2*H*sym(t, V))/f**2)

    aa, bb, cc = gradient_pair(x, x), gradient_pair(y, y), gradient_pair(x, y)
    Gm = quadrature("gamma", Y*(x*X*aa-x*Y*bb-2*y*X*cc)/(4*(x*x-y*y)),
                    X*(y*X*aa-y*Y*bb+2*x*Y*cc)/(4*(x*x-y*y)))
    Qm = sp.cancel((J+H*A)/d)
    Km = sp.cancel(2*Gm+2*H*U-Z+4*ge*G-2*G*H-2*ge*U)
    Tm = sp.cancel(d**2*(2*H*U-Z)-2*f*((omegae+H*omega0)*A+omega0*J)/Y)
    radial = d**4*Km-16*Z-8*d*Qm
    # Exact multivariate polynomial division excludes hidden corner poles.
    factors = {}
    for name, value, divisor in (("radial", radial, x-1), ("axial", Qm, Y),
                                 ("angular", Tm-d**2*Km, Y)):
        quotient, remainder = sp.Poly(value, x, y).div(sp.Poly(divisor, x, y))
        check(f"Mixed metric {name} divisibility", remainder.as_expr())
        factors[name] = str(sp.factor(quotient.as_expr()))
    area = Km+Tm/4
    products = (2*ge-H)*(-U-4*Q/d**2)-H*(2*G-U)
    check("Mixed area without linear products", area.subs(x, 1), 20*Y**2*(y*y-2))
    check("Mixed area including linear products", (area+products).subs(x, 1))
    check("Mixed generator cross term", ((x-1)*Qm).subs(x, 1))
    check("Mixed generator norm", (-f*Z-(x-1)*Qm/2).subs(x, 1))

    def axial(component):
        block = sp.zeros(4)
        block[0, 3] = block[3, 0] = component
        return block

    metric = correction_metric(U, G, Q)
    metric.extend([sp.diag(-u, d**2*(2*ge-H)/X, d**2*(2*ge-H)/Y, -d**2*Y*H),
                   axial(sp.cancel(f*(omegae+H*omega0))), axial((x-1)*Qm),
                   sp.diag(-f*Z, d**2*Km/X, d**2*Km/Y, Y*Tm)])
    for (spin, i, j), residual in ricci_variation(metric).items():
        check(f"Direct mixed correction Ricci spin{spin} component {i}{j}", residual)
    return {"twist": str(J), "gamma": str(Gm), "Qm": str(sp.factor(Qm)),
            "Km": str(sp.factor(Km)), "Tm": str(sp.factor(Tm)),
            "polynomial_quotients": factors,
            "direct_ricci_scope": "Unit quadrupole-octupole variation before rotation, two spin orders, ten independent components each"}


def alternative_solution(check):
    a = changed_mixed()
    f, t, g = (x-1)/(x+1), 2*y/(x+1)**2, (-x*(x+1)+2*y*y)/(x+1)**3
    I, Z, w0, w1, w2 = (a[k] for k in ("I", "Z", "w0", "w1", "w2"))
    check("Unit octupole mixed odd equation", f*D(I)-2*B(f, I), a["S1"])
    check("Unit octupole mixed even equation", f**2*D(Z)+2*B(t, I), a["S2"])
    check("Unit octupole pole constant", Z-a["Z0"], sp.Rational(800, 147))
    check("Unit octupole opposite pole", Z.subs({x: 1, y: -1}))
    for ell, n in ((2, sp.Rational(1, 3)), (4, sp.Rational(1, 105))):
        psi = driver(ell)[1][0]
        twist = a[f"L{ell}"]
        check(f"Frame transport ell{ell} x", sp.diff(twist, x), 2*n*(1-y*y)*sp.diff(psi, y))
        check(f"Frame transport ell{ell} y", sp.diff(twist, y), -2*n*(x*x-1)*sp.diff(psi, x))
    check("Rotated mixed spin1 equation", f*D(w1)+w0*D(t)-2*B(f, w1)-2*B(t, w0), a["total_S1"])
    check("Rotated mixed spin2 equation", f*D(w2)+w2*D(f)-2*B(f, w2)+2*B(t, w1)
          +g*D(w0)+w0*D(g)-2*B(g, w0), a["total_S2"])
    check("Rotated mixed odd reflection", w1.subs(y, -y), -w1)
    check("Rotated mixed even reflection", w2.subs(y, -y), w2)
    check("Rotated mixed spin residue", sp.limit((x+1)**2*project(w1, 1), x, -1), sp.Rational(1024, 33075))
    return {
        "scope": "Polynomial correction with diagonal modes excluded except the pole constant, then rigid frame transport",
        "unit_octupole": {k: str(a[k]) for k in ("I", "Z", "Z0", "S1", "S2")},
        "unit_metric": mixed_geometry(check, a),
        "frame_terms": {k: str(a[k]) for k in ("L2", "L4", "frame1", "frame2")},
        "linear_inputs": {k: str(a[k]) for k in ("v2p", "z2p", "v4p", "z4p")},
        "total_fields": {k: str(a[k]) for k in ("w0", "w1", "w2")},
        "total_sources": {k: str(a[k]) for k in ("total_S1", "total_S2")},
        "polynomial_boundary_data": {k: str(polynomial_part(a[k])) for k in ("w0", "w1", "w2")},
        "spin_mode_residue": "1024/33075",
    }


def run():
    checks = []

    def check(name, actual, expected=0):
        residual = sp.cancel(sp.expand(actual-expected))
        if residual != 0:
            raise AssertionError(f"{name}: {sp.factor(residual)}")
        checks.append({"name": name, "expected": str(expected), "status": "verified"})

    # Derive the spin expansion of the exact map with independent exponentials.
    # This avoids invoking the claimed field equations to construct a solution.
    alpha, ea, eb = sp.symbols("alpha ea eb", real=True)
    z = x*(1-alpha**2*ea*eb)+sp.I*alpha*y*(ea+eb)
    ce = 1+alpha**2*ea*eb+sp.I*alpha*(ea-eb)
    ratio = (z-ce)/(z+ce)
    f, t = (x-1)/(x+1), 2*y/(x+1)**2
    g = (-x*(x+1)+2*y*y)/(x+1)**3
    check("Exact map at spin zero", ratio.subs(alpha, 0), f)
    r1 = ((y-x)*ea+(y+x)*eb)/(x+1)**2
    r2 = ((y+1)*(y-x)*ea**2+(y-1)*(y+x)*eb**2
          +2*(y*y-x*x)*ea*eb)/(2*(x+1)**3)
    check("Exact map at first spin order", sp.diff(ratio, alpha).subs(alpha, 0)/2, sp.I*r1)
    check("Exact map at second spin order", sp.diff(ratio, alpha, 2).subs(alpha, 0)/8, r2)
    check("Kerr first spin coefficient", r1.subs({ea: 1, eb: 1}), t)
    check("Kerr second spin coefficient", r2.subs({ea: 1, eb: 1}), g)

    # Independent amplitude derivatives of the exponential form at fixed c2,c4.
    c2, c4 = sp.symbols("c2 c4", real=True)
    p, aa, bb = driver(2)[1]
    q, cc, dd = driver(4)[1]
    U = c2*p+c4*q
    exponents = {ea: sp.exp(c2*aa+c4*cc), eb: sp.exp(c2*bb+c4*dd)}
    w0, w1, w2 = mixed_fields()
    for label, coefficient, target in (("w0", f, w0), ("w1", r1, w1), ("w2", r2, w2+3*w0)):
        exact = sp.exp(2*U)*coefficient.subs(exponents)
        derived = sp.diff(exact, c2, c4).subs({c2: 0, c4: 0})/315
        check(f"Mixed amplitude derivative {label}", derived, target)
    chi = sp.symbols("chi", real=True)
    check("Combined k to sixth power correction", sp.diff((1-chi**2)**3, chi, 2).subs(chi, 0)/2, -3)

    s0, s1, s2 = mixed_source()
    check("Forced mixed equation spin0", f*D(w0)+w0*D(f)-2*B(f, w0), s0)
    check("Forced mixed equation spin1", f*D(w1)+w0*D(t)-2*B(f, w1)-2*B(t, w0), s1)
    check("Forced mixed equation spin2", f*D(w2)+g*D(w0)+w2*D(f)+w0*D(g)
          -2*B(f, w2)-2*B(g, w0)+2*B(t, w1), s2)
    check("Static product identity", w0, driver(2)[0][0]*driver(4)[0][0]/f)

    fields, sources = {}, {}
    for label, field, source, parity in zip(("w0", "w1", "w2"), (w0, w1, w2), (s0, s1, s2), (1, -1, 1)):
        check(f"{label} reflection", field.subs(y, -y), parity*field)
        check(f"{label} source reflection", source.subs(y, -y), parity*source)
        poly = polynomial_part(field)
        tail = sp.factor(field-poly)
        check(f"{label} boundary split", field, poly+tail)
        check(f"{label} remainder decays", sp.limit(tail, x, sp.oo))
        # Exact angular reconstruction independently records every finite mode.
        degree = sp.Poly(sp.fraction(field)[0], y).degree()
        modes = {str(j): project(field, j) for j in range(0 if parity == 1 else 1, degree+1, 2)}
        check(f"{label} Legendre reconstruction", field, sum(v*sp.legendre(int(j), y) for j, v in modes.items()))
        fields[label] = {"expression": str(field), "polynomial_boundary_data": str(poly),
                         "decaying_remainder": str(tail), "angular_modes": {j: str(v) for j, v in modes.items()}}
        sources[label] = str(source)

    check("Mixed horizon w0", w0.subs(x, 1))
    check("Mixed horizon w1", w1.subs(x, 1))
    # The spin-squared horizon coefficient follows independently from gtt,H.
    horizon_w2 = -sp.Rational(1, 315)*(1-y*y)**3*(1+y*y)
    check("Mixed horizon w2", w2.subs(x, 1), horizon_w2)

    H = harmonics()
    cross_V = sp.Rational(8, 3)*(H[2]*H[4]-(x*x+y*y-1)*H[1]*H[3])
    check("Mixed V horizon identity", cross_V.subs(x, 1))
    for pole in (-1, 1):
        check(f"Mixed V axis identity {pole}", cross_V.subs(y, pole))
    # Cross term coefficient in the published symmetric double sum.
    check("Mixed V coefficient counts both indices", sp.Rational(2*4, 2+4)+sp.Rational(4*2, 4+2), sp.Rational(8, 3))

    dipole = project(w1, 1)
    zeta = sp.symbols("zeta", real=True)
    residue = sp.expand(sp.apart(dipole.subs(x, zeta-1), zeta)).coeff(zeta, -2)
    # A numerical value is prescribed and verified, not identified with a charge.
    spin_residue = sp.factor(residue)
    check("Declared mixed spin-mode residue", spin_residue, sp.Rational(1024, 33075))
    quadrupoles = {}
    for label, field in (("w0", w0), ("w2", w2)):
        radial = project(field, 2)
        # Raw x^-3 coefficient, not a homogeneous Q2 branch amplitude.
        inverse = sp.cancel((radial-polynomial_part(radial)).subs(x, 1/zeta))
        raw = sp.factor(sp.diff(inverse, zeta, 3).subs(zeta, 0)/6)
        quadrupoles[label] = {"radial_projection": str(radial), "polynomial_part": str(polynomial_part(radial)),
                             "raw_x_minus3_coefficient": str(raw)}

    alternative = alternative_solution(check)
    return {
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "sympy_version": sp.__version__, "checks_passed": len(checks), "checks": checks,
        "evidence_level": "Explicit forced mixed solution and local regularity in a known family with declared boundary data; no response matching",
        "mixed_convention": "Coefficient of epsilon2 epsilon4, with no factorial; w0+i chi w1+chi^2 w2",
        "solutions": fields, "sources": sources,
        "mixed_V_cross_coefficient_in_c2_c4": str(sp.factor(cross_V)),
        "spin_dipole": str(sp.apart(dipole, x)), "spin_mode_residue": str(spin_residue),
        "coordinate_quadrupoles_not_responses": quadrupoles,
        "alternative": alternative,
        "not_established": ["Pure-electric physical source calibration", "A canonical mathematical response functional",
                            "Independent Love coefficient", "Unrestricted uniqueness or convergence of the spin series", "Novelty of the exact family"],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        destination = Path(__file__).resolve().parent.parent / "results/mixed-solution.json"
        destination.write_text(json.dumps(result, indent=2)+"\n")
    print(f"Verified {result['checks_passed']} mixed-solution checks; no independent response coefficient computed.")
