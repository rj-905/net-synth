"""
synthtool.analysis - Positive-real (PR) verification, exact stability tests,
partial fraction decomposition, and one-port network classification.
"""

from typing import Dict, List, Tuple, Optional, Any
import sympy as sp

s = sp.symbols('s')
EPS = 1e-9


class Unrealizable(Exception):
    """Raised when a function cannot be synthesized in a given passive architecture."""
    pass


def polys(F: sp.Expr) -> Tuple[sp.Poly, sp.Poly]:
    """Return numerator and denominator as SymPy polynomials over QQ."""
    N, D = sp.fraction(sp.cancel(F))
    return sp.Poly(N, s, domain='QQ'), sp.Poly(D, s, domain='QQ')


def count_rhp_roots(P_expr: sp.Expr) -> int:
    """Exact Routh-Hurwitz count of roots in the open right-half plane (Re(s) > 0)."""
    P = sp.Poly(P_expr, s, domain='QQ')
    if P.degree() <= 0:
        return 0
    if P.LC() < 0:
        P = -P
    deg = P.degree()
    coeffs = [P.coeff_monomial(s**k) for k in range(deg, -1, -1)]
    r1 = [coeffs[i] for i in range(0, deg + 1, 2)]
    r2 = [coeffs[i] for i in range(1, deg + 1, 2)]
    max_len = max(len(r1), len(r2))
    r1 += [sp.Rational(0)] * (max_len - len(r1))
    r2 += [sp.Rational(0)] * (max_len - len(r2))
    table = [r1, r2]

    for row_idx in range(2, deg + 1):
        prev = table[row_idx - 1]
        prev_prev = table[row_idx - 2]

        # Check if previous row is identically zero (indicates symmetric roots)
        if all(x == 0 for x in prev):
            aux_deg = deg - (row_idx - 2)
            new_prev = []
            for j, c in enumerate(prev_prev):
                power = aux_deg - 2 * j
                if power > 0:
                    new_prev.append(c * power)
                else:
                    new_prev.append(sp.Rational(0))
            table[row_idx - 1] = new_prev
            prev = new_prev

        c0 = prev[0]
        if c0 == 0:
            c0 = sp.Rational(1, 10**8)

        new_row = []
        for j in range(len(prev) - 1):
            val = (c0 * prev_prev[j + 1] - prev_prev[0] * prev[j + 1]) / c0
            new_row.append(val)
        new_row.append(sp.Rational(0))
        table.append(new_row)

    col0 = [r[0] for r in table if r[0] != 0]
    sign_changes = sum(1 for i in range(len(col0) - 1) if (col0[i] * col0[i + 1]) < 0)
    return sign_changes


def pr_check(F: sp.Expr) -> List[str]:
    """Test whether F(s) is Positive-Real (PR).
    
    Returns
    -------
    List[str]
        List of all violated PR conditions. If empty, F(s) is positive-real.
    """
    bad: List[str] = []
    N, D = polys(F)

    # 1. Degree difference
    if abs(N.degree() - D.degree()) > 1:
        bad.append(f"degrees of N ({N.degree()}) and D ({D.degree()}) differ by more than 1")

    # 2. Leading coefficient ratio
    if N.LC() / D.LC() <= 0:
        bad.append("leading coefficient ratio not positive")

    # 3. Lowest coefficient ratio (at s = 0)
    low_N = min((m[0], c) for m, c in N.terms())
    low_D = min((m[0], c) for m, c in D.terms())
    if abs(low_N[0] - low_D[0]) > 1:
        bad.append("degrees of lowest order terms differ by more than 1")
    if (low_N[1] / low_D[1]) <= 0:
        bad.append("lowest coefficient ratio not positive")

    # 4. Open RHP roots via exact Routh-Hurwitz + numerical cross-check
    for name, P in (('numerator', N), ('denominator', D)):
        if P.degree() > 0:
            rhp_count = count_rhp_roots(P.as_expr())
            if rhp_count > 0:
                bad.append(f"{name} has {rhp_count} root(s) in the open right half plane")
            else:
                # Numerical confirmation
                for r in P.nroots(n=30, maxsteps=300):
                    if complex(r).real > EPS:
                        bad.append(f"{name} has a root in the right half plane ({complex(r):.4g})")
                        break

    # 5. Poles on jw-axis must be simple with real positive residue
    Dp = D.diff(s)
    if D.degree() > 0:
        # Check pole at origin
        if D.eval(0) == 0:
            if Dp.eval(0) == 0:
                bad.append("repeated pole at the origin (s=0)")
            else:
                res0 = complex(N.eval(0)) / complex(Dp.eval(0))
                if res0.real < -EPS:
                    bad.append("negative residue at the origin")
                elif abs(res0.imag) > 1e-6:
                    bad.append("complex residue at the origin")

        # Check other jw-axis poles
        for p in D.nroots(n=30, maxsteps=300):
            p_comp = complex(p)
            if abs(p_comp.real) < EPS and abs(p_comp.imag) > EPS:
                d = complex(Dp.eval(p_comp))
                if abs(d) < 1e-6:
                    bad.append(f"repeated pole on the jw axis at s = {p_comp.imag:.4g}j")
                else:
                    res = complex(N.eval(p_comp)) / d
                    if res.real < -EPS:
                        bad.append(f"negative residue at jw-axis pole s = {p_comp.imag:.4g}j")
                    elif abs(res.imag) > 1e-6:
                        bad.append(f"non-real residue at jw-axis pole s = {p_comp.imag:.4g}j")

    # 6. Re Z(jw) >= 0 for all real w
    w = sp.symbols('w', real=True)
    num = sp.expand(N.as_expr().subs(s, sp.I * w) * D.as_expr().subs(s, -sp.I * w))
    P_w = sp.expand(sp.re(num))

    if P_w != 0:
        u = sp.symbols('u', real=True)
        # Substitute w^2 = u
        P_u = sp.Poly(P_w.subs(w**2, u), u, domain='QQ') if P_w.has(w) else sp.Poly(P_w, u, domain='QQ')
        if P_u.LC() < 0:
            bad.append("Re Z(jw) < 0 as w -> infinity")
        if P_u.eval(0) < -EPS:
            bad.append("Re Z(jw) < 0 at w = 0")
        
        # Check roots on positive real axis (u > 0)
        # Any root with odd multiplicity causes a sign change
        _, fl = sp.factor_list(P_w, w)
        for f, m in fl:
            if m % 2 == 1 and f.has(w):
                poly_f = sp.Poly(f, w)
                if poly_f.count_roots() > 0:
                    bad.append("Re Z(jw) changes sign on the real w axis")
                    break

    return sorted(set(bad))


def decompose(F: sp.Expr) -> Dict[str, Any]:
    """Perform partial fraction decomposition of driving-point function F(s).
    
    Decomposition model:
    F(s) = a1*s + a0 + k0/s + sum_i 2*k_i*s/(s^2 + om_i^2) + sum_j r_j/(s + sigma_j)
    """
    N, D = polys(F)
    Q, R = sp.div(N, D)
    if Q.degree() > 1:
        raise Unrealizable("pole of order > 1 at infinity")

    a1 = float(Q.coeff_monomial(s)) if not Q.is_zero else 0.0
    a0 = float(Q.coeff_monomial(1)) if not Q.is_zero else 0.0
    a1_exact = Q.coeff_monomial(s) if not Q.is_zero else sp.Rational(0)
    a0_exact = Q.coeff_monomial(1) if not Q.is_zero else sp.Rational(0)

    # Pole at origin
    D2, m = D, 0
    while D2.eval(0) == 0:
        D2 = sp.quo(D2, sp.Poly(s, s))
        m += 1
    if m > 1:
        raise Unrealizable("repeated pole at the origin")

    Dp = D.diff(s)
    if m == 1:
        k0_exact = sp.Rational(R.eval(0), Dp.eval(0))
        k0 = float(k0_exact)
    else:
        k0_exact = sp.Rational(0)
        k0 = 0.0

    imag_poles: List[Tuple[float, float, sp.Expr, sp.Expr]] = []
    real_poles: List[Tuple[float, float, sp.Expr, sp.Expr]] = []
    has_complex_rhp_or_lhp = False

    if D2.degree() > 0:
        if sp.gcd(D2, D2.diff(s)).degree() > 0:
            raise Unrealizable("repeated pole in denominator")

        for p in D2.nroots(n=30, maxsteps=300):
            p_comp = complex(p)
            res_comp = complex(R.eval(p_comp)) / complex(Dp.eval(p_comp))
            if abs(p_comp.real) < EPS and p_comp.imag > 0:
                # Imaginary axis pole
                om = p_comp.imag
                k = res_comp.real
                imag_poles.append((om, k, sp.Float(om), sp.Float(k)))
            elif abs(p_comp.real) < EPS:
                continue
            elif abs(p_comp.imag) < EPS and p_comp.real < 0:
                # Negative real pole
                sigma = -p_comp.real
                r = res_comp.real
                real_poles.append((sigma, r, sp.Float(sigma), sp.Float(r)))
            else:
                has_complex_rhp_or_lhp = True

    imag_poles.sort(key=lambda t: t[0])
    real_poles.sort(key=lambda t: t[0])

    return {
        'a1': a1, 'a0': a0, 'k0': k0,
        'a1_exact': a1_exact, 'a0_exact': a0_exact, 'k0_exact': k0_exact,
        'imag': [(om, k) for om, k, _, _ in imag_poles],
        'real': [(sg, r) for sg, r, _, _ in real_poles],
        'has_complex_poles': has_complex_rhp_or_lhp
    }


def classify(d: Dict[str, Any]) -> Optional[str]:
    """Classify network into 'LC', 'A' (RC for Z), 'B' (RL for Z), or 'RLC'."""
    if d.get('has_complex_poles', False):
        return 'RLC'

    if min(d['a1'], d['k0'], d['a0']) < -EPS or any(k < -EPS for _, k in d['imag']):
        return None

    # LC check: purely imaginary poles, a0 == 0, no real poles
    if not d['real'] and abs(d['a0']) < EPS:
        return 'LC'

    # Type A (RC for Z): no imaginary poles, a1 == 0, all real residues > 0
    if not d['imag'] and abs(d['a1']) < EPS and all(r > EPS for _, r in d['real']):
        return 'A'

    # Type B (RL for Z): no imaginary poles, k0 == 0, all real residues < 0
    if not d['imag'] and abs(d['k0']) < EPS and all(r < -EPS for _, r in d['real']):
        return 'B'

    # General Positive-Real (needs Brune synthesis)
    return 'RLC'
