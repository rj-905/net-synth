"""
synthtool.forms.cauer - Cauer I (expansion about s=infinity) and
Cauer II (expansion about s=0) continued-fraction ladder synthesis.
"""

from typing import Tuple, List
import sympy as sp
from ..analysis import polys, Unrealizable
from ..netlist import Ladder, LadderArm

s = sp.symbols('s')


def _low(P: sp.Poly) -> Tuple[int, sp.Expr]:
    """Return lowest degree and coefficient of a polynomial."""
    return min(((m[0], c) for m, c in P.terms()), key=lambda t: t[0])


def _cauer_expansion(Z: sp.Expr, mode: str, start: str) -> Ladder:
    """Exact continued fraction expansion for Cauer ladder.
    
    Parameters
    ----------
    Z : sp.Expr
        Driving-point impedance.
    mode : str
        'inf' for Cauer I, 'zero' for Cauer II.
    start : str
        'Z' for series-first start, 'Y' for shunt-first start.
    """
    F = sp.cancel(Z if start == 'Z' else 1 / Z)
    kind = start
    arms: List[LadderArm] = []
    inverted = False
    flip = lambda k: 'Y' if k == 'Z' else 'Z'

    for _ in range(400):
        if F == 0:
            return Ladder(arms)
        N, D = polys(F)
        if mode == 'inf':
            e = N.degree() - D.degree()
            c = sp.Rational(N.LC(), D.LC())
            ok = (0, 1)
        else:
            (eN, cN), (eD, cD) = _low(N), _low(D)
            e = eN - eD
            c = sp.Rational(cN, cD)
            ok = (-1, 0)

        if e not in ok:
            if inverted or (not arms and start == 'Y'):
                raise Unrealizable("continued fraction does not terminate with allowed terms")
            F = sp.cancel(1 / F)
            kind = flip(kind)
            inverted = True
            continue

        inverted = False
        if c <= 0:
            raise Unrealizable("negative element value in expansion")

        if kind == 'Z':
            comp, val_exact = {1: ('L', c), 0: ('R', c), -1: ('C', 1 / c)}[e]
        else:
            comp, val_exact = {1: ('C', c), 0: ('R', 1 / c), -1: ('L', 1 / c)}[e]

        arms.append(LadderArm(kind=kind, comp=comp, val=float(val_exact), val_exact=val_exact))

        F = sp.cancel(F - c * (s ** e))
        if F == 0:
            return Ladder(arms)
        F = sp.cancel(1 / F)
        kind = flip(kind)

    raise Unrealizable("expansion did not terminate within step limit")


def cauer(Z: sp.Expr, mode: str) -> Ladder:
    """Synthesize Cauer ladder. Tries series-first start, then shunt-first start.
    
    Parameters
    ----------
    Z : sp.Expr
        Driving-point impedance.
    mode : str
        'inf' for Cauer I, 'zero' for Cauer II.
    """
    err = None
    for start in ('Z', 'Y'):
        try:
            return _cauer_expansion(Z, mode, start)
        except Unrealizable as e:
            if err is None:
                err = e
    if err is not None:
        raise err
    raise Unrealizable(f"Cauer {mode} synthesis failed")
