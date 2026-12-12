"""
synthtool.forms.foster - Foster I (series chain of parallel blocks from Z)
and Foster II (parallel branches of series blocks from Y) synthesis.
"""

from typing import Union
import sympy as sp
from ..analysis import decompose, classify, Unrealizable, EPS
from ..netlist import FosterI, FosterIBlock, FosterII, FosterIIBranch, Element


def foster(F: sp.Expr, domain: str) -> Union[FosterI, FosterII]:
    """Perform Foster decomposition.
    
    Parameters
    ----------
    F : sp.Expr
        Driving-point function (Z if domain == 'Z', Y if domain == 'Y').
    domain : str
        'Z' for Foster I, 'Y' for Foster II.
    
    Returns
    -------
    Union[FosterI, FosterII]
        Synthesized Foster network data structure.
    """
    d = decompose(F)
    cls = classify(d)
    if cls is None:
        raise Unrealizable("not an LC/RC/RL function (mixed or general RLC)")
    if cls == 'RLC':
        raise Unrealizable("general RLC function requires Brune synthesis")

    pos = lambda v: v > EPS

    if domain == 'Z':
        blocks = []
        if pos(d['a1']):
            blocks.append(FosterIBlock('S', [Element('L', d['a1'])]))
        if pos(d['k0']):
            blocks.append(FosterIBlock('S', [Element('C', 1.0 / d['k0'])]))

        for om, k in d['imag']:
            l_val = 2.0 * k / (om ** 2)
            c_val = 1.0 / (2.0 * k)
            blocks.append(FosterIBlock('P', [Element('L', l_val), Element('C', c_val)]))

        r0 = d['a0']
        for sg, r in d['real']:
            if r > 0:
                # RC block
                blocks.append(FosterIBlock('P', [Element('R', r / sg), Element('C', 1.0 / r)]))
            else:
                # RL block
                r_val = -r / sg
                r0 -= r_val
                blocks.append(FosterIBlock('P', [Element('R', r_val), Element('L', r_val / sg)]))

        if r0 < -EPS:
            raise Unrealizable("negative constant resistance after extraction")
        if pos(r0):
            blocks.insert(0, FosterIBlock('S', [Element('R', r0)]))

        return FosterI(blocks)

    else:
        # Foster II from Y
        branches = []
        if pos(d['a1']):
            branches.append(FosterIIBranch([Element('C', d['a1'])]))
        if pos(d['k0']):
            branches.append(FosterIIBranch([Element('L', 1.0 / d['k0'])]))

        for om, k in d['imag']:
            l_val = 1.0 / (2.0 * k)
            c_val = 2.0 * k / (om ** 2)
            branches.append(FosterIIBranch([Element('L', l_val), Element('C', c_val)]))

        g0 = d['a0']
        for sg, r in d['real']:
            if r > 0:
                # RL branch
                branches.append(FosterIIBranch([Element('R', sg / r), Element('L', 1.0 / r)]))
            else:
                # RC branch
                r_val = -sg / r
                g0 -= 1.0 / r_val
                branches.append(FosterIIBranch([Element('R', r_val), Element('C', 1.0 / (r_val * sg))]))

        if g0 < -EPS:
            raise Unrealizable("negative constant conductance after extraction")
        if pos(g0):
            branches.insert(0, FosterIIBranch([Element('R', 1.0 / g0)]))

        return FosterII(branches)
