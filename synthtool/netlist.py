"""
synthtool.netlist - Data models for synthesized one-port networks.
"""

from dataclasses import dataclass, field
from typing import List, Tuple, Union, Optional
import sympy as sp

UNIT_MAP = {'R': r'\Omega', 'L': 'H', 'C': 'F'}
SPICE_TYPE = {'R': 'R', 'L': 'L', 'C': 'C'}


def format_eng(val: float, unit: str, precision: int = 4) -> str:
    """Format a value with engineering prefixes (p, n, u, m, k, M, etc.)."""
    if abs(val) < 1e-18:
        return f"0 {unit}"
    prefixes = [
        (1e9, 'G'), (1e6, 'M'), (1e3, 'k'), (1.0, ''),
        (1e-3, 'm'), (1e-6, r'\mu' if '\\' in unit else 'u'),
        (1e-9, 'n'), (1e-12, 'p'), (1e-15, 'f')
    ]
    for scale, pfx in prefixes:
        if abs(val) >= scale * 0.999999:
            scaled = val / scale
            fmt = f"%.{precision}g" % scaled
            sep = r'\,' if '\\' in unit else ' '
            return f"{fmt}{sep}{pfx}{unit}"
    fmt = f"%.{precision}g" % val
    sep = r'\,' if '\\' in unit else ' '
    return f"{fmt}{sep}{unit}"


@dataclass
class Element:
    kind: str  # 'R', 'L', 'C'
    val: float
    val_exact: Optional[sp.Expr] = None
    name: Optional[str] = None

    def z(self, s_val: complex) -> complex:
        if self.kind == 'R':
            return complex(self.val)
        elif self.kind == 'L':
            return s_val * complex(self.val)
        elif self.kind == 'C':
            denom = s_val * complex(self.val)
            if abs(denom) == 0:
                return complex(1e30)
            return 1.0 / denom
        raise ValueError(f"Unknown kind {self.kind}")

    def y(self, s_val: complex) -> complex:
        zv = self.z(s_val)
        return 1.0 / zv if abs(zv) != 0 else complex(1e30)

    def denormalize(self, zscale: float, wscale: float) -> 'Element':
        if self.kind == 'R':
            new_v = self.val * zscale
            new_ve = self.val_exact * sp.Rational(str(zscale)) if self.val_exact is not None else None
        elif self.kind == 'L':
            new_v = self.val * zscale / wscale
            scale_rat = sp.Rational(str(zscale)) / sp.Rational(str(wscale))
            new_ve = self.val_exact * scale_rat if self.val_exact is not None else None
        elif self.kind == 'C':
            new_v = self.val / (zscale * wscale)
            scale_rat = 1 / (sp.Rational(str(zscale)) * sp.Rational(str(wscale)))
            new_ve = self.val_exact * scale_rat if self.val_exact is not None else None
        else:
            new_v = self.val
            new_ve = self.val_exact
        return Element(kind=self.kind, val=new_v, val_exact=new_ve, name=self.name)


@dataclass
class LadderArm:
    kind: str  # 'Z' (series) or 'Y' (shunt)
    comp: str  # 'R', 'L', 'C'
    val: float
    val_exact: Optional[sp.Expr] = None

    def denormalize(self, zscale: float, wscale: float) -> 'LadderArm':
        el = Element(self.comp, self.val, self.val_exact).denormalize(zscale, wscale)
        return LadderArm(self.kind, el.kind, el.val, el.val_exact)


@dataclass
class Ladder:
    """Ladder network (Cauer I or II)."""
    arms: List[LadderArm]

    def rebuild_z(self, s_val: complex) -> complex:
        F = None
        for arm in reversed(self.arms):
            el = Element(arm.comp, arm.val)
            t = el.z(s_val) if arm.kind == 'Z' else el.y(s_val)
            F = t if F is None else t + (1.0 / F if abs(F) != 0 else 1e30)
        if not self.arms:
            return complex(0.0)
        return F if self.arms[0].kind == 'Z' else (1.0 / F if abs(F) != 0 else 1e30)

    def denormalize(self, zscale: float, wscale: float) -> 'Ladder':
        return Ladder([arm.denormalize(zscale, wscale) for arm in self.arms])


@dataclass
class FosterIBlock:
    tag: str  # 'S' (series element) or 'P' (parallel tank/pair)
    elements: List[Element]

    def z(self, s_val: complex) -> complex:
        if self.tag == 'S':
            return sum(el.z(s_val) for el in self.elements)
        else:
            y_tot = sum(el.y(s_val) for el in self.elements)
            return 1.0 / y_tot if abs(y_tot) != 0 else complex(1e30)

    def denormalize(self, zscale: float, wscale: float) -> 'FosterIBlock':
        return FosterIBlock(self.tag, [el.denormalize(zscale, wscale) for el in self.elements])


@dataclass
class FosterI:
    """Foster I network: series chain of parallel blocks."""
    blocks: List[FosterIBlock]

    def rebuild_z(self, s_val: complex) -> complex:
        return sum(b.z(s_val) for b in self.blocks)

    def denormalize(self, zscale: float, wscale: float) -> 'FosterI':
        return FosterI([b.denormalize(zscale, wscale) for b in self.blocks])


@dataclass
class FosterIIBranch:
    elements: List[Element]

    def z(self, s_val: complex) -> complex:
        return sum(el.z(s_val) for el in self.elements)

    def y(self, s_val: complex) -> complex:
        zv = self.z(s_val)
        return 1.0 / zv if abs(zv) != 0 else complex(1e30)

    def denormalize(self, zscale: float, wscale: float) -> 'FosterIIBranch':
        return FosterIIBranch([el.denormalize(zscale, wscale) for el in self.elements])


@dataclass
class FosterII:
    """Foster II network: parallel branches across two rails."""
    branches: List[FosterIIBranch]

    def rebuild_z(self, s_val: complex) -> complex:
        y_tot = sum(br.y(s_val) for br in self.branches)
        return 1.0 / y_tot if abs(y_tot) != 0 else complex(1e30)

    def denormalize(self, zscale: float, wscale: float) -> 'FosterII':
        return FosterII([br.denormalize(zscale, wscale) for br in self.branches])


@dataclass
class BruneSection:
    """A Brune cycle section:
    - R_min extracted (series R)
    - Coupled inductors (L1, L2, L3) with shunt capacitor C2 across L2
      where L1 + L2 + L3 form a T with L1*L2 + L2*L3 + L3*L1 = 0
    - Or Foster jw-pole extraction step
    """
    kind: str  # 'R_min', 'BruneT', 'SeriesLC', 'ShuntLC', 'SeriesR', 'ShuntR'
    r_val: float = 0.0
    l1: float = 0.0
    l2: float = 0.0
    l3: float = 0.0
    c2: float = 0.0
    w0: float = 0.0
    elements: List[Element] = field(default_factory=list)

    def z(self, s_val: complex, load_z: complex) -> complex:
        if self.kind == 'R_min':
            return self.r_val + load_z
        elif self.kind == 'SeriesLC':
            # Series L and C in series arm
            l_val = self.elements[0].val
            c_val = self.elements[1].val
            z_arm = s_val * l_val + 1.0 / (s_val * c_val)
            return z_arm + load_z
        elif self.kind == 'ShuntLC':
            # Series L and C in shunt arm
            l_val = self.elements[0].val
            c_val = self.elements[1].val
            z_shunt = s_val * l_val + 1.0 / (s_val * c_val)
            y_shunt = 1.0 / z_shunt
            y_load = 1.0 / load_z if abs(load_z) != 0 else complex(1e30)
            return 1.0 / (y_shunt + y_load)
        elif self.kind == 'BruneT':
            # T section: Z1 = s*L1, Z2 = s*L2 + 1/(s*C2), Z3 = s*L3
            z1 = s_val * self.l1
            z2 = s_val * self.l2 + 1.0 / (s_val * self.c2)
            z3 = s_val * self.l3
            # Load attached after Z3
            z_right = z3 + load_z
            z_parallel = (z2 * z_right) / (z2 + z_right)
            return z1 + z_parallel
        return load_z

    def denormalize(self, zscale: float, wscale: float) -> 'BruneSection':
        if self.kind == 'R_min':
            return BruneSection(kind='R_min', r_val=self.r_val * zscale)
        elif self.kind == 'BruneT':
            return BruneSection(
                kind='BruneT',
                l1=self.l1 * zscale / wscale,
                l2=self.l2 * zscale / wscale,
                l3=self.l3 * zscale / wscale,
                c2=self.c2 / (zscale * wscale),
                w0=self.w0 * wscale
            )
        else:
            return BruneSection(
                kind=self.kind,
                elements=[el.denormalize(zscale, wscale) for el in self.elements]
            )


@dataclass
class BruneNetlist:
    """General RLC Brune synthesis netlist."""
    sections: List[BruneSection]
    termination_r: float = 0.0

    def rebuild_z(self, s_val: complex) -> complex:
        current_z = complex(self.termination_r)
        for sec in reversed(self.sections):
            current_z = sec.z(s_val, current_z)
        return current_z

    def denormalize(self, zscale: float, wscale: float) -> 'BruneNetlist':
        return BruneNetlist(
            sections=[sec.denormalize(zscale, wscale) for sec in self.sections],
            termination_r=self.termination_r * zscale
        )


Realization = Union[Ladder, FosterI, FosterII, BruneNetlist]
