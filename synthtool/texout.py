"""
synthtool.texout - Deterministic CircuiTikZ LaTeX and SPICE netlist emitters.
"""

from typing import Dict, List, Optional
from .netlist import Realization, Ladder, FosterI, FosterII, BruneNetlist, format_eng

UNIT_TEX = {'R': r'\Omega', 'L': r'\mathrm{H}', 'C': r'\mathrm{F}'}
CT_MAP = {'R': 'R', 'L': 'L', 'C': 'C'}


class Labeler:
    """Deterministic component indexer and formatter."""
    def __init__(self, symbolic: bool = False, denorm: bool = False):
        self.symbolic = symbolic
        self.denorm = denorm
        self.counts: Dict[str, int] = {}

    def next_name(self, comp: str) -> str:
        self.counts[comp] = self.counts.get(comp, 0) + 1
        return f"{comp}_{{{self.counts[comp]}}}"

    def __call__(self, comp: str, val: float, custom_sub: Optional[str] = None) -> str:
        sub = custom_sub if custom_sub else str(self.counts.get(comp, 0) + 1)
        if custom_sub is None:
            self.counts[comp] = self.counts.get(comp, 0) + 1

        if self.symbolic:
            return f"{{${comp}_{{{sub}}}$}}"

        if self.denorm:
            val_str = format_eng(val, UNIT_TEX[comp], precision=4)
            return f"{{${comp}_{{{sub}}}={val_str}$}}"
        else:
            fmt_v = '%.4g' % val
            return f"{{${comp}_{{{sub}}}={fmt_v}\\,{UNIT_TEX[comp]}$}}"


def tex_body(real: Realization, symbolic: bool = False, denorm: bool = False) -> str:
    """Generate the CircuiTikZ drawing commands for a synthesized network."""
    lbl = Labeler(symbolic=symbolic, denorm=denorm)
    lines: List[str] = []

    if isinstance(real, FosterI):
        x = 0.0
        lines.append(r'\draw (0,0) to[short, o-] (0.6,0);')
        x = 0.6
        for block in real.blocks:
            if block.tag == 'S':
                el = block.elements[0]
                lines.append(r'\draw (%g,0) to[%s, l=%s] (%g,0);' % (
                    x, CT_MAP[el.kind], lbl(el.kind, el.val), x + 2.2
                ))
                x += 2.2
            else:
                el1, el2 = block.elements[0], block.elements[1]
                a = x + 0.4
                b = x + 3.0
                lines.append(
                    r'\draw (%g,0) -- (%g,0) -- (%g,1.2) to[%s, l=%s] (%g,1.2) -- (%g,0) -- (%g,0);' % (
                        x, a, a, CT_MAP[el1.kind], lbl(el1.kind, el1.val), b, b, x + 3.4
                    )
                )
                lines.append(
                    r'\draw (%g,0) -- (%g,-1.2) to[%s, l=%s] (%g,-1.2) -- (%g,0);' % (
                        a, a, CT_MAP[el2.kind], lbl(el2.kind, el2.val), b, b
                    )
                )
                lines.append(r'\node[circ] at (%g,0){}; \node[circ] at (%g,0){};' % (a, b))
                x += 3.4
        lines.append(r'\draw (%g,0) to[short, -o] (%g,0);' % (x, x + 0.6))
        lines.append(r'\draw[<->] (0,-2.2) -- node[fill=white]{$Z(s)$} (%g,-2.2);' % (x + 0.6))

    elif isinstance(real, FosterII):
        max_depth = max(len(br.elements) for br in real.branches) if real.branches else 1
        H = 2.0 * max_depth
        xs = [1.0 + 2.6 * i for i in range(len(real.branches))]
        xe = (xs[-1] + 0.8) if xs else 2.0

        lines.append(r'\draw (0,0) to[short, o-] (%g,0);' % xe)
        lines.append(r'\draw (0,%g) to[short, o-] (%g,%g);' % (-H, xe, -H))

        for x, br in zip(xs, real.branches):
            path = r'\draw (%g,0)' % x
            curr_y = 0.0
            for el in br.elements:
                curr_y -= 2.0
                path += r' to[%s, l=%s] (%g,%g)' % (CT_MAP[el.kind], lbl(el.kind, el.val), x, curr_y)
            if -curr_y < H:
                path += r' -- (%g,%g)' % (x, -H)
            lines.append(path + ';')
            lines.append(r'\node[circ] at (%g,0){}; \node[circ] at (%g,%g){};' % (x, x, -H))

        lines.append(r'\draw[<->] (-0.6,0) -- node[fill=white]{$Y(s)$} (-0.6,%g);' % -H)

    elif isinstance(real, Ladder):
        H = 3.0
        x_start = 0.8
        lines.append(r'\draw (0,0) to[short, o-] (%g,0);' % x_start)
        lines.append(r'\draw (0,%g) to[short, o-] (%g,%g);' % (-H, x_start, -H))
        lines.append(r'\draw[<->] (-0.6,0) -- node[fill=white]{$Z(s)$} (-0.6,%g);' % -H)

        x = x_start
        for i, arm in enumerate(real.arms):
            last = (i == len(real.arms) - 1)
            if arm.kind == 'Z':
                lines.append(r'\draw (%g,0) to[%s, l=%s] (%g,0);' % (
                    x, CT_MAP[arm.comp], lbl(arm.comp, arm.val), x + 2.4
                ))
                x += 2.4
                if last:
                    # Final series arm drops straight down to return rail
                    lines.append(r'\draw (%g,0) -- (%g,%g);' % (x, x, -H))
                    lines.append(r'\node[circ] at (%g,0){}; \node[circ] at (%g,%g){};' % (x, x, -H))
            else:
                lines.append(r'\draw (%g,0) to[%s, l=%s] (%g,%g);' % (
                    x, CT_MAP[arm.comp], lbl(arm.comp, arm.val), x, -H
                ))
                lines.append(r'\node[circ] at (%g,0){}; \node[circ] at (%g,%g){};' % (x, x, -H))
                if not last:
                    lines.append(r'\draw (%g,0) -- (%g,0);' % (x, x + 1.2))
                    x += 1.2

        # Connect the return rail
        lines.append(r'\draw (%g,%g) -- (%g,%g);' % (x_start, -H, x, -H))

    elif isinstance(real, BruneNetlist):
        H = 3.5
        x = 0.8
        lines.append(r'\draw (0,0) to[short, o-] (%g,0);' % x)
        lines.append(r'\draw (0,%g) to[short, o-] (%g,%g);' % (-H, x, -H))
        lines.append(r'\draw[<->] (-0.6,0) -- node[fill=white]{$Z(s)$} (-0.6,%g);' % -H)

        for sec in real.sections:
            if sec.kind == 'R_min':
                lines.append(r'\draw (%g,0) to[R, l=%s] (%g,0);' % (
                    x, lbl('R', sec.r_val, custom_sub='min'), x + 2.2
                ))
                x += 2.2
            elif sec.kind == 'SeriesLC':
                for el in sec.elements:
                    if el.val > 0 and el.val < 1e20:
                        lines.append(r'\draw (%g,0) to[%s, l=%s] (%g,0);' % (
                            x, CT_MAP[el.kind], lbl(el.kind, el.val), x + 2.2
                        ))
                        x += 2.2
            elif sec.kind == 'ShuntLC':
                # Shunt branch
                lines.append(r'\node[circ] at (%g,0){}; \node[circ] at (%g,%g){};' % (x, x, -H))
                path = r'\draw (%g,0)' % x
                y = 0.0
                for el in sec.elements:
                    if el.val > 0 and el.val < 1e20:
                        y -= 1.6
                        path += r' to[%s, l=%s] (%g,%g)' % (CT_MAP[el.kind], lbl(el.kind, el.val), x, y)
                path += r' -- (%g,%g);' % (x, -H)
                lines.append(path)
                lines.append(r'\draw (%g,0) -- (%g,0);' % (x, x + 1.2))
                x += 1.2
            elif sec.kind == 'BruneT':
                # Brune T section with coupled inductors L1, L2, L3 and C2
                # Top rail: L1
                x_mid = x + 2.2
                x_right = x_mid + 2.2
                lines.append(r'\draw (%g,0) to[L, l=%s] (%g,0);' % (
                    x, lbl('L', sec.l1, custom_sub='1'), x_mid
                ))
                lines.append(r'\node[circ] at (%g,0){}; \node[circ] at (%g,%g){};' % (x_mid, x_mid, -H))
                # Shunt branch at x_mid: L2 and C2
                lines.append(
                    r'\draw (%g,0) to[L, l=%s] (%g,%g) to[C, l=%s] (%g,%g);' % (
                        x_mid, lbl('L', sec.l2, custom_sub='2'),
                        x_mid, -1.8,
                        lbl('C', sec.c2, custom_sub='2'),
                        x_mid, -H
                    )
                )
                # Series L3
                lines.append(r'\draw (%g,0) to[L, l=%s] (%g,0);' % (
                    x_mid, lbl('L', sec.l3, custom_sub='3'), x_right
                ))
                # Coupling annotation
                lines.append(r'\draw[<->] (%g,0.7) to[bend left=25] node[above]{$k=1$} (%g,0.7);' % (
                    x + 0.8, x_right - 0.4
                ))
                x = x_right

        # Termination resistor if any
        if real.termination_r > EPS:
            lines.append(r'\node[circ] at (%g,0){}; \node[circ] at (%g,%g){};' % (x, x, -H))
            lines.append(r'\draw (%g,0) to[R, l=%s] (%g,%g);' % (
                x, lbl('R', real.termination_r, custom_sub='term'), x, -H
            ))
        else:
            lines.append(r'\draw (%g,0) -- (%g,%g);' % (x, x, -H))

        lines.append(r'\draw (0.8,%g) -- (%g,%g);' % (-H, x, -H))

    return '\n  '.join(lines)


def tex_doc(real: Realization, title: str, symbolic: bool = False, denorm: bool = False) -> str:
    """Generate a compilable standalone LaTeX document containing the circuitikz schematic."""
    body = tex_body(real, symbolic=symbolic, denorm=denorm)
    return (
        r"\documentclass[border=10pt]{standalone}" "\n"
        r"\usepackage{amsmath}" "\n"
        r"\usepackage{circuitikz}" "\n"
        r"\begin{document}" "\n"
        f"% {title}\n"
        r"\begin{circuitikz}[american, scale=1, transform shape]" "\n"
        f"  {body}\n"
        r"\end{circuitikz}" "\n"
        r"\end{document}" "\n"
    )


def to_spice(real: Realization, title: str = "Synthesized One-Port Network") -> str:
    """Export the synthesized network to a SPICE netlist (.cir)."""
    lines = [f"* {title}", "* Ports: Node 1 (in+), Node 0 (GND)", ""]
    node_counter = 1
    el_idx = {'R': 0, 'L': 0, 'C': 0}

    def next_node():
        nonlocal node_counter
        node_counter += 1
        return node_counter

    if isinstance(real, FosterI):
        curr_node = 1
        for block in real.blocks:
            next_n = next_node()
            if block.tag == 'S':
                el = block.elements[0]
                el_idx[el.kind] += 1
                lines.append(f"{el.kind}{el_idx[el.kind]} {curr_node} {next_n} {el.val:.6g}")
            else:
                for el in block.elements:
                    el_idx[el.kind] += 1
                    lines.append(f"{el.kind}{el_idx[el.kind]} {curr_node} {next_n} {el.val:.6g}")
            curr_node = next_n
        lines.append(f"R_port_out {curr_node} 0 1u")

    elif isinstance(real, FosterII):
        for br in real.branches:
            curr_n = 1
            for i, el in enumerate(br.elements):
                el_idx[el.kind] += 1
                last = (i == len(br.elements) - 1)
                next_n = 0 if last else next_node()
                lines.append(f"{el.kind}{el_idx[el.kind]} {curr_n} {next_n} {el.val:.6g}")
                curr_n = next_n

    elif isinstance(real, Ladder):
        curr_rail = 1
        for i, arm in enumerate(real.arms):
            el_idx[arm.comp] += 1
            last = (i == len(real.arms) - 1)
            if arm.kind == 'Z':
                next_rail = 0 if last else next_node()
                lines.append(f"{arm.comp}{el_idx[arm.comp]} {curr_rail} {next_rail} {arm.val:.6g}")
                curr_rail = next_rail
            else:
                lines.append(f"{arm.comp}{el_idx[arm.comp]} {curr_rail} 0 {arm.val:.6g}")

    elif isinstance(real, BruneNetlist):
        curr_rail = 1
        for sec in real.sections:
            if sec.kind == 'R_min':
                next_rail = next_node()
                el_idx['R'] += 1
                lines.append(f"Rmin {curr_rail} {next_rail} {sec.r_val:.6g}")
                curr_rail = next_rail
            elif sec.kind == 'BruneT':
                n_mid = next_node()
                n_out = next_node()
                lines.append(f"L1 {curr_rail} {n_mid} {sec.l1:.6g}")
                lines.append(f"L3 {n_mid} {n_out} {sec.l3:.6g}")
                n_shunt = next_node()
                lines.append(f"L2 {n_mid} {n_shunt} {sec.l2:.6g}")
                lines.append(f"C2 {n_shunt} 0 {sec.c2:.6g}")
                curr_rail = n_out
        if real.termination_r > 0:
            lines.append(f"Rterm {curr_rail} 0 {real.termination_r:.6g}")

    lines.extend([
        "",
        "* AC Analysis Test Excitation",
        "Vin 1 0 AC 1.0",
        ".ac dec 20 1 100k",
        ".end"
    ])
    return '\n'.join(lines)
