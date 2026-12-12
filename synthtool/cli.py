"""
synthtool.cli - Command-line interface and orchestration pipeline.
"""

import argparse
import os
import shutil
import subprocess
import sys
from typing import List, Optional
import sympy as sp

from .inputs import parse_tf, normalise, ocr_image
from .analysis import pr_check, decompose, classify, Unrealizable
from .verify import ALL_FORMS, feasible_forms, realise, verify
from .texout import tex_doc, to_spice
from .netlist import Realization, Ladder, FosterI, FosterII, BruneNetlist


def describe_network(real: Realization) -> List[str]:
    """Return formatted textual summary of network elements."""
    rows: List[str] = []
    if isinstance(real, FosterI):
        for block in real.blocks:
            tag_name = 'series  ' if block.tag == 'S' else 'parallel'
            els_str = ', '.join(f"{el.kind}={el.val:.6g}" for el in block.elements)
            rows.append(f"{tag_name}  {els_str}")
    elif isinstance(real, FosterII):
        for br in real.branches:
            els_str = ' + '.join(f"{el.kind}={el.val:.6g}" for el in br.elements)
            rows.append(f"branch    {els_str} (series)")
    elif isinstance(real, Ladder):
        for arm in real.arms:
            arm_type = 'series  ' if arm.kind == 'Z' else 'shunt   '
            rows.append(f"{arm_type}  {arm.comp}={arm.val:.6g}")
    elif isinstance(real, BruneNetlist):
        for sec in real.sections:
            if sec.kind == 'R_min':
                rows.append(f"series    R_min={sec.r_val:.6g}")
            elif sec.kind == 'SeriesLC':
                els_str = ', '.join(f"{el.kind}={el.val:.6g}" for el in sec.elements if el.val > 0 and el.val < 1e20)
                rows.append(f"series    {els_str}")
            elif sec.kind == 'ShuntLC':
                els_str = ', '.join(f"{el.kind}={el.val:.6g}" for el in sec.elements if el.val > 0 and el.val < 1e20)
                rows.append(f"shunt     {els_str}")
            elif sec.kind == 'BruneT':
                rows.append(f"Brune T   L1={sec.l1:.6g}, L2={sec.l2:.6g}, L3={sec.l3:.6g}, C2={sec.c2:.6g} (coupled k=1)")
        if real.termination_r > 0:
            rows.append(f"term R    R={real.termination_r:.6g}")
    return rows


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="synthtool",
        description="Deterministic one-port passive network synthesis from a driving-point function.",
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument('--tf', help='Driving-point function string, e.g. "(s^2+1)(s^2+9)/(s(s^2+4))"')
    ap.add_argument('--image', help='Image of function for OCR extraction')
    ap.add_argument('--type', choices=['Z', 'Y'], default='Z', help='Specify whether input is Z(s) or Y(s)')
    ap.add_argument('--form', choices=list(ALL_FORMS.keys()), help='Synthesis form (skips interactive selection)')
    ap.add_argument('--out', default='circuit.tex', help='Output LaTeX file path (default: circuit.tex)')
    ap.add_argument('--spice', help='Optional output SPICE netlist path (.cir)')
    ap.add_argument('--compile', action='store_true', help='Compile LaTeX to PDF using pdflatex')
    ap.add_argument('--symbolic', action='store_true', help='Use symbolic labels (e.g. L_1, C_1) without values')
    ap.add_argument('--zscale', type=float, default=1.0, help='Impedance scaling factor (e.g. 1000 for 1k ohm)')
    ap.add_argument('--wscale', type=float, default=1.0, help='Frequency scaling factor (e.g. 2*pi*1e6 for 1MHz)')
    ap.add_argument('--ocr-only', action='store_true', help='Run OCR on --image, print extracted text, and exit')
    ap.add_argument('--no-brune', action='store_true', help='Disable Brune synthesis (exit 4 on general RLC)')
    return ap


def main(args: Optional[List[str]] = None) -> int:
    parser = build_parser()
    a = parser.parse_args(args)

    # -------------------------------------------------------------
    # Step 1: Input ingestion / OCR
    # -------------------------------------------------------------
    raw_text = ""
    if a.image:
        try:
            raw_text = ocr_image(a.image)
        except RuntimeError as err:
            sys.stderr.write(f"OCR Error: {err}\n")
            return 2

        if a.ocr_only:
            print(raw_text)
            return 0

        print(f"OCR read: {raw_text}")
        try:
            fix = input("Press Enter to accept, or type the corrected function: ").strip()
            raw_text = fix or raw_text
        except (EOFError, KeyboardInterrupt):
            pass
    elif a.tf:
        raw_text = a.tf
    else:
        try:
            raw_text = input("Driving-point function in s (e.g. (s+1)(s+3)/(s(s+2))): ").strip()
        except (EOFError, KeyboardInterrupt):
            sys.stderr.write("\nNo input provided.\n")
            return 2

    if not raw_text:
        sys.stderr.write("Error: Empty input expression.\n")
        return 2

    try:
        Z = parse_tf(raw_text, network_type=a.type)
    except Exception as err:
        sys.stderr.write(f"Input Error: {err}\n")
        return 2

    print(f"Z(s) = {sp.factor(Z)}")

    # -------------------------------------------------------------
    # Step 2: Positive-Real verification and classification
    # -------------------------------------------------------------
    violations = pr_check(Z)
    if violations:
        sys.stderr.write("NOT positive-real, not realizable as a passive one-port:\n")
        for v in violations:
            sys.stderr.write(f"  - {v}\n")
        return 3

    try:
        decomp = decompose(Z)
        net_class = classify(decomp)
    except Unrealizable as err:
        sys.stderr.write(f"Positive-real, but unrealizable in standard architectures: {err}\n")
        return 4

    class_names = {'LC': 'LC', 'A': 'RC', 'B': 'RL', 'RLC': 'RLC (General PR)'}
    print(f"Valid (positive-real). Class: {class_names.get(net_class, 'Unknown')}")

    if net_class == 'RLC' and a.no_brune:
        sys.stderr.write("General RLC function: Brune synthesis disabled via --no-brune.\n")
        return 4

    # -------------------------------------------------------------
    # Step 3: Feasible forms and element computation
    # -------------------------------------------------------------
    include_brune = not a.no_brune
    ok_forms, why_unavail = feasible_forms(Z, include_brune=include_brune)

    if not ok_forms:
        sys.stderr.write("No supported form could realize this network:\n")
        for f, reason in why_unavail.items():
            sys.stderr.write(f"  - {f}: {reason}\n")
        return 4

    print("Available realization forms:")
    for k in ALL_FORMS:
        if k in ok_forms:
            print(f"  * {k:<9} {ALL_FORMS[k]}")
        elif k in why_unavail:
            print(f"    {k:<9} {ALL_FORMS[k]} [unavailable: {why_unavail[k]}]")

    chosen_form = a.form
    if not chosen_form:
        if len(ok_forms) == 1:
            chosen_form = list(ok_forms.keys())[0]
            print(f"Automatically selected only viable form: {chosen_form}")
        else:
            prompt_str = f"Choose form ({'/'.join(ok_forms.keys())}): "
            while chosen_form not in ok_forms:
                try:
                    chosen_form = input(prompt_str).strip()
                except (EOFError, KeyboardInterrupt):
                    sys.stderr.write("\nForm selection cancelled.\n")
                    return 2

    realization = ok_forms[chosen_form]

    # Handle scaling
    is_denorm = (a.zscale != 1.0 or a.wscale != 1.0)
    if is_denorm:
        realization = realization.denormalize(a.zscale, a.wscale)
        print(f"\nElement values (Denormalized: zscale={a.zscale:g}, wscale={a.wscale:g}):")
    else:
        print("\nElement values (Normalised: ohm, henry, farad):")

    for row in describe_network(realization):
        print(f"  {row}")

    # -------------------------------------------------------------
    # Step 4: Emit Schematics and SPICE
    # -------------------------------------------------------------
    title_comment = f"{raw_text} [{chosen_form}]"
    tex_content = tex_doc(realization, title_comment, symbolic=a.symbolic, denorm=is_denorm)

    try:
        with open(a.out, 'w', encoding='utf-8') as f:
            f.write(tex_content)
        print(f"\nWrote LaTeX schematic to {a.out}")
    except OSError as err:
        sys.stderr.write(f"Failed to write output file '{a.out}': {err}\n")
        return 2

    if a.spice:
        try:
            spice_content = to_spice(realization, title=title_comment)
            with open(a.spice, 'w', encoding='utf-8') as f:
                f.write(spice_content)
            print(f"Wrote SPICE netlist to {a.spice}")
        except OSError as err:
            sys.stderr.write(f"Failed to write SPICE file '{a.spice}': {err}\n")

    # -------------------------------------------------------------
    # Step 5: Compilation
    # -------------------------------------------------------------
    if a.compile:
        pdflatex_bin = shutil.which('pdflatex')
        if not pdflatex_bin:
            sys.stderr.write("Compilation Error: 'pdflatex' executable not found on PATH.\n")
            return 5

        out_dir = os.path.dirname(os.path.abspath(a.out)) or '.'
        cmd = [pdflatex_bin, '-interaction=nonstopmode', '-halt-on-error', os.path.basename(a.out)]
        proc = subprocess.run(cmd, cwd=out_dir, capture_output=True, text=True)
        if proc.returncode != 0:
            sys.stderr.write(f"LaTeX compilation failed with exit code {proc.returncode}:\n")
            log_lines = proc.stdout.splitlines()[-25:]
            sys.stderr.write('\n'.join(log_lines) + '\n')
            return 5
        pdf_out = a.out.rsplit('.', 1)[0] + '.pdf'
        print(f"Compiled {pdf_out}")

    return 0


if __name__ == '__main__':
    sys.exit(main())
