"""
tests/test_golden.py - Golden numerical tests and byte-identical LaTeX fixture validation.
"""

import os
from pathlib import Path
import pytest
import sympy as sp

from synthtool.inputs import parse_tf
from synthtool.verify import realise, verify
from synthtool.texout import tex_doc
from synthtool.netlist import Ladder, FosterI, FosterII

GOLDEN_DIR = Path(__file__).parent / "golden"


def test_lc_golden_elements():
    """Verify LC function (s^2+1)(s^2+9)/(s(s^2+4)) across all 4 classical forms."""
    Z = parse_tf("(s^2+1)(s^2+9)/(s(s^2+4))")

    # 1. Cauer I
    c1 = realise(Z, 'cauer1')
    assert isinstance(c1, Ladder)
    assert verify(Z, c1)
    # Expected: series L=1; shunt C=1/6; series L=12/5; shunt C=5/18
    assert [a.comp for a in c1.arms] == ['L', 'C', 'L', 'C']
    assert [a.kind for a in c1.arms] == ['Z', 'Y', 'Z', 'Y']
    assert pytest.approx(c1.arms[0].val, rel=1e-5) == 1.0
    assert pytest.approx(c1.arms[1].val, rel=1e-5) == 1.0 / 6.0
    assert pytest.approx(c1.arms[2].val, rel=1e-5) == 2.4
    assert pytest.approx(c1.arms[3].val, rel=1e-5) == 5.0 / 18.0

    # 2. Cauer II
    c2 = realise(Z, 'cauer2')
    assert isinstance(c2, Ladder)
    assert verify(Z, c2)
    # Expected: series C=4/9; shunt L=31/16; series C~0.062435; shunt L=31/15
    assert [a.comp for a in c2.arms] == ['C', 'L', 'C', 'L']
    assert pytest.approx(c2.arms[0].val, rel=1e-5) == 4.0 / 9.0
    assert pytest.approx(c2.arms[1].val, rel=1e-5) == 31.0 / 16.0
    assert pytest.approx(c2.arms[2].val, rel=1e-5) == 60.0 / 961.0
    assert pytest.approx(c2.arms[3].val, rel=1e-5) == 31.0 / 15.0

    # 3. Foster I
    f1 = realise(Z, 'foster1')
    assert isinstance(f1, FosterI)
    assert verify(Z, f1)
    # Expected: series L=1; series C=4/9; parallel L=15/16, C=4/15
    assert f1.blocks[0].tag == 'S' and f1.blocks[0].elements[0].kind == 'L'
    assert pytest.approx(f1.blocks[0].elements[0].val, rel=1e-5) == 1.0
    assert f1.blocks[1].tag == 'S' and f1.blocks[1].elements[0].kind == 'C'
    assert pytest.approx(f1.blocks[1].elements[0].val, rel=1e-5) == 4.0 / 9.0
    assert f1.blocks[2].tag == 'P'
    p_els = {el.kind: el.val for el in f1.blocks[2].elements}
    assert pytest.approx(p_els['L'], rel=1e-5) == 15.0 / 16.0
    assert pytest.approx(p_els['C'], rel=1e-5) == 4.0 / 15.0

    # 4. Foster II
    f2 = realise(Z, 'foster2')
    assert isinstance(f2, FosterII)
    assert verify(Z, f2)
    # Expected: branch L=8/3 + C=3/8; branch L=8/5 + C~0.0694444 (5/72)
    assert len(f2.branches) == 2
    br1 = {el.kind: el.val for el in f2.branches[0].elements}
    assert pytest.approx(br1['L'], rel=1e-5) == 8.0 / 3.0
    assert pytest.approx(br1['C'], rel=1e-5) == 3.0 / 8.0
    br2 = {el.kind: el.val for el in f2.branches[1].elements}
    assert pytest.approx(br2['L'], rel=1e-5) == 8.0 / 5.0
    assert pytest.approx(br2['C'], rel=1e-5) == 5.0 / 72.0


def test_rc_golden_elements():
    """Verify RC function (s+1)(s+3)/(s(s+2))."""
    Z = parse_tf("(s+1)(s+3)/(s(s+2))")

    # Cauer I
    # Expected: series R=1; shunt C=1/2; series R=4; shunt C=1/6
    c1 = realise(Z, 'cauer1')
    assert verify(Z, c1)
    assert [a.comp for a in c1.arms] == ['R', 'C', 'R', 'C']
    assert pytest.approx(c1.arms[0].val, rel=1e-5) == 1.0
    assert pytest.approx(c1.arms[1].val, rel=1e-5) == 0.5
    assert pytest.approx(c1.arms[2].val, rel=1e-5) == 4.0
    assert pytest.approx(c1.arms[3].val, rel=1e-5) == 1.0 / 6.0

    # Foster II
    # Expected: branch R=2 + C=1/2; branch R=2 + C=1/6
    f2 = realise(Z, 'foster2')
    assert verify(Z, f2)
    assert len(f2.branches) == 2
    for br in f2.branches:
        b_dict = {el.kind: el.val for el in br.elements}
        assert pytest.approx(b_dict['R'], rel=1e-5) == 2.0
    c_vals = sorted(el.val for br in f2.branches for el in br.elements if el.kind == 'C')
    assert pytest.approx(c_vals[0], rel=1e-5) == 1.0 / 6.0
    assert pytest.approx(c_vals[1], rel=1e-5) == 0.5


def test_rl_golden_elements():
    """Verify RL function (s+2)/(s+3)."""
    Z = parse_tf("(s+2)/(s+3)")

    # Foster I: series R=2/3; parallel R=1/3, L=1/9
    f1 = realise(Z, 'foster1')
    assert verify(Z, f1)
    assert f1.blocks[0].tag == 'S' and f1.blocks[0].elements[0].kind == 'R'
    assert pytest.approx(f1.blocks[0].elements[0].val, rel=1e-5) == 2.0 / 3.0
    p_els = {el.kind: el.val for el in f1.blocks[1].elements}
    assert pytest.approx(p_els['R'], rel=1e-5) == 1.0 / 3.0
    assert pytest.approx(p_els['L'], rel=1e-5) == 1.0 / 9.0

    # Cauer II: series R=2/3; shunt L=1/9; series R=1/3
    c2 = realise(Z, 'cauer2')
    assert verify(Z, c2)
    assert [a.comp for a in c2.arms] == ['R', 'L', 'R']
    assert [a.kind for a in c2.arms] == ['Z', 'Y', 'Z']
    assert pytest.approx(c2.arms[0].val, rel=1e-5) == 2.0 / 3.0
    assert pytest.approx(c2.arms[1].val, rel=1e-5) == 1.0 / 9.0
    assert pytest.approx(c2.arms[2].val, rel=1e-5) == 1.0 / 3.0

    # Cauer I: shunt R=1; series L=1; shunt R=2 (needs shunt-first start)
    c1 = realise(Z, 'cauer1')
    assert verify(Z, c1)
    assert [a.comp for a in c1.arms] == ['R', 'L', 'R']
    assert [a.kind for a in c1.arms] == ['Y', 'Z', 'Y']
    assert pytest.approx(c1.arms[0].val, rel=1e-5) == 1.0
    assert pytest.approx(c1.arms[1].val, rel=1e-5) == 1.0
    assert pytest.approx(c1.arms[2].val, rel=1e-5) == 2.0


@pytest.mark.parametrize("tf_str,form,fixture_name", [
    ("(s^2+1)(s^2+9)/(s(s^2+4))", "cauer1", "lc_cauer1.tex"),
    ("(s^2+1)(s^2+9)/(s(s^2+4))", "cauer2", "lc_cauer2.tex"),
    ("(s^2+1)(s^2+9)/(s(s^2+4))", "foster1", "lc_foster1.tex"),
    ("(s^2+1)(s^2+9)/(s(s^2+4))", "foster2", "lc_foster2.tex"),
    ("(s+1)(s+3)/(s(s+2))", "cauer1", "rc_cauer1.tex"),
    ("(s+1)(s+3)/(s(s+2))", "foster2", "rc_foster2.tex"),
    ("(s+2)/(s+3)", "foster1", "rl_foster1.tex"),
    ("(s+2)/(s+3)", "cauer2", "rl_cauer2.tex"),
    ("(s+2)/(s+3)", "cauer1", "rl_cauer1.tex"),
])
def test_byte_identical_tex(tf_str, form, fixture_name):
    """Ensure that freshly generated LaTeX matches golden files byte-for-byte."""
    Z = parse_tf(tf_str)
    real = realise(Z, form)
    generated = tex_doc(real, f"{tf_str} [{form}]")

    fixture_path = GOLDEN_DIR / fixture_name
    assert fixture_path.exists(), f"Missing golden fixture {fixture_name}"

    golden_content = fixture_path.read_text(encoding='utf-8')
    # Compare with normalized newlines
    assert generated.replace('\r\n', '\n') == golden_content.replace('\r\n', '\n')
