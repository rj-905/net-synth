"""
synthtool - Deterministic one-port passive network synthesis from a driving-point function.
"""

from .inputs import parse_tf, normalise, ocr_image
from .analysis import pr_check, decompose, classify, Unrealizable
from .netlist import Element, Ladder, LadderArm, FosterI, FosterIBlock, FosterII, FosterIIBranch, BruneNetlist, BruneSection
from .forms.foster import foster
from .forms.cauer import cauer
from .forms.brune import brune_synthesize
from .verify import realise, feasible_forms, verify, ALL_FORMS
from .texout import tex_body, tex_doc, to_spice
from .cli import main

__version__ = "1.0.0"

__all__ = [
    'parse_tf',
    'normalise',
    'ocr_image',
    'pr_check',
    'decompose',
    'classify',
    'Unrealizable',
    'Element',
    'Ladder',
    'LadderArm',
    'FosterI',
    'FosterIBlock',
    'FosterII',
    'FosterIIBranch',
    'BruneNetlist',
    'BruneSection',
    'foster',
    'cauer',
    'brune_synthesize',
    'realise',
    'feasible_forms',
    'verify',
    'ALL_FORMS',
    'tex_body',
    'tex_doc',
    'to_spice',
    'main',
]
