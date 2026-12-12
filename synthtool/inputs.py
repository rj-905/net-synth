"""
synthtool.inputs - Input normalization, robust SymPy parsing, and OCR processing.
"""

import sys
from typing import Optional
import sympy as sp
from sympy.parsing.sympy_parser import (
    parse_expr,
    standard_transformations,
    implicit_multiplication_application,
    convert_xor
)

s = sp.symbols('s')


def normalise(txt: str) -> str:
    """Normalize input equation string removing typographic variations."""
    if not txt:
        return ""
    replacements = [
        ('−', '-'), ('–', '-'), ('—', '-'),
        ('×', '*'), ('·', '*'), ('*', '*'),
        ('{', '('), ('}', ')'), ('[', '('), (']', ')'),
        ('S', 's'), ('\n', ' '), ('\t', ' '), ('\r', ' ')
    ]
    for a, b in replacements:
        txt = txt.replace(a, b)
    # Remove TeX fraction formatting if present: \frac{a}{b} -> (a)/(b)
    while r'\frac' in txt:
        idx = txt.find(r'\frac')
        # Simple heuristic for \frac{num}{den}
        rest = txt[idx + 5:].strip()
        if rest.startswith('('):
            # Already replaced braces
            txt = txt[:idx] + rest
        else:
            break
    # Collapse multiple spaces
    txt = ' '.join(txt.split())
    return txt.strip()


def parse_tf(txt: str, network_type: str = 'Z') -> sp.Expr:
    """Parse a transfer function or driving-point impedance/admittance into SymPy Rational.
    
    Parameters
    ----------
    txt : str
        Input expression string.
    network_type : str, optional
        'Z' for impedance, 'Y' for admittance. If 'Y', returns Z = 1/Y.
    
    Returns
    -------
    sp.Expr
        Coprime simplified rational expression Z(s).
    """
    clean = normalise(txt)
    if not clean:
        raise ValueError("Empty driving-point function expression")

    tr = standard_transformations + (implicit_multiplication_application, convert_xor)
    try:
        e = parse_expr(clean, local_dict={'s': s}, transformations=tr)
    except Exception as err:
        raise ValueError(f"Failed to parse expression '{txt}': {err}")

    # Convert floats to exact rationals and cancel common factors
    e = sp.cancel(sp.nsimplify(sp.together(e), rational=True))

    if not e.free_symbols <= {s}:
        raise ValueError(f"Only the complex frequency variable 's' is allowed, got symbols: {e.free_symbols}")

    if e.is_zero:
        raise ValueError("Driving-point function cannot be identically zero")

    if network_type.upper() == 'Y':
        e = sp.cancel(1 / e)
    elif network_type.upper() != 'Z':
        raise ValueError(f"network_type must be 'Z' or 'Y', got '{network_type}'")

    return e


def ocr_image(path: str, preprocess: bool = True) -> str:
    """Perform OCR on an image file containing a driving-point function.
    
    Parameters
    ----------
    path : str
        Path to image file.
    preprocess : bool
        Whether to convert to grayscale and apply contrast/binarization.
    
    Returns
    -------
    str
        Extracted raw text.
    """
    try:
        from PIL import Image, ImageOps
        import pytesseract
    except ImportError as err:
        raise RuntimeError(
            "OCR dependencies missing. Please install with: pip install pytesseract pillow\n"
            "Also ensure the tesseract-ocr executable is installed on your system."
        ) from err

    try:
        img = Image.open(path)
        if preprocess:
            # Convert to grayscale
            img = img.convert('L')
            # Autocontrast to maximize dynamic range
            img = ImageOps.autocontrast(img)
            # Threshold to clean noise (binarize)
            threshold = 180
            img = img.point(lambda p: 255 if p > threshold else 0)
        
        text = pytesseract.image_to_string(img, config='--psm 6')
        return text.strip()
    except pytesseract.TesseractNotFoundError:
        raise RuntimeError(
            "Tesseract OCR executable not found on PATH. Please install Tesseract-OCR "
            "or specify its path in pytesseract.pytesseract.tesseract_cmd."
        )
    except Exception as err:
        raise RuntimeError(f"OCR processing failed for '{path}': {err}")
