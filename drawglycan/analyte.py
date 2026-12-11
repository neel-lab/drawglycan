"""Classify glycan and glycopeptide drawing inputs.

The drawing CLI and GUI use this module to select the appropriate renderer
before importing any graphical toolkit. Detection examines the text outside
glycan branches and parenthesized annotations; it does not parse or validate
the complete extended-IUPAC structure.
"""

from __future__ import annotations

from typing import Literal


AnalyteType = Literal["glycan", "glycopeptide"]
"""Supported analyte classifications returned by :func:`detect_analyte_type`."""

_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")


def _remove_balanced_blocks(text: str, opener: str, closer: str) -> str:
    """Return characters outside nested delimiter blocks.

    Args:
        text: Source text containing zero or more delimited blocks.
        opener: Single character that begins a block.
        closer: Single character that ends a block.

    Returns:
        Source characters encountered while the nesting depth is zero, with
        delimiters and block contents removed.
    """
    output: list[str] = []
    depth = 0
    for char in text:
        if char == opener:
            depth += 1
            continue
        if char == closer and depth > 0:
            depth -= 1
            continue
        if depth == 0:
            output.append(char)
    return "".join(output)


def detect_analyte_type(structure: str) -> AnalyteType:
    """Infer whether a drawing input is a glycan or glycopeptide.

    Glycopeptides contain an uppercase amino-acid sequence outside their
    square-bracketed glycans. Glycan branch notation also uses square
    brackets, so the brackets themselves are not sufficient for detection.

    Args:
        structure: Extended IUPAC-condensed drawing input.

    Returns:
        ``"glycopeptide"`` when the top-level text is an uppercase amino-acid
        sequence; otherwise, ``"glycan"``.

    Examples:
        Detect a standalone glycan::

            >>> detect_analyte_type("Gal(b1-4)GlcNAc")
            'glycan'

        Detect a peptide bearing a bracketed glycan::

            >>> detect_analyte_type("PEPTS[Gal(b1-3)GalNAc]IDEK")
            'glycopeptide'

    Note:
        Detection is intentionally conservative. Inputs without a valid
        uppercase amino-acid sequence outside glycan branches are classified
        as glycans and are left to the glycan parser for validation.
    """
    outside_glycans = _remove_balanced_blocks(structure, "[", "]")
    outside_annotations = _remove_balanced_blocks(outside_glycans, "(", ")")
    letters = "".join(char for char in outside_annotations if char.isalpha())
    if letters and letters.isupper() and all(
        char in _AMINO_ACIDS for char in letters
    ):
        return "glycopeptide"
    return "glycan"
