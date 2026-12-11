"""Renderer-neutral monosaccharide identity normalization.

Glypy and pyDrawGlycan use different names for several equivalent residues.
Glypy also appends derivatization suffixes such as ``^Me`` to serialized
residue names.  Drawing overlays compare topology, not derivatization state,
so both sides must use the same stable identity vocabulary.
"""

from __future__ import annotations

import re


_GLYPY_DERIVATIZATION_RE = re.compile(
    r"\^(?:Me|Ethyl|Ac)(?=$|[^A-Za-z])",
    flags=re.IGNORECASE,
)


def normalize_residue_identity(value: object) -> str:
    """Return a renderer-neutral identity for one monosaccharide name.

    The normalization removes only supported glypy derivatization
    suffixes. It then reconciles glypy serializer names, canonical IUPAC names,
    and pyDrawGlycan's generic residue labels. The returned value is intended
    for topology/path comparisons and must not be used to calculate chemical
    composition.

    Args:
        value: Residue name emitted by glypy or pyDrawGlycan.

    Returns:
        A lowercase canonical identity suitable for drawing-path comparison.
    """
    undecorated = _GLYPY_DERIVATIZATION_RE.sub("", str(value))
    text = re.sub(r"[^a-z0-9]", "", undecorated.lower())

    # pyDrawGlycan keeps dUA as an Assigned residue named ``dUA``. Glypy
    # serializes the equivalent C4-unsaturated glucuronate as
    # ``4-en,a-Glc``. Treat both spellings as the same topology identity while
    # leaving composition calculations to glypy.
    if text == "dua" or (
        "4en" in text and any(name in text for name in ("glca", "aglc"))
    ):
        return "dua"

    if any(name in text for name in ("neu5ngc", "neu5gc", "neugc")):
        return "neu5gc"
    if any(name in text for name in ("neu5nac", "neu5ac", "neuac", "nana")):
        return "neu5ac"

    for stem in ("glc", "gal", "man"):
        if stem in text and "nac" in text:
            return f"{stem}nac"
    if "hex" in text and "nac" in text:
        return "hexnac"

    # Specific uronic acids must precede generic Glc/Ido/Hex handling.
    if any(name in text for name in ("glca", "aglc", "glucuronicacid", "glcuronicacid")):
        return "glca"
    if any(name in text for name in ("idoa", "aido", "iduronicacid")):
        return "idoa"
    if any(name in text for name in ("ahex", "hexa", "hexuronate", "hexuronicacid")):
        return "hexa"

    if "deoxyhexose" in text or text.startswith("dhex"):
        return "dhex"
    if "fuc" in text:
        return "fuc"
    if "xyl" in text:
        return "xyl"

    for stem in ("glc", "gal", "man"):
        if stem in text:
            return stem
    if text in {"hex", "hexose"}:
        return "hex"
    return text
