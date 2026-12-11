"""Identify and deduplicate equivalent IUPAC-condensed glycan trees."""

from __future__ import annotations

from collections.abc import Hashable, Iterable

from .parse_IUPAC import GlycanNode, GlycanTree, parse_glycan


_REDUCING_END_SUFFIXES = ("(?-?)", "(a?-?)", "(b?-?)", "-ol")


def _strip_reducing_end_suffix(value: str) -> str:
    """Remove a supported terminal reducing-end suffix."""
    for suffix in _REDUCING_END_SUFFIXES:
        if value.endswith(suffix):
            return value[: -len(suffix)]
    return value


def _reducing_end_marker(value: str) -> str:
    """Return the supported terminal reducing-end suffix, if present."""
    for suffix in _REDUCING_END_SUFFIXES:
        if value.endswith(suffix):
            return suffix
    return ""


def _residue_key(node: GlycanNode) -> tuple[Hashable, ...]:
    """Return the chemically relevant identity stored on one parsed node."""
    mono = node.mono
    residue = mono.name if mono.base == "Assigned" else mono.base
    substituents = tuple(
        sorted(substituent.text for substituent in mono.substituents)
    )
    return residue, substituents, mono.char_label or ""


def _node_key(node: GlycanNode) -> tuple[Hashable, ...]:
    """Return a branch-order-independent recursive key for one subtree."""
    children = tuple(
        sorted(
            (
                (
                    child.bond.code if child.bond is not None else "",
                    (
                        child.bond.ptype_donor_position
                        if child.bond is not None
                        else ""
                    )
                    or "",
                ),
                _node_key(child),
            )
            for child in node.children
        )
    )
    return _residue_key(node), children


def _tree_key(tree: GlycanTree, *, reducing_end_marker: str) -> tuple[Hashable, ...]:
    """Return a recursive identity key for a concrete parsed glycan tree."""
    if tree.root is None:
        raise ValueError("the glycan parser did not produce a root residue")
    if tree.variables:
        raise ValueError("ambiguous variable residues cannot be compared safely")
    root_bond = tree.root.bond
    root_linkage = (
        root_bond.code if root_bond is not None else "",
        (root_bond.ptype_donor_position if root_bond is not None else "") or "",
    )
    return (
        "tree",
        reducing_end_marker,
        tree.end_label or "",
        root_linkage,
        _node_key(tree.root),
    )


def _glycan_identity_key(
    iupac: str,
    *,
    ignore_reducing_end: bool = False,
) -> tuple[Hashable, ...]:
    """Return a stable structural key, with exact-text fallback."""
    text = iupac.strip()
    marker = "" if ignore_reducing_end else _reducing_end_marker(text)
    comparison_text = (
        _strip_reducing_end_suffix(text) if ignore_reducing_end else text
    )
    try:
        tree = parse_glycan(comparison_text).glycan
        return _tree_key(tree, reducing_end_marker=marker)
    except Exception:
        return "text", comparison_text


def deduplicate_glycans(
    glycans: Iterable[str],
    *,
    ignore_reducing_end: bool = False,
) -> list[str]:
    """Return the first representative of each unique glycan tree.

    Glycans are parsed into reducing-end-rooted trees. Each tree is encoded
    recursively using residue identities, substituents, linkages, and sorted
    child signatures, so IUPAC branch serialization order does not affect
    identity. Input order is preserved, and the first IUPAC string for each
    unique tree is returned unchanged.

    Args:
        glycans: IUPAC-condensed glycan strings to deduplicate.
        ignore_reducing_end: Whether supported terminal free, anomer-marked,
            open-ring, and alditol suffixes should be treated as equivalent.
            Defaults to ``False`` so chemically different reducing ends remain
            distinct.

    Returns:
        Unique glycan strings in first-occurrence order.

    Raises:
        TypeError: If ``glycans`` is a single string or contains a non-string
            value.

    Notes:
        If a value cannot be represented safely as a concrete glycan tree, it
        is deduplicated by exact stripped text instead of being discarded.
    """
    if isinstance(glycans, (str, bytes)):
        raise TypeError("glycans must be an iterable of IUPAC strings")

    unique: list[str] = []
    seen: set[tuple[Hashable, ...]] = set()
    for glycan in glycans:
        if not isinstance(glycan, str):
            raise TypeError("every glycan must be an IUPAC string")
        key = _glycan_identity_key(
            glycan,
            ignore_reducing_end=ignore_reducing_end,
        )
        if key not in seen:
            seen.add(key)
            unique.append(glycan)
    return unique
