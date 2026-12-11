"""Map stored glycan fragment paths onto parsed drawing trees."""

from __future__ import annotations

import re
from typing import Any, Mapping

try:
    from .residue_identity import normalize_residue_identity
except ImportError:
    from residue_identity import normalize_residue_identity


def _draw_child_position(child: Any) -> int:
    """Return the acceptor position encoded on a pyDrawGlycan child bond."""
    code = getattr(getattr(child, "bond", None), "code", "") or ""
    numbers = re.findall(r"\d+", str(code))
    return int(numbers[-1]) if numbers else -1


def _draw_residue_name(node: Any) -> str:
    """Return the specific name of an Assigned drawing residue."""
    mono = getattr(node, "mono", None)
    base = str(getattr(mono, "base", "") or "")
    if base.casefold() == "assigned":
        return str(getattr(mono, "name", "") or base)
    return base


def _draw_children(node: Any) -> list[Any]:
    """Return children in the same deterministic order used by draw_glycan."""
    children = list(getattr(node, "children", []) or [])
    return sorted(
        children,
        key=lambda child: (
            _draw_child_position(child) if _draw_child_position(child) >= 0 else 999,
            _draw_residue_name(child),
        ),
    )


def _draw_subtree_signature(node: Any) -> str:
    """Return a normalized topology signature for a pyDrawGlycan subtree."""
    residue = normalize_residue_identity(_draw_residue_name(node))
    children = _draw_children(node)
    child_parts = [
        f"{_draw_child_position(child)}:{_draw_subtree_signature(child)}"
        for child in children
    ]
    child_text = ";".join(sorted(child_parts))
    return f"{residue}[{child_text}]"


def _resolve_overlay_path(root: Any, path: Any) -> tuple[list[int], Any]:
    """Resolve one glypy path onto the tree that pyDrawGlycan will render.

    The returned path contains only sorted-child indices.  This means the
    downstream renderer no longer has to compare glypy names such as
    ``Glc2NAc`` with pyDrawGlycan names such as ``GlcNAc``.
    """
    node = root
    resolved: list[int] = []

    for step in path or []:
        children = _draw_children(node)
        if not children:
            raise IndexError("path continues beyond a terminal residue")

        if isinstance(step, Mapping) and step.keys() == {"index"}:
            step = step["index"]
        if not isinstance(step, Mapping):
            index = int(step)
            if index < 0 or index >= len(children):
                raise IndexError(f"child index {index} is outside 0..{len(children) - 1}")
            node = children[index]
            resolved.append(index)
            continue

        try:
            wanted_position = int(step.get("position", -1))
        except (TypeError, ValueError):
            wanted_position = -1
        wanted_residue = normalize_residue_identity(
            step.get("residue_identity") or step.get("residue", "")
        )
        wanted_subtree = str(step.get("subtree_signature") or "")
        try:
            wanted_rank = int(step.get("rank", 0))
        except (TypeError, ValueError):
            wanted_rank = 0

        # Subtree-aware payloads rank siblings with the same linkage, even
        # when the stored acceptor position is unknown (-1).
        match_position = wanted_position >= 0 or (bool(wanted_subtree) and "position" in step)
        candidates: list[tuple[int, Any]] = []
        for index, child in enumerate(children):
            if match_position and _draw_child_position(child) != wanted_position:
                continue
            child_residue = normalize_residue_identity(
                _draw_residue_name(child)
            )
            if wanted_residue and child_residue != wanted_residue:
                continue
            if wanted_subtree and _draw_subtree_signature(child) != wanted_subtree:
                continue
            candidates.append((index, child))

        if 0 <= wanted_rank < len(candidates):
            index, node = candidates[wanted_rank]
            resolved.append(index)
            continue

        # Compatibility with payloads generated before subtree signatures were
        # added.  Use the stored index only when its residue and linkage still
        # agree with the path descriptors.  This prevents a branch-order change
        # from silently moving a cleavage onto an unrelated bond.
        try:
            fallback_index = int(step.get("index", -1))
        except (TypeError, ValueError):
            fallback_index = -1
        if not wanted_subtree and 0 <= fallback_index < len(children):
            fallback = children[fallback_index]
            fallback_position = _draw_child_position(fallback)
            fallback_residue = normalize_residue_identity(
                _draw_residue_name(fallback)
            )
            position_ok = wanted_position < 0 or fallback_position == wanted_position
            residue_ok = not wanted_residue or fallback_residue == wanted_residue
            if position_ok and residue_ok:
                node = fallback
                resolved.append(fallback_index)
                continue

        descriptor = (
            f"position={wanted_position}, residue={wanted_residue or '*'}, "
            f"rank={wanted_rank}"
        )
        raise IndexError(f"no child matches {descriptor}")

    return resolved, node
