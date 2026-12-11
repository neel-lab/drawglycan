"""
draw_glycan.py

Render glycans using SNFG notation.

This module converts glycans parsed by ``parse_IUPAC.py`` into
publication-quality matplotlib figures. It supports glycan topology
visualization, glycopeptides, substituent annotations, repeat units,
variable residues, adducts, and glycomics fragmentation annotations.

The renderer separates topology assignment from graphical rendering.
Residues are first assigned grid coordinates based solely on glycan
connectivity. Branch collisions are then resolved by shifting entire
subtrees. Finally, grid positions are converted to drawing coordinates
and rendered using matplotlib primitives.

Rendering Pipeline:
    1. Parse glycan notation into a glycan tree.
    2. Assign initial grid coordinates to each residue.
    3. Apply PL/PR branch-direction directives and automatic
       perpendicular placement rules.
    4. Resolve branch collisions by shifting subtrees.
    5. Convert grid coordinates into drawing coordinates.
    6. Draw bonds, linkage labels, and fragmentation annotations.
    7. Draw monosaccharides and substituents.
    8. Draw repeat markers, variables, adducts, and reducing-end labels.
    9. Redraw using finalized font sizes and axis limits.

Layout Algorithm:
    Glycans are represented as rooted trees. Each residue is assigned a
    grid position relative to the reducing-end residue. Backbone
    residues advance along a local backbone axis. Branches are ordered
    according to linkage position and may rotate the local coordinate
    system when explicit PL/PR placement directives are encountered.

    Collision resolution is performed after initial placement. When two
    residues occupy the same grid coordinate, the renderer identifies
    the branch point where the colliding subtrees diverge and shifts
    entire downstream branches until all overlaps are removed.

Fragmentation Support:
    - B/Y ions are rendered as glycosidic bond cleavages.
    - A/X ions are rendered as cross-ring cleavages through the
      monosaccharide center.
    - Peptide b/y/c/z ions may be rendered on glycopeptide backbones.

Public API
----------
fig, ax, info = draw_glycan(iupac_string, opts=None)

Important Helper Functions:
---------------------------
    _merge_bboxes()
        Merge bounding boxes of multiple drawings.-
    _assign_grid_positions_left()
        Assign topology-based grid coordinates.

    _resolve_collisions_from_root()
        Resolve branch collisions by shifting subtrees.

    _apply_default_perpendicular_placements()
        Assign automatic PL/PR placement directives.

    _draw_bond()
        Draw glycosidic bonds.

    _draw_linkage_label()
        Draw linkage annotations.

    _draw_bond_break_symbol()
        Draw B/Y glycan fragment ions and peptide b/y/c/z ions.

    _draw_cross_ring_break_symbol()
        Draw A/X cross-ring fragmentation annotations.

    _draw_repeat_marker()
        Draw repeat-unit brackets.

    _draw_variables()
        Draw variable glycan attachments.

    _draw_adduct_bracket()
        Draw adduct brackets and charge annotations.
"""

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple, Any, Set, Mapping
from types import SimpleNamespace

import pandas as pd
from pathlib import Path
import re
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.text import Text

try:
    from .parse_IUPAC import Substituent, parse_glycan
    from .background import _draw_mono_with_background, _resolve_background
    from .draw_param import DrawOptions
except ImportError:
    from parse_IUPAC import Substituent, parse_glycan
    from background import _draw_mono_with_background, _resolve_background
    from draw_param import DrawOptions

# -------------------------------------------------------------------------
# Metadata
# -------------------------------------------------------------------------

@dataclass
class NodeLayout:
    """Store grid and plotting coordinates for one glycan node.

    Attributes:
        node: Parsed glycan node represented by this layout record.
        grid_x: Horizontal coordinate in the discrete layout grid.
        grid_y: Vertical coordinate in the discrete layout grid.
        x: Horizontal coordinate in Matplotlib data units.
        y: Vertical coordinate in Matplotlib data units.
    """
    node: Any
    grid_x: float
    grid_y: float
    x: float
    y: float


@dataclass
class GlycanRenderInfo:
    """Collect metadata produced while rendering a glycan.

    Attributes:
        tree: Parsed glycan tree used for the drawing.
        adduct: Parsed adduct annotation, if present.
        node_positions: Layout records keyed by node identity.
        mono_infos: Monosaccharide render metadata keyed by node identity.
        bbox: Overall ``(xmin, xmax, ymin, ymax)`` bounds, or ``None``.
    """
    tree: Any
    adduct: Any
    node_positions: Dict[int, NodeLayout] = field(default_factory=dict)
    mono_infos: Dict[int, Any] = field(default_factory=dict)
    bbox: Optional[Tuple[float, float, float, float]] = None


# -------------------------------------------------------------------------
# Generic helpers
# -------------------------------------------------------------------------

def _merge_bboxes(*bboxes):
    valid = [b for b in bboxes if b is not None]
    if not valid:
        return None
    return (
        min(b[0] for b in valid),
        max(b[1] for b in valid),
        min(b[2] for b in valid),
        max(b[3] for b in valid),
    )


# -------------------------------------------------------------------------
# Grid assignment
# -------------------------------------------------------------------------

def _assign_grid_positions_left(root, opts: DrawOptions) -> Dict[int, Tuple[int, int]]:
    """Assign initial topology-based grid coordinates.

    Performs the first layout pass by converting glycan connectivity
    into discrete grid positions. Backbone residues advance along the
    current local backbone axis, branches are ordered according to
    linkage position, and explicit PL/PR placement directives rotate
    the local coordinate system.

    This function is responsible only for topology-driven placement.
    No collision detection, overlap correction, or coordinate scaling
    is performed.

    Args:
        root: Root glycan node.
        opts: Drawing options controlling placement behavior.

    Returns:
        Dictionary mapping node IDs to grid coordinates.
    """

    grid_pos: Dict[int, Tuple[int, int]] = {}

    def linkage_num(ch) -> int:
        if ch is None or ch.bond is None or not getattr(ch.bond, "code", None):
            return 999
        code = ch.bond.code
        m = re.search(r"\d+", str(code))
        return int(m.group(0)) if m else 999

    def sort_children(children):
        return sorted(children,
                      key=lambda ch: (linkage_num(ch), getattr(ch.mono, "base", "")))

    def placement(ch):
        return getattr(getattr(ch, "bond", None), "placement", None)

    def rotate_axes(main_dx, main_dy, side_dx, side_dy, p):
        if p == "PR":
            return side_dx, side_dy, -main_dx, -main_dy

        if p == "PL":
            return -side_dx, -side_dy, main_dx, main_dy

        return main_dx, main_dy, side_dx, side_dy


    def recurse(node, gx, gy, main_dx=-1, main_dy=0, side_dx=0, side_dy=1):
        grid_pos[id(node)] = (gx, gy)

        children = list(node.children)
        if not children:
            return

        children = sort_children(children)

        turn_children = [ch for ch in children
                         if placement(ch) in {"PL", "PR"}]

        normal_children = [ch for ch in children
                           if ch not in turn_children]

        # ------------------------------------------------------------
        # Normal children: continue along current main axis
        # ------------------------------------------------------------
        backbone = None
        if len(normal_children) == 1:
            backbone = normal_children[0]

        side_normal = [ch for ch in normal_children if ch is not backbone]
        side_normal = sort_children(side_normal)

        if backbone is not None:
            recurse(backbone, gx + main_dx, gy + main_dy,
                    main_dx, main_dy, side_dx, side_dy,)

        if side_normal:
            n = len(side_normal)

            if n == 1:
                ch = side_normal[0]
                side_offsets = [-1 if linkage_num(ch) <= 3 else 1]
            elif n == 2:
                side_offsets = [-1, 1]
            elif n == 3:
                side_offsets = [-1, 0, 1]
            else:
                start = -(n // 2)
                side_offsets = [start + i for i in range(n)]

                if backbone is not None and 0 in side_offsets:
                    side_offsets.remove(0)
                    side_offsets.append(max(side_offsets) + 1)

            for ch, s in zip(side_normal, side_offsets):
                recurse(ch, gx + main_dx + s * side_dx, gy + main_dy + s * side_dy,
                        main_dx, main_dy, side_dx, side_dy,)

        # ------------------------------------------------------------
        # PL / PR children: rotate local axes, then continue from there
        # ------------------------------------------------------------
        if not turn_children:
            return

        left_children = sort_children([ch for ch in turn_children
                                       if placement(ch) == "PL"])

        right_children = sort_children([ch for ch in turn_children
                                        if placement(ch) == "PR"])

        for i, ch in enumerate(left_children):
            new_main_dx, new_main_dy, new_side_dx, new_side_dy = rotate_axes(
                main_dx, main_dy, side_dx, side_dy, "PL",)

            step = i + 1
            recurse(ch, gx + step * new_main_dx, gy + step * new_main_dy, new_main_dx,
                    new_main_dy, new_side_dx, new_side_dy,)

        for i, ch in enumerate(right_children):
            new_main_dx, new_main_dy, new_side_dx, new_side_dy = rotate_axes(
                main_dx, main_dy, side_dx, side_dy, "PR",)

            step = i + 1
            recurse(ch, gx + step * new_main_dx, gy + step * new_main_dy, new_main_dx,
                    new_main_dy, new_side_dx, new_side_dy,)

    recurse(root, 0, 0)
    return grid_pos

def _assign_grid_positions_left_straight(root, opts: DrawOptions) -> Dict[int, Tuple[int, int]]:
    """
    Pure initial grid assignment for a left-oriented glycan. Here after a single PR or PL,
    the chain reverts back to original/global direction

    This function does ONLY topology-based placement.
    It does NOT do any collision detection or correction.

    This function is currently not used but may be helpful in the future.
    """
    grid_pos: Dict[int, Tuple[int, int]] = {}

    def linkage_num(ch) -> int:
        if ch is None or ch.bond is None or not getattr(ch.bond, "code", None):
            return 999
        code = ch.bond.code
        m = re.search(r"\d+", str(code))
        return int(m.group(0)) if m else 999

    def sort_children(children):
        return sorted(
            children,
            key=lambda ch: (linkage_num(ch), getattr(ch.mono, "base", ""))
        )

    def recurse(node, gx, gy):
        grid_pos[id(node)] = (gx, gy)

        children = list(node.children)
        if not children:
            return

        children = sort_children(children)

        perp_children = [ch for ch in children
                         if getattr(getattr(ch, "bond", None), "placement", None) in {"PL", "PR"}]

        normal_children = [ch for ch in children
                           if ch not in perp_children]

        # ------------------------------------------------------------
        # Normal children
        # ------------------------------------------------------------
        backbone = None
        if len(normal_children) == 1:
            backbone = normal_children[0]

        side_normal = [ch for ch in normal_children if ch is not backbone]
        side_normal = sort_children(side_normal)

        # Straight backbone continuation only if there is exactly one normal child
        if backbone is not None:
            recurse(backbone, gx - 1, gy)

        # Remaining normal children go to x-1 with linkage-aware y offsets
        if side_normal:
            n = len(side_normal)

            if n == 1:
                ch = side_normal[0]
                dy_offsets = [-1 if linkage_num(ch) <= 3 else 1]
            elif n == 2:
                dy_offsets = [-1, 1]
            elif n == 3:
                dy_offsets = [-1, 0, 1]
            else:
                start = -(n // 2)
                dy_offsets = [start + i for i in range(n)]

                # avoid 0 if the straight backbone already occupies it
                if backbone is not None and 0 in dy_offsets:
                    dy_offsets.remove(0)
                    dy_offsets.append(max(dy_offsets) + 1)

            for ch, dy in zip(side_normal, dy_offsets):
                recurse(ch, gx - 1, gy + dy)

        # ------------------------------------------------------------
        # Perpendicular children forced by -PL / -PR
        # ------------------------------------------------------------
        if not perp_children:
            return

        left_children = [
            ch for ch in perp_children
            if getattr(getattr(ch, "bond", None), "placement", None) == "PL"]

        right_children = [
            ch for ch in perp_children
            if getattr(getattr(ch, "bond", None), "placement", None) == "PR"]

        left_children = sort_children(left_children)
        right_children = sort_children(right_children)

        for i, ch in enumerate(left_children):
            recurse(ch, gx, gy - (i + 1))

        for i, ch in enumerate(right_children):
            recurse(ch, gx, gy + (i + 1))

    recurse(root, 0, 0)
    return grid_pos


def _build_parent_map(root) -> Dict[int, Any]:
    parent_map = {id(root): None}

    def walk(node):
        for ch in getattr(node, "children", []):
            parent_map[id(ch)] = node
            walk(ch)

    walk(root)
    return parent_map


def _resolve_collisions_from_root(root, grid_pos: Dict[int, Tuple[int, int]]) -> Dict[int, Tuple[float, float]]:
    """Resolve overlapping branches in a glycan layout.

    Detects residues occupying identical grid coordinates and removes
    overlaps by shifting entire downstream subtrees away from the
    collision point. Branch topology and residue ordering are preserved
    while creating sufficient separation between colliding branches.

    The procedure is applied iteratively until no grid-coordinate
    collisions remain.

    Args:
        root: Root glycan node.
        grid_pos: Dictionary mapping node IDs to grid coordinates.

    Returns:
        Updated grid coordinate dictionary with collisions removed.
    """

    parent_map = _build_parent_map(root)

    refined: Dict[int, Tuple[float, float]] = {
        nid: (float(gx), float(gy))
        for nid, (gx, gy) in grid_pos.items()}

    def children_of(node):
        return list(getattr(node, "children", []))

    def all_nodes(node):
        out = [node]
        for ch in children_of(node):
            out.extend(all_nodes(ch))
        return out

    def collect_subtree(node):
        out = [node]
        for ch in children_of(node):
            out.extend(collect_subtree(ch))
        return out

    def shift_subtree(node, dy):
        for sub in collect_subtree(node):
            nid = id(sub)
            gx, gy = refined[nid]
            refined[nid] = (gx, gy + dy)

    def find_collision_pair():
        """
        Find the first actual colliding pair while scanning x from root outward.
        Returns (node1, node2) or None.
        """
        cols: Dict[float, List[Any]] = {}
        for node in all_nodes(root):
            gx, gy = refined[id(node)]
            cols.setdefault(gx, []).append(node)

        xs = sorted(cols.keys(), reverse=True)  # root side first: 0, -1, -2, ...
        for x in xs:
            seen_y: Dict[float, Any] = {}
            for node in cols[x]:
                _, y = refined[id(node)]
                y_key = round(y, 6)
                if y_key in seen_y:
                    return seen_y[y_key], node
                seen_y[y_key] = node
        return None

    def ancestry_to_root(node):
        chain = []
        cur = node
        while cur is not None:
            chain.append(cur)
            cur = parent_map.get(id(cur))
        return chain

    def lowest_common_ancestor(node1, node2):
        anc1 = ancestry_to_root(node1)
        anc2 = ancestry_to_root(node2)
        anc1_ids = {id(n): n for n in anc1}

        for n in anc2:
            if id(n) in anc1_ids:
                return n
        return None

    def first_child_after_ancestor(descendant, ancestor):
        """
        Starting from descendant, walk upward until parent is ancestor.
        Return that child.
        """
        cur = descendant
        while cur is not None:
            parent = parent_map.get(id(cur))
            if parent is ancestor:
                return cur
            cur = parent
        return None

    max_iter = 100
    for _ in range(max_iter):
        pair = find_collision_pair()
        if pair is None:
            return refined

        node1, node2 = pair
        lca = lowest_common_ancestor(node1, node2)
        if lca is None:
            return refined

        arm1 = first_child_after_ancestor(node1, lca)
        arm2 = first_child_after_ancestor(node2, lca)
        if arm1 is None or arm2 is None or arm1 is arm2:
            return refined

        y1 = refined[id(arm1)][1]
        y2 = refined[id(arm2)][1]

        # lower arm moves down, upper arm moves up
        if y1 <= y2:
            lower_arm, upper_arm = arm1, arm2
        else:
            lower_arm, upper_arm = arm2, arm1

        shift_subtree(lower_arm, -1.0)
        shift_subtree(upper_arm, +1.0)

    return refined

def _expand_perpendicular_bonds(root, grid_pos, refined_grid_pos, scale):
    """Lengthen PL/PR bonds while preserving each downstream subtree.

    The adjustment is made in grid coordinates after collision resolution.
    Symbol and font scaling therefore continue to use the configured base grid
    dimensions rather than growing along with the added clearance.
    """
    try:
        scale = float(scale)
    except (TypeError, ValueError) as exc:
        raise ValueError("perpendicular_spacing_scale must be a number.") from exc
    if not 0 < scale < float("inf"):
        raise ValueError(
            "perpendicular_spacing_scale must be a finite number greater than zero."
        )
    if abs(scale - 1.0) < 1e-12:
        return refined_grid_pos

    def shift_subtree(node, shift_x, shift_y):
        node_id = id(node)
        x, y = refined_grid_pos[node_id]
        refined_grid_pos[node_id] = (x + shift_x, y + shift_y)
        for child in getattr(node, "children", []) or []:
            shift_subtree(child, shift_x, shift_y)

    def walk(node):
        parent_grid = grid_pos[id(node)]
        for child in getattr(node, "children", []) or []:
            placement = getattr(getattr(child, "bond", None), "placement", None)
            if placement in {"PL", "PR"}:
                child_grid = grid_pos[id(child)]
                shift_subtree(
                    child,
                    (child_grid[0] - parent_grid[0]) * (scale - 1.0),
                    (child_grid[1] - parent_grid[1]) * (scale - 1.0),
                )
            walk(child)

    walk(root)
    return refined_grid_pos


# -------------------------------------------------------------------------
# Fragmentation payload bridge
# -------------------------------------------------------------------------

def _node_from_fragment_path(root, path):
    """Return the drawing node identified by a stored fragment path."""
    from .fragment_path import _resolve_overlay_path
    return _resolve_overlay_path(root, path)[1]


def _annotation_values(obj, names):
    values = []
    if obj is None:
        return values
    for name in names:
        value = getattr(obj, name, None)
        if value is None:
            continue
        if isinstance(value, (list, tuple, set)):
            values.extend(str(v) for v in value if v)
        elif value:
            values.append(str(value))
    return list(dict.fromkeys(values))


def _append_fragment_label(obj, attr: str, label: str):
    if obj is None or not label:
        return
    existing = getattr(obj, attr, None)
    values = []
    if isinstance(existing, (list, tuple, set)):
        values.extend(str(v) for v in existing if v)
    elif existing:
        values.append(str(existing))
    if str(label) not in values:
        values.append(str(label))
    setattr(obj, attr, values if len(values) > 1 else values[0])


def _apply_fragment_payload_to_tree(root, payload: Optional[Mapping[str, Any]]):
    """Apply a ``pydrawglycan.fragment.v1`` payload to a parsed glycan tree.

    B/C ions share the nonreducing-side break label, Y/Z ions share the
    reducing-side label, and A/X ions are attached to the cleaved residue.
    The payload uses root-relative child paths, avoiding fragile string edits.
    """
    if root is None or not payload:
        return root

    nested = payload.get("glycan_payload") if isinstance(payload, Mapping) else None
    if nested:
        payload = nested

    for item in payload.get("glycosidic", []) or []:
        try:
            node = _node_from_fragment_path(root, item.get("path", []))
        except (IndexError, TypeError, ValueError):
            continue
        bond = getattr(node, "bond", None)
        if bond is None:
            continue
        series = str(item.get("series", "")).upper()
        label = str(item.get("label") or series)
        if series in {"B", "C"}:
            _append_fragment_label(bond, "B_ion", label)
        elif series in {"Y", "Z"}:
            _append_fragment_label(bond, "Y_ion", label)

    for item in payload.get("attachment_cleavages", []) or []:
        if not isinstance(item, Mapping):
            continue
        if str(item.get("attachment_kind") or "").lower() != "reducing_end":
            continue
        target = getattr(root, "bond", None) or root
        series = str(item.get("series", "")).upper()
        label = str(item.get("label") or series)
        if series in {"B", "C"}:
            _append_fragment_label(target, "B_ion", label)
        elif series in {"Y", "Z"}:
            _append_fragment_label(target, "Y_ion", label)

    for item in payload.get("crossring", []) or []:
        try:
            node = _node_from_fragment_path(root, item.get("path", []))
        except (IndexError, TypeError, ValueError):
            continue
        target = getattr(node, "bond", None) or node
        series = str(item.get("series", "")).upper()
        label = str(item.get("label") or "")
        if not label:
            coords = str(item.get("coordinates", ""))
            label = f"{coords}{series}" if coords else series
        if series == "A":
            _append_fragment_label(target, "A_ion", label)
        elif series == "X":
            _append_fragment_label(target, "X_ion", label)
    return root


def _adduct_object(adduct, adduct_text: Optional[str] = None):
    if adduct_text is None:
        return adduct
    return SimpleNamespace(text=str(adduct_text))

# -------------------------------------------------------------------------
# Drawing helpers
# -------------------------------------------------------------------------

def _grid_unit(opts: DrawOptions) -> float:
    # used to scale text font size based on grid size
    return min(opts.glycan_layout.grid_dx, opts.glycan_layout.grid_dy)


def _pt_from_data(ax, data_size: float) -> float:
    ax.figure.canvas.draw()

    p0 = ax.transData.transform((0, 0))
    px = ax.transData.transform((1, 0))
    py = ax.transData.transform((0, 1))

    xppu = abs(px[0] - p0[0])
    yppu = abs(py[1] - p0[1])

    pixels = data_size * min(xppu, yppu)
    return pixels * 72.0 / ax.figure.dpi


def _update_runtime_scale(ax, opts: DrawOptions):
    """
    Resolve all size ratios in DrawOptions into actual data/point sizes.

    This must be called after x/y limits are set, because Matplotlib only
    knows the data-unit-to-pixel conversion once the axes are scaled.
    """
    grid_unit = _grid_unit(opts)

    opts.runtime.mono_size_data = opts.mono.size * grid_unit
    opts.runtime.mono_size_pt = _pt_from_data(ax, opts.runtime.mono_size_data)

    opts.runtime.gly_text_pt = opts.mono.gly_text_ratio * opts.runtime.mono_size_pt
    opts.runtime.center_text_pt = opts.mono.center_text_ratio * opts.runtime.mono_size_pt
    opts.runtime.bond_text_pt = opts.bond.text_ratio * opts.runtime.mono_size_pt
    opts.runtime.peptide_text_pt = opts.peptide.text_ratio * opts.runtime.mono_size_pt
    opts.runtime.peptide_break_text_pt = opts.bond.peptide_break_text_ratio * opts.runtime.mono_size_pt
    opts.runtime.end_label_pt = opts.end_label.font_ratio * opts.runtime.mono_size_pt
    opts.runtime.char_text_pt = opts.mono.char_text_ratio * opts.runtime.mono_size_pt
    opts.runtime.adduct_text_pt = opts.adduct.font_ratio * opts.runtime.mono_size_pt


def _set_provisional_runtime_scale(opts: DrawOptions):
    """
    Provisional values used only during the first drawing pass to estimate
    geometry and axis limits before pixel-aware font sizes are known.
    """
    grid_unit = _grid_unit(opts)
    opts.runtime.mono_size_data = opts.mono.size * grid_unit

    # Temporary point sizes. These are replaced by _update_runtime_scale().
    opts.runtime.mono_size_pt = 12.0
    opts.runtime.gly_text_pt = opts.mono.gly_text_ratio * opts.runtime.mono_size_pt
    opts.runtime.center_text_pt = opts.mono.center_text_ratio * opts.runtime.mono_size_pt
    opts.runtime.bond_text_pt = opts.bond.text_ratio * opts.runtime.mono_size_pt
    opts.runtime.peptide_text_pt = opts.peptide.text_ratio * opts.runtime.mono_size_pt
    opts.runtime.peptide_break_text_pt = opts.bond.peptide_break_text_ratio * opts.runtime.mono_size_pt
    opts.runtime.end_label_pt = opts.end_label.font_ratio * opts.runtime.mono_size_pt
    opts.runtime.char_text_pt = opts.mono.char_text_ratio * opts.runtime.mono_size_pt
    opts.runtime.adduct_text_pt = opts.adduct.font_ratio * opts.runtime.mono_size_pt


def add_perpendicular_placements(root, opts):
    """Assign automatic PL/PR placement directives.

        Traverses the glycan tree and assigns branch-placement directives
        to residues listed in ``perpendicular_monos`` when no explicit
        placement has been specified in the IUPAC string.

        Explicit placement directives (PL, PR, P, PN) always take
        precedence. Automatic placement is determined using linkage
        position relative to the main chain and adjusted to avoid
        conflicting branch assignments when possible.
    Rules:
        1. Preserve explicit -PL/-PR from the IUPAC string, or -P to base it based on main chain
           linkage data, or -PN to make it non-perpendicular.
        2. Assign remaining perpendicular monos based on linkage number
           relative to the main-chain linkage.
        3. If that side is already occupied by an explicit PL/PR, put the
           default perpendicular residue on the opposite side.
        4. If two default perpendicular residues still overlap on the same
           side, lower linkage number goes PL and higher linkage number
           goes PR.

    Args:
        root: Root glycan node.
        opts: Drawing options containing perpendicular-placement rules.

    Returns:
        The modified glycan tree with placement directives assigned.
    """

    perpendicular = set(getattr(opts.glycan_layout, "perpendicular_monos", ()) or ())

    def linkage_num(node):
        code = getattr(getattr(node, "bond", None), "code", "")
        m = re.search(r"\d+", str(code))
        return int(m.group(0)) if m else 999

    def placement(node):
        return getattr(getattr(node, "bond", None), "placement", None)

    def set_placement(node, value):
        bond = getattr(node, "bond", None)
        if bond is not None:
            bond.placement = value

    def opposite(side):
        return "PR" if side == "PL" else "PL"

    def is_forced_normal(node):
        return placement(node) == "PN"

    def is_explicit_side(node):
        return placement(node) in {"PL", "PR"}

    def is_auto_perp(node):
        if is_forced_normal(node):
            return False

        if placement(node) == "P":
            return True

        return (
            getattr(getattr(node, "mono", None), "base", None) in perpendicular
            and placement(node) not in {"PL", "PR", "PN"}
        )

    def walk(node):
        children = list(getattr(node, "children", []) or [])
        if not children:
            return

        explicit_perp = [ch for ch in children if is_explicit_side(ch)]
        explicit_sides = {placement(ch) for ch in explicit_perp}

        auto_perp = [ch for ch in children if is_auto_perp(ch)]

        main_candidates = [
            ch for ch in children
            if ch not in explicit_perp
            and ch not in auto_perp
            and not is_forced_normal(ch)
        ]

        # Include PN children as main candidates because they are explicitly normal.
        main_candidates.extend([ch for ch in children if is_forced_normal(ch)])

        if main_candidates:
            main_child = sorted(main_candidates, key=linkage_num)[0]
            main_num = linkage_num(main_child)
        else:
            main_num = 3

        # Assign auto perpendicular nodes.
        for ch in sorted(auto_perp, key=linkage_num):
            proposed = "PL" if linkage_num(ch) < main_num else "PR"

            # Avoid explicit-side conflicts if one side is free.
            if proposed in explicit_sides and opposite(proposed) not in explicit_sides:
                proposed = opposite(proposed)

            set_placement(ch, proposed)

        # Resolve remaining auto-auto conflicts on the same side.
        auto_by_side = {"PL": [], "PR": []}
        for ch in auto_perp:
            if placement(ch) in auto_by_side:
                auto_by_side[placement(ch)].append(ch)

        for side, grouped in auto_by_side.items():
            if len(grouped) <= 1:
                continue

            grouped = sorted(grouped, key=linkage_num)

            set_placement(grouped[0], "PL")
            set_placement(grouped[-1], "PR")

            for ch in grouped[1:-1]:
                set_placement(ch, side)

        # Clean up PN so layout treats it as normal.
        for ch in children:
            if placement(ch) == "PN":
                set_placement(ch, None)

        for ch in children:
            walk(ch)

    walk(root)


def _mono_size(opts: DrawOptions) -> float:
    return opts.runtime.mono_size_data or opts.mono.size * _grid_unit(opts)


def _safe_div(num: float, den: float, default: float = 1.0) -> float:
    return num / den if den else default


class _PtypeBondLine(Line2D):
    """Keep a transparent gap around the P label at the current export scale."""

    def __init__(self, parent_xy, child_xy, label, **kwargs):
        super().__init__(
            [parent_xy[0], child_xy[0]], [parent_xy[1], child_xy[1]], **kwargs
        )
        self._bond_start = tuple(parent_xy)
        self._bond_end = tuple(child_xy)
        self._bond_label = label

    def draw(self, renderer):
        # Measure at draw time: resizing and raster/vector exports can change
        # the data-to-display transform after the scene has been constructed.
        start = self.get_transform().transform(self._bond_start)
        end = self.get_transform().transform(self._bond_end)
        delta = end - start
        bounds = self._bond_label.get_window_extent(renderer)
        padding = renderer.points_to_pixels(self._bond_label.get_fontsize() * 0.10)
        fractions = [0.5]
        for extent, component in zip(
            (bounds.width * 0.5 + padding, bounds.height * 0.5 + padding), delta
        ):
            if abs(component) > 0:
                fractions.append(extent / abs(component))
        gap = min(fractions)
        x1, y1 = self._bond_start
        x2, y2 = self._bond_end
        mx, my = (x1 + x2) * 0.5, (y1 + y2) * 0.5
        dx, dy = x2 - x1, y2 - y1
        self.set_data(
            [x1, mx - gap * dx, float("nan"), mx + gap * dx, x2],
            [y1, my - gap * dy, float("nan"), my + gap * dy, y2],
        )
        super().draw(renderer)


class _PtypeLinkageText(Text):
    """Move linkage text outward only when it would overlap the center P."""

    def __init__(self, x, y, text, *, bond_midpoint, normal, **kwargs):
        super().__init__(x, y, text, **kwargs)
        self._original_position = (x, y)
        self._bond_midpoint = bond_midpoint
        self._normal = normal

    def draw(self, renderer):
        self.set_position(self._original_position)
        # An unpainted text object measures the same upright P used by the
        # bond, without requiring a reference to another scene artist.
        center = Text(
            *self._bond_midpoint, "P", fontproperties=self.get_fontproperties(),
            ha="center", va="center",
        )
        center.set_figure(self.get_figure())
        center.set_transform(self.get_transform())
        padding = renderer.points_to_pixels(self.get_fontsize() * 0.10)
        p_box = center.get_window_extent(renderer).padded(padding)
        label_box = self.get_window_extent(renderer)
        if p_box.overlaps(label_box):
            transform = self.get_transform()
            origin = transform.transform(self._original_position)
            x, y = self._original_position
            nx, ny = self._normal
            direction = transform.transform((x + nx, y + ny)) - origin
            shifts = []
            for delta, low, high, p_low, p_high in (
                (direction[0], label_box.x0, label_box.x1, p_box.x0, p_box.x1),
                (direction[1], label_box.y0, label_box.y1, p_box.y0, p_box.y1),
            ):
                if delta > 0:
                    shifts.append((p_high - low) / delta)
                elif delta < 0:
                    shifts.append((p_low - high) / delta)
            if shifts:
                shift = min(shifts)
                self.set_position((x + shift * nx, y + shift * ny))
        super().draw(renderer)


def _draw_bond(ax, parent_xy, child_xy, child_node, opts: DrawOptions):
    """Draw a single, double, dashed, or P-type glycosidic bond.

    ``Linkage.style`` comes from the parser's drawing annotations. P-type
    bonds contain an upright P and a real line gap, without a background mask.
    """
    x1, y1 = parent_xy
    x2, y2 = child_xy

    style = str(
        getattr(getattr(child_node, "bond", None), "style", "single") or "single"
    ).lower()

    if style == "ptype":
        if x1 == x2 and y1 == y2:
            return []
        label = ax.text(
            (x1 + x2) * 0.5, (y1 + y2) * 0.5, "P",
            fontsize=opts.runtime.bond_text_pt,
            fontweight=opts.bond.text_fontweight,
            color=opts.bond.color, ha="center", va="center", zorder=6,
        )
        line = _PtypeBondLine(
            parent_xy, child_xy, label, color=opts.bond.color,
            linewidth=opts.bond.linewidth, zorder=1,
        )
        ax.add_line(line)
        return [line, label]

    if style != "double":
        line = Line2D(
            [x1, x2], [y1, y2],
            color=opts.bond.color,
            linewidth=opts.bond.linewidth,
            linestyle="--" if style == "dash" else "-",
            zorder=1,)
        ax.add_line(line)
        return line

    dx = x2 - x1
    dy = y2 - y1
    length = (dx * dx + dy * dy) ** 0.5
    if length == 0:
        return []

    # Unit normal to the bond.  Offset equally on both sides so the original
    # bond path remains the centerline of the double bond.
    nx = -dy / length
    ny = dx / length
    half_gap = 0.5 * opts.bond.double_line_gap * _mono_size(opts)

    lines = []
    for sign in (-1.0, 1.0):
        ox = sign * nx * half_gap
        oy = sign * ny * half_gap
        line = Line2D(
            [x1 + ox, x2 + ox],
            [y1 + oy, y2 + oy],
            color=opts.bond.color,
            linewidth=opts.bond.linewidth,
            zorder=1,)
        ax.add_line(line)
        lines.append(line)

    return lines


def _draw_linkage_label(ax, parent_xy, child_xy, child_node, opts: DrawOptions,
                        *, anomer_only=False, label_frac=None):
    if child_node.bond is None:
        return None

    mode = opts.bond.linkage_display.lower()
    if mode == "none":
        return None
    code = getattr(child_node.bond, "code", None)
    if not code:
        return None
    ptype_donor = (
        getattr(child_node.bond, "ptype_donor_position", None)
        if str(getattr(child_node.bond, "style", "single")).lower() == "ptype"
        else None
    )
    if ptype_donor is not None:
        label = f"{ptype_donor}  {code[1:]}"
    elif mode == "known":
        if code == "??":
            return None
        label = code.replace("?", " ")
    else:
        label = code

    if label:
        first = label[0]
        if first == "a":
            label = "α  " + label[1:]
        elif first == "b":
            label = "β  " + label[1:]
        elif first == " ":
            label = "   " + label[1:]

    frac = opts.bond.linkage_label_frac if label_frac is None else label_frac
    x = parent_xy[0] * (1 - frac) + child_xy[0] * frac
    y = parent_xy[1] * (1 - frac) + child_xy[1] * frac

    dx = child_xy[0] - parent_xy[0]
    dy = child_xy[1] - parent_xy[1]
    norm = (dx * dx + dy * dy) ** 0.5
    if norm > 0:
        tx = dx / norm
        ty = dy / norm
        nx = -ty
        ny = tx
    else:
        tx = 0.0
        ty = 0.0
        nx = 0.0
        ny = 1.0

    orientation = opts.glycan_layout.orientation.lower()
    offset = opts.bond.offset
    if orientation == "up":
        offset = 1.35 * offset

    # Center rotated text along the bond. The retained thin separator remains
    # aligned with the midpoint so a glycosidic cleavage mark can stay visible.
    if abs(dy) > 0.15 * abs(dx):
        x += 0.7 * nx * offset
        y += 0.7 * ny * offset
    else:
        x += nx * offset
        y += ny * offset

    import math
    angle = math.degrees(math.atan2(dy, dx)) if norm > 0 else 0.0

    # Keep text upright.
    if angle > 90:
        angle -= 180
    elif angle < -90:
        angle += 180

    # Optional readability threshold.
    if abs(angle) < 8:
        angle = 0.0

    if anomer_only:
        label = label.rstrip()
    elif angle != 0.0:
        label = label.rstrip()
        suffix = label[1:].strip()
        if label[:1] in {chr(0x03B1), chr(0x03B2)} and suffix:
            label = label[0] + chr(0x2009) + suffix
        else:
            label = label.strip()

    if str(getattr(child_node.bond, "style", "single")).lower() == "ptype":
        artist = _PtypeLinkageText(
            x, y, label,
            bond_midpoint=((parent_xy[0] + child_xy[0]) * 0.5,
                           (parent_xy[1] + child_xy[1]) * 0.5),
            normal=(nx, ny), fontsize=opts.runtime.bond_text_pt,
            fontweight=getattr(opts.bond, "text_fontweight", "normal"),
            color=opts.bond.color, ha="center", va="center",
            rotation=angle, rotation_mode="anchor", zorder=6, clip_on=False,
        )
        ax.add_artist(artist)
        return artist
    return ax.text(
        x, y, label, fontsize=opts.runtime.bond_text_pt,
        fontweight=getattr(opts.bond, "text_fontweight", "normal"),
        color=opts.bond.color, ha="center", va="center",
        rotation=angle, rotation_mode="anchor", zorder=6,)


def _format_ion_label(label):
    """Convert glycan or peptide ion labels into matplotlib math text.

    Supports simple labels (``B4``), branch-qualified glypy labels
    (``aB4``), cross-ring labels (``0,2A4`` or ``0,2Aa4``), and internal
    multi-cleavage names separated by ``-``.
    """

    def fmt_one(value):
        text = str(value).strip()

        # Internal glypy names are hyphen-separated components.
        if "-" in text and not text.startswith("-"):
            parts = [part for part in text.split("-") if part]
            if len(parts) > 1:
                return "–".join(fmt_one(part) for part in parts)

        # 0,2A4 or 0,2Aa4 (branch identifier between ion and index)
        m = re.fullmatch(
            r"(\d+,\d+)([AXax])([a-z]\d*)?(\d+)", text
        )
        if m:
            cross, ion, branch, number = m.groups()
            subscript = f"{branch or ''}{number}"
            return rf"$^{{{cross}}}{ion.upper()}_{{{subscript}}}$"

        # glypy may emit the branch and index together after A/X.
        m = re.fullmatch(r"(\d+,\d+)([AXax])([a-z]?\d+)", text)
        if m:
            cross, ion, subscript = m.groups()
            return rf"$^{{{cross}}}{ion.upper()}_{{{subscript}}}$"

        # B4, aB4, y7, etc.
        m = re.fullmatch(r"([a-z]\d*)?([ABCXYZabcxyz])(\d+)", text)
        if m:
            branch, ion, number = m.groups()
            prefix = branch or ""
            return rf"${prefix}{ion}_{{{number}}}$"

        return text

    if isinstance(label, (list, tuple, set)):
        return ", ".join(fmt_one(item) for item in label if item)

    # Split multiple annotations only on comma followed by whitespace. This
    # preserves the comma in cross-ring coordinates such as 0,2A4.
    parts = re.split(r",\s+", str(label))
    return ", ".join(fmt_one(part) for part in parts if part)


def _format_adduct_text(label: str) -> str:
    parts = []

    for token in str(label).split():
        m = re.fullmatch(r"(.+?)(\d*)([+-])", token)

        if m:
            base, mag, sign = m.groups()
            charge = f"{mag}{sign}" if mag else sign
            parts.append(rf"${base}^{{{charge}}}$")
        else:
            parts.append(token)

    return " ".join(parts)


def _as_list(x):
    """Convert x to a list, or return x if it's already a list. Used for A- and X-ion lists"""
    if x is None:
        return []
    if isinstance(x, (list, tuple)):
        return [v for v in x if v]
    return [x]

def _draw_cross_ring_break_symbol(ax, node_xy, parent_xy, node, opts: DrawOptions):
    """Draw A/X cross-ring cleavage through the monosaccharide center.

    Root-residue cross-ring fragments are supported by reading annotations from
    the node itself when no parent bond exists.
    """
    bond = getattr(node, "bond", None)
    A_labels = _annotation_values(bond, ("A_ion", "a_ion"))
    X_labels = _annotation_values(bond, ("X_ion", "x_ion"))
    A_labels.extend(_annotation_values(node, ("A_ion", "a_ion")))
    X_labels.extend(_annotation_values(node, ("X_ion", "x_ion")))
    A_labels = list(dict.fromkeys(A_labels))
    X_labels = list(dict.fromkeys(X_labels))

    if not A_labels and not X_labels:
        return []

    x, y = node_xy
    mono_size = _mono_size(opts)

    if parent_xy is None:
        tx, ty = 1.0, 0.0
        nx, ny = 0.0, 1.0
    else:
        dx = node_xy[0] - parent_xy[0]
        dy = node_xy[1] - parent_xy[1]
        L = (dx * dx + dy * dy) ** 0.5

        if L == 0:
            tx, ty = 1.0, 0.0
            nx, ny = 0.0, 1.0
        else:
            tx, ty = dx / L, dy / L
            nx, ny = -ty, tx

    half_len = opts.bond.break_mark_len * mono_size   # larger/full cross-ring cut
    text_gap_t = opts.bond.break_text_gap_t * mono_size
    text_gap_n = opts.bond.break_text_gap_n * mono_size
    stack_gap = 0.34 * mono_size

    color = opts.bond.ion_color
    lw = opts.bond.linewidth
    fs = opts.runtime.gly_text_pt

    arts = []

    line = Line2D(
        [x - nx * half_len, x + nx * half_len],
        [y - ny * half_len, y + ny * half_len],
        color=color, linewidth=lw, zorder=8,)
    ax.add_line(line)
    arts.append(line)

    half_cap = opts.bond.break_cap_len * mono_size

    # endpoints of cross-ring break line
    top_x = x + nx * half_len
    top_y = y + ny * half_len
    bot_x = x - nx * half_len
    bot_y = y - ny * half_len

    # A-side cap
    if A_labels:
        a_cap = Line2D(
            [top_x, top_x + tx * half_cap],
            [top_y, top_y + ty * half_cap],
            color=color,
            linewidth=lw,
            zorder=8,
        )
        ax.add_line(a_cap)
        arts.append(a_cap)

    # X-side cap
    if X_labels:
        x_cap = Line2D(
            [bot_x - tx * half_cap, bot_x],
            [bot_y - ty * half_cap, bot_y],
            color=color,
            linewidth=lw,
            zorder=8,
        )
        ax.add_line(x_cap)
        arts.append(x_cap)


    def draw_stacked(labels, side_sign):
        n = len(labels)
        if n == 0:
            return

        for i, lab in enumerate(labels):
            stack_offset = (i - 0.5 * (n - 1)) * stack_gap

            base_x = top_x if side_sign > 0 else bot_x
            base_y = top_y if side_sign > 0 else bot_y

            lx = (base_x + side_sign * tx * text_gap_t
                  + side_sign * nx * text_gap_n + tx * stack_offset)

            ly = (base_y + side_sign * ty * text_gap_t
                  + side_sign * ny * text_gap_n + ty * stack_offset)

            arts.append(ax.text(lx, ly, _format_ion_label(lab),
                                fontsize=fs, color=color, ha="center",
                                va="center", zorder=9,))

    draw_stacked(A_labels, +1)
    draw_stacked(X_labels, -1)

    return arts


def _draw_bond_break_symbol(ax, parent_xy, child_xy, child_node, opts: DrawOptions,
                            text_rotation: float = 0, peptide_text_mode: bool = False,
                            text_scale: Optional[float] = None):
    """
    Draw a simple glycan bond-break symbol.

    Geometry
    --------
    - Main break line is perpendicular to the bond at its midpoint
    - Main break length = 0.9 * bond length
    - Small cap lines at each end are parallel to the bond
    - Cap length = 0.1 * bond length

    Labels
    ------
    - Y_text is placed at the reducing-end side
    - B_text is placed at the non-reducing-end side
    """
    if child_node.bond is None:
        return []

    nonreducing_labels = _annotation_values(
        child_node.bond, ("B_ion", "b_ion", "C_ion", "c_ion")
    )
    reducing_labels = _annotation_values(
        child_node.bond, ("Y_ion", "y_ion", "Z_ion", "z_ion")
    )
    B_text = nonreducing_labels or None
    Y_text = reducing_labels or None

    if not B_text and not Y_text:
        return []

    x1, y1 = parent_xy
    x2, y2 = child_xy

    dx = x2 - x1
    dy = y2 - y1
    bond_len = (dx * dx + dy * dy) ** 0.5
    if bond_len == 0:
        return []

    # unit vector along bond: parent -> child
    tx = dx / bond_len
    ty = dy / bond_len

    # unit vector perpendicular to bond
    nx = -ty
    ny = tx

    # midpoint
    mx = 0.5 * (x1 + x2)
    my = 0.5 * (y1 + y2)

    # requested sizes
    mono_size = _mono_size(opts)
    half_main = opts.bond.break_mark_len * mono_size
    half_cap = opts.bond.break_cap_len * mono_size
    text_gap = opts.bond.break_text_gap_t * mono_size
    text_offset = opts.bond.break_text_gap_n * mono_size

    # endpoints of the main perpendicular line
    top_x = mx + nx * half_main
    top_y = my + ny * half_main
    bot_x = mx - nx * half_main
    bot_y = my - ny * half_main
    peptide_n = opts.bond.peptide_break_text_offset_n * mono_size
    peptide_t = opts.bond.peptide_break_text_offset_t * mono_size

    arts = []
    color = opts.bond.ion_color
    lw = opts.bond.linewidth
    fs = text_scale if text_scale is not None else opts.runtime.gly_text_pt

    # main perpendicular line
    main_line = Line2D([bot_x, top_x],[bot_y, top_y],
                       color=color, linewidth=lw, zorder=6,)
    ax.add_line(main_line)
    arts.append(main_line)

    # cap at reducing-end side: toward parent
    # short line parallel to bond
    if Y_text:
        if peptide_text_mode:
            # flip cap direction for peptide rendering
            red_cap = Line2D([bot_x, bot_x + tx * half_cap],
                             [bot_y, bot_y + ty * half_cap], color=color,
                             linewidth=lw, zorder=6,)
        else:
            red_cap = Line2D([bot_x - tx * half_cap, bot_x],
                [bot_y - ty * half_cap, bot_y], color=color,
                             linewidth=lw, zorder=6,)

        ax.add_line(red_cap)
        arts.append(red_cap)

        if peptide_text_mode:
            yx = bot_x - nx * peptide_n - tx * peptide_t
            yy = bot_y - ny * peptide_n - ty * peptide_t
        else:
            yx = bot_x - tx * text_gap - nx * text_offset
            yy = bot_y - ty * text_gap - ny * text_offset

        arts.append(ax.text(
            yx, yy, _format_ion_label(Y_text),
            fontsize=fs, color=color, ha="center", va="center",
            rotation=text_rotation, zorder=7,
        ))

    # cap at non-reducing-end side: toward child
    if B_text:
        if peptide_text_mode:
            # flip cap direction for peptide rendering
            nonred_cap = Line2D(
                [top_x - tx * half_cap, top_x],
                [top_y - ty * half_cap, top_y],
                color=color,
                linewidth=lw,
                zorder=6,
            )
        else:
            nonred_cap = Line2D(
                [top_x, top_x + tx * half_cap],
                [top_y, top_y + ty * half_cap],
                color=color,
                linewidth=lw,
                zorder=6,
            )

        ax.add_line(nonred_cap)
        arts.append(nonred_cap)

        if peptide_text_mode:
            bx = top_x + nx * peptide_n + tx * peptide_t
            by = top_y + ny * peptide_n + ty * peptide_t
        else:
            bx = top_x + tx * text_gap + nx * text_offset
            by = top_y + ty * text_gap + ny * text_offset

        arts.append(ax.text(
            bx, by, _format_ion_label(B_text),
            fontsize=fs, color=color, ha="center", va="center",
            rotation=text_rotation, zorder=7,
        ))

    return arts


def _draw_end_label(ax, tree, xy_pos, opts: DrawOptions):
    """Draw the reducing-end connection, root anomer, and optional end label.

    The root anomeric configuration is part of the linkage specification, not a
    reducing-end modification.  Therefore ``a?-?``/``b?-?`` are rendered with
    the same typography and positioning logic as ordinary glycosidic linkage
    labels.  An unspecified root linkage (``??-?`` -> ``??``) adds no anomeric
    text.  A chemical/end label such as Asn or Cer remains a separate annotation
    beyond the reducing-end bond.
    """
    root = tree.root
    root_code = str(getattr(getattr(root, "bond", None), "code", "") or "")
    root_bond = getattr(root, "bond", None)
    has_numeric_ptype = (
        str(getattr(root_bond, "style", "single")).lower() == "ptype"
        and getattr(root_bond, "ptype_donor_position", None) is not None
    )
    has_root_linkage_label = (
        opts.bond.linkage_display.lower() != "none"
        and (root_code[:1] in {"a", "b"} or has_numeric_ptype)
    )

    label = getattr(tree, "end_label", None)
    show_end_label = bool(label) and opts.end_label.show_end_label

    # A completely unspecified free reducing end has no terminal bond/label.
    if not has_root_linkage_label and not show_end_label:
        return None

    x, y = xy_pos[id(root)]
    orientation = opts.glycan_layout.orientation.lower()
    mono_size = _mono_size(opts)

    if orientation == "left":
        stub_len = 0.35 * opts.glycan_layout.grid_dx
        if has_root_linkage_label:
            stub_len = max(stub_len, 2.0 * opts.bond.text_ratio * mono_size)
        x1 = x + 0.5 * mono_size
        y1 = y
        x2 = x1 + stub_len
        y2 = y

        tx = x2 + opts.end_label.gap
        ty = y
        ha, va = "left", "center"
    else:
        stub_len = 0.28 * opts.glycan_layout.grid_dy
        if has_root_linkage_label:
            stub_len = max(stub_len, 2.0 * opts.bond.text_ratio * mono_size)
        x1 = x
        y1 = y - 0.5 * mono_size
        x2 = x
        y2 = y1 - stub_len

        tx = x
        ty = y2 - opts.end_label.gap
        ha, va = "center", "top"

    # Draw the terminal reducing-end bond whenever either the anomer or an end
    # label is being shown.
    style = str(getattr(getattr(root, "bond", None), "style", "single")).lower()
    if style in {"dash", "ptype"}:
        bond_artists = _draw_bond(ax, (x1, y1), (x2, y2), root, opts)
        arts = bond_artists if isinstance(bond_artists, list) else [bond_artists]
        for artist in arts:
            if isinstance(artist, Line2D):
                artist.set_zorder(4)
    else:
        stub = Line2D(
            [x1, x2], [y1, y2],
            color=opts.bond.color,
            linewidth=opts.bond.linewidth,
            zorder=4,
        )
        ax.add_line(stub)
        arts = [stub]

    break_artists = _draw_bond_break_symbol(
        ax,
        parent_xy=(x2, y2),
        child_xy=(x1, y1),
        child_node=(
            root
            if getattr(root, "bond", None) is not None
            else SimpleNamespace(bond=root)
        ),
        opts=opts,
    )
    arts.extend(break_artists)

    if has_root_linkage_label:
        # Treat the root residue as the child of an imaginary reducing-side
        # partner so the existing linkage-label renderer supplies the same
        # linkage font, offset, and orientation used on normal bonds.
        root_linkage = _draw_linkage_label(
            ax,
            parent_xy=(x2, y2),
            child_xy=(x1, y1),
            child_node=root,
            opts=opts,
            anomer_only=True,
            label_frac=0.75,
        )
        if root_linkage is not None:
            arts.append(root_linkage)

    if show_end_label:
        txt = ax.text(
            tx, ty, str(label),
            fontsize=opts.runtime.end_label_pt,
            fontweight=opts.end_label.fontweight,
            color=opts.end_label.color,
            ha=ha, va=va, zorder=7,
        )
        arts.append(txt)

    return arts


def _draw_adduct_bracket(ax, bbox, adduct, opts: DrawOptions):
    if not opts.adduct.show_adduct or adduct is None or bbox is None:
        return []

    text = getattr(adduct, "text", None)
    if not text:
        return []

    xmin, xmax, ymin, ymax = bbox

    y0 = ymin - opts.adduct.height_pad
    y1 = ymax + opts.adduct.height_pad

    left_x = xmin - opts.adduct.bracket_gap
    right_x = xmax + opts.adduct.bracket_gap
    arm = opts.adduct.arm_length

    arts = []

    # left inward-facing bracket
    arts.append(Line2D([left_x, left_x], [y0, y1],
                       color=opts.adduct.color,
                       linewidth=opts.adduct.linewidth, zorder=4))
    arts.append(Line2D([left_x, left_x + arm], [y1, y1],
                       color=opts.adduct.color,
                       linewidth=opts.adduct.linewidth, zorder=4))
    arts.append(Line2D([left_x, left_x + arm], [y0, y0],
                       color=opts.adduct.color,
                       linewidth=opts.adduct.linewidth, zorder=4))

    # right inward-facing bracket
    arts.append(Line2D([right_x, right_x], [y0, y1],
                       color=opts.adduct.color,
                       linewidth=opts.adduct.linewidth, zorder=4))
    arts.append(Line2D([right_x - arm, right_x], [y1, y1],
                       color=opts.adduct.color,
                       linewidth=opts.adduct.linewidth, zorder=4))
    arts.append(Line2D([right_x - arm, right_x], [y0, y0],
                       color=opts.adduct.color,
                       linewidth=opts.adduct.linewidth, zorder=4))

    for a in arts:
        ax.add_line(a)

    t = ax.text(
        right_x + opts.adduct.text_gap, 0.5 * (y0 + y1),
        _format_adduct_text(text), fontsize=opts.runtime.adduct_text_pt,
        color=opts.adduct.color, ha="left", va="center", zorder=7,)
    arts.append(t)
    return arts


# -------------------------------------------------------------------------
# Repeat and variable drawing helpers
# -------------------------------------------------------------------------

def _has_star_substituent(mono) -> bool:
    """Return True if a monosaccharide has a positional ambiguity marker."""
    for sub in getattr(mono, "substituents", []) or []:
        text = str(getattr(sub, "text", "")).strip()
        if text.startswith("*"):
            return True
    return False


def _star_markers(mono) -> List[str]:
    """Return all ``*`` markers stored as substituents on a monosaccharide."""
    out = []
    for sub in getattr(mono, "substituents", []) or []:
        text = str(getattr(sub, "text", "")).strip()
        if text.startswith("*"):
            out.append(text)
    return out


def _variable_marker(var) -> Optional[str]:
    """Return the first positional marker on a Variable monosaccharide."""
    markers = _star_markers(getattr(var, "mono", None))
    return markers[0] if markers else None


def _find_nodes_with_marker(root, marker: str) -> List[Any]:
    """Find tree nodes containing a matching positional marker substituent."""
    found = []

    def walk(node):
        if marker in _star_markers(getattr(node, "mono", None)):
            found.append(node)
        for ch in getattr(node, "children", []) or []:
            walk(ch)

    if root is not None:
        walk(root)
    return found


def _node_marker_position(node, marker: str) -> str:
    """Return U/D/C position for a marker substituent on a tree node."""
    for sub in getattr(getattr(node, "mono", None), "substituents", []) or []:
        if str(getattr(sub, "text", "")).strip() == marker:
            return (getattr(sub, "position", "U") or "U").upper()
    return "U"


def _mono_without_star_substituents(mono):
    """Return a shallow mono-like copy with ``*`` substituents removed.

    Variable residues are drawn outside the main glycan bracket.  The ``*``
    marker is drawn on the bond to the following Blank dot, so it should not
    also appear above the detached variable symbol.
    """
    try:
        import copy
        m = copy.copy(mono)
        m.substituents = [
            sub for sub in (getattr(mono, "substituents", []) or [])
            if not str(getattr(sub, "text", "")).strip().startswith("*")
        ]
        return m
    except Exception:
        return mono


def _text_bbox_estimate(x, y, text, mono_size, width_per_char=0.18, height=0.34):
    """Small data-space bbox estimate for text labels."""
    n = max(1, len(str(text)))
    half_w = max(0.35 * mono_size, width_per_char * mono_size * n)
    half_h = height * mono_size
    return (x - half_w, x + half_w, y - half_h, y + half_h)


def _draw_square_bracket(ax, x, y0, y1, arm, color="black", linewidth=1.5,
                         direction="right", zorder=4):
    """Draw a square bracket and return artists plus bbox.

    Args:
        direction: ``"right"`` makes arms point to the right; ``"left"``
            makes arms point to the left.
    """
    sign = 1.0 if direction == "right" else -1.0
    arts = [
        Line2D([x, x], [y0, y1], color=color, linewidth=linewidth, zorder=zorder),
        Line2D([x, x + sign * arm], [y1, y1], color=color, linewidth=linewidth, zorder=zorder),
        Line2D([x, x + sign * arm], [y0, y0], color=color, linewidth=linewidth, zorder=zorder),
    ]
    for a in arts:
        ax.add_line(a)
    bbox = (min(x, x + sign * arm), max(x, x + sign * arm), min(y0, y1), max(y0, y1))
    return arts, bbox


def _draw_repeat_marker(ax, parent_xy, child_xy, child_node,
                        child_child_xy, opts: DrawOptions):
    """Draw repeat-start and repeat-end brackets.

    RS is drawn between child and child's child.
    RE is drawn between parent and parent's parent.
    Falls back gracefully if either neighboring node is missing.
    """
    bond = getattr(child_node, "bond", None)
    if bond is None:
        return [], None

    repeat_start = bool(getattr(bond, "repeat_start", False))
    repeat_end = getattr(bond, "repeat_end", None)

    if not repeat_start and not repeat_end:
        return [], None

    mono_size = _mono_size(opts)
    h = 0.95 * mono_size
    arm = 0.22 * mono_size
    color = getattr(opts.bond, "color", "black")
    lw = getattr(opts.bond, "linewidth", 1.5)
    fs = getattr(opts.runtime, "bond_text_pt", 10.0)

    arts = []
    bboxes = []

    def unit_vectors(a_xy, b_xy):
        x1, y1 = a_xy
        x2, y2 = b_xy
        dx = x2 - x1
        dy = y2 - y1
        L = (dx * dx + dy * dy) ** 0.5
        if L == 0:
            return None
        tx, ty = dx / L, dy / L
        nx, ny = -ty, tx
        return tx, ty, nx, ny

    def draw_bracket_between(a_xy, b_xy, label=None, arms_toward="a",
                             label_below=False, center_fraction=0.5):
        vecs = unit_vectors(a_xy, b_xy)
        if vecs is None:
            return

        tx, ty, nx, ny = vecs

        f = float(center_fraction)
        cx = (1.0 - f) * a_xy[0] + f * b_xy[0]
        cy = (1.0 - f) * a_xy[1] + f * b_xy[1]

        ax1 = cx - nx * h / 2
        ay1 = cy - ny * h / 2
        ax2 = cx + nx * h / 2
        ay2 = cy + ny * h / 2

        # a -> b tangent. Toward a = negative tangent; toward b = positive.
        sign = -1.0 if arms_toward == "a" else 1.0

        line = Line2D([ax1, ax2], [ay1, ay2], color=color, linewidth=lw, zorder=5)
        cap1 = Line2D([ax1, ax1 + sign * tx * arm],
                      [ay1, ay1 + sign * ty * arm],
                      color=color, linewidth=lw, zorder=5)
        cap2 = Line2D([ax2, ax2 + sign * tx * arm],
                      [ay2, ay2 + sign * ty * arm],
                      color=color, linewidth=lw, zorder=5)

        for a in (line, cap1, cap2):
            ax.add_line(a)
            arts.append(a)

        bboxes.append((
            min(ax1, ax2) - arm,
            max(ax1, ax2) + arm,
            min(ay1, ay2) - arm,
            max(ay1, ay2) + arm,))

        if label:
            label_side = -1.0 if label_below else 1.0
            lx = cx + label_side * nx * (0.74 * mono_size)
            ly = cy + label_side * ny * (0.74 * mono_size)
            txt = ax.text(lx, ly, str(label), fontsize=fs,
                          color=color, ha="center", va="center",
                          zorder=7,)
            arts.append(txt)
            bboxes.append(_text_bbox_estimate(lx, ly, label, mono_size))

    rs_fraction = 0.47
    re_fraction = 0.47

    # RS: between the child and child's child.
    if repeat_start:
        if child_child_xy is not None:
            draw_bracket_between(child_xy, child_child_xy, label=None, arms_toward="a", center_fraction=rs_fraction)
        else:
            # fallback: put just beyond child on terminal-facing side
            vecs = unit_vectors(parent_xy, child_xy)
            if vecs is not None:
                tx, ty, _, _ = vecs
                pseudo = (child_xy[0] + 1.3 * tx * mono_size, child_xy[1] + 1.3 * ty * mono_size)
                draw_bracket_between(child_xy, pseudo, label=None, arms_toward="a")

    # RE: between parent and parent's parent.
    if repeat_end:
        if parent_xy is not None:
            draw_bracket_between(child_xy, parent_xy, label=repeat_end, arms_toward="a",
                                 label_below=True, center_fraction=re_fraction)
        else:
            # fallback: just after parent, on reducing end
            vecs = unit_vectors(child_xy, parent_xy)
            if vecs is not None:
                tx, ty, _, _ = vecs
                pseudo = (parent_xy[0] + 1.3 * tx * mono_size, parent_xy[1] + 1.3 * ty * mono_size,)
                draw_bracket_between(parent_xy, pseudo, label=repeat_end, arms_toward="a",
                                     label_below=True)

    return arts, _merge_bboxes(*bboxes)


def _draw_variable_symbol_with_blank(ax, var, var_xy, blank_xy, opts: DrawOptions):
    """Draw one detached variable residue connected to a Blank dot.

    The variable entry is drawn before the bracketed core glycan as:
    variable monosaccharide -- Blank.  Linkage, positional marker, and mixture
    count are rendered on the bond to Blank.
    """
    mono_size = _mono_size(opts)
    arts = []
    bboxes = []

    var_mono = _mono_without_star_substituents(getattr(var, "mono", None))

    gly_text_scale_for_draw_mono = _safe_div(opts.runtime.gly_text_pt, mono_size, 1.0)
    center_ratio_for_draw_mono = _safe_div(
        opts.runtime.center_text_pt,
        opts.runtime.gly_text_pt,
        opts.mono.center_text_ratio,
    )
    char_text_scale_for_draw_mono = _safe_div(opts.runtime.char_text_pt, mono_size, 1.0)

    v_info = _draw_mono_with_background(
        opts=opts,
        ax=ax,
        mono=var_mono,
        x=var_xy[0],
        y=var_xy[1],
        size=mono_size,
        linewidth=opts.mono.linewidth,
        rotation=opts.mono.rotation,
        edgecolor=opts.mono.edgecolor,
        color=opts.mono.color,
        draw_subs=True,
        gly_text_scale=gly_text_scale_for_draw_mono,
        center_text_ratio=center_ratio_for_draw_mono,
        subs_fontweight=opts.mono.subs_fontweight,
        center_fontweight=opts.mono.center_fontweight,
        char_text_scale=char_text_scale_for_draw_mono,
        char_fontweight=opts.mono.char_fontweight,
        char_color=opts.mono.char_color,
        char_background_color=opts.mono.char_background_color,
        char_background_pad=opts.mono.char_background_pad,
        orientation=opts.glycan_layout.orientation,
        zorder=2,
    )
    arts.extend(v_info.artists)
    bboxes.append(v_info.bbox_total)

    # Draw the Blank dot smaller than normal so it functions as an attachment
    # placeholder rather than a glycan residue.
    blank_size = 0.48 * mono_size
    b_info = _draw_mono_with_background(
        opts=opts,
        ax=ax,
        mono="Blank",
        x=blank_xy[0],
        y=blank_xy[1],
        size=blank_size,
        linewidth=opts.mono.linewidth,
        rotation=opts.mono.rotation,
        edgecolor=opts.mono.edgecolor,
        color=opts.mono.color,
        draw_subs=False,
        gly_text_scale=gly_text_scale_for_draw_mono,
        center_text_ratio=center_ratio_for_draw_mono,
        subs_fontweight=opts.mono.subs_fontweight,
        center_fontweight=opts.mono.center_fontweight,
        char_text_scale=char_text_scale_for_draw_mono,
        char_fontweight=opts.mono.char_fontweight,
        char_color=opts.mono.char_color,
        char_background_color=opts.mono.char_background_color,
        char_background_pad=opts.mono.char_background_pad,
        orientation=opts.glycan_layout.orientation,
        zorder=2,
    )
    arts.extend(b_info.artists)
    bboxes.append(b_info.bbox_total)

    line = Line2D([var_xy[0], blank_xy[0]], [var_xy[1], blank_xy[1]],
                  color=opts.bond.color, linewidth=opts.bond.linewidth, zorder=1)
    ax.add_line(line)
    arts.append(line)
    bboxes.append((min(var_xy[0], blank_xy[0]), max(var_xy[0], blank_xy[0]),
                   min(var_xy[1], blank_xy[1]), max(var_xy[1], blank_xy[1])))

    # Bond labels: linkage + positional marker above; mixture below.
    x1, y1 = var_xy
    x2, y2 = blank_xy
    dx = x2 - x1
    dy = y2 - y1
    L = (dx * dx + dy * dy) ** 0.5 or 1.0
    tx, ty = dx / L, dy / L
    nx, ny = -ty, tx
    mx = 0.5 * (x1 + x2)
    my = 0.5 * (y1 + y2)

    marker = _variable_marker(var)
    code = getattr(getattr(var, "bond", None), "code", None)
    code = code if code and code != "??" else None
    top_parts = []
    if code:
        top_parts.append(str(code).replace("a", "α ", 1).replace("b", "β ", 1))
    if marker:
        top_parts.append(str(marker))

    top_label = " ".join(top_parts)
    if top_label:
        lx = mx + nx * 0.42 * mono_size
        ly = my + ny * 0.42 * mono_size
        txt = ax.text(lx, ly, top_label, fontsize=opts.runtime.bond_text_pt,
                      fontweight=getattr(opts.bond, "text_fontweight", "normal"),
                      color=opts.bond.color, ha="center", va="center", zorder=7)
        arts.append(txt)
        bboxes.append(_text_bbox_estimate(lx, ly, top_label, mono_size))

    mixture = getattr(var, "mixture", None)
    if mixture:
        lx = mx - nx * 0.42 * mono_size
        ly = my - ny * 0.42 * mono_size
        txt = ax.text(lx, ly, str(mixture), fontsize=opts.runtime.bond_text_pt,
                      fontweight=getattr(opts.bond, "text_fontweight", "normal"),
                      color=opts.bond.color, ha="center", va="center", zorder=7)
        arts.append(txt)
        bboxes.append(_text_bbox_estimate(lx, ly, str(mixture), mono_size))

    return arts, _merge_bboxes(*bboxes)


def _draw_variable_core_bracket(ax, bbox, opts: DrawOptions):
    """Draw the square bracket enclosing the normal glycan core."""
    if bbox is None:
        return [], None, None

    xmin, xmax, ymin, ymax = bbox
    mono_size = _mono_size(opts)
    color = getattr(opts.bond, "color", "black")
    lw = getattr(opts.bond, "linewidth", 1.5)

    orientation = opts.glycan_layout.orientation.lower()
    if orientation == "up":
        # For now, keep variable brackets left of the displayed core even in
        # vertical glycan orientation. This preserves the same visual grammar
        # used for left-oriented drawings.
        pass

    x = xmin - 0.42 * mono_size
    y0 = ymin - 0.22 * mono_size
    y1 = ymax + 0.22 * mono_size
    arm = 0.20 * mono_size
    arts, br_bbox = _draw_square_bracket(ax, x, y0, y1, arm,
                                         color=color, linewidth=lw,
                                         direction="right", zorder=4)
    return arts, br_bbox, x


def _draw_variables(ax, tree, xy_pos, opts: DrawOptions, bbox=None):
    """Draw detached variable entries before a bracketed core glycan.

    Variable residues are not inserted at each possible glycan position.  They
    are drawn as separate entries to the left of the bracketed core, using a
    Blank dot as the attachment placeholder.  Any ``*`` markers already present
    on the main glycan remain visible because draw_mono.py renders them as
    ordinary substituents.
    """
    variables = list(getattr(tree, "variables", []) or [])
    if not variables:
        return [], bbox

    arts = []
    bboxes = [bbox] if bbox is not None else []
    mono_size = _mono_size(opts)

    # Draw bracket around the ordinary glycan core first.
    bracket_arts, bracket_bbox, bracket_x = _draw_variable_core_bracket(ax, bbox, opts)
    arts.extend(bracket_arts)
    bboxes.append(bracket_bbox)

    if bracket_x is None:
        root_xy = xy_pos[id(tree.root)]
        bracket_x = root_xy[0] - 1.5 * mono_size
        center_y = root_xy[1]
    else:
        xmin, xmax, ymin, ymax = bbox
        center_y = 0.5 * (ymin + ymax)

    n = len(variables)
    step_y = 1.05 * opts.glycan_layout.grid_dy
    if n == 1:
        ys = [center_y]
    else:
        start = center_y + 0.5 * step_y * (n - 1)
        ys = [start - i * step_y for i in range(n)]

    blank_x = bracket_x - 0.70 * mono_size
    var_x = blank_x -2.7 * mono_size

    for var, y in zip(variables, ys):
        var_arts, var_bbox = _draw_variable_symbol_with_blank(
            ax=ax,
            var=var,
            var_xy=(var_x, y),
            blank_xy=(blank_x, y),
            opts=opts,
        )
        arts.extend(var_arts)
        bboxes.append(var_bbox)

    return arts, _merge_bboxes(*bboxes)


# -------------------------------------------------------------------------
# Main public function
# -------------------------------------------------------------------------

def layout_glycan_tree(tree, opts: DrawOptions):
    """Assign final drawing coordinates for a parsed glycan tree."""
    add_perpendicular_placements(tree.root, opts)

    grid_pos = _assign_grid_positions_left(tree.root, opts)
    refined_grid_pos = _resolve_collisions_from_root(tree.root, grid_pos)
    refined_grid_pos = _expand_perpendicular_bonds(
        tree.root,
        grid_pos,
        refined_grid_pos,
        opts.glycan_layout.perpendicular_spacing_scale,
    )

    left_xy_pos = {nid: (gx * opts.glycan_layout.grid_dx,
                         gy * opts.glycan_layout.grid_dy,)
                   for nid, (gx, gy) in refined_grid_pos.items()}

    if opts.glycan_layout.orientation.lower() == "up":
        xy_pos = {nid: (y, -x) for nid, (x, y) in left_xy_pos.items()}
    else:
        xy_pos = left_xy_pos

    return refined_grid_pos, xy_pos


def draw_positioned_glycan_tree(ax, tree, adduct, refined_grid_pos, xy_pos,
                                opts: DrawOptions, collect_artists: bool = False):
    """Draw a parsed glycan tree using precomputed coordinates."""
    all_bboxes = []
    artists = []
    mono_infos = {}
    node_positions = {}

    def add_artist(a):
        if not collect_artists or a is None:
            return
        if isinstance(a, (list, tuple)):
            for item in a:
                add_artist(item)
        else:
            artists.append(a)

    def draw_edges(node):
        pxy = xy_pos[id(node)]

        for ch in node.children:
            cxy = xy_pos[id(ch)]

            child_child = ch.children[0] if getattr(ch, "children", None) else None
            ccxy = xy_pos[id(child_child)] if child_child is not None else None

            add_artist(_draw_bond(ax, pxy, cxy, ch, opts))
            add_artist(_draw_linkage_label(ax, pxy, cxy, ch, opts))
            add_artist(_draw_bond_break_symbol(ax, pxy, cxy, ch, opts))
            add_artist(_draw_cross_ring_break_symbol(ax, cxy, pxy, ch, opts))

            repeat_arts, repeat_bbox = _draw_repeat_marker(
                ax=ax,
                parent_xy=pxy,
                child_xy=cxy,
                child_node=ch,
                child_child_xy=ccxy,
                opts=opts,
            )
            add_artist(repeat_arts)

            if repeat_bbox is not None:
                all_bboxes.append(repeat_bbox)

            draw_edges(ch)

    def draw_nodes(node):
        x, y = xy_pos[id(node)]
        gx, gy = refined_grid_pos[id(node)]

        mono_size = _mono_size(opts)
        gly_text_scale = _safe_div(opts.runtime.gly_text_pt, mono_size, 1.0)
        center_ratio = _safe_div(
            opts.runtime.center_text_pt,
            opts.runtime.gly_text_pt,
            opts.mono.center_text_ratio,
        )
        char_text_scale = _safe_div(opts.runtime.char_text_pt, mono_size, 1.0)

        m_info = _draw_mono_with_background(
            opts=opts,
            ax=ax,
            mono=node.mono,
            x=x,
            y=y,
            size=mono_size,
            linewidth=opts.mono.linewidth,
            rotation=opts.mono.rotation,
            edgecolor=opts.mono.edgecolor,
            color=opts.mono.color,
            draw_subs=True,
            gly_text_scale=gly_text_scale,
            center_text_ratio=center_ratio,
            subs_fontweight=opts.mono.subs_fontweight,
            center_fontweight=opts.mono.center_fontweight,
            char_text_scale=char_text_scale,
            char_fontweight=opts.mono.char_fontweight,
            char_color=opts.mono.char_color,
            char_background_color=opts.mono.char_background_color,
            char_background_pad=opts.mono.char_background_pad,
            orientation=opts.glycan_layout.orientation,
        )

        node_positions[id(node)] = NodeLayout(node=node, grid_x=gx, grid_y=gy, x=x, y=y)
        mono_infos[id(node)] = m_info
        all_bboxes.append(m_info.bbox_total if m_info.bbox_total is not None else m_info.bbox_symbol)
        add_artist(m_info.artists)

        for ch in node.children:
            draw_nodes(ch)

    root_xy = xy_pos[id(tree.root)]
    add_artist(_draw_cross_ring_break_symbol(ax, root_xy, None, tree.root, opts))

    draw_edges(tree.root)
    draw_nodes(tree.root)

    end_label_artists = _draw_end_label(ax, tree, xy_pos, opts)
    add_artist(end_label_artists)

    bbox = _merge_bboxes(*all_bboxes)

    variable_artists, bbox = _draw_variables(ax, tree, xy_pos, opts, bbox=bbox)
    add_artist(variable_artists)

    orientation = opts.glycan_layout.orientation.lower()
    if end_label_artists is not None and bbox is not None:
        xmin, xmax, ymin, ymax = bbox
        if orientation == "left":
            xmax += 0.9
        else:
            ymin -= 0.7
        bbox = (xmin, xmax, ymin, ymax)

    adduct_arts = _draw_adduct_bracket(ax, bbox, adduct, opts)
    add_artist(adduct_arts)

    if adduct_arts and bbox is not None:
        xmin, xmax, ymin, ymax = bbox
        xmin -= opts.adduct.bracket_gap + opts.adduct.arm_length
        xmax += opts.adduct.bracket_gap + opts.adduct.arm_length + opts.adduct.text_gap + 0.8
        bbox = (xmin, xmax, ymin, ymax)

    return bbox, artists, node_positions, mono_infos


def draw_glycan(iupac_string: str, opts: Optional[DrawOptions] = None, ax=None,
                 title: Optional[str] = None, fragment_payload=None,
                 adduct_text: Optional[str] = None):
    """Render a glycan as an SNFG diagram.

    This is the primary entry point for glycan visualization. The
    function parses the glycan structure, assigns topology-based grid
    positions, resolves branch collisions, converts coordinates into
    drawing space, and renders all graphical elements.

    Supported features include monosaccharides, glycosidic bonds,
    linkage labels, substituents, repeat units, variable residues,
    adducts, glycopeptide annotations, and glycomics fragmentation
    markers (A/B/X/Y ions).

    Rendering is performed using a two-pass strategy. The first pass
    determines geometry and bounding boxes, while the second pass
    redraws the figure using finalized font sizes and axis limits.

    Args:
        glycan: Glycan string in supported IUPAC notation or parsed
            glycan object.
        opts: Drawing options controlling layout and appearance.
        **kwargs: Optional drawing parameter overrides.

    Returns:
        Tuple containing:
            fig: Matplotlib figure.
            ax: Matplotlib axes.
            info: Rendering metadata including residue coordinates
                and bounding-box information.
    """

    if opts is None:
        opts = DrawOptions()
    opts = _resolve_background(opts)

    obj = parse_glycan(iupac_string)
    tree = obj.glycan
    adduct = _adduct_object(obj.adduct, adduct_text)
    _apply_fragment_payload_to_tree(tree.root if tree is not None else None, fragment_payload)
    if tree is not None and fragment_payload:
        reducing_end_label = fragment_payload.get("reducing_end_label")
        if reducing_end_label == "red" and tree.root is not None:
            tree.end_label = None
            substituents = tree.root.mono.substituents
            if not any(
                sub.text == "o" and sub.position == "C" and sub.italic
                for sub in substituents
            ):
                substituents.append(Substituent("o", position="C", italic=True))
        elif reducing_end_label:
            tree.end_label = str(reducing_end_label)

    if tree is None or tree.root is None:
        raise ValueError("Could not parse glycan or parsed tree is empty.")

    if ax is None:
        fig, ax = plt.subplots(figsize=opts.figure.figsize, dpi=opts.figure.dpi)
    else:
        fig = ax.figure

    if opts.figure.background:
        fig.patch.set_facecolor(opts.figure.background)
        ax.set_facecolor(opts.figure.background)

    orientation = opts.glycan_layout.orientation.lower()
    if orientation not in {"left", "up"}:
        raise ValueError("opts.glycan_layout.orientation must be 'left' or 'up'")
    refined_grid_pos, xy_pos = layout_glycan_tree(tree, opts)

    info = GlycanRenderInfo(tree=tree, adduct=adduct)


    def draw_scene(collect_artists: bool = False):
        """
        Draw the full glycan once and return bbox/artists/info. Uses draw_edge and
        draw_node in draw_positioned_glycan_tree
        """
        bbox, artists, node_positions, mono_infos = draw_positioned_glycan_tree(
            ax=ax, tree=tree, adduct=adduct, refined_grid_pos=refined_grid_pos,
            xy_pos=xy_pos, opts=opts, collect_artists=collect_artists,)
        return bbox, artists, node_positions, mono_infos

    # ------------------------------------------------------------------
    # Pass 1: provisional geometry to determine axis limits
    # ------------------------------------------------------------------
    _set_provisional_runtime_scale(opts)
    bbox, provisional_artists, _, _ = draw_scene(collect_artists=True)

    if bbox is not None:
        xmin, xmax, ymin, ymax = bbox
        ax.set_xlim(xmin - opts.glycan_layout.left_margin, xmax + opts.glycan_layout.right_margin)
        ax.set_ylim(ymin - opts.glycan_layout.bottom_margin, ymax + opts.glycan_layout.top_margin)

    if opts.figure.equal_aspect:
        ax.set_aspect("equal", adjustable="box")

    # Now that limits are known, compute final point sizes from pixels.
    _update_runtime_scale(ax, opts)

    # Remove pass-1 artists before final redraw.
    for artist in provisional_artists:
        try:
            artist.remove()
        except Exception:
            pass

    # ------------------------------------------------------------------
    # Pass 2: final draw with runtime pixel-aware sizes
    # ------------------------------------------------------------------
    bbox, _, node_positions, mono_infos = draw_scene(collect_artists=False)

    info.node_positions = node_positions
    info.mono_infos = mono_infos
    info.bbox = bbox

    # Keep the original axis limits from pass 1. This is deliberate:
    # changing limits after computing runtime font sizes would change the
    # pixel/data conversion and create a moving target.
    if opts.figure.equal_aspect:
        ax.set_aspect("equal", adjustable="box")

    if opts.figure.axis_off:
        ax.axis("off")

    if title:
        ax.set_title(title, **({"color": "white"} if opts.figure.background_mode == "dark" else {}))

    # Keep axes geometry fixed after calculating pixel-aware font sizes.
    # CLI and web exporters already crop with bbox_inches="tight".

    return fig, ax, info


def draw_glycan_fragment(fragment_row, opts: Optional[DrawOptions] = None,
                         ax=None, title: Optional[str] = None):
    """Draw one theoretical glycan-fragment DataFrame row.

    ``fragment_row`` may be a pandas Series or mapping returned by
    ``generate_glycan_theoretical_df``. The intact IUPAC structure is drawn and
    all glycosidic/cross-ring cleavages from ``drawing_payload`` are overlaid.
    """
    row = fragment_row.to_dict() if hasattr(fragment_row, "to_dict") else dict(fragment_row)
    source = row.get("draw_input") or row.get("original") or row.get("glycan_iupac")
    if not source:
        raise ValueError("fragment_row does not contain glycan_iupac/draw_input.")
    payload = row.get("drawing_payload") or {}
    adduct_text = payload.get("adduct_text")
    if title is None:
        title = str(row.get("type") or row.get("fragment") or "Glycan fragment")
    return draw_glycan(
        source,
        opts=opts,
        ax=ax,
        title=title,
        fragment_payload=payload,
        adduct_text=adduct_text,
    )


if __name__ == "__main__":
    opts = DrawOptions()
    opts.glycan_layout.orientation = "left"

    # ---------------------------------------------------------
    #  SNFG test cases
    # ---------------------------------------------------------

    xlsx_file = Path("../../../data/drawglycan.xlsx")
    df = pd.read_excel(xlsx_file, header=None, sheet_name='Sheet1')
    test_cases = (df.iloc[1:, 0].dropna().astype(str).tolist())
    print(f"Loaded {len(test_cases)} test cases")

    for i, glycan in enumerate(test_cases):
        try:
            print(glycan)
            fig, ax, info = draw_glycan(glycan, opts=opts)
            ax.set_title(f"Test {i}")
            plt.show()
        except Exception as e:
            print(f"FAILED test {i}")
            print(glycan)
            print(e)

    # -------------------------------------------------------
    # Test cases
    # -------------------------------------------------------
    breakage=('Neu5Ac(a6 -B"B5")Gal(b4 -Y"Y6")GlcNAc(b2 -A"0,2A4")Man(a6)'
              '[Gal(b4 -X"2,4X3")GlcNAc(b2)Man(a3)]Man(b4)GlcNAc(b4)GlcNAc(b)Asn(-CHAR)')
    fig, ax, info = draw_glycan(breakage, opts=opts)
    ax.set_title("Test — N-glycan bond breakage")
    plt.show()

    s0 = ('Neu5,9Ac(a2-6)Gal3S(b1-4 -D "6S")GlcNAc(b1-2)Man(a1-3)'
          '[Neu5Ac(a2-6)Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]'
          'Man(b1-4)GlcNAc(b1-4)[Fuc(a1-6)]GlcNAc(b?-?)Asn')

    fig, ax, info = draw_glycan(s0, opts=opts)
    ax.set_title("Test 0 — biantennary N-glycan + Asn")
    plt.show()

    # ------------------------------------------------------------
    # Test 1: biantennary N-glycan + Asn
    # ------------------------------------------------------------
    s1 = ('Neu5Ac(a6 -U "9Ac")Gal(b4)GlcNAc(b2)Man(a6)'
          '[Gal(b4 -U "3S")GlcNAc(b2)Man(a3)]'
          'Man(b4)GlcNAc(b4)[Fuc(a6)]GlcNAc(b?)Asn')

    opts.glycan_layout.orientation = "left"
    fig, ax, info = draw_glycan(s1, opts=opts)
    ax.set_title("Test 1 — Biantennary N-glycan + Asn")
    plt.show()

    # ------------------------------------------------------------
    # Test 2: Glc3Man9GlcNAc2-PP-Dol
    # ------------------------------------------------------------
    s2 = ('Man(a2)Man(a6)[Man(a2)Man(a3)]Man(a6)'
          '[Glc(a2)Glc(a3)Glc(a3)Man(a2)Man(a2)Man(a3)]'
          'Man(b4)GlcNAc(b4)GlcNAc(a)(-CHAR "P-P-Dol")')

    opts.glycan_layout.orientation = "left"
    fig, ax, info = draw_glycan(s2, opts=opts)
    ax.set_title("Test 2 — Glc3Man9GlcNAc2-P-P-Dol")
    plt.show()

    # ------------------------------------------------------------
    # Test 3: fragmentation annotations on glycan
    # ------------------------------------------------------------
    s3 = ('Neu5Ac(a2-6 -B "292" -Y "Y6")Gal(b1-4 -B "292" -Y "Y6")GlcNAc(b1-2)Man(a1-3)'
          '[Neu5Ac(a2-6)Gal(b1-4)GlcNAc(b1-2)Man(a1-6 -B "292")]'
          'Man(b1-4)GlcNAc(b1-4)[Fuc(a1-6 -B "292" -Y "Y6")]GlcNAc(b?-?)')

    opts.glycan_layout.orientation = "left"
    fig, ax, info = draw_glycan(s3, opts=opts)
    ax.set_title("Test 3 — Glycan fragmentation annotations")
    plt.show()

    # ------------------------------------------------------------
    # Test 4: tetra-antennary glycan + adduct
    # ------------------------------------------------------------
    s4 = ('Neu5Ac(a6)[Fuc(a3)]Gal(b4)GlcNAc(b4)[Neu5Ac(a3)Gal(b4)GlcNAc(b2)]Man(a6)[Neu5Ac(a6)Gal(b4)GlcNAc(b4)'
          '[Neu5Ac(a3)Gal(b4)GlcNAc(b2)]Man(a3)]Man(b4)GlcNAc(b4)[Fuc(a6)]GlcNAc(b?)(-ADDUCT "NH4+ H+")')

    opts.glycan_layout.orientation = "left"
    fig, ax, info = draw_glycan(s4, opts=opts)
    ax.set_title("Test 4 — Tetra-antennary glycan + adduct")
    plt.show()

    # ------------------------------------------------------------
    # Test 5: same glycan, vertical orientation
    # ------------------------------------------------------------
    opts.glycan_layout.orientation = "up"
    fig, ax, info = draw_glycan(s4, opts=opts)
    ax.set_title("Test 5 — Biantennary N-glycan (up orientation)")
    plt.show()
