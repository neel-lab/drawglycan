"""
SNFG monosaccharide renderer for matplotlib.

Algorithm overview:
    1. Normalize the input monosaccharide:
       - Accept either a plain string such as "GlcNAc" or a Monosaccharide-like
         object with `.base`, `.name`, and `.substituents`.
    2. Look up the SNFG symbol:
       - Use SNFG_TABLE to map the monosaccharide base to a shape and default
         SNFG color.
       - Resolve SNFG color names through SNFG_RGB.
    3. Draw the core SNFG symbol:
       - Dispatch to draw_shape(), which renders circles, squares, diamonds,
         triangles, stars, dots, and divided/crossed variants using matplotlib
         patches and lines.
    4. Compute symbol geometry:
       - Estimate the symbol bounding box using _symbol_bbox().
       - Derive standard anchors from the symbol bbox: center, top, bottom,
         left, and right.
    5. Draw substituent labels, if present:
       - Group substituents by position: U, D, or C.
       - Stack U/D labels away from the symbol to avoid overlap.
       - Place C labels inside the symbol, vertically or horizontally depending
         on orientation.
    6. Merge geometry:
       - Combine the symbol bbox and substituent bbox into bbox_total.
    7. Return structured metadata:
       - Return a MonoRenderInfo object containing the drawn artists, bounding
         boxes, anchors, symbol identity, and substituent positions.

Main public functions:
    draw_mono():
        Draws one SNFG monosaccharide and returns MonoRenderInfo.

    draw_shape():
        Draws the core SNFG shape for monosaccharide.

    draw_substituents():
        Draws all substituent labels for one monosaccharide.

    draw_substituent():
        Draws one substituent text label.
"""

from dataclasses import dataclass, field
from typing import Any, Dict, List, Tuple
from collections import defaultdict

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon
from matplotlib.lines import Line2D

try:
    from .SNFG_data import (
        SNFG_TABLE, SNFG_RGB, SNFG_TEXTCOLOR_CENTER, canonicalize_snfg_name)
    from .parse_IUPAC import Monosaccharide, Substituent
except ImportError:
    from SNFG_data import (
        SNFG_TABLE, SNFG_RGB, SNFG_TEXTCOLOR_CENTER, canonicalize_snfg_name)
    from parse_IUPAC import Monosaccharide, Substituent
# -----------------------------------------------------------------------------
# Rendering metadata dataclasses
# -----------------------------------------------------------------------------

@dataclass
class SubstituentRenderInfo:
    """Describe a rendered monosaccharide substituent label.

    Attributes:
        text: Label displayed for the substituent.
        position: Placement code relative to the symbol.
        xy: Label position in plotting coordinates.
    """
    text: str
    position: str
    xy: Tuple[float, float]


@dataclass
class MonoRenderInfo:
    """Describe the geometry and appearance of a rendered monosaccharide.

    Attributes:
        name: Original monosaccharide name.
        base: Canonical SNFG residue name.
        shape: SNFG symbol shape.
        color: SNFG color name.
        center: Symbol center in plotting coordinates.
        size: Symbol size in data units.
        rotation: Symbol rotation in degrees.
        bbox_symbol: Bounds of the symbol alone.
        bbox_total: Bounds including labels and substituents.
        anchors: Named connection points on the symbol.
        anchor_center: Center connection point.
        anchor_top: Top connection point.
        anchor_bottom: Bottom connection point.
        anchor_left: Left connection point.
        anchor_right: Right connection point.
    """
    name: str
    base: str
    shape: str
    color: str

    center: Tuple[float, float]
    size: float
    rotation: float

    # (xmin, xmax, ymin, ymax)
    bbox_symbol: Tuple[float, float, float, float]
    bbox_total: Tuple[float, float, float, float]

    anchors: Dict[str, Tuple[float, float]]

    anchor_center: Tuple[float, float]
    anchor_top: Tuple[float, float]
    anchor_bottom: Tuple[float, float]
    anchor_left: Tuple[float, float]
    anchor_right: Tuple[float, float]

    substituent_positions: List[SubstituentRenderInfo] = field(default_factory=list)
    artists: List[Any] = field(default_factory=list)


# -----------------------------------------------------------------------------
# Geometry helpers
# -----------------------------------------------------------------------------

def _rotate_points(points, angle_deg, origin):
    """Rotate Nx2 points around the origin by angle_deg."""
    angle = np.deg2rad(angle_deg)
    c, s = np.cos(angle), np.sin(angle)
    R = np.array([[c, -s], [s, c]])
    origin = np.asarray(origin, dtype=float)
    points = np.asarray(points, dtype=float)
    return (points - origin) @ R.T + origin


def _close_vertices(vertices):
    """Append first vertex to end for outline drawing."""
    return np.vstack([vertices, vertices[0]])


def _add_outline(ax, vertices, edgecolor, linewidth, zorder=3):
    """Draw a polygon outline."""
    vv = _close_vertices(vertices)
    line = Line2D(vv[:, 0], vv[:, 1], color=edgecolor, linewidth=linewidth, zorder=zorder)
    ax.add_line(line)
    return line


def _regular_polygon(center, radius, n_sides, rotation_deg=90.0):
    """Return vertices for a regular polygon."""
    cx, cy = center
    angles = np.linspace(0, 2 * np.pi, n_sides, endpoint=False) + np.deg2rad(rotation_deg)
    x = cx + radius * np.cos(angles)
    y = cy + radius * np.sin(angles)
    return np.column_stack([x, y])


def _star_vertices(center, outer_radius, inner_radius=None, rotation_deg=90.0):
    """Return vertices for a 5-point star."""
    if inner_radius is None:
        inner_radius = outer_radius * 0.381966

    cx, cy = center
    verts = []
    for i in range(10):
        r = outer_radius if i % 2 == 0 else inner_radius
        ang = np.deg2rad(rotation_deg + i * 36.0)
        verts.append([cx + r * np.cos(ang), cy + r * np.sin(ang)])
    return np.array(verts)


def _bbox_from_points(points):
    """Return (xmin, xmax, ymin, ymax) from Nx2 array."""
    pts = np.asarray(points, dtype=float)
    return (
        float(np.min(pts[:, 0])),
        float(np.max(pts[:, 0])),
        float(np.min(pts[:, 1])),
        float(np.max(pts[:, 1])),
    )


def _merge_bboxes(*bboxes):
    """Merge multiple bounding boxes, ignoring None."""
    valid = [b for b in bboxes if b is not None]
    if not valid:
        return None
    return (
        min(b[0] for b in valid),
        max(b[1] for b in valid),
        min(b[2] for b in valid),
        max(b[3] for b in valid),
    )


def _anchors_from_bbox(bbox):
    """Compute standard anchor points from a bounding box.

    Args:
        bbox: Bounding box as (xmin, xmax, ymin, ymax).

    Returns:
        dict: Anchor coordinates for the center, top, bottom, left, and right.
    """
    xmin, xmax, ymin, ymax = bbox
    xc = 0.5 * (xmin + xmax)
    yc = 0.5 * (ymin + ymax)
    return {
        "center": (xc, yc),
        "top": (xc, ymax),
        "bottom": (xc, ymin),
        "left": (xmin, yc),
        "right": (xmax, yc),
    }


def _center_text_color(fill_color_name, rgb_table, center_text_table=None):
    """
    Resolve preferred text color for center-position text based on symbol fill.
    """
    if center_text_table is None:
        center_text_table = SNFG_TEXTCOLOR_CENTER

    color_name = center_text_table.get(fill_color_name, "black")
    return _resolve_color(color_name, rgb_table, default=rgb_table["black"])


def _resolve_color(color, rgb_table, default=None):
    """Resolve an SNFG color name or matplotlib-compatible color value.

    Args:
        color: Color name, RGB tuple, matplotlib color string, None, or "".
        rgb_table: Dictionary mapping SNFG color names to RGB values.
        default: Fallback color when color is None or empty.

    Returns:
        object: Resolved color value suitable for matplotlib.
    """
    if color is None or color == "":
        return default
    if isinstance(color, str):
        if color in rgb_table:
            if color == "none":
                return "none"
            return rgb_table[color]
        return color
    return color


# -----------------------------------------------------------------------------
# Symbol bbox helper
# -----------------------------------------------------------------------------

def _symbol_bbox(shape, x, y, size=1.0, rotation=0.0):
    """Estimate the bounding box of a core SNFG symbol.

    Args:
        shape: SNFG shape name.
        x: X-coordinate of the symbol center.
        y: Y-coordinate of the symbol center.
        size: Overall symbol size in data units.
        rotation: Rotation angle in degrees.

    Returns:
        tuple: Bounding box as (xmin, xmax, ymin, ymax).

    Raises:
        ValueError: If the shape name is unsupported.
    """
    center = np.array([x, y], dtype=float)
    shape = shape.lower()

    if shape == "circle":
        r = size / 2.0
        return (x - r, x + r, y - r, y + r)

    elif shape in {"square", "crossed_square"}:
        half_side = size / 2.0
        verts = np.array([
            [x - half_side, y - half_side],
            [x + half_side, y - half_side],
            [x + half_side, y + half_side],
            [x - half_side, y + half_side],
        ])
        verts = _rotate_points(verts, rotation, center)
        return _bbox_from_points(verts)

    elif shape in {"divided_diamond", "diamond"}:
        r = size / 2.0
        verts = np.array([
            [x, y + r],
            [x + r, y],
            [x, y - r],
            [x - r, y],
        ])
        verts = _rotate_points(verts, rotation, center)
        return _bbox_from_points(verts)

    elif shape in {"triangle", "divided_triangle"}:
        h = np.sqrt(3) / 2 * size
        verts = np.array([
            [x, y + 2 * h / 3],
            [x - size / 2, y - h / 3],
            [x + size / 2, y - h / 3],
        ])
        verts = _rotate_points(verts, rotation, center)
        return _bbox_from_points(verts)

    elif shape == "rectangle":
        width = size
        height = size * 0.45
        verts = np.array([
            [x - width / 2, y - height / 2],
            [x + width / 2, y - height / 2],
            [x + width / 2, y + height / 2],
            [x - width / 2, y + height / 2],
        ])
        verts = _rotate_points(verts, rotation, center)
        return _bbox_from_points(verts)

    elif shape == "star":
        verts = _star_vertices((x, y), outer_radius=size / 2, rotation_deg=90 + rotation)
        return _bbox_from_points(verts)

    elif shape == "flat_diamond":
        width = size
        height = size / np.sqrt(3)
        verts = np.array([
            [x, y + height / 2],
            [x + width / 2, y],
            [x, y - height / 2],
            [x - width / 2, y],
        ])
        verts = _rotate_points(verts, rotation, center)
        return _bbox_from_points(verts)

    elif shape == "flat_hexagon":
        width = size
        height = size * 0.70
        verts = np.array([
            [x - 0.25 * width, y + 0.50 * height],
            [x + 0.25 * width, y + 0.50 * height],
            [x + 0.50 * width, y],
            [x + 0.25 * width, y - 0.50 * height],
            [x - 0.25 * width, y - 0.50 * height],
            [x - 0.50 * width, y],
        ])
        verts = _rotate_points(verts, rotation, center)
        return _bbox_from_points(verts)

    elif shape == "pentagon":
        verts = _regular_polygon((x, y), radius=size / 2, n_sides=5, rotation_deg=90 + rotation)
        return _bbox_from_points(verts)

    elif shape == "dot":
        r = size * 0.10
        return (x - r, x + r, y - r, y + r)

    elif shape == "tiny_dot":
        r = size * 0.005
        return (x - r, x + r, y - r, y + r)

    else:
        raise ValueError(f"Unsupported shape '{shape}'")


# -----------------------------------------------------------------------------
# Core shape drawing
# -----------------------------------------------------------------------------

def draw_shape(ax, shape, x, y, size=1.0, facecolor=(1, 1, 1), edgecolor=(0, 0, 0), linewidth=1.5, rotation=0.0,
               zorder=2,):
    """Draw a single SNFG core shape.

    Args:
        ax: Matplotlib Axes on which to draw.
        shape: SNFG shape name, such as "circle", "square", "diamond",
            "triangle", "star", "flat_hexagon", or divided/crossed variants.
        x: X-coordinate of the shape center.
        y: Y-coordinate of the shape center.
        size: Overall symbol size in data units.
        facecolor: Fill color.
        edgecolor: Outline color.
        linewidth: Outline width.
        rotation: Rotation angle in degrees.
        zorder: Matplotlib z-order.

    Returns:
        list: Matplotlib artists created for the shape.

    Raises:
        ValueError: If the shape name is unsupported.
    """
    artists = []
    center = np.array([x, y], dtype=float)
    shape = shape.lower()

    if shape == "circle":
        patch = Circle((x, y), radius=size / 2.0, facecolor=facecolor, edgecolor=edgecolor, linewidth=linewidth,
                       zorder=zorder,)
        ax.add_patch(patch)
        artists.append(patch)

    elif shape == "square":
        half_side = size / 2.0
        verts = np.array([
            [x - half_side, y - half_side],
            [x + half_side, y - half_side],
            [x + half_side, y + half_side],
            [x - half_side, y + half_side],
        ])
        verts = _rotate_points(verts, rotation, center)
        patch = Polygon(verts, closed=True, facecolor=facecolor, edgecolor=edgecolor, linewidth=linewidth,
                        zorder=zorder,)
        ax.add_patch(patch)
        artists.append(patch)

    elif shape == "crossed_square":
        half_side = size / 2.0
        verts = np.array([
            [x - half_side, y - half_side],  # bl
            [x + half_side, y - half_side],  # br
            [x + half_side, y + half_side],  # tr
            [x - half_side, y + half_side],  # tl
        ])
        verts = _rotate_points(verts, rotation, center)
        bl, br, tr, tl = verts

        tri_color = Polygon([tl, tr, br], closed=True, facecolor=facecolor, edgecolor="none", zorder=zorder,)
        tri_white = Polygon([br, bl, tl], closed=True, facecolor=SNFG_RGB["white"], edgecolor="none",
                            zorder=zorder,)
        ax.add_patch(tri_color)
        ax.add_patch(tri_white)
        artists.extend([tri_color, tri_white])

        artists.append(_add_outline(ax, verts, edgecolor, linewidth, zorder=zorder + 1))
        diag = Line2D(
            [tl[0], br[0]],
            [tl[1], br[1]],
            color=edgecolor,
            linewidth=linewidth,
            zorder=zorder + 1,
        )
        ax.add_line(diag)
        artists.append(diag)

    elif shape == "divided_diamond":
        r = size / 2.0
        verts = np.array([
            [x, y + r],   # top
            [x + r, y],   # right
            [x, y - r],   # bottom
            [x - r, y],   # left
        ])
        verts = _rotate_points(verts, rotation, center)
        top, right, bottom, left = verts

        tri_color = Polygon([left, top, right], closed=True, facecolor=facecolor, edgecolor="none", zorder=zorder,)
        tri_white = Polygon([right, bottom, left], closed=True, facecolor=SNFG_RGB["white"],
                            edgecolor="none", zorder=zorder,)
        ax.add_patch(tri_color)
        ax.add_patch(tri_white)
        artists.extend([tri_color, tri_white])

        artists.append(_add_outline(ax, verts, edgecolor, linewidth, zorder=zorder + 1))
        divider = Line2D([left[0], right[0]], [left[1], right[1]],
                         color=edgecolor, linewidth=linewidth, zorder=zorder + 1,)
        ax.add_line(divider)
        artists.append(divider)

    elif shape == "triangle":
        h = np.sqrt(3) / 2 * size
        verts = np.array([
            [x, y + 2 * h / 3],
            [x - size / 2, y - h / 3],
            [x + size / 2, y - h / 3],
        ])
        verts = _rotate_points(verts, rotation, center)
        patch = Polygon(verts, closed=True, facecolor=facecolor, edgecolor=edgecolor, linewidth=linewidth,
                        zorder=zorder,)
        ax.add_patch(patch)
        artists.append(patch)

    elif shape == "divided_triangle":
        h = np.sqrt(3) / 2 * size
        top = np.array([x, y + 2 * h / 3])
        bl = np.array([x - size / 2, y - h / 3])
        br = np.array([x + size / 2, y - h / 3])
        mid = np.array([x, y - h / 3])

        pts = np.array([top, bl, mid, br])
        pts = _rotate_points(pts, rotation, center)
        top, bl, mid, br = pts

        tri_color = Polygon([top, bl, mid], closed=True, facecolor=facecolor, edgecolor="none", zorder=zorder,)
        tri_white = Polygon([top, mid, br], closed=True, facecolor=SNFG_RGB["white"], edgecolor="none",
                            zorder=zorder,)
        ax.add_patch(tri_color)
        ax.add_patch(tri_white)
        artists.extend([tri_color, tri_white])

        outline = np.array([top, bl, br])
        artists.append(_add_outline(ax, outline, edgecolor, linewidth, zorder=zorder + 1))
        divider = Line2D(
            [top[0], mid[0]],
            [top[1], mid[1]],
            color=edgecolor,
            linewidth=linewidth,
            zorder=zorder + 1,
        )
        ax.add_line(divider)
        artists.append(divider)

    elif shape == "rectangle":
        width = size
        height = size * 0.45
        verts = np.array([
            [x - width / 2, y - height / 2],
            [x + width / 2, y - height / 2],
            [x + width / 2, y + height / 2],
            [x - width / 2, y + height / 2],
        ])
        verts = _rotate_points(verts, rotation, center)
        patch = Polygon(verts, closed=True, facecolor=facecolor, edgecolor=edgecolor, linewidth=linewidth,
                        zorder=zorder,)
        ax.add_patch(patch)
        artists.append(patch)

    elif shape == "star":
        verts = _star_vertices((x, y), outer_radius=size / 2, rotation_deg=90 + rotation)
        patch = Polygon(verts, closed=True, facecolor=facecolor, edgecolor=edgecolor, linewidth=linewidth,
                        zorder=zorder,)
        ax.add_patch(patch)
        artists.append(patch)

    elif shape == "diamond":
        r = size / 2.0
        verts = np.array([
            [x, y + r],
            [x + r, y],
            [x, y - r],
            [x - r, y],
        ])
        verts = _rotate_points(verts, rotation, center)
        patch = Polygon(verts, closed=True, facecolor=facecolor, edgecolor=edgecolor, linewidth=linewidth,
                        zorder=zorder,)
        ax.add_patch(patch)
        artists.append(patch)

    elif shape == "flat_diamond":
        width = size
        height = size / np.sqrt(3)
        verts = np.array([
            [x, y + height / 2],
            [x + width / 2, y],
            [x, y - height / 2],
            [x - width / 2, y],
        ])
        verts = _rotate_points(verts, rotation, center)
        patch = Polygon(verts, closed=True, facecolor=facecolor, edgecolor=edgecolor, linewidth=linewidth,
                        zorder=zorder,)
        ax.add_patch(patch)
        artists.append(patch)

    elif shape == "flat_hexagon":
        width = size
        height = size * 0.70
        verts = np.array([
            [x - 0.25 * width, y + 0.50 * height],
            [x + 0.25 * width, y + 0.50 * height],
            [x + 0.50 * width, y],
            [x + 0.25 * width, y - 0.50 * height],
            [x - 0.25 * width, y - 0.50 * height],
            [x - 0.50 * width, y],
        ])
        verts = _rotate_points(verts, rotation, center)
        patch = Polygon(verts, closed=True, facecolor=facecolor, edgecolor=edgecolor, linewidth=linewidth,
                        zorder=zorder,)
        ax.add_patch(patch)
        artists.append(patch)

    elif shape == "pentagon":
        verts = _regular_polygon((x, y), radius=size / 2, n_sides=5, rotation_deg=90 + rotation)
        patch = Polygon(verts, closed=True, facecolor=facecolor, edgecolor=edgecolor, linewidth=linewidth,
                        zorder=zorder,)
        ax.add_patch(patch)
        artists.append(patch)

    elif shape == "dot":
        patch = Circle((x, y), radius=size * 0.10, facecolor=SNFG_RGB["black"],
                       edgecolor=SNFG_RGB["black"], linewidth=linewidth, zorder=zorder,)
        ax.add_patch(patch)
        artists.append(patch)
    elif shape == "tiny_dot":
        patch = Circle((x, y), radius=size * 0.005, facecolor=facecolor, edgecolor=edgecolor,
                       linewidth=linewidth, zorder=zorder,)
        ax.add_patch(patch)
        artists.append(patch)
    else:
        raise ValueError(f"Unsupported shape '{shape}'")

    return artists


# -----------------------------------------------------------------------------
# Substituent drawing
# -----------------------------------------------------------------------------

def draw_substituent(ax, substituent, x, y, y_offset=0.0, fontsize=10, default_color="black",
                     center_default_color=None, fontweight="normal", zorder=5):
    """Draw one substituent text label.

    Args:
        ax: Matplotlib Axes on which to draw.
        substituent: Substituent-like object with `.text`, `.position`, and
            optionally `.italic`, `.txtcolor`, or `.textcolor`.
        x: X-coordinate for the text label.
        y: Y-coordinate for the text label.
        y_offset: Additional vertical offset.
        fontsize: Text font size.
        default_color: Default text color.
        center_default_color: Text color used for C-position labels when set.
        fontweight: Text font weight.
        zorder: Matplotlib z-order.

    Returns:
        matplotlib.text.Text: The created text artist.
    """
    pos = (getattr(substituent, "position", "U") or "U").upper()

    # Explicit substituent text color wins
    txtcolor = getattr(substituent, "txtcolor", "") or getattr(substituent, "textcolor", "")

    if txtcolor:
        txtcolor = _resolve_color(txtcolor, SNFG_RGB, default=SNFG_RGB["black"])
    else:
        if pos == "C" and center_default_color is not None:
            txtcolor = center_default_color
        else:
            txtcolor = default_color

    return ax.text(x, y + y_offset, getattr(substituent, "text", ""), ha="center", va="center",
                   fontsize=fontsize, fontstyle="italic" if getattr(substituent, "italic", False) else "normal",
                   fontweight=fontweight, color=txtcolor, zorder=zorder, bbox=None,)


def draw_substituents(ax, substituents, x, y, size=1.0, fontsize=None,
                      center_fontsize=None, default_color="black", center_default_color=None,
                      fontweight="normal", center_fontweight="bold", orientation='left', zorder=5):
    """Draw all substituent labels for a monosaccharide without overlap.

    Substituents are grouped by position:
        U: Up/upper substituents.
        D: Down/lower substituents.
        C: Center substituents.

    Args:
        ax: Matplotlib Axes on which to draw.
        substituents: Iterable of Substituent-like objects.
        x: X-coordinate of the parent monosaccharide center.
        y: Y-coordinate of the parent monosaccharide center.
        size: Parent monosaccharide symbol size.
        fontsize: Font size for U/D substituents. If None, derived from size.
        center_fontsize: Font size for C substituents. If None, derived from
            fontsize.
        default_color: Default text color for substituents.
        center_default_color: Default text color for center substituents.
        fontweight: Font weight for U/D substituents.
        center_fontweight: Font weight for C substituents.
        orientation: If "left", U/D are placed above/below. If "up", U/D are
            placed left/right.
        zorder: Matplotlib z-order.

    Returns:
        tuple:
            artists: List of matplotlib text artists.
            sub_infos: List of SubstituentRenderInfo records.
            bbox_subs: Estimated substituent bounding box, or None.

    Raises:
        ValueError: If a substituent position is not U, D, or C.
    """
    if not substituents:
        return [], [], None

    if fontsize is None:
        fontsize = 10 * size

    if center_fontsize is None:
        center_fontsize = fontsize * 0.8

    vertical = orientation.lower() == "up"

    fontsize_factor = fontsize / (10.0 * size) if size > 0 else 1.0
    base_offset = 0.8 * size + 0.10 * size * max(0.0, fontsize_factor - 1.0)
    stack_step = 0.33 * size + 0.18 * size * max(0.0, fontsize_factor - 1.0)
    center_step = 0.18 * size + 0.10 * size * max(0.0, fontsize_factor - 1.0)

    groups = defaultdict(list)
    for sub in substituents:
        pos = (getattr(sub, "position", "U") or "U").upper()
        if pos not in {"U", "D", "C"}:
            raise ValueError(f"Unknown substituent position '{pos}'")
        groups[pos].append(sub)

    artists = []
    sub_infos = []
    sub_points = []

    def add_sub(sub, tx, ty, pos, fs, fw):
        artists.append(
            draw_substituent(ax=ax, substituent=sub, x=tx, y=ty, y_offset=0.0,
                             fontsize=fs, default_color=default_color, center_default_color=center_default_color,
                             fontweight=fw, zorder=zorder,))
        sub_infos.append(SubstituentRenderInfo(text=sub.text, position=pos, xy=(tx, ty)))
        sub_points.append((tx, ty))

    for i, sub in enumerate(groups["U"]):
        offset = base_offset + i * stack_step
        if vertical:
            tx, ty = x - offset, y
        else:
            tx, ty = x, y + offset
        add_sub(sub, tx, ty, "U", fontsize, fontweight)

    for i, sub in enumerate(groups["D"]):
        offset = base_offset + i * stack_step
        if vertical:
            tx, ty = x + offset, y
        else:
            tx, ty = x, y - offset
        add_sub(sub, tx, ty, "D", fontsize, fontweight)

    center_subs = groups["C"]
    n_center = len(center_subs)

    if n_center == 1:
        offsets = [0.0]
    elif n_center > 1:
        offsets = np.linspace(
            -center_step * (n_center - 1),
            center_step * (n_center - 1),
            n_center,
        )
    else:
        offsets = []

    for sub, offset in zip(center_subs, offsets):
        if vertical:
            tx, ty = x + float(offset), y
        else:
            tx, ty = x, y + float(offset)
        add_sub(sub, tx, ty, "C", center_fontsize, center_fontweight)

    if sub_points:
        sub_points = np.asarray(sub_points, dtype=float)
        pad_x = 0.35 * size
        pad_y = 0.18 * size
        bbox_subs = (
            float(np.min(sub_points[:, 0]) - pad_x),
            float(np.max(sub_points[:, 0]) + pad_x),
            float(np.min(sub_points[:, 1]) - pad_y),
            float(np.max(sub_points[:, 1]) + pad_y),
        )
    else:
        bbox_subs = None

    return artists, sub_infos, bbox_subs


# -----------------------------------------------------------------------------
# Public API
# -----------------------------------------------------------------------------

def draw_mono(ax, mono, x, y, size=1.0, linewidth=1.5, rotation=0.0,
              edgecolor="black", color=None, table=None, rgb=None,
              center_text_table=None, draw_subs=True, gly_text_scale=9.0,
              center_text_ratio=0.7, subs_default_color="black", subs_fontweight="bold",
              center_fontweight="bold", char_text_scale=1.2, char_fontweight="bold", char_color="black",
              char_background_color="white", char_background_pad=0.15, orientation = 'left', zorder=2):
    """
    Draw an SNFG monosaccharide and return rendering metadata.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    mono : str or Monosaccharide-like object
        Either a residue/base name like 'Glc' or an object with:
            .base
            .substituents
            .name (optional)
    x, y : float
        Center coordinates
    size : float
        Symbol size
    linewidth : float
        Border line width
    rotation : float
        Rotation in degrees
    edgecolor : str or color
        Border color
    color : str or color or None
        Optional fill override
    table : dict or None
        Defaults to SNFG_TABLE
    rgb : dict or None
        Defaults to SNFG_RGB
    draw_subs : bool
        Whether to draw substituents if present
    gly_text_scale : float
        Glycan text scale; actual fontsize is gly_text_scale * size
    subs_default_color : str or color
        Default text color for substituents
    zorder : int

    Returns
    -------
    MonoRenderInfo
    """
    if table is None:
        table = SNFG_TABLE
    if rgb is None:
        rgb = SNFG_RGB
    if center_text_table is None:
        center_text_table = SNFG_TEXTCOLOR_CENTER

    if isinstance(mono, str):
        name = mono
        raw_base = mono
        base = canonicalize_snfg_name(raw_base) or raw_base
        substituents = []
    else:
        name = getattr(mono, "name", getattr(mono, "base", ""))
        raw_base = getattr(mono, "base", None)
        base = canonicalize_snfg_name(raw_base) or raw_base
        substituents = getattr(mono, "substituents", [])

    char_label = getattr(mono, "char_label", None)
    if char_label is not None:
        fontsize = char_text_scale * size

        txt = ax.text(
            x, y, str(char_label),
            fontsize=fontsize,
            fontweight=char_fontweight,
            color=char_color,
            ha="center",
            va="center",
            zorder=zorder + 3,
            bbox=dict(facecolor=char_background_color,
                      edgecolor="none",
                      pad=char_background_pad,),
        )

        half_w = 0.45 * size * max(1, len(str(char_label)) / 3)
        half_h = 0.45 * size
        bbox_symbol = (x - half_w, x + half_w, y - half_h, y + half_h)
        anchors = _anchors_from_bbox(bbox_symbol)

        return MonoRenderInfo(name=name, base=base, shape="text", color=char_color, center=(x, y),
                              size=size, rotation=rotation, bbox_symbol=bbox_symbol,
                              bbox_total=bbox_symbol, anchors=anchors, anchor_center=anchors["center"],
                              anchor_top=anchors["top"], anchor_bottom=anchors["bottom"],
                              anchor_left=anchors["left"], anchor_right=anchors["right"],
                              substituent_positions=[], artists=[txt],)

    if base not in table:
        valid = ", ".join(sorted(table.keys())[:20])
        raise ValueError(f"Unknown monosaccharide/base '{base}'. Example valid names: {valid} ...")

    shape, default_color_name = table[base]

    if color is None:
        facecolor = _resolve_color(default_color_name, rgb, default=rgb["white"])
        color_name = default_color_name
    else:
        facecolor = _resolve_color(color, rgb, default=rgb["white"])
        color_name = color if isinstance(color, str) else str(color)

    edgecolor = _resolve_color(edgecolor, rgb, default=rgb["black"])
    subs_default_color = _resolve_color(subs_default_color, rgb, default=rgb["black"])
    center_default_color = _center_text_color( default_color_name if color is None else color_name,
        rgb, center_text_table,)

    artists = []
    artists.extend(
        draw_shape(ax=ax, shape=shape, x=x, y=y, size=size, facecolor=facecolor,
                   edgecolor=edgecolor, linewidth=linewidth, rotation=rotation, zorder=zorder,))

    bbox_symbol = _symbol_bbox(shape, x, y, size=size, rotation=rotation)

    substituent_infos = []
    bbox_subs = None
    if draw_subs and substituents:
        gly_fontsize = gly_text_scale * size
        center_gly_fontsize = center_text_ratio * gly_fontsize

        sub_artists, substituent_infos, bbox_subs = draw_substituents(ax=ax, substituents=substituents, x=x, y=y,
                                                                      size=size, fontsize=gly_fontsize,
                                                                      center_fontsize=center_gly_fontsize,
                                                                      default_color=subs_default_color,
                                                                      center_default_color=center_default_color,
                                                                      fontweight=subs_fontweight,
                                                                      center_fontweight=center_fontweight,
                                                                      orientation=orientation,
                                                                      zorder=zorder + 3,)
        artists.extend(sub_artists)

    bbox_total = _merge_bboxes(bbox_symbol, bbox_subs)
    anchors = _anchors_from_bbox(bbox_symbol)

    return MonoRenderInfo(name=name, base=base, shape=shape, color=color_name, center=(x, y), size=size,
                          rotation=rotation, bbox_symbol=bbox_symbol, bbox_total=bbox_total, anchors=anchors,
                          anchor_center=anchors["center"], anchor_top=anchors["top"], anchor_bottom=anchors["bottom"],
                          anchor_left=anchors["left"], anchor_right=anchors["right"],
                          substituent_positions=substituent_infos, artists=artists,)


# -----------------------------------------------------------------------------
# Test / example usage
# -----------------------------------------------------------------------------

if __name__ == "__main__":

    # Example 1: simple symbols
    fig, ax = plt.subplots(figsize=(10, 3))
    infos = [
        draw_mono(ax, "Glc", 0.0, 0.0, size=1.0),
        draw_mono(ax, "GlcNAc", 1.5, 0.0, size=1.0),
        draw_mono(ax, "GlcN", 3.0, 0.0, size=1.0),
        draw_mono(ax, "GlcA", 4.5, 0.0, size=1.0),
        draw_mono(ax, "Fuc", 6.0, 0.0, size=1.0),
        draw_mono(ax, "Neu5Ac", 7.5, 0.0, size=1.0),
        draw_mono(ax, "MurNAc", 9.0, 0.0, size=1.0),
    ]
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-1, 10)
    ax.set_ylim(-1.5, 1.5)
    ax.axis("off")
    plt.show()

    # Example 2: dataclass input with substituents
    fig, ax = plt.subplots(figsize=(8, 4))
    mono = Monosaccharide(
        name="GlcNAc example",
        base="GlcNAc",
        substituents=[
            Substituent("6S", position="U"),
            Substituent("3P", position="U", italic=True),
#            Substituent("NAc", position="C"),
            Substituent("Me", position="C", italic=True),
            Substituent("Ac", position="D"),
        ],
    )
    info = draw_mono(ax, mono, 0, 0, size=1.2, gly_text_scale=20)
    print("Example 2 anchors:", info.anchors)
    print("Example 2 bbox_symbol:", info.bbox_symbol)
    print("Example 2 bbox_total:", info.bbox_total)

    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-2, 2)
    ax.set_ylim(-2.5, 2.5)
    ax.axis("off")
    plt.show()

    # Example 3: demonstrate future linkage anchor usage
    fig, ax = plt.subplots(figsize=(7, 3))
    left = draw_mono(ax, "Man", 0, 0, size=1.0, gly_text_scale=20)
    right = draw_mono(
        ax,
        Monosaccharide(
            name="GalNAc6S",
            base="GalNAc",
            substituents=[Substituent("6S", position="U")]
        ),
        2.0,
        0.0,
        size=1.0, gly_text_scale=20
    )

    # simple test line between anchor points
    x1, y1 = left.anchor_right
    x2, y2 = right.anchor_left
    ax.plot([x1, x2], [y1, y2], linewidth=1.5, color="black")

    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-1, 3)
    ax.set_ylim(-1.5, 1.5)
    ax.axis("off")
    plt.show()
