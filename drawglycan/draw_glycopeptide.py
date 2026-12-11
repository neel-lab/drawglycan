"""
draw_glycopeptide.py

Render a glycopeptide parsed by parse_IUPAC.py.

This module extends the glycan rendering functionality provided by
``draw_glycan.py`` to support glycopeptides consisting of a peptide
backbone with one or more attached glycans. Glycans are rendered using
the same layout and drawing algorithms used for standalone glycans,
ensuring visual consistency between glycan and glycopeptide figures.

Overview:
    The renderer draws peptide residues along a horizontal backbone and
    overlays attached glycans above their modification sites. Glycan
    topology assignment, collision resolution, monosaccharide drawing,
    linkage rendering, repeat-unit rendering, and fragmentation
    annotation rendering are delegated to reusable functions in
    ``draw_glycan.py``.

Rendering Pipeline:
    1. Parse the glycopeptide string into a peptide sequence,
       glycan modifications, peptide fragment annotations, and adducts.
    2. Place peptide residues along a horizontal backbone.
    3. Render peptide b/y/c/z fragment annotations.
    4. For each glycan modification:
       - Compute glycan layout using draw_glycan.py.
       - Render the glycan using shared glycan drawing routines.
       - Attach the glycan to the peptide using a connector stub.
    5. Compute overall figure bounds.
    6. Render any top-level adduct annotations.
    7. Redraw using pixel-aware runtime font sizes.

Layout Strategy:
    Peptide residues are positioned using a fixed residue spacing.
    Attached glycans are rendered independently and translated so that
    the glycan root aligns with the modified peptide residue.

    Glycan rendering uses the same topology assignment and collision
    resolution algorithms as standalone glycans. Glycans attached to
    peptides are rendered using the "up" orientation so that branches
    extend away from the peptide backbone.

Two-Pass Rendering:
    Like draw_glycan.py, rendering is performed in two passes.

    Pass 1:
        Draw provisional geometry to estimate figure bounds and
        establish axis limits.

    Pass 2:
        Recompute runtime font sizes using the final axis scaling and
        redraw all graphical elements using pixel-aware dimensions.

Fragmentation Support:
    Glycan fragments:
        - B/Y glycosidic bond cleavages
        - A/X cross-ring cleavages

    Peptide fragments:
        - a, b, c ions
        - x, y, z ions

Main Entry Point:
    fig, ax, info = draw_glycopeptide(glycopeptide_string, opts=opts)

Important Helper Functions:
    _collect_peptide_break_texts()
        Convert peptide fragment annotations into display labels.

    _draw_glycan_tree_at()
        Position and render a glycan at a peptide attachment site.

    draw_glycopeptide()
        Render a complete glycopeptide figure and return rendering
        metadata.

Returns:
    draw_glycopeptide() returns:

    - fig: matplotlib Figure
    - ax: matplotlib Axes
    - info: GlycoPeptideRenderInfo

    The GlycoPeptideRenderInfo object stores peptide residue positions,
    glycan rendering metadata, fragmentation annotations, and overall
    bounding-box information for downstream analysis or annotation.
"""

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Tuple, Mapping
from types import SimpleNamespace
import copy

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

try:
    from .parse_IUPAC import parse_glycopeptide
    from .draw_param import DrawOptions
    from .background import _resolve_background
    from .draw_glycan import (
        _draw_bond_break_symbol,
        _draw_adduct_bracket,
        _merge_bboxes,
        _mono_size,
        _set_provisional_runtime_scale,
        _update_runtime_scale,
        layout_glycan_tree,
        draw_positioned_glycan_tree,
        _apply_fragment_payload_to_tree,
        _adduct_object,
    )
except ImportError:
    from parse_IUPAC import parse_glycopeptide
    from draw_param import DrawOptions
    from background import _resolve_background
    from draw_glycan import (
        _draw_bond_break_symbol,
        _draw_adduct_bracket,
        _merge_bboxes,
        _mono_size,
        _set_provisional_runtime_scale,
        _update_runtime_scale,
        layout_glycan_tree,
        draw_positioned_glycan_tree,
        _apply_fragment_payload_to_tree,
        _adduct_object,
    )


# -------------------------------------------------------------------------
# Metadata
# -------------------------------------------------------------------------

@dataclass
class PeptideResidueLayout:
    """Describe the plotted position of one peptide residue.

    Attributes:
        position: One-based position in the peptide sequence.
        residue: One-letter amino-acid code.
        x: Horizontal coordinate in plotting units.
        y: Vertical coordinate in plotting units.
    """
    position: int
    residue: str
    x: float
    y: float


@dataclass
class GlycoPeptideRenderInfo:
    """Collect metadata produced while rendering a glycopeptide.

    Attributes:
        glycoconjugate: Parsed glycopeptide model used for rendering.
        residue_positions: Residue layouts keyed by one-based position.
        glycan_infos: Render metadata for attached glycans.
        peptide_breaks: Artists or metadata for peptide cleavage marks.
        bbox: Overall ``(xmin, xmax, ymin, ymax)`` bounds, or ``None``.
    """
    glycoconjugate: Any
    residue_positions: Dict[int, PeptideResidueLayout] = field(default_factory=dict)
    glycan_infos: List[Any] = field(default_factory=list)
    peptide_breaks: List[Any] = field(default_factory=list)
    bbox: Optional[Tuple[float, float, float, float]] = None


# -------------------------------------------------------------------------
# Small option helpers
# -------------------------------------------------------------------------

def _get_nested_attr(obj, path: str, default):
    cur = obj
    for part in path.split("."):
        if not hasattr(cur, part):
            return default
        cur = getattr(cur, part)
    return cur


def _peptide_defaults(opts: DrawOptions):
    return {
        "text_ratio": _get_nested_attr(opts, "peptide.text_ratio", 1.20),
        "fontweight": _get_nested_attr(opts, "peptide.fontweight", "bold"),
        "color": _get_nested_attr(opts, "peptide.color", "black"),
        "step": _get_nested_attr(opts, "peptide.step", 0.95),
        "y": _get_nested_attr(opts, "peptide.y", 0.0),
        "glycan_gap": _get_nested_attr(opts, "peptide.glycan_gap", 1.35),
        "unimod_marker": _get_nested_attr(opts, "peptide.unimod_marker", "*"),
        "unimod_marker_gap": _get_nested_attr(opts, "peptide.unimod_marker_gap", 0.55),
        "unimod_marker_scale": _get_nested_attr(opts, "peptide.unimod_marker_scale", 0.70),
        "residue_box_halfwidth": _get_nested_attr(opts, "peptide.residue_box_halfwidth", 0.28),
        "residue_box_halfheight": _get_nested_attr(opts, "peptide.residue_box_halfheight", 0.34),
        "show_position_numbers": _get_nested_attr(opts, "peptide.show_position_numbers", False),
        "position_number_gap": _get_nested_attr(opts, "peptide.position_number_gap", 0.55),
        "position_number_scale": _get_nested_attr(opts, "peptide.position_number_scale", 0.50),
    }


# -------------------------------------------------------------------------
# Bounding helpers
# -------------------------------------------------------------------------

def _bbox_union(b1, b2):
    return _merge_bboxes(b1, b2)


def _peptide_residue_bbox(x, y, half_w, half_h):
    return (x - half_w, x + half_w, y - half_h, y + half_h)


# -------------------------------------------------------------------------
# Peptide cleavage helpers
# -------------------------------------------------------------------------
class _PseudoBond:
    def __init__(self, B_ion=None, Y_ion=None):
        self.B_ion = B_ion
        self.Y_ion = Y_ion

class _PseudoChild:
    def __init__(self, B_ion=None, Y_ion=None):
        self.bond = _PseudoBond(B_ion=B_ion, Y_ion=Y_ion)


def _collect_peptide_break_texts(annotation) -> Tuple[Optional[str], Optional[str]]:
    """
    For peptide fragment annotations:
    - N-terminal side label = a/b/c ions together
    - C-terminal side label = x/y/z ions together

    Multiple ions are joined with commas.
    """
    if annotation is None:
        return None, None

    order_abc = {"a": 0, "b": 1, "c": 2}
    order_xyz = {"x": 0, "y": 1, "z": 2}

    abc_frags = sorted(
        [frag for frag in annotation.fragments if frag.ion_type in {"a", "b", "c"}],
        key=lambda frag: order_abc[frag.ion_type])
    xyz_frags = sorted(
        [frag for frag in annotation.fragments if frag.ion_type in {"x", "y", "z"}],
        key=lambda frag: order_xyz[frag.ion_type])

    abc_text = ", ".join(frag.text for frag in abc_frags) if abc_frags else None
    xyz_text = ", ".join(frag.text for frag in xyz_frags) if xyz_frags else None

    return abc_text, xyz_text


def _payload_peptide_break_texts(payload) -> Dict[int, Tuple[Optional[str], Optional[str]]]:
    grouped: Dict[int, Dict[str, List[str]]] = {}
    if not payload:
        return {}
    for item in payload.get("peptide_cleavages", []) or []:
        position = int(item.get("position", 0))
        series = str(item.get("series", "")).lower()
        label = str(item.get("label") or series)
        if position <= 0 or series not in set("abcxyz"):
            continue
        entry = grouped.setdefault(position, {"abc": [], "xyz": []})
        side = "abc" if series in "abc" else "xyz"
        if label not in entry[side]:
            entry[side].append(label)
    return {
        position: (
            ", ".join(values["abc"]) or None,
            ", ".join(values["xyz"]) or None,
        )
        for position, values in grouped.items()
    }


def _apply_glycopeptide_payload(gc, payload):
    """Apply site-specific glycan payloads to parsed glycopeptide glycans."""
    if not payload or gc.peptide is None:
        return
    by_site: Dict[int, List[Mapping[str, Any]]] = {}
    for item in payload.get("glycan_sites", []) or []:
        by_site.setdefault(int(item.get("site_index", 0)), []).append(item)

    used: Dict[int, int] = {}
    for mod in gc.peptide.modifications:
        if mod.glycan is None:
            continue
        site = int(mod.position)
        candidates = by_site.get(site, [])
        index = used.get(site, 0)
        if index < len(candidates):
            site_payload = candidates[index].get("glycan_payload", {})
            _apply_fragment_payload_to_tree(mod.glycan.root, site_payload)
            used[site] = index + 1


# -------------------------------------------------------------------------
# Glycan overlay helper
# -------------------------------------------------------------------------

def _draw_glycan_tree_at(ax, tree, adduct, root_x, root_y, opts: DrawOptions):
    """
    Draw an already-parsed glycan tree at an explicit root center location.

    This reuses the same internal layout / bond / label / break logic as
    draw_glycan.py, but offsets the resulting coordinates so the root is
    placed at (root_x, root_y). Glycans here are always rendered in "up"
    orientation.
    """
    if tree is None or tree.root is None:
        return None

    # Add perpendicular correction, compute in left-layout, resolve collisions and rotate "up"
    # using function from draw_glycan.
    refined_grid_pos, local_xy_pos = layout_glycan_tree(tree, opts)

    root_local = local_xy_pos[id(tree.root)]
    xy_pos = {nid: (root_x + x - root_local[0], root_y + y - root_local[1],)
              for nid, (x, y) in local_xy_pos.items()}

    bbox, artists, node_positions, mono_infos = draw_positioned_glycan_tree(
        ax=ax,
        tree=tree,
        adduct=adduct,
        refined_grid_pos=refined_grid_pos,
        xy_pos=xy_pos,
        opts=opts,
        collect_artists=True,
    )

    return {"tree": tree, "adduct": adduct, "xy_pos": xy_pos,
            "mono_infos": mono_infos, "bbox": bbox, "artists": artists,}


# -------------------------------------------------------------------------
# Main public function
# -------------------------------------------------------------------------

def draw_glycopeptide(glycopeptide_string: str, opts: Optional[DrawOptions] = None, ax=None,
                       title: Optional[str] = None, fragment_payload=None,
                       adduct_text: Optional[str] = None):
    """Render a glycopeptide as a publication-quality diagram.

    Draws a peptide backbone together with attached glycans, peptide
    fragmentation annotations, glycan fragmentation annotations, and
    adduct information. Glycans are rendered using the same layout and
    drawing algorithms used by draw_glycan.py.

    Rendering is performed using a two-pass strategy to ensure that all
    text and symbol sizes scale consistently regardless of figure size
    or axis limits.

    Args:
        glycopeptide_string: Glycopeptide string in supported IUPAC
            notation.
        opts: Drawing options controlling layout and styling.
        ax: Optional matplotlib axes.
        title: Optional figure title.

    Returns:
        Tuple containing:
            fig: Matplotlib figure.
            ax: Matplotlib axes.
            info: GlycoPeptideRenderInfo containing layout metadata.
    """
    if opts is None:
        opts = DrawOptions()
    opts = _resolve_background(opts)

    gc = parse_glycopeptide(glycopeptide_string)
    _apply_glycopeptide_payload(gc, fragment_payload)
    payload_breaks = _payload_peptide_break_texts(fragment_payload)
    effective_adduct = _adduct_object(gc.adduct, adduct_text)
    if gc.peptide is None:
        raise ValueError("Input did not parse as a glycopeptide with a peptide sequence.")

    pep = gc.peptide
    p = _peptide_defaults(opts)

    if ax is None:
        fig, ax = plt.subplots(figsize=opts.figure.figsize, dpi=opts.figure.dpi)
    else:
        fig = ax.figure

    if opts.figure.background:
        fig.patch.set_facecolor(opts.figure.background)
        ax.set_facecolor(opts.figure.background)

    def draw_scene(collect_artists: bool = False):
        """Draw the full glycopeptide once and return bbox/artists/info pieces."""
        artists = []
        residue_positions = {}
        glycan_infos = []
        peptide_breaks = []

        def add_artist(a):
            if not collect_artists or a is None:
                return
            if isinstance(a, (list, tuple)):
                for item in a:
                    add_artist(item)
            else:
                artists.append(a)

        seq = pep.sequence
        y0 = p["y"]
        mono_size = _mono_size(opts)
        step = p["step"] * mono_size
        fs = opts.runtime.peptide_text_pt
        peptide_break_fs = opts.runtime.peptide_break_text_pt

        peptide_bbox = None
        residue_centers = {}

        # Any UniMod annotation is represented by a simple asterisk in the
        # SNFG figure.  The parser retains the original UniMod text in the
        # Modification object; this set is only a rendering convenience.
        unimod_positions = {
            mod.position
            for mod in pep.modifications
            if (
                mod.glycan is None
                and mod.unimod
                and str(mod.unimod).strip().casefold().startswith("unimod:")
            )
        }

        # -------------------------------------------------------------
        # Peptide residue placement
        # -------------------------------------------------------------
        for i, aa in enumerate(seq, start=1):
            x = (i - 1) * step
            residue_centers[i] = (x, y0)

            txt = ax.text(x, y0, aa, fontsize=fs, fontweight=p["fontweight"],
                          color=p["color"], ha="center", va="center", zorder=5,)
            add_artist(txt)

            residue_positions[i] = PeptideResidueLayout(position=i,
                                                        residue=aa, x=x, y=y0,)

            rb = _peptide_residue_bbox(
                x, y0,
                half_w=p["residue_box_halfwidth"] * mono_size,
                half_h=p["residue_box_halfheight"] * mono_size,
            )

            if i in unimod_positions:
                marker_y = y0 + p["unimod_marker_gap"] * mono_size
                marker = ax.text(
                    x, marker_y, p["unimod_marker"],
                    fontsize=fs * p["unimod_marker_scale"],
                    fontweight=p["fontweight"], color=p["color"],
                    ha="center", va="center", zorder=6,
                )
                add_artist(marker)

                marker_bbox = (
                    x - 0.16 * mono_size, x + 0.16 * mono_size,
                    marker_y - 0.18 * mono_size, marker_y + 0.18 * mono_size,
                )
                rb = _bbox_union(rb, marker_bbox)

            peptide_bbox = _bbox_union(peptide_bbox, rb)

            if p["show_position_numbers"]:
                pos_txt = ax.text(x, y0 - p["position_number_gap"] * mono_size,
                                  str(i), fontsize=fs * p["position_number_scale"],
                                  color=p["color"], ha="center", va="top", zorder=5,)
                add_artist(pos_txt)

        # -------------------------------------------------------------
        # Peptide b / y cleavages
        # Annotation on residue i means cleavage between i and i+1
        # -------------------------------------------------------------
        annotations_by_pos = {ann.position: ann for ann in pep.annotations}
        all_break_positions = sorted(set(annotations_by_pos) | set(payload_breaks))
        for pos in all_break_positions:
            if pos < 1 or pos >= len(seq):
                continue

            abc_parts = []
            xyz_parts = []
            ann = annotations_by_pos.get(pos)
            if ann is not None:
                abc_text, xyz_text = _collect_peptide_break_texts(ann)
                if abc_text:
                    abc_parts.extend(part.strip() for part in abc_text.split(",") if part.strip())
                if xyz_text:
                    xyz_parts.extend(part.strip() for part in xyz_text.split(",") if part.strip())
            override_abc, override_xyz = payload_breaks.get(pos, (None, None))
            if override_abc:
                abc_parts.extend(part.strip() for part in override_abc.split(",") if part.strip())
            if override_xyz:
                xyz_parts.extend(part.strip() for part in override_xyz.split(",") if part.strip())

            abc_parts = list(dict.fromkeys(abc_parts))
            xyz_parts = list(dict.fromkeys(xyz_parts))
            if not abc_parts and not xyz_parts:
                continue

            parent_xy = residue_centers[pos]
            child_xy = residue_centers[pos + 1]

            pseudo_child = _PseudoChild(B_ion=abc_parts or None, Y_ion=xyz_parts or None)
            arts = _draw_bond_break_symbol(
                ax, parent_xy, child_xy, pseudo_child, opts,
                text_rotation=90,
                peptide_text_mode=True,
                text_scale=peptide_break_fs,
            )
            peptide_breaks.extend(arts)
            add_artist(arts)

        # -------------------------------------------------------------
        # Overlay glycans above their attachment residues
        # -------------------------------------------------------------
        glycan_bboxes = []

        for mod in pep.modifications:
            if mod.glycan is None:
                continue

            if mod.position not in residue_centers:
                continue

            attach_x, attach_y = residue_centers[mod.position]

            gly_opts = copy.deepcopy(opts)
            gly_opts.glycan_layout.orientation = "up"

            # Keep runtime scale synchronized after deepcopy.
            gly_opts.runtime = copy.deepcopy(opts.runtime)

            root_x = attach_x
            root_y = attach_y + p["glycan_gap"] * mono_size

            ginfo = _draw_glycan_tree_at(ax=ax, tree=mod.glycan,
                                         adduct=None, root_x=root_x,
                                         root_y=root_y, opts=gly_opts,)

            if ginfo is not None:
                add_artist(ginfo.get("artists", []))
                y1 = attach_y + p["residue_box_halfheight"] * mono_size

                root_info = ginfo["mono_infos"][id(mod.glycan.root)]
                _, _, y2, _ = root_info.bbox_symbol  # ymin of root symbol bbox

                stub = Line2D(
                    [attach_x, attach_x],
                    [y1, y2],
                    color=opts.bond.color,
                    linewidth=opts.bond.linewidth,
                    zorder=4,
                )
                ax.add_line(stub)
                add_artist(stub)

                glycan_infos.append(ginfo)
                glycan_bboxes.append(ginfo["bbox"])

        # -------------------------------------------------------------
        # Overall bbox + top-level adduct
        # -------------------------------------------------------------
        bbox = peptide_bbox
        if glycan_bboxes:
            bbox = _merge_bboxes(bbox, *glycan_bboxes)

        adduct_arts = _draw_adduct_bracket(ax, bbox, effective_adduct, opts)
        add_artist(adduct_arts)

        if adduct_arts and bbox is not None:
            xmin, xmax, ymin, ymax = bbox
            xmin -= opts.adduct.bracket_gap + opts.adduct.arm_length
            xmax += opts.adduct.bracket_gap + opts.adduct.arm_length + opts.adduct.text_gap + 0.8
            bbox = (xmin, xmax, ymin, ymax)

        return bbox, artists, residue_positions, glycan_infos, peptide_breaks

    # ------------------------------------------------------------------
    # Pass 1: provisional geometry to determine axis limits
    # ------------------------------------------------------------------
    _set_provisional_runtime_scale(opts)
    bbox, provisional_artists, _, _, _ = draw_scene(collect_artists=True)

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
    bbox, _, residue_positions, glycan_infos, peptide_breaks = draw_scene(collect_artists=False)

    info = GlycoPeptideRenderInfo(glycoconjugate=gc)
    info.residue_positions = residue_positions
    info.glycan_infos = glycan_infos
    info.peptide_breaks = peptide_breaks
    info.bbox = bbox

    # Keep the original axis limits from pass 1. This matches draw_glycan().
    if opts.figure.equal_aspect:
        ax.set_aspect("equal", adjustable="box")

    if opts.figure.axis_off:
        ax.axis("off")

    if title:
        ax.set_title(title, **({"color": "white"} if opts.figure.background_mode == "dark" else {}))

    # Keep axes geometry fixed after calculating pixel-aware font sizes.
    # CLI and web exporters already crop with bbox_inches="tight".

    return fig, ax, info



def draw_glycopeptide_fragment(fragment_row, opts: Optional[DrawOptions] = None,
                               ax=None, title: Optional[str] = None):
    """Draw one row from ``generate_glycopeptide_theoretical_df``."""
    row = fragment_row.to_dict() if hasattr(fragment_row, "to_dict") else dict(fragment_row)
    source = row.get("draw_input") or row.get("original")
    if not source:
        raise ValueError("fragment_row does not contain draw_input/original.")
    payload = row.get("drawing_payload") or {}
    if payload.get("render_as") == "glycan":
        try:
            from .draw_glycan import draw_glycan_fragment
        except ImportError:
            from draw_glycan import draw_glycan_fragment
        return draw_glycan_fragment(row, opts=opts, ax=ax, title=title)
    if title is None:
        title = str(row.get("type") or row.get("fragment") or "Glycopeptide fragment")
    return draw_glycopeptide(
        source,
        opts=opts,
        ax=ax,
        title=title,
        fragment_payload=payload,
        adduct_text=payload.get("adduct_text"),
    )


if __name__ == "__main__":
    opts = DrawOptions()

    gp1 = 'PEPEPEPEPEPEPM(UniMod:4)EPEPEPTK[Neu5Ac(a2-3 -B"B4")Gal(b1-4)GalNAc(b?-?)]IDE'
    fig, ax, info = draw_glycopeptide(gp1, opts=opts, title="Single glycan on peptide")
    plt.show()

    gp2 = 'S[Neu5Ac(a2-3 -B "292" -Y "Y2")Gal(b1-4)GalNAc(b?-?)]E(-b"b2"-y"y5")PT[GalNAc(b?-?)]IDE'
    fig, ax, info = draw_glycopeptide(gp2, opts=opts, title="Multiple glycans + peptide b/y breaks")
    plt.show()

    gp3 = 'TPIVGQPS[Neu5Ac(a6)Gal(b3)GalNAc]IPGGPVR(-ADDUCT "3H+")'
    fig, ax, info = draw_glycopeptide(gp3, opts=opts, title="Glycopeptide + top-level adduct")
    plt.show()

    gp4 = ('TP(-b"b2" -y"Y6")I(-c"c1")VGM(UniMod:4)PS[Neu5Ac(a2-6 -B "292" -Y "Y6")Gal(b1-4 -B "292" -Y "Y6")[Fuc(a3)]GlcNAc(b1-2)Man(a1-3)'
           '[Neu5Ac(a2-6)Gal(b1-4)[Fuc(a3)]GlcNAc(b1-2)Man(a1-6 -B "292")]Man(b1-4)GlcNAc(b1-4)[Fuc(a1-6 -B '
           '"292" -Y "Y6")]GlcNAc(b?-?)]IPGGPVR(-ADDUCT "3H+")')
    fig, ax, info = draw_glycopeptide(gp4, opts=opts, title="Glycopeptide + top-level adduct")
    plt.show()

    gp5 = ('TP(-b"b2" -y"Y6")I(-c"c1")VGQPS[Neu5Ac(a2-6 -B "292" -Y "Y6")Gal(b1-4 -B "292" -Y "Y6")[Fuc(a3)]GlcNAc(b1-2)Man(a1-3)'
           '[Neu5Ac(a2-6)Gal(b1-4)GlcNAc(b1-2)Man(a1-6 -B "292")]Man(b1-4)GlcNAc(b1-4)[Fuc(a1-6 -B '
           '"292" -Y "Y6")]GlcNAc(b?-?)]IPGGPVR(-ADDUCT "3H+")')
    fig, ax, info = draw_glycopeptide(gp4, opts=opts, title="Glycopeptide + top-level adduct")
    plt.show()
