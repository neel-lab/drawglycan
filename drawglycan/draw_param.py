"""
Drawing configuration dataclasses for glycan and glycopeptide rendering.

This module defines grouped option classes used by ``draw_glycan.py``,
``draw_glycopeptide.py``, and ``draw_mono.py``.  The parameters control
figure appearance, monosaccharide symbol rendering, bond labels, fragment
ion annotations, end labels, adduct brackets, peptide layout, glycan
layout, and runtime-computed font scaling.

Typical usage:
    from draw_param import DrawOptions

    opts = DrawOptions()
    opts.glycan_layout.orientation = "up"
    opts.mono.size = 0.70

    fig, ax, info = draw_glycan("Gal(b1-4)GlcNAc", opts=opts)

Notes:
    RuntimeScale values are populated internally during rendering and
    generally should not be set directly by users.
"""

from dataclasses import dataclass, field
from typing import Optional, Tuple


# -------------------------------------------------------------------------
# Figure
# -------------------------------------------------------------------------

@dataclass
class FigureOptions:
    """Configure the Matplotlib figure and output canvas.

    Attributes:
        figsize: Figure width and height in inches.
        dpi: Output resolution in dots per inch.
        output_forma: Output format name retained for API compatibility.
        background: Optional Matplotlib-compatible background color.
        equal_aspect: Whether to use equal scaling on both axes.
        axis_off: Whether to hide axes in the finished drawing.
        background_mode: Optional transparent, light, or dark presentation preset.
            None retains the background color and individual styling settings.
    """
    figsize: Tuple[float, float] = (6.0, 6.0)   # default 4:3
    dpi: int = 400                              # dpi resolution of final figure
    output_forma: str = "svg"                   # svg, "png", "pdf"
    background: Optional[str] = None            # set_facecolor() in Matplotlib, (e.g. None, "white", "#F8F8F8", (1,1,1))
    equal_aspect: bool = True                   # do not change
    axis_off: bool = True                       # do not change
    background_mode: Optional[str] = None


# -------------------------------------------------------------------------
# Monosaccharide rendering
# -------------------------------------------------------------------------

@dataclass
class MonoOptions:
    """Configure monosaccharide symbols and their text labels."""
    size: float = 0.65                          # size of mono relative to grid
    linewidth: float = 1.5
    rotation: float = 0.0
    edgecolor: str = "black"
    color: Optional[str] = None

    # size relative to monosaccharide size
    gly_text_ratio: float = 0.5                # glycan-related text: substituents, glycan bond-break ion label
    center_text_ratio: float = 0.5             # affects center text size

    subs_fontweight: str = "normal"             # bold, light etc.
    center_fontweight: str = "normal"

    # when -CHAR is used in place of monosaccharide
    char_text_ratio: float = 0.75               # size of -CHAR relative to mono.size
    char_fontweight: str = "bold"
    char_color: str = "black"
    char_background_color: str = "white"        # puts white background to hide underlying bonds
    char_background_pad: float = 0.07

# -------------------------------------------------------------------------
# Bonds / labels / ions
# -------------------------------------------------------------------------

@dataclass
class BondOptions:
    """Configure glycosidic bonds and cleavage annotations."""
    color: str = "black"
    linewidth: float = 1.5
    double_line_gap: float = 0.10       # total spacing between parallel lines, relative to mono.size
    linkage_display: str = "known"        # 'all'   -> show all linkage labels
                                          # 'known' -> suppress labels containing '?'
                                          # 'none'  -> suppress all linkage labels
    text_ratio: float = 0.40              # linkage label a2-3 etc., relative to mono.size
    text_fontweight: str = "bold"
    offset: float = 0.20
    linkage_label_frac: float = 0.50

    show_BY: bool = True                    # currently unused
    ion_color: str = "black"

    # parameters for bond break
    break_mark_sep: float = 0.10            # currently unused
    break_mark_len: float = 0.8
    break_cap_len: float = 0.2
    break_text_gap_t: float = 0.16          # tangent txt displacement
    break_text_gap_n: float = 0.35          # normal to bond displacement for glycan

    peptide_break_text_offset_n: float = 0.90       # use to move b/y-ions
    peptide_break_text_offset_t: float = -0.05       # offset for symbol

    # peptide bond-break annotation font = this fraction of peptide AA font
    peptide_break_text_ratio: float = 0.60  # peptide bycz size w.r.t. mono.size

# -------------------------------------------------------------------------
# End label
# -------------------------------------------------------------------------

@dataclass
class EndLabelOptions:
    """Configure the reducing-end attachment label."""
    # to handle -ANOMER options
    show_end_label: bool = True
    gap: float = 0.25
    font_ratio: float = 0.90            # sets ANOMER size with respect to mono.size
    fontweight: str = "bold"
    color: str = "black"


# -------------------------------------------------------------------------
# Adduct
# -------------------------------------------------------------------------

@dataclass
class AdductOptions:
    """Configure brackets and text used for adduct annotations."""
    show_adduct: bool = True
    bracket_gap: float = 0.35
    text_gap: float = 0.16
    height_pad: float = 0.18
    arm_length: float = 0.14
    linewidth: float = 1.4
    font_ratio: float = 1.50            # adduct size with respect to mono.size
    color: str = "black"

# -------------------------------------------------------------------------
# Peptide options
# -------------------------------------------------------------------------

@dataclass
class PeptideOptions:
    """Configure peptide residue layout and typography."""
    text_ratio: float = 1.20            # amino acid size with respect to mono.size
    fontweight: str = "bold"
    color: str = "black"

    step: float = 1.8
    y: float = 0.0
    glycan_gap: float = 1.35

    # Display any UniMod peptide modification as an asterisk above the residue.
    unimod_marker: str = "*"
    unimod_marker_gap: float = 0.55     # vertical offset relative to mono.size
    unimod_marker_scale: float = 0.70   # marker font size relative to amino-acid font

    residue_box_halfwidth: float = 0.28
    residue_box_halfheight: float = 0.34

    show_position_numbers: bool = False
    position_number_gap: float = 0.55
    position_number_scale: float = 6.0
    glycan_stub_len: float = 0.25       # currently unused

# -------------------------------------------------------------------------
# Glycan layout
# -------------------------------------------------------------------------

@dataclass
class GlycanLayoutOptions:
    """Configure glycan orientation, spacing, and plot margins."""
    # orientation of final drawing
    orientation: str = "left"   # "left" or "up"

    # plot-space spacing (final coordinates = grid * these)
    grid_dx: float = 1.45
    grid_dy: float = 1.2        # previously 0.9

    # Lengthen only PL/PR bonds without changing symbol or font scaling.
    perpendicular_spacing_scale: float = 1.20

    # extra separation used when large labels/substituents exist
    antenna_gap_scale: float = 1.0      # currently unused

    # which residues prefer perpendicular placement
    perpendicular_monos: Tuple[str, ...] = ("Fuc", "Xyl", "Deoxyhexose")

    # collision resolution
    collision_iterations: int = 50      # currently unused
    collision_shift_step: int = 1       # currently unused

    # margins
    left_margin: float = 0.8
    right_margin: float = 0.8
    top_margin: float = 0.8
    bottom_margin: float = 0.8


@dataclass
class RuntimeScale:
    """Store point sizes calculated for the current rendering pass.

    Notes:
        Renderers populate these values from the user-facing size ratios.
        Callers normally should not modify them directly.
    """
    mono_size_data: float = 0.0
    mono_size_pt: float = 0.0
    gly_text_pt: float = 0.0
    center_text_pt: float = 0.0
    bond_text_pt: float = 0.0
    peptide_text_pt: float = 0.0
    peptide_break_text_pt: float = 0.0
    end_label_pt: float = 0.0
    char_text_pt: float = 0.0
    adduct_text_pt: float = 0.0


# -------------------------------------------------------------------------
# Top-level
# -------------------------------------------------------------------------

@dataclass
class DrawOptions:
    """Aggregate all drawing configuration groups.

    Attributes:
        figure: Figure and canvas settings.
        mono: Monosaccharide symbol settings.
        bond: Bond and cleavage-label settings.
        end_label: Reducing-end label settings.
        adduct: Adduct annotation settings.
        glycan_layout: Glycan layout settings.
        peptide: Peptide layout and typography settings.
        runtime: Scale values computed during rendering.
    """
    figure: FigureOptions = field(default_factory=FigureOptions)
    mono: MonoOptions = field(default_factory=MonoOptions)
    bond: BondOptions = field(default_factory=BondOptions)
    end_label: EndLabelOptions = field(default_factory=EndLabelOptions)
    adduct: AdductOptions = field(default_factory=AdductOptions)
    glycan_layout: GlycanLayoutOptions = field(default_factory=GlycanLayoutOptions)
    peptide: PeptideOptions = field(default_factory=PeptideOptions)
    runtime: RuntimeScale = field(default_factory=RuntimeScale)
