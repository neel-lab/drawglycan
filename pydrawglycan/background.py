"""Shared background presets for drawing previews and exports."""

from copy import copy
from dataclasses import replace

BACKGROUND_MODES = ("transparent", "light", "dark")


def _background_savefig_kwargs(mode):
    """Return explicit export colors independent of Matplotlib defaults."""
    if mode not in BACKGROUND_MODES:
        raise ValueError("background mode must be transparent, light, or dark")
    return {
        "transparent": mode == "transparent",
        "facecolor": {"transparent": "none", "light": "white", "dark": "black"}[mode],
    }


def _resolve_background(opts):
    """Resolve a preset without overwriting caller colors or runtime scaling."""
    mode = opts.figure.background_mode
    if mode is None:
        return opts
    if mode not in BACKGROUND_MODES:
        raise ValueError("background mode must be transparent, light, or dark")
    resolved = replace(
        opts,
        figure=replace(opts.figure, background="black" if mode == "dark" else "white"),
    )
    if mode == "dark":
        resolved.mono = replace(
            opts.mono, edgecolor="white",
            char_color="white" if _is_black(opts.mono.char_color) else opts.mono.char_color,
            char_background_color="black",
        )
        resolved.bond = replace(opts.bond, color="white", ion_color="white")
        resolved.peptide = replace(opts.peptide, color="white")
        resolved.end_label = replace(opts.end_label, color="white")
        resolved.adduct = replace(opts.adduct, color="white")
    return resolved


def _is_black(color):
    """Recognize default black labels, including equivalent color spellings."""
    from matplotlib.colors import to_rgba

    return color is not None and color != "" and to_rgba(color) == to_rgba("black")


def _draw_mono_with_background(*, opts, mono, **kwargs):
    """Apply the preset to one symbol while retaining center/custom text colors."""
    from matplotlib.patches import Patch

    try:
        from .draw_mono import draw_mono
    except ImportError:
        from draw_mono import draw_mono

    dark = opts.figure.background_mode == "dark"
    if dark and not isinstance(mono, str):
        mono = copy(mono)
        mono.substituents = [copy(sub) for sub in getattr(mono, "substituents", ())]
        for sub in mono.substituents:
            color = getattr(sub, "txtcolor", "") or getattr(sub, "textcolor", "")
            if (getattr(sub, "position", "U") or "U").upper() != "C" and _is_black(color):
                sub.txtcolor = "white"
                sub.textcolor = "white"
    if dark:
        kwargs["subs_default_color"] = "white"
    info = draw_mono(mono=mono, **kwargs)
    # Blank dots historically hard-code their border to black in draw_shape.
    if dark and info.shape == "dot":
        for artist in info.artists:
            if isinstance(artist, Patch):
                artist.set_edgecolor(opts.mono.edgecolor)
    return info
