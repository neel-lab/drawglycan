"""SNFG glycan and glycopeptide parsing and drawing tools."""

from __future__ import annotations

from importlib import import_module
from typing import Any

# Import both drawing submodules before binding the public function names.
# Loading a submodule sets its name on the package, which would otherwise
# replace the corresponding lazy function export with a module.
from .draw_glycan import draw_glycan, draw_glycan_fragment
from .draw_glycopeptide import draw_glycopeptide, draw_glycopeptide_fragment

__all__ = [
    "DrawOptions",
    "deduplicate_glycans",
    "draw_glycan",
    "draw_glycan_fragment",
    "draw_glycopeptide",
    "draw_glycopeptide_fragment",
    "parse_glycan",
    "parse_glycopeptide",
]


def __getattr__(name: str) -> Any:
    """Load the remaining public objects when requested.

    Args:
        name: Public attribute name.

    Returns:
        The requested class or function.

    Raises:
        AttributeError: If `name` is not part of the public API.
    """
    if name == "DrawOptions":
        from .draw_param import DrawOptions

        return DrawOptions
    if name == "deduplicate_glycans":
        from .equivalence import deduplicate_glycans

        return deduplicate_glycans
    if name in {"parse_glycan", "parse_glycopeptide"}:
        module = import_module(".parse_IUPAC", __name__)
        return getattr(module, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
