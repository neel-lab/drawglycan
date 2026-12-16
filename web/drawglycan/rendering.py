"""Headless rendering support for the pyDrawGlycan web application."""

from __future__ import annotations

from dataclasses import dataclass
from io import BytesIO
import math
from typing import Any, Mapping, cast

import matplotlib

matplotlib.use("Agg", force=True)

import matplotlib.pyplot as plt

from drawglycan.analyte import AnalyteType, detect_analyte_type
from drawglycan.draw_glycan import draw_glycan
from drawglycan.draw_glycopeptide import draw_glycopeptide
from drawglycan.draw_param import DrawOptions
from drawglycan.background import BACKGROUND_MODES, _background_savefig_kwargs

MAX_STRUCTURE_LENGTH = 10_000
MAX_TITLE_LENGTH = 200
MAX_PNG_PIXELS = 20_000_000
SUPPORTED_FORMATS = {
    "svg": "image/svg+xml",
    "png": "image/png",
    "pdf": "application/pdf",
}

class DrawingRequestError(ValueError):
    """Report invalid user-controlled drawing input."""

@dataclass(frozen=True)
class DrawingRequest:
    """Validated options for one web or gallery drawing."""

    structure: str
    analyte: str = "auto"
    orientation: str = "left"
    linkage_labels: str = "known"
    symbol_size: float = 0.65
    title: str = ""
    width: float = 6.0
    height: float = 6.0
    background: str = "transparent"
    dpi: int = 300
    output_format: str = "svg"

    @classmethod
    def from_mapping(cls, values: Mapping[str, Any]) -> "DrawingRequest":
        """Validate a JSON-style mapping and construct a drawing request.

        Args:
            values: User-supplied keys and values.

        Returns:
            A normalized, validated request.

        Raises:
            DrawingRequestError: If a field is missing or invalid.
        """
        if not isinstance(values, Mapping):
            raise DrawingRequestError("The request body must be a JSON object.")
        allowed = {
            "structure", "analyte", "orientation", "linkage_labels",
            "symbol_size", "title", "width", "height", "background", "dpi",
            "format",
        }
        unknown = sorted(set(values) - allowed)
        if unknown:
            raise DrawingRequestError(
                "Unknown option(s): " + ", ".join(str(item) for item in unknown)
            )
        structure = str(values.get("structure", "")).strip()
        if not structure:
            raise DrawingRequestError("Enter an IUPAC-condensed structure.")
        if len(structure) > MAX_STRUCTURE_LENGTH:
            raise DrawingRequestError(
                f"The structure must contain at most {MAX_STRUCTURE_LENGTH:,} characters."
            )
        analyte = _choice(
            values.get("analyte", "auto"), "analyte",
            {"auto", "glycan", "glycopeptide"},
        )
        orientation = _choice(
            values.get("orientation", "left"), "orientation", {"left", "up"}
        )
        linkage_labels = _choice(
            values.get("linkage_labels", "known"), "linkage_labels",
            {"known", "all", "none"},
        )
        symbol_size = _finite_float(
            values.get("symbol_size", 0.65), "symbol_size", 0.35, 1.20
        )
        width = _finite_float(values.get("width", 6.0), "width", 2.0, 20.0)
        height = _finite_float(values.get("height", 6.0), "height", 2.0, 20.0)
        background = _choice(
            values.get("background", "transparent"), "background",
            set(BACKGROUND_MODES),
        )
        output_format = _choice(
            values.get("format", "svg"), "format", set(SUPPORTED_FORMATS)
        )
        title = str(values.get("title", "")).strip()
        if len(title) > MAX_TITLE_LENGTH:
            raise DrawingRequestError(
                f"The title must contain at most {MAX_TITLE_LENGTH} characters."
            )
        dpi = _integer(values.get("dpi", 300), "dpi", 72, 1200)
        if output_format == "png":
            pixel_count = (width * dpi) * (height * dpi)
            if pixel_count > MAX_PNG_PIXELS:
                raise DrawingRequestError(
                    "The requested PNG is too large. Reduce its width, height, "
                    "or DPI so it contains no more than 20 million pixels."
                )
        return cls(
            structure=structure, analyte=analyte, orientation=orientation,
            linkage_labels=linkage_labels, symbol_size=symbol_size, title=title,
            width=width, height=height, background=background, dpi=dpi,
            output_format=output_format,
        )

@dataclass(frozen=True)
class RenderedDrawing:
    """Serialized result of one drawing request."""

    content: bytes
    media_type: str
    filename: str
    analyte: AnalyteType

def render_drawing(request: DrawingRequest) -> RenderedDrawing:
    """Render a validated request entirely in memory.

    Args:
        request: Validated drawing settings.

    Returns:
        Serialized image content and response metadata.

    Raises:
        DrawingRequestError: If analyte detection or rendering fails.
    """
    try:
        analyte = (
            detect_analyte_type(request.structure)
            if request.analyte == "auto"
            else cast(AnalyteType, request.analyte)
        )
    except Exception as exc:
        raise DrawingRequestError(
            f"Unable to detect the structure type: {exc}"
        ) from exc
    opts = DrawOptions()
    opts.figure.figsize = (request.width, request.height)
    opts.figure.dpi = 120
    opts.figure.background_mode = request.background
    opts.mono.size = request.symbol_size
    opts.bond.linkage_display = request.linkage_labels
    opts.glycan_layout.orientation = (
        request.orientation if analyte == "glycan" else "up"
    )
    fig = None
    try:
        if analyte == "glycopeptide":
            fig, _axes, _info = draw_glycopeptide(
                request.structure, opts=opts, title=request.title or None
            )
        else:
            fig, _axes, _info = draw_glycan(
                request.structure, opts=opts, title=request.title or None
            )
        output = BytesIO()
        fig.savefig(
            output, format=request.output_format, bbox_inches="tight",
            pad_inches=0.05,
            **_background_savefig_kwargs(request.background),
            dpi=request.dpi if request.output_format == "png" else 120,
        )
        return RenderedDrawing(
            content=output.getvalue(),
            media_type=SUPPORTED_FORMATS[request.output_format],
            filename=f"{analyte}.{request.output_format}", analyte=analyte,
        )
    except DrawingRequestError:
        raise
    except Exception as exc:
        raise DrawingRequestError(
            f"The structure could not be rendered: {exc}"
        ) from exc
    finally:
        if fig is not None:
            plt.close(fig)

def _choice(value: Any, name: str, choices: set[str]) -> str:
    """Validate a case-normalized enumerated value."""
    result = str(value).strip().lower()
    if result not in choices:
        raise DrawingRequestError(
            f"{name} must be one of: {', '.join(sorted(choices))}."
        )
    return result

def _finite_float(value: Any, name: str, minimum: float, maximum: float) -> float:
    """Validate a finite floating-point range."""
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise DrawingRequestError(f"{name} must be a number.") from exc
    if not math.isfinite(result) or not minimum <= result <= maximum:
        raise DrawingRequestError(
            f"{name} must be from {minimum:g} to {maximum:g}."
        )
    return result

def _integer(value: Any, name: str, minimum: int, maximum: int) -> int:
    """Validate an integer range without silently truncating values."""
    if isinstance(value, bool):
        raise DrawingRequestError(f"{name} must be an integer.")
    try:
        numeric = float(value)
    except (TypeError, ValueError) as exc:
        raise DrawingRequestError(f"{name} must be an integer.") from exc
    if not math.isfinite(numeric) or not numeric.is_integer():
        raise DrawingRequestError(f"{name} must be an integer.")
    result = int(numeric)
    if not minimum <= result <= maximum:
        raise DrawingRequestError(
            f"{name} must be from {minimum} to {maximum}."
        )
    return result
