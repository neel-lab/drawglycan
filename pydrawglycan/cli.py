"""Command-line glycan and glycopeptide drawing.

This module provides the drawing-specific command parser and renderer dispatch.
It is intentionally separate from the theoretical fragment generators because
the input may be a plain structure or an annotated IUPAC string containing
fragmentation markers.

The installed ``pydrawglycan-draw`` command and ``python -m pydrawglycan``
invoke this module's main function with drawing arguments.

Examples:
    Let pyDrawGlycan detect the analyte type and save the default SVG::

        pydrawglycan-draw "Gal(b1-4)GlcNAc"

    Draw a glycopeptide and select PNG output and resolution::

        pydrawglycan-draw "PEPTS[Gal(b1-3)GalNAc]IDEK" --output glycopeptide.png --dpi 600

    Override automatic detection or read a long structure from a file::

        pydrawglycan-draw glycan "Gal(b1-4)GlcNAc" --orientation up
        pydrawglycan-draw glycopeptide --input-file structure.txt --output glycopeptide.svg
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys
from typing import cast, Literal, Optional

from .analyte import AnalyteType, detect_analyte_type
from .draw_param import DrawOptions
from .background import BACKGROUND_MODES, _background_savefig_kwargs


DrawingMode = Literal["auto", "glycan", "glycopeptide"]
_EXPLICIT_MODES = {"glycan", "glycopeptide"}


def _symbol_size(value: str) -> float:
    """Parse the symbol-size range exposed by the drawing GUI."""
    try:
        number = float(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            "must be a number from 0.35 to 1.20"
        ) from exc
    if not 0.35 <= number <= 1.20:
        raise argparse.ArgumentTypeError("must be from 0.35 to 1.20")
    return number


def _load_structure(structure: Optional[str], input_file: Optional[str]) -> str:
    """Load one IUPAC glycan or glycopeptide string.

    Args:
        structure: Structure supplied directly on the command line.
        input_file: Text file containing the structure. ``-`` reads stdin.

    Returns:
        A non-empty structure string.

    Raises:
        ValueError: If neither or both input methods are supplied, or if the
            resulting structure is empty.
    """
    if bool(structure) == bool(input_file):
        raise ValueError("Supply exactly one of STRUCTURE or --input-file.")

    if input_file:
        if input_file == "-":
            value = sys.stdin.read()
        else:
            value = Path(input_file).expanduser().read_text(encoding="utf-8")
    else:
        value = structure or ""

    value = value.strip()
    if not value:
        raise ValueError("The glycan or glycopeptide structure is empty.")
    return value


def _output_path(value: Optional[str], analyte: str) -> Path:
    """Resolve the drawing output path and validate its extension."""
    path = Path(value or f"{analyte}.svg").expanduser()
    if not path.suffix:
        path = path.with_suffix(".svg")
    if path.suffix.lower() not in {".svg", ".png", ".pdf"}:
        raise ValueError("Drawing output must use .svg, .png, or .pdf.")
    path.parent.mkdir(parents=True, exist_ok=True)
    return path.resolve()


class _HelpFormatter(argparse.RawDescriptionHelpFormatter):
    """Preserve multiline examples in CLI descriptions and epilogs."""


def _add_structure_arguments(parser: argparse.ArgumentParser) -> None:
    """Add structure inputs shared by both drawing modes."""
    inputs = parser.add_argument_group("structure input")
    inputs.add_argument(
        "structure",
        nargs="?",
        metavar="STRUCTURE",
        help=(
            "Extended-IUPAC structure supplied directly on the command line. "
            "Use --input-file instead for long inputs."
        ),
    )
    inputs.add_argument(
        "--input-file",
        metavar="FILE",
        help=(
            "UTF-8 text file containing one structure; use '-' to read from "
            "standard input. Supply exactly one of STRUCTURE or --input-file."
        ),
    )


def _add_figure_arguments(
    parser: argparse.ArgumentParser,
    *,
    default_output: str,
    include_orientation: bool,
) -> None:
    """Add figure and export options to an analyte-specific parser."""
    defaults = DrawOptions()
    figure = parser.add_argument_group("figure layout")
    if include_orientation:
        figure.add_argument(
            "--orientation",
            choices=["left", "up"],
            default="left",
            help=(
                "Glycan orientation: reducing end at right for left, or at "
                "bottom for up (default: left)."
            ),
        )
    figure.add_argument(
        "--linkage-labels",
        choices=["known", "all", "none"],
        default=defaults.bond.linkage_display,
        help=(
            "Display known, all, or no glycosidic linkage labels "
            f"(default: {defaults.bond.linkage_display})."
        ),
    )
    figure.add_argument(
        "--symbol-size",
        type=_symbol_size,
        default=defaults.mono.size,
        metavar="VALUE",
        help=(
            "Monosaccharide symbol size from 0.35 to 1.20 "
            f"(default: {defaults.mono.size:.2f})."
        ),
    )
    figure.add_argument(
        "--title",
        default=None,
        metavar="TEXT",
        help="Optional figure title (default: no title).",
    )
    figure.add_argument(
        "--width",
        type=float,
        default=None,
        metavar="INCHES",
        help="Figure width in inches (default: 6.0).",
    )
    figure.add_argument(
        "--height",
        type=float,
        default=None,
        metavar="INCHES",
        help="Figure height in inches (default: 6.0).",
    )

    output = parser.add_argument_group("output and display")
    output.add_argument(
        "-o",
        "--output",
        metavar="FILE",
        help=(
            "Output path ending in .svg, .png, or .pdf. A missing extension "
            f"becomes .svg (default: {default_output})."
        ),
    )
    output.add_argument(
        "--dpi",
        type=int,
        default=None,
        metavar="N",
        help="Positive output resolution, mainly for PNG (default: 400).",
    )
    output.add_argument(
        "--background",
        choices=BACKGROUND_MODES,
        default="transparent",
        help="Background mode (default: transparent).",
    )
    output.add_argument(
        "--show",
        action="store_true",
        help="Open a Matplotlib window after saving (default: do not open).",
    )


def _build_parser(mode: DrawingMode = "auto") -> argparse.ArgumentParser:
    """Build one automatic or analyte-specific drawing parser."""
    suffix = "" if mode == "auto" else f" {mode}"
    if mode == "auto":
        description = (
            "Draw an extended-IUPAC glycan or glycopeptide as an SNFG figure. "
            "The analyte type is detected automatically."
        )
        epilog = (
            "Examples:\n"
            "  python -m pydrawglycan \"Gal(b1-4)GlcNAc\"\n"
            "  python -m pydrawglycan "
            "\"PEPTS[Gal(b1-3)GalNAc]IDEK\" -o glycopeptide.png\n\n"
            "If automatic detection is incorrect, place an override before "
            "the structure:\n"
            "  python -m pydrawglycan glycan STRUCTURE [options]\n"
            "  python -m pydrawglycan glycopeptide STRUCTURE [options]"
        )
        default_output = "<detected-type>.svg"
    elif mode == "glycan":
        description = (
            "Draw a standalone extended-IUPAC glycan, overriding automatic "
            "analyte detection."
        )
        epilog = (
            "Example:\n"
            "  python -m pydrawglycan glycan "
            "\"Gal(b1-4)GlcNAc\" --orientation up -o glycan.svg"
        )
        default_output = "glycan.svg"
    else:
        description = (
            "Draw an extended-IUPAC glycopeptide, overriding automatic "
            "analyte detection. Attached glycans use a fixed upward "
            "orientation."
        )
        epilog = (
            "Example:\n"
            "  python -m pydrawglycan glycopeptide "
            "\"PEPTS[Gal(b1-3)GalNAc]IDEK\" -o glycopeptide.png --dpi 600"
        )
        default_output = "glycopeptide.svg"

    parser = argparse.ArgumentParser(
        prog=f"python -m pydrawglycan{suffix}",
        description=description,
        epilog=epilog,
        formatter_class=_HelpFormatter,
    )
    _add_structure_arguments(parser)
    _add_figure_arguments(
        parser,
        default_output=default_output,
        include_orientation=mode != "glycopeptide",
    )
    parser.set_defaults(
        requested_analyte=mode,
        orientation="up" if mode == "glycopeptide" else "left",
    )
    return parser


def _parse_arguments(
    argv: Optional[list[str]],
) -> tuple[argparse.ArgumentParser, argparse.Namespace]:
    """Select the correct help surface and parse drawing arguments."""
    values = list(sys.argv[1:] if argv is None else argv)
    mode: DrawingMode = "auto"
    if values and values[0] in _EXPLICIT_MODES:
        mode = cast(DrawingMode, values.pop(0))
    parser = _build_parser(mode)
    return parser, parser.parse_args(values)


def main(argv: Optional[list[str]] = None) -> int:
    """Draw one structure from command-line arguments.

    The installed ``pydrawglycan-draw`` entry point passes drawing arguments
    directly to this function, without an executable name or subcommand.

    Args:
        argv: Drawing arguments following ``pydrawglycan-draw``. ``None`` uses
            the arguments in :data:`sys.argv`.

    Returns:
        Zero after the drawing is saved successfully.

    Raises:
        SystemExit: If help is requested, command-line arguments are invalid,
            the structure cannot be rendered, or the output cannot be saved.

    Examples:
        Use the installed console command with automatic analyte detection::

            pydrawglycan-draw "Gal(b1-4)GlcNAc" --output glycan.svg

        Use the equivalent module command from a source checkout::

            python -m pydrawglycan "PEPTS[Gal(b1-3)GalNAc]IDEK" --output glycopeptide.png

        Call this function from Python, omitting ``pydrawglycan-draw``::

            from pydrawglycan.cli import main

            exit_code = main([
                "glycan",
                "Gal(b1-4)GlcNAc",
                "--output",
                "glycan.svg",
            ])
    """
    parser, args = _parse_arguments(argv)
    effective_analyte: Optional[AnalyteType] = None
    render_started = False

    try:
        structure = _load_structure(args.structure, args.input_file)
        if args.requested_analyte == "auto":
            effective_analyte = detect_analyte_type(structure)
        else:
            effective_analyte = args.requested_analyte
        output = _output_path(args.output, effective_analyte)

        try:
            from .draw_glycan import draw_glycan
            from .draw_glycopeptide import draw_glycopeptide
        except ImportError:
            from draw_glycan import draw_glycan
            from draw_glycopeptide import draw_glycopeptide

        opts = DrawOptions()
        opts.figure.background_mode = args.background
        opts.glycan_layout.orientation = (
            args.orientation if effective_analyte == "glycan" else "up"
        )
        opts.bond.linkage_display = args.linkage_labels
        opts.mono.size = args.symbol_size
        if args.width is not None or args.height is not None:
            current_width, current_height = opts.figure.figsize
            opts.figure.figsize = (
                args.width if args.width is not None else current_width,
                args.height if args.height is not None else current_height,
            )
        if args.dpi is not None:
            if args.dpi < 1:
                raise ValueError("--dpi must be a positive integer.")
            opts.figure.dpi = args.dpi

        render_started = True
        if effective_analyte == "glycan":
            fig, _ax, _info = draw_glycan(
                structure,
                opts=opts,
                title=args.title,
            )
        else:
            fig, _ax, _info = draw_glycopeptide(
                structure,
                opts=opts,
                title=args.title,
            )

        fig.savefig(
            output,
            format=output.suffix.lstrip(".").lower(),
            bbox_inches="tight",
            pad_inches=0.05,
            **_background_savefig_kwargs(args.background),
            dpi=args.dpi,
        )

        if args.show:
            import matplotlib.pyplot as plt

            plt.show()
        else:
            import matplotlib.pyplot as plt

            plt.close(fig)

        if args.requested_analyte == "auto":
            print(f"Detected analyte: {effective_analyte}")
        print(f"Saved drawing: {output}")
        return 0
    except Exception as exc:
        message = f"error: {exc}"
        if (
            args.requested_analyte == "auto"
            and effective_analyte is not None
            and render_started
        ):
            other = (
                "glycopeptide" if effective_analyte == "glycan" else "glycan"
            )
            message += (
                f"\nAuto-detected {effective_analyte}. If that is incorrect, "
                "retry with:\n"
                f"  python -m pydrawglycan {other} STRUCTURE [options]"
            )
        parser.exit(2, f"{message}\n")
