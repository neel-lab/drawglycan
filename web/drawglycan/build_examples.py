"""Generate a self-contained pyDrawGlycan gallery from an Excel workbook."""

from __future__ import annotations

import argparse
import base64
from dataclasses import dataclass
import html
from pathlib import Path
import tempfile
from typing import Iterable

from openpyxl import load_workbook

try:
    from .rendering import DrawingRequest, render_drawing
except ImportError:
    from rendering import DrawingRequest, render_drawing

WEB_ROOT = Path(__file__).resolve().parent
DEFAULT_WORKBOOK = WEB_ROOT / "drawglycan_examples.xlsx"
DEFAULT_OUTPUT = WEB_ROOT / "drawglycan_examples.html"

@dataclass(frozen=True)
class Example:
    """One workbook-backed drawing example."""

    sheet: str
    row: int
    iupac: str
    orientation: str | None = None


def read_examples(workbook: Path, sheets: Iterable[str]) -> list[Example]:
    """Read non-empty IUPAC cells and optional per-row orientations.

    Args:
        workbook: Input XLSX path.
        sheets: Worksheet names in display order.

    Returns:
        Examples in workbook row order.

    Raises:
        ValueError: If a requested sheet or unique IUPAC heading is absent,
            Orientation headings are duplicated, or an orientation is invalid.
    """
    if not workbook.is_file():
        raise ValueError(f"Workbook not found: {workbook}")
    selected = [str(name).strip() for name in sheets]
    if not selected or any(not name for name in selected):
        raise ValueError("Select at least one non-empty worksheet name.")
    if len(set(selected)) != len(selected):
        raise ValueError("Worksheet selections must be unique.")

    book = load_workbook(workbook, read_only=True, data_only=True)
    examples: list[Example] = []
    try:
        for sheet_name in selected:
            if sheet_name not in book.sheetnames:
                raise ValueError(
                    f"Workbook {workbook} does not contain worksheet {sheet_name!r}."
                )
            sheet = book[sheet_name]
            header_row = next(sheet.iter_rows(min_row=1, max_row=1))
            headers = [str(cell.value or "").strip().lower() for cell in header_row]
            matches = [index for index, value in enumerate(headers) if value == "iupac"]
            if len(matches) != 1:
                raise ValueError(
                    f"Worksheet {sheet_name!r} must contain exactly one IUPAC column."
                )
            column = matches[0] + 1
            orientation_matches = [
                index for index, value in enumerate(headers) if value == "orientation"
            ]
            if len(orientation_matches) > 1:
                raise ValueError(
                    f"Worksheet {sheet_name!r} must contain at most one Orientation column."
                )
            orientation_column = (
                orientation_matches[0] + 1 if orientation_matches else None
            )
            for row_number in range(2, sheet.max_row + 1):
                value = sheet.cell(row=row_number, column=column).value
                if value is None or not str(value).strip():
                    continue
                orientation = None
                if orientation_column is not None:
                    raw_orientation = sheet.cell(
                        row=row_number, column=orientation_column
                    ).value
                    if raw_orientation is not None:
                        orientation = str(raw_orientation).strip().lower() or None
                    if orientation not in (None, "left", "up"):
                        raise ValueError(
                            f"Worksheet {sheet_name!r} row {row_number}: invalid "
                            f"Orientation {raw_orientation!r}; use 'left', 'up', or blank."
                        )
                examples.append(
                    Example(
                        sheet=sheet_name, row=row_number, iupac=str(value).strip(),
                        orientation=orientation,
                    )
                )
    finally:
        book.close()
    if not examples:
        raise ValueError("The selected worksheets contain no IUPAC examples.")
    return examples


def build_gallery(
    examples: Iterable[Example],
    *,
    orientation: str = "left",
    linkage_labels: str = "known",
    symbol_size: float = 0.65,
    width: float = 6.0,
    height: float = 6.0,
) -> str:
    """Render examples and return a complete self-contained HTML gallery."""
    cards: list[str] = []
    failures: list[str] = []
    for number, example in enumerate(examples, start=1):
        try:
            rendered = render_drawing(
                DrawingRequest.from_mapping(
                    {
                        "structure": example.iupac,
                        "analyte": "auto",
                        "orientation": example.orientation or orientation,
                        "linkage_labels": linkage_labels,
                        "symbol_size": symbol_size,
                        "width": width,
                        "height": height,
                        "background": "light",
                        "format": "svg",
                    }
                )
            )
        except Exception as exc:
            failures.append(
                f"{example.sheet} row {example.row}: {example.iupac}\n  {exc}"
            )
            continue

        encoded = base64.b64encode(rendered.content).decode("ascii")
        cards.append(
            _example_card(
                number,
                html.escape(example.sheet),
                example.row,
                html.escape(example.iupac),
                encoded,
            )
        )
    if failures:
        raise ValueError(
            f"Failed to render {len(failures)} example(s):\n" + "\n".join(failures)
        )
    return _gallery_document("\n".join(cards), len(cards))


def write_gallery(document: str, output: Path) -> None:
    """Atomically replace the gallery with a complete UTF-8 document."""
    output = output.expanduser().resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", newline="\n",
            prefix=f".{output.stem}-", suffix=".tmp",
            dir=output.parent, delete=False,
        ) as stream:
            stream.write(document)
            temporary = Path(stream.name)
        temporary.replace(output)
    finally:
        if temporary is not None and temporary.exists():
            temporary.unlink()


def _example_card(number: int, sheet: str, row: int, iupac: str, image: str) -> str:
    return f"""
<article class="example-card">
  <section class="iupac-panel">
    <div class="example-meta">{sheet}, row {row}</div>
    <pre><code class="iupac-text">{iupac}</code></pre>
    <button type="button" class="copy-button">Copy IUPAC</button>
    <span class="copy-status" role="status" aria-live="polite"></span>
  </section>
  <figure class="drawing-panel">
    <img src="data:image/svg+xml;base64,{image}" alt="SNFG drawing for example {number}">
  </figure>
</article>"""


def _gallery_document(cards: str, count: int) -> str:
    """Wrap example cards in portable HTML, CSS, and JavaScript."""
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>pyDrawGlycan examples</title>
<style>
:root {{ color-scheme:light; --blue:#164f86; --ink:#17212b; --line:#d8e1e8; --soft:#f4f8fb; }}
* {{ box-sizing:border-box; }}
body {{ margin:0; font-family:Arial,Helvetica,sans-serif; color:var(--ink); background:#eef3f7; }}
header {{ background:linear-gradient(125deg,#0b3e70,#1976a3); color:white; padding:1.4rem max(1rem,calc((100% - 1180px)/2)); }}
header h1 {{ margin:0 0 .3rem; font-size:clamp(1.6rem,4vw,2.35rem); }}
header p {{ margin:.25rem 0; max-width:60rem; }}
header a {{ color:white; }}
main {{ width:min(1180px,calc(100% - 2rem)); margin:1.25rem auto 3rem; }}
.summary {{ margin:0 0 1rem; color:#465766; }}
.example-card {{ display:grid; grid-template-columns:minmax(0,42%) minmax(0,58%); grid-template-areas:"iupac drawing"; background:white; border:1px solid var(--line); border-radius:12px; margin:0 0 1rem; overflow:hidden; box-shadow:0 4px 14px rgba(20,48,70,.06); }}
.iupac-panel {{ grid-area:iupac; padding:1rem; background:var(--soft); border-right:1px solid var(--line); }}
.example-meta {{ color:#52697b; font-size:.82rem; font-weight:700; margin-bottom:.6rem; text-transform:uppercase; letter-spacing:.03em; }}
pre {{ margin:0 0 .8rem; white-space:pre-wrap; overflow-wrap:anywhere; font-size:.9rem; line-height:1.45; }}
.copy-button {{ border:0; border-radius:6px; background:var(--blue); color:white; font-weight:700; padding:.55rem .8rem; cursor:pointer; }}
.copy-button:hover {{ background:#0d3d68; }}
.copy-button:focus-visible {{ outline:3px solid #f2b134; outline-offset:2px; }}
.copy-status {{ margin-left:.6rem; color:#2d6844; font-size:.88rem; }}
.drawing-panel {{ grid-area:drawing; display:flex; align-items:center; justify-content:center; margin:0; padding:.8rem; min-height:250px; }}
.drawing-panel img {{ display:block; width:100%; max-height:430px; object-fit:contain; }}
@media (max-width:720px) {{
  .example-card {{ grid-template-columns:1fr; grid-template-areas:"drawing" "iupac"; }}
  .iupac-panel {{ border-right:0; border-top:1px solid var(--line); }}
}}
</style>
</head>
<body>
<header>
  <h1>pyDrawGlycan examples</h1>
  <p>Copy any IUPAC-condensed string and paste it into the <a href="/drawglycan/">pyDrawGlycan drawing tool</a>.</p>
</header>
<main>
  <p class="summary">{count} examples generated from the editable workbook.</p>
{cards}
</main>
<script>
for (const button of document.querySelectorAll('.copy-button')) {{
  button.addEventListener('click', async () => {{
    const panel = button.closest('.iupac-panel');
    const text = panel.querySelector('.iupac-text').textContent;
    const status = panel.querySelector('.copy-status');
    try {{
      await navigator.clipboard.writeText(text);
    }} catch (_error) {{
      const area = document.createElement('textarea');
      area.value = text; document.body.appendChild(area); area.select();
      document.execCommand('copy'); area.remove();
    }}
    status.textContent = 'Copied';
    window.setTimeout(() => {{ status.textContent = ''; }}, 1800);
  }});
}}
</script>
</body>
</html>
"""


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Regenerate the self-contained pyDrawGlycan example gallery."
    )
    parser.add_argument("--workbook", type=Path, default=DEFAULT_WORKBOOK)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--sheet", action="append", dest="sheets",
        help="Worksheet to include; may be repeated (default: Sheet1).",
    )
    parser.add_argument("--orientation", choices=["left", "up"], default="left")
    parser.add_argument(
        "--linkage-labels", choices=["known", "all", "none"], default="known"
    )
    parser.add_argument("--symbol-size", type=float, default=0.65)
    parser.add_argument("--width", type=float, default=6.0)
    parser.add_argument("--height", type=float, default=6.0)
    return parser


def main() -> int:
    """Run the workbook-to-HTML gallery generator."""
    parser = _build_parser()
    args = parser.parse_args()
    try:
        examples = read_examples(
            args.workbook.expanduser().resolve(), args.sheets or ["Sheet1"]
        )
        document = build_gallery(
            examples, orientation=args.orientation,
            linkage_labels=args.linkage_labels, symbol_size=args.symbol_size,
            width=args.width, height=args.height,
        )
        write_gallery(document, args.output)
    except Exception as exc:
        parser.exit(1, f"error: {exc}\n")
    print(f"Generated {len(examples)} examples: {args.output.expanduser().resolve()}")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
