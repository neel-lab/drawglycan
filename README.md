# pyDrawGlycan

pyDrawGlycan creates publication-quality SNFG drawings from glycan and
glycopeptide IUPAC-condensed input. Use this guide for the drawing GUI,
command-line drawing, extended notation, and Python APIs. The parser stores
free glycans and glycopeptides in a common glycoconjugate representation.
[Extended notation](#extended-iupac-condensed-notation) associates fragmentation
annotations with the bonds or residues shown in a drawing.

- [GUI workflow](#gui-workflow)
- [Command-line usage](#command-line-usage)
- [Extended IUPAC-condensed notation](#extended-iupac-condensed-notation)
- [Python API](#python-api)

## Installation

Requires Python 3.10 or later. From this source checkout:

```text
python -m pip install .
```

The single `requirements.txt` lists Matplotlib, NumPy, pandas, PySide6, and
openpyxl. A normal installation includes desktop GUI and Excel support.

## GUI workflow

Launch pyDrawGlycan with:

```text
pydrawglycan-gui
```

Then:

1. Paste an IUPAC-condensed glycan or glycopeptide sequence into the
   **Structure** box, or load one of the built-in examples.
2. Leave **Type** on automatic detection unless you need to override it.
3. Select the orientation, linkage-label style, symbol size, canvas size, and
   **Background**: **Transparent** (default), **Light**, or **Dark**.
4. Select **Render** to update the preview.
5. Select **Save PNG**, **Save SVG**, or **Save PDF**.

A simple glycan input is:

```text
Gal(b1-4)GlcNAc
```

A glycopeptide places the glycan in square brackets after its attachment
residue:

```text
PEPTS[Gal(b1-3)GalNAc]IDEK
```

## Command-line usage

Draw a glycan or glycopeptide directly from the terminal:

```text
python -m pydrawglycan "Gal(b1-4)GlcNAc" --output glycan.svg
python -m pydrawglycan "PEPTS[Gal(b1-3)GalNAc]IDEK" --output glycopeptide.png --dpi 600
python -m pydrawglycan "Gal(b1-4)GlcNAc" --background dark --output glycan.png
```

The drawing command automatically distinguishes glycans from glycopeptides and
supports SVG, PNG, and PDF output. Specify the analyte only when automatic
detection needs to be overridden:

```text
python -m pydrawglycan glycan "Gal(b1-4)GlcNAc"
python -m pydrawglycan glycopeptide "PEPTS[Gal(b1-3)GalNAc]IDEK"
python -m pydrawglycan glycan --help
python -m pydrawglycan glycopeptide --help
```

After an editable installation, `pydrawglycan-draw ...` is equivalent to
`python -m pydrawglycan ...`.

Use `--background transparent`, `--background light`, or `--background dark`.
Transparent is the default and exports without a background; the desktop preview
uses white behind it. Light uses a white background. Dark uses black with white
outlines, bonds, ordinary labels, and peptide text. Symbol fills and center-text
colors stay unchanged. Black labels outside symbols become white, while non-black
custom substituent colors remain unchanged. The selected mode applies to PNG,
SVG, and PDF exports. The former `--opaque` flag has been removed; use
`--background light` instead.

## Extended IUPAC-condensed notation

pyDrawGlycan extends IUPAC-condensed notation with optional flags for graphical
layout, annotations, fragmentation, and non-carbohydrate attachments. Flags
are written inside a residue's linkage parentheses and may include quoted text.
Several compatible flags can be combined on the same residue.

| Feature family | Syntax | Representative example | Effect in pyDrawGlycan |
| --- | --- | --- | --- |
| Substituents and custom text | `-U"text"`, `-D"text"`, `-C"text"`, `-CI"text"` | `Neu5Ac(a6-U"9Ac")` | Places text above, below, or within a symbol; `-CI` uses italic text. |
| Branching and placement | `[...]`, `-PL`, `-PR`, `-P`, `-PN` | `Man(a3)[Man(a6)]Man(b4)GlcNAc` | Defines branches or controls perpendicular residue placement. |
| Variable and ambiguous components | `{...}`, `-VAR"[m-n]"`, `-POS"*n"` | `{Neu5Ac(??-VAR"[0-2]")}` | Represents variable abundance, components without a fixed location, and candidate-position markers. |
| Repeat units | `-RS`, `-RE"text"` | `Gal(b4-RS)GlcNAc(b3-RE"1-7")` | Marks the beginning and end of a repeating segment and displays its range or label. |
| Replacements and attachment labels | `-CHAR"text"`, `Blank()`, `-ANOMER"text"` | `GlcNAc(b)(-ANOMER"Asn")` | Replaces symbols with text or adds placeholder and reducing-end attachment labels. |
| Fragmentation annotations | `-B`, `-Y`, `-A`, `-X`; peptide `-a`, `-b`, `-c`, `-x`, `-y`, `-z` | `GlcNAc(b2-A"0,2A4")` | Draws glycosidic, cross-ring, or peptide-backbone cleavage annotations. |
| Bond rendering | `-DOUBLE`, `-DASH`, `-PTYPE` | `Rib(51-PTYPE-C"o")Rib(53-PTYPE-C"o")GalNAc` | Draws double, dashed, or P-labelled bonds; P-type bonds also accept numeric linkage-position pairs. |
| Glycopeptides and modifications | `[glycan]` after an amino acid; `(Unimod:n)` | `N[Man(b4)GlcNAc]`; `M(Unimod:35)` | Attaches a glycan or modification to the immediately preceding amino acid. |
| Adduct and charge display | `-ADDUCT"text"` | `PEPTIDE(-ADDUCT"3H+")` | Encloses the structure in an adduct bracket and displays the supplied label. |

## Python API

### Drawing and parsing

```python
from pydrawglycan.draw_param import DrawOptions
from pydrawglycan.draw_glycan import draw_glycan

options = DrawOptions()
options.glycan_layout.orientation = "left"
options.figure.figsize = (6.0, 4.0)

figure, axes, render_info = draw_glycan(
    "Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc",
    opts=options,
)
figure.savefig("glycan.svg", bbox_inches="tight")
```

Set `options.figure.background_mode` to `"transparent"`, `"light"`, or `"dark"`
before rendering to apply the same presets from Python. When saving, use
`transparent=True, facecolor="none"` for Transparent, or
`transparent=False, facecolor=figure.get_facecolor()` for Light and Dark.
Leaving `background_mode` as `None` preserves the existing individual color
settings, including `options.figure.background`.

Import `draw_glycopeptide` from `pydrawglycan.draw_glycopeptide`.
The parsing functions `parse_glycan` and `parse_glycopeptide` live in
`pydrawglycan.parse_IUPAC`.

### Glycan deduplication

Use `deduplicate_glycans` to remove equivalent/duplicate IUPAC-condensed glycan trees
without depending on the textual order of their branches. The first
representation of each unique tree is returned in input order:

```python
from pydrawglycan import deduplicate_glycans

long_list = [
    "Gal(b1-3)[GlcNAc(b1-6)]GlcNAc",
    "GlcNAc(b1-6)[Gal(b1-3)]GlcNAc",
    "Gal(b1-4)GlcNAc",
]
short_list = deduplicate_glycans(long_list)
print(short_list)
```

Reducing-end forms remain distinct by default. Pass
`ignore_reducing_end=True` to merge the supported free, anomer-marked,
open-ring, and alditol suffix variants. Values that cannot be parsed safely
are retained and deduplicated only when their stripped text is identical.

## Building a release

```text
python -m pip install ".[release]"
python -m build
python -m twine check dist/*
```

Before publishing, confirm the version in `pyproject.toml` and verify ownership
of the PyPI name. Test the distributions on TestPyPI
before uploading a release to PyPI:

```text
python -m twine upload --repository testpypi dist/*
python -m twine upload dist/*
```

Drawing and fragmentation-payload path resolution are self-contained. No
external application is required to render structures or fragment overlays.

## Author and license

Developed by Sriram Neelamegham. Distributed under the [MIT license](LICENSE).

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup and validation.
GitHub Actions builds and checks distributions and exercises the installed
drawing commands on Linux and Windows.

## Integration in other applications

Other applications can declare `pyDrawGlycan` as a dependency and import
`pydrawglycan`. This package does not depend on its consuming applications.
Use `pydrawglycan-draw` or `python -m pydrawglycan` for the CLI and
`pydrawglycan-gui` for the desktop GUI.
