# DrawGlycan

DrawGlycan draws glycans and glycopeptides using SNFG notation from
IUPAC-condensed sequences. Create SVG, PNG, and PDF figures with the desktop
application, command line, or Python API, including fragmentation annotations.

- [GUI workflow](#gui-workflow)
- [Command-line usage](#command-line-usage)
- [Extended IUPAC-condensed notation](#extended-iupac-condensed-notation)
- [Python API](#python-api)

## Installation
Install DrawGlycan with:

```text
python -m pip install drawglycan
```

### Install from source

Requires Python 3.10 or later. Download this repository using **Code ? Download
ZIP** and extract it, or clone it with Git. Open a terminal in the extracted
project folder and install:

```text
python -m pip install .
```

Installation automatically includes Matplotlib, NumPy, pandas, PySide6, and
openpyxl for drawing, desktop GUI, and Excel support.

## GUI workflow

Launch DrawGlycan with:

```text
drawglycan-gui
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
python -m drawglycan "Gal(b1-4)GlcNAc" --output glycan.svg
python -m drawglycan "PEPTS[Gal(b1-3)GalNAc]IDEK" --output glycopeptide.png --dpi 600
python -m drawglycan "Gal(b1-4)GlcNAc" --background dark --output glycan.png
```

The drawing command automatically distinguishes glycans from glycopeptides and
supports SVG, PNG, and PDF output. Specify the analyte only when automatic
detection needs to be overridden:

```text
python -m drawglycan glycan "Gal(b1-4)GlcNAc"
python -m drawglycan glycopeptide "PEPTS[Gal(b1-3)GalNAc]IDEK"
python -m drawglycan glycan --help
python -m drawglycan glycopeptide --help
```

After installation, `drawglycan-draw ...` is equivalent to
`python -m drawglycan ...`.

Use `--background transparent`, `--background light`, or `--background dark`.
Transparent is the default and exports without a background; the desktop preview
uses white behind it. Light uses a white background. Dark uses black with white
outlines, bonds, ordinary labels, and peptide text. Symbol fills and center-text
colors stay unchanged. Black labels outside symbols become white, while non-black
custom substituent colors remain unchanged. The selected mode applies to PNG,
SVG, and PDF exports.

## Extended IUPAC-condensed notation

DrawGlycan extends IUPAC-condensed notation with optional flags for graphical
layout, annotations, fragmentation, and non-carbohydrate attachments. Flags
are written inside a residue's linkage parentheses and may include quoted text.
Several compatible flags can be combined on the same residue.

| Feature family | Syntax | Representative example | Effect in DrawGlycan |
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
from drawglycan.draw_param import DrawOptions
from drawglycan.draw_glycan import draw_glycan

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

Import `draw_glycopeptide` from `drawglycan.draw_glycopeptide`.
The parsing functions `parse_glycan` and `parse_glycopeptide` live in
`drawglycan.parse_IUPAC`.

### Glycan deduplication

Use `deduplicate_glycans` to remove equivalent/duplicate IUPAC-condensed glycan trees
without depending on the textual order of their branches. The first
representation of each unique tree is returned in input order:

```python
from drawglycan import deduplicate_glycans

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

## Author and license

Developed by Sriram Neelamegham. Distributed under the [MIT license](LICENSE).

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup.

## Help and feedback

[Report an issue](https://github.com/neel-lab/drawglycan/issues) with your input
sequence, expected result, Python version, and operating system.
