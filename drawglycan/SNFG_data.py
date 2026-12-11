"""
SNFG standards and lookup tables for glycan rendering.

This module contains Symbol Nomenclature for Glycans (SNFG) definitions
used by the renderer, including:

* Monosaccharide-to-shape mappings
* Monosaccharide-to-color mappings
* RGB color definitions
* Substituent abbreviations
* Preferred text colors for SNFG symbols

The data are derived from the SNFG standard maintained by the glycoscience
community and implemented according to published SNFG guidelines.

References:
    SNFG (NCBI Glycans):
    https://www.ncbi.nlm.nih.gov/glycans/snfg.html

    Varki A, Cummings RD, Aebi M, et al.
    Symbol Nomenclature for Graphical Representations of Glycans.
    Glycobiology. 2015;25(12):1323–1324.

    Neelamegham S, Aoki-Kinoshita K, Bolton E, et al.
    Updates to the Symbol Nomenclature for Glycans (SNFG) Guidelines.
    Glycobiology. 2019;29(9):620–624.
    doi:10.1093/glycob/cwz045
"""

# ─────────────────────────────────────────────
# 1.  SNFG colour palette  (name → RGB tuple, 0–1 floats)
# ─────────────────────────────────────────────
SNFG_RGB: dict = {
    "white"      : (1.000, 1.000, 1.000),
    "blue"       : (0.000, 0.565, 0.737),
    "green"      : (0.000, 0.651, 0.318),
    "yellow"     : (1.000, 0.831, 0.000),
    "orange"     : (0.957, 0.475, 0.125),
    "pink"       : (0.965, 0.620, 0.631),
    "purple"     : (0.647, 0.263, 0.600),
    "light_blue" : (0.561, 0.800, 0.914),
    "brown"      : (0.631, 0.478, 0.302),
    "red"        : (0.929, 0.110, 0.141),
    "black"      : (0.000, 0.000, 0.000),
    "none"       : (0.000, 0.000, 0.000),
}

# ─────────────────────────────────────────────
# 2.  SNFG lookup table  (mono → (shape, color_name))
# ─────────────────────────────────────────────
SNFG_TABLE = {
    "Hexose"    : ("circle",            "white"),
    "HexNAc"    : ("square",            "white"),
    "Hexosamine": ("crossed_square",    "white"),
    "Hexuronate": ("divided_diamond",   "white"),
    "Glc"      : ("circle",             "blue"),
    "GlcNAc"   : ("square",             "blue"),
    "GlcA"     : ("divided_diamond",    "blue"),
    "GlcN"     : ("crossed_square",     "blue"),
    "Man"      : ("circle",             "green"),
    "ManNAc"   : ("square",             "green"),
    "ManA"     : ("divided_diamond",    "green"),
    "ManN"     : ("crossed_square",     "green"),
    "Gal"      : ("circle",             "yellow"),
    "GalNAc"   : ("square",             "yellow"),
    "GalA"     : ("divided_diamond",    "yellow"),
    "GalN"     : ("crossed_square",     "yellow"),
    "Gul"      : ("circle",             "orange"),
    "GulNAc"   : ("square",             "orange"),
    "GulA"     : ("divided_diamond",    "orange"),
    "GulN"     : ("crossed_square",     "orange"),
    "Alt"      : ("circle",             "pink"),
    "AltNAc"   : ("square",             "pink"),
    "AltA"     : ("divided_diamond",    "pink"),
    "AltN"     : ("crossed_square",     "pink"),
    "All"      : ("circle",             "purple"),
    "AllNAc"   : ("square",             "purple"),
    "AllA"     : ("divided_diamond",    "purple"),
    "AllN"     : ("crossed_square",     "purple"),
    "Tal"      : ("circle",             "light_blue"),
    "TalNAc"   : ("square",             "light_blue"),
    "TalA"     : ("divided_diamond",    "light_blue"),
    "TalN"     : ("crossed_square",     "light_blue"),
    "Ido"      : ("circle",             "brown"),
    "IdoA"     : ("divided_diamond",    "brown"),
    "Deoxyhexose"   : ("triangle",      "white"),
    "Fuc"      : ("triangle",           "red"),
    "Rha"      : ("triangle",           "green"),
    "Qui"      : ("triangle",           "yellow"),
    "6dGul"     : ("triangle",          "orange"),
    "6dAlt"     : ("triangle",          "pink"),
    "6dTal"     : ("triangle",          "light_blue"),
    "DeoxyhexNac" : ("divided_triangle","white"),
    "QuiNAc"    : ("divided_triangle",  "blue"),
    "RhaNAc"    : ("divided_triangle",  "green"),
    "6dAltNAc"  : ("divided_triangle",  "pink"),
    "6dTalNAc"  : ("divided_triangle",  "light_blue"),
    "FucNAc"    : ("divided_triangle",  "red"),
    "Di-deoxyhexose" : ("rectangle",    "white"),
    "Oli"      : ("rectangle",          "blue"),
    "Tyv"      : ("rectangle",          "green"),
    "Abe"      : ("rectangle",          "orange"),
    "Par"      : ("rectangle",          "pink"),
    "Dig"      : ("rectangle",          "purple"),
    "Col"      : ("rectangle",          "light_blue"),
    "Pentose"  : ("star",               "white"),
    "Ara"      : ("star",               "green"),
    "Lyx"      : ("star",               "yellow"),
    "Xyl"      : ("star",               "orange"),
    "Rib"      : ("star",               "pink"),
    "3-deoxy-nonulosonic acids" : ("diamond", "white"),
    "Kdn"      : ("diamond",            "green"),
    "Neu5Ac"   : ("diamond",            "purple"),
    "Neu5Gc"   : ("diamond",            "light_blue"),
    "Neu"      : ("diamond",            "white"),
    "Sia"      : ("diamond",            "red"),
    "3,9-dideoxy-nonulosonic acids": ("flat_diamond", "white"),
    "Pse"      : ("flat_diamond",       "green"),
    "Leg"      : ("flat_diamond",       "yellow"),
    "Aci"      : ("flat_diamond",       "pink"),
    "4eAci"    : ("flat_diamond",       "light_blue"),
    "Unknown"  : ("flat_hexagon",           "white"),
    "Bac"      : ("flat_hexagon",           "blue"),
    "LDmanHep" : ("flat_hexagon",           "green"),
    "Kdo"      : ("flat_hexagon",           "yellow"),
    "Dha"      : ("flat_hexagon",           "orange"),
    "DDmanHep" : ("flat_hexagon",           "pink"),
    "MurNAc"   : ("flat_hexagon",           "purple"),
    "MurNGc"   : ("flat_hexagon",           "light_blue"),
    "Mur"      : ("flat_hexagon",           "brown"),
    "Assigned": ("pentagon",            "white"),
    "Api"      : ("pentagon",           "blue"),
    "Fru"      : ("pentagon",           "green"),
    "Tag"      : ("pentagon",           "yellow"),
    "Sor"      : ("pentagon",           "orange"),
    "Psi"      : ("pentagon",           "pink"),
    "Blank"    : ("tiny_dot",       "black"),
    "NonGly"   : ("pentagon",       "black"),
}
# User-facing aliases. Values are canonical SNFG_TABLE keys. Keeping aliases
# separate from SNFG_TABLE preserves one canonical residue identity while allowing
# common shorthand in IUPAC input and direct draw_mono() calls.
SNFG_ALIASES: dict = {
    "Hex": "Hexose",
    "dHex": "Deoxyhexose",
    "dHexNAc": "DeoxyhexNac",
    "NeuAc": "Neu5Ac",
    "NeuGc": "Neu5Gc",
    "Nulo": "3,9-dideoxy-nonulosonic acids",
    "ddHex": "Di-deoxyhexose",
}

# Validate alias targets at import time so typographical errors cannot silently
# create an unsupported residue.
_invalid_alias_targets = {
    alias: target for alias, target in SNFG_ALIASES.items() if target not in SNFG_TABLE
}
if _invalid_alias_targets:
    raise ValueError(f"Invalid SNFG alias target(s): {_invalid_alias_targets}")

# Case-insensitive resolver for both canonical SNFG names and aliases.  Canonical
# names win if a future alias differs only by capitalization.
_SNFG_CASEFOLD_MAP = {name.casefold(): name for name in SNFG_TABLE}
for alias, canonical in SNFG_ALIASES.items():
    key = alias.casefold()
    existing = _SNFG_CASEFOLD_MAP.get(key)
    if existing is not None and existing != canonical:
        raise ValueError(
            f"SNFG alias {alias!r} conflicts with canonical name {existing!r}."
        )
    _SNFG_CASEFOLD_MAP[key] = canonical


def canonicalize_snfg_name(name):
    """Return the canonical SNFG residue name for a name or alias.

    Matching is case-insensitive. ``None`` is returned when *name* is not a
    recognized canonical SNFG name or alias. Substituent syntax is intentionally
    not normalized here; this function resolves residue/base names only.
    """
    if name is None:
        return None
    text = str(name).strip()
    if not text:
        return None
    return _SNFG_CASEFOLD_MAP.get(text.casefold())


_SNFG_SHAPE        = {k: v[0] for k, v in SNFG_TABLE.items()}
_SNFG_COLOR        = {k: v[1] for k, v in SNFG_TABLE.items()}
_SNFG_NAMES_SORTED = sorted(SNFG_TABLE.keys(), key=len, reverse=True)
_SNFG_NAME_SET     = set(SNFG_TABLE.keys())
# Names accepted in user input, including aliases. Longest-first order is used
# by the tokenizer so a longer residue name wins over a shorter prefix.
_SNFG_INPUT_NAMES_SORTED = sorted(
    set(SNFG_TABLE.keys()) | set(SNFG_ALIASES.keys()), key=len, reverse=True)

# ─────────────────────────────────────────────
# 3.  Substituent table  (abbreviation → full name)
# ─────────────────────────────────────────────
SUBSTITUENT_TABLE: dict = {
    "Ac"       : "acetyl",
    "Ala"      : "D-alanyl",
    "Ala2Ac"   : "N-acetyl-D-alanyl",
    "Am"       : "N-acetimidoyl",
    "AmMe"     : "N-(N-methyl-acetimidoyl)",
    "AmMe2"    : "N-(N,N-dimethyl-acetimidoyl)",
    "Fo"       : "formyl",
    "Gc"       : "glycolyl",
    "Gln2Ac"   : "N-acetyl-glutaminyl",
    "5Glu2Me"  : "N-methyl-5-glutamyl",
    "Gly"      : "glycyl",
    "Gr"       : "glyceryl",
    "Gr2,3Me2" : "2,3-di-O-methyl-glyceryl",
    "4Hb"      : "4-hydroxybutyryl",
    "3,4Hb"    : "3,4-dihydroxybutyryl",
    "3RHb"     : "(R)-3-hydroxybutyryl",
    "3SHb"     : "(S)-3-hydroxybutyryl",
    "Lt"       : "lactyl",
    "Me"       : "methyl",
    "N"        : "amino",
    "NAc"      : "N-acetyl",
    "P"        : "phosphate",
    "Py"       : "pyruvyl",
    "Pyr"      : "1-carboxyethylidene",
    "S"        : "sulfate",
    "Tau"      : "tauryl",
}
# Sort longest-first for greedy matching
_SUBST_ABBREVS_SORTED = sorted(SUBSTITUENT_TABLE.keys(), key=len, reverse=True)

# ─────────────────────────────────────────────
# 4.  Preferred text color for center text on each SNFG fill
#     Used for substituents rendered at position 'C'
# ─────────────────────────────────────────────
SNFG_TEXTCOLOR_CENTER: dict = {
    "white"      : "black",
    "blue"       : "white",
    "green"      : "black",
    "yellow"     : "black",
    "orange"     : "black",
    "pink"       : "black",
    "purple"     : "white",
    "light_blue" : "black",
    "brown"      : "white",
    "red"        : "white",
    "black"      : "white",
    "none"       : "black",
}