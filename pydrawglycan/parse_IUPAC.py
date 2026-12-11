"""
parse_IUPAC.py

Parser for glycans, glycopeptides, glycolipids, and glycoproteomics
annotations expressed in extended IUPAC-condensed notation.

Supported features
------------------
* Standard glycans and branched structures
* Glycopeptides with residue-specific glycan attachments
* UniMod modifications
* Glycolipid and glycoprotein reducing-end labels (-CHAR)
* Glycan fragment annotations (-B, -Y, -A, -X)
* Repeating units (-RS, -RE)
* Perpendicular monosaccharide placement annotations (-PL, -PR)
* Variable monosaccharides and ambiguous structures ({...})
* Mixture annotations (-VAR"[0-2]")
* Positional ambiguity markers (-POS"*1", -U"*1", -D"*1")
* Adduct annotations (-ADDUCT)

Parsing workflow
----------------
1. Tokenize IUPAC text into residue and branch tokens.
2. Parse monosaccharides, linkages, and annotations.
3. Construct a GlycanNode tree.
4. Extract terminal-to-root antennae.
5. Package results into a GlycoConjugate object.

The resulting object model is designed for rendering glycans and
glycopeptides.

╔══════════════════════════════════════════════════════════════════╗
║                    CLASS STRUCTURE OVERVIEW                      ║
╠══════════════════════════════════════════════════════════════════╣
║  GlycoConjugate  (top-level container)                           ║
║  ├── peptide     : Optional[Peptide]    (None if glycan-only)    ║
║  ├── glycan      : Optional[GlycanTree] (standalone glycan)      ║
║  └── adduct      : Optional[Adduct]     (None if absent)         ║
║                                                                  ║
║  Peptide                                                         ║
║  ├── sequence      : str               e.g. 'PEPTIDE'            ║
║  ├── modifications : List[Modification]                          ║
║  └── annotations   : List[ResidueAnnotation]                     ║
║                                                                  ║
║  Modification                                                    ║
║  ├── position    : int   1-based residue index                   ║
║  ├── residue     : str   amino-acid letter at that position      ║
║  ├── glycan      : Optional[GlycanTree]  if glycan modification  ║
║  └── unimod      : Optional[str]         if non-glycan mod       ║
║                                                                  ║
║  ResidueAnnotation                                               ║
║  ├── position    : int   1-based residue index                   ║
║  ├── residue     : str   amino-acid letter at that position      ║
║  └── fragments   : List[PeptideFragment]                         ║
║                                                                  ║
║  PeptideFragment                                                 ║
║  ├── ion_type    : str   one of a, b, c, x, y, or z              ║
║  └── text        : str   fragment display text                   ║
║                                                                  ║
║  GlycanTree                                                      ║
║  ├── root        : Optional[GlycanNode] (reducing-end node)      ║
║  ├── end_label   : Optional[str]   e.g. 'Asn', 'P-P-Dol'         ║
║  ├── antennae    : List[List[GlycanNode]]  (terminal→root paths) ║
║  └── variables   : List[Variable]      (ambiguous/repeat units)  ║
║                                                                  ║
║  Adduct  (standalone, not part of GlycanTree)                    ║
║  └── text        : str   e.g. 'Na+', 'H+'                        ║
║                                                                  ║
║  GlycanNode                                                      ║
║  ├── mono        : Monosaccharide                                ║
║  ├── bond        : Optional[Linkage]   (None for root)           ║
║  └── children    : List[GlycanNode]   (toward non-reducing end)  ║
║                                                                  ║
║  Monosaccharide                                                  ║
║  ├── name        : str   raw input name  e.g. 'Neu5,9Ac'         ║
║  ├── base        : str   SNFG canonical  e.g. 'Neu5Ac'           ║
║  │                       or 'Assigned'   if unknown              ║
║  ├── substituents: List[Substituent]                             ║
║  ├── char_label  : Optional[str]   literal -CHAR replacement     ║
║  ├── .shape      : str   (property, from SNFG_TABLE)             ║
║  ├── .color      : str   (property, from SNFG_TABLE)             ║
║  └── .rgb        : tuple   (property, from RGB_TABLE)            ║
║                                                                  ║
║  Substituent                                                     ║
║  ├── text        : str   e.g. '9Ac', '3S', '6P'                  ║
║  ├── position    : str   'U'=above | 'D'=below | 'C'=center      ║
║  ├── italic      : bool  True = render in italics                ║
║  └── textcolor   : str  e.g. black                               ║
║                                                                  ║
║  Linkage                                                         ║
║  ├── code        : str   normalised 2-char  e.g. 'b4', 'a3', '??'║
║  ├── B_ion       : Optional[str]   B-ion annotation text         ║
║  ├── Y_ion       : Optional[str]   Y-ion annotation text         ║
║  ├── A_ion       : Optional[str]   A-ion annotation text         ║
║  ├── X_ion       : Optional[str]   X-ion annotation text         ║
║  ├── repeat_start: bool  True = start of repeating unit          ║
║  ├── repeat_end  : Optional[str]   e.g. ']n', '3'                ║
║  ├── placement   : Optional[str]   -PL, -PR, or -P for perp mono ║
║  │                                 or -PN (not perpendicular)    ║
║  └── style       : str   'single', 'double', 'dash', 'ptype'          ║
║                                                                  ║
║  Variable  (positional ambiguity / repeating unit)               ║
║  ├── mono        : Monosaccharide                                ║
║  ├── bond        : Linkage                                       ║
║  ├── kind        : str   mono, bond, position, mixture, or mixed ║
║  ├── mixture     : Optional[str]   e.g. '[0-2]'                  ║
║  └── raw         : Optional[str]   original variable text        ║
╚══════════════════════════════════════════════════════════════════╝
"""
import re
from dataclasses import dataclass, field
from typing import Optional, List, Dict

# Data tables imported from SNFG_data.py
try:
    from .SNFG_data import (SNFG_RGB, SNFG_TABLE, SUBSTITUENT_TABLE,
                           canonicalize_snfg_name,
                           _SNFG_SHAPE, _SNFG_COLOR, _SNFG_NAMES_SORTED, _SNFG_NAME_SET,
                           _SNFG_INPUT_NAMES_SORTED, _SUBST_ABBREVS_SORTED,)
except ImportError:
    from SNFG_data import (SNFG_RGB, SNFG_TABLE, SUBSTITUENT_TABLE,
                           canonicalize_snfg_name,
                           _SNFG_SHAPE, _SNFG_COLOR, _SNFG_NAMES_SORTED, _SNFG_NAME_SET,
                           _SNFG_INPUT_NAMES_SORTED, _SUBST_ABBREVS_SORTED,)

# ─────────────────────────────────────────────
# 1.  Data classes
# ─────────────────────────────────────────────
@dataclass
class Substituent:
    """Examples:
    s = Substituent(text="3S")
    s = Substituent(text="9Ac", position='U', italic=False, textcolor='red')
    s = Substituent(text="6P", position='C', italic=True, textcolor='blue')
    """
    text     : str
    position : str  = 'U'    # 'U'=above, 'D'=below, 'C'=center
    italic   : bool = False
    textcolor    : str = 'black'

    def __repr__(self):
        return (f"Substituent(text={self.text!r}, pos={self.position!r}, "
                f"italic={self.italic}, color={self.textcolor!r})")

@dataclass
class Linkage:
    """Describe a glycosidic linkage and its drawing annotations.

    Attributes:
        code: Normalized two-character linkage code, such as ``"b4"``.
        B_ion: Optional B-ion annotation.
        Y_ion: Optional Y-ion annotation.
        A_ion: Optional A-ion annotation.
        X_ion: Optional X-ion annotation.
        repeat_start: Whether this bond starts a repeating unit.
        repeat_end: Repeating-unit end label, if present.
        placement: Optional perpendicular-placement directive.
        style: Bond rendering style: ``"single"`` (default), ``"double"``,
            ``"dash"``, or ``"ptype"``. The latter three are selected by
            ``-DOUBLE``, ``-DASH``, and ``-PTYPE`` drawing annotations.
        ptype_donor_position: Optional numeric donor for a P-type bond. For
            ``51-PTYPE``, this is ``"5"`` and ``code`` is ``"?1"`` so layout
            and attachment lookup continue to use the acceptor position.
    """
    # example: Linkage (code:b4, B_ion: None, Y_ion: None, A_ion: None, X_ion: None, repeat_start: False, repeat_end: None)
    code         : str          # 2-char normalised, e.g. 'b4', 'a?', '??'
    B_ion        : Optional[str] = None
    Y_ion        : Optional[str] = None
    A_ion        : Optional[str] = None
    X_ion        : Optional[str] = None
    repeat_start : bool          = False
    repeat_end   : Optional[str] = None
    placement: Optional[str] = None  # "PL", "PR", "P", or "PN"
    style       : str = "single"       # "single", "double", "dash", or "ptype"
    ptype_donor_position: Optional[str] = None

    def __repr__(self):
        return (
            f"Linkage(code={self.code!r}, B={self.B_ion!r}, Y={self.Y_ion!r}, "
            f"A={self.A_ion!r}, X={self.X_ion!r}, RS={self.repeat_start}, "
            f"RE={self.repeat_end!r}, placement={self.placement!r}, "
            f"style={self.style!r})"
        )

@dataclass
class Monosaccharide:
    """Represent a monosaccharide normalized against the SNFG tables.

    Attributes:
        name: Residue name exactly as parsed from the input.
        base: Canonical SNFG residue name, or ``"Assigned"`` when unknown.
        substituents: Parsed substituent labels attached to the residue.
        char_label: Literal label used in place of an SNFG symbol, if any.
    """
    # Monosaccharide(name:GlcNAc6S, base:GlcNAc, shape:square, color:blue, rgb:(0.000,0.565,0.737),
    # substituents:[Substituent(text:6S, U/D/C:U, italic:False, color:black)])
    name         : str
    base         : str
    substituents : List[Substituent] = field(default_factory=list)
    char_label: Optional[str] = None        # for - CHAR

    def __repr__(self):
        return (
            f"Mono(name={self.name!r}, base={self.base!r}, "
            f"subs={self.substituents!r}, char={self.char_label!r})"
        )

    @property
    def shape(self):
        """Return the SNFG shape name for the canonical residue."""
        return _SNFG_SHAPE.get(self.base, 'pentagon')
    @property
    def color(self):
        """Return the SNFG color name for the canonical residue."""
        return _SNFG_COLOR.get(self.base, 'white')
    @property
    def rgb(self) -> tuple:
        """Return the SNFG color as an RGB float tuple."""
        return SNFG_RGB.get(self.color, (1.0, 1.0, 1.0))

    def add_substituent(self, subst: Substituent):
        """Append one substituent to the residue.

        Args:
            subst: Substituent to append.
        """
        self.substituents.append(subst)
    def add_substituents(self, substs: List[Substituent]):
        """Append multiple substituents in their supplied order.

        Args:
            substs: Substituents to append.
        """
        self.substituents.extend(substs)
    def short(self):
        """
        Compact label for tree display.
        Example:GlcNAc, Neu5Ac[9Ac], Gal[3S,6S], Assigned[X,3S]
        """
        if self.substituents:
            subs = ','.join(s.text for s in self.substituents)
            return f"{self.base}[{subs}]"
        return self.base

    def __repr__(self):
        r, g, b = self.rgb
        return (
            f"Monosaccharide("
            f"name:{self.name}, "
            f"base:{self.base}, "
            f"substituents:{self.substituents}"
            f")"
        )

@dataclass
class Variable:
    """
    Represents an ambiguous or variable glycan component.

    Variable objects are generated from entries enclosed in ``{...}``
    and are stored separately from the main glycan tree.

    Examples:
        Ambiguous monosaccharide::
            {Fuc(??)}

        Positional ambiguity::
            {Fuc(a3 -POS"*1")}

        Mixture ambiguity::
            {Neu5Ac(?? -VAR"[0-2]")}

        Combined ambiguity::
            {GlcNAc(b2 -VAR"[0-1]" -POS"*1")}

    Attributes:
        mono:
            Variable monosaccharide.
        bond:
            Linkage associated with the variable monosaccharide.
        kind:
            Type of ambiguity. One of: ``mono``, ``bond``, ``position``, ``mixture``, ``mixed``
        mixture:
            Multiplicity range supplied by ``-VAR``.
        raw:
            Original variable entry text.

        """

    mono          : Monosaccharide
    bond          : Linkage
    kind          : str = 'mono'        # 'mono', 'bond', 'position', 'mixture', or 'mixed'
    #   'mono'     : a monosaccharide may occur, but exact linkage/location is unknown
    #   'bond'     : the donor/acceptor linkage is ambiguous, e.g. Fuc(??)
    #   'position' : the variable residue has a * marker stored as a Substituent
    #   'mixture'  : a count range is given with -VAR, e.g. [0-2]
    #   'mixed'    : both position and mixture are present
    mixture       : Optional[str] = None    # Multiplicity range from -VAR, e.g. '[0-2]'
    raw           : Optional[str] = None    # Original variable text.

    def __repr__(self):
        return (f"Variable(kind={self.kind!r}, mono={self.mono!r}, "
                f"bond={self.bond!r}, mixture={self.mixture!r})")

@dataclass
class GlycanNode:
    """Represent one residue in a reducing-end-rooted glycan tree.

    Attributes:
        mono: Monosaccharide stored at this node.
        bond: Linkage to the parent, or ``None`` for the root.
        children: Nodes extending toward the non-reducing termini.
    """
    mono     : Monosaccharide
    bond     : Optional[Linkage]
    children : List['GlycanNode'] = field(default_factory=list)

    def __repr__(self):
        bond_str = repr(self.bond) if self.bond else "root"

        return (
            f"GlycanNode("
            f"mono={self.mono!r}, "
            f"bond={bond_str}, "
            f"n_children={len(self.children)})"
        )

@dataclass
class GlycanTree:
    """
    Tree representation of a glycan.

    The reducing-end residue is stored as the root node.
    Child nodes point toward the non-reducing termini.

    Attributes:
        root:
            Root glycan node corresponding to the reducing end.

        end_label:
            Optional reducing-end attachment label such as
            ``Asn``, ``Cer``, or ``P-P-Dol``.

        antennae:
            Terminal-to-root paths through the glycan tree.
            These are used extensively by rendering and
            glycoproteomics workflows.

        variables:
            Variable or ambiguous glycan components extracted
            from ``{...}`` blocks.
    """
    root      : Optional[GlycanNode]       = None
    end_label  : Optional[str]              = None
    antennae  : List[List[GlycanNode]]     = field(default_factory=list)
    variables : List[Variable]             = field(default_factory=list)

    def __repr__(self):
        lines = ['GlycanTree']
        lines.append(f'  end_label : {self.end_label!r}')

        if self.variables:
            lines.append(f'  variables ({len(self.variables)}):')
            for v in self.variables:
                lines.append(f'    - {v!r}')

        lines.append('  tree:')
        if self.root:
            lines += _fmt_tree(self.root, prefix='    ')
        else:
            lines.append('    <empty>')

        lines.append(f'  antennae ({len(self.antennae)}):')
        for i, ant in enumerate(self.antennae, 1):
            chain_parts = []
            for n in ant:
                if n.bond is None:
                    chain_parts.append(f'{n.mono.short()}(root)')
                else:
                    chain_parts.append(f'{n.mono.short()}({n.bond.code})')
            lines.append(f'    [{i}] ' + ' → '.join(chain_parts))

        return '\n'.join(lines)

@dataclass
class Adduct:
    """Store an adduct annotation exactly as parsed from the input.

    Attributes:
        text: Adduct label text.
    """
    text : str
    def __repr__(self): return f'Adduct({self.text!r})'

@dataclass
class Modification:
    """Represent a peptide modification at a one-based residue position.

    Attributes:
        position: One-based peptide residue position.
        residue: One-letter amino-acid code at `position`.
        glycan: Attached glycan for a glycosylation modification.
        unimod: UniMod annotation for a non-glycan modification.
    """
    position : int
    residue  : str
    glycan   : Optional[GlycanTree] = None
    unimod   : Optional[str]        = None

    def __repr__(self):
        if self.glycan:
            mod_str = f'glycan(root={self.glycan.root.mono.base if self.glycan.root else "?"})'
        else:
            mod_str = f'unimod={self.unimod!r}'
        return f"Modification(pos={self.position}, res={self.residue!r}, {mod_str})"


@dataclass
class PeptideFragment:
    """Store a peptide backbone-fragment annotation.

    Attributes:
        ion_type: Backbone ion series: ``a``, ``b``, ``c``, ``x``, ``y``, or
            ``z``.
        text: Display text associated with the fragment.
    """
    ion_type : str   # 'a', 'b', 'c', 'x', 'y', 'z'
    text     : str   # e.g. '123.56', 'b2', 'c6', '565.6', 'txt', 'number'

    def __repr__(self):
        return f"PeptideFragment(type:{self.ion_type}, text:{self.text})"


@dataclass
class ResidueAnnotation:
    """Group fragment annotations associated with one peptide residue.

    Attributes:
        position: One-based position in the peptide sequence.
        residue: One-letter amino-acid code.
        fragments: Backbone-fragment annotations at this residue.
    """
    position  : int
    residue   : str
    fragments : List[PeptideFragment] = field(default_factory=list)

    def add_fragment(self, frag: PeptideFragment):
        """Append one fragment annotation.

        Args:
            frag: Fragment annotation to append.
        """
        self.fragments.append(frag)

    def add_fragments(self, frags: List[PeptideFragment]):
        """Append multiple fragment annotations in order.

        Args:
            frags: Fragment annotations to append.
        """
        self.fragments.extend(frags)

    def __repr__(self):
        return (
            f"ResidueAnnotation(pos:{self.position}, residue:{self.residue}, "
            f"fragments:{self.fragments})")


@dataclass
class Peptide:
    """Represent a parsed peptide and its annotations.

    Attributes:
        sequence: Unmodified amino-acid sequence.
        modifications: Residue-specific glycan and UniMod modifications.
        annotations: Residue-specific backbone-fragment annotations.
    """
    sequence      : str
    modifications : List[Modification] = field(default_factory=list)
    annotations   : List[ResidueAnnotation] = field(default_factory=list)

    def __repr__(self):
        return (f"Peptide(sequence:{self.sequence}, "
                f"modifications:{self.modifications}, "
                f"annotations:{self.annotations})")


@dataclass
class GlycoConjugate:
    """Top-level parsed glycan, peptide, and adduct container.

    Attributes:
        peptide: Parsed peptide component, if present.
        glycan: Standalone glycan component, if present.
        adduct: Parsed adduct annotation, if present.
    """
    peptide  : Optional[Peptide]    = None
    glycan   : Optional[GlycanTree] = None
    adduct   : Optional[Adduct]     = None

    def __repr__(self):
        lines = ['GlycoConjugate']

        if self.peptide:
            lines.append(f'  peptide : {self.peptide.sequence!r}')

            if self.peptide.modifications:
                lines.append(f'  modifications ({len(self.peptide.modifications)}):')
                for m in self.peptide.modifications:
                    if m.glycan and m.glycan.root:
                        tag = f"glycan[{m.glycan.root.mono.short()}]"
                    elif m.glycan:
                        tag = "glycan[empty]"
                    else:
                        tag = f"unimod[{m.unimod}]"
                    lines.append(f'    - pos {m.position} {m.residue} → {tag}')
            else:
                lines.append('  modifications : none')

            if self.peptide.annotations:
                lines.append(f'  annotations ({len(self.peptide.annotations)}):')
                for ann in self.peptide.annotations:
                    frag_txt = ', '.join(f'{f.ion_type}:{f.text}' for f in ann.fragments)
                    lines.append(f'    - pos {ann.position} {ann.residue} → [{frag_txt}]')
            else:
                lines.append('  annotations : none')

        if self.glycan:
            glycan_repr = repr(self.glycan).splitlines()
            lines.append('  glycan :')
            lines.extend('    ' + line for line in glycan_repr)

        if self.adduct:
            lines.append(f'  adduct : {self.adduct.text}')

        return '\n'.join(lines)

# ─────────────────────────────────────────────
# Tree pretty-printer helper
# ─────────────────────────────────────────────
def _fmt_tree(node: GlycanNode, prefix: str = '', is_last: bool = True) -> List[str]:
    """
    Pretty-print the glycan tree with the reducing-end root clearly marked.
    """
    connector = '└── ' if is_last else '├── '

    if node.bond is None:
        label = f'[ROOT] {node.mono.short()}'
    else:
        label = f'via {node.bond.code} → {node.mono.short()}'

    lines = [prefix + connector + label]
    child_pfx = prefix + ('    ' if is_last else '│   ')

    for i, ch in enumerate(node.children):
        lines += _fmt_tree(ch, child_pfx, i == len(node.children) - 1)

    return lines

# ──────────────────────────────────────────────────
# 2.  _parse_subst  to split mono into base + sust
# ──────────────────────────────────────────────────
def _parse_subst(raw, bracket_substs=None):
    """
    Split a raw monosaccharide string into:
        base, substituent_list

    Rules
    -----
    1. Peel suffix substituent-like pieces from the right.
    2. Expand grouped locants:
           4,5Ac     -> ['4Ac', '5Ac']
           5,6,N,9S  -> ['5S', '6S', 'NS', '9S']
    3. After stripping, choose the best base as either:
           root
           root + one parsed substituent token
       if that candidate resolves to a canonical SNFG name or alias.
    4. Normalize recognized names and aliases to the canonical SNFG base.
    5. If no valid base is found, return:
           base = 'Assigned'
           substituents = [first_letter_of_root] + parsed_suffix_substituents
       provided root is non-empty.

    Returns
    -------

    Monosaccharide
        Parsed monosaccharide object with canonical SNFG base and substituents.

    Examples
    --------
    GlcNAc      -> Monosaccharide(name='GlcNAc', base='GlcNAc', substituents=[])
    GlcNAc6S    -> Monosaccharide(name='GlcNAc6S', base='GlcNAc', substituents=[Substituent(text='6S')])
    Glc3,6S     -> Monosaccharide(name='Glc3,6S', base='Glc', substituents=[Substituent(text='3S'),
    Substituent(text='6S')])
    Neu4,5Ac    -> Monosaccharide(name='Neu4,5Ac', base='Neu5Ac', substituents=[Substituent(text='4Ac')])
    dHex         -> Monosaccharide(name='dHex', base='Deoxyhexose', substituents=[])
    neuac        -> Monosaccharide(name='neuac', base='Neu5Ac', substituents=[])
    Glycerol3S  -> Monosaccharide(name='Glycerol3S', base='Assigned', substituents=[Substituent(text='G', position='C'),
    Substituent(text='3S')])
    """
    if bracket_substs is None:
        bracket_substs = []

    s = raw.strip()

    # Exact SNFG/alias match. Residue/base names are case-insensitive and are
    # normalized to one canonical SNFG_TABLE key.
    canonical = canonicalize_snfg_name(s)
    if canonical is not None:
        return Monosaccharide(name=raw, base=canonical, substituents=bracket_substs)

    parsed_tokens_reversed = []

    while s:
        matched = False

        for abbrev in _SUBST_ABBREVS_SORTED:
            if not s.endswith(abbrev):
                continue

            prefix = s[:-len(abbrev)]

            # Optional separator before a substituent chunk, e.g. Gal3S,NAc
            if prefix.endswith(","):
                prefix = prefix[:-1]

            # Prefer root+N as known SNFG base instead of taking N as locant.
            # Base-name recognition is case-insensitive; substituent abbreviations
            # themselves retain their established capitalization.
            if prefix.endswith("N"):
                root_candidate = prefix[:-1]
                if canonicalize_snfg_name(root_candidate + "N") is not None:
                    parsed_tokens_reversed.append((None, abbrev))
                    s = prefix
                    matched = True
                    break

            # Explicit locants immediately before substituent
            m = re.search(r'((?:N|\d+)(?:,(?:N|\d+))*)$', prefix)
            if m:
                locant_text = m.group(1)
                stem = prefix[:-len(locant_text)]
                locants = [x.strip() for x in locant_text.split(",") if x.strip()]
                expanded = [(loc, abbrev) for loc in locants]

                parsed_tokens_reversed.extend(expanded[::-1])
                s = stem.strip()
                matched = True
                break

            # Implicit substituent, e.g. NAc
            parsed_tokens_reversed.append((None, abbrev))
            s = prefix.strip()
            matched = True
            break

        if not matched:
            break

    root = s.strip().rstrip(",")
    inline_tokens = parsed_tokens_reversed[::-1]

    # Convert inline parsed tokens into Substituent dataclasses
    inline_substs = [
        Substituent(text=((p or '') + a), position='U', italic=False)
        for p, a in inline_tokens]

    # Full substituent list = inline + bracket
    all_substs = inline_substs + list(bracket_substs)

    # Prefer absorbing one INLINE parsed token into the base. Canonicalize the
    # candidate so aliases and case variants resolve to the standard SNFG name.
    for i, (pos, abbrev) in enumerate(inline_tokens):
        candidate = root + abbrev if pos is None else root + pos + abbrev
        canonical = canonicalize_snfg_name(candidate)
        if canonical is not None:
            remaining_inline = [
                Substituent(text=((p or '') + a), position='U', italic=False)
                for j, (p, a) in enumerate(inline_tokens) if j != i]
            return Monosaccharide(
                name=raw, base=canonical,
                substituents=remaining_inline + list(bracket_substs))

    # Then try root alone, including aliases and case variants.
    canonical = canonicalize_snfg_name(root)
    if canonical is not None:
        return Monosaccharide(name=raw, base=canonical, substituents=all_substs)

    # Unknown base fallback
    substs = []
    if root:
        substs.append(Substituent(text=root[0], position='C', italic=False))
    substs.extend(all_substs)

    return Monosaccharide(name=raw, base='Assigned', substituents=substs)


# ─────────────────────────────────────────────
# 3.  Linkage normalisation
# ─────────────────────────────────────────────
def _normalize_styled_linkage(raw: str, style: str) -> tuple[str, Optional[str]]:
    """Keep numeric P-type donors separate from the normalized acceptor code."""
    raw = raw.strip()
    if style == "ptype" and re.fullmatch(r"[0-9]{2}", raw):
        return "?" + raw[1], raw[0]
    return _normalize_linkage(raw), None


def _normalize_linkage(raw: str) -> str:
    """
    Normalise a raw linkage string to a 2-character code.
    Examples:
        b1-4   -> b4
        a2-3   -> a3
        a3/6   -> a3/6
        b2/4   -> b2/4
        a      -> a?
        a1     -> a?
        a1-?   -> a?
        ??-?   -> ??
        ''     -> ??
    """
    raw = raw.strip()
    if not raw:
        return "??"

    m = re.fullmatch(r"([ab?])([0-9?/]+)", raw)
    if m:
        return m.group(1) + m.group(2)

    m = re.fullmatch(r"([ab?])(\d+|\?)?(?:-([0-9?/]+|\?)?)?", raw)
    if not m:
        return "??"

    start_pos = m.group(1)
    donor_pos = m.group(2)
    acceptor_pos = m.group(3)

    if acceptor_pos is not None:
        if acceptor_pos and acceptor_pos != "?":
            return start_pos + acceptor_pos
        return start_pos + "?"

    if donor_pos and donor_pos != "?":
        return start_pos + "?"

    return start_pos + "?"

# ─────────────────────────────────────────────
# 4.  Tokeniser
# ─────────────────────────────────────────────
_ANOMER_SUFFIX_RE = re.compile(
    r'^(?P<name>[A-Za-z0-9,]+)'
    r'(?:\((?P<link>[ab?][^)]*)\))?'
    r'(?P<suffix>(?:-[A-Z][A-Za-z0-9-]*)+(?:\([^)]*\))?)?$'
)


def _split_top_level_commas(text: str) -> List[str]:
    """Split on commas that are not inside parentheses, brackets, braces, or quotes."""
    out = []
    start = 0
    par = brack = brace = 0
    quote = None

    for i, ch in enumerate(text):
        if quote:
            if ch == quote:
                quote = None
            continue

        if ch in ("'", '"'):
            quote = ch
        elif ch == '(':
            par += 1
        elif ch == ')':
            par = max(0, par - 1)
        elif ch == '[':
            brack += 1
        elif ch == ']':
            brack = max(0, brack - 1)
        elif ch == '{':
            brace += 1
        elif ch == '}':
            brace = max(0, brace - 1)
        elif ch == ',' and par == 0 and brack == 0 and brace == 0:
            out.append(text[start:i].strip())
            start = i + 1

    out.append(text[start:].strip())
    return [x for x in out if x]


def _looks_like_variable_block(content: str) -> bool:
    """
    Decide whether {content} should remain a variable block or whether the
    braces simply wrap an entire glycan core.
    """
    entries = _split_top_level_commas(content)
    if len(entries) > 1:
        return True

    c = content.strip()
    if '-VAR' in c.upper() or '-POS' in c.upper():
        return True

    # A single monosaccharide entry with optional linkage is a variable.
    # A full glycan core contains another residue after the first ')', or branches.
    m = re.match(r'^[A-Za-z0-9,]+\([^)]*\)\s*$', c)
    return bool(m)


def _tokenize(s: str) -> List[str]:
    """
    Convert an IUPAC-condensed glycan string into parser tokens.

    Branch delimiters (``[``, ``]``) and variable blocks
    (``{...}``) are preserved as independent tokens.
    Variable blocks containing complete glycan structures are
    automatically expanded into standard glycan tokens.

    Args:
        s:
            Input glycan string.

    Returns:
        List of parser tokens in non-reducing to reducing-end order.

    Examples:
        >> _tokenize("Gal(b4)GlcNAc(b)")
        ['Gal(b4)', 'GlcNAc(b)']

        >> _tokenize("Gal(b4)[Fuc(a3)]GlcNAc(b)")
        ['Gal(b4)', '[', 'Fuc(a3)', ']', 'GlcNAc(b)']
    """
    tokens = []
    i = 0
    while i < len(s):
        if s[i] in '[]':
            tokens.append(s[i])
            i += 1
        elif s[i] == '{':
            depth = 1
            j = i + 1
            while j < len(s) and depth:
                if s[j] == '{':
                    depth += 1
                elif s[j] == '}':
                    depth -= 1
                j += 1
            content = s[i + 1:j - 1]
            if _looks_like_variable_block(content):
                tokens.append('{' + content + '}')
            else:
                tokens.extend(_tokenize(content))
            i = j
        elif s[i] == '(':
            # find matching ')'
            depth = 1
            j = i + 1
            while j < len(s) and depth:
                if s[j] == '(': depth += 1
                elif s[j] == ')': depth -= 1
                j += 1
            # attach to previous token
            if tokens:
                tokens[-1] += s[i:j]
            i = j
        else:
            # read until '[', ']', '{', '}', '(' or end
            j = i
            while j < len(s) and s[j] not in '[]{}(':
                j += 1
            chunk = s[i:j]
            # split on uppercase boundaries that start a new monosaccharide
            # but keep multi-char names like GlcNAc together
            parts = _split_mono_tokens(chunk)
            tokens.extend(p for p in parts if p)
            i = j
    return tokens


def _starts_with_snfg_input_name(text: str) -> bool:
    """Return True when *text* starts with a canonical name or alias.

    Residue-name matching is case-insensitive. This helper is deliberately
    limited to monosaccharide/base names; linkage and substituent syntax keeps
    its established notation.
    """
    folded = text.casefold()
    return any(folded.startswith(name.casefold()) for name in _SNFG_INPUT_NAMES_SORTED)


def _split_mono_tokens(chunk: str) -> List[str]:
    """
    Split a run of monosaccharide names (no brackets/parens) into individual tokens.
    Uses canonical SNFG names plus aliases for greedy longest-match splitting,
    with case-insensitive residue-name matching.
    """
    tokens = []
    i = 0
    while i < len(chunk):
        matched = False
        remainder_folded = chunk[i:].casefold()
        for name in _SNFG_INPUT_NAMES_SORTED:
            if remainder_folded.startswith(name.casefold()):
                # Make sure it's not a prefix of a longer sugar name.
                end = i + len(name)
                # Check for substituent suffix (digits, letters) before next sugar.
                j = end
                while (j < len(chunk) and chunk[j] not in '[](' and
                       not _starts_with_snfg_input_name(chunk[j:])):
                    j += 1
                tokens.append(chunk[i:j])
                i = j
                matched = True
                break
        if not matched:
            # Unknown — grab until next known sugar/alias or end.
            j = i + 1
            while j < len(chunk) and not _starts_with_snfg_input_name(chunk[j:]):
                j += 1
            tokens.append(chunk[i:j])
            i = j
    return tokens

# ─────────────────────────────────────────────
# 5.  Bracket-content parser  (inline substituents like -U"3S" -Ci"9Ac")
# ─────────────────────────────────────────────
def _parse_bracket_content(content: str):
    """
    Parse annotation content contained inside linkage brackets.

    Supported annotations include substituents, fragment-ion labels,
    repeat-unit markers, positional ambiguity markers, reducing-end
    labels, and mixture definitions.

    Args:
        content:
            Raw text inside a linkage bracket.

    Returns:
        Tuple containing: linkage_raw, substituents, B_ion, Y_ion, A_ion, X_ion, repeat_start,
        repeat_end, all_vars, char_label, mixture, placement, bond_style.

    Examples:
        >> _parse_bracket_content('b4-D"6S"')
        ('b4', [...], None, None, None, None, False, None, None, None, None, None, 'single')

        >> _parse_bracket_content('??-VAR"[0-2]"')
        ('??', [...], ..., '[0-2]')
    """
    substituents = []
    B_ion = Y_ion = A_ion = X_ion = repeat_end = all_vars = None
    repeat_start = False
    char_label = None
    mixture = None
    placement = None
    bond_style = "single"
    A_ion =[]
    X_ion = []
    content = content.replace(" ", "")

    # Match both single-quoted and double-quoted annotations.
    # Allows one or more dashes before flag names so a typo such as --POS still works.
    flags = re.findall(r'-+([A-Za-z_]+)(?:\s*(["\'])(.*?)\2)?', content)

    # Remove all annotation flags so only linkage text remains
    linkage_raw = re.sub(r'-+[A-Za-z_]+(?:\s*(["\'])(.*?)\1)?', '', content).strip()
    linkage_raw = linkage_raw.strip('-')

    for key, _, val in flags:
        ku = key.upper()

        # Variable flags
        if ku == 'VAR':
            mixture = val
            continue

        if ku == 'POS':
            substituents.append(Substituent(text=val.strip(), position='U', italic=False, textcolor='black'))
            continue
        if ku in ('U', 'D', 'C') and val and val.strip().startswith('*'):
            substituents.append(Substituent(text=val.strip(), position=ku, italic=False, textcolor='black'))
            continue
        if ku in ('U', 'D', 'C'):
            substituents.append(Substituent(text=val, position=ku, italic=False))
        elif ku.startswith('C') and ku[1:] == 'I':
            substituents.append(Substituent(text=val, position='C', italic=True))
        elif ku == 'CI':
            substituents.append(Substituent(text=val, position='C', italic=True))
        elif ku == 'B':
            B_ion = val
        elif ku == 'Y':
            Y_ion = val
        elif ku == 'A':
            A_ion.append(val)
        elif ku == 'X':
            X_ion.append(val)
        elif ku == 'RS':
            repeat_start = True
        elif ku == 'RE':
            repeat_end = val
        elif ku == 'ALL_VARS':
            all_vars = val
        elif ku == 'CHAR':
            char_label = val
        elif ku in ("DOUBLE", "DASH", "PTYPE"):
            bond_style = ku.lower()
        elif ku in ("PL", "PR", "P", "PN"):
            placement = ku

    A_ion = A_ion if A_ion else None
    X_ion = X_ion if X_ion else None

    return (linkage_raw, substituents, B_ion, Y_ion, A_ion, X_ion,
            repeat_start, repeat_end, all_vars, char_label, mixture, placement,
            bond_style)

# ─────────────────────────────────────────────
# 6.  Make a GlycanNode from a raw token string
# ─────────────────────────────────────────────

def _make_glycan_node(token: str) -> GlycanNode:
    """
    Parse a single token like:
        Neu5,9Ac(a2-3 -U"9Ac")
        Pse(a4 -D"7Fo5(3$_{\mathit{R}}$Hb)")
    into a GlycanNode.
    """

    # Quote-aware split into:
    #   raw_name = monosaccharide name
    #   bracket  = linkage/annotation content inside first top-level (...)
    m = re.match(r'^([A-Za-z0-9,]+)', token)

    if not m:
        return GlycanNode(mono=Monosaccharide
        (name=token,base='Assigned',substituents=
        [Substituent(text=token[0] if token else '?', position='C')]),bond=None)

    raw_name = m.group(1)
    i = len(raw_name)

    bracket = ''
    trailing = ''

    if i < len(token) and token[i] == '(':
        depth = 1
        quote = None
        j = i + 1

        while j < len(token) and depth:
            ch = token[j]

            if quote:
                if ch == quote:
                    quote = None
            else:
                if ch in ("'", '"'):
                    quote = ch
                elif ch == '(':
                    depth += 1
                elif ch == ')':
                    depth -= 1
            j += 1

        bracket = token[i + 1:j - 1]
        trailing = token[j:]
    else:
        trailing = token[i:]

    # Parse bracket content
    (linkage_raw, bracket_subs, B_ion, Y_ion, A_ion, X_ion,
     repeat_start, repeat_end, all_vars, char_label, mixture,
     placement, bond_style) = _parse_bracket_content(bracket)

    # Normalise linkage
    link_code, ptype_donor = _normalize_styled_linkage(linkage_raw, bond_style)

    bond = Linkage(code=link_code, B_ion=B_ion, Y_ion=Y_ion, A_ion=A_ion,
                   X_ion=X_ion, repeat_start=repeat_start, repeat_end=repeat_end,
                   placement=placement, style=bond_style,
                   ptype_donor_position=ptype_donor,)

    # Parse monosaccharide name → base + substituents
    mono = _parse_subst(raw_name, bracket_subs)

    if char_label is not None:
        mono.char_label = char_label if char_label else raw_name

    return GlycanNode(mono=mono, bond=bond)

# ─────────────────────────────────────────────
# 7.  Variable / repeat block parser  {…}
# ─────────────────────────────────────────────
def _parse_variable_block(block: str) -> List[Variable]:
    """
    Parse ambiguity definitions enclosed in braces.

    Variable blocks describe glycan uncertainty that should not be
    incorporated directly into the main glycan tree.

    Supported ambiguity types: Monosaccharide ambiguity, Linkage ambiguity, ositional ambiguity,
    Mixture ambiguity, Combined ambiguity

    Args:
        block:
            Contents of a variable block with outer braces removed.

    Returns:
        List of parsed :class:`Variable` objects.

    Examples:
        Ambiguous linkage::
            {Fuc(??)}
        Positional ambiguity::
            {Fuc(a3 -POS"*1")}
        Mixture ambiguity::
            {Neu5Ac(?? -VAR"[0-2]")}
        Combined ambiguity::
            {GlcNAc(b2 -VAR"[0-1]" -POS"*1")}

    Notes:
        Positional markers such as ``*1`` are stored as
        :class:`Substituent` objects attached to the corresponding
        monosaccharide. This allows rendering code to reuse existing
        substituent-placement logic.
    """
    variables: List[Variable] = []

    for entry in _split_top_level_commas(block):
        entry = entry.strip()
        if not entry:
            continue

        m = re.match(r'^([A-Za-z0-9,]+)(?:\(([^)]*)\))?', entry)
        if not m:
            continue

        raw_name = m.group(1)
        bracket = m.group(2) or ''

        (linkage_raw, bracket_subs, B_ion, Y_ion, A_ion, X_ion,
         repeat_start, repeat_end, all_vars, char_label, mixture,
         placement, bond_style) = _parse_bracket_content(bracket)

        link_code, ptype_donor = _normalize_styled_linkage(linkage_raw, bond_style)
        bond = Linkage(
            code=link_code,
            B_ion=B_ion,
            Y_ion=Y_ion,
            A_ion=A_ion,
            X_ion=X_ion,
            repeat_start=repeat_start,
            repeat_end=repeat_end,
            style=bond_style,
            ptype_donor_position=ptype_donor,
        )

        mono = _parse_subst(raw_name, bracket_subs)
        if char_label is not None:
            mono.char_label = char_label if char_label else raw_name

        has_position_marker = any(
            subst.text.strip().startswith('*')
            for subst in mono.substituents
        )

        if has_position_marker and mixture:
            kind = 'mixed'
        elif mixture:
            kind = 'mixture'
        elif has_position_marker:
            kind = 'position'
        elif link_code == '??':
            kind = 'bond'
        else:
            kind = 'mono'

        variables.append(Variable(
            mono=mono,
            bond=bond,
            kind=kind,
            mixture=mixture,
            raw=entry,
        ))

    return variables


def _extract_end_label(tokens: List[str]) -> tuple:
    """
    Check if the last token contains a non-sugar end_label suffix in the form:
        GlcNAc(a)(-CHAR "P-P-Dol")
        GlcNAc(b?-?)(-ANOMER "Asn")

    Returns (cleaned_tokens, end_label_str_or_None).
    """
    if not tokens:
        return tokens, None

    last = tokens[-1]

    # Form: Cer(-CHAR) or Asn(-ANOMER)
    m0 = re.search(r'^(.+?)\(-(CHAR|ANOMER)\)\s*$', last, flags=re.IGNORECASE)
    if m0:
        suffix = m0.group(1).strip()
        cleaned_tokens = tokens[:-1]
        return cleaned_tokens, suffix

    # Form: Glc(b)(-CHAR "Cer") or GlcNAc(b)(-ANOMER "Asn")
    m1 = re.search(r'\(-(CHAR|ANOMER)\s*"([^"]*)"\)\s*$', last, flags=re.IGNORECASE)
    if m1:
        suffix = m1.group(2).strip()
        cleaned_last = last[:m1.start()]
        cleaned_tokens = tokens[:-1] + ([cleaned_last] if cleaned_last else [])
        return cleaned_tokens, suffix

    # Form: GlcNAc(b)Asn, where Asn is tokenized separately. A bare
    # final token that is itself a recognized monosaccharide is instead the
    # reducing-end residue. This permits ordinary glycan strings ending in
    # GlcNAc, Glc, Gal, Man, and other SNFG residues without an explicit
    # anomeric annotation.
    if '(' not in last:
        bare = last.strip()
        try:
            mono = _parse_subst(bare, [])
        except Exception:
            mono = None
        if mono is not None and mono.base != 'Assigned':
            return tokens, None
        return tokens[:-1], last

    return tokens, None

# ─────────────────────────────────────────────
# 8.  Adduct extraction
# ─────────────────────────────────────────────
def _extract_adduct(tokens: List[str]) -> tuple:
    """
    Extract a final adduct in the form:
        GlcNAc(b?-?)(-ADDUCT "Na^{+}")
        PEPTIDE(-ADDUCT "2H+")

    Returns (cleaned_tokens, adduct_str_or_None).
    """
    if not tokens:
        return tokens, None

    last = tokens[-1]

    m = re.search(r'\(-ADDUCT\s*"([^"]*)"\)\s*$', last)
    if m:
        raw_adduct = m.group(1).strip()

        # Strip LaTeX superscript notation: Na^{+} -> Na+
        adduct_clean = re.sub(r'\^\{([^}]*)\}', r'\1', raw_adduct)
        adduct_clean = re.sub(r'\^([^ ]+)', r'\1', adduct_clean)

        cleaned_last = last[:m.start()]
        cleaned_tokens = tokens[:-1] + ([cleaned_last] if cleaned_last else [])
        return cleaned_tokens, adduct_clean

    return tokens, None

# ─────────────────────────────────────────────
# 9.  Tree builder
# ─────────────────────────────────────────────
def _build_tree(tokens: List[str]):
    """
    Construct a glycan tree from parser tokens.

    The parser processes residues in non-reducing to reducing-end
    order and generates a tree whose root corresponds to the
    reducing-end residue.

    Branches enclosed in ``[]`` are attached to the next residue
    encountered toward the reducing end.

    Variable blocks enclosed in ``{}`` are parsed separately and
    stored as :class:`Variable` objects.

    Args:
        tokens:
            Token list generated by :func:`_tokenize`.

    Returns:
        Tuple containing: Root :class:`GlycanNode`, List of :class:`Variable` objects

    Notes:
        Consecutive branches such as::=
            [Fuc(a3)][Fuc(a6)]GlcNAc(b)
        are attached independently to the same reducing-end residue.
    """
    stack: List[GlycanNode] = []
    branch_stack: List[List[GlycanNode]] = []
    pending_stack: List[List[GlycanNode]] = [[]]
    variables: List[Variable] = []

    i = 0
    while i < len(tokens):
        tok = tokens[i]

        if tok == '[':
            branch_stack.append([])
            pending_stack.append([])
            i += 1
            continue

        if tok == ']':
            if branch_stack:
                branch_nodes = branch_stack.pop()
                branch_pending = pending_stack.pop()

                if branch_nodes:
                    branch_root = branch_nodes[-1]

                    # Attach any inner branches to the branch root
                    for br in branch_pending:
                        branch_root.children.append(br)

                    # Pass completed branch to enclosing context
                    pending_stack[-1].append(branch_root)
            i += 1
            continue

        if tok.startswith('{') and tok.endswith('}'):
            variables.extend(_parse_variable_block(tok[1:-1]))
            i += 1
            continue

        node = _make_glycan_node(tok)
        # Retain the source token so bond annotations can preserve input branches.
        node._source_token_index = i

        # Attach branches that belong to the current context
        for br in pending_stack[-1]:
            node.children.append(br)
        pending_stack[-1].clear()

        if branch_stack:
            # Continue current branch backbone
            if branch_stack[-1]:
                node.children.append(branch_stack[-1][-1])
            branch_stack[-1].append(node)
        else:
            # Continue main backbone
            if stack:
                node.children.append(stack[-1])
            stack.append(node)

        i += 1

    return (stack[-1] if stack else None), variables


def _collect_antennae(root: GlycanNode) -> List[List[GlycanNode]]:
    """Collect all terminal→root paths (antennae)."""
    antennae = []

    def dfs(node: GlycanNode, path: List[GlycanNode]):
        path = [node] + path
        if not node.children:
            antennae.append(path)
        else:
            for child in node.children:
                dfs(child, path)

    if root:
        dfs(root, [])
    return antennae

# ─────────────────────────────────────────────
# 10.  Public API: parse_glycan
# ─────────────────────────────────────────────
def parse_glycan(s: str) -> GlycoConjugate:
    """
    Parse a glycan string written in extended IUPAC-condensed notation.

    Args:
        s:
            Glycan string.

    Returns:
        GlycoConjugate containing: ``glycan`` populated with a :class:`GlycanTree`, ``peptide`` set to ``None``,
        and ``adduct`` populated if present

    Examples:
        >> parse_glycan("Neu5Ac(a6)Gal(b4)GlcNAc(b)Asn")

        >> parse_glycan("{Neu5Ac(?? -VAR\"[0-2]\")}Gal(b4)GlcNAc(b)Asn")

    Notes:
        Variable blocks are extracted into
        :attr:`GlycanTree.variables` and are not incorporated into
        the primary glycan topology.
    """
    s = s.strip()
#    s = s.replace("'", '"')

    # Pre-normalise: close incomplete parens like 'GalNAc(a1-' → 'GalNAc(a1-?)'
    s = re.sub(r'\(([ab?]\d*)-\)', r'(\1-?)', s)
    s = re.sub(r'\(([ab?]\d*)$',   r'(\1-?)', s)

    tokens = _tokenize(s)
    tokens, end_label = _extract_end_label(tokens)
    tokens, adduct_str = _extract_adduct(tokens)

    # Tokens are kept in left-to-right IUPAC order (non-reducing -> reducing).
    # _build_tree handles this ordering directly.
    root_node, variables = _build_tree(tokens)
    antennae = _collect_antennae(root_node)

    tree = GlycanTree(
        root=root_node,
        end_label=end_label,
        antennae=antennae,
        variables=variables,)

    adduct = Adduct(adduct_str) if adduct_str else None
    return GlycoConjugate(peptide=None, glycan=tree, adduct=adduct)

# ─────────────────────────────────────────────
# 11.  Public API: parse_glycopeptide
# ─────────────────────────────────────────────

def _parse_peptide_fragment_block(content: str) -> List[PeptideFragment]:
    """
    Parse residue-level peptide fragment annotations like:
        P(-b"123.56")E(-b"b2"-c"c6",-y"565.6")PTID(-b"txt"-z"number")E
        -b"123.56"
        -b"b2"-c"c6",-y"565.6"
        -b"txt"-z"number"

    Also supports single-quoted forms like:
        -b'123.56'
        -b'b2'-c'c6',-y'565.6'

    Returns list of PeptideFragment.
    """
    frags = []
    content = content.replace(" ", "")

    matches = re.findall(r'-([abcxyz])(["\'])(.*?)\2', content, flags=re.IGNORECASE)
    for ion_type, _, text in matches:
        frags.append(PeptideFragment(ion_type=ion_type.lower(), text=text))

    return frags


def parse_glycopeptide(s: str) -> GlycoConjugate:
    """
    Parse a glycopeptide sequence.

    Glycans enclosed in square brackets are attached to the amino
    acid immediately preceding the bracket.

    Parenthetical annotations following residues are interpreted
    as peptide modifications or fragment annotations.

    Args:
        s:
            Glycopeptide sequence.

    Returns:
        GlycoConjugate containing a populated :class:`Peptide`
        object.

    Examples:
        Single glycosylation site::
            PEPTN[Neu5Ac(a6)Gal(b4)GlcNAc(b)]IDE

        Multiple glycosylation sites::
            P[G1]E[G2]PTIDE[G3]

        UniMod modification::
            PEPTS(Unimod:21)IDE

    Notes:
        Glycan modifications are stored as
        :class:`Modification` objects attached to the corresponding
        peptide residue.
    """
    # get adduct
    peptide_adduct = None
    m_adduct = re.search(r'\(-ADDUCT\s*"([^"]*)"\)\s*$', s)
    if m_adduct:
        raw_adduct = m_adduct.group(1).strip()
        peptide_adduct = re.sub(r'\^\{([^}]*)\}', r'\1', raw_adduct)
        peptide_adduct = re.sub(r'\^([^ ]+)', r'\1', peptide_adduct)
        s = s[:m_adduct.start()]

    # now focus on the rest of the glycopeptide
    modifications: List[Modification] = []
    annotations: List[ResidueAnnotation] = []
    bare_chars: List[str] = []
    i = 0
    n = len(s)

    while i < n:
        ch = s[i]

        if ch == '[':
            # find matching ']'
            depth = 1
            j = i + 1
            while j < n and depth:
                if s[j] == '[': depth += 1
                elif s[j] == ']': depth -= 1
                j += 1
            content = s[i+1:j-1]

            if bare_chars:
                pos     = len(bare_chars)
                residue = bare_chars[-1]
            else:
                # N-terminal: peek at next AA
                if j < n and s[j].isalpha() and s[j].isupper():
                    bare_chars.append(s[j])
                    j += 1
                pos     = len(bare_chars)
                residue = bare_chars[-1] if bare_chars else '?'

            # Classify content
            glycan_mod: Optional[GlycanTree] = None
            unimod_mod: Optional[str]        = None
            is_sugar = _starts_with_snfg_input_name(content)

            if is_sugar:
                glycan_obj = parse_glycan(content)
                glycan_mod = glycan_obj.glycan
                if glycan_mod is not None:
                    glycan_mod.end_label = None
            else:
                unimod_mod = content

            modifications.append(Modification(
                position=pos, residue=residue,
                glycan=glycan_mod, unimod=unimod_mod))
            i = j
            continue
        elif ch == '(':
            # residue-level peptide annotation OR UniMod-style modification
            depth = 1
            j = i + 1
            while j < n and depth:
                if s[j] == '(':
                    depth += 1
                elif s[j] == ')':
                    depth -= 1
                j += 1

            content = s[i + 1:j - 1].strip()

            if bare_chars:
                pos = len(bare_chars)
                residue = bare_chars[-1]

                # Fragment annotations look like -b"...", -y"...", etc.
                frags = _parse_peptide_fragment_block(content)

                if frags:
                    annotations.append(ResidueAnnotation(position=pos, residue=residue, fragments=frags))
                else:
                    # Otherwise treat parenthetical content as a peptide modification:
                    # e.g. (UniMod:35), (Unimod:21), (Phospho), (Oxidation)
                    modifications.append(
                        Modification(position=pos, residue=residue, glycan=None, unimod=content))
            i = j
            continue
        elif ch.isupper() and ch.isalpha():
            bare_chars.append(ch)

        i += 1

    bare_seq = ''.join(bare_chars)
    peptide = Peptide(sequence=bare_seq, modifications=modifications, annotations=annotations,)
    return GlycoConjugate(peptide=peptide, glycan=None,
                          adduct=Adduct(peptide_adduct) if peptide_adduct else None)

# ─────────────────────────────────────────────
# 12.  Tests
# ─────────────────────────────────────────────
def _check(label, got, expected):
    ok = got == expected
    status = '✓' if ok else '✗'
    if not ok:
        print(f"  {status} {label}")
        print(f"      got      = {got!r}")
        print(f"      expected = {expected!r}")
    else:
        print(f"  {status} {label}")
    return ok


def _find_node(tree: GlycanTree, base: str, sub_text: str = None) -> Optional[GlycanNode]:
    for ant in tree.antennae:
        for node in ant:
            if node.mono.base == base:
                if sub_text is None:
                    return node
                for s in node.mono.substituents:
                    if s.text == sub_text:
                        return node
    return None

def _subst_tuples(mono: Monosaccharide):
    out = []
    for s in mono.substituents:
        matched = False
        for abbrev in _SUBST_ABBREVS_SORTED:
            if s.text.endswith(abbrev):
                pos = s.text[:-len(abbrev)]
                out.append((pos if pos else None, abbrev))
                matched = True
                break
        if not matched:
            out.append((None, s.text))
    return out

if __name__ == '__main__':
    results = []

    print('═' * 70)
    print('SUBSTITUENT PARSING UNIT TESTS')
    subst_cases = [
        # (raw,              expected_base, expected_substs)
        ('Neu5,9Ac', 'Neu5Ac', [('9', 'Ac')]),
        ('Gal3,6S', 'Gal', [('3', 'S'), ('6', 'S')]),
        ('Gal3S,NAc', 'GalNAc', [('3', 'S')]),
        ('GlcNAc6S', 'GlcNAc', [('6', 'S')]),
        ('Neu4Ac5Ac', 'Neu5Ac', [('4', 'Ac')]),
        ('GalNAc', 'GalNAc', []),
        ('GlcN', 'GlcN', []),
        ('GlcNS', 'GlcN', [(None, 'S')]),
        ('Gal3S', 'Gal', [('3', 'S')]),
        ('ManNAc6P', 'ManNAc', [('6', 'P')]),
        # Unknown monosaccharide → Assigned
        ('Xyz3S', 'Assigned', [(None, 'X'), ('3', 'S')]),
    ]
    for raw, exp_base, exp_substs in subst_cases:
        mono = _parse_subst(raw)
        got_base = mono.base
        got_substs = _subst_tuples(mono)

        ok = (got_base == exp_base) and (got_substs == exp_substs)
        print(raw, ': ', mono)
        print(f"  {'✅' if ok else '❌'} {raw:<20} → base={got_base!r}, substs={got_substs}")
        if not ok:
            print(f"       expected: base={exp_base!r}, substs={exp_substs!r}")
            print(f"       mono    : {mono!r}")

        results.append(ok)
    print()

    # ── TEST 2 — biantennary N-glycan with Neu5,9Ac, Gal3S, Asn ──
    test = r'Pse(a4 -D"7Fo5(3$_{\mathit{R}}$Hb)")Xyl(b3 -PN)FucNAc(b1)Ser(-CHAR)'
    obj = parse_glycan(test)
    t = obj.glycan

    print('═' * 70)
    print('TEST i — biantennary N-glycan')
    s_i = ('Neu5,9Ac(a2-6)Gal3S(b1-4 -D "6S" -B "372" -Y "Y6")GlcNAc(b1-2)Man(a1-3)'
           '[Neu5Ac(a2-6 -B "292")Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]'
           'Man(b1-4)GlcNAc(b1-4)[Fuc(a1-6)]GlcNAc(b?-?)Asn')
    obj = parse_glycan(s_i)
    t = obj.glycan
    adduct = obj.adduct
    print(s_i)
    print(t)
    neu = _find_node(t, 'Neu5Ac', '9Ac')
    results.append(_check("i: Neu5Ac base", neu.mono.base if neu else None, 'Neu5Ac'))
    results.append(_check("i: Neu5Ac linkage = a6", neu.bond.code if neu else None, 'a6'))
    results.append(_check("i: Neu5Ac sub 9Ac/U",
                          (neu.mono.substituents[0].text, neu.mono.substituents[0].position) if neu else None,
                          ('9Ac', 'U')))
    gal_3s = _find_node(t, 'Gal', '3S')
    results.append(_check("i: Gal inline '3S' found", gal_3s is not None, True))
    results.append(_check("i: Gal 3S position = U",
                          next((s.position for s in gal_3s.mono.substituents if s.text == '3S'),
                               None) if gal_3s else None, 'U'))
    results.append(_check("i: end_label = Asn", t.end_label if t.end_label else None, 'Asn'))
    results.append(_check("i: 3 antennae", len(t.antennae), 3))
    root_link = t.root.bond.code if t.root and t.root.bond else None
    results.append(_check("i: root GlcNAc linkage = b?", root_link, 'b?'))
    print()
    gly = 'Sia(a3/6)Gal(b4)GlcNAc(b3)Fuc()(-ANOMER"Ser/Thr")'
    obj = parse_glycan(gly)
    t = obj.glycan
    sia = _find_node(t, "Sia")
    results.append(_check("ambig linkage: Sia linkage = a3/6",
                          sia.bond.code if sia else None,
                          "a3/6"))

    results.append(_check("ambig linkage: end_label = Ser/Thr",
                          t.end_label,
                          "Ser/Thr"))
    print()
    gly = 'Gal(b4 -A"0,2A1")GlcNAc(b3 -X"2,4X1")Asn'
    obj = parse_glycan(gly)
    t = obj.glycan
    gal = _find_node(t, "Gal")
    glcnac = _find_node(t, "GlcNAc")

    results.append(_check("A ion", gal.bond.A_ion[0], "0,2A1"))
    results.append(_check("X ion", glcnac.bond.X_ion[0], "2,4X1"))
    print()


    print()
    # -- Test variable modification ----
    print('Test : variable modification')
    gly = 'Blank(?3)Fuc(a4 -D "4NAc" -RS)ManA(b4 -D"2NAc")GlcNAc(a? -RE "n=4-6")Blank()'
    obj = parse_glycan(gly)
    t = obj.glycan
    blank_root = t.root
    results.append(_check("repeat: root = Blank", blank_root.mono.base, "Blank"))
    results.append(_check("repeat: root linkage = ??", blank_root.bond.code, "??"))

    glcnac = _find_node(t, "GlcNAc")
    results.append(_check("repeat: GlcNAc linkage = a?", glcnac.bond.code if glcnac else None, "a?"))
    results.append(_check("repeat: GlcNAc repeat_end = n=4-6",
                          glcnac.bond.repeat_end if glcnac else None, "n=4-6"))

    mana = _find_node(t, "ManA")
    results.append(_check("repeat: ManA found", mana is not None, True))
    results.append(_check("repeat: ManA linkage = b4", mana.bond.code if mana else None, "b4"))
    results.append(_check("repeat: ManA has D 2NAc",
                          any(s.text == "2NAc" and s.position == "D"
                              for s in mana.mono.substituents) if mana else None,
                          True))

    fuc = _find_node(t, "Fuc")
    results.append(_check("repeat: Fuc linkage = a4", fuc.bond.code if fuc else None, "a4"))
    results.append(_check("repeat: Fuc repeat_start = True",
                          fuc.bond.repeat_start if fuc else None, True))
    results.append(_check("repeat: Fuc has D 4NAc",
                          any(s.text == "4NAc" and s.position == "D"
                              for s in fuc.mono.substituents) if fuc else None,
                          True))
    print()

    # case of mixture with variable position modifications
    gly = '{Neu5Ac(?? -VAR"[0-2]"),Fuc(?? -VAR"[1-2]")}Gal(b4)GlcNAc(b2)Man(a6)[Gal(b4)GlcNAc(b2)Man(a3)]Man(b4)GlcNAc(b4)GlcNAc(b)Asn(-CHAR)'
    obj = parse_glycan(gly)
    t = obj.glycan

    results.append(_check("mix-var: end_label = Asn", t.end_label, "Asn"))
    results.append(_check("mix-var: two variables", len(t.variables), 2))

    neu_var = next((v for v in t.variables if v.mono.base == "Neu5Ac"), None)
    fuc_var = next((v for v in t.variables if v.mono.base == "Fuc"), None)

    results.append(_check("mix-var: Neu5Ac variable found", neu_var is not None, True))
    results.append(_check("mix-var: Neu5Ac linkage = ??", neu_var.bond.code if neu_var else None, "??"))
    results.append(_check("mix-var: Neu5Ac kind = mixture", neu_var.kind if neu_var else None, "mixture"))
    results.append(_check("mix-var: Neu5Ac mixture = [0-2]", neu_var.mixture if neu_var else None, "[0-2]"))

    results.append(_check("mix-var: Fuc variable found", fuc_var is not None, True))
    results.append(_check("mix-var: Fuc linkage = ??", fuc_var.bond.code if fuc_var else None, "??"))
    results.append(_check("mix-var: Fuc kind = mixture", fuc_var.kind if fuc_var else None, "mixture"))
    results.append(_check("mix-var: Fuc mixture = [1-2]", fuc_var.mixture if fuc_var else None, "[1-2]"))

    gal_root_child = next(
        (n for ant in t.antennae for n in ant
         if n.mono.base == "Gal" and n.bond and n.bond.code == "b4"),
        None
    )
    results.append(_check("mix-var: core Gal(b4) still parsed", gal_root_child is not None, True))


    gly = '{Fuc(a3 -POS"*1")}Neu5Ac(a6)Gal(b4)GlcNAc(b2-U"*1")Man(a6)[Neu5Ac(a6)Gal(b4)GlcNAc(b2-D"*1")Man(a3)]Man(b4)GlcNAc(b4)GlcNAc(b)Asn(-CHAR)'
    obj = parse_glycan(gly)
    t = obj.glycan

    results.append(_check("pos-var: end_label = Asn", t.end_label, "Asn"))
    results.append(_check("pos-var: one variable", len(t.variables), 1))

    v = t.variables[0] if t.variables else None
    results.append(_check("pos-var: variable mono = Fuc", v.mono.base if v else None, "Fuc"))
    results.append(_check("pos-var: variable linkage = a3", v.bond.code if v else None, "a3"))
    results.append(_check("pos-var: variable has *1 substituent",
                          any(s.text == "*1" and s.position == "U"
                              for s in v.mono.substituents) if v else None,
                          True))

    glcnac_u = next(
        (n for ant in t.antennae for n in ant
         if n.mono.base == "GlcNAc"
         and n.bond
         and n.bond.code == "b2"
         and any(s.text == "*1" and s.position == "U"
                 for s in n.mono.substituents)),
        None)

    results.append(_check("pos-var: upper GlcNAc has U *1", glcnac_u is not None, True))

    glcnac_d = next(
        (n for ant in t.antennae for n in ant
         if n.mono.base == "GlcNAc"
         and n.bond
         and n.bond.code == "b2"
         and any(s.text == "*1" and s.position == "D"
                 for s in n.mono.substituents)),
        None)

    results.append(_check("pos-var: lower GlcNAc has D *1", glcnac_d is not None, True))

    # ── TEST i-b — Centre italic substituent via -Ci annotation ───
    print('═' * 70)
    print('TEST i-b — Centre italic substituent via -Ci annotation')
    s_ib = 'Neu5Ac(a2-3 -Ci "9Ac")Gal(b4)GlcNAc(b?-?)'
    obj = parse_glycan(s_ib)
    t_ib = obj.glycan
    adduct = obj.adduct
    print(s_ib)
    print(t_ib)
    neu_ib = _find_node(t_ib, 'Neu5Ac')
    results.append(_check("i-b: Neu5Ac -Ci sub text = '9Ac'",
                          neu_ib.mono.substituents[0].text if neu_ib else None, '9Ac'))
    results.append(_check("i-b: Neu5Ac -Ci position = C",
                          neu_ib.mono.substituents[0].position if neu_ib else None, 'C'))
    results.append(_check("i-b: Neu5Ac -Ci italic = True",
                          neu_ib.mono.substituents[0].italic if neu_ib else None, True))
    print()

    # ── TEST ii — Glc3Man9GlcNAc2-PP-Dol ─────────────────────────
    print('═' * 70)
    print('TEST ii — Glc3Man9GlcNAc2-PP-Dol')
    s_ii = ('Man(a2)Man(a6)[Man(a2)Man(a3)]Man(a6)'
            '[Glc(a2)Glc(a3)Glc(a3)Man(a2)Man(a2)Man(a3)]'
            'Man(b4)GlcNAc(b4)GlcNAc(a)(-CHAR "P-P-Dol")')
    obj = parse_glycan(s_ii)
    t = obj.glycan
    adduct = obj.adduct
    print(s_ii)
    print(t)
    results.append(_check("ii: end_label = 'P-P-Dol'", t.end_label if t.end_label else None, 'P-P-Dol'))
#    results.append(_check("ii: end_label is End_label", isinstance(t.end_label, end_label), True))
    results.append(_check("ii: adduct is None", adduct, None))
    results.append(_check("ii: 3 antennae", len(t.antennae), 3))
    results.append(_check("ii: root GlcNAc linkage = a?",
                          t.root.bond.code if t.root and t.root.bond else None, 'a?'))
    print()

    # ── TEST iii — Full linkages, -D annotations, -ADDUCT on root ─
    print('═' * 70)
    print('TEST iii — Full linkages, -D annotations, -ADDUCT on root')
    s_iii = ('Neu5Ac(a2-3)Gal(b1-4 -D "6Ac")GlcNAc(b1-2)Man(a1-3)'
             '[Neu5Ac(a2-6)Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]'
             'Man(b1-4)GlcNAc(b1-4 -D "6S")[Fuc(a1-6)]GlcNAc(b?-?)(-ADDUCT "Na^{+}")')
    obj = parse_glycan(s_iii)
    t = obj.glycan
    adduct = obj.adduct
    print(s_iii)
    print(t)
    neu_a3 = next((n for ant in t.antennae for n in ant
                   if n.mono.base == 'Neu5Ac' and n.bond and n.bond.code == 'a3'), None)
    results.append(_check("iii: Neu5Ac(a2-3) → a3", neu_a3 is not None, True))
    gal_6ac = _find_node(t, 'Gal', '6Ac')
    results.append(_check("iii: Gal -D'6Ac' found", gal_6ac is not None, True))
    results.append(_check("iii: Gal 6Ac pos = D", gal_6ac.mono.substituents[0].position if gal_6ac else None, 'D'))
    glcnac_6s = _find_node(t, 'GlcNAc', '6S')
    results.append(_check("iii: GlcNAc -D'6S' found", glcnac_6s is not None, True))
    results.append(
        _check("iii: GlcNAc 6S pos = D", glcnac_6s.mono.substituents[0].position if glcnac_6s else None, 'D'))
    results.append(_check("iii: root linkage = b?", t.root.bond.code if t.root and t.root.bond else None, 'b?'))
    results.append(_check("iii: adduct text = 'Na+'", adduct.text if adduct else None, 'Na+'))
    results.append(_check("iii: adduct is Adduct", isinstance(adduct, Adduct), True))
    results.append(_check("iii: 3 antennae", len(t.antennae), 3))
    print()

    # ── TEST iv — -B (B_ion) and -Y (Y_ion) annotations ─────────
    print('═' * 70)
    print('TEST iv — -B (B_ion) and -Y (Y_ion) annotations')
    s_iv = ('Neu5Ac(a2-6 -B "292" -Y "Y6")Gal(b1-4)GlcNAc(b1-2)Man(a1-3)'
            '[Neu5Ac(a2-6)Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]'
            'Man(b1-4)GlcNAc(b1-4)[Fuc(a1-6)]GlcNAc(b?-?)')
    obj = parse_glycan(s_iv)
    t = obj.glycan
    adduct = obj.adduct
    print(t)
    neu_nr = next((n for ant in t.antennae for n in ant
                   if n.mono.base == 'Neu5Ac' and n.bond and n.bond.B_ion == '292'), None)
    results.append(_check("iv: Neu5Ac linkage = a6", neu_nr.bond.code if neu_nr else None, 'a6'))
    results.append(_check("iv: Neu5Ac B_ion = '292'", neu_nr.bond.B_ion if neu_nr else None, '292'))
    results.append(_check("iv: Neu5Ac Y_ion = 'Y6'", neu_nr.bond.Y_ion if neu_nr else None, 'Y6'))
    results.append(_check("iv: 3 antennae", len(t.antennae), 3))
    results.append(_check("iv: root GlcNAc linkage = b?",
                          t.root.bond.code if t.root and t.root.bond else None, 'b?'))
    core_glcnac = next((n for ant in t.antennae for n in ant
                        if n.mono.base == 'GlcNAc' and n.bond and n.bond.code == 'b4'
                        and not n.mono.substituents), None)
    results.append(_check("iv: core GlcNAc(b1-4) linkage = b4", core_glcnac is not None, True))
    print()

    # ── TEST v — P[Glycan]EPTIDE(Unimod:#)  (N-terminal + C-terminal mods) ──
    print('═' * 70)
    print('TEST v — P[Glycan]EPTIDE(Unimod:21)')
    gp_v = 'P[Neu5Ac(a2-3)Gal(b1-4)GlcNAc(b?-?)]EPTIDE(Unimod:21)'
    gc_v = parse_glycopeptide(gp_v)
    print(gc_v)
    results.append(_check("v: bare sequence", gc_v.peptide.sequence, 'PEPTIDE'))
    results.append(_check("v: 2 modifications", len(gc_v.peptide.modifications), 2))
    m0 = gc_v.peptide.modifications[0]
    m1 = gc_v.peptide.modifications[1]
    results.append(_check("v: glycan pos = 1", m0.position, 1))
    results.append(_check("v: glycan residue = 'P'", m0.residue, 'P'))
    results.append(_check("v: glycan root = GlcNAc", m0.glycan.root.mono.base if m0.glycan else None, 'GlcNAc'))
    results.append(_check("v: unimod pos = 7", m1.position, 7))
    results.append(_check("v: unimod residue = 'E'", m1.residue, 'E'))
    results.append(_check("v: unimod text", m1.unimod, 'Unimod:21'))
    print()

    # ── TEST vi — P[G1]E[G2]PTIDE[G3]  (multiply modified) ───────
    print('═' * 70)
    print('TEST vi — P[G1]E[G2]PTIDE[G3]  (multiply modified)')
    gp_vi = ('P[Neu5Ac(a2-3)Gal(b1-4)GlcNAc(b?-?)]'
             'E[Gal(b1-4)GlcNAc(b?-?)]'
             'PTIDE[GlcNAc(b?-?)]')
    gc_vi = parse_glycopeptide(gp_vi)
    print(gc_vi)
    results.append(_check("vi: bare sequence", gc_vi.peptide.sequence, 'PEPTIDE'))
    results.append(_check("vi: 3 modifications", len(gc_vi.peptide.modifications), 3))
    positions = [m.position for m in gc_vi.peptide.modifications]
    residues = [m.residue for m in gc_vi.peptide.modifications]
    results.append(_check("vi: positions = [1,2,7]", positions, [1, 2, 7]))
    results.append(_check("vi: residues = P,E,E", residues, ['P', 'E', 'E']))
    roots = [m.glycan.root.mono.base if m.glycan else None
             for m in gc_vi.peptide.modifications]
    results.append(_check("vi: glycan roots", roots, ['GlcNAc', 'GlcNAc', 'GlcNAc']))
    print()

    # ── TEST vii — mid-peptide glycan (original PEPTK[G]IDE) ──────
    print('═' * 70)
    print('TEST vii — PEPTK[Glycan]IDE  (mid-peptide)')
    gp_vii = 'PEPTK[Neu5Ac(a2-3)Gal(b1-4)GlcNAc(b?-?)]IDE'
    gc_vii = parse_glycopeptide(gp_vii)
    print(gc_vii)
    results.append(_check("vii: bare sequence", gc_vii.peptide.sequence, 'PEPTKIDE'))
    results.append(_check("vii: 1 modification", len(gc_vii.peptide.modifications), 1))
    mod = gc_vii.peptide.modifications[0]
    results.append(_check("vii: mod position = 5", mod.position, 5))
    results.append(_check("vii: mod residue = 'K'", mod.residue, 'K'))
    results.append(_check("vii: glycan root = GlcNAc",
                          mod.glycan.root.mono.base if mod.glycan else None, 'GlcNAc'))
    print()

    # ── TEST viii — Glycopeptide with Unimod Phospho ──────────────
    print('═' * 70)
    print('TEST viii — PEPTK[Glycan]IDS(Phospho)E')
    gp_viii = 'PEPTK[Neu5Ac(a2-3)Gal(b1-4)GlcNAc(b?-?)]IDS(Phospho)E'
    gc_viii = parse_glycopeptide(gp_viii)
    print(gc_viii)
    results.append(_check("viii: bare sequence", gc_viii.peptide.sequence, 'PEPTKIDSE'))
    results.append(_check("viii: 2 modifications", len(gc_viii.peptide.modifications), 2))
    phos = next((m for m in gc_viii.peptide.modifications if m.unimod), None)
    results.append(_check("viii: Phospho unimod", phos.unimod if phos else None, 'Phospho'))
    results.append(_check("viii: Phospho residue = 'S'", phos.residue if phos else None, 'S'))
    print()

    # --- peptide fragmentation
    gp = 'P(-b"123.56")E(-b"b2"-c"c6",-y"565.6")PTID(-b"txt"-z"number")E'
    obj = parse_glycopeptide(gp)
    print(obj)

    # ── TEST ix — glycopeptide with root -ADDUCT annotation ───────
    print('═' * 70)
    print('TEST ix — TPIVGQPS[Glycan]IPGGPVR(-ADDUCT "3H⁺")')
    gp_ix = 'TPIVGQPS[Neu5Ac(a6)Gal(b3)GalNAc(??)]IPGGPVR(-ADDUCT "3H⁺")'
    gc_ix = parse_glycopeptide(gp_ix)
    print(gc_ix)
    results.append(_check("ix: bare sequence", gc_ix.peptide.sequence, 'TPIVGQPSIPGGPVR'))
    results.append(_check("ix: 1 modification", len(gc_ix.peptide.modifications), 1))
    mod_ix = gc_ix.peptide.modifications[0]
    results.append(_check("ix: glycan pos = 8", mod_ix.position, 8))
    results.append(_check("ix: glycan residue = 'S'", mod_ix.residue, 'S'))
    results.append(_check("ix: glycan root = GalNAc",
                          mod_ix.glycan.root.mono.base if mod_ix.glycan else None, 'GalNAc'))
    results.append(_check("ix: terminal sugar = Neu5Ac",
                          next((n.mono.base for ant in mod_ix.glycan.antennae for n in ant
                                if n.mono.base == 'Neu5Ac'), None), 'Neu5Ac'))
    print()

    # ── TEST x — glycopeptide with fragmentation annotations on peptide and glycan ──
    print('═' * 70)
    print('TEST x — IG(-N "b2 171.1" -C "y8")EADFN[complex N-glycan]RSK')
    gp_x = ('IG(-N "b2 171.1" -C "y8")EADFN['
            'Gal(b1-4)GlcNAc(b1-6)[Gal(b1-4)GlcNAc(b1-2)]'
            'Man(a1-6)[Neu5Ac(a2-6 -B "292.1" -Y "3350")Gal(b1-4)'
            'GlcNAc(b1-2 -B "737.2" -Y "2077")Man(a1-3)]'
            'Man(b1-4)GlcNAc(b1-4 -B "2157" -Y "1486")[Fuc(a1-6)]GlcNAc(b?-?)]RSK')
    gc_x = parse_glycopeptide(gp_x)
    print(gc_x)
    results.append(_check("x: bare sequence", gc_x.peptide.sequence, 'IGEADFNRSK'))
    results.append(_check("x: 1 modification", len(gc_x.peptide.modifications), 1))
    mod_x = gc_x.peptide.modifications[0]
    results.append(_check("x: glycan pos = 7", mod_x.position, 7))
    results.append(_check("x: glycan residue = 'N'", mod_x.residue, 'N'))
    results.append(_check("x: glycan root = GlcNAc",
                          mod_x.glycan.root.mono.base if mod_x.glycan else None, 'GlcNAc'))
    results.append(_check("x: root linkage = b?",
                          mod_x.glycan.root.bond.code if mod_x.glycan and mod_x.glycan.root and mod_x.glycan.root.bond else None, 'b?'))

    neu_x = next((n for ant in mod_x.glycan.antennae for n in ant
                  if n.mono.base == 'Neu5Ac' and n.bond and n.bond.B_ion == '292.1'), None)
    results.append(_check("x: Neu5Ac linkage = a6", neu_x.bond.code if neu_x else None, 'a6'))
    results.append(_check("x: Neu5Ac B_ion = '292.1'", neu_x.bond.B_ion if neu_x else None, '292.1'))
    results.append(_check("x: Neu5Ac Y_ion = '3350'", neu_x.bond.Y_ion if neu_x else None, '3350'))

    glcnac_x = next((n for ant in mod_x.glycan.antennae for n in ant
                     if n.mono.base == 'GlcNAc' and n.bond and n.bond.B_ion == '737.2'), None)
    results.append(_check("x: branch GlcNAc B_ion = '737.2'",
                          glcnac_x.bond.B_ion if glcnac_x else None, '737.2'))
    results.append(_check("x: branch GlcNAc Y_ion = '2077'",
                          glcnac_x.bond.Y_ion if glcnac_x else None, '2077'))
    print()

    # ── TEST xi — glycolipid / reducing-end character annotation ──
    print('═' * 70)
    print('TEST xi — Neu5Ac(a3 -PR)Gal(b4)Glc(b)(-CHAR "Cer")')
    s_xi = 'Neu5Ac(a3 -PR)Gal(b4)Glc(b)(-CHAR "Cer")'
    obj = parse_glycan(s_xi)
    t_xi = obj.glycan
    adduct = obj.adduct
    print(t_xi)
    results.append(_check("xi: end_label = 'Cer'", t_xi.end_label if t_xi.end_label else None, 'Cer'))
    results.append(_check("xi: adduct is None", adduct, None))
    results.append(_check("xi: root = Glc", t_xi.root.mono.base if t_xi.root else None, 'Glc'))
    results.append(_check("xi: root linkage = b?",
                          t_xi.root.bond.code if t_xi.root and t_xi.root.bond else None, 'b?'))
    neu_xi = _find_node(t_xi, 'Neu5Ac')
    results.append(_check("xi: Neu5Ac linkage = a3", neu_xi.bond.code if neu_xi else None, 'a3'))
    print()

    # ── TEST xii — GAG chain with inline and annotated sulfation ──
    print('═' * 70)
    print('TEST xii — heparan sulfate-style chain with -U / -D annotations')
    s_xii = ('GlcNS(a4)IdoA(a4)GlcNAc(a4)GlcA(b4)GlcNAc6S(a4)GlcA(b4)GlcN(a4 -U "±6S" -D "NS3S")IdoA(a4 -D "2S")GlcN(-U "6S" -D "NS")')
    obj = parse_glycan(s_xii)
    t_xii = obj.glycan
    adduct = obj.adduct
    print(t_xii)
    results.append(_check("xii: adduct is None", adduct, None))
    results.append(_check("xii: root = GlcN", t_xii.root.mono.base if t_xii.root else None, 'GlcN'))

    root_substs = [(s.text, s.position) for s in t_xii.root.mono.substituents] if t_xii.root else None
    results.append(_check("xii: root GlcN has U 6S and D NS",
                          root_substs, [('6S', 'U'), ('NS', 'D')]))

    idoa_2s = _find_node(t_xii, 'IdoA', '2S')
    results.append(_check("xii: IdoA -D '2S' found", idoa_2s is not None, True))
    results.append(_check("xii: IdoA 2S position = D",
                          next((s.position for s in idoa_2s.mono.substituents if s.text == '2S'), None)
                          if idoa_2s else None, 'D'))

    glcn_u = next((n for ant in t_xii.antennae for n in ant
                   if n.mono.base == 'GlcN'
                   and any(s.text == '±6S' and s.position == 'U' for s in n.mono.substituents)), None)
    results.append(_check("xii: internal GlcN has U '±6S'", glcn_u is not None, True))
    results.append(_check("xii: internal GlcN has D 'NS3S'",
                          any(s.text == 'NS3S' and s.position == 'D' for s in glcn_u.mono.substituents)
                          if glcn_u else None, True))

    glcnac6s = _find_node(t_xii, 'GlcNAc', '6S')
    results.append(_check("xii: inline GlcNAc6S found", glcnac6s is not None, True))
    print()

    print('═' * 70)
    passed = sum(results)
    total = len(results)
    print(f'TOTAL: {passed}/{total} passed')
