"""Clean, unified pseudosequence registry and extraction API for MHC binding grooves.

Provides one small set of categorical enums (:class:`Region`, :class:`Scope`,
:class:`PseudoseqBaseline`) and functions so downstream consumers (such as
pan-allele / pan-class binding predictors) can discover, inspect, and extract
any MHC groove representation by region and scope:

- **Five strictly nested groove regions** (``>= 12 aa`` separation between
  consecutive regions) available across three scopes (``Scope.PAN_CLASS``,
  ``Scope.CLASS_I``, ``Scope.CLASS_II``), where ``pan_class == class_i | class_ii``
  holds identically for every region:

  +------------------+-----------+----------+-----------+
  | Region           | ``class_i``|``class_ii``|``pan_class``|
  +==================+===========+==========+===========+
  | ``pocket``       | 34        | 34       | 46        |
  | ``groove_core``  | 69 (+35)  | 65 (+31) | 72 (+26)  |
  | ``binding_groove``| 84 (+15) | 77 (+12) | 87 (+15)  |
  | ``groove_surface``| 97 (+13) | 90 (+13) | 100 (+13) |
  | ``groove``       | 196 (+99) | 185 (+95)| 201 (+101)|
  +------------------+-----------+----------+-----------+

- **Four published baseline presets** (:class:`PseudoseqBaseline`) for
  apples-to-apples comparisons: ``netmhcpan`` (34, ``class_i``),
  ``netmhciipan`` (34, ``class_ii``), ``mhcflurry_37_groove`` (36, ``class_i``),
  and ``mhcflurry_39`` (39, ``class_i``).

Quick start::

    import mhcseqs
    from mhcseqs import Region, Scope, PseudoseqBaseline

    # Inspect what exists
    mhcseqs.list_pseudoseqs()
    ps = mhcseqs.get_pseudoseq(Region.BINDING_GROOVE)                         # 87 aa, pan_class
    ps = mhcseqs.get_pseudoseq(Region.BINDING_GROOVE, scope=Scope.CLASS_II)   # 77 aa, class_ii
    ps = mhcseqs.get_pseudoseq(PseudoseqBaseline.MHCFLURRY_39)                # 39 aa, class_i

    # Extract for one allele / Class II pair / alignment
    mhcseqs.pseudoseq("HLA-A*02:01", Region.BINDING_GROOVE)
    mhcseqs.pseudoseq("HLA-DRA*01:01/DRB1*04:01", Region.BINDING_GROOVE, scope=Scope.CLASS_II)

    # Fast deduplicated batch or single-pass DataFrame extraction
    mhcseqs.pseudoseqs(["HLA-A*02:01", "HLA-DRA*01:01/DRB1*04:01"], Region.GROOVE_CORE)
    mhcseqs.pseudoseqs_dataframe(scope=Scope.CLASS_II, species="Homo sapiens")
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import StrEnum
from functools import lru_cache
from pathlib import Path
from typing import TYPE_CHECKING, Any, Iterable, Mapping, Sequence

from .imgt import (
    G_ALPHA1_POSITIONS,
    G_ALPHA1_SIZE,
    G_ALPHA2_IMGT_TO_MATURE,
    G_ALPHA2_POSITIONS,
    G_ALPHA_MATURE_POSITIONS,
    G_ALPHA_POSITIONS,
    G_BETA_MATURE_POSITIONS,
    G_BETA_POSITIONS,
    IMGT_PAN_CLASS_GROOVE_SLOTS,
    IMGT_PAN_CLASS_HALF1_SLOTS,
    IMGT_PAN_CLASS_HALF2_SLOTS,
    IMGT_PAN_CLASS_NETMHCIIPAN_SLOTS,
    IMGT_PAN_CLASS_NETMHCPAN_SLOTS,
    IMGT_PAN_CLASS_POCKET_SLOTS,
    PAN_CLASS_HALF1_INSERTION_HOTSPOTS,
    PAN_CLASS_HALF2_INSERTION_HOTSPOTS,
    GrooveAlignment,
    align_domain_to_imgt,
    align_groove_to_imgt,
    structural_element,
)

if TYPE_CHECKING:
    from .catalog import AlleleCatalog


class Scope(StrEnum):
    """Coordinate-frame scope for MHC alignments and pseudosequences."""

    PAN_CLASS = "pan_class"
    CLASS_I = "class_i"
    CLASS_II = "class_ii"


class Region(StrEnum):
    """MHC structural region for alignment and pseudosequence extraction."""

    POCKET = "pocket"
    GROOVE_CORE = "groove_core"
    BINDING_GROOVE = "binding_groove"
    GROOVE_SURFACE = "groove_surface"
    GROOVE = "groove"
    ECTODOMAIN = "ectodomain"
    CHAIN = "chain"


class PseudoseqBaseline(StrEnum):
    """Published single-class literature pseudosequence baselines."""

    NETMHCPAN = "netmhcpan"
    NETMHCIIPAN = "netmhciipan"
    MHCFLURRY_37_GROOVE = "mhcflurry_37_groove"
    MHCFLURRY_39 = "mhcflurry_39"


#: Ordered nested groove regions from tightest pocket contacts to full peptide-presenting groove.
GROOVE_REGIONS: tuple[Region, ...] = (
    Region.POCKET,
    Region.GROOVE_CORE,
    Region.BINDING_GROOVE,
    Region.GROOVE_SURFACE,
    Region.GROOVE,
)

#: Supported alignment / pseudosequence coordinate scopes.
SCOPES: tuple[Scope, ...] = (
    Scope.PAN_CLASS,
    Scope.CLASS_I,
    Scope.CLASS_II,
)

#: Minimum length separation (in amino-acid columns) enforced between consecutive groove regions in every scope.
GROOVE_REGION_MIN_SEPARATION = 10

_PAN_SLOT_INDEX: dict[tuple[str, str], int] = {slot: idx for idx, slot in enumerate(IMGT_PAN_CLASS_GROOVE_SLOTS)}

# Published MHCflurry Class I groove subsets in pan-class IMGT coordinates.
_MHCFLURRY_37_GROOVE_PAN_SLOTS: tuple[tuple[str, str], ...] = tuple(
    slot for slot in IMGT_PAN_CLASS_GROOVE_SLOTS if slot in (set(IMGT_PAN_CLASS_NETMHCPAN_SLOTS) | {("HALF2", "1"), ("HALF2", "12")})
)
_MHCFLURRY_39_PAN_SLOTS: tuple[tuple[str, str], ...] = tuple(
    slot
    for slot in IMGT_PAN_CLASS_GROOVE_SLOTS
    if slot in (set(IMGT_PAN_CLASS_NETMHCPAN_SLOTS) | {("HALF1", "16"), ("HALF1", "19"), ("HALF1", "21"), ("HALF1", "47"), ("HALF2", "1")})
)

# Eight Class II P9/P1 floor and flanking network slots (mature DRB1 beta37, beta38,
# beta57, beta58, beta59, beta60, beta82, beta87).
_CLASS_II_P9_P1_NETWORK_SLOTS: frozenset[tuple[str, str]] = frozenset({("HALF2", pos) for pos in ("33", "34", "55", "56", "57", "58", "77", "82")})

# All 14 groove-facing vertebrate and MS-hitlist indel slots included starting at groove_core:
# A-strand bulge 7A-7C (DQalpha/I-Aalpha, fish DAA, tuatara, frog), W51 A-pocket hinge
# 51A-51E (bats Ptal MDL / Myotis MQQPW / Rhinolophus MEGPW, lizards, duck), 3_10-to-alpha1
# hinge 54A-54C (Tasmanian devil Saha-UA VKD, pig SLA-3*07 EGQ, teleost DAA/DDA/UBA, birds,
# sharks), helix kink 61B-61C (Class II beta, passerines, Xenopus Xela-UAA EV, fish), and
# canine DLA-88 L155 helix crest 65A (PDB 5F1I).
_VERTEBRATE_GROOVE_INDEL_SLOTS: frozenset[tuple[str, str]] = frozenset(
    {("HALF1", pos) for pos in ("7A", "7B", "7C", "51A", "51B", "51C", "51D", "51E", "54A", "54B", "54C")}
    | {("HALF2", pos) for pos in ("61B", "61C", "65A")}
)

# Remaining 15 upward-facing beta-sheet floor + inward helix wall / Class I A-cap / P1-rim slots.
_BINDING_GROOVE_EXTRA_SLOTS: frozenset[tuple[str, str]] = frozenset(
    {("HALF1", pos) for pos in ("5", "11", "22", "28", "35", "43", "54", "55", "57", "58", "60")}
    | {("HALF2", pos) for pos in ("35", "47", "54", "83")}
)

# Outward/upward-facing helix rim positions contacted by TCR CDR loops and NK KIR receptors.
_GROOVE_SURFACE_EXTRA_SLOTS: frozenset[tuple[str, str]] = frozenset(
    {("HALF1", pos) for pos in ("65", "71", "72", "79", "82", "83")} | {("HALF2", pos) for pos in ("60", "61", "62", "65", "68", "71", "79")}
)

# Class-specific allowed positions on the all-species peptide-presenting groove grid.
_CLASS_I_HALF1_POS: frozenset[str] = frozenset(G_ALPHA1_POSITIONS) | {"51A", "51B", "51C", "51D", "51E", "54A", "54B", "54C"}
_CLASS_I_HALF2_POS: frozenset[str] = frozenset(G_ALPHA2_POSITIONS) | {"13A", "13B", "13C", "61B", "61C", "65A"}
_CLASS_II_HALF1_POS: frozenset[str] = frozenset(G_ALPHA_POSITIONS) | {"7A", "7B", "7C", "16", "17", "18", "19", "54A", "54B", "54C"}
_CLASS_II_HALF2_POS: frozenset[str] = frozenset(G_BETA_POSITIONS) | {"13A", "13B", "13C", "61C"}

# Pan-class nested tier slot sets.
_PAN_POCKET_SET: frozenset[tuple[str, str]] = frozenset(IMGT_PAN_CLASS_POCKET_SLOTS)
_PAN_GROOVE_CORE_SET: frozenset[tuple[str, str]] = frozenset(
    _PAN_POCKET_SET
    | set(_MHCFLURRY_37_GROOVE_PAN_SLOTS)
    | set(_MHCFLURRY_39_PAN_SLOTS)
    | _CLASS_II_P9_P1_NETWORK_SLOTS
    | _VERTEBRATE_GROOVE_INDEL_SLOTS
)
_PAN_BINDING_GROOVE_SET: frozenset[tuple[str, str]] = _PAN_GROOVE_CORE_SET | _BINDING_GROOVE_EXTRA_SLOTS
_PAN_GROOVE_SURFACE_SET: frozenset[tuple[str, str]] = _PAN_BINDING_GROOVE_SET | _GROOVE_SURFACE_EXTRA_SLOTS
_PAN_GROOVE_SET: frozenset[tuple[str, str]] = frozenset(IMGT_PAN_CLASS_GROOVE_SLOTS)

_STRUCTURAL_TAG_GROUPS: tuple[tuple[str, frozenset[tuple[str, str]]], ...] = (
    ("conserved_disulfide", frozenset({("HALF2", "11"), ("HALF2", "74")})),
    ("conserved_n_glyc", frozenset({("HALF1", "86")})),
    ("class_i_a_cap", frozenset({("HALF1", "57"), ("HALF1", "58"), ("HALF1", "59"), ("HALF1", "60")})),
    ("class_i_f_cap", frozenset({("HALF1", "84"), ("HALF2", "55"), ("HALF2", "58"), ("HALF2", "59")})),
    (
        "class_ii_backbone_hbond",
        frozenset({("HALF1", "55"), ("HALF1", "70"), ("HALF1", "77"), ("HALF1", "84"), ("HALF2", "59"), ("HALF2", "76"), ("HALF2", "77")}),
    ),
    ("p9_floor_network", frozenset({("HALF2", pos) for pos in ("33", "34", "54", "55", "56", "57", "58")})),
    ("p1_rim_network", frozenset({("HALF1", "7A")} | {("HALF2", pos) for pos in ("77", "80", "81", "82", "83", "84", "85")})),
    ("kir_contact", frozenset({("HALF1", pos) for pos in ("76", "77", "79", "80", "82", "83")})),
    (
        "tcr_contact",
        frozenset(
            {("HALF1", pos) for pos in ("65", "66", "69", "72", "73", "76", "79")}
            | {("HALF2", pos) for pos in ("61A", "62", "63", "66", "67", "68", "70", "73", "76", "77", "80")}
        ),
    ),
    ("non_classical_ligand", frozenset({("HALF1", "34"), ("HALF1", "42"), ("HALF1", "43"), ("HALF1", "84"), ("HALF2", "55"), ("HALF2", "59")})),
)


@dataclass(frozen=True, slots=True)
class PseudoseqPosition:
    """Column metadata for one residue position in a :class:`Pseudoseq`.

    Attributes
    ----------
    index : int
        0-based column index within this pseudosequence (``0 .. len(ps) - 1``).
    pan_index : int
        0-based column index within the 201-slot pan-class groove frame.
    domain : str
        IMGT domain or pan-class half: ``"HALF1"``/``"HALF2"`` (``pan_class``),
        ``"G-ALPHA1"``/``"G-ALPHA2"`` (``class_i``), or
        ``"G-ALPHA"``/``"G-BETA"`` (``class_ii``).
    imgt_pos : str
        IMGT G-DOMAIN position label (e.g. ``"7"``, ``"55"``, ``"61B"``, ``"7A"``).
    structural_element : str
        Secondary-structure element (``"A-STRAND"``, ``"HELIX"``, etc.).
    class_i_mature_pos : int or None
        1-based residue position on canonical ``HLA-A*02:01`` (1..182), if present.
    class_ii_alpha_mature_pos : int or None
        1-based residue position on canonical ``HLA-DRA*01:01`` (1..82), if present.
    class_ii_beta_mature_pos : int or None
        1-based residue position on canonical ``HLA-DRB1*01:01`` (5..93), if present.
    tags : tuple of str
        Tier, baseline, and structural/functional role tags for this position.
    """

    index: int
    pan_index: int
    domain: str
    imgt_pos: str
    structural_element: str
    class_i_mature_pos: int | None
    class_ii_alpha_mature_pos: int | None
    class_ii_beta_mature_pos: int | None
    tags: tuple[str, ...] = ()

    @property
    def slot(self) -> tuple[str, str]:
        """Return the ``(domain, imgt_pos)`` coordinate tuple."""
        return (self.domain, self.imgt_pos)

    def to_dict(self) -> dict[str, Any]:
        """Serialize this position as a plain dictionary."""
        return {
            "index": self.index,
            "pan_index": self.pan_index,
            "domain": self.domain,
            "imgt_pos": self.imgt_pos,
            "structural_element": self.structural_element,
            "class_i_mature_pos": self.class_i_mature_pos,
            "class_ii_alpha_mature_pos": self.class_ii_alpha_mature_pos,
            "class_ii_beta_mature_pos": self.class_ii_beta_mature_pos,
            "tags": list(self.tags),
        }


@dataclass(frozen=True, slots=True)
class Pseudoseq:
    """Named MHC binding-groove pseudosequence definition.

    Attributes
    ----------
    id : str
        Unique canonical identifier accepted directly by :func:`get_pseudoseq`
        (e.g. ``"binding_groove"``, ``"class_ii:binding_groove"``, ``"mhcflurry_39"``).
    name : Region or PseudoseqBaseline
        Categorical region or baseline identifier (e.g. ``Region.BINDING_GROOVE``,
        ``PseudoseqBaseline.NETMHCPAN``).
    scope : Scope
        ``Scope.PAN_CLASS`` (accepts Class I and Class II), ``Scope.CLASS_I``
        (Class I only), or ``Scope.CLASS_II`` (Class II only).
    description : str
        Human-readable biological description.
    positions : tuple of PseudoseqPosition
        Ordered per-column metadata aligned 1:1 with extracted strings.
    is_baseline : bool
        False for the 3x5 nested groove regions; True for published baselines.
    """

    id: str
    name: Region | PseudoseqBaseline
    scope: Scope
    description: str
    positions: tuple[PseudoseqPosition, ...]
    is_baseline: bool = False

    def __len__(self) -> int:
        return len(self.positions)

    @property
    def region(self) -> Region | None:
        """Return the :class:`Region` for structural groove pseudosequences, or ``None`` for baselines."""
        return self.name if isinstance(self.name, Region) else None

    @property
    def slots(self) -> tuple[tuple[str, str], ...]:
        """Ordered ``(domain, imgt_pos)`` coordinates for every column."""
        return tuple((p.domain, p.imgt_pos) for p in self.positions)

    @property
    def pan_indices(self) -> tuple[int, ...]:
        """0-based indices into the 201-slot pan-class aligned groove string."""
        return tuple(p.pan_index for p in self.positions)

    def check_mhc_class(self, mhc_class: str | None) -> None:
        """Raise :class:`ValueError` if *mhc_class* is incompatible with :attr:`scope`."""
        if self.scope is Scope.PAN_CLASS or not mhc_class:
            return
        cls = str(mhc_class).strip().upper()
        if self.scope is Scope.CLASS_I and cls != "I":
            raise ValueError(
                f"Pseudoseq {self.id!r} has scope 'class_i' and cannot be extracted from a Class {cls} allele; use Scope.PAN_CLASS or Scope.CLASS_II."
            )
        if self.scope is Scope.CLASS_II and cls != "II":
            raise ValueError(
                f"Pseudoseq {self.id!r} has scope 'class_ii' and cannot be extracted from a Class {cls} allele; use Scope.PAN_CLASS or Scope.CLASS_I."
            )

    def slice_groove(self, pan_class_groove_seq: str, *, mhc_class: str | None = None) -> str:
        """Slice this pseudosequence directly from a 201-aa pan-class aligned groove string."""
        self.check_mhc_class(mhc_class)
        expected = len(IMGT_PAN_CLASS_GROOVE_SLOTS)
        if len(pan_class_groove_seq) != expected:
            raise ValueError(f"Expected a {expected}-char pan-class groove alignment string, got length {len(pan_class_groove_seq)}")
        return "".join(pan_class_groove_seq[i] for i in self.pan_indices)

    def extract(
        self,
        source: Any,
        groove2: str | None = None,
        *,
        mhc_class: str | None = None,
        missing: str = "X",
        deleted: str = "-",
    ) -> str:
        """Extract this pseudosequence from an alignment, record, or raw groove sequences.

        Parameters
        ----------
        source : GrooveAlignment, EctodomainAlignment, AlleleRecord, CatalogEntry, EctodomainRecord, Mapping, or str
            Pre-aligned object, domain record, or ``groove1`` amino-acid string.
        groove2 : str, optional
            Second groove domain string (``alpha2`` or ``beta1``) when *source* is ``groove1``.
        mhc_class : str, optional
            ``"I"``, ``"II"``, or ``"auto"`` when passing raw groove strings.
        missing : str, optional
            Character for unaligned/missing positions (default ``"X"``).
        deleted : str, optional
            Character for aligned deletions (default ``"-"``).

        Returns
        -------
        str
            Aligned pseudosequence string of length ``len(self)``.
        """
        aln = _coerce_groove_alignment(source, groove2, mhc_class=mhc_class, default_scope=self.scope)
        self.check_mhc_class(aln.resolved_mhc_class)
        if missing == "X" and deleted == "-":
            return self.slice_groove(aln.pan_class_fixed_seq, mhc_class=aln.resolved_mhc_class)
        pan_slots = tuple(IMGT_PAN_CLASS_GROOVE_SLOTS[i] for i in self.pan_indices)
        return aln.extract_imgt_slots(pan_slots, missing=missing, deleted=deleted)

    def to_dict(self) -> dict[str, Any]:
        """Serialize this pseudosequence specification to a plain dictionary."""
        return {
            "id": self.id,
            "name": str(self.name),
            "scope": str(self.scope),
            "length": len(self),
            "is_baseline": self.is_baseline,
            "description": self.description,
            "slots": [list(s) for s in self.slots],
            "pan_indices": list(self.pan_indices),
            "positions": [p.to_dict() for p in self.positions],
        }


def normalize_scope(scope: Scope | str) -> Scope:
    """Validate and coerce *scope* to a :class:`Scope` enum value."""
    if isinstance(scope, Scope):
        return scope
    raw = str(scope or "").strip().lower()
    try:
        return Scope(raw)
    except ValueError as exc:
        valid = ", ".join(str(s) for s in SCOPES)
        raise ValueError(f"Unknown scope {scope!r}; expected one of: {valid}") from exc


def normalize_region(region: Region | str) -> Region:
    """Validate and coerce *region* to a :class:`Region` enum value."""
    if isinstance(region, Region):
        return region
    raw = str(region or "").strip().lower()
    try:
        return Region(raw)
    except ValueError as exc:
        valid = ", ".join(str(r) for r in Region)
        raise ValueError(f"Unknown region {region!r}; expected one of: {valid}") from exc


def _coerce_groove_alignment(
    source: Any,
    groove2: str | None = None,
    *,
    mhc_class: str | None = None,
    default_scope: Scope = Scope.PAN_CLASS,
) -> GrooveAlignment:
    if isinstance(source, GrooveAlignment):
        if groove2 is not None:
            raise ValueError("Do not pass groove2 when extracting from an existing GrooveAlignment.")
        return source
    if hasattr(source, "groove") and isinstance(source.groove, GrooveAlignment):
        if groove2 is not None:
            raise ValueError("Do not pass groove2 when extracting from an existing EctodomainAlignment.")
        return source.groove
    inferred_class = mhc_class
    if inferred_class is None and isinstance(source, str):
        if default_scope is Scope.CLASS_I:
            inferred_class = "I"
        elif default_scope is Scope.CLASS_II:
            inferred_class = "II"
    return align_groove_to_imgt(source, groove2, mhc_class=inferred_class)


def _pan_slot_metadata_table() -> dict[tuple[str, str], tuple[str, int | None, int | None, int | None, tuple[str, ...]]]:
    c1_a1_to_mature = {str(i): i for i in range(1, G_ALPHA1_SIZE + 1)}
    c2_a_to_mature = dict(zip(G_ALPHA_POSITIONS, G_ALPHA_MATURE_POSITIONS))
    c2_b_to_mature = dict(zip(G_BETA_POSITIONS, G_BETA_MATURE_POSITIONS))

    nmp_set = frozenset(IMGT_PAN_CLASS_NETMHCPAN_SLOTS)
    nmiip_set = frozenset(IMGT_PAN_CLASS_NETMHCIIPAN_SLOTS)
    f37_set = frozenset(_MHCFLURRY_37_GROOVE_PAN_SLOTS)
    f39_set = frozenset(_MHCFLURRY_39_PAN_SLOTS)

    hotspot_slots: set[tuple[str, str]] = set()
    for table in PAN_CLASS_HALF1_INSERTION_HOTSPOTS.values():
        for hs in table:
            for s in hs.slots:
                hotspot_slots.add(("HALF1", s))
    for table in PAN_CLASS_HALF2_INSERTION_HOTSPOTS.values():
        for hs in table:
            for s in hs.slots:
                hotspot_slots.add(("HALF2", s))
    hotspot_slots.discard(("HALF1", "40"))
    hotspot_slots.discard(("HALF1", "41"))

    meta: dict[tuple[str, str], tuple[str, int | None, int | None, int | None, tuple[str, ...]]] = {}
    for half, pos in IMGT_PAN_CLASS_GROOVE_SLOTS:
        slot = (half, pos)
        c1_m = c1_a1_to_mature.get(pos) if half == "HALF1" else G_ALPHA2_IMGT_TO_MATURE.get(pos)
        c2_a = c2_a_to_mature.get(pos) if half == "HALF1" else None
        c2_b = c2_b_to_mature.get(pos) if half == "HALF2" else None
        tags: list[str] = []
        if slot in _PAN_POCKET_SET:
            tags.append("pocket")
        if slot in _PAN_GROOVE_CORE_SET:
            tags.append("groove_core")
        if slot in _PAN_BINDING_GROOVE_SET:
            tags.append("binding_groove")
        if slot in _PAN_GROOVE_SURFACE_SET:
            tags.append("groove_surface")
        if slot in nmp_set:
            tags.append("netmhcpan")
        if slot in nmiip_set:
            tags.append("netmhciipan")
        if slot in f37_set:
            tags.append("mhcflurry_37_groove")
        if slot in f39_set:
            tags.append("mhcflurry_39")
        for tag_name, tag_slots in _STRUCTURAL_TAG_GROUPS:
            if slot in tag_slots:
                tags.append(tag_name)
        if slot in hotspot_slots:
            tags.append("insertion_hotspot")
        meta[slot] = (structural_element(pos), c1_m, c2_a, c2_b, tuple(tags))
    return meta


def _domain_for_scope(half: str, scope: Scope) -> str:
    if scope is Scope.CLASS_I:
        return "G-ALPHA1" if half == "HALF1" else "G-ALPHA2"
    if scope is Scope.CLASS_II:
        return "G-ALPHA" if half == "HALF1" else "G-BETA"
    return half


def _build_pseudoseq(
    *,
    ps_id: str,
    name: Region | PseudoseqBaseline,
    scope: Scope,
    description: str,
    pan_slots: Sequence[tuple[str, str]],
    meta_table: Mapping[tuple[str, str], tuple[str, int | None, int | None, int | None, tuple[str, ...]]],
    is_baseline: bool = False,
) -> Pseudoseq:
    positions: list[PseudoseqPosition] = []
    for idx, (half, pos) in enumerate(pan_slots):
        elem, c1_m, c2_a, c2_b, tags = meta_table[(half, pos)]
        positions.append(
            PseudoseqPosition(
                index=idx,
                pan_index=_PAN_SLOT_INDEX[(half, pos)],
                domain=_domain_for_scope(half, scope),
                imgt_pos=pos,
                structural_element=elem,
                class_i_mature_pos=c1_m,
                class_ii_alpha_mature_pos=c2_a,
                class_ii_beta_mature_pos=c2_b,
                tags=tags,
            )
        )
    return Pseudoseq(
        id=ps_id,
        name=name,
        scope=scope,
        description=description,
        positions=tuple(positions),
        is_baseline=is_baseline,
    )


def _project_pan_set(pan_set: frozenset[tuple[str, str]], scope: Scope) -> tuple[tuple[str, str], ...]:
    if scope is Scope.PAN_CLASS:
        return tuple(s for s in IMGT_PAN_CLASS_GROOVE_SLOTS if s in pan_set)
    if scope is Scope.CLASS_I:
        return tuple(
            s
            for s in IMGT_PAN_CLASS_GROOVE_SLOTS
            if s in pan_set and ((s[0] == "HALF1" and s[1] in _CLASS_I_HALF1_POS) or (s[0] == "HALF2" and s[1] in _CLASS_I_HALF2_POS))
        )
    if scope is Scope.CLASS_II:
        return tuple(
            s
            for s in IMGT_PAN_CLASS_GROOVE_SLOTS
            if s in pan_set and ((s[0] == "HALF1" and s[1] in _CLASS_II_HALF1_POS) or (s[0] == "HALF2" and s[1] in _CLASS_II_HALF2_POS))
        )
    raise ValueError(f"Unknown scope {scope!r}")


@lru_cache(maxsize=1)
def _build_registry() -> tuple[tuple[Pseudoseq, ...], dict[str, Pseudoseq], dict[tuple[str, Scope], Pseudoseq]]:
    meta = _pan_slot_metadata_table()

    items: list[Pseudoseq] = [
        # Pan-class nested groove regions (default scope)
        _build_pseudoseq(
            ps_id="pocket",
            name=Region.POCKET,
            scope=Scope.PAN_CLASS,
            description="Exact 3D union of NetMHCpan-34 and NetMHCIIpan-34 pocket residues (46 aa).",
            pan_slots=_project_pan_set(_PAN_POCKET_SET, Scope.PAN_CLASS),
            meta_table=meta,
        ),
        _build_pseudoseq(
            ps_id="groove_core",
            name=Region.GROOVE_CORE,
            scope=Scope.PAN_CLASS,
            description=(
                "All-species pan-class superset of NetMHCpan, MHCflurry, NetMHCIIpan, "
                "Class II P9/P1 floor/flank, and all 14 groove indels 7A-7C/51A-51E/54A-54C/61B-61C/65A (72 aa)."
            ),
            pan_slots=_project_pan_set(_PAN_GROOVE_CORE_SET, Scope.PAN_CLASS),
            meta_table=meta,
        ),
        _build_pseudoseq(
            ps_id="binding_groove",
            name=Region.BINDING_GROOVE,
            scope=Scope.PAN_CLASS,
            description=(
                "Complete all-species peptide-contacting beta-floor, inner helix wall, "
                "A-cap, H-bond rim, and all 14 vertebrate/hitlist groove indels (87 aa)."
            ),
            pan_slots=_project_pan_set(_PAN_BINDING_GROOVE_SET, Scope.PAN_CLASS),
            meta_table=meta,
        ),
        _build_pseudoseq(
            ps_id="groove_surface",
            name=Region.GROOVE_SURFACE,
            scope=Scope.PAN_CLASS,
            description="Complete all-species peptide-binding groove plus outward/upward TCR and KIR-contacting helix surface (100 aa).",
            pan_slots=_project_pan_set(_PAN_GROOVE_SURFACE_SET, Scope.PAN_CLASS),
            meta_table=meta,
        ),
        _build_pseudoseq(
            ps_id="groove",
            name=Region.GROOVE,
            scope=Scope.PAN_CLASS,
            description="Full all-species peptide-presenting pan-class G-DOMAIN alignment (201 aa).",
            pan_slots=_project_pan_set(_PAN_GROOVE_SET, Scope.PAN_CLASS),
            meta_table=meta,
        ),
        # Class I nested groove regions
        _build_pseudoseq(
            ps_id="class_i:pocket",
            name=Region.POCKET,
            scope=Scope.CLASS_I,
            description="Class I NetMHCpan-4.1 34-aa pocket residues.",
            pan_slots=IMGT_PAN_CLASS_NETMHCPAN_SLOTS,
            meta_table=meta,
        ),
        _build_pseudoseq(
            ps_id="class_i:groove_core",
            name=Region.GROOVE_CORE,
            scope=Scope.CLASS_I,
            description="Class I all-species groove_core (NetMHCpan + MHCflurry + P9/P1 + indels 51A-51E/54A-54C/61B-61C/65A; 69 aa).",
            pan_slots=_project_pan_set(_PAN_GROOVE_CORE_SET, Scope.CLASS_I),
            meta_table=meta,
        ),
        _build_pseudoseq(
            ps_id="class_i:binding_groove",
            name=Region.BINDING_GROOVE,
            scope=Scope.CLASS_I,
            description="Class I all-species peptide-contacting floor, inner helix wall, and indels 51A-51E/54A-54C/61B-61C/65A (84 aa).",
            pan_slots=_project_pan_set(_PAN_BINDING_GROOVE_SET, Scope.CLASS_I),
            meta_table=meta,
        ),
        _build_pseudoseq(
            ps_id="class_i:groove_surface",
            name=Region.GROOVE_SURFACE,
            scope=Scope.CLASS_I,
            description="Class I binding_groove plus TCR/KIR-contacting helix surface (97 aa).",
            pan_slots=_project_pan_set(_PAN_GROOVE_SURFACE_SET, Scope.CLASS_I),
            meta_table=meta,
        ),
        _build_pseudoseq(
            ps_id="class_i:groove",
            name=Region.GROOVE,
            scope=Scope.CLASS_I,
            description="Full all-species peptide-presenting Class I G-DOMAIN alignment (196 aa).",
            pan_slots=_project_pan_set(_PAN_GROOVE_SET, Scope.CLASS_I),
            meta_table=meta,
        ),
        # Class II nested groove regions
        _build_pseudoseq(
            ps_id="class_ii:pocket",
            name=Region.POCKET,
            scope=Scope.CLASS_II,
            description="Class II NetMHCIIpan-4.0 34-aa pocket residues.",
            pan_slots=IMGT_PAN_CLASS_NETMHCIIPAN_SLOTS,
            meta_table=meta,
        ),
        _build_pseudoseq(
            ps_id="class_ii:groove_core",
            name=Region.GROOVE_CORE,
            scope=Scope.CLASS_II,
            description="Class II all-species groove_core (NetMHCIIpan + P9/P1 floor/flank + indels 7A-7C/54A-54C/61B-61C; 65 aa).",
            pan_slots=_project_pan_set(_PAN_GROOVE_CORE_SET, Scope.CLASS_II),
            meta_table=meta,
        ),
        _build_pseudoseq(
            ps_id="class_ii:binding_groove",
            name=Region.BINDING_GROOVE,
            scope=Scope.CLASS_II,
            description="Class II all-species peptide-contacting floor, inner helix wall, and indels 7A-7C/54A-54C/61B-61C (77 aa).",
            pan_slots=_project_pan_set(_PAN_BINDING_GROOVE_SET, Scope.CLASS_II),
            meta_table=meta,
        ),
        _build_pseudoseq(
            ps_id="class_ii:groove_surface",
            name=Region.GROOVE_SURFACE,
            scope=Scope.CLASS_II,
            description="Class II binding_groove plus TCR-contacting helix surface (90 aa).",
            pan_slots=_project_pan_set(_PAN_GROOVE_SURFACE_SET, Scope.CLASS_II),
            meta_table=meta,
        ),
        _build_pseudoseq(
            ps_id="class_ii:groove",
            name=Region.GROOVE,
            scope=Scope.CLASS_II,
            description="Full all-species peptide-presenting Class II G-DOMAIN alignment (185 aa).",
            pan_slots=_project_pan_set(_PAN_GROOVE_SET, Scope.CLASS_II),
            meta_table=meta,
        ),
        # Published single-class literature baselines
        _build_pseudoseq(
            ps_id="netmhcpan",
            name=PseudoseqBaseline.NETMHCPAN,
            scope=Scope.CLASS_I,
            description="Structural IMGT projection of NetMHCpan-4.1 positions. Use mhcseqs netmhc for predictor alignment.",
            pan_slots=IMGT_PAN_CLASS_NETMHCPAN_SLOTS,
            meta_table=meta,
            is_baseline=True,
        ),
        _build_pseudoseq(
            ps_id="netmhciipan",
            name=PseudoseqBaseline.NETMHCIIPAN,
            scope=Scope.CLASS_II,
            description="Structural IMGT projection of NetMHCIIpan-4.0 positions. Use mhcseqs netmhc for predictor alignment.",
            pan_slots=IMGT_PAN_CLASS_NETMHCIIPAN_SLOTS,
            meta_table=meta,
            is_baseline=True,
        ),
        _build_pseudoseq(
            ps_id="mhcflurry_37_groove",
            name=PseudoseqBaseline.MHCFLURRY_37_GROOVE,
            scope=Scope.CLASS_I,
            description="Groove 36-aa subset of MHCflurry 2.0 37-aa Class I pseudosequence (omits alpha3 pos 199).",
            pan_slots=_MHCFLURRY_37_GROOVE_PAN_SLOTS,
            meta_table=meta,
            is_baseline=True,
        ),
        _build_pseudoseq(
            ps_id="mhcflurry_39",
            name=PseudoseqBaseline.MHCFLURRY_39,
            scope=Scope.CLASS_I,
            description="Published MHCflurry 2.x 39-aa Class I groove pseudosequence (22 alpha1 + 17 alpha2).",
            pan_slots=_MHCFLURRY_39_PAN_SLOTS,
            meta_table=meta,
            is_baseline=True,
        ),
    ]

    by_id: dict[str, Pseudoseq] = {}
    by_name_scope: dict[tuple[str, Scope], Pseudoseq] = {}
    for ps in items:
        by_id[ps.id] = ps
        by_name_scope[(str(ps.name), ps.scope)] = ps
    return tuple(items), by_id, by_name_scope


def list_pseudoseqs(
    *,
    scope: Scope | str | None = None,
    include_baselines: bool = True,
) -> tuple[Pseudoseq, ...]:
    """Return available :class:`Pseudoseq` definitions.

    Parameters
    ----------
    scope : Scope or str, optional
        Filter to one :class:`Scope` (``Scope.PAN_CLASS``, ``Scope.CLASS_I``,
        ``Scope.CLASS_II``). Omit to return all scopes.
    include_baselines : bool, optional
        Whether to include published literature baselines (``netmhcpan``,
        ``netmhciipan``, ``mhcflurry_37_groove``, ``mhcflurry_39``). Default: True.

    Returns
    -------
    tuple of Pseudoseq
        Ordered pseudosequence specifications.
    """
    items, _, _ = _build_registry()
    scope_norm = normalize_scope(scope) if scope is not None else None
    out = [ps for ps in items if (scope_norm is None or ps.scope is scope_norm) and (include_baselines or not ps.is_baseline)]
    return tuple(out)


def get_pseudoseq(
    region: Region | PseudoseqBaseline | str | Pseudoseq,
    *,
    scope: Scope | str | None = None,
) -> Pseudoseq:
    """Resolve a :class:`Pseudoseq` definition by *region* (or baseline) and optional *scope*.

    Parameters
    ----------
    region : Region, PseudoseqBaseline, str, or Pseudoseq
        A groove :class:`Region` (``Region.POCKET``, ``Region.GROOVE_CORE``,
        ``Region.BINDING_GROOVE``, ``Region.GROOVE_SURFACE``, ``Region.GROOVE``),
        a scoped ID (``"class_i:binding_groove"``, ``"class_ii:binding_groove"``),
        a :class:`PseudoseqBaseline` (``netmhcpan``, ``netmhciipan``,
        ``mhcflurry_37_groove``, ``mhcflurry_39``), or an existing
        :class:`Pseudoseq`.
    scope : Scope or str, optional
        Scope override for groove regions (default ``Scope.PAN_CLASS``). For
        single-class baselines, omit or pass the matching class scope.

    Returns
    -------
    Pseudoseq
        The resolved pseudosequence specification.
    """
    _, by_id, by_name_scope = _build_registry()
    scope_norm = normalize_scope(scope) if scope is not None else None

    if isinstance(region, Pseudoseq):
        if scope_norm is not None and region.scope is not scope_norm:
            raise ValueError(f"Pseudoseq {region.id!r} has scope {str(region.scope)!r}, which conflicts with scope={str(scope_norm)!r}")
        return region

    raw = str(region or "").strip().lower()
    if not raw:
        raise ValueError("Empty pseudoseq region")

    if raw == str(Region.ECTODOMAIN):
        raise ValueError("Region 'ectodomain' is not a groove pseudosequence; use align_ectodomain() or align_catalog(region=Region.ECTODOMAIN).")
    if raw == str(Region.CHAIN):
        raise ValueError("Region 'chain' is per-chain alignment, not a groove pseudosequence; use align_catalog(region=Region.CHAIN).")

    if ":" in raw:
        scope_part, region_part = raw.split(":", 1)
        parsed_scope = normalize_scope(scope_part)
        if scope_norm is not None and scope_norm is not parsed_scope:
            raise ValueError(f"Scoped pseudoseq {region!r} conflicts with scope={str(scope_norm)!r}")
        region_key = region_part.strip().lower()
        hit = by_name_scope.get((region_key, parsed_scope))
        if hit is not None:
            return hit
        valid = ", ".join(p.id for p in list_pseudoseqs())
        raise ValueError(f"Unknown pseudoseq {region!r}. Valid IDs: {valid}")

    if scope_norm is not None:
        hit = by_name_scope.get((raw, scope_norm))
        if hit is not None:
            return hit
        if raw in by_id:
            other = by_id[raw]
            raise ValueError(
                f"Pseudoseq {raw!r} only supports scope={str(other.scope)!r} (got scope={str(scope_norm)!r}); "
                "use a groove Region ('pocket', 'groove_core', 'binding_groove', 'groove_surface', 'groove') for other scopes."
            )
    elif raw in by_id:
        return by_id[raw]

    valid = ", ".join(p.id for p in list_pseudoseqs())
    raise ValueError(f"Unknown pseudoseq {region!r}. Valid IDs: {valid}")


def pseudoseq(
    allele_or_source: Any,
    region: Region | PseudoseqBaseline | str | Pseudoseq = Region.BINDING_GROOVE,
    *,
    scope: Scope | str | None = None,
    beta: str | None = None,
    mutations: str | Sequence[object] = (),
    allow_default_dra: bool = True,
    missing: str = "X",
    deleted: str = "-",
    catalog: AlleleCatalog | None = None,
    search_dir: str | Path | None = None,
) -> str:
    """Extract a pseudosequence in the structural IMGT alignment.

    ``netmhcpan`` and ``netmhciipan`` select 34 structural positions.
    Use :func:`mhcseqs.netmhc_pseudoseq` to align the source protein(s)
    with the predictor convention, or :func:`mhcseqs.read_netmhc_table`
    for a stored named row. For HLA-DQA1*05:01/DQB1*02:01, columns 6–7
    are ``-R`` here, ``XR`` with ``deleted="X"``, and ``RX`` with
    ``netmhc_pseudoseq``. Changing the gap character never moves a residue.

    Parameters
    ----------
    allele_or_source : str, GrooveAlignment, EctodomainAlignment, AlleleRecord, CatalogEntry, or EctodomainRecord
        An allele or Class II pair query string (e.g. ``"HLA-A*02:01"``,
        ``"HLA-DRA*01:01/DRB1*04:01"``, ``"HLA-DRB1*04:01"``) resolved via the
        installed catalog, OR an already-loaded alignment/record object.
    region : Region, PseudoseqBaseline, str, or Pseudoseq, optional
        Groove region or baseline (default ``Region.BINDING_GROOVE``, 87 aa pan-class).
        See :func:`list_pseudoseqs`.
    scope : Scope or str, optional
        Optional :class:`Scope` override for groove regions.
    beta : str, optional
        Explicit Class II beta allele when *allele_or_source* is a Class II alpha allele string.
    mutations : str or sequence, optional
        Point mutations (e.g. ``["K66A"]``) applied before extraction when resolving by allele name.
    allow_default_dra : bool, optional
        Auto-pair monomorphic-alpha Class II beta alleles (e.g. ``HLA-DRB1*04:01``)
        with their canonical alpha chain (default True).
    missing : str, optional
        Character for unaligned/missing positions (default ``"X"``).
    deleted : str, optional
        Character for aligned deletions (default ``"-"``).
    catalog : AlleleCatalog, optional
        Preloaded catalog instance (avoids reloading when calling repeatedly).
    search_dir : str or Path, optional
        Directory searched first for ``mhc-full-seqs.csv`` when *catalog* is omitted.

    Returns
    -------
    str
        Aligned pseudosequence string of length ``len(get_pseudoseq(region, scope=scope))``.
    """
    spec = get_pseudoseq(region, scope=scope)

    if isinstance(allele_or_source, str):
        cat = catalog
        if cat is None:
            from .catalog import load_catalog

            cat = load_catalog(search_dir=search_dir)
        return cat.pseudoseq(
            allele_or_source,
            spec,
            beta=beta,
            mutations=mutations,
            allow_default_dra=allow_default_dra,
            missing=missing,
            deleted=deleted,
        )

    if beta is not None or mutations or catalog is not None or search_dir is not None:
        raise ValueError("pseudoseq() does not accept beta, mutations, catalog, or search_dir when passed an alignment or record object directly.")
    return spec.extract(allele_or_source, missing=missing, deleted=deleted)


def pseudoseqs(
    alleles: Iterable[str],
    region: Region | PseudoseqBaseline | str | Pseudoseq = Region.BINDING_GROOVE,
    *,
    scope: Scope | str | None = None,
    allow_default_dra: bool = True,
    missing: str = "X",
    deleted: str = "-",
    catalog: AlleleCatalog | None = None,
    search_dir: str | Path | None = None,
) -> dict[str, str]:
    """Extract aligned pseudosequences for a batch of allele queries with alignment deduplication.

    Parameters
    ----------
    alleles : iterable of str
        Allele or Class II pair queries (e.g. ``["HLA-A*02:01", "HLA-DRA*01:01/DRB1*04:01"]``).
    region : Region, PseudoseqBaseline, str, or Pseudoseq, optional
        Groove region or baseline (default ``Region.BINDING_GROOVE``).
    scope : Scope or str, optional
        Optional :class:`Scope` override for groove regions.
    allow_default_dra : bool, optional
        Auto-pair monomorphic-alpha Class II beta alleles with canonical alpha (default True).
    missing : str, optional
        Character for unaligned/missing positions (default ``"X"``).
    deleted : str, optional
        Character for aligned deletions (default ``"-"``).
    catalog : AlleleCatalog, optional
        Preloaded catalog instance.
    search_dir : str or Path, optional
        Directory searched first for ``mhc-full-seqs.csv`` when *catalog* is omitted.

    Returns
    -------
    dict of {str: str}
        Mapping from each input allele query to its aligned pseudosequence, preserving order.
    """
    spec = get_pseudoseq(region, scope=scope)
    cat = catalog
    if cat is None:
        from .catalog import load_catalog

        cat = load_catalog(search_dir=search_dir)
    return cat.pseudoseqs(
        alleles,
        spec,
        allow_default_dra=allow_default_dra,
        missing=missing,
        deleted=deleted,
    )


def resolve_pseudoseq_specs(
    regions: Sequence[Region | PseudoseqBaseline | str | Pseudoseq] | None = None,
    *,
    scope: Scope | str = Scope.PAN_CLASS,
    include_baselines: bool = True,
) -> tuple[tuple[str, Pseudoseq], ...]:
    """Resolve an ordered list of ``(column_name, Pseudoseq)`` specs for DataFrame export.

    When *regions* is ``None``, returns all 5 nested groove regions for *scope*
    (``pocket``, ``groove_core``, ``binding_groove``, ``groove_surface``,
    ``groove``) followed by applicable published baselines when
    *include_baselines* is True.
    """
    scope_norm = normalize_scope(scope)
    if regions is None:
        specs: list[Pseudoseq] = [get_pseudoseq(r, scope=scope_norm) for r in GROOVE_REGIONS]
        if include_baselines:
            if scope_norm in (Scope.PAN_CLASS, Scope.CLASS_I):
                specs.append(get_pseudoseq(PseudoseqBaseline.NETMHCPAN))
            if scope_norm in (Scope.PAN_CLASS, Scope.CLASS_II):
                specs.append(get_pseudoseq(PseudoseqBaseline.NETMHCIIPAN))
            if scope_norm in (Scope.PAN_CLASS, Scope.CLASS_I):
                specs.extend((get_pseudoseq(PseudoseqBaseline.MHCFLURRY_37_GROOVE), get_pseudoseq(PseudoseqBaseline.MHCFLURRY_39)))
    else:
        specs = []
        for item in regions:
            if isinstance(item, Pseudoseq):
                specs.append(item)
                continue
            token = str(item).strip()
            if ":" in token:
                specs.append(get_pseudoseq(token))
            else:
                try:
                    specs.append(get_pseudoseq(token, scope=scope_norm))
                except ValueError:
                    # Allow baseline names (e.g. "mhcflurry_39") alongside Scope.PAN_CLASS
                    specs.append(get_pseudoseq(token))

    name_counts: dict[str, int] = {}
    for spec in specs:
        k = str(spec.name)
        name_counts[k] = name_counts.get(k, 0) + 1

    seen_cols: set[str] = set()
    resolved: list[tuple[str, Pseudoseq]] = []
    for spec in specs:
        k = str(spec.name)
        col = k if name_counts[k] == 1 else spec.id
        if col in seen_cols:
            continue
        seen_cols.add(col)
        resolved.append((col, spec))
    return tuple(resolved)


def _slice_spec_from_pan_groove(
    spec: Pseudoseq,
    pan_groove: str,
    mhc_class: str,
    *,
    strict_scope: bool,
    missing: str = "X",
    deleted: str = "-",
) -> str:
    """Slice *spec* from a 201-aa pan-class groove string, returning ``""`` for opposite-class baselines."""
    cls = str(mhc_class or "").strip().upper()
    if (spec.scope is Scope.CLASS_I and cls != "I") or (spec.scope is Scope.CLASS_II and cls != "II"):
        if strict_scope:
            spec.check_mhc_class(cls)
        return ""
    seq = spec.slice_groove(pan_groove, mhc_class=cls)
    if missing != "X" or deleted != "-":
        seq = "".join(missing if ch == "X" else (deleted if ch == "-" else ch) for ch in seq)
    return seq


def pseudoseqs_dataframe(
    alleles: Iterable[str | tuple[str, str]] | None = None,
    *,
    regions: Sequence[Region | PseudoseqBaseline | str | Pseudoseq] | None = None,
    scope: Scope | str = Scope.PAN_CLASS,
    include_baselines: bool = True,
    mhc_class: str | None = None,
    species: str | None = None,
    species_category: str | None = None,
    source: str | None = None,
    gene: str | None = None,
    functional_only: bool = False,
    complete_only: bool = False,
    class_ii_pairs: Sequence[str | tuple[str, str]] = (),
    allow_default_dra: bool = True,
    missing: str = "X",
    deleted: str = "-",
    catalog: AlleleCatalog | None = None,
    search_dir: str | Path | None = None,
):
    """Build a :class:`pandas.DataFrame` of pseudosequences with allele metadata and ``aliases``.

    Aligns each unique groove domain once and slices every requested
    pseudosequence column in a single pass—no repeated ``pseudoseq()`` calls
    required.

    Parameters
    ----------
    alleles : iterable of str or (str, str), optional
        Specific allele names, Class II pairs (``"HLA-DQA1*05:01/DQB1*02:01"``
        or ``("HLA-DQA1*05:01", "HLA-DQB1*02:01")``), or inline mutants
        (``"HLA-B*08:01 E76C"``) to query. When ``None`` (default), exports the
        full (optionally filtered) installed catalog.
    regions : sequence of Region, PseudoseqBaseline, str, or Pseudoseq, optional
        Specific pseudosequence columns to include (e.g.
        ``[Region.POCKET, Region.BINDING_GROOVE, PseudoseqBaseline.MHCFLURRY_39]``).
        Defaults to all 5 nested groove regions for *scope* plus applicable
        published baselines when *include_baselines* is True.
    scope : Scope or str, optional
        Coordinate :class:`Scope` for default groove regions (default ``Scope.PAN_CLASS``).
    include_baselines : bool, optional
        When *regions* is ``None``, include applicable published baseline columns
        (``netmhcpan``, ``netmhciipan``, ``mhcflurry_37_groove``,
        ``mhcflurry_39``). Opposite-class cells in pan-class tables are ``""``.
    mhc_class, species, species_category, source, gene : str, optional
        Catalog filters used when ``alleles is None``.
    functional_only, complete_only : bool, optional
        Catalog quality filters used when ``alleles is None``.
    class_ii_pairs : sequence of str or (str, str), optional
        Additional explicit Class II heterodimers (e.g. DQ/DP pairs) appended
        when ``alleles is None``.
    allow_default_dra : bool, optional
        Auto-pair monomorphic-alpha Class II beta chains (DRB->DRA, BLB->BLA)
        when resolving explicit *alleles* (default True).
    missing, deleted : str, optional
        Placeholder characters for unaligned/missing (``"X"``) and structural
        gap (``"-"``) positions.
    catalog : AlleleCatalog, optional
        Preloaded catalog instance.
    search_dir : str or Path, optional
        Directory searched first for ``mhc-full-seqs.csv`` when *catalog* is omitted.

    Returns
    -------
    pandas.DataFrame
        DataFrame containing ``query`` (when *alleles* is passed), ``allele``,
        ``representative_allele``, ``gene``, ``mhc_class``, ``species``,
        ``species_category``, ``species_prefix``, ``source``, ``source_id``,
        ``is_functional``, ``groove_status``, ``aliases``, and one column per
        requested pseudosequence.
    """
    import pandas as pd

    scope_norm = normalize_scope(scope)
    col_specs = resolve_pseudoseq_specs(regions, scope=scope_norm, include_baselines=include_baselines)
    meta_cols = [
        "allele",
        "representative_allele",
        "gene",
        "mhc_class",
        "species",
        "species_category",
        "species_prefix",
        "source",
        "source_id",
        "is_functional",
        "groove_status",
        "aliases",
    ]
    spec_cols = [col for col, _ in col_specs]

    cat = catalog
    if cat is None:
        from .catalog import load_catalog

        cat = load_catalog(search_dir=search_dir)

    if alleles is None:
        effective_mhc_class = mhc_class
        if scope_norm is Scope.CLASS_I:
            if mhc_class is not None and mhc_class.strip().upper() != "I":
                raise ValueError(f"scope='class_i' conflicts with mhc_class={mhc_class!r}.")
            if class_ii_pairs:
                raise ValueError("scope='class_i' cannot be combined with explicit class_ii_pairs.")
            effective_mhc_class = "I"
        elif scope_norm is Scope.CLASS_II:
            if mhc_class is not None and mhc_class.strip().upper() != "II":
                raise ValueError(f"scope='class_ii' conflicts with mhc_class={mhc_class!r}.")
            effective_mhc_class = "II"

        rows: list[dict[str, Any]] = []
        for base_row in cat.iter_aligned(
            region=Region.GROOVE,
            scope=Scope.PAN_CLASS,
            mhc_class=effective_mhc_class,
            species=species,
            species_category=species_category,
            source=source,
            gene=gene,
            functional_only=functional_only,
            complete_only=complete_only,
            class_ii_pairs=class_ii_pairs,
        ):
            pan_groove = base_row["groove_aligned"]
            cls = base_row["mhc_class"]
            row: dict[str, Any] = {k: base_row[k] for k in meta_cols}
            for col, spec in col_specs:
                row[col] = _slice_spec_from_pan_groove(
                    spec,
                    pan_groove,
                    cls,
                    strict_scope=False,
                    missing=missing,
                    deleted=deleted,
                )
            rows.append(row)
        return pd.DataFrame(rows, columns=[*meta_cols, *spec_cols])

    if any(
        val is not None and val is not False and val != ()
        for val in (mhc_class, species, species_category, source, gene, functional_only, complete_only, class_ii_pairs)
    ):
        raise ValueError("Catalog filter parameters cannot be combined with an explicit alleles list.")

    domain_cache: dict[tuple[str, str], str] = {}
    seen_queries: set[str] = set()
    rows = []
    use_fast_slice = missing == "X" and deleted == "-"
    strict_single_scope = scope_norm in (Scope.CLASS_I, Scope.CLASS_II)

    for raw_item in alleles:
        if isinstance(raw_item, tuple):
            alpha_q, beta_q = raw_item
            query_label = f"{alpha_q}/{beta_q}"
            if query_label in seen_queries:
                continue
            seen_queries.add(query_label)
            primary, beta_entry, cls, mono = cat.resolve_groove_entries(
                alpha_q,
                beta_q,
                allow_default_dra=allow_default_dra,
            )
        else:
            query_label = str(raw_item)
            if query_label in seen_queries:
                continue
            seen_queries.add(query_label)
            primary, beta_entry, cls, mono = cat.resolve_groove_entries(
                query_label,
                allow_default_dra=allow_default_dra,
            )

        if strict_single_scope:
            if scope_norm is Scope.CLASS_I and cls != "I":
                raise ValueError(f"Allele {query_label!r} is MHC Class {cls}, incompatible with scope='class_i'.")
            if scope_norm is Scope.CLASS_II and cls != "II":
                raise ValueError(f"Allele {query_label!r} is MHC Class {cls}, incompatible with scope='class_ii'.")

        g1 = primary.groove1
        g2 = beta_entry.groove2 if beta_entry is not None else primary.groove2
        meta = cat.build_entry_metadata(primary, beta_entry, monomorphic_alpha=mono)
        row = {"query": query_label, **meta}

        if use_fast_slice:
            pan_groove = extract_pan_groove_from_domains(g1, g2, cls, domain_cache)
            for col, spec in col_specs:
                row[col] = _slice_spec_from_pan_groove(
                    spec,
                    pan_groove,
                    cls,
                    strict_scope=False,
                    missing=missing,
                    deleted=deleted,
                )
        else:
            aln = align_groove_to_imgt(g1, g2, mhc_class=cls)
            for col, spec in col_specs:
                if (spec.scope is Scope.CLASS_I and cls != "I") or (spec.scope is Scope.CLASS_II and cls != "II"):
                    row[col] = ""
                else:
                    row[col] = spec.extract(aln, missing=missing, deleted=deleted)
        rows.append(row)

    return pd.DataFrame(rows, columns=["query", *meta_cols, *spec_cols])


def extract_pan_groove_from_domains(
    groove1: str,
    groove2: str,
    mhc_class: str,
    cache: dict[tuple[str, str], str],
) -> str:
    """Align *(groove1, groove2)* onto the 201-slot pan-class groove using a shared domain cache."""
    cls = str(mhc_class or "").strip().upper()
    d1, d2 = ("G-ALPHA1", "G-ALPHA2") if cls == "I" else ("G-ALPHA", "G-BETA")

    if groove1:
        k1 = (d1, groove1)
        g1 = cache.get(k1)
        if g1 is None:
            g1 = align_domain_to_imgt(groove1, domain=d1).pan_class_fixed_seq
            cache[k1] = g1
    else:
        g1 = "X" * len(IMGT_PAN_CLASS_HALF1_SLOTS)

    if groove2:
        k2 = (d2, groove2)
        g2 = cache.get(k2)
        if g2 is None:
            g2 = align_domain_to_imgt(groove2, domain=d2).pan_class_fixed_seq
            cache[k2] = g2
    else:
        g2 = "X" * len(IMGT_PAN_CLASS_HALF2_SLOTS)

    return g1 + g2


def validate_pseudoseqs() -> None:
    """Validate internal consistency of the pseudosequence registry.

    Enforces:
      - Unique IDs round-tripping through :func:`get_pseudoseq`.
      - Exact 1:1 index alignment with ``IMGT_PAN_CLASS_GROOVE_SLOTS``.
      - Strict nesting and ``>= 10 aa`` separation across all 5 groove regions in all 3 scopes.
      - Exact ``pan_class == class_i | class_ii`` union identity for every groove region.
      - Published baselines strictly contained in ``groove_core``.
    """
    items, _, _ = _build_registry()
    seen_ids: set[str] = set()
    for ps in items:
        if ps.id in seen_ids:
            raise ValueError(f"Duplicate pseudoseq ID {ps.id!r}")
        seen_ids.add(ps.id)
        if get_pseudoseq(ps.id) != ps:
            raise ValueError(f"Pseudoseq {ps.id!r} failed round-trip lookup")
        for i, pos in enumerate(ps.positions):
            if pos.index != i:
                raise ValueError(f"{ps.id}: position index mismatch {pos.index} != {i}")
            pan_slot = IMGT_PAN_CLASS_GROOVE_SLOTS[pos.pan_index]
            expected_dom = _domain_for_scope(pan_slot[0], ps.scope)
            if (pos.domain, pos.imgt_pos) != (expected_dom, pan_slot[1]):
                raise ValueError(f"{ps.id}: slot {(pos.domain, pos.imgt_pos)} != {(expected_dom, pan_slot[1])}")

    for scope in SCOPES:
        region_specs = [get_pseudoseq(r, scope=scope) for r in GROOVE_REGIONS]
        for prev, curr in zip(region_specs, region_specs[1:]):
            prev_pan = set(prev.pan_indices)
            curr_pan = set(curr.pan_indices)
            if not (prev_pan < curr_pan):
                raise ValueError(f"Non-nested regions in scope {str(scope)!r}: {str(prev.name)!r} not < {str(curr.name)!r}")
            if len(curr) - len(prev) < GROOVE_REGION_MIN_SEPARATION:
                raise ValueError(
                    f"Regions {str(prev.name)!r} ({len(prev)}) and {str(curr.name)!r} ({len(curr)}) in scope {str(scope)!r} "
                    f"differ by < {GROOVE_REGION_MIN_SEPARATION} aa"
                )

    for region in GROOVE_REGIONS:
        pan_idx = set(get_pseudoseq(region, scope=Scope.PAN_CLASS).pan_indices)
        c1_idx = set(get_pseudoseq(region, scope=Scope.CLASS_I).pan_indices)
        c2_idx = set(get_pseudoseq(region, scope=Scope.CLASS_II).pan_indices)
        if pan_idx != (c1_idx | c2_idx):
            raise ValueError(f"Region {str(region)!r} breaks pan_class == class_i | class_ii identity")

    pan_gc = set(get_pseudoseq(Region.GROOVE_CORE).pan_indices)
    for baseline in PseudoseqBaseline:
        base_idx = set(get_pseudoseq(baseline).pan_indices)
        if not (base_idx < pan_gc):
            raise ValueError(f"Baseline {str(baseline)!r} is not strictly contained in pan-class groove_core")


validate_pseudoseqs()
