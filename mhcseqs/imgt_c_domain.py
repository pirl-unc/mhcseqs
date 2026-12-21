"""IMGT C-LIKE-DOMAIN unique numbering and pan-class alignment for MHC stalk domains.

Aligns all four immunoglobulin C1-set domains of jawed-vertebrate MHC ectodomains
onto a single 100-slot 3D-homologous IMGT C-LIKE-DOMAIN coordinate frame
(Lefranc et al., *Dev Comp Immunol* 2005;29:185-203, PMID 15572068):

- ``B2M`` (MHC Class I light chain beta-2-microglobulin)
- ``C-ALPHA2`` (MHC Class II alpha-chain Ig domain)
- ``C-ALPHA3`` (MHC Class I heavy-chain alpha-3 Ig domain)
- ``C-BETA2`` (MHC Class II beta-chain Ig domain)

Verified via 4-way 3D Kabsch C-alpha superposition of PDB ``1HHK``
(HLA-A*02:01 alpha-3 and human B2M) against ``1DLH`` (HLA-DRA*01:01 alpha-2 and
HLA-DRB1*01:01 beta-2), ``1JK8``, and ``3LQZ`` (1.38-1.57 A core C-alpha RMSD),
plus co-crystal coreceptor contact analysis on ``1AKJ`` (CD8) and ``3T0E`` (CD4).

Pan-class structural pairing
----------------------------
Across MHC Class I and Class II, the two stalk C1-set domains pair by structural
and coreceptor-docking homology rather than chain order:

- ``B2M_ALPHA2``: aligns MHC Class I ``B2M`` with MHC Class II ``C-ALPHA2``
  (100 IMGT C-DOMAIN slots).
- ``ALPHA3_BETA2``: aligns MHC Class I ``C-ALPHA3`` with MHC Class II ``C-BETA2``
  (100 IMGT C-DOMAIN slots), directly aligning the shared CD8/CD4 coreceptor
  docking patch on the CD-strand (``45.1-45.6``), D-strand (``77-83``), and
  E-strand (``87-95``).

Combining the 201-slot all-species peptide-presenting pan-class groove frame (:data:`~mhcseqs.imgt.IMGT_PAN_CLASS_GROOVE_SLOTS`)
with the 200-slot pan-class stalk frame (:data:`IMGT_PAN_CLASS_STALK_SLOTS`) yields a
unified 401-slot 4-domain MHC ectodomain frame (:data:`IMGT_PAN_CLASS_ECTODOMAIN_SLOTS`).
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import Any, Mapping, Optional, Sequence

from .ectodomain import EctodomainRecord
from .imgt import (
    FIXED_FRAME_ALPHABET,
    IMGT_PAN_CLASS_GROOVE_SLOTS,
    AlignedResidue,
    GrooveAlignment,
    _profile_gotoh,
    _semiglobal_gotoh,
    align_groove_to_imgt,
)

IMGT_C_DOMAIN_PROFILE_PATH = Path(__file__).resolve().parent / "imgt_c_domain_profile.json"

#: Official IMGT C-LIKE-DOMAIN structural element ranges (Lefranc et al. 2005).
C_DOMAIN_STRUCTURAL_ELEMENTS: dict[str, tuple[str, ...]] = {
    "A-STRAND": ("1.2", "1.1") + tuple(str(i) for i in range(1, 16)),
    "AB-TURN": ("15.1", "15.2", "15.3"),
    "B-STRAND": tuple(str(i) for i in range(16, 27)),
    "BC-LOOP": ("27", "28", "29", "30", "31", "32", "33", "34", "35", "36", "37", "38"),
    "C-STRAND": tuple(str(i) for i in range(39, 46)),
    "CD-STRAND": ("45.1", "45.2", "45.3", "45.4", "45.5", "45.6", "45.7"),
    "D-STRAND": tuple(str(i) for i in range(77, 85)),
    "DE-TURN": ("84.1", "84.2", "84.3", "85.3", "85.2", "85.1"),
    "E-STRAND": tuple(str(i) for i in range(85, 97)),
    "EF-TURN": ("96.1", "96.2"),
    "F-STRAND": tuple(str(i) for i in range(97, 105)),
    "FG-LOOP": tuple(str(i) for i in range(105, 118)),
    "G-STRAND": tuple(str(i) for i in range(118, 129)),
}

_POS_TO_ELEMENT: dict[str, str] = {pos: elem for elem, positions in C_DOMAIN_STRUCTURAL_ELEMENTS.items() for pos in positions}

#: Conserved Ig-fold disulfide bridge Cys positions in IMGT C-DOMAIN numbering.
C_DOMAIN_CONSERVED_CYS_POSITIONS: tuple[str, str] = ("23", "104")

#: Key structural landmarks conserved across MHC C1-set stalk domains.
C_DOMAIN_LANDMARK_POSITIONS: dict[str, str] = {
    "1st-CYS": "23",
    "CONSERVED-TRP": "41",
    "CD-GLY": "45",
    "DE-ASP": "85.2",
    "E-PHE": "86",
    "F-TYR": "102",
    "2nd-CYS": "104",
    "FG-VAL": "106",
    "FG-HIS": "108",
    "G-PRO": "118",
    "G-TRP": "123",
}

#: Unified 100-slot IMGT C-LIKE-DOMAIN coordinate frame (zero dead columns across
#: C-ALPHA3, B2M, C-ALPHA2, and C-BETA2).
IMGT_C_DOMAIN_SLOTS: tuple[str, ...] = (
    ("1.2", "1.1")
    + tuple(str(i) for i in range(1, 31))
    + tuple(str(i) for i in range(35, 46))
    + ("45.1", "45.2", "45.3", "45.4", "45.5", "45.6")
    + tuple(str(i) for i in range(77, 85))
    + ("84.1", "84.2", "85.2", "85.1")
    + tuple(str(i) for i in range(85, 110))
    + tuple(str(i) for i in range(114, 128))
)

#: Pan-class stalk slots aligning B2M (Class I) with C-ALPHA2 (Class II), 100 slots.
IMGT_PAN_CLASS_B2M_ALPHA2_SLOTS: tuple[tuple[str, str], ...] = tuple(("B2M_ALPHA2", pos) for pos in IMGT_C_DOMAIN_SLOTS)

#: Pan-class stalk slots aligning C-ALPHA3 (Class I) with C-BETA2 (Class II), 100 slots.
IMGT_PAN_CLASS_ALPHA3_BETA2_SLOTS: tuple[tuple[str, str], ...] = tuple(("ALPHA3_BETA2", pos) for pos in IMGT_C_DOMAIN_SLOTS)

#: Unified 200-slot pan-class stalk frame: 100 ``B2M_ALPHA2`` + 100 ``ALPHA3_BETA2``.
IMGT_PAN_CLASS_STALK_SLOTS: tuple[tuple[str, str], ...] = IMGT_PAN_CLASS_B2M_ALPHA2_SLOTS + IMGT_PAN_CLASS_ALPHA3_BETA2_SLOTS

#: Unified 401-slot 4-domain pan-class MHC ectodomain frame:
#: 201 groove (``HALF1`` + ``HALF2``) + 200 stalk (``B2M_ALPHA2`` + ``ALPHA3_BETA2``).
IMGT_PAN_CLASS_ECTODOMAIN_SLOTS: tuple[tuple[str, str], ...] = IMGT_PAN_CLASS_GROOVE_SLOTS + IMGT_PAN_CLASS_STALK_SLOTS

#: Atomic contact positions (<4.5 A) between HLA-A*02:01 alpha-3 and CD8aa (PDB 1AKJ).
IMGT_C_DOMAIN_CD8_ALPHA3_SLOTS: tuple[str, ...] = (
    "18",
    "39",
    "45.1",
    "45.4",
    "45.5",
    "45.6",
    "77",
    "78",
    "79",
    "80",
    "81",
    "82",
    "88",
    "93",
    "95",
    "107",
)

#: Atomic contact positions (<4.5 A) between HLA-DR4 beta-2 and CD4 (PDB 3T0E).
IMGT_C_DOMAIN_CD4_BETA2_SLOTS: tuple[str, ...] = (
    "8",
    "10",
    "22",
    "77",
    "78",
    "79",
    "80",
    "83",
    "87",
    "89",
    "91",
    "93",
)

#: Atomic contact positions (<4.5 A) between human B2M and CD8aa (PDB 1AKJ).
IMGT_C_DOMAIN_CD8_B2M_SLOTS: tuple[str, ...] = ("84.2", "85.2", "85.1")

#: Atomic contact positions (<4.5 A) between HLA-DR alpha-2 and CD4 (PDB 3T0E).
IMGT_C_DOMAIN_CD4_ALPHA2_SLOTS: tuple[str, ...] = ("3", "4", "6", "7", "8", "24", "121")

_SLOT_ORDER = {pos: i for i, pos in enumerate(IMGT_C_DOMAIN_SLOTS)}

#: Pan-class union of CD8 and CD4 coreceptor contact positions across both stalk halves.
IMGT_PAN_CLASS_CORECEPTOR_SLOTS: tuple[tuple[str, str], ...] = tuple(
    ("B2M_ALPHA2", pos) for pos in sorted(set(IMGT_C_DOMAIN_CD8_B2M_SLOTS) | set(IMGT_C_DOMAIN_CD4_ALPHA2_SLOTS), key=_SLOT_ORDER.__getitem__)
) + tuple(
    ("ALPHA3_BETA2", pos) for pos in sorted(set(IMGT_C_DOMAIN_CD8_ALPHA3_SLOTS) | set(IMGT_C_DOMAIN_CD4_BETA2_SLOTS), key=_SLOT_ORDER.__getitem__)
)

#: Canonical reference sequences verified via 3D Kabsch superposition (1HHK / 1DLH).
HLA_A0201_C_ALPHA3 = "DAPKTHMTHHAVSDHEATLRCWALSFYPAEITLTWQRDGEDQTQDTELVETRPAGDGTFQKWAAVVVPSGQEQRYTCHVQHEGLPKPLTLRWEPSS"
HUMAN_B2M_C_DOMAIN = "IQRTPKIQVYSRHPAENGKSNFLNCYVSGFHPSDIEVDLLKNGERIEKVEHSDLSFSKDWSFYLLYYTEFTPTEKDEYACRVNHVTLSQPKIVKWDRDM"
HLA_DRA0101_C_ALPHA2 = "NVPPEVTVLTNSPVELREPNVLICFIDKFTPPVVNVTWLRNGKPVTTGVSETVFLPREDHLFRKFHYLPFLPSTEDVYDCRVEHWGLDEPLLKHWEFDA"
HLA_DRB1_0101_C_BETA2 = "RVEPKVTVYPSKTQPLQHHNLLVCSVSGFYPGSIEVRWFRNGQEEKAGVVSTGLIQNGDWTFQTLVMLETVPRSGEVYTCQVEHPSVTSPLTVEWRARS"

C_DOMAIN_REFERENCES: dict[str, str] = {
    "C-ALPHA3": HLA_A0201_C_ALPHA3,
    "B2M": HUMAN_B2M_C_DOMAIN,
    "C-ALPHA2": HLA_DRA0101_C_ALPHA2,
    "C-BETA2": HLA_DRB1_0101_C_BETA2,
}

C_DOMAIN_POSITIONS: dict[str, tuple[str, ...]] = {
    "C-ALPHA3": tuple(p for p in IMGT_C_DOMAIN_SLOTS if p not in ("1.2", "1.1", "15", "16")),
    "B2M": tuple(p for p in IMGT_C_DOMAIN_SLOTS if p not in ("45.5",)),
    "C-ALPHA2": tuple(p for p in IMGT_C_DOMAIN_SLOTS if p not in ("1.2",)),
    "C-BETA2": tuple(p for p in IMGT_C_DOMAIN_SLOTS if p not in ("1.2",)),
}

C_DOMAIN_PAN_CLASS_ROLE: dict[str, str] = {
    "B2M": "B2M_ALPHA2",
    "C-ALPHA2": "B2M_ALPHA2",
    "C-ALPHA3": "ALPHA3_BETA2",
    "C-BETA2": "ALPHA3_BETA2",
}

C_DOMAIN_CYS_ANCHOR_BONUS = 8.0


def c_domain_structural_element(imgt_pos: str) -> str:
    """Return the IMGT C-LIKE-DOMAIN structural element for *imgt_pos*.

    Parameters
    ----------
    imgt_pos : str
        IMGT C-DOMAIN position label (e.g. ``"23"``, ``"41"``, ``"45.5"``, ``"104"``, ``"118"``).

    Returns
    -------
    str
        Structural element name such as ``"B-STRAND"``, ``"CD-STRAND"``, or ``"F-STRAND"``.
    """
    pos = str(imgt_pos).strip()
    if pos in _POS_TO_ELEMENT:
        return _POS_TO_ELEMENT[pos]
    if "." in pos:
        parent = pos.rsplit(".", 1)[0]
        if parent in _POS_TO_ELEMENT:
            return _POS_TO_ELEMENT[parent]
    base = pos.split(".", 1)[0].rstrip("ABCDEFGHIJKLMNOPQRSTUVWXYZ")
    if base in _POS_TO_ELEMENT:
        return _POS_TO_ELEMENT[base]
    return "unknown"


def normalize_c_domain_name(domain: str) -> str:
    """Normalize a C1-set MHC stalk domain token to canonical IMGT name.

    Returns one of ``"C-ALPHA3"``, ``"B2M"``, ``"C-ALPHA2"``, or ``"C-BETA2"``.
    """
    token = str(domain or "").strip().upper().replace("_", "-")
    if token in ("C-ALPHA3", "ALPHA3", "A3", "C1-ALPHA3", "I-ALPHA3", "CLASS-I-ALPHA3", "C-LIKE"):
        return "C-ALPHA3"
    if token in ("B2M", "BETA2M", "B2-MICROGLOBULIN", "BETA2-MICROGLOBULIN", "I-B2M"):
        return "B2M"
    if token in ("C-ALPHA2", "C1-ALPHA2", "II-ALPHA2", "CLASS-II-ALPHA2", "ALPHA2", "A2", "C2A"):
        return "C-ALPHA2"
    if token in ("C-BETA2", "C1-BETA2", "II-BETA2", "CLASS-II-BETA2", "BETA2", "B2", "C2B"):
        return "C-BETA2"
    raise ValueError(f"Unsupported IMGT C-DOMAIN name: {domain!r} (expected 'C-ALPHA3', 'B2M', 'C-ALPHA2', or 'C-BETA2')")


@lru_cache(maxsize=1)
def load_c_domain_profile() -> dict[str, Any]:
    """Load the shipped multi-clade IMGT C-DOMAIN structural profile JSON."""
    if not IMGT_C_DOMAIN_PROFILE_PATH.exists():
        return {}
    raw = json.loads(IMGT_C_DOMAIN_PROFILE_PATH.read_text(encoding="utf-8"))
    alphabet = str(raw["alphabet"])
    domains_out: dict[str, dict[str, Any]] = {}
    for dom_name, dom_data in raw.get("domains", {}).items():
        pssm_dicts = [{aa: float(row[i]) for i, aa in enumerate(alphabet)} for row in dom_data["pssm"]]
        domains_out[dom_name] = {
            "length": int(dom_data["length"]),
            "imgt_positions": tuple(dom_data["imgt_positions"]),
            "reference": str(dom_data["reference"]),
            "consensus": str(dom_data["consensus"]),
            "gap_open_del": [float(v) for v in dom_data["gap_open_del"]],
            "gap_open_ins": [float(v) for v in dom_data["gap_open_ins"]],
            "pssm": pssm_dicts,
        }
    return {
        "version": int(raw.get("version", 1)),
        "alphabet": alphabet,
        "gap_ext": float(raw.get("gap_ext", -1.0)),
        "end_gap": float(raw.get("end_gap", -0.5)),
        "domains": domains_out,
    }


@dataclass(frozen=True, slots=True)
class CDomainInsertion:
    """An internal insertion relative to the canonical IMGT C-DOMAIN reference."""

    domain: str
    after_imgt_pos: str
    sequence: str
    query_start: int

    @property
    def length(self) -> int:
        return len(self.sequence)


@dataclass(frozen=True, slots=True)
class CDomainDeletion:
    """An internal deletion relative to the canonical IMGT C-DOMAIN reference."""

    domain: str
    imgt_pos: str
    ref_aa: str


@dataclass(frozen=True)
class CDomainAlignment:
    """IMGT C-LIKE-DOMAIN alignment for one MHC stalk domain (``C-ALPHA3``, ``B2M``, ``C-ALPHA2``, or ``C-BETA2``).

    Provides both lossless variable-length outputs (``residues``, ``a3m_seq``) and
    the unified 100-slot pan-class IMGT C-DOMAIN grid (``fixed_seq``, ``fixed_slots``,
    ``insertion_counts``) shared across all four C1-set stalk domains.
    """

    domain: str
    pan_class_role: str
    query_sequence: str
    score: float
    imgt_to_aa: dict[str, str]
    imgt_to_query_index: dict[str, int]
    insertions: tuple[CDomainInsertion, ...] = ()
    deletions: tuple[CDomainDeletion, ...] = ()
    n_term_missing: int = 0
    c_term_missing: int = 0
    n_term_overhang: str = ""
    c_term_overhang: str = ""
    residues: tuple[AlignedResidue, ...] = ()
    a3m_seq: str = ""
    fixed_slots: tuple[str, ...] = IMGT_C_DOMAIN_SLOTS
    fixed_seq: str = ""
    fixed_slot_to_aa: dict[str, str] = field(default_factory=dict)
    insertion_counts: tuple[int, ...] = ()

    @property
    def has_insertions(self) -> bool:
        return bool(self.insertions)

    @property
    def has_deletions(self) -> bool:
        return bool(self.deletions)

    @property
    def is_truncated(self) -> bool:
        return self.n_term_missing > 0 or self.c_term_missing > 0

    def extract_positions(
        self,
        positions: Sequence[str],
        *,
        missing: str = "X",
        deleted: str = "-",
    ) -> str:
        """Extract amino acids at ordered IMGT C-DOMAIN *positions*."""
        out: list[str] = []
        for pos in positions:
            tok = self.fixed_slot_to_aa.get(pos)
            if tok is None or tok == "X":
                out.append(missing)
            elif tok == "-":
                out.append(deleted)
            else:
                out.append(tok)
        return "".join(out)


@dataclass(frozen=True)
class StalkAlignment:
    """Pan-class 200-slot IMGT C-DOMAIN alignment of both MHC stalk C1-set domains.

    Pairs domains across Class I and Class II by 3D and coreceptor-docking homology:

    - :attr:`b2m_alpha2`: ``B2M`` (Class I) aligned with ``C-ALPHA2`` (Class II)
    - :attr:`alpha3_beta2`: ``C-ALPHA3`` (Class I) aligned with ``C-BETA2`` (Class II)
    """

    b2m_alpha2: Optional[CDomainAlignment] = None
    alpha3_beta2: Optional[CDomainAlignment] = None
    mhc_class: Optional[str] = None

    @property
    def resolved_mhc_class(self) -> str:
        if self.mhc_class in ("I", "II"):
            return self.mhc_class
        if (self.b2m_alpha2 is not None and self.b2m_alpha2.domain == "C-ALPHA2") or (
            self.alpha3_beta2 is not None and self.alpha3_beta2.domain == "C-BETA2"
        ):
            return "II"
        return "I"

    @property
    def b2m(self) -> Optional[CDomainAlignment]:
        """Class I B2M alignment (or ``None`` for Class II)."""
        return self.b2m_alpha2 if self.resolved_mhc_class == "I" else None

    @property
    def c_alpha3(self) -> Optional[CDomainAlignment]:
        """Class I alpha-3 alignment (or ``None`` for Class II)."""
        return self.alpha3_beta2 if self.resolved_mhc_class == "I" else None

    @property
    def c_alpha2(self) -> Optional[CDomainAlignment]:
        """Class II alpha-2 alignment (or ``None`` for Class I)."""
        return self.b2m_alpha2 if self.resolved_mhc_class == "II" else None

    @property
    def c_beta2(self) -> Optional[CDomainAlignment]:
        """Class II beta-2 alignment (or ``None`` for Class I)."""
        return self.alpha3_beta2 if self.resolved_mhc_class == "II" else None

    @property
    def pan_class_fixed_slots(self) -> tuple[tuple[str, str], ...]:
        """Ordered 200-slot ``(role, imgt_pos)`` coordinates for :attr:`pan_class_fixed_seq`."""
        return IMGT_PAN_CLASS_STALK_SLOTS

    @property
    def pan_class_fixed_seq(self) -> str:
        """200-char pan-class IMGT C-DOMAIN string: 100 ``B2M_ALPHA2`` + 100 ``ALPHA3_BETA2``."""
        s1 = self.b2m_alpha2.fixed_seq if self.b2m_alpha2 is not None else ("X" * len(IMGT_C_DOMAIN_SLOTS))
        s2 = self.alpha3_beta2.fixed_seq if self.alpha3_beta2 is not None else ("X" * len(IMGT_C_DOMAIN_SLOTS))
        return s1 + s2

    @property
    def pan_class_insertion_counts(self) -> tuple[int, ...]:
        """200-int tuple giving overflow insertion counts after each pan-class stalk slot."""
        c1 = (
            self.b2m_alpha2.insertion_counts
            if (self.b2m_alpha2 is not None and self.b2m_alpha2.insertion_counts)
            else (0,) * len(IMGT_C_DOMAIN_SLOTS)
        )
        c2 = (
            self.alpha3_beta2.insertion_counts
            if (self.alpha3_beta2 is not None and self.alpha3_beta2.insertion_counts)
            else (0,) * len(IMGT_C_DOMAIN_SLOTS)
        )
        return c1 + c2

    @property
    def residues(self) -> tuple[AlignedResidue, ...]:
        """Lossless per-residue tokens across both aligned stalk domains."""
        parts: list[AlignedResidue] = []
        if self.b2m_alpha2 is not None:
            parts.extend(self.b2m_alpha2.residues)
        if self.alpha3_beta2 is not None:
            parts.extend(self.alpha3_beta2.residues)
        return tuple(parts)

    def extract_pan_class_slots(
        self,
        slots: Sequence[tuple[str, str]],
        *,
        missing: str = "X",
        deleted: str = "-",
    ) -> str:
        """Extract amino acids at ordered ``(role, imgt_pos)`` pan-class stalk slots."""
        out: list[str] = []
        for role, pos in slots:
            dom = self.b2m_alpha2 if role == "B2M_ALPHA2" else self.alpha3_beta2 if role == "ALPHA3_BETA2" else None
            if dom is None:
                out.append(missing)
            else:
                out.append(dom.extract_positions((pos,), missing=missing, deleted=deleted))
        return "".join(out)

    def extract_coreceptor_docking_seq(
        self,
        *,
        missing: str = "X",
        deleted: str = "-",
    ) -> str:
        """Extract the pan-class union of CD8 (PDB 1AKJ) and CD4 (PDB 3T0E) stalk contact residues."""
        return self.extract_pan_class_slots(IMGT_PAN_CLASS_CORECEPTOR_SLOTS, missing=missing, deleted=deleted)

    def to_pan_class_features(self) -> dict[str, Any]:
        """Export a predictor-ready feature dictionary on the 200-slot pan-class stalk grid."""
        return {
            "mhc_class": self.resolved_mhc_class,
            "slots": IMGT_PAN_CLASS_STALK_SLOTS,
            "seq": self.pan_class_fixed_seq,
            "b2m_alpha2_seq": self.b2m_alpha2.fixed_seq if self.b2m_alpha2 is not None else ("X" * len(IMGT_C_DOMAIN_SLOTS)),
            "alpha3_beta2_seq": self.alpha3_beta2.fixed_seq if self.alpha3_beta2 is not None else ("X" * len(IMGT_C_DOMAIN_SLOTS)),
            "coreceptor_slots": IMGT_PAN_CLASS_CORECEPTOR_SLOTS,
            "coreceptor_seq": self.extract_coreceptor_docking_seq(),
            "insertion_counts": self.pan_class_insertion_counts,
        }


@dataclass(frozen=True)
class EctodomainAlignment:
    """Unified 401-slot 4-domain pan-class IMGT alignment (201 groove + 200 stalk).

    Aligns all four ectodomain segments across MHC Class I and Class II:

    - ``HALF1`` (101 slots): Class I ``G-ALPHA1`` <-> Class II ``G-ALPHA``
    - ``HALF2`` (96 slots): Class I ``G-ALPHA2`` <-> Class II ``G-BETA``
    - ``B2M_ALPHA2`` (100 slots): Class I ``B2M`` <-> Class II ``C-ALPHA2``
    - ``ALPHA3_BETA2`` (100 slots): Class I ``C-ALPHA3`` <-> Class II ``C-BETA2``
    """

    groove: GrooveAlignment
    stalk: StalkAlignment
    mhc_class: str
    ectodomain_record: Optional[EctodomainRecord] = None

    def pseudoseq(
        self,
        name: Any = "binding_groove",
        *,
        scope: Optional[str] = None,
        missing: str = "X",
        deleted: str = "-",
    ) -> str:
        """Extract any named binding-groove pseudosequence from this ectodomain alignment."""
        return self.groove.pseudoseq(name, scope=scope, missing=missing, deleted=deleted)

    @property
    def pan_class_fixed_slots(self) -> tuple[tuple[str, str], ...]:
        """Ordered 401-slot coordinates for :attr:`pan_class_fixed_seq`."""
        return IMGT_PAN_CLASS_ECTODOMAIN_SLOTS

    @property
    def pan_class_fixed_seq(self) -> str:
        """401-char pan-class ectodomain string (201 groove + 200 stalk)."""
        return self.groove.pan_class_fixed_seq + self.stalk.pan_class_fixed_seq

    @property
    def pan_class_insertion_counts(self) -> tuple[int, ...]:
        """401-int tuple of overflow insertion counts across all four ectodomain halves."""
        return self.groove.pan_class_insertion_counts + self.stalk.pan_class_insertion_counts

    def to_pan_class_features(self) -> dict[str, Any]:
        """Export a predictor-ready feature dictionary covering all four ectodomain halves."""
        g_feats = self.groove.to_pan_class_features()
        s_feats = self.stalk.to_pan_class_features()
        payload: dict[str, Any] = {
            "mhc_class": self.mhc_class,
            "slots": IMGT_PAN_CLASS_ECTODOMAIN_SLOTS,
            "seq": self.pan_class_fixed_seq,
            "groove_seq": g_feats["seq"],
            "groove_core_slots": g_feats["groove_core_slots"],
            "groove_core_seq": g_feats["groove_core_seq"],
            "binding_groove_slots": g_feats["binding_groove_slots"],
            "binding_groove_seq": g_feats["binding_groove_seq"],
            "groove_surface_slots": g_feats["groove_surface_slots"],
            "groove_surface_seq": g_feats["groove_surface_seq"],
            "stalk_seq": s_feats["seq"],
            "b2m_alpha2_seq": s_feats["b2m_alpha2_seq"],
            "alpha3_beta2_seq": s_feats["alpha3_beta2_seq"],
            "pocket_slots": g_feats["pocket_slots"],
            "pocket_seq": g_feats["pocket_seq"],
            "coreceptor_slots": s_feats["coreceptor_slots"],
            "coreceptor_seq": s_feats["coreceptor_seq"],
            "insertion_counts": self.pan_class_insertion_counts,
        }
        if self.ectodomain_record is not None:
            payload["allele"] = self.ectodomain_record.allele
            payload["species"] = self.ectodomain_record.species
            payload["stalk_source"] = self.ectodomain_record.stalk_source
            payload["stalk1_source"] = self.ectodomain_record.stalk1_source
            payload["stalk2_source"] = self.ectodomain_record.stalk2_source
        return payload


def c_domain_cys_anchor_bonus(
    qry: str,
    ref_c1_idx: int,
    ref_c2_idx: int,
    bonus: float = C_DOMAIN_CYS_ANCHOR_BONUS,
) -> Optional[dict[tuple[int, int], float]]:
    """Return an alignment bonus anchoring the conserved IMGT Cys23-Cys104 disulfide pair."""
    cys = [idx for idx, aa in enumerate(qry) if aa == "C"]
    if len(cys) < 2:
        return None
    target_sep = ref_c2_idx - ref_c1_idx
    best_pair: Optional[tuple[int, int]] = None
    best_dist = 10**9
    for i, c1 in enumerate(cys):
        for c2 in cys[i + 1 :]:
            sep = c2 - c1
            if 44 <= sep <= 70:
                dist = abs(sep - target_sep) * 2 + abs(c1 - ref_c1_idx)
                if dist < best_dist:
                    best_dist = dist
                    best_pair = (c1, c2)
    if best_pair is None:
        return None
    return {
        (ref_c1_idx, best_pair[0]): bonus,
        (ref_c2_idx, best_pair[1]): bonus,
    }


@lru_cache(maxsize=4096)
def _align_c_domain_cached(domain: str, qry: str) -> tuple[float, str, str]:
    ref = C_DOMAIN_REFERENCES[domain]
    positions = C_DOMAIN_POSITIONS[domain]
    ref_c1 = positions.index("23")
    ref_c2 = positions.index("104")
    anchor_bonus = c_domain_cys_anchor_bonus(qry, ref_c1, ref_c2)
    profile = load_c_domain_profile()
    dom_profile = profile.get("domains", {}).get(domain) if profile else None
    if dom_profile is not None:
        return _profile_gotoh(
            ref,
            dom_profile["pssm"],
            dom_profile["gap_open_del"],
            dom_profile["gap_open_ins"],
            qry,
            gap_ext=profile["gap_ext"],
            end_gap=profile["end_gap"],
            anchor_bonus=anchor_bonus,
        )
    return _semiglobal_gotoh(ref, qry, anchor_bonus=anchor_bonus)


def align_c_domain_to_imgt(seq: str, domain: str) -> CDomainAlignment:
    """Align a single MHC C1-set stalk sequence onto IMGT C-LIKE-DOMAIN coordinates.

    Parameters
    ----------
    seq : str
        Amino-acid sequence of a ``C-ALPHA3``, ``B2M``, ``C-ALPHA2``, or ``C-BETA2``
        domain.
    domain : str
        Domain identifier (e.g. ``"B2M"``, ``"C-ALPHA2"``, ``"C-ALPHA3"``,
        ``"C-BETA2"``, ``"alpha3"``, ``"beta2"``).

    Returns
    -------
    CDomainAlignment
        Exact lossless and 100-slot fixed-frame IMGT C-DOMAIN alignment.
    """
    norm_domain = normalize_c_domain_name(domain)
    role = C_DOMAIN_PAN_CLASS_ROLE[norm_domain]
    qry = "".join(ch for ch in str(seq or "").strip().upper() if ch.isalpha())
    ref = C_DOMAIN_REFERENCES[norm_domain]
    positions = C_DOMAIN_POSITIONS[norm_domain]

    if not qry:
        empty_slots = {pos: "X" for pos in IMGT_C_DOMAIN_SLOTS}
        return CDomainAlignment(
            domain=norm_domain,
            pan_class_role=role,
            query_sequence="",
            score=0.0,
            imgt_to_aa={},
            imgt_to_query_index={},
            n_term_missing=len(positions),
            c_term_missing=0,
            a3m_seq="-" * len(positions),
            fixed_slots=IMGT_C_DOMAIN_SLOTS,
            fixed_seq="X" * len(IMGT_C_DOMAIN_SLOTS),
            fixed_slot_to_aa=empty_slots,
            insertion_counts=(0,) * len(IMGT_C_DOMAIN_SLOTS),
        )

    score, ar, aq = _align_c_domain_cached(norm_domain, qry)

    # Walk alignment to collect per-position mappings, insertions, overhangs, and lossless tokens
    imgt_to_aa: dict[str, str] = {}
    imgt_to_qidx: dict[str, int] = {}
    aligned_ref_indices: list[int] = []
    ins_after_pos: dict[str, list[tuple[str, int]]] = {}
    n_overhang_chars: list[str] = []
    c_overhang_chars: list[str] = []
    a3m_parts: list[str] = []
    residues: list[AlignedResidue] = []

    ri = 0
    qi = 0
    seen_match = False
    pending_ins: list[tuple[str, int]] = []
    last_matched_pos = ""
    last_matched_ri = -1

    # First pass to know the last matched reference index (for distinguishing C-overhang vs internal insertion)
    tmp_ri = 0
    last_non_gap_ri = -1
    first_non_gap_ri = len(positions)
    for ra, qa in zip(ar, aq):
        if ra != "-":
            if qa != "-":
                if first_non_gap_ri == len(positions):
                    first_non_gap_ri = tmp_ri
                last_non_gap_ri = tmp_ri
            tmp_ri += 1

    for ra, qa in zip(ar, aq):
        if ra != "-":
            pos = positions[ri]
            if qa != "-":
                # Flush any pending internal insertion anchored after the preceding reference column
                if pending_ins:
                    anchor_pos = last_matched_pos or positions[max(0, ri - 1)]
                    anchor_mature = (last_matched_ri + 1) if last_matched_ri >= 0 else None
                    elem = c_domain_structural_element(anchor_pos)
                    ins_after_pos.setdefault(anchor_pos, []).extend(pending_ins)
                    for ins_idx, (ins_aa, ins_qi) in enumerate(pending_ins, start=1):
                        residues.append(
                            AlignedResidue(
                                aa=ins_aa,
                                domain=norm_domain,
                                query_index=ins_qi,
                                mature_pos=anchor_mature,
                                imgt_pos=f"{anchor_pos}.{ins_idx}",
                                is_insertion=True,
                                insertion_rank=ins_idx,
                                structural_element=elem,
                            )
                        )
                        a3m_parts.append(ins_aa.lower())
                    pending_ins = []
                seen_match = True
                imgt_to_aa[pos] = qa
                imgt_to_qidx[pos] = qi
                aligned_ref_indices.append(ri)
                last_matched_pos = pos
                last_matched_ri = ri
                residues.append(
                    AlignedResidue(
                        aa=qa,
                        domain=norm_domain,
                        query_index=qi,
                        mature_pos=ri + 1,
                        imgt_pos=pos,
                        is_insertion=False,
                        insertion_rank=0,
                        structural_element=c_domain_structural_element(pos),
                    )
                )
                a3m_parts.append(qa.upper())
                qi += 1
            else:
                a3m_parts.append("-")
            ri += 1
        else:
            # Query residue aligned to gap in reference
            if not seen_match:
                n_overhang_chars.append(qa)
                residues.append(
                    AlignedResidue(
                        aa=qa,
                        domain=norm_domain,
                        query_index=qi,
                        mature_pos=None,
                        imgt_pos=f"N.{len(n_overhang_chars)}",
                        is_insertion=True,
                        insertion_rank=len(n_overhang_chars),
                        structural_element="N-OVERHANG",
                    )
                )
                a3m_parts.append(qa.lower())
            elif last_matched_ri >= last_non_gap_ri:
                c_overhang_chars.append(qa)
                residues.append(
                    AlignedResidue(
                        aa=qa,
                        domain=norm_domain,
                        query_index=qi,
                        mature_pos=None,
                        imgt_pos=f"C.{len(c_overhang_chars)}",
                        is_insertion=True,
                        insertion_rank=len(c_overhang_chars),
                        structural_element="C-OVERHANG",
                    )
                )
                a3m_parts.append(qa.lower())
            else:
                pending_ins.append((qa, qi))
            qi += 1

    # Flush any trailing pending insertion as C-overhang
    for ins_aa, ins_qi in pending_ins:
        c_overhang_chars.append(ins_aa)
        residues.append(
            AlignedResidue(
                aa=ins_aa,
                domain=norm_domain,
                query_index=ins_qi,
                mature_pos=None,
                imgt_pos=f"C.{len(c_overhang_chars)}",
                is_insertion=True,
                insertion_rank=len(c_overhang_chars),
                structural_element="C-OVERHANG",
            )
        )
        a3m_parts.append(ins_aa.lower())

    n_term_missing = first_non_gap_ri if first_non_gap_ri < len(positions) else len(positions)
    c_term_missing = (len(positions) - 1 - last_non_gap_ri) if last_non_gap_ri >= 0 else 0

    deletions: list[CDomainDeletion] = []
    if aligned_ref_indices:
        lo_ri, hi_ri = aligned_ref_indices[0], aligned_ref_indices[-1]
        for idx in range(lo_ri, hi_ri + 1):
            pos = positions[idx]
            if pos not in imgt_to_aa:
                deletions.append(CDomainDeletion(domain=norm_domain, imgt_pos=pos, ref_aa=ref[idx]))

    insertions: list[CDomainInsertion] = []
    for anchor_pos, items in ins_after_pos.items():
        insertions.append(
            CDomainInsertion(
                domain=norm_domain,
                after_imgt_pos=anchor_pos,
                sequence="".join(ch for ch, _ in items),
                query_start=items[0][1],
            )
        )

    # Project onto the unified 100-slot IMGT_C_DOMAIN_SLOTS frame:
    #   - observed amino acid (in FIXED_FRAME_ALPHABET) -> aa
    #   - structural gap (position absent from this domain's canonical profile AND inside observed bounds,
    #     or internal deletion) -> '-'
    #   - terminal truncation (before first occupied reference pos or after last occupied reference pos) -> 'X'
    first_slot_idx = _SLOT_ORDER[positions[first_non_gap_ri]] if first_non_gap_ri < len(positions) else len(IMGT_C_DOMAIN_SLOTS)
    last_slot_idx = _SLOT_ORDER[positions[last_non_gap_ri]] if last_non_gap_ri >= 0 else -1
    domain_first_slot_idx = _SLOT_ORDER[positions[0]]
    domain_pos_set = set(positions)

    fixed_slot_to_aa: dict[str, str] = {}
    fixed_chars: list[str] = []
    ins_counts: list[int] = []
    ins_len_by_pos = {ins.after_imgt_pos: ins.length for ins in insertions}

    for slot_idx, pos in enumerate(IMGT_C_DOMAIN_SLOTS):
        if pos in imgt_to_aa:
            aa = imgt_to_aa[pos]
            tok = aa if aa in FIXED_FRAME_ALPHABET else "X"
        elif pos not in domain_pos_set:
            if slot_idx < domain_first_slot_idx:
                # Leading class-defining absence (1.2/1.1 in C-ALPHA3, 1.2 in C-ALPHA2/C-BETA2):
                # emit '-' when N-terminus is intact or only 1-aa linker-trimmed (e.g. C-ALPHA3 starting at IMGT 2),
                # and 'X' when deeply N-terminally truncated.
                tok = "-" if first_slot_idx <= domain_first_slot_idx + 1 else "X"
            elif first_slot_idx < slot_idx < last_slot_idx:
                # Internal structural gap (AB-turn 15-16 in C-ALPHA3, CD-loop 45.5 in B2M) flanked by observed data
                tok = "-"
            else:
                # Unsequenced truncated terminus (missing data, distinct from structural gap '-')
                tok = "X"
        elif slot_idx < first_slot_idx or slot_idx > last_slot_idx:
            # Terminal truncation (missing data, distinct from structural gap '-')
            tok = "X"
        else:
            # Internal deletion inside the domain
            tok = "-"
        fixed_slot_to_aa[pos] = tok
        fixed_chars.append(tok)
        ins_counts.append(ins_len_by_pos.get(pos, 0))

    return CDomainAlignment(
        domain=norm_domain,
        pan_class_role=role,
        query_sequence=qry,
        score=score,
        imgt_to_aa=imgt_to_aa,
        imgt_to_query_index=imgt_to_qidx,
        insertions=tuple(insertions),
        deletions=tuple(deletions),
        n_term_missing=n_term_missing,
        c_term_missing=c_term_missing,
        n_term_overhang="".join(n_overhang_chars),
        c_term_overhang="".join(c_overhang_chars),
        residues=tuple(residues),
        a3m_seq="".join(a3m_parts),
        fixed_slots=IMGT_C_DOMAIN_SLOTS,
        fixed_seq="".join(fixed_chars),
        fixed_slot_to_aa=fixed_slot_to_aa,
        insertion_counts=tuple(ins_counts),
    )


def align_stalk_to_imgt(
    stalk1_or_record: EctodomainRecord | Mapping[str, Any] | str | None = None,
    stalk2: str | None = None,
    *,
    mhc_class: str | None = None,
    b2m: str | None = None,
    alpha3: str | None = None,
    alpha2: str | None = None,
    beta2: str | None = None,
) -> StalkAlignment:
    """Align a Class I or Class II MHC stalk pair onto the 200-slot pan-class IMGT C-DOMAIN frame.

    Pairs domains by 3D and coreceptor-docking homology:
    ``B2M_ALPHA2`` (Class I ``B2M`` <-> Class II ``C-ALPHA2``) and
    ``ALPHA3_BETA2`` (Class I ``C-ALPHA3`` <-> Class II ``C-BETA2``).

    Accepts either:
      - an :class:`~mhcseqs.ectodomain.EctodomainRecord` (or dict with
        ``mhc_class``, ``stalk1``, ``stalk2``),
      - positional ``(stalk1, stalk2, mhc_class="I"|"II")`` in
        :class:`EctodomainRecord` chain order (Class I ``(alpha3, b2m)``,
        Class II ``(alpha2, beta2)``), or
      - explicit domain keywords ``b2m=..., alpha3=...`` (Class I) or
        ``alpha2=..., beta2=...`` (Class II).
    """
    resolved_class = mhc_class.strip().upper() if isinstance(mhc_class, str) and mhc_class.strip() else None
    b2m_seq = b2m
    a3_seq = alpha3
    a2_seq = alpha2
    b2_seq = beta2

    has_c1_kw = b2m_seq is not None or a3_seq is not None
    has_c2_kw = a2_seq is not None or b2_seq is not None
    if has_c1_kw and has_c2_kw:
        raise ValueError("Cannot mix Class I stalk keywords (b2m/alpha3) with Class II stalk keywords (alpha2/beta2).")
    if resolved_class == "I" and has_c2_kw:
        raise ValueError("Class II stalk keywords (alpha2/beta2) are incompatible with mhc_class='I'.")
    if resolved_class == "II" and has_c1_kw:
        raise ValueError("Class I stalk keywords (b2m/alpha3) are incompatible with mhc_class='II'.")

    if isinstance(stalk1_or_record, EctodomainRecord):
        raw_class = resolved_class or stalk1_or_record.mhc_class
        resolved_class = str(raw_class or "").strip().upper() or None
        s1 = stalk1_or_record.stalk1
        s2 = stalk1_or_record.stalk2
        if resolved_class == "I":
            a3_seq = a3_seq if a3_seq is not None else s1
            b2m_seq = b2m_seq if b2m_seq is not None else s2
        elif resolved_class == "II":
            a2_seq = a2_seq if a2_seq is not None else s1
            b2_seq = b2_seq if b2_seq is not None else s2
    elif isinstance(stalk1_or_record, Mapping):
        raw_class = resolved_class or str(stalk1_or_record.get("mhc_class") or "")
        resolved_class = raw_class.strip().upper() or None
        if resolved_class not in ("I", "II"):
            raise ValueError("mhc_class ('I' or 'II') is required in the mapping or keyword argument for align_stalk_to_imgt.")
        s1 = str(stalk1_or_record.get("stalk1") or "")
        s2 = str(stalk1_or_record.get("stalk2") or "")
        if resolved_class == "I":
            a3_seq = a3_seq if a3_seq is not None else s1
            b2m_seq = b2m_seq if b2m_seq is not None else s2
        else:
            a2_seq = a2_seq if a2_seq is not None else s1
            b2_seq = b2_seq if b2_seq is not None else s2
    elif stalk1_or_record is not None or stalk2 is not None:
        if resolved_class not in ("I", "II"):
            raise ValueError("mhc_class ('I' or 'II') is required when passing positional (stalk1, stalk2) sequences.")
        s1 = str(stalk1_or_record or "")
        s2 = str(stalk2 or "")
        if resolved_class == "I":
            a3_seq = a3_seq if a3_seq is not None else s1
            b2m_seq = b2m_seq if b2m_seq is not None else s2
        else:
            a2_seq = a2_seq if a2_seq is not None else s1
            b2_seq = b2_seq if b2_seq is not None else s2

    if resolved_class is None:
        if has_c2_kw:
            resolved_class = "II"
        else:
            resolved_class = "I"

    if resolved_class == "I":
        b2m_aln = align_c_domain_to_imgt(b2m_seq, "B2M") if (b2m_seq and any(ch.isalpha() for ch in b2m_seq)) else None
        a3_aln = align_c_domain_to_imgt(a3_seq, "C-ALPHA3") if (a3_seq and any(ch.isalpha() for ch in a3_seq)) else None
        return StalkAlignment(b2m_alpha2=b2m_aln, alpha3_beta2=a3_aln, mhc_class="I")
    if resolved_class == "II":
        a2_aln = align_c_domain_to_imgt(a2_seq, "C-ALPHA2") if (a2_seq and any(ch.isalpha() for ch in a2_seq)) else None
        b2_aln = align_c_domain_to_imgt(b2_seq, "C-BETA2") if (b2_seq and any(ch.isalpha() for ch in b2_seq)) else None
        return StalkAlignment(b2m_alpha2=a2_aln, alpha3_beta2=b2_aln, mhc_class="II")
    raise ValueError(f"Unsupported mhc_class: {resolved_class!r} (expected 'I' or 'II')")


def align_ectodomain_to_imgt(
    record_or_groove1: EctodomainRecord | Mapping[str, Any] | str,
    groove2: str | None = None,
    stalk1: str | None = None,
    stalk2: str | None = None,
    *,
    mhc_class: str | None = None,
) -> EctodomainAlignment:
    """Align all four MHC ectodomain segments onto the unified 401-slot pan-class IMGT frame.

    Parameters
    ----------
    record_or_groove1 : EctodomainRecord, Mapping, or str
        Either a resolved :class:`~mhcseqs.ectodomain.EctodomainRecord`, a mapping
        with ``mhc_class``, ``groove1``, ``groove2``, ``stalk1``, ``stalk2``, or
        the ``groove1`` amino-acid string.
    groove2, stalk1, stalk2 : str, optional
        Remaining domain sequences when passing raw strings (in
        :class:`EctodomainRecord` chain order: Class I ``(alpha1, alpha2, alpha3, B2M)``,
        Class II ``(alpha1, beta1, alpha2, beta2)``).
    mhc_class : str, optional
        ``"I"``, ``"II"``, or ``"auto"`` (inferred automatically from
        ``EctodomainRecord``, or purely from groove/stalk profile scores
        when ``mhc_class="auto"``).

    Returns
    -------
    EctodomainAlignment
        Combined 197-slot groove + 200-slot stalk alignment (397 slots total).
    """
    ecto_rec: Optional[EctodomainRecord] = None
    if isinstance(record_or_groove1, EctodomainRecord):
        ecto_rec = record_or_groove1
        resolved_class = str(mhc_class or ecto_rec.mhc_class or "").strip().upper()
        g1, g2, s1, s2 = ecto_rec.groove1, ecto_rec.groove2, ecto_rec.stalk1, ecto_rec.stalk2
    elif isinstance(record_or_groove1, Mapping):
        resolved_class = str(mhc_class or record_or_groove1.get("mhc_class") or "").strip().upper()
        if resolved_class not in ("I", "II", "AUTO"):
            raise ValueError("mhc_class ('I', 'II', or 'auto') is required in the mapping or keyword argument for align_ectodomain_to_imgt.")
        g1 = str(record_or_groove1.get("groove1") or "")
        g2 = str(record_or_groove1.get("groove2") or "")
        s1 = str(record_or_groove1.get("stalk1") or "")
        s2 = str(record_or_groove1.get("stalk2") or "")
    else:
        norm_cls = str(mhc_class or "").strip().upper()
        if norm_cls not in ("I", "II", "AUTO"):
            raise ValueError("mhc_class ('I', 'II', or 'auto') is required when passing raw ectodomain strings.")
        resolved_class = norm_cls
        g1 = str(record_or_groove1 or "")
        g2 = str(groove2 or "")
        s1 = str(stalk1 or "")
        s2 = str(stalk2 or "")

    has_groove = any(ch.isalpha() for ch in g1) or any(ch.isalpha() for ch in g2)
    has_stalk = any(ch.isalpha() for ch in s1) or any(ch.isalpha() for ch in s2)
    if resolved_class == "AUTO" and not has_groove and has_stalk:
        st_c1 = align_stalk_to_imgt(s1, s2, mhc_class="I")
        st_c2 = align_stalk_to_imgt(s1, s2, mhc_class="II")
        sc1 = (st_c1.b2m_alpha2.score if st_c1.b2m_alpha2 is not None else 0.0) + (
            st_c1.alpha3_beta2.score if st_c1.alpha3_beta2 is not None else 0.0
        )
        sc2 = (st_c2.b2m_alpha2.score if st_c2.b2m_alpha2 is not None else 0.0) + (
            st_c2.alpha3_beta2.score if st_c2.alpha3_beta2 is not None else 0.0
        )
        inferred_class = "I" if sc1 >= sc2 else "II"
        groove_aln = align_groove_to_imgt(g1, g2, mhc_class=inferred_class)
        stalk_aln = st_c1 if inferred_class == "I" else st_c2
    else:
        groove_aln = align_groove_to_imgt(g1, g2, mhc_class=resolved_class)
        inferred_class = groove_aln.mhc_class or ("II" if resolved_class == "II" else "I")
        stalk_aln = align_stalk_to_imgt(s1, s2, mhc_class=inferred_class)
    return EctodomainAlignment(
        groove=groove_aln,
        stalk=stalk_aln,
        mhc_class=inferred_class,
        ectodomain_record=ecto_rec,
    )
