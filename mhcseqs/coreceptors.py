"""Canonical MHC-docking coreceptor and innate-receptor ectodomain reference table.

Curates verified UniProt mature extracellular ectodomain sequences for:

- Adaptive T-cell coreceptors: ``CD8A``, ``CD8B``, ``CD4``, ``LAG3``
- NK C-type lectin-like heterodimers (Type II): ``CD94`` (``KLRD1``),
  ``NKG2A`` (``KLRC1``), ``NKG2C`` (``KLRC2``)
- MHC-I-binding Ig-superfamily innate receptors: ``KIR3DL1``, ``KIR3DS1``,
  ``LILRB1``

Supports transparent category-to-sequence resolution for downstream models::

    >>> c = resolve_coreceptor("human_CD8ab")
    >>> c.chain_names
    ('CD8A', 'CD8B')
    >>> c.chain1[:10]
    'SQFRVSPLDR'
    >>> resolve_coreceptor("mouse_CD4").chain1[:10]
    'KTVLGKEGES'
    >>> resolve_coreceptor("human_NKG2A_CD94").chain_names
    ('NKG2A', 'CD94')
    >>> resolve_coreceptor("shark_CD8").species
    'Ginglymostoma cirratum'
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Mapping

from .b2m import normalize_b2m_species

CORECEPTOR_CSV_PATH = Path(__file__).resolve().parent / "coreceptor_sequences.csv"

# Canonical gene symbol normalization for individual receptor chains.
RECEPTOR_ALIASES: dict[str, str] = {
    "cd8a": "CD8A",
    "cd8alpha": "CD8A",
    "cd8_a": "CD8A",
    "cd8_alpha": "CD8A",
    "cd8b": "CD8B",
    "cd8b1": "CD8B",
    "cd8beta": "CD8B",
    "cd8_b": "CD8B",
    "cd8_beta": "CD8B",
    "cd4": "CD4",
    "cd4-1": "CD4",
    "cd4_1": "CD4",
    "lag3": "LAG3",
    "lag-3": "LAG3",
    "lag_3": "LAG3",
    "cd223": "LAG3",
    "klrd1": "KLRD1",
    "cd94": "KLRD1",
    "klrc1": "KLRC1",
    "nkg2a": "KLRC1",
    "nkg2-a": "KLRC1",
    "nkg2_a": "KLRC1",
    "klrc2": "KLRC2",
    "nkg2c": "KLRC2",
    "nkg2-c": "KLRC2",
    "nkg2_c": "KLRC2",
    "kir3dl1": "KIR3DL1",
    "kir3ds1": "KIR3DS1",
    "lilrb1": "LILRB1",
    "ilt2": "LILRB1",
    "lir1": "LILRB1",
    "lir-1": "LILRB1",
    "cd85j": "LILRB1",
}

# Multi-chain complex specifications -> canonical complex label + ordered gene symbols.
COMPLEX_SPECS: dict[str, tuple[str, tuple[str, ...]]] = {
    "cd8ab": ("CD8ab", ("CD8A", "CD8B")),
    "cd8_ab": ("CD8ab", ("CD8A", "CD8B")),
    "cd8a_cd8b": ("CD8ab", ("CD8A", "CD8B")),
    "cd8b_cd8a": ("CD8ab", ("CD8A", "CD8B")),
    "cd8aa": ("CD8aa", ("CD8A", "CD8A")),
    "cd8_aa": ("CD8aa", ("CD8A", "CD8A")),
    "cd8a_cd8a": ("CD8aa", ("CD8A", "CD8A")),
    "nkg2a_cd94": ("NKG2A_CD94", ("KLRC1", "KLRD1")),
    "cd94_nkg2a": ("NKG2A_CD94", ("KLRC1", "KLRD1")),
    "klrc1_klrd1": ("NKG2A_CD94", ("KLRC1", "KLRD1")),
    "klrd1_klrc1": ("NKG2A_CD94", ("KLRC1", "KLRD1")),
    "nkg2c_cd94": ("NKG2C_CD94", ("KLRC2", "KLRD1")),
    "cd94_nkg2c": ("NKG2C_CD94", ("KLRC2", "KLRD1")),
    "klrc2_klrd1": ("NKG2C_CD94", ("KLRC2", "KLRD1")),
    "klrd1_klrc2": ("NKG2C_CD94", ("KLRC2", "KLRD1")),
}

# Species tokens specific to coreceptor curation (including catshark Scyliorhinus canicula).
_CORECEPTOR_SPECIES_ALIASES: dict[str, str] = {
    "human": "human",
    "homo sapiens": "human",
    "mouse": "mouse",
    "murine": "mouse",
    "mus musculus": "mouse",
    "rat": "rat",
    "rattus norvegicus": "rat",
    "macaque": "macaque",
    "rhesus": "macaque",
    "rhesus macaque": "macaque",
    "macaca mulatta": "macaque",
    "chimp": "chimpanzee",
    "chimpanzee": "chimpanzee",
    "pan troglodytes": "chimpanzee",
    "pig": "pig",
    "porcine": "pig",
    "swine": "pig",
    "sus scrofa": "pig",
    "sus sp.": "pig",
    "cattle": "cattle",
    "cow": "cattle",
    "bovine": "cattle",
    "bos taurus": "cattle",
    "bos sp.": "cattle",
    "dog": "dog",
    "canine": "dog",
    "canis lupus": "dog",
    "canis lupus familiaris": "dog",
    "canis sp.": "dog",
    "chicken": "chicken",
    "gallus gallus": "chicken",
    "xenopus": "xenopus_laevis",
    "xenopus laevis": "xenopus_laevis",
    "frog": "xenopus_laevis",
    "african clawed frog": "xenopus_laevis",
    "zebrafish": "zebrafish",
    "danio rerio": "zebrafish",
    "cod": "atlantic_cod",
    "atlantic cod": "atlantic_cod",
    "gadus morhua": "atlantic_cod",
    "shark": "nurse_shark",
    "nurse shark": "nurse_shark",
    "ginglymostoma cirratum": "nurse_shark",
    "catshark": "catshark",
    "cat shark": "catshark",
    "small-spotted catshark": "catshark",
    "scyliorhinus canicula": "catshark",
    "scyliorhinus": "catshark",
    "elephant shark": "elephant_shark",
    "ghostshark": "elephant_shark",
    "ghost shark": "elephant_shark",
    "callorhinchus milii": "elephant_shark",
}

# Longest receptor/complex suffix tokens checked first when splitting "<species>_<receptor>".
_RECEPTOR_SUFFIX_TOKENS: tuple[str, ...] = tuple(
    sorted(
        set(COMPLEX_SPECS.keys()) | set(RECEPTOR_ALIASES.keys()) | {"cd8"},
        key=len,
        reverse=True,
    )
)


@dataclass(frozen=True, slots=True)
class CoreceptorRecord:
    """One curated MHC-docking coreceptor or innate-receptor ectodomain entry."""

    receptor: str
    receptor_alias: str
    species_key: str
    species: str
    organism_id: str
    species_category: str
    uniprot_accession: str
    topology: str
    is_reviewed: bool
    ectodomain_start: int
    ectodomain_end: int
    ectodomain_sequence: str
    full_sequence: str
    evidence: str

    @property
    def sequence(self) -> str:
        """Mature extracellular ectodomain sequence."""
        return self.ectodomain_sequence


@dataclass(frozen=True, slots=True)
class CoreceptorComplex:
    """Resolved monomeric or dimeric MHC-docking receptor complex."""

    query: str
    name: str
    species_key: str
    species: str
    species_category: str
    chains: tuple[CoreceptorRecord, ...]
    chain_names: tuple[str, ...]
    sequences: tuple[str, ...]

    @property
    def chain1(self) -> str:
        """Mature ectodomain sequence of the first chain."""
        return self.sequences[0] if self.sequences else ""

    @property
    def chain2(self) -> str:
        """Mature ectodomain sequence of the second chain, or ``""`` for monomers."""
        return self.sequences[1] if len(self.sequences) > 1 else ""

    @property
    def is_heterodimer(self) -> bool:
        """Whether this complex consists of two distinct receptor chains."""
        return len(self.chains) == 2 and self.chains[0].receptor != self.chains[1].receptor

    @property
    def is_homodimer(self) -> bool:
        """Whether this complex is a homodimer of two identical receptor chains."""
        return len(self.chains) == 2 and self.chains[0].receptor == self.chains[1].receptor

    def to_dict(self) -> dict[str, object]:
        """Serialize complex metadata and mature ectodomain sequences."""
        return {
            "query": self.query,
            "name": self.name,
            "species_key": self.species_key,
            "species": self.species,
            "species_category": self.species_category,
            "chain_names": list(self.chain_names),
            "accessions": [c.uniprot_accession for c in self.chains],
            "chain1": self.chain1,
            "chain2": self.chain2,
            "is_heterodimer": self.is_heterodimer,
            "is_homodimer": self.is_homodimer,
        }


@lru_cache(maxsize=1)
def _load_coreceptor_index() -> tuple[
    tuple[CoreceptorRecord, ...],
    dict[tuple[str, str], CoreceptorRecord],
    dict[str, str],
]:
    records: list[CoreceptorRecord] = []
    by_pair: dict[tuple[str, str], CoreceptorRecord] = {}
    species_key_by_token: dict[str, str] = dict(_CORECEPTOR_SPECIES_ALIASES)

    if not CORECEPTOR_CSV_PATH.exists():
        return (), by_pair, species_key_by_token

    with CORECEPTOR_CSV_PATH.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            rec = CoreceptorRecord(
                receptor=(row.get("receptor") or "").strip(),
                receptor_alias=(row.get("receptor_alias") or "").strip(),
                species_key=(row.get("species_key") or "").strip(),
                species=(row.get("species") or "").strip(),
                organism_id=(row.get("organism_id") or "").strip(),
                species_category=(row.get("species_category") or "").strip(),
                uniprot_accession=(row.get("uniprot_accession") or "").strip(),
                topology=(row.get("topology") or "").strip(),
                is_reviewed=(row.get("is_reviewed") or "").strip().lower() == "true",
                ectodomain_start=int(row.get("ectodomain_start") or 0),
                ectodomain_end=int(row.get("ectodomain_end") or 0),
                ectodomain_sequence=(row.get("ectodomain_sequence") or "").strip(),
                full_sequence=(row.get("full_sequence") or "").strip(),
                evidence=(row.get("evidence") or "").strip(),
            )
            if not rec.receptor or not rec.species_key or not rec.ectodomain_sequence:
                continue
            records.append(rec)
            by_pair[(rec.species_key, rec.receptor)] = rec
            species_key_by_token[rec.species_key.casefold()] = rec.species_key
            species_key_by_token[rec.species_key.replace("_", " ").casefold()] = rec.species_key
            if rec.species:
                species_key_by_token[rec.species.casefold()] = rec.species_key

    return tuple(records), by_pair, species_key_by_token


def load_coreceptor_table() -> tuple[CoreceptorRecord, ...]:
    """Return all curated MHC-docking coreceptor and innate-receptor entries."""
    return _load_coreceptor_index()[0]


def _normalize_coreceptor_species(species: str | None) -> str | None:
    if not species:
        return None
    _, _, sp_tokens = _load_coreceptor_index()
    raw = str(species).strip()
    if not raw:
        return None
    for cand in (raw, raw.replace("_", " "), raw.replace("-", " ")):
        hit = sp_tokens.get(cand.casefold())
        if hit is not None:
            return hit
    # Delegate MHC prefixes (HLA, H2, BoLA, SLA, DLA, Mamu, Patr, Gaga, RT1, Dare, ...)
    # and UniProt parenthetical strings to normalize_b2m_species (which uses mhcgnomes).
    norm = normalize_b2m_species(raw)
    if norm:
        hit = sp_tokens.get(norm.casefold())
        if hit is not None:
            return hit
        # Bridge Scyliorhinus torazame <-> Scyliorhinus canicula for generic catshark queries
        genus = norm.split()[0].casefold()
        hit = sp_tokens.get(genus)
        if hit is not None:
            return hit
    return None


def _normalize_receptor_token(token: str) -> str:
    return re.sub(r"[\s/+-]+", "_", token.strip()).lower().strip("_")


def _split_category_query(name: str) -> tuple[str | None, str]:
    """Split a category string such as ``'human_NKG2A_CD94'`` into ``(species_part, receptor_part)``."""
    raw = str(name or "").strip()
    if not raw:
        return None, ""
    norm = _normalize_receptor_token(raw)
    for suffix in _RECEPTOR_SUFFIX_TOKENS:
        if norm == suffix:
            return None, suffix
        if norm.endswith(f"_{suffix}"):
            sp_part = norm[: -(len(suffix) + 1)].strip("_")
            if sp_part:
                return sp_part, suffix
    return None, norm


def list_coreceptors(
    *,
    species: str | None = None,
    receptor: str | None = None,
) -> list[CoreceptorRecord]:
    """List curated :class:`CoreceptorRecord` entries, optionally filtered by species or receptor."""
    records = load_coreceptor_table()
    sp_key = _normalize_coreceptor_species(species) if species is not None else None
    if species is not None and sp_key is None:
        return []
    rec_gene: str | None = None
    if receptor is not None:
        rec_tok = _normalize_receptor_token(receptor)
        rec_gene = RECEPTOR_ALIASES.get(rec_tok, receptor.strip().upper())

    out: list[CoreceptorRecord] = []
    for rec in records:
        if sp_key is not None and rec.species_key != sp_key:
            continue
        if rec_gene is not None and rec.receptor != rec_gene and rec.receptor_alias.upper() != rec_gene:
            continue
        out.append(rec)
    return out


def lookup_coreceptor(
    receptor: str,
    species: str | None = None,
) -> CoreceptorRecord | None:
    """Look up a single curated receptor chain (:class:`CoreceptorRecord`).

    Accepts either ``lookup_coreceptor("CD8A", "human")`` or a combined
    category string such as ``lookup_coreceptor("mouse_CD4")``.
    """
    if not receptor:
        return None
    _, by_pair, _ = _load_coreceptor_index()

    sp_input = species
    rec_token = _normalize_receptor_token(receptor)
    if sp_input is None:
        sp_part, rec_part = _split_category_query(receptor)
        sp_input = sp_part
        rec_token = rec_part

    sp_key = _normalize_coreceptor_species(sp_input)
    if sp_key is None:
        return None

    canonical_gene = RECEPTOR_ALIASES.get(rec_token)
    if canonical_gene is None:
        return None
    return by_pair.get((sp_key, canonical_gene))


def resolve_coreceptor(
    name: str,
    *,
    species: str | None = None,
) -> CoreceptorComplex:
    """Resolve a user-facing receptor category name to canonical ectodomain sequence(s).

    Supports monomeric receptors (``"mouse_CD4"``, ``"human_LAG3"``,
    ``"human_KIR3DL1"``, ``"human_KIR3DS1"``, ``"human_LILRB1"``) and dimeric
    complexes (``"human_CD8ab"``, ``"human_CD8aa"``, ``"shark_CD8"``,
    ``"human_NKG2A_CD94"``, ``"human_NKG2C_CD94"``), as well as separate
    ``resolve_coreceptor("CD8ab", species="Mus musculus")`` calls.

    Raises
    ------
    KeyError
        If the species or receptor ortholog is unknown or absent in that
        lineage (for example, ``"cod_CD4"`` — Atlantic cod lacks CD4/MHC-II —
        or ``"mouse_KIR3DL1"``).
    """
    raw = str(name or "").strip()
    if not raw:
        raise KeyError("Empty coreceptor query")

    _, by_pair, _ = _load_coreceptor_index()

    if species is not None:
        sp_key = _normalize_coreceptor_species(species)
        rec_token = _normalize_receptor_token(raw)
        if sp_key is None:
            raise KeyError(f"Unknown coreceptor species {species!r} for query {raw!r}")
    else:
        sp_part, rec_token = _split_category_query(raw)
        if sp_part is None:
            raise KeyError(f"Coreceptor query {raw!r} must include a species prefix (e.g. 'human_CD8ab') or pass species=...")
        sp_key = _normalize_coreceptor_species(sp_part)
        if sp_key is None:
            raise KeyError(f"Unknown coreceptor species {sp_part!r} in query {raw!r}")

    # Resolve receptor / complex token into ordered canonical gene symbols.
    if rec_token == "cd8":
        has_a = (sp_key, "CD8A") in by_pair
        has_b = (sp_key, "CD8B") in by_pair
        if has_a and has_b:
            complex_label, genes = "CD8ab", ("CD8A", "CD8B")
        elif has_a:
            complex_label, genes = "CD8aa", ("CD8A", "CD8A")
        elif has_b:
            complex_label, genes = "CD8B", ("CD8B",)
        else:
            raise KeyError(f"No CD8 coreceptor sequences curated for species {sp_key!r} (query={raw!r})")
    elif rec_token in COMPLEX_SPECS:
        complex_label, genes = COMPLEX_SPECS[rec_token]
    elif rec_token in RECEPTOR_ALIASES:
        gene = RECEPTOR_ALIASES[rec_token]
        rec_hit = by_pair.get((sp_key, gene))
        if rec_hit is None:
            raise KeyError(f"No curated {gene} ortholog for species {sp_key!r} (query={raw!r})")
        complex_label = rec_hit.receptor_alias or gene
        genes = (gene,)
    else:
        raise KeyError(f"Unrecognized coreceptor/receptor token {rec_token!r} in query {raw!r}")

    chains: list[CoreceptorRecord] = []
    for gene in genes:
        rec_hit = by_pair.get((sp_key, gene))
        if rec_hit is None:
            raise KeyError(f"Missing curated {gene} chain for {sp_key!r} while resolving {raw!r}")
        chains.append(rec_hit)

    first = chains[0]
    return CoreceptorComplex(
        query=raw,
        name=f"{sp_key}_{complex_label}",
        species_key=first.species_key,
        species=first.species,
        species_category=first.species_category,
        chains=tuple(chains),
        chain_names=tuple(c.receptor_alias or c.receptor for c in chains),
        sequences=tuple(c.ectodomain_sequence for c in chains),
    )


def get_coreceptor_sequences(
    name: str,
    *,
    species: str | None = None,
) -> tuple[str, ...]:
    """Return mature ectodomain amino-acid sequence tuple for *name*."""
    return resolve_coreceptor(name, species=species).sequences


def available_coreceptor_categories() -> Mapping[str, tuple[str, ...]]:
    """Return a mapping of ``species_key -> tuple of curated receptor aliases``."""
    grouped: dict[str, list[str]] = {}
    for rec in load_coreceptor_table():
        grouped.setdefault(rec.species_key, []).append(rec.receptor_alias or rec.receptor)
    return {k: tuple(v) for k, v in grouped.items()}
