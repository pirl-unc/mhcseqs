"""Canonical MHC-docking coreceptor and innate-receptor ectodomain reference table.

Curates verified UniProt mature extracellular ectodomain sequences across
jawed-vertebrate lineages for:

- Adaptive T-cell coreceptors: ``CD8A``, ``CD8B``, ``CD4``, ``LAG3``
- NK C-type lectin-like heterodimers (Type II): ``CD94`` (``KLRD1``),
  ``NKG2A`` (``KLRC1``), ``NKG2C`` (``KLRC2``)
- MHC-I-binding Ig-superfamily innate receptors: ``KIR2DL2``, ``KIR2DL3``,
  ``KIR2DS2``, ``KIR3DL1``, ``KIR3DS1``, ``LILRB1``

Supports transparent category-to-sequence resolution for downstream models,
plus opt-in genus and vertebrate-clade taxonomic fallback with explicit
``match_source`` provenance and lineage-restricted orthology guardrails::

    >>> c = resolve_coreceptor("human_CD8ab")
    >>> c.chain_names
    ('CD8A', 'CD8B')
    >>> c.match_source
    'exact'
    >>> resolve_coreceptor("mouse_CD4").chain1[:10]
    'KTVLGKEGES'
    >>> resolve_coreceptor("human_NKG2A_CD94").chain_names
    ('NKG2A', 'CD94')
    >>> resolve_coreceptor("shark_CD8").species
    'Ginglymostoma cirratum'
    >>> resolve_coreceptor("Acrocephalus schoenobaenus CD8ab", fallback="clade").match_source
    'clade_fallback'
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Mapping

from .b2m import normalize_b2m_species
from .species import get_species_clade, normalize_mhc_species, normalize_species

CORECEPTOR_CSV_PATH = Path(__file__).resolve().parent / "coreceptor_sequences.csv"

CORECEPTOR_FALLBACK_ORDER: tuple[str, ...] = (
    "exact",
    "genus_fallback",
    "clade_fallback",
)

_MATCH_SOURCE_RANK: dict[str, int] = {
    "exact": 0,
    "genus_fallback": 1,
    "clade_fallback": 2,
}

KIR_RECEPTORS = ("KIR2DL2", "KIR2DL3", "KIR2DS2", "KIR3DL1", "KIR3DS1")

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
    **{gene.lower(): gene for gene in KIR_RECEPTORS},
    "lilrb1": "LILRB1",
    "ilt2": "LILRB1",
    "lir1": "LILRB1",
    "lir-1": "LILRB1",
    "lir_1": "LILRB1",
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

# Lineage-restricted orthology guardrails for taxonomic fallback.
_PRIMATE_CLADES: frozenset[str] = frozenset({"human", "nhp"})
_MAMMAL_CLADES: frozenset[str] = frozenset(
    {
        "human",
        "nhp",
        "murine",
        "ungulate",
        "carnivore",
        "bat",
        "marsupial",
        "monotreme",
        "cetacean",
        "other_mammal",
    }
)
# Canonical CD94/NKG2 (KLRD1/KLRC1/KLRC2) heterodimers are confirmed in eutherian
# (placental) mammals; monotremes and marsupials carry divergent NKC C-type lectins
# without confirmed canonical CD94/NKG2 orthologs (Belov et al. 2007; Wong et al. 2009).
_EUTHERIAN_CLADES: frozenset[str] = _MAMMAL_CLADES - frozenset({"marsupial", "monotreme"})
# Gadiformes (Atlantic cod, haddock, etc.) biologically lost CD4 and MHC Class II
# (Star et al., Nature 2011; Malmstrom et al., Nat Genet 2016).
_GADIFORMES_NO_CD4_GENERA: frozenset[str] = frozenset(
    {
        "gadus",
        "melanogrammus",
        "merluccius",
        "pollachius",
        "lota",
        "brosme",
        "molva",
        "micromesistius",
    }
)

_RECEPTOR_ALLOWED_CLADES: dict[str, frozenset[str]] = {
    **dict.fromkeys(KIR_RECEPTORS, _PRIMATE_CLADES),
    "LILRB1": _PRIMATE_CLADES,
    "KLRD1": _EUTHERIAN_CLADES,
    "KLRC1": _EUTHERIAN_CLADES,
    "KLRC2": _EUTHERIAN_CLADES,
}

# Preferred canonical species_key representatives per vertebrate clade.
_CLADE_REPRESENTATIVES: dict[str, tuple[str, ...]] = {
    "human": ("human",),
    "nhp": ("macaque", "chimpanzee", "macaca_fascicularis", "gorilla_gorilla", "papio_anubis", "pongo_abelii"),
    "murine": ("mouse", "rat"),
    "ungulate": ("cattle", "pig", "ovis_aries", "equus_caballus", "capra_hircus"),
    "carnivore": ("dog", "felis_catus", "ailuropoda_melanoleuca"),
    "bat": ("pteropus_alecto", "pteropus_vampyrus", "rhinolophus_ferrumequinum", "myotis_lucifugus", "desmodus_rotundus"),
    "marsupial": ("monodelphis_domestica", "sarcophilus_harrisii", "phascolarctos_cinereus", "vombatus_ursinus"),
    "monotreme": ("ornithorhynchus_anatinus", "monodelphis_domestica"),
    "cetacean": ("tursiops_truncatus", "orcinus_orca", "balaenoptera_acutorostrata"),
    "other_mammal": ("oryctolagus_cuniculus", "cavia_porcellus", "mesocricetus_auratus", "mouse", "human"),
    "bird": ("chicken", "anas_platyrhynchos", "meleagris_gallopavo", "taeniopygia_guttata"),
    "reptile": ("pogona_vitticeps", "chelonia_mydas", "gopherus_evgoodei", "anolis_carolinensis"),
    "amphibian": ("xenopus_laevis", "xenopus_tropicalis"),
    "bony_fish": ("zebrafish", "salmo_salar", "oncorhynchus_mykiss", "oryzias_latipes"),
    "lobe_finned_fish": ("zebrafish", "xenopus_laevis"),
    "shark_ray": ("nurse_shark", "catshark", "elephant_shark"),
    # Coarse 9-class fallback buckets when mhcgnomes clade is unavailable
    "fish": ("zebrafish", "salmo_salar", "nurse_shark"),
    "other_vertebrate": ("xenopus_laevis", "crocodylus_porosus"),
}

_FINE_TO_CLADE: dict[str, str] = {
    "human": "human",
    "macaque": "nhp",
    "chimpanzee": "nhp",
    "gorilla": "nhp",
    "orangutan": "nhp",
    "baboon": "nhp",
    "other_nhp": "nhp",
    "mouse": "murine",
    "rat": "murine",
    "cattle": "ungulate",
    "pig": "ungulate",
    "horse": "ungulate",
    "sheep": "ungulate",
    "goat": "ungulate",
    "dog": "carnivore",
    "cat": "carnivore",
    "bat": "bat",
    "marsupial": "marsupial",
    "monotreme": "monotreme",
    "cetacean": "cetacean",
    "rabbit": "other_mammal",
    "other_mammal": "other_mammal",
    "chicken": "bird",
    "other_bird": "bird",
    "salmon": "bony_fish",
    "zebrafish": "bony_fish",
    "other_fish": "bony_fish",
    "shark": "shark_ray",
    "reptile": "reptile",
    "amphibian": "amphibian",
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
    "cynomolgus": "macaca_fascicularis",
    "cynomolgus macaque": "macaca_fascicularis",
    "cyno": "macaca_fascicularis",
    "macaca fascicularis": "macaca_fascicularis",
    "chimp": "chimpanzee",
    "chimpanzee": "chimpanzee",
    "pan troglodytes": "chimpanzee",
    "gorilla": "gorilla_gorilla",
    "gorilla gorilla": "gorilla_gorilla",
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
    "sheep": "ovis_aries",
    "ovine": "ovis_aries",
    "horse": "equus_caballus",
    "equine": "equus_caballus",
    "goat": "capra_hircus",
    "dog": "dog",
    "canine": "dog",
    "canis lupus": "dog",
    "canis lupus familiaris": "dog",
    "canis sp.": "dog",
    "cat": "felis_catus",
    "feline": "felis_catus",
    "rabbit": "oryctolagus_cuniculus",
    "panda": "ailuropoda_melanoleuca",
    "giant panda": "ailuropoda_melanoleuca",
    "chicken": "chicken",
    "gallus gallus": "chicken",
    "xenopus": "xenopus_laevis",
    "xenopus laevis": "xenopus_laevis",
    "frog": "xenopus_laevis",
    "african clawed frog": "xenopus_laevis",
    "zebrafish": "zebrafish",
    "danio rerio": "zebrafish",
    "salmon": "salmo_salar",
    "atlantic salmon": "salmo_salar",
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
    match_source: str = "exact"
    chain_match_sources: tuple[str, ...] = ()
    queried_species: str = ""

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
            "queried_species": self.queried_species or self.species,
            "species_category": self.species_category,
            "match_source": self.match_source,
            "chain_match_sources": list(self.chain_match_sources),
            "chain_names": list(self.chain_names),
            "accessions": [c.uniprot_accession for c in self.chains],
            "chain1": self.chain1,
            "chain2": self.chain2,
            "is_heterodimer": self.is_heterodimer,
            "is_homodimer": self.is_homodimer,
        }


def _parse_fallback_mode(fallback: bool | str) -> int:
    """Return max allowed fallback rank: 0=exact, 1=genus_fallback, 2=clade_fallback."""
    if isinstance(fallback, bool):
        return 2 if fallback else 0
    tok = str(fallback).strip().lower()
    if tok in ("", "none", "false", "exact"):
        return 0
    if tok in ("genus", "genus_fallback"):
        return 1
    if tok in ("clade", "clade_fallback", "all", "true"):
        return 2
    raise ValueError(f"Unsupported coreceptor fallback={fallback!r}. Expected bool, 'exact', 'genus', or 'clade'.")


def _resolve_vertebrate_clade(species: str | None) -> str | None:
    """Resolve a species string to its finest vertebrate clade label."""
    if not species:
        return None
    clade = get_species_clade(species)
    if clade:
        return clade
    fine = normalize_species(species)
    if fine and fine in _FINE_TO_CLADE:
        return _FINE_TO_CLADE[fine]
    cat = normalize_mhc_species(species)
    if cat:
        return cat
    return None


@lru_cache(maxsize=1)
def _load_coreceptor_index() -> tuple[
    tuple[CoreceptorRecord, ...],
    dict[tuple[str, str], CoreceptorRecord],
    dict[str, str],
    dict[tuple[str, str], CoreceptorRecord],
    dict[tuple[str, str], list[CoreceptorRecord]],
    dict[str, str],
]:
    records: list[CoreceptorRecord] = []
    by_pair: dict[tuple[str, str], CoreceptorRecord] = {}
    species_key_by_token: dict[str, str] = dict(_CORECEPTOR_SPECIES_ALIASES)
    by_genus_receptor: dict[tuple[str, str], CoreceptorRecord] = {}
    by_clade_receptor: dict[tuple[str, str], list[CoreceptorRecord]] = {}
    clade_by_species_key: dict[str, str] = {}

    if not CORECEPTOR_CSV_PATH.exists():
        return (), by_pair, species_key_by_token, by_genus_receptor, by_clade_receptor, clade_by_species_key

    from .datafiles import validate_csv_header

    with CORECEPTOR_CSV_PATH.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        validate_csv_header(
            reader.fieldnames,
            path=CORECEPTOR_CSV_PATH,
            required_columns=("receptor", "species_key", "ectodomain_sequence"),
        )
        for row in reader:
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

            # Index genus representative (preferring reviewed, then first curated reference)
            genus = rec.species.split()[0].casefold() if rec.species else ""
            if genus:
                gk = (genus, rec.receptor)
                existing = by_genus_receptor.get(gk)
                if existing is None or (not existing.is_reviewed and rec.is_reviewed):
                    by_genus_receptor[gk] = rec

            # Index clade buckets (fine clade + coarse species_category)
            clade = _resolve_vertebrate_clade(rec.species) or rec.species_category
            if clade:
                clade_by_species_key[rec.species_key] = clade
                by_clade_receptor.setdefault((clade, rec.receptor), []).append(rec)
            if rec.species_category and rec.species_category != clade:
                by_clade_receptor.setdefault((rec.species_category, rec.receptor), []).append(rec)

    return tuple(records), by_pair, species_key_by_token, by_genus_receptor, by_clade_receptor, clade_by_species_key


def load_coreceptor_table() -> tuple[CoreceptorRecord, ...]:
    """Return all curated MHC-docking coreceptor and innate-receptor entries."""
    return _load_coreceptor_index()[0]


def _normalize_coreceptor_species_query(species: str | None) -> tuple[str | None, str]:
    """Return ``(curated_species_key_or_none, normalized_species_label)``."""
    if not species:
        return None, ""
    _, _, sp_tokens, _, _, _ = _load_coreceptor_index()
    raw = str(species).strip()
    if not raw:
        return None, ""
    for cand in (raw, raw.replace("_", " "), raw.replace("-", " ")):
        hit = sp_tokens.get(cand.casefold())
        if hit is not None:
            return hit, cand.replace("_", " ")
    # Delegate MHC prefixes (HLA, H2, BoLA, SLA, DLA, Mamu, Patr, Gaga, RT1, Dare, ...)
    # and UniProt parenthetical strings to normalize_b2m_species (which uses mhcgnomes).
    norm = normalize_b2m_species(raw)
    if norm:
        hit = sp_tokens.get(norm.casefold())
        if hit is not None:
            return hit, norm
        # Bridge Scyliorhinus torazame <-> Scyliorhinus canicula for generic catshark queries
        genus = norm.split()[0].casefold()
        if raw.strip().casefold() in ("catshark", "cat shark"):
            hit = sp_tokens.get(genus)
            if hit is not None:
                return hit, norm
        return None, norm
    return None, raw.replace("_", " ")


def _normalize_coreceptor_species(species: str | None) -> str | None:
    return _normalize_coreceptor_species_query(species)[0]


def _normalize_receptor_token(token: str) -> str:
    return re.sub(r"[\s/+-]+", "_", token.strip()).lower().strip("_")


def _split_category_query(name: str) -> tuple[str | None, str]:
    """Split a category string such as ``'human_NKG2A_CD94'`` or ``'pig-tailed macaque CD4'`` into ``(species_part, receptor_part)``."""
    raw = str(name or "").strip()
    if not raw:
        return None, ""
    norm = _normalize_receptor_token(raw)
    for suffix in _RECEPTOR_SUFFIX_TOKENS:
        if norm == suffix:
            return None, suffix
        if norm.endswith(f"_{suffix}"):
            # Slice the original raw text to preserve hyphens/spaces in multi-word
            # species names (e.g. "pig-tailed macaque CD4" -> "pig-tailed macaque").
            suffix_parts = suffix.split("_")
            pattern = r"[\s_/+\\-]+" + r"[\s_/+\\-]+".join(re.escape(part) for part in suffix_parts) + r"$"
            m = re.search(pattern, raw, flags=re.IGNORECASE)
            if m is not None:
                sp_part = raw[: m.start()].strip(" _/-+")
            else:
                sp_part = norm[: -(len(suffix) + 1)].strip("_")
            if sp_part:
                return sp_part, suffix
    return None, norm


def _receptor_allowed_for_lineage(gene: str, species_label: str, clade: str | None) -> bool:
    """Enforce evolutionary orthology guardrails before applying taxonomic fallback."""
    genus = species_label.split()[0].casefold() if species_label else ""
    if gene == "CD4" and genus in _GADIFORMES_NO_CD4_GENERA:
        return False
    allowed_clades = _RECEPTOR_ALLOWED_CLADES.get(gene)
    if allowed_clades is not None:
        if clade is None or clade not in allowed_clades:
            return False
    return True


def _lookup_chain_with_fallback(
    gene: str,
    sp_key: str | None,
    species_label: str,
    max_rank: int,
) -> tuple[CoreceptorRecord | None, str]:
    """Resolve one receptor chain with opt-in genus / clade fallback and provenance."""
    _, by_pair, _, by_genus_rec, by_clade_rec, clade_by_sp_key = _load_coreceptor_index()

    # 1. Exact curated species entry
    if sp_key is not None:
        exact = by_pair.get((sp_key, gene))
        if exact is not None:
            return exact, "exact"

    if max_rank < 1:
        return None, ""

    # Determine normalized Latin label + vertebrate clade for fallback
    resolved_label = species_label
    if sp_key is not None and not resolved_label:
        resolved_label = sp_key.replace("_", " ")
    # If sp_key is known, recover its canonical Latin species name for genus/clade resolution
    if sp_key is not None:
        for (k, _), rec in by_pair.items():
            if k == sp_key:
                resolved_label = rec.species
                break

    clade = (clade_by_sp_key.get(sp_key) if sp_key else None) or _resolve_vertebrate_clade(resolved_label)
    if not _receptor_allowed_for_lineage(gene, resolved_label, clade):
        return None, ""

    # 2. Same biological genus fallback
    genus = resolved_label.split()[0].casefold() if resolved_label else ""
    if genus and not genus.endswith("sp."):
        genus_hit = by_genus_rec.get((genus, gene))
        if genus_hit is not None:
            return genus_hit, "genus_fallback"

    if max_rank < 2 or not clade:
        return None, ""

    # 3. Same vertebrate clade fallback (preferring canonical clade representatives)
    for pref_key in _CLADE_REPRESENTATIVES.get(clade, ()):
        hit = by_pair.get((pref_key, gene))
        if hit is not None:
            return hit, "clade_fallback"

    clade_candidates = by_clade_rec.get((clade, gene), [])
    if clade_candidates:
        ordered = sorted(clade_candidates, key=lambda r: (not r.is_reviewed, r.species_key))
        return ordered[0], "clade_fallback"

    # For strictly mammalian NK receptors (KLRD1/KLRC1/KLRC2), fall back across mammalian clades
    # if the specific mammal sub-clade (e.g. carnivore/bat) lacks a curated KLRC1/KLRC2 entry.
    if gene in ("KLRD1", "KLRC1", "KLRC2") and clade in _MAMMAL_CLADES:
        for mammal_key in ("human", "cattle", "mouse", "macaque"):
            hit = by_pair.get((mammal_key, gene))
            if hit is not None:
                return hit, "clade_fallback"

    return None, ""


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
    *,
    fallback: bool | str = False,
) -> CoreceptorRecord | None:
    """Look up a single curated receptor chain (:class:`CoreceptorRecord`).

    Accepts either ``lookup_coreceptor("CD8A", "human")`` or a combined
    category string such as ``lookup_coreceptor("mouse_CD4")``.

    Parameters
    ----------
    receptor : str
        Receptor symbol/alias or ``"<species>_<receptor>"`` category string.
    species : str, optional
        Species name, alias, or ``mhcgnomes`` MHC prefix.
    fallback : bool or str, optional
        Taxonomic fallback mode when no exact species entry exists:
        ``False`` / ``"exact"`` (default), ``"genus"`` / ``"genus_fallback"``,
        or ``True`` / ``"clade"`` / ``"clade_fallback"``.
    """
    if not receptor:
        return None
    max_rank = _parse_fallback_mode(fallback)

    sp_input = species
    rec_token = _normalize_receptor_token(receptor)
    if sp_input is None:
        sp_part, rec_part = _split_category_query(receptor)
        sp_input = sp_part
        rec_token = rec_part

    if not sp_input:
        return None
    canonical_gene = RECEPTOR_ALIASES.get(rec_token)
    if canonical_gene is None:
        return None

    sp_key, sp_label = _normalize_coreceptor_species_query(sp_input)
    rec, _ = _lookup_chain_with_fallback(canonical_gene, sp_key, sp_label, max_rank)
    return rec


def resolve_coreceptor(
    name: str,
    *,
    species: str | None = None,
    fallback: bool | str = False,
) -> CoreceptorComplex:
    """Resolve a user-facing receptor category name to canonical ectodomain sequence(s).

    Supports monomeric receptors (``"mouse_CD4"``, ``"human_LAG3"``,
    ``"human_KIR2DL2"``, ``"human_KIR2DL3"``, ``"human_KIR2DS2"``,
    ``"human_KIR3DL1"``, ``"human_KIR3DS1"``, ``"human_LILRB1"``) and dimeric
    complexes (``"human_CD8ab"``, ``"human_CD8aa"``, ``"shark_CD8"``,
    ``"human_NKG2A_CD94"``, ``"human_NKG2C_CD94"``), as well as separate
    ``resolve_coreceptor("CD8ab", species="Mus musculus")`` calls.

    Parameters
    ----------
    name : str
        Category name (e.g. ``"human_CD8ab"``, ``"Acrocephalus schoenobaenus CD8ab"``)
        or receptor token when *species* is provided separately.
    species : str, optional
        Species name, common alias, or ``mhcgnomes`` prefix.
    fallback : bool or str, optional
        Opt-in taxonomic fallback for species lacking an exact curated entry:
        ``False`` / ``"exact"`` (default), ``"genus"`` (same biological genus),
        or ``True`` / ``"clade"`` (genus then vertebrate clade, respecting
        lineage-specific losses such as Atlantic cod ``CD4`` and non-primate ``KIR``).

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

    max_rank = _parse_fallback_mode(fallback)

    if species is not None:
        sp_input = str(species).strip()
        rec_token = _normalize_receptor_token(raw)
        if not sp_input:
            raise KeyError(f"Empty species for coreceptor query {raw!r}")
    else:
        sp_part, rec_token = _split_category_query(raw)
        if sp_part is None:
            raise KeyError(f"Coreceptor query {raw!r} must include a species prefix (e.g. 'human_CD8ab') or pass species=...")
        sp_input = sp_part

    sp_key, sp_label = _normalize_coreceptor_species_query(sp_input)
    if sp_key is None and max_rank == 0:
        raise KeyError(f"Unknown coreceptor species {sp_input!r} in query {raw!r}")

    # Resolve receptor / complex token into ordered canonical gene symbols.
    if rec_token == "cd8":
        rec_a, src_a = _lookup_chain_with_fallback("CD8A", sp_key, sp_label, max_rank)
        rec_b, src_b = _lookup_chain_with_fallback("CD8B", sp_key, sp_label, max_rank)
        if rec_a is not None and rec_b is not None:
            complex_label = "CD8ab"
            resolved_pairs = [(rec_a, src_a), (rec_b, src_b)]
        elif rec_a is not None:
            complex_label = "CD8aa"
            resolved_pairs = [(rec_a, src_a), (rec_a, src_a)]
        elif rec_b is not None:
            complex_label = "CD8B"
            resolved_pairs = [(rec_b, src_b)]
        else:
            raise KeyError(f"No CD8 coreceptor sequences curated for species {sp_input!r} (query={raw!r})")
    elif rec_token in COMPLEX_SPECS:
        complex_label, genes = COMPLEX_SPECS[rec_token]
        resolved_pairs = []
        for gene in genes:
            rec_hit, src = _lookup_chain_with_fallback(gene, sp_key, sp_label, max_rank)
            if rec_hit is None:
                raise KeyError(f"Missing curated {gene} chain for {sp_input!r} while resolving {raw!r}")
            resolved_pairs.append((rec_hit, src))
    elif rec_token in RECEPTOR_ALIASES:
        gene = RECEPTOR_ALIASES[rec_token]
        rec_hit, src = _lookup_chain_with_fallback(gene, sp_key, sp_label, max_rank)
        if rec_hit is None:
            raise KeyError(f"No curated {gene} ortholog for species {sp_input!r} (query={raw!r})")
        complex_label = rec_hit.receptor_alias or gene
        resolved_pairs = [(rec_hit, src)]
    else:
        raise KeyError(f"Unrecognized coreceptor/receptor token {rec_token!r} in query {raw!r}")

    chains = tuple(pair[0] for pair in resolved_pairs)
    chain_sources = tuple(pair[1] for pair in resolved_pairs)
    combined_source = max(chain_sources, key=lambda s: _MATCH_SOURCE_RANK.get(s, 0))
    # For mixed-fallback heterodimers (e.g., chain 0 fell back while chain 1 matched exact),
    # prefer the most specific (lowest fallback-rank) chain for complex-level species metadata.
    primary = min(resolved_pairs, key=lambda pair: _MATCH_SOURCE_RANK.get(pair[1], 0))[0]
    queried_sp = sp_label or primary.species
    return CoreceptorComplex(
        query=raw,
        name=f"{primary.species_key}_{complex_label}",
        species_key=primary.species_key,
        species=primary.species,
        species_category=primary.species_category,
        chains=chains,
        chain_names=tuple(c.receptor_alias or c.receptor for c in chains),
        sequences=tuple(c.ectodomain_sequence for c in chains),
        match_source=combined_source,
        chain_match_sources=chain_sources,
        queried_species=queried_sp,
    )


def get_coreceptor_sequences(
    name: str,
    *,
    species: str | None = None,
    fallback: bool | str = False,
) -> tuple[str, ...]:
    """Return mature ectodomain amino-acid sequence tuple for *name*."""
    return resolve_coreceptor(name, species=species, fallback=fallback).sequences


def available_coreceptor_categories() -> Mapping[str, tuple[str, ...]]:
    """Return a mapping of ``species_key -> tuple of curated receptor aliases``."""
    grouped: dict[str, list[str]] = {}
    for rec in load_coreceptor_table():
        grouped.setdefault(rec.species_key, []).append(rec.receptor_alias or rec.receptor)
    return {k: tuple(v) for k, v in grouped.items()}
