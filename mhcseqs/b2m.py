"""Curated vertebrate beta-2-microglobulin (B2M) reference table and alias resolver.

Provides O(1) lookup of canonical full-length and mature B2M sequences across
jawed vertebrates, normalizing genus-level aliases (e.g. ``Sus sp.`` ->
``Sus scrofa``, ``Bos sp.`` -> ``Bos taurus``, ``Canis sp.`` ->
``Canis lupus familiaris``), UniProt parenthetical common names (e.g.
``Mus musculus (Mouse)`` -> ``Mus musculus``), ``mhcgnomes`` MHC species
prefixes (e.g. ``HLA``, ``H2``, ``BoLA``, ``SLA``, ``DLA``, ``Gaga``,
``Mamu``, ``Mafa``, ``Patr``, ``Gogo``, ``Ptal``), and common names.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Mapping

import mhcgnomes

from .species import extract_latin_binomial, get_latin_name

B2M_CSV_PATH = Path(__file__).resolve().parent / "b2m_sequences.csv"

# Genus-level taxon labels (as emitted by IPD-MHC / mhcgnomes) -> canonical
# representative species present in b2m_sequences.csv.
GENUS_SPECIES_ALIASES: dict[str, str] = {
    "sus sp.": "Sus scrofa",
    "bos sp.": "Bos taurus",
    "canis sp.": "Canis lupus familiaris",
    "felis sp.": "Felis catus",
    "equus sp.": "Equus caballus",
    "ovis sp.": "Ovis aries",
    "capra sp.": "Capra hircus",
    "mus sp.": "Mus musculus",
    "rattus sp.": "Rattus norvegicus",
    "gallus sp.": "Gallus gallus",
    "macaca sp.": "Macaca mulatta",
    "pan sp.": "Pan troglodytes",
    "gorilla sp.": "Gorilla gorilla",
    "pongo sp.": "Pongo abelii",
    "papio sp.": "Papio anubis",
    "chlorocebus sp.": "Chlorocebus sabaeus",
    "callithrix sp.": "Callithrix jacchus",
    "salmo sp.": "Salmo salar",
    "danio sp.": "Danio rerio",
    "gadus sp.": "Gadus morhua",
    "xenopus sp.": "Xenopus laevis",
    "pteropus sp.": "Pteropus alecto",
    "scyliorhinus sp.": "Scyliorhinus torazame",
    "ginglymostoma sp.": "Ginglymostoma cirratum",
    "carcharhinus sp.": "Carcharhinus plumbeus",
}

# Common names, subspecies, and evolutionary-reference shorthands -> canonical
# species name in b2m_sequences.csv.
COMMON_SPECIES_ALIASES: dict[str, str] = {
    "human": "Homo sapiens",
    "mouse": "Mus musculus",
    "house mouse": "Mus musculus",
    "murine": "Mus musculus",
    "rat": "Rattus norvegicus",
    "cattle": "Bos taurus",
    "cow": "Bos taurus",
    "bovine": "Bos taurus",
    "pig": "Sus scrofa",
    "swine": "Sus scrofa",
    "porcine": "Sus scrofa",
    "horse": "Equus caballus",
    "equine": "Equus caballus",
    "sheep": "Ovis aries",
    "ovine": "Ovis aries",
    "goat": "Capra hircus",
    "caprine": "Capra hircus",
    "dog": "Canis lupus familiaris",
    "canine": "Canis lupus familiaris",
    "canis lupus": "Canis lupus familiaris",
    "cat": "Felis catus",
    "feline": "Felis catus",
    "chicken": "Gallus gallus",
    "chimp": "Pan troglodytes",
    "chimpanzee": "Pan troglodytes",
    "gorilla": "Gorilla gorilla",
    "gorilla gorilla gorilla": "Gorilla gorilla",
    "rhesus": "Macaca mulatta",
    "rhesus macaque": "Macaca mulatta",
    "macaque": "Macaca mulatta",
    "cynomolgus": "Macaca fascicularis",
    "cynomolgus macaque": "Macaca fascicularis",
    "cyno": "Macaca fascicularis",
    "pigtail macaque": "Macaca nemestrina",
    "pig-tailed macaque": "Macaca nemestrina",
    "pig tailed macaque": "Macaca nemestrina",
    "baboon": "Papio anubis",
    "marmoset": "Callithrix jacchus",
    "african green monkey": "Chlorocebus sabaeus",
    "vervet": "Chlorocebus sabaeus",
    "orangutan": "Pongo abelii",
    "pongo pygmaeus": "Pongo abelii",
    "panda": "Ailuropoda melanoleuca",
    "giant panda": "Ailuropoda melanoleuca",
    "black flying fox": "Pteropus alecto",
    "fruit bat": "Pteropus alecto",
    "bat": "Pteropus alecto",
    "rabbit": "Oryctolagus cuniculus",
    "guinea pig": "Cavia porcellus",
    "hamster": "Mesocricetus auratus",
    "golden hamster": "Mesocricetus auratus",
    "syrian hamster": "Mesocricetus auratus",
    "tasmanian devil": "Sarcophilus harrisii",
    "devil": "Sarcophilus harrisii",
    "opossum": "Monodelphis domestica",
    "koala": "Phascolarctos cinereus",
    "platypus": "Ornithorhynchus anatinus",
    "xenopus": "Xenopus laevis",
    "frog": "Xenopus laevis",
    "african clawed frog": "Xenopus laevis",
    "western clawed frog": "Xenopus tropicalis",
    "salmon": "Salmo salar",
    "atlantic salmon": "Salmo salar",
    "zebrafish": "Danio rerio",
    "gibel carp": "Carassius gibelio",
    "prussian carp": "Carassius gibelio",
    "cagi": "Carassius gibelio",
    "cod": "Gadus morhua",
    "atlantic cod": "Gadus morhua",
    "shark": "Ginglymostoma cirratum",
    "nurse shark": "Ginglymostoma cirratum",
    "catshark": "Scyliorhinus torazame",
    "cat shark": "Scyliorhinus torazame",
    "cloudy catshark": "Scyliorhinus torazame",
    "sandbar shark": "Carcharhinus plumbeus",
    "elephant shark": "Callorhinchus milii",
    "ghostshark": "Callorhinchus milii",
    "ghost shark": "Callorhinchus milii",
    "skate": "Rostroraja eglanteria",
    "clearnose skate": "Rostroraja eglanteria",
}


@dataclass(frozen=True, slots=True)
class B2MRecord:
    """One curated beta-2-microglobulin reference entry."""

    species_key: str
    species: str
    organism: str
    organism_id: str
    species_category: str
    uniprot_accession: str
    sequence: str
    signal_end: int = 0
    is_fragment: bool = False
    signal_evidence: str = ""
    signal_evidence_source: str = ""

    @property
    def allele(self) -> str:
        """Canonical catalog allele identifier (``B2M_<species_key>``)."""
        return f"B2M_{self.species_key}"

    @property
    def mature_sequence(self) -> str:
        """Mature B2M sequence (with signal peptide stripped when known)."""
        if self.signal_end > 0 and self.signal_end < len(self.sequence):
            return self.sequence[self.signal_end :]
        return self.sequence


def _strip_parenthetical(raw: str) -> str:
    return raw.split("(", 1)[0].strip()


def normalize_b2m_species(species: str | None) -> str:
    """Normalize a species name, genus alias, common name, or MHC prefix for B2M lookup.

    Examples
    --------
    >>> normalize_b2m_species("Sus sp.")
    'Sus scrofa'
    >>> normalize_b2m_species("Bos sp.")
    'Bos taurus'
    >>> normalize_b2m_species("Canis sp.")
    'Canis lupus familiaris'
    >>> normalize_b2m_species("Mus musculus (Mouse)")
    'Mus musculus'
    >>> normalize_b2m_species("Gallus gallus (Chicken)")
    'Gallus gallus'
    """
    if not species:
        return ""
    raw = str(species).strip()
    if not raw:
        return ""

    # Strip optional "B2M_" prefix (e.g. "B2M_human", "B2M_danio_rerio")
    if raw.lower().startswith("b2m_"):
        raw = raw[4:].strip()
    if not raw:
        return ""

    head = _strip_parenthetical(raw)
    head_spaced = head.replace("_", " ").strip()
    head_cf = head_spaced.casefold()
    head_nohyphen_cf = head_spaced.replace("-", " ").casefold()

    for lookup_key in (head_cf, head_nohyphen_cf):
        if lookup_key in GENUS_SPECIES_ALIASES:
            return GENUS_SPECIES_ALIASES[lookup_key]
        if lookup_key in COMMON_SPECIES_ALIASES:
            return COMMON_SPECIES_ALIASES[lookup_key]

    # Try mhcgnomes species / MHC prefix resolution (HLA, H2, BoLA, SLA, DLA, Mamu, ...)
    for candidate in (head, head_spaced, raw):
        sp_obj = mhcgnomes.Species.get(candidate)
        if sp_obj is not None and sp_obj.name:
            name = str(sp_obj.name).strip()
            name_cf = name.casefold()
            if name_cf in GENUS_SPECIES_ALIASES:
                return GENUS_SPECIES_ALIASES[name_cf]
            if name_cf in COMMON_SPECIES_ALIASES:
                return COMMON_SPECIES_ALIASES[name_cf]
            return name

    # Check species.py latin normalization before blindly assuming any 2-word
    # alphabetic string is a Latin binomial (e.g. "House mouse" -> "Mus musculus").
    latin = get_latin_name(head_spaced)
    if latin and latin.casefold() != head_cf:
        latin_cf = latin.casefold()
        if latin_cf in GENUS_SPECIES_ALIASES:
            return GENUS_SPECIES_ALIASES[latin_cf]
        if latin_cf in COMMON_SPECIES_ALIASES:
            return COMMON_SPECIES_ALIASES[latin_cf]
        return latin

    # Fall back to two-word scientific name
    parts = head_spaced.split()
    if len(parts) >= 2 and parts[0][:1].isalpha() and parts[1][:1].isalpha():
        binomial = f"{parts[0].capitalize()} {parts[1].lower()}"
        bin_cf = binomial.casefold()
        if bin_cf in GENUS_SPECIES_ALIASES:
            return GENUS_SPECIES_ALIASES[bin_cf]
        if bin_cf in COMMON_SPECIES_ALIASES:
            return COMMON_SPECIES_ALIASES[bin_cf]
        if len(parts) >= 3:
            trinomial = f"{binomial} {parts[2].lower()}"
            if trinomial.casefold() in COMMON_SPECIES_ALIASES:
                return COMMON_SPECIES_ALIASES[trinomial.casefold()]
        return binomial

    if latin:
        latin_cf = latin.casefold()
        if latin_cf in GENUS_SPECIES_ALIASES:
            return GENUS_SPECIES_ALIASES[latin_cf]
        if latin_cf in COMMON_SPECIES_ALIASES:
            return COMMON_SPECIES_ALIASES[latin_cf]
        return latin
    return head_spaced


@lru_cache(maxsize=1)
def _load_b2m_index() -> tuple[dict[str, B2MRecord], dict[str, B2MRecord], dict[str, B2MRecord]]:
    by_key: dict[str, B2MRecord] = {}
    by_token: dict[str, B2MRecord] = {}
    by_genus: dict[str, B2MRecord] = {}

    if not B2M_CSV_PATH.exists():
        return by_key, by_token, by_genus

    from .datafiles import validate_csv_header

    with B2M_CSV_PATH.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        validate_csv_header(
            reader.fieldnames,
            path=B2M_CSV_PATH,
            required_columns=("species_key", "sequence"),
        )
        for row in reader:
            key = (row.get("species_key") or "").strip()
            seq = (row.get("sequence") or "").strip()
            if not key or not seq:
                continue
            organism = (row.get("organism") or "").strip() or key
            latin = get_latin_name(organism)
            sp_end_raw = (row.get("signal_end") or "").strip()
            sp_end = int(sp_end_raw) if sp_end_raw.isdigit() else 0
            rec = B2MRecord(
                species_key=key,
                species=latin,
                organism=organism,
                organism_id=(row.get("organism_id") or "").strip(),
                species_category=(row.get("species_category") or "").strip(),
                uniprot_accession=(row.get("uniprot_accession") or "").strip(),
                sequence=seq,
                signal_end=sp_end,
                is_fragment=(row.get("is_fragment") or "").strip().lower() == "true",
                signal_evidence=(row.get("signal_evidence") or "").strip(),
                signal_evidence_source=(row.get("signal_evidence_source") or "").strip(),
            )
            by_key[key] = rec

            exact_tokens = [
                key,
                key.replace("_", " "),
                rec.allele,
                rec.species,
                rec.organism,
                _strip_parenthetical(rec.organism),
                rec.uniprot_accession,
            ]
            for tok in exact_tokens:
                norm = tok.strip().casefold()
                if norm and norm not in by_token:
                    by_token[norm] = rec

            genus = extract_latin_binomial(rec.species).split()[0].casefold() if rec.species else ""
            if genus:
                existing = by_genus.get(genus)
                # Prefer non-fragment entries with signal_end as the genus representative
                if existing is None or (existing.is_fragment and not rec.is_fragment):
                    by_genus[genus] = rec

        # Register truncated binomial aliases in a second pass so exact species rows
        # (e.g. "Anas platyrhynchos") are never shadowed by earlier subspecies rows
        # ("Anas platyrhynchos platyrhynchos").
        for rec in by_key.values():
            binomial = extract_latin_binomial(rec.species).strip().casefold()
            if binomial and binomial not in by_token:
                by_token[binomial] = rec

    # Ensure explicit genus aliases win as genus representatives
    for genus_label, target_species in GENUS_SPECIES_ALIASES.items():
        genus_word = genus_label.split()[0].casefold()
        hit = by_token.get(target_species.casefold())
        if hit is not None:
            by_genus[genus_word] = hit

    return by_key, by_token, by_genus


def load_b2m_table() -> Mapping[str, B2MRecord]:
    """Return the bundled B2M reference table keyed by ``species_key``."""
    return dict(_load_b2m_index()[0])


def lookup_b2m(
    species: str | None,
    *,
    allow_genus_fallback: bool = False,
) -> B2MRecord | None:
    """Look up a curated :class:`B2MRecord` for *species*.

    Accepts Latin names, UniProt parenthetical strings (``Mus musculus (Mouse)``),
    genus-level ``sp.`` labels (``Sus sp.``, ``Bos sp.``, ``Canis sp.``),
    ``mhcgnomes`` MHC prefixes (``HLA``, ``H2``, ``BoLA``, ``DLA``, ``Mamu``),
    common names (``"human"``, ``"mouse"``, ``"zebrafish"``, ``"nurse shark"``),
    ``B2M_<key>`` tokens, or UniProt accessions.

    Parameters
    ----------
    species : str
        Species identifier, alias, MHC prefix, or B2M accession.
    allow_genus_fallback : bool, optional
        When True and no exact/aliased species entry exists, fall back to a
        curated B2M entry from the same biological genus (e.g.
        ``Scyliorhinus canicula`` -> ``Scyliorhinus torazame``).
    """
    if not species:
        return None
    raw = str(species).strip()
    if not raw:
        return None

    _, by_token, by_genus = _load_b2m_index()

    # 1. Direct token match (species_key, B2M_<key>, UniProt accession, exact organism)
    direct = by_token.get(raw.casefold())
    if direct is not None:
        return direct

    # 2. Normalized canonical species match
    normalized = normalize_b2m_species(raw)
    if normalized:
        hit = by_token.get(normalized.casefold())
        if hit is not None:
            return hit
        binomial = extract_latin_binomial(normalized)
        if binomial:
            hit = by_token.get(binomial.casefold())
            if hit is not None:
                return hit

    # 3. Optional same-genus fallback (e.g. Scyliorhinus canicula -> Scyliorhinus torazame)
    if allow_genus_fallback and normalized:
        parts = normalized.split()
        if parts:
            genus = parts[0].casefold()
            if genus in by_genus:
                return by_genus[genus]

    return None


def get_b2m_sequence(
    species: str | None,
    *,
    mature: bool = True,
    allow_genus_fallback: bool = False,
) -> str | None:
    """Return the B2M amino-acid sequence for *species*, or ``None`` if unavailable."""
    rec = lookup_b2m(species, allow_genus_fallback=allow_genus_fallback)
    if rec is None:
        return None
    return rec.mature_sequence if mature else rec.sequence
