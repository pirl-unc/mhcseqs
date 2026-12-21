"""Allele name parsing and normalization via mhcgnomes.

Provides functions to parse MHC allele names from FASTA headers, normalize them
to canonical two-field resolution, and infer gene/class/species metadata.

Ported from presto/data/allele_resolver.py.
"""

from __future__ import annotations

import re
from functools import lru_cache
from typing import Any, Optional

import mhcgnomes
from mhcgnomes.result import Result as MhcgnomesResult

from .species import full_species_name_alias, normalize_mhc_species

# ---------------------------------------------------------------------------
# MHC class normalization
# ---------------------------------------------------------------------------

_MHC_CLASS_I_ALIASES = {
    "I",
    "IA",  # mhcgnomes subclass "Ia" (class I alpha), NOT mouse I-A
    "IB",  # mhcgnomes subclass "Ib" (class I beta / non-classical)
    "IC",
    "ID",
    "CLASSI",
    "CLASS-I",
    "CLASSIA",
    "CLASSIB",
    "CLASSIC",
    "MHCI",
    "MHC-I",
    "MHCIA",
    "MHCIB",
    "MHCIC",
}
_MHC_CLASS_II_ALIASES = {
    "II",
    "IIA",
    "IIB",
    "CLASSII",
    "CLASS-II",
    "CLASSIIA",
    "CLASSIIB",
    "MHCII",
    "MHC-II",
    "MHCIIA",
    "MHCIIB",
}
_NON_CLASS_LOCUS_TOKENS = frozenset({"I-A", "I-E", "III", "CLASSIII", "CLASS-III", "MHCIII", "MHC-III"})

MOLECULE_RESULT_TYPES = (
    mhcgnomes.Allele,
    mhcgnomes.AccessionedAllele,
    mhcgnomes.Gene,
    mhcgnomes.AlleleWithoutGene,
    mhcgnomes.Pair,
)
MOLECULE_AND_SEROTYPE_RESULT_TYPES = (*MOLECULE_RESULT_TYPES, mhcgnomes.Serotype)


def normalize_mhc_class(value: Optional[str], default: Optional[str] = None) -> Optional[str]:
    """Normalize MHC class labels to canonical "I" / "II"."""
    if value is None:
        return default
    raw_upper = str(value).strip().upper()
    if not raw_upper:
        return default
    if raw_upper in _NON_CLASS_LOCUS_TOKENS:
        return default
    normalized = raw_upper.replace("_", "").replace(" ", "").replace("/", "").replace("*", "")
    if normalized in _NON_CLASS_LOCUS_TOKENS:
        return default
    if normalized in _MHC_CLASS_I_ALIASES:
        return "I"
    if normalized in _MHC_CLASS_II_ALIASES:
        return "II"
    return default


# ---------------------------------------------------------------------------
# mhcgnomes delegation
# ---------------------------------------------------------------------------


def is_generated_short_prefix(candidate: str, parsed: Any) -> bool:
    """Return whether *candidate* uses a mechanically truncated mhcgnomes prefix.

    Full scientific-name aliases (``HomoSapiens``, ``CyanistesCaeruleus``,
    ``CanisLupusFamiliaris``) and source-attested MHC prefixes (``HLA``,
    ``Mamu``, ``Acsi``) return ``False``. Mechanically truncated derived
    prefixes such as 4+4 shorthands (``CyanCaer``, ``HomoSapi``) return ``True``.
    """
    species = getattr(parsed, "species", None)
    species_name = getattr(species, "name", None)
    sep_positions = [pos for pos in (candidate.find("-"), candidate.find("*"), candidate.find(" ")) if pos > 0]
    if not species_name or not sep_positions:
        return False

    prefix = candidate[: min(sep_positions)]
    normalized_prefix = re.sub(r"[^A-Za-z0-9]+", "", prefix).casefold()
    full_species_compact = re.sub(r"[^A-Za-z0-9]+", "", species_name).casefold()
    if normalized_prefix in (full_species_name_alias(species_name).casefold(), full_species_compact):
        return False

    return bool(mhcgnomes.species.prefix_is_derived_for(prefix, species_name))


def parse_allele_name(
    allele: Optional[str],
    *,
    species: Optional[str] = None,
    require_explicit_species: bool = False,
    allow_serotypes: bool = False,
) -> Optional[Any]:
    """Parse an allele string with mhcgnomes.

    Parameters
    ----------
    allele : str
        Allele name to parse (e.g. "HLA-A*02:01", "Crpo-UA", "H2-Kb").
    species : str, optional
        Latin binomial of the species (e.g. "Homo sapiens", "Crocodylus porosus").
        When provided, passed to mhcgnomes as the ``species`` parameter so the
        parser can validate and disambiguate the allele for that organism.
    require_explicit_species : bool, optional
        Reject names whose species was inferred or supplied only by a parser
        default. This is useful for validating untrusted curation inputs.
    allow_serotypes : bool, optional
        When True, also accept ``mhcgnomes.Serotype`` results (for example
        ``"HLA-A2"`` or ``"B27"``) explicitly as serotypes instead of
        rejecting them.
    """
    if not allele:
        return None
    raw = str(allele).strip()
    if not raw:
        return None

    result_types = MOLECULE_AND_SEROTYPE_RESULT_TYPES if allow_serotypes else MOLECULE_RESULT_TYPES
    kwargs: dict[str, Any] = {
        "required_result_types": result_types,
        "raise_on_error": False,
        "require_explicit_species": require_explicit_species,
    }
    if species:
        kwargs["species"] = species
    elif require_explicit_species:
        # Keep strict provenance available without changing the ordinary
        # mhcgnomes behavior where a bare allele such as A*02:01 means HLA.
        kwargs["default_species"] = None

    parsed = mhcgnomes.parse(raw, **kwargs)
    if parsed is not None and is_generated_short_prefix(raw, parsed):
        return None
    return parsed


def canonical_species_prefix(species: Any) -> str:
    """Return the canonical parseable species prefix for an mhcgnomes ``Species``.

    Prefers the species' source-attested ``mhc_prefix`` (e.g. ``HLA``, ``H2``,
    ``Gaga``, ``Mamu``, ``Mafa``, ``Patr``, ``Saha``, ``FLA``, ``Rano``,
    ``BoLA``, ``DLA``, ``SLA``, ``RT1``) whenever it is not a mechanically
    derived shorthand (or is a genus-level ``"<Genus> sp."`` taxon) and
    round-trips unambiguously through ``mhcgnomes.Species.get()``.

    For species whose ``mhc_prefix`` is a mechanically generated shorthand
    (e.g. ``Cyanistes caeruleus`` -> ``CyanCaer``, ``Anas platyrhynchos`` ->
    ``AnasPlat``), falls back to the full binomial CamelCase alias
    (``CyanistesCaeruleus``, ``AnasPlatyrhynchos``) so generated abbreviations
    never leak into canonical identifiers.
    """
    if species is None:
        return ""
    species_name = getattr(species, "name", None) or ""
    mhc_prefix = getattr(species, "mhc_prefix", None)
    if mhc_prefix:
        prefix_str = str(mhc_prefix)
        is_derived = bool(species_name and mhcgnomes.species.prefix_is_derived_for(prefix_str, species_name))
        if not is_derived or species_name.endswith(" sp."):
            roundtrip = mhcgnomes.Species.get(prefix_str)
            if roundtrip is not None and roundtrip.name == species_name:
                return prefix_str
    species_alias = full_species_name_alias(species_name)
    if species_alias and species_name:
        roundtrip = mhcgnomes.Species.get(species_alias)
        if roundtrip is not None and roundtrip.name == species_name:
            return species_alias
    if mhc_prefix:
        return str(mhc_prefix)
    return species_alias


def canonical_allele_name(parsed: Any, allele_fields: Optional[int] = None) -> str:
    """Render an mhcgnomes parse result as an mhcseqs canonical allele name.

    Uses the species' source-attested canonical MHC prefix (e.g. ``HLA``,
    ``H2``, ``Gaga``, ``Mamu``, ``Saha``, ``FLA``, ``BoLA``, ``DLA``, ``SLA``)
    when available, falling back to the full binomial alias (e.g.
    ``AnasPlatyrhynchos``, ``CyanistesCaeruleus``) for species that only have
    a mechanically derived shorthand in mhcgnomes.

    Parameters
    ----------
    parsed : mhcgnomes result
        Object returned by :func:`parse_allele_name` (an mhcgnomes ``Allele``,
        ``Gene``, ``AlleleWithoutGene``, ``Pair``, or ``Serotype``).
    allele_fields : int, optional
        When given, restrict the allele to this many fields (minimum 1)
        using mhcgnomes ``restrict_allele_fields`` before rendering.

    Returns
    -------
    str
        ``"<CanonicalSpeciesPrefix>-<name without species>"`` when a parseable
        prefix and non-empty body are available; otherwise mhcgnomes' own
        ``to_string()``.
    """
    if allele_fields is not None:
        target_fields = max(1, int(allele_fields))
        parsed = parsed.restrict_allele_fields(target_fields)

    species_prefix = canonical_species_prefix(getattr(parsed, "species", None))
    if species_prefix:
        body = str(parsed.to_string(include_species=False))
        if body:
            return f"{species_prefix}-{body}"
    return str(parsed.to_string())


@lru_cache(maxsize=4096)
def _resolve_species_and_gene(species: str, gene_token: str) -> tuple[Optional[mhcgnomes.Species], Optional[mhcgnomes.Gene]]:
    """Resolve and cache an mhcgnomes ``(Species, Gene | None)`` pair."""
    sp_obj = mhcgnomes.Species.get(species)
    if sp_obj is None:
        return None, None
    gene_obj = None
    if gene_token and not gene_token.startswith("~"):
        parsed_gene = parse_allele_name(gene_token, species=sp_obj.name)
        if isinstance(parsed_gene, mhcgnomes.Gene) and parsed_gene.species == sp_obj:
            gene_obj = parsed_gene
        elif parsed_gene is not None:
            candidate_gene = getattr(parsed_gene, "gene", None)
            if isinstance(candidate_gene, mhcgnomes.Gene) and candidate_gene.species == sp_obj:
                gene_obj = candidate_gene
    return sp_obj, gene_obj


def build_accessioned_allele(
    *,
    species: str,
    accession_source: str,
    accession: str,
    gene: Optional[str] = None,
    mhc_class: Optional[str] = None,
) -> Optional[mhcgnomes.AccessionedAllele]:
    """Construct a validated ``mhcgnomes.AccessionedAllele`` from sequence metadata.

    When *gene* resolves to an ontology ``mhcgnomes.Gene`` belonging to *species*
    and compatible with *mhc_class*, returns a gene-qualified accessioned allele
    (rendering as ``<SpeciesPrefix>-<Gene>*<source>:<accession>``). Otherwise
    returns a gene-less accessioned allele (rendering as
    ``<SpeciesPrefix>-<source>:<accession>`` with ``mhc_class`` preserved as
    structured metadata).
    """
    if not species or not accession:
        return None
    sp_obj, gene_obj = _resolve_species_and_gene(species.strip(), (gene or "").strip())
    if sp_obj is None:
        return None

    mc = normalize_mhc_class(mhc_class)
    if mc not in ("I", "II"):
        mc = None

    if gene_obj is not None:
        accessioned = mhcgnomes.AccessionedAllele.get(
            sp_obj,
            accession_source,
            accession,
            gene=gene_obj,
            mhc_class=mc,
        )
        if accessioned is not None:
            return accessioned

    return mhcgnomes.AccessionedAllele.get(
        sp_obj,
        accession_source,
        accession,
        gene=None,
        mhc_class=mc,
    )


def normalize_allele_name(name: str) -> str:
    """Normalize an allele name to canonical two-field protein resolution.

    Examples:
        "HLA-A*02:01" -> "HLA-A*02:01"
        "A*02:01" -> "HLA-A*02:01"
        "A0201" -> "HLA-A*02:01"
        "HLA-A*02:01:01:02L" -> "HLA-A*02:01L"
    """
    parsed = parse_allele_name(name)
    if parsed is None:
        raise ValueError(f"mhcgnomes failed to parse allele: {name!r}")
    return canonical_allele_name(parsed, allele_fields=2)


def infer_gene(allele: Optional[str]) -> Optional[str]:
    """Extract gene name from allele via mhcgnomes (e.g. "A", "DRB1")."""
    if not allele:
        return None
    parsed = parse_allele_name(allele)
    gene = getattr(parsed, "gene", None)
    if gene is not None and gene.name:
        return str(gene.name).upper()
    return None


def infer_mhc_class(allele: Optional[str], *, species: Optional[str] = None) -> Optional[str]:
    """Infer MHC class ("I" or "II") from allele name via mhcgnomes.

    Uses ``parse_gene_class()`` first (species-aware classification), then
    falls back to full allele parsing.
    """
    if not allele:
        return None
    result = parse_gene_class(allele, species=species)
    if result is not None:
        cls = result.get("mhc_class")
        if cls in ("I", "II"):
            return cls
    parsed = parse_allele_name(allele, species=species)
    if parsed is None:
        return None
    return normalize_mhc_class(getattr(parsed, "mhc_class", None), default=None)


def parse_gene_class(gene: Optional[str], *, species: Optional[str] = None) -> Optional[dict]:
    """Classify a gene name by MHC class/chain using mhcgnomes.

    Returns a dict with keys ``mhc_class``, ``chain``, ``non_mhc``, ``source``,
    or None when the gene cannot be resolved safely.

    This is the lenient classification path that recognizes IPD-MHC
    suffixes like F10, BLB, Q9, E-S, DRA, DAB, etc. without requiring
    a full allele parse.
    """
    if not gene:
        return None
    token = str(gene).strip()
    if not token:
        return None
    kwargs: dict[str, Any] = {"species": species} if species else {"default_species": None}
    result = mhcgnomes.parse_gene_class(token, raise_on_error=False, **kwargs)
    if result is None or is_generated_short_prefix(token, result):
        return None
    mhc_class = str(result.mhc_class or "")
    chain_val = result.chain
    non_mhc = result.non_mhc
    # Normalize: mhcgnomes returns "I", "Ia", "Ib", "IIa", "IIb", "other"
    # We need "I" or "II" for dispatch.
    if mhc_class.startswith("II"):
        mhc_class = "II"
    elif mhc_class.startswith("I"):
        mhc_class = "I"
    elif mhc_class == "other":
        pass  # keep "other" for non-MHC detection
    else:
        mhc_class = None
    return {
        "mhc_class": mhc_class,
        "chain": str(chain_val) if chain_val else None,
        "non_mhc": bool(non_mhc),
        "source": str(result.source or ""),
    }


def is_non_mhc_gene(gene: Optional[str], *, species: Optional[str] = None) -> bool:
    """Check if a gene name is a known non-MHC gene in the MHC region.

    Returns True for genes like TAP1, TAP2, CIITA, RFX1, HM13, PRR3 that
    appear in MHC-region datasets but don't encode groove proteins.
    Unwraps synthetic ``~ref:Species|Acc:Token`` and ``~ortho:Species|Prefix:Token``
    gene labels, then checks both the local non-MHC set and species-aware
    mhcgnomes classification.
    """
    if not gene:
        return False
    from .domain_grammar import NON_MHC_GENE_NAMES

    token = gene.strip()
    if not token:
        return False
    candidates: list[str] = [token]
    if token.startswith("~") and ":" in token:
        tail = token.rsplit(":", 1)[-1].strip()
        if tail:
            candidates.append(tail)
    elif "-" in token:
        candidates.append(token.split("-", 1)[1])

    expanded: list[str] = []
    for candidate in candidates:
        expanded.append(candidate)
        if candidate.lower().endswith("_predicted"):
            base = candidate[: -len("_predicted")].strip()
            if base:
                expanded.append(base)

    known_non_mhc = {g.upper() for g in NON_MHC_GENE_NAMES}
    if any(candidate.upper() in known_non_mhc for candidate in expanded):
        return True
    for candidate in expanded:
        if candidate.startswith("~"):
            continue
        result = parse_gene_class(candidate, species=species)
        if result is not None and bool(result.get("non_mhc", False)):
            return True
    return False


def infer_species_identity(allele: Optional[str]) -> Optional[str]:
    """Infer fine-grained species identity from an allele via mhcgnomes."""
    if not allele:
        return None
    parsed = parse_allele_name(allele)
    if parsed is None or parsed.species is None:
        return None
    return str(parsed.species.name).strip() or None


def infer_species(allele: str) -> Optional[str]:
    """Infer 9-class MHC species bucket from allele name."""
    species_identity = infer_species_identity(allele)
    if species_identity is None:
        return None
    return normalize_mhc_species(species_identity)


def allele_suffix_flags(allele: Any) -> dict[str, bool]:
    """Detect null, questionable, and pseudogene flags via mhcgnomes.

    Accepts either an already-parsed mhcgnomes result object or an allele
    name string. Delegates both expression suffixes (``N``, ``Q``, ``Ps``)
    and gene-level pseudogene status (for example ``HLA-H``, ``HLA-J``,
    ``HLA-DRB9``) to mhcgnomes. Haplotype designations such as ``Rano-A1*n``
    and ``H2-D*b`` are not treated as expression suffixes.
    """
    if allele is None:
        return {"is_null": False, "is_questionable": False, "is_pseudogene": False}
    parsed = allele if isinstance(allele, MhcgnomesResult) else parse_allele_name(str(allele))
    if parsed is None:
        return {"is_null": False, "is_questionable": False, "is_pseudogene": False}
    is_pseudogene = bool(getattr(parsed, "is_pseudogene", False) or getattr(parsed, "annotation_pseudogene", False))
    return {
        "is_null": bool(getattr(parsed, "annotation_null", False)),
        "is_questionable": bool(getattr(parsed, "annotation_questionable", False)),
        "is_pseudogene": is_pseudogene,
    }
