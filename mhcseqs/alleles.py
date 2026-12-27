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


def padded_group_alias(group: mhcgnomes.Allele) -> mhcgnomes.Allele | None:
    """Recover a legacy alias after first-field normalization, if it refines this group.

    For example, mhcgnomes records the alias for Mamu-B*17 under that
    spelling, while ordinary parsing renders it as Mamu-B*017. A historic
    reassignment such as Mamu-B*20 to Mamu-B*068:06 cannot identify a
    member of Mamu-B*020.
    """
    if len(group.allele_fields) != 1 or group.annotations or group.mutations:
        return None
    field = group.allele_fields[0]
    if len(field) != 3 or not field.isdigit() or field[0] != "0":
        return None
    legacy = mhcgnomes.Allele(group.gene, (field[1:],), normalize_fields=False)
    target = mhcgnomes.parse(legacy.to_string(), use_allele_aliases=True, raise_on_error=False)
    if isinstance(target, mhcgnomes.Allele) and len(target.allele_fields) > 1 and target.restrict_allele_fields(1) == group:
        return target
    return None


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


# ---------------------------------------------------------------------------
# Allele alias lookup (mhcgnomes reverse alias/heterodimer tables + provenance)
# ---------------------------------------------------------------------------

_NUMERIC_FIELDS_RE = re.compile(r"^([0-9]+:[0-9]+)(?::[0-9]+)*([NLSQCA]?)$")
_COLONLESS_LONG_DIGITS_RE = re.compile(r"\*[0-9]{5,}[A-Za-z]?$")
_MOUSE_COMPACT_CLASS_I_GENES = frozenset({"K", "D", "L", "Q", "M", "T"})


def _two_field_target_key(prefix: str, target_body: str) -> str:
    """Reduce a multi-field numeric target to its two-field key while preserving expression suffixes."""
    if "*" not in target_body:
        return ""
    gene_part, rest = target_body.split("*", 1)
    m = _NUMERIC_FIELDS_RE.match(rest)
    if not m:
        return ""
    two_field, suffix = m.group(1), m.group(2)
    reduced = f"{gene_part}*{two_field}{suffix}"
    return f"{prefix}-{reduced}" if prefix and "-" not in reduced else reduced


@lru_cache(maxsize=2048)
def species_alias_tables(
    species_key: str,
) -> tuple[dict[str, tuple[str, ...]], dict[tuple[str, str], tuple[str, ...]]]:
    """Build cached reverse ``(allele_aliases, heterodimer_aliases)`` tables for *species_key*.

    Uses ``mhcgnomes.Species`` authoritative ``allele_aliases`` and
    ``heterodimers`` maps so bulk DataFrame exports can resolve historic and
    shorthand aliases in O(1) per allele without re-parsing every row.
    """
    key = str(species_key or "").strip()
    if not key:
        return {}, {}
    sp = mhcgnomes.Species.get(key)
    if sp is None:
        return {}, {}

    pref = canonical_species_prefix(sp) or (str(sp.mhc_prefix) if getattr(sp, "mhc_prefix", None) else "")
    rev_alleles_mut: dict[str, list[str]] = {}
    rev_alleles_seen: dict[str, set[str]] = {}

    def _add_allele_alias(target_key: str, alias_val: str) -> None:
        tk = target_key.casefold()
        ak = alias_val.casefold()
        if not tk or not ak or tk == ak:
            return
        seen = rev_alleles_seen.setdefault(tk, set())
        if ak in seen:
            return
        seen.add(ak)
        rev_alleles_mut.setdefault(tk, []).append(alias_val)

    for raw_alias, raw_target in (getattr(sp, "allele_aliases", None) or {}).items():
        alias_s = str(raw_alias).strip()
        target_s = str(raw_target).strip()
        if not alias_s or not target_s:
            continue
        if _COLONLESS_LONG_DIGITS_RE.search(alias_s):
            continue
        alias_full = f"{pref}-{alias_s}" if pref and "-" not in alias_s else alias_s
        target_full = f"{pref}-{target_s}" if pref and "-" not in target_s else target_s
        _add_allele_alias(target_full, alias_full)
        target_body = target_s.split("-", 1)[1] if "-" in target_s else target_s
        two_field_full = _two_field_target_key(pref, target_body)
        # Only project short/two-field aliases (<= 1 colon, matching expression suffix) onto the
        # two-field allele key so 3/4-field synonymous or questionable names (e.g. A*02:01:14Q)
        # stay strictly bound to their full-resolution target.
        if two_field_full and alias_s.count(":") <= 1:
            t_suffix = target_body[-1] if target_body and target_body[-1] in "NLSQCA" and ":" in target_body else ""
            a_suffix = alias_s[-1] if alias_s and alias_s[-1] in "NLSQCA" and ":" in alias_s else ""
            if a_suffix == t_suffix:
                _add_allele_alias(two_field_full, alias_full)

    rev_pairs_mut: dict[tuple[str, str], list[str]] = {}
    rev_pairs_seen: dict[tuple[str, str], set[str]] = {}
    for hd_name, chains in (getattr(sp, "heterodimers", None) or {}).items():
        if not isinstance(chains, dict) and not hasattr(chains, "get"):
            continue
        a_ch = str(chains.get("alpha", "") or "").strip()
        b_ch = str(chains.get("beta", "") or "").strip()
        if not a_ch or not b_ch:
            continue
        a_full = f"{pref}-{a_ch}" if pref and "-" not in a_ch else a_ch
        b_full = f"{pref}-{b_ch}" if pref and "-" not in b_ch else b_ch
        hd_s = str(hd_name).strip()
        hd_full = f"{pref}-{hd_s}" if pref and "-" not in hd_s else hd_s
        pair_key = (a_full.casefold(), b_full.casefold())
        seen_p = rev_pairs_seen.setdefault(pair_key, set())
        for cand in (hd_full, hd_s):
            ck = cand.casefold()
            if cand and ck not in seen_p:
                seen_p.add(ck)
                rev_pairs_mut.setdefault(pair_key, []).append(cand)

    return (
        {k: tuple(v) for k, v in rev_alleles_mut.items()},
        {k: tuple(v) for k, v in rev_pairs_mut.items()},
    )


def _strip_species_prefix(allele: str, species_prefix: str) -> str:
    """Return *allele* without a leading ``f'{species_prefix}-'`` prefix when present."""
    if species_prefix and allele.casefold().startswith(f"{species_prefix.casefold()}-"):
        return allele[len(species_prefix) + 1 :]
    return allele


def allele_aliases(
    allele: str,
    *,
    species: str = "",
    species_prefix: str = "",
    representative_allele: str = "",
    source_id: str = "",
    allele_raw: str = "",
    allele_normalized: str = "",
    beta_allele: str = "",
    beta_representative_allele: str = "",
    beta_source_id: str = "",
    monomorphic_alpha: bool = False,
) -> tuple[str, ...]:
    """Return attested aliases for an MHC allele or Class II heterodimer pair.

    Combines catalog provenance (representative four-field allele, raw/normalized
    source labels, database accession) with cached ``mhcgnomes`` reverse
    ``allele_aliases`` / ``heterodimers`` lookups and standard Class II / murine
    shorthand forms (for example ``Mamu-A*01``, ``HLA-DQ2.5``, ``HLA-DRB1*04:01``,
    ``H2-Kb``, ``H2-IAb``, ``Gaga-BF2*21:01``, ``Saha-I*27:01``).

    Parameters
    ----------
    allele : str
        Primary canonical two-field allele (or Class II alpha allele when
        *beta_allele* is provided).
    species : str, optional
        Full Latin species name (e.g. ``"Homo sapiens"``, ``"Macaca mulatta"``).
    species_prefix : str, optional
        Canonical MHC species prefix (e.g. ``"HLA"``, ``"Mamu"``, ``"H2"``).
    representative_allele : str, optional
        Full-resolution representative allele from the catalog.
    source_id : str, optional
        Upstream accession (IMGT/HLA, IPD-MHC, UniProt, GenBank).
    allele_raw, allele_normalized : str, optional
        Optional raw/normalized provenance strings from the catalog.
    beta_allele : str, optional
        Canonical Class II beta allele when collecting aliases for a heterodimer.
    beta_representative_allele, beta_source_id : str, optional
        Provenance fields for the Class II beta chain.
    monomorphic_alpha : bool, optional
        When True for a Class II pair (e.g. ``DRA/DRB`` or ``BLA/BLB``), include
        the bare beta allele (e.g. ``"HLA-DRB1*04:01"``) as an alias.

    Returns
    -------
    tuple of str
        Deduplicated aliases in display order, excluding the primary allele label.
    """
    primary = f"{allele}/{beta_allele}" if beta_allele else str(allele or "").strip()
    if not primary:
        return ()

    out: list[str] = []
    seen: set[str] = {primary.casefold()}

    def _add(tok: str) -> None:
        s = str(tok or "").strip()
        if not s:
            return
        k = s.casefold()
        if k not in seen:
            seen.add(k)
            out.append(s)

    sp_key = species_prefix.strip() or species.strip()
    rev_alleles, rev_pairs = species_alias_tables(sp_key)
    if not rev_alleles and not rev_pairs and species.strip() and species.strip() != sp_key:
        rev_alleles, rev_pairs = species_alias_tables(species.strip())

    if beta_allele:
        alpha_s = str(allele or "").strip()
        beta_s = str(beta_allele or "").strip()
        pref = species_prefix.strip()
        # Compact Class II pair notation without repeating the species prefix on beta
        beta_short = _strip_species_prefix(beta_s, pref)
        if pref and beta_short != beta_s:
            _add(f"{alpha_s}/{beta_short}")
        # Monomorphic-alpha Class II pairs (DRB->DRA, BLB->BLA) are routinely queried by beta alone
        if monomorphic_alpha:
            _add(beta_s)
        # mhcgnomes heterodimer names (e.g. HLA-DQ2.5, DQ2.5, HLA-DQ8.1)
        for hd in rev_pairs.get((alpha_s.casefold(), beta_s.casefold()), ()):
            _add(hd)
        # Mouse H2 / rat RT1 standard Class II haplotype shorthands (H2-IAb, H2-IEk, RT1-B*l, RT1-D*l)
        if pref.upper() == "H2" and "*" in alpha_s and "*" in beta_s:
            a_gene, a_hap = _strip_species_prefix(alpha_s, pref).split("*", 1)
            b_gene, b_hap = _strip_species_prefix(beta_s, pref).split("*", 1)
            if a_hap and a_hap == b_hap:
                ag, bg = a_gene.upper(), b_gene.upper()
                if ag in ("AA", "IA-A", "H2-AA") and bg in ("AB", "AB1"):
                    _add(f"H2-IA{a_hap}")
                    _add(f"H2-I-A{a_hap}")
                elif ag == "EA" and bg in ("EB", "EB1"):
                    _add(f"H2-IE{a_hap}")
                    _add(f"H2-I-E{a_hap}")
        elif pref.upper() == "RT1" and "*" in alpha_s and "*" in beta_s:
            a_gene, a_hap = _strip_species_prefix(alpha_s, pref).split("*", 1)
            b_gene, b_hap = _strip_species_prefix(beta_s, pref).split("*", 1)
            if a_hap and a_hap == b_hap:
                ag, bg = a_gene.upper(), b_gene.upper()
                if ag == "BA" and bg in ("BB", "BB1"):
                    _add(f"RT1-B*{a_hap}")
                elif ag == "DA" and bg in ("DB", "DB1"):
                    _add(f"RT1-D*{a_hap}")
        # Pair provenance (representative alleles & accessions)
        rep_a = representative_allele.strip() or alpha_s
        rep_b = beta_representative_allele.strip() or beta_s
        if rep_a and rep_b:
            _add(f"{rep_a}/{rep_b}")
        if source_id and beta_source_id:
            _add(f"{source_id}/{beta_source_id}")
        return tuple(out)

    # Single-allele aliases
    if representative_allele:
        _add(representative_allele)
    if allele_normalized:
        _add(allele_normalized)
    if allele_raw:
        _add(allele_raw)
    if source_id and f":{source_id.casefold()}" not in primary.casefold():
        _add(source_id)

    for lookup_key in (primary.casefold(), representative_allele.strip().casefold()):
        if not lookup_key:
            continue
        for hist in rev_alleles.get(lookup_key, ()):
            _add(hist)

    # Standard compact mouse Class I haplotype forms (H2-K*b -> H2-Kb, H2-D*d -> H2-Dd, H2-L*d -> H2-Ld)
    pref = species_prefix.strip()
    if pref.upper() == "H2" and "*" in primary and ":" not in primary:
        body = _strip_species_prefix(primary, pref)
        gene_part, hap_part = body.split("*", 1)
        if gene_part.upper() in _MOUSE_COMPACT_CLASS_I_GENES and hap_part.isalnum():
            _add(f"H2-{gene_part}{hap_part}")

    return tuple(out)
