"""Four-domain MHC ectodomain resolution with stalk fallbacks and chimeric overrides.

Every jawed-vertebrate MHC molecule is represented uniformly as a 4-domain
ectodomain ``(groove1, groove2, stalk1, stalk2)``:

- MHC Class I:  ``(alpha1, alpha2, alpha3, B2M)``
- MHC Class II: ``(alpha1, beta1, alpha2, beta2)``
- Humanized chimeras (e.g. AAD/HHD mice):
  ``(HLA-A*02:01 alpha1, HLA-A*02:01 alpha2, H-2-Dd alpha3, mouse/human B2M)``

For alleles lacking an exact ``ig_domain`` (groove point mutants or exon-2/3-only
IPD-MHC submissions), :func:`resolve_catalog_ectodomain` (and top-level
:func:`mhcseqs.resolve_ectodomain`) exposes an explicit opt-in
fallback chain (``exact`` -> ``wt_parent`` -> ``gene_consensus`` ->
``species_consensus``) with transparent provenance flags on the returned
:class:`EctodomainRecord`.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Sequence

from .b2m import B2MRecord, lookup_b2m, normalize_b2m_species
from .validate import VALID_AA

if TYPE_CHECKING:
    from .catalog import AlleleCatalog, CatalogEntry
    from .imgt_c_domain import EctodomainAlignment

STALK_FALLBACK_ORDER: tuple[str, ...] = (
    "exact",
    "wt_parent",
    "gene_consensus",
    "species_consensus",
)

_STALK_SOURCE_RANK: dict[str, int] = {
    "exact": 0,
    "wt_parent": 1,
    "gene_consensus": 2,
    "species_consensus": 3,
    "genus_fallback": 4,
    "override": 5,
    "missing": 6,
}


@dataclass(frozen=True, slots=True)
class EctodomainRecord:
    """Uniform 4-domain MHC ectodomain ``(groove1, groove2, stalk1, stalk2)``.

    Attributes
    ----------
    allele : str
        Canonical allele identifier (Class I) or ``"<alpha>/<beta>"`` pair (Class II).
    mhc_class : str
        ``"I"`` or ``"II"``.
    species : str
        Normalized canonical species name.
    species_category : str
        9-class MHC species category (e.g. ``"human"``, ``"murine"``, ``"bird"``).
    groove1 : str
        N-terminal groove domain (Class I alpha1, Class II alpha1).
    groove2 : str
        C-terminal groove domain (Class I alpha2, Class II beta1).
    stalk1 : str
        First membrane-proximal Ig-like domain (Class I alpha3, Class II alpha2).
    stalk2 : str
        Second membrane-proximal Ig-like domain (Class I mature B2M, Class II beta2).
    stalk_source : str
        Combined provenance flag across ``(stalk1, stalk2)``:
        ``"exact"``, ``"wt_parent"``, ``"gene_consensus"``, ``"species_consensus"``,
        ``"genus_fallback"``, ``"override"``, or ``"missing"``.
    stalk1_source : str
        Provenance flag for ``stalk1``.
    stalk2_source : str
        Provenance flag for ``stalk2``.
    stalk1_allele : str
        Allele, locus key, or ``"custom_sequence"`` that provided ``stalk1``.
    stalk2_allele : str
        Allele, ``B2M_<species_key>``, locus key, or ``"custom_sequence"`` that
        provided ``stalk2``.
    mutations : tuple of str
        Normalized mutation strings applied during resolution.
    alpha_entry : CatalogEntry or None
        Resolved heavy-chain (Class I) or alpha-chain (Class II) catalog entry.
    beta_entry : CatalogEntry or None
        Resolved beta-chain catalog entry (Class II only).
    b2m_record : B2MRecord or None
        Resolved B2M reference record (Class I only).
    """

    allele: str
    mhc_class: str
    species: str
    species_category: str
    groove1: str
    groove2: str
    stalk1: str
    stalk2: str
    stalk_source: str
    stalk1_source: str
    stalk2_source: str
    stalk1_allele: str = ""
    stalk2_allele: str = ""
    mutations: tuple[str, ...] = ()
    alpha_entry: CatalogEntry | None = None
    beta_entry: CatalogEntry | None = None
    b2m_record: B2MRecord | None = None

    @property
    def as_tuple(self) -> tuple[str, str, str, str]:
        """Return ``(groove1, groove2, stalk1, stalk2)``."""
        return (self.groove1, self.groove2, self.stalk1, self.stalk2)

    @property
    def is_complete(self) -> bool:
        """Whether all four ectodomain segments are non-empty."""
        return bool(self.groove1 and self.groove2 and self.stalk1 and self.stalk2)

    def align(self) -> EctodomainAlignment:
        """Align all four domains of this ectodomain onto the 393-slot pan-class IMGT frame."""
        from .imgt_c_domain import align_ectodomain_to_imgt

        return align_ectodomain_to_imgt(self)

    def to_dict(self) -> dict[str, Any]:
        """Serialize domain sequences and provenance to a plain dict."""
        return {
            "allele": self.allele,
            "mhc_class": self.mhc_class,
            "species": self.species,
            "species_category": self.species_category,
            "groove1": self.groove1,
            "groove2": self.groove2,
            "stalk1": self.stalk1,
            "stalk2": self.stalk2,
            "stalk_source": self.stalk_source,
            "stalk1_source": self.stalk1_source,
            "stalk2_source": self.stalk2_source,
            "stalk1_allele": self.stalk1_allele,
            "stalk2_allele": self.stalk2_allele,
            "mutations": list(self.mutations),
            "is_complete": self.is_complete,
        }


def parse_stalk_fallback(stalk_fallback: bool | str | Sequence[str]) -> frozenset[str]:
    """Normalize the opt-in ``stalk_fallback`` policy into a set of allowed sources."""
    if isinstance(stalk_fallback, bool):
        return frozenset(STALK_FALLBACK_ORDER) if stalk_fallback else frozenset({"exact"})
    if isinstance(stalk_fallback, str):
        tok = stalk_fallback.strip().lower()
        if tok in ("", "none", "false", "exact"):
            return frozenset({"exact"})
        if tok == "wt_parent":
            return frozenset({"exact", "wt_parent"})
        if tok == "gene_consensus":
            return frozenset({"exact", "wt_parent", "gene_consensus"})
        if tok in ("species_consensus", "all", "true"):
            return frozenset(STALK_FALLBACK_ORDER)
        raise ValueError(
            f"Unsupported stalk_fallback={stalk_fallback!r}. "
            "Expected bool, 'exact', 'wt_parent', 'gene_consensus', 'species_consensus', or a sequence of levels."
        )
    allowed = {"exact"}
    for item in stalk_fallback:
        tok = str(item).strip().lower()
        if tok not in STALK_FALLBACK_ORDER:
            raise ValueError(f"Unsupported stalk_fallback level {item!r}. Expected subset of {STALK_FALLBACK_ORDER!r}.")
        allowed.add(tok)
    return frozenset(allowed)


def combine_stalk_sources(stalk1_source: str, stalk2_source: str) -> str:
    """Combine per-stalk provenance flags into a single summary ``stalk_source``."""
    if stalk1_source == "missing" or stalk2_source == "missing":
        return "missing"
    if stalk1_source == "override" or stalk2_source == "override":
        return "override"
    r1 = _STALK_SOURCE_RANK.get(stalk1_source, 99)
    r2 = _STALK_SOURCE_RANK.get(stalk2_source, 99)
    return stalk1_source if r1 >= r2 else stalk2_source


def _format_mutation(mut: object) -> str:
    """Format a mutation string, tuple/list, or ``mhcgnomes.Mutation`` as ``'E76C'``."""
    if isinstance(mut, str):
        return mut.strip().upper()
    if hasattr(mut, "to_string") and callable(mut.to_string):
        return str(mut.to_string())
    if isinstance(mut, (tuple, list)):
        if len(mut) == 3:
            pos, orig, alt = mut
            return f"{str(orig).strip().upper()}{pos}{str(alt).strip().upper()}"
        if len(mut) == 2:
            pos, alt = mut
            return f"{pos}{str(alt).strip().upper()}"
    return str(mut)


def _normalize_explicit_mutations(mutations: str | Sequence[object] | None) -> tuple[object, ...]:
    """Normalize explicit mutation input consistently with ``domain_features.apply_mutations``."""
    if mutations is None:
        return ()
    if isinstance(mutations, (bytes, bytearray)):
        raise TypeError(f"mutations must be a str or sequence of mutation specs, not {type(mutations).__name__}")
    if isinstance(mutations, str):
        token = mutations.strip()
        return (token,) if token else ()
    return tuple(mutations)


def _is_b2m_entry(entry: CatalogEntry) -> bool:
    """Return True if *entry* represents a beta-2-microglobulin chain."""
    return entry.chain.strip().lower() == "b2m" or entry.gene.strip().upper() in ("B2M", "BETA-2-MICROGLOBULIN")


def _is_raw_aa_sequence(value: str) -> bool:
    token = value.strip().upper()
    if len(token) < 40:
        return False
    if any(ch in token for ch in ("*", "-", " ", ":", "/", "_")):
        return False
    return set(token).issubset(VALID_AA)


_MIN_CONSENSUS_IG_LEN = 70


def _pick_consensus_sequence(counts: Counter[str]) -> str:
    """Select the modal-length, highest-frequency intact native ``ig_domain`` sequence.

    Ranks intact, ambiguity-free Ig domains (``85 <= len <= 105`` and no ``'X'``)
    ahead of truncated stubs or ambiguous sequences so partial exon fragments do
    not outvote full-length Ig domains.
    """
    candidates = {seq: cnt for seq, cnt in counts.items() if len(seq) >= _MIN_CONSENSUS_IG_LEN}
    if not candidates:
        return ""
    clean_candidates = {seq: cnt for seq, cnt in candidates.items() if "X" not in seq}
    pool = clean_candidates or candidates

    len_counts: Counter[int] = Counter()
    for seq, cnt in pool.items():
        len_counts[len(seq)] += cnt
    # Prefer canonical Ig domain length (85-105 aa) over partial fragments, then highest frequency.
    modal_len = max(len_counts.items(), key=lambda kv: (85 <= kv[0] <= 105, kv[1], kv[0]))[0]
    same_len = [(cnt, seq) for seq, cnt in pool.items() if len(seq) == modal_len]
    same_len.sort(key=lambda x: (-x[0], x[1]))
    return same_len[0][1]


def build_stalk_consensus_index(
    catalog: AlleleCatalog,
) -> tuple[dict[tuple[str, str, str, str], str], dict[tuple[str, str, str], str]]:
    """Build cached ``(gene_consensus, species_consensus)`` Ig-domain lookup tables."""
    by_gene: dict[tuple[str, str, str, str], Counter[str]] = {}
    by_species: dict[tuple[str, str, str], Counter[str]] = {}

    for entry in catalog.entries:
        if not entry.ig_domain or len(entry.ig_domain) < _MIN_CONSENSUS_IG_LEN:
            continue
        if entry.mhc_class not in ("I", "II") or entry.chain not in ("alpha", "beta"):
            continue
        if entry.is_null or entry.is_pseudogene or entry.is_questionable:
            continue
        if entry.source_is_fragment.strip().lower() in ("true", "1", "yes"):
            continue
        sp_norm = normalize_b2m_species(entry.species or entry.species_prefix).casefold()
        if not sp_norm:
            continue
        gene = catalog._bare_gene_name(entry)
        if gene:
            gk = (sp_norm, entry.mhc_class, entry.chain, gene)
            bucket = by_gene.get(gk)
            if bucket is None:
                by_gene[gk] = Counter({entry.ig_domain: 1})
            else:
                bucket[entry.ig_domain] += 1
        sk = (sp_norm, entry.mhc_class, entry.chain)
        sbucket = by_species.get(sk)
        if sbucket is None:
            by_species[sk] = Counter({entry.ig_domain: 1})
        else:
            sbucket[entry.ig_domain] += 1

    gene_consensus = {k: seq for k, v in by_gene.items() if (seq := _pick_consensus_sequence(v))}
    species_consensus = {k: seq for k, v in by_species.items() if (seq := _pick_consensus_sequence(v))}
    return gene_consensus, species_consensus


def resolve_entry_stalk(
    catalog: AlleleCatalog,
    entry: CatalogEntry,
    *,
    is_mutant: bool,
    allowed_sources: frozenset[str],
) -> tuple[str, str, str]:
    """Resolve ``(stalk_seq, stalk_source, stalk_allele)`` for a single MHC chain entry."""
    if entry.ig_domain:
        if not is_mutant:
            return entry.ig_domain, "exact", entry.two_field_allele
        if "wt_parent" in allowed_sources:
            return entry.ig_domain, "wt_parent", entry.two_field_allele
        return "", "missing", ""

    sp_norm = normalize_b2m_species(entry.species or entry.species_prefix).casefold()
    gene = catalog._bare_gene_name(entry)
    gene_cons, species_cons = catalog._get_stalk_consensus_index()

    if "gene_consensus" in allowed_sources and sp_norm and gene:
        seq = gene_cons.get((sp_norm, entry.mhc_class, entry.chain, gene))
        if seq:
            label = f"{entry.species_prefix}-{gene}" if entry.species_prefix else gene
            return seq, "gene_consensus", label

    if "species_consensus" in allowed_sources and sp_norm:
        seq = species_cons.get((sp_norm, entry.mhc_class, entry.chain))
        if seq:
            label = entry.species_prefix or normalize_b2m_species(entry.species)
            return seq, "species_consensus", label

    return "", "missing", ""


def _resolve_stalk_override(
    catalog: AlleleCatalog,
    override: str,
    *,
    expected_mhc_class: str,
    slot: str,
    allowed_sources: frozenset[str],
    allow_b2m_genus_fallback: bool,
) -> tuple[str, str, B2MRecord | None]:
    """Resolve a chimeric ``stalk1`` or ``stalk2`` override to ``(seq, source_label, b2m_rec)``."""
    token = override.strip()
    if not token:
        raise ValueError(f"Chimeric {slot} override must be non-empty.")

    # For Class I stalk2, check B2M species/alias lookup first
    if expected_mhc_class == "I" and slot == "stalk2":
        b2m_hit = lookup_b2m(token, allow_genus_fallback=allow_b2m_genus_fallback)
        if b2m_hit is not None:
            return b2m_hit.mature_sequence, b2m_hit.allele, b2m_hit

    # Try allele lookup in catalog
    entry = catalog.get(token)
    if entry is not None:
        entry_is_b2m = _is_b2m_entry(entry)
        if expected_mhc_class == "I" and slot == "stalk2":
            if not entry_is_b2m:
                raise ValueError(
                    f"Chimeric Class I stalk2 (B2M) override {token!r} resolved to non-B2M entry "
                    f"(mhc_class={entry.mhc_class!r}, chain={entry.chain!r}, gene={entry.gene!r})."
                )
            seq = entry.mature_sequence or entry.sequence
            if not seq:
                raise ValueError(f"Chimeric {slot} B2M allele {token!r} has an empty sequence.")
            b2m_rec = lookup_b2m(entry.two_field_allele) or lookup_b2m(entry.species)
            return seq, entry.two_field_allele, b2m_rec
        if entry_is_b2m:
            raise ValueError(f"Chimeric {slot} override {token!r} is a B2M chain, which is only valid for Class I stalk2.")
        if entry.ig_domain:
            return entry.ig_domain, entry.two_field_allele, None
        # Fall back to gene/species consensus when the chimeric override lacks its own ig_domain
        seq, _, label = resolve_entry_stalk(
            catalog,
            entry,
            is_mutant=False,
            allowed_sources=allowed_sources | frozenset({"gene_consensus", "species_consensus"}),
        )
        if seq:
            return seq, label, None
        raise ValueError(f"Chimeric {slot} allele {token!r} has no ig_domain sequence.")

    # Raw amino-acid sequence override
    if _is_raw_aa_sequence(token):
        return token.upper(), "custom_sequence", None

    raise KeyError(f"Chimeric {slot} override {override!r} did not match any catalog allele, B2M species, or amino-acid sequence.")


def resolve_catalog_ectodomain(
    catalog: AlleleCatalog,
    allele: str,
    beta: str | None = None,
    *,
    mutations: str | Sequence[object] = (),
    allow_default_dra: bool = True,
    stalk_fallback: bool | str | Sequence[str] = False,
    stalk1: str | None = None,
    stalk2: str | None = None,
    b2m_species: str | None = None,
    allow_b2m_genus_fallback: bool = True,
) -> EctodomainRecord:
    """Resolve an MHC Class I allele or Class II pair into a 4-domain :class:`EctodomainRecord`."""
    allowed_sources = parse_stalk_fallback(stalk_fallback)
    explicit_muts = _normalize_explicit_mutations(mutations)

    # Detect Class II pair vs single allele
    is_pair = beta is not None
    raw = str(allele or "").strip()
    if not raw:
        raise KeyError("Empty allele query")

    parsed_pair_tuple: tuple[str, str, tuple[object, ...], tuple[object, ...]] | None = None
    if not is_pair:
        parsed_pair_tuple = catalog.parse_pair_query(raw)
        if parsed_pair_tuple is not None:
            is_pair = True

    if not is_pair:
        base_query, inline_muts = catalog._split_inline_mutations(raw)
        entry = catalog.get(base_query)
        if entry is None:
            loc = f" in {catalog.path}" if catalog.path is not None else ""
            raise KeyError(f"Allele {raw!r} not found{loc}")

        if entry.mhc_class == "II":
            # Delegate single Class II beta alleles (e.g. HLA-DRB1*01:01, BoLA-DRB3*001:01, Gaga-BLB1*02:01)
            # to Class II pair resolution with default monomorphic alpha pairing.
            is_pair = True

    if is_pair:
        if b2m_species is not None:
            raise ValueError("b2m_species override is only valid for MHC Class I alleles, not Class II pairs.")

        # Track whether alpha or beta carried mutations
        alpha_is_mutant = False
        beta_is_mutant = False
        applied_muts: list[str] = []

        if beta is not None:
            _, a_inline = catalog._split_inline_mutations(raw)
            _, b_inline = catalog._split_inline_mutations(str(beta or ""))
            alpha_is_mutant = bool(a_inline)
            beta_is_mutant = bool(b_inline)
            alpha_entry, beta_entry = catalog.resolve_pair(raw, beta, allow_default_dra=allow_default_dra)
            applied_muts.extend(_format_mutation(m) for m in a_inline)
            applied_muts.extend(_format_mutation(m) for m in b_inline)
        else:
            if parsed_pair_tuple is not None:
                _, _, a_inline, b_inline = parsed_pair_tuple
                alpha_is_mutant = bool(a_inline)
                beta_is_mutant = bool(b_inline)
                applied_muts.extend(_format_mutation(m) for m in a_inline)
                applied_muts.extend(_format_mutation(m) for m in b_inline)
            else:
                base_raw, inline_muts = catalog._split_inline_mutations(raw)
                if inline_muts:
                    base_entry = catalog.get(base_raw)
                    if base_entry is not None and base_entry.chain == "alpha":
                        alpha_is_mutant = True
                    else:
                        beta_is_mutant = True
                    applied_muts.extend(_format_mutation(m) for m in inline_muts)
            alpha_entry, beta_entry = catalog.resolve_pair(raw, allow_default_dra=allow_default_dra)

        if explicit_muts:
            # Explicit mutations on a Class II pair apply to the polymorphic beta chain by convention
            mut_rec = beta_entry.as_allele_record(mutations=explicit_muts)
            beta_entry = beta_entry.with_mutations(explicit_muts)
            beta_is_mutant = True
            applied_muts.extend(mut_rec.mutations or tuple(_format_mutation(m) for m in explicit_muts))

        if stalk1 is not None:
            s1_seq, s1_allele, _ = _resolve_stalk_override(
                catalog,
                stalk1,
                expected_mhc_class="II",
                slot="stalk1",
                allowed_sources=allowed_sources,
                allow_b2m_genus_fallback=allow_b2m_genus_fallback,
            )
            s1_src = "override"
        else:
            s1_seq, s1_src, s1_allele = resolve_entry_stalk(
                catalog,
                alpha_entry,
                is_mutant=alpha_is_mutant,
                allowed_sources=allowed_sources,
            )

        if stalk2 is not None:
            s2_seq, s2_allele, _ = _resolve_stalk_override(
                catalog,
                stalk2,
                expected_mhc_class="II",
                slot="stalk2",
                allowed_sources=allowed_sources,
                allow_b2m_genus_fallback=allow_b2m_genus_fallback,
            )
            s2_src = "override"
        else:
            s2_seq, s2_src, s2_allele = resolve_entry_stalk(
                catalog,
                beta_entry,
                is_mutant=beta_is_mutant,
                allowed_sources=allowed_sources,
            )

        canonical_sp = normalize_b2m_species(beta_entry.species or alpha_entry.species) or beta_entry.species
        return EctodomainRecord(
            allele=f"{alpha_entry.two_field_allele}/{beta_entry.two_field_allele}",
            mhc_class="II",
            species=canonical_sp,
            species_category=beta_entry.species_category or alpha_entry.species_category,
            groove1=alpha_entry.groove1,
            groove2=beta_entry.groove2,
            stalk1=s1_seq,
            stalk2=s2_seq,
            stalk_source=combine_stalk_sources(s1_src, s2_src),
            stalk1_source=s1_src,
            stalk2_source=s2_src,
            stalk1_allele=s1_allele,
            stalk2_allele=s2_allele,
            mutations=tuple(applied_muts),
            alpha_entry=alpha_entry,
            beta_entry=beta_entry,
            b2m_record=None,
        )

    # --- MHC Class I ---
    if b2m_species is not None and stalk2 is not None:
        raise ValueError("Specify either b2m_species or stalk2, not both.")

    base_query, inline_muts = catalog._split_inline_mutations(raw)
    base_entry = catalog.get(base_query)
    if base_entry is None:
        loc = f" in {catalog.path}" if catalog.path is not None else ""
        raise KeyError(f"Allele {raw!r} not found{loc}")

    if base_entry.mhc_class != "I" or _is_b2m_entry(base_entry):
        raise ValueError(f"Cannot resolve {raw!r} (mhc_class={base_entry.mhc_class!r}, chain={base_entry.chain!r}) as a 4-domain MHC ectodomain.")

    combined_muts = inline_muts + explicit_muts
    is_mutant = bool(combined_muts)
    if combined_muts:
        mut_rec = base_entry.as_allele_record(mutations=combined_muts)
        resolved_entry = base_entry.with_mutations(combined_muts)
        mut_labels = tuple(mut_rec.mutations) if mut_rec.mutations else tuple(_format_mutation(m) for m in combined_muts)
    else:
        resolved_entry = base_entry
        mut_labels = ()

    if stalk1 is not None:
        s1_seq, s1_allele, _ = _resolve_stalk_override(
            catalog,
            stalk1,
            expected_mhc_class="I",
            slot="stalk1",
            allowed_sources=allowed_sources,
            allow_b2m_genus_fallback=allow_b2m_genus_fallback,
        )
        s1_src = "override"
    else:
        s1_seq, s1_src, s1_allele = resolve_entry_stalk(
            catalog,
            resolved_entry,
            is_mutant=is_mutant,
            allowed_sources=allowed_sources,
        )

    # Resolve B2M (stalk2)
    b2m_rec: B2MRecord | None = None
    if b2m_species is not None:
        b2m_rec = lookup_b2m(b2m_species, allow_genus_fallback=allow_b2m_genus_fallback)
        if b2m_rec is None:
            raise KeyError(f"No B2M sequence found for b2m_species={b2m_species!r}")
        s2_seq = b2m_rec.mature_sequence
        s2_src = "override"
        s2_allele = b2m_rec.allele
    elif stalk2 is not None:
        s2_seq, s2_allele, b2m_rec = _resolve_stalk_override(
            catalog,
            stalk2,
            expected_mhc_class="I",
            slot="stalk2",
            allowed_sources=allowed_sources,
            allow_b2m_genus_fallback=allow_b2m_genus_fallback,
        )
        s2_src = "override"
    else:
        sp_query = resolved_entry.species or resolved_entry.species_prefix
        exact_b2m = lookup_b2m(sp_query, allow_genus_fallback=False)
        if exact_b2m is not None:
            b2m_rec = exact_b2m
            s2_seq = exact_b2m.mature_sequence
            s2_src = "exact"
            s2_allele = exact_b2m.allele
        elif allow_b2m_genus_fallback:
            genus_b2m = lookup_b2m(sp_query, allow_genus_fallback=True)
            if genus_b2m is not None:
                b2m_rec = genus_b2m
                s2_seq = genus_b2m.mature_sequence
                s2_src = "genus_fallback"
                s2_allele = genus_b2m.allele
            else:
                s2_seq = ""
                s2_src = "missing"
                s2_allele = ""
        else:
            s2_seq = ""
            s2_src = "missing"
            s2_allele = ""

    canonical_sp = normalize_b2m_species(resolved_entry.species or resolved_entry.species_prefix) or resolved_entry.species
    return EctodomainRecord(
        allele=resolved_entry.two_field_allele,
        mhc_class="I",
        species=canonical_sp,
        species_category=resolved_entry.species_category,
        groove1=resolved_entry.groove1,
        groove2=resolved_entry.groove2,
        stalk1=s1_seq,
        stalk2=s2_seq,
        stalk_source=combine_stalk_sources(s1_src, s2_src),
        stalk1_source=s1_src,
        stalk2_source=s2_src,
        stalk1_allele=s1_allele,
        stalk2_allele=s2_allele,
        mutations=mut_labels,
        alpha_entry=resolved_entry,
        beta_entry=None,
        b2m_record=b2m_rec,
    )
