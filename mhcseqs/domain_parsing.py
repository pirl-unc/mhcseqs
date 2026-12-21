"""Holistic domain decomposition for MHC protein sequences.

The parser materializes the conserved vertebrate domain grammar rather than
matching one fixed mature-position constant:

  Class I alpha:   SP? -> G-alpha1 -> G-alpha2 -> C-like alpha3 -> TM? -> tail?
  Class II alpha:  SP? -> G-alpha1 -> C-like alpha2 -> TM? -> tail?
  Class II beta:   SP? -> G-beta1  -> C-like beta2 -> TM? -> tail?

Signal peptide (SP), groove, support-domain, and transmembrane evidence are
scored jointly. The live parser enumerates candidate cleavage sites, Cys pairs,
and partial architectures, then picks the highest-scoring whole parse. Active
fallback paths are still structural: class-I α3-only salvage and class-II β1-only
salvage both use relative offsets, boundary motifs, and length priors rather
than a single absolute mature-position constant.

What is scored
==============

1. SP boundary evidence
   - von Heijne -3/-1 cleavage compatibility
   - negative filters for impossible -3/-1 property combinations
   - h-region / c-region grammar and hydrophobicity drop
   - weak mature N-terminus cues used only in MHC context

2. Domain-fold evidence
   - Cys-Cys separation in the Ig/C-like range
   - Trp41-like fold topology around Cys1+14 for C-like domains
   - coarse amino-acid property patterns flanking the anchor cysteines

3. Groove-boundary evidence
   - class-I α1/α2 junction motifs
   - class-specific groove -> C-like boundary motifs
   - per-segment and total groove-length soft priors

4. Support evidence
   - C-like domain length and topology
   - transmembrane helix support to keep the groove end plausible

Fragments and SP-stripped entries
=================================

The parser supports partial sequences directly.

- SP-stripped proteins can still parse because the mature start may be zero.
- Class-I single-exon fragments can return `alpha1_only` or `alpha2_only`.
- Class-II exon-2-like fragments can return `fragment_fallback`.
- Full-length or near-full-length sequences with no credible groove now fail
  as `missing_groove` with explanatory flags instead of inventing boundaries.

References
==========

MHC domain grammar and topology:
  [M1] https://pmc.ncbi.nlm.nih.gov/articles/PMC3805034/
       Conserved MHC class I / class II domain organization across jawed vertebrates.
  [M2] https://pmc.ncbi.nlm.nih.gov/articles/PMC3913909/
       IMGT domain numbering and the G-domain versus C-like domain landmarks
       (for example the G-domain Cys11-Cys74 disulfide and C-like Cys23/Trp41/Cys104 grammar).
  [M3] https://pmc.ncbi.nlm.nih.gov/articles/PMC2386828/
       Salmonid class-II alpha/beta cysteine topology and lineage-specific extra cysteines.
  [M4] https://pmc.ncbi.nlm.nih.gov/articles/PMC4219347/
       Teleost class-II evolution, including cases where short local motifs drift but
       the modular domain grammar remains recognizable.
  [M5] https://pmc.ncbi.nlm.nih.gov/articles/PMC2434379/
       Classical class-I domain layout and conserved heavy-chain landmarks.

Signal peptide logic:
  [S1] https://pubmed.ncbi.nlm.nih.gov/6423828/
       von Heijne cleavage specificity and the canonical -3/-1 rule.
  [S2] https://pmc.ncbi.nlm.nih.gov/articles/PMC2638155/
       Flanking residues around the cleavage site, including weaker but real -2 / +1 effects.
  [S3] https://pubmed.ncbi.nlm.nih.gov/1544500/
       Strong disfavoring of Pro at +1 for signal peptidase cleavage.
  [S4] https://www.sciencedirect.com/science/article/pii/S1097276521006006
       Structural determinants of human signal peptidase recognition, including
       h-region and c-region context beyond the local -3/-1 motif.
"""

from __future__ import annotations

from dataclasses import replace
from functools import lru_cache
from typing import Optional, Sequence

from .alleles import is_non_mhc_gene, normalize_mhc_class, parse_gene_class
from .domain_features import (
    _apply_requested_mutations,
    _cached_topology_support,
    _normalize_mutations,
    apply_mutations,
    classify_cys_pair,
    classify_domain_fold,
    find_cys_pairs,
    find_junction,
    infer_structural_domains,
    score_cys_flanking_properties,
    score_groove_ig_boundary,
    score_junction,
)
from .domain_grammar import (
    CLASS_I_ALPHA2_END_AFTER_CYS2,
    CLASS_II_ALPHA_GENE_PREFIXES,
    MAX_PLAUSIBLE_SP,
    MIN_FUNCTIONAL_GROOVE_HALF_LEN,
    MIN_GROOVE_SOURCE_LEN,
    NON_GROOVE_GENES,
    PRIMARY_PARSE_CANDIDATE_KEEP,
    GrammarSpec,
)
from .domain_scoring import (
    ParseScaffold,
    _append_record_candidate,
    _attach_parse_candidate,
    _build_class_i_alpha3_salvage_result,
    _build_class_i_junction_salvage_result,
    _build_class_ii_alpha1_salvage_result,
    _build_class_ii_beta1_salvage_result,
    _class_i_fragment_result,
    _class_ii_chain_from_name,
    _class_ii_fragment_result,
    _missing_groove_result,
    _normalized_gene_token,
    _record_has_short_flag,
    _refine_status,
    _select_best_record_candidate,
    _select_best_viable_record,
    _should_expand_primary_competition,
    build_beta_secondary_resolver,
    build_class_i_secondary_resolver,
    build_primary_result,
    collect_primary_parse_candidates,
    extract_primary_domains,
    prepare_parse_inputs,
    select_best_primary_parse,
)
from .domain_types import (
    AlleleRecord,
    BoundaryParseObjective,
    CysPairAnnotation,
    DomainFoldAnnotation,
    ExtractedDomains,
    ParseCandidate,
    ParseSubscores,
    ParseTrace,
    PrimaryParseSelection,
    RawAllele,
    SequenceFeatures,
    StructuralDomain,
    _clean_seq,
    _flags_to_tuple,
    grammar_spec,
)
from .imgt import align_groove_to_imgt
from .signal_peptide import (
    analyze_sequence,
    detect_h_region,
    detect_sp_internal_met_overcapture,
    estimate_sp_from_h_region,
    fast_sp_triage,
    has_plausible_sp_core,
    infer_signal_peptide,
    infer_signal_peptide_candidates,
    load_sp_boundary_model,
    load_sp_sequence_cue_model,
    refine_signal_peptide,
    refinement_group,
    sp_boundary_excluded,
)

__all__ = [
    "AlleleRecord",
    "BoundaryParseObjective",
    "CLASS_I_ALPHA2_END_AFTER_CYS2",
    "CLASS_II_ALPHA_GENE_PREFIXES",
    "CysPairAnnotation",
    "DomainFoldAnnotation",
    "ExtractedDomains",
    "GrammarSpec",
    "MAX_PLAUSIBLE_SP",
    "MIN_FUNCTIONAL_GROOVE_HALF_LEN",
    "MIN_GROOVE_SOURCE_LEN",
    "NON_GROOVE_GENES",
    "PRIMARY_PARSE_CANDIDATE_KEEP",
    "ParseCandidate",
    "ParseScaffold",
    "ParseSubscores",
    "ParseTrace",
    "PrimaryParseSelection",
    "RawAllele",
    "SequenceFeatures",
    "StructuralDomain",
    "analyze_sequence",
    "apply_mutations",
    "build_beta_secondary_resolver",
    "build_class_i_secondary_resolver",
    "build_primary_result",
    "classify_cys_pair",
    "classify_domain_fold",
    "collect_primary_parse_candidates",
    "decompose_class_i",
    "decompose_class_ii_alpha",
    "decompose_class_ii_beta",
    "decompose_domains",
    "detect_h_region",
    "detect_sp_internal_met_overcapture",
    "estimate_sp_from_h_region",
    "extract_groove",
    "extract_primary_domains",
    "fast_sp_triage",
    "find_cys_pairs",
    "find_junction",
    "grammar_spec",
    "has_plausible_sp_core",
    "infer_signal_peptide",
    "infer_signal_peptide_candidates",
    "infer_structural_domains",
    "is_class_ii_alpha_gene",
    "load_sp_boundary_model",
    "load_sp_sequence_cue_model",
    "parse_class_i",
    "parse_class_ii_alpha",
    "parse_class_ii_beta",
    "prepare_parse_inputs",
    "refine_signal_peptide",
    "refinement_group",
    "score_cys_flanking_properties",
    "score_groove_ig_boundary",
    "score_junction",
    "select_best_primary_parse",
    "sp_boundary_excluded",
    "trace_parse_class_i",
]

# ---------------------------------------------------------------------------
# Class I groove parser
# ---------------------------------------------------------------------------


def decompose_class_i(
    seq: str,
    *,
    allele: str = "",
    gene: str = "",
    mutations: str | Sequence[object] = (),
    features: Optional[SequenceFeatures] = None,
    use_early_shortcuts: bool = True,
) -> AlleleRecord:
    """Parse a class-I alpha chain via the shared grammar-driven engine.

    Enumerates a small top-K set of structurally distinct primary parses over
    plausible groove Cys pairs and mature_start positions, then lets those
    full parses compete with fragment, salvage, and missing-groove
    explanations under one candidate selector.

    Pass *mutations* (e.g. ``"K66A"`` or ``["K66A", "D77S"]``) to apply
    1-indexed mature point mutations to the parsed wild-type record.

    Pass *features* from ``analyze_sequence()`` to skip redundant
    Cys-pair scanning and fold classification.
    """
    grammar = grammar_spec("I", "alpha")
    flags: list[str] = []
    early_result, cleaned, _pairs, annotated, sp_est = prepare_parse_inputs(
        seq,
        grammar=grammar,
        allele=allele,
        gene=gene,
        features=features,
        use_early_shortcuts=use_early_shortcuts,
    )
    if early_result is not None:
        early_result = _validate_early_fallback(early_result, grammar=grammar, cleaned=cleaned, allele=allele, gene=gene)
        return _apply_requested_mutations(early_result, mutations)

    candidates: list[AlleleRecord] = []
    selections = collect_primary_parse_candidates(
        cleaned,
        grammar=grammar,
        annotated=annotated,
        sp_estimate=sp_est,
        features=features,
        secondary_resolver=build_class_i_secondary_resolver(cleaned, annotated, features),
    )
    best_record: Optional[AlleleRecord] = None
    expand_primary = True
    if selections:
        best_record = build_primary_result(
            allele=allele,
            gene=gene,
            seq=cleaned,
            grammar=grammar,
            selection=selections[0],
            sp_estimate=sp_est,
            features=features,
            flags=flags,
        )
        _append_record_candidate(candidates, best_record)
        expand_primary = _should_expand_primary_competition(
            selections,
            best_record,
            grammar=grammar,
            features=features,
            use_early_shortcuts=use_early_shortcuts,
        )
        if expand_primary:
            for selection in selections[1:]:
                record = build_primary_result(
                    allele=allele,
                    gene=gene,
                    seq=cleaned,
                    grammar=grammar,
                    selection=selection,
                    sp_estimate=sp_est,
                    features=features,
                    flags=flags,
                )
                _append_record_candidate(candidates, record)

    weak_primary = best_record is None or best_record.status != "ok" or best_record.candidate_score < 10.0 or _record_has_short_flag(best_record)
    alpha2_grooves = [ann for ann in annotated if 55 <= ann.separation <= 72 and ann.domain_type == "groove" and ann.groove_score >= 4.0]
    strong_igs = [ann for ann in annotated if ann.domain_type == "ig" and ann.ig_score >= 4.0 and ann.ig_score > ann.groove_score + 2.0]
    has_alpha2_plus_ig = any(ig.c1 >= gr.c2 + 15 for gr in alpha2_grooves for ig in strong_igs)
    if len(cleaned) <= grammar.fragment_max_len or (weak_primary and has_alpha2_plus_ig):
        _append_record_candidate(
            candidates,
            _class_i_fragment_result(seq=cleaned, allele=allele, gene=gene, annotated=annotated, features=features),
        )

    if weak_primary:
        _append_record_candidate(
            candidates,
            _build_class_i_junction_salvage_result(seq=cleaned, allele=allele, gene=gene, features=features),
        )

    alpha3_ann = (
        max(
            annotated,
            key=lambda a: a.ig_score + _cached_topology_support(cleaned, a.c1, a.c2, "c_like", features),
        )
        if annotated
        else None
    )
    if alpha3_ann is not None:
        if weak_primary or best_record.parse_candidate.support_state != "support_present":
            _append_record_candidate(
                candidates,
                _build_class_i_alpha3_salvage_result(
                    seq=cleaned,
                    allele=allele,
                    gene=gene,
                    alpha3_ann=alpha3_ann,
                    features=features,
                ),
            )

    missing_flags: tuple[str, ...]
    if alpha3_ann is None:
        missing_flags = ("no_plausible_groove_anchor", "no_plausible_support_anchor")
    else:
        missing_flags = ("no_plausible_groove_anchor", "alpha3_salvage_failed")
    _append_record_candidate(
        candidates,
        _missing_groove_result(
            allele=allele,
            gene=gene,
            mhc_class="I",
            chain="alpha",
            sequence=cleaned,
            seq_len=len(cleaned),
            anchor_type=("alpha3_cys" if alpha3_ann is not None else ""),
            anchor_cys1=(alpha3_ann.c1 if alpha3_ann is not None else None),
            anchor_cys2=(alpha3_ann.c2 if alpha3_ann is not None else None),
            flags=missing_flags,
        ),
    )
    selected = _select_best_record_candidate(candidates)
    selected = _validate_class_i_fallback_selection(selected, candidates)
    selected = _recover_class_i_alpha2_only_groove1(selected)
    selected = _recover_class_i_missing_groove(selected)
    selected = _refine_ok_groove_nterm_boundary(selected)
    return _apply_requested_mutations(selected, mutations)


def trace_parse_class_i(
    seq: str,
    *,
    allele: str = "",
    gene: str = "",
) -> tuple[AlleleRecord, ParseTrace]:
    """Parse class I with full debug trace of scoring decisions.

    Returns (AlleleRecord, ParseTrace) — the trace contains all Cys pair
    classifications, junction scores, SP candidate scores, and boundary
    motif scores for debugging ground truth disagreements.
    """
    cleaned = _clean_seq(seq)
    trace = ParseTrace(sequence_len=len(cleaned), mhc_class="I")

    # Step 1: find and classify Cys pairs
    pairs = find_cys_pairs(cleaned)
    if pairs:
        annotated = tuple(classify_cys_pair(cleaned, c1, c2) for c1, c2, _sep in pairs)
        trace.cys_pairs = annotated
        for i, ann in enumerate(annotated):
            trace.log.append(
                f"Cys #{i + 1} C{ann.c1}-C{ann.c2} sep={ann.separation} groove={ann.groove_score:.1f} ig={ann.ig_score:.1f} → {ann.domain_type}"
            )
            trace.log.append(f"  evidence: {' '.join(ann.evidence)}")

    # Step 2: find groove pair and junction
    groove_classified = [a for a in trace.cys_pairs if a.domain_type in ("groove", "ambiguous")]
    if groove_classified:
        best_groove = max(groove_classified, key=lambda a: a.groove_score)
        jpos, jscore = find_junction(cleaned, best_groove.c1)
        trace.junction_pos = jpos
        trace.junction_score = jscore
        trace.log.append(f"Junction search near C{best_groove.c1}-10={best_groove.c1 - 10}: best at {jpos} score={jscore:.1f}")
        # Show top 3 junction candidates
        j_candidates = []
        for p in range(max(0, best_groove.c1 - 15), min(len(cleaned), best_groove.c1 - 5)):
            j_candidates.append((p, score_junction(cleaned, p)))
        j_candidates.sort(key=lambda x: -x[1])
        for p, s in j_candidates[:3]:
            motif = cleaned[p : p + 6] if p + 6 <= len(cleaned) else cleaned[p:]
            trace.log.append(f"  junction candidate pos={p} motif={motif} score={s:.1f}")

    # Step 3: run the actual parser
    result = decompose_class_i(cleaned, allele=allele, gene=gene)
    trace.selected_sp = result.mature_start

    # Step 4: log domain boundaries
    trace.log.append(f"Parse result: status={result.status} mature_start={result.mature_start}")
    if result.ok:
        trace.log.append(
            f"  [SP 0..{result.mature_start}] "
            f"[groove1 {result.mature_start}..{result.mature_start + result.groove1_len}] "
            f"[groove2 ..+{result.groove2_len}] "
            f"[Ig ..+{result.ig_domain_len}] "
            f"[tail ..+{result.tail_len}]"
        )

    # Step 5: score boundary motifs for the trace
    if result.ok and result.anchor_cys2 is not None:
        boundary_pos = result.anchor_cys2 + CLASS_I_ALPHA2_END_AFTER_CYS2
        bscore = score_groove_ig_boundary(cleaned, boundary_pos, "I")
        trace.boundary_scores["groove2_ig"] = bscore
        trace.log.append(f"Boundary groove2|Ig @{boundary_pos}: score={bscore:.1f}")

    return result, trace


_FALLBACK_MIN_IMGT_SCORE = -25.0
_CLASS_I_REROUTE_MIN_ALPHA2_SCORE = 30.0
_CLASS_I_OK_NO_IG_REJECT_SCORE = -45.0
_CLASS_I_OK_NO_IG_KEEP_HALF_SCORE = 50.0
_CLASS_I_OK_NO_IG_SHIFTED_ALPHA2_SCORE = 25.0
_CLASS_II_FRAGMENT_TRIM_MIN_SCORE = 50.0
_CLASS_II_FRAGMENT_TRIM_MIN_OVERHANG = 12


def _validate_class_i_fallback_selection(
    selected: AlleleRecord,
    candidates: Sequence[AlleleRecord],
) -> AlleleRecord:
    """Lazily validate Class I fallback and α3-lacking parses against IMGT G-DOMAIN profiles.

    Runs only on single-half fallbacks (``alpha1_only`` / ``alpha2_only``) or
    ``ok`` parses that lack a downstream α3 ``ig_domain`` (zero overhead on the
    vast majority of full-length Class I proteins with an intact α3 domain):
      - Detects shifted α2+α3 fragments admitted as ``ok`` without α3 (where
        ``groove2`` is actually α3 scoring ``<-45`` and ``groove1`` scores
        ``>=25`` as G-ALPHA2) and reroutes them cleanly to ``alpha2_only``.
      - Trims bogus ``groove2`` (exon-3 deletion/frameshift) or ``groove1``
        when one half scores ``<-45`` and the other scores ``>=50``.
      - Rejects α3 Ig-only / non-groove fragments (both halves failing IMGT)
        so they fall back honestly to ``missing_groove``.
      - Reroutes mis-assigned α2 fragments out of ``alpha1_only`` into
        ``alpha2_only`` when G-ALPHA1 scores ``<= 0`` and G-ALPHA2 scores ``> 30``.
    """
    if selected.status == "ok" and not selected.ig_domain and selected.groove1 and selected.groove2:
        aln = align_groove_to_imgt(selected.groove1, selected.groove2, mhc_class="I")
        sc1 = aln.alpha1.score if aln.alpha1 is not None else -999.0
        sc2 = aln.alpha2.score if aln.alpha2 is not None else -999.0
        if sc2 < _CLASS_I_OK_NO_IG_REJECT_SCORE:
            aln_g1_a2 = align_groove_to_imgt("", selected.groove1, mhc_class="I")
            sc_g1_a2 = aln_g1_a2.alpha2.score if aln_g1_a2.alpha2 is not None else -999.0
            if sc_g1_a2 >= _CLASS_I_OK_NO_IG_SHIFTED_ALPHA2_SCORE:
                return replace(
                    selected,
                    groove1="",
                    groove1_len=0,
                    groove2=selected.groove1,
                    groove2_len=selected.groove1_len,
                    groove_seq=selected.groove1,
                    ig_domain=selected.groove2,
                    ig_domain_len=selected.groove2_len,
                    status="alpha2_only",
                    anchor_type="imgt_rerouted_alpha2",
                    flags=_flags_to_tuple((*selected.flags, "rerouted_shifted_alpha2_alpha3")),
                )
            if sc1 >= _CLASS_I_OK_NO_IG_KEEP_HALF_SCORE:
                return replace(
                    selected,
                    groove2="",
                    groove2_len=0,
                    groove_seq=selected.groove1,
                    status="alpha1_only",
                    anchor_type="imgt_trimmed_bogus_alpha2",
                    flags=_flags_to_tuple((*selected.flags, "imgt_rejected_groove2")),
                )
            if sc1 < 0.0:
                remaining = [c for c in candidates if c.status != "ok"]
                if remaining:
                    return _validate_class_i_fallback_selection(_select_best_record_candidate(remaining), remaining)
        elif sc1 < _CLASS_I_OK_NO_IG_REJECT_SCORE and sc2 >= _CLASS_I_OK_NO_IG_KEEP_HALF_SCORE:
            return replace(
                selected,
                groove1="",
                groove1_len=0,
                groove_seq=selected.groove2,
                status="alpha2_only",
                anchor_type="imgt_trimmed_bogus_alpha1",
                flags=_flags_to_tuple((*selected.flags, "imgt_rejected_groove1")),
            )
        elif aln.alpha2 is not None and len(aln.alpha2.n_term_overhang) >= 20 and aln.alpha2.c_term_missing >= 20 and selected.sequence:
            realigned = _realign_shifted_class_i_ok(selected)
            if realigned is not None:
                return realigned

    if selected.status == "inferred_from_alpha3" and selected.groove1 and selected.groove2:
        aln = align_groove_to_imgt(selected.groove1, selected.groove2, mhc_class="I")
        sc1 = aln.alpha1.score if aln.alpha1 is not None else -999.0
        sc2 = aln.alpha2.score if aln.alpha2 is not None else -999.0
        if sc1 < _CLASS_I_OK_NO_IG_REJECT_SCORE and sc2 < -30.0:
            aln_g2_a1 = align_groove_to_imgt(selected.groove2, "", mhc_class="I").alpha1
            if aln_g2_a1 is not None and aln_g2_a1.score >= _CLASS_I_OK_NO_IG_KEEP_HALF_SCORE:
                n_ov = len(aln_g2_a1.n_term_overhang)
                c_ov = len(aln_g2_a1.c_term_overhang)
                trimmed = selected.groove2[n_ov : len(selected.groove2) - c_ov]
                g1 = trimmed if len(trimmed) >= 65 else selected.groove2
                return replace(
                    selected,
                    mature_start=0,
                    groove1=g1,
                    groove1_len=len(g1),
                    groove2="",
                    groove2_len=0,
                    groove_seq=g1,
                    status="alpha1_only",
                    anchor_type="imgt_rerouted_alpha1",
                    flags=_flags_to_tuple((*selected.flags, "rerouted_exon3_deleted_alpha1")),
                )
            remaining = [c for c in candidates if c.status not in ("inferred_from_alpha3", "ok")]
            if remaining:
                return _validate_class_i_fallback_selection(_select_best_record_candidate(remaining), remaining)
        elif sc1 < _CLASS_I_OK_NO_IG_REJECT_SCORE and sc2 >= _CLASS_I_OK_NO_IG_KEEP_HALF_SCORE:
            return replace(
                selected,
                mature_start=0,
                groove1="",
                groove1_len=0,
                groove_seq=selected.groove2,
                status="alpha2_only",
                anchor_type="imgt_trimmed_bogus_alpha1",
                flags=_flags_to_tuple((*selected.flags, "imgt_rejected_groove1")),
            )
        elif sc1 >= _CLASS_I_OK_NO_IG_KEEP_HALF_SCORE and sc2 < _CLASS_I_OK_NO_IG_REJECT_SCORE:
            return replace(
                selected,
                groove2="",
                groove2_len=0,
                groove_seq=selected.groove1,
                status="alpha1_only",
                anchor_type="imgt_trimmed_bogus_alpha2",
                flags=_flags_to_tuple((*selected.flags, "imgt_rejected_groove2")),
            )

    if selected.status == "alpha1_only" and selected.groove1:
        aln1 = align_groove_to_imgt(selected.groove1, "", mhc_class="I")
        sc1 = aln1.alpha1.score if aln1.alpha1 is not None else -999.0
        if sc1 <= 0.0:
            aln2 = align_groove_to_imgt("", selected.groove1, mhc_class="I")
            sc2 = aln2.alpha2.score if aln2.alpha2 is not None else -999.0
            if sc2 > _CLASS_I_REROUTE_MIN_ALPHA2_SCORE:
                return replace(
                    selected,
                    groove1="",
                    groove1_len=0,
                    groove2=selected.groove1,
                    groove2_len=selected.groove1_len,
                    groove_seq=selected.groove1,
                    status="alpha2_only",
                    anchor_type="imgt_rerouted_alpha2",
                    flags=_flags_to_tuple((*selected.flags, "rerouted_alpha2_only")),
                )
        if sc1 <= _FALLBACK_MIN_IMGT_SCORE:
            remaining = [c for c in candidates if c.status != "alpha1_only"]
            if remaining:
                return _validate_class_i_fallback_selection(_select_best_record_candidate(remaining), remaining)

    elif selected.status == "alpha2_only" and selected.groove2:
        aln2 = align_groove_to_imgt("", selected.groove2, mhc_class="I")
        sc2 = aln2.alpha2.score if aln2.alpha2 is not None else -999.0
        if sc2 <= _FALLBACK_MIN_IMGT_SCORE:
            remaining = [c for c in candidates if c.status != "alpha2_only"]
            if remaining:
                return _validate_class_i_fallback_selection(_select_best_record_candidate(remaining), remaining)

    return selected


def _validate_class_ii_fallback_selection(
    selected: AlleleRecord,
    candidates: Sequence[AlleleRecord],
    *,
    chain: str,
) -> AlleleRecord:
    """Lazily validate Class II single-domain/fragment fallbacks via IMGT profiles.

    Rejects out-of-frame translations and exon-3 Ig-domain-only fragments that
    otherwise fall through to ``fragment_fallback``, ``beta1_only_fallback``, or
    ``alpha1_only`` without a groove fold. For genuine ``fragment_fallback``
    grooves carrying a trailing partial exon-3 Ig overhang (>=12 aa after the
    canonical IMGT domain), trims the overhang into ``ig_domain``.
    """
    if selected.status not in ("fragment_fallback", "beta1_only_fallback", "alpha1_only"):
        return selected

    groove_seq = selected.groove1 if chain == "alpha" else selected.groove2
    if not groove_seq:
        return selected

    if chain == "alpha":
        aln = align_groove_to_imgt(groove_seq, "", mhc_class="II")
        dom = aln.alpha1
    else:
        aln = align_groove_to_imgt("", groove_seq, mhc_class="II")
        dom = aln.alpha2

    if dom is None or dom.score <= _FALLBACK_MIN_IMGT_SCORE:
        remaining = [c for c in candidates if c.status != selected.status]
        if remaining:
            return _validate_class_ii_fallback_selection(
                _select_best_record_candidate(remaining),
                remaining,
                chain=chain,
            )
        return selected

    if (
        selected.status == "fragment_fallback"
        and dom.score > _CLASS_II_FRAGMENT_TRIM_MIN_SCORE
        and len(dom.c_term_overhang) >= _CLASS_II_FRAGMENT_TRIM_MIN_OVERHANG
        and not selected.ig_domain
    ):
        trimmed_len = len(groove_seq) - len(dom.c_term_overhang)
        if 70 <= trimmed_len <= 98:
            trimmed_groove = groove_seq[:trimmed_len]
            ig_prefix = groove_seq[trimmed_len:]
            if chain == "alpha":
                return replace(
                    selected,
                    groove1=trimmed_groove,
                    groove1_len=len(trimmed_groove),
                    groove_seq=trimmed_groove,
                    ig_domain=ig_prefix,
                    ig_domain_len=len(ig_prefix),
                    flags=_flags_to_tuple((*selected.flags, "imgt_trimmed_c_overhang")),
                )
            return replace(
                selected,
                groove2=trimmed_groove,
                groove2_len=len(trimmed_groove),
                groove_seq=trimmed_groove,
                ig_domain=ig_prefix,
                ig_domain_len=len(ig_prefix),
                flags=_flags_to_tuple((*selected.flags, "imgt_trimmed_c_overhang")),
            )

    return selected


_OK_NTERM_OVERHANG_MIN_SCORE = 50.0
_OK_NTERM_OVERHANG_MIN_LEN = 8
_OK_OVERCUT_MIN_MISSING = 8
_OK_OVERCUT_MIN_SCORE_GAIN = 40.0
_OK_OVERCUT_MIN_RECOVERY = 5
_OK_OVERCUT_MIN_VALID_SP = 12


def _refine_ok_groove_nterm_boundary(selected: AlleleRecord) -> AlleleRecord:
    """Lazily refine anomalous N-terminal groove boundaries on ``ok`` parses via IMGT.

    Runs ONLY when an ``ok`` groove half falls outside its canonical length range
    (<0.2% of sequences; zero overhead on healthy grooves):
      1. **Over-long N-terminal overhang trim** (Class I ``groove1 > 100``, Class II
         ``groove1 > 98``, Class II ``groove2 > 105``): trims partial non-Met signal
         peptides, propeptides, and upstream 5'-UTR/intron overhangs (``>=8 aa``
         before IMGT pos 1) from the extracted groove while preserving ``mature_start``
         so signal-peptide cleavage coordinates on propeptide-bearing proteins stay
         exact.
      2. **SP over-cut recovery** (``mature_start > 0`` with abnormally short/shifted
         groove and ``n_term_missing >= 8``): checks ``sequence[:mature_start + len(groove)]``
         against IMGT and restores the true mature start (``0`` for leaderless
         mature-only chains or ``>= 12`` for full signal peptides) when the alignment
         gains ``> 40`` points and recovers ``>= 5`` N-terminal groove residues.
    """
    if selected.status != "ok" or not selected.sequence:
        return selected

    mhc_class = selected.mhc_class
    chain = selected.chain
    if mhc_class == "I" and chain == "alpha":
        groove = selected.groove1
        lo, hi = 80, 100
        is_g1 = True
    elif mhc_class == "II" and chain == "alpha":
        groove = selected.groove1
        lo, hi = 70, 98
        is_g1 = True
    elif mhc_class == "II" and chain == "beta":
        groove = selected.groove2
        lo, hi = 80, 105
        is_g1 = False
    else:
        return selected

    if not groove:
        return selected

    g_len = len(groove)
    over_long = g_len > hi
    under_short = g_len < lo and selected.mature_start > 0
    if not over_long and not under_short:
        return selected

    if is_g1:
        aln = align_groove_to_imgt(groove, "", mhc_class=mhc_class).alpha1
    else:
        aln = align_groove_to_imgt("", groove, mhc_class=mhc_class).alpha2
    if aln is None:
        return selected

    # 1. Over-long groove carrying an N-terminal partial-SP / propeptide / intron overhang.
    # Preserve mature_start so signal-peptide cleavage coordinates stay intact on
    # propeptide-bearing proteins; trim only the groove slice itself.
    n_ov = len(aln.n_term_overhang)
    if over_long and aln.score >= _OK_NTERM_OVERHANG_MIN_SCORE and n_ov >= _OK_NTERM_OVERHANG_MIN_LEN and aln.n_term_missing == 0:
        trimmed = groove[n_ov:]
        if lo <= len(trimmed) <= hi:
            if is_g1:
                new_groove_seq = trimmed + selected.groove2 if mhc_class == "I" else trimmed
                return replace(
                    selected,
                    groove1=trimmed,
                    groove1_len=len(trimmed),
                    groove_seq=new_groove_seq,
                    flags=_flags_to_tuple((*selected.flags, "imgt_trimmed_n_overhang")),
                )
            return replace(
                selected,
                groove2=trimmed,
                groove2_len=len(trimmed),
                groove_seq=trimmed,
                flags=_flags_to_tuple((*selected.flags, "imgt_trimmed_n_overhang")),
            )

    # 2. SP over-cut chopping >=8 conserved N-terminal groove residues.
    # Require the recovered mature_start to be either 0 (leaderless mature-only)
    # or >= 12 aa (plausible full-length signal peptide).
    if selected.mature_start > 0 and aln.n_term_missing >= _OK_OVERCUT_MIN_MISSING:
        g_end = selected.mature_start + g_len
        if g_end <= len(selected.sequence):
            cand = selected.sequence[:g_end]
            full_aln = (
                align_groove_to_imgt(cand, "", mhc_class=mhc_class).alpha1 if is_g1 else align_groove_to_imgt("", cand, mhc_class=mhc_class).alpha2
            )
            if (
                full_aln is not None
                and full_aln.score > aln.score + _OK_OVERCUT_MIN_SCORE_GAIN
                and full_aln.n_term_missing <= aln.n_term_missing - _OK_OVERCUT_MIN_RECOVERY
            ):
                new_ms = len(full_aln.n_term_overhang)
                c_ov = len(full_aln.c_term_overhang) if len(full_aln.c_term_overhang) >= _OK_NTERM_OVERHANG_MIN_LEN else 0
                new_g = cand[new_ms : len(cand) - c_ov]
                if (new_ms == 0 or new_ms >= _OK_OVERCUT_MIN_VALID_SP) and lo <= len(new_g) <= hi:
                    ig_prefix = cand[len(cand) - c_ov :] if c_ov > 0 else ""
                    new_ig = (ig_prefix + selected.ig_domain) if (ig_prefix and mhc_class == "II") else selected.ig_domain
                    if is_g1:
                        new_groove_seq = new_g + selected.groove2 if mhc_class == "I" else new_g
                        return replace(
                            selected,
                            mature_start=new_ms,
                            groove1=new_g,
                            groove1_len=len(new_g),
                            groove_seq=new_groove_seq,
                            ig_domain=new_ig,
                            ig_domain_len=len(new_ig),
                            flags=_flags_to_tuple((*selected.flags, "imgt_recovered_sp_overcut")),
                        )
                    return replace(
                        selected,
                        mature_start=new_ms,
                        groove2=new_g,
                        groove2_len=len(new_g),
                        groove_seq=new_g,
                        ig_domain=new_ig,
                        ig_domain_len=len(new_ig),
                        flags=_flags_to_tuple((*selected.flags, "imgt_recovered_sp_overcut")),
                    )

    return selected


_ALPHA2_ONLY_UPSTREAM_MIN_IG = 80
_ALPHA2_ONLY_UPSTREAM_MIN_POS = 85
_ALPHA2_ONLY_UPSTREAM_WINDOW = 120
_ALPHA2_ONLY_UPSTREAM_MIN_SCORE = 150.0
_ALPHA2_ONLY_UPSTREAM_MAX_CMIS = 3


def _recover_class_i_alpha2_only_groove1(selected: AlleleRecord) -> AlleleRecord:
    """Lazily recover an intact Class I alpha1 groove on upstream-extended ``alpha2_only`` parses.

    Full-length Class I proteins with long (60-210 aa) 5'-UTR, retained-intron, or
    propeptide N-terminal extensions exceed the primary parser's ``MAX_PLAUSIBLE_SP + 100``
    ceiling for ``alpha2_start`` and fall back to ``alpha2_only`` with ``groove1=""``.
    When an ``alpha2_only`` record has an intact alpha3 Ig domain (``>= 80 aa``) and
    ``>= 85 aa`` immediately upstream of ``groove2`` (<0.1% of Class I records), align
    the upstream 120 aa window against ``G-ALPHA1`` and promote to ``ok`` only if a
    complete, contiguous 80-100 aa alpha1 groove (score >= 150, zero C-terminal overhang
    against ``groove2``, ``n_term_missing == 0``, ``c_term_missing <= 3``) is found.
    """
    if (
        selected.status != "alpha2_only"
        or selected.mhc_class != "I"
        or selected.chain != "alpha"
        or not selected.sequence
        or not selected.groove2
        or selected.ig_domain_len < _ALPHA2_ONLY_UPSTREAM_MIN_IG
    ):
        return selected

    g2_pos = selected.sequence.find(selected.groove2)
    if g2_pos < _ALPHA2_ONLY_UPSTREAM_MIN_POS:
        return selected

    win_start = max(0, g2_pos - _ALPHA2_ONLY_UPSTREAM_WINDOW)
    win = selected.sequence[win_start:g2_pos]
    aln = align_groove_to_imgt(win, "", mhc_class="I").alpha1
    if aln is None:
        return selected

    if (
        aln.score < _ALPHA2_ONLY_UPSTREAM_MIN_SCORE
        or len(aln.c_term_overhang) > 0
        or aln.n_term_missing > 0
        or aln.c_term_missing > _ALPHA2_ONLY_UPSTREAM_MAX_CMIS
    ):
        return selected

    n_ov = len(aln.n_term_overhang)
    g1 = win[n_ov:]
    if not (80 <= len(g1) <= 100):
        return selected

    return replace(
        selected,
        status="ok",
        mature_start=0,
        groove1=g1,
        groove1_len=len(g1),
        groove_seq=g1 + selected.groove2,
        flags=_flags_to_tuple((*selected.flags, "imgt_recovered_upstream_alpha1")),
    )


_CLASS_II_MG_WINDOW = 300
_CLASS_II_MG_MIN_SCORE = 150.0
_CLASS_II_MG_MAX_CMIS = 3
_CLASS_I_MG_MIN_SCORE = 150.0


def _realign_shifted_class_i_ok(selected: AlleleRecord) -> Optional[AlleleRecord]:
    """Re-anchor an upstream-shifted Class I ``ok`` parse lacking ``ig_domain`` via IMGT."""
    seq = selected.sequence
    win2 = seq[:300]
    a2 = align_groove_to_imgt("", win2, mhc_class="I").alpha2
    if a2 is None or a2.score < _CLASS_I_MG_MIN_SCORE or a2.n_term_missing > 5 or a2.c_term_missing > 5:
        return None
    g2_start = len(a2.n_term_overhang)
    g2_end = len(win2) - len(a2.c_term_overhang)
    g2 = win2[g2_start:g2_end]
    if not (80 <= len(g2) <= 105) or g2_start < 75:
        return None
    win1_start = max(0, g2_start - 120)
    win1 = seq[win1_start:g2_start]
    a1 = align_groove_to_imgt(win1, "", mhc_class="I").alpha1
    if a1 is None or a1.score < 80.0 or len(a1.c_term_overhang) > 25 or a1.n_term_missing > 5 or a1.c_term_missing > 5:
        return None
    g1 = win1[len(a1.n_term_overhang) : len(win1) - len(a1.c_term_overhang)]
    if not (75 <= len(g1) <= 100):
        return None
    tail = seq[g2_end:]
    return replace(
        selected,
        mature_start=0,
        groove1=g1,
        groove1_len=len(g1),
        groove2=g2,
        groove2_len=len(g2),
        groove_seq=g1 + g2,
        tail=tail,
        tail_len=len(tail),
        flags=_flags_to_tuple((*selected.flags, "imgt_realigned_shifted_groove")),
    )


def _recover_class_i_missing_groove(selected: AlleleRecord) -> AlleleRecord:
    """Lazily recover intact Class I α1+α2 or disulfide-intact α2 grooves on ``missing_groove`` chains.

    Runs only on Class I ``missing_groove`` chains of length >= 120 (<0.6% of
    catalog rows; zero overhead on healthy parses). Recovers:
      1. Contiguous full α1+α2 chains (both >= 150 IMGT score) -> ``ok``.
      2. Disulfide-intact α2 chains (score >= 150, canonical Cys11 & Cys74,
         80-105 aa) -> ``alpha2_only`` with downstream α3 Ig detection.
    Non-functional exon-3-deleted/frameshifted/truncated alleles lacking α2
    stay ``missing_groove``.
    """
    if selected.status != "missing_groove" or selected.mhc_class != "I" or selected.chain != "alpha" or not selected.sequence:
        return selected
    seq = selected.sequence
    if len(seq) < 120:
        return selected

    # 1. Check for contiguous full alpha1 + alpha2
    win1 = seq[:240]
    a1 = align_groove_to_imgt(win1, "", mhc_class="I").alpha1
    if a1 is not None and a1.score >= _CLASS_I_MG_MIN_SCORE and a1.n_term_missing <= 5 and a1.c_term_missing <= 5:
        g1_start = len(a1.n_term_overhang)
        g1_end = len(win1) - len(a1.c_term_overhang)
        g1 = win1[g1_start:g1_end]
        if 75 <= len(g1) <= 100 and g1_end + 80 <= len(seq):
            win2 = seq[g1_end : g1_end + 120]
            a2 = align_groove_to_imgt("", win2, mhc_class="I").alpha2
            if (
                a2 is not None
                and a2.score >= _CLASS_I_MG_MIN_SCORE
                and len(a2.n_term_overhang) <= 3
                and a2.n_term_missing <= 5
                and a2.c_term_missing <= 5
            ):
                n2 = len(a2.n_term_overhang)
                g2_end = g1_end + len(win2) - len(a2.c_term_overhang)
                g2 = seq[g1_end + n2 : g2_end]
                if 80 <= len(g2) <= 105:
                    mature_start = g1_start if (12 <= g1_start <= 42 and seq.startswith("M") and has_plausible_sp_core(seq, g1_start)) else 0
                    tail = seq[g2_end:]
                    return replace(
                        selected,
                        status="ok",
                        mature_start=mature_start,
                        groove1=g1,
                        groove1_len=len(g1),
                        groove2=g2,
                        groove2_len=len(g2),
                        groove_seq=g1 + g2,
                        ig_domain="",
                        ig_domain_len=0,
                        tail=tail,
                        tail_len=len(tail),
                        anchor_type="imgt_class_i_groove",
                        flags=_flags_to_tuple((*selected.flags, "imgt_recovered_class_i_groove")),
                    )

    # 2. Check for disulfide-intact alpha2 (Cys11 and Cys74 both present)
    win2_full = seq[:260]
    a2_full = align_groove_to_imgt("", win2_full, mhc_class="I").alpha2
    if (
        a2_full is not None
        and a2_full.score >= _CLASS_I_MG_MIN_SCORE
        and a2_full.n_term_missing <= 5
        and a2_full.c_term_missing <= 5
        and a2_full.imgt_to_aa.get("11") == "C"
        and a2_full.imgt_to_aa.get("74") == "C"
    ):
        g2_start = len(a2_full.n_term_overhang)
        g2_end = len(win2_full) - len(a2_full.c_term_overhang)
        g2 = win2_full[g2_start:g2_end]
        if 80 <= len(g2) <= 105:
            ig_domain = ""
            ig_c1: Optional[int] = None
            ig_c2: Optional[int] = None
            tail = seq[g2_end:]
            downstream_igs = []
            for c1, c2, _sep in find_cys_pairs(seq):
                if g2_end - 5 <= c1 <= g2_end + 45:
                    ann = classify_cys_pair(seq, c1, c2)
                    if ann.domain_type in ("ig", "ambiguous") or ann.ig_score >= 2.0:
                        downstream_igs.append(ann)
            if downstream_igs:
                best_ig = max(downstream_igs, key=lambda a: (a.ig_score, -abs((a.c1 - g2_end) - 24)))
                ig_end = min(len(seq), best_ig.c2 + 20)
                ig_domain = seq[g2_end:ig_end]
                tail = seq[ig_end:]
                ig_c1, ig_c2 = best_ig.c1, best_ig.c2
            return replace(
                selected,
                status="alpha2_only",
                mature_start=0,
                groove1="",
                groove1_len=0,
                groove2=g2,
                groove2_len=len(g2),
                groove_seq=g2,
                ig_domain=ig_domain,
                ig_domain_len=len(ig_domain),
                tail=tail,
                tail_len=len(tail),
                anchor_type="imgt_class_i_alpha2",
                secondary_cys1=ig_c1,
                secondary_cys2=ig_c2,
                flags=_flags_to_tuple((*selected.flags, "imgt_recovered_class_i_groove")),
            )

    return selected


_SHIFTED_ALPHA_MAX_IG_SUBSCORE = -1.5
_SHIFTED_ALPHA_MIN_TAIL = 85
_SHIFTED_ALPHA_CUR_IG_MAX_SCORE = 50.0
_SHIFTED_ALPHA_CAND_IG_MIN_SCORE = 200.0
_SHIFTED_ALPHA_IMGT_G1_MIN_SCORE = 120.0


def recover_shifted_class_ii_alpha(selected: AlleleRecord) -> AlleleRecord:
    """Re-anchor Class II α ``ok`` parses where an upstream extension pushed α1 into ``ig_domain``.

    Full-length Class II alpha chains with long (70-130 aa) 5'-UTR or propeptide
    N-terminal extensions exceed ``MAX_PLAUSIBLE_SP``. When α1 itself carries an
    internal ~55-aa Cys-Cys pair (as in non-classical DMA α1), the primary
    parser can anchor ``ig_domain`` on that false upstream pair (producing a
    strongly negative ``ig_subscore``) and dump the true C-ALPHA2 Ig domain into
    ``tail`` (<0.2% of Class II alpha rows; zero overhead on healthy parses).

    Parameters
    ----------
    selected : AlleleRecord
        Candidate Class II alpha parse produced by ``decompose_class_ii_alpha``.

    Returns
    -------
    AlleleRecord
        Re-anchored ``ok`` record when a canonical downstream C-ALPHA2 domain
        (``score >= 200``, ``C23``, ``W41``, ``C104``) is found in ``tail``;
        otherwise ``selected`` unchanged.
    """
    if (
        selected.status != "ok"
        or selected.mhc_class != "II"
        or selected.chain != "alpha"
        or selected.ig_subscore > _SHIFTED_ALPHA_MAX_IG_SUBSCORE
        or selected.tail_len < _SHIFTED_ALPHA_MIN_TAIL
        or not selected.ig_domain
        or not selected.sequence
    ):
        return selected

    from .imgt_c_domain import align_c_domain_to_imgt

    cur_aln = align_c_domain_to_imgt(selected.ig_domain, domain="c_alpha2")
    if cur_aln.score >= _SHIFTED_ALPHA_CUR_IG_MAX_SCORE or (cur_aln.imgt_to_aa.get("23") == "C" and cur_aln.imgt_to_aa.get("104") == "C"):
        return selected

    seq = selected.sequence
    cur_ig_start = max(0, selected.anchor_cys1 - 23) if selected.anchor_cys1 is not None else seq.find(selected.ig_domain)
    if cur_ig_start < 0:
        return selected
    cur_ig_end = cur_ig_start + len(selected.ig_domain)

    best_match = None
    for c1, c2, _sep in find_cys_pairs(seq):
        ig_start = c1 - 23
        if ig_start < cur_ig_end - 10 or ig_start < 70:
            continue
        ann = classify_cys_pair(seq, c1, c2)
        if ann.domain_type != "ig" and ann.ig_score < 4.0:
            continue
        ig_end = min(len(seq), c2 + 20)
        cand_ig = seq[ig_start:ig_end]
        cand_aln = align_c_domain_to_imgt(cand_ig, domain="c_alpha2")
        if (
            cand_aln.score >= _SHIFTED_ALPHA_CAND_IG_MIN_SCORE
            and cand_aln.imgt_to_aa.get("23") == "C"
            and cand_aln.imgt_to_aa.get("41") == "W"
            and cand_aln.imgt_to_aa.get("104") == "C"
        ):
            if best_match is None or cand_aln.score > best_match[0]:
                best_match = (cand_aln.score, c1, c2, ig_start, ig_end, cand_ig, ann)

    if best_match is None:
        return selected

    _, best_c1, best_c2, ig_start, ig_end, cand_ig, best_ann = best_match

    # Determine α1 groove start immediately upstream of ig_start:
    # 1. Classical G-ALPHA1 IMGT alignment when strong (DRA/DQA/DPA extensions).
    # 2. Upstream false-anchor offset (DMA α1 C1 sits 23 aa downstream of mature
    #    N-terminus, matching HLA-DMA*01:01's 97-aa α1 domain).
    g1_start: Optional[int] = None
    win_start = max(0, ig_start - 115)
    win = seq[win_start:ig_start]
    a1_aln = align_groove_to_imgt(win, "", mhc_class="II").alpha1
    if (
        a1_aln is not None
        and a1_aln.score >= _SHIFTED_ALPHA_IMGT_G1_MIN_SCORE
        and a1_aln.n_term_missing == 0
        and a1_aln.c_term_missing <= _CLASS_II_MG_MAX_CMIS
        and len(a1_aln.c_term_overhang) <= 3
    ):
        cand_g1_start = win_start + len(a1_aln.n_term_overhang)
        if 70 <= ig_start - cand_g1_start <= 105:
            g1_start = cand_g1_start

    if g1_start is None and selected.anchor_cys1 is not None:
        cand_g1_start = max(0, selected.anchor_cys1 - 23)
        if 65 <= ig_start - cand_g1_start <= 105:
            g1_start = cand_g1_start

    if g1_start is None:
        return selected

    groove1 = seq[g1_start:ig_start]
    tail = seq[ig_end:]
    kept_flags = tuple(f for f in selected.flags if not f.startswith(("alpha1_short", "groove1_short")))
    flags = _flags_to_tuple((*kept_flags, "imgt_recovered_shifted_class_ii_alpha"))
    return replace(
        selected,
        status="ok",
        mature_start=0,
        groove1=groove1,
        groove1_len=len(groove1),
        groove2="",
        groove2_len=0,
        groove_seq=groove1,
        ig_domain=cand_ig,
        ig_domain_len=len(cand_ig),
        ig_subscore=round(best_ann.ig_score * 0.35, 3),
        tail=tail,
        tail_len=len(tail),
        anchor_type="alpha2_cys",
        anchor_cys1=best_c1,
        anchor_cys2=best_c2,
        flags=flags,
    )


def _recover_shifted_class_ii_beta_ok(selected: AlleleRecord) -> AlleleRecord:
    """Re-anchor Class II β ``ok`` parses where an upstream extension pushed β1 into ``ig_domain``."""
    if selected.status != "ok" or selected.mhc_class != "II" or selected.chain != "beta" or selected.ig_domain_len < 102 or not selected.groove2:
        return selected
    aln = align_groove_to_imgt("", selected.groove2, mhc_class="II").alpha2
    if aln is None or aln.score >= -30.0:
        return selected
    recovered = _recover_class_ii_missing_groove(replace(selected, status="missing_groove"), chain="beta")
    if recovered.status != "missing_groove":
        return recovered
    return selected


def _recover_class_ii_missing_groove(selected: AlleleRecord, *, chain: str) -> AlleleRecord:
    """Lazily recover intact Class II alpha1/beta1 grooves on ``missing_groove`` chains.

    Full-length Class II chains with long (50-100 aa) 5'-UTR/propeptide/intron
    extensions or mutated β1/β2 disulfide cysteines (e.g. rodent H2-Ob / DOB,
    exon-3-deleted α1+TM isoforms) bypass the Cys-pair-anchored primary parser
    and fall into ``missing_groove`` (<0.7% of catalog rows; zero overhead on
    healthy parses). Aligns ``sequence[:260]`` against IMGT ``G-ALPHA1`` /
    ``G-BETA`` and promotes only high-confidence complete grooves
    (``score >= 150``, ``n_term_missing == 0``, ``c_term_missing <= 3``).
    """
    if selected.status != "missing_groove" or selected.mhc_class != "II" or selected.chain != chain or not selected.sequence:
        return selected

    seq = selected.sequence
    if len(seq) < 100:
        return selected

    win = seq[:_CLASS_II_MG_WINDOW]
    aln = align_groove_to_imgt(win, "", mhc_class="II").alpha1 if chain == "alpha" else align_groove_to_imgt("", win, mhc_class="II").alpha2
    if aln is None:
        return selected
    if aln.score < _CLASS_II_MG_MIN_SCORE or aln.n_term_missing > 0 or aln.c_term_missing > _CLASS_II_MG_MAX_CMIS:
        return selected

    n_ov = len(aln.n_term_overhang)
    c_ov = len(aln.c_term_overhang)
    g_end = len(win) - c_ov
    groove = win[n_ov:g_end]
    lo_any, lo_ok, hi_ok = (70, 70, 98) if chain == "alpha" else (75, 80, 105)
    if not (lo_any <= len(groove) <= hi_ok):
        return selected

    mature_start = n_ov if (12 <= n_ov <= 42 and seq.startswith("M") and has_plausible_sp_core(seq, n_ov)) else 0

    ig_domain = ""
    ig_c1: Optional[int] = None
    ig_c2: Optional[int] = None
    tail = seq[g_end:]
    status = "alpha1_only" if chain == "alpha" else "beta1_only_fallback"

    if lo_ok <= len(groove) <= hi_ok:
        downstream_igs = []
        for c1, c2, _sep in find_cys_pairs(seq):
            if g_end - 5 <= c1 <= g_end + 45:
                ann = classify_cys_pair(seq, c1, c2)
                if ann.domain_type in ("ig", "ambiguous") or ann.ig_score >= 2.0:
                    downstream_igs.append(ann)
        if downstream_igs:
            best_ig = max(downstream_igs, key=lambda a: (a.ig_score, -abs((a.c1 - g_end) - 24)))
            ig_end = min(len(seq), best_ig.c2 + 20)
            ig_domain = seq[g_end:ig_end]
            tail = seq[ig_end:]
            ig_c1, ig_c2 = best_ig.c1, best_ig.c2
            status = "ok"

    flags = _flags_to_tuple((*selected.flags, "imgt_recovered_class_ii_groove"))
    if chain == "alpha":
        return replace(
            selected,
            status=status,
            mature_start=mature_start,
            groove1=groove,
            groove1_len=len(groove),
            groove2="",
            groove2_len=0,
            groove_seq=groove,
            ig_domain=ig_domain,
            ig_domain_len=len(ig_domain),
            tail=tail,
            tail_len=len(tail),
            anchor_type=("imgt_class_ii_alpha" if ig_c1 is None else "alpha2_cys"),
            anchor_cys1=ig_c1,
            anchor_cys2=ig_c2,
            flags=flags,
        )
    return replace(
        selected,
        status=status,
        mature_start=mature_start,
        groove1="",
        groove1_len=0,
        groove2=groove,
        groove2_len=len(groove),
        groove_seq=groove,
        ig_domain=ig_domain,
        ig_domain_len=len(ig_domain),
        tail=tail,
        tail_len=len(tail),
        anchor_type=("imgt_class_ii_beta" if ig_c1 is None else "beta2_cys"),
        anchor_cys1=ig_c1,
        anchor_cys2=ig_c2,
        flags=flags,
    )


def _validate_early_fallback(
    early_result: AlleleRecord,
    *,
    grammar: GrammarSpec,
    cleaned: str,
    allele: str,
    gene: str,
) -> AlleleRecord:
    """Validate early-shortcut fallback results from ``prepare_parse_inputs()``."""
    fallback_missing = _missing_groove_result(
        allele=allele,
        gene=gene,
        mhc_class=grammar.mhc_class,
        chain=grammar.chain,
        sequence=cleaned,
        seq_len=len(cleaned),
        flags=grammar.missing_no_anchor_flags,
    )
    if grammar.mhc_class == "I":
        validated = _validate_class_i_fallback_selection(early_result, [early_result, fallback_missing])
        return _recover_class_i_missing_groove(validated)
    validated = _validate_class_ii_fallback_selection(early_result, [early_result, fallback_missing], chain=grammar.chain)
    return _recover_class_ii_missing_groove(validated, chain=grammar.chain)


# ---------------------------------------------------------------------------
# Class II alpha groove parser
# ---------------------------------------------------------------------------


def decompose_class_ii_alpha(
    seq: str,
    *,
    allele: str = "",
    gene: str = "",
    mutations: str | Sequence[object] = (),
    features: Optional[SequenceFeatures] = None,
    use_early_shortcuts: bool = True,
) -> AlleleRecord:
    """Parse a class-II alpha chain via the shared grammar-driven engine.

    Enumerates a small top-K set of primary full parses, then lets them
    compete with fragment and missing-groove explanations.
    """
    grammar = grammar_spec("II", "alpha")
    flags: list[str] = []
    early_result, cleaned, _pairs, annotated, sp_est = prepare_parse_inputs(
        seq,
        grammar=grammar,
        allele=allele,
        gene=gene,
        features=features,
        use_early_shortcuts=use_early_shortcuts,
    )
    if early_result is not None:
        early_result = _validate_early_fallback(early_result, grammar=grammar, cleaned=cleaned, allele=allele, gene=gene)
        return _apply_requested_mutations(early_result, mutations)

    candidates: list[AlleleRecord] = []
    selections = collect_primary_parse_candidates(
        cleaned,
        grammar=grammar,
        annotated=annotated,
        sp_estimate=sp_est,
        features=features,
    )
    best_record = None
    expand_primary = True
    if selections:
        best_record = build_primary_result(
            allele=allele,
            gene=gene,
            seq=cleaned,
            grammar=grammar,
            selection=selections[0],
            sp_estimate=sp_est,
            features=features,
            flags=flags,
        )
        _append_record_candidate(candidates, best_record)
        expand_primary = _should_expand_primary_competition(
            selections,
            best_record,
            grammar=grammar,
            features=features,
            use_early_shortcuts=use_early_shortcuts,
        )
        if expand_primary:
            for selection in selections[1:]:
                _append_record_candidate(
                    candidates,
                    build_primary_result(
                        allele=allele,
                        gene=gene,
                        seq=cleaned,
                        grammar=grammar,
                        selection=selection,
                        sp_estimate=sp_est,
                        features=features,
                        flags=flags,
                    ),
                )

    weak_alpha_primary = (
        best_record is None
        or best_record.status != "ok"
        or best_record.parse_candidate.support_state != "support_present"
        or best_record.ig_subscore <= -3.0
        or best_record.candidate_score <= 0.0
        or _record_has_short_flag(best_record)
    )
    if weak_alpha_primary:
        _append_record_candidate(
            candidates,
            _build_class_ii_alpha1_salvage_result(seq=cleaned, allele=allele, gene=gene, features=features),
        )

    if len(cleaned) <= grammar.fragment_max_len:
        _append_record_candidate(
            candidates,
            _class_ii_fragment_result(seq=cleaned, allele=allele, gene=gene, chain="alpha"),
        )

    _append_record_candidate(
        candidates,
        _missing_groove_result(
            allele=allele,
            gene=gene,
            mhc_class="II",
            chain="alpha",
            sequence=cleaned,
            seq_len=len(cleaned),
            flags=grammar.missing_no_anchor_flags,
        ),
    )
    selected = _select_best_record_candidate(candidates)
    selected = _validate_class_ii_fallback_selection(selected, candidates, chain="alpha")
    selected = _recover_class_ii_missing_groove(selected, chain="alpha")
    selected = recover_shifted_class_ii_alpha(selected)
    selected = _refine_ok_groove_nterm_boundary(selected)
    return _apply_requested_mutations(selected, mutations)


# ---------------------------------------------------------------------------
# Class II beta groove parser
# ---------------------------------------------------------------------------


def decompose_class_ii_beta(
    seq: str,
    *,
    allele: str = "",
    gene: str = "",
    mutations: str | Sequence[object] = (),
    features: Optional[SequenceFeatures] = None,
    use_early_shortcuts: bool = True,
) -> AlleleRecord:
    """Parse a class-II beta chain via the shared grammar-driven engine.

    Enumerates a small top-K set of primary full parses, then lets them
    compete with β1-only salvage, fragment, and missing-groove
    explanations.
    """
    grammar = grammar_spec("II", "beta")
    flags: list[str] = []
    early_result, cleaned, _pairs, annotated, sp_est = prepare_parse_inputs(
        seq,
        grammar=grammar,
        allele=allele,
        gene=gene,
        features=features,
        use_early_shortcuts=use_early_shortcuts,
    )
    if early_result is not None:
        early_result = _validate_early_fallback(early_result, grammar=grammar, cleaned=cleaned, allele=allele, gene=gene)
        return _apply_requested_mutations(early_result, mutations)

    candidates: list[AlleleRecord] = []
    beta_resolver, beta1_ann = build_beta_secondary_resolver(cleaned, annotated, features)
    selections = collect_primary_parse_candidates(
        cleaned,
        grammar=grammar,
        annotated=annotated,
        sp_estimate=sp_est,
        features=features,
        secondary_resolver=beta_resolver,
    )
    best_record = None
    expand_primary = True
    if selections:
        best_record = build_primary_result(
            allele=allele,
            gene=gene,
            seq=cleaned,
            grammar=grammar,
            selection=selections[0],
            sp_estimate=sp_est,
            features=features,
            flags=flags,
            secondary_pair=selections[0].secondary_pair,
        )
        _append_record_candidate(candidates, best_record)
        expand_primary = _should_expand_primary_competition(
            selections,
            best_record,
            grammar=grammar,
            features=features,
            use_early_shortcuts=use_early_shortcuts,
        )
        if expand_primary:
            for selection in selections[1:]:
                record = build_primary_result(
                    allele=allele,
                    gene=gene,
                    seq=cleaned,
                    grammar=grammar,
                    selection=selection,
                    sp_estimate=sp_est,
                    features=features,
                    flags=flags,
                    secondary_pair=selection.secondary_pair,
                )
                _append_record_candidate(candidates, record)

    weak_beta_primary = (
        best_record is None
        or best_record.status != "ok"
        or best_record.parse_candidate.support_state != "support_present"
        or best_record.ig_subscore <= -3.0
        or best_record.candidate_score <= 0.0
        or _record_has_short_flag(best_record)
        or (beta1_ann is not None and best_record.anchor_cys1 == beta1_ann.c1 and best_record.anchor_cys2 == beta1_ann.c2)
    )
    if beta1_ann is not None and weak_beta_primary:
        _append_record_candidate(
            candidates,
            _build_class_ii_beta1_salvage_result(
                seq=cleaned,
                allele=allele,
                gene=gene,
                beta1_ann=beta1_ann,
                features=features,
            ),
        )

    if len(cleaned) <= grammar.fragment_max_len:
        _append_record_candidate(
            candidates,
            _class_ii_fragment_result(seq=cleaned, allele=allele, gene=gene, chain="beta"),
        )

    missing_flags = ("missing_support_anchor", "beta1_salvage_failed") if beta1_ann is not None else grammar.missing_no_anchor_flags
    _append_record_candidate(
        candidates,
        _missing_groove_result(
            allele=allele,
            gene=gene,
            mhc_class="II",
            chain="beta",
            sequence=cleaned,
            seq_len=len(cleaned),
            anchor_type=("beta1_cys" if beta1_ann is not None else ""),
            anchor_cys1=(beta1_ann.c1 if beta1_ann is not None else None),
            anchor_cys2=(beta1_ann.c2 if beta1_ann is not None else None),
            flags=missing_flags,
        ),
    )
    selected = _select_best_record_candidate(candidates)
    selected = _validate_class_ii_fallback_selection(selected, candidates, chain="beta")
    selected = _recover_shifted_class_ii_beta_ok(selected)
    selected = _recover_class_ii_missing_groove(selected, chain="beta")
    selected = _refine_ok_groove_nterm_boundary(selected)
    return _apply_requested_mutations(selected, mutations)


# ---------------------------------------------------------------------------
# Dispatch
# ---------------------------------------------------------------------------


@lru_cache(maxsize=4096)
def _decompose_domains_cached(
    cleaned_seq: str,
    mhc_class: str,
    chain: str,
    allele: str,
    gene: str,
    species: str,
    use_early_shortcuts: bool,
) -> AlleleRecord:
    """Cache exact-sequence parses for repeated proteins with identical metadata."""
    features = analyze_sequence(cleaned_seq)
    return decompose_domains(
        cleaned_seq,
        mhc_class=mhc_class,
        chain=chain or None,
        allele=allele,
        gene=gene,
        species=species or None,
        features=features,
        use_early_shortcuts=use_early_shortcuts,
    )


def decompose_domains(
    seq: str,
    *,
    mhc_class: str,
    chain: Optional[str] = None,
    allele: str = "",
    gene: str = "",
    species: Optional[str] = None,
    mutations: str | Sequence[object] = (),
    features: Optional[SequenceFeatures] = None,
    use_early_shortcuts: bool = True,
) -> AlleleRecord:
    """Dispatch groove parsing by class and chain.

    If ``mutations`` is provided, the groove is first extracted from the
    wild-type sequence (preserving Cys-pair detection), then the mutations
    are applied to the result.  Mutations use mature protein numbering
    (1-indexed) and can be a single string (``"K66A"``) or a sequence of
    strings, tuples, or mhcgnomes Mutation objects.
    """
    nc = normalize_mhc_class(mhc_class)
    normalized_mutations = _normalize_mutations(mutations)
    cleaned_seq = features.seq if features is not None else _clean_seq(seq)
    if features is None and not normalized_mutations:
        return _decompose_domains_cached(
            cleaned_seq,
            nc,
            str(chain or ""),
            allele,
            gene,
            str(species or ""),
            use_early_shortcuts,
        )

    gene_token = _normalized_gene_token(gene, allele)

    # Filter non-MHC genes (TAP1, CIITA, HM13, etc.).
    # mhcgnomes classification uses the species constraint when present;
    # the helper retains a small local set for unscoped non-MHC labels.
    if is_non_mhc_gene(gene or allele, species=species):
        return _attach_parse_candidate(
            AlleleRecord(
                allele=allele,
                gene=gene,
                mhc_class=nc or mhc_class,
                chain=str(chain or ""),
                sequence=cleaned_seq,
                seq_len=len(cleaned_seq),
                status="non_groove",
                anchor_type="non_mhc_gene",
                flags=("non_mhc_gene",),
            )
        )

    # Infer class from the species-aware mhcgnomes classifier. Ambiguous
    # unscoped gene labels remain unresolved rather than using duplicate local
    # suffix rules that can disagree with the ontology.
    if nc not in ("I", "II") and (gene or allele):
        gc = parse_gene_class(gene or allele, species=species)
        if gc is not None:
            gc_class = gc.get("mhc_class")
            gc_chain = gc.get("chain")
            if gc_class == "I":
                nc = "I"
            elif gc_class == "II":
                nc = "II"
                if gc_chain in ("alpha", "beta"):
                    chain = gc_chain

    if gene_token in {"B2M", "BETA-2-MICROGLOBULIN"}:
        chain_token = str(chain or "").strip().lower()
        inferred_chain = ""
        if nc == "I":
            inferred_chain = "alpha"
        elif chain_token in {"a", "alpha", "mhc_a"}:
            inferred_chain = "alpha"
        elif chain_token in {"b", "beta", "mhc_b"}:
            inferred_chain = "beta"
        else:
            inferred_chain = _class_ii_chain_from_name(gene=gene, allele=allele) or ""
        return _attach_parse_candidate(
            AlleleRecord(
                allele=allele,
                gene=gene,
                mhc_class=nc or mhc_class,
                chain=inferred_chain,
                sequence=cleaned_seq,
                seq_len=len(cleaned_seq),
                status="non_groove",
                anchor_type="excluded_gene",
                flags=("non_groove_gene",),
            )
        )

    if features is None:
        features = analyze_sequence(cleaned_seq)

    if nc == "I":
        result = decompose_class_i(
            cleaned_seq,
            allele=allele,
            gene=gene,
            features=features,
            use_early_shortcuts=use_early_shortcuts,
        )
        if normalized_mutations:
            result = apply_mutations(result, normalized_mutations)
        result = _refine_status(result)
        if gene_token in NON_GROOVE_GENES and "non_groove_gene" not in result.flags:
            result = replace(result, flags=_flags_to_tuple((*result.flags, "non_groove_gene")))
        return _attach_parse_candidate(result)
    if nc not in ("I", "II"):
        # Unknown class — try all three parsers and pick the best.
        # This handles sequences with missing or unrecognized metadata
        # (common in reptiles, amphibians, and non-model organisms).
        candidates: list[AlleleRecord] = []
        for parser, name in [
            (decompose_class_i, "class_I"),
            (decompose_class_ii_beta, "class_II_beta"),
            (decompose_class_ii_alpha, "class_II_alpha"),
        ]:
            try:
                r = parser(
                    cleaned_seq,
                    allele=allele,
                    gene=gene,
                    features=features,
                    use_early_shortcuts=use_early_shortcuts,
                )
                if r.ok and r.mature_start >= 0:
                    candidates.append(r)
            except ValueError:
                pass
        result = _select_best_viable_record(candidates)
        if result is not None:
            if normalized_mutations:
                result = apply_mutations(result, normalized_mutations)
            result = _refine_status(result)
            return _attach_parse_candidate(result)
        # All parsers failed — return a structured failure (or fail loudly if mutations requested)
        failed = AlleleRecord(
            allele=allele,
            gene=gene,
            mhc_class=mhc_class or "",
            chain=str(chain or ""),
            sequence=cleaned_seq,
            seq_len=len(cleaned_seq),
            status="missing_groove",
            flags=("unknown_class_all_parsers_failed",),
        )
        if normalized_mutations:
            apply_mutations(failed, normalized_mutations)
        return _attach_parse_candidate(failed)

    chain_token = str(chain or "").strip().lower()
    result: Optional[AlleleRecord] = None
    if chain_token in {"a", "alpha", "mhc_a"}:
        result = decompose_class_ii_alpha(
            cleaned_seq,
            allele=allele,
            gene=gene,
            features=features,
            use_early_shortcuts=use_early_shortcuts,
        )
    elif chain_token in {"b", "beta", "mhc_b"}:
        result = decompose_class_ii_beta(
            cleaned_seq,
            allele=allele,
            gene=gene,
            features=features,
            use_early_shortcuts=use_early_shortcuts,
        )
    elif chain_token == "unknown":
        # Unknown chain for class II — try both and pick best
        alpha_r = decompose_class_ii_alpha(
            cleaned_seq,
            allele=allele,
            gene=gene,
            features=features,
            use_early_shortcuts=use_early_shortcuts,
        )
        beta_r = decompose_class_ii_beta(
            cleaned_seq,
            allele=allele,
            gene=gene,
            features=features,
            use_early_shortcuts=use_early_shortcuts,
        )
        result = _select_best_viable_record([alpha_r, beta_r])
    elif chain_token:
        # Unrecognized chain token — try both as fallback
        alpha_r = decompose_class_ii_alpha(
            cleaned_seq,
            allele=allele,
            gene=gene,
            features=features,
            use_early_shortcuts=use_early_shortcuts,
        )
        beta_r = decompose_class_ii_beta(
            cleaned_seq,
            allele=allele,
            gene=gene,
            features=features,
            use_early_shortcuts=use_early_shortcuts,
        )
        result = _select_best_viable_record([alpha_r, beta_r])
    else:
        # Infer chain from gene name
        name_chain = _class_ii_chain_from_name(gene=gene, allele=allele)
        if name_chain == "alpha":
            result = decompose_class_ii_alpha(
                cleaned_seq,
                allele=allele,
                gene=gene,
                features=features,
                use_early_shortcuts=use_early_shortcuts,
            )
        elif name_chain == "beta":
            result = decompose_class_ii_beta(
                cleaned_seq,
                allele=allele,
                gene=gene,
                features=features,
                use_early_shortcuts=use_early_shortcuts,
            )
        else:
            # Last resort: try both parsers
            alpha_r = decompose_class_ii_alpha(
                cleaned_seq,
                allele=allele,
                gene=gene,
                features=features,
                use_early_shortcuts=use_early_shortcuts,
            )
            beta_r = decompose_class_ii_beta(
                cleaned_seq,
                allele=allele,
                gene=gene,
                features=features,
                use_early_shortcuts=use_early_shortcuts,
            )
            result = _select_best_viable_record([alpha_r, beta_r])
            if result is None:
                result = AlleleRecord(
                    allele=allele,
                    gene=gene,
                    mhc_class="II",
                    chain="",
                    sequence=features.seq,
                    seq_len=features.seq_len,
                    status="chain_inference_failed",
                    anchor_type="chain_inference",
                    flags=_flags_to_tuple(
                        (
                            f"alpha_status={alpha_r.status}",
                            f"beta_status={beta_r.status}",
                        )
                    ),
                )

    if result is None:
        result = AlleleRecord(
            allele=allele,
            gene=gene,
            mhc_class="II",
            chain=str(chain or ""),
            sequence=features.seq,
            seq_len=features.seq_len,
            status="missing_groove",
            flags=("class_ii_all_parsers_failed",),
        )
    if normalized_mutations:
        result = apply_mutations(result, normalized_mutations)
    result = _refine_status(result)
    if gene_token in NON_GROOVE_GENES and "non_groove_gene" not in result.flags:
        result = replace(result, flags=_flags_to_tuple((*result.flags, "non_groove_gene")))
    return _attach_parse_candidate(result)


def is_class_ii_alpha_gene(gene: str) -> bool:
    """Whether a gene name corresponds to a class II alpha chain.

    NOTE: This function uses a trailing-letter heuristic as a fallback
    (gene ending in "A" → alpha). This can misclassify fish class I
    genes (UBA, UCA, etc.) as class II alpha. Callers should gate on
    mhc_class == "II" before using this function.
    """
    token = str(gene or "").strip().upper()
    if not token:
        return False
    gene_body = token.rsplit("-", 1)[-1]
    return gene_body.startswith(CLASS_II_ALPHA_GENE_PREFIXES) or gene_body.endswith("A")


# Backward compatibility aliases
extract_groove = decompose_domains


parse_class_i = decompose_class_i


parse_class_ii_alpha = decompose_class_ii_alpha


parse_class_ii_beta = decompose_class_ii_beta
