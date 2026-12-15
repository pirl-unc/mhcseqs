from types import SimpleNamespace

import pytest

import mhcseqs.domain_parsing as domain_parsing
from mhcseqs.domain_parsing import (
    MAX_PLAUSIBLE_SP,
    MIN_FUNCTIONAL_GROOVE_HALF_LEN,
    NON_GROOVE_GENES,
    AlleleRecord,
    classify_cys_pair,
    classify_domain_fold,
    decompose_class_i,
    decompose_class_ii_alpha,
    decompose_class_ii_beta,
    decompose_domains,
    detect_h_region,
    estimate_sp_from_h_region,
    fast_sp_triage,
    find_cys_pairs,
    find_junction,
    refine_signal_peptide,
    score_cys_flanking_properties,
    score_groove_ig_boundary,
    score_junction,
    sp_boundary_excluded,
    trace_parse_class_i,
)

# HLA-A*02:01 mature sequence (from UniProt P01892, no signal peptide)
HLA_A0201_MATURE = (
    "GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDGETRKVKAHSQTHRVDLG"
    "TLRGYYNQSEAGSHTVQRMYGCDVGSDWRFLRGYHQYAYDGKDYIALKEDLRSWTAADMAAQTTKHKWEAAHVAEQLRA"
    "YLEGTCVEWLRRYLENGKETLQRTDAPKTHMTHHAVSDHEATLRCWALSFYPAEITLTWQRDGEDQTQDTELVETRPAGD"
    "GTFQKWAAVVVPSGQEQRYTCHVQHEGLPKPLTLRWEPSSQPTIPIVGIIAGLVLFGAVITGAVVAAVMWRRKSSDRKGGSYSQAASSDSAQGSDVSLTACKV"
)


def test_primary_candidate_materializes_whole_parse_score():
    """The score used to form the beam must survive final record ranking."""
    features = domain_parsing.analyze_sequence(HLA_A0201_MATURE)
    grammar = domain_parsing.grammar_spec("I", "alpha")
    early_result, cleaned, _pairs, annotated, sp_estimate = domain_parsing.prepare_parse_inputs(
        HLA_A0201_MATURE,
        grammar=grammar,
        allele="HLA-A*02:01",
        gene="A",
        features=features,
        use_early_shortcuts=False,
    )
    assert early_result is None
    selections = domain_parsing.collect_primary_parse_candidates(
        cleaned,
        grammar=grammar,
        annotated=annotated,
        sp_estimate=sp_estimate,
        features=features,
        secondary_resolver=domain_parsing.build_class_i_secondary_resolver(cleaned, annotated, features),
    )
    assert selections

    record = domain_parsing.build_primary_result(
        allele="HLA-A*02:01",
        gene="A",
        seq=cleaned,
        grammar=grammar,
        selection=selections[0],
        sp_estimate=sp_estimate,
        features=features,
    )

    assert record.candidate_score == pytest.approx(selections[0].selection_score)
    assert record.parse_score == pytest.approx(record.sp_subscore + record.groove_subscore + record.ig_subscore + record.tail_subscore)


def test_primary_candidate_beam_keeps_four_distinct_architectures(monkeypatch):
    """Issue #15 calls for a small 3-5 candidate whole-parse beam."""
    import mhcseqs.domain_scoring as domain_scoring

    annotations = tuple(
        domain_parsing.CysPairAnnotation(
            c1=c1,
            c2=c1 + 40,
            separation=40,
            groove_score=float(c1),
            ig_score=0.0,
            domain_type="groove",
        )
        for c1 in (10, 20, 30, 40, 50)
    )
    monkeypatch.setattr(
        domain_scoring,
        "_build_parse_scaffold",
        lambda _seq, c1, *_args, **_kwargs: SimpleNamespace(c1=c1),
    )
    monkeypatch.setattr(
        domain_scoring,
        "_enumerate_mature_starts",
        lambda scaffold, **_kwargs: scaffold.c1 // 10,
    )
    monkeypatch.setattr(
        domain_scoring,
        "_score_primary_candidate_selection",
        lambda _seq, *, scaffold, **_kwargs: float(scaffold.c1),
    )

    selections = domain_parsing.collect_primary_parse_candidates(
        "A" * 200,
        grammar=domain_parsing.grammar_spec("II", "alpha"),
        annotated=annotations,
        sp_estimate=0,
    )

    assert [selection.anchor.c1 for selection in selections] == [50, 40, 30, 20]


def test_find_cys_pairs_basic():
    seq = "A" * 20 + "C" + "A" * 60 + "C" + "A" * 20
    pairs = find_cys_pairs(seq)
    assert len(pairs) == 1
    assert pairs[0] == (20, 81, 61)


def test_find_cys_pairs_no_pairs():
    assert find_cys_pairs("AAAAAAA") == []


def test_decompose_class_i_a0201():
    result = decompose_class_i(HLA_A0201_MATURE, allele="HLA-A*02:01")
    assert result.ok
    assert result.status == "ok"
    assert result.mhc_class == "I"
    assert result.chain == "alpha"
    assert 85 <= result.groove1_len <= 95
    assert 88 <= result.groove2_len <= 98
    assert result.groove_seq == result.groove1 + result.groove2
    # Ig domain and tail should be populated for full-length sequences
    assert result.ig_domain_len > 0
    assert result.tail_len > 0
    assert result.parse_score > 0
    assert result.parse_score == result.sp_subscore + result.groove_subscore + result.ig_subscore + result.tail_subscore


def test_class_i_domain_architecture_is_g_to_c_like_to_tm():
    result = decompose_class_i(HLA_A0201_MATURE, allele="HLA-A*02:01")
    assert result.ok
    tokens = [domain.token for domain in result.domains]
    assert tokens[:3] == ["g_alpha1", "g_alpha2", "c1_alpha3"]
    assert "transmembrane" in tokens
    assert tokens[-1] == "cytoplasmic_tail"
    assert "g_alpha2" in result.domain_architecture
    assert "|" in result.domain_architecture
    assert ">" not in result.domain_architecture
    assert "c1_alpha3" in result.domain_spans
    alpha2 = next(domain for domain in result.domains if domain.token == "g_alpha2")
    assert any(ev.startswith("g_domain_disulfide=") for ev in alpha2.evidence)


def test_class_i_mutated_alpha3_cys1_does_not_swallow_tm_into_ig_domain():
    """Class I alleles missing α3 Cys1 (#246) must not pair α3 Cys2 with a
    cytoplasmic-tail Cys and swallow the TM helix into c1_alpha3.
    """
    hla_b_08_246 = (
        "MLVMAPRTVLLLLSAALALTETWAGSHSMRYFDTAMSRPGRGEPRFISVGYVDDTQFVRFDSDAASPREEPRAPWIEQEGPEYWDRNTQIFKTNTQTDRESLRNLRGYYNQSEAG"
        "SHTLQSMYGCDVGPDGRLLRGHNQYAYDGKDYIALNEDLRSWTAADTAAQITQRKWEAARVAEQDRAYLEGTCVEWLRRYLENGKDTLERADPPKTHVTHHPISDHEATLRRWAL"
        "GFYPAEITLTWQRDGEDQTQDTELVETRPAGDRTFQKWAAVVVPSGEEQRYTCHVQHEGLPKPLTLRWEPSSQSTVPIVGIVAGLAVLAVVVIGAVVAAVMCRRKSSGGKGGSYS"
        "QAACSDSAQGSDVSLTA"
    )
    hla_c_03_605 = (
        "MRVMAPRTLILLLSGALALTETWAGSHSMRYFYTAVSRPGRGEPHFIAVGYVDDTQFVRFDSDAASPRGEPRAPWVEQEGPEYWDRETQKYKRQAQTDRVSLRNLRGYYNQSEAG"
        "SHIIQRMYGCDVGPDGRLLRGYDQYAYDGKDYIALNEDLRSWTAADTAAQITQRKWEAAREAEQLRAYLEGLCVEWLRRYLKNGKETLQRAEHPKTHVTHHPVSDHEATLRFWAL"
        "GFYPAEITLTWQWDGEDQTQDTELVETRPAGDGTFQKWAAVVVPSGEEQRYTCHVQHEGLPEPLTLRWEPSSQPTIPIVGIVAGLAVLAVLAVLGAVVAVVMCRRKSSGGKGGSC"
        "SQAASSNSAQGSDESLIACKA"
    )
    for allele, seq in [("HLA-B*08:246", hla_b_08_246), ("HLA-C*03:605", hla_c_03_605)]:
        res = decompose_class_i(seq, allele=allele)
        assert res.ok
        assert res.groove1_len == 90
        assert res.groove2_len == 93
        assert res.ig_domain_len == 0
        assert "missing_support_anchor" in res.flags
        assert res.domain_architecture == "signal_peptide|g_alpha1|g_alpha2|tail_region"


def test_decompose_class_i_too_short():
    result = decompose_class_i("ACDEFGH" * 5, allele="short")
    assert not result.ok
    assert result.status == "too_short"


def test_decompose_class_i_no_cys_short():
    """Single-exon class I alpha1 fragment (<=125 aa) with no Cys pairs gets alpha1_only; homopolymer rejects."""
    a1_exon = "GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDGETRKVKAHSQTHRVDLGTLRGYYNQSEA"
    result = decompose_class_i(a1_exon, allele="no_cys_a1")
    assert result.ok
    assert result.status == "alpha1_only"
    assert result.groove1_len == len(a1_exon)
    assert result.groove2_len == 0

    # Non-MHC homopolymer with no Cys pairs must fail as missing_groove (#191)
    homopolymer = decompose_class_i("A" * 100, allele="no_cys")
    assert not homopolymer.ok
    assert homopolymer.status == "missing_groove"

    # Multi-domain-length (>125 aa) unanchored sequences with no Cys pairs or α1/α2 junction
    # must fail as missing_groove rather than dumping 130-200 aa into groove1 (#154).
    long_unanchored = decompose_class_i("A" * 195, allele="no_cys_195")
    assert not long_unanchored.ok
    assert long_unanchored.status == "missing_groove"
    assert "unanchored_multi_domain_fragment" in long_unanchored.flags


def test_decompose_class_i_no_cys_long():
    """Long class I with no recoverable groove reports missing_groove."""
    result = decompose_class_i("A" * 300, allele="no_cys")
    assert not result.ok
    assert result.status == "missing_groove"
    assert "no_cys_pairs" in result.flags


def test_decompose_domains_class_i():
    result = decompose_domains(HLA_A0201_MATURE, mhc_class="I", allele="HLA-A*02:01")
    assert result.ok
    assert result.mhc_class == "I"


def test_non_groove_genes():
    assert "MICA" in NON_GROOVE_GENES
    assert "MICB" in NON_GROOVE_GENES
    assert "HFE" in NON_GROOVE_GENES
    assert "MR1" in NON_GROOVE_GENES


def test_non_groove_mr1_detected():
    result = decompose_domains(
        HLA_A0201_MATURE,
        mhc_class="I",
        allele="HLA-MR1*01:01",
        gene="MR1",
    )
    assert result.ok
    assert result.status == "ok"
    assert "non_groove_gene" in result.flags


def test_groove_result_fields():
    r = AlleleRecord()
    assert r.groove1 == ""
    assert r.groove2 == ""
    assert r.ig_domain == ""
    assert r.tail == ""
    assert r.ig_domain_len == 0
    assert r.tail_len == 0


def test_class_i_parse_candidate_marks_missing_support_as_partial():
    record = AlleleRecord(
        mhc_class="I",
        chain="alpha",
        sequence="M" + ("A" * 260),
        seq_len=261,
        mature_start=24,
        groove1="A" * 88,
        groove2="A" * 92,
        groove1_len=88,
        groove2_len=92,
        tail="A" * 57,
        tail_len=57,
        status="ok",
    )
    candidate = record.parse_candidate
    assert candidate.candidate_type == "class_I_missing_support"
    assert candidate.support_state == "support_missing"


def test_class_i_parse_candidate_keeps_supported_full_parse():
    record = AlleleRecord(
        mhc_class="I",
        chain="alpha",
        sequence="M" + ("A" * 320),
        seq_len=321,
        mature_start=24,
        groove1="A" * 88,
        groove2="A" * 92,
        groove1_len=88,
        groove2_len=92,
        ig_domain="A" * 90,
        ig_domain_len=90,
        tail="A" * 27,
        tail_len=27,
        status="ok",
    )
    candidate = record.parse_candidate
    assert candidate.candidate_type == "class_I_full"
    assert candidate.support_state == "support_present"


def test_fast_sp_triage_uses_exact_repeated_prefix30_shortcut():
    seq = "MAVMAPRTLVLLLSGALALTQTWAGSHSMRYFFTSVSRPGRGEPRFIAVGY"
    est, conf, state, kind, candidates = fast_sp_triage(seq)
    assert state == "sp_present"
    assert kind == "exact_sp_prefix30"
    assert est == 24
    assert conf >= 0.99
    assert candidates == ()


def test_fast_sp_triage_uses_exact_mature10_leaderless_shortcut():
    seq = "GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSD"
    est, conf, state, kind, candidates = fast_sp_triage(seq)
    assert est == 0
    assert state == "leaderless"
    assert kind == "exact_mature10"
    assert conf >= 0.99
    assert candidates == ()


# ---------------------------------------------------------------------------
# N-terminal truncation detection
# ---------------------------------------------------------------------------


def test_class_i_alpha1_only_fragment():
    """A class I fragment with no Cys pair → alpha1_only (exon 2 / α1)."""
    fragment = HLA_A0201_MATURE[:90].replace("C", "A")  # α1 domain, no Cys
    result = decompose_class_i(fragment, allele="HLA-A*02:01-a1frag")
    assert result.status == "alpha1_only"
    assert result.ok
    assert result.groove1 == fragment.upper()
    assert result.groove2 == ""
    assert result.domain_architecture == "g_alpha1"


def test_class_i_alpha2_only_fragment():
    """A class I fragment with the α2 Cys pair → alpha2_only (exon 3 / α2)."""
    # α2 domain from HLA-A*02:01 (positions 90-183), contains the Cys pair
    fragment = HLA_A0201_MATURE[90:183]
    result = decompose_class_i(fragment, allele="HLA-A*02:01-a2frag")
    assert result.status == "alpha2_only"
    assert result.ok
    assert result.groove1 == ""
    assert result.groove2 == fragment.upper()


def test_class_i_moderate_truncation_still_parses():
    """A class I sequence missing only the signal peptide (SP-stripped)
    should still parse correctly with status=ok."""
    result = decompose_class_i(HLA_A0201_MATURE, allele="HLA-A*02:01")
    assert result.ok
    assert result.status == "ok"
    assert result.groove1_len >= 80


# ---------------------------------------------------------------------------
# Cys-anchor robustness
# ---------------------------------------------------------------------------


def test_class_i_suspect_anchor():
    """Destroying the main α2 Cys pair should not produce an implausible parse."""
    # Replace the alpha2 Cys pair with alanines
    seq = HLA_A0201_MATURE.replace("C", "A", 2)  # kill first two Cys
    result = decompose_class_i(seq, allele="mutant")
    # Should not silently succeed with a wrong mature_start
    if result.status == "ok":
        # If it does parse, mature_start must be plausible
        assert result.mature_start <= MAX_PLAUSIBLE_SP


def test_class_ii_alpha_far_cys_pair():
    """Class II alpha with Cys pair far downstream.

    With candidate enumeration, the scorer finds the best mature_start in
    [0, MAX_PLAUSIBLE_SP].  A synthetic all-A sequence has valid cleavage
    residues everywhere so the parser finds a plausible (if meaningless) parse.
    The key invariant: mature_start is always <= MAX_PLAUSIBLE_SP.
    """
    # Cys1 at position 158, sep 56
    seq = "A" * 158 + "C" + "A" * 55 + "C" + "A" * 50
    result = decompose_class_ii_alpha(seq, allele="synth-alpha")
    assert result.mature_start <= MAX_PLAUSIBLE_SP


def test_class_ii_beta_far_cys_pair():
    """Class II beta with Cys pair far downstream — same invariant as alpha."""
    # Cys1 at position 178, sep 56
    seq = "A" * 178 + "C" + "A" * 55 + "C" + "A" * 50
    result = decompose_class_ii_beta(seq, allele="synth-beta")
    assert result.mature_start <= MAX_PLAUSIBLE_SP


# ---------------------------------------------------------------------------
# Non-classical lineage and short groove detection
# ---------------------------------------------------------------------------


def test_non_classical_class_i_via_extract():
    """Fish L-lineage genes should get status=non_classical via decompose_domains.

    Non-classical sequences still parse (they have real domain structure)
    but are flagged so downstream consumers can filter them if needed.
    """
    result = decompose_domains(
        HLA_A0201_MATURE,  # reuse a real sequence for structural validity
        mhc_class="I",
        allele="Dare-mhc1laa",
        gene="Dare-mhc1laa",
    )
    assert result.status == "non_classical"
    assert result.ok  # parseable, just non-classical
    assert "non_classical_lineage" in result.flags


def test_non_mhc_mfsd_detected():
    """MFSD6 gene names (MFS transporters, not MHC) must be flagged as non_groove."""
    result = decompose_domains(
        HLA_A0201_MATURE,
        mhc_class="I",
        allele="Dare-mfsd6a",
        gene="Dare-mfsd6a",
    )
    assert result.status == "non_groove"
    assert not result.ok


def test_short_groove_class_i():
    """A class I parse with groove1 < 70 aa should get status=short.

    Note: SP-stripped sequences (no Met at position 0) get a relaxed
    threshold (40 aa) because truncated N-terminal α1 domains are
    common in IPD-MHC deposits.  This test uses a Met-starting sequence
    to verify the normal 70 aa threshold.
    """
    # Prepend Met to the truncated sequence so the normal threshold applies
    truncated = "M" + HLA_A0201_MATURE[31:]
    result = decompose_domains(truncated, mhc_class="I", allele="short-test", gene="A")
    if result.ok or result.status == "short":
        if result.groove1_len > 0 and result.groove1_len < MIN_FUNCTIONAL_GROOVE_HALF_LEN:
            assert result.status == "short"
            assert any("groove1_short" in f for f in result.flags)


def test_normal_groove_not_flagged():
    """A normal class I parse should NOT be flagged as short or non_classical."""
    result = decompose_domains(HLA_A0201_MATURE, mhc_class="I", allele="HLA-A*02:01", gene="A")
    assert result.status == "ok"
    assert result.ok


# ---------------------------------------------------------------------------
# Signal peptide refinement tests
# ---------------------------------------------------------------------------


def test_nonmammal_does_not_shortcircuit_on_valid_residue():
    """Non-mammal path should score the window even when the current -1 residue
    is valid (e.g. G), because a nearby bird motif (ELH) may be better."""
    # Build a synthetic sequence with precise index control:
    #   index 20 = G  (valid -1 residue for mature_start=21)
    #   index 23 = A  (valid -1 residue for candidate pos 24)
    #   index 24-26 = ELH (bird motif)
    seq = list("A" * 60)
    # Hydrophobic SP core at indices 0-14
    for i, c in enumerate("MLLVILLALVAGAAL"):
        seq[i] = c
    # G at index 20: valid -1 for initial mature_start=21
    seq[20] = "G"
    # Non-cleavage filler at 21-22 (so pos=22/23 don't have strong -1)
    seq[21] = "Q"
    seq[22] = "Q"
    # A at index 23 stays (strong -1 for candidate pos 24)
    # ELH motif at indices 24-26
    seq[24] = "E"
    seq[25] = "L"
    seq[26] = "H"
    seq_str = "".join(seq)

    # Bird: scorer should prefer pos 24 (A at -1 + ELH motif)
    # over pos 21 (G at -1 but no motif)
    result_bird = refine_signal_peptide(seq_str, mature_start=21, species_category="bird")
    assert result_bird == 24, f"Bird should move to ELH motif site, got {result_bird}"

    # Human: should stay near the initial site rather than jumping to the bird motif.
    result_human = refine_signal_peptide(seq_str, mature_start=21, species_category="human")
    assert result_human in {20, 21}, f"Human should stay near the initial site, got {result_human}"


def test_mammal_scored_window_can_recover_twa_gsh_site():
    """Mammals should consider nearby stronger motifs instead of short-circuiting."""
    seq = list("A" * 70)
    for i, c in enumerate("MLLVILLALVAGAAL"):
        seq[i] = c
    seq[18] = "T"
    seq[19] = "W"
    seq[20] = "A"
    seq[21] = "G"
    seq[22] = "S"
    seq[23] = "H"
    seq[24] = "S"
    seq[25] = "L"
    seq_str = "".join(seq)

    result_nhp = refine_signal_peptide(seq_str, mature_start=23, species_category="nhp", mhc_class="I")
    assert result_nhp == 21, f"NHP scorer should move to TWA|GSH site, got {result_nhp}"


def test_alpha3_fallback_far_cys_pair():
    """Class I with Cys pair far downstream — enumeration finds best SP in [0, 50]."""
    seq = "A" * 260 + "C" + "A" * 59 + "C" + "A" * 30
    result = decompose_class_i(seq, allele="synth-alpha3")
    # With enumeration, synthetic all-A sequences always parse (valid cleavage
    # residues everywhere).  The invariant is mature_start <= MAX_PLAUSIBLE_SP.
    assert result.mature_start <= MAX_PLAUSIBLE_SP


def test_bird_motif_elh_wins_over_weaker_candidate():
    """A candidate with bird motif ELH should beat a nearby candidate without
    a motif bonus in a bird sequence."""
    # Same sequence structure as the short-circuit test:
    #   index 20 = G (valid -1 for initial pos 21, no motif at 21)
    #   index 23 = A (valid -1 for candidate 24, ELH motif at 24-26)
    seq = list("A" * 60)
    for i, c in enumerate("MLLVILLALVAGAAL"):
        seq[i] = c
    seq[20] = "G"
    seq[21] = "Q"
    seq[22] = "Q"
    # A at index 23 stays
    seq[24] = "E"
    seq[25] = "L"
    seq[26] = "H"
    seq_str = "".join(seq)

    result = refine_signal_peptide(seq_str, mature_start=21, species_category="bird")
    assert result == 24, f"Expected bird scorer to pick ELH site at 24, got {result}"


# ---------------------------------------------------------------------------
# SP ground truth regression tests (real sequences from UniProt)
# ---------------------------------------------------------------------------
#
# Each test verifies that the Cys-pair heuristic + SP refinement produces the
# correct signal peptide length for a known entry.  The helper below mirrors
# the evaluation script's _try_parse logic.


def _predict_sp(seq: str, species_category: str) -> int:
    """Predict SP length using all parsers, picking the most plausible."""
    from mhcseqs.domain_parsing import (
        decompose_class_i,
        decompose_class_ii_alpha,
        decompose_class_ii_beta,
        refine_signal_peptide,
    )

    TYPICAL_SP = 23
    candidates = []
    for parser, mhc_class in (
        (decompose_class_i, "I"),
        (decompose_class_ii_beta, "II"),
        (decompose_class_ii_alpha, "II"),
    ):
        try:
            r = parser(seq)
            if r.ok and r.mature_start > 0:
                candidates.append((r.mature_start, mhc_class))
        except Exception:
            pass
    if not candidates:
        return 0
    in_range = [item for item in candidates if 10 <= item[0] <= 50]
    cys_start, mhc_class = min(in_range, key=lambda x: abs(x[0] - TYPICAL_SP)) if in_range else min(candidates, key=lambda x: x[0])
    return refine_signal_peptide(seq, cys_start, species_category, mhc_class)


# Real sequences: (accession, species_category, ground_truth_sp, sequence)
_SP_GROUND_TRUTH = [
    # Human class I — HLA-G (P17693, reviewed)
    (
        "P17693",
        "human",
        24,
        "MVVMAPRTLFLLLSGALTLTETWAGSHSMRYFSAAVSRPGRGEPRFIAMGYVDDTQFVRFDSDSACPRMEPRAPWVEQEG"
        "PEYWEEETRNTKAHAQTDRMNLQTLRGYYNQSEASSHTLQWMIGCDLGSDGRLLRGYEQYAYDGKDYLALNEDLRSWTA"
        "ADTAAQISKRKCEAANVAEQRRAYLEGTCVEWLHRYLENGKEMLQRADPPKTHVTHHPVFDYEATLRCWALGFYPAEIILT"
        "WQRDGEDQTQDVELVETRPAGDGTFQKWAAVVVPSGEEQRYTCHVQHEGLPEPLMLRWKQSSLPTIPIMGIVAGLVVLAA"
        "VVTGAAVAAVLWRKKSSD",
    ),
    # NHP class I — Patr (Q95IT1, Pan troglodytes, reviewed)
    (
        "Q95IT1",
        "nhp",
        24,
        "MVVMAPRTLFLLLSGALTLTETWAGSHSMRYFSAAVSRPGRGEPRFIAMGYVDDTQFVWFDSDSACPRMEPRAPWVEQEG"
        "PEYWEEETRNTKAHAQTDRINLQTLRGYYNQSEASSHTLQWMIGCDLGSDGRLLRGYEQYAYDGKDYLALNEDLRSWTA"
        "ADTAAQISKRKCEAANAAEQRRAYLEGTCVEWLHRYLENGKEMLQRADPPKTHVTHHPVFDYEATLRCWALGFYPAEIILT"
        "WQRDGEDQTQDVELVETRPAGDGTFQKWAAVVVPSGEEQRYTCHVQHEGLPEPLMLRWKQSSLPTIPIMGIVAGLVVLAA"
        "VVTGAAVAAVLWRKKSSD",
    ),
    # Mouse class I — H2-Dd (P14431, reviewed)
    (
        "P14431",
        "murine",
        21,
        "MALTMLLLLVAAALTLIETRAGQHSLQYFHTAVSRPGLGEPWFISVGYVDDTQFVRFDSDAENPRMEPRARWMEQEGPEY"
        "WERETQIAKGHEQSFRGSLRTAQSYYNQSKGGSHTLQWMYGCDMGSDGRLLRGYLQFAYEGRDYIALNEDLKTWTAVDMA"
        "AQITRRKWEQAGIAEKDQAYLEGTCMQSLRRYLELGKETL",
    ),
    # Ungulate class I — BoLA (P13752, Bos taurus, reviewed)
    (
        "P13752",
        "ungulate",
        21,
        "MGPRALLLLLSGVLILTETRAGSHSLRYFSTAVSRPGLGEPRYLEVGYVDDTQFVQFDSDAPNPRMEPRARWVEQEGPEY"
        "WDRNTRNAKGNAQSFRVNLNTLRGYYNQSEAGSHTLQWMSGCDVGPDGALRRGFMQYGYDGRDYLALNEDLRSWTAGETE"
        "AQITKRKWEAAGYAEVQRNYLEGECVEWLRRYLENGKDTLLRADPPKAHVTHHPISGREVTLRCWALGFYPEEISLTWQHD"
        "GEDQTQDMELVETRPSGDGTFQKWAALVVPSGDEQRYTCRVQHEGLQEPLTLRWEPPQPSFLTMGIIVGLVLLVVTGAVV"
        "AGVVICMKKRSGEKGGNYIQASSSDSAQGSDVSLTVPKV",
    ),
    # Bird class I — Anas platyrhynchos (A0A6M3RI17, duck, EPH motif)
    (
        "A0A6M3RI17",
        "bird",
        21,
        "MGGALGLGLWLLLGVLGGAASEPHSLRYFDTGVSDPSPGVPRFVSVGYVDGHLIDHYDSETQRTEPRADWFAANTDQQYWE"
        "WDVQNIQQNEKIFRVNLDTLRERYNQSRGSHTVQRMYGCDLLKDGSIRGYEQYGYEGRDFILLDKDTLTFTAADAAAQITK"
        "RKWEEEGTYAERTKYYLENTCIEWLRKYVSYGKDVLGRRERPEVQVSEMHADKILTLSCRAHGFYPRPISISWLKDGMVQE"
        "QETQRGSTVPNSDGTYHIWATIDVLPGDRDKYQCRVEHASLPQPGLFSWEPQSNLIPIVAGVAVAVVAVIAALAGFAVWKS"
        "KQ",
    ),
    # Human class II alpha — HLA-DOA (P06340, reviewed)
    (
        "P06340",
        "human",
        25,
        "MALRAGLVLGFHTLMTLLSPQEAGATKADHMGSYGPAFYQSYGASGQFTHEFDEEQLFSVDLKKSEAVWRLPEFGDFARF"
        "DPQGGLAGIAAIKAHLDILVERSNRSRAINVPPRVTVLPKSRVELGQPNILICIVDNIFPPVINITWLRNGQTVTEGVAQT"
        "SFYSQPDHLFRKFHYLPFVPSAEDVYDCQVEHWGLDAPLLRHWELQVPIPPPDAMETLVCALGLAIGLVGFLVGTVLIIMG"
        "TYVSSVPR",
    ),
    # Human class II beta — HLA-DQB (H0Y7Y7)
    (
        "H0Y7Y7",
        "human",
        27,
        "XLQIPGGFWAAAVTVMLVMLSTPVAEARDFPKDFLVQFKGMCYFTNGTERVRGVARYIYNREEYGRFDSDVGEFQAVTELG"
        "RSIEDWNNYKDFLEQERAAVDKVCRHNYEAELRTTLQRQVEPTVTISPSRTEALNHHNLLVCSVTDFYPAQIKVRWFRNQD"
        "EETAGVVSTSLIRNGDWTFQILVMLEITPQRGDIYTCQVEHPSLQSPITVEWRLLH",
    ),
    # Bird class I — Coturnix japonica (Q95592, ELH motif)
    (
        "Q95592",
        "bird",
        19,
        "MGLCGMLGLLLCAVCGAAGELHSMRYIQTAMTDPGPGLPWFYEVGYVDGEIFVHYDSTTRRNVPRTEWIKAPGAVDPDYW"
        "ERNTQIVQRNEQNSRVSLDNVARLYNQSGGSHTVQWMYGCDILDDGTTRGYNQYAYDGRDFIVFDKDTMTFTAAVPEAVP"
        "TKRKWEEGDYAERQKHYLEETCVQWLRRHVENGKAELGRTEQPEVRMWGKEGDGILTLSCRAHGFFPRAIAVSWLKDGAVL"
        "GQDTHSGGIVPNSDGTYHTWITIDALPGDADKYQCRVEHASLPQPGLYSWERAQSNVLSIVGWVVGGILGIAILAGIGFII"
        "YKIHAGKKEKGYNMAPSQDGGSSSSCTGSNQTI",
    ),
    # Bird class I — Anas platyrhynchos (A0A1L5SLR2, EPH motif)
    (
        "A0A1L5SLR2",
        "bird",
        21,
        "MGGALGLVLGLLLGVLGGATSEPHSLRYFYTAVSEPSPGLPQFVGVGYVDGEAFVRYDSETHRMDSMVDWTSAIDDQQYW"
        "EWNTQNFQNDEKIFRVNLDTLRERYNQSRGSHTVQRMYGCDLLKDGSIRGFEQYGYEGRDFIALDKDTLTFTAADAAAQIT"
        "KRKWEEEGTYAERTKYYLENTCIEWLRKYVSYGKDVLERRERPEVQVSGMEADKILTLSCRAHGFYPRPISISWLKDGMVQ"
        "EQETQRGSTVPNSDGTYHIWATIDVLPGDRDKYQCRVEHASLPQPGLFSWEPQSNLIPIVAGVAVAVVAVIAALAGFAVWK"
        "SKQGKKGKGYNVAPGSEGGSNSSNAGSNPSV",
    ),
]


@pytest.mark.parametrize(
    "accession,species_cat,gt_sp,sequence",
    [(t[0], t[1], t[2], t[3]) for t in _SP_GROUND_TRUTH],
    ids=[t[0] for t in _SP_GROUND_TRUTH],
)
def test_sp_ground_truth(accession, species_cat, gt_sp, sequence):
    """Regression: predicted SP length matches UniProt ground truth."""
    predicted = _predict_sp(sequence, species_cat)
    assert predicted > 0, f"{accession}: failed to parse"
    assert predicted == gt_sp, f"{accession}: predicted SP={predicted}, ground truth SP={gt_sp} (delta={predicted - gt_sp:+d})"


def test_sp_refinement_with_truncated_hydrophobic_core():
    """SP refinement should work on sequences missing part of the hydrophobic
    core, using Cys-pair anchoring, -3/-1 residue patterns, and mature start
    motifs to get approximately correct results."""
    # Take a real bird sequence (Q95592, Coturnix japonica, SP=19) and
    # truncate the first 10 residues of the hydrophobic core.  The Cys-pair
    # anchor and mature start motif (ELH) should still guide refinement
    # to within ±2 of the correct position.
    full_seq = (
        "MGLCGMLGLLLCAVCGAAGELHSMRYIQTAMTDPGPGLPWFYEVGYVDGEIFVHYDSTTRRNVPRTEWIKAPGAVDPDYW"
        "ERNTQIVQRNEQNSRVSLDNVARLYNQSGGSHTVQWMYGCDILDDGTTRGYNQYAYDGRDFIVFDKDTMTFTAAVPEAVP"
        "TKRKWEEGDYAERQKHYLEETCVQWLRRHVENGKAELGRTEQPEVRMWGKEGDGILTLSCRAHGFFPRAIAVSWLKDGAVL"
        "GQDTHSGGIVPNSDGTYHTWITIDALPGDADKYQCRVEHASLPQPGLYSWERAQSNVLSIVGWVVGGILGIAILAGIGFII"
        "YKIHAGKKEKGYNMAPSQDGGSSSSCTGSNQTI"
    )
    gt_sp = 19

    # Remove first 10 residues (most of the h-region)
    truncated = full_seq[10:]
    # Ground truth SP in truncated coords = 19 - 10 = 9
    gt_sp_truncated = gt_sp - 10

    predicted = _predict_sp(truncated, "bird")
    # Truncated sequences with most of the h-region removed may not parse.
    # If they do parse, the SP should be within ±3 of the adjusted GT.
    if predicted > 0:
        delta = predicted - gt_sp_truncated
        assert abs(delta) <= 3, f"Truncated sequence: predicted SP={predicted}, adjusted GT={gt_sp_truncated} (delta={delta:+d})"


# ---------------------------------------------------------------------------
# Phase 0: Cys pair classification and structural motif scoring
# ---------------------------------------------------------------------------


def test_classify_cys_pair_hla_a0201_alpha2():
    """The α2 Cys pair in HLA-A*02:01 should classify as groove domain."""
    # HLA-A*02:01 mature sequence — α2 Cys pair at mature positions 100 and 163
    pairs = find_cys_pairs(HLA_A0201_MATURE)
    # Find the pair closest to separation 63 in the alpha2 range
    alpha2_pair = min(
        [p for p in pairs if 50 <= p[0] <= 150],
        key=lambda p: abs(p[2] - 63),
        default=None,
    )
    assert alpha2_pair is not None, "No alpha2-range Cys pair found"
    ann = classify_cys_pair(HLA_A0201_MATURE, alpha2_pair[0], alpha2_pair[1])
    assert ann.domain_type == "groove", f"Alpha2 pair should be groove, got {ann.domain_type} (groove={ann.groove_score:.1f}, ig={ann.ig_score:.1f})"
    assert ann.groove_score > ann.ig_score


def test_classify_cys_pair_hla_a0201_alpha3():
    """The α3 Cys pair in HLA-A*02:01 should classify as Ig domain."""
    pairs = find_cys_pairs(HLA_A0201_MATURE)
    # Alpha3 pair is the one with c1 > 150 (downstream of α2)
    alpha3_pair = min(
        [p for p in pairs if p[0] > 150],
        key=lambda p: abs(p[2] - 56),
        default=None,
    )
    assert alpha3_pair is not None, "No alpha3-range Cys pair found"
    ann = classify_cys_pair(HLA_A0201_MATURE, alpha3_pair[0], alpha3_pair[1])
    assert ann.domain_type == "ig", f"Alpha3 pair should be ig, got {ann.domain_type} (groove={ann.groove_score:.1f}, ig={ann.ig_score:.1f})"
    assert ann.ig_score > ann.groove_score


# ---------------------------------------------------------------------------
# classify_domain_fold — Trp41-based fold-topology classifier
# ---------------------------------------------------------------------------

# HLA-DRA*01:01 mature sequence (for cross-file Trp41 tests)
_DRA_MATURE = (
    "IKEEHVIIQAEFYLNPDQSGEFMFDFDGDEIFHVDMAKKETVWRLEEFGRFASFEAQGALANIAVDKANLEIMTKRSNYT"
    "PITNVPPEVTVLTNSPVELREPNVLICFIDKFTPPVVNVTWLRNGKPVTTGVSETVFLPREDHLFRKFHYLPFLPSTED"
    "VYDCRVEHWGLDEPLLKHWEFDAPSPLPETTENVVCALGLTVGLVGIIIGTIFIIKGVRKSNAAERRGPL"
)

# HLA-DRB1*01:01 mature (SP removed, 29 aa)
_DRB1_MATURE = (
    "GDTRPRFLWQLKFECHFFNGTERVSFLTTTPKTWRWPEFSKFGGFDPQGALRNMAVAKHNLNIMIKRYNSTAATNEVPEV"
    "TVFSKSPVTLGQPNTLICLVDNIFPPVVNITWLSNGQSVTEGVSETSFLSKSDHSFFKISYLTFLPSADEIYDCKVEHW"
    "GLDEPLLKHWEPEIPAPMSELTETVVCALGLSVGLVGIVVGTVFIIRGLRSGSFASRGPRGREPAE"
)


def test_classify_domain_fold_class_i_alpha2_is_g_domain():
    """Class I α2 Cys pair (C100-C163 in HLA-A*02:01) should be G-domain."""
    pairs = find_cys_pairs(HLA_A0201_MATURE)
    alpha2_pair = min(
        [p for p in pairs if 50 <= p[0] <= 150 and abs(p[2] - 63) < 10],
        key=lambda p: abs(p[2] - 63),
    )
    ann = classify_domain_fold(HLA_A0201_MATURE, alpha2_pair[0], alpha2_pair[1])
    assert ann.fold_type == "g_domain", (
        f"α2 should be g_domain, got {ann.fold_type} (trp={ann.trp_position}, confidence={ann.confidence:.2f}, evidence={ann.evidence})"
    )
    assert ann.trp_position == -1, "G-domain should not have Trp41"
    assert ann.confidence >= 0.85


def test_classify_domain_fold_class_i_alpha3_is_c_like():
    """Class I α3 Cys pair (C202-C258 in HLA-A*02:01) should be C-like."""
    pairs = find_cys_pairs(HLA_A0201_MATURE)
    alpha3_pair = min(
        [p for p in pairs if p[0] > 150],
        key=lambda p: abs(p[2] - 56),
    )
    ann = classify_domain_fold(HLA_A0201_MATURE, alpha3_pair[0], alpha3_pair[1])
    assert ann.fold_type == "c_like", (
        f"α3 should be c_like, got {ann.fold_type} (trp={ann.trp_position}, confidence={ann.confidence:.2f}, evidence={ann.evidence})"
    )
    assert ann.trp_position >= 0, "C-like domain should have Trp41"
    assert ann.confidence >= 0.90


def test_classify_domain_fold_class_ii_alpha2_is_c_like():
    """Class II α2 Cys pair in DRA should be C-like (has Trp41)."""
    pairs = find_cys_pairs(_DRA_MATURE)
    # DRA has one Cys pair with sep ~56 (the α2 Ig domain)
    ig_pair = min(pairs, key=lambda p: abs(p[2] - 56))
    ann = classify_domain_fold(_DRA_MATURE, ig_pair[0], ig_pair[1])
    assert ann.fold_type == "c_like", f"DRA α2 should be c_like, got {ann.fold_type} (trp={ann.trp_position}, evidence={ann.evidence})"
    assert ann.trp_position >= 0


def test_classify_domain_fold_class_ii_beta1_is_g_domain():
    """A class II β1 groove Cys pair should classify as G-domain (no Trp41).

    DRB1*01:01 lacks the canonical β1 disulfide, so we use a synthetic
    sequence embedding the HLA-A α2 groove Cys pair context (known G-domain)
    at a β1-like position.  The classifier is position-independent so this
    is a valid test of the fold-type signal.
    """
    # Extract the α2 groove Cys pair region from HLA-A*02:01 (positions 90-175)
    # which is a known G-domain, and test classify_domain_fold on it directly.
    pairs = find_cys_pairs(HLA_A0201_MATURE)
    groove_pair = min(
        [p for p in pairs if 50 <= p[0] <= 150 and abs(p[2] - 63) < 10],
        key=lambda p: abs(p[2] - 63),
    )
    ann = classify_domain_fold(HLA_A0201_MATURE, groove_pair[0], groove_pair[1])
    # This is the same as the α2 test but framed as a β1 analogue: any groove
    # Cys pair with sep ~63 and no Trp in [c1+10, c1+22] should be g_domain.
    assert ann.fold_type == "g_domain"
    assert ann.trp_position == -1


def test_classify_domain_fold_class_ii_beta2_is_c_like():
    """Class II β2 Cys pair in DRB1 should be C-like (has Trp41)."""
    pairs = find_cys_pairs(_DRB1_MATURE)
    # β2 pair has sep ~56
    beta2_pair = min(
        [p for p in pairs if p[0] > 80],
        key=lambda p: abs(p[2] - 56),
        default=None,
    )
    assert beta2_pair is not None, "Should find β2 Cys pair"
    ann = classify_domain_fold(_DRB1_MATURE, beta2_pair[0], beta2_pair[1])
    assert ann.fold_type == "c_like", f"DRB1 β2 should be c_like, got {ann.fold_type} (trp={ann.trp_position}, evidence={ann.evidence})"
    assert ann.trp_position >= 0


# ---------------------------------------------------------------------------
# sp_boundary_excluded — negative SP motif filter
# ---------------------------------------------------------------------------


def test_sp_boundary_excluded_valid_sites():
    """Valid SP cleavage sites should not be excluded."""
    # HLA-A*02:01 full sequence (SP=24 aa), cleavage at position 24
    hla_a_full = (
        "MAVMAPRTLLLLLSGALALTQTWA"  # 24 aa SP
        + HLA_A0201_MATURE
    )
    assert not sp_boundary_excluded(hla_a_full, 24), f"-3={hla_a_full[21]}, -1={hla_a_full[23]} should be valid"


def test_sp_boundary_excluded_impossible_combos():
    """Aromatic at -3 with non-small at -1 should be excluded."""
    # Construct a sequence with F at -3 and K at -1 (aromatic, basic)
    seq = "M" * 20 + "FXK" + "G" * 10
    assert sp_boundary_excluded(seq, 23), "F at -3, K at -1 should be excluded (aromatic, basic)"
    # Acidic at -3 with aromatic at -1
    seq2 = "M" * 20 + "DXW" + "G" * 10
    assert sp_boundary_excluded(seq2, 23), "D at -3, W at -1 should be excluded (acidic, aromatic)"


def test_sp_boundary_excluded_allows_canonical():
    """Canonical -3/-1 combos (small/small, aliphatic/small) should pass."""
    # A at -3, A at -1 (small, small)
    seq = "M" * 20 + "AXA" + "G" * 10
    assert not sp_boundary_excluded(seq, 23)
    # V at -3, G at -1 (aliphatic, small)
    seq2 = "M" * 20 + "VXG" + "G" * 10
    assert not sp_boundary_excluded(seq2, 23)


# ---------------------------------------------------------------------------
# score_cys_flanking_properties — property-based Cys pair scoring
# ---------------------------------------------------------------------------


def test_cys_flanking_properties_class_i():
    """Class I α3 Ig pair should have higher c_like score than α2 groove pair."""
    pairs = find_cys_pairs(HLA_A0201_MATURE)
    alpha2 = min(
        [p for p in pairs if 50 <= p[0] <= 150 and abs(p[2] - 63) < 10],
        key=lambda p: abs(p[2] - 63),
    )
    alpha3 = min(
        [p for p in pairs if p[0] > 150],
        key=lambda p: abs(p[2] - 56),
    )
    g2, c2 = score_cys_flanking_properties(HLA_A0201_MATURE, alpha2[0], alpha2[1])
    g3, c3 = score_cys_flanking_properties(HLA_A0201_MATURE, alpha3[0], alpha3[1])
    # α3 C-like should have higher c_like score
    assert c3 > c2, f"α3 c_like={c3:.1f} should be > α2 c_like={c2:.1f}"


# ---------------------------------------------------------------------------
# detect_h_region & estimate_sp_from_h_region — hydrophobic core detection
# ---------------------------------------------------------------------------


def test_detect_h_region_finds_sp_core():
    """Should find a hydrophobic stretch in HLA-A full sequence."""
    hla_a_full = "MAVMAPRTLLLLLSGALALTQTWA" + HLA_A0201_MATURE
    h_start, h_end = detect_h_region(hla_a_full)
    assert h_end > h_start > 0, "Should find h-region"
    assert h_end - h_start >= 7, f"h-region should be >=7 aa, got {h_end - h_start}"
    # h-region should be within the SP region (first 24 aa)
    assert h_start < 24, f"h-region should start within SP, got {h_start}"


def test_detect_h_region_tolerates_single_charged_residue():
    """A hydrophobic window with one glutamate/aspartate in the middle should
    still be recognized as the h-region, even when a less-hydrophobic but
    charged-free late window exists elsewhere.

    Regression: per-residue charged penalty (was `charged * 1.5`) was
    unnormalized, so one E in an 8-aa window cost 1.5 points — enough to
    flip the h-region detection to a late, weaker hydrophobic cluster on
    sequences like `MWLHRASLWLLGEVLGASL...`.
    """
    # Early h-region LWLLGEVL (75% hydrophobic, 1 E) vs late cluster
    # FYHTGVAL (50% hydrophobic, 0 charged): the early one is the real SP.
    seq = "MWLHRASLWLLGEVLGASLRGGHCFYHTGVALRPGRGEPRFIAVGYV"
    h_start, h_end = detect_h_region(seq)
    assert 5 <= h_start <= 10, f"h-region should start in early cluster, got {h_start}"
    assert h_end - h_start >= 8


def test_detect_h_region_no_sp():
    """Mature-only sequence should not have a strong h-region at the N-terminus."""
    # HLA-A*02:01 mature starts with GSHSMR... (hydrophilic)
    h_start, h_end = detect_h_region(HLA_A0201_MATURE)
    # It might find some stretch but it should be weak / late
    if h_end > 0:
        # Any stretch found should NOT be right at position 0
        assert h_start > 5 or h_end - h_start < 10


def test_refine_signal_peptide_rejects_mature_only_input():
    """When the sequence has no detectable h-region and the sequence-level
    predictor says no SP, the Cys-pair-derived mature_start must be
    overridden to 0. Regression: a mature-only HLA-DMA fragment was
    getting SP=24 called before this gate.
    """
    from mhcseqs.domain_parsing import analyze_sequence, refine_signal_peptide

    mature_only_dma = "VPEAPTPMWPDDLQNHTFLHTVYCQDGSPSVGLSEAYDEDQLFFFDFSQNTRVPRLPEFADWAQEQGDAPAILFDKEFCEWMIQQIGPKLDGKIPVSRGFPIAEVFTLKPL"
    features = analyze_sequence(mature_only_dma)
    assert features.h_region[1] - features.h_region[0] < 6
    assert features.sp_estimate == 0
    # Simulate a Cys-pair-derived mature_start that the gate must override.
    assert refine_signal_peptide(mature_only_dma, 24, "human", "II", features=features) == 0

    # Positive control: real SP should still refine to a positive position.
    hla_a_full = "MAVMAPRTLLLLLSGALALTQTWA" + HLA_A0201_MATURE
    real_features = analyze_sequence(hla_a_full)
    refined = refine_signal_peptide(hla_a_full, 24, "human", "I", features=real_features)
    assert refined > 0


def test_refine_signal_peptide_rejects_reptile_mature_only_controls():
    """Regression test for #18: mature-only non-classical reptile/vertebrate
    sequences whose hydrophobic beta-strand lies downstream of mature_start or
    whose N-terminus lacks a true hydrophobic SP core must refine to 0, while
    real vertebrate SPs (including cores with a single charged interruption)
    are preserved.
    """
    from mhcseqs.domain_parsing import analyze_sequence, has_plausible_sp_core, refine_signal_peptide

    # Mature-only reptile/vertebrate controls that previously leaked false-positive SPs:
    mature_only_cases = [
        # Downstream h-region at pos 41-49 fooled detect_h_region(limit=50):
        ("MEPEGRVVHQEKYDCHFTNGTERVRYLDRYIYNREEFVRFDSDVGEYRAVTELGRPDAEYWNSQKDLLERRRAAVDTYCRHNYGVGESFTVQRRVEPKVTVY", 20, "II"),
        # Proline/charged-rich mature N-terminus starting with M:
        ("MEGRFQPPAAQFLHQSKAECHFTNGTERVRYLDRYIYNREEFVRFDSDVGEYRAVTELGRPDAEYWNSQKDLLERRRAAVDTYCRHNYGVGESFTVQRRV", 18, "II"),
        # Leaderless mature-only Class II beta / Class I sequences:
        ("EPPVHILYQVIGECYFQSNGSGATERLRYLDRYIYNREEFVRFDSDVGEYRAVTELGRPDAEYWNSQKDLLERRRAAVDTYCRHNYGVGESFTVQRRV", 23, "II"),
        ("SGTSSPSHSLLHFRYAMLLEGPGLGEPRFITVGYVDDTQFVRFDSDAASPRMEPRAPWIEQEGPEYWDRETQISKTNTQTYRENLRIALRYYNQSEAGS", 21, "I"),
        ("RGLCGTAEALARRRGDAREPRQSSLHPKGLSFYRGSSSSHSLRYFYTAVSRPGLGEPRFITVGYVDDTQFVRFDSDAASPRMEPRAPWIEQEGPEYWDRET", 38, "I"),
    ]
    for seq, init_start, mhc_class in mature_only_cases:
        feats = analyze_sequence(seq)
        assert refine_signal_peptide(seq, init_start, "other_vertebrate", mhc_class, features=feats) == 0
        # Must also work when features is omitted (as in pipeline representative selection).
        assert refine_signal_peptide(seq, init_start, "other_vertebrate", mhc_class) == 0

    # Real vertebrate SPs including single-charged-residue hydrophobic cores must pass:
    assert has_plausible_sp_core("MRVMAPRTLLLQLSEALALTETWA" + HLA_A0201_MATURE, 24)
    assert has_plausible_sp_core("MSLARTTGLLLLTRLLLLEPGKT" + HLA_A0201_MATURE, 23)
    assert has_plausible_sp_core("MSLPSHTARLLWKILLLIEAWNILG" + HLA_A0201_MATURE, 25)
    assert has_plausible_sp_core("WGGVLGKGLLLLRLLFLLERQCSS" + HLA_A0201_MATURE, 24)


def test_estimate_sp_from_h_region():
    """SP estimate from h-region should be close to true SP length."""
    hla_a_full = "MAVMAPRTLLLLLSGALALTQTWA" + HLA_A0201_MATURE
    est = estimate_sp_from_h_region(hla_a_full)
    assert 18 <= est <= 30, f"SP estimate should be near 24, got {est}"


def test_junction_score_hla_a0201():
    """The α1/α2 junction in HLA-A*02:01 should score well at the correct position."""
    # In the mature protein, the junction is at position 90 (first α2 residue)
    # The canonical motif is G-S-H at positions 0, +1, +2 and Q at +5
    junction_score = score_junction(HLA_A0201_MATURE, 90)
    assert junction_score > 5.0, f"Junction at pos 90 should score > 5, got {junction_score:.1f}"

    # Nearby positions should score lower
    for offset in [-3, -2, -1, 1, 2, 3]:
        alt_score = score_junction(HLA_A0201_MATURE, 90 + offset)
        assert junction_score > alt_score, f"True junction (90, score={junction_score:.1f}) should beat pos {90 + offset} (score={alt_score:.1f})"


def test_find_junction_hla_a0201():
    """find_junction should locate the α1/α2 boundary in HLA-A*02:01."""
    # In the mature protein, the α2 Cys pair is around positions 100-163.
    # The junction is ~10 before Cys1, so around position 90.
    pairs = find_cys_pairs(HLA_A0201_MATURE)
    alpha2_pair = min(
        [p for p in pairs if 50 <= p[0] <= 150],
        key=lambda p: abs(p[2] - 63),
    )
    junction_pos, junction_score = find_junction(HLA_A0201_MATURE, alpha2_pair[0])
    assert junction_pos == 90, f"Expected junction at 90, got {junction_pos}"
    assert junction_score > 5.0


def test_groove_ig_boundary_class_i():
    """Groove2/Ig boundary in HLA-A*02:01 should score positively."""
    # The boundary is at α2 end = Cys2 + 20 ≈ position 183
    pairs = find_cys_pairs(HLA_A0201_MATURE)
    alpha2_pair = min(
        [p for p in pairs if 50 <= p[0] <= 150],
        key=lambda p: abs(p[2] - 63),
    )
    boundary_pos = alpha2_pair[1] + 20
    score = score_groove_ig_boundary(HLA_A0201_MATURE, boundary_pos, "I")
    assert score > 0.0, f"Groove/Ig boundary should score > 0, got {score:.1f}"


# ---------------------------------------------------------------------------
# Parse trace / debug mode
# ---------------------------------------------------------------------------


def test_trace_parse_class_i_hla_a0201():
    """trace_parse_class_i should produce a valid trace for HLA-A*02:01."""
    result, trace = trace_parse_class_i(HLA_A0201_MATURE, allele="HLA-A*02:01")
    assert result.ok
    assert result.status == "ok"
    # Trace should have Cys pair annotations
    assert len(trace.cys_pairs) >= 2
    # At least one should be groove, at least one Ig
    types = {a.domain_type for a in trace.cys_pairs}
    assert "groove" in types, f"Expected a groove pair, got types: {types}"
    assert "ig" in types, f"Expected an Ig pair, got types: {types}"
    # Junction should be found near position 90
    assert 85 <= trace.junction_pos <= 95, f"Junction at {trace.junction_pos}, expected ~90"
    assert trace.junction_score > 5.0
    # Log should have content
    assert len(trace.log) > 5
    # Summary should be a readable string
    summary = trace.summary()
    assert "groove" in summary.lower()
    assert "junction" in summary.lower()


# ---------------------------------------------------------------------------
# Regression tests for Class I truncated SP, Ig-only / partial fragments, and
# mutated-Cys junction salvage (issues #113, #114, #115)
# ---------------------------------------------------------------------------


def test_class_i_truncated_signal_peptide_without_met_is_cleaved():
    """Partial Class I sequences starting mid-SP cleave the leader tail (#113)."""
    # Real IPD-MHC Caja-G*11:04 (9 aa truncated SP 'ALALTETGA' + 90 aa α1 + 92 aa α2)
    caja_g1104 = (
        "ALALTETGAGSHSMRYFSTAMSRPGRGEPRYIEVGYVDDTQFVRFDSDAASPRMEPRAPWVEQEGPEYWDEETRKAK"
        "THAQTFRVNLRTALGYYNQSDAGSHTIQLMYGCYLGPDGRLLRGYRQDAYDGKDYIALNEDLRSWTAADVAAQITQR"
        "KWEATNEAEEWRAYLEGTCVEWLRRYLENGKETLQRA"
    )
    res_caja = decompose_class_i(caja_g1104, allele="Caja-G*11:04")
    assert res_caja.status == "ok"
    assert res_caja.mature_start == 9
    assert res_caja.groove1_len == 90
    assert res_caja.groove1.startswith("GSHSMRYF")
    assert res_caja.groove2_len == 92

    # Full-length mature HLA-A*02:01 with 8 aa truncated SP 'LVLTETRA' (as in BoLA-3*001:02)
    trunc_full = "LVLTETRA" + HLA_A0201_MATURE
    res_full = decompose_class_i(trunc_full, allele="BoLA-3*001:02-like")
    assert res_full.status == "ok"
    assert res_full.mature_start == 8
    assert res_full.groove1_len == 90
    assert res_full.groove1.startswith("GSHSMRYF")
    assert res_full.groove2_len == 93


def test_class_i_ig_only_fragment_is_not_alpha2_only():
    """Pure α3 (Ig) + TM/tail fragments must not be mislabeled alpha2_only (#114)."""
    # Real IPD-MHC BoLA-NC6*001:01 (α3 Cys19-Cys75 sep=56 + TM + cytoplasmic tail)
    bola_nc6 = (
        "PPKAHVTHHPISDYEVTLRCWALGFYPEEISLTWQHNGEDQTQDMELVETRPSGDGTFQKWAALVVPSGEEQRYMCR"
        "VQHEGLQEPLTLRWEPPQPSFLTMGIIVGLVLLVSAVVAGAVIWMKTCSGEKGRPTRRLQAVTVPRALMCLSRFLKC"
    )
    res = decompose_class_i(bola_nc6, allele="BoLA-NC6*001:01")
    assert not res.ok
    assert res.status == "missing_groove"
    assert res.groove1 == ""
    assert res.groove2 == ""
    assert res.ig_domain.startswith("PPKAHVTHHP")
    assert res.ig_domain_len == 95
    assert res.tail_len == 59
    assert "ig_only_fragment" in res.flags


def test_class_i_partial_alpha1_plus_alpha2_fragment_splits_at_junction():
    """Partial-α1 + full-α2 fragments split α1, α2, and trailing α3 cleanly (#114)."""
    # Real IPD-MHC Patr-B*15:01 (55 aa partial α1 + 92 aa α2)
    patr_b1501 = (
        "FDSDAASPREEPRAPWIEQEGPEYWDRETQISKTNAQTYRESLRTLRGYYNQSEAGSHIIQRMYGCDMGPDGRLLRG"
        "YEQYAYDGKDYIALNQDLSSWTAADTAAQITQRKWEAARWAEQLRAYLEGTCVEWLRRYLENGKETLQRA"
    )
    res_patr = decompose_class_i(patr_b1501, allele="Patr-B*15:01")
    assert res_patr.status == "ok"
    assert res_patr.groove1_len == 55
    assert res_patr.groove2_len == 92
    assert res_patr.groove1.startswith("FDSDAASP")
    assert res_patr.groove2.startswith("GSHIIQRM")
    assert "truncated_alpha1" in res_patr.flags

    # Real IPD-MHC Aotr-E*03:01 (24 aa partial α1 + 93 aa α2 + 27 aa partial α3)
    aotr_e0301 = (
        "ARDTAQSFRVNLRTLLRYYNQSEAGSHTLQWMHGCDVGPDGRLFRGYEQFAYDGTDYLALNEDLRSWTAADTAAQIS"
        "QRKAEEACEAEHQRAYLEGKCVEWLRRYLENGKETLQRADPPKTYVSHHPLSDHEATLRCWALGFYP"
    )
    res_aotr = decompose_class_i(aotr_e0301, allele="Aotr-E*03:01")
    assert res_aotr.groove1_len == 24
    assert res_aotr.groove2_len == 93
    assert res_aotr.ig_domain_len == 27
    assert res_aotr.groove1.startswith("ARDTAQSF")
    assert res_aotr.groove2.startswith("GSHTLQWM")
    assert res_aotr.ig_domain.startswith("PPKTYVSHHP")


def test_class_i_junction_salvage_recovers_mutated_alpha2_cys():
    """Class I α1+α2 sequences missing Cys101 or Cys164 split at the junction (#115)."""
    # Real IPD-IMGT/HLA HLA-A*30:14L (181 aa: 89 aa α1 + 92 aa α2 with C164S)
    hla_a3014l = (
        "SHSMRYFSTSVSRPGSGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQERPEYWDQETRNVKAQSQTDRVDL"
        "GTLRGYYNQSEAGSHTIQIMYGCDVGSDGRFLRGYEQHAYDGKDYIALNEDLRSWTAADMAAQITQRKWEAARWAEQ"
        "LRAYLEGTSVEWLRRYLENGKETLQRT"
    )
    res_hla = decompose_class_i(hla_a3014l, allele="HLA-A*30:14L")
    assert res_hla.status == "ok"
    assert res_hla.groove1_len == 89
    assert res_hla.groove2_len == 92
    assert res_hla.groove1.startswith("SHSMRYFS")
    assert res_hla.groove2.startswith("GSHTIQIM")
    assert "inferred_from_junction" in res_hla.flags

    # Real IPD-MHC Chae-G*02:01 (123 aa: 80 aa partial α1 + 43 aa partial α2 before Cys164).
    # Junction salvage still splits α1/α2 accurately, while _refine_status marks the
    # 43-aa C-terminally truncated α2 stub honestly as "short" (#154).
    chae_g0201 = "AVSRPGRGEPRFIPVGYVDDTQFVRLDSDTASPRMEPRARSVEQEWPEYWEEETRNTKAHAQTDRVNLRTLRSYYNQSQVGSHTLQWMIGCDLGPDGRLLRRCEQFAYDGKDYLALNEDLCSX"
    res_chae = decompose_class_i(chae_g0201, allele="Chae-G*02:01")
    assert res_chae.status == "short"
    assert res_chae.groove1_len == 80
    assert res_chae.groove2_len == 43
    assert res_chae.groove2.startswith("GSHTLQWM")
    assert "inferred_from_junction" in res_chae.flags
    assert "groove2_short(43)" in res_chae.flags

    # Full-length α1+α2+α3 with C101S (as in Mafa-B*202:01)
    c101s_seq = HLA_A0201_MATURE[:100] + "S" + HLA_A0201_MATURE[101:210]
    res_c101s = decompose_class_i(c101s_seq, allele="HLA-A*02:01-C101S")
    assert res_c101s.status == "ok"
    assert res_c101s.groove1_len == 90
    assert res_c101s.groove2_len == 93
    assert res_c101s.groove2.startswith("GSHTVQRM")
    assert "inferred_from_junction" in res_c101s.flags


def test_class_i_rejects_ig_domain_as_alpha2_and_splits_alpha2_plus_alpha3():
    """Issue #138: N-truncated Class I (α2+α3+TM) must not shift α3 into groove2."""
    # Mature HLA-A*02:01 starting at α2 (missing α1): 251 aa (α2 + α3 + TM/tail)
    alpha2_plus_alpha3 = HLA_A0201_MATURE[90:]
    res = decompose_class_i(alpha2_plus_alpha3, allele="HLA-A*02:01-no-alpha1")
    assert res.status == "alpha2_only"
    assert res.groove1 == ""
    assert res.groove2.startswith("GSHTVQRM")
    assert 88 <= res.groove2_len <= 95
    assert res.ig_domain_len >= 85
    assert "CWALSFYP" in res.ig_domain
    assert "CWALSFYP" not in res.groove2
    assert "missing_alpha1" in res.flags

    # Long protein (>200 aa) with an N-terminal Cys pair but NO downstream α3 Ig domain
    # must NOT dump the entire sequence into groove2 as single_exon_fragment.
    long_no_ig = HLA_A0201_MATURE[90:183] + "A" * 300
    res_long = decompose_class_i(long_no_ig, allele="SYNTH-long-no-ig")
    assert res_long.groove2_len <= 200


def test_class_i_rejects_class_ii_beta_ig_domain_as_alpha2():
    """Issue #138: Class II β chain passed to decompose_class_i must not get status='ok' using β2 Ig as groove2."""
    # Real rodent Class II β sequence (A0A091CXW4, Fukomys damarensis)
    class_ii_beta_seq = (
        "MGSGWVGWVLVPLVSLTRLESSTTEGRESPEDFVIQAKADCYFTNGTEKVQFVVRFIFNLEEFVRFDSDVGEYRAVT"
        "ELGRPDAEYWNSQKDFLERTRAEVDTVCRHNYGVGEPFTVQRRVEPKVTLYPSKTQPLQHHNLLVCSVTGFYPGDIK"
        "IQWFRNGQEERAGVVSSGLIQNGDWTFQTLVMLETVPQSGEVYTCQVEHPSLTSPLTVEWRARSESAQSKMLSGVGG"
        "FVLGLIFLGLGLIIHRRSQKGLLH"
    )
    res = decompose_class_i(class_ii_beta_seq, allele="A0A091CXW4")
    assert res.status != "ok"


def test_class_i_junction_salvage_rejects_runaway_alpha1_and_downgrades_short_fragments():
    """Issue #138: severe both-half truncation -> 'short'; runaway >120 aa groove1 -> rejected."""
    # Real 105-aa Felis catus partial exon2+3 fragment (59 aa α1 + 46 aa α2, no Cys164)
    cat_frag = "QFVRFDSDAPNPRYEPRAPWVEQVGPEYWDEQTRIAKNHAQISRVDLNTMRGYYNQSEAGSHNIQRMYGCDVEPDGRLLRGYSQDSYDGKDYIALNEDLRSWTAA"
    res_frag = decompose_class_i(cat_frag, allele="A0A6F8WZY5")
    assert res_frag.status == "short"
    assert "inferred_from_junction" in res_frag.flags

    # Chimeric sequence with 160-aa N-terminal extension before C164S α1+α2 junction
    runaway_seq = "A" * 160 + HLA_A0201_MATURE[:163] + "S" + HLA_A0201_MATURE[164:200]
    res_run = decompose_class_i(runaway_seq, allele="SYNTH-runaway")
    assert res_run.status != "ok"


def test_class_i_rejects_cterm_alpha3_half_fragment_as_alpha1_only():
    """Issue #143: C-terminal α3 Ig half-fragments (MELVETRP...GTFQKW...CHVHHEGLP) are missing_groove, not alpha1_only."""
    a3_half = "MELVETRPSGDGTFQKWASLVVPSGEEQRCTCHVHHEGLPEPLTLRWEPPQSTVPVIGIIGGVVLVGAVVAGVVVWRRKRSGGKGGSYSQAASTDSAQGS"
    res = decompose_class_i(a3_half, allele="A0ABM2X2D7")
    assert res.status == "missing_groove"
    assert "ig_only_fragment" in res.flags
    assert res.groove1 == ""
    assert res.ig_domain == a3_half


def test_class_i_rejects_overlapping_cys_pair_spanning_ig_domain():
    """Issue #143: stray upstream Cys forming an overlapping pair spanning a C1-set Ig pair must not be accepted as groove2."""
    # Synthesize α2 + stray Cys 12 aa before α3 C1-set Ig pair (missing α1)
    a3_with_stray_cys = "A" * 80 + "MDPPSCAAAAAAAA" + HLA_A0201_MATURE[185:]
    res = decompose_class_i(a3_with_stray_cys, allele="SYNTH-stray-cys-ig")
    assert res.status != "ok"


def test_class_i_alpha2_only_slices_around_cys_pair_not_upstream_extension():
    """Issue #154: alpha2_only must slice ~93-aa α2 around Cys1-10..Cys2+20, never swallowing N-term extensions or α3 tails."""
    # Case 1: N-terminally extended isoform with α2 + downstream α3 Ig
    extended = "A" * 200 + HLA_A0201_MATURE[90:]
    res_ext = decompose_class_i(extended, allele="SYNTH-n-extended")
    assert res_ext.groove2_len <= 105
    assert "GSHTVQRMYGCDV" in res_ext.groove2

    # Case 2: α2 + 80-aa partial α3 tail (total <=200 aa, no α3 Cys pair)
    a2_plus_tail = HLA_A0201_MATURE[90:183] + "D" * 80
    res_tail = decompose_class_i(a2_plus_tail, allele="SYNTH-a2-plus-tail")
    assert res_tail.status == "alpha2_only"
    assert 85 <= res_tail.groove2_len <= 100
    assert len(res_tail.ig_domain) >= 70


def test_class_i_short_groove_thresholds_respect_cterm_and_severe_truncation():
    """Issue #154: SP-stripped flag never lowers Class I groove2 threshold or allows <60-aa groove1 to pass as 'ok'."""
    # Severely truncated α1 (47 aa) + intact α2 (93 aa): must be 'short', not 'ok'
    short_a1 = HLA_A0201_MATURE[43:183]
    res_a1 = decompose_class_i(short_a1, allele="SYNTH-short-a1")
    assert res_a1.status == "short"

    # Intact α1 (80 aa) + C-terminally truncated α2 (43 aa, C164 lost): must be 'short', not 'ok'
    short_a2 = HLA_A0201_MATURE[10:133]
    res_a2 = decompose_class_i(short_a2, allele="SYNTH-short-a2")
    assert res_a2.status == "short"


def test_class_ii_alpha1_salvage_recovers_dqa1_and_dma_fragments():
    """Issue #154: BosGrunniens-DQA1*004:02 and MacacaThibetana-DMA*02:01 recover cleanly as alpha1_only."""
    from mhcseqs.domain_parsing import decompose_class_ii_alpha

    bogr_dqa = (
        "DHIGAYGINVYHTYGPSGYYTHEFDGDEEFYADLEKRETVWRLPVFSKFTSFDPQGALRN"
        "MAVTKHNLEILIKRSNSTAATNEVPEVTVFSKSPVTLGQPNTLICLVDNIFPPVVNVTWL"
        "SNGHSVTEGVSETSFLSKSDHSFFKISYLTFLPSAD"
    )
    res_dq = decompose_class_ii_alpha(bogr_dqa, allele="BosGrunniens-DQA1*004:02", gene="DQA1")
    assert res_dq.ok
    assert res_dq.status == "alpha1_only"
    assert 75 <= res_dq.groove1_len <= 95

    math_dma = "MGHEQNQGAALLQMLPLLWLLPHSWAVPEAPTPVWRDDLQNHTFLHTVYCQDGSPSMGLSEAYDEDQLFFFDFSQNTRVPRLPEFADWAQEQGDAPAILFDKEFCEWMIQQIGPKLDGKIPVSR"
    res_dm = decompose_class_ii_alpha(math_dma, allele="MacacaThibetana-DMA*02:01", gene="DMA")
    assert res_dm.ok
    assert res_dm.status == "alpha1_only"
    assert 75 <= res_dm.groove1_len <= 100


def test_curated_pdb_benchmark_alleles_and_sanitization():
    """Issue #154: Xela-UAAg (6A2B), Eqca-N*006:02 (4ZUU), Aime-128 (7DC6) load cleanly with 0 invalid AAs."""
    from mhcseqs.pipeline import load_b2m_references, load_diverse_mhc_references, sanitize_protein_sequence
    from mhcseqs.validate import check_valid_aa

    assert sanitize_protein_sequence("AC?BZJUO") == "ACXXXXXX"

    div_rows = load_diverse_mhc_references()
    by_acc = {row["source_id"]: row for row in div_rows}
    for acc, expected_allele in (
        ("Q9TPA7", "Xela-UAAg"),
        ("Q860N6", "Eqca-N*006:02"),
        ("B2KT53", "AiluropodaMelanoleuca-128"),
    ):
        assert acc in by_acc
        row = by_acc[acc]
        assert row["allele_normalized"] == expected_allele
        rec = decompose_class_i(row["sequence"], allele=expected_allele, gene=row["gene"])
        assert rec.status == "ok"
        assert 85 <= rec.groove1_len <= 95
        assert 90 <= rec.groove2_len <= 96

    # No invalid AA characters in loaded diverse or B2M sequences
    assert not [r["source_id"] for r in div_rows if check_valid_aa(r["sequence"], r["source_id"])]
    b2m_rows = load_b2m_references()
    assert not [r["source_id"] for r in b2m_rows if check_valid_aa(r["sequence"], r["source_id"])]
    # Canonical replacements for zebra finch and snapping turtle; truncated 1-Cys salmonids removed
    b2m_accs = {r["source_id"] for r in b2m_rows}
    assert "B5G1N1" in b2m_accs
    assert "A0A8C3RQL5" in b2m_accs
    assert not ({"A0A165VGN5", "A0A166TQL1", "A0A291RBL3"} & b2m_accs)


def test_class_ii_fragment_fallback_rejects_out_of_frame_and_ig_only():
    """Issue #183: out-of-frame gibberish and exon-3 Ig-only fragments must not pass fragment_fallback."""
    out_of_frame_beta = "HISWSILRKSVVSPTGRSGCGSWTDTSIMEKRPCASTAIGASTERWPSWGGRTPSTGTARRTGRPGPSWCGWTGTATWWRVSVCSG"
    res_oof = decompose_class_ii_beta(out_of_frame_beta, allele="OvisAries-DRB1*01:03:02", gene="DRB1")
    assert res_oof.status == "missing_groove"

    ig_only_alpha = "VFTLKPLEFGKPNTLVCFVSNLFPPALTVTWEHHSAPVEGVGPTFVSATDDLSFQKFAYLTFVPSEDDLYDCRVEHWDLEKPLVRHWE"
    res_ig = decompose_class_ii_alpha(ig_only_alpha, allele="SLA-DMA*04:01", gene="DMA")
    assert res_ig.status == "missing_groove"


def test_non_met_truncated_class_i_sp_stub_18aa_trimmed():
    """Issue #184: non-Met truncated Class I SP stubs up to 22 aa trim cleanly instead of bloating alpha1."""
    a1 = "GSHSMRYFYTSMSRPGRGEPRFIAVGYVDDTQFVQFDSDAASQRMEPRAPWIEQEGPEYWDRNTRNVKAHSQTDRAHLGTLRGYYNQSEA"
    a2 = "GSHTIQMMYGCDLGPDGRLLRGYHQYAYDGKDYIALNEDLRSWTAADMAAQNTQRKWEAARVAEQLRAYLEGECVEWLRRYLENGKETLQR"
    a3 = "ADPPKTHVTHHPVSDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDGTFQKWAAVVVPSGEEQRYTCHVQHEGLPEPLTLRW"
    seq = "RTLLLVLSGALALTQPRA" + a1 + a2 + a3  # 18-aa non-Met SP stub
    res = decompose_class_i(seq, allele="MacacaNemestrina-A4*14:02", gene="A4")
    assert res.ok
    assert 16 <= res.mature_start <= 20
    assert 86 <= res.groove1_len <= 94


def test_issue_191_fallback_domain_gates_and_alpha2_rerouting():
    """Issue #191: reject Ig-only fragments in fallbacks, reroute mis-assigned alpha2, and trim C-overhangs."""
    # 1. beta1_only_fallback rejects exon-3 beta2 Ig-domain-only fragment (BoLA-DRB1*001:01 pattern)
    beta2_ig_only = (
        "EPTVTVYPAKTQPLQHHNLLVCSVNGFYPGHVEVRWFQNGHEEAGVVSTGLIQNGDWTFQTLVMLETVPRSGEVYTCQVEHPSVTSPLTVEWRARSESAQSKMLSGIGGFVLGLIFLGLGLFIHRRSQKG"
    )
    res_b2 = decompose_class_ii_beta(beta2_ig_only, allele="BoLA-DRB1*001:01", gene="DRB1")
    assert res_b2.status == "missing_groove"

    # Genuine divergent DMB beta1 must still pass
    dmb_beta1 = "GFVAHVESTCLLDDDGTAKDFTYCISFNKCLLTCWDPEENKMVPCTFGVLNPLANGISHYLNQQDTLMQRLRNGLQNCTTHTQPFWGSLTHRT"
    res_dmb = decompose_class_ii_beta(dmb_beta1, allele="MacacaFascicularis-DMB*03:04", gene="DMB")
    assert res_dmb.ok

    # 2. alpha1_only rejects exon-3 alpha3 Ig-domain-only fragment
    alpha3_ig_only = "KTPSSPITCHATGFYPNRAEMVWRKNGVEFHEGVGKGEILTNNDGTFQMRVDVEIPSSVTPEDWRKYDCVFQLYGGKNDIVTKLDKAV"
    res_a3 = decompose_class_i(alpha3_ig_only, allele="OreochromisNiloticus-classI", gene="UA")
    assert res_a3.status == "missing_groove"

    # 3. alpha1_only reroutes pure alpha2 fragment (missing Cys164) to alpha2_only instead of groove1
    alpha2_frag = "AGGSHTFQRMYGCEVGSDWRLLRGYEQYAYDGCDYIALNEDLKTWTAADMAALITKHKWEQAGDAERDRAYLEG"
    res_a2 = decompose_class_i(alpha2_frag, allele="MusMusculus-K", gene="K")
    assert res_a2.status == "alpha2_only"
    assert res_a2.groove1 == ""
    assert res_a2.groove2 == alpha2_frag

    # 4. Class II fragment_fallback trims trailing exon-3 beta2 Ig overhang into ig_domain
    fish_dxb = "VFNSTELKDIEYVRSLYCNKLEFLRFDSSVGTFVGFTELGVKNAARLNKDQRLLAAAKAQRGKYCQPNVGNWYKTALTKSAPPTVRLRSTTPLSSHHPAMLVCSAYDFYPKQI"
    res_dxb = decompose_class_ii_beta(fish_dxb, allele="AmphilophusCitrinellus-DXB", gene="DXB")
    assert res_dxb.status == "fragment_fallback"
    assert 75 <= res_dxb.groove2_len <= 85
    assert res_dxb.ig_domain.startswith("SAPPTVRL")
    assert res_dxb.groove2 + res_dxb.ig_domain == fish_dxb


def test_issue_275_recover_shifted_class_ii_alpha_long_nterm_dma_and_controls():
    """Issue #275: long N-terminal-extension Class II alpha / DMA isoforms recover real C-ALPHA2."""
    from mhcseqs.imgt_c_domain import align_c_domain_to_imgt

    rano_dma = (
        "MSLGLECQAGLRGSGNGNRSRGRGLLFTNGKQPNYFKCCVCVLASHFSNEEMGLCWLKRPEHILFTKWGNDK"
        "SPRTSPQAWWDESQNHTFRHTLFCQDGFPNIGLSETYDEDALFSFDFSQNTRVPRLPEFAEWAQEQGDASAIAFDKGFCDMLMQNVSPRLEGQIPVS"
        "RGLPSAEVFTLKPLEFGKPNTLVCFISNLFPPTLTVTWQHHFVPVEGASPTSVSAIDGLTFQAFSYLNFTPEPFDLYSCTVTHEIDRYTAIAYWVPQ"
        "NALPSDLLENVLCGVAFGLGVLGLVVGIVFFIRSQRPCSGD"
    )
    fuda_dma = (
        "MTRGAGKALANQDRPKATYQLGEGVREPGLQGRQLPPAEWCEGMDREPGRGAAPLPLLRLLWLLPHSWA"
        "VLAAHTPVWRDDLQNHTFRHTVFCQEGTPSIGLSESYDEDQLFSFDFSKNTRVPRLPEFTDWAQDLSDASAIAFDKDFCSAMVQQLDPIFDGQIPVS"
        "RGFPIPEVFTLKPLEFGKPNTLVCLVSNLFPPMLTVSWQHNSEPVEGAGPTFVSAVDGLGFEAFSYLNFTPEYSDVFSCMATHEIDSYTAIAYWVPH"
        "NALPSDLLENVLCGVGFGLGVLGIIVGTFLIAYFRGPCSGD"
    )
    hegl_dma = (
        "METPLGPLGRGRRPWSKLGSRRGCPLPEPSLPRRRTTTAQKVPPHLAPGSRTPRGRAQGGPHRPSPLCPPIGTEARDPPAFRLEIVSLPTRTLWLSHA"
        "DPSETAVGSRSSISDDCSVLQRADSPFALFTPDSV"
        "GSHSYTPVWRDDLQNHTFRHTVFCQEGTPSIGLSESYDEDLLFSFDFSKNTRVPRLPDFADWAQDQSDAPAIAFDKQFCEIMVQQLDPVLDGQIPVS"
        "RGFPVPEVFTLKPLEFGKPNTLVCFVSNLFPPMLTVSWEHNSEPVEGVGPTFVSAVDGLSFQAFSYLNFTPEHSDVFSCMATHEIDRYTAIAYWDTQ"
        "VVALGRGLLSQVPMLTCTFPPVPHNALPSDLLENVLCGVAFGLGVLGIIVGTVLTVYFGWPCSGD"
    )

    for allele, gene, seq, expected_g1_prefix, expected_tail_len in (
        ("Rano-DMA*uniprot:M0RCN9", "DMA", rano_dma, "SPRTSPQAWWDESQNH", 40),
        ("FukomysDamarensis-classII*uniprot:A0A091CWQ1", "", fuda_dma, "VLAAHTPVWRDDLQNH", 40),
        ("HeterocephalusGlaber-classII*uniprot:A0AAX6T487", "", hegl_dma, "GSHSYTPVWRDDLQNH", 64),
    ):
        rec = decompose_class_ii_alpha(seq, allele=allele, gene=gene)
        assert rec.status == "ok"
        assert rec.mature_start == 0
        assert rec.groove1_len == 97
        assert rec.groove1.startswith(expected_g1_prefix)
        assert rec.ig_domain_len == 98
        assert rec.tail_len == expected_tail_len
        assert "imgt_recovered_shifted_class_ii_alpha" in rec.flags
        assert not any(f.startswith(("alpha1_short", "groove1_short")) for f in rec.flags)
        aln = align_c_domain_to_imgt(rec.ig_domain, domain="c_alpha2")
        assert aln.score >= 350.0
        assert aln.imgt_to_aa.get("23") == "C"
        assert aln.imgt_to_aa.get("41") == "W"
        assert aln.imgt_to_aa.get("104") == "C"

    # Negative controls: canonical HLA-DMA*01:01 and HLA-DRA*01:01 stay untouched
    hla_dma = (
        "MGHEQNQGAALLQMLPLLWLLPHSWAVPEAPTPMWPDDLQNHTFLHTVYCQDGSPSVGLSEAYDEDQLFFFDFSQNTRVPRLPEFADWAQEQGDAPAILFDKEFCE"
        "WMIQQIGPKLDGKIPVSRGFPIAEVFTLKPLEFGKPNTLVCFVSNLFPPMLTVNWQHHSVPVEGFGPTFVSAVDGLSFQAFSYLNFTPEPSDIFSCIVTHEIDRYTA"
        "IAYWVPRNALPSDLLENVLCGVAFGLGVLGIIVGIVLIIYFRKPCSGD"
    )
    res_dma = decompose_class_ii_alpha(hla_dma, allele="HLA-DMA*01:01", gene="DMA")
    assert res_dma.status == "ok"
    assert res_dma.mature_start == 26
    assert res_dma.groove1_len == 97
    assert "imgt_recovered_shifted_class_ii_alpha" not in res_dma.flags

    hla_dra = (
        "MAISGVPVLGFFIIAVLMSAQESWAIKEEHVIIQAEFYLNPDQSGEFMFDFDGDEIFHVDMAKKETVWRLEEFGRFASFEAQGALANIAVDKANLEIMTKRSNYTP"
        "ITNVPPEVTVLTNSPVELREPNVLICFIDKFTPPVVNVTWLRNGKPVTTGVSETVFLPREDHLFRKFHYLPFLPSTEDVYDCRVEHWGLDEPLLKHWEFDAPSPLPE"
        "TTENVVCALGLTVGLVGIIIGTIFIIKGVRKSNAAERRGPL"
    )
    res_dra = decompose_class_ii_alpha(hla_dra, allele="HLA-DRA*01:01", gene="DRA")
    assert res_dra.status == "ok"
    assert res_dra.mature_start == 25
    assert "imgt_recovered_shifted_class_ii_alpha" not in res_dra.flags
