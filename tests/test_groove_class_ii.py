import pytest

from mhcseqs.domain_parsing import (
    decompose_class_ii_alpha,
    decompose_class_ii_beta,
    decompose_domains,
    is_class_ii_alpha_gene,
)

# HLA-DRA*01:01 mature sequence (from UniProt P01903, no signal peptide)
HLA_DRA0101_MATURE = (
    "IKEEHVIIQAEFYLNPDQSGEFMFDFDGDEIFHVDMAKKETVWRLEEFGRFASFEAQGALANIAVDKANLEIMTKRSNYT"
    "PITNVPPEVTVLTNSPVELREPNVLICFIDKFTPPVVNVTWLRNGKPVTTGVSETVFLPREDHLFRKFHYLPFLPSTED"
    "VYDCRVEHWGLDEPLLKHWEFDAPSPLPETTENVVCALGLTVGLVGIIIGTIFIIKGVRKSNAAERRGPL"
)

# HLA-DRB1*01:01 full sequence (from UniProt P01911, including signal peptide)
# The parser expects full sequences from FASTA files; the β2 Cys pair
# positional range requires SP context to be in the expected raw range.
HLA_DRB10101_FULL = (
    "MVCLKLPGGSCMTALTVTLMVLSSPLALA"
    "GDTRPRFLWQLKFECHFFNGTERVSFLTTTPKTWRWPEFSKFGGFDPQGALRNMAVAKHNLNIMIKRYNSTAATNEVPEV"
    "TVFSKSPVTLGQPNTLICLVDNIFPPVVNITWLSNGQSVTEGVSETSFLSKSDHSFFKISYLTFLPSADEIYDCKVEHW"
    "GLDEPLLKHWEPEIPAPMSELTETVVCALGLSVGLVGIVVGTVFIIRGLRSGSFASRGPRGREPAE"
)

# HLA-DQB2 full sequence (UniProt P05538). This was a live regression where the
# parser incorrectly reused the β1 groove pair as the β2 anchor and returned
# invalid_boundaries instead of the correct β1→β2 decomposition.
HLA_DQB2_FULL = (
    "MSWKMALQIPGGFWAAAVTVMLVMLSTPVAEARDFPKDFLVQFKGMCYFTNGTERVRGVARYIYNREEYGRFDSDVGEFQAVTELGRSI"
    "EDWNNYKDFLEQERAAVDKVCRHNYEAELRTTLQRQVEPTVTISPSRTEALNHHNLLVCSVTDFYPAQIKVRWFRNDQEETAGVVSTSL"
    "IRNGDWTFQILVMLEITPQRGDIYTCQVEHPSLQSPITVEWRAQSESAQSKMLSGIGGFVLGLIFLGLGLIIRHRGQKGPRGPPPAGLLH"
)

# Chicken BLB1 full sequence (UniProt A0A1D5PLI8). This exercises the same β1/β2
# distinction in a non-mammalian chain with extra downstream cysteines.
GAGA_BLB1_FULL = (
    "MGSGRVPAAGAVLVALLALGARPAAGTRPSAFFQWTFKAECHYLNGTERVRYLVRYVYNRQEYAHFDSDVGKHVADTPLGEPQAEYWNSN"
    "AEILENRMNEVDTYCRHNYGVVESFTVQRSVEPKVRVSALQSGSLPETDRLACYVTGFYPPEIEVKWFLNGREETERVVSTDVMQNGDWT"
    "YQVLVVLETVPRRGDSYVCRVEHASLRQPISQAWEPPADAGRSKLDAELAAAPPSRCTRTPRSPGRRLGSPSGSTPPVPPLCCRIARSVP"
    "SPRSRDGVALSAYPRGPSVVRQQGRGAGGLCSSIPFSTRRWFGFFNQIYSFVFA"
)


def test_decompose_class_ii_alpha_dra0101():
    result = decompose_class_ii_alpha(HLA_DRA0101_MATURE, allele="HLA-DRA*01:01")
    assert result.ok
    assert result.status == "ok"
    assert result.mhc_class == "II"
    assert result.chain == "alpha"
    assert result.groove1_len > 0
    assert result.groove2 == ""
    assert result.groove2_len == 0
    assert result.groove_seq == result.groove1
    assert result.ig_domain_len > 0
    assert result.tail_len > 0
    # α1 domain is ~83 aa
    assert 70 <= result.groove1_len <= 95


def test_class_ii_alpha_domain_architecture_is_g_to_c_like_to_tm():
    result = decompose_class_ii_alpha(HLA_DRA0101_MATURE, allele="HLA-DRA*01:01")
    assert result.ok
    tokens = [domain.token for domain in result.domains]
    assert tokens[:2] == ["g_alpha1", "c1_alpha2"]
    assert "transmembrane" in tokens
    assert tokens[-1] == "cytoplasmic_tail"
    support = next(domain for domain in result.domains if domain.token == "c1_alpha2")
    assert any(ev.startswith("c_like_disulfide=") for ev in support.evidence)


def test_decompose_class_ii_beta_drb10101():
    result = decompose_class_ii_beta(HLA_DRB10101_FULL, allele="HLA-DRB1*01:01")
    assert result.ok
    assert result.status == "ok"
    assert result.mhc_class == "II"
    assert result.chain == "beta"
    assert result.groove2_len > 0
    assert result.groove1 == ""
    assert result.groove1_len == 0
    assert result.groove_seq == result.groove2
    assert result.ig_domain_len > 0
    assert result.tail_len > 0
    # β1 domain is ~73-93 aa depending on SP accuracy. The current holistic
    # scorer lands near the true SP=29, so the groove can be slightly shorter
    # than the old heuristic slices while still being structurally correct.
    assert 65 <= result.groove2_len <= 105


def test_class_ii_beta_domain_architecture_has_signal_and_tm():
    result = decompose_class_ii_beta(HLA_DRB10101_FULL, allele="HLA-DRB1*01:01")
    assert result.ok
    tokens = [domain.token for domain in result.domains]
    assert tokens[:3] == ["signal_peptide", "g_beta1", "c1_beta2"]
    assert "transmembrane" in tokens
    groove = next(domain for domain in result.domains if domain.token == "g_beta1")
    assert "peptide_binding_module" in groove.evidence
    assert any(ev in {"g_domain_anchor", "bounded_by_c_like_anchor"} for ev in groove.evidence)
    assert result.domain_spans.startswith("signal_peptide:")


def test_decompose_class_ii_beta_dqb2_regression():
    result = decompose_class_ii_beta(HLA_DQB2_FULL, allele="HLA-DQB2", gene="DQB2")
    assert result.ok
    assert result.status == "ok"
    assert abs(result.mature_start - 32) <= 2
    assert 70 <= result.groove2_len <= 100


def test_decompose_class_ii_beta_chicken_blb1_regression():
    result = decompose_class_ii_beta(GAGA_BLB1_FULL, allele="Gaga-BLB1", gene="BLB1")
    assert result.ok
    assert result.status == "ok"
    assert abs(result.mature_start - 26) <= 3
    assert 70 <= result.groove2_len <= 105


def test_decompose_class_ii_alpha_too_short():
    result = decompose_class_ii_alpha("ACDEFGH" * 5, allele="short")
    assert not result.ok
    assert result.status == "too_short"


def test_decompose_class_ii_beta_too_short():
    result = decompose_class_ii_beta("ACDEFGH" * 5, allele="short")
    assert not result.ok
    assert result.status == "too_short"


def test_decompose_class_ii_alpha_fragment():
    # A short sequence should trigger fragment fallback
    fragment = HLA_DRA0101_MATURE[:85]
    result = decompose_class_ii_alpha(fragment, allele="fragment")
    assert result.ok
    assert result.status == "fragment_fallback"
    assert result.groove1 == fragment.upper()


def test_decompose_class_ii_beta_fragment():
    fragment = HLA_DRB10101_FULL[29:124]  # ~95 aa from within the mature region
    result = decompose_class_ii_beta(fragment, allele="fragment")
    assert result.ok
    assert result.status == "fragment_fallback"
    assert result.groove2 == fragment.upper()


@pytest.mark.parametrize(
    ("parser", "chain", "fragment"),
    [
        (decompose_class_ii_alpha, "alpha", HLA_DRA0101_MATURE[:85]),
        (decompose_class_ii_beta, "beta", HLA_DRB10101_FULL[29:109]),
    ],
)
def test_direct_class_ii_fragment_applies_requested_mutation(parser, chain, fragment):
    mutation = f"{fragment[0]}1A"
    direct = parser(fragment, mutations=mutation)
    generic = decompose_domains(fragment, mhc_class="II", chain=chain, mutations=mutation)
    assert direct.status == "fragment_fallback"
    assert direct.mutations == generic.mutations == (mutation,)
    assert direct.groove_seq == direct.mature_sequence == generic.groove_seq == "A" + fragment[1:]


def test_decompose_domains_class_ii_alpha():
    result = decompose_domains(
        HLA_DRA0101_MATURE,
        mhc_class="II",
        chain="alpha",
        allele="HLA-DRA*01:01",
        gene="DRA",
    )
    assert result.ok
    assert result.mhc_class == "II"
    assert result.chain == "alpha"


def test_decompose_domains_class_ii_beta():
    result = decompose_domains(
        HLA_DRB10101_FULL,
        mhc_class="II",
        chain="beta",
        allele="HLA-DRB1*01:01",
        gene="DRB1",
    )
    assert result.ok
    assert result.mhc_class == "II"
    assert result.chain == "beta"


def test_decompose_domains_class_ii_infer_chain_alpha():
    # Without explicit chain, gene name "DRA" should infer alpha
    result = decompose_domains(
        HLA_DRA0101_MATURE,
        mhc_class="II",
        gene="DRA",
        allele="HLA-DRA*01:01",
    )
    assert result.ok
    assert result.chain == "alpha"


def test_decompose_domains_class_ii_infer_chain_beta():
    # Without explicit chain, gene name "DRB1" should infer beta
    result = decompose_domains(
        HLA_DRB10101_FULL,
        mhc_class="II",
        gene="DRB1",
        allele="HLA-DRB1*01:01",
    )
    assert result.ok
    assert result.chain == "beta"


def test_is_class_ii_alpha_gene():
    assert is_class_ii_alpha_gene("DRA") is True
    assert is_class_ii_alpha_gene("DQA1") is True
    assert is_class_ii_alpha_gene("DPA1") is True
    assert is_class_ii_alpha_gene("DMA") is True
    assert is_class_ii_alpha_gene("DOA") is True


def test_is_class_ii_alpha_gene_beta():
    assert is_class_ii_alpha_gene("DRB1") is False
    assert is_class_ii_alpha_gene("DQB1") is False
    assert is_class_ii_alpha_gene("DPB1") is False


# ---------------------------------------------------------------------------
# Gene-specific Cys1 positions
# ---------------------------------------------------------------------------


def test_dqa1_mature_start_with_sp():
    """DQA1 with signal peptide should still land near the annotated boundary."""
    # HLA-DQA1*01:01:01:01 full sequence (UniProt P01909)
    hla_dqa1_full = (
        "MILNKALLLGALALTTVMSPCGGEDIVADHVASCGVNLYQFYGPSGQYTHEFDGDEQFYVDLERKETAWRWPEFSKFGGFDPQGALR"
        "NIATQKHNLNIVIKRSNSTAATNEVPEVTVFSKSPVTLGQPNILICFIDKFTPPVVNVTWLRNGKPVTTGVSETVFLPREDHLFRK"
        "FHYLPFLPSTDDYDCRVEHWGLDQPLLKHWEAQEPIQMPETPENVVACLQNLMKLAQINRLNKEDPA"
    )
    result = decompose_class_ii_alpha(hla_dqa1_full, allele="HLA-DQA1*01:01", gene="DQA1")
    assert result.ok
    # The current parser does not use gene-specific absolute Cys-position
    # constants. It should still converge near the true SP = 23 from the
    # structural grammar and SP evidence.
    assert abs(result.mature_start - 23) <= 4, f"mature_start={result.mature_start}, expected ~23"
    assert result.groove1_len >= 78  # DQA α1 is ~86; enumeration may get ~82-87


def test_class_ii_decomposition_complete():
    """Verify that groove + ig_domain + tail covers the inferred mature sequence for class II."""
    # Alpha chain
    alpha = decompose_class_ii_alpha(HLA_DRA0101_MATURE, allele="HLA-DRA*01:01")
    assert alpha.ok
    reconstructed_alpha = alpha.groove1 + alpha.ig_domain + alpha.tail
    mature_alpha = HLA_DRA0101_MATURE[alpha.mature_start :].upper()
    assert reconstructed_alpha == mature_alpha

    # Beta chain (full sequence with SP)
    beta = decompose_class_ii_beta(HLA_DRB10101_FULL, allele="HLA-DRB1*01:01")
    assert beta.ok
    reconstructed_beta = beta.groove2 + beta.ig_domain + beta.tail
    inferred_mature = HLA_DRB10101_FULL[beta.mature_start :].upper()
    assert reconstructed_beta == inferred_mature


# ---------------------------------------------------------------------------
# Regression tests for #17: partial/salvage competition & DMB/DQA1 recovery
# ---------------------------------------------------------------------------


def test_hla_dmb_upstream_beta1_resolver_avoids_beta2_cys_collision():
    """HLA-DMB*01:01 has extra β1 cysteines; β1 secondary selection must pick the
    strictly upstream β1 disulfide (28, 96) instead of (63, 134) touching β2 Cys1 (134).
    """
    hla_dmb = (
        "MITFLPLLLGLSLGCTGAGGFVAHVESTCLLDDAGTPKDFTYCISFNKDLLTCWDPEENKMAPCEFGVLNSLANVLSQHL"
        "NQKDTLMQRLRNGLQNCATHTQPFWGSLTNRTRPPSVQVAKTTPFNTREPVMLACYVWGFYPAEVTITWRKNGKLVMPHS"
        "SAHKTAQPNGDWTYQTLSHLALTPSYGDTYTCVVEHIGAPEPILRDWTPGLSPMQTLKVSVSAVTLGLGLIIFSLGVISW"
        "RRAGHSSYTPLPGSNYSEGWHIS"
    )
    res = decompose_class_ii_beta(hla_dmb, allele="HLA-DMB*01:01", gene="DMB")
    assert res.status == "ok"
    assert res.mature_start == 18
    assert res.groove2_len == 93
    assert res.ig_domain_len == 100
    assert (res.anchor_cys1, res.anchor_cys2) == (134, 191)


def test_class_ii_beta_salvage_competes_with_negative_primary_parse():
    """BoLA-DRB3*031:01 lacks a β2 Cys pair; beta1_only_fallback must compete
    against the negative-scoring primary parse rather than abstaining as missing_groove.
    """
    bola_drb3 = (
        "MVCLYFSGGSWMAALIVMLMVLCPPLAWAREIQPHFLEYYKGECHFFNGTERVRFLDRHFYNGEEFVRFDSDWGEFRAVT"
        "ELGRPAAEHWNSQKDFLEQKRAEVDRVCRHNYGGVESFTVQRRVEPTVTVYPAKTQPLQHHNLLVCSVNGFYPGHIEVRW"
        "FRNGHEEEAVDHPSRTSPITVEWRARSDSAQSKMMSGVGGFVLGLLFQAVGLFIYFR"
    )
    res = decompose_class_ii_beta(bola_drb3, allele="BoLA-DRB3*031:01", gene="DRB3")
    assert res.status == "beta1_only_fallback"
    assert res.mature_start == 29
    assert res.groove2_len == 93


def test_class_ii_beta_n_truncated_beta1_salvage():
    """N-terminally truncated mature β1+β2 fragments (β1 Cys1 at pos 4) should
    recover β1 via beta1_only_fallback instead of failing as missing_groove.
    """
    aotus_dpb1 = (
        "RLYECYAFNGTQRLLDRLFYNREEFVRFDSDLGEFRSVTELGRPDAKYWNSDKDILEGMRAEVERVCRHNYELVEPLIRK"
        "RQVQPKVNVSPSKKGSLQHHNLLVCHVTDFYPGSIQVRWFLNGQEETAGIVSTNLIRNGDWTFQILVMLEMTPQQG"
    )
    res = decompose_class_ii_beta(aotus_dpb1, allele="AotusNancymaae-DPB1*28:01", gene="DPB1")
    assert res.status == "beta1_only_fallback"
    assert res.mature_start == 0
    assert 75 <= res.groove2_len <= 90


def test_class_ii_alpha_salvage_without_alpha2_cys_pair():
    """Class II α sequences lacking an α2 disulfide (mutated α2 Cys or SP+α1 exon-2)
    should recover groove1 via alpha1_only instead of missing_groove.
    """
    # HLA-DQA1*01:155: full-length human DQA1 with mutated α2 Cys1 (F instead of C)
    hla_dqa1_155 = (
        "MILNKALLLGALALTTMMSPCGGEGIVADHVASCGVNLYQFYGPSGQYTHEFDGDEEFYVDLERKETAWRWPEFSKFGGF"
        "DPQGALRNMAVAKHNLNIMIKRYNSTAATNEVPEVTVFSKSPVTLGQPNTLIFLVDNIFPPVVNITWLSNGQSVTEGVSE"
        "TSFLSKSDHSFFKISYLTFLPSADEIYDCKVEHWGLDQPLLKHWEPEIPAPMSELTETVVCALGLSVGLVGIVVGTVFII"
        "QGLRSVGASRHQGPL"
    )
    res_full = decompose_class_ii_alpha(hla_dqa1_155, allele="HLA-DQA1*01:155", gene="DQA1")
    assert res_full.status == "alpha1_only"
    assert res_full.mature_start == 23
    assert 82 <= res_full.groove1_len <= 90

    # BoLA-DQA1*036:01: SP (23 aa) + intact α1 exon-2 (90 aa), no α2 Cys pair
    bola_dqa1 = "MVLNRALILGTLALTTMMSPSGGEDIVADHVGIYGVNIYQSYGPSGQFTHEFDGDEQFYVDLEKKETVWKLPLFSRMLSFDPQFALRNIAIMKLHVDFLTKFSNSTAATNSTX"
    res_exon2 = decompose_class_ii_alpha(bola_dqa1, allele="BoLA-DQA1*036:01", gene="DQA1")
    assert res_exon2.status == "alpha1_only"
    assert res_exon2.mature_start == 23
    assert res_exon2.groove1_len == 90


# ---------------------------------------------------------------------------
# Regression tests for #242 (Class II salvage override) & #243 (TM guard)
# ---------------------------------------------------------------------------


def test_leaderless_class_ii_alpha_not_overridden_by_salvage():
    """Leaderless full-domain Class II α chains (#242) must keep their intact
    g_alpha1 + c1_alpha2 parse instead of being overridden by alpha1_only_salvage.
    """
    # H2-Aa*q (UniProt P04227): mature N-term truncated by 6 aa, intact c1_alpha2 + TM
    h2_aa_q = (
        "GIVVYQSPGDIGQYTHEFDGDEWFYVDLDKKETVWMLPEFGQLTSFDPQGGLQNIATGKHNLGGWTKRSNFTPATNEAPQATVFPKSPVLLGQPNTLICFVDNIFPPVINITWL"
        "RNSKSVTDGVYETSFLVNRDHSFHKLSYLTFIPSDDDIYDCKVEHWGLDEPVLKHWEPEIPAPMSELTETVVCALGLSVGLVGIVVGTIFIIQGLRSGGTSRPPGPL"
    )
    res_h2 = decompose_class_ii_alpha(h2_aa_q, allele="H2-Aa*q", gene="Aa")
    assert res_h2.status == "ok"
    assert res_h2.mature_start == 0
    assert res_h2.groove1_len == 75
    assert res_h2.ig_domain_len == 99
    assert res_h2.domain_architecture == "g_alpha1>c1_alpha2>tail_linker>transmembrane>cytoplasmic_tail"

    # Mafa-DQA1*01:17 (IPD-MHC NHP04710): leaderless mature DQA1 with intact c1_alpha2 + TM
    mafa_dqa1 = (
        "GGEDIVADHVASCGVNLYQTYGLSGQYTHEFDGDERFYVDLERKETAWRWPELSKFGGFDPQGALRNLAVLKHTLNIVTKRYNSTAATNEVPEVTVFSKSPVMLGQPNTLICLV"
        "DNIFPPVVNITWLSNGRSVTEGVSETSFLPKSDHSFFKISYLTFLPSADEIYDCKVEHWGLDELLLKHREPEIPAPLSELTETVVRALGLSVGLVGIVVGTVLIIRGLRSVGAS"
    )
    res_mafa = decompose_class_ii_alpha(mafa_dqa1, allele="Mafa-DQA1*01:17", gene="DQA1")
    assert res_mafa.status == "ok"
    assert res_mafa.mature_start == 0
    assert res_mafa.groove1_len == 88
    assert res_mafa.ig_domain_len == 99
    assert res_mafa.domain_architecture == "g_alpha1>c1_alpha2>tail_linker>transmembrane>cytoplasmic_tail"

    # HLA-DPA1*01:185 (IMGT HLA38998): leaderless mature DPA1 with intact c1_alpha2 + TM
    hla_dpa1_185 = (
        "DHVSTYAAFVQTHRPTGEFMFEFDEDEMFYVDLDKKETVWHLEEFGQAFSFEAQGGLANIAILNNNLNTLIQRSNHTQATNDPSEVTVFPKEPVELGQPNTLICHIDKFFPPVL"
        "NVTWLCNGELVTEGVAESLFLPRTDYSFHKFHYLTFVPSAEDFYDCRVEHWGLDQPLLKHWEAQEPIQMPETTETVLCALGLVLGLVGIIVGTVLIIKSLRSGHDPRAQGTL"
    )
    res_dpa1 = decompose_class_ii_alpha(hla_dpa1_185, allele="HLA-DPA1*01:185", gene="DPA1")
    assert res_dpa1.status == "ok"
    assert res_dpa1.mature_start == 0
    assert res_dpa1.groove1_len == 80
    assert res_dpa1.ig_domain_len == 99
    assert res_dpa1.domain_architecture == "g_alpha1>c1_alpha2>tail_linker>transmembrane>cytoplasmic_tail"


def test_class_ii_alpha_mutated_ig_cys_still_uses_alpha1_salvage():
    """Class II α chains with a mutated α2 Cys paired spuriously with a TM Cys
    (#242) must still fall back to alpha1_only with class_II_alpha_alpha1_only type.
    """
    # HLA-DPA1*01:213 (IMGT HLA41292): α2 Cys2 mutated (DRRVEHWGL)
    hla_dpa1_213 = (
        "MRPEDRMFHIRAVILRALSLAFLLSLRGAGAIKADHVSTYAAFVQTHRPTGEFMFEFDEDEMFYVDLDKKETVWHLEEFGQAFSFEAQGGLANIAILNNNLNTLIQRSNHTQAT"
        "NDPPEVTVFPKEPVELGQPNTLICHIDKFFPPVLNVTWLCNGELVTEGVAESLFLPRTDYSFHKFHYLTFVPSAEDFYDRRVEHWGLDQPLLKHWEAQEPIQMPETTETVLCAL"
        "GLVLGLVGIIVGTVLIIKSLRSGHDPRAQGTL"
    )
    res = decompose_class_ii_alpha(hla_dpa1_213, allele="HLA-DPA1*01:213", gene="DPA1")
    assert res.status == "alpha1_only"
    assert res.candidate_type == "class_II_alpha_alpha1_only"
    assert res.ig_domain_len == 0
    assert res.domain_architecture == "signal_peptide>g_alpha1>tail_region"


def test_leaderless_class_ii_beta_not_overridden_by_salvage():
    """Leaderless full-domain Class II β chains (#242) must keep their intact
    g_beta1 + c1_beta2 parse instead of being overridden by beta1_only_fallback.
    """
    # HLA-DPB1*1148:01Q (IMGT HLA28923): leaderless DPB1 with intact β1 + β2 disulfides
    hla_dpb1_1148 = (
        "NYLFQGRQECYAFNGTQRFLERYIYNREEFARFDSDVGEFRAVTELGRPAAEYWNSQKDILEEKRAVPDRMCRHNYELGGPMTLQRRVQPRVNVSPSKGPLQHHNLLVCHVTDF"
        "YPGSIQVRWFLNGQEETAGVVSTNLIRNGDWTFQILVMLEMTPQQGDVYTCQVEHTSLDSPVTVEWKAQSDSARSKTLTGAGGFVLGLIICGVGIFMHRRSKK"
    )
    res = decompose_class_ii_beta(hla_dpb1_1148, allele="HLA-DPB1*1148:01Q", gene="DPB1")
    assert res.status == "ok"
    assert res.mature_start == 0
    assert res.groove2_len == 85
    assert res.ig_domain_len == 99
    assert res.domain_architecture == "g_beta1>c1_beta2>tail_linker>transmembrane>cytoplasmic_tail"


def test_no_false_transmembrane_when_ig_domain_missing():
    """When ig_domain_len == 0 (#243), record.tail starts inside the unparsed
    C-like Ig domain and must emit tail_region rather than a false transmembrane span.
    """
    # Gaga-BLB1*15:01 (UniProt B5BSL0): Cys->Trp in c1_beta2 triggers beta1_only_fallback
    gaga_blb1_1501 = (
        "MGSGRVPAAGAVLVALLALGARPAAGTRPSAFFFYGVIFECQFLNGTERVRLLERQIYNRQQTSHFDSDVGKYVADTPLDEYQVEIWNSDAEILENRMNEVDTVCRHNYGVDES"
        "FTVQRSVEPKVRVSALQSGSLPETDRLAWYVTGFYPPEIEVKWFLNGREETERVVSTDVMQNGDWTYQVLVVLETVPRRGDSYACRVEHASLRQPISQAWEPPADAGRSKLLTG"
        "VGGFVLGLVFLALGLFVFLRGQKGRPVAAAPGMLN"
    )
    res_beta = decompose_class_ii_beta(gaga_blb1_1501, allele="Gaga-BLB1*15:01", gene="BLB1")
    assert res_beta.status == "beta1_only_fallback"
    assert res_beta.ig_domain_len == 0
    assert res_beta.groove2_len == 93
    assert res_beta.domain_architecture == "signal_peptide>g_beta1>tail_region"
    assert "transmembrane" not in res_beta.domain_architecture
    assert res_beta.tail_state == "tail_no_tm"

    # Class I α missing c1_alpha3 (UniProt A0A097CK40): partial α3 must not become TM
    class_i_no_ig = (
        "VAVSEPSPGIPQYVAMGFVDGIPFVRYDSERGRVEPLTQWVKDSADPEYWDRNTQISVRNQHVYARDLETLRERYNQSGGLHTVLRVVGCELLSDGSIRGSFRDGYDGRDFISF"
        "DLGSGRFVAADSAAEITRRRWEHEGAEAERWTNYLKHICPEWLQKHVKYGQKELERKEPPDVHVSGKEEHGTLILSCHAYGFYPKTIAVNWMKGDEIWDQETEWGGVVPNSDGT"
        "FHTWARIEALPEEREQY"
    )
    res_ci = decompose_domains(class_i_no_ig, mhc_class="I", chain="alpha", allele="AcrocephalusSchoenobaenus-UA*uniprot:A0A097CK40")
    assert res_ci.ig_domain_len == 0
    assert "transmembrane" not in res_ci.domain_architecture
    assert res_ci.domain_architecture.endswith(">tail_region")
    assert res_ci.tail_state == "tail_no_tm"
