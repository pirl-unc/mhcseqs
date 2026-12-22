"""Tests for IMGT G-DOMAIN numbering and mutant MHC validation."""

import pytest

from mhcseqs.domain_parsing import decompose_class_i
from mhcseqs.imgt import (
    CONSERVED_CYS_POSITIONS,
    FIXED_FRAME_ALPHABET,
    G_ALPHA1_POSITIONS,
    G_ALPHA2_POSITIONS,
    G_ALPHA_POSITIONS,
    G_BETA_POSITIONS,
    HELIX_INSERTIONS,
    HLA_A0201_G_ALPHA1,
    HLA_A0201_G_ALPHA2,
    HLA_DRA0101_G_ALPHA,
    HLA_DRB1_0101_G_BETA,
    IMGT_CLASS_I_GROOVE_SLOTS,
    IMGT_CLASS_II_GROOVE_SLOTS,
    IMGT_G_ALPHA1_SLOTS,
    IMGT_G_ALPHA2_SLOTS,
    IMGT_G_ALPHA_SLOTS,
    IMGT_G_BETA_SLOTS,
    IMGT_PAN_CLASS_GROOVE_SLOTS,
    IMGT_PAN_CLASS_HALF1_SLOTS,
    IMGT_PAN_CLASS_HALF2_SLOTS,
    IMGT_PAN_CLASS_NETMHCIIPAN_SLOTS,
    IMGT_PAN_CLASS_NETMHCPAN_SLOTS,
    IMGT_PAN_CLASS_POCKET_SLOTS,
    AlignedResidue,
    DomainAlignment,
    GrooveAlignment,
    align_domain_to_imgt,
    align_groove_to_imgt,
    imgt_to_mature,
    imgt_to_mature_class_i,
    load_class_i_profile,
    load_class_ii_profile,
    map_class_ii_groove_positions,
    map_groove_positions,
    mature_to_imgt,
    mature_to_imgt_class_i,
    structural_element,
)

# ---------------------------------------------------------------------------
# Reference sequences (from UniProt, signal peptide removed)
# ---------------------------------------------------------------------------

# HLA-A*02:01 mature sequence (UniProt P01892, 341 aa)
HLA_A0201_MATURE = (
    "GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDGETRKVKAHSQTHRVDLG"
    "TLRGYYNQSEAGSHTVQRMYGCDVGSDWRFLRGYHQYAYDGKDYIALKEDLRSWTAADMAAQTTKHKWEAAHVAEQLRA"
    "YLEGTCVEWLRRYLENGKETLQRTDAPKTHMTHHAVSDHEATLRCWALSFYPAEITLTWQRDGEDQTQDTELVETRPAGD"
    "GTFQKWAAVVVPSGQEQRYTCHVQHEGLPKPLTLRWEPSSQPTIPIVGIIAGLVLFGAVITGAVVAAVMWRRKSSDRKGGSYSQAASSDSAQGSDVSLTACKV"
)

# H-2-Kb mature sequence (UniProt P01901, SP=21 aa removed, 348 aa)
H2KB_MATURE = (
    "GPHSLRYFVTAVSRPGLGEPRYMEVGYVDDTEFVRFDSDAENPRYEPRARWMEQEGPEYWERETQKAKGNEQSFRVDLRT"
    "LLGYYNQSKGGSHTIQVISGCEVGSDGRLLRGYQQYAYDGCDYIALNEDLKTWTAADMAALITKHKWEQAGEAERLRAYL"
    "EGTCVEWLRRYLKNGNATLLRTDSPKAHVTHHSRPEDKVTLRCWALGFYPADITLTWQLNGEELIQDMELVETRPAGDGT"
    "FQKWASVVVPLGKEQYYTCHVYHQGLPEPLTLRWEPPPSTVSNMATVAVLVVLGAAIVTGAVVAFVMKMRRRNTGGKGG"
    "DYALAPGSQTSDLSLPDCKVMVHDPHSLA"
)


# ---------------------------------------------------------------------------
# G-ALPHA1 mapping (trivial 1:1)
# ---------------------------------------------------------------------------


def test_galpha1_mapping():
    domain, pos = mature_to_imgt_class_i(1)
    assert domain == "G-ALPHA1"
    assert pos == "1"


def test_galpha1_mapping_pos90():
    domain, pos = mature_to_imgt_class_i(90)
    assert domain == "G-ALPHA1"
    assert pos == "90"


def test_galpha1_roundtrip():
    for i in range(1, 91):
        domain, imgt = mature_to_imgt_class_i(i)
        assert domain == "G-ALPHA1"
        assert imgt_to_mature_class_i("G-ALPHA1", imgt) == i


# ---------------------------------------------------------------------------
# G-ALPHA2 mapping
# ---------------------------------------------------------------------------


def test_galpha2_starts_at_91():
    domain, pos = mature_to_imgt_class_i(91)
    assert domain == "G-ALPHA2"
    assert pos == "1"


def test_galpha2_conserved_cys_11():
    """IMGT CYS-11 in G-ALPHA2 = mature position 101 (conserved disulfide)."""
    assert imgt_to_mature_class_i("G-ALPHA2", "11") == 101
    # Verify it's actually a Cys in HLA-A*02:01
    assert HLA_A0201_MATURE[100] == "C"


def test_galpha2_conserved_cys_74():
    """IMGT CYS-74 in G-ALPHA2 = mature position 164 (conserved disulfide)."""
    assert imgt_to_mature_class_i("G-ALPHA2", "74") == 164
    assert HLA_A0201_MATURE[163] == "C"


def test_galpha2_gap_positions():
    """IMGT positions 40 and 41 are gaps in G-ALPHA2 (CD-TURN)."""
    assert imgt_to_mature_class_i("G-ALPHA2", "40") is None
    assert imgt_to_mature_class_i("G-ALPHA2", "41") is None


def test_galpha2_insertion_61a():
    """IMGT 61A is a helix insertion mapping to mature 150."""
    domain, pos = mature_to_imgt_class_i(150)
    assert domain == "G-ALPHA2"
    assert pos == "61A"
    assert imgt_to_mature_class_i("G-ALPHA2", "61A") == 150


def test_galpha2_insertion_72a():
    """IMGT 72A is a helix insertion mapping to mature 162."""
    domain, pos = mature_to_imgt_class_i(162)
    assert domain == "G-ALPHA2"
    assert pos == "72A"
    assert imgt_to_mature_class_i("G-ALPHA2", "72A") == 162


def test_galpha2_last_position():
    """IMGT 92 in G-ALPHA2 = mature 182 (last position of the domain)."""
    domain, pos = mature_to_imgt_class_i(182)
    assert domain == "G-ALPHA2"
    assert pos == "92"


def test_galpha2_roundtrip():
    """All non-gap G-ALPHA2 positions round-trip correctly."""
    for imgt_pos in G_ALPHA2_POSITIONS:
        mature = imgt_to_mature_class_i("G-ALPHA2", imgt_pos)
        assert mature is not None
        domain, back = mature_to_imgt_class_i(mature)
        assert domain == "G-ALPHA2"
        assert back == imgt_pos


def test_galpha2_total_positions():
    """G-ALPHA2 should have 92 occupied positions (for HLA-A*02:01)."""
    assert len(G_ALPHA2_POSITIONS) == 92


# ---------------------------------------------------------------------------
# C-LIKE domain
# ---------------------------------------------------------------------------


def test_clike_starts_at_183():
    domain, pos = mature_to_imgt_class_i(183)
    assert domain == "C-LIKE"
    assert pos == "1"


# ---------------------------------------------------------------------------
# Structural element lookup
# ---------------------------------------------------------------------------


def test_structural_element_strand():
    assert structural_element("1") == "A-STRAND"
    assert structural_element("14") == "A-STRAND"
    assert structural_element("18") == "B-STRAND"
    assert structural_element("31") == "C-STRAND"
    assert structural_element("42") == "D-STRAND"


def test_structural_element_turns():
    assert structural_element("15") == "AB-TURN"
    assert structural_element("29") == "BC-TURN"
    assert structural_element("39") == "CD-TURN"


def test_structural_element_helix():
    assert structural_element("50") == "HELIX"
    assert structural_element("61A") == "HELIX"
    assert structural_element("72A") == "HELIX"
    assert structural_element("92") == "HELIX"


def test_structural_element_insertions():
    assert structural_element("1.2") == "A-STRAND"
    assert structural_element("1.1") == "A-STRAND"
    assert structural_element("49.1") == "D-STRAND"


# ---------------------------------------------------------------------------
# Class II approximate mapping
# ---------------------------------------------------------------------------


def test_class_ii_alpha():
    domain, pos = mature_to_imgt(10, mhc_class="II", chain="alpha")
    assert domain == "G-ALPHA"
    assert pos == "10"


def test_class_ii_beta():
    domain, pos = mature_to_imgt(50, mhc_class="II", chain="beta")
    assert domain == "G-BETA"
    assert pos == "50"


def test_class_ii_requires_chain():
    with pytest.raises(ValueError, match="chain"):
        mature_to_imgt(10, mhc_class="II")


# ---------------------------------------------------------------------------
# High-level mature_to_imgt dispatching
# ---------------------------------------------------------------------------


def test_mature_to_imgt_class_i():
    domain, pos = mature_to_imgt(66, mhc_class="I")
    assert domain == "G-ALPHA1"
    assert pos == "66"


def test_mature_to_imgt_invalid():
    with pytest.raises(ValueError):
        mature_to_imgt(0, mhc_class="I")


# ---------------------------------------------------------------------------
# Validate known mutant MHC reference residues
# ---------------------------------------------------------------------------
# These are well-characterized MHC mutations from IEDB and crystallography
# literature.  The residue positions use mature protein numbering (1-indexed).
# We verify that:
#   1) The IMGT position mapping is correct
#   2) The reference residue at that position matches the actual sequence

# (allele, mature_pos, expected_aa, imgt_domain, imgt_pos, description)
KNOWN_CLASS_I_MUTANTS = [
    # --- HLA-A*02:01 groove pocket residues ---
    ("HLA-A*02:01", 9, "F", "G-ALPHA1", "9", "pocket B floor"),
    ("HLA-A*02:01", 24, "A", "G-ALPHA1", "24", "pocket A"),
    ("HLA-A*02:01", 45, "M", "G-ALPHA1", "45", "pocket B"),
    ("HLA-A*02:01", 59, "Y", "G-ALPHA1", "59", "pocket A"),
    ("HLA-A*02:01", 63, "E", "G-ALPHA1", "63", "pocket A/B"),
    ("HLA-A*02:01", 66, "K", "G-ALPHA1", "66", "pocket A/B, K66A mutant"),
    ("HLA-A*02:01", 67, "V", "G-ALPHA1", "67", "pocket B"),
    ("HLA-A*02:01", 70, "H", "G-ALPHA1", "70", "pocket A/B"),
    ("HLA-A*02:01", 74, "H", "G-ALPHA1", "74", "pocket A/helix"),
    ("HLA-A*02:01", 77, "D", "G-ALPHA1", "77", "pocket F, D77S mutant"),
    ("HLA-A*02:01", 80, "T", "G-ALPHA1", "80", "pocket F, T80A mutant"),
    ("HLA-A*02:01", 81, "L", "G-ALPHA1", "81", "pocket F"),
    ("HLA-A*02:01", 84, "Y", "G-ALPHA1", "84", "pocket F floor, Y84A mutant"),
    # --- HLA-A*02:01 alpha-2 domain ---
    ("HLA-A*02:01", 95, "V", "G-ALPHA2", "5", "pocket B floor"),
    ("HLA-A*02:01", 97, "R", "G-ALPHA2", "7", "pocket B/C"),
    ("HLA-A*02:01", 99, "Y", "G-ALPHA2", "9", "pocket B/C floor"),
    ("HLA-A*02:01", 114, "H", "G-ALPHA2", "24", "pocket B"),
    ("HLA-A*02:01", 116, "Y", "G-ALPHA2", "26", "pocket F specificity"),
    ("HLA-A*02:01", 143, "T", "G-ALPHA2", "55", "pocket D/E"),
    ("HLA-A*02:01", 146, "K", "G-ALPHA2", "58", "pocket D, K146 mutant"),
    ("HLA-A*02:01", 147, "W", "G-ALPHA2", "59", "pocket D"),
    ("HLA-A*02:01", 150, "A", "G-ALPHA2", "61A", "helix insertion, pocket E"),
    ("HLA-A*02:01", 152, "V", "G-ALPHA2", "63", "TCR contact"),
    ("HLA-A*02:01", 155, "Q", "G-ALPHA2", "66", "TCR contact"),
    ("HLA-A*02:01", 156, "L", "G-ALPHA2", "67", "TCR contact"),
    ("HLA-A*02:01", 159, "Y", "G-ALPHA2", "70", "pocket C/E"),
    ("HLA-A*02:01", 163, "T", "G-ALPHA2", "73", "pocket, T163A mutant"),
    ("HLA-A*02:01", 167, "W", "G-ALPHA2", "77", "TCR/peptide, W167A mutant"),
    ("HLA-A*02:01", 170, "R", "G-ALPHA2", "80", "TCR contact"),
    ("HLA-A*02:01", 171, "Y", "G-ALPHA2", "81", "TCR contact"),
    # --- H-2-Kb groove residues ---
    ("H-2-Kb", 66, "K", "G-ALPHA1", "66", "pocket A/B, K66A mutant"),
    ("H-2-Kb", 77, "D", "G-ALPHA1", "77", "pocket F, D77S mutant"),
    ("H-2-Kb", 80, "T", "G-ALPHA1", "80", "pocket F"),
    ("H-2-Kb", 84, "Y", "G-ALPHA1", "84", "pocket F floor, Y84A mutant"),
    ("H-2-Kb", 152, "E", "G-ALPHA2", "63", "TCR contact"),
    ("H-2-Kb", 167, "W", "G-ALPHA2", "77", "TCR/peptide contact"),
]


_SEQUENCES = {
    "HLA-A*02:01": HLA_A0201_MATURE,
    "H-2-Kb": H2KB_MATURE,
}


@pytest.mark.parametrize(
    "allele, mature_pos, expected_aa, expected_domain, expected_imgt, desc",
    KNOWN_CLASS_I_MUTANTS,
    ids=[f"{row[0]}_{row[4]}_{row[2]}{row[1]}" for row in KNOWN_CLASS_I_MUTANTS],
)
def test_known_mutant_reference_residue(allele, mature_pos, expected_aa, expected_domain, expected_imgt, desc):
    """Verify that mhcseqs's reference sequence has the correct residue at each
    known mutant position, and that the IMGT mapping is consistent."""
    # Check the IMGT mapping
    domain, imgt_pos = mature_to_imgt_class_i(mature_pos)
    assert domain == expected_domain, f"{desc}: expected domain {expected_domain}, got {domain}"
    assert imgt_pos == expected_imgt, f"{desc}: expected IMGT {expected_imgt}, got {imgt_pos}"

    # Check the reference residue in the actual sequence
    seq = _SEQUENCES[allele]
    actual_aa = seq[mature_pos - 1]  # 0-indexed
    assert actual_aa == expected_aa, f"{allele} position {mature_pos} ({desc}): expected {expected_aa}, got {actual_aa}"


# ---------------------------------------------------------------------------
# Additional IMGT landmark checks
# ---------------------------------------------------------------------------


def test_conserved_cys_positions():
    """IMGT positions 11 and 74 are the conserved disulfide Cys pair."""
    assert CONSERVED_CYS_POSITIONS == (11, 74)
    # In G-ALPHA2, these map to mature 101 and 164
    assert imgt_to_mature("G-ALPHA2", "11") == 101
    assert imgt_to_mature("G-ALPHA2", "74") == 164
    # Both are Cys in HLA-A*02:01
    assert HLA_A0201_MATURE[100] == "C"
    assert HLA_A0201_MATURE[163] == "C"
    # Both are Cys in H-2-Kb
    assert H2KB_MATURE[100] == "C"
    assert H2KB_MATURE[163] == "C"


def test_helix_insertions_defined():
    assert "61A" in HELIX_INSERTIONS
    assert "72A" in HELIX_INSERTIONS
    assert "61B" in HELIX_INSERTIONS


def test_structural_element_general_dot_insertions():
    assert structural_element("51.1") == "HELIX"
    assert structural_element("51.3") == "HELIX"
    assert structural_element("20.1") == "B-STRAND"
    assert structural_element("61A.1") == "HELIX"


# ---------------------------------------------------------------------------
# Reference-anchored Class I IMGT G-DOMAIN alignment (#120)
# ---------------------------------------------------------------------------

_HLA_A01103_89AA_G1 = "SHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQKMEPRAPWIEQEGPEYWDQETRNMKAHSQTDRANLGTLRGYYNQSED"
_HLA_A01103_G2 = "GSHTIQIMYGCDVGPDGRFLRGYRQDAYDGKDYIALNEDLRSWTAADMAAQITKRKWEAVHAAEQRRVYLEGRCVDGLRRYLENGKETLQRTD"

_PTAL_N0101_G1 = "GFHSLRYFYTAWSRPGSGEPRFVAVGYVDDTQFVRFDSDNASPRAEPRAPWMDLVEQQDPQYWDRNTRNARDAAQTYRVGLDNVRGYYNQSEA"
_PTAL_N0101_G2 = "GSHTIQRMYGCDVGPHGRLLRGYDQLAYDGADYIALNEDLRSWTAADLAAQNTRRKWEEAGYAERDRAYLEGECVEWLLKHLENGRETLLRAD"

_TRVU_UB0101_G1 = "GSHSLRYFYTAVSGPELREPRFLSVGYVDEQQFVRFDSASESPREEPRAKWIERVGEEDPEYWERQTGILRRNTQVFRVGLETLRGYFNQSAG"
_TRVU_UB0101_G2 = "GVHTLQTMYGCELTPELTFTRGFDQSAYDGRDYISLDTDTYTWTATAPQAVNTKRKWEADRSIAEGWKAYLEETCVLWLKKYLEMGKDTLGRTD"

_MAFA_F0201_G1 = "SHSLRYFSTAVSRPGRREPRYRYIAVEYVDDTQFLRFDSDAAIPRMEPRAPWVEQEGPQYWERTTGYAKANARTDRVALRKLLLRYNQSEA"
_MAFA_F0201_G2 = "GSHTLQGMNGCDMGPDGRLLRGYHQHAYDGKDYISLNEDPRSWTAADTVARITQRFYEAEEYAEEFRTYLEGECLELLRRYLENGKETLQRA"

_ANPL_UAA01_G1 = "EPHSLRYFYTAVSDPSPGVPQFVTVGSVDGEVFVRYDSETRKMEPRVDWIVANVDQQYWDRETETSRGNEQIFRVNLDTARERYNQSR"
_ANPL_UAA01_G2 = "GSHTWQCMHGCDLEDGSIRGFQQCGYDGKDFIALDKDTLTYTAADAAAQITKRKWEQEGTVAEQWKNYLENTCIEWLRKYVSYGKDVLERRE"

_GAGA_BF1_G1 = "ELHTLRYISTAMTDPGPGQPWYVDVGYVDGELFTHYNSTARRAVPRTEWIAANTDQQYWDRETQIAQGNEQIDRENLDIRQQRHNQTG"
_GAGA_BF1_G2 = "GSHTAQWMYGCDILEDGTIRGYHQMACDGRDFIALAEDMKTFTAAVPEAVPTKRKWEEGGYAERKKQYLEETCVEGLRRYVEYGKAELGRRE"

_ONMY_UBA_G1 = "GLLHIASAVTHSLRYFYTATTGIPDFPEFVDVGVVNGKVISYYDSITKRKVPKQSWMEENFNQQYWNQGTDLLKGTEQTFKANIQVAQTRFNQTG"
_ONMY_UBA_G2 = "GVHIVQVMYGCTWDDDSGVIEGVQQHGYDGEDFLVYDMKTFTWIAPKQQAEITQRKWNNNPAGMAQRKSYITQECVEWLKKYVDFGKNTLMRTV"


def test_align_canonical_hla_a0201_groove():
    rec = decompose_class_i(HLA_A0201_MATURE, allele="HLA-A*02:01")
    aln = align_groove_to_imgt(rec)
    assert isinstance(aln, GrooveAlignment)
    assert aln.alpha1 is not None
    assert aln.alpha2 is not None
    assert not aln.has_indels
    assert not aln.is_truncated
    assert aln.summary() == "canonical"
    assert aln.alpha1.identity == 1.0
    assert aln.alpha2.identity == 1.0
    # mhcseqs groove2 includes mature pos 183 ('D'), which is C-terminal overhang past IMGT 92
    assert aln.alpha2.c_term_overhang == "D"
    assert aln.residue_at(66) == "K"
    assert aln.residue_at(101) == "C"
    assert aln.residue_at(164) == "C"
    assert aln.residue_at_imgt("G-ALPHA2", "11") == "C"
    assert aln.residue_at_imgt("G-ALPHA2", "74") == "C"
    assert aln.residue_at_imgt("G-ALPHA2", "61A") == "A"
    assert len(G_ALPHA1_POSITIONS) == 90


@pytest.mark.parametrize(
    ("seq", "domain"),
    [
        (HLA_A0201_G_ALPHA1, "G-ALPHA1"),
        (HLA_A0201_G_ALPHA2 + "D", "G-ALPHA2"),
        # SusSp-5*02:01 in v2.9.0: exact DP finds an internal del@50 + K ins@51.
        ("GPHSLSYLFTSVSRPGRGEPRFIAVGCVDDTPLVRFDSDAPKLRKEPRAWKIKQEGPEYWDEETRISKDNAQTLRGKLNTLRGYYNQSEA", "G-ALPHA1"),
        # Mafa-I*01:62 in v2.9.0: compensating indels in a 90-aa groove.
        ("GSHSLRYFGTTVSRPGRGEPRFIAVGYVDDTQFVRFDSDAESPRMEPRAPWMEQEGPEYWEEETRIAKARAQTDLGTLRTALRYYNQSEG", "G-ALPHA1"),
        # HLA-C*07:819Q (IPD-IMGT/HLA HLA25172): 93-aa groove with an internal insertion.
        ("GSHTLQRMYGCDLGPDGRLLRGYDQSAYDGKDYIALNEDLRSWTAADTAAQITQRKLEAARAAEQLRAYLEGTCVEWLRRYLEGTCVEWLRRY", "G-ALPHA2"),
    ],
)
def test_align_fast_path_matches_full_dp(seq, domain):
    expected = align_domain_to_imgt(seq, domain, use_fast_path=False)
    first = align_domain_to_imgt(seq, domain, use_fast_path=True)
    assert first == expected
    # Cached score/traceback must return fresh mutable coordinate dicts per call.
    first.imgt_to_aa.clear()
    first.fixed_slot_to_aa.clear()
    assert align_domain_to_imgt(seq, domain, use_fast_path=True) == expected


def test_align_partial_exon2_89aa_distinguishes_truncation_from_deletion():
    aln = map_groove_positions(_HLA_A01103_89AA_G1, _HLA_A01103_G2)
    assert aln.alpha1 is not None
    assert aln.alpha1.n_term_missing == 1
    assert aln.alpha1.c_term_missing == 0
    assert aln.alpha1.canonical_start_mature_pos == 2
    assert aln.alpha1.deletions == ()
    assert aln.alpha1.insertions == ()
    assert aln.is_truncated
    assert not aln.has_indels
    assert aln.residue_at(1) is None
    assert aln.residue_at(2) == "S"
    assert aln.residue_at(66) == "N"  # HLA-A*01 has N66-M67 (vs HLA-A*02 K66-V67)
    assert aln.residue_at(67) == "M"
    assert aln.residue_at(101) == "C"
    assert aln.extract_positions([1, 2, 66, 101]) == "XSNC"


def test_align_ptal_n0101_mdl_insertion():
    aln = map_groove_positions(_PTAL_N0101_G1, _PTAL_N0101_G2)
    assert aln.has_insertions
    assert not aln.has_deletions
    assert len(aln.insertions) == 1
    ins = aln.insertions[0]
    assert ins.domain == "G-ALPHA1"
    assert ins.after_mature_pos == 51
    assert ins.after_imgt_pos == "51"
    assert ins.sequence == "MDL"
    assert ins.length == 3
    assert ins.imgt_codes == ("51.1", "51.2", "51.3")
    assert ins.structural_element == "HELIX"
    # Canonical positions after the insertion still map accurately
    assert aln.residue_at(51) == "W"
    assert aln.residue_at(59) == "Y"
    assert aln.residue_at(60) == "W"
    assert aln.residue_at(84) == "Y"
    assert aln.residue_at(101) == "C"
    assert aln.residue_at(164) == "C"
    assert "MDL" in aln.summary()


def test_align_trvu_ub0101_alpha1_and_alpha2_insertions():
    aln = map_groove_positions(_TRVU_UB0101_G1, _TRVU_UB0101_G2)
    assert aln.alpha1 is not None and aln.alpha2 is not None
    assert sum(i.length for i in aln.alpha1.insertions) == 3
    assert sum(i.length for i in aln.alpha2.insertions) == 1
    assert aln.residue_at(101) == "C"
    assert aln.residue_at(164) == "C"
    assert aln.residue_at(59) == "Y"


def test_align_mafa_f0201_simultaneous_truncation_and_insertion():
    aln = map_groove_positions(_MAFA_F0201_G1, _MAFA_F0201_G2)
    assert aln.alpha1 is not None
    assert aln.alpha1.n_term_missing == 1
    assert sum(i.length for i in aln.alpha1.insertions) == 2
    assert aln.alpha1.deletions == ()
    assert aln.residue_at(1) is None
    assert aln.residue_at(2) == "S"
    assert aln.residue_at(59) == "Y"


def test_align_avian_and_fish_indels_and_overhang():
    for g1, g2 in ((_ANPL_UAA01_G1, _ANPL_UAA01_G2), (_GAGA_BF1_G1, _GAGA_BF1_G2)):
        aln = map_groove_positions(g1, g2)
        assert aln.has_deletions
        assert aln.residue_at(101) == "C"
        assert aln.residue_at(164) == "C"

    onmy = map_groove_positions(_ONMY_UBA_G1, _ONMY_UBA_G2)
    assert onmy.alpha1 is not None and onmy.alpha2 is not None
    assert len(onmy.alpha1.n_term_overhang) >= 6
    assert onmy.alpha2.has_insertions
    assert onmy.residue_at(101) == "C"
    assert onmy.residue_at(164) == "C"


def test_align_groove_to_imgt_accepts_dict_record_and_strings():
    row = {"groove1": HLA_A0201_G_ALPHA1, "groove2": HLA_A0201_G_ALPHA2}
    aln_dict = align_groove_to_imgt(row)
    aln_str = align_groove_to_imgt(HLA_A0201_G_ALPHA1, HLA_A0201_G_ALPHA2)
    assert aln_dict.mature_to_aa == aln_str.mature_to_aa

    empty_dom = align_domain_to_imgt("", "G-ALPHA1")
    assert isinstance(empty_dom, DomainAlignment)
    assert empty_dom.n_term_missing == 90

    with pytest.raises(TypeError):
        align_groove_to_imgt(12345)


# ---------------------------------------------------------------------------
# Multi-clade structural PSSM profile, fixed-index frame, a3m_seq, and residues
# ---------------------------------------------------------------------------


def test_multiclade_profile_loaded_with_loop_hotspots():
    profile = load_class_i_profile()
    assert profile["version"] == "1"
    g1 = profile["domains"]["G-ALPHA1"]
    g2 = profile["domains"]["G-ALPHA2"]
    assert g1["length"] == 90
    assert g2["length"] == 92
    # Rigid strand/helix gap penalties must exceed loop hotspot penalties
    assert g1["gap_open_ins"][50] > g1["gap_open_ins"][25]  # -7.0 > -14.0 (less negative)
    assert g1["gap_open_ins"][53] > g1["gap_open_ins"][65]
    assert g1["gap_open_del"][40] > g1["gap_open_del"][25]
    assert g2["gap_open_ins"][38] > g2["gap_open_ins"][25]
    assert g2["gap_open_ins"][59] > g2["gap_open_ins"][75]


def test_fixed_frame_schema_and_hla_a0201_gap_vs_missing():
    assert len(IMGT_G_ALPHA1_SLOTS) == 101
    assert len(IMGT_G_ALPHA2_SLOTS) == 103
    assert len(IMGT_CLASS_I_GROOVE_SLOTS) == 204

    aln = map_groove_positions(HLA_A0201_G_ALPHA1, HLA_A0201_G_ALPHA2 + "D")
    assert len(aln.fixed_seq) == 204
    assert set(aln.fixed_seq) <= set(FIXED_FRAME_ALPHABET)
    # Canonical HLA-A*02:01 has '-' (structural gap), NOT 'X', in unoccupied insertion slots
    assert aln.extract_imgt_slots([("G-ALPHA1", "54A"), ("G-ALPHA1", "54B"), ("G-ALPHA1", "54C")]) == "---"
    assert aln.extract_imgt_slots([("G-ALPHA1", "19A"), ("G-ALPHA1", "19B"), ("G-ALPHA1", "19C")]) == "---"
    assert aln.extract_imgt_slots([("G-ALPHA2", "40"), ("G-ALPHA2", "41"), ("G-ALPHA2", "61B")]) == "---"
    assert "X" not in aln.fixed_seq
    assert not aln.has_overflow_insertions


def test_fixed_frame_ptal_and_trvu_preserve_backbone_and_order():
    ptal = map_groove_positions(_PTAL_N0101_G1, _PTAL_N0101_G2)
    trvu = map_groove_positions(_TRVU_UB0101_G1, _TRVU_UB0101_G2)
    hla = map_groove_positions(HLA_A0201_G_ALPHA1, HLA_A0201_G_ALPHA2)

    assert len(ptal.fixed_seq) == len(trvu.fixed_seq) == len(hla.fixed_seq) == 204
    # Trvu-UB*01:01 alpha1 inserts VGE right after IMGT 54 -> populates 54A-54C without overflow;
    # alpha2 inserts 'R' right after IMGT 61A -> populates canonical 61B helix-kink slot without overflow.
    assert trvu.extract_imgt_slots([("G-ALPHA1", "54A"), ("G-ALPHA1", "54B"), ("G-ALPHA1", "54C")]) == "VGE"
    assert trvu.alpha1 is not None and not trvu.alpha1.has_overflow_insertions
    assert trvu.alpha2 is not None and not trvu.alpha2.has_overflow_insertions
    assert trvu.extract_imgt_slots([("G-ALPHA2", "61A"), ("G-ALPHA2", "61B"), ("G-ALPHA2", "62")]) == "DRS"
    # Ptal-N*01:01 inserts MDL after W51 (before V52/E53/Q54): stays out of 54A-54C (issue #177
    # monotonic order invariant) and slots cleanly into 51A-51C in both the 204-slot Class I
    # frame and the 201-slot all-species pan-class frame with zero overflow.
    assert ptal.extract_imgt_slots([("G-ALPHA1", "54A"), ("G-ALPHA1", "54B"), ("G-ALPHA1", "54C")]) == "---"
    assert ptal.extract_imgt_slots([("G-ALPHA1", p) for p in ("51A", "51B", "51C", "51D", "51E")]) == "MDL--"
    assert ptal.extract_pan_class_slots([("HALF1", "51A"), ("HALF1", "51B"), ("HALF1", "51C")]) == "MDL"
    assert not ptal.has_overflow_insertions
    assert not ptal.has_pan_class_overflow_insertions
    assert [(ins.after_imgt_pos, ins.sequence) for ins in ptal.alpha1.insertions] == [("51", "MDL")]
    assert ptal.pan_class_insertion_counts[IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF1", "51"))] == 0
    assert hla.extract_imgt_slots([("G-ALPHA1", "54A"), ("G-ALPHA1", "54B"), ("G-ALPHA1", "54C")]) == "---"

    # Downstream canonical indices in fixed_seq stay perfectly homologous across all three species
    idx_y59 = IMGT_CLASS_I_GROOVE_SLOTS.index(("G-ALPHA1", "59"))
    idx_w60 = IMGT_CLASS_I_GROOVE_SLOTS.index(("G-ALPHA1", "60"))
    idx_c101 = IMGT_CLASS_I_GROOVE_SLOTS.index(("G-ALPHA2", "11"))
    idx_c164 = IMGT_CLASS_I_GROOVE_SLOTS.index(("G-ALPHA2", "74"))
    for a in (hla, ptal, trvu):
        assert a.fixed_seq[idx_y59] == "Y"
        assert a.fixed_seq[idx_w60] == "W"
        assert a.fixed_seq[idx_c101] == "C"
        assert a.fixed_seq[idx_c164] == "C"


def test_fixed_frame_separates_gap_from_unknown_on_truncations_and_single_domain():
    # 89-aa partial exon-2: missing pos 1 is 'X', while unoccupied 54A-54C is '-'
    partial = map_groove_positions(_HLA_A01103_89AA_G1, _HLA_A01103_G2)
    assert partial.fixed_seq[0] == "X"
    assert partial.fixed_seq[1] == "S"
    assert partial.extract_imgt_slots([("G-ALPHA1", "1"), ("G-ALPHA1", "2"), ("G-ALPHA1", "54A")]) == "XS-"

    # Alpha1-only fragment: entire unsequenced G-ALPHA2 half is 'X' * 103 in fixed_seq, '-' * 92 in a3m_seq
    a1_only = map_groove_positions(HLA_A0201_G_ALPHA1, "")
    assert len(a1_only.fixed_seq) == 204
    assert a1_only.fixed_seq[101:] == "X" * 103
    assert a1_only.a3m_seq[90:] == "-" * 92

    # Avian internal deletion renders as '-' (structural gap), distinct from C-term truncation 'X'
    anpl = map_groove_positions(_ANPL_UAA01_G1, _ANPL_UAA01_G2)
    assert "-" in anpl.alpha1.fixed_seq
    assert anpl.alpha1.fixed_slot_to_aa["90"] == "X"  # C-term missing pos 90


@pytest.mark.parametrize(
    ("groove1", "groove2"),
    [
        ("", ""),
        ("", HLA_A0201_G_ALPHA2 + "D"),
        (_HLA_A01103_89AA_G1, ""),
        (_GAGA_BF1_G1, _PTAL_N0101_G2),
    ],
)
def test_a3m_gaps_preserve_match_columns_and_query_sequence(groove1, groove2):
    a3m = map_groove_positions(groove1, groove2).a3m_seq
    assert all(ch == "-" or (ch.isascii() and ch.isalpha()) for ch in a3m)
    assert sum(ch == "-" or ch.isupper() for ch in a3m) == len(G_ALPHA1_POSITIONS) + len(G_ALPHA2_POSITIONS)
    assert a3m.replace("-", "").upper() == groove1 + groove2


def test_empty_domain_a3m_preserves_all_missing_columns():
    alignment = align_domain_to_imgt("", "G-ALPHA1")
    assert alignment.a3m_seq == "-" * len(G_ALPHA1_POSITIONS)
    assert alignment.n_term_missing == len(G_ALPHA1_POSITIONS)
    assert alignment.deletions == ()


def test_a3m_seq_and_residues_are_lossless_variable_length():
    # Ptal-N*01:01 alpha1: 93 actual residues, 3 lowercase 'mdl' in a3m_seq
    ptal = map_groove_positions(_PTAL_N0101_G1, _PTAL_N0101_G2)
    assert ptal.alpha1 is not None
    assert len(ptal.alpha1.residues) == 93
    assert all(isinstance(r, AlignedResidue) for r in ptal.alpha1.residues)
    assert "".join(r.aa for r in ptal.alpha1.residues) == _PTAL_N0101_G1
    ins_tokens = [r for r in ptal.alpha1.residues if r.is_insertion]
    assert [(r.aa, r.imgt_pos, r.insertion_rank, r.structural_element) for r in ins_tokens] == [
        ("M", "51.1", 1, "HELIX"),
        ("D", "51.2", 2, "HELIX"),
        ("L", "51.3", 3, "HELIX"),
    ]
    assert "PRAPWmdlVEQQ" in ptal.alpha1.a3m_seq
    # Round-trip recovery from a3m_seq (keep letters, uppercase) == exact query groove
    recovered = "".join(ch.upper() for ch in ptal.alpha1.a3m_seq if ch.isalpha())
    assert recovered == _PTAL_N0101_G1

    # 89-aa partial exon-2: 89 actual residues in alpha1, leading '-' in a3m_seq
    partial = map_groove_positions(_HLA_A01103_89AA_G1, _HLA_A01103_G2)
    assert len(partial.alpha1.residues) == 89
    assert partial.alpha1.a3m_seq.startswith("-SHSMRYF")
    assert "".join(ch.upper() for ch in partial.alpha1.a3m_seq if ch.isalpha()) == _HLA_A01103_89AA_G1

    # Gaga-BF1: 88 actual residues in alpha1, '--' for CD-turn deletion in a3m_seq, '-' for C-term truncation
    gaga = map_groove_positions(_GAGA_BF1_G1, _GAGA_BF1_G2)
    assert len(gaga.alpha1.residues) == 88
    assert "".join(r.aa for r in gaga.alpha1.residues) == _GAGA_BF1_G1
    assert "--" in gaga.alpha1.a3m_seq
    assert gaga.alpha1.a3m_seq.endswith("-")
    assert "".join(ch.upper() for ch in gaga.alpha1.a3m_seq if ch.isalpha()) == _GAGA_BF1_G1


def test_terminal_overhangs_and_observed_x_roundtrip_losslessly():
    # C-terminal overhang (standard 93-aa HLA-A*02:01 G-ALPHA2 groove ending in D)
    seq2 = HLA_A0201_G_ALPHA2 + "D"
    a2 = align_domain_to_imgt(seq2, "G-ALPHA2")
    assert a2.c_term_overhang == "D"
    assert len(a2.residues) == len(seq2)
    assert "".join(r.aa for r in a2.residues) == seq2
    assert a2.residues[-1] == AlignedResidue(
        aa="D",
        domain="G-ALPHA2",
        query_index=92,
        mature_pos=None,
        imgt_pos="92.1",
        is_insertion=True,
        insertion_rank=1,
        structural_element="C-OVERHANG",
    )
    assert a2.a3m_seq == HLA_A0201_G_ALPHA2 + "d"
    assert "".join(ch.upper() for ch in a2.a3m_seq if ch.isalpha()) == seq2

    # N-terminal overhang (rainbow trout Onmy-UBA alpha1)
    a1_onmy = align_domain_to_imgt(_ONMY_UBA_G1, "G-ALPHA1")
    assert len(a1_onmy.n_term_overhang) >= 6
    assert "".join(r.aa for r in a1_onmy.residues) == _ONMY_UBA_G1
    assert "".join(ch.upper() for ch in a1_onmy.a3m_seq if ch.isalpha()) == _ONMY_UBA_G1
    assert a1_onmy.residues[0].imgt_pos == "0.1"
    assert a1_onmy.residues[0].mature_pos is None
    assert a1_onmy.residues[0].structural_element == "N-OVERHANG"
    assert a1_onmy.a3m_seq.startswith(a1_onmy.n_term_overhang.lower())

    # Observed unknown residue 'X' vs terminal truncation '-' must stay distinct in a3m_seq
    obs_x = align_domain_to_imgt("X" + HLA_A0201_G_ALPHA1[1:], "G-ALPHA1")
    trunc = align_domain_to_imgt(HLA_A0201_G_ALPHA1[1:], "G-ALPHA1")
    assert obs_x.a3m_seq != trunc.a3m_seq
    assert obs_x.a3m_seq.startswith("XSHSMRYF")
    assert trunc.a3m_seq.startswith("-SHSMRYF")
    assert "".join(ch.upper() for ch in obs_x.a3m_seq if ch.isalpha()) == "X" + HLA_A0201_G_ALPHA1[1:]
    assert "".join(ch.upper() for ch in trunc.a3m_seq if ch.isalpha()) == HLA_A0201_G_ALPHA1[1:]
    assert "".join(r.aa for r in obs_x.residues) == "X" + HLA_A0201_G_ALPHA1[1:]
    assert "".join(r.aa for r in trunc.residues) == HLA_A0201_G_ALPHA1[1:]


def test_domain_alignment_v29_positional_constructor_preserved():
    # Positional 18-argument constructor from v2.9.0 must bind n_term_missing..identity identically.
    dom = DomainAlignment(
        "G-ALPHA1",
        "SHS",
        "GSHS",
        "GSHS",
        "-SHS",
        {2: "S", 3: "H", 4: "S"},
        {"2": "S", "3": "H", "4": "S"},
        {2: 0, 3: 1, 4: 2},
        {0: 2, 1: 3, 2: 4},
        {0: "2", 1: "3", 2: "4"},
        (),
        (),
        1,
        2,
        "A",
        "D",
        42.5,
        0.95,
    )
    assert dom.n_term_missing == 1
    assert dom.c_term_missing == 2
    assert dom.n_term_overhang == "A"
    assert dom.c_term_overhang == "D"
    assert dom.score == 42.5
    assert dom.identity == 0.95
    assert dom.residues == ()
    assert GrooveAlignment(alpha1=dom).residues == ()


def test_multiclade_profile_verified_clades_and_training_metadata():
    import csv
    from pathlib import Path

    profile = load_class_i_profile()
    src = profile["training_source"]
    assert src["release"] == "v2.61.0"
    assert len(src["sha256"]) == 64
    rep_ids = profile["representative_ids"]
    counts = profile["clade_representatives"]
    assert set(rep_ids) == set(counts)
    for clade, ids in rep_ids.items():
        assert len(ids) == counts[clade]

    from mhcseqs.datafiles import open_text_file

    diverse_csv = Path(__file__).resolve().parent.parent / "mhcseqs" / "diverse_mhc_sequences.csv.gz"
    with open_text_file(diverse_csv, "r", encoding="utf-8") as f:
        acc_to_group = {r["uniprot_accession"].strip(): r["source_group"].strip() for r in csv.DictReader(f)}

    # Reptile clade must contain only curated reptile sequences (no misclassified amphibians/newts)
    for acc in rep_ids["reptile"]:
        assert acc_to_group.get(acc, "").startswith("reptile_"), f"Unexpected non-reptile in reptile clade: {acc}"
    # Shark/ray clade must contain only curated shark_ray sequences (no paddlefish/bony fish)
    for acc in rep_ids["shark_ray"]:
        assert acc_to_group.get(acc) == "shark_ray", f"Unexpected non-shark_ray in shark_ray clade: {acc}"
    # Amphibian clade must contain only curated amphibian sequences
    for acc in rep_ids["amphibian"]:
        assert acc_to_group.get(acc) == "amphibian", f"Unexpected non-amphibian in amphibian clade: {acc}"

    # Explicitly check regression cases from #127: smooth newt A0A6M9U035 and paddlefish E0X5L7
    assert "A0A6M9U035" not in rep_ids["reptile"]
    assert "E0X5L7" not in rep_ids["shark_ray"]


def test_fixed_frame_tracks_overflow_insertions_losslessly():
    # Synthesize a +7 aa insertion after W51 (exceeding the 5-slot 51A-51E budget)
    long_ins_g1 = HLA_A0201_G_ALPHA1[:51] + "MDLVKQR" + HLA_A0201_G_ALPHA1[51:]
    aln = map_groove_positions(long_ins_g1, HLA_A0201_G_ALPHA2)
    assert aln.has_overflow_insertions
    assert aln.has_pan_class_overflow_insertions
    assert len(aln.fixed_seq) == 204
    assert len(aln.alpha1.residues) == 97
    assert "".join(r.aa for r in aln.alpha1.residues) == long_ins_g1
    assert "mdlvKqr".lower() in aln.alpha1.a3m_seq
    assert aln.pan_class_insertion_counts[IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF1", "51E"))] == 2


def test_left_aligned_insertion_slot_filling_and_no_transposition():
    # Issue #177: Mafa-F*02:01 inserts 'RY' after IMGT 20 (P20), NOT after 19.
    # It must NOT teleport 'RY' before P20 into 19A-19C; instead 19A-19C stay '---'
    # in the native frame, and pan-class records 'RY' cleanly as overflow at HALF1:20
    # without bloating the peptide-presenting grid or losing residues.
    mafa = map_groove_positions(_MAFA_F0201_G1, _MAFA_F0201_G2)
    ab_slots = mafa.extract_imgt_slots([("G-ALPHA1", "19A"), ("G-ALPHA1", "19B"), ("G-ALPHA1", "19C")])
    assert ab_slots == "---"
    assert mafa.has_pan_class_overflow_insertions
    idx_20 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF1", "20"))
    assert mafa.pan_class_insertion_counts[idx_20] == 2
    assert len(mafa.alpha1.residues) == 91
    assert "".join(r.aa for r in mafa.alpha1.residues) == _MAFA_F0201_G1

    # Direct 1-aa insertion right after IMGT 54 fills 54A identically for Class I G-ALPHA1 and Class II G-ALPHA.
    c1_ins1 = align_domain_to_imgt(HLA_A0201_G_ALPHA1[:54] + "K" + HLA_A0201_G_ALPHA1[54:], "G-ALPHA1")
    c2_ins1 = align_domain_to_imgt(HLA_DRA0101_G_ALPHA[:50] + "K" + HLA_DRA0101_G_ALPHA[50:], "G-ALPHA")
    assert c1_ins1.pan_class_slot_to_aa["54A"] == "K" and not c1_ins1.has_pan_class_overflow_insertions
    assert c2_ins1.pan_class_slot_to_aa["54A"] == "K" and not c2_ins1.has_pan_class_overflow_insertions


# ---------------------------------------------------------------------------
# Class II (G-ALPHA / G-BETA) and Pan-Class IMGT G-DOMAIN alignment
# ---------------------------------------------------------------------------

_HLA_DRA0101_GROOVE = "IKEEHVIIQAEFYLNPDQSGEFMFDFDGDEIFHVDMAKKETVWRLEEFGRFASFEAQGALANIAVDKANLEIMTKRSNYTPIT"
_HLA_DQA1_0101_GROOVE = "EDIVADHVASCGVNLYQFYGPSGQYTHEFDGDEEFYVDLERKETAWRWPEFSKFGGFDPQGALRNMAVAKHNLNIMIKRYNSTAAT"
_HLA_DPA1_0103_GROOVE = "IKADHVSTYAAFVQTHRPTGEFMFEFDEDEMFYVDLDKKETVWHLEEFGQAFSFEAQGGLANIAILNNNLNTLIQRSNHTQAT"
_HLA_DRB1_0101_GROOVE = "GDTRPRFLWQLKFECHFFNGTERVRLLERCIYNQEESVRFDSDVGEYRAVTELGRPDAEYWNSQKDLLEQRRAAVDTYCRHNYGVGESFTVQR"
_HLA_DQB1_0201_GROOVE = "RDSPEDFVYQFKGMCYFTNGTERVRLVSRSIYNREEIVRFDSDVGEFRAVTLLGLPAAEYWNSQKDILERKRAAVDRVCRHNYQLELRTTLQR"
_HLA_DPB1_0101_GROOVE = "RATPENYVYQGRQECYAFNGTQRFLERYIYNREEYARFDSDVGEFRAVTELGRPAAEYWNSQKDILEEKRAVPDRVCRHNYELDEAVTLQR"


def test_class_ii_profile_loaded_with_verified_clades():
    import csv
    from pathlib import Path

    profile = load_class_ii_profile()
    assert profile["version"] == "1"
    assert profile["training_source"]["release"] == "v2.61.0"
    assert len(profile["training_source"]["sha256"]) == 64
    assert profile["domains"]["G-ALPHA"]["length"] == len(G_ALPHA_POSITIONS) == 82
    assert profile["domains"]["G-BETA"]["length"] == len(G_BETA_POSITIONS) == 89

    from mhcseqs.datafiles import open_text_file

    diverse_csv = Path(__file__).resolve().parent.parent / "mhcseqs" / "diverse_mhc_sequences.csv.gz"
    with open_text_file(diverse_csv, "r", encoding="utf-8") as f:
        acc_to_group = {r["uniprot_accession"].strip(): r["source_group"].strip() for r in csv.DictReader(f)}

    for dom_key in ("G-ALPHA", "G-BETA"):
        rep_ids = profile["representative_ids"][dom_key]
        counts = profile["clade_representatives"][dom_key]
        assert set(rep_ids) == set(counts)
        for acc in rep_ids["reptile"]:
            assert acc_to_group.get(acc, "").startswith("reptile_")
        for acc in rep_ids["shark_ray"]:
            assert acc_to_group.get(acc) == "shark_ray"
        for acc in rep_ids["amphibian"]:
            assert acc_to_group.get(acc) == "amphibian"


def test_class_ii_galpha_and_gbeta_alignments_and_lossless_roundtrip():
    assert len(IMGT_G_ALPHA_SLOTS) == 94
    assert len(IMGT_G_BETA_SLOTS) == 98
    assert len(IMGT_CLASS_II_GROOVE_SLOTS) == 192
    assert len(IMGT_PAN_CLASS_HALF1_SLOTS) == 103
    assert len(IMGT_PAN_CLASS_HALF2_SLOTS) == 98
    assert len(IMGT_PAN_CLASS_GROOVE_SLOTS) == 201
    assert ("HALF1", "92A") not in IMGT_PAN_CLASS_GROOVE_SLOTS
    assert ("HALF2", "40") not in IMGT_PAN_CLASS_GROOVE_SLOTS
    assert ("HALF2", "41") not in IMGT_PAN_CLASS_GROOVE_SLOTS
    assert ("HALF1", "51A") in IMGT_PAN_CLASS_GROOVE_SLOTS
    assert ("HALF1", "51E") in IMGT_PAN_CLASS_GROOVE_SLOTS
    assert ("HALF1", "54C") in IMGT_PAN_CLASS_GROOVE_SLOTS
    assert ("HALF2", "13A") in IMGT_PAN_CLASS_GROOVE_SLOTS
    assert ("HALF2", "13C") in IMGT_PAN_CLASS_GROOVE_SLOTS
    assert ("HALF2", "61C") in IMGT_PAN_CLASS_GROOVE_SLOTS
    assert ("HALF2", "65A") in IMGT_PAN_CLASS_GROOVE_SLOTS

    # Canonical reference strings align with identity == 1.0 and zero indels/overhangs
    ref_a = align_domain_to_imgt(HLA_DRA0101_G_ALPHA, "G-ALPHA")
    ref_b = align_domain_to_imgt(HLA_DRB1_0101_G_BETA, "G-BETA")
    assert ref_a.identity == 1.0 and not ref_a.has_indels and not ref_a.c_term_overhang
    assert ref_b.identity == 1.0 and not ref_b.has_indels and not ref_b.n_term_overhang

    dr = map_class_ii_groove_positions(_HLA_DRA0101_GROOVE, _HLA_DRB1_0101_GROOVE)
    assert dr.resolved_mhc_class == "II"
    assert dr.g_alpha is not None and dr.g_beta is not None
    assert len(dr.fixed_seq) == 192
    assert len(dr.pan_class_fixed_seq) == 201
    assert set(dr.fixed_seq) <= set(FIXED_FRAME_ALPHABET)
    assert set(dr.pan_class_fixed_seq) <= set(FIXED_FRAME_ALPHABET)
    assert "X" not in dr.fixed_seq
    assert "X" not in dr.pan_class_fixed_seq
    # Canonical DRA / DRB1 conserved landmarks
    assert dr.residue_at_imgt("G-ALPHA", "47") == "W"
    assert dr.residue_at_imgt("G-ALPHA", "86") == "N"
    assert dr.residue_at_imgt("G-BETA", "11") == "C"
    assert dr.residue_at_imgt("G-BETA", "59") == "W"
    assert dr.residue_at_imgt("G-BETA", "61A") == "Q"
    assert dr.residue_at_imgt("G-BETA", "61B") == "K"
    assert dr.residue_at_imgt("G-BETA", "74") == "C"
    # Terminal overhangs (T83 on DRA, GDTR on DRB1) round-trip losslessly in residues and a3m_seq
    assert dr.g_alpha.c_term_overhang == "T"
    assert dr.g_beta.n_term_overhang == "GDTR"
    assert "".join(r.aa for r in dr.g_alpha.residues) == _HLA_DRA0101_GROOVE
    assert "".join(r.aa for r in dr.g_beta.residues) == _HLA_DRB1_0101_GROOVE
    assert "".join(c.upper() for c in dr.g_alpha.a3m_seq if c.isalpha()) == _HLA_DRA0101_GROOVE
    assert "".join(c.upper() for c in dr.g_beta.a3m_seq if c.isalpha()) == _HLA_DRB1_0101_GROOVE

    # DQA1*01:01 has canonical A-strand 7A insertion and preserves W47 / N86
    dq = map_class_ii_groove_positions(_HLA_DQA1_0101_GROOVE, _HLA_DQB1_0201_GROOVE)
    assert dq.residue_at_imgt("G-ALPHA", "47") == "W"
    assert dq.residue_at_imgt("G-ALPHA", "86") == "N"
    assert dq.residue_at_imgt("G-BETA", "11") == "C"
    assert dq.residue_at_imgt("G-BETA", "59") == "W"
    assert dq.residue_at_imgt("G-BETA", "74") == "C"
    assert "".join(r.aa for r in dq.g_alpha.residues) == _HLA_DQA1_0101_GROOVE
    assert "".join(r.aa for r in dq.g_beta.residues) == _HLA_DQB1_0201_GROOVE

    # DPB1*01:01 has canonical 2-aa AB-turn deletion while keeping C11, W59, 61A, 61B, C74 locked
    dp = map_class_ii_groove_positions(_HLA_DPA1_0103_GROOVE, _HLA_DPB1_0101_GROOVE)
    assert dp.g_beta is not None
    assert len(dp.g_beta.deletions) == 2
    assert dp.residue_at_imgt("G-ALPHA", "47") == "W"
    assert dp.residue_at_imgt("G-ALPHA", "86") == "N"
    assert dp.residue_at_imgt("G-BETA", "11") == "C"
    assert dp.residue_at_imgt("G-BETA", "59") == "W"
    assert dp.residue_at_imgt("G-BETA", "74") == "C"
    assert "".join(r.aa for r in dp.g_beta.residues) == _HLA_DPB1_0101_GROOVE


def test_pan_class_fixed_frame_homologous_geometry_across_class_i_and_ii():
    c1 = map_groove_positions(HLA_A0201_G_ALPHA1, HLA_A0201_G_ALPHA2 + "D")
    dr = map_class_ii_groove_positions(_HLA_DRA0101_GROOVE, _HLA_DRB1_0101_GROOVE)
    dq = map_class_ii_groove_positions(_HLA_DQA1_0101_GROOVE, _HLA_DQB1_0201_GROOVE)
    dp = map_class_ii_groove_positions(_HLA_DPA1_0103_GROOVE, _HLA_DPB1_0101_GROOVE)

    # All four molecules live in the exact same 201-slot 3D-homologous coordinate system
    for aln in (c1, dr, dq, dp):
        assert len(aln.pan_class_fixed_seq) == 201
        assert len(aln.pseudoseq("binding_groove")) == 87
        assert aln.pan_class_fixed_slots == IMGT_PAN_CLASS_GROOVE_SLOTS
        # Conserved N-glycosylation at HALF1:86, Cys11/W59/Cys74 at HALF2:11/59/74
        assert aln.extract_pan_class_slots([("HALF1", "86"), ("HALF2", "11"), ("HALF2", "59"), ("HALF2", "74")]) == "NCWC"

    # Class-defining structural differences appear cleanly as '-' (structural gap), NEVER 'X':
    # Class II open N-helix wall (HALF1 57-60) is '----' while Class I has 'PEYW'
    assert c1.extract_pan_class_slots([("HALF1", "57"), ("HALF1", "58"), ("HALF1", "59"), ("HALF1", "60")]) == "PEYW"
    assert dr.extract_pan_class_slots([("HALF1", "57"), ("HALF1", "58"), ("HALF1", "59"), ("HALF1", "60")]) == "----"
    # Class II G-BETA 61B occupies the same slot reserved for Class I avian/non-mammal helix-kink insertions
    assert c1.extract_pan_class_slots([("HALF2", "61A"), ("HALF2", "61B")]) == "A-"
    assert dr.extract_pan_class_slots([("HALF2", "61A"), ("HALF2", "61B")]) == "QK"
    # Class II G-BETA shorter C-end (HALF2 89-92) is '----' while Class I has 'LQRT'
    assert c1.extract_pan_class_slots([("HALF2", "89"), ("HALF2", "90"), ("HALF2", "91"), ("HALF2", "92")]) == "LQRT"
    assert dr.extract_pan_class_slots([("HALF2", "89"), ("HALF2", "90"), ("HALF2", "91"), ("HALF2", "92")]) == "----"

    # Single-chain Class II record via align_groove_to_imgt auto-detects mhc_class="II" and marks missing partner as 'X'
    alpha_only = align_groove_to_imgt({"mhc_class": "II", "groove1": _HLA_DRA0101_GROOVE, "groove2": ""})
    assert alpha_only.resolved_mhc_class == "II"
    assert len(alpha_only.fixed_seq) == 192
    assert alpha_only.fixed_seq[94:] == "X" * 98
    assert alpha_only.pan_class_fixed_seq[103:] == "X" * 98
    assert alpha_only.a3m_seq[-89:] == "-" * 89

    beta_only = align_groove_to_imgt({"mhc_class": "II", "groove1": "", "groove2": _HLA_DRB1_0101_GROOVE})
    assert beta_only.resolved_mhc_class == "II"
    assert len(beta_only.fixed_seq) == 192
    assert beta_only.fixed_seq[:94] == "X" * 94
    assert beta_only.pan_class_fixed_seq[:103] == "X" * 103
    assert beta_only.a3m_seq[:82] == "-" * 82


def test_class_ii_cache_matches_uncached_dp():
    for seq, dom in ((_HLA_DRA0101_GROOVE, "G-ALPHA"), (_HLA_DQA1_0101_GROOVE, "G-ALPHA"), (_HLA_DPB1_0101_GROOVE, "G-BETA")):
        expected = align_domain_to_imgt(seq, dom, use_fast_path=False)
        cached = align_domain_to_imgt(seq, dom, use_fast_path=True)
        assert cached == expected
        cached.pan_class_slot_to_aa.clear()
        assert align_domain_to_imgt(seq, dom, use_fast_path=True) == expected


def test_pan_class_pocket_slot_union_and_netmhciipan_exact_pseudosequence():
    """Issue #155: exact 22/34 overlap between NetMHCpan-34 and NetMHCIIpan-34 -> 46-slot union."""
    assert len(IMGT_PAN_CLASS_NETMHCPAN_SLOTS) == 34
    assert len(IMGT_PAN_CLASS_NETMHCIIPAN_SLOTS) == 34
    overlap = set(IMGT_PAN_CLASS_NETMHCPAN_SLOTS) & set(IMGT_PAN_CLASS_NETMHCIIPAN_SLOTS)
    assert len(overlap) == 22
    assert len(IMGT_PAN_CLASS_POCKET_SLOTS) == 46
    assert set(IMGT_PAN_CLASS_POCKET_SLOTS) == set(IMGT_PAN_CLASS_NETMHCPAN_SLOTS) | set(IMGT_PAN_CLASS_NETMHCIIPAN_SLOTS)
    assert all(slot in IMGT_PAN_CLASS_GROOVE_SLOTS for slot in IMGT_PAN_CLASS_POCKET_SLOTS)

    # Exact NetMHCpan-4.1 34-aa pseudosequence for HLA-A*02:01
    c1 = map_groove_positions(HLA_A0201_G_ALPHA1, HLA_A0201_G_ALPHA2)
    assert c1.extract_pan_class_slots(IMGT_PAN_CLASS_NETMHCPAN_SLOTS) == "YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY"

    # Exact NetMHCIIpan-3.0/4.0 34-aa pseudosequence for HLA-DRA*01:01 / HLA-DRB1*01:01
    dr1 = map_class_ii_groove_positions(_HLA_DRA0101_GROOVE, _HLA_DRB1_0101_GROOVE)
    assert dr1.extract_pan_class_slots(IMGT_PAN_CLASS_NETMHCIIPAN_SLOTS) == "QEFFIASGAAVDAIMWLFLECYDLQRATYHVGFT"

    # Both extract cleanly onto the 46-slot pan-class pocket union
    assert len(c1.extract_pan_class_pocket_seq()) == 46
    assert len(dr1.extract_pan_class_pocket_seq()) == 46
    # Closed Class I A-cap (HALF1:59 = Y) vs open Class II P1 end (HALF1:59 = '-')
    idx_59 = IMGT_PAN_CLASS_POCKET_SLOTS.index(("HALF1", "59"))
    assert c1.extract_pan_class_pocket_seq()[idx_59] == "Y"
    assert dr1.extract_pan_class_pocket_seq()[idx_59] == "-"


def test_pan_class_frame_buckets_galpha_54a_and_tracks_insertion_counts():
    """Issue #155: 1-3 aa N-helix hinge fills 54A-54C without overflow; longer insertions record overflow counts at 54C."""
    # Synthesize a 3-aa teleost-style insertion ('WSP') after DRA IMGT 54 (mature 50 'R')
    galpha_54 = HLA_DRA0101_G_ALPHA[:50] + "WSP" + HLA_DRA0101_G_ALPHA[50:]
    aln_a = align_domain_to_imgt(galpha_54, "G-ALPHA")
    assert not aln_a.has_overflow_insertions  # 94-slot G-ALPHA class frame has 54A-54C
    assert not aln_a.has_pan_class_overflow_insertions  # 201-slot all-species grid captures all 3 residues in 54A-54C
    assert (aln_a.pan_class_slot_to_aa["54A"], aln_a.pan_class_slot_to_aa["54B"], aln_a.pan_class_slot_to_aa["54C"]) == ("W", "S", "P")
    assert sum(aln_a.pan_class_insertion_counts) == 0

    # Synthesize a +5 aa insertion after Class I IMGT 54 (3 fill 54A-54C, 2 overflow -> count 2 at 54C)
    long_ins_g1 = HLA_A0201_G_ALPHA1[:54] + "MDLVK" + HLA_A0201_G_ALPHA1[54:]
    aln_c1 = map_groove_positions(long_ins_g1, HLA_A0201_G_ALPHA2 + "D")
    feats = aln_c1.to_pan_class_features()
    assert feats["mhc_class"] == "I"
    assert len(feats["seq"]) == 201
    assert len(feats["groove_surface_seq"]) == 100
    assert len(feats["binding_groove_seq"]) == 87
    assert len(feats["groove_core_seq"]) == 72
    assert len(feats["pocket_seq"]) == 46
    assert len(feats["insertion_counts"]) == 201
    assert aln_c1.has_pan_class_overflow_insertions
    idx_54c_full = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF1", "54C"))
    assert feats["insertion_counts"][idx_54c_full] == 2
    assert sum(feats["insertion_counts"]) == 2
    assert feats["c_term_overhang_half2"] == "D"


def test_pan_class_monotonic_subsequence_galpha_40_41_regression():
    """Issue #177: zero residue transposition, no G-ALPHA 40/41 double-counting, and no dead 92A column."""

    def _is_subseq(sub: str, full: str) -> bool:
        it = iter(full)
        return all(ch in it for ch in sub)

    # 1. Chicken BF2*21:01 (89-aa alpha1): hinge insertion snaps to canonical 54A without overflow,
    # monotonic residue order is preserved, and dead HALF1:92A is absent from the pan-class schema.
    bf2_g1 = "ELHTLRYIRTAMTDPGPGLPWFVDVGYVDGELFMHYNSTARRAVPRTEWIAANTDQQYWDRETQIVQGSEQINRENLDILRRRYNQTG"
    bf2_g2 = "GSHTVQWMSGCDILEDGTIRGYHQAAYDGRDFVAFDKGTMTLTAAVPEAVPTKRKWEEGGYAEGLKQYLEETCVEWLRRYVEYGKAELGRRE"
    bf2 = map_groove_positions(bf2_g1, bf2_g2)
    assert bf2.alpha1 is not None and bf2.alpha2 is not None
    assert _is_subseq(bf2.alpha1.fixed_seq.replace("-", "").replace("X", ""), bf2_g1)
    assert _is_subseq(bf2.alpha1.pan_class_fixed_seq.replace("-", "").replace("X", ""), bf2_g1)
    assert _is_subseq(bf2.alpha2.pan_class_fixed_seq.replace("-", "").replace("X", ""), bf2_g2)
    assert bf2.alpha1.pan_class_slot_to_aa["90"] == "X"
    assert "92A" not in bf2.alpha1.pan_class_slot_to_aa
    assert bf2.alpha1.fixed_slot_to_aa["54A"] == "N"
    assert not bf2.alpha1.has_overflow_insertions

    # 2. G-ALPHA 39.1 insertion populates pan-class slot 40 with ZERO double-counted overflow
    a0 = align_domain_to_imgt(HLA_DRA0101_G_ALPHA, "G-ALPHA")
    idx39 = [r.query_index for r in a0.residues if r.imgt_pos == "39"][0]
    galpha_ins39 = HLA_DRA0101_G_ALPHA[: idx39 + 1] + "Q" + HLA_DRA0101_G_ALPHA[idx39 + 1 :]
    a39 = align_domain_to_imgt(galpha_ins39, "G-ALPHA")
    assert _is_subseq(a39.pan_class_fixed_seq.replace("-", "").replace("X", ""), galpha_ins39)
    if any(ins.after_imgt_pos == "39" for ins in a39.insertions):
        assert a39.pan_class_slot_to_aa["40"] == "Q"
        assert not a39.has_pan_class_overflow_insertions
        assert sum(a39.pan_class_insertion_counts) == 0

    # 3. Direct unit check on _build_pan_class_frame for G-ALPHA 39.1 -> slot 40 without overflow
    # and off-boundary G-ALPHA1 55.1 -> insertion_counts['55'] without jumping ahead of 55
    from mhcseqs.imgt import GrooveInsertion, _build_fixed_frame, _build_pan_class_frame

    ins39 = (
        GrooveInsertion(
            domain="G-ALPHA",
            after_mature_pos=35,
            after_imgt_pos="39",
            sequence="Q",
            query_start=35,
            imgt_codes=("39.1",),
            structural_element="CD-TURN",
        ),
    )
    _, _, fixed_map, fixed_ov = _build_fixed_frame("G-ALPHA", a0.imgt_to_aa, ins39)
    _, _, pan_map, pan_ov, pan_counts = _build_pan_class_frame("G-ALPHA", fixed_map, a0.imgt_to_aa, ins39)
    assert fixed_map["40"] == "Q" and not fixed_ov
    assert pan_map["40"] == "Q" and not pan_ov and sum(pan_counts) == 0

    a1_ref = align_domain_to_imgt(HLA_A0201_G_ALPHA1, "G-ALPHA1")
    ins55 = (
        GrooveInsertion(
            domain="G-ALPHA1",
            after_mature_pos=55,
            after_imgt_pos="55",
            sequence="T",
            query_start=55,
            imgt_codes=("55.1",),
            structural_element="HELIX",
        ),
    )
    _, _, f1_map, f1_ov = _build_fixed_frame("G-ALPHA1", a1_ref.imgt_to_aa, ins55)
    _, _, p1_map, p1_ov, p1_counts = _build_pan_class_frame("G-ALPHA1", f1_map, a1_ref.imgt_to_aa, ins55)
    assert f1_map["54A"] == "-" and len(f1_ov) == 1
    assert p1_map["54A"] == "-" and len(p1_ov) == 1
    idx_55 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF1", "55"))
    assert p1_counts[idx_55] == 1

    # 4. Monotonic subsequence check across Ptal-N, Trvu-UB, Mafa-F, and human Class II
    for g1, g2, cls in [
        (_PTAL_N0101_G1, _PTAL_N0101_G2, "I"),
        (_TRVU_UB0101_G1, _TRVU_UB0101_G2, "I"),
        (_MAFA_F0201_G1, _MAFA_F0201_G2, "I"),
        (_HLA_DQA1_0101_GROOVE, _HLA_DQB1_0201_GROOVE, "II"),
        (_HLA_DPA1_0103_GROOVE, _HLA_DPB1_0101_GROOVE, "II"),
    ]:
        aln = align_groove_to_imgt(g1, g2, mhc_class=cls)
        assert _is_subseq(aln.alpha1.fixed_seq.replace("-", "").replace("X", ""), g1)
        assert _is_subseq(aln.alpha1.pan_class_fixed_seq.replace("-", "").replace("X", ""), g1)
        assert _is_subseq(aln.alpha2.fixed_seq.replace("-", "").replace("X", ""), g2)
        assert _is_subseq(aln.alpha2.pan_class_fixed_seq.replace("-", "").replace("X", ""), g2)


def test_imgt_issue_193_dmb_cys_anchoring_and_hotspot_alignment():
    """Issue #193: vertebrate DMB Cys11/Cys74 anchoring and canonical non-mammal hotspot snapping."""
    # Human HLA-DMB*01:01 (PDB 1HDM / 4FQX) and horse EquusCaballus-DMB*01:01
    hla_dmb = "GGFVAHVESTCLLDDAGTPKDFTYCISFNKDLLTCWDPEENKMAPCEFGVLNSLANVLSQHLNQKDTLMQRLRNGLQNCATHTQPFWGSLTNR"
    equus_dmb = "GFVAHVESTCLLDDDGTPKDFTYCVSFNKDLLTCWDPEQALMVPREFGVLYPLAKSLSAYLNQYENLLQRLSTGLQDCANHTQPFWGSLTNR"
    for seq in (hla_dmb, equus_dmb):
        aln = align_domain_to_imgt(seq, "G-BETA")
        assert aln.imgt_to_aa.get("11") == "C"
        assert aln.imgt_to_aa.get("74") == "C"
        assert aln.imgt_to_aa.get("88") == "R"
        # DMB's canonical 5-aa CD-turn insertion lands cleanly at IMGT 39 (CD-turn)
        assert any(ins.after_imgt_pos == "39" and ins.length == 5 for ins in aln.insertions)

    # Sturgeon AcipenserSinensis-UBA (E0X5M8) G-ALPHA2: +1 kink snaps cleanly to 61B without overflow
    sturgeon_g2 = "GVHTFQVMYGCELDEDETKRGHYQFGFDGKDFISFHKDTQTWTAPVMQAVITKNKWDADRAYNQQKKAYLEETCIEWLQKYVQYGRETLERRV"
    aln_st = align_domain_to_imgt(sturgeon_g2, "G-ALPHA2")
    assert aln_st.imgt_to_aa.get("11") == "C"
    assert aln_st.imgt_to_aa.get("74") == "C"
    assert aln_st.fixed_slot_to_aa["61B"] == "R"
    assert not aln_st.has_overflow_insertions

    # Songbird CarduelisCarduelis-F (A0A126AC28) G-ALPHA2: clean 61B kink with zero 44/53/58/62 jitter
    bird_g2 = "GLHTLLWVYGCDLLSDGSIHGSSRLGYDGWDHLSFDPKSGKFVPANSSAETNGKHWEQEGIEVERWANYLKHLCPESLRKYVG"
    aln_bird = align_domain_to_imgt(bird_g2, "G-ALPHA2")
    assert aln_bird.imgt_to_aa.get("11") == "C"
    assert aln_bird.imgt_to_aa.get("74") == "C"
    assert [(ins.after_imgt_pos, ins.sequence) for ins in aln_bird.insertions] == [("61A", "G")]
    assert aln_bird.pan_class_slot_to_aa["61B"] == "G"
    assert not any(d.imgt_pos == "58" for d in aln_bird.deletions)


def test_align_groove_mhc_class_auto_separates_class_i_and_ii():
    """Issue #269: mhc_class='auto' selects Class I vs Class II purely from IMGT profile alignment scores."""
    from mhcseqs.imgt_c_domain import (
        HLA_A0201_C_ALPHA3,
        HLA_DRA0101_C_ALPHA2,
        HLA_DRB1_0101_C_BETA2,
        HUMAN_B2M_C_DOMAIN,
        align_ectodomain_to_imgt,
    )

    # Full grooves (Class I and Class II)
    auto_c1 = align_groove_to_imgt(HLA_A0201_G_ALPHA1, HLA_A0201_G_ALPHA2, mhc_class="auto")
    explicit_c1 = align_groove_to_imgt(HLA_A0201_G_ALPHA1, HLA_A0201_G_ALPHA2, mhc_class="I")
    assert auto_c1.mhc_class == "I"
    assert auto_c1.pan_class_fixed_seq == explicit_c1.pan_class_fixed_seq

    auto_c2 = map_groove_positions(_HLA_DRA0101_GROOVE, _HLA_DRB1_0101_GROOVE, mhc_class="AUTO")
    explicit_c2 = map_groove_positions(_HLA_DRA0101_GROOVE, _HLA_DRB1_0101_GROOVE, mhc_class="II")
    assert auto_c2.mhc_class == "II"
    assert auto_c2.pan_class_fixed_seq == explicit_c2.pan_class_fixed_seq

    # Single-domain groove queries also separate cleanly without length heuristics
    assert align_groove_to_imgt(HLA_A0201_G_ALPHA1, "", mhc_class="auto").mhc_class == "I"
    assert align_groove_to_imgt("", HLA_A0201_G_ALPHA2, mhc_class="auto").mhc_class == "I"
    assert align_groove_to_imgt(_HLA_DRA0101_GROOVE, "", mhc_class="auto").mhc_class == "II"
    assert align_groove_to_imgt("", _HLA_DRB1_0101_GROOVE, mhc_class="auto").mhc_class == "II"

    # align_ectodomain_to_imgt(..., mhc_class="auto") infers class from groove and aligns stalks accordingly
    ecto_c1 = align_ectodomain_to_imgt(
        HLA_A0201_G_ALPHA1,
        HLA_A0201_G_ALPHA2,
        HLA_A0201_C_ALPHA3,
        HUMAN_B2M_C_DOMAIN,
        mhc_class="auto",
    )
    assert ecto_c1.mhc_class == "I" and len(ecto_c1.pan_class_fixed_seq) == 401
    ecto_c2 = align_ectodomain_to_imgt(
        _HLA_DRA0101_GROOVE,
        _HLA_DRB1_0101_GROOVE,
        HLA_DRA0101_C_ALPHA2,
        HLA_DRB1_0101_C_BETA2,
        mhc_class="auto",
    )
    assert ecto_c2.mhc_class == "II" and len(ecto_c2.pan_class_fixed_seq) == 401


def test_pan_class_groove_and_binding_groove_superset_invariants():
    """Verify the 3x5 groove region x scope matrix (>= 10 aa separation, exact pan union) and biological supersets."""
    from mhcseqs.pseudosequences import (
        GROOVE_REGION_MIN_SEPARATION,
        GROOVE_REGIONS,
        SCOPES,
        PseudoseqBaseline,
        PseudoseqPosition,
        Region,
        Scope,
        get_pseudoseq,
        list_pseudoseqs,
    )

    assert len(get_pseudoseq(Region.POCKET)) == 46
    assert len(get_pseudoseq(Region.GROOVE_CORE)) == 72
    assert len(get_pseudoseq(Region.BINDING_GROOVE)) == 87
    assert len(get_pseudoseq(Region.GROOVE_SURFACE)) == 100
    assert len(get_pseudoseq(Region.GROOVE)) == 201

    assert len(get_pseudoseq(Region.POCKET, scope=Scope.CLASS_I)) == 34
    assert len(get_pseudoseq(Region.GROOVE_CORE, scope=Scope.CLASS_I)) == 69
    assert len(get_pseudoseq(Region.BINDING_GROOVE, scope=Scope.CLASS_I)) == 84
    assert len(get_pseudoseq(Region.GROOVE_SURFACE, scope=Scope.CLASS_I)) == 97
    assert len(get_pseudoseq(Region.GROOVE, scope=Scope.CLASS_I)) == 196

    assert len(get_pseudoseq(Region.POCKET, scope=Scope.CLASS_II)) == 34
    assert len(get_pseudoseq(Region.GROOVE_CORE, scope=Scope.CLASS_II)) == 65
    assert len(get_pseudoseq(Region.BINDING_GROOVE, scope=Scope.CLASS_II)) == 77
    assert len(get_pseudoseq(Region.GROOVE_SURFACE, scope=Scope.CLASS_II)) == 90
    assert len(get_pseudoseq(Region.GROOVE, scope=Scope.CLASS_II)) == 185

    assert len(get_pseudoseq(PseudoseqBaseline.NETMHCPAN)) == 34
    assert len(get_pseudoseq(PseudoseqBaseline.NETMHCIIPAN)) == 34
    assert len(get_pseudoseq(PseudoseqBaseline.MHCFLURRY_37_GROOVE)) == 36
    assert len(get_pseudoseq(PseudoseqBaseline.MHCFLURRY_39)) == 39

    # Every scope is strictly nested with >= 10 aa separation and exact pan_class == class_i | class_ii
    for scope in SCOPES:
        region_specs = [get_pseudoseq(r, scope=scope) for r in GROOVE_REGIONS]
        for prev, curr in zip(region_specs, region_specs[1:]):
            assert len(curr) - len(prev) >= GROOVE_REGION_MIN_SEPARATION >= 10
            assert set(prev.pan_indices) < set(curr.pan_indices)
    for region in GROOVE_REGIONS:
        pan_idx = set(get_pseudoseq(region, scope=Scope.PAN_CLASS).pan_indices)
        c1_idx = set(get_pseudoseq(region, scope=Scope.CLASS_I).pan_indices)
        c2_idx = set(get_pseudoseq(region, scope=Scope.CLASS_II).pan_indices)
        assert pan_idx == (c1_idx | c2_idx)

    # Every Class I / Class II tier omits opposite-class structural gaps
    assert all(d in ("G-ALPHA1", "G-ALPHA2") and p not in ("1.2", "1.1", "7A", "7B", "7C") for d, p in get_pseudoseq("class_i:groove").slots)
    assert all(
        d in ("G-ALPHA", "G-BETA")
        and not (d == "G-ALPHA" and p in ("40", "41", "51A", "51B", "51C", "51D", "51E", "57", "58", "59", "60"))
        and not (d == "G-BETA" and p in ("65A", "89", "90", "91", "92"))
        for d, p in get_pseudoseq("class_ii:groove").slots
    )

    # Position metadata aligns 1:1 with IMGT_PAN_CLASS_GROOVE_SLOTS
    full = get_pseudoseq("groove")
    assert len(full.positions) == 201
    for idx, (pos, slot) in enumerate(zip(full.positions, IMGT_PAN_CLASS_GROOVE_SLOTS)):
        assert isinstance(pos, PseudoseqPosition)
        assert pos.index == idx and pos.pan_index == idx
        assert (pos.domain, pos.imgt_pos) == slot
    assert sum(1 for s in full.positions if "groove_core" in s.tags) == 72
    assert sum(1 for s in full.positions if "binding_groove" in s.tags) == 87
    assert sum(1 for s in full.positions if "groove_surface" in s.tags) == 100
    assert sum(1 for s in full.positions if "mhcflurry_39" in s.tags) == 39
    assert sum(1 for s in full.positions if "mhcflurry_37_groove" in s.tags) == 36
    assert sum(1 for s in full.positions if "netmhciipan" in s.tags) == 34
    assert len(list_pseudoseqs()) == 19

    # Exact Class I extractions across pan_class, class_i, and baselines
    a02 = map_groove_positions(HLA_A0201_G_ALPHA1, HLA_A0201_G_ALPHA2)
    assert get_pseudoseq("mhcflurry_39").slice_groove(a02.pan_class_fixed_seq) == a02.pseudoseq("mhcflurry_39")
    assert get_pseudoseq("binding_groove").slice_groove(a02.pan_class_fixed_seq) == a02.pseudoseq("binding_groove")
    assert len(a02.pseudoseq("pocket")) == 46
    assert len(a02.pseudoseq("groove_core")) == 72
    assert len(a02.pseudoseq("binding_groove")) == 87
    assert len(a02.pseudoseq("groove_surface")) == 100
    assert len(a02.pseudoseq("pocket", scope="class_i")) == 34
    assert len(a02.pseudoseq("groove_core", scope="class_i")) == 69
    assert len(a02.pseudoseq("binding_groove", scope="class_i")) == 84
    assert len(a02.pseudoseq("groove_surface", scope="class_i")) == 97
    assert len(a02.pseudoseq("groove", scope="class_i")) == 196
    assert len(a02.pseudoseq("mhcflurry_39")) == 39
    assert len(a02.pseudoseq("mhcflurry_37_groove")) == 36
    assert a02.pseudoseq("netmhcpan") == "YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY"
    assert a02.pseudoseq("class_i:pocket") == a02.pseudoseq("netmhcpan")

    # C*03:03 vs C*03:04 disambiguation at HALF2:1 (mature 91)
    c0303 = map_groove_positions(
        "GSHSMRYFYTAVSRPGRGEPHFIAVGYVDDTQFVRFDSDAASPRGEPRAPWVEQEGPEYWDRETQKYKRQAQTDRVSLRNLRGYYNQSEA",
        "RSHIIQRMYGCDVGPDGRLLRGYDQYAYDGKDYIALNEDLRSWTAADTAAQITQRKWEAAREAEQLRAYLEGLCVEWLRRYLKNGKETLQRAE",
    )
    c0304 = map_groove_positions(
        "GSHSMRYFYTAVSRPGRGEPHFIAVGYVDDTQFVRFDSDAASPRGEPRAPWVEQEGPEYWDRETQKYKRQAQTDRVSLRNLRGYYNQSEA",
        "GSHIIQRMYGCDVGPDGRLLRGYDQYAYDGKDYIALNEDLRSWTAADTAAQITQRKWEAAREAEQLRAYLEGLCVEWLRRYLKNGKETLQRAE",
    )
    assert c0303.pseudoseq("netmhcpan") == c0304.pseudoseq("netmhcpan")
    assert c0303.residue_at_imgt("HALF2", "1") == "R"
    assert c0304.residue_at_imgt("HALF2", "1") == "G"
    assert c0303.pseudoseq("mhcflurry_39") != c0304.pseudoseq("mhcflurry_39")
    assert c0303.pseudoseq("groove_core") != c0304.pseudoseq("groove_core")
    assert c0303.pseudoseq("class_i:groove_core") != c0304.pseudoseq("class_i:groove_core")
    assert c0303.pseudoseq("binding_groove") != c0304.pseudoseq("binding_groove")

    # Exact Class II P9/P1/flanking/co-varying residues across DRB1/DRB3/DRB4/DRB5/DQB1/DPB1
    check_slots = [
        ("HALF2", "33"),
        ("HALF2", "34"),
        ("HALF2", "55"),
        ("HALF2", "56"),
        ("HALF2", "57"),
        ("HALF2", "58"),
        ("HALF2", "77"),
        ("HALF2", "82"),
    ]
    gc_spec = get_pseudoseq("groove_core")
    bg_spec = get_pseudoseq("binding_groove")
    c2_gc_spec = get_pseudoseq("class_ii:groove_core")
    gc_pos = [gc_spec.slots.index(s) for s in check_slots]
    bg_pos = [bg_spec.slots.index(s) for s in check_slots]
    c2_gc_pos = [c2_gc_spec.slots.index(("G-BETA", p)) for _, p in check_slots]
    class_ii_beta_cases = [
        (_HLA_DRB1_0101_GROOVE, "SVDAEYNE"),
        ("GDTRPRFLEQVKHECHFFNGTERVRFLDRYFYHQEEYVRFDSDVGEYRAVTELGRPDAEYWNSQKDLLEQKRAAVDTYCRHNYGVGESFTVQR", "YVDAEYNE"),  # DRB1*04:01
        ("GDTRPRFLEQVKHECHFFNGTERVRFLDRYFYHQEEYVRFDSDVGEYRAVTELGRPSAEYWNSQKDLLEQRRAAVDTYCRHNYGVGESFTVQR", "YVSAEYNE"),  # DRB1*04:05
        ("GDTQPRFLWQGKYKCHFFNGTERVQFLERLFYNQEEFVRFDSDVGEYRAVTELGRPVAESWNSQKDILEDRRGQVDTVCRHNYGVGESFTVQR", "FVVAESNE"),  # DRB1*07:01
        ("GDTQPRFLKQDKFECHFFNGTERVRYLHRGIYNQEENVRFDSDVGEYRAVTELGRPVAESWNSQKDFLERRRAEVDTVCRHNYGVGESFTVQR", "NVVAESNE"),  # DRB1*09:01
        ("GDTRPRFLEYSTSECHFFNGTERVRFLDRYFYNQEEYVRFDSDVGEFRAVTELGRPDEEYWNSQKDFLEDRRAAVDTYCRHNYGVGESFTVQR", "YVDEEYNE"),  # DRB1*11:01
        ("GDTRPRFLELRKSECHFFNGTERVRYLDRYFHNQEEFLRFDSDVGEYRAVTELGRPVAESWNSQKDLLEQKRGRVDNYCRHNYGVGESFTVQR", "FLVAESNE"),  # DRB3*01:01
        ("GDTQPRFLEQAKCECHFLNGTERVWNLIRYIYNQEEYARYNSDLGEYQAVTELGRPDAEYWNSQKDLLERRRAEVDTYCRYNYGVVESFTVQR", "YADAEYNE"),  # DRB4*01:01
        ("RDSPEDFVYQFKGMCYFTNGTERVRLVTRYIYNREEYARFDSDVGVYRAVTPLGPPAAEYWNSQKEVLERTRAELDTVCRHNYQLELRTTLQR", "YAAAEYNL"),  # DQB1*03:02
    ]
    for beta_seq, expected in class_ii_beta_cases:
        aln = map_class_ii_groove_positions(_HLA_DRA0101_GROOVE, beta_seq)
        assert aln.extract_pan_class_slots(check_slots) == expected
        gc_seq = aln.pseudoseq("groove_core")
        bg_seq = aln.pseudoseq("binding_groove")
        c2_gc_seq = aln.pseudoseq("class_ii:groove_core")
        assert len(aln.pseudoseq("class_ii:pocket")) == 34
        assert aln.pseudoseq("class_ii:pocket") == aln.pseudoseq("netmhciipan")
        assert len(c2_gc_seq) == 65
        assert len(aln.pseudoseq("class_ii:binding_groove")) == 77
        assert len(aln.pseudoseq("class_ii:groove_surface")) == 90
        assert len(aln.pseudoseq("class_ii:groove")) == 185
        assert "".join(gc_seq[i] for i in gc_pos) == expected
        assert "".join(bg_seq[i] for i in bg_pos) == expected
        assert "".join(c2_gc_seq[i] for i in c2_gc_pos) == expected


def test_peptide_presenting_weird_species_indels_and_clean_vertebrate_alignments():
    """All major vertebrate & MS-hitlist indels fit directly in groove_core..groove with zero overflow."""
    # 1. Bats: Ptal-N*01:01 (PDB 6J2D, +3 MDL) and MyotisLucifugus-B*67:01 (PDB 8HSM, +5 MQQPW)
    #    fit 100% into HALF1:51A-51E with zero overflow in both class-specific and pan-class frames,
    #    and are captured starting at groove_core.
    ptal = map_groove_positions(
        "GSHSLRYFYTSVSRPGRGDPRFIAVGYVDDTQFVRFDSDAASPRAEPRAPWMDLVEQQDPQYWDRETQISKGNAQTYRVGLRNLRGYYNQSEA",
        "GSHTLQRMYGCDVGPDGRLLRGYHQYAYDGADYIALNEDLRSWTAADTAAQITQRKWEAAGVAEQLRAYLEGLCVEWLRRYLENGKETLQRAD",
    )
    assert not ptal.has_overflow_insertions and not ptal.has_pan_class_overflow_insertions
    assert ptal.extract_pan_class_slots([("HALF1", p) for p in ("51", "51A", "51B", "51C", "51D", "51E", "52")]) == "WMDL--V"
    assert "MDL--" in ptal.pseudoseq("groove_core")

    myotis = map_groove_positions(
        "GPHSLRYFYTSVSRPGRGEPRFLAVGYVDDTQFVRFDSDAPNPKAEPRAPWMQQPWVEQEDPEYFHRSTRIFKGAAQIDRGNLQTLRGYYNQSED",
        "GSHTIQRMFGCDLGPDGRLLRGYNQYAYDGADYIALNEDLTSWTAADMAAQITKRKWEAAGDAEHYRSYLEGLCVKWLQIYLDKGKETLQRAD",
    )
    assert not myotis.has_overflow_insertions and not myotis.has_pan_class_overflow_insertions
    assert [(ins.after_imgt_pos, ins.sequence) for ins in myotis.alpha1.insertions] == [("51", "MQQPW")]
    assert myotis.extract_pan_class_slots([("HALF1", "51A"), ("HALF1", "51B"), ("HALF1", "51C"), ("HALF1", "51D"), ("HALF1", "51E")]) == "MQQPW"
    assert "MQQPW" in myotis.pseudoseq("groove_core")
    assert "MQQPW" in myotis.pseudoseq("class_i:groove_core")
    assert "mqqpw" in myotis.alpha1.a3m_seq

    # 2. Dog DLA-88*508:01 (PDB 5F1I): L155 fits directly into HALF2:65A with zero overflow in all frames!
    dla = map_groove_positions(
        "SHSLRYFYTSVSRPGRGDPRFIAVGYVDDTQFVRFDSDAATGRTEPRAPWVEQEGPEYWDGETRKVKETAQVYRVDLDTLRGYYNQSEA",
        "GSHTIQTMYGCDLGPGGRLLRGYRQDAYDGADYIALNEDLRSWTAADTAAQITRRKWEAAGVAELQWRNYLETTCVEWLQRYLEMGKETLLRA",
    )
    assert not dla.has_overflow_insertions and not dla.has_pan_class_overflow_insertions
    assert dla.extract_pan_class_slots([("HALF2", "65"), ("HALF2", "65A"), ("HALF2", "66")]) == "ELQ"
    assert dla.pseudoseq("groove_core") != dla.pseudoseq("groove_core").replace("L", "X")

    # 3. Tasmanian devil Saha-UA*35:01 (+3 VKD at 54A-54C + 61B=R) and frog Xela-UAA (54A=K + 61B-61C=EV)
    saha = map_groove_positions(
        "GSHSLRYFDTAVSRPGLGEPRFLSVGYVDDQQFVRFDSDSASQSEEPRAPWMEKVKDVDPGYWEQETQIIKETAQISRVDLQTLRGYYNQSEG",
        "GAHTFQRMYGCEVSPELSFQRGFLQFAYDGQDYIALDTETLTWAAAQNEAVNTKRKWEAERSYAERDKAYLEETCVLWVQKYLEMGKESLQRAD",
    )
    assert not saha.has_overflow_insertions and not saha.has_pan_class_overflow_insertions
    assert saha.extract_pan_class_slots([("HALF1", "54A"), ("HALF1", "54B"), ("HALF1", "54C"), ("HALF2", "61B")]) == "VKDR"
    assert "VKD" in saha.pseudoseq("groove_core")

    xela = map_groove_positions(
        "SLRYYYTGVSDRTFGLPECSIVGYVDEAQIVRYSSDNQKFEPASQWMKQKEGPEYWERETQNAKGVEAWFKHNVKVAMDRFNQSS",
        "GTHMVQYMYGCELGDDGSIRGYEQYGYDGREFFALDTEGWVYVPTEREAQLTTQKWNSPEVNVPERYKNYLQNICIEGLKRYLSYGQAELEKRV",
    )
    assert not xela.has_overflow_insertions and not xela.has_pan_class_overflow_insertions
    assert xela.extract_pan_class_slots([("HALF1", "54A"), ("HALF2", "61B"), ("HALF2", "61C")]) == "KEV"
    assert "EV" in xela.pseudoseq("groove_core")

    # 4. Chicken Gaga-BLA (PDB 6KVM): GPDK sits cleanly in HALF1:16-19 with zero deletions/overflow!
    gaga_bla = align_domain_to_imgt(
        "VLKPHVLLQAEFYQRSEGPDKAWAQFGFHFDADELFHVELDAAQTVWRLPEFGRFASFEAQGALQNMAVGKQNLEVMISNSNRSQQD",
        "G-ALPHA",
    )
    assert not gaga_bla.deletions and not gaga_bla.has_overflow_insertions and not gaga_bla.has_pan_class_overflow_insertions
    assert [(ins.after_imgt_pos, ins.sequence) for ins in gaga_bla.insertions] == [("15", "GPDK")]
    assert "".join(gaga_bla.pan_class_slot_to_aa[p] for p in ("16", "17", "18", "19")) == "GPDK"

    # 5. Teleost Class II alpha (gibel carp DDA + tongue sole DAA): conserved 2-3 aa insertion lands
    #    cleanly in 54A-54C without breaking the alpha1 helix at 62-63!
    cagi_dda = align_domain_to_imgt(
        "QLEHNDFSITGCSGTDKESMIGSDGEEVWHADFNQETGVLTLPDFADPMSFPGFYEASVADQEVCKQNLAVLIKVYKSPPEE",
        "G-ALPHA",
    )
    assert not cagi_dda.has_overflow_insertions and not cagi_dda.has_pan_class_overflow_insertions
    assert [(ins.after_imgt_pos, ins.sequence) for ins in cagi_dda.insertions] == [("54", "PM")]
    assert (cagi_dda.pan_class_slot_to_aa["54A"], cagi_dda.pan_class_slot_to_aa["54B"], cagi_dda.pan_class_slot_to_aa["54C"]) == ("P", "M", "-")
    assert cagi_dda.imgt_to_aa.get("74") == "C" and cagi_dda.imgt_to_aa.get("77") == "N"

    cyse_daa = align_domain_to_imgt(
        "GGLHVDLAVVGCSDTDGEQAYDLDGEEMWYADFVNKRGVEPQPSFIDHMSYEEGTYTGAEAEQQICRSNLKTGLEAIKDIPLEN",
        "G-ALPHA",
    )
    assert not cyse_daa.deletions and not cyse_daa.has_overflow_insertions and not cyse_daa.has_pan_class_overflow_insertions
    assert [(ins.after_imgt_pos, ins.sequence) for ins in cyse_daa.insertions] == [("54", "HMS")]
    assert "".join(cyse_daa.pan_class_slot_to_aa[p] for p in ("54A", "54B", "54C")) == "HMS"

    # 6. Avian & passerine 1-aa kink insertions collapse cleanly into shared HALF2:61B (zero overflow!)
    bird_kink = align_domain_to_imgt(
        "GSHTLQRMYGCDLLPDGTIRGYHQAAYDGRDFVAFDKETMTFTAAVPEAVPTKRRWKHEGTVAERLTNYLKHTCVEWLRRYVEYGKAELLRRE",
        "G-ALPHA2",
    )
    assert not bird_kink.has_pan_class_overflow_insertions
    assert bird_kink.imgt_to_aa.get("11") == "C" and bird_kink.imgt_to_aa.get("74") == "C"
    assert bird_kink.pan_class_slot_to_aa["61B"] != "-"

    passerine = align_domain_to_imgt(
        "IQRLYGCDLLSDGSIRGSDRFGYDGWDFISFELGSGRFMAADSTAEITRRLWEQEGIMAEHWTNYLKHECPELLQKYVGYGQKE",
        "G-ALPHA2",
    )
    assert not passerine.has_overflow_insertions and not passerine.has_pan_class_overflow_insertions
    assert [(ins.after_imgt_pos, ins.sequence) for ins in passerine.insertions] == [("61A", "G")]
    assert passerine.pan_class_slot_to_aa["61B"] == "G"

    # 5. Calibrated profiles eliminate ins+del jitter on Mallard duck UAA, Nurse shark UAA, and teleost fish DAB
    mallard_g1 = align_domain_to_imgt(
        "EPHSVRYFHTAVSEPSPGVPQFVSVGYLDGEAFVYYDSETRRKEPRADWTSAIDDQQYWERNTRISQNNEQIYRVNLETLRERYNQSR",
        "G-ALPHA1",
    )
    assert not any(d.imgt_pos in ("54", "55", "56") for d in mallard_g1.deletions)
    assert sum(ins.length for ins in mallard_g1.insertions) == 1

    shark_g1 = align_domain_to_imgt(
        "GSHSLRYFFTWSTAGSGIPEFVAVGYVDDQQFVQYDSDRKEMIPRQRWVKESEGPEYWERETQTLRGWEPWGKANIDILSKRTNQTG",
        "G-ALPHA1",
    )
    assert [d.imgt_pos for d in shark_g1.deletions] == ["15", "40", "41"]
    assert shark_g1.pan_class_slot_to_aa["54A"] == "S"

    salmon_dab = align_domain_to_imgt(
        "YFEQVVRQCRYSSKDLQGIEFIDSYVFNKAEYIRFNSTVGKFVGYTELGVKNAEAWNSDAAVLAVERGELERYCKHNADLHYSTILDK",
        "G-BETA",
    )
    assert salmon_dab.imgt_to_aa.get("11") == "C" and salmon_dab.imgt_to_aa.get("74") == "C"
    assert [(ins.after_imgt_pos, ins.sequence) for ins in salmon_dab.insertions] == [("13", "S")]
    assert not salmon_dab.has_pan_class_overflow_insertions
    assert salmon_dab.pan_class_slot_to_aa["13A"] == "S"
    assert not any(d.imgt_pos in ("14", "19", "20", "21") for d in salmon_dab.deletions)

    seabass_dab = align_domain_to_imgt(
        "FLHYIVTSCDFNSTDPKNIEYIRSYYYNKLKYITFRSSVGKFVGYTALGERNAERFNKGSEVARMRAQKETYCLGNIGRETERALTK",
        "G-BETA",
    )
    assert seabass_dab.imgt_to_aa.get("11") == "C" and seabass_dab.imgt_to_aa.get("74") == "C"
    assert not any(d.imgt_pos in ("14", "19", "20", "21") for d in seabass_dab.deletions)

    # 5. Non-peptide-binders (HLA-DMA/DMB, HLA-MICA) align with conserved landmarks locked and lossless roundtrip
    dma_dmb = map_class_ii_groove_positions(
        "VPEAPTPMWPDDLQNHTFLHTVYCQDGSPSVGLSEAYDEDQLFFFDFSQNTRVPRLPEFADWAQEQGDAPAILFDKEFCEWMIQQIGPKLDGKIPVS",
        "GGFVAHVESTCLLDDAGTPKDFTYCISFNKDLLTCWDPEENKMAPCEFGVLNSLANVLSQHLNQKDTLMQRLRNGLQNCATHTQPFWGSLTNR",
    )
    assert dma_dmb.residue_at_imgt("HALF2", "11") == "C"
    assert dma_dmb.residue_at_imgt("HALF2", "74") == "C"
    assert dma_dmb.has_pan_class_overflow_insertions
    assert sum(dma_dmb.pan_class_insertion_counts) >= 5
    mica_seq = "EPHSLRYNLTVLSWDGSVQSGFLTEVHLDGQPFLRCDRQKCRAKPQGQWAEDVLGNKTWDRETRDLTGNGKDLRMTLAHIKDQKE"
    mica_g1 = align_domain_to_imgt(mica_seq, "G-ALPHA1")
    assert mica_g1.imgt_to_aa.get("51") == "W"
    assert "".join(r.aa for r in mica_g1.residues) == mica_seq


def test_imgt_boundary_truncation_with_overhang_and_coordinate_guardrails():
    """Verify simultaneous boundary truncation+overhang, paired Class II guardrails, and coordinate bounds."""
    # Simultaneous N-terminal truncation (12 aa) + non-homologous overhang (8 aa) emits zero bogus internal indels
    aln_n = align_domain_to_imgt("QQQQQQQQ" + HLA_A0201_G_ALPHA1[12:], "G-ALPHA1")
    assert aln_n.n_term_missing == 12
    assert aln_n.n_term_overhang == "QQQQQQQQ"
    assert not aln_n.insertions
    assert "".join(r.aa for r in aln_n.residues) == "QQQQQQQQ" + HLA_A0201_G_ALPHA1[12:]

    # Simultaneous C-terminal truncation (15 aa) + non-homologous overhang (10 aa)
    aln_c = align_domain_to_imgt(HLA_A0201_G_ALPHA1[:-15] + "PPPPPPPPPP", "G-ALPHA1")
    assert aln_c.c_term_missing == 15
    assert aln_c.c_term_overhang == "PPPPPPPPPP"
    assert not aln_c.insertions

    # Paired Class II mature_to_aa and residue_at raise ValueError instead of clobbering alpha with beta
    dr = map_class_ii_groove_positions(_HLA_DRA0101_GROOVE, _HLA_DRB1_0101_GROOVE)
    with pytest.raises(ValueError, match="separate alpha"):
        _ = dr.mature_to_aa
    with pytest.raises(ValueError, match="separate alpha"):
        dr.residue_at(15)
    # Single-chain Class II still works
    assert map_class_ii_groove_positions(_HLA_DRA0101_GROOVE, "").residue_at(15) == "N"
    assert map_class_ii_groove_positions("", _HLA_DRB1_0101_GROOVE).residue_at(15) == "C"

    # residue_at_imgt agrees between native domain and pan-class half names on ambiguous 'B' / 'X'
    ambig = HLA_A0201_G_ALPHA1[:10] + "B" + HLA_A0201_G_ALPHA1[11:]
    aln_ambig = map_groove_positions(ambig, HLA_A0201_G_ALPHA2)
    assert aln_ambig.residue_at_imgt("G-ALPHA1", "11") == "B"
    assert aln_ambig.residue_at_imgt("HALF1", "11") == "B"

    # Whitespace-only domain string behaves identically to ""
    ws = map_groove_positions("   ", HLA_A0201_G_ALPHA2, mhc_class="I")
    assert ws.alpha1 is None and ws.alpha2 is not None and not ws.is_truncated

    # Coordinate bounds checks
    assert imgt_to_mature_class_i("C-LIKE", "0") is None
    assert imgt_to_mature_class_i("C-LIKE", "-5") is None
    assert imgt_to_mature("G-ALPHA", "0") is None
    assert imgt_to_mature("G-BETA", "-3") is None
    with pytest.raises(ValueError, match=">= 1"):
        mature_to_imgt(0, mhc_class="II", chain="alpha")
    assert structural_element("0.1") == "unknown"
    assert structural_element("-5.1") == "unknown"
    assert structural_element("999") == "unknown"
