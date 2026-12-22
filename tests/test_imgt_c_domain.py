"""Tests for pan-class IMGT C-LIKE-DOMAIN stalk and 4-domain ectodomain alignment."""

from __future__ import annotations

import pytest

import mhcseqs
from mhcseqs.b2m import load_b2m_table, lookup_b2m
from mhcseqs.ectodomain import EctodomainRecord
from mhcseqs.imgt import FIXED_FRAME_ALPHABET, HLA_A0201_G_ALPHA1, HLA_A0201_G_ALPHA2, HLA_DRA0101_G_ALPHA, HLA_DRB1_0101_G_BETA
from mhcseqs.imgt_c_domain import (
    C_DOMAIN_LANDMARK_POSITIONS,
    HLA_A0201_C_ALPHA3,
    HLA_DRA0101_C_ALPHA2,
    HLA_DRB1_0101_C_BETA2,
    HUMAN_B2M_C_DOMAIN,
    IMGT_C_DOMAIN_CD4_BETA2_SLOTS,
    IMGT_C_DOMAIN_CD8_ALPHA3_SLOTS,
    IMGT_C_DOMAIN_SLOTS,
    IMGT_PAN_CLASS_ALPHA3_BETA2_SLOTS,
    IMGT_PAN_CLASS_B2M_ALPHA2_SLOTS,
    IMGT_PAN_CLASS_CORECEPTOR_SLOTS,
    IMGT_PAN_CLASS_ECTODOMAIN_SLOTS,
    IMGT_PAN_CLASS_STALK_SLOTS,
    align_c_domain_to_imgt,
    align_ectodomain_to_imgt,
    align_stalk_to_imgt,
    c_domain_structural_element,
    load_c_domain_profile,
    normalize_c_domain_name,
)


def test_c_domain_schema_and_structural_elements():
    assert len(IMGT_C_DOMAIN_SLOTS) == 100
    assert len(set(IMGT_C_DOMAIN_SLOTS)) == 100
    assert len(IMGT_PAN_CLASS_B2M_ALPHA2_SLOTS) == 100
    assert len(IMGT_PAN_CLASS_ALPHA3_BETA2_SLOTS) == 100
    assert len(IMGT_PAN_CLASS_STALK_SLOTS) == 200
    assert len(IMGT_PAN_CLASS_ECTODOMAIN_SLOTS) == 401

    assert c_domain_structural_element("23") == "B-STRAND"
    assert c_domain_structural_element("41") == "C-STRAND"
    assert c_domain_structural_element("45.5") == "CD-STRAND"
    assert c_domain_structural_element("85.2") == "DE-TURN"
    assert c_domain_structural_element("104") == "F-STRAND"
    assert c_domain_structural_element("118") == "G-STRAND"

    assert normalize_c_domain_name("alpha3") == "C-ALPHA3"
    assert normalize_c_domain_name("b2m") == "B2M"
    assert normalize_c_domain_name("II-alpha2") == "C-ALPHA2"
    assert normalize_c_domain_name("beta2") == "C-BETA2"
    with pytest.raises(ValueError, match="Unsupported IMGT C-DOMAIN"):
        normalize_c_domain_name("G-ALPHA1")

    prof = load_c_domain_profile()
    assert set(prof["domains"]) == {"C-ALPHA3", "B2M", "C-ALPHA2", "C-BETA2"}


def test_four_canonical_domains_align_all_3d_landmarks_and_class_indels():
    """Verify exact 3D-superposed IMGT C-DOMAIN landmarks and class-defining structural gaps."""
    # Note: mhcseqs ig_domain for HLA-A*02:01 starts at mature 184 (A, IMGT 2), skipping D183
    a3_ig = HLA_A0201_C_ALPHA3[1:]
    a3_full = align_c_domain_to_imgt(HLA_A0201_C_ALPHA3, "C-ALPHA3")
    a3_mhcseqs = align_c_domain_to_imgt(a3_ig, "C-ALPHA3")
    b2m = align_c_domain_to_imgt(HUMAN_B2M_C_DOMAIN, "B2M")
    a2 = align_c_domain_to_imgt(HLA_DRA0101_C_ALPHA2, "C-ALPHA2")
    b2 = align_c_domain_to_imgt(HLA_DRB1_0101_C_BETA2, "C-BETA2")

    assert b2m.pan_class_role == "B2M_ALPHA2"
    assert a2.pan_class_role == "B2M_ALPHA2"
    assert a3_full.pan_class_role == "ALPHA3_BETA2"
    assert b2.pan_class_role == "ALPHA3_BETA2"

    for aln in (a3_full, a3_mhcseqs, b2m, a2, b2):
        assert len(aln.fixed_seq) == 100
        assert set(aln.fixed_seq).issubset(set(FIXED_FRAME_ALPHABET))
        # Conserved 3D C1-set core landmarks across all four domains
        assert aln.fixed_slot_to_aa[C_DOMAIN_LANDMARK_POSITIONS["1st-CYS"]] == "C"
        assert aln.fixed_slot_to_aa[C_DOMAIN_LANDMARK_POSITIONS["CD-GLY"]] == "G"
        assert aln.fixed_slot_to_aa[C_DOMAIN_LANDMARK_POSITIONS["DE-ASP"]] == "D"
        assert aln.fixed_slot_to_aa[C_DOMAIN_LANDMARK_POSITIONS["E-PHE"]] == "F"
        assert aln.fixed_slot_to_aa[C_DOMAIN_LANDMARK_POSITIONS["F-TYR"]] == "Y"
        assert aln.fixed_slot_to_aa[C_DOMAIN_LANDMARK_POSITIONS["2nd-CYS"]] == "C"
        assert aln.fixed_slot_to_aa[C_DOMAIN_LANDMARK_POSITIONS["FG-VAL"]] == "V"
        assert aln.fixed_slot_to_aa[C_DOMAIN_LANDMARK_POSITIONS["FG-HIS"]] == "H"
        assert aln.fixed_slot_to_aa[C_DOMAIN_LANDMARK_POSITIONS["G-PRO"]] == "P"
        assert aln.fixed_slot_to_aa[C_DOMAIN_LANDMARK_POSITIONS["G-TRP"]] == "W"
        # Lossless reconstruction of the query sequence
        assert "".join(r.aa for r in aln.residues) == aln.query_sequence

    # CONSERVED-TRP 41 is W in alpha3/alpha2/beta2 and conserved hydrophobic L in B2M
    assert a3_full.fixed_slot_to_aa["41"] == "W"
    assert a2.fixed_slot_to_aa["41"] == "W"
    assert b2.fixed_slot_to_aa["41"] == "W"
    assert b2m.fixed_slot_to_aa["41"] == "L"

    # Class-defining structural gaps encoded by '-' (not 'X'):
    # 1. C-ALPHA3 has 2-aa shorter AB-turn at IMGT 15-16 vs B2M, C-ALPHA2, C-BETA2
    assert a3_full.fixed_slot_to_aa["15"] == "-"
    assert a3_full.fixed_slot_to_aa["16"] == "-"
    for aln in (b2m, a2, b2):
        assert aln.fixed_slot_to_aa["15"] != "-"
        assert aln.fixed_slot_to_aa["16"] != "-"

    # 2. B2M has 1-aa shorter CD-strand at IMGT 45.5 (HLA-A2 Q226 CD8 contact!)
    assert b2m.fixed_slot_to_aa["45.5"] == "-"
    assert a3_full.fixed_slot_to_aa["45.5"] == "Q"
    assert a2.fixed_slot_to_aa["45.5"] == "T"
    assert b2.fixed_slot_to_aa["45.5"] == "A"

    # 3. Terminal truncation vs structural gap distinction: a3_mhcseqs starts at IMGT 2 (missing IMGT 1)
    assert a3_mhcseqs.fixed_slot_to_aa["1"] == "X"
    assert a3_mhcseqs.fixed_slot_to_aa["1.2"] == "-"
    assert a3_mhcseqs.fixed_slot_to_aa["1.1"] == "-"
    assert a3_mhcseqs.fixed_slot_to_aa["2"] == "A"


def test_pan_class_stalk_pairing_aligns_b2m_with_alpha2_and_alpha3_with_beta2():
    """Class I (alpha3, B2M) and Class II (alpha2, beta2) pair into homologous B2M_ALPHA2 + ALPHA3_BETA2."""
    c1_stalk = align_stalk_to_imgt(HLA_A0201_C_ALPHA3, HUMAN_B2M_C_DOMAIN, mhc_class="I")
    c2_stalk = align_stalk_to_imgt(HLA_DRA0101_C_ALPHA2, HLA_DRB1_0101_C_BETA2, mhc_class="II")

    assert c1_stalk.b2m is c1_stalk.b2m_alpha2
    assert c1_stalk.c_alpha3 is c1_stalk.alpha3_beta2
    assert c2_stalk.c_alpha2 is c2_stalk.b2m_alpha2
    assert c2_stalk.c_beta2 is c2_stalk.alpha3_beta2

    assert len(c1_stalk.pan_class_fixed_seq) == 200
    assert len(c2_stalk.pan_class_fixed_seq) == 200
    assert len(c1_stalk.pan_class_insertion_counts) == 200
    assert len(c2_stalk.pan_class_insertion_counts) == 200

    # Shared CD8 (1AKJ) / CD4 (3T0E) D-strand & E-strand docking positions on ALPHA3_BETA2
    shared_cd8_cd4 = ("77", "78", "79", "80", "93")
    assert c1_stalk.alpha3_beta2 is not None
    assert c2_stalk.alpha3_beta2 is not None
    assert c1_stalk.alpha3_beta2.extract_positions(shared_cd8_cd4) == "TELVV"
    assert c2_stalk.alpha3_beta2.extract_positions(shared_cd8_cd4) == "VVSTE"
    assert set(shared_cd8_cd4).issubset(set(IMGT_C_DOMAIN_CD8_ALPHA3_SLOTS))
    assert set(shared_cd8_cd4).issubset(set(IMGT_C_DOMAIN_CD4_BETA2_SLOTS))

    assert len(c1_stalk.extract_coreceptor_docking_seq()) == len(IMGT_PAN_CLASS_CORECEPTOR_SLOTS)
    assert len(c2_stalk.extract_coreceptor_docking_seq()) == len(IMGT_PAN_CLASS_CORECEPTOR_SLOTS)

    # Keyword-based invocation gives identical result
    c1_kw = align_stalk_to_imgt(b2m=HUMAN_B2M_C_DOMAIN, alpha3=HLA_A0201_C_ALPHA3)
    assert c1_kw.pan_class_fixed_seq == c1_stalk.pan_class_fixed_seq
    c2_kw = align_stalk_to_imgt(alpha2=HLA_DRA0101_C_ALPHA2, beta2=HLA_DRB1_0101_C_BETA2)
    assert c2_kw.pan_class_fixed_seq == c2_stalk.pan_class_fixed_seq


def test_full_387_slot_pan_class_ectodomain_alignment():
    """align_ectodomain_to_imgt aligns all 4 domains (187 groove + 200 stalk = 387 slots)."""
    c1_rec = EctodomainRecord(
        allele="HLA-A*02:01",
        mhc_class="I",
        species="Homo sapiens",
        species_category="human",
        groove1=HLA_A0201_G_ALPHA1,
        groove2=HLA_A0201_G_ALPHA2,
        stalk1=HLA_A0201_C_ALPHA3[1:],
        stalk2=HUMAN_B2M_C_DOMAIN,
        stalk_source="exact",
        stalk1_source="exact",
        stalk2_source="exact",
    )
    c2_rec = EctodomainRecord(
        allele="HLA-DRA*01:01/HLA-DRB1*01:01",
        mhc_class="II",
        species="Homo sapiens",
        species_category="human",
        groove1=HLA_DRA0101_G_ALPHA,
        groove2=HLA_DRB1_0101_G_BETA,
        stalk1=HLA_DRA0101_C_ALPHA2,
        stalk2=HLA_DRB1_0101_C_BETA2,
        stalk_source="exact",
        stalk1_source="exact",
        stalk2_source="exact",
    )

    c1_aln = align_ectodomain_to_imgt(c1_rec)
    c2_aln = align_ectodomain_to_imgt(c2_rec)

    f1 = c1_aln.to_pan_class_features()
    f2 = c2_aln.to_pan_class_features()

    for f in (f1, f2):
        assert len(f["seq"]) == 401
        assert len(f["groove_seq"]) == 201
        assert len(f["groove_surface_seq"]) == 100
        assert len(f["binding_groove_seq"]) == 87
        assert len(f["groove_core_seq"]) == 72
        assert len(f["stalk_seq"]) == 200
        assert len(f["b2m_alpha2_seq"]) == 100
        assert len(f["alpha3_beta2_seq"]) == 100
        assert len(f["pocket_seq"]) == 46
        assert len(f["insertion_counts"]) == 401
        assert f["seq"] == f["groove_seq"] + f["stalk_seq"]
        assert f["stalk_seq"] == f["b2m_alpha2_seq"] + f["alpha3_beta2_seq"]
        assert f["stalk_source"] == "exact"

    # Top-level package exports match
    assert mhcseqs.align_c_domain_to_imgt is align_c_domain_to_imgt
    assert mhcseqs.align_stalk_to_imgt is align_stalk_to_imgt
    assert mhcseqs.align_ectodomain_to_imgt is align_ectodomain_to_imgt


def test_all_287_curated_vertebrate_b2m_sequences_align_c23_and_c104():
    """Real biological check across every curated jawed-vertebrate B2M in b2m_sequences.csv."""
    table = load_b2m_table()
    assert len(table) >= 287
    for key, rec in table.items():
        aln = align_c_domain_to_imgt(rec.mature_sequence, "B2M")
        assert len(aln.fixed_seq) == 100, key
        assert set(aln.fixed_seq).issubset(set(FIXED_FRAME_ALPHABET)), key
        assert aln.fixed_slot_to_aa["23"] == "C", f"{key} ({rec.uniprot_accession}) missed C23"
        assert aln.fixed_slot_to_aa["104"] == "C", f"{key} ({rec.uniprot_accession}) missed C104"
        assert "".join(r.aa for r in aln.residues) == rec.mature_sequence.upper(), key

    # Spot-check distant clades (chicken, zebrafish, Atlantic cod, nurse shark, frog)
    for sp in ("chicken", "zebrafish", "atlantic_cod", "nurse_shark", "xenopus_laevis"):
        rec = lookup_b2m(sp)
        assert rec is not None
        aln = align_c_domain_to_imgt(rec.mature_sequence, "B2M")
        assert aln.fixed_slot_to_aa["23"] == "C"
        assert aln.fixed_slot_to_aa["104"] == "C"
        assert aln.fixed_slot_to_aa["41"] in ("L", "I", "V", "M", "F", "W")


def test_cross_species_avian_and_murine_stalk_alignment():
    """Non-human classical Class I alpha3 and Class II alpha2/beta2 align all C1-set landmarks."""
    chicken_bla_a2 = "FVTPELALFPAEAVSLEEPNVLICYADKFWPPVATMEWRRNGAVVSEGVYDSVYYGRPDLLFRKFSYLPFVPQRGDVYSCAVRHWGAEGPVQRMWEPEV"
    chicken_blb2_b2 = "SVEPKVRVSALQSGSLPETDRLACYVTGFYPPEIEVKWFLNGREETERVVSTDVMQNGDWTYQVLVVLETVPRRGDSYVCRVEHASLRQPISQAWEPPA"
    mouse_kb_a3 = "SPKAHVTHHSRPEDKVTLRCWALGFYPADITLTWQLNGEELIQDMELVETRPAGDGTFQKWASVVVPLGKEQYYTCHVYHQGLPEPLTLRWEPPP"
    mouse_b2m = lookup_b2m("mouse")
    assert mouse_b2m is not None

    c1_mouse = align_stalk_to_imgt(mouse_kb_a3, mouse_b2m.mature_sequence, mhc_class="I")
    c2_chicken = align_stalk_to_imgt(chicken_bla_a2, chicken_blb2_b2, mhc_class="II")

    for stalk in (c1_mouse, c2_chicken):
        assert stalk.b2m_alpha2 is not None and stalk.alpha3_beta2 is not None
        for dom in (stalk.b2m_alpha2, stalk.alpha3_beta2):
            assert dom.fixed_slot_to_aa["23"] == "C"
            assert dom.fixed_slot_to_aa["104"] == "C"
            assert dom.fixed_slot_to_aa["123"] in ("W", "Y")
            assert dom.fixed_slot_to_aa["102"] in ("Y", "F")


def test_c_domain_truncation_and_insertion_tracking():
    """Terminal truncations emit 'X' while internal insertions populate insertion_counts losslessly."""
    # N- and C-terminally truncated B2M
    trunc_b2m = HUMAN_B2M_C_DOMAIN[10:-8]
    aln = align_c_domain_to_imgt(trunc_b2m, "B2M")
    assert aln.is_truncated
    assert aln.n_term_missing == 10
    assert aln.c_term_missing == 8
    assert aln.fixed_slot_to_aa["1.2"] == "X"
    assert aln.fixed_slot_to_aa["127"] == "X"
    # Structural CD-loop gap at 45.5 stays '-' even on a truncated B2M
    assert aln.fixed_slot_to_aa["45.5"] == "-"
    assert aln.fixed_slot_to_aa["23"] == "C"
    assert aln.fixed_slot_to_aa["104"] == "C"
    assert "".join(r.aa for r in aln.residues) == trunc_b2m

    # Synthetic 2-aa insertion inside DE-turn of C-ALPHA3
    idx_d = HLA_A0201_C_ALPHA3.index("GDGTFQ")
    ins_seq = HLA_A0201_C_ALPHA3[: idx_d + 2] + "GS" + HLA_A0201_C_ALPHA3[idx_d + 2 :]
    ins_aln = align_c_domain_to_imgt(ins_seq, "C-ALPHA3")
    assert ins_aln.has_insertions
    assert sum(ins_aln.insertion_counts) == 2
    assert len(ins_aln.fixed_seq) == 100
    assert "".join(r.aa for r in ins_aln.residues) == ins_seq


def test_catalog_align_ectodomain_and_pan_class_features():
    """AlleleCatalog.align_ectodomain and pan_class_ectodomain_features work end-to-end."""
    from mhcseqs.catalog import AlleleCatalog, CatalogEntry

    catalog = AlleleCatalog(
        (
            CatalogEntry(
                two_field_allele="HLA-A*02:01",
                representative_allele="HLA-A*02:01:01:01",
                gene="A",
                mhc_class="I",
                chain="alpha",
                species="Homo sapiens",
                species_category="human",
                species_prefix="HLA",
                groove1=HLA_A0201_G_ALPHA1,
                groove2=HLA_A0201_G_ALPHA2,
                ig_domain=HLA_A0201_C_ALPHA3[1:],
                groove_status="ok",
                is_functional=True,
            ),
            CatalogEntry(
                two_field_allele="HLA-DRA*01:01",
                representative_allele="HLA-DRA*01:01:01:01",
                gene="DRA",
                mhc_class="II",
                chain="alpha",
                species="Homo sapiens",
                species_category="human",
                species_prefix="HLA",
                groove1=HLA_DRA0101_G_ALPHA,
                ig_domain=HLA_DRA0101_C_ALPHA2,
                groove_status="ok",
                is_functional=True,
            ),
            CatalogEntry(
                two_field_allele="HLA-DRB1*01:01",
                representative_allele="HLA-DRB1*01:01:01:01",
                gene="DRB1",
                mhc_class="II",
                chain="beta",
                species="Homo sapiens",
                species_category="human",
                species_prefix="HLA",
                groove2=HLA_DRB1_0101_G_BETA,
                ig_domain=HLA_DRB1_0101_C_BETA2,
                groove_status="ok",
                is_functional=True,
            ),
        )
    )
    f1 = catalog.pan_class_ectodomain_features("HLA-A*02:01")
    f2 = catalog.pan_class_ectodomain_features("HLA-DRB1*01:01")
    assert f1["mhc_class"] == "I" and len(f1["seq"]) == 401
    assert f2["mhc_class"] == "II" and len(f2["seq"]) == 401
    assert f1["b2m_alpha2_seq"][IMGT_C_DOMAIN_SLOTS.index("23")] == "C"
    assert f2["b2m_alpha2_seq"][IMGT_C_DOMAIN_SLOTS.index("23")] == "C"
    assert f1["alpha3_beta2_seq"][IMGT_C_DOMAIN_SLOTS.index("104")] == "C"
    assert f2["alpha3_beta2_seq"][IMGT_C_DOMAIN_SLOTS.index("104")] == "C"


def test_simplified_ectodomain_and_full_catalog_alignment_api(tmp_path):
    """EctodomainRecord.align(), mhcseqs.align_ectodomain(), CatalogEntry.align_stalk(), and catalog.align_all()."""
    import csv

    import mhcseqs
    from mhcseqs.catalog import AlleleCatalog, CatalogEntry

    catalog = AlleleCatalog(
        (
            CatalogEntry(
                two_field_allele="HLA-A*02:01",
                representative_allele="HLA-A*02:01:01:01",
                gene="A",
                mhc_class="I",
                chain="alpha",
                species="Homo sapiens",
                species_category="human",
                species_prefix="HLA",
                source="imgt_hla",
                source_id="HLA00005",
                groove1=HLA_A0201_G_ALPHA1,
                groove2=HLA_A0201_G_ALPHA2,
                ig_domain=HLA_A0201_C_ALPHA3[1:],
                groove_status="ok",
                is_functional=True,
            ),
            CatalogEntry(
                two_field_allele="HLA-DRA*01:01",
                representative_allele="HLA-DRA*01:01:01:01",
                gene="DRA",
                mhc_class="II",
                chain="alpha",
                species="Homo sapiens",
                species_category="human",
                species_prefix="HLA",
                source="imgt_hla",
                source_id="HLA00662",
                groove1=HLA_DRA0101_G_ALPHA,
                ig_domain=HLA_DRA0101_C_ALPHA2,
                groove_status="ok",
                is_functional=True,
            ),
            CatalogEntry(
                two_field_allele="HLA-DRB1*01:01",
                representative_allele="HLA-DRB1*01:01:01:01",
                gene="DRB1",
                mhc_class="II",
                chain="beta",
                species="Homo sapiens",
                species_category="human",
                species_prefix="HLA",
                source="imgt_hla",
                source_id="HLA00664",
                groove2=HLA_DRB1_0101_G_BETA,
                ig_domain=HLA_DRB1_0101_C_BETA2,
                groove_status="ok",
                is_functional=True,
            ),
            CatalogEntry(
                two_field_allele="B2M_human",
                representative_allele="B2M_human",
                gene="B2M",
                mhc_class="I",
                chain="B2M",
                species="Homo sapiens",
                species_category="human",
                species_prefix="HLA",
                source="uniprot",
                source_id="P61769",
                mature_sequence=HUMAN_B2M_C_DOMAIN,
                groove_status="non_groove",
                is_functional=True,
            ),
        )
    )

    # 1. CatalogEntry.align_stalk() infers C-ALPHA3, C-ALPHA2, C-BETA2, and B2M
    assert catalog.get("HLA-A*02:01").align_stalk().domain == "C-ALPHA3"  # type: ignore[union-attr]
    assert catalog.get("HLA-DRA*01:01").align_stalk().domain == "C-ALPHA2"  # type: ignore[union-attr]
    assert catalog.get("HLA-DRB1*01:01").align_stalk().domain == "C-BETA2"  # type: ignore[union-attr]
    assert catalog.get("B2M_human").align_stalk().domain == "B2M"  # type: ignore[union-attr]

    # 2. EctodomainRecord.align() and top-level mhcseqs.align_ectodomain()
    rec = catalog.resolve_ectodomain("HLA-A*02:01")
    aln_from_rec = rec.align()
    assert aln_from_rec.pan_class_fixed_seq == mhcseqs.align_ectodomain(rec).pan_class_fixed_seq
    assert len(aln_from_rec.pan_class_fixed_seq) == 401
    with pytest.raises(ValueError, match="already-resolved EctodomainRecord"):
        mhcseqs.align_ectodomain(rec, mutations=["K66A"])

    # 3. Full-catalog chain-region alignment (1 row per entry; B2M aligned alongside Class II alpha2)
    df_chain = catalog.align_all(region=mhcseqs.Region.CHAIN)
    assert len(df_chain) == 4
    by_allele = {row["allele"]: row for row in df_chain.to_dict("records")}
    assert len(by_allele["HLA-A*02:01"]["groove1_aligned"]) == 103
    assert len(by_allele["HLA-A*02:01"]["groove2_aligned"]) == 98
    assert len(by_allele["HLA-A*02:01"]["alpha3_beta2_aligned"]) == 100
    assert by_allele["HLA-A*02:01"]["b2m_alpha2_aligned"] == ""
    assert len(by_allele["HLA-DRA*01:01"]["b2m_alpha2_aligned"]) == 100
    assert len(by_allele["HLA-DRB1*01:01"]["alpha3_beta2_aligned"]) == 100
    assert by_allele["B2M_human"]["c_domain"] == "B2M"
    assert len(by_allele["B2M_human"]["b2m_alpha2_aligned"]) == 100

    # include_b2m=True does not duplicate B2M_human already present in catalog
    df_chain_with_b2m = catalog.align_all(region=mhcseqs.Region.CHAIN, include_b2m=True, species="Homo sapiens")
    assert list(df_chain_with_b2m["allele"]).count("B2M_human") == 1

    # 3b. Full-catalog groove alignment (all 5 nested pan-class regions without stalks/B2M)
    df_groove = catalog.align_all(region=mhcseqs.Region.GROOVE)
    assert set(df_groove["allele"]) == {"HLA-A*02:01", "HLA-DRA*01:01/HLA-DRB1*01:01"}
    groove_by_allele = {row["allele"]: row for row in df_groove.to_dict("records")}
    for al_key in ("HLA-A*02:01", "HLA-DRA*01:01/HLA-DRB1*01:01"):
        assert len(groove_by_allele[al_key]["pocket_aligned"]) == 46
        assert len(groove_by_allele[al_key]["groove_core_aligned"]) == 72
        assert len(groove_by_allele[al_key]["binding_groove_aligned"]) == 87
        assert len(groove_by_allele[al_key]["groove_surface_aligned"]) == 100
        assert len(groove_by_allele[al_key]["groove_aligned"]) == 201
    assert groove_by_allele["HLA-A*02:01"]["groove_aligned"] == aln_from_rec.groove.pan_class_fixed_seq
    assert groove_by_allele["HLA-A*02:01"]["binding_groove_aligned"] == aln_from_rec.pseudoseq(mhcseqs.Region.BINDING_GROOVE)
    assert groove_by_allele["HLA-A*02:01"]["groove_core_aligned"] == aln_from_rec.pseudoseq(mhcseqs.Region.GROOVE_CORE)
    assert groove_by_allele["HLA-A*02:01"]["groove_surface_aligned"] == aln_from_rec.pseudoseq(mhcseqs.Region.GROOVE_SURFACE)

    # 4. Full-catalog ectodomain alignment matches catalog.align_ectodomain() bit-for-bit
    df_ecto = catalog.align_all(region=mhcseqs.Region.ECTODOMAIN)
    assert set(df_ecto["allele"]) == {"HLA-A*02:01", "HLA-DRA*01:01/HLA-DRB1*01:01"}
    ecto_by_allele = {row["allele"]: row for row in df_ecto.to_dict("records")}
    assert ecto_by_allele["HLA-A*02:01"]["ectodomain_aligned"] == aln_from_rec.pan_class_fixed_seq
    assert ecto_by_allele["HLA-DRA*01:01/HLA-DRB1*01:01"]["ectodomain_aligned"] == catalog.align_ectodomain("HLA-DRB1*01:01").pan_class_fixed_seq

    # 5. Top-level mhcseqs.align_ectodomain(allele) and mhcseqs.align_catalog()
    csv_path = tmp_path / "mhc-full-seqs.csv"
    dicts = catalog.to_dicts()
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(dicts[0].keys()))
        writer.writeheader()
        writer.writerows(dicts)

    top_aln = mhcseqs.align_ectodomain("HLA-A*02:01", search_dir=str(tmp_path))
    assert top_aln.pan_class_fixed_seq == aln_from_rec.pan_class_fixed_seq
    top_df = mhcseqs.align_catalog(region=mhcseqs.Region.ECTODOMAIN, search_dir=str(tmp_path))
    assert len(top_df) == 2
    assert all(len(s) == 401 for s in top_df["ectodomain_aligned"])
    top_groove_df = mhcseqs.align_catalog(region=mhcseqs.Region.GROOVE, search_dir=str(tmp_path))
    assert len(top_groove_df) == 2
    assert all(len(s) == 201 for s in top_groove_df["groove_aligned"])
    assert all(len(s) == 87 for s in top_groove_df["binding_groove_aligned"])


def test_iter_aligned_include_b2m_preserves_species_category_and_filters():
    from mhcseqs.catalog import AlleleCatalog

    catalog = AlleleCatalog.from_rows([])
    all_b2ms = list(catalog.iter_aligned(region=mhcseqs.Region.CHAIN, include_b2m=True))
    assert len(all_b2ms) == 288
    assert all(row["species_category"] for row in all_b2ms)

    murine = list(catalog.iter_aligned(region=mhcseqs.Region.CHAIN, include_b2m=True, species_category="murine"))
    assert len(murine) >= 1
    assert all(row["species_category"] == "murine" for row in murine)
    assert any(row["allele"] == "B2M_mouse" for row in murine)

    birds = list(catalog.iter_aligned(region=mhcseqs.Region.CHAIN, include_b2m=True, species_category="bird"))
    assert len(birds) >= 1
    assert all(row["species_category"] == "bird" for row in birds)


def test_align_c_domain_strips_hyphens_and_whitespace():
    clean = align_c_domain_to_imgt(HUMAN_B2M_C_DOMAIN, "B2M")
    dirty = HUMAN_B2M_C_DOMAIN[:10] + "-" + HUMAN_B2M_C_DOMAIN[10:20] + "\n " + HUMAN_B2M_C_DOMAIN[20:]
    aln = align_c_domain_to_imgt(dirty, "B2M")
    assert aln.query_sequence == clean.query_sequence
    assert aln.a3m_seq == clean.a3m_seq
    assert aln.fixed_seq == clean.fixed_seq
    assert aln.imgt_to_query_index == clean.imgt_to_query_index
    assert aln.deletions == clean.deletions
    assert aln.insertions == clean.insertions


def test_align_stalk_to_imgt_normalizes_mhc_class_case():
    class_i = align_stalk_to_imgt(HLA_A0201_C_ALPHA3, HUMAN_B2M_C_DOMAIN, mhc_class=" i ")
    assert class_i.mhc_class == "I"
    assert class_i.b2m_alpha2 is not None and class_i.alpha3_beta2 is not None

    class_ii = align_stalk_to_imgt({"mhc_class": " ii ", "stalk1": HLA_DRA0101_C_ALPHA2, "stalk2": HLA_DRB1_0101_C_BETA2})
    assert class_ii.mhc_class == "II"
    assert class_ii.b2m_alpha2 is not None and class_ii.alpha3_beta2 is not None


def test_c_domain_bugfixes_truncation_gaps_overhang_consistency_and_validation():
    """Regression checks for C-domain truncation gaps, overhang consistency, elements, and stalk/ectodomain class checks."""
    # 1. Truncated B2M (first 40 aa) must emit 'X' (not '-') at 45.5 inside its C-terminal truncated region
    short_b2m = align_c_domain_to_imgt(HUMAN_B2M_C_DOMAIN[:40], "B2M")
    assert short_b2m.fixed_slot_to_aa["45.5"] == "X"

    # Deeply N-truncated C-ALPHA3 must emit 'X' (not '-') at 1.2, 1.1, 15, 16 inside its N-truncated region
    deep_a3 = align_c_domain_to_imgt(HLA_A0201_C_ALPHA3[55:], "C-ALPHA3")
    assert deep_a3.fixed_slot_to_aa["1.2"] == "X"
    assert deep_a3.fixed_slot_to_aa["1.1"] == "X"
    assert deep_a3.fixed_slot_to_aa["15"] == "X"
    assert deep_a3.fixed_slot_to_aa["16"] == "X"

    # 2. N-terminal overhang on C-ALPHA3 must NOT be stuffed into 1.2/1.1 inconsistently with imgt_to_aa
    over_a3 = align_c_domain_to_imgt("QQQQMK" + HLA_A0201_C_ALPHA3, "C-ALPHA3")
    assert over_a3.n_term_overhang == "QQQQMK"
    assert over_a3.fixed_slot_to_aa["1.2"] == "-"
    assert over_a3.fixed_slot_to_aa["1.1"] == "-"
    assert "1.2" not in over_a3.imgt_to_aa

    # 3. Unknown IMGT positions in extract_positions emit missing ('X'), not deleted ('-')
    assert align_c_domain_to_imgt("", "B2M").extract_positions(["23", "999", "110"]) == "XXX"

    # 4. Multi-dot insertion structural elements and BC-LOOP 32/33
    assert c_domain_structural_element("45.6.1") == "CD-STRAND"
    assert c_domain_structural_element("85.2.1") == "DE-TURN"
    assert c_domain_structural_element("84.2.1") == "DE-TURN"
    assert c_domain_structural_element("32") == "BC-LOOP"
    assert c_domain_structural_element("33") == "BC-LOOP"

    # 5. Mapping without mhc_class or contradictory kwargs raises ValueError instead of silent all-'X'
    with pytest.raises(ValueError, match="mhc_class"):
        align_stalk_to_imgt({"stalk1": HLA_A0201_C_ALPHA3, "stalk2": HUMAN_B2M_C_DOMAIN})
    with pytest.raises(ValueError, match="incompatible"):
        align_stalk_to_imgt(alpha2=HLA_DRA0101_C_ALPHA2, mhc_class="I")
    with pytest.raises(ValueError, match="Cannot mix"):
        align_stalk_to_imgt(b2m=HUMAN_B2M_C_DOMAIN, beta2=HLA_DRB1_0101_C_BETA2)
    with pytest.raises(ValueError, match="mhc_class"):
        align_ectodomain_to_imgt(
            {
                "groove1": HLA_DRA0101_G_ALPHA,
                "groove2": HLA_DRB1_0101_G_BETA,
                "stalk1": HLA_DRA0101_C_ALPHA2,
                "stalk2": HLA_DRB1_0101_C_BETA2,
            }
        )

    # 6. Whitespace-only stalk string maps to None; stalk-only mhc_class="auto" infers Class II
    ws_stalk = align_stalk_to_imgt("   ", HUMAN_B2M_C_DOMAIN, mhc_class="I")
    assert ws_stalk.alpha3_beta2 is None and ws_stalk.b2m_alpha2 is not None
    auto_c2_stalk = align_ectodomain_to_imgt("", "", HLA_DRA0101_C_ALPHA2, HLA_DRB1_0101_C_BETA2, mhc_class="auto")
    assert auto_c2_stalk.mhc_class == "II"
    assert auto_c2_stalk.stalk.c_alpha2 is not None and auto_c2_stalk.stalk.c_beta2 is not None
