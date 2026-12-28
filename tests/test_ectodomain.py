"""Tests for 4-domain ectodomain resolution, stalk fallbacks, and chimeric overrides (issue #259)."""

from __future__ import annotations

import csv

import pytest

import mhcseqs
from mhcseqs.b2m import lookup_b2m
from mhcseqs.catalog import AlleleCatalog
from mhcseqs.domain_parsing import decompose_class_i, decompose_class_ii_alpha, decompose_class_ii_beta
from mhcseqs.ectodomain import EctodomainRecord

# Verified Swiss-Prot / reference full-length MHC sequences for self-contained catalog fixtures
HLA_A0201_SEQ = (
    "MAVMAPRTLVLLLSGALALTQTWA"
    "GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDGETRKVKAHSQTHRVDLG"
    "TLRGYYNQSEAGSHTVQRMYGCDVGSDWRFLRGYHQYAYDGKDYIALKEDLRSWTAADMAAQTTKHKWEAAHVAEQLRA"
    "YLEGTCVEWLRRYLENGKETLQRTDAPKTHMTHHAVSDHEATLRCWALSFYPAEITLTWQRDGEDQTQDTELVETRPAGD"
    "GTFQKWAAVVVPSGQEQRYTCHVQHEGLPKPLTLRWEPSSQPTIPIVGIIAGLVLFGAVITGAVVAAVMWRRKSSDRKGGSYSQAASSDSAQGSDVSLTACKV"
)
HLA_B0801_SEQ = (
    "MLVMAPRTVLLLLSAALALTETWA"
    "GSHSMRYFDTAMSRPGRGEPRFISVGYVDDTQFVRFDSDAASPREEPRAPWIEQEGPEYWDRNTQIFKTNTQTDRESLR"
    "NLRGYYNQSEAGSHTLQSMYGCDVGPDGRLLRGHDQYAYDGKDYIALNEDLRSWTAADTAAQITQRKWEAARVAEQDRA"
    "YLEGTCVEWLRRYLENGKDTLERADPPKTHVTHHPISDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGD"
    "RTFQKWAAVVVPSGEEQRYTCHVQHEGLPKPLTLRWEPSSQSTVPIVGIVAGLAVLAVVVIGAVVAAVMCRRKSSGGKGGSYSQAACSDSAQGSDVSLTA"
)
H2_DD_SEQ = (
    "MGAMAPRTLLLLLAAALAPTQTWA"
    "GSHSLRYFVTAVSRPGFGEPRYMEVGYVDNTEFVRFDSDAENPRYEPRARWIEQEGPEYWERETRRAKGNEQSFRVDLR"
    "TALRYYNQSAGGSHTLQWMAGCDVESDGRLLRGYWQFAYDGCDYIALNEDLKTWTAADMAAQITRRKWEQAGAAERDRAY"
    "LEGECVEWLRRYLKNGNATLLRTDSPKAHVTHHPRSKGEVTLRCWALGFYPADITLTWQLNGEELTQDMELVETRPAGD"
    "GTFQKWASVVVPLGKEQNYTCRVYHEGLPEPLTLRWEPPPSTDSYMVIVAVLGVLGAMAIIGAVVAFVMKRRRNTGGKGGDYALAPGSQSSEMSLRDCKA"
)
HLA_DRA0101_SEQ = (
    "MAISGVPVLGFFIIAVLMSAQESWA"
    "IKEEHVIIQAEFYLNPDQSGEFMFDFDGDEIFHVDMAKKETVWRLEEFGRFASFEAQGALANIAVDKANLEIMTKRSNYT"
    "PITNVPPEVTVLTNSPVELREPNVLICFIDKFTPPVVNVTWLRNGKPVTTGVSETVFLPREDHLFRKFHYLPFLPSTED"
    "VYDCRVEHWGLDEPLLKHWEFDAPSPLPETTENVVCALGLTVGLVGIIIGTIFIIKGVRKSNAAERRGPL"
)
HLA_DRB1_0101_SEQ = (
    "MVCLKLPGGSCMTALTVTLMVLSSPLALA"
    "GDTRPRFLWQLKFECHFFNGTERVRLLERCIYNQEESVRFDSDVGEYRAVTELGRPDAEYWNSQKDLLEQRRAAVDTYC"
    "RHNYGVGESFTVQRRVEPKVTVYPSKTQPLQHHNLLVCSVSGFYPGSIEVRWFRNGQEEKAGVVSTGLIQNGDWTFQTL"
    "VMLETVPRSGEVYTCQVEHPSVTSPLTVEWRARSESAQSKMLSGVGGFVLGLLFLGAGLFIYFRNQKGHSGLQPTGFLS"
)
# Representative bovine BoLA-DRA & BoLA-DRB3 (full-length + partial exon-2 beta)
BOLA_DRA_SEQ = HLA_DRA0101_SEQ
BOLA_DRB3_FULL_SEQ = HLA_DRB1_0101_SEQ
# Representative canine DLA-12 (full-length Class I) and DLA-88 (exon 2+3 only, no ig_domain)
DLA_12_FULL_SEQ = H2_DD_SEQ


def _row_from_record(
    allele: str,
    rec,
    *,
    gene: str,
    mhc_class: str,
    chain: str,
    species: str,
    species_category: str,
    species_prefix: str,
    drop_ig: bool = False,
) -> dict[str, str]:
    ig = "" if drop_ig else rec.ig_domain
    tail = "" if drop_ig else rec.tail
    seq = (rec.groove1 + rec.groove2) if drop_ig and mhc_class == "I" else (rec.groove2 if drop_ig else rec.sequence)
    return {
        "two_field_allele": allele,
        "representative_allele": allele,
        "gene": gene,
        "mhc_class": mhc_class,
        "chain": chain,
        "species": species,
        "species_category": species_category,
        "species_prefix": species_prefix,
        "source": "test",
        "source_id": allele,
        "sequence": seq,
        "mature_start": "0" if drop_ig else str(rec.mature_start),
        "mature_sequence": seq if drop_ig else rec.mature_sequence,
        "groove1": rec.groove1,
        "groove2": rec.groove2,
        "groove_seq": rec.groove_seq,
        "ig_domain": ig,
        "ig_domain_len": str(len(ig)),
        "tail": tail,
        "tail_len": str(len(tail)),
        "groove_status": rec.status,
        "is_functional": "True",
    }


@pytest.mark.parametrize("short", ["17", "03", "08", "52", "01", "47"])
def test_normalized_group_keeps_attested_legacy_alias(short):
    import mhcgnomes

    legacy = f"Mamu-B*{short}"
    group = mhcgnomes.parse(legacy).to_string()
    assert group == f"Mamu-B*0{short}"
    target = f"{group}:01"
    # Single-character placeholders keep the test independent of installed CSVs.
    catalog = AlleleCatalog.from_rows(
        [
            dict(
                two_field_allele=target,
                species="Macaca mulatta",
                species_prefix="Mamu",
                species_category="macaque",
                gene="B",
                mhc_class="I",
                chain="alpha",
                sequence="XXX",
                groove1="X",
                groove2="X",
                ig_domain="X",
            )
        ]
    )
    assert catalog.resolve_ectodomain(legacy).allele == target
    assert catalog.resolve_ectodomain(group).allele == target
    assert catalog.get_all(group) == catalog.get_all(target)


@pytest.fixture(scope="module")
def sample_catalog() -> AlleleCatalog:
    a02 = decompose_class_i(HLA_A0201_SEQ, allele="HLA-A*02:01")
    b08 = decompose_class_i(HLA_B0801_SEQ, allele="HLA-B*08:01")
    h2d = decompose_class_i(H2_DD_SEQ, allele="H2-D*d")
    dra = decompose_class_ii_alpha(HLA_DRA0101_SEQ, allele="HLA-DRA*01:01")
    drb = decompose_class_ii_beta(HLA_DRB1_0101_SEQ, allele="HLA-DRB1*01:01")
    bola_dra = decompose_class_ii_alpha(BOLA_DRA_SEQ, allele="BoLA-DRA*001:01")
    bola_drb = decompose_class_ii_beta(BOLA_DRB3_FULL_SEQ, allele="BoLA-DRB3*010:06")
    dla12 = decompose_class_i(DLA_12_FULL_SEQ, allele="DLA-12*001:01")

    rows = [
        _row_from_record(
            "HLA-A*02:01", a02, gene="A", mhc_class="I", chain="alpha", species="Homo sapiens", species_category="human", species_prefix="HLA"
        ),
        _row_from_record(
            "HLA-A*02:50",
            a02,
            gene="A",
            mhc_class="I",
            chain="alpha",
            species="Homo sapiens",
            species_category="human",
            species_prefix="HLA",
            drop_ig=True,
        ),
        _row_from_record(
            "HLA-B*08:01", b08, gene="B", mhc_class="I", chain="alpha", species="Homo sapiens", species_category="human", species_prefix="HLA"
        ),
        _row_from_record(
            "H2-D*d", h2d, gene="D", mhc_class="I", chain="alpha", species="Mus musculus (Mouse)", species_category="murine", species_prefix="H2"
        ),
        _row_from_record(
            "HLA-DRA*01:01", dra, gene="DRA", mhc_class="II", chain="alpha", species="Homo sapiens", species_category="human", species_prefix="HLA"
        ),
        _row_from_record(
            "HLA-DRB1*01:01", drb, gene="DRB1", mhc_class="II", chain="beta", species="Homo sapiens", species_category="human", species_prefix="HLA"
        ),
        _row_from_record(
            "BoLA-DRA*001:01",
            bola_dra,
            gene="DRA",
            mhc_class="II",
            chain="alpha",
            species="Bos sp.",
            species_category="ungulate",
            species_prefix="BoLA",
        ),
        _row_from_record(
            "BoLA-DRB3*010:06",
            bola_drb,
            gene="DRB3",
            mhc_class="II",
            chain="beta",
            species="Bos sp.",
            species_category="ungulate",
            species_prefix="BoLA",
        ),
        _row_from_record(
            "BoLA-DRB3*001:01",
            bola_drb,
            gene="DRB3",
            mhc_class="II",
            chain="beta",
            species="Bos sp.",
            species_category="ungulate",
            species_prefix="BoLA",
            drop_ig=True,
        ),
        _row_from_record(
            "DLA-12*001:01", dla12, gene="12", mhc_class="I", chain="alpha", species="Canis sp.", species_category="carnivore", species_prefix="DLA"
        ),
        _row_from_record(
            "DLA-88*501:01",
            dla12,
            gene="88",
            mhc_class="I",
            chain="alpha",
            species="Canis sp.",
            species_category="carnivore",
            species_prefix="DLA",
            drop_ig=True,
        ),
    ]
    return AlleleCatalog.from_rows(rows)


def test_exact_class_i_and_class_ii_ectodomains(sample_catalog: AlleleCatalog):
    rec = sample_catalog.resolve_ectodomain("HLA-A*02:01")
    assert isinstance(rec, EctodomainRecord)
    assert rec.mhc_class == "I"
    assert rec.is_complete
    assert rec.stalk_source == "exact"
    assert rec.stalk1_source == "exact"
    assert rec.stalk2_source == "exact"
    assert rec.stalk1_allele == "HLA-A*02:01"
    assert rec.stalk2_allele == "B2M_human"
    human_b2m = lookup_b2m("human")
    assert human_b2m is not None
    assert rec.stalk2 == human_b2m.mature_sequence
    assert rec.as_tuple == (rec.groove1, rec.groove2, rec.stalk1, rec.stalk2)

    # Class II single DRB1 -> auto-paired with DRA*01:01
    c2 = sample_catalog.resolve_ectodomain("HLA-DRB1*01:01")
    assert c2.mhc_class == "II"
    assert c2.is_complete
    assert c2.allele == "HLA-DRA*01:01/HLA-DRB1*01:01"
    assert c2.stalk_source == "exact"
    assert c2.stalk1_source == "exact"
    assert c2.stalk2_source == "exact"


def test_mutant_wt_parent_fallback_and_bare_inline_syntax(sample_catalog: AlleleCatalog):
    wt = sample_catalog.resolve_ectodomain("HLA-B*08:01")
    assert wt.groove1[75] == "E"

    # Default stalk_fallback=False is strictly opt-in (exact only)
    strict = sample_catalog.resolve_ectodomain("HLA-B*08:01 E76C")
    assert strict.groove1[75] == "C"
    assert strict.stalk1 == ""
    assert strict.stalk1_source == "missing"
    assert strict.stalk_source == "missing"
    assert not strict.is_complete
    assert strict.mutations == ("E76C",)

    # Opt-in wt_parent restores stalk1 from WT parent with explicit provenance
    for query in ("HLA-B*08:01 E76C", "HLA-B*08:01 E76C mutant"):
        mut = sample_catalog.resolve_ectodomain(query, stalk_fallback="wt_parent")
        assert mut.is_complete
        assert mut.groove1[75] == "C"
        assert mut.stalk1 == wt.stalk1
        assert mut.stalk1_source == "wt_parent"
        assert mut.stalk2_source == "exact"
        assert mut.stalk_source == "wt_parent"
        assert mut.stalk1_allele == "HLA-B*08:01"
        assert mut.mutations == ("E76C",)

    # Stalk-domain mutation (CD8-binding loop D227K) propagates into stalk1
    wt_a2 = sample_catalog.resolve_ectodomain("HLA-A*02:01")
    mut_a2 = sample_catalog.resolve_ectodomain("HLA-A*02:01 D227K", stalk_fallback=True)
    assert mut_a2.groove1 == wt_a2.groove1 and mut_a2.groove2 == wt_a2.groove2
    diffs = [(i, a, b) for i, (a, b) in enumerate(zip(wt_a2.stalk1, mut_a2.stalk1)) if a != b]
    assert diffs == [(43, "D", "K")]
    assert mut_a2.stalk1_source == "wt_parent"


def test_gene_consensus_and_species_consensus_fallbacks(sample_catalog: AlleleCatalog):
    a02_wt = sample_catalog.resolve_ectodomain("HLA-A*02:01")

    # Exon-2/3-only Class I HLA-A*02:50 -> gene_consensus from HLA-A
    strict = sample_catalog.resolve_ectodomain("HLA-A*02:50")
    assert strict.stalk1 == "" and strict.stalk_source == "missing"
    assert sample_catalog.resolve_ectodomain("HLA-A*02:50", stalk_fallback="wt_parent").stalk_source == "missing"

    cons = sample_catalog.resolve_ectodomain("HLA-A*02:50", stalk_fallback="gene_consensus")
    assert cons.is_complete
    assert cons.stalk1 == a02_wt.stalk1
    assert cons.stalk1_source == "gene_consensus"
    assert cons.stalk1_allele == "HLA-A"
    assert cons.stalk_source == "gene_consensus"

    # Partial Class II BoLA-DRB3*001:01 -> exact BoLA-DRA stalk1 + gene_consensus BoLA-DRB3 stalk2
    bola_strict = sample_catalog.resolve_ectodomain("BoLA-DRB3*001:01")
    assert bola_strict.stalk1_source == "exact"
    assert bola_strict.stalk2_source == "missing"
    assert bola_strict.stalk_source == "missing"

    bola_cons = sample_catalog.resolve_ectodomain("BoLA-DRB3*001:01", stalk_fallback="gene_consensus")
    assert bola_cons.is_complete
    assert bola_cons.stalk1_source == "exact"
    assert bola_cons.stalk2_source == "gene_consensus"
    assert bola_cons.stalk2_allele == "BoLA-DRB3"
    assert bola_cons.stalk_source == "gene_consensus"
    assert bola_cons.species == "Bos taurus"

    # Locus with 0 full-length entries (DLA-88*501:01) -> species_consensus from DLA-12 + dog B2M via Canis sp.
    dla_gene = sample_catalog.resolve_ectodomain("DLA-88*501:01", stalk_fallback="gene_consensus")
    assert dla_gene.stalk1_source == "missing"
    assert dla_gene.stalk2_source == "exact"
    assert dla_gene.stalk2_allele == "B2M_dog"

    dla_full = sample_catalog.resolve_ectodomain("DLA-88*501:01", stalk_fallback=True)
    assert dla_full.is_complete
    assert dla_full.stalk1_source == "species_consensus"
    assert dla_full.stalk2_source == "exact"
    assert dla_full.stalk_source == "species_consensus"
    assert dla_full.species == "Canis lupus familiaris"


def test_chimeric_overrides_aad_hhd_and_raw_sequence(sample_catalog: AlleleCatalog):
    a02 = sample_catalog.resolve_ectodomain("HLA-A*02:01")
    h2dd = sample_catalog.resolve_ectodomain("H-2-Dd")
    mouse_b2m = lookup_b2m("mouse")
    human_b2m = lookup_b2m("human")
    assert mouse_b2m is not None and human_b2m is not None

    # AAD transgenic chimera: HLA-A2 groove + H-2-Dd alpha3 + mouse B2M
    aad = sample_catalog.resolve_ectodomain("HLA-A*02:01", stalk1="H-2-Dd", b2m_species="mouse")
    assert aad.is_complete
    assert aad.groove1 == a02.groove1
    assert aad.groove2 == a02.groove2
    assert aad.stalk1 == h2dd.stalk1
    assert aad.stalk2 == mouse_b2m.mature_sequence
    assert aad.stalk1_source == "override"
    assert aad.stalk2_source == "override"
    assert aad.stalk_source == "override"
    assert aad.stalk1_allele == "H2-D*d"
    assert aad.stalk2_allele == "B2M_mouse"

    # HHD transgenic chimera: HLA-A2 groove + H-2-Dd alpha3 + human B2M
    hhd = sample_catalog.resolve_ectodomain("HLA-A*02:01", stalk1="H-2-Dd", b2m_species="human")
    assert hhd.stalk1 == h2dd.stalk1
    assert hhd.stalk2 == human_b2m.mature_sequence
    assert hhd.stalk2_allele == "B2M_human"

    # Raw sequence override
    custom_stalk = "A" * 95
    raw_override = sample_catalog.resolve_ectodomain("HLA-A*02:01", stalk1=custom_stalk)
    assert raw_override.stalk1 == custom_stalk
    assert raw_override.stalk1_source == "override"
    assert raw_override.stalk1_allele == "custom_sequence"
    assert raw_override.stalk_source == "override"


def test_ectodomain_validation_errors(sample_catalog: AlleleCatalog):
    with pytest.raises(ValueError, match="only valid for MHC Class I"):
        sample_catalog.resolve_ectodomain("HLA-DRB1*01:01", b2m_species="mouse")

    with pytest.raises(ValueError, match="either b2m_species or stalk2"):
        sample_catalog.resolve_ectodomain("HLA-A*02:01", b2m_species="mouse", stalk2="human")

    with pytest.raises(ValueError, match="Unsupported stalk_fallback"):
        sample_catalog.resolve_ectodomain("HLA-A*02:01", stalk_fallback="bogus")

    with pytest.raises(KeyError):
        sample_catalog.resolve_ectodomain("HLA-A*99:99")


def test_top_level_resolve_ectodomain_wrapper(sample_catalog: AlleleCatalog, tmp_path):
    csv_path = tmp_path / "mhc-full-seqs.csv"
    dicts = sample_catalog.to_dicts()
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(dicts[0].keys()))
        writer.writeheader()
        writer.writerows(dicts)

    rec = mhcseqs.resolve_ectodomain("HLA-A*02:50", stalk_fallback=True, search_dir=str(tmp_path))
    assert rec.is_complete
    assert rec.stalk_source == "gene_consensus"
    assert rec.to_dict()["is_complete"] is True


def test_myotis_lucifugus_b67_wild_type_ectodomain(tmp_path):
    """Wang et al. (2024), PDB 8HSM chain A, with species-matched B2M (#279)."""
    from mhcseqs.pipeline import RAW_FIELDS, build_full_seqs, load_curated_genbank_references

    allele = "MyotisLucifugus-B*67:01"
    raw = next(r for r in load_curated_genbank_references() if r["two_field_allele"] == allele)
    raw_path = tmp_path / "raw.csv"
    with raw_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=RAW_FIELDS)
        writer.writeheader()
        writer.writerow(raw)
    full_path = tmp_path / "mhc-full-seqs.csv"
    build_full_seqs(raw_path, full_path)
    catalog = AlleleCatalog.from_csv(full_path)
    entry = catalog.get(allele)
    assert entry is not None and entry.source_id == "XP_006107180.2"
    assert entry.species == "Myotis lucifugus" and entry.mature_start == 24
    assert catalog.get("Mylu-B*67:01") == catalog.get("XP_006107180.2") == entry

    rec = catalog.resolve_ectodomain(allele)
    assert rec.is_complete and rec.stalk_source == "exact"
    assert tuple(map(len, rec.as_tuple)) == (95, 93, 95, 99)
    assert rec.groove1[51:56] == "MQQPW"  # Wild type, absent in the deletion construct
    assert rec.groove1 + rec.groove2 + rec.stalk1 == entry.sequence[24:307]
    assert rec.stalk2_allele == "B2M_myotis_lucifugus"
    assert rec.stalk2 == mhcseqs.get_b2m_sequence("Myotis lucifugus")

    # The experimental complex used Pteropus alecto B2M (8HSM chain B).
    complex_8hsm = catalog.resolve_ectodomain(allele, b2m_species="Pteropus alecto")
    assert complex_8hsm.as_tuple[:3] == rec.as_tuple[:3]
    assert complex_8hsm.stalk2_source == "override"
    assert complex_8hsm.stalk2_allele == "B2M_pteropus_alecto"
    assert len(complex_8hsm.stalk2) == 98


def test_curated_full_length_bola_drb3_and_dla88_replace_ipd_fragments(tmp_path, monkeypatch):
    """Issue #259 follow-up: full-length BoLA-DRB3*001:01/002:01/011:01/012:01 and DLA-88*501:01 replace partial/deleted IPD fragments."""
    from mhcseqs.pipeline import build_raw_index, load_curated_genbank_references, parse_domain_record

    curated = {r["two_field_allele"]: r for r in load_curated_genbank_references()}
    expected_ig = {
        "BoLA-DRB3*001:01": ("Q8MHP0", 99),
        "BoLA-DRB3*002:01": ("A0A873AHY0", 99),
        "BoLA-DRB3*011:01": ("A0A8T9EEP0", 99),
        "BoLA-DRB3*012:01": ("Q9TVC5", 99),
        "DLA-88*501:01": ("A0A6S4Q314", 95),
    }
    for allele, (acc, ig_len) in expected_ig.items():
        row = curated[allele]
        assert row["source_id"] == acc
        dom = parse_domain_record(
            row["sequence"],
            mhc_class=row["mhc_class"],
            gene=row["gene"],
            allele=allele,
            chain=row["chain"],
            species=row["species"],
        )
        assert dom is not None and dom.ok and dom.status == "ok"
        assert dom.ig_domain_len == ig_len

    # Verify build_raw_index replaces the 183-aa BoLA-DRB3*001:01 (35-aa beta2 internal deletion)
    # and 182-aa DLA-88*501:01 IPD fragments with the curated full-length UniProt sequences.
    fasta = tmp_path / "ipd_partial.fasta"
    fasta.write_text(
        ">IPD:BOLA03100 BoLA-DRB3*001:01 183 bp\n"
        "HFLEYSKSECHFFNGTERVRFLDRYYTNGEETVRFDSDWGEFRAVTELGRQDAEYWNSQKDFLEEKRAEVDRVCRHNYGGMESFTVQR"
        "RVEPTVTVYPAKTQPLQHHNLLVCSVNGFYPGHIEVRWFRNAHEEEAVDHPSRTSPITVEWRARSDSAQSKMMSGVGGFVLGLLFLAVGLFIYFR\n"
        ">IPD:DLA08108 DLA-88*501:01 182 bp\n" + curated["DLA-88*501:01"]["sequence"][24:206] + "\n",
        encoding="utf-8",
    )
    monkeypatch.setattr("mhcseqs.pipeline.load_b2m_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_mouse_h2_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_rat_rt1_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_diverse_mhc_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_genbank_saha_references", lambda: [])

    out_csv = tmp_path / "raw.csv"
    stats = build_raw_index([(fasta, "ipd_mhc")], out_csv)
    assert stats["replaced"] == 2
    by_allele = {r["two_field_allele"]: r for r in csv.DictReader(out_csv.open(encoding="utf-8"))}
    assert by_allele["BoLA-DRB3*001:01"]["source_id"] == "Q8MHP0"
    assert int(by_allele["BoLA-DRB3*001:01"]["seq_len"]) == 266
    assert by_allele["DLA-88*501:01"]["source_id"] == "A0A6S4Q314"
    assert int(by_allele["DLA-88*501:01"]["seq_len"]) == 362

    # With DLA-88*501:01 full-length, partial DLA-88*508:01 resolves via exact DLA-88 gene_consensus
    dla_dom = parse_domain_record(
        curated["DLA-88*501:01"]["sequence"],
        mhc_class="I",
        gene="88",
        allele="DLA-88*501:01",
        chain="alpha",
        species="Canis sp.",
    )
    assert dla_dom is not None
    cat = AlleleCatalog.from_rows(
        [
            _row_from_record(
                "DLA-88*501:01",
                dla_dom,
                gene="88",
                mhc_class="I",
                chain="alpha",
                species="Canis sp.",
                species_category="carnivore",
                species_prefix="DLA",
            ),
            _row_from_record(
                "DLA-88*508:01",
                dla_dom,
                gene="88",
                mhc_class="I",
                chain="alpha",
                species="Canis sp.",
                species_category="carnivore",
                species_prefix="DLA",
                drop_ig=True,
            ),
        ]
    )
    ecto = cat.resolve_ectodomain("DLA-88*508:01", stalk_fallback="gene_consensus")
    assert ecto.is_complete
    assert ecto.stalk1_source == "gene_consensus"
    assert ecto.stalk1_allele == "DLA-88"
    assert ecto.stalk2_source == "exact"
    assert ecto.stalk2_allele == "B2M_dog"


def test_issue_268_saha_cagi_and_h2_ab_four_domain_ectodomain_resolution():
    """Issue #268: 4-domain resolution for marsupial Saha-*, teleost Carassius gibelio, and mouse H2-Ab shorthand."""
    from mhcseqs.b2m import lookup_b2m
    from mhcseqs.imgt import align_groove_to_imgt
    from mhcseqs.imgt_c_domain import IMGT_C_DOMAIN_SLOTS
    from mhcseqs.pipeline import load_curated_genbank_references, load_mouse_h2_references, parse_domain_record

    curated = load_curated_genbank_references() + load_mouse_h2_references()
    rows = []
    for raw in curated:
        tfa = raw["two_field_allele"]
        if not (tfa.startswith(("Saha-", "CarassiusGibelio-", "Cagi-")) or tfa in ("H2-Aa*b", "H2-Ab1*b")):
            continue
        dom = parse_domain_record(
            raw["sequence"],
            mhc_class=raw["mhc_class"],
            gene=raw["gene"],
            allele=tfa,
            chain=raw["chain"],
            species=raw["species"],
        )
        assert dom is not None and dom.ok, f"Failed to parse {tfa}: {dom}"
        rows.append(
            _row_from_record(
                tfa,
                dom,
                gene=raw["gene"],
                mhc_class=raw["mhc_class"],
                chain=raw["chain"],
                species=raw["species"],
                species_category=raw["species_category"],
                species_prefix=raw["species_prefix"],
            )
        )

    cat = AlleleCatalog.from_rows(rows)

    # 1. Marsupial Sarcophilus harrisii Class I (exact full-length loci + Saha-UC*27:01 via gene_consensus stalk)
    for exact_saha in ("Saha-UA*35:01", "Saha-UB*90:01", "Saha-UC*01:01", "Saha-UD*32:01", "Saha-UK", "Saha-UM"):
        rec = cat.resolve_ectodomain(exact_saha)
        assert rec.is_complete, f"{exact_saha} incomplete"
        assert rec.mhc_class == "I"
        assert rec.stalk_source == "exact"
        assert rec.stalk2_allele == "B2M_sarcophilus_harrisii"
        aln = rec.align()
        assert len(aln.pan_class_fixed_seq) == 401
        assert aln.stalk.b2m_alpha2 is not None and aln.stalk.b2m_alpha2.fixed_slot_to_aa["23"] == "C"
        assert aln.stalk.alpha3_beta2 is not None and aln.stalk.alpha3_beta2.fixed_slot_to_aa["104"] == "C"

    uc27 = cat.resolve_ectodomain("Saha-UC*27:01", stalk_fallback="gene_consensus")
    assert uc27.is_complete
    assert uc27.stalk1_source == "gene_consensus"
    assert uc27.stalk2_source == "exact"
    assert uc27.stalk2_allele == "B2M_sarcophilus_harrisii"
    assert align_groove_to_imgt(uc27.groove1, uc27.groove2, mhc_class="auto").mhc_class == "I"

    # 2. Teleost Carassius gibelio Class II (explicit pairs AND cognate single-locus queries)
    c23_idx = IMGT_C_DOMAIN_SLOTS.index("23")
    c104_idx = IMGT_C_DOMAIN_SLOTS.index("104")
    for query in ("Cagi-DDA/DDB", "Cagi-DFA/DFB", "Cagi-DAA/DAB", "Cagi-DHA/DHB", "Cagi-DDA", "Cagi-DFA", "Cagi-DDB", "Cagi-DFB"):
        rec = cat.resolve_ectodomain(query)
        assert rec.is_complete, f"{query} incomplete"
        assert rec.mhc_class == "II"
        assert rec.stalk_source == "exact"
        aln = rec.align()
        assert len(aln.pan_class_fixed_seq) == 401
        assert aln.stalk.b2m_alpha2 is not None and aln.stalk.b2m_alpha2.fixed_seq[c23_idx] == "C"
        assert aln.stalk.b2m_alpha2.fixed_seq[c104_idx] == "C"
        assert aln.stalk.alpha3_beta2 is not None and aln.stalk.alpha3_beta2.fixed_seq[c23_idx] == "C"
        assert aln.stalk.alpha3_beta2.fixed_seq[c104_idx] == "C"
        assert align_groove_to_imgt(rec.groove1, rec.groove2, mhc_class="auto").mhc_class == "II"

    # Curated Carassius gibelio B2M
    for b2m_q in ("Carassius gibelio", "gibel carp", "Cagi"):
        b2m_rec = lookup_b2m(b2m_q)
        assert b2m_rec is not None and b2m_rec.uniprot_accession == "XP_052418418.1"

    # 3. Mouse Class II shorthand H2-Ab (and H-2-Ab) resolves identically to H2-IAb
    iab = cat.resolve_ectodomain("H2-IAb")
    for alias in ("H2-Ab", "H-2-Ab", "H-2Ab"):
        rec = cat.resolve_ectodomain(alias)
        assert rec.is_complete
        assert rec.as_tuple == iab.as_tuple
        assert rec.allele == iab.allele
        assert cat.align_pan_class(alias).pan_class_fixed_seq == cat.align_pan_class("H2-IAb").pan_class_fixed_seq

    # H2-Ab shorthand preserves explicit mutations
    mut_rec = cat.resolve_ectodomain("H2-Ab", mutations="I67F")
    assert mut_rec.mutations == ("I67F",)
    assert mut_rec.groove2[66] == "F"

    # Inline mutation on a single Class II alpha allele (cognate tandem locus)
    # must mark alpha_is_mutant (stalk1), not beta_is_mutant (stalk2).
    dda_wt = cat.resolve_ectodomain("Cagi-DDA")
    pos10_aa = dda_wt.groove1[9]
    alt_aa = "A" if pos10_aa != "A" else "G"
    mut_tok = f"{pos10_aa}10{alt_aa}"

    dda_mut_exact = cat.resolve_ectodomain(f"Cagi-DDA {mut_tok}", stalk_fallback=False)
    assert dda_mut_exact.mutations == (mut_tok,)
    assert dda_mut_exact.groove1[9] == alt_aa
    assert dda_mut_exact.stalk1 == ""
    assert dda_mut_exact.stalk1_source == "missing"
    assert dda_mut_exact.stalk2 == dda_wt.stalk2
    assert dda_mut_exact.stalk2_source == "exact"

    dda_mut_wt = cat.resolve_ectodomain(f"Cagi-DDA {mut_tok}", stalk_fallback="wt_parent")
    assert dda_mut_wt.stalk1 == dda_wt.stalk1
    assert dda_mut_wt.stalk1_source == "wt_parent"
    assert dda_mut_wt.stalk2 == dda_wt.stalk2
    assert dda_mut_wt.stalk2_source == "exact"

    # Non-human slash pair with species-omitted beta mutation tracks provenance and enforces stalk_fallback=False
    ddb_wt = cat.resolve_ectodomain("Cagi-DDA/DDB")
    beta_pos11 = ddb_wt.groove2[10]
    beta_alt = "A" if beta_pos11 != "A" else "G"
    beta_mut = f"{beta_pos11}11{beta_alt}"
    cagi_pair_mut = cat.resolve_ectodomain(f"Cagi-DDA/DDB {beta_mut} mutant", stalk_fallback=False)
    assert cagi_pair_mut.groove2[10] == beta_alt
    assert cagi_pair_mut.mutations == (beta_mut,)
    assert cagi_pair_mut.stalk2 == ""
    assert cagi_pair_mut.stalk2_source == "missing"
    assert cagi_pair_mut.stalk_source == "missing"

    # Cognate beta-filtered alignment works in both region="groove" and region="ectodomain"
    beta_grooves = list(cat.iter_aligned(region="groove", species="Carassius gibelio", chain="beta"))
    assert len(beta_grooves) >= 1
    assert all(len(r["groove_aligned"]) == 201 for r in beta_grooves)
    assert all(len(r["groove_surface_aligned"]) == 100 for r in beta_grooves)
    assert all(len(r["binding_groove_aligned"]) == 87 for r in beta_grooves)
    assert all(len(r["groove_core_aligned"]) == 72 for r in beta_grooves)
    assert all(len(r["pocket_aligned"]) == 46 for r in beta_grooves)
    beta_ectos = list(cat.iter_aligned(region="ectodomain", species="Carassius gibelio", chain="beta"))
    assert len(beta_ectos) >= 1
    assert all(len(r["ectodomain_aligned"]) == 401 for r in beta_ectos)


def test_ectodomain_bugfixes_consensus_fragments_mutations_and_override_validation(sample_catalog: AlleleCatalog):
    """Regression checks for consensus fragment filtering, mutation normalization, and override domain checks."""
    from mhcseqs.catalog import CatalogEntry

    # 1. Consensus index ignores short fragment stubs (<70 aa) even when far more frequent than full-length Ig domains
    a02 = sample_catalog.get("HLA-A*02:01")
    assert a02 is not None
    stub_rows = [
        {
            **a02.to_dict(),
            "two_field_allele": f"HLA-A*99:{i:02d}",
            "representative_allele": f"HLA-A*99:{i:02d}",
            "ig_domain": a02.ig_domain[:16],
            "ig_domain_len": "16",
        }
        for i in range(1, 15)
    ]
    partial_target = {
        **a02.to_dict(),
        "two_field_allele": "HLA-A*02:99",
        "representative_allele": "HLA-A*02:99",
        "ig_domain": "",
        "ig_domain_len": "0",
    }
    frag_cat = AlleleCatalog.from_rows([a02.to_dict(), *stub_rows, partial_target])
    resolved = frag_cat.resolve_ectodomain("HLA-A*02:99", stalk_fallback="gene_consensus")
    assert resolved.stalk1 == a02.ig_domain
    assert len(resolved.stalk1) >= 85

    # 2. Empty/whitespace mutations are no-ops; bytes raises TypeError; list/lowercase/2-tuple mutations normalize cleanly
    wt = sample_catalog.resolve_ectodomain("HLA-A*02:01")
    assert sample_catalog.resolve_ectodomain("HLA-A*02:01", mutations="").mutations == ()
    assert sample_catalog.resolve_ectodomain("HLA-A*02:01", mutations="   ").mutations == ()
    with pytest.raises(TypeError, match="mutations"):
        sample_catalog.resolve_ectodomain("HLA-A*02:01", mutations=b"K66A")  # type: ignore[arg-type]
    assert sample_catalog.resolve_ectodomain("HLA-A*02:01", mutations="k66a").mutations == ("K66A",)
    assert sample_catalog.resolve_ectodomain("HLA-A*02:01", mutations=[[66, "K", "A"]]).mutations == ("K66A",)
    assert sample_catalog.resolve_ectodomain("HLA-A*02:01", mutations=[(66, "A")]).mutations == ("K66A",)
    assert wt.groove1[65] == "K"

    # 3. Override domain compatibility & lowercase b2m chain handling
    with pytest.raises(ValueError, match="non-B2M"):
        sample_catalog.resolve_ectodomain("HLA-A*02:01", stalk2="HLA-A*02:01")
    b2m_cat = AlleleCatalog(
        (
            a02,
            CatalogEntry(
                two_field_allele="B2M_lower",
                representative_allele="B2M_lower",
                gene="B2M",
                mhc_class="I",
                chain="b2m",
                species="Homo sapiens",
                species_category="human",
                mature_sequence=wt.stalk2,
            ),
        )
    )
    with pytest.raises(ValueError, match="4-domain MHC ectodomain"):
        b2m_cat.resolve_ectodomain("B2M_lower")
    with pytest.raises(ValueError, match="B2M chain"):
        b2m_cat.resolve_ectodomain("HLA-A*02:01", stalk1="B2M_lower")
    over_b2m = b2m_cat.resolve_ectodomain("HLA-A*02:01", stalk2="B2M_lower")
    assert over_b2m.stalk2 == wt.stalk2 and over_b2m.stalk2_source == "override"
