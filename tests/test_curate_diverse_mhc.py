import csv
from pathlib import Path

from scripts.curate_diverse_mhc import (
    canonicalize_gene_species_alias,
    classify_mhc,
    curate_row,
    normalize_gene,
    resolve_gene_annotation,
)

ROOT = Path(__file__).resolve().parent.parent


def _load_mouse_class_i_sequence() -> str:
    with open(ROOT / "mhcseqs" / "mouse_h2_sequences.csv", "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["mhc_class"] == "I":
                return row["sequence"]
    raise AssertionError("expected a mouse class I sequence")


def _load_b2m_sequence() -> str:
    with open(ROOT / "mhcseqs" / "b2m_sequences.csv", "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            return row["sequence"]
    raise AssertionError("expected a B2M sequence")


def test_resolve_gene_annotation_demotes_opaque_species_numbering():
    assert normalize_gene("Crpo94", "", "Crpo") == ("", False)
    assert normalize_gene("Crpo-Crpo94", "", "Crpo") == ("", False)
    assert resolve_gene_annotation("Crpo94", "", "Crpo") == ("", "Crpo94", "opaque_unassigned")
    assert resolve_gene_annotation("Crpo-Crpo94", "", "Crpo") == ("", "Crpo94", "opaque_unassigned")


def test_normalize_gene_fixes_lowercase_and_transferred_prefixes():
    assert normalize_gene("orni-dba", "", "Orni") == ("Orni-DBA", True)
    assert normalize_gene("hla-dqa1", "", "Xetr") == ("Xetr-DQA1", True)
    assert normalize_gene("HLADRB1 K3G42_000618", "", "Spto") == ("Spto-DRB1", True)
    # Transferred primate/model-organism prefixes on unrelated species
    assert normalize_gene("PATR-A", "", "Asme")[0] == "Asme-A"
    assert normalize_gene("POPY-E", "", "Asme")[0] == "Asme-E"
    assert normalize_gene("MAMU-DRA", "", "Lost") == ("Lost-DRA", True)
    assert normalize_gene("Mamu-DRA", "", "Eufi") == ("Eufi-DRA", True)
    assert normalize_gene("MAFA-A1", "", "Rhfe")[0] == "Rhfe-A1"
    assert normalize_gene("SLA-DQB1", "", "Acox") == ("Acox-DQB1", True)
    # GOGO on Gobio gobio is legitimate (prefix collision), not an artifact
    assert normalize_gene("Gogo-DAB1", "", "Gogo") == ("Gogo-DAB1", True)
    # Legitimate uses on the actual source species are preserved
    assert normalize_gene("MAMU-DRA", "", "Mamu") == ("Mamu-DRA", True)
    assert normalize_gene("PATR-A", "", "Patr")[0] == "Patr-A"


def test_normalize_gene_preserves_literature_prefixes():
    assert normalize_gene("PochUA", "", "Zhch") == ("Poch-UA", True)
    assert normalize_gene("Hyam_DAB1", "", "Hyam") == ("Hyam-DAB1", True)


def test_normalize_gene_detects_paper_specific_names():
    # Sea bass cDNA clone identifiers — Pass 1 splits on underscore,
    # gene part "a1" is not canonical MHC nomenclature
    assert normalize_gene("dila_a1", "", "Dila") == ("Dila-A1", False)
    # Species-specific M3 variants — Pass 3 fallback
    gene, canonical = normalize_gene("MumuTL", "", "Mumu")
    assert gene == "Mumu-TL" and not canonical
    # Serinus species-specific names — literature prefix differs from organism
    gene, canonical = normalize_gene("Secit", "", "Crci")
    assert not canonical
    # Canonical genes remain canonical
    assert normalize_gene("UA", "", "Sppu") == ("Sppu-UA", True)
    assert normalize_gene("DAB1*06", "", "Orni") == ("Orni-DAB1*06", True)
    # paper_specific status flows through resolve_gene_annotation
    assert resolve_gene_annotation("dila_a1", "", "Dila")[2] == "paper_specific"
    assert resolve_gene_annotation("UA", "", "Sppu")[2] == "ok"


def test_ortholog_transferred_detection():
    from scripts.curate_diverse_mhc import detect_ortholog_transfer

    # H2 names on non-mouse species → returns mhcgnomes prefix "H2"
    assert detect_ortholog_transfer("Asme-H2-AA", "Asme") == "H2"
    assert detect_ortholog_transfer("Mepo-H2-K1_0", "Mepo") == "H2"
    assert detect_ortholog_transfer("Lost-H2-EB1", "Lost") == "H2"
    # RT1 names on non-rat species
    assert detect_ortholog_transfer("Opha-RT1-B", "Opha") == "RT1"
    assert detect_ortholog_transfer("RT1-HA", "Caca") == "RT1"
    # Legitimate on actual mouse/rat (any species in genus) → None
    assert detect_ortholog_transfer("H2-K1", "Mumu") is None
    assert detect_ortholog_transfer("RT1-Ba", "Rano") is None
    assert detect_ortholog_transfer("H2-Eb", "Musp") is None
    assert detect_ortholog_transfer("H2-Eb", "Muco") is None  # Mus cookii
    assert detect_ortholog_transfer("RT1.Ba", "Rafu") is None  # Rattus fuscipes
    assert detect_ortholog_transfer("RT1.Ba", "Rale") is None  # Rattus leucopus


def test_canonicalize_gene_uses_full_binomial_but_preserves_gene_body():
    assert canonicalize_gene_species_alias("HLA-A*02:01", "Homo sapiens") == "HomoSapiens-A*02:01"
    assert canonicalize_gene_species_alias("Pste-DRA", "Pseudonaja textilis") == "PseudonajaTextilis-DRA"
    assert canonicalize_gene_species_alias("RT1.Ba", "Rattus norvegicus") == "RattusNorvegicus-Ba"
    assert canonicalize_gene_species_alias("H60a", "Mus musculus") == "MusMusculus-H60a"


def test_curate_row_rejects_non_mhc_region_gene():
    row = {
        "uniprot_accession": "TEST006",
        "gene_names": "Kdm5d",
        "protein_name": "MHC class I antigen-like protein",
        "organism": "Mus musculus",
        "organism_id": "10090",
        "is_fragment": "False",
        "source_group": "murine",
        "sequence": "A" * 120,
    }
    curated, stats = curate_row(row)
    assert curated is None
    assert stats["non_mhc_gene"] == 1


def test_curate_row_marks_ortholog_transferred():
    row = {
        "uniprot_accession": "TEST005",
        "gene_names": "H2-K1",
        "protein_name": "H-2 class I histocompatibility antigen, K-K alpha chain",
        "organism": "Merluccius polli",
        "organism_id": "999999",
        "is_fragment": "True",
        "source_group": "bony_fish",
        "sequence": _load_mouse_class_i_sequence(),
    }
    curated, stats = curate_row(row)
    assert curated is not None
    assert curated["gene"] == "~ortho:MerlucciusPolli|H2:H2-K1"
    assert curated["gene_status"] == "ortholog_transferred"


def test_curate_row_rescues_structurally_valid_class_i_without_gene():
    row = {
        "uniprot_accession": "TEST001",
        "gene_names": "",
        "protein_name": "MHC class I antigen",
        "organism": "Example species",
        "organism_id": "1",
        "is_fragment": "False",
        "source_group": "amphibian",
        "sequence": _load_mouse_class_i_sequence(),
    }
    curated, stats = curate_row(row)
    assert curated is not None
    assert curated["gene"] == ""
    assert curated["raw_gene_label"] == ""
    assert curated["gene_status"] == "missing"
    assert curated["mhc_class"] == "I"
    assert curated["chain"] == "alpha"
    assert stats["rescued_no_gene"] == 1
    assert curated["is_fragment"] == "False"
    del row["is_fragment"]
    without_status, _ = curate_row(row)
    assert without_status["is_fragment"] == ""


def test_curate_row_infers_b2m_from_protein_name():
    row = {
        "uniprot_accession": "TEST002",
        "gene_names": "",
        "protein_name": "Beta-2-microglobulin",
        "organism": "Example species",
        "organism_id": "1",
        "is_fragment": "False",
        "source_group": "amphibian",
        "sequence": _load_b2m_sequence(),
    }
    curated, stats = curate_row(row)
    assert curated is not None
    assert curated["gene"] == "B2M"
    assert curated["raw_gene_label"] == ""
    assert curated["gene_status"] == "inferred"
    assert curated["chain"] == "B2M"
    assert stats["kept"] == 1


def test_curate_row_preserves_opaque_label_without_promoting_it_to_gene():
    row = {
        "uniprot_accession": "TEST004",
        "gene_names": "Crpo94",
        "protein_name": "MHC class I antigen",
        "organism": "Crocodylus porosus",
        "organism_id": "8502",
        "is_fragment": "True",
        "source_group": "reptile_crocodylia",
        "sequence": "YFYTGVSDPGLDVPHFTAVGYVDDQQILCYNSEMRSPEPRGARVRAPSAHTCGTGNQVLAVLAVGISIQPGPLLYRYNQSQT",
    }
    curated, stats = curate_row(row)
    assert curated is not None
    assert curated["gene"] == ""
    assert curated["raw_gene_label"] == "Crpo94"
    assert curated["gene_status"] == "opaque_unassigned"
    assert stats["rescued_no_gene"] == 1
    assert stats["opaque_gene_label"] == 1


def test_classify_mhc_long_form_class_ii_names():
    """`H-2 class II histocompatibility antigen, ... alpha/beta chain` UniProt
    naming must not be misclassified as class I.

    Regression for a regex bug where `H-2 class I` (literal alternative in
    CLASS_I_PATTERN) matched the prefix of `H-2 class II ...` and short-
    circuited the alternation before CLASS_II_* patterns got a chance.
    """
    assert classify_mhc("H-2 class II histocompatibility antigen, E-S beta chain-like", "") == ("II", "beta")
    assert classify_mhc("H-2 class II histocompatibility antigen, A-U alpha chain-like", "") == ("II", "alpha")
    assert classify_mhc("H-2 class II histocompatibility antigen, I-A alpha chain", "H2-Aa") == ("II", "alpha")
    assert classify_mhc("H-2 class II histocompatibility antigen, I-E beta chain", "H2-Eb1") == ("II", "beta")


def test_classify_mhc_rejects_non_mhc_class_ii_labels():
    """Non-MHC proteins that happen to have "class II" in their description
    (e.g. "Class II amelogenin" - a dental protein) must not be classified
    as MHC. Require an MHC context token alongside the bare "class II" phrase.
    """
    assert classify_mhc("Amelogenin, Y isoform (Class II amelogenin)", "AMELY") is None
    assert classify_mhc("Amelogenin, Y isoform (Class II amelogenin)", "") is None
    # Positive controls: zebrafish mhc2d / MHCII gene tokens must still classify.
    mhc2_result = classify_mhc("Uncharacterized protein precursor", "mhc2d8.37a2")
    assert mhc2_result is not None and mhc2_result[0] == "II"
    mhcii_result = classify_mhc("Uncharacterized protein precursor", "MHCII zgc:101701")
    assert mhcii_result is not None and mhcii_result[0] == "II"


def test_classify_mhc_genuine_class_i_still_resolves():
    """Genuine class I names (HLA / H-2 / generic) must still classify as I."""
    assert classify_mhc("HLA class I histocompatibility antigen, A alpha chain", "HLA-A") == ("I", "alpha")
    assert classify_mhc("H-2 class I, histocompatibility antigen, K-d alpha chain", "H2-K1") == ("I", "alpha")
    assert classify_mhc("H-2 class I heavy chain", "H2-K1") == ("I", "alpha")
    assert classify_mhc("Class I histocompatibility antigen, F10 alpha chain-like", "") == ("I", "alpha")


def test_curate_row_still_rejects_unstructured_no_gene_sequence():
    row = {
        "uniprot_accession": "TEST003",
        "gene_names": "",
        "protein_name": "MHC class I antigen",
        "organism": "Example species",
        "organism_id": "1",
        "is_fragment": "False",
        "source_group": "amphibian",
        "sequence": "A" * 120,
    }
    curated, stats = curate_row(row)
    assert curated is None
    assert stats["no_gene"] == 1


def test_curate_row_issue_195_rejects_chimeric_fusion_lengths():
    """Issue #195: TrEMBL tandem-gene fusion chimeras (>560 aa Class I, >480 aa Class II) are pruned."""
    ci_chimera = {
        "uniprot_accession": "TEST_CI_CHIMERA",
        "gene_names": "UBA",
        "protein_name": "MHC class I antigen",
        "organism": "Silurus asotus",
        "organism_id": "30990",
        "is_fragment": "False",
        "source_group": "bony_fish",
        "sequence": "M" + "A" * 612,  # 613 aa > 560
    }
    curated, stats = curate_row(ci_chimera)
    assert curated is None
    assert stats["chimeric_too_long"] == 1

    cii_chimera = {
        "uniprot_accession": "TEST_CII_CHIMERA",
        "gene_names": "DAB",
        "protein_name": "MHC class II beta chain",
        "organism": "Fukomys damarensis",
        "organism_id": "885580",
        "is_fragment": "False",
        "source_group": "other_mammal",
        "sequence": "M" + "A" * 524,  # 525 aa > 480
    }
    curated2, stats2 = curate_row(cii_chimera)
    assert curated2 is None
    assert stats2["chimeric_too_long"] == 1

    elongated_ci = dict(ci_chimera, uniprot_accession="TEST_CI_OK", sequence="M" + "A" * 400)
    curated3, _ = curate_row(elongated_ci)
    assert curated3 is not None


def test_classify_mhc_issue_187_rodent_and_locus_class_ii_names():
    """Issue #187: H2-O/M/Mb/Eb and RT1.Ba UniProt titles must classify as Class II with chain."""
    assert classify_mhc("Histocompatibility 2, class II, locus Mb2", "") == ("II", "beta")
    assert classify_mhc("Histocompatibility 2, O region alpha locus", "LOC103748487") == ("II", "alpha")
    assert classify_mhc("H2-Mb1 beta chain", "H2-DMb1") == ("II", "beta")
    assert classify_mhc("MHC class II antigen", "RT1.Ba") == ("II", "alpha")
    assert classify_mhc("MHC class II", "H2-Eb") == ("II", "beta")
    assert classify_mhc("MHC class II antigen", "RLA-DQalpha") == ("II", "alpha")
    assert classify_mhc("HLA class II histocompatibility antigen, DR alpha chain", "LOC105999872") == ("II", "alpha")
    assert classify_mhc("HLA class II histocompatibility antigen, DM beta chain", "LOC105999888") == ("II", "beta")
