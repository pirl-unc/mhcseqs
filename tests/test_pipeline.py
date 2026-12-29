import csv
from pathlib import Path

import pytest

from mhcseqs.domain_parsing import AlleleRecord
from mhcseqs.pipeline import (
    FULL_FIELDS,
    FUNCTIONAL_GROOVE_STATUSES,
    RAW_FIELDS,
    ResolvedHeaderAllele,
    build_raw_index,
    emit_full_row,
    extract_source_id,
    header_tokens,
    infer_chain,
    load_b2m_references,
    load_curated_uniprot_allele_map,
    load_diverse_mhc_references,
    load_genbank_saha_references,
    load_mouse_h2_references,
    load_rat_rt1_references,
    looks_like_nucleotide,
    parse_diverse_gene_class,
    parse_domain_record,
    resolve_header_allele,
)


def test_looks_like_nucleotide_dna():
    assert looks_like_nucleotide("ACGTACGTACGT") is True


def test_looks_like_nucleotide_rna():
    assert looks_like_nucleotide("ACGUACGUACGU") is True


def test_looks_like_nucleotide_protein():
    assert looks_like_nucleotide("MKVLWAALLVTFLAGCQA") is False


def test_looks_like_nucleotide_ambiguous():
    # Pure ACGT with ambiguity codes
    assert looks_like_nucleotide("ACGTNWSMKRY") is True


def test_looks_like_nucleotide_empty():
    assert looks_like_nucleotide("") is False
    assert looks_like_nucleotide(None) is False


def test_looks_like_nucleotide_short_protein():
    # Short sequence with some overlap chars (A, C, G) but also protein-only chars
    assert looks_like_nucleotide("ACDEFGHIKLM") is False


def test_header_tokens_splits_delimiters():
    assert header_tokens("HLA-A*02:01:01:01 123 prot") == ["HLA-A*02:01:01:01", "123", "prot"]
    assert "A*02:01" in header_tokens("A*02:01 | some description | extra")
    assert header_tokens("") == []


def test_resolve_header_allele_picks_allele_over_bare_gene_word():
    """Header resolution delegates to mhcgnomes without prefix hacks (#95, #237)."""
    resolved = resolve_header_allele("a protein H-2-Kb 200 prot")
    assert resolved.allele_normalized == "H2-K*b"
    assert resolved.two_field_allele == "H2-K*b"
    assert resolved.gene == "K"
    assert resolved.species == "Mus musculus"
    assert resolved.species_prefix == "H2"
    assert resolved.allele_raw == "H-2-Kb"


def test_resolve_header_allele_marks_gene_level_pseudogenes():
    resolved = resolve_header_allele("HLA:HLA00001 H*01:01:01:01 365 bp")
    assert resolved.allele_normalized == "HLA-H*01:01:01:01"
    assert resolved.is_pseudogene is True
    assert resolved.is_null is False


def test_resolve_header_allele_raises_value_error_when_unparseable():
    with pytest.raises(ValueError, match="Failed to parse allele"):
        resolve_header_allele("unknown_header 123 prot")


def test_infer_chain_class_i():
    assert infer_chain("A", "I") == "alpha"
    assert infer_chain("B", "I") == "alpha"
    assert infer_chain("C", "I") == "alpha"


def test_infer_chain_class_ii_alpha():
    assert infer_chain("DRA", "II") == "alpha"
    assert infer_chain("DQA1", "II") == "alpha"
    assert infer_chain("DPA1", "II") == "alpha"


def test_infer_chain_class_ii_beta():
    assert infer_chain("DRB1", "II") == "beta"
    assert infer_chain("DQB1", "II") == "beta"
    assert infer_chain("DPB1", "II") == "beta"


def test_infer_chain_unknown():
    assert infer_chain("", "") == ""


def test_load_b2m_references():
    rows = load_b2m_references()
    assert len(rows) > 0
    first = rows[0]
    assert "allele_normalized" in first
    assert "sequence" in first
    assert "gene" in first
    assert first["gene"] == "B2M"
    assert first["chain"] == "B2M"
    assert first["mhc_class"] == "I"


def test_load_b2m_has_species():
    rows = load_b2m_references()
    species_keys = {r["allele_normalized"].replace("B2M_", "") for r in rows}
    assert "human" in species_keys
    assert "mouse" in species_keys


def test_load_b2m_preserves_curated_species_metadata():
    rows = load_b2m_references()
    sturgeon = next(r for r in rows if r["source_id"] == "Q9PRF8")
    assert sturgeon["species"] == "Acipenser baerii"
    assert sturgeon["species_category"] == "fish"
    assert sturgeon["species_prefix"] == "AcipenserBaerii"
    assert all(r["species_category"] for r in rows)


def test_raw_fields():
    assert isinstance(RAW_FIELDS, list)
    assert len(RAW_FIELDS) > 0
    assert "allele_raw" in RAW_FIELDS
    assert "sequence" in RAW_FIELDS
    assert "mhc_class" in RAW_FIELDS


def test_full_fields():
    assert isinstance(FULL_FIELDS, list)
    assert "two_field_allele" in FULL_FIELDS
    assert "representative_allele" in FULL_FIELDS
    assert "mature_sequence" in FULL_FIELDS
    assert "groove_status" in FULL_FIELDS
    assert "is_functional" in FULL_FIELDS
    # Groove columns merged into full fields
    assert "groove1" in FULL_FIELDS
    assert "groove2" in FULL_FIELDS
    assert "groove_seq" in FULL_FIELDS
    assert "ig_domain" in FULL_FIELDS
    assert "anchor_type" in FULL_FIELDS
    assert "domain_architecture" in FULL_FIELDS
    assert "domain_spans" in FULL_FIELDS


def test_functional_groove_statuses():
    assert "ok" in FUNCTIONAL_GROOVE_STATUSES
    assert "inferred_from_alpha3" in FUNCTIONAL_GROOVE_STATUSES
    assert "alpha1_only" in FUNCTIONAL_GROOVE_STATUSES
    assert "alpha2_only" in FUNCTIONAL_GROOVE_STATUSES
    assert "beta1_only_fallback" in FUNCTIONAL_GROOVE_STATUSES
    assert "fragment_fallback" in FUNCTIONAL_GROOVE_STATUSES
    assert "too_short" not in FUNCTIONAL_GROOVE_STATUSES
    assert "no_cys_pairs" not in FUNCTIONAL_GROOVE_STATUSES


def test_full_fields_does_not_include_raw_only_columns():
    """FULL_FIELDS should not include allele_raw, allele_normalized, or signal peptide columns."""
    assert "allele_raw" not in FULL_FIELDS
    assert "allele_normalized" not in FULL_FIELDS
    assert "has_signal_peptide" not in FULL_FIELDS
    assert "signal_peptide_seq" not in FULL_FIELDS


def test_source_id_in_all_field_lists():
    assert "source_id" in RAW_FIELDS
    assert "source_id" in FULL_FIELDS


def test_extract_source_id_imgt():
    assert extract_source_id("HLA:HLA00001 A*01:01:01:01 365 bp", "imgt") == "HLA00001"
    assert extract_source_id("HLA:HLA02169 A*01:01:01:02N 200 bp", "imgt") == "HLA02169"


def test_extract_source_id_ipd():
    assert extract_source_id("IPD-MHC:NHP00001 Aona-DQA1*27:01 73 bp", "ipd_mhc") == "NHP00001"


def test_extract_source_id_unknown():
    assert extract_source_id("some random header", "imgt") == ""
    assert extract_source_id("some random header", "other") == ""


def test_resolve_official_imgt_header_with_bare_hla_allele():
    result = resolve_header_allele("HLA:HLA00001 A*01:01:01:01 365 bp")
    assert result.allele_normalized == "HLA-A*01:01:01:01"
    assert result.two_field_allele == "HLA-A*01:01"
    assert result.gene == "A"
    assert result.mhc_class == "I"
    assert result.species == "Homo sapiens"
    assert result.species_prefix == "HLA"
    assert result.allele_raw == "A*01:01:01:01"
    assert result.is_null is False
    assert result.is_questionable is False
    assert result.is_pseudogene is False


def test_load_mouse_h2_references():
    rows = load_mouse_h2_references()
    assert len(rows) == 48
    genes = {r["gene"] for r in rows}
    assert {"K", "D", "L", "Q7", "T23", "Aa", "Ab1", "Ea", "Eb1"} <= genes


def test_fragment_provenance_round_trip(tmp_path, monkeypatch):
    """#308: keep source flags on both named and accession-based records."""
    from mhcseqs import AlleleCatalog, pipeline
    from mhcseqs.datafiles import open_text_file

    # Run the actual import, selection and catalog reader on small subsets.
    for attr, key, accessions in (
        ("_MOUSE_H2_CSV", "source_id", {"P14428", "Q31124", "P01901"}),
        ("_RAT_RT1_CSV", "source_id", {"Q95565", "P16391"}),
        ("_DIVERSE_MHC_CSV", "uniprot_accession", {"Q31124", "P20755", "Q95IT0"}),
        ("CURATED_GENBANK_CSV", "accession", {"QNS30797.1", "AQZ26559.1", "BAI44723.1", "A8W3P7"}),
    ):
        with open_text_file(getattr(pipeline, attr)) as handle:
            records = [r for r in csv.DictReader(handle) if r[key] in accessions]
        assert {r[key] for r in records} == accessions
        fixture = tmp_path / f"{attr}.csv"
        with fixture.open("w", newline="") as output:
            writer = csv.DictWriter(output, records[0].keys())
            writer.writeheader()
            writer.writerows(records)
        monkeypatch.setattr(pipeline, attr, fixture)
    # No explicit fragment field is available from an IPD FASTA.
    monkeypatch.setattr(pipeline, "_B2M_CSV", tmp_path / "no-b2m.csv")
    monkeypatch.setattr(pipeline, "GENBANK_SAHA_CSV", tmp_path / "no-saha.csv")
    fasta = Path(__file__).parent / "fixtures" / "NHP01927.fasta"
    raw, full = tmp_path / "raw.csv", tmp_path / "full.csv"
    build_raw_index([(fasta, "ipd_mhc")], raw)
    pipeline.build_full_seqs(raw, full)
    catalog = AlleleCatalog.from_csv(full)
    with raw.open() as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == len(catalog.entries) == 13
    for row in rows:
        accession = row["source_id"]
        entry = catalog.get(row["two_field_allele"])
        if accession == "NHP01927":
            assert row["source_is_fragment"] == ""
            assert entry.source == "ipd_mhc_cdna"
            continue
        expected = accession not in {"P01901", "P16391", "Q95IT0", "A8W3P7"}
        assert row["source_is_fragment"] == entry.source_is_fragment == str(expected)
        assert entry.is_questionable == expected
    assert len(catalog.get_all("Q31124")) == 2
    assert catalog.get("BAI44723.1").is_complete_groove
    assert not catalog.get("P14428").is_complete_groove


def test_unspecified_fragment_status_stays_unknown():
    from mhcseqs.pipeline import source_fragment_flag

    assert source_fragment_flag({}) == source_fragment_flag({"is_fragment": ""}) == ""
    with pytest.raises(ValueError, match="Q31124"):
        source_fragment_flag({"source_id": "Q31124", "is_fragment": "partial?"})


def test_ipd_deposits_complete_grooves_without_moving_observed_residues(tmp_path):
    """#312. Real IPD-MHC 3.17.0.0 fragments from the 2.68.1 raw catalog."""
    from mhcseqs import AlleleCatalog, netmhc_chain, pipeline
    from mhcseqs.datafiles import match_allele_row

    raw = Path(__file__).parent / "fixtures" / "ipd_mhc_fragments.csv"
    full = tmp_path / "full.csv"
    report = tmp_path / "report.txt"
    stats = pipeline.build_full_seqs(raw, full, report)
    catalog = AlleleCatalog.from_csv(full)
    assert stats["policy_deposited_translation"] == len(catalog) == 19
    assert catalog.get("BOLA03060").species == "Bos taurus"
    assert catalog.get("D37954.1").source_id == "BAA07171.1"
    assert match_allele_row(catalog.get("D37954.1").to_dict(), "BOLA03060")
    assert match_allele_row(catalog.get("BOLA03060").to_dict(), "D37954.1")
    assert catalog.get("NHP00629").nucleotide_id == "M60062.1"
    assert catalog.get("NHP00632").allele == "Mane-DRB*W002:02"
    assert AlleleCatalog.from_rows([catalog.get("BOLA03060").to_dict()]).get("D37954.1") == catalog.get("BAA07171.1")

    gains = {}
    with raw.open() as handle:
        for row in csv.DictReader(handle):
            original = row["sequence"]
            entry = catalog.get(row["source_id"])
            assert entry is catalog.get(row["two_field_allele"]) is catalog.get(entry.source_id)
            assert entry.registry_id == row["source_id"] and entry.source == "genbank"
            assert entry.protein_seq_selection == "deposited_translation"
            assert entry.source_is_fragment == "False" and entry.is_complete_groove
            assert entry.mature_start > 0 and original in entry.sequence
            groove = parse_domain_record(
                original, allele=entry.allele, gene=entry.gene, mhc_class=entry.mhc_class, chain=entry.chain, species=row["species"]
            )
            previous = AlleleCatalog.from_rows([emit_full_row(entry.allele, row, "unique", original, groove)]).entries[0]
            assert not previous.is_complete_groove
            assert previous.align_imgt().imgt_to_aa.items() <= entry.align_imgt().imgt_to_aa.items()
            chain = "heavy" if entry.mhc_class == "I" else entry.chain
            old = netmhc_chain(previous.mature_sequence, chain)
            new = netmhc_chain(entry.mature_sequence, chain)
            if entry.allele in {"Mane-DRB*W002:01", "Mane-DRB*W002:02"}:
                assert old[13] == new[13] == "-" and new.count("-") == 1 and "X" not in new
            else:
                assert "X" not in new and "-" not in new
            assert all(a == b or a in "X-" for a, b in zip(old, new, strict=True))
            gained = sum(a in "X-" and b not in "X-" for a, b in zip(old, new, strict=True))
            if gained:
                gains[entry.allele] = gained
    assert gains == {"BoLA-DQB*001:01": 3, "BoLA-DQB*010:01": 3, "BoLA-DQB*012:01": 3, "BoLA-DQB*013:01": 4, "Patr-DOB*01": 1}


def test_deposit_selection_requires_original_ipd_source_name_and_sequence():
    from mhcseqs.pipeline import deposited_translation, load_ipd_mhc_translations

    with (Path(__file__).parent / "fixtures" / "ipd_mhc_fragments.csv").open() as handle:
        row = next(r for r in csv.DictReader(handle) if r["source_id"] == "BOLA03060")
    translations = load_ipd_mhc_translations()
    for update in ({"source": "genbank"}, {"source_id": "BOLA03033"}, {"allele_normalized": "BoLA-DQB*001:01"}, {"sequence": row["sequence"][1:]}):
        assert deposited_translation(dict(row, **update), translations) is None
    invalid = dict(translations["BOLA03060"], sequence=translations["BOLA03033"]["sequence"])
    with pytest.raises(ValueError, match="BOLA03060"):
        deposited_translation(row, {"BOLA03060": invalid})


def test_fvb_h2_k1_and_mouse_accession_fragments_keep_separate_identities(tmp_path, diverse_mhc_reference_rows):
    from mhcseqs import AlleleCatalog, netmhc_chain, pipeline

    records = [r for r in pipeline.load_curated_genbank_references() if r["source_id"] == "ENSMUSP00205064455.1"]
    records.extend(r for r in load_mouse_h2_references() if r["source_id"] in {"P14428", "P03991"})
    records.extend(r for r in diverse_mhc_reference_rows if r["source_id"] in {"Q7TN03", "Q0WXH7", "Q8HWB2"})
    raw, full = tmp_path / "raw.csv", tmp_path / "full.csv"
    with raw.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, RAW_FIELDS)
        writer.writeheader()
        writer.writerows(records)
    pipeline.build_full_seqs(raw, full)
    catalog = AlleleCatalog.from_csv(full)
    fvb = catalog.get("H2-K*ensembl:ENSMUSP00205064455.1")
    assert fvb is catalog.get("ENSMUSP00205064455.1")
    assert fvb.source == "ensembl" and fvb.seq_len == 368 and fvb.is_complete_groove
    assert fvb.sequence == catalog.get("H2-K*w28").sequence
    assert fvb is not catalog.get("H2-K*w28")
    assert fvb.sequence[17:] == catalog.get("Q7TN03").sequence
    historical = catalog.get("H2-K*q")
    assert historical.source_id == "P14428" and not historical.is_complete_groove
    assert [(i, a, b) for i, (a, b) in enumerate(zip(historical.sequence, fvb.sequence[40:], strict=True), 1) if a != b] == [(14, "L", "F")]
    assert netmhc_chain(fvb.mature_sequence, "heavy") == netmhc_chain(catalog.get("Q7TN03").mature_sequence, "heavy")
    partial, complete = catalog.get("Q0WXH7"), catalog.get("Q8HWB2")
    assert partial.sequence in complete.sequence and (partial.seq_len, complete.seq_len) == (171, 354)
    assert not partial.is_complete_groove and complete.is_complete_groove


def test_q7b_matches_both_deposited_sources(diverse_mhc_reference_rows):
    """#310: the complete X03210 translation and P14429 both stop at 334."""
    from hashlib import sha256

    from mhcseqs.pipeline import uniprot_provenance

    named = next(r for r in load_mouse_h2_references() if r["two_field_allele"] == "H2-Q7*b")
    gene = next(r for r in diverse_mhc_reference_rows if r["source_id"] == "P14429")
    assert named["source_id"] == "P14429" and gene["two_field_allele"] == "H2-Q7"
    sequence = named["sequence"]
    assert len(sequence) == 334 and sequence == gene["sequence"]
    assert sha256(sequence.encode()).hexdigest() == "5c5fe5d45f130d60add0545f56b1894885f1d5e636b09a29dc039cf351d932a2"
    assert uniprot_provenance("uniprot", "P14429", sequence)["source_sequence_match"] == "exact"


def test_mouse_h2_class_i():
    rows = load_mouse_h2_references()
    class_i = [r for r in rows if r["mhc_class"] == "I"]
    assert len(class_i) == 16
    assert all(r["chain"] == "alpha" for r in class_i)
    alleles = {r["allele_normalized"] for r in class_i}
    assert {"H2-K*b", "H2-K*bm8", "H2-K*wm7", "H2-K*s", "H2-D*b", "H2-L*d", "H2-Q7*b", "H2-T23*a", "H2-T23*b"} <= alleles


def test_mouse_h2_class_ii():
    rows = load_mouse_h2_references()
    class_ii = [r for r in rows if r["mhc_class"] == "II"]
    assert len(class_ii) == 32
    alpha = [r for r in class_ii if r["chain"] == "alpha"]
    beta = [r for r in class_ii if r["chain"] == "beta"]
    assert len(alpha) == 14
    assert len(beta) == 18
    alleles = {r["allele_normalized"] for r in class_ii}
    assert {
        "H2-Ab1*g7",
        "H2-Ab1*u",
        "H2-Ea*j",
        "H2-Ea*k",
        "H2-Ea*p",
        "H2-Ea*r",
        "H2-Eb1*d",
        "H2-Eb1*g7",
        "H2-Eb1*p",
        "H2-Eb1*q",
        "H2-Eb1*r",
        "H2-Eb1*u",
    } <= alleles


def test_load_rat_rt1_references():
    rows = load_rat_rt1_references()
    assert len(rows) == 39
    by_allele = {r["allele_normalized"]: r for r in rows}
    for expected in (
        "Rano-A1*a",
        "Rano-A1*l",
        "Rano-A1*u",
        "Rano-A1*c",
        "Rano-A2*c",
        "Rano-A1*n",
        "Rano-A2*n",
        "Rano-Ba*l",
        "Rano-Bb*l",
        "Rano-Da*l",
        "Rano-Db1*l",
        "Rano-Ba*u",
        "Rano-Bb*u",
        "Rano-Da*u",
        "Rano-Db1*u",
        "Rano-Ba*n",
        "Rano-Bb*n",
        "Rano-Da*n",
        "Rano-Db1*n",
    ):
        assert expected in by_allele
        assert by_allele[expected]["species"] == "Rattus norvegicus"
        assert by_allele[expected]["species_prefix"] == "Rano"
        assert by_allele[expected]["source_id"]


def test_mouse_h2_has_source_id():
    rows = load_mouse_h2_references()
    assert all(r["source_id"] for r in rows)
    # Spot check known accessions
    by_allele = {r["allele_normalized"]: r for r in rows}
    assert by_allele["H2-K*b"]["source_id"] == "P01901"
    assert by_allele["H2-D*b"]["source_id"] == "P01899"
    assert by_allele["H2-Ab1*b"]["source_id"] == "P14483"


def test_mouse_h2_metadata():
    rows = load_mouse_h2_references()
    for r in rows:
        assert r["species"] == "Mus musculus"
        assert r["species_category"] == "murine"
        assert r["species_prefix"] == "H2"
        assert r["source"] == ("reconstructed" if r["two_field_allele"] == "H2-K*bm8" else "uniprot")


def test_b2m_has_source_id():
    rows = load_b2m_references()
    for r in rows:
        assert r.get("source_id"), f"B2M entry {r['allele_normalized']} missing source_id"
    human = [r for r in rows if "human" in r["allele_normalized"]]
    assert human[0]["source_id"] == "P61769"


@pytest.fixture(scope="module")
def diverse_mhc_reference_rows():
    return load_diverse_mhc_references()


def test_diverse_references_fall_back_to_curated_source_category(diverse_mhc_reference_rows):
    rows = diverse_mhc_reference_rows
    bank_vole = next(r for r in rows if r["source_id"] == "A0AAW0H7S0")
    assert bank_vole["species"] == "Myodes glareolus"
    assert bank_vole["species_category"] == "other_mammal"
    assert bank_vole["species_prefix"] == "MyodesGlareolus"
    assert all(r["species_category"] for r in rows)
    assert all(r["species_prefix"] for r in rows)


def test_diverse_references_include_felis_catus_and_curated_alleles(diverse_mhc_reference_rows):
    """Issues #117 and #119: FLA Class I heavy chains and named non-IPD reference alleles."""
    rows = diverse_mhc_reference_rows
    by_source_id = {r["source_id"]: r for r in rows}

    # Every curated UniProt accession must be present and mapped to a canonical two-field name
    curated_map = load_curated_uniprot_allele_map()
    assert len(curated_map) >= 20
    for acc in curated_map:
        assert acc in by_source_id, f"Curated accession {acc} missing from diverse_mhc_sequences.csv"
        row = by_source_id[acc]
        assert row["two_field_allele"] != acc
        assert row["species_prefix"]

    # Spot-check key benchmark alleles from #117, #119, and #237
    expected = {
        "Q95IT0": ("TrichosurusVulpecula-UB*01:01", "TrichosurusVulpecula", "other_mammal"),
        "A0A125R585": ("Ptal-N*01:01", "Ptal", "other_mammal"),
        "Q6I7L2": ("AnasPlatyrhynchos-UAA*01", "AnasPlatyrhynchos", "bird"),
        "A0A6M3RI17": ("AnasPlatyrhynchos-UAA*76", "AnasPlatyrhynchos", "bird"),
        "Q95482": ("FLA-E*003:01", "FLA", "carnivore"),
        "C6ZK69": ("FLA-K*007:01", "FLA", "carnivore"),
        "C6ZK72": ("FLA-E*018:01", "FLA", "carnivore"),
        "A0A7H1D3E9": ("FLA-E*001:01", "FLA", "carnivore"),
        "A0A516V164": ("FLA-E*005:01", "FLA", "carnivore"),
        "A0A7H1D3F5": ("FLA-K*012:02", "FLA", "carnivore"),
        "P01898": ("H2-Q10", "H2", "murine"),
        "P06339": ("H2-T23*b", "H2", "murine"),
        "P14429": ("H2-Q7", "H2", "murine"),
        "A0ZXL5": ("Gaga-BF1*21:01", "Gaga", "bird"),
    }
    for acc, (allele_canon, sp_prefix, sp_cat) in expected.items():
        row = by_source_id[acc]
        assert row["two_field_allele"] == allele_canon
        assert row["species_prefix"] == sp_prefix
        assert row["species_category"] == sp_cat
        parsed = parse_domain_record(
            row["sequence"],
            mhc_class=row["mhc_class"],
            gene=row["gene"],
            allele=row["two_field_allele"],
            chain=row["chain"],
            species=row["species"],
        )
        assert parsed is not None and parsed.ok and parsed.groove1 and parsed.groove2

    # Felis catus Class I heavy-chain coverage (#117)
    fla_ci = [r for r in rows if r["species_prefix"] == "FLA" and r["mhc_class"] == "I" and r["chain"] == "alpha"]
    assert len(fla_ci) >= 15

    # Curated chicken Class II alleles (#238, #237): monomorphic BLA + Hosomichi B-haplotype BLB1/BLB2
    expected_chicken_ii = {
        "Q4U5Z6": ("Gaga-BLA", "BLA", "alpha"),
        "B5BS98": ("Gaga-BLB1*02:01", "BLB1", "beta"),
        "B5BSA0": ("Gaga-BLB2*02:01", "BLB2", "beta"),
        "Q31410": ("Gaga-BLB2*12:01", "BLB2", "beta"),
        "Q4U5Z8": ("Gaga-BLB2*15:01", "BLB2", "beta"),
        "Q4U600": ("Gaga-BLB2*19:01", "BLB2", "beta"),
        "A5HUL2": ("Gaga-BLB1*21:01", "BLB1", "beta"),
        "A5HUL4": ("Gaga-BLB2*21:01", "BLB2", "beta"),
    }
    for acc, (allele_canon, gene_name, chain) in expected_chicken_ii.items():
        row = by_source_id[acc]
        assert row["two_field_allele"] == allele_canon
        assert row["gene"] == gene_name
        assert row["mhc_class"] == "II"
        assert row["chain"] == chain
        assert row["species"] == "Gallus gallus"
        assert row["species_prefix"] == "Gaga"
        assert row["species_category"] == "bird"
        parsed = parse_domain_record(
            row["sequence"],
            mhc_class=row["mhc_class"],
            gene=row["gene"],
            allele=row["two_field_allele"],
            chain=row["chain"],
            species=row["species"],
        )
        assert parsed is not None and parsed.ok
        if chain == "alpha":
            assert parsed.groove1 and not parsed.groove2
        else:
            assert parsed.groove2 and not parsed.groove1


def test_diverse_references_emit_roundtrippable_accessioned_alleles(diverse_mhc_reference_rows):
    """Issue #150: every UniProt row emits a unique, mhcgnomes-parseable identifier."""
    import mhcgnomes

    from mhcseqs.alleles import parse_allele_name

    rows = diverse_mhc_reference_rows
    by_source_id = {r["source_id"]: r for r in rows}

    # Spot-check gene-backed and gene-less AccessionedAllele rows
    shark = by_source_id["O46817"]
    assert shark["two_field_allele"] == "TriakisScyllium-UAA*uniprot:O46817"
    assert shark["allele_raw"] == "O46817"
    assert shark["source_id"] == "O46817"

    medaka = by_source_id["H2LR16"]
    assert medaka["two_field_allele"] == "OryziasLatipes-UBA*uniprot:H2LR16"
    parsed_medaka = parse_allele_name(medaka["two_field_allele"])
    assert isinstance(parsed_medaka, mhcgnomes.AccessionedAllele)
    assert parsed_medaka.species.name == "Oryzias latipes"
    assert parsed_medaka.is_class1

    hamster = by_source_id["A0A061HWC8"]
    assert hamster["two_field_allele"] == "CricetulusGriseus-classI*uniprot:A0A061HWC8"
    assert hamster["mhc_class"] == "I"
    parsed_hamster = parse_allele_name(hamster["two_field_allele"])
    assert isinstance(parsed_hamster, mhcgnomes.AccessionedAllele)
    assert parsed_hamster.species.name == "Cricetulus griseus"
    assert parsed_hamster.gene is None

    # Zero bare accessions, zero whitespace, zero collisions, and 100% mhcgnomes round-trip parseability.
    seen_alleles: set[str] = set()
    for row in rows:
        allele = row["two_field_allele"]
        acc = row["source_id"]
        assert " " not in allele, f"Whitespace leaked into two_field_allele: {allele!r}"
        assert allele != acc, f"Bare UniProt accession leaked into two_field_allele: {acc}"
        assert allele not in seen_alleles, f"Duplicate two_field_allele emitted: {allele}"
        seen_alleles.add(allele)
        parsed = parse_allele_name(allele)
        assert parsed is not None, f"two_field_allele failed parse_allele_name(): {allele!r} (source_id={acc})"


def test_genbank_saha_references_use_canonical_names():
    """Issue #119 / #237: genbank_saha_sequences.csv alleles normalize to Saha-I*..."""
    rows = load_genbank_saha_references()
    assert len(rows) >= 60
    by_raw = {r["allele_raw"]: r for r in rows}
    assert by_raw["SahaI*27"]["two_field_allele"] == "Saha-I*27"
    assert by_raw["SahaI*27"]["species_prefix"] == "Saha"
    assert by_raw["SahaI*27"]["gene"] == "I"
    assert all(r["species_prefix"] == "Saha" for r in rows)


def test_load_diverse_references_signal_peptide_metadata_is_consistent(diverse_mhc_reference_rows):
    rows = diverse_mhc_reference_rows
    assert rows
    for row in rows:
        sp_len = int(row["signal_peptide_len"] or "0")
        has_sp = row["has_signal_peptide"] == "True"
        expected_has_sp = sp_len >= 15 and row["sequence"][:1].upper() == "M"
        assert has_sp == expected_has_sp
        if has_sp:
            assert row["signal_peptide_seq"] == row["sequence"][:sp_len]
        else:
            assert row["signal_peptide_seq"] == ""


def test_build_raw_index_refines_signal_peptide_before_serializing(monkeypatch, tmp_path):
    seq = "M" + "A" * 80
    fasta_path = tmp_path / "synthetic.fasta"
    out_csv = tmp_path / "raw.csv"
    fasta_path.write_text(">synthetic\n" + seq + "\n", encoding="utf-8")

    monkeypatch.setattr(
        "mhcseqs.pipeline.resolve_header_allele",
        lambda header: ResolvedHeaderAllele(
            parsed=None,
            allele_raw="HLA-A*02:01",
            allele_normalized="HomoSapiens-A*02:01",
            two_field_allele="HomoSapiens-A*02:01",
            gene="A",
            mhc_class="I",
            species="Homo sapiens",
            species_prefix="HomoSapiens",
            is_null=False,
            is_questionable=False,
            is_pseudogene=False,
        ),
    )
    monkeypatch.setattr("mhcseqs.pipeline.extract_source_id", lambda header, source_label: "SYN001")
    monkeypatch.setattr(
        "mhcseqs.pipeline.parse_domain_record",
        lambda seq, *, mhc_class, gene, allele, chain="", species="", features=None, stats=None: AlleleRecord(status="ok", mature_start=27),
    )
    monkeypatch.setattr(
        "mhcseqs.pipeline.refine_signal_peptide",
        lambda seq, mature_start, species_category, mhc_class="", features=None: 29,
    )
    monkeypatch.setattr("mhcseqs.pipeline.load_b2m_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_mouse_h2_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_rat_rt1_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_diverse_mhc_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_genbank_saha_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_curated_genbank_references", lambda: [])

    build_raw_index([(fasta_path, "synthetic")], out_csv)

    with open(out_csv, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    assert len(rows) == 1
    row = rows[0]
    assert row["has_signal_peptide"] == "True"
    assert row["signal_peptide_len"] == "29"
    assert row["signal_peptide_seq"] == seq[:29]


def test_emit_full_row_realigns_domain_fields_after_refinement(monkeypatch):
    seq = "M" * 40 + "A" * 260
    representative = {
        "allele_normalized": "HLA-A*02:01",
        "gene": "A",
        "mhc_class": "I",
        "chain": "alpha",
        "species": "Homo sapiens",
        "species_category": "bird",
        "species_prefix": "HLA",
        "source": "test",
        "source_id": "SYN001",
    }
    groove = AlleleRecord(
        status="ok",
        mhc_class="I",
        chain="alpha",
        mature_start=27,
        groove1=seq[27:117],
        groove2=seq[117:210],
        groove_seq=seq[27:210],
        groove1_len=90,
        groove2_len=93,
        ig_domain=seq[210:300],
        ig_domain_len=90,
        tail=seq[300:],
        tail_len=len(seq) - 300,
    )

    monkeypatch.setattr(
        "mhcseqs.pipeline.refine_signal_peptide",
        lambda seq, mature_start, species_category, mhc_class="", features=None: 29,
    )

    row = emit_full_row("HLA-A*02:01", representative, "unique", seq, groove)

    assert row["mature_start"] == "29"
    reconstructed = row["groove1"] + row["groove2"] + row["ig_domain"] + row["tail"]
    assert row["mature_sequence"] == reconstructed
    assert row["groove1"] == seq[29:117]
    assert row["domain_architecture"].startswith("signal_peptide|g_alpha1|g_alpha2|c1_alpha3")
    assert row["domain_spans"].startswith("signal_peptide:1-29;g_alpha1:30-117")


def test_emit_full_row_marks_gene_level_pseudogene_not_functional():
    seq = "M" * 40 + "A" * 260
    representative = {
        "allele_normalized": "HomoSapiens-H*01:01:01:01",
        "gene": "H",
        "mhc_class": "I",
        "chain": "alpha",
        "species": "Homo sapiens",
        "species_category": "human",
        "species_prefix": "HomoSapiens",
        "source": "imgt",
        "source_id": "HLA00001",
    }
    groove = AlleleRecord(
        status="ok",
        mhc_class="I",
        chain="alpha",
        mature_start=24,
        groove1=seq[24:114],
        groove2=seq[114:207],
        groove_seq=seq[24:207],
        groove1_len=90,
        groove2_len=93,
    )
    row = emit_full_row("HomoSapiens-H*01:01", representative, "unique", seq, groove)
    assert row["is_pseudogene"] == "True"
    assert row["is_functional"] == "False"


def test_parse_domain_record_counts_value_error_and_propagates_bugs(monkeypatch):
    from collections import Counter

    stats = Counter()

    def bad_value(*_args, **_kwargs):
        raise ValueError("bad sequence")

    monkeypatch.setattr("mhcseqs.pipeline.decompose_domains", bad_value)
    assert parse_domain_record("MAVMAP" * 20, mhc_class="I", gene="A", allele="HLA-A*02:01", stats=stats) is None
    assert stats["domain_parse_errors"] == 1

    def bug(*_args, **_kwargs):
        raise RuntimeError("unexpected bug")

    monkeypatch.setattr("mhcseqs.pipeline.decompose_domains", bug)
    with pytest.raises(RuntimeError, match="unexpected bug"):
        parse_domain_record("MAVMAP" * 20, mhc_class="I", gene="A", allele="HLA-A*02:01", stats=stats)


def test_diverse_references_filter_non_mhc_gene_rows():
    """Regression test for #135: non-MHC bystander rows must not leak from diverse_mhc_sequences.csv."""
    rows = load_diverse_mhc_references()
    leaked = []
    banned = {"CIITA", "HM13", "H13", "RFX1", "RFX2", "RFX5", "RFXAP", "RFXANK", "PRR3", "HSD17B8", "CFB"}
    for row in rows:
        gene = (row.get("gene") or "").strip()
        tail = gene.rsplit(":", 1)[-1].strip() if gene.startswith("~") and ":" in gene else gene
        base = tail[: -len("_predicted")] if tail.lower().endswith("_predicted") else tail
        if base.upper() in banned:
            leaked.append((row["source_id"], gene))
    assert leaked == []
    # Sanity check that legitimate curated rows remain present
    accessions = {row["source_id"] for row in rows}
    assert "A0A125R585" in accessions  # Ptal-N*01:01

    # Regression checks for #137: Q31152 is Class I alpha (not B2M), Sphenodon DAA-1 is II alpha,
    # and ~ortho:/~ref: Class II genes override wrong UniProt mhc_class="I".
    by_acc = {row["source_id"]: row for row in rows}
    assert by_acc["Q31152"]["mhc_class"] == "I"
    assert by_acc["Q31152"]["chain"] == "alpha"
    assert by_acc["A0A0F7GWZ7"]["mhc_class"] == "II"
    assert by_acc["A0A0F7GWZ7"]["chain"] == "alpha"
    assert by_acc["A0A250YE21"]["mhc_class"] == "II"
    assert by_acc["A0A250YE21"]["chain"] == "beta"
    assert by_acc["P04224"]["mhc_class"] == "II"
    assert by_acc["P04224"]["chain"] == "alpha"
    assert by_acc["P01915"]["mhc_class"] == "II"
    assert by_acc["P01915"]["chain"] == "beta"
    assert by_acc["Q9TQA7"]["mhc_class"] == "II"
    assert by_acc["Q9TQA7"]["chain"] == "beta"
    # Issue #141 / #237: curated mouse H2-D*q / H2-L*q mappings for UniProt Q31145 / Q31151
    assert by_acc["Q31145"]["two_field_allele"] == "H2-D*q"
    assert by_acc["Q31145"]["gene"] == "D"
    assert by_acc["Q31151"]["two_field_allele"] == "H2-L*q"
    assert by_acc["Q31151"]["gene"] == "L"
    # Issue #143: reclassified mislabeled & unknown-class rodent/rabbit MHC chains
    assert (by_acc["A0A091CXW4"]["mhc_class"], by_acc["A0A091CXW4"]["chain"]) == ("II", "beta")
    assert (by_acc["A0A061IKF1"]["mhc_class"], by_acc["A0A061IKF1"]["chain"]) == ("II", "alpha")
    assert (by_acc["Q9XRP1"]["mhc_class"], by_acc["Q9XRP1"]["chain"]) == ("II", "alpha")
    assert (by_acc["Q30847"]["mhc_class"], by_acc["Q30847"]["chain"]) == ("II", "alpha")
    assert (by_acc["A0A8C6QEU6"]["mhc_class"], by_acc["A0A8C6QEU6"]["chain"]) == ("II", "beta")
    assert (by_acc["B0BNJ8"]["mhc_class"], by_acc["B0BNJ8"]["chain"]) == ("I", "alpha")


def test_parse_diverse_gene_class_unwraps_ortho_and_ref_safely():
    """Issue #137: unwrap ~ortho:/~ref: tags without heuristic false positives on *-like tokens."""
    assert parse_diverse_gene_class("~ortho:CastorCanadensis|H2:EB1", species="Castor canadensis")["mhc_class"] == "II"
    assert parse_diverse_gene_class("~ortho:CastorCanadensis|H2:EB1", species="Castor canadensis")["chain"] == "beta"
    assert parse_diverse_gene_class("~ref:MusMusculus|Q9XRN9:H2-Ea", species="Mus musculus")["mhc_class"] == "II"
    assert parse_diverse_gene_class("~ref:MusMusculus|Q9XRN9:H2-Ea", species="Mus musculus")["chain"] == "alpha"
    assert parse_diverse_gene_class("~ref:MusMusculus|X1:Q5k-like", species="Mus musculus") is None
    assert parse_diverse_gene_class("~ref:MusMusculus|X2:T3-like", species="Mus musculus") is None


def test_build_raw_index_filters_non_mhc_tap_genes_and_sanitizes_question_marks(tmp_path, monkeypatch):
    """Issue #137: TAP1/TAP2 in IMGT/IPD FASTAs are excluded and '?' residues normalize to 'X'."""
    fasta = tmp_path / "test.fasta"
    fasta.write_text(
        ">HLA:HLA99001 TAP1*01:01 748 aa\n"
        + "M" * 100
        + "\n>HLA:HLA99002 TAP2*01:01 686 aa\n"
        + "M" * 100
        + "\n>IPD-MHC:BOV00001 BoLA-2*030:01 180 aa\n"
        + "GSHSMRYF?TSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDGETRKVKAHSQTHRVDLGTLRGYYNQSEA"
        + "GSHTVQRMYGCDVGSDWRFLRGYHQYAYDGKDYIALKEDLRSWTAADMAAQTTKHKWEAAHVAEQLRAYLEGTCVEWLRRYLENGKETLQR\n",
        encoding="utf-8",
    )
    monkeypatch.setattr("mhcseqs.pipeline.load_b2m_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_mouse_h2_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_rat_rt1_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_diverse_mhc_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_genbank_saha_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_curated_genbank_references", lambda: [])

    out_csv = tmp_path / "raw.csv"
    stats = build_raw_index([(fasta, "ipd_mhc")], out_csv)
    assert stats["skipped_non_mhc"] == 2
    assert stats["parsed"] == 1
    rows = list(csv.DictReader(out_csv.open(encoding="utf-8")))
    assert len(rows) == 1
    assert rows[0]["two_field_allele"] == "BoLA-2*030:01"
    assert "?" not in rows[0]["sequence"]
    assert rows[0]["sequence"][8] == "X"


def test_b2m_sequences_are_unique_per_species_and_reasonable_length():
    """Issue #137 / #250: b2m_sequences.csv has one canonical entry per species/taxon and no >200 aa non-B2M proteins."""
    rows = load_b2m_references()
    alleles = [r["two_field_allele"] for r in rows]
    species_names = [r["species"] for r in rows]
    assert len(alleles) == len(set(alleles))
    assert len(species_names) == len(set(species_names))
    assert "B2M_chicken" in alleles
    assert "B2M_gallus_gallus" not in alleles
    assert all(len(r["sequence"]) <= 200 for r in rows)
    by_allele = {r["two_field_allele"]: r for r in rows}
    assert len(by_allele["B2M_oryzias_latipes"]["sequence"]) == 116
    assert len(by_allele["B2M_sphenodon_punctatus"]["sequence"]) == 119
    assert len(by_allele["B2M_chrysemys_picta_bellii"]["sequence"]) == 119


def test_diverse_mhc_csv_has_no_bundled_non_mhc_or_unknown_class_rows():
    """Issue #165: diverse_mhc_sequences.csv itself contains no non-MHC, obsolete, or unknown-class rows."""
    from pathlib import Path

    from mhcseqs.alleles import is_non_mhc_gene
    from mhcseqs.datafiles import open_text_file
    from mhcseqs.domain_grammar import NON_MHC_ACCESSIONS

    csv_path = Path(__file__).resolve().parent.parent / "mhcseqs" / "diverse_mhc_sequences.csv.gz"
    with open_text_file(csv_path, encoding="utf-8", newline="") as f:
        raw_rows = list(csv.DictReader(f))

    bad_non_mhc = [r["uniprot_accession"] for r in raw_rows if is_non_mhc_gene(r["gene"]) or r["uniprot_accession"] in NON_MHC_ACCESSIONS]
    assert bad_non_mhc == []

    bad_unknown = [r["uniprot_accession"] for r in raw_rows if r["mhc_class"] in ("", "unknown") or r["chain"] in ("", "unknown")]
    assert bad_unknown == []

    by_acc = {r["uniprot_accession"]: r for r in raw_rows}
    # Verified non-MHC / hidden H13 SPP / chimeric / inactive removals
    for removed in (
        "Q1LUQ4",
        "B0UYT5",
        "A0A091DH87",
        "A0A5E4CGV5",
        "A0AA41TDD6",
        "A0AA41MEA0",
        "A0AA41MGX6",
        "A0A4Z2F9A0",
        "A0ACB7F4S7",
        "A0A8J4T2F2",
        "F1R0K2",
        "A0A8D2IDC0",
    ):
        assert removed not in by_acc

    # Verified InterPro reclassifications
    assert (by_acc["A0A8J0V155"]["mhc_class"], by_acc["A0A8J0V155"]["chain"]) == ("I", "alpha")
    assert (by_acc["A0A8T1RYK3"]["mhc_class"], by_acc["A0A8T1RYK3"]["chain"]) == ("I", "alpha")
    assert (by_acc["Q5U3R9"]["mhc_class"], by_acc["Q5U3R9"]["chain"]) == ("II", "alpha")
    assert (by_acc["A0A8C8W1F8"]["mhc_class"], by_acc["A0A8C8W1F8"]["chain"]) == ("II", "beta")


def test_classify_group_assembles_short_class_ii_overlap():
    """Issue #166: short Class II exon-2 pairs with >=80% exact overlap assemble cleanly."""
    from mhcseqs.pipeline import _classify_group

    # 88-aa Class II DPB1 exon-2 groove split into two shifted overlapping fragments (87 + 85 aa)
    full_exon2 = "ENYLYQGRQECYAFNGTQRFLERYIYNREELVRFDSDVGEFRAVTELGRPDEEYWNSQKDILEEKRAVPDRVCRHNYELDEAVTLQRR"
    frag_a = full_exon2[1:]  # 87 aa (missing leading E)
    frag_b = full_exon2[:-3]  # 85 aa (missing trailing QRR)
    members = [
        {
            "allele_normalized": "MacacaThibetana-DPB1*01:01:02",
            "two_field_allele": "MacacaThibetana-DPB1*01:01",
            "sequence": frag_a,
            "mhc_class": "II",
            "gene": "DPB1",
            "chain": "beta",
            "species": "Macaca thibetana",
            "signal_peptide_len": "0",
        },
        {
            "allele_normalized": "MacacaThibetana-DPB1*01:01:01",
            "two_field_allele": "MacacaThibetana-DPB1*01:01",
            "sequence": frag_b,
            "mhc_class": "II",
            "gene": "DPB1",
            "chain": "beta",
            "species": "Macaca thibetana",
            "signal_peptide_len": "0",
        },
    ]
    anchor, assembled, policy, _details = _classify_group("MacacaThibetana-DPB1*01:01", members)
    assert policy == "assembled_overlap"
    assert anchor is not None
    assert assembled == full_exon2


def test_classify_group_resolves_groove_nested_isoforms_and_fragments():
    """Issue #166: tail isoforms + trimmed fragments sharing nested grooves resolve as groove_equivalent."""
    from mhcseqs.pipeline import _classify_group

    a1 = "GSHSMRYFYTAVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASPRGEPRAPWVEQEGPEYWDRETQKYKRQAQTDRVSLRNLRGYYNQSEA"
    a2 = "GSHTLQRMYGCDLGPDGRLLRGYDQSAYDGKDYIALNEDLRSWTAADTAAQITQRKWEAAREAEQWRAYLEGECVEWLRRYLENGKETLQRA"
    a3 = "DPPKTHVTHHPISDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDGTFQKWAAVVVPSGEEQRYTCHVQHEGLPEPLTLRW"
    full_1 = "MRVMAPRTLILLLSGALALTETWA" + a1 + a2 + a3 + "EPSSQPTIPIVGIVAGLAVLAVLAVLGAVVAVVMCRRKSSGGKGGSCSQAASSNSAQGSDESLIACKA"
    full_2 = "MRVMAPRTLILLLSGALALTETWA" + a1 + a2 + a3 + "EPSSQPTIPIVGIVAGLAVLAVLAVLGAVVAVVMCRRKSSGGKGGSCSQAASSNSAQGSDESLIAZZZ"
    frag = a1 + a2[:-2]  # exon 2+3 fragment missing last 2 aa of alpha2
    members = [
        {
            "allele_normalized": "HomoSapiens-C*03:03:01:01",
            "two_field_allele": "HomoSapiens-C*03:03",
            "sequence": full_1,
            "mhc_class": "I",
            "gene": "C",
            "chain": "alpha",
            "species": "Homo sapiens",
            "signal_peptide_len": "24",
        },
        {
            "allele_normalized": "HomoSapiens-C*03:03:01:32",
            "two_field_allele": "HomoSapiens-C*03:03",
            "sequence": full_2,
            "mhc_class": "I",
            "gene": "C",
            "chain": "alpha",
            "species": "Homo sapiens",
            "signal_peptide_len": "24",
        },
        {
            "allele_normalized": "HomoSapiens-C*03:03:02",
            "two_field_allele": "HomoSapiens-C*03:03",
            "sequence": frag,
            "mhc_class": "I",
            "gene": "C",
            "chain": "alpha",
            "species": "Homo sapiens",
            "signal_peptide_len": "0",
        },
    ]
    rep, assembled, policy, _details = _classify_group("HomoSapiens-C*03:03", members)
    assert policy == "groove_equivalent"
    assert assembled is None
    assert rep is not None
    assert len(rep["sequence"]) == len(full_1)


def test_emit_full_row_preserves_truncated_class_i_leader_stub():
    """Issue #166: emit_full_row must not revert validated non-Met Class I SP stubs back to mature_start=0."""
    from mhcseqs.domain_parsing import decompose_domains
    from mhcseqs.pipeline import emit_full_row

    # Non-Met partial signal peptide stub (12 aa) upstream of canonical GSHSMRYF alpha1
    a1 = "GSHSMRYFYTSMSRPGRGQPRFIAVGYVDDTQFVRFDSDAASPRMEPRAPWIEQEGPEYWDGETRNMKAHSQTDRANLGTLRGYYNQSEA"
    a2 = "GSHTIQMMYGCDVGSDGRLLRGYEQDAYDGKDYIALNEDLRSWTAADMAAQNTQRKWEAARVAEQLRAYLEGECVEWLRRYLENGKETLQR"
    a3 = "ADPPKTHVTHHPVSDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDGTFQKWAAVVVPSGEEQRYTCHVQHEGLPEPLTLRW"
    seq = "LSGVLALTQTRA" + a1 + a2 + a3
    groove = decompose_domains(seq, mhc_class="I", chain="alpha", allele="MacacaFascicularis-A1*015:03")
    assert groove.ok
    assert groove.mature_start == 12
    assert groove.groove1_len == 90

    rep = {
        "allele_normalized": "MacacaFascicularis-A1*015:03",
        "gene": "A1",
        "mhc_class": "I",
        "chain": "alpha",
        "species": "Macaca fascicularis",
        "species_category": "nhp",
        "species_prefix": "MacacaFascicularis",
        "source": "ipd_mhc",
        "source_id": "Mafa00001",
        "is_null": "False",
        "is_questionable": "False",
        "is_pseudogene": "False",
    }
    row = emit_full_row("MacacaFascicularis-A1*015:03", rep, "unique", seq, groove)
    assert row["mature_start"] == "12"
    assert row["groove1_len"] == "90"
    assert row["groove1"].startswith("GSHSMRYF")


def test_try_assemble_overlap_single_domain_91aa():
    """Issue #183: complementary Class I fragments overlapping by one full ~91-aa alpha2 exon assemble."""
    from mhcseqs.pipeline import _classify_group

    a1 = "GSHSMRYFYTSMSRPGRGQPRFIAVGYVDDTQFVRFDSDAASPRMEPRAPWIEQEGPEYWDGETRNMKAHSQTDRANLGTLRGYYNQSEA"
    a2 = "GSHTIQMMYGCDVGSDGRLLRGYEQDAYDGKDYIALNEDLRSWTAADMAAQNTQRKWEAARVAEQLRAYLEGECVEWLRRYLENGKETLQR"  # 91 aa
    a3 = "ADPPKTHVTHHPVSDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDGTFQKWAAVVVPSGEEQRYTCHVQHEGLPEPLTLRW"
    tail = "EPSSQPTIPIVGIIAGLVLFGAVITGAVVAAVMWRRKSSDRKGGSYSQAASSDSAQGSDVSLTA"
    members = [
        {
            "allele_normalized": "EquusCaballus-1*010:01",
            "two_field_allele": "EquusCaballus-1*010:01",
            "sequence": a2 + a3 + tail,
            "mhc_class": "I",
            "gene": "1",
            "chain": "alpha",
            "species": "Equus caballus",
            "signal_peptide_len": "0",
        },
        {
            "allele_normalized": "EquusCaballus-1*010:01:01",
            "two_field_allele": "EquusCaballus-1*010:01",
            "sequence": a1 + a2,
            "mhc_class": "I",
            "gene": "1",
            "chain": "alpha",
            "species": "Equus caballus",
            "signal_peptide_len": "0",
        },
    ]
    rep, assembled, policy, _details = _classify_group("EquusCaballus-1*010:01", members)
    assert policy == "assembled_overlap"
    assert rep is not None
    assert assembled == a1 + a2 + a3 + tail


def test_classify_group_discards_missing_groove_member():
    """Issue #183: out-of-frame missing_groove deposits do not block valid groove-bearing alleles."""
    from mhcseqs.pipeline import _classify_group

    valid_beta = (
        "RGSRMAALIVMLMALSPPLAWARKIQPHFLEYTKKECRFSNGTERVRFLDRYFHNGEETLRFDSDVGEFRAV"
        "TELGRPDAEYWNSQKDFLEQRRAAVDTYCRHNYGVGESFTVQRRVEPKVTVYPAKTQPLQHHNLLVCSVNGF"
        "YPGSIEVRWFRNG"
    )
    out_of_frame = "HISWSILRKSVVSPTGRSGCGSWTDTSIMEKRPCASTAIGASTERWPSWGGRTPSTGTARRTGRPGPSWCGWTGTATWWRVSVCSG"
    members = [
        {
            "allele_normalized": "OvisAries-DRB1*01:03",
            "two_field_allele": "OvisAries-DRB1*01:03",
            "sequence": valid_beta,
            "mhc_class": "II",
            "gene": "DRB1",
            "chain": "beta",
            "species": "Ovis aries",
            "signal_peptide_len": "22",
        },
        {
            "allele_normalized": "OvisAries-DRB1*01:03:02",
            "two_field_allele": "OvisAries-DRB1*01:03",
            "sequence": out_of_frame,
            "mhc_class": "II",
            "gene": "DRB1",
            "chain": "beta",
            "species": "Ovis aries",
            "signal_peptide_len": "0",
        },
    ]
    rep, assembled, policy, _details = _classify_group("OvisAries-DRB1*01:03", members)
    assert policy == "groove_equivalent"
    assert assembled is None
    assert rep is not None
    assert rep["allele_normalized"] == "OvisAries-DRB1*01:03"


def test_classify_group_imgt_canonical_core_equivalence_vs_true_conflict():
    """Issue #183: N-overhang indels and trailing-X overhangs resolve via IMGT core; coding diffs stay conflict."""
    from mhcseqs.pipeline import _classify_group

    sp = "MMVLQVSAAPRTVALTALLMVLLTSVVQG"
    dpb_core = "NYLFQGRQECYAFNGTQRFLERYIYNREEFVRFDSDVGEFRAVTELGRPDEEYWNSQKDILEEERAVPDRMCRHNYELGGPMTLQRRV"
    dpb_rest = (
        "QPRVNVSPSKKGPLQHHNLLVCHVTDFYPGSIQVRWFLNGQEETAGVVSTNLIRNGDWTFQILVMLEMTPQQGDVYTCQVEHTSLDSPVTVEWKAQSDSARSKTLTGAGGFVLGLIICGVGIFMHRRSKKVQRGSA"
    )
    # Overhang difference upstream of IMGT G-BETA pos 1 (RATPAE vs RATPE) -> groove_equivalent
    m1 = sp + "RATPAE" + dpb_core + dpb_rest
    m2 = sp + "RATPE" + dpb_core + dpb_rest
    members_equiv = [
        {
            "allele_normalized": "PanTroglodytes-DPB1*01:13:01",
            "two_field_allele": "PanTroglodytes-DPB1*01:13",
            "sequence": m1,
            "mhc_class": "II",
            "gene": "DPB1",
            "chain": "beta",
            "species": "Pan troglodytes",
            "signal_peptide_len": "29",
        },
        {
            "allele_normalized": "PanTroglodytes-DPB1*01:13:02",
            "two_field_allele": "PanTroglodytes-DPB1*01:13",
            "sequence": m2,
            "mhc_class": "II",
            "gene": "DPB1",
            "chain": "beta",
            "species": "Pan troglodytes",
            "signal_peptide_len": "29",
        },
    ]
    rep, _, policy, _ = _classify_group("PanTroglodytes-DPB1*01:13", members_equiv)
    assert policy == "groove_equivalent"
    assert rep is not None

    # Genuine substitution inside canonical IMGT G-BETA core -> stays conflict
    m_diff = sp + "RATPAE" + dpb_core[:25] + ("W" if dpb_core[25] != "W" else "A") + dpb_core[26:] + dpb_rest
    members_conflict = [
        members_equiv[0],
        dict(members_equiv[1], sequence=m_diff),
    ]
    rep_c, _, policy_c, _ = _classify_group("PanTroglodytes-DPB1*01:13", members_conflict)
    assert rep_c is None
    assert policy_c.startswith("conflict")


def test_emit_full_row_protects_class_ii_beta_mature_start_from_sp_reset(monkeypatch):
    """Issue #184: emit_full_row preserves valid Class II beta mature_start when SP refinement resets to 0."""
    from mhcseqs.domain_parsing import decompose_domains
    from mhcseqs.pipeline import emit_full_row

    sp = "MVCLKLPGGSCMTALTVTLMVLSSPLALA"
    b1 = "GDTRPRFLWQLKFECHFFNGTERVRLLERCIYNQEESVRFDSDVGEYRAVTELGRPDAEYWNSQKDLLEQRRAAVDTYCRHNYGVGESFTVQRR"
    b2 = "VEPKVTVYPSKTQPLQHHNLLVCSVSGFYPGSIEVRWFRNGQEEKAGVVSTGLIQNGDWTFQTLVMLETVPRSGEVYTCQVEHPSVTSPLTVEW"
    seq = sp + b1 + b2
    groove = decompose_domains(seq, mhc_class="II", chain="beta", allele="HomoSapiens-DRB1*01:01")
    assert groove.ok
    assert groove.mature_start == 29
    assert 88 <= groove.groove2_len <= 96

    # Simulate refine_signal_peptide() failing has_plausible_sp_core() and returning 0
    monkeypatch.setattr("mhcseqs.pipeline.refine_signal_peptide", lambda *a, **kw: 0)
    rep = {
        "allele_normalized": "HomoSapiens-DRB1*01:01",
        "gene": "DRB1",
        "mhc_class": "II",
        "chain": "beta",
        "species": "Homo sapiens",
        "species_category": "human",
        "species_prefix": "HomoSapiens",
        "source": "imgt",
        "source_id": "HLA00001",
        "is_null": "False",
        "is_questionable": "False",
        "is_pseudogene": "False",
    }
    row = emit_full_row("HomoSapiens-DRB1*01:01", rep, "unique", seq, groove)
    assert int(row["mature_start"]) == 29
    assert int(row["groove2_len"]) == groove.groove2_len


def test_diverse_mhc_csv_issue_184_reclassification_and_removal():
    """Issue #184: A0AA41SZB3 is Class II alpha and obsolete A0A8B7UNK5 is removed."""
    from pathlib import Path

    from mhcseqs.datafiles import open_text_file

    csv_path = Path(__file__).resolve().parent.parent / "mhcseqs" / "diverse_mhc_sequences.csv.gz"
    with open_text_file(csv_path, encoding="utf-8", newline="") as f:
        by_acc = {r["uniprot_accession"]: r for r in csv.DictReader(f)}
    assert "A0A8B7UNK5" not in by_acc
    assert (by_acc["A0AA41SZB3"]["mhc_class"], by_acc["A0AA41SZB3"]["chain"]) == ("II", "alpha")


def test_issue_186_curated_sla_and_h2_alleles():
    """Issue #186: 5 curated SLA/H2 Class I alleles load cleanly with canonical grooves and pseudosequences."""
    from mhcseqs.domain_parsing import decompose_class_i
    from mhcseqs.imgt import align_groove_to_imgt
    from mhcseqs.pipeline import load_curated_genbank_references, load_mouse_h2_references

    by_allele = {r["two_field_allele"]: r for r in load_mouse_h2_references() + load_curated_genbank_references()}
    # NetMHCpan 34 mature positions (1-indexed)
    pos34 = [
        7,
        9,
        24,
        45,
        59,
        62,
        63,
        66,
        67,
        69,
        70,
        73,
        74,
        76,
        77,
        80,
        81,
        84,
        95,
        97,
        99,
        114,
        116,
        118,
        143,
        147,
        150,
        152,
        156,
        158,
        159,
        163,
        167,
        171,
    ]
    expected_p34 = {
        "SLA-3*02:02": "YYAEYREISDNTYVNNLYFNYHYYTWSWESYLSY",
        "SLA-1*03:02": "YYIMYREISETNYGSNLYFNYHFYTWAEDNYTWY",
        "SLA-2*01:06": "YSAMYRENVGSTDVNTLYISYSDYTWAVMSYLGY",
        "H2-K*wm7": "YVEYYGQIAGNSSVDTAYIRRQVYTWAADAYAWY",
        "H2-K*bm8": "YVSYYREKAGNSFVDTLYIVSQYYTWAELAYTWY",
    }
    for allele, exp_p34 in expected_p34.items():
        assert allele in by_allele, f"{allele} missing from curated references"
        row = by_allele[allele]
        dp = decompose_class_i(row["sequence"], allele=allele, gene=row["gene"])
        assert dp.status == "ok", f"{allele}: unexpected status {dp.status}"
        assert dp.groove1_len == 90
        assert dp.groove2_len == 93
        aln = align_groove_to_imgt(dp.groove1, dp.groove2, mhc_class="I")
        assert aln.alpha1 is not None and aln.alpha2 is not None
        mature_map = {**aln.alpha1.mature_to_aa, **aln.alpha2.mature_to_aa}
        p34 = "".join(mature_map.get(p, "X") for p in pos34)
        assert p34 == exp_p34, f"{allele}: {p34} != {exp_p34}"
        assert "X" not in p34


def test_diverse_mhc_csv_issue_187_no_class_ii_mislabeled_as_class_i():
    """Issue #187: no Class I rows in diverse_mhc_sequences.csv carry unambiguous Class II motifs or genes."""
    import re
    from pathlib import Path

    c2_alpha_motifs = ("EDIVADHV", "IKEEHV", "IKEEHT", "ADHMGSY", "GLQNHTF", "FVDNIFPP", "IVDNIFPP", "LVDNIFPP", "FTYEFDGD", "FTHEFDGD")
    c2_beta_motifs = ("GDTRPRFL", "CHFFNGT", "CYFTNGT", "CYFSNGT", "CYAFNGT", "GGFVAHVEST", "CSVNGFYP", "CSVSGFYP", "CSVTGFYP", "CHVTDFYP")
    c2_gene_re = re.compile(r"-(D[A-Z][AB]\d*|BL[AB]\d*|H2-[AE][AB]|RT1-[BD][ab])\b", re.I)

    from mhcseqs.datafiles import open_text_file

    csv_path = Path(__file__).resolve().parent.parent / "mhcseqs" / "diverse_mhc_sequences.csv.gz"
    with open_text_file(csv_path, encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))

    bad = []
    for r in rows:
        if r["mhc_class"] != "I":
            continue
        seq = r["sequence"].upper()
        if c2_gene_re.search(r["gene"]) or any(m in seq for m in c2_alpha_motifs) or any(m in seq for m in c2_beta_motifs):
            bad.append((r["uniprot_accession"], r["gene"]))
    assert bad == [], f"Class II rows still mislabeled as I/alpha: {bad[:10]}"

    by_acc = {r["uniprot_accession"]: r for r in rows}
    assert (by_acc["Q9MXY9"]["mhc_class"], by_acc["Q9MXY9"]["chain"]) == ("II", "alpha")
    assert (by_acc["A0A1S3GNM3"]["mhc_class"], by_acc["A0A1S3GNM3"]["chain"]) == ("II", "alpha")
    assert (by_acc["A0A8C6HQ50"]["mhc_class"], by_acc["A0A8C6HQ50"]["chain"]) == ("II", "beta")
    assert (by_acc["P15464"]["mhc_class"], by_acc["P15464"]["chain"]) == ("II", "beta")


def test_diverse_mhc_csv_issue_195_no_chimeric_length_outliers():
    """Issue #195: diverse_mhc_sequences.csv contains no TrEMBL tandem-gene fusion chimeras."""
    from pathlib import Path

    from mhcseqs.datafiles import open_text_file
    from scripts.curate_diverse_mhc import MAX_B2M_LENGTH, MAX_LENGTH_BY_CLASS

    csv_path = Path(__file__).resolve().parent.parent / "mhcseqs" / "diverse_mhc_sequences.csv.gz"
    with open_text_file(csv_path, encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))

    bad = []
    for r in rows:
        max_len = MAX_B2M_LENGTH if r["chain"] == "B2M" else MAX_LENGTH_BY_CLASS.get(r["mhc_class"])
        if max_len is not None and len(r["sequence"]) > max_len:
            bad.append((r["uniprot_accession"], r["mhc_class"], r["chain"], len(r["sequence"])))
    assert bad == [], f"Chimeric length outliers found in diverse_mhc_sequences.csv: {bad}"


def test_ipd_missing_groove_nonfunctional_class_i_alleles_issue_195():
    """Issue #195: IPD-MHC exon-3 deletion, frameshift, and pre-Cys164 null alleles stay missing_groove."""
    from mhcseqs.domain_parsing import decompose_domains

    # BoLA-NC12*001:01 (exon-3 deletion: alpha1 fused directly to alpha3, no alpha2)
    bola_nc12 = (
        "GAANPPPAALGGSGTDRDLGSHSLSYFCTCVSRPGLGEPRFFAVGYVDRTQFARFDSDAPNPRMEPRAPWMEQEGPEYWEEMTRDAKKAQQRMRLALNNLRGYYNQSEA"
        "DPPKTNVAHHRISDHDITLRCWALGFYPEEISLTWQRDREDQTQDMEFVETRPSGDGTFQKWVALVVPSGEEQRYTCCVQHEGLQKPLTLRWEPPQPSIPIMGIIVGRFSSWSLELWX"
    )
    # EquusCaballus-1*007:01 (exon-3 frameshift after alpha1)
    ecab_007 = (
        "SHSLRYFYTGVSRPGRGKPRFIAVGYVDDTQFVRFDSDDAIPRMEPRAPWMEQEGPQYWERETRNMKEATQTFRGNLRTALSYYNQSEA"
        "GVSHLPVDVWLRREAGRAPLPRVQSVRLRRRRLHRPERGPALLDRGGHGGSDHPAQVGGGRSGGERKELPGGHVRGGAPQIPGEREGDAAARGPSEDTCDPPPHLX"
    )
    # RattusNorvegicus-M10-3*n (null allele truncated before alpha2 Cys164)
    rnor_m10 = (
        "MKNRGSWAFLLLPLVALDLAKYCAGSHWLQIFNAAILEPGMGEARFIQVSYVDSIQFQAFDSKAGIIRMQPRAAWMEQEPPEYWDKETAQVVHLSRKDRKFLQFLVKNNKDSNDEYHTLQELFG"
        "CNVATDGTFLRGQYRFTYYGYDNITLKEDLSSWIAEGQRAQILKRAWERHGLTEQWKTYLQGDTDQSPRRMQNT"
    )
    for allele, seq in (
        ("BoLA-NC12*001:01", bola_nc12),
        ("EquusCaballus-1*007:01", ecab_007),
        ("RattusNorvegicus-M10-3*n", rnor_m10),
    ):
        dec = decompose_domains(seq, mhc_class="I", chain="alpha", allele=allele)
        assert dec.status == "missing_groove", f"{allele} unexpectedly parsed as {dec.status}"


def test_diverse_mhc_csv_issue_198_reclassified_and_inactive_removed():
    """Issue #198: 17 UniProt-verified mislabeled Class I/II entries reclassified, 3 inactive removed."""
    from pathlib import Path

    from mhcseqs.datafiles import open_text_file

    csv_path = Path(__file__).resolve().parent.parent / "mhcseqs" / "diverse_mhc_sequences.csv.gz"
    with open_text_file(csv_path, encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    by_acc = {r["uniprot_accession"]: r for r in rows}

    for acc in ("A0A8C0WNM8", "A0A8C0WX82", "A0A8J6L2A2"):
        assert acc not in by_acc
    for acc in ("A0A3N0YPH0", "A0A6G0HFA3", "A0A6G1PPK4", "A0A6G1Q797", "A0A6G1Q8E8", "B2CC08", "B2CC09", "B2CC10", "C3KI99", "M7CA65"):
        assert (by_acc[acc]["mhc_class"], by_acc[acc]["chain"]) == ("II", "beta")
    for acc in ("A0AAX6T2C7", "A0ABM1UGT8"):
        assert (by_acc[acc]["mhc_class"], by_acc[acc]["chain"]) == ("II", "beta")
    for acc in ("A0A8B7UJF6", "A0AAX6T705", "A0AAX6T791", "A0A5A9NWZ9"):
        assert (by_acc[acc]["mhc_class"], by_acc[acc]["chain"]) == ("II", "alpha")


def test_class_i_ok_no_ig_imgt_gate_issue_198():
    """Issue #198: Class I ok parses lacking alpha3 catch shifted a2+a3, exon-del, and Ig-only misparses."""
    from mhcseqs.domain_parsing import decompose_domains
    from mhcseqs.imgt import IMGT_PAN_CLASS_GROOVE_SLOTS, align_groove_to_imgt

    idx_h1_y59 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF1", "59"))
    idx_h2_c11 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF2", "11"))
    idx_h2_c74 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF2", "74"))

    # 1. Shifted alpha2+alpha3 (CyprinusCarpio-UA Q95591) -> alpha2_only with valid HALF2 pan-class frame
    q95591 = (
        "VHSVQFMYGCELDTDGTRRGYMQYGYDGEDFLSLDKSSLTWTAANPQAVITKVKWDSTRAEAKSQTNYLENICIEWLQKYVRYGKDTLERKVSPQVSLLQKDPLSPVT"
        "CHTTGFYPSGVTITWQKNGQDHDEDVDLGELIINEDGTFQRASTLNVKPEEWKNNKFSCVVEHQGKTIREILTEDKIKTNYAPFPIGIIIGIVVAVLLLIVIGVAGYKVYQKKKGFKPVN"
    )
    d_q95591 = decompose_domains(q95591, mhc_class="I", chain="alpha")
    assert d_q95591.status == "alpha2_only"
    assert d_q95591.groove1 == "" and d_q95591.groove2.startswith("VHSVQFMYGC")
    assert d_q95591.ig_domain_len > 0
    aln_q95591 = align_groove_to_imgt(d_q95591.groove1, d_q95591.groove2, mhc_class="I")
    assert aln_q95591.pan_class_fixed_seq[idx_h1_y59] == "X"
    assert aln_q95591.pan_class_fixed_seq[idx_h2_c11] == "C"
    assert aln_q95591.pan_class_fixed_seq[idx_h2_c74] == "C"

    # 2. Exon-3 frameshift after intact alpha1 (CallithrixJacchus-F1*01) -> alpha1_only
    caja_f1 = (
        "MEPRTLFLLLLGALTLTETWVGSHSLRYFSTTVSPPGRWEPRYRYIGVGYVDDTQIVRFDSDAASPRMEPRAPWVEQEGPQYWEEETLVVKASAQTDRVKLRIALGYYNQSEA"
        "GSHPPGNEWLRCGTRWTLPPRVSPARLRRQGLHLPEQGPALLDHGGSGGSDHAAQVGGREICRGIQHLPGGRVRGVAPQVPGEREGDAVARRSSKGTRCPSPHLX"
    )
    d_caja = decompose_domains(caja_f1, mhc_class="I", chain="alpha")
    assert d_caja.status == "alpha1_only"
    assert d_caja.groove2 == "" and len(d_caja.groove1) >= 85
    aln_caja = align_groove_to_imgt(d_caja.groove1, d_caja.groove2, mhc_class="I")
    assert aln_caja.pan_class_fixed_seq[idx_h1_y59] == "Y"
    assert aln_caja.pan_class_fixed_seq[idx_h2_c11] == "X"

    # 3. Bogus alpha1 before intact alpha2 (SaguinusOedipus-G*03:17Ps) -> alpha2_only
    saoe_g = (
        "LPLHEVFQHHRVPAWPRGAPLHLSGLRGRHAVRAVRQRRRDSEDGAAGAVGGAGGAGVLGPADTESQGRRTEFPSEPADPAQLLQPERG"
        "RSHTIQMMYGCDLGPDGRLLRGYNQHAYDCKEYIALNEDLRSWTAADVAAQITQRKWEAANVAEGRRAYLEGDCLEWLRRYLENGNETLQRA"
    )
    d_saoe = decompose_domains(saoe_g, mhc_class="I", chain="alpha")
    assert d_saoe.status == "alpha2_only"
    assert d_saoe.groove1 == "" and d_saoe.groove2.startswith("RSHTIQMMYGC")

    # 4. Pure alpha3-only + tail (RattusNorvegicus-O1*n / Q6MG00) -> missing_groove with mature_start=0
    q6mg00 = (
        "MAPCCCCSCCWWPPWPLPGLLPEKPPKTHVTHHPSPEGDVTLRCWALGFYTADITLTWKRDGENLTQDMELVETRPAGDGTFQKWAAVVVPSGEEENYTCLVEHEGLPEPLTLRW"
        "GSSIHQLQHGNHCCPGCPWSCGHHRSCGGCCEEEEEKHRWKRRGLCSSSKQQQCPQLGLLSGDLKR"
    )
    d_q6mg00 = decompose_domains(q6mg00, mhc_class="I", chain="alpha")
    assert d_q6mg00.status == "missing_groove"
    assert d_q6mg00.mature_start == 0

    # 5. Negative control: genuine full-length divergent marsupial Class I (Modo-UT4 A0A0D4CC88) stays ok
    modo_ut4 = (
        "MECQRSSRWFFSAGLLVLEVFALRKIQAVHHRHVIQFTTVGIDHSILELSAISLIDDIEVASYNKGQKQIAIKIPCISEVLGVNYLTQWHNSLVKHEQDFLRPIQFLARNDINRHRNHTAQLQAECEMDNDITVKSHIYLIWDGEE"
        "CYQIDEEVGHWENMNPEFKQYQYILESSLRTSLRKHYMNLYCVDLMKKIVGYSSLRDNVAPEMAVSQHVSPEGSIILSCIATGFYPRSILMRWEKNGKLGIWGNESSSGTLPNMDTTFYLKVTLELPLEDSGAGYTCVVEHSELTSPAMYPVPRKPTMNKPWILALGIMLAVILLLSSAGVFIKWKMRKTVLHVRRDK"
    )
    d_modo = decompose_domains(modo_ut4, mhc_class="I", chain="alpha")
    assert d_modo.status == "ok" and d_modo.ig_domain_len >= 85


def test_ok_groove_nterm_refinement_issue_200():
    """Issue #200: Lazy IMGT N-terminal refinement trims overhangs (preserving SP cleavage) and recovers SP over-cuts."""
    from mhcseqs.domain_features import infer_structural_domains
    from mhcseqs.domain_parsing import decompose_domains
    from mhcseqs.imgt import IMGT_PAN_CLASS_GROOVE_SLOTS, align_groove_to_imgt
    from mhcseqs.pipeline import emit_full_row

    idx_h1_y7 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF1", "7"))
    idx_h1_y59 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF1", "59"))
    idx_h2_c11 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF2", "11"))

    # 1. Non-Met partial SP overhang (MacacaMulatta-AG3*03:04) -> groove1 trimmed 103 -> 90, mature_start stays 0
    mamu_ag3 = (
        "VLSGVLALTQPRAGSHSMRYFYTAVSRPGRGEPRFISVGYVDDTQFVRFDSDAESPRMEPRAPWVEQEGPEYWDRETQNMKTATQTYQANLRTLLRYYNQSEA"
        "GSHTFQKMYGCDLGPDGRLLRGYEQFAYDGRDYIILNEDLRSWTAADMAAQNTQRKWEAAGAAEQHRTYLEGECLEWLRRYLENGKETLQRADPPKTNVTHHPVSDYEATLRCWAL"
    )
    d_ag3 = decompose_domains(mamu_ag3, mhc_class="I", chain="alpha")
    assert d_ag3.status == "ok" and d_ag3.mature_start == 0
    assert d_ag3.groove1_len == 90 and d_ag3.groove1.startswith("GSHSMRYFYTAV")
    assert "imgt_trimmed_n_overhang" in d_ag3.flags
    doms_ag3 = {d.role: (d.start, d.end) for d in infer_structural_domains(d_ag3)}
    assert doms_ag3["g_alpha1"] == (13, 103)
    assert doms_ag3["g_alpha2"] == (103, 196)
    aln_ag3 = align_groove_to_imgt(d_ag3.groove1, d_ag3.groove2, mhc_class="I")
    assert aln_ag3.alpha1.n_term_overhang == "" and aln_ag3.pan_class_fixed_seq[idx_h1_y7] == "Y"
    assert aln_ag3.pan_class_fixed_seq[idx_h1_y59] == "Y" and aln_ag3.pan_class_fixed_seq[idx_h2_c11] == "C"

    # 2. Signal peptide + propeptide/intron overhang (BoLA-NC11*001:01 & A0A485MZF3) -> groove1 trimmed, SP cleavage preserved
    bola_nc11 = (
        "MRVTEPRTLLLLFSGSLALTETWAGHIHLGHGDPRPKERRPGWQPLPVPGVHSLRYFHILVSRPDLGRDLYQSVGYLDDTQFVRYNSDTANPRVEPRAPWMEHEGPEYWDRQTNIAIEHSQDSRSNLKVIVGNHNHSEL"
        "ESHSFLWLSGCDVGPDGRIVRGYEHFAYDGADYITLNEDMRSWSAAGTVAQIIRRKWEMEGTAERYRAYLETDCVDWLRKYLEKGKETLLRA"
        "VPPKTHVTRHPISDREVTLRCWALGFYRAEISLTWQCDGEDQTQDMEVVETRPSGDGTFQKWAALVVPSGEELRYTCHVQHEGLQEPLTLRWEPPQTPFLTMGVIVGLVLLVLAVVAGAVIWRKKRSDGDGGSYTQTAREDRI"
    )
    d_bola = decompose_domains(bola_nc11, mhc_class="I", chain="alpha")
    assert d_bola.status == "ok" and d_bola.groove1_len == 90 and d_bola.groove1.startswith("GVHSLRYFHILV")
    assert d_bola.mature_start == 32
    assert "imgt_trimmed_n_overhang" in d_bola.flags
    doms_bola = {d.role: (d.start, d.end) for d in infer_structural_domains(d_bola)}
    assert doms_bola["signal_peptide"] == (0, 32)
    assert doms_bola["g_alpha1"] == (49, 139)

    a0a485mzf3 = (
        "MLLLLQLLSLLRELTAESPWGLPVVADGPASLAKVVMAELADLKLENKPWPGGTHSLHYHYLALSEPGPGLPQFLAVGYVDDQPFIHYDSRVDRAKPQAPWMAAVDTQYWETETQKQRAWAKVQQVETWTVMGYHNQSS"
        "GTHSTQRTFGCEIQEDGRTSSFWQFGFDGQDHLSLDLETLSWVSAKPVAVQTKRWWETERCYAEYDKAYLEGLCLTSLHRYLELGSQSLTRK"
        "EPPKVQVTRHTAEDGSITLRCWARGFYPRDISLSWWLGEEELVQETEYVETRPGGDGTYQTWAAVRVPTRMENGYICHVQHSSLNHTLTVAWEAPSHQWITSAKVISIIFTITFLLVAGVLIFIKQYSQARNKESCKQAPGGEEPHNSQNPMSVEAAQLLC"
    )
    d_pro = decompose_domains(a0a485mzf3, mhc_class="I", chain="alpha")
    assert d_pro.status == "ok" and d_pro.mature_start == 38
    assert d_pro.groove1_len == 87 and d_pro.groove1.startswith("GTHSLHYHYLAL")
    assert "imgt_trimmed_n_overhang" in d_pro.flags
    doms_pro = {d.role: (d.start, d.end) for d in infer_structural_domains(d_pro)}
    assert doms_pro["signal_peptide"] == (0, 38)
    assert doms_pro["g_alpha1"] == (52, 139)
    row_pro = emit_full_row(
        "A0A485MZF3",
        {"allele_normalized": "A0A485MZF3", "gene": "", "mhc_class": "I", "chain": "alpha", "species_category": "other_mammal"},
        "longest",
        a0a485mzf3,
        d_pro,
    )
    assert row_pro["groove1"] == d_pro.groove1
    assert int(row_pro["mature_start"]) > 0

    # 3. SP over-cut on leaderless Class II alpha (I3MG63) -> mature_start=0, groove1=78 aa
    i3mg63 = (
        "MGSYGPAFFQSYGASGQFTHEFDGDQLFSVDLKNGEVAWRLPEFGDFTHFDPQNGLASIAIIRAHLDVLVERSNRTRATSVPPRVTVLPKSRVELGEPNILICIVDNIFPPVINVTWLRNGQTITE"
        "GAAQTSFYAQPDHLFRKFSYLTFVPSAEDVYDCKVEHWGLPEPLLTHWEPQVPVPPPDTTETLICAMGLAIGLMGFLMGTILIITGTCMSSCPR"
    )
    d_i3 = decompose_domains(i3mg63, mhc_class="II", chain="alpha")
    assert d_i3.status == "ok" and d_i3.mature_start == 0
    assert d_i3.groove1_len == 78 and d_i3.groove1.startswith("MGSYGPAFFQSY")
    assert "imgt_recovered_sp_overcut" in d_i3.flags

    # 4. SP over-cut on Class I (A0A8C5ZBY0 & A0A7F8R850) -> true mature_start restored, groove1=90 aa
    a0a8c5zby0 = (
        "MGSPALGLSRSPPPGSHSLKFLITAMSRPLRGEPHIIEMGYVDDTPFLQFEFDAGIRKMEPQTHWMELEGREYWHRETQYARGLQQIYRDGLKILLSYYNQSDN"
        "LSHTFQRVYGCDVGPDWRLLRGFWQYAYDGTDYIALNEDLRSWTVVDMAAQITQRKWEAQGVTETNRAFLEGRCMEILRKHLENGKEILQRAGISTTSGITG"
    )
    d_zby = decompose_domains(a0a8c5zby0, mhc_class="I", chain="alpha")
    assert d_zby.status == "ok" and d_zby.mature_start == 14
    assert d_zby.groove1_len == 90 and d_zby.groove1.startswith("GSHSLKFLITAM")
    assert "imgt_recovered_sp_overcut" in d_zby.flags

    a0a7f8r850 = (
        "MPRTLVLLLSGTLAVTKTWAGSHSLRYFSTAVSRPGRGEPRFVIVGYVDDTQFVRFESDAASPRMEPRAPWMEQEGPEYWDRNTRKAKNHAQTFRVNLHTLRGYYNQSEA"
        "VLGFGGGAPGFGAELTAGAGPGPGPWSHTIQWTSACDVGSDGNLLRGYEQFAYDGADYIALNEDLRSWTAADTAAQITRRKWEAAGVAEHDRNYLEGTCVEWLGRYLENGKETLQRA"
        "EPPNTQVTXHPISEHDVTLRCWALGFYPAEITLTWHHNGEDLTQDTELVETRPAGDGTFQKWEAVVVPPGQDTRAIAASSAHHPHHLDRCWCGSPCGHCGHDWSCDLEKEALRRKRTRLLSCCR"
    )
    d_r850 = decompose_domains(a0a7f8r850, mhc_class="I", chain="alpha")
    assert d_r850.status == "ok" and d_r850.mature_start == 20
    assert d_r850.groove1_len == 90 and d_r850.groove1.startswith("GSHSLRYFSTAV")
    assert "imgt_recovered_sp_overcut" in d_r850.flags

    # 5. Negative control: truncated-SP fish Class I (A0A3Q2QRL6) must not claim bogus <12 aa mature_start
    a0a3q2qrl6 = (
        "MSLLFLPVTHSLMYFYTASSGVTNIPSYVSVGLVDDVQISYCDSNINRAIPKQEWMKKVDSKYPTYWEEETQTCWEKQKTFRLNLEIAKHRFNQTE"
        "GAHIFQQMIGCEWDDETGEVSGYDQFSYDGEDFIILDLRTQTWIAPKQQAVFTTYKWNQNRYAVEYETSYLTQTCVEWLKKYVDYGRSSLLRT"
        "DLPSVSFLQKSSSSPVSCHATGFYPDRAEMFWRKDEEEVYYGVVKGEILPNNDGTFQMSVDIDLSSVTPEDWSKYECVFQLYGVNEDIIHRLEKTIMNPEINPEINPEMNPEINPEMNPEMNPEINPEMNPELYLQKSNFISI"
    )
    d_fish = decompose_domains(a0a3q2qrl6, mhc_class="I", chain="alpha")
    assert d_fish.mature_start == 20
    assert "imgt_recovered_sp_overcut" not in d_fish.flags


def test_recover_upstream_extended_class_i_alpha1_issue_201():
    """Issue #201: Recover intact Class I alpha1 grooves on upstream-extended alpha2_only records."""
    from mhcseqs.domain_features import infer_structural_domains
    from mhcseqs.domain_parsing import decompose_domains
    from mhcseqs.imgt import IMGT_PAN_CLASS_GROOVE_SLOTS, align_groove_to_imgt
    from mhcseqs.pipeline import emit_full_row

    idx_h1_y7 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF1", "7"))
    idx_h1_y59 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF1", "59"))
    idx_h2_c11 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF2", "11"))
    idx_h2_c74 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF2", "74"))

    # 1. Octodon degus Class I (A0A6P6DWA5): 213-aa upstream extension + intact 90-aa GPHSLSYF... alpha1 + alpha2 + alpha3
    a0a6p6dwa5 = (
        "MLLCRPLQVATAWQPGLCGAADVNLSWLRQAPRRLRPRTGSRAPRSPGRVSFGRVPGGERGGRRSALGRRIQAARGGRGRPRCSPGLCAGSGRLSDKERPGREDRVRAASRVPAAAAGVSGQGAVKAGPEYLGAPGLPG"
        "VSVDLCLPVPGPPAWTLVTQCLLLTPIGCRLQHHPVSVAELHDSEPPTPEVGVMAPRTLLLLLSGTLVLTKPRE"
        "GPHSLSYFQVSVSRPGRAEPRYMEIGYVDRTEIVRFDSDAANPRMEPRAPWMEREGQAYWDRNTETVKGNAQVHISSLPNLREYYNQSPE"
        "SSQTFQSMYGCEVGPDGRFLGGYVQYAYDGADYIALDEDLSSWVTRQTEAQETQRKWVKTDLAERFKAYLQGTCVEWLHRHLENRNESLQRA"
        "DPPETRVTHHPISEEEVTLRCWALGFYPEEIAMTWQRDGQDLTQAMDPEETRPDGSGTFQKRVDMVVPSGEEQKYTCHVQHEGLSEPHTLRW"
        "ESPPQPPSPILGVVTAVIVLVAVFTGFGMMRRKKTAGVKGGSYVQSSSCDSAQDSDSSLMASKV"
    )
    d_dwa5 = decompose_domains(a0a6p6dwa5, mhc_class="I", chain="alpha")
    assert d_dwa5.status == "ok" and d_dwa5.mature_start == 0
    assert d_dwa5.groove1_len == 90 and d_dwa5.groove1.startswith("GPHSLSYFQVSV")
    assert d_dwa5.groove2_len == 93 and d_dwa5.ig_domain_len == 95
    assert "imgt_recovered_upstream_alpha1" in d_dwa5.flags
    doms_dwa5 = {d.role: (d.start, d.end) for d in infer_structural_domains(d_dwa5)}
    assert doms_dwa5["g_alpha1"] == (213, 303)
    assert doms_dwa5["g_alpha2"] == (303, 396)
    aln_dwa5 = align_groove_to_imgt(d_dwa5.groove1, d_dwa5.groove2, mhc_class="I")
    assert aln_dwa5.pan_class_fixed_seq[idx_h1_y7] == "Y"
    assert aln_dwa5.pan_class_fixed_seq[idx_h1_y59] == "Y"
    assert aln_dwa5.pan_class_fixed_seq[idx_h2_c11] == "C"
    assert aln_dwa5.pan_class_fixed_seq[idx_h2_c74] == "C"
    row_dwa5 = emit_full_row(
        "A0A6P6DWA5",
        {"allele_normalized": "A0A6P6DWA5", "gene": "", "mhc_class": "I", "chain": "alpha", "species_category": "other_mammal"},
        "longest",
        a0a6p6dwa5,
        d_dwa5,
    )
    assert row_dwa5["groove_status"] == "ok" and row_dwa5["groove1"] == d_dwa5.groove1

    # 2. Teleost Class I (Labeobarbus intermedius Q8MHN0): 104-aa upstream extension + intact 91-aa EKHSLYYI... alpha1
    q8mhn0 = (
        "MMMTIRKYCTSLPEYEVKSTGIRPNHDGTFQLRKSVEIQGNEKAEYDCFVHHRNFKSIIIKLGGFPGQTTESLSAETVSPAGRERAGESSDSSVTGSLEKVIQN"
        "EKHSLYYIYTALSKPVDLPGIYQFTAMGLLDDRQIDYYNSEEQKKIPKQTWMKEKMHEDYWEKGTQSRKSKEQWFNVNVDILMKRMRHNES"
        "DLHVLQWRHGCEVEQQGDEVKFSKGISEYGYDGDNFLSFDDKESQWVAPVDAALPTKRKWDNVPILNQYTKGYLEKECVDWLNKFREYGDKELRHGS"
        "APLAVHVFAKRSIKDRSKLKLTCMATGFYPRDVTLGIRKSRTFLSEDETESTGIRPNHDGSYQMRKSVETQEDEKTNYDCFVSHRTLKETIIVTWDGKYSPVTI"
    )
    d_q8 = decompose_domains(q8mhn0, mhc_class="I", chain="alpha")
    assert d_q8.status == "ok" and d_q8.mature_start == 0
    assert d_q8.groove1_len == 91 and d_q8.groove1.startswith("EKHSLYYIYTAL")
    assert "imgt_recovered_upstream_alpha1" in d_q8.flags

    # 3. Negative control: 53-aa retained intron between alpha1 and alpha2 (A0A5E4AU06) stays alpha2_only
    a0a5e4au06 = (
        "MEPGASLIFLLLLCESLVLTEIWAGSFSLRYFHTAVSRPSGGQPWYVAVGYVDDTQFVRFDSDAADPRMEPRAPWIEQEGLEYWEEQTQRAKDTARSFRVNMRTLRGYYNQSDS"
        "AAGHDPHPSRMCRGDSPLLPLTWPDLNLEKAHGDSLQFRFGFGPTAPEIRTRP"
        "GSHTLQWTYGCDVGPDGRFLRGHDQFAYDGTDYISLNEDLRSWTAANTAAQISKHKSEAAQEAKYQRAYLEGECVEWLLRHLENGKETLQRV"
        "DPPKTHVTHHPSPEGDVTLRCWALGFYPKEITLTWRRDGEDQTQDMELVETRPAGDGNFQKWAAVVVPAGEEQRYTCHVHHEGLPEPLTLRWE"
        "PPPQATIPILGIVAAVIVLVVTGAVVGFVLWRKKNTGIKKGPYAPALWNDSAQSSDVSLTT"
    )
    d_au06 = decompose_domains(a0a5e4au06, mhc_class="I", chain="alpha")
    assert d_au06.status == "alpha2_only"
    assert "imgt_recovered_upstream_alpha1" not in d_au06.flags


def test_inferred_from_alpha3_imgt_gate_issue_204():
    """Issue #204: Gate inferred_from_alpha3 parses via IMGT to rescue exon-3-deleted alpha1+alpha3 and reject CD74."""
    from mhcseqs.domain_features import infer_structural_domains
    from mhcseqs.domain_parsing import decompose_domains
    from mhcseqs.imgt import IMGT_PAN_CLASS_GROOVE_SLOTS, align_groove_to_imgt

    idx_h1_y7 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF1", "7"))
    idx_h1_y59 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF1", "59"))
    idx_h2_c11 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF2", "11"))

    # 1. Exon-3-deleted alpha1+alpha3 isoform (A0A9J7F0H1) -> rerouted to alpha1_only with intact 90-aa alpha1 & alpha3
    a0a9j7f0h1 = (
        "MQCPRRPHALTGTATAPVSVNIYFKCSVYFTWHRHAVGLGRFRDTGTNSAQSTAQDTDDSAVLTPIGEIPGNQPASPRAPADCGTGHSDLRWGVMAPRTLLLLLAAALAPTQTRA"
        "GSHSLRYFYTIESRPGLGEPRFISVGYVDDTQFVRFDSDAENPRYEPRAPWMEREGPEYWERSTRRAKDRQQIFRVNLRTAIGYYNQSKG"
        "DPPKTHVTHHPRPEGKVTLKCWALGFYPADITLTWMKDEEELTQYMELVETRPSGDGTFQKWAAVEVPVGEEQKYTCHVEHEGLPEPLTLRWE"
        "PPQSTITIMTIAGAVLGAVILVCIIGGVMMWMKKNSGGEGVFAPAACQQDQCPEV"
    )
    d_f0h1 = decompose_domains(a0a9j7f0h1, mhc_class="I", chain="alpha")
    assert d_f0h1.status == "alpha1_only" and d_f0h1.mature_start == 0
    assert d_f0h1.groove1_len == 90 and d_f0h1.groove1.startswith("GSHSLRYFYTIE")
    assert d_f0h1.groove2 == "" and d_f0h1.ig_domain_len >= 90
    assert "rerouted_exon3_deleted_alpha1" in d_f0h1.flags
    doms_f0h1 = {d.role: (d.start, d.end) for d in infer_structural_domains(d_f0h1)}
    assert doms_f0h1["g_alpha1"] == (115, 205)
    assert doms_f0h1["c1_alpha3"][0] == 208
    assert a0a9j7f0h1[slice(*doms_f0h1["c1_alpha3"])] == d_f0h1.ig_domain
    aln_f0h1 = align_groove_to_imgt(d_f0h1.groove1, d_f0h1.groove2, mhc_class="I")
    assert aln_f0h1.pan_class_fixed_seq[idx_h1_y7] == "Y"
    assert aln_f0h1.pan_class_fixed_seq[idx_h1_y59] == "Y"
    assert aln_f0h1.pan_class_fixed_seq[idx_h2_c11] == "X"

    # 2. Upstream-junk + intact alpha2 + alpha3 (A0A3N0XPU1) -> rerouted to alpha2_only
    a0a3n0xpu1 = (
        "MPVTIDRNLMEDTLSQSGCVSTGAEQATRAILDSFLWKLSVKLNLMEVTENTHSTPTDTHQKHFLHYKFTVLTKADTFPEFSAEVAADGRRIKHFSDDERVWILTEDDWTEPPKDPPGSRNWFIHQIR"
        "TLTNCTNSQCSELHVLQRIIGCELEKLPDGTVNLTVFDEYGFDGEDFISFNSDTMKWIDKNPKAKETKEEWDHQTGRNQFLKYFLKNYMNWISTFNNTKQSS"
        "PDVRVSVRKAPDDDSKLVLTCLATGFYPRDVQMNIRLNRNILEDQTSSGIRPNDDETFQMRISVKINRNLKGSYDCRLTHSSLTEPVSVKWDGRCSDCETDHTMIVIAGVAAAVVLAVIVIIT"
        "GYCIYKQKSSQCFGVLDVTAVGWSAAWLVDEDSQQPLDGKSAPVKDQFSTSFFQHDPSNFSAVVKVVVLQRLACLDSIVLKEKVRSVLRCDPPLRRCYGA"
    )
    d_xpu1 = decompose_domains(a0a3n0xpu1, mhc_class="I", chain="alpha")
    assert d_xpu1.status == "alpha2_only" and d_xpu1.groove1 == "" and d_xpu1.groove2_len >= 90
    doms_xpu1 = {d.role: (d.start, d.end) for d in infer_structural_domains(d_xpu1)}
    assert doms_xpu1["g_alpha2"][0] > 100
    aln_xpu1 = align_groove_to_imgt(d_xpu1.groove1, d_xpu1.groove2, mhc_class="I")
    assert aln_xpu1.pan_class_fixed_seq[idx_h1_y59] == "X"
    assert aln_xpu1.pan_class_fixed_seq[idx_h2_c11] == "C"

    # 3. Non-MHC CD74 invariant chain (A0A5E4AYP6) -> rejected to missing_groove
    cd74 = (
        "MEDQRDLISNHEQLPILGQRPREQESKCSRGTLYTGFSVLVALLLAGQATTAYFLYQQQGRLDKLTVTSQNLQLENLRMKLPKPPKPVSQLRMATPLLMQALPMEGLRQGPKQNATKYGNMTQDHVMHLLLKSNPLKVYP"
        "QLKGSFPENLKHLKSTMDNLDWKVFENWLHQWLLFEMSKNSLEEKPTEAPTRVLTKCQEEVSHIPAVHPGAFRPKCDENGNYMPLQCHGSIGYCWCVFPNGTEVPHTRSRGRHDCSEPLDLEDVSSGLGVTKQDLGQVIM"
    )
    d_cd74 = decompose_domains(cd74, mhc_class="I", chain="alpha")
    assert d_cd74.status == "missing_groove"

    # 4. Negative control: genuine divergent zebrafish L-lineage MHC-I (mhc1lga F1RAH2) stays inferred_from_alpha3
    f1rah2 = (
        "MCKIIFLLLFLLPAAAPKGSHSLWVVATYIKGQTPFPEFSYVLMLDDITVMYYNSDTKTFFPRGNTTAEDDLYGSKDHLIIHDFMRSTFKDKWGLATKKLNKTDGVFALQQLVVLDLRAD"
        "SEPGQIISQNTFEGCITDEVRYVDKKLTYQGTLNVSAPVHHIHHEYVKYLCETLIHPFYFKTLKGYLIKRRNQINRKVKPKVRLILKANSDSGGFRVSCLATGFYPRHINLTLLRDGQPV"
        "SDHGVTGGDLLPNGDGTYQMRKSLEIRGEEREKHKYTCSATHLSLDKKLDITLEFDPGELFKSVIPAVLIVLSLVLVFITGVVIYKCWMRQAASPKKDYSPSSTSEESIGTTATHEPQQEAT"
    )
    d_f1 = decompose_domains(f1rah2, mhc_class="I", chain="alpha")
    assert d_f1.status == "inferred_from_alpha3"


def test_recover_class_ii_missing_groove_issue_206():
    """Issue #206: Lazily recover intact Class II alpha1/beta1 grooves on missing_groove chains."""
    from mhcseqs.domain_features import infer_structural_domains
    from mhcseqs.domain_parsing import decompose_domains
    from mhcseqs.imgt import IMGT_PAN_CLASS_GROOVE_SLOTS, align_groove_to_imgt
    from mhcseqs.pipeline import emit_full_row

    idx_h1_y7 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF1", "7"))
    idx_h2_c11 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF2", "11"))
    idx_h2_c74 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF2", "74"))

    # 1. Upstream-extended Class II beta with intact beta2 Ig (G1SHN5) -> ok
    g1shn5 = (
        "MPGSFLRFLFSQVGTSDLFGASFADCHSLLPLFSSMSRGMALLLPRSLRRAAVLAILVVLSSPAAEGHDSP"
        "KDFVVQFKCQCYFTNGTQRVQYVTRYIYNLEEHLRFDSDVGEYRAVTELGRPEAKSWNSQPDILERTRAEVDTVCRHNYQAELLTSLQR"
        "REKPMVTISPSKREVLDHHNMLVCSVTDFYPSQIKVRWFRNDQEETAGVVSTPLIRNGDWTFQILVMLEMTPQRGDVYTCQVEHPSVESPITVEWRVQA"
        "RDRNCGSPPSSSVPYMTACLSHTNSARLHLVAALSGYMLMSVAFPG"
    )
    d_g1 = decompose_domains(g1shn5, mhc_class="II", chain="beta")
    assert d_g1.status == "ok" and d_g1.mature_start == 0
    assert d_g1.groove2_len == 89 and d_g1.groove2.startswith("KDFVVQFKCQCY")
    assert d_g1.ig_domain_len >= 90 and "imgt_recovered_class_ii_groove" in d_g1.flags
    doms_g1 = {d.role: (d.start, d.end) for d in infer_structural_domains(d_g1)}
    assert doms_g1["g_beta1"] == (71, 160)
    assert doms_g1["c1_beta2"][0] == 160
    aln_g1 = align_groove_to_imgt(d_g1.groove1, d_g1.groove2, mhc_class="II")
    assert aln_g1.pan_class_fixed_seq[idx_h2_c11] == "C"
    assert aln_g1.pan_class_fixed_seq[idx_h2_c74] == "C"

    # 2. Upstream-extended Class II alpha with intact alpha2 Ig (A0A286X9L3) -> ok
    a0a286x9l3 = (
        "MLISSTYDYYQAVKPSISELFSVPSLPLDFIIVPFPTLVNCKFHTVCFKERMFQNKAVILSTFSLAFLLSLQGAGA"
        "IKADHVSTYAEFVQRSRPSGEFIFDIDEDEMFYVDLDSRQTVWRLLEFGQALSPLDAQAALTNIAILRNNLNIMIQRSNHTQA"
        "PSDPPEVTVFPKEPVELGKPNTLICHVDKFFPPVLNVTWLQNGQPVTEGASESIFLSRTDYNFHKFHYLTFLPNTEDVYDCKVEHWGLDEPYLKHWEPQE"
        "PVQVTETTETVVCALGLVVGLVGIIVGTVLIIRALRSRRDPRAQGPL"
    )
    d_x9 = decompose_domains(a0a286x9l3, mhc_class="II", chain="alpha")
    assert d_x9.status == "ok" and d_x9.mature_start == 0
    assert d_x9.groove1_len == 83 and d_x9.groove1.startswith("IKADHVSTYAEF")
    assert d_x9.ig_domain_len >= 90 and "imgt_recovered_class_ii_groove" in d_x9.flags
    aln_x9 = align_groove_to_imgt(d_x9.groove1, d_x9.groove2, mhc_class="II")
    assert aln_x9.pan_class_fixed_seq[idx_h1_y7] == "Y"

    # 3. Exon-3-deleted Class II alpha (A0A5F9CJS8) -> alpha1_only with exact mature_start=26
    a0a5f9cjs8 = (
        "MAISGGVPVLGFFIIAILMSPQKSWA"
        "IKEEHVIIQAEYFLSPDDLGEFMFDFDGDEIFHVDMDKKETVWRLKEFGQFASFEAQGALANIAVDRANLDIMIKRSNHTPD"
        "TNEFEARTPLPETTENVVCALGLVVGLVGIIVGTIFIIKGVHKGNATERRGTL"
    )
    d_cj = decompose_domains(a0a5f9cjs8, mhc_class="II", chain="alpha")
    assert d_cj.status == "alpha1_only" and d_cj.mature_start == 26
    assert d_cj.groove1_len == 82 and d_cj.groove1.startswith("IKEEHVIIQAEY")
    row_cj = emit_full_row(
        "A0A5F9CJS8",
        {"allele_normalized": "A0A5F9CJS8", "gene": "", "mhc_class": "II", "chain": "alpha", "species_category": "other_mammal"},
        "longest",
        a0a5f9cjs8,
        d_cj,
    )
    assert row_cj["groove_status"] == "alpha1_only" and row_cj["groove1"] == d_cj.groove1

    # 4. Cys-mutated rodent Class II beta (H2-Ob / A0A8C6AFF2) -> beta1_only_fallback
    a0a8c6aff2 = (
        "NSTHFHIPGVSSIVILLILICFLNLMWPGSPA"
        "QDFMYQFKGTCYFTNGTQRVRLMARQIYNKEEILCFDSDVGVFVAVTEQRMSSAKSWNAQKDLLAEYQTSSFTVQR"
        "DLMEPIVTISPARKKPPQFADLLSDKYYPQQVKVRWFQNKEEETSGVVSTPLIQNGDWTYQILVMLEVIPQHGDVYTSHVAHPSLQSPITVEWWALSESAQNK"
        "MLNGIGSLVLELIFLGLGLSVHFCNKKGKSPLEKMASLLSGL"
    )
    d_ff2 = decompose_domains(a0a8c6aff2, mhc_class="II", chain="beta")
    assert d_ff2.status == "beta1_only_fallback" and d_ff2.groove2_len == 76
    assert d_ff2.groove2.startswith("QDFMYQFKGTCY")

    # 5. Negative control: Ig-only non-groove Class II alpha (A0A3N0XJN3) stays missing_groove
    a0a3n0xjn3 = (
        "MHVDLEKKAVIATSEPGKMLEEERKHIEYIKRKEEKLKMVCSAVKTVFLKSNNSLSRAAKPSVLLSAGGEQDQKYIKCVVHGFYPNVIRVRWTQKGRPVYFG"
        "VSSTGILPHRDGTFQMTSYLSLVNMNADGVTCEIEHLSLDGILKKTYEEKSQITEYVLWATVAFSLGFALPVFLTVIFIRIKKQTTEPPEDTSDGSKASLSLNLMNVSQET"
    )
    d_jn3 = decompose_domains(a0a3n0xjn3, mhc_class="II", chain="alpha")
    assert d_jn3.status == "missing_groove"


def test_shifted_ok_grooves_and_class_i_missing_groove_issue_207():
    """Issue #207: Re-anchor shifted upstream-extended ok parses and recover intact Class I missing_groove chains."""
    from mhcseqs.domain_features import infer_structural_domains
    from mhcseqs.domain_parsing import decompose_domains
    from mhcseqs.imgt import IMGT_PAN_CLASS_GROOVE_SLOTS, align_groove_to_imgt

    idx_h1_y7 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF1", "7"))
    idx_h1_y59 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF1", "59"))
    idx_h2_c11 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF2", "11"))
    idx_h2_c74 = IMGT_PAN_CLASS_GROOVE_SLOTS.index(("HALF2", "74"))

    # 1. Shifted Class II beta ok where upstream extension pushed beta1 into ig_domain (A0AAW0H996)
    a0aaw0h996 = (
        "HDATVAPQRPLGDSCGPDTDGAESSRGFGQGPPTNGGHFPGVPPSLLVAPLSTVLPGQGCASFCPMGCGDFRGGLGQAWIWSFGAAERYSVILSPEKIIPVST"
        "ARFLEYSTSECHFLNGTQRVLLVERYIYNREEYLRFDSDVGEFRAVNELGRLDAEYWNSRKEILDNRRAAVDTYCRHNYPIGEIEPKVTVYPTKKRPQ"
        "DHHNLLVCSVNGFYPGSIEIRWFRNGQEEKTGVVTTGLIRNGDWTFQTLVMLETVPQSEEVYTCQVEHPSLTSPVTVEWRAQSSSAQNKMLSGVGGFVLGLLFL"
        "GLGMFIFYRNQKGQTGVQPTGFLTRALLHQPMRTTKVQDPIPIDVAAE"
    )
    d_h9 = decompose_domains(a0aaw0h996, mhc_class="II", chain="beta")
    assert d_h9.status == "ok" and d_h9.groove2_len == 96 and d_h9.groove2.startswith("ARFLEYSTSECH")
    assert d_h9.ig_domain_len >= 80
    doms_h9 = {d.role: (d.start, d.end) for d in infer_structural_domains(d_h9)}
    assert doms_h9["g_beta1"] == (103, 199)
    aln_h9 = align_groove_to_imgt(d_h9.groove1, d_h9.groove2, mhc_class="II")
    assert aln_h9.pan_class_fixed_seq[idx_h2_c11] == "C" and aln_h9.pan_class_fixed_seq[idx_h2_c74] == "C"

    # 2. Shifted Class I ok lacking ig_domain (A0A5E4CT14 & A0ABM1TX44) -> re-anchored onto true alpha1 + alpha2
    a0a5e4ct14 = (
        "MARRTLFLVLLGVLALTETWEGDSQPRPHYFVSLLVTPLSSSASRSACSVSPAPAPPPFHRVSSNWDPGRTYPS"
        "GSHSLRYFDIAMTWPGRREYQYMTVGYVDNTPFVLFDSYSANPRMEPRAQWMDQVGPEYWEDQTRVCKNSAQIDLGNLRNLLGYHNQSEG"
        "GENPLGLVRVGAGWGRWLTTRTGPGSHTLQWTLGCEVGPDGRLLRGYHQAAYDGVDYLALNQDLHSWTAVDAAARITLHKWDTEFYRAYLEGPCVEWLHRYLEKGKEMLQRSSI"
    )
    d_ct = decompose_domains(a0a5e4ct14, mhc_class="I", chain="alpha")
    assert d_ct.status == "ok" and d_ct.groove1_len == 90 and d_ct.groove1.startswith("GSHSLRYFDIAM")
    assert d_ct.groove2_len == 88 and d_ct.groove2.startswith("GSHTLQWTLGCE")
    assert "imgt_realigned_shifted_groove" in d_ct.flags
    aln_ct = align_groove_to_imgt(d_ct.groove1, d_ct.groove2, mhc_class="I")
    assert aln_ct.pan_class_fixed_seq[idx_h1_y7] == "Y" and aln_ct.pan_class_fixed_seq[idx_h1_y59] == "Y"
    assert aln_ct.pan_class_fixed_seq[idx_h2_c11] == "C" and aln_ct.pan_class_fixed_seq[idx_h2_c74] == "C"

    # 3. Intact Class I alpha1+alpha2 stuck in missing_groove (A0A8C9PVR2) -> ok with exact mature_start=24
    a0a8c9pvr2 = (
        "MGVTAPRTLLLMLCGTLALTETWA"
        "GSHSLRYMETLESRPGRGESRFISVGYVDDTQFMRFDSDAKNPRQEPRAPWMGLEGPEYWEQNTRISENSAQNHRMCLNTLRGYYNQSEG"
        "GSHTLQRIYGWGGGYAYDGADYITLNDDLRSWTAADAAAQITQQKWEATGAAERRRAYLEGTCVEWLLRYLENGKDTLQRLASSFPVEKTESGY"
    )
    d_pv = decompose_domains(a0a8c9pvr2, mhc_class="I", chain="alpha")
    assert d_pv.status == "ok" and d_pv.mature_start == 24
    assert d_pv.groove1_len == 90 and d_pv.groove2_len == 81
    assert "imgt_recovered_class_i_groove" in d_pv.flags

    # 4. Disulfide-intact Class I alpha2 stuck in missing_groove (Halobaena caerulea F6LIC3) -> alpha2_only
    f6lic3 = (
        "AANLDQQYWDTQTQIFKNNQQIYRVDLDTLRHRYNQSG"
        "RAHTVQRMYGCDLLEDGSTRGFYQSAYNGRDFIALDMDTMTFTAADTAAQITKRKWEEDGTVAERQKHYLENTCIEWLRRYVSYGQAVLERK"
        "EPPMVRVSGKEAHGILTLYCRAYGFYPRPITVSWLKDGEVRDQETEWGSVAPNSDGTYYAWASIEARPEEKD"
    )
    d_f6 = decompose_domains(f6lic3, mhc_class="I", chain="alpha")
    assert d_f6.status == "alpha2_only" and d_f6.groove1 == "" and d_f6.groove2_len == 92
    aln_f6 = align_groove_to_imgt(d_f6.groove1, d_f6.groove2, mhc_class="I")
    assert aln_f6.pan_class_fixed_seq[idx_h2_c11] == "C" and aln_f6.pan_class_fixed_seq[idx_h2_c74] == "C"


def test_reference_boundaries_and_reconstructed_mouse_source():
    from mhcseqs.pipeline import emit_full_row

    refs = {row["source_id"]: row for row in load_b2m_references()}
    for accession, boundary in [("P61769", 20), ("E2RN10", 27)]:
        row = refs[accession]
        assert row["signal_peptide_seq"] == row["sequence"][:boundary]
        full = emit_full_row(row["two_field_allele"], row, "unique", row["sequence"], None)
        assert int(full["mature_start"]) == boundary
        assert full["mature_sequence"] == row["sequence"][boundary:]
    assert refs["A0A850XU10"]["species_category"] == "bird"
    assert refs["A0A851WUN8"]["has_signal_peptide"] == ""
    mouse = next(row for row in load_mouse_h2_references() if row["two_field_allele"] == "H2-K*bm8")
    assert (mouse["source"], mouse["source_id"]) == ("reconstructed", "PDB:2CLZ")


def test_b2m_issue_230_signal_evidence_and_fragment_status():
    """Issue #230: preserve UniProt SIGNAL evidence and fragment flag on B2M boundaries."""
    from mhcseqs.pipeline import emit_full_row

    rows = load_b2m_references()
    refs = {row["source_id"]: row for row in rows}

    # Experimentally annotated human P61769: complete precursor with PubMed ECO:0000269
    human = refs["P61769"]
    assert human["signal_peptide_len"] == "20"
    assert human["sequence"].startswith("M")
    assert human["source_is_fragment"] == "False"
    assert human["source_signal_evidence"] == "ECO:0000269"
    assert human["source_signal_evidence_source"] == "PubMed"
    human_full = emit_full_row(human["two_field_allele"], human, "unique", human["sequence"], None)
    assert (
        human_full["mature_start"],
        human_full["source_is_fragment"],
        human_full["source_signal_evidence"],
        human_full["source_signal_evidence_source"],
    ) == ("20", "False", "ECO:0000269", "PubMed")

    # Australian brushturkey A0A7L0VXT1: non-M fragment with SignalP ECO:0000256
    turkey = refs["A0A7L0VXT1"]
    assert turkey["signal_peptide_len"] == "20"
    assert not turkey["sequence"].startswith("M")
    assert turkey["source_is_fragment"] == "True"
    assert turkey["source_signal_evidence"] == "ECO:0000256"
    assert turkey["source_signal_evidence_source"] == "SAM:SignalP"

    # Bat G1P4M9: non-M leader with SignalP ECO:0000256 and NO UniProt fragment flag
    bat = refs["G1P4M9"]
    assert bat["signal_peptide_len"] == "26"
    assert not bat["sequence"].startswith("M")
    assert bat["source_is_fragment"] == "False"
    assert bat["source_signal_evidence"] == "ECO:0000256"
    assert bat["source_signal_evidence_source"] == "SAM:SignalP"
    bat_full = emit_full_row(bat["two_field_allele"], bat, "unique", bat["sequence"], None)
    assert (
        bat_full["mature_start"],
        bat_full["source_is_fragment"],
        bat_full["source_signal_evidence"],
        bat_full["source_signal_evidence_source"],
    ) == ("26", "False", "ECO:0000256", "SAM:SignalP")

    # All 25 non-methionine B2M leaders retain their coordinates and ECO:0000256 evidence:
    # 24 marked as UniProt fragments + 1 (G1P4M9) without a fragment flag.
    non_m = [r for r in rows if r["has_signal_peptide"] == "True" and not r["signal_peptide_seq"].startswith("M")]
    assert len(non_m) == 25
    assert all(r["source_signal_evidence"] == "ECO:0000256" for r in non_m)
    assert all(r["source_signal_evidence_source"] == "SAM:SignalP" for r in non_m)
    non_m_frags = [r for r in non_m if r["source_is_fragment"] == "True"]
    non_m_non_frags = [r for r in non_m if r["source_is_fragment"] == "False"]
    assert len(non_m_frags) == 24
    assert [r["source_id"] for r in non_m_non_frags] == ["G1P4M9"]

    # Inactive/deleted B2M entry retains empty unknown source_is_fragment and signal evidence
    deleted = refs["A0A851WUN8"]
    assert deleted["has_signal_peptide"] == ""
    assert deleted["source_is_fragment"] == ""
    assert deleted["source_signal_evidence"] == ""
    assert deleted["source_signal_evidence_source"] == ""


def test_verified_catalog_identities_recover_class_ii_domains(tmp_path, monkeypatch):
    from mhcseqs import pipeline
    from mhcseqs.datafiles import open_text_file
    from scripts.sp_ground_truth_eligibility import load_label_curation

    decisions = {a: row for a, row in load_label_curation().items() if row.get("catalog_identity") == "verified"}
    with open_text_file(pipeline._DIVERSE_MHC_CSV) as handle:
        selected = [row for row in csv.DictReader(handle) if row["uniprot_accession"] in decisions]
    fixture = tmp_path / "diverse.csv"
    with fixture.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(selected[0]))
        writer.writeheader()
        writer.writerows(selected)
    monkeypatch.setattr(pipeline, "_DIVERSE_MHC_CSV", fixture)
    loaded = {row["source_id"]: row for row in pipeline.load_diverse_mhc_references()}
    assert set(loaded) == {a for a, row in decisions.items() if row["disposition"] == "include"}
    for accession, row in loaded.items():
        assert (row["mhc_class"], row["chain"]) == ("II", decisions[accession]["chain"])
        record = pipeline.parse_domain_record(
            row["sequence"], mhc_class=row["mhc_class"], chain=row["chain"], gene=row["gene"], allele=row["two_field_allele"], species=row["species"]
        )
        if accession in {"C1BW82", "C1BZV0", "Q31291"} or accession in {f"D7PC0{i}" for i in range(10)}:
            assert record.ok and record.groove_seq
        if accession in {"B2CC08", "B2CC09", "B2CC10"}:
            assert record.groove2 and not record.groove1


def test_diverse_uniprot_gene_column_strips_prefixes_and_ref_tags_issue_248(tmp_path, monkeypatch):
    """Issue #248: load_diverse_mhc_references emits bare gene symbols without
    PascalCase species prefixes or raw ~ref: tags.
    """
    from mhcseqs import pipeline

    seq = "M" + "A" * 250
    fixture = tmp_path / "diverse_gene_norm.csv"
    with fixture.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["uniprot_accession", "gene", "mhc_class", "chain", "organism", "source_group", "sequence", "is_fragment"],
        )
        writer.writeheader()
        writer.writerow(
            {
                "uniprot_accession": "Q99991",
                "gene": "FelisCatus-DRA1",
                "mhc_class": "II",
                "chain": "alpha",
                "organism": "Felis catus",
                "source_group": "carnivore",
                "sequence": seq,
                "is_fragment": "False",
            }
        )
        writer.writerow(
            {
                "uniprot_accession": "Q99992",
                "gene": "SarcophilusHarrisii-DRA",
                "mhc_class": "II",
                "chain": "alpha",
                "organism": "Sarcophilus harrisii",
                "source_group": "marsupial",
                "sequence": seq,
                "is_fragment": "False",
            }
        )
        writer.writerow(
            {
                "uniprot_accession": "Q99993",
                "gene": "~ref:RattusSp|Q99993:MHC RT1.DOalpha",
                "mhc_class": "II",
                "chain": "alpha",
                "organism": "Rattus sp.",
                "source_group": "murine",
                "sequence": seq,
                "is_fragment": "False",
            }
        )
    monkeypatch.setattr(pipeline, "_DIVERSE_MHC_CSV", fixture)
    loaded = {r["source_id"]: r for r in pipeline.load_diverse_mhc_references()}
    assert loaded["Q99991"]["gene"] == "DRA1"
    assert loaded["Q99992"]["gene"] == "DRA"
    assert "~ref:" not in loaded["Q99993"]["gene"]
    assert "|" not in loaded["Q99993"]["gene"]


def test_rat_rt1_and_rano_queries_resolve_unified_rano_entries_issue_249():
    """Issue #249: curated rat alleles emit canonical Rano-* and resolve both RT1-* and Rano-* queries."""
    from mhcseqs.catalog import AlleleCatalog

    rat_rows = load_rat_rt1_references()
    cat = AlleleCatalog.from_rows(
        [
            {
                "two_field_allele": r["two_field_allele"],
                "representative_allele": r["allele_normalized"],
                "gene": r["gene"],
                "mhc_class": r["mhc_class"],
                "chain": r["chain"],
                "species": r["species"],
                "species_category": r["species_category"],
                "species_prefix": r["species_prefix"],
                "source": r["source"],
                "source_id": r["source_id"],
                "seq_len": r["seq_len"],
                "sequence": r["sequence"],
                "groove_status": "ok",
            }
            for r in rat_rows
        ]
    )
    for query, expected in (
        ("RT1-A1*c", "Rano-A1*c"),
        ("Rano-A1*c", "Rano-A1*c"),
        ("RT1-Ba*l", "Rano-Ba*l"),
        ("Rano-Ba*l", "Rano-Ba*l"),
        ("RT1-Db1*u", "Rano-Db1*u"),
        ("Rano-Db1*u", "Rano-Db1*u"),
        ("RT1-A*a", "Rano-A1*a"),
        ("RT1-Aa", "Rano-A1*a"),
        ("Rano-A*a", "Rano-A1*a"),
    ):
        hit = cat.get(query)
        assert hit is not None, f"Failed to resolve {query}"
        assert hit.two_field_allele == expected

    # Multi-locus RT1^c expresses both A1*c and A2*c and must not silently alias (#255).
    for ambiguous in ("RT1-A*c", "RT1-Ac", "Rano-A*c"):
        assert cat.get(ambiguous) is None


def test_build_raw_index_replaces_shorter_ipd_rat_fragments_issue_255(tmp_path, monkeypatch):
    """Issue #255: full-length curated rat sequences replace shorter/empty IPD-MHC entries."""
    ipd_fasta = tmp_path / "ipd_rat.fasta"
    ipd_fasta.write_text(
        ">IPD-MHC:RT100001 Rano-Ba*l 78 bp\n"
        + "MPLSRALILGVLALTTMLSPCGGQDDIEADHVAAYGINMYQYYESRGQFTHEFDGDEEFYVDLDKKETIWRIPEFGQL\n"
        + ">IPD-MHC:RT100002 Rano-Ba*u 0 bp\n\n"
        + ">IPD-MHC:RT100003 Rano-A1*c 344 bp\n"
        + "SHSLRYFDIAVSRPGLGEPRYISVGYVDDTEFARYDSDAENRRYQPRARWMEREGPEYWERNTPIYKGKEQTFRVNLR"
        + "TLRGYYNQSEGGSHTIQEMYGCDVGSDGSLLRGYEQFAYDGRDYIALNEDLKTWTAADFAARISRNKLERDGFADLHR"
        + "AYLEGECVESLRRYLELGKETLLRSDPPKAHVTLHPRPEGDVTLRCWALGFYPADITLTWQLNGEDLTQDMELVETRP"
        + "AGDGTFQKWASVVVPLGKEQNYTCRVEHEGLPKPLSQRWEPSLSTESNMETYVIYIVLGAVAIIAAVIIGALVAVVRK"
        + "RRRNTGGKGVYTPAPGRDSSQSSDVSLPDCKA\n",
        encoding="utf-8",
    )
    monkeypatch.setattr("mhcseqs.pipeline.load_b2m_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_mouse_h2_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_diverse_mhc_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_genbank_saha_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_curated_genbank_references", lambda: [])

    out_csv = tmp_path / "raw.csv"
    stats = build_raw_index([(ipd_fasta, "ipd_mhc")], out_csv)
    assert stats["replaced"] >= 3

    with out_csv.open("r", encoding="utf-8") as handle:
        by_allele = {row["two_field_allele"]: row for row in csv.DictReader(handle)}

    assert len(by_allele["Rano-Ba*l"]["sequence"]) == 256
    assert by_allele["Rano-Ba*l"]["source_id"] == "AY626196"
    assert len(by_allele["Rano-Ba*u"]["sequence"]) == 256
    assert by_allele["Rano-Ba*u"]["source_id"] == "AY626198"
    assert len(by_allele["Rano-A1*c"]["sequence"]) == 345
    assert by_allele["Rano-A1*c"]["source_id"] == "Q95565"


def test_pipeline_audit_fixes_nested_mature_dedup_rna_and_scoring(tmp_path, monkeypatch):
    """Issue #283: nested_longest_mature returns longest mature; build_raw_index prefers longer protein and rejects RNA; monotonic priors."""
    from mhcseqs.domain_types import _soft_prior_score
    from mhcseqs.pipeline import _classify_group, emit_full_row

    # 1. _classify_group nested_longest_mature picks the longest mature sequence, not a longer raw SP with shorter mature
    r_long_raw_short_mat = {
        "allele_normalized": "HLA-A*02:01:01:01",
        "sequence": ("M" * 40) + ("A" * 180),
        "signal_peptide_len": "40",
        "source": "imgt",
    }
    r_short_raw_long_mat = {
        "allele_normalized": "HLA-A*02:01:01:02",
        "sequence": ("M" * 10) + ("A" * 200),
        "signal_peptide_len": "10",
        "source": "imgt",
    }
    rep, _, policy, _ = _classify_group("HLA-A*02:01", [r_long_raw_short_mat, r_short_raw_long_mat])
    assert policy == "nested_longest_mature"
    assert rep is r_short_raw_long_mat

    # 2. build_raw_index rejects RNA sequences containing U before U->X translation and keeps longer same-source protein
    rna_and_dup = tmp_path / "test.fasta"
    short_prot = "GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDGETRKVKAHSQTHRVDLGTLRGYYNQSEA"
    long_prot = (
        "MAVMAPRTLVLLLSGALALTQTWA" + short_prot + "GSHTVQRMYGCDVGSDWRFLRGYHQYAYDGKDYIALKEDLRSWTAADMAAQTTKHKWEAAHVAEQLRAYLEGTCVEWLRRYLENGKETLQRTD"
    )
    rna_and_dup.write_text(
        ">HLA:HLA00001 A*01:01:01:01 30 bp\n"
        + "AUGCGAUGCUAGCUAGCUAGCUAGCUAGCU\n"
        + ">HLA:HLA00002 A*02:01:01:01 90 bp\n"
        + short_prot
        + "\n"
        + ">HLA:HLA00003 A*02:01:01:01 206 bp\n"
        + long_prot
        + "\n",
        encoding="utf-8",
    )
    monkeypatch.setattr("mhcseqs.pipeline.load_b2m_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_mouse_h2_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_diverse_mhc_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_genbank_saha_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_curated_genbank_references", lambda: [])
    monkeypatch.setattr("mhcseqs.pipeline.load_rat_rt1_references", lambda: [])
    out_csv = tmp_path / "raw_dedup.csv"
    stats = build_raw_index([(rna_and_dup, "imgt")], out_csv)
    assert stats["skipped_nucleotide"] == 1
    assert stats["replaced"] == 1
    with out_csv.open("r", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 1
    assert rows[0]["sequence"] == long_prot

    # 3. emit_full_row preserves alpha2_only groove2 when mature_start shifts
    from mhcseqs.domain_types import AlleleRecord

    a2_seq = "MAVMAPRTLVLLLSGALALTQTWAGSHTVQRMYGCDVGSDWRFLRGYHQYAYDGKDYIALKEDLRSWTAADMAAQTTKHKWEAAHVAEQLRAYLEGTCVEWLRRYLENGKETLQRTD"
    a2_rec = AlleleRecord(
        allele="HLA-A*02:01",
        gene="A",
        mhc_class="I",
        chain="alpha",
        sequence=a2_seq,
        seq_len=len(a2_seq),
        mature_start=0,
        groove1="",
        groove2=a2_seq[24:],
        groove_seq=a2_seq[24:],
        groove1_len=0,
        groove2_len=len(a2_seq) - 24,
        status="alpha2_only",
    )
    emitted = emit_full_row("HLA-A*02:01", {"gene": "A", "mhc_class": "I", "chain": "alpha", "species_category": "human"}, "unique", a2_seq, a2_rec)
    assert emitted["groove1"] == ""
    assert emitted["groove2"] == a2_seq[24:]

    # 4. _soft_prior_score is strictly decreasing past both hard bounds
    assert _soft_prior_score(116, 90, (75, 100), (65, 115)) < _soft_prior_score(115, 90, (75, 100), (65, 115))
    assert _soft_prior_score(64, 90, (75, 100), (65, 115)) < _soft_prior_score(65, 90, (75, 100), (65, 115))
