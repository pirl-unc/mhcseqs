import csv

from mhcseqs.validate import (
    MIN_RELEASE_ARTIFACT_COUNTS,
    VALID_AA,
    check_b2m,
    check_groove_row,
    check_mature_sequence,
    check_signal_peptide,
    check_valid_aa,
    format_validation_report,
    validate_release_artifact_counts,
)


def test_valid_aa_set():
    # All 20 standard amino acids + X
    for aa in "ACDEFGHIKLMNPQRSTVWY":
        assert aa in VALID_AA
    assert "X" in VALID_AA
    # These should not be in the set
    assert "J" not in VALID_AA
    assert "O" not in VALID_AA
    assert "U" not in VALID_AA


def test_check_valid_aa_clean():
    warnings = check_valid_aa("ACDEFGHIKLMNPQRSTVWY", "test")
    assert warnings == []


def test_check_valid_aa_invalid():
    warnings = check_valid_aa("ACDEFJ", "test")
    assert len(warnings) == 1
    assert "invalid characters" in warnings[0]


def test_check_signal_peptide_no_sp():
    row = {"has_signal_peptide": "False", "signal_peptide_len": "0"}
    assert check_signal_peptide(row) == []


def test_check_signal_peptide_valid():
    row = {
        "has_signal_peptide": "True",
        "signal_peptide_len": "24",
        "signal_peptide_seq": "MAVMAPRTLVLLLSGALALTQTWA",
        "allele_normalized": "HLA-A*02:01",
        "mhc_class": "I",
        "chain": "alpha",
    }
    warnings = check_signal_peptide(row)
    assert warnings == []


def test_check_signal_peptide_no_met():
    row = {
        "has_signal_peptide": "True",
        "signal_peptide_len": "20",
        "signal_peptide_seq": "XAVMAPRTLVLLLSGALALT",
        "allele_normalized": "test",
        "mhc_class": "I",
        "chain": "alpha",
    }
    warnings = check_signal_peptide(row)
    assert any("does not start with M" in w for w in warnings)


def test_check_signal_peptide_unusual_length():
    row = {
        "has_signal_peptide": "True",
        "signal_peptide_len": "50",
        "signal_peptide_seq": "M" + "A" * 49,
        "allele_normalized": "test",
        "mhc_class": "I",
        "chain": "alpha",
    }
    warnings = check_signal_peptide(row)
    assert any("unusual SP length" in w for w in warnings)


def test_check_signal_peptide_issue_195_accepts_39_41aa_and_flags_readthrough():
    """Issue #195: real 39-41 aa vertebrate SPs (SLA-6, SLA-DOB1) pass; >=44 aa readthroughs warn."""
    sla6_41aa = {
        "has_signal_peptide": "True",
        "signal_peptide_len": "41",
        "signal_peptide_seq": "M" + "ALV" * 13 + "A",
        "allele_normalized": "SLA-6*01:01",
        "mhc_class": "I",
        "chain": "alpha",
    }
    assert check_signal_peptide(sla6_41aa) == []

    sla_dob_40aa = {
        "has_signal_peptide": "True",
        "signal_peptide_len": "40",
        "signal_peptide_seq": "M" + "ALV" * 13,
        "allele_normalized": "SLA-DOB1*01:01",
        "mhc_class": "II",
        "chain": "beta",
    }
    assert check_signal_peptide(sla_dob_40aa) == []

    readthrough_44aa = {
        "has_signal_peptide": "True",
        "signal_peptide_len": "44",
        "signal_peptide_seq": "M" + "ALV" * 14 + "A",
        "allele_normalized": "A0A6P7QDJ6",
        "mhc_class": "I",
        "chain": "alpha",
    }
    assert any("unusual SP length" in w for w in check_signal_peptide(readthrough_44aa))


def test_check_b2m_valid():
    row = {
        "sequence": "M" + "A" * 24 + "C" + "A" * 54 + "C" + "A" * 19,  # 100 aa, canonical 55-aa Ig-fold disulfide
        "allele_normalized": "B2M_human",
    }
    assert check_b2m(row) == []


def test_check_b2m_accepts_five_cys_with_sp_cysteines():
    """Issue #182: fish/reptile B2M with SP cysteines + canonical Ig-fold disulfide should pass."""
    # Real Paralichthys olivaceus (Q8AYH8) 5-Cys precursor: 3 SP Cys + Cys43-Cys98 (sep 55)
    row = {
        "sequence": "MGLLICSLLLGLLCCSMAKDTPPKVEVYTREPEEFGKPNSFICHVSGFYPPQINITLLKDGKEIPNTQQTDLAFEANWYYYLTKHVSFTPKEDDEFICRVTHMGKSKDHFLMIGL",
        "allele_normalized": "B2M_paralichthys_olivaceus",
    }
    assert check_b2m(row) == []


def test_check_b2m_rejects_missing_or_shifted_disulfide():
    """Issue #182: B2M without canonical Ig-fold disulfide or with C-terminal readthrough tail warns."""
    no_ss = {
        "sequence": "M" + "A" * 20 + "CC" + "A" * 77,
        "allele_normalized": "B2M_bad_ss",
    }
    assert any("missing canonical Ig-fold disulfide" in w for w in check_b2m(no_ss))

    c_tail_readthrough = {
        "sequence": "M" + "A" * 24 + "C" + "A" * 54 + "C" + "A" * 38,  # 119 aa, c_tail=38 > 28
        "allele_normalized": "B2M_bad_tail",
    }
    assert any("outside canonical B2M geometry" in w for w in check_b2m(c_tail_readthrough))


def test_all_shipped_b2m_sequences_pass_check_b2m():
    """Issue #182: every curated entry in b2m_sequences.csv passes check_b2m() with 0 warnings."""
    from mhcseqs.pipeline import load_b2m_references

    b2m_rows = load_b2m_references()
    assert len(b2m_rows) >= 250
    warnings = [w for r in b2m_rows for w in check_b2m(r)]
    assert warnings == []


def test_b2m_issue_230_validation_distinguishes_fragment_and_signal_evidence(tmp_path):
    """Issue #230: validation keeps all 25 non-M B2M leaders visible and reports fragment + ECO evidence."""
    from mhcseqs.pipeline import FULL_FIELDS, RAW_FIELDS, emit_full_row, load_b2m_references
    from mhcseqs.validate import format_validation_report, validate_build

    b2m_rows = load_b2m_references()
    refs = {r["source_id"]: r for r in b2m_rows}

    # Experimental full-length human P61769 emits no SP warning
    assert check_signal_peptide(refs["P61769"]) == []

    # Fragment brushturkey A0A7L0VXT1 and non-fragment bat G1P4M9 both warn with distinct provenance
    w_turkey = check_signal_peptide(refs["A0A7L0VXT1"])
    assert len(w_turkey) == 1
    assert "does not start with M" in w_turkey[0]
    assert "source_is_fragment=True" in w_turkey[0]
    assert "signal_evidence=ECO:0000256 [SAM:SignalP]" in w_turkey[0]

    w_bat = check_signal_peptide(refs["G1P4M9"])
    assert len(w_bat) == 1
    assert "does not start with M" in w_bat[0]
    assert "source_is_fragment=False" in w_bat[0]
    assert "signal_evidence=ECO:0000256 [SAM:SignalP]" in w_bat[0]

    # End-to-end validate_build + report across all shipped B2M references
    raw_csv = tmp_path / "mhc-seqs-raw.csv"
    full_csv = tmp_path / "mhc-full-seqs.csv"
    with raw_csv.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=RAW_FIELDS)
        writer.writeheader()
        writer.writerows(b2m_rows)
    with full_csv.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FULL_FIELDS)
        writer.writeheader()
        for r in b2m_rows:
            writer.writerow(emit_full_row(r["two_field_allele"], r, "unique", r["sequence"], None))

    warnings, stats = validate_build(raw_csv, full_csv)
    sp_non_m_warnings = [w for w in warnings if "signal peptide does not start with M" in w]
    assert len(sp_non_m_warnings) == 25
    assert stats["sp_non_met_total"] == 25
    assert stats["sp_non_met_fragment_predicted"] == 24
    assert stats["sp_non_met_non_fragment_predicted"] == 1
    assert stats["sp_non_met_other"] == 0

    report = format_validation_report(warnings, stats)
    assert "Non-M leaders: 25 (fragment+predicted=24, non-fragment+predicted=1, other=0)" in report


def test_check_b2m_empty():
    row = {"sequence": "", "allele_normalized": "B2M_test"}
    warnings = check_b2m(row)
    assert any("empty sequence" in w for w in warnings)


def test_check_b2m_unusual_length():
    row = {"sequence": "M" + "CC" + "A" * 7, "allele_normalized": "B2M_test"}
    warnings = check_b2m(row)
    assert any("unusual length" in w for w in warnings)


def test_check_groove_row_not_applicable():
    row = {"groove_status": "not_applicable", "two_field_allele": "MICA"}
    assert check_groove_row(row) == []


def test_check_groove_row_ok_class_i():
    row = {
        "two_field_allele": "HLA-A*02:01",
        "groove_status": "ok",
        "mhc_class": "I",
        "chain": "alpha",
        "groove1": "A" * 90,
        "groove2": "A" * 93,
    }
    assert check_groove_row(row) == []


def test_check_groove_row_unusual_length():
    row = {
        "two_field_allele": "test",
        "groove_status": "ok",
        "mhc_class": "I",
        "chain": "alpha",
        "groove1": "A" * 50,  # too short
        "groove2": "A" * 93,
    }
    warnings = check_groove_row(row)
    assert any("alpha1 half length" in w for w in warnings)


def test_check_groove_row_accepts_human_dma_97aa_alpha_groove():
    """Issue #166: canonical 97-aa HLA-DMA alpha1 groove should not trigger a length warning."""
    row = {
        "two_field_allele": "HomoSapiens-DMA*01:01",
        "groove_status": "ok",
        "mhc_class": "II",
        "chain": "alpha",
        "groove1": "A" * 97,
        "groove2": "",
    }
    assert check_groove_row(row) == []


def test_check_mature_sequence_valid():
    row = {
        "two_field_allele": "test",
        "mature_sequence": "A" * 300,
        "mhc_class": "I",
        "chain": "alpha",
    }
    assert check_mature_sequence(row) == []


def test_check_mature_sequence_too_many_x():
    row = {
        "two_field_allele": "test",
        "mature_sequence": "X" * 50 + "A" * 50,
        "mhc_class": "I",
        "chain": "alpha",
    }
    warnings = check_mature_sequence(row)
    assert any("unknown residues" in w for w in warnings)


def test_format_validation_report_no_warnings():
    report = format_validation_report([], {"raw_total": 100, "full_total": 90, "groove_total": 80, "groove_ok": 75})
    assert "Validation Summary" in report
    assert "No warnings!" in report
    assert "100" in report


def test_format_validation_report_with_warnings():
    warnings = ["SP(test): unusual SP length 50 (expected 15-35)"]
    report = format_validation_report(warnings, {"raw_total": 10, "full_total": 10, "groove_total": 10, "groove_ok": 9})
    assert "Warnings: 1 total" in report
    assert "unusual SP length" in report


def test_format_validation_report_shows_all_by_default():
    """All warnings should be shown when max_warnings_per_type is None."""
    warnings = [f"SP(allele_{i}): unusual SP length {40 + i}" for i in range(10)]
    report = format_validation_report(warnings, {"raw_total": 10, "full_total": 10})
    # All 10 warnings should appear
    for i in range(10):
        assert f"allele_{i}" in report
    assert "... and" not in report


def test_format_validation_report_truncates_when_requested():
    """max_warnings_per_type should limit output per category."""
    warnings = [f"SP(allele_{i}): unusual SP length {40 + i}" for i in range(10)]
    report = format_validation_report(warnings, {"raw_total": 10, "full_total": 10}, max_warnings_per_type=3)
    assert "allele_0" in report
    assert "allele_2" in report
    assert "allele_3" not in report
    assert "... and 7 more" in report


def _write_count_fixture(path, fieldnames, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def test_validate_release_artifact_counts_accepts_healthy_counts(tmp_path):
    raw_csv = tmp_path / "raw.csv"
    full_csv = tmp_path / "full.csv"
    _write_count_fixture(
        raw_csv,
        ["source", "species"],
        [
            {"source": "imgt", "species": "Homo sapiens"},
            {"source": "imgt", "species": "Homo sapiens"},
            {"source": "ipd_mhc", "species": "Macaca mulatta"},
        ],
    )
    _write_count_fixture(
        full_csv,
        ["allele", "species", "mhc_class", "is_functional"],
        [
            {
                "allele": "a",
                "species": "Homo sapiens",
                "mhc_class": "I",
                "is_functional": "True",
            },
            {
                "allele": "b",
                "species": "Macaca mulatta",
                "mhc_class": "II",
                "is_functional": "True",
            },
        ],
    )

    errors, counts = validate_release_artifact_counts(
        raw_csv,
        full_csv,
        minimums={"raw_total": 3, "full_total": 2, "raw_imgt": 2, "raw_human": 2},
    )

    assert errors == []
    assert counts == {
        "raw_total": 3,
        "full_total": 2,
        "raw_imgt": 2,
        "raw_human": 2,
        "functional_total": 2,
        "functional_human": 1,
        "functional_class_i": 1,
        "functional_class_ii": 1,
    }


def test_validate_release_artifact_counts_reports_each_regression(tmp_path):
    raw_csv = tmp_path / "raw.csv"
    full_csv = tmp_path / "full.csv"
    _write_count_fixture(raw_csv, ["source", "species"], [{"source": "ipd_mhc", "species": "Macaca mulatta"}])
    _write_count_fixture(full_csv, ["allele"], [])

    errors, _ = validate_release_artifact_counts(
        raw_csv,
        full_csv,
        minimums={"raw_total": 2, "full_total": 1, "raw_imgt": 1, "raw_human": 1},
    )

    assert len(errors) == 4
    assert any("raw_imgt=0" in error for error in errors)
    assert any("raw_human=0" in error for error in errors)


def test_release_artifact_minimums_cover_hla_source_loss():
    assert MIN_RELEASE_ARTIFACT_COUNTS["raw_imgt"] >= 20_000
    assert MIN_RELEASE_ARTIFACT_COUNTS["raw_human"] >= 20_000
    assert MIN_RELEASE_ARTIFACT_COUNTS["functional_human"] >= 20_000
    assert MIN_RELEASE_ARTIFACT_COUNTS["functional_class_i"] >= 30_000
    assert MIN_RELEASE_ARTIFACT_COUNTS["functional_class_ii"] >= 18_000


def test_validate_build_flags_unparseable_two_field_allele(tmp_path):
    from mhcseqs.validate import validate_build

    raw_csv = tmp_path / "raw.csv"
    full_csv = tmp_path / "full.csv"
    _write_count_fixture(raw_csv, ["allele_normalized", "sequence", "has_signal_peptide", "gene"], [])
    _write_count_fixture(
        full_csv,
        ["two_field_allele", "source", "source_id", "mhc_class", "chain", "groove_status", "groove1", "groove2", "mature_sequence"],
        [
            {
                "two_field_allele": "SLA-1*01:01",
                "source": "ipd_mhc",
                "source_id": "SLA00001",
                "mhc_class": "I",
                "chain": "alpha",
                "groove_status": "not_applicable",
                "groove1": "",
                "groove2": "",
                "mature_sequence": "",
            },
            {
                "two_field_allele": "NotASpecies-1*01:01",
                "source": "ipd_mhc",
                "source_id": "SLA00002",
                "mhc_class": "I",
                "chain": "alpha",
                "groove_status": "not_applicable",
                "groove1": "",
                "groove2": "",
                "mature_sequence": "",
            },
            {
                "two_field_allele": "SarcophilusHarrisii-UA*uniprot:G3V1L5",
                "source": "uniprot",
                "source_id": "G3V1L5",
                "mhc_class": "I",
                "chain": "alpha",
                "groove_status": "not_applicable",
                "groove1": "",
                "groove2": "",
                "mature_sequence": "",
            },
            {
                "two_field_allele": "SarcophilusHarrisii*uniprot:G3V1L5 class I",
                "source": "uniprot",
                "source_id": "G3V1L5",
                "mhc_class": "I",
                "chain": "alpha",
                "groove_status": "not_applicable",
                "groove1": "",
                "groove2": "",
                "mature_sequence": "",
            },
            {
                "two_field_allele": "A0A125R585",
                "source": "uniprot",
                "source_id": "A0A125R585",
                "mhc_class": "I",
                "chain": "alpha",
                "groove_status": "not_applicable",
                "groove1": "",
                "groove2": "",
                "mature_sequence": "",
            },
            {
                "two_field_allele": "B2M_human",
                "source": "uniprot",
                "source_id": "P61769",
                "mhc_class": "I",
                "chain": "B2M",
                "groove_status": "not_applicable",
                "groove1": "",
                "groove2": "",
                "mature_sequence": "",
            },
        ],
    )
    warnings, stats = validate_build(raw_csv, full_csv)
    assert stats["unparseable_two_field_alleles"] == 2
    assert any("ALLELE_ROUNDTRIP(NotASpecies-1*01:01)" in w for w in warnings)
    assert any("ALLELE_ROUNDTRIP(A0A125R585)" in w for w in warnings)
    assert not any("SLA-1*01:01" in w for w in warnings)
    assert not any("G3V1L5" in w for w in warnings)
    assert not any("B2M_human" in w for w in warnings)


def test_check_groove_row_partial_fragments_and_pseudogenes():
    """Issue #184: align check_groove_row bounds with domain_scoring partial-fragment & pseudogene contract."""
    # Leaderless N-truncated Class I alpha1 (55 aa) is admitted down to 50 aa
    n_trunc = {
        "two_field_allele": "PanTroglodytes-B*15:01",
        "groove_status": "ok",
        "mhc_class": "I",
        "chain": "alpha",
        "sequence": "A" * 240,
        "mature_start": "0",
        "groove1": "A" * 55,
        "groove2": "A" * 92,
        "ig_domain_len": "93",
        "tail_len": "0",
    }
    assert check_groove_row(n_trunc) == []

    # C-terminally truncated Class I alpha2 (74 aa, no Ig/tail) is admitted down to 70 aa
    c_trunc = {
        "two_field_allele": "BoLA-1*001:01",
        "groove_status": "ok",
        "mhc_class": "I",
        "chain": "alpha",
        "sequence": "M" + "A" * 187,
        "mature_start": "24",
        "groove1": "A" * 90,
        "groove2": "A" * 74,
        "ig_domain_len": "0",
        "tail_len": "0",
    }
    assert check_groove_row(c_trunc) == []

    # Full-length Met-starting protein with short 74-aa alpha1 MUST still trigger a warning
    met_short = {
        "two_field_allele": "Test-A*01:01",
        "groove_status": "ok",
        "mhc_class": "I",
        "chain": "alpha",
        "sequence": "M" + "A" * 340,
        "mature_start": "24",
        "groove1": "A" * 74,
        "groove2": "A" * 92,
        "ig_domain_len": "93",
        "tail_len": "58",
    }
    assert any("alpha1 half length 74" in w for w in check_groove_row(met_short))

    # Non-functional pseudogene is exempt from functional groove-length warnings
    pseudo = {
        "two_field_allele": "CallithrixJacchus-B9*01:01Ps",
        "groove_status": "ok",
        "is_pseudogene": "True",
        "mhc_class": "I",
        "chain": "alpha",
        "sequence": "D" + "A" * 300,
        "mature_start": "0",
        "groove1": "A" * 113,
        "groove2": "A" * 93,
    }
    assert check_groove_row(pseudo) == []


def test_domain_spans_use_raw_positions_across_gaps():
    from mhcseqs.domain_types import AlleleRecord
    from mhcseqs.validate import check_domain_spans

    record = AlleleRecord(
        sequence="ZZAAQQBBBZCC",
        mhc_class="I",
        chain="alpha",
        groove1="AA",
        groove1_len=2,
        groove2="BBB",
        groove2_len=3,
        ig_domain="CC",
        ig_domain_len=2,
    )
    row = dict(sequence=record.sequence, domain_spans=record.domain_spans, groove1="AA", groove2="BBB", ig_domain="CC")
    assert record.domain_spans == "g_alpha1:3-4;g_alpha2:7-9;c1_alpha3:11-12"
    assert check_domain_spans(row) == []
    assert check_domain_spans(dict(row, domain_spans="g_alpha2:5-7"))
