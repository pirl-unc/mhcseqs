import csv
import json
import re
import sys
from types import SimpleNamespace
from unittest.mock import patch

import pytest

import mhcseqs
from mhcseqs import default_data_dir
from mhcseqs.__main__ import main


def test_default_data_dir():
    d = default_data_dir()
    assert isinstance(d, str)
    assert "mhcseqs" in d


def test_version_flag(capsys):
    with patch.object(sys, "argv", ["mhcseqs", "--version"]):
        with pytest.raises(SystemExit) as exc_info:
            main()
        assert exc_info.value.code == 0
    captured = capsys.readouterr()
    assert "mhcseqs" in captured.out
    assert "." in captured.out  # version string contains a dot


def test_no_args_prints_help(capsys):
    with patch.object(sys, "argv", ["mhcseqs"]):
        with pytest.raises(SystemExit) as exc_info:
            main()
        assert exc_info.value.code == 1


def test_data_list_reports_versioned_dataset(capsys, tmp_path, monkeypatch):
    monkeypatch.setattr("mhcseqs.__main__.default_data_dir", lambda: str(tmp_path))
    with patch.object(sys, "argv", ["mhcseqs", "data", "list"]):
        main()
    captured = capsys.readouterr()
    assert re.search(r"mhc-proteins\s+uniprot-2026_03-r1\s+not installed", captured.out)


def test_data_install_dispatches_version_and_sources(capsys, tmp_path, monkeypatch):
    monkeypatch.setattr("mhcseqs.__main__.default_data_dir", lambda: str(tmp_path))
    records = tmp_path / "records.csv.gz"
    manifest = tmp_path / "manifest.json"
    source_root = tmp_path / "source-bundle"
    curation = source_root / "sp_ground_truth_label_curation.csv"
    seen = []

    def install(version, *, data_dir, force):
        seen.append(("records", version, data_dir, force))
        return SimpleNamespace(version=version, records=records, manifest=manifest)

    def install_sources(version, *, data_dir, force):
        seen.append(("sources", version, data_dir, force))
        return SimpleNamespace(root=source_root, label_curation=curation)

    monkeypatch.setattr("mhcseqs.__main__.install_mhc_protein_dataset", install)
    monkeypatch.setattr("mhcseqs.__main__.install_mhc_protein_source_bundle", install_sources)
    with patch.object(
        sys,
        "argv",
        ["mhcseqs", "data", "install", "mhc-proteins", "--version", "uniprot-2026_03-r1", "--with-sources"],
    ):
        main()

    assert seen == [
        ("records", "uniprot-2026_03-r1", tmp_path, False),
        ("sources", "uniprot-2026_03-r1", tmp_path, False),
    ]
    assert str(records) in capsys.readouterr().out


def test_data_path_prints_only_validated_cache(capsys, tmp_path, monkeypatch):
    monkeypatch.setattr("mhcseqs.__main__.default_data_dir", lambda: str(tmp_path))
    records = tmp_path / "records.csv.gz"
    seen = []

    def validate(version, *, data_dir):
        seen.append((version, data_dir))
        return SimpleNamespace(version="uniprot-2026_03-r1", records=records)

    monkeypatch.setattr("mhcseqs.__main__.validate_mhc_protein_dataset", validate)
    with patch.object(sys, "argv", ["mhcseqs", "data", "path", "mhc-proteins"]):
        main()

    assert seen == [(None, tmp_path)]
    assert capsys.readouterr().out.strip() == str(records)


def test_data_path_rejects_corrupt_cache(capsys, tmp_path, monkeypatch):
    from mhcseqs.mhc_protein_dataset import mhc_protein_dataset_paths

    monkeypatch.setattr("mhcseqs.__main__.default_data_dir", lambda: str(tmp_path))
    paths = mhc_protein_dataset_paths(data_dir=tmp_path)
    paths.records.parent.mkdir(parents=True)
    paths.records.write_bytes(b"truncated")

    with patch.object(sys, "argv", ["mhcseqs", "data", "path", "mhc-proteins"]):
        with pytest.raises(SystemExit) as exc_info:
            main()

    assert exc_info.value.code == 1
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "missing or corrupt" in captured.err
    assert "--force" in captured.err


def test_data_list_marks_corrupt_version_invalid(capsys, tmp_path, monkeypatch):
    from mhcseqs.mhc_protein_dataset import mhc_protein_dataset_paths

    monkeypatch.setattr("mhcseqs.__main__.default_data_dir", lambda: str(tmp_path))
    paths = mhc_protein_dataset_paths(data_dir=tmp_path)
    paths.records.parent.mkdir(parents=True)
    paths.records.write_bytes(b"truncated")

    with patch.object(sys, "argv", ["mhcseqs", "data", "list"]):
        main()

    output = capsys.readouterr().out
    assert re.search(rf"mhc-proteins\s+{paths.version}\s+invalid; reinstall with --force", output)


def test_lookup_no_csvs(capsys, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("mhcseqs.__main__.default_data_dir", lambda: str(tmp_path))
    monkeypatch.setattr("mhcseqs.datafiles.__file__", str(tmp_path / "pkg" / "datafiles.py"))
    with patch.object(sys, "argv", ["mhcseqs", "lookup", "HLA-A*02:01", "--output-dir", str(tmp_path)]):
        with pytest.raises(SystemExit) as exc_info:
            main()
        assert exc_info.value.code == 1
    captured = capsys.readouterr()
    assert "No built CSVs found" in captured.err


# ---------------------------------------------------------------------------
# lookup() API tests
# ---------------------------------------------------------------------------

# HLA-A*02:01 full sequence (with signal peptide)
_A0201_SEQ = (
    "MAVMAPRTLVLLLSGALALTQTWAGSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDGETRKVKAHSQTHRVDLG"
    "TLRGYYNQSEAGSHTVQRMYGCDVGSDWRFLRGYHQYAYDGKDYIALKEDLRSWTAADMAAQTTKHKWEAAHVAEQLRA"
    "YLEGTCVEWLRRYLENGKETLQRTDAPKTHMTHHAVSDHEATLRCWALSFYPAEITLTWQRDGEDQTQDTELVETRPAGD"
    "GTFQKWAAVVVPSGQEQRYTCHVQHEGLPKPLTLRWEPSSQPTIPIVGIIAGLVLFGAVITGAVVAAVMWRRKSSDRKGGSYSQAASSDSAQGSDVSLTACKV"
)


def _write_full_seqs_csv(path, rows):
    """Write a minimal full-seqs CSV for testing."""
    from mhcseqs.pipeline import FULL_FIELDS

    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FULL_FIELDS)
        writer.writeheader()
        for row in rows:
            full = {k: "" for k in FULL_FIELDS}
            full.update(row)
            writer.writerow(full)


def test_lookup_finds_allele(tmp_path, monkeypatch):
    _write_full_seqs_csv(
        tmp_path / "mhc-full-seqs.csv",
        [
            {
                "two_field_allele": "HLA-A*02:01",
                "representative_allele": "HLA-A*02:01:01:01",
                "gene": "A",
                "mhc_class": "I",
                "chain": "alpha",
                "species": "Homo sapiens",
                "species_category": "human",
                "sequence": _A0201_SEQ,
                "seq_len": str(len(_A0201_SEQ)),
            },
        ],
    )
    monkeypatch.setenv("MHCSEQS_DATA", str(tmp_path))
    rec = mhcseqs.lookup("HLA-A*02:01")
    assert isinstance(rec, mhcseqs.AlleleRecord)
    assert rec.ok
    assert rec.allele == "HLA-A*02:01"
    assert rec.full_allele == "HLA-A*02:01:01:01"
    assert rec.species_category == "human"
    assert len(rec.groove1) == 90
    assert len(rec.groove2) == 93
    assert rec.anchor_cys1 is not None  # populated by extract_groove


def test_lookup_resolves_accessioned_alleles_and_bare_uniprot_source_ids(tmp_path, monkeypatch):
    """Issue #150: lookup matches canonical, short-prefix, and bare UniProt accession queries."""
    _write_full_seqs_csv(
        tmp_path / "mhc-full-seqs.csv",
        [
            {
                "two_field_allele": "SarcophilusHarrisii-uniprot:G3V1L5",
                "representative_allele": "SarcophilusHarrisii-uniprot:G3V1L5",
                "gene": "~ref:SarcophilusHarrisii|G3V1L5:MHC-I",
                "mhc_class": "I",
                "chain": "alpha",
                "species": "Sarcophilus harrisii",
                "species_category": "other_mammal",
                "species_prefix": "SarcophilusHarrisii",
                "source": "uniprot",
                "source_id": "G3V1L5",
                "sequence": _A0201_SEQ,
                "seq_len": str(len(_A0201_SEQ)),
            },
            {
                "two_field_allele": "TriakisScyllium-UAA*uniprot:Q863D3",
                "representative_allele": "TriakisScyllium-UAA*uniprot:Q863D3",
                "gene": "TriakisScyllium-UAA",
                "mhc_class": "I",
                "chain": "alpha",
                "species": "Triakis scyllium",
                "species_category": "fish",
                "species_prefix": "TriakisScyllium",
                "source": "uniprot",
                "source_id": "Q863D3",
                "sequence": _A0201_SEQ,
                "seq_len": str(len(_A0201_SEQ)),
            },
        ],
    )
    monkeypatch.setenv("MHCSEQS_DATA", str(tmp_path))
    for query in (
        "SarcophilusHarrisii-uniprot:G3V1L5",
        "Saha-uniprot:G3V1L5",
        "SarcophilusHarrisii*uniprot:G3V1L5 class I",
        "Saha*uniprot:G3V1L5 class I",
        "G3V1L5",
    ):
        rec = mhcseqs.lookup(query)
        assert rec.allele == "SarcophilusHarrisii-uniprot:G3V1L5"
        assert rec.source_id == "G3V1L5"

    for query in ("TriakisScyllium-UAA*uniprot:Q863D3", "Q863D3"):
        rec = mhcseqs.lookup(query)
        assert rec.allele == "TriakisScyllium-UAA*uniprot:Q863D3"
        assert rec.source_id == "Q863D3"


def test_lookup_case_insensitive(tmp_path, monkeypatch):
    _write_full_seqs_csv(
        tmp_path / "mhc-full-seqs.csv",
        [
            {
                "two_field_allele": "HLA-A*02:01",
                "mhc_class": "I",
                "chain": "alpha",
                "sequence": _A0201_SEQ,
            },
        ],
    )
    monkeypatch.setenv("MHCSEQS_DATA", str(tmp_path))
    rec = mhcseqs.lookup("hla-a*02:01")
    assert rec.ok
    assert len(rec.groove1) == 90


def test_lookup_with_mutations(tmp_path, monkeypatch):
    _write_full_seqs_csv(
        tmp_path / "mhc-full-seqs.csv",
        [
            {
                "two_field_allele": "HLA-A*02:01",
                "mhc_class": "I",
                "chain": "alpha",
                "sequence": _A0201_SEQ,
            },
        ],
    )
    monkeypatch.setenv("MHCSEQS_DATA", str(tmp_path))
    rec = mhcseqs.lookup("HLA-A*02:01", mutations=["K66A"])
    assert rec.groove1[65] == "A"
    assert rec.mature_sequence[65] == "A"
    assert rec.mutations == ("K66A",)

    # Single string mutation works without character iteration (#121)
    rec_str = mhcseqs.lookup("HLA-A*02:01", mutations="K66A")
    assert rec_str.groove1[65] == "A"
    assert rec_str.mutations == ("K66A",)


def test_lookup_resolves_curated_non_human_and_genus_aliases(tmp_path, monkeypatch):
    """Issues #117 and #119: lookup resolves FLA-*, Trvu-*, Ptal-*, Anpl-*, SahaI*, H2-Kb, and UniProt IDs."""
    _write_full_seqs_csv(
        tmp_path / "mhc-full-seqs.csv",
        [
            {
                "two_field_allele": "FelisCatus-E*003:01",
                "representative_allele": "FelisCatus-E*003:01",
                "gene": "E",
                "mhc_class": "I",
                "chain": "alpha",
                "species": "Felis catus",
                "species_category": "carnivore",
                "species_prefix": "FelisCatus",
                "source": "uniprot",
                "source_id": "Q95482",
                "sequence": _A0201_SEQ,
            },
            {
                "two_field_allele": "TrichosurusVulpecula-UB*01:01",
                "representative_allele": "TrichosurusVulpecula-UB*01:01",
                "gene": "UB",
                "mhc_class": "I",
                "chain": "alpha",
                "species": "Trichosurus vulpecula",
                "species_category": "other_mammal",
                "species_prefix": "TrichosurusVulpecula",
                "source": "uniprot",
                "source_id": "Q95IT0",
                "sequence": _A0201_SEQ,
            },
            {
                "two_field_allele": "SarcophilusHarrisii-I*27",
                "representative_allele": "SarcophilusHarrisii-I*27",
                "gene": "I",
                "mhc_class": "I",
                "chain": "alpha",
                "species": "Sarcophilus harrisii",
                "species_category": "other_mammal",
                "species_prefix": "SarcophilusHarrisii",
                "source": "genbank",
                "source_id": "GQ411435.1",
                "sequence": _A0201_SEQ,
            },
            {
                "two_field_allele": "H2-K*b",
                "representative_allele": "H2-K*b",
                "gene": "K",
                "mhc_class": "I",
                "chain": "alpha",
                "species": "Mus musculus",
                "species_category": "murine",
                "species_prefix": "H2",
                "source": "uniprot",
                "source_id": "P01901",
                "sequence": _A0201_SEQ,
            },
            {
                "two_field_allele": "BoLA-1*007:01",
                "representative_allele": "BoLA-1*007:01:01:01",
                "gene": "1",
                "mhc_class": "I",
                "chain": "alpha",
                "species": "Bos sp.",
                "species_category": "ungulate",
                "species_prefix": "BoLA",
                "source": "ipd_mhc",
                "source_id": "BoLA00001",
                "sequence": _A0201_SEQ,
            },
            {
                "two_field_allele": "SLA-1*01:01",
                "representative_allele": "SLA-1*01:01",
                "gene": "1",
                "mhc_class": "I",
                "chain": "alpha",
                "species": "Sus sp.",
                "species_category": "ungulate",
                "species_prefix": "SLA",
                "source": "ipd_mhc",
                "source_id": "SLA00001",
                "sequence": _A0201_SEQ,
            },
        ],
    )
    monkeypatch.setenv("MHCSEQS_DATA", str(tmp_path))
    for query, expected in (
        ("FLA-E*003:01", "FelisCatus-E*003:01"),
        ("FLA-E*00301", "FelisCatus-E*003:01"),
        ("Feca-E*003:01", "FelisCatus-E*003:01"),
        ("FelisCatus-E*003:01", "FelisCatus-E*003:01"),
        ("Q95482", "FelisCatus-E*003:01"),
        ("Trvu-UB*01:01", "TrichosurusVulpecula-UB*01:01"),
        ("Q95IT0", "TrichosurusVulpecula-UB*01:01"),
        ("SahaI*27", "SarcophilusHarrisii-I*27"),
        ("Saha-I*27", "SarcophilusHarrisii-I*27"),
        ("H2-Kb", "H2-K*b"),
        ("BoLA-1*007:01", "BoLA-1*007:01"),
        ("Bota-1*007:01", "BoLA-1*007:01"),
        ("SLA-1*01:01", "SLA-1*01:01"),
        ("Susc-1*01:01", "SLA-1*01:01"),
    ):
        rec = mhcseqs.lookup(query)
        assert rec.allele == expected, f"query {query!r} resolved to {rec.allele!r}, expected {expected!r}"


def test_lookup_not_found(tmp_path, monkeypatch):
    _write_full_seqs_csv(
        tmp_path / "mhc-full-seqs.csv",
        [
            {"two_field_allele": "HLA-A*02:01", "mhc_class": "I", "sequence": _A0201_SEQ},
        ],
    )
    monkeypatch.setenv("MHCSEQS_DATA", str(tmp_path))
    with pytest.raises(KeyError, match="HLA-B"):
        mhcseqs.lookup("HLA-B*07:02")


def test_lookup_no_csv(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(
        mhcseqs,
        "find_csv",
        lambda name, **kw: (_ for _ in ()).throw(FileNotFoundError(f"{name} not found. Run mhcseqs.build() or 'mhcseqs build' first.")),
    )
    with pytest.raises(FileNotFoundError, match="build"):
        mhcseqs.lookup("HLA-A*02:01")


def _write_raw_seqs_csv(path, rows):
    """Write a minimal raw-seqs CSV for testing."""
    from mhcseqs.pipeline import RAW_FIELDS

    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=RAW_FIELDS)
        writer.writeheader()
        for row in rows:
            full = {k: "" for k in RAW_FIELDS}
            full.update(row)
            writer.writerow(full)


def test_cli_lookup_text_prints_full_sequences(capsys, tmp_path, monkeypatch):
    monkeypatch.setattr("mhcseqs.__main__.default_data_dir", lambda: str(tmp_path))
    monkeypatch.chdir(tmp_path)
    mature = _A0201_SEQ[24:]
    _write_full_seqs_csv(
        tmp_path / "mhc-full-seqs.csv",
        [
            {
                "two_field_allele": "HomoSapiens-A*02:01",
                "representative_allele": "HomoSapiens-A*02:01:01:01",
                "gene": "A",
                "mhc_class": "I",
                "chain": "alpha",
                "species": "Homo sapiens",
                "sequence": _A0201_SEQ,
                "mature_sequence": mature,
            },
        ],
    )
    main(["lookup", "HLA-A*02:01", "--output-dir", str(tmp_path)])
    captured = capsys.readouterr()
    assert f"  sequence: {_A0201_SEQ}" in captured.out
    assert f"  mature_sequence: {mature}" in captured.out
    assert "... (" not in captured.out
    assert captured.err == ""


def test_cli_lookup_formats_and_all_and_output(capsys, tmp_path, monkeypatch):
    monkeypatch.setattr("mhcseqs.__main__.default_data_dir", lambda: str(tmp_path))
    monkeypatch.chdir(tmp_path)
    _write_full_seqs_csv(
        tmp_path / "mhc-full-seqs.csv",
        [
            {
                "two_field_allele": "HomoSapiens-A*02:01",
                "representative_allele": "HomoSapiens-A*02:01:01:01",
                "gene": "A",
                "mhc_class": "I",
                "chain": "alpha",
                "species": "Homo sapiens",
                "sequence": _A0201_SEQ,
                "mature_sequence": _A0201_SEQ[24:],
            },
        ],
    )
    _write_raw_seqs_csv(
        tmp_path / "mhc-seqs-raw.csv",
        [
            {
                "allele_raw": "A*02:01:01:01",
                "allele_normalized": "HomoSapiens-A*02:01:01:01",
                "two_field_allele": "HomoSapiens-A*02:01",
                "gene": "A",
                "mhc_class": "I",
                "chain": "alpha",
                "species": "Homo sapiens",
                "sequence": _A0201_SEQ,
            },
            {
                "allele_raw": "A*02:01:01:02",
                "allele_normalized": "HomoSapiens-A*02:01:01:02",
                "two_field_allele": "HomoSapiens-A*02:01",
                "gene": "A",
                "mhc_class": "I",
                "chain": "alpha",
                "species": "Homo sapiens",
                "sequence": _A0201_SEQ,
            },
        ],
    )

    # Default (without --all): 1 match per CSV -> 2 rows in JSON
    main(["lookup", "HLA-A*02:01", "--output-dir", str(tmp_path), "--format", "json"])
    payload = json.loads(capsys.readouterr().out)
    assert len(payload) == 2
    assert [row["csv"] for row in payload] == ["mhc-full-seqs.csv", "mhc-seqs-raw.csv"]
    assert payload[0]["sequence"] == _A0201_SEQ

    # With --all: 1 full + 2 raw -> 3 rows in JSON
    main(["lookup", "HLA-A*02:01", "--output-dir", str(tmp_path), "--format", "json", "--all"])
    all_payload = json.loads(capsys.readouterr().out)
    assert len(all_payload) == 3

    # CSV and TSV
    for fmt, delim in (("csv", ","), ("tsv", "\t")):
        main(["lookup", "HLA-A*02:01", "--output-dir", str(tmp_path), "--format", fmt, "--all"])
        out = capsys.readouterr().out
        rows = list(csv.DictReader(out.splitlines(), delimiter=delim))
        assert len(rows) == 3
        assert rows[0]["sequence"] == _A0201_SEQ

    # FASTA written to --output
    out_fasta = tmp_path / "out" / "a0201.fasta"
    main(["lookup", "HLA-A*02:01", "--output-dir", str(tmp_path), "--format", "fasta", "--output", str(out_fasta)])
    assert capsys.readouterr().out == ""
    fasta_lines = out_fasta.read_text(encoding="utf-8").strip().splitlines()
    assert fasta_lines[0].startswith(">HomoSapiens-A*02:01:01:01 csv=mhc-full-seqs.csv")
    assert fasta_lines[1] == _A0201_SEQ


def test_cli_lookup_no_match_goes_to_stderr(capsys, tmp_path, monkeypatch):
    monkeypatch.setattr("mhcseqs.__main__.default_data_dir", lambda: str(tmp_path))
    monkeypatch.setattr("mhcseqs.datafiles.__file__", str(tmp_path / "pkg" / "datafiles.py"))
    monkeypatch.chdir(tmp_path)
    _write_full_seqs_csv(
        tmp_path / "mhc-full-seqs.csv",
        [{"two_field_allele": "HomoSapiens-A*02:01", "sequence": _A0201_SEQ}],
    )
    with pytest.raises(SystemExit) as exc_info:
        main(["lookup", "HLA-B*07:02", "--output-dir", str(tmp_path)])
    assert exc_info.value.code == 1
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "No match found for 'HLA-B*07:02'" in captured.err


def test_cli_and_api_build_use_same_fasta_dir_when_output_dir_is_set(tmp_path, monkeypatch):
    data_dir = tmp_path / "cache"
    out_cli = tmp_path / "out-cli"
    out_api = tmp_path / "out-api"
    monkeypatch.setenv("MHCSEQS_DATA", str(data_dir))
    seen_dirs = []

    def fake_download(dest_dir, force=False):
        seen_dirs.append(dest_dir)
        return {"imgt_hla": dest_dir / "hla_prot.fasta", "ipd_mhc": dest_dir / "ipd_mhc_prot.fasta"}

    monkeypatch.setattr("mhcseqs.__main__.download_all", fake_download)
    monkeypatch.setattr("mhcseqs.__main__.build_raw_index", lambda inputs, raw_csv: {"parsed": 0})
    monkeypatch.setattr("mhcseqs.__main__.build_full_seqs", lambda raw_csv, full_csv, report_path=None: {"total_groups": 0})
    monkeypatch.setattr("mhcseqs.__main__.validate_build", lambda raw_csv, full_csv: ([], {}))
    monkeypatch.setattr("mhcseqs.__main__.format_validation_report", lambda w, s: "ok")
    out_cli.mkdir()
    main(["build", "--output-dir", str(out_cli)])

    monkeypatch.setattr("mhcseqs.download_all", fake_download)
    monkeypatch.setattr("mhcseqs.build_raw_index", lambda inputs, raw_csv: {"parsed": 0})
    monkeypatch.setattr("mhcseqs.build_full_seqs", lambda raw_csv, full_csv, report_path=None: {"total_groups": 0})
    monkeypatch.setattr("mhcseqs.validate.validate_build", lambda raw_csv, full_csv: ([], {}))
    monkeypatch.setattr("mhcseqs.validate.format_validation_report", lambda w, s: "ok")
    out_api.mkdir()
    mhcseqs.build(output_dir=str(out_api))

    assert seen_dirs == [data_dir / "fasta", data_dir / "fasta"]


def test_cli_and_api_lookup_share_csv_search_order(capsys, tmp_path, monkeypatch):
    cwd_dir = tmp_path / "cwd"
    data_dir = tmp_path / "cache"
    cwd_dir.mkdir()
    data_dir.mkdir()
    monkeypatch.setenv("MHCSEQS_DATA", str(data_dir))
    monkeypatch.chdir(cwd_dir)

    _write_full_seqs_csv(
        cwd_dir / "mhc-full-seqs.csv",
        [
            {
                "two_field_allele": "HomoSapiens-A*02:01",
                "representative_allele": "HomoSapiens-A*02:01:01:01",
                "source_id": "FROM_CWD",
                "mhc_class": "I",
                "chain": "alpha",
                "sequence": _A0201_SEQ,
            },
        ],
    )
    _write_full_seqs_csv(
        data_dir / "mhc-full-seqs.csv",
        [
            {
                "two_field_allele": "HomoSapiens-A*02:01",
                "representative_allele": "HomoSapiens-A*02:01:01:01",
                "source_id": "FROM_CACHE",
                "mhc_class": "I",
                "chain": "alpha",
                "sequence": _A0201_SEQ,
            },
        ],
    )

    # Default lookup uses $MHCSEQS_DATA (datacache dir) and ignores stale CSVs in CWD
    rec = mhcseqs.lookup("HLA-A*02:01")
    main(["lookup", "HLA-A*02:01", "--format", "json"])
    cli_rows = json.loads(capsys.readouterr().out)
    assert rec.source_id == "FROM_CACHE"
    assert cli_rows[0]["source_id"] == "FROM_CACHE"

    # Explicit search_dir / --output-dir overrides the datacache dir
    rec_explicit = mhcseqs.lookup("HLA-A*02:01", search_dir=str(cwd_dir))
    main(["lookup", "HLA-A*02:01", "--output-dir", str(cwd_dir), "--format", "json"])
    cli_explicit = json.loads(capsys.readouterr().out)
    assert rec_explicit.source_id == "FROM_CWD"
    assert cli_explicit[0]["source_id"] == "FROM_CWD"


def test_validate_signal_peptides_uses_resolved_data_dir(capsys, tmp_path, monkeypatch):
    from scripts import validate_signal_peptides

    monkeypatch.setenv("MHCSEQS_DATA", str(tmp_path))
    with pytest.raises(SystemExit) as exc_info:
        validate_signal_peptides.main([])
    assert exc_info.value.code == 1
    err = capsys.readouterr().err
    assert str(tmp_path / "mhc-seqs-raw.csv") in err
    assert "mhcseqs build" in err

    custom = tmp_path / "custom-raw.csv"
    with pytest.raises(SystemExit) as exc_info:
        validate_signal_peptides.main(["--raw-csv", str(custom)])
    assert exc_info.value.code == 1
    assert str(custom) in capsys.readouterr().err


def test_main_accepts_explicit_argv(capsys):
    with pytest.raises(SystemExit) as exc_info:
        main(["--version"])
    assert exc_info.value.code == 0
    assert mhcseqs.__version__ in capsys.readouterr().out


def test_package_all_lists_every_public_export():
    assert len(mhcseqs.__all__) == len(set(mhcseqs.__all__))
    assert all(hasattr(mhcseqs, name) for name in mhcseqs.__all__)
    for name in ("SequenceFeatures", "StructuralDomain", "analyze_sequence", "infer_structural_domains", "lookup", "build"):
        assert name in mhcseqs.__all__


# ---------------------------------------------------------------------------
# CLI tab completion (argcomplete) and help styling (#104)
# ---------------------------------------------------------------------------


def _run_argcomplete(comp_line: str, tmp_path, *, extra_env: dict[str, str] | None = None, cwd=None) -> list[str]:
    import os
    import subprocess
    from pathlib import Path

    repo_root = str(Path(mhcseqs.__file__).resolve().parent.parent)
    out_file = tmp_path / "argcomplete.out"
    env = os.environ.copy()
    existing_pythonpath = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = f"{repo_root}{os.pathsep}{existing_pythonpath}" if existing_pythonpath else repo_root
    env.update(
        {
            "_ARGCOMPLETE": "1",
            "_ARGCOMPLETE_IFS": "\x0b",
            "_ARGCOMPLETE_SUPPRESS_SPACE": "1",
            "_ARGCOMPLETE_STDOUT_FILENAME": str(out_file),
            "COMP_LINE": comp_line,
            "COMP_POINT": str(len(comp_line)),
        }
    )
    if extra_env:
        env.update(extra_env)
    proc = subprocess.run(
        [sys.executable, "-m", "mhcseqs"],
        env=env,
        cwd=cwd,
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"argcomplete failed: stderr={proc.stderr!r}"
    if not out_file.exists():
        return []
    raw = out_file.read_text(encoding="utf-8")
    return [item for item in raw.split("\x0b") if item]


def test_cli_entry_module_has_argcomplete_marker():
    from pathlib import Path

    entry_path = Path(mhcseqs.__file__).resolve().parent / "__main__.py"
    header = entry_path.read_bytes()[:1024]
    assert b"PYTHON_ARGCOMPLETE_OK" in header


def test_cli_argcomplete_subcommands_and_flags(tmp_path):
    top_level = _run_argcomplete("mhcseqs ", tmp_path)
    for cmd in ("build", "lookup", "ectodomain", "b2m", "coreceptor", "data"):
        assert cmd in top_level

    lookup_flags = _run_argcomplete("mhcseqs lookup HLA-A*02:01 --", tmp_path)
    assert "--format" in lookup_flags
    assert "--output-dir" in lookup_flags
    assert "--all" in lookup_flags

    b2m_comp = _run_argcomplete("mhcseqs b2m hum", tmp_path)
    assert "human" in b2m_comp

    corec_comp = _run_argcomplete("mhcseqs coreceptor human_CD8", tmp_path)
    assert "human_CD8ab" in corec_comp

    data_subs = _run_argcomplete("mhcseqs data ", tmp_path)
    for sub in ("list", "dirs", "verify", "install", "path", "refresh", "clear"):
        assert sub in data_subs

    refresh_sources = _run_argcomplete("mhcseqs data refresh --source ", tmp_path)
    assert "imgt_hla" in refresh_sources
    assert "ipd_mhc" in refresh_sources


def test_cli_argcomplete_lookup_allele_completer_is_local(tmp_path):
    _write_full_seqs_csv(
        tmp_path / "mhc-full-seqs.csv",
        [
            {"two_field_allele": "HLA-A*02:01", "sequence": _A0201_SEQ},
            {"two_field_allele": "HLA-A*02:06", "sequence": _A0201_SEQ},
            {"two_field_allele": "HLA-B*07:02", "sequence": _A0201_SEQ},
        ],
    )
    completions = _run_argcomplete(
        'mhcseqs lookup "HLA-A*02',
        tmp_path,
        extra_env={"MHCSEQS_DATA": str(tmp_path)},
        cwd=tmp_path,
    )
    assert completions == ["HLA-A*02:01", "HLA-A*02:06"]


def test_lookup_completion_uses_shared_cache_and_explicit_output_dir(tmp_path):
    cache = tmp_path / "shared" / "mhcseqs"
    cache.mkdir(parents=True)
    for directory, allele in ((cache, "HLA-A*02:01"), (tmp_path, "HLA-A*02:06")):
        _write_full_seqs_csv(directory / "mhc-full-seqs.csv", [{"two_field_allele": allele}])
    env = {"OPENVAX_DATA_CACHE": str(cache.parent), "MHCSEQS_DATA": "", "OPENVAX_OFFLINE": "1"}
    assert _run_argcomplete('mhcseqs lookup "HLA-A*02', tmp_path, extra_env=env, cwd=tmp_path) == ["HLA-A*02:01"]
    assert _run_argcomplete('mhcseqs lookup --output-dir . "HLA-A*02', tmp_path, extra_env=env, cwd=tmp_path) == ["HLA-A*02:06"]


def test_data_path_catalog_checks_requested_version(tmp_path, monkeypatch, capsys):
    from mhcseqs.catalog import build_catalog_manifest

    monkeypatch.setenv("MHCSEQS_DATA", str(tmp_path))
    csv_path = tmp_path / "mhc-full-seqs.csv"
    _write_full_seqs_csv(csv_path, [{"two_field_allele": "HLA-A*02:01"}])
    args = ["data", "path", "catalog", "--version"]
    with pytest.raises(SystemExit) as exc:
        main([*args, "1.0"])
    assert exc.value.code == 1
    captured = capsys.readouterr()
    assert not captured.out and "unversioned" in captured.err

    build_catalog_manifest(tmp_path, "2.0", compress=False)
    main([*args, "v2.0", "--json"])
    assert json.loads(capsys.readouterr().out)["sequences"] == str(csv_path)
    with pytest.raises(SystemExit) as exc:
        main([*args, "1.0", "--json"])
    assert exc.value.code == 1
    captured = capsys.readouterr()
    assert not captured.out and "v1.0" in captured.err and "v2.0" in captured.err


def test_cli_parser_import_avoids_heavy_modules():
    import subprocess

    script = (
        "import sys, mhcseqs.__main__ as cli; "
        "cli.build_parser(); "
        "heavy = [m for m in ('pandas', 'numpy', 'biotite', 'mhcgnomes', 'datacache', 'scipy', 'torch') if m in sys.modules]; "
        "assert not heavy, f'Unexpected heavy imports: {heavy}'"
    )
    proc = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, check=False)
    assert proc.returncode == 0, proc.stderr


def test_cli_help_styling_tty_and_no_color(monkeypatch):
    import io

    from mhcseqs.__main__ import build_parser
    from mhcseqs.cli_help import style_help, style_status, style_table_header

    class FakeTTY(io.StringIO):
        def isatty(self) -> bool:
            return True

    parser, _ = build_parser()
    plain_help = parser.format_help()
    assert "\033[" not in plain_help

    # Non-TTY stream stays plain
    non_tty = io.StringIO()
    parser.print_help(non_tty)
    assert non_tty.getvalue() == plain_help
    assert "\033[" not in non_tty.getvalue()

    # TTY stream gets subtle cyan styling (one hue, no bright codes)
    monkeypatch.delenv("NO_COLOR", raising=False)
    monkeypatch.setenv("TERM", "xterm-256color")
    tty = FakeTTY()
    parser.print_help(tty)
    styled = tty.getvalue()
    assert "\033[1musage:\033[0m" in styled
    assert "\033[1;36moptions:\033[0m" in styled
    assert "\033[36m--version\033[0m" in styled
    assert "\033[9" not in styled

    # NO_COLOR and TERM=dumb disable styling even on TTY
    monkeypatch.setenv("NO_COLOR", "1")
    assert style_help(plain_help, tty) == plain_help
    assert style_table_header("FILE  STATUS\n", tty) == "FILE  STATUS\n"
    assert style_status("missing", tty, dim=True) == "missing"

    monkeypatch.delenv("NO_COLOR", raising=False)
    monkeypatch.setenv("TERM", "dumb")
    assert style_help(plain_help, tty) == plain_help

    monkeypatch.setenv("TERM", "xterm-256color")
    assert style_table_header("FILE  STATUS\n", tty) == "\033[1;36mFILE  STATUS\033[0m\n"
    assert style_status("missing", tty, dim=True) == "\033[2mmissing\033[0m"
    assert style_status("corrupt", tty, warning=True) == "\033[33mcorrupt\033[0m"
    assert style_status("present", tty) == "present"


def test_cli_ectodomain_formats_and_errors(capsys, tmp_path, monkeypatch):
    monkeypatch.setattr("mhcseqs.__main__.default_data_dir", lambda: str(tmp_path))
    monkeypatch.chdir(tmp_path)
    parsed = mhcseqs.decompose_domains(_A0201_SEQ, mhc_class="I", chain="alpha")
    _write_full_seqs_csv(
        tmp_path / "mhc-full-seqs.csv",
        [
            {
                "two_field_allele": "HLA-A*02:01",
                "representative_allele": "HLA-A*02:01:01:01",
                "gene": "A",
                "mhc_class": "I",
                "chain": "alpha",
                "species": "Homo sapiens",
                "species_category": "human",
                "sequence": _A0201_SEQ,
                "seq_len": str(len(_A0201_SEQ)),
                "mature_start": str(parsed.mature_start),
                "mature_sequence": parsed.mature_sequence,
                "groove1": parsed.groove1,
                "groove2": parsed.groove2,
                "ig_domain": parsed.ig_domain,
                "groove_status": parsed.status,
                "is_functional": "True",
            },
        ],
    )

    main(["ectodomain", "HLA-A*02:01", "--output-dir", str(tmp_path)])
    text_out = capsys.readouterr().out
    assert "allele: HLA-A*02:01" in text_out
    assert "is_complete: True" in text_out
    assert "stalk_source: exact" in text_out
    assert "groove1 (90 aa):" in text_out
    assert "stalk2 (99 aa): IQRTPKIQVY" in text_out

    main(["ectodomain", "HLA-A*02:01", "--mutations", "K66A", "--output-dir", str(tmp_path), "--format", "json"])
    payload = json.loads(capsys.readouterr().out)
    assert payload["mhc_class"] == "I"
    assert payload["groove1"][65] == "A"
    assert payload["mutations"] == ["K66A"]
    assert payload["stalk2"].startswith("IQRTPKIQVY")

    out_fasta = tmp_path / "a0201_ecto.fasta"
    main(["ectodomain", "HLA-A*02:01", "--output-dir", str(tmp_path), "--format", "fasta", "-o", str(out_fasta)])
    assert capsys.readouterr().out == ""
    fasta_headers = [line for line in out_fasta.read_text(encoding="utf-8").splitlines() if line.startswith(">")]
    assert len(fasta_headers) == 4
    assert all(" " not in h.split()[0] for h in fasta_headers)
    assert fasta_headers[0].startswith(">HLA-A*02:01|groove1 ")
    assert fasta_headers[3].startswith(">HLA-A*02:01|stalk2 ")

    # --align emits 401-slot pan-class IMGT ectodomain alignment (201 groove + 200 stalk)
    main(["ectodomain", "HLA-A*02:01", "--output-dir", str(tmp_path), "--align", "--format", "json"])
    aligned_payload = json.loads(capsys.readouterr().out)
    pc = aligned_payload["pan_class_imgt"]
    assert len(pc["ectodomain_seq"]) == 401
    assert len(pc["groove_seq"]) == 201
    assert len(pc["groove_surface_seq"]) == 100
    assert len(pc["binding_groove_seq"]) == 87
    assert len(pc["groove_core_seq"]) == 72
    assert len(pc["b2m_alpha2_seq"]) == 100
    assert len(pc["alpha3_beta2_seq"]) == 100
    assert len(pc["pocket_seq"]) == 46

    main(["ectodomain", "HLA-A*02:01", "--output-dir", str(tmp_path), "--align", "--format", "fasta"])
    aligned_fasta = capsys.readouterr().out
    assert ">HLA-A*02:01|HALF1 class=I frame=pan_class_imgt len=103\n" in aligned_fasta
    assert ">HLA-A*02:01|HALF2 class=I frame=pan_class_imgt len=98\n" in aligned_fasta
    assert ">HLA-A*02:01|B2M_ALPHA2 " in aligned_fasta
    assert ">HLA-A*02:01|ALPHA3_BETA2 " in aligned_fasta

    with pytest.raises(SystemExit) as exc_info:
        main(["ectodomain", "HLA-B*07:02", "--output-dir", str(tmp_path)])
    assert exc_info.value.code == 1
    assert "error:" in capsys.readouterr().err


def test_cli_b2m_lookup_and_list(capsys, tmp_path):
    main(["b2m", "Sus sp."])
    out = capsys.readouterr().out
    assert "species: Sus scrofa" in out
    assert "mature_sequence" in out

    main(["b2m", "HLA", "--format", "json"])
    payload = json.loads(capsys.readouterr().out)
    assert payload["species"] == "Homo sapiens"
    assert payload["uniprot_accession"] == "P61769"
    assert payload["mature_sequence"].startswith("IQRTPKIQVY")

    main(["b2m", "HLA", "--align", "--format", "json"])
    aligned_b2m = json.loads(capsys.readouterr().out)
    assert len(aligned_b2m["imgt_c_domain_seq"]) == 100
    assert aligned_b2m["imgt_c_domain_role"] == "B2M_ALPHA2"

    main(["b2m", "Scyliorhinus canicula", "--genus-fallback", "--format", "fasta"])
    fasta = capsys.readouterr().out
    assert fasta.startswith(">B2M_scyliorhinus_torazame|")

    main(["b2m", "--list", "--category", "murine", "--format", "json"])
    murine_rows = json.loads(capsys.readouterr().out)
    assert any(r["species_key"] == "mouse" for r in murine_rows)
    assert all(r["species_category"] == "murine" for r in murine_rows)

    out_file = tmp_path / "human_b2m.fasta"
    main(["b2m", "human", "--full", "--format", "fasta", "-o", str(out_file)])
    assert "region=precursor" in out_file.read_text(encoding="utf-8")

    with pytest.raises(SystemExit) as exc_info:
        main(["b2m", "Nonexistentus imaginary"])
    assert exc_info.value.code == 1
    assert "--genus-fallback" in capsys.readouterr().err


def test_cli_coreceptor_resolve_fallback_and_list(capsys, tmp_path):
    main(["coreceptor", "human_CD8ab"])
    text_out = capsys.readouterr().out
    assert "name: human_CD8ab" in text_out
    assert "match_source: exact" in text_out
    assert "queried_species:" not in text_out
    assert "chain1: CD8A" in text_out
    assert "chain2: CD8B" in text_out

    main(["coreceptor", "CD8ab", "--species", "Acrocephalus schoenobaenus", "--fallback", "clade", "--format", "json"])
    payload = json.loads(capsys.readouterr().out)
    assert payload["match_source"] == "clade_fallback"
    assert payload["species"] == "Gallus gallus"
    assert payload["queried_species"] == "Acrocephalus schoenobaenus"
    assert payload["chain_names"] == ["CD8A", "CD8B"]

    out_fasta = tmp_path / "nk.fasta"
    main(["coreceptor", "human_NKG2A_CD94", "--format", "fasta", "-o", str(out_fasta)])
    fasta_text = out_fasta.read_text(encoding="utf-8")
    assert ">human|NKG2A|" in fasta_text
    assert ">human|CD94|" in fasta_text

    main(["coreceptor", "--list", "--species", "human", "--format", "json"])
    human_rows = json.loads(capsys.readouterr().out)
    assert all(row["species_key"] == "human" for row in human_rows)
    human_accessions = {row["receptor"]: row["uniprot_accession"] for row in human_rows}
    assert human_accessions["KIR2DL2"] == "P43627"
    assert human_accessions["KIR2DL3"] == "P43628"
    assert human_accessions["KIR2DS2"] == "P43631"

    # Orthology guardrails surface cleanly as exit status 1
    with pytest.raises(SystemExit) as exc_info:
        main(["coreceptor", "KLRD1", "--species", "Ornithorhynchus anatinus", "--fallback", "clade"])
    assert exc_info.value.code == 1
    assert "error:" in capsys.readouterr().err


def test_cli_align_chain_and_ectodomain(tmp_path, capsys, monkeypatch):
    from mhcseqs.imgt import HLA_A0201_G_ALPHA1, HLA_A0201_G_ALPHA2, HLA_DRA0101_G_ALPHA, HLA_DRB1_0101_G_BETA
    from mhcseqs.imgt_c_domain import HLA_A0201_C_ALPHA3, HLA_DRA0101_C_ALPHA2, HLA_DRB1_0101_C_BETA2

    monkeypatch.setattr("mhcseqs.__main__.default_data_dir", lambda: str(tmp_path))
    monkeypatch.chdir(tmp_path)
    _write_full_seqs_csv(
        tmp_path / "mhc-full-seqs.csv",
        [
            {
                "two_field_allele": "HLA-A*02:01",
                "representative_allele": "HLA-A*02:01:01:01",
                "gene": "A",
                "mhc_class": "I",
                "chain": "alpha",
                "species": "Homo sapiens",
                "species_category": "human",
                "species_prefix": "HLA",
                "source": "imgt_hla",
                "source_id": "HLA00005",
                "groove1": HLA_A0201_G_ALPHA1,
                "groove2": HLA_A0201_G_ALPHA2,
                "ig_domain": HLA_A0201_C_ALPHA3[1:],
                "groove_status": "ok",
                "is_functional": "True",
            },
            {
                "two_field_allele": "HLA-DRA*01:01",
                "representative_allele": "HLA-DRA*01:01:01:01",
                "gene": "DRA",
                "mhc_class": "II",
                "chain": "alpha",
                "species": "Homo sapiens",
                "species_category": "human",
                "species_prefix": "HLA",
                "source": "imgt_hla",
                "source_id": "HLA00662",
                "groove1": HLA_DRA0101_G_ALPHA,
                "ig_domain": HLA_DRA0101_C_ALPHA2,
                "groove_status": "ok",
                "is_functional": "True",
            },
            {
                "two_field_allele": "HLA-DRB1*01:01",
                "representative_allele": "HLA-DRB1*01:01:01:01",
                "gene": "DRB1",
                "mhc_class": "II",
                "chain": "beta",
                "species": "Homo sapiens",
                "species_category": "human",
                "species_prefix": "HLA",
                "source": "imgt_hla",
                "source_id": "HLA00664",
                "groove2": HLA_DRB1_0101_G_BETA,
                "ig_domain": HLA_DRB1_0101_C_BETA2,
                "groove_status": "ok",
                "is_functional": "True",
            },
        ],
    )

    main(
        [
            "align",
            "--output-dir",
            str(tmp_path),
            "--region",
            "chain",
            "--include-b2m",
            "--species",
            "Homo sapiens",
            "--format",
            "fasta",
            "--column",
            "b2m_alpha2_aligned",
        ]
    )
    fasta = capsys.readouterr().out
    assert ">HLA-DRA*01:01|b2m_alpha2_aligned" in fasta
    assert ">B2M_human|b2m_alpha2_aligned" in fasta

    out_tsv = tmp_path / "ecto.tsv"
    main(
        [
            "align",
            "--output-dir",
            str(tmp_path),
            "--region",
            "ectodomain",
            "--format",
            "tsv",
            "-o",
            str(out_tsv),
        ]
    )
    lines = out_tsv.read_text(encoding="utf-8").strip().splitlines()
    assert len(lines) == 3  # header + HLA-A*02:01 + HLA-DRA*01:01/DRB1*01:01
    header = lines[0].split("\t")
    ecto_idx = header.index("ectodomain_aligned")
    for line in lines[1:]:
        assert len(line.split("\t")[ecto_idx]) == 401

    # Groove region (default) emits all 5 nested pan-class regions across Class I and Class II
    main(["align", "--output-dir", str(tmp_path), "--region", "groove", "--format", "fasta"])
    groove_fasta = capsys.readouterr().out
    assert ">HLA-A*02:01|groove_aligned\n" in groove_fasta
    assert ">HLA-DRA*01:01/HLA-DRB1*01:01|groove_aligned\n" in groove_fasta
    groove_seqs = [line for line in groove_fasta.strip().splitlines() if not line.startswith(">")]
    assert len(groove_seqs) == 2 and all(len(s) == 201 for s in groove_seqs)

    for reg, expected_len in (
        ("pocket", 46),
        ("groove_core", 72),
        ("binding_groove", 87),
        ("groove_surface", 100),
    ):
        col = f"{reg}_aligned"
        main(["align", "--output-dir", str(tmp_path), "--region", reg, "--format", "fasta"])
        reg_fasta = capsys.readouterr().out
        assert f">HLA-A*02:01|{col}\n" in reg_fasta
        assert f">HLA-DRA*01:01/HLA-DRB1*01:01|{col}\n" in reg_fasta
        reg_seqs = [line for line in reg_fasta.strip().splitlines() if not line.startswith(">")]
        assert len(reg_seqs) == 2 and all(len(s) == expected_len for s in reg_seqs)

    # Mixed chain-region FASTA emits all non-empty aligned domain columns (does not drop Class II beta or B2M)
    main(["align", "--output-dir", str(tmp_path), "--region", "chain", "--include-b2m", "--species", "Homo sapiens", "--format", "fasta"])
    mixed_fasta = capsys.readouterr().out
    assert ">HLA-A*02:01|groove1_aligned\n" in mixed_fasta
    assert ">HLA-DRB1*01:01|groove2_aligned\n" in mixed_fasta
    assert ">B2M_human|b2m_alpha2_aligned\n" in mixed_fasta

    # Incompatible --column for --region fails fast with exit 2 instead of silently emitting 0 bytes
    with pytest.raises(SystemExit) as bad_col_exc:
        main(["align", "--output-dir", str(tmp_path), "--region", "chain", "--format", "fasta", "--column", "ectodomain_aligned"])
    assert bad_col_exc.value.code == 2
    assert "not available for region 'chain'" in capsys.readouterr().err

    # Default FASTA column in chain region adapts to beta-only and B2M-only filters
    main(["align", "--output-dir", str(tmp_path), "--region", "chain", "--mhc-class", "II", "--chain", "beta", "--format", "fasta"])
    beta_fasta = capsys.readouterr().out
    assert ">HLA-DRB1*01:01|groove2_aligned" in beta_fasta

    main(
        [
            "align",
            "--output-dir",
            str(tmp_path),
            "--region",
            "chain",
            "--chain",
            "b2m",
            "--include-b2m",
            "--species",
            "Homo sapiens",
            "--format",
            "fasta",
        ]
    )
    b2m_fasta = capsys.readouterr().out
    assert ">B2M_human|b2m_alpha2_aligned" in b2m_fasta


def test_cli_list_to_output_file_has_no_ansi_codes(tmp_path, monkeypatch):
    class _FakeTTY:
        def isatty(self):
            return True

    monkeypatch.delenv("NO_COLOR", raising=False)
    monkeypatch.setattr("sys.stdout", _FakeTTY())

    b2m_out = tmp_path / "b2m.txt"
    main(["b2m", "--list", "--category", "human", "-o", str(b2m_out)])
    b2m_text = b2m_out.read_text(encoding="utf-8")
    assert "\033[" not in b2m_text
    assert b2m_text.startswith("SPECIES_KEY")

    cor_out = tmp_path / "coreceptors.txt"
    main(["coreceptor", "--list", "--species", "human", "-o", str(cor_out)])
    cor_text = cor_out.read_text(encoding="utf-8")
    assert "\033[" not in cor_text
    assert cor_text.startswith("SPECIES_KEY")


def test_local_build_clears_stale_release_manifest(tmp_path, monkeypatch):
    import mhcseqs
    from mhcseqs.catalog import CATALOG_MANIFEST_FILENAME, validate_catalog

    def _fake_download_all(dd, force=False):
        return {"imgt_hla": tmp_path / "hla.fasta", "ipd_mhc": tmp_path / "ipd.fasta"}

    def _fake_build_raw(inputs, raw_csv):
        raw_csv.write_text("allele,sequence\n", encoding="utf-8")
        return {"parsed": 0}

    def _fake_build_full(raw_csv, full_csv, report_path=None):
        _write_full_seqs_csv(full_csv, [])
        if report_path is not None:
            report_path.write_text("report\n", encoding="utf-8")
        return {"total_groups": 0}

    monkeypatch.setattr("mhcseqs.download_all", _fake_download_all)
    monkeypatch.setattr("mhcseqs.build_raw_index", _fake_build_raw)
    monkeypatch.setattr("mhcseqs.build_full_seqs", _fake_build_full)
    monkeypatch.setattr("mhcseqs.validate.validate_build", lambda r, f: ([], {}))
    monkeypatch.setattr("mhcseqs.validate.format_validation_report", lambda w, s: "ok")
    monkeypatch.setattr("mhcseqs.__main__.download_all", _fake_download_all)
    monkeypatch.setattr("mhcseqs.__main__.build_raw_index", _fake_build_raw)
    monkeypatch.setattr("mhcseqs.__main__.build_full_seqs", _fake_build_full)
    monkeypatch.setattr("mhcseqs.__main__.validate_build", lambda r, f: ([], {}))
    monkeypatch.setattr("mhcseqs.__main__.format_validation_report", lambda w, s: "ok")

    stale_payload = json.dumps({"version": "2.56.4", "files": {"mhc-full-seqs.csv": {"sha256": "0" * 64, "bytes": 1}}})

    api_dir = tmp_path / "api_build"
    api_dir.mkdir()
    api_manifest = api_dir / CATALOG_MANIFEST_FILENAME
    api_manifest.write_text(stale_payload, encoding="utf-8")
    mhcseqs.build(output_dir=str(api_dir), data_dir=str(tmp_path / "fasta"))
    assert not api_manifest.exists()
    api_paths = validate_catalog(search_dir=api_dir)
    assert api_paths.sequences == (api_dir / "mhc-full-seqs.csv").resolve()
    assert api_paths.manifest is None

    cli_dir = tmp_path / "cli_build"
    cli_dir.mkdir()
    cli_manifest = cli_dir / CATALOG_MANIFEST_FILENAME
    cli_manifest.write_text(stale_payload, encoding="utf-8")
    main(["build", "--output-dir", str(cli_dir), "--data-dir", str(tmp_path / "fasta")])
    assert not cli_manifest.exists()
    cli_paths = validate_catalog(search_dir=cli_dir)
    assert cli_paths.sequences == (cli_dir / "mhc-full-seqs.csv").resolve()
    assert cli_paths.manifest is None


def test_cli_lookup_catalog_parity_and_homodimer_fasta_headers(capsys, tmp_path):
    """Issue #283: CLI lookup resolves H2-Ab*b and inline mutants via AlleleCatalog; homodimer FASTA headers are unique."""
    _write_full_seqs_csv(
        tmp_path / "mhc-full-seqs.csv",
        [
            {
                "two_field_allele": "HLA-A*02:01",
                "representative_allele": "HLA-A*02:01:01:01",
                "gene": "A",
                "mhc_class": "I",
                "chain": "alpha",
                "species": "Homo sapiens",
                "species_category": "human",
                "sequence": _A0201_SEQ,
                "mature_start": "24",
                "mature_sequence": _A0201_SEQ[24:],
                "groove1": _A0201_SEQ[24:114],
                "groove2": _A0201_SEQ[114:206],
                "groove_seq": _A0201_SEQ[24:206],
                "groove1_len": "90",
                "groove2_len": "92",
                "ig_domain": _A0201_SEQ[206:298],
                "ig_domain_len": "92",
                "tail": _A0201_SEQ[298:],
                "tail_len": str(len(_A0201_SEQ[298:])),
                "groove_status": "ok",
            },
            {
                "two_field_allele": "H2-Ab1*b",
                "representative_allele": "H2-Ab1*b",
                "gene": "Ab1",
                "mhc_class": "II",
                "chain": "beta",
                "species": "Mus musculus",
                "species_category": "murine",
                "sequence": "M" * 260,
                "groove_status": "ok",
            },
        ],
    )
    main(["lookup", "H2-Ab*b", "--output-dir", str(tmp_path), "--format", "json"])
    h2_payload = json.loads(capsys.readouterr().out)
    assert len(h2_payload) == 1 and h2_payload[0]["two_field_allele"] == "H2-Ab1*b"

    main(["lookup", "HLA-A*02:01 K66A mutant", "--output-dir", str(tmp_path), "--format", "json"])
    mut_payload = json.loads(capsys.readouterr().out)
    assert len(mut_payload) == 1 and mut_payload[0]["groove1"][65] == "A"

    # Homodimer CD8aa FASTA emits distinct headers for chain 1 and chain 2
    main(["coreceptor", "human_CD8aa", "--format", "fasta"])
    cd8aa_fasta = capsys.readouterr().out
    headers = [line.split()[0] for line in cd8aa_fasta.splitlines() if line.startswith(">")]
    assert len(headers) == 2 and len(set(headers)) == 2
    assert headers == [">human|CD8A_1|P01732", ">human|CD8A_2|P01732"]
