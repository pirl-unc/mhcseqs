"""Tests for prebuilt release catalog installation and fast cached AlleleCatalog."""

from __future__ import annotations

import csv
import json
import os
import urllib.error
from pathlib import Path

import pytest

import mhcseqs
from mhcseqs.__main__ import main
from mhcseqs.catalog import (
    CATALOG_MANIFEST_FILENAME,
    AlleleCatalog,
    CatalogEntry,
    CatalogError,
    CatalogNotInstalledError,
    build_catalog_manifest,
    clear_catalog_cache,
    install_catalog,
    load_catalog,
    validate_catalog,
)
from mhcseqs.pipeline import FULL_FIELDS, RAW_FIELDS

_A0201_SEQ = (
    "MAVMAPRTLVLLLSGALALTQTWAGSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDGETRKVKAHSQTHRVDLG"
    "TLRGYYNQSEAGSHTVQRMYGCDVGSDWRFLRGYHQYAYDGKDYIALKEDLRSWTAADMAAQTTKHKWEAAHVAEQLRA"
    "YLEGTCVEWLRRYLENGKETLQRTDAPKTHMTHHAVSDHEATLRCWALSFYPAEITLTWQRDGEDQTQDTELVETRPAGD"
    "GTFQKWAAVVVPSGQEQRYTCHVQHEGLPKPLTLRWEPSSQPTIPIVGIIAGLVLFGAVITGAVVAAVMWRRKSSDRKGGSYSQAASSDSAQGSDVSLTACKV"
)


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, str]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            full = {k: "" for k in fieldnames}
            full.update(row)
            writer.writerow(full)
    return path


def _sample_full_rows() -> list[dict[str, str]]:
    return [
        {
            "two_field_allele": "HomoSapiens-A*02:01",
            "representative_allele": "HomoSapiens-A*02:01:01:01",
            "gene": "A",
            "mhc_class": "I",
            "chain": "alpha",
            "species": "Homo sapiens",
            "species_category": "human",
            "species_prefix": "HomoSapiens",
            "source": "imgt",
            "source_id": "HLA00005",
            "seq_len": str(len(_A0201_SEQ)),
            "sequence": _A0201_SEQ,
            "mature_start": "24",
            "mature_sequence": _A0201_SEQ[24:],
            "groove1": _A0201_SEQ[24:114],
            "groove2": _A0201_SEQ[114:207],
            "groove_seq": _A0201_SEQ[24:207],
            "groove1_len": "90",
            "groove2_len": "93",
            "groove_status": "ok",
            "is_functional": "True",
        },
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
            "seq_len": str(len(_A0201_SEQ)),
            "sequence": _A0201_SEQ,
            "groove1": _A0201_SEQ[24:114],
            "groove2": _A0201_SEQ[114:207],
            "groove_seq": _A0201_SEQ[24:207],
            "groove_status": "ok",
            "is_functional": "True",
        },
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
            "seq_len": str(len(_A0201_SEQ)),
            "sequence": _A0201_SEQ,
            "groove1": _A0201_SEQ[24:114],
            "groove2": _A0201_SEQ[114:207],
            "groove_seq": _A0201_SEQ[24:207],
            "groove_status": "ok",
            "is_functional": "True",
        },
        {
            "two_field_allele": "HomoSapiens-DRB1*01:01",
            "representative_allele": "HomoSapiens-DRB1*01:01:01",
            "gene": "DRB1",
            "mhc_class": "II",
            "chain": "beta",
            "species": "Homo sapiens",
            "species_category": "human",
            "species_prefix": "HomoSapiens",
            "source": "imgt",
            "source_id": "HLA00664",
            "seq_len": "266",
            "sequence": "M" * 266,
            "groove2": "A" * 94,
            "groove_seq": "A" * 94,
            "groove_status": "beta1_only_fallback",
            "is_functional": "True",
        },
    ]


def test_allele_catalog_fast_lookup_bridging_and_batch(tmp_path):
    csv_path = _write_csv(tmp_path / "mhc-full-seqs.csv", FULL_FIELDS, _sample_full_rows())
    catalog = AlleleCatalog.from_csv(csv_path)
    assert len(catalog) == 4
    assert "HLA-A*02:01" in catalog
    assert "FLA-E*003:01" in catalog
    assert "G3V1L5" in catalog
    assert "HLA-B*99:99" not in catalog

    # Exact, short alias, 4-field, genus-bridged, accessioned, and bare source_id lookups
    assert catalog.get("HomoSapiens-A*02:01").source_id == "HLA00005"
    assert catalog.get("HLA-A*02:01").source_id == "HLA00005"
    assert catalog.get("A0201").source_id == "HLA00005"
    assert catalog.get("HLA-A*02:01:01:01").source_id == "HLA00005"
    assert catalog.get("FLA-E*003:01").two_field_allele == "FelisCatus-E*003:01"
    assert catalog.get("Q95482").two_field_allele == "FelisCatus-E*003:01"
    assert catalog.get("Saha-uniprot:G3V1L5").source_id == "G3V1L5"
    assert catalog.get("Saha-classI*uniprot:G3V1L5").source_id == "G3V1L5"
    assert catalog.get("Saha*uniprot:G3V1L5 class I").source_id == "G3V1L5"
    assert catalog.get("G3V1L5").two_field_allele == "SarcophilusHarrisii-uniprot:G3V1L5"

    # mhcgnomes >= 3.95.0 class-qualified rows ("-classI*uniprot:...") bridge to class-agnostic queries
    v395_rows = [dict(r) for r in _sample_full_rows()]
    v395_rows[2]["two_field_allele"] = "SarcophilusHarrisii-classI*uniprot:G3V1L5"
    v395_rows[2]["representative_allele"] = "SarcophilusHarrisii-classI*uniprot:G3V1L5"
    v395_catalog = AlleleCatalog.from_rows(v395_rows)
    assert v395_catalog.get("Saha-classI*uniprot:G3V1L5").source_id == "G3V1L5"
    assert v395_catalog.get("Saha-uniprot:G3V1L5").source_id == "G3V1L5"
    assert v395_catalog.get("Saha*uniprot:G3V1L5 class I").source_id == "G3V1L5"

    # Legacy pre-v2.18.0 CSV rows with "*uniprot:... class I" still resolve seamlessly
    legacy_rows = [dict(r) for r in _sample_full_rows()]
    legacy_rows[2]["two_field_allele"] = "SarcophilusHarrisii*uniprot:G3V1L5 class I"
    legacy_rows[2]["representative_allele"] = "SarcophilusHarrisii*uniprot:G3V1L5 class I"
    legacy_catalog = AlleleCatalog.from_rows(legacy_rows)
    assert legacy_catalog.get("Saha-uniprot:G3V1L5").source_id == "G3V1L5"
    assert legacy_catalog.get("Saha-classI*uniprot:G3V1L5").source_id == "G3V1L5"
    assert legacy_catalog.get("Saha*uniprot:G3V1L5 class I").source_id == "G3V1L5"

    # Full AlleleRecord decomposition with mutations
    rec = catalog.lookup("HLA-A*02:01", mutations=["K66A"])
    assert rec.ok
    assert rec.groove1[65] == "A"
    assert rec.source_id == "HLA00005"
    with pytest.raises(KeyError):
        catalog.lookup("HLA-B*99:99")

    # Batch lookup_many policies
    batch_omit = catalog.lookup_many(["HLA-A*02:01", "FLA-E*003:01", "G3V1L5", "NotAnAllele"])
    assert set(batch_omit) == {"HLA-A*02:01", "FLA-E*003:01", "G3V1L5"}
    batch_none = catalog.lookup_many(["HLA-A*02:01", "NotAnAllele"], missing="none")
    assert batch_none["NotAnAllele"] is None
    with pytest.raises(KeyError, match="NotAnAllele"):
        catalog.lookup_many(["HLA-A*02:01", "NotAnAllele"], missing="raise")

    # Filtering & conversions
    c1_complete = catalog.filter(mhc_class="I", functional_only=True, complete_only=True)
    assert len(c1_complete) == 3
    c2_complete = catalog.filter(mhc_class="II", complete_only=True)
    assert len(c2_complete) == 0  # DRB1 is beta1_only_fallback
    c2_func = catalog.filter(mhc_class="II", functional_only=True)
    assert len(c2_func) == 1
    assert isinstance(c2_func[0], CatalogEntry)
    assert len(catalog.to_dicts()) == 4
    df = catalog.to_dataframe()
    assert len(df) == 4
    assert set(df["two_field_allele"]) == {r["two_field_allele"] for r in _sample_full_rows()}


def test_load_catalog_caches_by_mtime_and_invalidates_on_update(tmp_path):
    clear_catalog_cache()
    csv_path = _write_csv(tmp_path / "mhc-full-seqs.csv", FULL_FIELDS, _sample_full_rows()[:2])
    cat1 = load_catalog(csv_path)
    cat2 = load_catalog(csv_path)
    assert cat1 is cat2
    assert len(cat1) == 2

    # Rewrite with more rows and bump mtime so cache refreshes automatically
    _write_csv(csv_path, FULL_FIELDS, _sample_full_rows())
    st = csv_path.stat()
    os.utime(csv_path, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000_000))
    cat3 = load_catalog(csv_path)
    assert cat3 is not cat1
    assert len(cat3) == 4


def test_install_catalog_with_manifest_gzip_and_checksum_verification(tmp_path, monkeypatch):
    # Stage a fake GitHub release directory with compressed CSVs + manifest
    release_dir = tmp_path / "release"
    _write_csv(release_dir / "mhc-full-seqs.csv", FULL_FIELDS, _sample_full_rows())
    _write_csv(
        release_dir / "mhc-seqs-raw.csv",
        RAW_FIELDS,
        [{"allele_normalized": "HomoSapiens-A*02:01", "two_field_allele": "HomoSapiens-A*02:01", "sequence": _A0201_SEQ}],
    )
    (release_dir / "mhc-merge-report.txt").write_text("Merge report\n", encoding="utf-8")
    (release_dir / "mhc-validation-report.txt").write_text("Validation report\n", encoding="utf-8")
    manifest_src = build_catalog_manifest(release_dir, version="2.15.0", compress=True)
    assert manifest_src.is_file()
    assert (release_dir / "mhc-full-seqs.csv.gz").is_file()
    assert (release_dir / "mhc-seqs-raw.csv.gz").is_file()

    fetched_urls: list[str] = []

    def fake_fetch(url: str, destination: Path) -> None:
        fetched_urls.append(url)
        filename = url.rsplit("/", 1)[-1]
        src = release_dir / filename
        if not src.is_file():
            raise urllib.error.HTTPError(url, 404, "Not Found", {}, None)
        destination.write_bytes(src.read_bytes())

    monkeypatch.setattr("mhcseqs.catalog._fetch_url", fake_fetch)

    cache_dir = tmp_path / "cache"
    paths = install_catalog("2.15.0", data_dir=cache_dir, include_raw=True)
    assert paths.version == "2.15.0"
    assert paths.sequences == cache_dir / "mhc-full-seqs.csv"
    assert paths.raw == cache_dir / "mhc-seqs-raw.csv"
    assert paths.manifest == cache_dir / CATALOG_MANIFEST_FILENAME
    # Used gzipped CSVs, not raw uncompressed CSVs!
    assert any(u.endswith("/mhc-full-seqs.csv.gz") for u in fetched_urls)
    assert any(u.endswith("/mhc-seqs-raw.csv.gz") for u in fetched_urls)
    assert not any(u.endswith("/mhc-full-seqs.csv") for u in fetched_urls)

    # Validate offline & load catalog
    validated = validate_catalog(data_dir=cache_dir)
    assert validated.version == "2.15.0"
    cat = load_catalog(data_dir=cache_dir)
    assert len(cat) == 4

    # Idempotent re-install makes zero network calls when already verified
    fetched_urls.clear()
    install_catalog("2.15.0", data_dir=cache_dir, include_raw=True)
    assert fetched_urls == []

    # Corrupt file is caught by validate_catalog()
    paths.sequences.write_text("corrupted", encoding="utf-8")
    with pytest.raises(CatalogError, match="Wrong byte count|SHA-256"):
        validate_catalog(data_dir=cache_dir)


def test_install_catalog_falls_back_when_release_has_no_manifest(tmp_path, monkeypatch):
    # Legacy release (like v2.14.0) with only uncompressed CSVs and no manifest
    release_dir = tmp_path / "legacy-release"
    _write_csv(release_dir / "mhc-full-seqs.csv", FULL_FIELDS, _sample_full_rows())
    (release_dir / "mhc-validation-report.txt").write_text("ok\n", encoding="utf-8")

    def fake_fetch(url: str, destination: Path) -> None:
        filename = url.rsplit("/", 1)[-1]
        src = release_dir / filename
        if not src.is_file():
            raise urllib.error.HTTPError(url, 404, "Not Found", {}, None)
        destination.write_bytes(src.read_bytes())

    monkeypatch.setattr("mhcseqs.catalog._fetch_url", fake_fetch)

    cache_dir = tmp_path / "cache"
    paths = install_catalog("v2.14.0", data_dir=cache_dir)
    assert paths.version == "2.14.0"
    assert paths.sequences.is_file()
    assert paths.raw is None
    assert paths.merge_report is None
    assert paths.validation_report == cache_dir / "mhc-validation-report.txt"
    assert paths.manifest is not None and paths.manifest.is_file()
    assert load_catalog(data_dir=cache_dir).get("HLA-A*02:01") is not None

    # A legacy release with a confirmed absent report is still usable offline.
    monkeypatch.setattr("mhcseqs.catalog._fetch_url", lambda *_: pytest.fail("unexpected download"))
    assert install_catalog("2.14.0", data_dir=cache_dir) == paths


@pytest.fixture
def release_mirror(tmp_path):
    def create(version, sequence):
        root = tmp_path / version
        root.mkdir()
        (root / "mhc-full-seqs.csv").write_text(f"two_field_allele,sequence\nHLA-A*02:01,{sequence}\n")
        (root / "mhc-seqs-raw.csv").write_text(f"allele_normalized,sequence\nHLA-A*02:01,{sequence}\n")
        (root / "mhc-merge-report.txt").write_text(f"merge {version}\n")
        (root / "mhc-validation-report.txt").write_text(f"validation {version}\n")
        build_catalog_manifest(root, version, compress=False)
        return root

    return create


@pytest.mark.parametrize("failure", ["checksum", "publish"])
def test_failed_upgrade_preserves_installed_release(tmp_path, release_mirror, monkeypatch, failure):
    cache = tmp_path / "cache"
    first = release_mirror("1.0", "AAA")
    second = release_mirror("2.0", "CCC")
    paths = install_catalog("1.0", base_url=first.as_uri(), data_dir=cache, include_raw=True)
    snapshot = {p: p.read_bytes() for p in (paths.manifest, paths.sequences, paths.raw, paths.merge_report, paths.validation_report)}
    if failure == "checksum":
        (second / paths.raw.name).write_text("truncated")
        error, match = CatalogError, "byte count"
    else:
        replace = os.replace

        def fail_manifest(source, destination):
            if destination == paths.manifest:
                raise OSError("cannot publish manifest")
            return replace(source, destination)

        monkeypatch.setattr(os, "replace", fail_manifest)
        error, match = OSError, "cannot publish manifest"
    with pytest.raises(error, match=match):
        install_catalog("2.0", base_url=second.as_uri(), data_dir=cache, include_raw=True, include_reports=False)
    assert validate_catalog(data_dir=cache) == paths
    assert {p: p.read_bytes() for p in snapshot} == snapshot


def test_version_switch_removes_stale_companions(tmp_path, release_mirror, monkeypatch, capsys):
    cache = tmp_path / "cache"
    monkeypatch.setenv("MHCSEQS_DATA", str(cache))
    first = release_mirror("1.0", "AAA")
    second = release_mirror("2.0", "CCC")
    old = install_catalog("1.0", base_url=first.as_uri(), data_dir=cache, include_raw=True)
    new = install_catalog("2.0", base_url=second.as_uri(), data_dir=cache, include_reports=False)
    assert validate_catalog(data_dir=cache) == new
    assert new.raw is new.merge_report is new.validation_report is None
    assert all(not path.exists() for path in (old.raw, old.merge_report, old.validation_report))
    main(["lookup", "HLA-A*02:01", "--format", "json"])
    assert [row["sequence"] for row in json.loads(capsys.readouterr().out)] == ["CCC"]

    # A cache produced by the older installer can already contain an unrecorded raw CSV.
    old.raw.write_bytes((first / old.raw.name).read_bytes())
    with pytest.raises(CatalogError, match="absent from the installed manifest"):
        validate_catalog(data_dir=cache)
    monkeypatch.setenv("OPENVAX_OFFLINE", "1")
    assert install_catalog("2.0", data_dir=cache, include_reports=False) == new
    assert not old.raw.exists()


def test_cached_install_adds_reports_without_downloading_sequence(tmp_path, release_mirror):
    release = release_mirror("1.0", "AAA")
    cache = tmp_path / "cache"
    initial = install_catalog("1.0", base_url=release.as_uri(), data_dir=cache, include_reports=False)
    assert initial.merge_report is initial.validation_report is None
    (release / initial.sequences.name).unlink()
    complete = install_catalog("1.0", base_url=release.as_uri(), data_dir=cache)
    assert complete.merge_report.read_text() == "merge 1.0\n"
    assert complete.validation_report.read_text() == "validation 1.0\n"
    assert validate_catalog(data_dir=cache) == complete


def test_manifest_omits_unavailable_report_on_upgrade(tmp_path, release_mirror, monkeypatch):
    cache = tmp_path / "cache"
    first = release_mirror("1.0", "AAA")
    second = release_mirror("2.0", "CCC")
    missing = second / "mhc-merge-report.txt"
    missing.unlink()
    build_catalog_manifest(second, "2.0", compress=False)
    install_catalog("1.0", base_url=first.as_uri(), data_dir=cache)
    paths = install_catalog("2.0", base_url=second.as_uri(), data_dir=cache)
    assert paths.merge_report is None and not (cache / missing.name).exists()
    assert paths.validation_report.read_text() == "validation 2.0\n"
    monkeypatch.setenv("OPENVAX_OFFLINE", "1")
    assert install_catalog("2.0", data_dir=cache) == paths


@pytest.mark.parametrize("attribute", ["raw", "merge_report", "validation_report", "sequences"])
def test_verify_rejects_missing_installed_file(tmp_path, release_mirror, monkeypatch, capsys, attribute):
    cache = tmp_path / "cache"
    monkeypatch.setenv("MHCSEQS_DATA", str(cache))
    release = release_mirror("1.0", "AAA")
    paths = install_catalog("1.0", base_url=release.as_uri(), data_dir=cache, include_raw=True)
    removed = getattr(paths, attribute)
    removed.unlink()
    with pytest.raises(SystemExit) as error:
        main(["data", "verify", "--json"])
    assert error.value.code == 1
    payload = json.loads(capsys.readouterr().out)
    assert not payload["ok"]
    assert any(check["status"] == "corrupt" and removed.name in check["error"] for check in payload["checks"])


def test_load_catalog_auto_install_and_validate_missing(tmp_path, monkeypatch):
    cache_dir = tmp_path / "empty-cache"
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("mhcseqs.datafiles.__file__", str(tmp_path / "pkg" / "datafiles.py"))
    with pytest.raises(CatalogNotInstalledError):
        validate_catalog(data_dir=cache_dir)

    installed_csv = _write_csv(tmp_path / "installed" / "mhc-full-seqs.csv", FULL_FIELDS, _sample_full_rows())
    called = []

    def fake_install(version=None, *, data_dir=None, **kwargs):
        called.append(data_dir)
        return mhcseqs.CatalogPaths(version="2.15.0", sequences=installed_csv)

    monkeypatch.setattr("mhcseqs.catalog.install_catalog", fake_install)
    cat = load_catalog(data_dir=cache_dir, auto_install=True)
    assert called == [cache_dir]
    assert len(cat) == 4


def test_cli_data_install_and_path_catalog(capsys, tmp_path, monkeypatch):
    monkeypatch.setenv("MHCSEQS_DATA", str(tmp_path))
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("mhcseqs.datafiles.__file__", str(tmp_path / "pkg" / "datafiles.py"))

    # Missing catalog -> data path catalog exits 1
    with pytest.raises(SystemExit) as exc_info:
        main(["data", "path", "catalog"])
    assert exc_info.value.code == 1
    assert "mhcseqs data install catalog" in capsys.readouterr().err

    # Mock install_catalog via CLI dispatch
    seq_csv = _write_csv(tmp_path / "mhc-full-seqs.csv", FULL_FIELDS, _sample_full_rows())
    seen = []

    def fake_install(version, *, data_dir, include_raw, force):
        seen.append((version, data_dir, include_raw, force))
        return mhcseqs.CatalogPaths(version=version or "2.15.0", sequences=seq_csv)

    monkeypatch.setattr("mhcseqs.__main__.install_catalog", fake_install)
    main(["data", "install", "catalog", "--version", "2.15.0", "--include-raw", "--force"])
    assert seen == [("2.15.0", tmp_path, True, True)]
    assert str(seq_csv) in capsys.readouterr().out

    # Now data path catalog succeeds (plain and JSON)
    main(["data", "path", "catalog"])
    assert capsys.readouterr().out.strip() == str(seq_csv)

    main(["data", "path", "catalog", "--json"])
    payload = json.loads(capsys.readouterr().out)
    assert payload["dataset"] == "catalog"
    assert payload["sequences"] == str(seq_csv)


def test_catalog_resolve_pair_and_pan_class_features():
    """Issue #167 / #173: AlleleCatalog resolves Class II pairs (incl. DRA default) and exports pan-class features."""
    from mhcseqs.imgt import (
        HLA_A0201_G_ALPHA1,
        HLA_A0201_G_ALPHA2,
        HLA_DRA0101_G_ALPHA,
        HLA_DRB1_0101_G_BETA,
        IMGT_PAN_CLASS_GROOVE_SLOTS,
        IMGT_PAN_CLASS_POCKET_SLOTS,
    )

    rows = [
        {
            "two_field_allele": "HomoSapiens-A*02:01",
            "representative_allele": "HomoSapiens-A*02:01:01:01",
            "gene": "A",
            "mhc_class": "I",
            "chain": "alpha",
            "species": "Homo sapiens",
            "species_category": "human",
            "species_prefix": "HomoSapiens",
            "source": "imgt",
            "source_id": "HLA00005",
            "sequence": _A0201_SEQ,
            "groove1": HLA_A0201_G_ALPHA1,
            "groove2": HLA_A0201_G_ALPHA2,
            "groove_seq": HLA_A0201_G_ALPHA1 + HLA_A0201_G_ALPHA2,
            "groove_status": "ok",
            "is_functional": "True",
        },
        {
            "two_field_allele": "HomoSapiens-DRA*01:01",
            "representative_allele": "HomoSapiens-DRA*01:01:01:01",
            "gene": "DRA",
            "mhc_class": "II",
            "chain": "alpha",
            "species": "Homo sapiens",
            "species_category": "human",
            "species_prefix": "HomoSapiens",
            "source": "imgt",
            "source_id": "HLA00662",
            "sequence": HLA_DRA0101_G_ALPHA,
            "groove1": HLA_DRA0101_G_ALPHA,
            "groove2": "",
            "groove_seq": HLA_DRA0101_G_ALPHA,
            "groove_status": "ok",
            "is_functional": "True",
        },
        {
            "two_field_allele": "HomoSapiens-DRB1*01:01",
            "representative_allele": "HomoSapiens-DRB1*01:01:01",
            "gene": "DRB1",
            "mhc_class": "II",
            "chain": "beta",
            "species": "Homo sapiens",
            "species_category": "human",
            "species_prefix": "HomoSapiens",
            "source": "imgt",
            "source_id": "HLA00664",
            "sequence": HLA_DRB1_0101_G_BETA,
            "groove1": "",
            "groove2": HLA_DRB1_0101_G_BETA,
            "groove_seq": HLA_DRB1_0101_G_BETA,
            "groove_status": "ok",
            "is_functional": "True",
        },
        {
            "two_field_allele": "HomoSapiens-DQB1*06:02",
            "representative_allele": "HomoSapiens-DQB1*06:02:01",
            "gene": "DQB1",
            "mhc_class": "II",
            "chain": "beta",
            "species": "Homo sapiens",
            "species_category": "human",
            "species_prefix": "HomoSapiens",
            "source": "imgt",
            "source_id": "HLA00646",
            "sequence": HLA_DRB1_0101_G_BETA,
            "groove1": "",
            "groove2": HLA_DRB1_0101_G_BETA,
            "groove_seq": HLA_DRB1_0101_G_BETA,
            "groove_status": "ok",
            "is_functional": "True",
        },
    ]
    catalog = AlleleCatalog.from_rows(rows)

    # Explicit (alpha, beta), slash-pair string, and default DRA pairing for DRB1
    a1, b1 = catalog.resolve_pair("HLA-DRA*01:01", "HLA-DRB1*01:01")
    a2, b2 = catalog.resolve_pair("HLA-DRA*01:01/DRB1*01:01")
    a3, b3 = catalog.resolve_pair("HLA-DRB1*01:01")
    assert (a1.two_field_allele, b1.two_field_allele) == ("HomoSapiens-DRA*01:01", "HomoSapiens-DRB1*01:01")
    assert (a2.two_field_allele, b2.two_field_allele) == (a1.two_field_allele, b1.two_field_allele)
    assert (a3.two_field_allele, b3.two_field_allele) == (a1.two_field_allele, b1.two_field_allele)

    # Non-DRB polymorphic beta chain must NOT auto-pair with DRA
    with pytest.raises(ValueError, match="explicit alpha chain"):
        catalog.resolve_pair("HLA-DQB1*06:02")
    with pytest.raises(ValueError, match="explicit alpha chain"):
        catalog.resolve_pair("HLA-DRB1*01:01", allow_default_dra=False)
    # Wrong chain order raises ValueError
    with pytest.raises(ValueError, match="Expected Class II alpha"):
        catalog.resolve_pair("HLA-DRB1*01:01", "HLA-DRA*01:01")

    # Unified pan-class features for Class I and Class II
    f1 = catalog.pan_class_features("HLA-A*02:01")
    f2 = catalog.pan_class_features("HLA-DRB1*01:01")
    f2_pair = catalog.pan_class_features("HLA-DRA*01:01/DRB1*01:01")
    assert f1["mhc_class"] == "I"
    assert f2["mhc_class"] == "II"
    assert f2["seq"] == f2_pair["seq"]
    assert f2["pocket_seq"] == f2_pair["pocket_seq"]
    assert len(f1["seq"]) == len(IMGT_PAN_CLASS_GROOVE_SLOTS) == 201
    assert len(f2["seq"]) == len(IMGT_PAN_CLASS_GROOVE_SLOTS) == 201
    assert len(f1["groove_core_seq"]) == 72
    assert len(f2["groove_core_seq"]) == 72
    assert len(f1["binding_groove_seq"]) == 87
    assert len(f2["binding_groove_seq"]) == 87
    assert len(f1["groove_surface_seq"]) == 100
    assert len(f2["groove_surface_seq"]) == 100
    assert len(f1["pocket_seq"]) == len(IMGT_PAN_CLASS_POCKET_SLOTS) == 46
    assert len(f2["pocket_seq"]) == len(IMGT_PAN_CLASS_POCKET_SLOTS) == 46

    # CatalogEntry.align_imgt() convenience method
    entry_a = catalog.get("HLA-A*02:01")
    assert entry_a is not None
    assert entry_a.align_imgt().pan_class_fixed_seq == f1["seq"]


def test_catalog_ux_h2_heterodimer_bf2_padding_repr_and_pair_hint():
    """Issue #171: H2-IAb/IEk, 2<->3-digit BF2*21:01 padding, repr, and pair hint."""
    from mhcseqs.imgt import HLA_A0201_G_ALPHA1, HLA_A0201_G_ALPHA2, HLA_DRA0101_G_ALPHA, HLA_DRB1_0101_G_BETA

    rows = [
        {
            "two_field_allele": "H2-Aa*b",
            "representative_allele": "H2-Aa*b",
            "gene": "Aa",
            "mhc_class": "II",
            "chain": "alpha",
            "species": "Mus musculus",
            "species_category": "murine",
            "species_prefix": "H2",
            "source": "uniprot",
            "source_id": "P04228",
            "sequence": HLA_DRA0101_G_ALPHA,
            "groove1": HLA_DRA0101_G_ALPHA,
            "groove2": "",
            "groove_seq": HLA_DRA0101_G_ALPHA,
            "groove_status": "ok",
            "is_functional": "True",
        },
        {
            "two_field_allele": "H2-Ab1*b",
            "representative_allele": "H2-Ab1*b",
            "gene": "Ab1",
            "mhc_class": "II",
            "chain": "beta",
            "species": "Mus musculus",
            "species_category": "murine",
            "species_prefix": "H2",
            "source": "uniprot",
            "source_id": "P14483",
            "sequence": HLA_DRB1_0101_G_BETA,
            "groove1": "",
            "groove2": HLA_DRB1_0101_G_BETA,
            "groove_seq": HLA_DRB1_0101_G_BETA,
            "groove_status": "ok",
            "is_functional": "True",
        },
        {
            "two_field_allele": "GallusGallus-BF2*021:01",
            "representative_allele": "GallusGallus-BF2*021:01",
            "gene": "BF2",
            "mhc_class": "I",
            "chain": "alpha",
            "species": "Gallus gallus",
            "species_category": "bird",
            "species_prefix": "GallusGallus",
            "source": "ipd_mhc",
            "source_id": "GAGA001",
            "sequence": _A0201_SEQ,
            "groove1": HLA_A0201_G_ALPHA1,
            "groove2": HLA_A0201_G_ALPHA2,
            "groove_seq": HLA_A0201_G_ALPHA1 + HLA_A0201_G_ALPHA2,
            "groove_status": "ok",
            "is_functional": "True",
        },
    ]
    cat = AlleleCatalog.from_rows(rows)
    assert repr(cat) == "AlleleCatalog(num_entries=3)"
    assert str(cat) == repr(cat)

    # Mouse H2-Ab*b / H2-IAb / H2-Aa*b/Ab1*b resolve seamlessly
    assert cat.get("H2-Ab*b") is not None
    assert cat.get("H2-Ab*b").two_field_allele == "H2-Ab1*b"
    a_ent, b_ent = cat.resolve_pair("H2-IAb")
    assert (a_ent.two_field_allele, b_ent.two_field_allele) == ("H2-Aa*b", "H2-Ab1*b")
    a_ent2, b_ent2 = cat.resolve_pair("H2-Aa*b/Ab1*b")
    assert (a_ent2.two_field_allele, b_ent2.two_field_allele) == ("H2-Aa*b", "H2-Ab1*b")

    # Helpful KeyError hint when a Class II Pair is passed to single-allele lookup()
    with pytest.raises(KeyError, match="resolve_pair"):
        cat.lookup("H2-IAb")

    # 2-digit <-> 3-digit zero-padded & colon-less chicken BF2 queries hit GallusGallus-BF2*021:01 (mhcgnomes >= 3.96.0)
    for q in ("BF2*21:01", "BF2*2101", "Gaga-BF2*21:01", "Gaga-BF2*2101", "GallusGallus-BF2*21:01", "Gaga-BF2*021:01"):
        hit = cat.get(q)
        assert hit is not None, f"Expected hit for {q}"
        assert hit.two_field_allele == "GallusGallus-BF2*021:01"


def test_catalog_inline_mhcgnomes_mutations_for_alleles_and_pairs():
    """Issue #175: get, lookup, resolve_pair, and pan_class_features apply mhcgnomes inline mutations."""
    from mhcseqs.domain_parsing import decompose_domains
    from mhcseqs.imgt import HLA_A0201_G_ALPHA1, HLA_A0201_G_ALPHA2, HLA_DRA0101_G_ALPHA, HLA_DRB1_0101_G_BETA

    # Full-length DRB1*01:01 sequence (SP + mature GDTR... beta1 + beta2 + TM, UniProt P04229)
    drb1_full = (
        "MVCLKLPGGSCMTALTVTLMVLSSPLALA"
        + "GDTR"
        + HLA_DRB1_0101_G_BETA
        + "RVQPKVTVYPSKTQPLQHHNLLVCSVSGFYPGSIEVRWFRNGQEEKAGVVSTGLIQNGDWTFQTLVMLETVPRSGEVYTCQVEHPSVTSPLTVEW"
        + "RARSESAQSKMLSGVGGFVLGLLFLGAGLFIYFRNQKGHSGLQPTGFLS"
    )
    dra_full = (
        "MAISGVPVLGFFIIAVLMSAQESWA"
        + "IKEEH"
        + HLA_DRA0101_G_ALPHA
        + "SPVTVLTNSPVELREPNVLICFIDKFTPPVVNVTWLRNGKPVTTGVSETVFLPREDHLFRKFHYLPFLPSTEDVYDCRVEHWGLDEPLLKHWEF"
        + "DAPSPLPETTENVVCALGLTVGLVGIIIGTIFIIKGLRKSNAAERRGPL"
    )
    dra_rec = decompose_domains(dra_full, mhc_class="II", chain="alpha", allele="HomoSapiens-DRA*01:01")
    drb1_rec = decompose_domains(drb1_full, mhc_class="II", chain="beta", allele="HomoSapiens-DRB1*01:01")
    rows = [
        {
            "two_field_allele": "HomoSapiens-A*02:01",
            "representative_allele": "HomoSapiens-A*02:01:01:01",
            "gene": "A",
            "mhc_class": "I",
            "chain": "alpha",
            "species": "Homo sapiens",
            "species_category": "human",
            "species_prefix": "HomoSapiens",
            "source": "imgt",
            "source_id": "HLA00005",
            "sequence": _A0201_SEQ,
            "groove1": HLA_A0201_G_ALPHA1,
            "groove2": HLA_A0201_G_ALPHA2,
            "groove_seq": HLA_A0201_G_ALPHA1 + HLA_A0201_G_ALPHA2,
            "groove_status": "ok",
            "is_functional": "True",
        },
        {
            "two_field_allele": "HomoSapiens-DRA*01:01",
            "representative_allele": "HomoSapiens-DRA*01:01:01:01",
            "gene": "DRA",
            "mhc_class": "II",
            "chain": "alpha",
            "species": "Homo sapiens",
            "species_category": "human",
            "species_prefix": "HomoSapiens",
            "source": "imgt",
            "source_id": "HLA00662",
            "sequence": dra_full,
            "mature_start": str(dra_rec.mature_start),
            "groove1": dra_rec.groove1,
            "groove2": "",
            "groove_seq": dra_rec.groove_seq,
            "groove_status": "ok",
            "is_functional": "True",
        },
        {
            "two_field_allele": "HomoSapiens-DRB1*01:01",
            "representative_allele": "HomoSapiens-DRB1*01:01:01:01",
            "gene": "DRB1",
            "mhc_class": "II",
            "chain": "beta",
            "species": "Homo sapiens",
            "species_category": "human",
            "species_prefix": "HomoSapiens",
            "source": "imgt",
            "source_id": "HLA00664",
            "sequence": drb1_full,
            "mature_start": str(drb1_rec.mature_start),
            "groove1": "",
            "groove2": drb1_rec.groove2,
            "groove_seq": drb1_rec.groove_seq,
            "groove_status": "ok",
            "is_functional": "True",
        },
    ]
    cat = AlleleCatalog.from_rows(rows)

    # Class I inline mutant via get, lookup, and pan_class_features
    entry_mut = cat.get("HLA-A*02:01 K66A mutant")
    assert entry_mut is not None and entry_mut.groove1[65] == "A"
    rec_mut = cat.lookup("HLA-A*02:01 K66A mutant")
    assert rec_mut.groove1[65] == "A"
    f_wt_i = cat.pan_class_features("HLA-A*02:01")
    f_mut_i = cat.pan_class_features("HLA-A*02:01 K66A mutant")
    assert f_wt_i["seq"] != f_mut_i["seq"]

    # Class II Pair inline mutant (885 quantitative BA rows in presto!)
    a_mut, b_mut = cat.resolve_pair("HLA-DRA*01:01/DRB1*01:01 C30S mutant")
    assert a_mut.groove1 == dra_rec.groove1
    assert drb1_rec.groove2[29] == "C"
    assert b_mut.groove2[29] == "S"

    # Single DRB1 inline mutant via get and resolve_pair (auto-pairs with DRA*01:01)
    drb1_mut = cat.get("HLA-DRB1*01:01 C30S mutant")
    assert drb1_mut is not None and drb1_mut.groove2 == b_mut.groove2
    a_mut2, b_mut2 = cat.resolve_pair("HLA-DRB1*01:01 C30S mutant")
    assert b_mut2.groove2 == b_mut.groove2

    # Pan-class features reflect the exact C30S substitution
    f_wt_ii = cat.pan_class_features("HLA-DRA*01:01/DRB1*01:01")
    f_mut_ii = cat.pan_class_features("HLA-DRA*01:01/DRB1*01:01 C30S mutant")
    assert f_wt_ii["seq"] != f_mut_ii["seq"]
    diffs = [(i, a, b) for i, (a, b) in enumerate(zip(f_wt_ii["seq"], f_mut_ii["seq"])) if a != b]
    assert len(diffs) == 1 and diffs[0][1:] == ("C", "S")

    # Wrong wild-type residue raises ValueError instead of silently corrupting
    with pytest.raises(ValueError):
        cat.resolve_pair("HLA-DRA*01:01/DRB1*01:01 A30S mutant")


def test_archived_uniprot_status_survives_catalog_loading(tmp_path):
    from mhcseqs.pipeline import uniprot_provenance

    historical = uniprot_provenance("uniprot", "H6TBI3", "X")
    assert historical["source_uniparc_id"] == "UPI00024BEB09"
    assert historical["source_status"] == "deleted"
    assert historical["source_sequence_match"] == "different"
    merged = uniprot_provenance("uniprot", "A0AC58NA91", "X")
    assert merged["source_successor"] == "A0AC58NA90"
    assert merged["source_successor_sequence_match"] == "different"
    assert uniprot_provenance("genbank", "H6TBI3", "X") == {}

    row = {"two_field_allele": "record", "sequence": "X", **historical}
    path = tmp_path / "catalog.csv"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row))
        writer.writeheader()
        writer.writerow(row)
    for catalog in (AlleleCatalog.from_rows([row]), AlleleCatalog.from_csv(path)):
        assert catalog.entries[0].to_dict()["source_uniparc_id"] == "UPI00024BEB09"


def test_catalog_issue_238_chicken_class_ii_and_mouse_h2_eap():
    """Issue #238: Gaga-BLA/BLB1/BLB2 curation, avian BLB->BLA default pairing, and H2-Ea*p."""
    from mhcseqs.imgt import IMGT_PAN_CLASS_GROOVE_SLOTS, IMGT_PAN_CLASS_POCKET_SLOTS
    from mhcseqs.pipeline import load_diverse_mhc_references, load_mouse_h2_references, parse_domain_record

    target_accs = {"Q4U5Z6", "B5BS98", "B5BSA0", "Q4U600", "A5HUL2", "A5HUL4"}
    selected_raw = [r for r in load_diverse_mhc_references() if r["source_id"] in target_accs]
    selected_raw.extend(r for r in load_mouse_h2_references() if r["two_field_allele"] in {"H2-Ea*p", "H2-Eb1*p"})

    catalog_rows = []
    for raw in selected_raw:
        dom = parse_domain_record(
            raw["sequence"],
            mhc_class=raw["mhc_class"],
            gene=raw["gene"],
            allele=raw["two_field_allele"],
            chain=raw["chain"],
            species=raw["species"],
        )
        assert dom is not None and dom.ok
        catalog_rows.append(
            {
                "two_field_allele": raw["two_field_allele"],
                "representative_allele": raw["two_field_allele"],
                "gene": raw["gene"],
                "mhc_class": raw["mhc_class"],
                "chain": raw["chain"],
                "species": raw["species"],
                "species_category": raw["species_category"],
                "species_prefix": raw["species_prefix"],
                "source": raw["source"],
                "source_id": raw["source_id"],
                "sequence": raw["sequence"],
                "mature_start": str(dom.mature_start),
                "mature_sequence": dom.mature_sequence,
                "groove1": dom.groove1,
                "groove2": dom.groove2,
                "groove_seq": dom.groove_seq,
                "groove_status": dom.status,
                "is_functional": "True",
            }
        )

    cat = AlleleCatalog.from_rows(catalog_rows)

    # Canonical Gaga-* lookups (including 2-digit <-> 3-digit zero-padding)
    assert cat.get("Gaga-BLA").source_id == "Q4U5Z6"
    assert cat.get("Gaga-BLB1*02:01").source_id == "B5BS98"
    assert cat.get("Gaga-BLB1*002:01").source_id == "B5BS98"
    assert cat.get("Gaga-BLB2*02:01").source_id == "B5BSA0"
    assert cat.get("Gaga-BLB2*19:01").source_id == "Q4U600"
    assert cat.get("Gaga-BLB1*21:01").source_id == "A5HUL2"
    assert cat.get("Gaga-BLB2*21:01").source_id == "A5HUL4"

    # Explicit pair and default avian BLB -> BLA pairing
    a1, b1 = cat.resolve_pair("Gaga-BLA/BLB1*02:01")
    a2, b2 = cat.resolve_pair("Gaga-BLB1*02:01", allow_default_dra=True)
    a3, b3 = cat.resolve_pair("Gaga-BLB2*02:01", allow_default_dra=True)
    assert (a1.two_field_allele, b1.two_field_allele) == ("Gaga-BLA", "Gaga-BLB1*02:01")
    assert (a2.two_field_allele, b2.two_field_allele) == (a1.two_field_allele, b1.two_field_allele)
    assert (a3.two_field_allele, b3.two_field_allele) == ("Gaga-BLA", "Gaga-BLB2*02:01")

    with pytest.raises(ValueError, match="explicit alpha chain"):
        cat.resolve_pair("Gaga-BLB1*02:01", allow_default_dra=False)

    # Pan-class alignment auto-pairs BLB1/BLB2 with Gaga-BLA
    f_single = cat.pan_class_features("Gaga-BLB1*02:01")
    f_pair = cat.pan_class_features("Gaga-BLA/BLB1*02:01")
    assert f_single["seq"] == f_pair["seq"]
    assert f_single["pocket_seq"] == f_pair["pocket_seq"]
    assert len(f_single["seq"]) == len(IMGT_PAN_CLASS_GROOVE_SLOTS) == 201
    assert len(f_single["binding_groove_seq"]) == 87
    assert len(f_single["pocket_seq"]) == len(IMGT_PAN_CLASS_POCKET_SLOTS) == 46

    # Mouse H2-Ea*p / H2-Eb1*p pair resolution (PMID 16393994)
    ea_p, eb_p = cat.resolve_pair("H2-EA*p/EB*p")
    ea_p2, eb_p2 = cat.resolve_pair("H2-IEp")
    assert (ea_p.two_field_allele, eb_p.two_field_allele) == ("H2-Ea*p", "H2-Eb1*p")
    assert (ea_p2.two_field_allele, eb_p2.two_field_allele) == ("H2-Ea*p", "H2-Eb1*p")
    f_iep = cat.pan_class_features("H2-EA*p/EB*p")
    assert f_iep["mhc_class"] == "II"
    assert len(f_iep["seq"]) == 201
    assert len(f_iep["binding_groove_seq"]) == 87
    assert len(f_iep["pocket_seq"]) == 46

    # Fallback: uncurated accessioned chicken BLB1/BLA entries with species-prefixed genes still auto-pair
    bla_row = next(r for r in catalog_rows if r["source_id"] == "Q4U5Z6")
    blb_row = next(r for r in catalog_rows if r["source_id"] == "B5BS98")
    uncurated_cat = AlleleCatalog.from_rows(
        [
            {**bla_row, "two_field_allele": "GallusGallus-BLA*uniprot:Q4U5Z6", "gene": "GallusGallus-BLA"},
            {**blb_row, "two_field_allele": "GallusGallus-BLB1*uniprot:B5BS98", "gene": "GallusGallus-BLB1"},
        ]
    )
    ua, ub = uncurated_cat.resolve_pair("GallusGallus-BLB1*uniprot:B5BS98", allow_default_dra=True)
    assert ua.source_id == "Q4U5Z6"
    assert ub.source_id == "B5BS98"

    # Missing BLA alpha raises a clear KeyError naming BLA
    no_bla_cat = AlleleCatalog.from_rows([blb_row])
    with pytest.raises(KeyError, match="No canonical BLA alpha entry found"):
        no_bla_cat.resolve_pair("Gaga-BLB1*02:01", allow_default_dra=True)


def test_b2m_issue_230_signal_evidence_and_fragment_survive_catalog_loading(tmp_path):
    """Issue #230: source_is_fragment and source_signal_evidence survive CatalogEntry & CSV round-trip."""
    from mhcseqs.pipeline import FULL_FIELDS, emit_full_row, load_b2m_references

    refs = {r["source_id"]: r for r in load_b2m_references()}
    full_rows = [
        emit_full_row(refs[acc]["two_field_allele"], refs[acc], "unique", refs[acc]["sequence"], None) for acc in ("P61769", "A0A7L0VXT1", "G1P4M9")
    ]
    path = tmp_path / "b2m-full.csv"
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FULL_FIELDS)
        writer.writeheader()
        writer.writerows(full_rows)

    for catalog in (AlleleCatalog.from_rows(full_rows), AlleleCatalog.from_csv(path)):
        human = catalog.get("P61769")
        turkey = catalog.get("A0A7L0VXT1")
        bat = catalog.get("G1P4M9")
        assert (human.mature_start, human.source_is_fragment, human.source_signal_evidence, human.source_signal_evidence_source) == (
            20,
            "False",
            "ECO:0000269",
            "PubMed",
        )
        assert (turkey.mature_start, turkey.source_is_fragment, turkey.source_signal_evidence, turkey.source_signal_evidence_source) == (
            20,
            "True",
            "ECO:0000256",
            "SAM:SignalP",
        )
        assert (bat.mature_start, bat.source_is_fragment, bat.source_signal_evidence, bat.source_signal_evidence_source) == (
            26,
            "False",
            "ECO:0000256",
            "SAM:SignalP",
        )
        assert bat.to_dict()["source_signal_evidence"] == "ECO:0000256"
        assert bat.to_dict()["source_is_fragment"] == "False"


def test_catalog_issue_237_canonical_prefixes_h2_q7b_and_gaga_bf1_2101():
    """Issue #237: canonical MHC prefixes, H2-Q7*b, Gaga-BF1*21:01, and legacy binomial bridging."""
    from mhcseqs.pipeline import load_diverse_mhc_references, load_mouse_h2_references, parse_domain_record

    q7b = next(r for r in load_mouse_h2_references() if r["two_field_allele"] == "H2-Q7*b")
    bf1_2101 = next(r for r in load_diverse_mhc_references() if r["source_id"] == "A0ZXL5")
    assert bf1_2101["two_field_allele"] == "Gaga-BF1*21:01"
    assert bf1_2101["species_prefix"] == "Gaga"

    rows = []
    for raw in (q7b, bf1_2101):
        dom = parse_domain_record(
            raw["sequence"],
            mhc_class=raw["mhc_class"],
            gene=raw["gene"],
            allele=raw["two_field_allele"],
            chain=raw["chain"],
            species=raw["species"],
        )
        assert dom is not None and dom.ok and dom.groove1 and dom.groove2
        rows.append(
            {
                "two_field_allele": raw["two_field_allele"],
                "representative_allele": raw["two_field_allele"],
                "gene": raw["gene"],
                "mhc_class": raw["mhc_class"],
                "chain": raw["chain"],
                "species": raw["species"],
                "species_category": raw["species_category"],
                "species_prefix": raw["species_prefix"],
                "source": raw["source"],
                "source_id": raw["source_id"],
                "sequence": raw["sequence"],
                "mature_start": str(dom.mature_start),
                "mature_sequence": dom.mature_sequence,
                "groove1": dom.groove1,
                "groove2": dom.groove2,
                "groove_seq": dom.groove_seq,
                "groove_status": dom.status,
                "is_functional": "True",
            }
        )

    cat = AlleleCatalog.from_rows(rows)
    for query in ("H2-Q7*b", "MusMusculus-Q7*b", "P14429"):
        hit = cat.get(query)
        assert hit is not None and hit.two_field_allele == "H2-Q7*b"
    for query in ("Gaga-BF1*21:01", "Gaga-BF1*021:01", "GallusGallus-BF1*21:01", "BF1*21:01", "A0ZXL5"):
        hit = cat.get(query)
        assert hit is not None and hit.two_field_allele == "Gaga-BF1*21:01"


def test_catalog_issue_247_dla_dra_caja_dra_and_h2_ea_haplotypes():
    """Issue #247: DLA-DRA, Caja-DRA, and mouse H2-Ea*j / H2-Ea*r curation & DR auto-pairing."""
    from mhcseqs.pipeline import load_curated_genbank_references, load_mouse_h2_references, parse_domain_record

    gb = {r["two_field_allele"]: r for r in load_curated_genbank_references()}
    h2 = {r["two_field_allele"]: r for r in load_mouse_h2_references()}
    selected = [gb["DLA-DRA"], gb["Caja-DRA"], h2["H2-Ea*j"], h2["H2-Eb1*j"], h2["H2-Ea*r"], h2["H2-Eb1*r"]]

    rows = []
    for raw in selected:
        dom = parse_domain_record(
            raw["sequence"],
            mhc_class=raw["mhc_class"],
            gene=raw["gene"],
            allele=raw["two_field_allele"],
            chain=raw["chain"],
            species=raw["species"],
        )
        assert dom is not None and dom.ok and dom.ig_domain_len == 99
        rows.append(
            {
                "two_field_allele": raw["two_field_allele"],
                "representative_allele": raw["two_field_allele"],
                "gene": raw["gene"],
                "mhc_class": raw["mhc_class"],
                "chain": raw["chain"],
                "species": raw["species"],
                "species_category": raw["species_category"],
                "species_prefix": raw["species_prefix"],
                "source": raw["source"],
                "source_id": raw["source_id"],
                "sequence": raw["sequence"],
                "mature_start": str(dom.mature_start),
                "mature_sequence": dom.mature_sequence,
                "groove1": dom.groove1,
                "groove2": dom.groove2,
                "groove_seq": dom.groove_seq,
                "groove_status": dom.status,
                "is_functional": "True",
            }
        )

    # Add synthetic DRB1 beta entries for DLA and Caja to verify allow_default_dra=True auto-pairing
    sample_beta = rows[3]
    for beta_allele, prefix, sp, cat_name in (
        ("DLA-DRB1*001:01", "DLA", "Canis sp.", "carnivore"),
        ("Caja-DRB1*03:01", "Caja", "Callithrix jacchus", "nhp"),
    ):
        rows.append(
            {
                **sample_beta,
                "two_field_allele": beta_allele,
                "representative_allele": beta_allele,
                "gene": "DRB1",
                "species": sp,
                "species_category": cat_name,
                "species_prefix": prefix,
            }
        )

    cat = AlleleCatalog.from_rows(rows)
    dla_a, dla_b = cat.resolve_pair("DLA-DRB1*001:01", allow_default_dra=True)
    assert dla_a.two_field_allele == "DLA-DRA" and dla_a.source_id == "NP_001011723.1"
    assert dla_b.two_field_allele == "DLA-DRB1*001:01"

    caja_a, caja_b = cat.resolve_pair("Caja-DRB1*03:01", allow_default_dra=True)
    assert caja_a.two_field_allele == "Caja-DRA" and caja_a.source_id == "NP_001257840.1"
    assert caja_b.two_field_allele == "Caja-DRB1*03:01"

    ej_a, ej_b = cat.resolve_pair("H2-EA*j/EB*j")
    assert (ej_a.two_field_allele, ej_b.two_field_allele) == ("H2-Ea*j", "H2-Eb1*j")
    er_a, er_b = cat.resolve_pair("H2-IEr")
    assert (er_a.two_field_allele, er_b.two_field_allele) == ("H2-Ea*r", "H2-Eb1*r")


def test_catalog_issue_255_mouse_h2_eb1_u_and_ieu_pair():
    """Issue #255: curated H2-Eb1*u (UniProt Q31124) resolves H2-EB*u and H2-IEu pairs."""
    from mhcseqs.pipeline import load_mouse_h2_references, parse_domain_record

    h2 = {r["two_field_allele"]: r for r in load_mouse_h2_references()}
    assert "H2-Eb1*u" in h2
    assert h2["H2-Eb1*u"]["source_id"] == "Q31124"

    rows = []
    for key in ("H2-Ea*u", "H2-Eb1*u"):
        raw = h2[key]
        dom = parse_domain_record(
            raw["sequence"],
            mhc_class=raw["mhc_class"],
            gene=raw["gene"],
            allele=raw["two_field_allele"],
            chain=raw["chain"],
            species=raw["species"],
        )
        assert dom is not None and dom.ok and dom.ig_domain_len == 99
        rows.append(
            {
                "two_field_allele": raw["two_field_allele"],
                "representative_allele": raw["two_field_allele"],
                "gene": raw["gene"],
                "mhc_class": raw["mhc_class"],
                "chain": raw["chain"],
                "species": raw["species"],
                "species_category": raw["species_category"],
                "species_prefix": raw["species_prefix"],
                "source": raw["source"],
                "source_id": raw["source_id"],
                "sequence": raw["sequence"],
                "mature_start": str(dom.mature_start),
                "mature_sequence": dom.mature_sequence,
                "groove1": dom.groove1,
                "groove2": dom.groove2,
                "groove_seq": dom.groove_seq,
                "groove_status": dom.status,
                "is_functional": "True",
            }
        )

    cat = AlleleCatalog.from_rows(rows)
    for query in ("H2-Eb1*u", "H2-EB*u", "Q31124"):
        hit = cat.get(query)
        assert hit is not None and hit.two_field_allele == "H2-Eb1*u"

    for pair_query in ("H2-IEu", "H2-EA*u/EB*u"):
        alpha_e, beta_e = cat.resolve_pair(pair_query)
        assert (alpha_e.two_field_allele, beta_e.two_field_allele) == ("H2-Ea*u", "H2-Eb1*u")


def test_catalog_export_preserves_raw_and_normalized_lookup_aliases(tmp_path):
    """Issue #264: to_dicts(), to_dataframe(), and CSV round-trips preserve allele_raw and allele_normalized."""
    import csv

    original = AlleleCatalog.from_rows(
        [
            dict(
                two_field_allele="HomoSapiens-A*02:01",
                source_id="HLA00005",
                allele_raw="old-id-42",
                allele_normalized="alias-17",
            ),
            dict(
                two_field_allele="HomoSapiens-B*07:02",
                source_id="HLA00132",
            ),
        ]
    )

    exported_dicts = original.to_dicts()
    assert len(exported_dicts) == 2
    assert exported_dicts[0]["allele_raw"] == "old-id-42"
    assert exported_dicts[0]["allele_normalized"] == "alias-17"
    # Uniform schema across mixed rows so DictWriter and DataFrame stay clean
    assert exported_dicts[1]["allele_raw"] == ""
    assert exported_dicts[1]["allele_normalized"] == ""

    exported_df = original.to_dataframe()
    assert list(exported_df["allele_raw"]) == ["old-id-42", ""]
    assert list(exported_df["allele_normalized"]) == ["alias-17", ""]

    csv_path = tmp_path / "exported.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(exported_dicts[0].keys()))
        writer.writeheader()
        writer.writerows(exported_dicts)

    rebuilt_catalogs = (
        original,
        AlleleCatalog.from_rows(exported_dicts),
        AlleleCatalog.from_rows(exported_df.to_dict("records")),
        AlleleCatalog.from_csv(csv_path),
    )
    for cat in rebuilt_catalogs:
        for key in ("old-id-42", "alias-17", "HLA00005"):
            row = cat.get(key)
            assert row is not None and row.source_id == "HLA00005"
        row_b = cat.get("HLA00132")
        assert row_b is not None and row_b.allele_raw == "" and row_b.allele_normalized == ""

    # Standard catalogs without alias columns do not emit extra empty alias keys
    plain = AlleleCatalog.from_rows([dict(two_field_allele="HomoSapiens-A*02:01", source_id="HLA00005")])
    assert "allele_raw" not in plain.to_dicts()[0]
    assert "allele_normalized" not in plain.to_dicts()[0]


def test_catalog_csv_validation_rejects_duplicate_and_blank_headers_and_allows_reordering(tmp_path):
    """Issue #271: reject duplicate (required or optional) and blank CSV headers while preserving reordered unique columns."""
    import gzip

    import mhcseqs
    from mhcseqs.catalog import _REQUIRED_FULL_CSV_COLUMNS, CatalogError, _validate_csv_header
    from mhcseqs.mhc_protein_dataset import ProteinDatasetError, iter_mhc_protein_records
    from mhcseqs.validate import validate_release_artifact_counts

    # 1. Duplicate optional column (exact reproducer from #271)
    dup_opt = tmp_path / "dup_optional.csv"
    dup_opt.write_text("sequence,two_field_allele,source_id,source_id\nMAAA,HLA-A*02:01,first,last\n", encoding="utf-8")
    with pytest.raises(CatalogError, match=r"dup_optional\.csv.*source_id"):
        _validate_csv_header(dup_opt, _REQUIRED_FULL_CSV_COLUMNS)
    with pytest.raises(CatalogError, match=r"dup_optional\.csv.*source_id"):
        AlleleCatalog.from_csv(dup_opt)
    with pytest.raises(ValueError, match=r"dup_optional\.csv.*source_id"):
        mhcseqs.load_sequences_dict(str(dup_opt))

    # 2. Duplicate required column
    dup_req = tmp_path / "dup_required.csv"
    dup_req.write_text("sequence,two_field_allele,sequence\nMAAA,HLA-A*02:01,MGGG\n", encoding="utf-8")
    with pytest.raises(CatalogError, match=r"dup_required\.csv.*sequence"):
        _validate_csv_header(dup_req, _REQUIRED_FULL_CSV_COLUMNS)
    with pytest.raises(CatalogError, match=r"dup_required\.csv.*sequence"):
        AlleleCatalog.from_csv(dup_req)

    # 3. Blank column name
    blank_hdr = tmp_path / "blank_col.csv"
    blank_hdr.write_text("two_field_allele,,sequence\nHLA-A*02:01,extra,MAAA\n", encoding="utf-8")
    with pytest.raises(CatalogError, match=r"blank_col\.csv.*blank header"):
        _validate_csv_header(blank_hdr, _REQUIRED_FULL_CSV_COLUMNS)
    with pytest.raises(CatalogError, match=r"blank_col\.csv.*blank header"):
        AlleleCatalog.from_csv(blank_hdr)

    # 4. Reordered unique columns work identically
    reordered_a = tmp_path / "reordered_a.csv"
    reordered_a.write_text("source_id,sequence,two_field_allele\nHLA00005,MAAA,HLA-A*02:01\n", encoding="utf-8")
    reordered_b = tmp_path / "reordered_b.csv"
    reordered_b.write_text("two_field_allele,source_id,sequence\nHLA-A*02:01,HLA00005,MAAA\n", encoding="utf-8")
    for p in (reordered_a, reordered_b):
        _validate_csv_header(p, _REQUIRED_FULL_CSV_COLUMNS)
        cat = AlleleCatalog.from_csv(p)
        hit = cat.get("HLA00005")
        assert hit is not None
        assert hit.two_field_allele == "HLA-A*02:01"
        assert hit.sequence == "MAAA"

    # 5. Protein dataset gzipped CSV reader rejects duplicate headers cleanly
    gz_dup = tmp_path / "dup_proteins.csv.gz"
    with gzip.open(gz_dup, "wt", encoding="utf-8", newline="") as handle:
        handle.write("accession,sequence,accession\nP01892,MAAA,P99999\n")
    with pytest.raises(ProteinDatasetError, match=r"dup_proteins\.csv\.gz.*accession"):
        list(iter_mhc_protein_records(gz_dup))

    # 6. Build release validator surfaces duplicate header errors
    raw_ok = tmp_path / "raw_ok.csv"
    raw_ok.write_text("allele_normalized,sequence,source,species\nHLA-A*02:01,MAAA,imgt,Homo sapiens\n", encoding="utf-8")
    errors, _ = validate_release_artifact_counts(raw_ok, dup_opt, minimums={"raw_total": 1, "full_total": 1})
    assert any("dup_optional.csv" in e and "source_id" in e for e in errors)


def test_catalog_resolve_pair_non_human_bare_inline_mutations_preserve_species():
    """Bare inline mutations on non-human Class II pairs must preserve species context and not fall back to HLA."""
    from mhcseqs.imgt import HLA_DRA0101_G_ALPHA, HLA_DRB1_0101_G_BETA

    beta_seq = "GDTR" + HLA_DRB1_0101_G_BETA
    assert beta_seq[29] == "C"  # mature pos 30 is Cys
    rows = [
        {
            "two_field_allele": "HLA-DRB1*01:01",
            "representative_allele": "HLA-DRB1*01:01:01:01",
            "gene": "DRB1",
            "mhc_class": "II",
            "chain": "beta",
            "species": "Homo sapiens",
            "species_category": "human",
            "species_prefix": "HLA",
            "sequence": beta_seq,
            "mature_sequence": beta_seq,
            "groove2": beta_seq,
            "groove_seq": beta_seq,
            "groove_status": "ok",
        },
        {
            "two_field_allele": "Mamu-DRA*01:01",
            "representative_allele": "Mamu-DRA*01:01:01:01",
            "gene": "DRA",
            "mhc_class": "II",
            "chain": "alpha",
            "species": "Macaca mulatta",
            "species_category": "nhp",
            "species_prefix": "Mamu",
            "sequence": HLA_DRA0101_G_ALPHA,
            "mature_sequence": HLA_DRA0101_G_ALPHA,
            "groove1": HLA_DRA0101_G_ALPHA,
            "groove_seq": HLA_DRA0101_G_ALPHA,
            "groove_status": "ok",
        },
        {
            "two_field_allele": "Mamu-DRB1*01:01",
            "representative_allele": "Mamu-DRB1*01:01:01:01",
            "gene": "DRB1",
            "mhc_class": "II",
            "chain": "beta",
            "species": "Macaca mulatta",
            "species_category": "nhp",
            "species_prefix": "Mamu",
            "sequence": beta_seq,
            "mature_sequence": beta_seq,
            "groove2": beta_seq,
            "groove_seq": beta_seq,
            "groove_status": "ok",
        },
        {
            "two_field_allele": "H2-Aa*b",
            "representative_allele": "H2-Aa*b",
            "gene": "Aa",
            "mhc_class": "II",
            "chain": "alpha",
            "species": "Mus musculus",
            "species_category": "murine",
            "species_prefix": "H2",
            "sequence": HLA_DRA0101_G_ALPHA,
            "mature_sequence": HLA_DRA0101_G_ALPHA,
            "groove1": HLA_DRA0101_G_ALPHA,
            "groove_seq": HLA_DRA0101_G_ALPHA,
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
            "species_prefix": "H2",
            "sequence": beta_seq,
            "mature_sequence": beta_seq,
            "groove2": beta_seq,
            "groove_seq": beta_seq,
            "groove_status": "ok",
        },
    ]
    cat = AlleleCatalog.from_rows(rows)

    a_mamu, b_mamu = cat.resolve_pair("Mamu-DRA*01:01/DRB1*01:01 C30S")
    assert a_mamu.two_field_allele == "Mamu-DRA*01:01"
    assert b_mamu.two_field_allele == "Mamu-DRB1*01:01"
    assert b_mamu.groove2[29] == "S"

    a_h2, b_h2 = cat.resolve_pair("H2-IAb C30S")
    assert a_h2.two_field_allele == "H2-Aa*b"
    assert b_h2.two_field_allele == "H2-Ab1*b"
    assert b_h2.groove2[29] == "S"
    assert len(cat.align_pan_class("H2-IAb C30S").pan_class_fixed_seq) == 201
